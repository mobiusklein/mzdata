use std::{
    collections::HashMap, io, iter::FusedIterator, marker::PhantomData, ops::Range, path::Path,
    sync::Arc,
};

use mzdata_bindata::conversion_helpers::{
    InverseReducedIonMobilityCentroidPeak, InverseReducedIonMobilityDeconvolutedCentroidPeak,
};
use mzdata_meta::FileMetadataConfig;
use mzdata_param::ControlledVocabulary::MS;
use mzpeaks::peak::IonMobilityAwareCentroidPeak;

use crate::io::checksum_file;

use crate::{
    curie,
    io::{
        traits::{ArrayTypeDiscovery, ReinterpretPeakTypesError},
        DetailLevel, IntoIonMobilityFrameSource, IonMobilityFrameAccessError, OffsetIndex,
    },
    meta::{
        Component, ComponentType, DetectorTypeTerm,
        DissociationMethodTerm::CollisionInducedDissociation, FileDescription,
        InstrumentConfiguration, MassAnalyzerTerm, MassSpectrometerFileFormatTerm,
        MassSpectrometryRun, NativeSpectrumIdentifierFormatTerm, Sample, Software, SoftwareTerm,
        SourceFile,
    },
    mzpeaks::{
        feature::{ChargedFeature, Feature},
        IonMobility, Mass, MZ,
    },
    params::{ControlledVocabulary, Unit, Value},
    prelude::*,
    spectrum::{
        bindata::{ArrayRetrievalError, BinaryArrayMap3D},
        Activation, ArrayType, BinaryArrayMap, BinaryDataArrayType, Chromatogram,
        ChromatogramDescription, ChromatogramType, DataArray, IonMobilityFrameDescription,
        IsolationWindow, MultiLayerIonMobilityFrame, MultiLayerSpectrum, Precursor,
        ScanCombination, ScanEvent, ScanWindow, SelectedIon, SignalContinuity,
    },
    Param,
};
use identity_hash::BuildIdentityHasher;
use rusqlite::Error;

use timsrust::{
    converters::ConvertableDomain,
    readers::{FrameReader, FrameReaderError, MetadataReader},
    Metadata, TimsRustError,
};

#[allow(unused_imports)]
use super::{
    arrays::{consolidate_peaks, FrameToArraysMapper},
    calibration::{CalibrationParameters, MzCalibrationModel, TimsCalibrationModel},
    constants::{InstrumentSource, MsMsType},
    sql::{
        ChromatographyData, FromSQL, PasefPrecursor, RawTDFSQLReader, SQLDIAFrameMsMsWindow,
        SQLFrame, SQLPRMFrameMSMS, SQLPRMTarget, SQLPasefFrameMsMs, SQLPrecursor, TDFMSnFacet,
    },
};

const PEAK_MERGE_TOLERANCE: Tolerance = Tolerance::PPM(10.0);

fn inverse_reduce_ion_mobility_param(value: f64) -> Param {
    ControlledVocabulary::MS
        .param_val(1002815, "inverse reduced ion mobility", value)
        .with_unit_t(&Unit::VoltSecondPerSquareCentimeter)
}

#[derive(Debug, Clone)]
pub struct IndexEntry {
    pub frame: Arc<SQLFrame>,
    pub index: usize,
    pub parent_index: Option<usize>,
    pub tdf_facet: TDFMSnFacet,
}

impl IndexEntry {
    pub fn new(
        frame: Arc<SQLFrame>,
        index: usize,
        parent_index: Option<usize>,
        tdf_facet: TDFMSnFacet,
    ) -> Self {
        Self {
            frame,
            index,
            parent_index,
            tdf_facet,
        }
    }

    pub fn scan_range(&self) -> (usize, usize) {
        match self.ms_type() {
            MsMsType::MS1 => (0, self.frame.num_scans),
            MsMsType::DDAPASEF => {
                if let Some(pasef) = self.tdf_facet.pasef_msms() {
                    (pasef.scan_start, pasef.scan_end)
                } else {
                    (0, self.frame.num_scans)
                }
            }
            MsMsType::DIAPASEF => {
                if let Some(pasef) = self.tdf_facet.dia_window() {
                    (pasef.scan_start, pasef.scan_end)
                } else {
                    (0, self.frame.num_scans)
                }
            }
            MsMsType::MRM | MsMsType::PRMPASEF | MsMsType::Unknown => todo!(),
        }
    }

    pub fn format_native_id(&self) -> String {
        let (start_scan, end_scan) = self.scan_range();
        let start_scan = start_scan + 1;
        format!(
            "merged={} frame={} startScan={start_scan} endScan={end_scan}",
            self.index, self.frame.id,
        )
    }

    pub fn ms_type(&self) -> MsMsType {
        MsMsType::from(self.frame.msms_type)
    }

    pub fn ms_level(&self) -> u8 {
        self.ms_type().ms_level()
    }

    pub fn pasef_msms(&self) -> Option<&SQLPasefFrameMsMs> {
        self.tdf_facet.pasef_msms()
    }

    pub fn precursor(&self) -> Option<&SQLPrecursor> {
        self.tdf_facet.precursor()
    }

    pub fn dia_window(&self) -> Option<&SQLDIAFrameMsMsWindow> {
        self.tdf_facet.dia_window()
    }

    pub fn prm_pasef(&self) -> Option<(&SQLPRMFrameMSMS, &SQLPRMTarget)> {
        self.tdf_facet.prm_pasef()
    }
}

/// An ion mobility frame reader for Bruker TDF file format. It supports the same
/// kind of PASEF frame traversal that is supported by [ProteoWizard](https://github.com/ProteoWizard/pwiz).
///
/// It implements the full range of [`IonMobilityFrameSource`]-derived traits. To view
/// these frames as flat peak lists, this type can be wrapped in a [`TDFSpectrumReaderType`]
/// using [`TDFFrameReaderType::into_spectrum_reader`].
#[derive(Debug)]
pub struct TDFFrameReaderType<
    C: FeatureLike<MZ, IonMobility> = Feature<MZ, IonMobility>,
    D: FeatureLike<Mass, IonMobility> + KnownCharge = ChargedFeature<Mass, IonMobility>,
> {
    metadata: timsrust::Metadata,
    frame_reader: timsrust::readers::FrameReader,
    tdf_reader: RawTDFSQLReader,
    entry_index: Vec<IndexEntry>,
    window_group_index: DIAFrameWindowMap,
    prm_group_index: PRMFrameMap,
    index: usize,
    offset_index: OffsetIndex,
    calibration_models: CalibrationParameters,
    export_models_as_params: bool,
    file_metadata: FileMetadataConfig,
    pub detail_level: DetailLevel,
    acquisition_modes: AcquisitionModes,
    // SpectrumList attributes
    _c: PhantomData<C>,
    _d: PhantomData<D>,
}

impl<C: FeatureLike<MZ, IonMobility>, D: FeatureLike<Mass, IonMobility> + KnownCharge>
    ArrayTypeDiscovery for TDFFrameReaderType<C, D>
{
    fn discover_spectrum_arrays(&mut self) -> Option<HashMap<(ArrayType, Unit), usize>> {
        Some(
            [
                ((ArrayType::MZArray, Unit::MZ), 1),
                ((ArrayType::IntensityArray, Unit::DetectorCounts), 1),
                (
                    (
                        ArrayType::MeanInverseReducedIonMobilityArray,
                        Unit::VoltSecondPerSquareCentimeter,
                    ),
                    1,
                ),
            ]
            .into_iter()
            .collect(),
        )
    }

    fn discover_chromatogram_arrays(&mut self) -> Option<HashMap<(ArrayType, Unit), usize>> {
        None
    }
}

#[allow(unused)]
#[derive(Debug, Default, Clone, Copy)]
struct AcquisitionModes {
    pasef: bool,
    dia_pasef: bool,
    prm_pasef: bool,
    diagonal_pasef: bool,
}

impl AcquisitionModes {
    fn new(pasef: bool, dia_pasef: bool, prm_pasef: bool, diagonal_pasef: bool) -> Self {
        Self {
            pasef,
            dia_pasef,
            prm_pasef,
            diagonal_pasef,
        }
    }

    fn build(reader: &RawTDFSQLReader) -> Self {
        let pasef = reader.is_dda_pasef().unwrap_or_default();
        let dia_pasef = reader.is_dia_pasef().unwrap_or_default();
        let prm_pasef = reader.is_prm_pasef().unwrap_or_default();

        let conn = reader.connection();

        let max_window_count = conn
            .query_row("SELECT MAX(ct) FROM (SELECT COUNT(1) as ct FROM DiaFrameMsMsWindows GROUP BY WindowGroup)", [], |row| {
                let v: usize = row.get(0)?;
                Ok(v)
            })
            .unwrap_or_default();
        let max_scan_count: usize = conn
            .query_row("SELECT MAX(NumScans) FROM Frames", [], |row| row.get(0))
            .unwrap_or_default();

        let diagonal_pasef = (max_scan_count - max_window_count) < 10;

        Self::new(pasef, dia_pasef, prm_pasef, diagonal_pasef)
    }
}

type DIAFrameWindowMap = HashMap<u32, Vec<Arc<SQLDIAFrameMsMsWindow>>, BuildIdentityHasher<u32>>;
type PRMFrameMap =
    HashMap<usize, Vec<(Arc<SQLPRMFrameMSMS>, Arc<SQLPRMTarget>)>, BuildIdentityHasher<usize>>;

impl<C: FeatureLike<MZ, IonMobility>, D: FeatureLike<Mass, IonMobility> + KnownCharge>
    TDFFrameReaderType<C, D>
{
    /// Construct a new reader from the specified file system path.
    ///
    /// # Errors
    /// This may fail if any of the component files fails to match the expected schema
    /// or layout.
    pub fn new<P: AsRef<Path>>(path: P) -> Result<Self, timsrust::TimsRustError> {
        Self::new_with_detail_level(path, DetailLevel::Full)
    }

    /// Get the models used to recalibrate the m/z and ion mobility for the frame at `index`.
    ///
    /// If the models cannot be resolved, either because one is not found or is not supported,
    /// the most basic interpolation models will be used instead.
    pub fn calibration_models_for(
        &self,
        index: usize,
    ) -> (MzCalibrationModel, TimsCalibrationModel) {
        if let Some(entry) = self.entry_index.get(index) {
            let mz_model: MzCalibrationModel = self
                .calibration_models
                .find_mz_model_for_frame(&entry.frame)
                .unwrap_or_else(|_e| self.calibration_models.basic_mz_model.into());
            let im_model: TimsCalibrationModel = self
                .calibration_models
                .find_tims_model_for_frame(&entry.frame)
                .unwrap_or_else(|_e| self.calibration_models.basic_im_model.into());
            (mz_model, im_model)
        } else {
            (
                self.calibration_models.basic_mz_model.into(),
                self.calibration_models.basic_im_model.into(),
            )
        }
    }

    /// Get the model parameters as [`Param`]s used to recalibrate the m/z and ion mobility
    /// for the frame at `index`.
    ///
    /// If the models cannot be resolved, either because one is not found or is not supported,
    /// the most basic interpolation models will be used instead.
    pub fn calibration_parameters_for(&self, index: usize) -> (Param, Param) {
        if let Some(entry) = self.entry_index.get(index) {
            let mz_model = match self
                .calibration_models
                .find_mz_model_for_frame(&entry.frame)
            {
                Ok(val) => val
                    .as_param()
                    .unwrap_or_else(|| self.calibration_models.basic_mz_parameters()),
                Err(_e) => self.calibration_models.basic_mz_parameters(),
            };
            let im_model = match self
                .calibration_models
                .find_tims_model_for_frame(&entry.frame)
            {
                Ok(val) => val
                    .as_param()
                    .unwrap_or_else(|| self.calibration_models.basic_tims_parameters()),
                Err(_e) => self.calibration_models.basic_tims_parameters(),
            };
            (mz_model, im_model)
        } else {
            (
                self.calibration_models.basic_mz_parameters(),
                self.calibration_models.basic_tims_parameters(),
            )
        }
    }

    /// Construct a new reader from the specified file system path with the specified
    /// [`DetailLevel`].
    ///
    /// # Errors
    /// This may fail if any of the component files fails to match the expected schema
    /// or layout.
    pub fn new_with_detail_level<P: AsRef<Path>>(
        path: P,
        detail_level: DetailLevel,
    ) -> Result<Self, timsrust::TimsRustError> {
        Self::open(path.as_ref(), detail_level, !cfg!(debug_assertions))
    }

    /// Open a TDF directory and choose whether to compute source file SHA-1 checksums.
    ///
    /// Pass `false` to skip reading all of `analysis.tdf` and `analysis.tdf_bin` for
    /// checksums. Both source file descriptions are still included in the metadata.
    /// [`Self::new`] computes checksums only when debug assertions are disabled.
    pub fn new_with_checksums<P: AsRef<Path>>(
        path: P,
        compute_checksums: bool,
    ) -> Result<Self, TimsRustError> {
        Self::open(path.as_ref(), DetailLevel::Full, compute_checksums)
    }

    fn open(
        path: &Path,
        detail_level: DetailLevel,
        compute_checksums: bool,
    ) -> Result<Self, TimsRustError> {
        let tdf_path = path.join("analysis.tdf");
        if !tdf_path.exists() {
            return Err(timsrust::TimsRustError::FrameReaderError(
                FrameReaderError::FileNotFound(tdf_path.display().to_string()),
            ));
        }

        let metadata = MetadataReader::new(&tdf_path)?;
        let frame_reader = FrameReader::new(path)?;
        let tdf_reader = RawTDFSQLReader::new(&tdf_path)
            .map_err(|e| TimsRustError::FrameReaderError(FrameReaderError::SqlError(e.into())))?;

        let calibration_models =
            CalibrationParameters::from_sql(&tdf_reader.connection(), &metadata)
                .inspect_err(|e| {
                    log::error!("Failed to load calibration from {}: {e}", path.display())
                })
                .unwrap_or_default();

        let acquisition_modes = AcquisitionModes::build(&tdf_reader);

        // The m/z models aren't consistently good enough, or at least my translations aren't
        // calibration_models.mz_enabled = false;

        let mut this = Self {
            metadata,
            frame_reader,
            tdf_reader,
            entry_index: Vec::new(),
            index: 0,
            offset_index: OffsetIndex::new("spectrum".into()),
            calibration_models,
            file_metadata: FileMetadataConfig::default(),
            export_models_as_params: false,
            detail_level,
            window_group_index: Default::default(),
            prm_group_index: Default::default(),
            acquisition_modes,
            _c: PhantomData,
            _d: PhantomData,
        };

        this.build_index()
            .map_err(|e| TimsRustError::FrameReaderError(FrameReaderError::SqlError(e.into())))?;
        this.build_metadata(compute_checksums)
            .map_err(|e| timsrust::readers::MetadataReaderError::ParseError(e.to_string()))?;

        Ok(this)
    }

    /// Consume this reader, wrapping it in a [`TDFSpectrumReaderType`] with the default
    /// peak merging tolerance.
    pub fn into_spectrum_reader<
        CP: CentroidLike + BuildFromArrayMap,
        DP: DeconvolutedCentroidLike,
    >(
        self,
    ) -> TDFSpectrumReaderType<C, D, CP, DP> {
        self.into_spectrum_reader_with_peak_merging_tolerance(PEAK_MERGE_TOLERANCE, false)
    }

    /// Consume this reader, wrapping it in a [`TDFSpectrumReaderType`] with the
    /// specified peak merging error tolerance.
    pub fn into_spectrum_reader_with_peak_merging_tolerance<
        CP: CentroidLike + BuildFromArrayMap,
        DP: DeconvolutedCentroidLike,
    >(
        self,
        peak_merging_tolerance: Tolerance,
        do_consolidate_peaks: bool,
    ) -> TDFSpectrumReaderType<C, D, CP, DP> {
        TDFSpectrumReaderType {
            frame_reader: self,
            peak_merging_tolerance,
            do_consolidate_peaks,
            _cp: PhantomData,
            _dp: PhantomData,
        }
    }

    fn guess_number_of_entries(&self) -> Result<(usize, Vec<MsMsType>), Error> {
        let conn = self.tdf_reader.connection();

        let mut stmt = conn
            .prepare("SELECT MsMsType, COUNT(1) FROM Frames GROUP BY MsMsType")
            .unwrap_or_else(|e| panic!("Failed to count scan types: {}", e));

        let counts_per_msms_type: Vec<(u8, usize)> = stmt
            .query([])?
            .mapped(|row| -> Result<(u8, usize), Error> { Ok((row.get(0)?, row.get(1)?)) })
            .flatten()
            .collect();

        let mut entry_count_guess = 0;
        let mut frame_types = Vec::new();
        for (msms_type, count_of) in counts_per_msms_type.iter().copied() {
            let ft = MsMsType::from(msms_type);
            frame_types.push(ft);
            let entry_count = match ft {
                MsMsType::MS1 | MsMsType::MRM | MsMsType::Unknown => count_of,
                MsMsType::DDAPASEF => conn.query_row(
                    "SELECT COUNT(1) FROM PasefFrameMsMsInfo pasef JOIN Precursors prec ON pasef.Precursor = prec.Id",
                    [], |row| {
                    row.get::<usize, usize>(0)
                }).unwrap_or_else(|e| panic!("Failed to count precursors: {}", e)),
                MsMsType::DIAPASEF => {
                    let mut q = conn.prepare(r#"SELECT frames_of.WindowGroup, FrameCount * GroupSize FROM
                    (SELECT info.WindowGroup, COUNT(1) AS FrameCount FROM Frames f JOIN DiaFrameMsMsInfo info ON f.Id = info.Frame GROUP BY info.WindowGroup) frames_of
                    JOIN
                    (SELECT WindowGroup AS WindowGroup, COUNT(1) AS GroupSize FROM DiaFrameMsMsWindows GROUP BY WindowGroup) as window_group_size
                    ON frames_of.WindowGroup = window_group_size.WindowGroup GROUP BY frames_of.WindowGroup"#)?;

                    let total = q.query_map([], |row| {
                        let count: usize = row.get(1)?;
                        Ok(count)
                    })?.flatten().sum::<usize>();
                    #[allow(clippy::let_and_return)]
                    total
                },
                MsMsType::PRMPASEF => {
                    conn.query_row(r#"SELECT SUM(TargetsPerFrame) FROM
                    (SELECT COUNT(Target) as TargetsPerFrame FROM PrmFrameMsMsInfo GROUP BY Frame)"#,
                    [],
                    |row| row.get(0))?
                },
            };
            entry_count_guess += entry_count;
        }

        Ok((entry_count_guess, frame_types))
    }

    fn build_window_index(&self) -> Result<DIAFrameWindowMap, Error> {
        let conn = self.tdf_reader.connection();
        let dia_windows = SQLDIAFrameMsMsWindow::read_from(&conn, []).unwrap_or_default();
        let mut window_groups: HashMap<u32, Vec<Arc<SQLDIAFrameMsMsWindow>>, _> =
            HashMap::default();
        for window in dia_windows {
            window_groups
                .entry(window.window_group)
                .or_default()
                .push(Arc::new(window));
        }
        Ok(window_groups)
    }

    fn build_prm_index(&self) -> PRMFrameMap {
        let conn = self.tdf_reader.connection();
        let targets: HashMap<_, _> = SQLPRMTarget::read_from(&conn, [])
            .map(|v| v.into_iter().map(|v| (v.id, Arc::new(v))).collect())
            .unwrap_or_default();
        let mut index: PRMFrameMap = Default::default();
        for frame in SQLPRMFrameMSMS::read_from(&conn, [])
            .unwrap_or_default()
            .into_iter()
            .map(Arc::new)
        {
            let t = targets
                .get(&frame.target_id)
                .expect("Mismatch between PRM target index and PRMPasef frame index");
            index
                .entry(frame.frame)
                .or_default()
                .push((frame, t.clone()))
        }
        index
    }

    fn build_dda_pasef_index(
        &self,
        conn: &rusqlite::Connection,
    ) -> (
        Vec<Arc<SQLPrecursor>>,
        HashMap<u32, Vec<Arc<SQLPasefFrameMsMs>>, BuildIdentityHasher<u32>>,
    ) {
        let pasef_msms_info: HashMap<u32, Vec<Arc<SQLPasefFrameMsMs>>, BuildIdentityHasher<u32>> =
            SQLPasefFrameMsMs::read_from(&conn, [])
                .unwrap_or_default()
                .into_iter()
                .map(Arc::new)
                .fold(HashMap::default(), |mut index, p| {
                    index.entry(p.frame as u32).or_default().push(p);
                    index
                });
        let precursors: Vec<_> = SQLPrecursor::read_from(&conn, [])
            .unwrap_or_default()
            .into_iter()
            .map(Arc::new)
            .collect();
        (precursors, pasef_msms_info)
    }

    fn build_index(&mut self) -> Result<(), Error> {
        self.window_group_index = self.build_window_index()?;
        self.prm_group_index = self.build_prm_index();

        let (entry_guess, _frame_types) = self
            .guess_number_of_entries()
            .unwrap_or_else(|e| panic!("Failed to estimate index size: {}", e));
        let mut index_entries = Vec::with_capacity(entry_guess);

        let conn = self.tdf_reader.connection();

        let (precursors, pasef_msms_info) = self.build_dda_pasef_index(&conn);

        let q = format!("{} ORDER BY Id", SQLFrame::get_sql());
        let frames = self
            .tdf_reader
            .query::<SQLFrame>(&q, [])
            .unwrap_or_default();
        let mut frame_index = Vec::with_capacity(frames.len());
        let mut parent_index: HashMap<usize, usize> = HashMap::new();
        let mut last_parent = 0usize;
        for frame in frames.into_iter().map(Arc::new) {
            frame_index.push(frame.clone());
            if frame.num_peaks == 0 {
                continue;
            }
            let msms_type = MsMsType::from(frame.msms_type);
            match msms_type {
                MsMsType::MS1 => {
                    let i = index_entries.len();
                    last_parent = i;
                    parent_index.insert(frame.id, i);
                    index_entries.push(IndexEntry::new(frame, i, None, TDFMSnFacet::None));
                }
                MsMsType::DDAPASEF => {
                    let pasef_infos = pasef_msms_info.get(&(frame.id as u32)).unwrap();
                    for pasef_info in pasef_infos {
                        let precursors = precursors
                            .get(pasef_info.precursor.saturating_sub(1))
                            .cloned();
                        if let Some(precursor) = precursors {
                            let parent = parent_index.get(&precursor.precursor_frame).copied();
                            let entry = IndexEntry::new(
                                frame.clone(),
                                index_entries.len(),
                                parent,
                                PasefPrecursor::new(precursor, pasef_info.clone()).into(),
                            );
                            index_entries.push(entry);
                        }
                    }
                }
                MsMsType::DIAPASEF => {
                    let group_id = self.tdf_reader.dia_window_group_for(frame.id)?;
                    for window in self.window_group_index.get(&group_id).into_iter().flatten() {
                        let entry = IndexEntry::new(
                            frame.clone(),
                            index_entries.len(),
                            Some(last_parent),
                            window.clone().into(),
                        );
                        index_entries.push(entry);
                    }
                }
                MsMsType::PRMPASEF => {
                    let targets = self
                        .prm_group_index
                        .get(&frame.id)
                        .ok_or_else(|| Error::QueryReturnedNoRows)?;
                    for (frame_info, target) in targets {
                        index_entries.push(IndexEntry::new(
                            frame.clone(),
                            index_entries.len(),
                            Some(last_parent),
                            TDFMSnFacet::PRMPasef(frame_info.clone(), target.clone()),
                        ));
                    }
                }
                MsMsType::MRM => todo!(),
                MsMsType::Unknown => todo!(),
            }
        }
        self.entry_index = index_entries;
        let mut offset_index = OffsetIndex::new("spectrum".into());
        self.entry_index.iter().enumerate().for_each(|(i, e)| {
            offset_index.insert(e.format_native_id().into_boxed_str(), i as u64);
        });
        self.offset_index = offset_index;
        Ok(())
    }

    fn build_chromatogram(&self, chromatogram_type: ChromatogramType) -> Option<Chromatogram> {
        let mut descr = ChromatogramDescription::default();
        match chromatogram_type {
            ChromatogramType::TotalIonCurrentChromatogram => {
                descr.chromatogram_type = ChromatogramType::TotalIonCurrentChromatogram;
                descr.id = "TIC".into();
                descr.index = 0;
            }
            ChromatogramType::BasePeakChromatogram => {
                descr.chromatogram_type = ChromatogramType::BasePeakChromatogram;
                descr.id = "BPC".into();
                descr.index = 1;
            }

            _ => return None,
        }

        let n = self.entry_index.len();
        let mut time_array: Vec<u8> =
            Vec::with_capacity(n * BinaryDataArrayType::Float64.size_of());
        let mut intensity_array: Vec<u8> =
            Vec::with_capacity(n * BinaryDataArrayType::Float32.size_of());

        for entry in self.entry_index.iter() {
            time_array.extend_from_slice(&(entry.frame.time / 60.0).to_le_bytes());
            match chromatogram_type {
                ChromatogramType::TotalIonCurrentChromatogram => {
                    intensity_array
                        .extend_from_slice(&entry.frame.summed_intensities.to_le_bytes());
                }
                ChromatogramType::BasePeakChromatogram => {
                    intensity_array.extend_from_slice(&entry.frame.max_intensity.to_le_bytes());
                }
                _ => {
                    unimplemented!()
                }
            }
        }

        let mut arrays = BinaryArrayMap::default();
        let mut time_array = DataArray::wrap(
            &ArrayType::TimeArray,
            BinaryDataArrayType::Float64,
            time_array,
        );
        time_array.unit = Unit::Minute;
        arrays.add(time_array);

        let intensity_array = DataArray::wrap(
            &ArrayType::IntensityArray,
            BinaryDataArrayType::Float32,
            intensity_array,
        );
        arrays.add(intensity_array);

        Some(Chromatogram::new(descr, arrays))
    }

    pub(crate) fn tic(&self) -> Chromatogram {
        self.build_chromatogram(ChromatogramType::TotalIonCurrentChromatogram)
            .unwrap()
    }

    pub(crate) fn bpc(&self) -> Chromatogram {
        self.build_chromatogram(ChromatogramType::BasePeakChromatogram)
            .unwrap()
    }

    fn index_by_time(&self, time: f64) -> Option<&IndexEntry> {
        let n = self.entry_index.len();
        let mut lo: usize = 0;
        let mut hi: usize = n;

        let mut best_error: f64 = f64::INFINITY;
        let mut best_match: Option<&IndexEntry> = None;

        if lo == hi {
            return None;
        }
        while hi != lo {
            let mid = (hi + lo) / 2;
            let scan = self.entry_index.get(mid)?;
            let scan_time = scan.frame.time / 60.0;
            let err = (scan_time - time).abs();

            if err < best_error {
                best_error = err;
                best_match = Some(scan);
            }
            if hi.saturating_sub(1) == lo {
                return best_match;
            } else if scan_time > time {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        best_match
    }

    fn frame_to_spectrum<CP: CentroidLike + BuildFromArrayMap, DP: DeconvolutedCentroidLike>(
        &self,
        frame: MultiLayerIonMobilityFrame<C, D>,
        error_tolerance: Tolerance,
        do_consolidate: bool,
    ) -> MultiLayerSpectrum<CP, DP> {
        let (feature_d, mut descr) = frame.into_features_and_parts();
        match feature_d {
            crate::spectrum::FeatureDataLevel::Missing => MultiLayerSpectrum {
                description: descr.into(),
                arrays: None,
                peaks: None,
                deconvoluted_peaks: None,
            },
            crate::spectrum::FeatureDataLevel::RawData(arrays) => {
                let peaks = if do_consolidate {
                    log::trace!("Consolidating peaks for {}", descr.index);
                    consolidate_peaks(
                        &arrays,
                        &(0..arrays.ion_mobility_dimension.len() as u32),
                        &self.metadata,
                        error_tolerance,
                    )
                    .inspect_err(|e| {
                        log::error!(
                            "Encountered error while consolidating IM-MS peaks from frame {}: {e}",
                            descr.id
                        )
                    })
                    .ok()
                } else {
                    None
                };
                descr.signal_continuity = SignalContinuity::Centroid;
                let arrays = arrays.unstack().unwrap();
                let spec = MultiLayerSpectrum {
                    description: descr.into(),
                    arrays: Some(arrays),
                    peaks,
                    deconvoluted_peaks: None,
                };
                spec
            }
            _ => panic!("Failed to extract array data"),
        }
    }

    pub(crate) fn get(
        &self,
        index: usize,
    ) -> Result<Option<MultiLayerIonMobilityFrame<C, D>>, TimsRustError> {
        if let Some(entry) = self.entry_index.get(index) {
            // `timsrust` uses base-zero indexing, but frame IDs start at 1
            let frame = self
                .frame_reader
                .get(entry.frame.id.saturating_sub(1))
                .inspect_err(|e| {
                    log::error!("Failed to read frame {index}: {e}");
                })?;

            let mut descr = frame_to_description(&self.metadata, entry, None);

            if let Some(parent_entry) = entry.parent_index.and_then(|i| self.entry_index.get(i)) {
                descr.precursor = index_to_precursor(entry, &self.metadata, parent_entry);
            }

            let mut arrays = if !matches!(self.detail_level, DetailLevel::MetadataOnly) {
                if let Some(pasef) = entry.pasef_msms() {
                    log::trace!(
                        "Extracting {index} as PasefFrameMsMs with range {:?}",
                        pasef.scan_start..pasef.scan_end
                    );
                    let arrays =
                        FrameToArraysMapper::new(&frame, &self.calibration_models, &entry.frame)
                            .process_3d_slice(pasef.scan_start..pasef.scan_end);
                    Some(arrays)
                } else if let Some(dia_pasef) = entry.dia_window() {
                    log::trace!(
                        "Extracting {index} as DIAFrameMsMsWindow with range {:?}",
                        dia_pasef.scan_start..dia_pasef.scan_end
                    );
                    let arrays =
                        FrameToArraysMapper::new(&frame, &self.calibration_models, &entry.frame)
                            .process_3d_slice(dia_pasef.scan_start..dia_pasef.scan_end);
                    Some(arrays)
                } else {
                    Some(
                        FrameToArraysMapper::new(&frame, &self.calibration_models, &entry.frame)
                            .process_3d_slice(..),
                    )
                }
            } else {
                None
            };
            if self.export_models_as_params {
                let (mz_model, im_model) = self.calibration_parameters_for(descr.index);
                if let Some(a) = arrays.as_mut() {
                    a.params_of_entry(ArrayType::MZArray)
                        .or_default()
                        .push(mz_model);
                    a.params_of_entry(a.ion_mobility_type.clone())
                        .or_default()
                        .push(im_model);
                }
            }
            let frame = MultiLayerIonMobilityFrame::new(arrays, None, None, descr);
            Ok(Some(frame))
        } else {
            Ok(None)
        }
    }

    pub fn get_trace_reader(&self) -> Result<ChromatographyData, TimsRustError> {
        let path = self
            .metadata
            .path
            .parent()
            .ok_or_else(|| {
                TimsRustError::SpectrumReaderError(
                    timsrust::readers::SpectrumReaderError::SpectrumReaderFileError(
                        self.metadata.path.clone(),
                    ),
                )
            })?
            .join(super::sql::ChromatographyData::FILE_NAME);
        let handle = super::sql::ChromatographyData::new(&path).map_err(|e| {
            TimsRustError::MetadataReaderError(timsrust::readers::MetadataReaderError::SqlError(
                e.into(),
            ))
        })?;
        Ok(handle)
    }

    /// Borrow the underlying timsrust reader for uncalibrated TOF indices,
    /// integer intensities and scan offsets. Its zero-based positions refer
    /// to physical frames, not the window entries in this reader's index.
    pub fn raw_frame_reader(&self) -> &timsrust::readers::FrameReader {
        &self.frame_reader
    }

    /// Borrow the acquisition metadata used by the underlying timsrust reader.
    pub fn raw_metadata(&self) -> &timsrust::Metadata {
        &self.metadata
    }

    /// Get immutable access to the collection of calibration models for m/z and ion mobility
    pub fn calibration_models(&self) -> &CalibrationParameters {
        &self.calibration_models
    }

    /// Get mutable access to the collection of calibration models for m/z and ion mobility.
    /// Care *MUST* be taken when configuring these to be consistent with the inferred Bruker
    /// models' equations.
    pub fn calibration_models_mut(&mut self) -> &mut CalibrationParameters {
        &mut self.calibration_models
    }

    /// Enable or disable custom m/z recalibration models.
    ///
    /// If disabled, the basic quadratic model from [`timsrust`] is used.
    pub fn use_custom_mz_calibration(&mut self, flag: bool) {
        self.calibration_models.mz_enabled = flag;
    }

    /// Export the calibration models as parameters on the associated arrays and on the top-level [`IonMobilityFrameDescription`], or not.
    pub fn export_models_as_params(&self) -> bool {
        self.export_models_as_params
    }

    /// Set whether to export the calibration models as parameters on the associated arrays and on the top-level [`IonMobilityFrameDescription`], or not.
    pub fn set_export_models_as_params(&mut self, export_models_as_params: bool) {
        self.export_models_as_params = export_models_as_params;
    }
}

// Metadata construction routine
impl<C: FeatureLike<MZ, IonMobility>, D: FeatureLike<Mass, IonMobility> + KnownCharge>
    TDFFrameReaderType<C, D>
{
    fn build_file_description(&self, compute_checksums: bool) -> io::Result<FileDescription> {
        let mut descr = FileDescription::default();

        let (ms1_count, msn_count) = self.entry_index.iter().fold((0, 0), |(ms1, msn), entry| {
            if entry.ms_level() > 1 {
                (ms1, msn + 1)
            } else {
                (ms1 + 1, msn)
            }
        });

        if ms1_count > 0 {
            descr.contents.add_param(
                Param::builder()
                    .name("MS1 spectrum")
                    .curie(curie!(MS:1000579))
                    .build(),
            );
        }

        if msn_count > 0 {
            descr.contents.add_param(
                Param::builder()
                    .name("MSn spectrum")
                    .curie(curie!(MS:1000580))
                    .build(),
            );
        }

        let mut sf = SourceFile::from_path(&self.metadata.path)?;
        sf.file_format = Some(MassSpectrometerFileFormatTerm::BrukerTDF.into());
        sf.id_format = Some(NativeSpectrumIdentifierFormatTerm::BrukerTDFNativeIDFormat.into());
        if compute_checksums {
            sf.add_param(ControlledVocabulary::MS.param_val(
                1000569u32,
                "SHA-1",
                checksum_file(&self.metadata.path)?,
            ));
        }
        sf.id = self
            .metadata
            .path
            .file_name()
            .map(|s| s.to_string_lossy().to_string())
            .unwrap_or_else(|| "analysis_tdf".into());
        descr.source_files.push(sf);

        let tdf_bin = self.metadata.path.with_extension("tdf_bin");
        if tdf_bin.exists() {
            let mut sf = SourceFile::from_path(&tdf_bin)?;
            sf.file_format = Some(MassSpectrometerFileFormatTerm::BrukerTDF.into());
            sf.id_format = Some(NativeSpectrumIdentifierFormatTerm::BrukerTDFNativeIDFormat.into());
            if compute_checksums {
                sf.add_param(ControlledVocabulary::MS.param_val(
                    1000569u32,
                    "SHA-1",
                    checksum_file(&tdf_bin)?,
                ));
            }
            sf.id = tdf_bin
                .file_name()
                .map(|s| s.to_string_lossy().to_string())
                .unwrap_or_else(|| "analysis_tdf_bin".into());
            descr.source_files.push(sf);
        }

        Ok(descr)
    }

    fn build_software_from_metadata(&self, metadata: &HashMap<String, Value>) -> Vec<Software> {
        let mut sw_entries = Vec::new();

        let sdk = Software::new(
            "TIMS_SDK".into(),
            "*".into(),
            vec![
                SoftwareTerm::BrukerSoftware.into(),
                Param::new_key_value("software name", "timsrust"),
            ],
        );
        sw_entries.push(sdk);

        let acq_sw_name = metadata
            .get("AcquisitionSoftware")
            .map(|s| {
                let s = s.as_str();

                if s.contains("oTOFcontrol") {
                    SoftwareTerm::MicrOTOFcontrol
                } else if s.contains("HCT") {
                    SoftwareTerm::HCTcontrol
                } else {
                    SoftwareTerm::MicrOTOFcontrol
                }
                .to_param()
            });

        let acq_sw_vers = metadata
            .get("AcquisitionSoftwareVersion")
            .map(|v| v.to_string())
            .unwrap_or_else(|| "*".to_string());

        if let Some(acq_sw_name) = acq_sw_name {
            sw_entries.push(Software::new(
                "ACQ_SW".to_string(),
                acq_sw_vers,
                vec![acq_sw_name.into()],
            ));
        }

        sw_entries
    }

    fn build_instrument_configuration(
        &self,
        metadata: &HashMap<String, Value>,
    ) -> InstrumentConfiguration {
        let components = {
            let source = metadata
                .get("InstrumentSourceType")
                .into_iter()
                .flat_map(|s| s.to_i32())
                .map(|s| InstrumentSource::from(s as u8).to_component())
                .next()
                .unwrap_or_default();

            let mut components = Vec::new();
            components.push(source);

            let mut analyzer = Component {
                order: 2,
                component_type: ComponentType::Analyzer,
                ..Default::default()
            };
            analyzer.add_param(MassAnalyzerTerm::Quadrupole.into());
            components.push(analyzer);

            let mut analyzer = Component {
                component_type: ComponentType::Analyzer,
                order: 3,
                ..Default::default()
            };
            analyzer.add_param(MassAnalyzerTerm::TimeOfFlight.into());
            components.push(analyzer);

            let mut detector = Component {
                component_type: ComponentType::Detector,
                order: 4,
                ..Default::default()
            };
            detector.add_param(DetectorTypeTerm::MicrochannelPlateDetector.into());
            components.push(detector);

            detector = Component {
                component_type: ComponentType::Detector,
                order: 5,
                ..Default::default()
            };
            detector.add_param(DetectorTypeTerm::Photomultiplier.into());
            components.push(detector);

            components
        };
        let mut config = InstrumentConfiguration {
            components,
            id: 0,
            ..Default::default()
        };
        if let Some(serial) = metadata.get("InstrumentSerialNumber").cloned() {
            config.add_param(
                Param::builder()
                    .curie(curie!(MS:1000529))
                    .name("instrument serial number")
                    .value(serial)
                    .build(),
            );
        }
        if let Some(model) = metadata.get("InstrumentName").cloned() {
            let (name, curie) = match model.as_str().as_ref().trim() {
                "timsTOF Pro" => ("timsTOF Pro", curie!(MS:1003005)),
                "timsTOF fleX" => ("timsTOF fleX", curie!(MS:1003124)),
                "timsTOF Pro 2" => ("timsTOF Pro 2", curie!(MS:1003230)),
                "timsTOF SCP" => ("timsTOF SCP", curie!(MS:1003231)),
                "timsTOF Ultra" => ("timsTOF Ultra", curie!(MS:1003383)),
                "timsTOF fleX MALDI-2" => ("timsTOF fleX MALDI-2", curie!(MS:1003397)),
                "timsTOF HT" => ("timsTOF HT", curie!(MS:1003404)),
                "timsTOF Ultra 2" => ("timsTOF Ultra 2", curie!(MS:1003412)),
                "timsTOF" => ("timsTOF", curie!(MS:1003229)),
                _ => ("Bruker Daltonics timsTOF series", curie!(MS:1003123)),
            };
            config.add_param(ControlledVocabulary::MS.param(curie.accession, name));
        }
        config.software_reference = "ACQ_SW".into();
        config
    }

    fn build_ms_run(
        &self,
        metadata: &HashMap<String, Value>,
        file_description: &FileDescription,
    ) -> MassSpectrometryRun {
        let sf = file_description.source_files.first().unwrap();
        let run_id = self
            .metadata
            .path
            .parent()
            .map(|s| s.as_os_str().to_string_lossy().to_string());

        let start_time = metadata.get("AcquisitionDateTime").and_then(|s| {
            let s = s.as_str();
            s.parse()
                .inspect_err(|e| {
                    log::error!("Expected a dateTime value conforming to ISO 8601 standard: {e}");
                })
                .ok()
        });

        MassSpectrometryRun::new(run_id, None, Some(0), Some(sf.id.clone()), start_time)
    }

    fn build_sample(&self, metadata: &HashMap<String, Value>) -> Option<Sample> {
        metadata.get("SampleName").map(|name| {
            let name = name.to_string();
            let mut params = Vec::new();
            if let Some(analysis_id) = metadata.get("AnalysisId").cloned() {
                params.push(Param::new_key_value("TDF:AnalysisId", analysis_id))
            }
            Sample::new("SAMPLE_1".into(), Some(name), params)
        })
    }

    fn build_metadata(&mut self, compute_checksums: bool) -> io::Result<()> {
        let metadata = self.tdf_reader.metadata().map_err(io::Error::other)?;
        let file_description = self.build_file_description(compute_checksums)?;

        *self.file_metadata.softwares_mut() = self.build_software_from_metadata(&metadata);
        let ic = self.build_instrument_configuration(&metadata);
        self.file_metadata
            .instrument_configurations_mut()
            .insert(0, ic);
        let sample = self.build_sample(&metadata);
        self.file_metadata.samples_mut().extend(sample);
        let mut run = self.build_ms_run(&metadata, &file_description);
        self.file_metadata.run_description_mut().replace(&mut run);
        *self.file_metadata.file_description_mut() = file_description;
        self.file_metadata
            .set_spectrum_count_hint(Some(self.entry_index.len() as u64));
        Ok(())
    }
}

impl<C: FeatureLike<MZ, IonMobility>, D: FeatureLike<Mass, IonMobility> + KnownCharge>
    MSDataFileMetadata for TDFFrameReaderType<C, D>
{
    crate::delegate_impl_metadata_trait!(file_metadata);
}

impl<C: FeatureLike<MZ, IonMobility>, D: FeatureLike<Mass, IonMobility> + KnownCharge>
    ChromatogramSource for TDFFrameReaderType<C, D>
{
    fn get_chromatogram_by_id(&mut self, id: &str) -> Option<Chromatogram> {
        match id {
            "TIC" => Some(self.tic()),
            "BPC" => Some(self.bpc()),
            _ => None,
        }
    }

    fn get_chromatogram_by_index(&mut self, index: usize) -> Option<Chromatogram> {
        match index {
            0 => Some(self.tic()),
            1 => Some(self.bpc()),
            _ => None,
        }
    }

    fn count_chromatograms(&self) -> usize {
        2
    }
}

impl<C: FeatureLike<MZ, IonMobility>, D: FeatureLike<Mass, IonMobility> + KnownCharge> Iterator
    for TDFFrameReaderType<C, D>
{
    type Item = MultiLayerIonMobilityFrame<C, D>;

    fn next(&mut self) -> Option<Self::Item> {
        let frame = self.get(self.index);
        self.index += 1;
        frame.ok().unwrap_or_default()
    }

    fn nth(&mut self, n: usize) -> Option<Self::Item> {
        self.index += n;
        self.next()
    }
}

impl<C: FeatureLike<MZ, IonMobility>, D: FeatureLike<Mass, IonMobility> + KnownCharge>
    IonMobilityFrameSource<C, D, MultiLayerIonMobilityFrame<C, D>> for TDFFrameReaderType<C, D>
{
    fn reset(&mut self) {
        self.index = 0;
    }

    fn get_frame_by_id(&mut self, id: &str) -> Option<MultiLayerIonMobilityFrame<C, D>> {
        let offset = self.offset_index.get(id)?;
        self.get(offset as usize).ok().unwrap_or_default()
    }

    fn get_frame_by_index(&mut self, index: usize) -> Option<MultiLayerIonMobilityFrame<C, D>> {
        self.get(index).ok().unwrap_or_default()
    }

    fn get_frame_by_time(&mut self, time: f64) -> Option<MultiLayerIonMobilityFrame<C, D>> {
        self.index_by_time(time)
            .and_then(|e| self.get(e.index).ok().unwrap_or_default())
    }

    fn get_index(&self) -> &OffsetIndex {
        &self.offset_index
    }

    fn set_index(&mut self, index: OffsetIndex) {
        self.offset_index = index
    }

    fn detail_level(&self) -> &DetailLevel {
        &self.detail_level
    }

    fn set_detail_level(&mut self, detail_level: DetailLevel) {
        self.detail_level = detail_level;
    }
}

impl<C: FeatureLike<MZ, IonMobility>, D: FeatureLike<Mass, IonMobility> + KnownCharge> FusedIterator
    for TDFFrameReaderType<C, D>
{
}

impl<C: FeatureLike<MZ, IonMobility>, D: FeatureLike<Mass, IonMobility> + KnownCharge>
    RandomAccessIonMobilityFrameIterator<C, D, MultiLayerIonMobilityFrame<C, D>>
    for TDFFrameReaderType<C, D>
{
    fn start_from_id(&mut self, id: &str) -> Result<&mut Self, IonMobilityFrameAccessError> {
        match self.offset_index.index_of(id) {
            Some(i) => {
                self.index = i;
                Ok(self)
            }
            None => Err(IonMobilityFrameAccessError::FrameIdNotFound(id.into())),
        }
    }

    fn start_from_index(&mut self, index: usize) -> Result<&mut Self, IonMobilityFrameAccessError> {
        if index < self.offset_index.len() {
            self.index = index;
            Ok(self)
        } else {
            Err(IonMobilityFrameAccessError::FrameIndexNotFound(index))
        }
    }

    fn start_from_time(&mut self, time: f64) -> Result<&mut Self, IonMobilityFrameAccessError> {
        match self.index_by_time(time) {
            Some(entry) => {
                self.index = entry.index;
                Ok(self)
            }
            None => Err(IonMobilityFrameAccessError::FrameNotFound),
        }
    }
}

pub type TDFFrameReader =
    TDFFrameReaderType<Feature<MZ, IonMobility>, ChargedFeature<Mass, IonMobility>>;

/// A flat spectrum reader for Bruker TDF file format wrapping a [`TDFFrameReaderType`].
///
/// It can sum over ion mobility spectra, consolidating features into peaks. Enable this
/// behavior by [`Self::set_consolidate_peaks`] `true`. The granularity of the merging
/// in the m/z dimension is controlled by [`Self::peak_merging_tolerance`].
///
/// ### Centroid Peak Type `CP`
///
/// When [`Self::will_consolidate_peaks`] is `true`, ion mobility centroiding is done on top
/// of the on-instrument m/z centroiding, collapsing the ion mobility profiles to m/z-IM-intensity
/// points. These centroids are then used to populate the [`MultiLayerSpectrum::peaks`] peak list,
/// which otherwise is `None`.
///
/// The peak type `CP` must implement [`BuildFromArrayMap`], which lets them dynamically
/// convert from the arrays created by [`InverseReducedIonMobilityCentroidPeak`] when collapsing peaks.
/// `CP` is free to vary so long as they can be built from only:
///  - [`ArrayType::MZArray`]
///  - [`ArrayType::IntensityArray`]
///  - [`ArrayType::MeanInverseReducedIonMobilityArray`]
///
/// The peak may ignore the ion mobility array if the caller doesn't need it, but that will
/// lead to a loss of information. Naturally, the default value of `CP` is [`InverseReducedIonMobilityCentroidPeak`]
/// itself.
#[derive(Debug)]
pub struct TDFSpectrumReaderType<
    C: FeatureLike<MZ, IonMobility> = Feature<MZ, IonMobility>,
    D: FeatureLike<Mass, IonMobility> + KnownCharge = ChargedFeature<Mass, IonMobility>,
    CP: CentroidLike + BuildFromArrayMap = InverseReducedIonMobilityCentroidPeak,
    DP: DeconvolutedCentroidLike = InverseReducedIonMobilityDeconvolutedCentroidPeak,
> {
    frame_reader: TDFFrameReaderType<C, D>,
    peak_merging_tolerance: Tolerance,
    do_consolidate_peaks: bool,
    _cp: PhantomData<CP>,
    _dp: PhantomData<DP>,
}

impl<
        C: FeatureLike<MZ, IonMobility>,
        D: FeatureLike<Mass, IonMobility> + KnownCharge,
        CP: CentroidLike + BuildFromArrayMap,
        DP: DeconvolutedCentroidLike,
    > ArrayTypeDiscovery for TDFSpectrumReaderType<C, D, CP, DP>
{
    fn discover_spectrum_arrays(&mut self) -> Option<HashMap<(ArrayType, Unit), usize>> {
        self.frame_reader.discover_spectrum_arrays()
    }

    fn discover_chromatogram_arrays(&mut self) -> Option<HashMap<(ArrayType, Unit), usize>> {
        self.frame_reader.discover_chromatogram_arrays()
    }
}

impl<
        C: FeatureLike<MZ, IonMobility>,
        D: FeatureLike<Mass, IonMobility> + KnownCharge,
        CP: CentroidLike + BuildFromArrayMap,
        DP: DeconvolutedCentroidLike,
    > IntoIonMobilityFrameSource<CP, DP> for TDFSpectrumReaderType<C, D, CP, DP>
{
    type IonMobilityFrameSource<
        CF: FeatureLike<MZ, IonMobility>,
        DF: FeatureLike<Mass, IonMobility> + KnownCharge,
    > = TDFFrameReaderType<CF, DF>;

    fn try_into_frame_source<
        CF: FeatureLike<MZ, IonMobility>,
        DF: FeatureLike<Mass, IonMobility> + KnownCharge,
    >(
        self,
    ) -> Result<Self::IonMobilityFrameSource<CF, DF>, crate::io::IntoIonMobilityFrameSourceError>
    {
        let export_models_as_params = self.export_models_as_params();
        let view = self.into_frame_reader();
        Ok(TDFFrameReaderType {
            tdf_reader: view.tdf_reader,
            metadata: view.metadata,
            frame_reader: view.frame_reader,
            entry_index: view.entry_index,
            window_group_index: view.window_group_index,
            prm_group_index: view.prm_group_index,
            index: view.index,
            calibration_models: view.calibration_models,
            offset_index: view.offset_index,
            file_metadata: view.file_metadata,
            detail_level: view.detail_level,
            acquisition_modes: view.acquisition_modes,
            _c: PhantomData,
            _d: PhantomData,
            export_models_as_params,
        })
    }
}

impl<
        C: FeatureLike<MZ, IonMobility>,
        D: FeatureLike<Mass, IonMobility> + KnownCharge,
        CP: CentroidLike + BuildFromArrayMap,
        DP: DeconvolutedCentroidLike,
    > RandomAccessSpectrumIterator<CP, DP, MultiLayerSpectrum<CP, DP>>
    for TDFSpectrumReaderType<C, D, CP, DP>
{
    fn start_from_id(&mut self, id: &str) -> Result<&mut Self, SpectrumAccessError> {
        self.frame_reader
            .start_from_id(id)
            .map_err(SpectrumAccessError::from)?;
        Ok(self)
    }

    fn start_from_index(&mut self, index: usize) -> Result<&mut Self, SpectrumAccessError> {
        self.frame_reader
            .start_from_index(index)
            .map_err(SpectrumAccessError::from)?;
        Ok(self)
    }

    fn start_from_time(&mut self, time: f64) -> Result<&mut Self, SpectrumAccessError> {
        self.frame_reader
            .start_from_time(time)
            .map_err(SpectrumAccessError::from)?;
        Ok(self)
    }
}

impl<
        C: FeatureLike<MZ, IonMobility>,
        D: FeatureLike<Mass, IonMobility> + KnownCharge,
        CP: CentroidLike + BuildFromArrayMap,
        DP: DeconvolutedCentroidLike,
    > SpectrumSource<CP, DP> for TDFSpectrumReaderType<C, D, CP, DP>
{
    fn reset(&mut self) {
        self.frame_reader.reset();
    }

    fn get_spectrum_by_id(&mut self, id: &str) -> Option<MultiLayerSpectrum<CP, DP>> {
        self.frame_reader.get_frame_by_id(id).map(|f| {
            self.frame_reader.frame_to_spectrum(
                f,
                self.peak_merging_tolerance,
                self.do_consolidate_peaks,
            )
        })
    }

    fn get_spectrum_by_index(&mut self, index: usize) -> Option<MultiLayerSpectrum<CP, DP>> {
        self.frame_reader.get_frame_by_index(index).map(|f| {
            self.frame_reader.frame_to_spectrum(
                f,
                self.peak_merging_tolerance,
                self.do_consolidate_peaks,
            )
        })
    }

    fn get_spectrum_by_time(&mut self, time: f64) -> Option<MultiLayerSpectrum<CP, DP>> {
        self.frame_reader.get_frame_by_time(time).map(|f| {
            self.frame_reader.frame_to_spectrum(
                f,
                self.peak_merging_tolerance,
                self.do_consolidate_peaks,
            )
        })
    }

    fn get_index(&self) -> &OffsetIndex {
        self.frame_reader.get_index()
    }

    fn set_index(&mut self, index: OffsetIndex) {
        self.frame_reader.set_index(index);
    }

    fn detail_level(&self) -> &DetailLevel {
        &self.frame_reader.detail_level
    }

    fn set_detail_level(&mut self, detail_level: DetailLevel) {
        self.frame_reader.set_detail_level(detail_level);
    }
}

impl<
        C: FeatureLike<MZ, IonMobility>,
        D: FeatureLike<Mass, IonMobility> + KnownCharge,
        CP: CentroidLike + BuildFromArrayMap,
        DP: DeconvolutedCentroidLike,
    > Iterator for TDFSpectrumReaderType<C, D, CP, DP>
{
    type Item = MultiLayerSpectrum<CP, DP>;

    fn next(&mut self) -> Option<Self::Item> {
        self.frame_reader.next().map(|f| {
            self.frame_reader.frame_to_spectrum(
                f,
                self.peak_merging_tolerance,
                self.do_consolidate_peaks,
            )
        })
    }

    fn nth(&mut self, n: usize) -> Option<Self::Item> {
        self.frame_reader.nth(n).map(|f| {
            self.frame_reader.frame_to_spectrum(
                f,
                self.peak_merging_tolerance,
                self.do_consolidate_peaks,
            )
        })
    }
}

impl<
        C: FeatureLike<MZ, IonMobility>,
        D: FeatureLike<Mass, IonMobility> + KnownCharge,
        CP: CentroidLike + BuildFromArrayMap,
        DP: DeconvolutedCentroidLike,
    > FusedIterator for TDFSpectrumReaderType<C, D, CP, DP>
{
}

impl<
        C: FeatureLike<MZ, IonMobility>,
        D: FeatureLike<Mass, IonMobility> + KnownCharge,
        CP: CentroidLike + BuildFromArrayMap,
        DP: DeconvolutedCentroidLike,
    > MSDataFileMetadata for TDFSpectrumReaderType<C, D, CP, DP>
{
    crate::delegate_impl_metadata_trait!(frame_reader);
}

impl<
        C: FeatureLike<MZ, IonMobility>,
        D: FeatureLike<Mass, IonMobility> + KnownCharge,
        CP: CentroidLike + BuildFromArrayMap,
        DP: DeconvolutedCentroidLike,
    > ChromatogramSource for TDFSpectrumReaderType<C, D, CP, DP>
{
    fn get_chromatogram_by_id(&mut self, id: &str) -> Option<Chromatogram> {
        self.frame_reader.get_chromatogram_by_id(id)
    }

    fn get_chromatogram_by_index(&mut self, index: usize) -> Option<Chromatogram> {
        self.frame_reader.get_chromatogram_by_index(index)
    }

    fn count_chromatograms(&self) -> usize {
        self.frame_reader.count_chromatograms()
    }
}

impl<
        C: FeatureLike<MZ, IonMobility>,
        D: FeatureLike<Mass, IonMobility> + KnownCharge,
        CP: CentroidLike + BuildFromArrayMap,
        DP: DeconvolutedCentroidLike,
    > TDFSpectrumReaderType<C, D, CP, DP>
{
    pub fn new<P: AsRef<Path>>(path: P) -> Result<Self, TimsRustError> {
        Self::new_with_peak_merging_tolerance(path, PEAK_MERGE_TOLERANCE, false)
    }

    /// Open a TDF directory with the default peak merging settings and choose
    /// whether to compute source file SHA-1 checksums.
    ///
    /// See [`TDFFrameReaderType::new_with_checksums`] for details.
    pub fn new_with_checksums<P: AsRef<Path>>(
        path: P,
        compute_checksums: bool,
    ) -> Result<Self, TimsRustError> {
        TDFFrameReaderType::<C, D>::new_with_checksums(path, compute_checksums)
            .map(|reader| reader.into_spectrum_reader())
    }

    pub fn new_with_peak_merging_tolerance<P: AsRef<Path>>(
        path: P,
        peak_merging_tolerance: Tolerance,
        do_consolidate_peaks: bool,
    ) -> Result<Self, TimsRustError> {
        TDFFrameReaderType::<C, D>::new(path).map(|s| Self {
            frame_reader: s,
            peak_merging_tolerance,
            do_consolidate_peaks,
            _cp: PhantomData,
            _dp: PhantomData,
        })
    }

    pub fn new_with_detail_level<P: AsRef<Path>>(
        path: P,
        peak_merging_tolerance: Option<Tolerance>,
        do_consolidate_peaks: bool,
        detail_level: DetailLevel,
    ) -> Result<Self, TimsRustError> {
        TDFFrameReaderType::<C, D>::new(path).map(|mut s| {
            s.detail_level = detail_level;
            Self {
                frame_reader: s,
                peak_merging_tolerance: peak_merging_tolerance.unwrap_or(PEAK_MERGE_TOLERANCE),
                do_consolidate_peaks,
                _cp: PhantomData,
                _dp: PhantomData,
            }
        })
    }

    /// Get immutable access to the collection of calibration models for m/z and ion mobility
    pub fn calibration_models(&self) -> &CalibrationParameters {
        self.frame_reader.calibration_models()
    }

    /// Get mutable access to the collection of calibration models for m/z and ion mobility.
    /// Care *MUST* be taken when configuring these to be consistent with the inferred Bruker
    /// models' equations.
    pub fn calibration_models_mut(&mut self) -> &mut CalibrationParameters {
        self.frame_reader.calibration_models_mut()
    }

    /// Enable or disable custom m/z recalibration models.
    ///
    /// If disabled, the basic quadratic model from [`timsrust`] is used.
    pub fn use_custom_mz_calibration(&mut self, flag: bool) {
        self.calibration_models_mut().mz_enabled = flag;
    }

    /// Export the calibration models as parameters on the associated arrays and on the top-level [`IonMobilityFrameDescription`], or not.
    pub fn export_models_as_params(&self) -> bool {
        self.frame_reader.export_models_as_params()
    }

    /// Set whether to export the calibration models as parameters on the associated arrays and on the top-level [`IonMobilityFrameDescription`], or not.
    pub fn set_export_models_as_params(&mut self, export_models_as_params: bool) {
        self.frame_reader
            .set_export_models_as_params(export_models_as_params);
    }

    /// The number of spectra available
    pub fn len(&self) -> usize {
        self.frame_reader.len()
    }

    pub fn is_empty(&self) -> bool {
        self.frame_reader.is_empty()
    }

    /// Merge peaks in the ion mobility dimension. This will be done automatically
    /// if [`Self::will_consolidate_peaks`] returns true.
    ///
    /// This modifies the spectrum in-place.
    ///
    /// # See Also
    /// - [`Self::will_consolidate_peaks`]
    /// - [`Self::set_consolidate_peaks`]
    pub fn consolidate_peaks(
        &self,
        spectrum: &mut MultiLayerSpectrum<CP, DP>,
    ) -> Result<(), ArrayRetrievalError>
    where
        CP: From<IonMobilityAwareCentroidPeak>,
    {
        if let Some(arrays) = spectrum.arrays.as_ref() {
            let arrays = BinaryArrayMap3D::stack(arrays)?;
            spectrum.peaks = Some(consolidate_peaks(
                &arrays,
                &(0..arrays.ion_mobility_dimension.len() as u32),
                &self.frame_reader.metadata,
                self.peak_merging_tolerance,
            )?);
        };

        Ok(())
    }

    /// Retrieve a spectrum by index
    pub fn get(&self, index: usize) -> Result<Option<MultiLayerSpectrum<CP, DP>>, TimsRustError>
    where
        CP: From<IonMobilityAwareCentroidPeak>,
    {
        self.frame_reader.get(index).map(|f| {
            f.map(|f| {
                self.frame_reader.frame_to_spectrum(
                    f,
                    self.peak_merging_tolerance,
                    self.do_consolidate_peaks,
                )
            })
        })
    }

    /// Consume this [`TDFSpectrumReaderType`] to produce a new [`TDFSpectrumReaderType`] with
    /// a different set of peak types.
    ///
    /// The new reader will preserve the values of [`Self::will_consolidate_peaks`] and
    /// [`Self::peak_merging_tolerance`]
    pub fn change_peak_types<
        CP2: CentroidLike + BuildFromArrayMap,
        DP2: DeconvolutedCentroidLike,
    >(
        self,
    ) -> TDFSpectrumReaderType<C, D, CP2, DP2> {
        let do_consolidate = self.do_consolidate_peaks;
        let merging_tolerance = self.peak_merging_tolerance;
        self.into_inner()
            .into_spectrum_reader_with_peak_merging_tolerance::<CP2, DP2>(
                merging_tolerance,
                do_consolidate,
            )
    }

    pub fn reinterpret<CP2: CentroidLike + BuildFromArrayMap, DP2: DeconvolutedCentroidLike>(
        self,
    ) -> Result<TDFSpectrumReaderType<C, D, CP2, DP2>, ReinterpretPeakTypesError> {
        Ok(self.change_peak_types())
    }

    /// Consume the spectrum reader, retrieving the underlying [`TDFFrameReaderType`]
    pub fn into_inner(self) -> TDFFrameReaderType<C, D> {
        self.frame_reader
    }

    /// Retrieving a mutable reference the underlying [`TDFFrameReaderType`]
    pub fn frame_reader(&mut self) -> &mut TDFFrameReaderType<C, D> {
        &mut self.frame_reader
    }

    /// Consume the spectrum reader, retrieving the underlying [`TDFFrameReaderType`]
    ///
    /// # See also
    /// An alias of [`TDFSpectrumReaderType::into_inner`]
    pub fn into_frame_reader(self) -> TDFFrameReaderType<C, D> {
        self.into_inner()
    }

    /// Get the error tolerance margin for consolidating peaks over the
    /// ion mobility dimension.
    pub fn peak_merging_tolerance(&self) -> Tolerance {
        self.peak_merging_tolerance
    }

    /// Get a mutable reference to the error tolerance margin for consolidating
    /// peaks over the ion mobility dimension.
    pub fn peak_merging_tolerance_mut(&mut self) -> &mut Tolerance {
        &mut self.peak_merging_tolerance
    }

    pub fn get_trace_reader(&self) -> Result<ChromatographyData, TimsRustError> {
        self.frame_reader.get_trace_reader()
    }

    /// Indicate whether or not to remove the ion mobility dimension from the peak list and merge
    /// m/z values at adjacent ion mobilities. This is a form of ion mobility centroiding.
    pub fn will_consolidate_peaks(&self) -> bool {
        self.do_consolidate_peaks
    }

    /// Set whether or not to remove the ion mobility dimension from the peak list and merge
    /// m/z values at adjacent ion mobilities. This is a form of ion mobility centroiding.
    pub fn set_consolidate_peaks(&mut self, do_consolidate_peaks: bool) {
        self.do_consolidate_peaks = do_consolidate_peaks;
    }

    /// See [`TDFFrameReaderType::calibration_models_for`]
    pub fn calibration_models_for(
        &self,
        index: usize,
    ) -> (MzCalibrationModel, TimsCalibrationModel) {
        self.frame_reader.calibration_models_for(index)
    }

    /// See [`TDFFrameReaderType::calibration_parameters_for`]
    pub fn calibration_parameters_for(&self, index: usize) -> (Param, Param) {
        self.frame_reader.calibration_parameters_for(index)
    }
}

pub type TDFSpectrumReader = TDFSpectrumReaderType<
    Feature<MZ, IonMobility>,
    ChargedFeature<Mass, IonMobility>,
    InverseReducedIonMobilityCentroidPeak,
    InverseReducedIonMobilityDeconvolutedCentroidPeak,
>;

fn index_to_precursor(
    index_entry: &IndexEntry,
    metadata: &Metadata,
    parent_entry: &IndexEntry,
) -> Vec<Precursor> {
    if let Some(prec) = index_entry.precursor() {
        let mut ion = SelectedIon {
            mz: prec.mz,
            intensity: prec.intensity as f32,
            charge: if prec.charge != 0 {
                Some(prec.charge)
            } else {
                None
            },
            ..Default::default()
        };

        let im = metadata.im_converter.convert(prec.scan_average);

        let p = inverse_reduce_ion_mobility_param(im);
        ion.add_param(p);
        let mut act = Activation::default();
        let mut isolation = IsolationWindow::default();
        if let Some(pasef) = index_entry.pasef_msms() {
            act.set_energy(pasef.collision_energy as f32);
            act.methods_mut().push(CollisionInducedDissociation);

            let iso_width = pasef.isolation_width / 2.0;
            isolation = IsolationWindow::around(pasef.isolation_mz as f32, iso_width as f32);
            *isolation.unit_mut() = Unit::MZ;
        } else if let Some(pasef) = index_entry.dia_window() {
            act.set_energy(pasef.collision_energy);
            act.methods_mut().push(CollisionInducedDissociation);

            let iso_width = pasef.isolation_width / 2.0;
            isolation = IsolationWindow::around(pasef.isolation_mz as f32, iso_width as f32);
            *isolation.unit_mut() = Unit::MZ;
        }

        let mut mz_prec = Precursor::default();
        mz_prec.add_ion(ion);
        mz_prec.activation = act;
        mz_prec.isolation_window = isolation;
        mz_prec.precursor_id = Some(parent_entry.format_native_id());
        vec![mz_prec]
    } else if let Some(dia_window) = index_entry.dia_window() {
        let mut ion = SelectedIon {
            mz: dia_window.isolation_mz,
            intensity: 0.0,
            charge: None,
            ..Default::default()
        };
        let im = metadata
            .im_converter
            .convert((dia_window.scan_end + dia_window.scan_start) as f64 / 2.0);

        let p = inverse_reduce_ion_mobility_param(im);
        ion.add_param(p);
        let mut act = Activation::default();
        act.set_energy(dia_window.collision_energy);
        act.methods_mut().push(CollisionInducedDissociation);

        let iso_width = dia_window.isolation_width / 2.0;
        let isolation = IsolationWindow::around(dia_window.isolation_mz as f32, iso_width as f32);
        let mut mz_prec = Precursor::default();
        mz_prec.add_ion(ion);
        mz_prec.activation = act;
        mz_prec.isolation_window = isolation;
        mz_prec.precursor_id = Some(parent_entry.format_native_id());
        vec![mz_prec]
    } else if let Some((prm_info, target)) = index_entry.prm_pasef() {
        let mut ion = SelectedIon {
            mz: target.monoisotopic_mz,
            intensity: 0.0,
            charge: if target.charge != 0 {
                Some(target.charge)
            } else {
                None
            },
            ..Default::default()
        };

        let im = target.one_over_k0;
        let p = inverse_reduce_ion_mobility_param(im);
        ion.add_param(p);

        let mut act = Activation::default();
        act.set_energy(prm_info.collision_energy as f32);
        act.methods_mut().push(CollisionInducedDissociation);

        let iso_width = prm_info.isolation_width / 2.0;
        let mut isolation = IsolationWindow::around(prm_info.isolation_mz as f32, iso_width as f32);
        *isolation.unit_mut() = Unit::MZ;
        let mut mz_prec = Precursor::default();
        mz_prec.add_ion(ion);
        mz_prec.activation = act;
        mz_prec.isolation_window = isolation;
        mz_prec.precursor_id = Some(parent_entry.format_native_id());
        vec![mz_prec]
    } else {
        Vec::new()
    }
}

fn frame_to_description(
    metadata: &Metadata,
    index_entry: &IndexEntry,
    frame_slice: Option<Range<u32>>,
) -> IonMobilityFrameDescription {
    let mut descr = IonMobilityFrameDescription {
        id: index_entry.format_native_id(),
        index: index_entry.index,
        ms_level: index_entry.ms_level(),
        signal_continuity: SignalContinuity::Centroid,
        polarity: index_entry.frame.polarity,
        ..Default::default()
    };

    descr.add_param(
        Param::builder()
            .name("total ion current")
            .curie(curie!(MS:1000285))
            .value(index_entry.frame.summed_intensities)
            .build(),
    );
    descr.add_param(
        Param::builder()
            .name("base peak intensity")
            .curie(curie!(MS:1000505))
            .value(index_entry.frame.max_intensity)
            .build(),
    );

    let mut scan = ScanEvent::new(
        index_entry.frame.time / 60.0,
        index_entry.frame.accumulation_time,
        vec![ScanWindow {
            lower_bound: metadata.lower_mz as f32,
            upper_bound: metadata.upper_mz as f32,
        }],
        0,
        None,
    );

    if let Some(scan_range) = frame_slice.as_ref() {
        let im = (metadata.im_converter.convert(scan_range.start)
            + metadata.im_converter.convert(scan_range.end))
            / 2.0;
        let p = inverse_reduce_ion_mobility_param(im);
        scan.add_param(p);
    }

    if let Some(pasef) = index_entry.pasef_msms() {
        let im_low = metadata.im_converter.convert(pasef.scan_start as u32);
        let im_high = metadata.im_converter.convert(pasef.scan_end as u32);

        descr.add_param(
            MS.const_param(
                "lowest observed ion mobility",
                mzdata_param::ValueRef::Float(im_low),
                1003437,
                Unit::VoltSecondPerSquareCentimeter,
            )
            .into(),
        );
        descr.add_param(
            MS.const_param(
                "highest observed ion mobility",
                mzdata_param::ValueRef::Float(im_high),
                1003438,
                Unit::VoltSecondPerSquareCentimeter,
            )
            .into(),
        );

        if frame_slice.is_none() {
            scan.add_param(inverse_reduce_ion_mobility_param((im_low + im_high) / 2.0));
        }
    }

    if let Some(pasef) = index_entry.dia_window() {
        let im_low = metadata.im_converter.convert(pasef.scan_start as u32);
        let im_high = metadata.im_converter.convert(pasef.scan_end as u32);

        descr.add_param(
            MS.const_param(
                "lowest observed ion mobility",
                mzdata_param::ValueRef::Float(im_low),
                1003437,
                Unit::VoltSecondPerSquareCentimeter,
            )
            .into(),
        );

        descr.add_param(
            MS.const_param(
                "highest observed ion mobility",
                mzdata_param::ValueRef::Float(im_high),
                1003438,
                Unit::VoltSecondPerSquareCentimeter,
            )
            .into(),
        );

        scan.add_param(
            Param::builder()
                .name("window group")
                .value(Value::Int(pasef.window_group as i64))
                .build(),
        );

        if frame_slice.is_none() {
            scan.add_param(inverse_reduce_ion_mobility_param((im_low + im_high) / 2.0));
        }
    }

    if let Some((pasef, _target)) = index_entry.prm_pasef() {
        let im_low = metadata.im_converter.convert(pasef.scan_start as u32);
        let im_high = metadata.im_converter.convert(pasef.scan_end as u32);

        descr.add_param(
            MS.const_param(
                "lowest observed ion mobility",
                mzdata_param::ValueRef::Float(im_low),
                1003437,
                Unit::VoltSecondPerSquareCentimeter,
            )
            .into(),
        );

        descr.add_param(
            MS.const_param(
                "highest observed ion mobility",
                mzdata_param::ValueRef::Float(im_high),
                1003438,
                Unit::VoltSecondPerSquareCentimeter,
            )
            .into(),
        );

        if frame_slice.is_none() {
            scan.add_param(inverse_reduce_ion_mobility_param((im_low + im_high) / 2.0));
        }
    }

    *descr.acquisition.first_scan_mut().unwrap() = scan;
    descr.acquisition.combination = ScanCombination::Sum;
    descr
}

impl<
        C: FeatureLike<MZ, IonMobility>,
        D: FeatureLike<Mass, IonMobility> + KnownCharge,
        CP: CentroidLike + BuildFromArrayMap,
        DP: DeconvolutedCentroidLike,
    > MZFileReader<CP, DP, MultiLayerSpectrum<CP, DP>> for TDFSpectrumReaderType<C, D, CP, DP>
{
    fn construct_index_from_stream(&mut self) -> u64 {
        self.frame_reader.entry_index.len() as u64
    }

    /// The underlying Bruker library requires an explicit file system path to the `.d` directory
    /// and as such this method always fails.
    ///
    /// [`open_path`](Self::open_path) works as normal.
    #[allow(unused)]
    fn open_file(source: std::fs::File) -> io::Result<Self> {
        Err(io::Error::new(
            io::ErrorKind::Unsupported,
            "Cannot read a TDF dataset from an open file handle, only from a directory path",
        ))
    }

    fn open_path<P>(path: P) -> io::Result<Self>
    where
        P: Into<std::path::PathBuf> + Clone,
    {
        let frame_reader = TDFFrameReaderType::new(path.into())
            .map_err(|e| io::Error::new(io::ErrorKind::Other, e))?;

        let spectrum_reader = frame_reader.into_spectrum_reader();
        Ok(spectrum_reader)
    }
}

/// Test if a file system path is a TDF directory
///
/// This will first probe the directory for the required
/// files, and only after verifying the files exist, attempt
/// to test the SQL schema.
pub fn is_tdf<P: AsRef<Path>>(path: P) -> bool {
    let path = path.as_ref();

    if !path.extension().map(|e| e == "d").unwrap_or_default() {
        return false;
    }

    if !path.exists() {
        return false;
    }

    let tdf_path = path.join("analysis.tdf");

    if !tdf_path.exists() {
        return false;
    }

    if !path.join("analysis.tdf_bin").exists() {
        return false;
    }

    if MetadataReader::new(tdf_path).is_err() {
        return false;
    }
    true
}

#[cfg(test)]
mod test {
    use crate::MZReader;

    use super::*;

    const TDF_PATH: &str = "test/data/diaPASEF.d";

    #[test]
    fn test_source_file_checksums() {
        let enabled = TDFFrameReader::new_with_checksums(TDF_PATH, true).unwrap();
        let disabled = TDFFrameReader::new_with_checksums(TDF_PATH, false).unwrap();
        let mut description = enabled.file_description().clone();
        assert_eq!(description.source_files.len(), 2);
        for (source, name) in description
            .source_files
            .iter_mut()
            .zip(["analysis.tdf", "analysis.tdf_bin"])
        {
            assert_eq!(source.name, name);
            let sha1 = source.remove_param_by_curie(&curie!(MS:1000569)).unwrap();
            let expected = checksum_file(&Path::new(TDF_PATH).join(name)).unwrap();
            assert_eq!(sha1.value.to_string(), expected);
        }
        assert_eq!(&description, disabled.file_description());

        let default = if cfg!(debug_assertions) {
            &disabled
        } else {
            &enabled
        };
        assert_eq!(
            TDFFrameReader::new(TDF_PATH).unwrap().file_description(),
            default.file_description()
        );
        assert_eq!(
            TDFSpectrumReader::new(TDF_PATH).unwrap().file_description(),
            default.file_description()
        );
    }

    #[test]
    fn test_spectrum_reader_checksum_modes() {
        let mut enabled = TDFSpectrumReader::new_with_checksums(TDF_PATH, true).unwrap();
        let mut disabled = TDFSpectrumReader::new_with_checksums(TDF_PATH, false).unwrap();
        for (reader, compute_checksums) in [(&mut enabled, true), (&mut disabled, false)] {
            let frames = TDFFrameReader::new_with_checksums(TDF_PATH, compute_checksums).unwrap();
            assert_eq!(reader.file_description(), frames.file_description());
            assert_eq!(reader.len(), 9);
            assert_eq!(reader.next().unwrap().index(), 0);
        }
        let a = enabled.frame_reader().raw_frame_reader().get(1).unwrap();
        let b = disabled.frame_reader().raw_frame_reader().get(1).unwrap();
        assert_eq!(a.scan_offsets, b.scan_offsets);
        assert_eq!(a.tof_indices, b.tof_indices);
        assert_eq!(a.intensities, b.intensities);
    }

    #[test]
    fn test_tdf_spectrum() -> io::Result<()> {
        let mut reader = TDFSpectrumReader::open_path("test/data/diaPASEF.d")?;
        reader.set_consolidate_peaks(true);
        assert_eq!(reader.len(), 9);
        let s = reader.get_spectrum_by_index(0).unwrap();
        assert!(s.peaks.is_some());
        assert_eq!(s.signal_continuity(), SignalContinuity::Centroid);
        assert_eq!(s.ms_level(), 1);
        Ok(())
    }

    #[test]
    fn test_tdf_frame_parity() -> io::Result<()> {
        let mut reader = TDFFrameReader::new("test/data/diaPASEF.d")
            .map_err(|e| io::Error::new(io::ErrorKind::Other, e))?;
        let mut ref_reader = MZReader::open_path("test/data/diaPASEF.mzML")?
            .into_frame_source::<Feature<MZ, IonMobility>, ChargedFeature<Mass, IonMobility>>();

        for (frame, ref_frame) in reader.iter().zip(ref_reader.iter()) {
            let arrays = frame.raw_arrays().unwrap().unstack().unwrap();
            let ref_arrays = ref_frame.raw_arrays().unwrap().unstack().unwrap();

            let arrays_3d = frame.raw_arrays().unwrap();
            let ref_arrays_3d = ref_frame.raw_arrays().unwrap();

            let it_arrays_3d_im = arrays_3d
                .iter()
                .enumerate()
                .filter(|(_, (_, v))| v.mzs().map(|v| v.len()).unwrap_or_default() > 0)
                .map(|(i, (a, _))| (i, a));
            let it_arrays_3d_im_ref = ref_arrays_3d
                .iter()
                .enumerate()
                .filter(|(_, (_, v))| v.mzs().map(|v| v.len()).unwrap_or_default() > 0)
                .map(|(i, (a, _))| (i, a));

            for (_i, ((ai, a), (bi, b))) in it_arrays_3d_im.zip(it_arrays_3d_im_ref).enumerate() {
                let e = (a - b).abs();
                let arrays_at = &arrays_3d.arrays[ai];
                let ref_arrays_at = &ref_arrays_3d.arrays[bi];
                // eprintln!("ion mobility axis {a} - {b} = {e} at index {i} ({ai} with {:?} vs {bi} {:?})", arrays_at.mzs(), ref_arrays_at.mzs());
                assert_eq!(
                    arrays_at.mzs().map(|v| v.len()).unwrap_or_default(),
                    ref_arrays_at.mzs().map(|v| v.len()).unwrap_or_default()
                );
                // Track that the interpolation error is
                assert!(e < 1.0);
                // assert!(e < 1.5e-3, "ion mobility axis {a} - {b} = {e} at index {i} ({ai} with {:?} vs {bi} {:?})", arrays_at.mzs(), ref_arrays_at.mzs())
                let mzs_at = arrays_at.mzs().unwrap();
                let ref_mzs = ref_arrays_at.mzs().unwrap();
                let mut acc = 0.0;
                for (j, (ma, mb)) in mzs_at
                    .iter()
                    .copied()
                    .zip(ref_mzs.iter().copied())
                    .enumerate()
                {
                    let e = (ma - mb).abs();
                    assert!(
                        e < 0.1,
                        "{ma} - {mb} err {e} too large at position {j} in slot {_i}"
                    );
                    acc += e;
                }
                acc /= mzs_at.len() as f64;
                assert!(acc < 0.1);
            }

            let (im, _) = arrays.ion_mobility().unwrap();
            let (im_ref, _) = ref_arrays.ion_mobility().unwrap();
            assert_eq!(im.len(), im_ref.len());
            // for (i, (a, b)) in im.iter().zip(im_ref.iter()).enumerate() {
            //     let e = (a - b).abs();
            //     assert!(e < 1e-3, "ion mobility point {a} - {b} = {e} at index {i}")
            // }
        }
        Ok(())
    }

    #[test_log::test]
    fn test_tdf_frame() -> io::Result<()> {
        let mut reader = TDFFrameReader::new("test/data/diaPASEF.d")
            .map_err(|e| io::Error::new(io::ErrorKind::Other, e))?;

        reader.set_export_models_as_params(true);

        assert_eq!(reader.calibration_models.mz.len(), 2);
        assert_eq!(reader.calibration_models.tims.len(), 1);

        let s = reader.get_frame_by_index(0).unwrap();
        assert!(s.features.is_none());
        assert_eq!(s.signal_continuity(), SignalContinuity::Centroid);
        assert_eq!(s.ms_level(), 1);

        assert_eq!(
            s.raw_arrays()
                .unwrap()
                .params_of(&ArrayType::MZArray)
                .unwrap()
                .len(),
            1
        );
        assert_eq!(
            s.raw_arrays()
                .unwrap()
                .params_of(&ArrayType::MeanInverseReducedIonMobilityArray)
                .unwrap()
                .len(),
            1
        );

        let s = reader.get_frame_by_index(1).unwrap();
        assert!(s.features.is_none());
        assert_eq!(s.signal_continuity(), SignalContinuity::Centroid);
        assert_eq!(s.ms_level(), 2);

        // SQL: "SELECT NumPeaks FROM Frames;"
        let mut expected_peak_counts = vec![205921usize, 9365, 10566, 10908, 54771];
        let original_peak_counts = expected_peak_counts.clone();

        for frame in reader.iter() {
            let frame_idx = frame
                .id()
                .split(" ")
                .skip(1)
                .next()
                .unwrap()
                .split_once("=")
                .unwrap()
                .1
                .parse::<usize>()
                .unwrap()
                - 1;

            let vals = frame.raw_arrays().unwrap();
            let vals_flat = vals.unstack().unwrap();
            let n_flat = vals_flat.mzs().unwrap().len();
            let n_stacked = vals
                .arrays
                .iter()
                .map(|v| v.mzs().map(|v| v.len()).unwrap_or_default())
                .sum::<usize>();
            assert_eq!(n_flat, n_stacked);

            // Assumes non-overlapping PASEF frames
            assert!(
                n_flat <= expected_peak_counts[frame_idx],
                "Failed to count peaks properly: {} peaks out of {} remaining, claiming {n_flat} more",
                expected_peak_counts[frame_idx], original_peak_counts[frame_idx]
            );
            expected_peak_counts[frame_idx] = expected_peak_counts[frame_idx] - n_flat;
        }
        Ok(())
    }
}
