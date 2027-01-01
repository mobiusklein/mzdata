use std::{
    collections::HashMap,
    convert::TryInto,
    fs,
    io::{self, BufReader, Read, Seek, SeekFrom},
    marker::PhantomData,
    mem,
    ops::{Deref, DerefMut},
};

use encoding_rs::mem::decode_latin1;
use log::{debug, trace, warn};

use mzdata_param::curie;
use mzdata_spectrum::{ActivationBuilder, IsolationWindowBuilder};
use mzpeaks::{CentroidLike, CentroidPeak, DeconvolutedPeak};
use quick_xml::{
    errors::IllFormedError,
    escape::escape,
    events::{BytesEnd, BytesStart, BytesText, Event},
    Error as XMLError, Reader, XmlVersion,
};
use thiserror::Error;

use crate::{
    io::{
        mzml::reading_shared::{is_empty_element, tag_to_state, ArrayTypesCollector},
        traits::{ArrayTypeDiscovery, ReinterpretPeakTypesError},
        utils::DetailLevel,
        Generic3DIonMobilityFrameSource, IntoIonMobilityFrameSource,
    },
    meta::{
        DataProcessing, FileDescription, InstrumentConfiguration, MSDataFileMetadata,
        MassSpectrometryRun, Sample, ScanSettings, Software,
    },
    params::{Param, ParamList, Unit},
    prelude::{ParamLike, *},
    spectrum::{
        bindata::{
            ArrayType, BinaryArrayMap, BinaryCompressionType, BinaryDataArrayType,
            BuildArrayMapFrom, BuildFromArrayMap, DataArray,
        },
        scan_properties::*,
        spectrum_types::{CentroidSpectrumType, MultiLayerSpectrum, RawSpectrum, Spectrum},
        Chromatogram, ChromatogramLike, HasIonMobility,
    },
};

use super::{
    super::{
        offset_index::OffsetIndex,
        traits::{
            ChromatogramSource, MZFileReader, RandomAccessSpectrumIterator, SeekRead,
            SpectrumAccessError, SpectrumSource,
        },
    },
    reading_shared::{
        CVParamParse, EntryType, FileMetadataBuilder, IncrementingIdMap, IndexParserState,
        IndexedMzMLIndexExtractor, MzMLIndexingError, MzMLParserError, MzMLParserState, MzMLSAX,
        ParserResult, XMLParseBase,
    },
};

pub type Bytes = Vec<u8>;

/// Convert mzML spectrum XML into [`MultiLayerSpectrum`](crate::spectrum::MultiLayerSpectrum)
pub trait SpectrumBuilding<'a, C: CentroidLike, D: DeconvolutedCentroidLike, S: SpectrumLike<C, D>>
{
    /// Get the last isolation window being constructed
    fn isolation_window_mut(&mut self) -> &mut IsolationWindow;

    fn isolation_window_builder(&mut self) -> &mut IsolationWindowBuilder;

    fn new_product(&mut self) -> &mut Product;
    fn product_isolation_window_mut(&mut self) -> &mut IsolationWindow;

    /// Get the last scan window being constructed.
    fn scan_window_mut(&mut self) -> &mut ScanWindow;

    /// Get the current [`SelectedIon`] being built.
    fn selected_ion_mut(&mut self) -> &mut SelectedIon;

    /// Add a new [`SelectedIon`] to the stack for the current [`Precursor`].
    /// This will be the current [`SelectedIon`].
    fn new_selected_ion(&mut self) -> &mut SelectedIon;

    /// Add a new [`Precursor`] to the stack. This will be the current [`Precursor`].
    fn new_precursor_mut(&mut self) -> &mut Precursor;

    /// Get the current [`Precursor`] being built.
    fn precursor_mut(&mut self) -> &mut Precursor;

    /// Get the current [`DataArray`] being built. This may be an empty instance if
    /// if there is no array being built currently.
    fn current_array_mut(&mut self) -> &mut DataArray;

    /// Move all the data into the provided `spectrum` reference
    fn into_spectrum(self, spectrum: &mut S);

    /// Optionally set the global data processing identifier for the run to be used if
    /// a data processing reference isn't specified locally.
    ///
    /// This is a no-op if not explicitly implemented.
    fn set_run_data_processing(&mut self, _identifier: Option<Box<str>>) {}

    /// Move all the data into the provided `chromatogram` reference
    fn into_chromatogram(self, chromatogram: &mut Chromatogram);

    /// Put a parameter-like instance into the current top-level instance
    fn fill_spectrum<P: ParamLike + Into<Param> + ParamValue>(
        &mut self,
        param: P,
    ) -> Result<(), MzMLParserError>;

    /// Set the compression method for the current [`DataArray`]
    fn set_current_compression(&mut self, compression: BinaryCompressionType) {
        trace!(
            "Setting current compression method for {:?} to {compression:?}",
            self.current_array_mut().name()
        );
        self.current_array_mut().compression = compression;
    }

    /// Put a parameter-like instance into the current [`DataArray`]
    fn fill_binary_data_array<P: ParamLike + Into<Param> + ParamValue>(&mut self, param: P) {
        if param.is_ms() {
            match param.accession().unwrap() {
                // Compression types
                x if x == unsafe { BinaryCompressionType::Zlib.accession().unwrap_unchecked() } => {
                    self.set_current_compression(BinaryCompressionType::Zlib);
                }
                x if x
                    == unsafe {
                        BinaryCompressionType::NoCompression
                            .accession()
                            .unwrap_unchecked()
                    } =>
                {
                    self.set_current_compression(BinaryCompressionType::NoCompression);
                }
                x if x
                    == unsafe {
                        BinaryCompressionType::NumpressLinear
                            .accession()
                            .unwrap_unchecked()
                    } =>
                {
                    self.set_current_compression(BinaryCompressionType::NumpressLinear);
                }
                x if x
                    == unsafe {
                        BinaryCompressionType::NumpressPIC
                            .accession()
                            .unwrap_unchecked()
                    } =>
                {
                    self.set_current_compression(BinaryCompressionType::NumpressPIC);
                }
                x if x
                    == unsafe {
                        BinaryCompressionType::NumpressSLOF
                            .accession()
                            .unwrap_unchecked()
                    } =>
                {
                    self.set_current_compression(BinaryCompressionType::NumpressSLOF);
                }
                x if x
                    == unsafe {
                        BinaryCompressionType::NumpressLinearZlib
                            .accession()
                            .unwrap_unchecked()
                    } =>
                {
                    self.set_current_compression(BinaryCompressionType::NumpressLinearZlib);
                }
                x if x
                    == unsafe {
                        BinaryCompressionType::NumpressPICZlib
                            .accession()
                            .unwrap_unchecked()
                    } =>
                {
                    self.set_current_compression(BinaryCompressionType::NumpressPICZlib);
                }
                x if x
                    == unsafe {
                        BinaryCompressionType::NumpressSLOFZlib
                            .accession()
                            .unwrap_unchecked()
                    } =>
                {
                    self.set_current_compression(BinaryCompressionType::NumpressSLOFZlib);
                }
                x if x
                    == unsafe {
                        BinaryCompressionType::DeltaPrediction
                            .accession()
                            .unwrap_unchecked()
                    } =>
                {
                    self.set_current_compression(BinaryCompressionType::DeltaPrediction);
                }
                x if x
                    == unsafe {
                        BinaryCompressionType::LinearPrediction
                            .accession()
                            .unwrap_unchecked()
                    } =>
                {
                    self.set_current_compression(BinaryCompressionType::LinearPrediction);
                }
                x if x
                    == unsafe {
                        BinaryCompressionType::ShuffleZstd
                            .accession()
                            .unwrap_unchecked()
                    } =>
                {
                    self.set_current_compression(BinaryCompressionType::ShuffleZstd);
                }
                x if x
                    == unsafe {
                        BinaryCompressionType::DeltaShuffleZstd
                            .accession()
                            .unwrap_unchecked()
                    } =>
                {
                    self.set_current_compression(BinaryCompressionType::DeltaShuffleZstd);
                }
                x if x == unsafe { BinaryCompressionType::Zstd.accession().unwrap_unchecked() } => {
                    self.set_current_compression(BinaryCompressionType::Zstd);
                }
                x if x
                    == unsafe {
                        BinaryCompressionType::ZstdDict
                            .accession()
                            .unwrap_unchecked()
                    } =>
                {
                    self.set_current_compression(BinaryCompressionType::ZstdDict);
                }
                x if x
                    == unsafe {
                        BinaryCompressionType::NumpressLinearZstd
                            .accession()
                            .unwrap_unchecked()
                    } =>
                {
                    self.set_current_compression(BinaryCompressionType::NumpressLinearZstd);
                }
                x if x
                    == unsafe {
                        BinaryCompressionType::NumpressSLOFZstd
                            .accession()
                            .unwrap_unchecked()
                    } =>
                {
                    self.set_current_compression(BinaryCompressionType::NumpressSLOFZstd);
                }
                // Array data types
                1000523 => {
                    self.current_array_mut().dtype = BinaryDataArrayType::Float64;
                }
                1000521 => {
                    self.current_array_mut().dtype = BinaryDataArrayType::Float32;
                }
                1000522 => {
                    self.current_array_mut().dtype = BinaryDataArrayType::Int64;
                }
                1000519 => {
                    self.current_array_mut().dtype = BinaryDataArrayType::Int32;
                }
                1001479 => {
                    self.current_array_mut().dtype = BinaryDataArrayType::ASCII;
                }

                // Array types
                1000514 => {
                    self.current_array_mut().name = ArrayType::MZArray;
                    *self.current_array_mut().unit_mut() = param.unit();
                }
                1000515 => {
                    self.current_array_mut().name = ArrayType::IntensityArray;
                    *self.current_array_mut().unit_mut() = param.unit();
                }
                1000516 => {
                    self.current_array_mut().name = ArrayType::ChargeArray;
                    *self.current_array_mut().unit_mut() = param.unit();
                }
                1000517 => {
                    self.current_array_mut().name = ArrayType::SignalToNoiseArray;
                    *self.current_array_mut().unit_mut() = param.unit();
                }
                1000595 => {
                    self.current_array_mut().name = ArrayType::TimeArray;
                    let unit = param.unit();
                    match unit {
                        Unit::Minute | Unit::Second | Unit::Millisecond => {
                            self.current_array_mut().unit = unit
                        }
                        _ => {
                            warn!("Invalid unit {} found for time array", unit)
                        }
                    }
                }
                1000617 => {
                    self.current_array_mut().name = ArrayType::WavelengthArray;
                    self.current_array_mut().unit = param.unit();
                }
                1000786 => {
                    self.current_array_mut().name = ArrayType::NonStandardDataArray {
                        name: Box::new(param.value().to_string()),
                    };
                    *self.current_array_mut().unit_mut() = param.unit();
                }
                1002477 => {
                    self.current_array_mut().name = ArrayType::MeanDriftTimeArray;
                    self.current_array_mut().unit = param.unit();
                }
                1002816 => {
                    self.current_array_mut().name = ArrayType::MeanIonMobilityArray;
                    self.current_array_mut().unit = param.unit();
                }
                1003006 => {
                    self.current_array_mut().name = ArrayType::MeanInverseReducedIonMobilityArray;
                    self.current_array_mut().unit = param.unit();
                }
                1003007 => {
                    self.current_array_mut().name = ArrayType::RawIonMobilityArray;
                    self.current_array_mut().unit = param.unit();
                }
                1003153 => {
                    self.current_array_mut().name = ArrayType::RawDriftTimeArray;
                    self.current_array_mut().unit = param.unit();
                }
                1003156 => {
                    self.current_array_mut().name = ArrayType::DeconvolutedDriftTimeArray;
                    self.current_array_mut().unit = param.unit();
                }
                1003008 => {
                    self.current_array_mut().name = ArrayType::RawInverseReducedIonMobilityArray;
                    self.current_array_mut().unit = param.unit();
                }
                1003154 => {
                    self.current_array_mut().name = ArrayType::DeconvolutedIonMobilityArray;
                    self.current_array_mut().unit = param.unit();
                }
                1003155 => {
                    self.current_array_mut().name =
                        ArrayType::DeconvolutedInverseReducedIonMobilityArray;
                    self.current_array_mut().unit = param.unit();
                }
                1003157 => {
                    self.current_array_mut().name =
                        ArrayType::ScanningQuadrupolePositionLowerBoundMZ;
                    self.current_array_mut().unit = param.unit();
                }
                1003158 => {
                    self.current_array_mut().name =
                        ArrayType::ScanningQuadrupolePositionUpperBoundMZ;
                    self.current_array_mut().unit = param.unit();
                }
                1003870 => {
                    self.current_array_mut().name = ArrayType::IndexArray;
                }
                1000820 => {
                    self.current_array_mut().name = ArrayType::FlowRateArray;
                    self.current_array_mut().unit = param.unit();
                }
                1000821 => {
                    self.current_array_mut().name = ArrayType::PressureArray;
                    self.current_array_mut().unit = param.unit();
                }
                1000822 => {
                    self.current_array_mut().name = ArrayType::TemperatureArray;
                    self.current_array_mut().unit = param.unit();
                }
                1002529 => {
                    self.current_array_mut().name = ArrayType::ResolutionArray;
                    self.current_array_mut().unit = param.unit();
                }
                1002530 => {
                    self.current_array_mut().name = ArrayType::BaselineArray;
                    self.current_array_mut().unit = param.unit();
                }
                1002893 => {
                    self.current_array_mut().name = ArrayType::IonMobilityArray;
                    self.current_array_mut().unit = param.unit();
                }
                1004073 => {
                    self.current_array_mut().name = ArrayType::VoltageArray;
                    self.current_array_mut().unit = param.unit();
                }
                1004075 => {
                    self.current_array_mut().name = ArrayType::ElectricCurrentArray;
                    self.current_array_mut().unit = param.unit();
                }
                1004077 => {
                    self.current_array_mut().name = ArrayType::SolventGradientArray;
                    self.current_array_mut().unit = param.unit();
                }
                1004079 => {
                    self.current_array_mut().name = ArrayType::ThermoPeakFlagsArray;
                    self.current_array_mut().unit = param.unit();
                }
                _ => {
                    self.current_array_mut().add_param(param.into());
                }
            }
        } else {
            self.current_array_mut().add_param(param.into());
        }
    }

    /// Put a parameter-like instance into the current [`SelectedIon`]
    fn fill_selected_ion(&mut self, param: Param) -> Result<(), MzMLParserError> {
        match param.name.as_ref() {
            "selected ion m/z" => {
                self.selected_ion_mut().mz = param.to_f64().map_err(|e| {
                    MzMLParserError::from_param_value_parse(
                        e,
                        MzMLParserState::SelectedIon,
                        param.name(),
                        param.value.to_string(),
                    )
                })?;
            }
            "peak intensity" => {
                self.selected_ion_mut().intensity = param.to_f32().map_err(|e| {
                    MzMLParserError::from_param_value_parse(
                        e,
                        MzMLParserState::SelectedIon,
                        param.name(),
                        param.value.to_string(),
                    )
                })?;
            }
            "charge state" => {
                self.selected_ion_mut().charge = Some(param.to_i32().map_err(|e| {
                    MzMLParserError::from_param_value_parse(
                        e,
                        MzMLParserState::SelectedIon,
                        param.name(),
                        param.value.to_string(),
                    )
                })?);
            }
            &_ => {
                self.selected_ion_mut().add_param(param);
            }
        };
        Ok(())
    }

    fn populate_isolation_window(
        param: Param,
        window: &mut IsolationWindowBuilder,
    ) -> Result<(), MzMLParserError> {
        match param.curie() {
            // isolation window target m/z
            Some(curie!(MS:1000827)) => {
                window
                    .target(param.to_f32().map_err(|e| {
                        MzMLParserError::from_param_value_parse(
                            e,
                            MzMLParserState::IsolationWindow,
                            "isolation window target",
                            param.value.to_string(),
                        )
                    })?)
                    .unit(param.unit());
            }
            // isolation window lower offset
            Some(curie!(MS:1000828)) => {
                window
                    .lower_offset(param.to_f32().map_err(|e| {
                        MzMLParserError::from_param_value_parse(
                            e,
                            MzMLParserState::IsolationWindow,
                            "isolation window lower limit",
                            param.value.to_string(),
                        )
                    })?)
                    .unit(param.unit());
            }
            // isolation window upper offset
            Some(curie!(MS:1000829)) => {
                window
                    .upper_offset(param.to_f32().map_err(|e| {
                        MzMLParserError::from_param_value_parse(
                            e,
                            MzMLParserState::IsolationWindow,
                            "isolation window upper limit",
                            param.value.to_string(),
                        )
                    })?)
                    .unit(param.unit());
            }
            // deprecated lower limit
            Some(curie!(MS:1000794)) => {
                window
                    .lower_limit(param.to_f32().map_err(|e| {
                        MzMLParserError::from_param_value_parse(
                            e,
                            MzMLParserState::IsolationWindow,
                            "isolation window limit",
                            param.value.to_string(),
                        )
                    })?)
                    .unit(param.unit());
            }
            // deprecated upper limit
            Some(curie!(MS:1000793)) => {
                window
                    .upper_limit(param.to_f32().map_err(|e| {
                        MzMLParserError::from_param_value_parse(
                            e,
                            MzMLParserState::IsolationWindow,
                            "isolation window limit",
                            param.value.to_string(),
                        )
                    })?)
                    .unit(param.unit());
            }
            // no isolation, MSe/all ions fragmentation
            Some(curie!(MS:1003159)) => {
                window.no_isolation();
            }
            Some(_) => {
                window.param(param);
            }
            _ => match param.name() {
                "isolation window target m/z" => {
                    window.target(param.to_f32().map_err(|e| {
                        MzMLParserError::from_param_value_parse(
                            e,
                            MzMLParserState::IsolationWindow,
                            "isolation window target",
                            param.value.to_string(),
                        )
                    })?);
                }
                "isolation window lower offset" => {
                    window.lower_offset(param.to_f32().map_err(|e| {
                        MzMLParserError::from_param_value_parse(
                            e,
                            MzMLParserState::IsolationWindow,
                            "isolation window limit",
                            param.value.to_string(),
                        )
                    })?);
                }
                "isolation window upper offset" => {
                    window.upper_offset(param.to_f32().map_err(|e| {
                        MzMLParserError::from_param_value_parse(
                            e,
                            MzMLParserState::IsolationWindow,
                            "isolation window limit",
                            param.value.to_string(),
                        )
                    })?);
                }
                _ => {
                    window.param(param);
                }
            },
        }
        Ok(())
    }

    /// Put a parameter-like instance into the current [`IsolationWindow`]
    fn fill_isolation_window(&mut self, param: Param) -> Result<(), MzMLParserError> {
        let window = self.isolation_window_builder();
        Self::populate_isolation_window(param, window)
    }

    /// Put a parameter-like instance into the current [`IsolationWindow`] from a [`Product`]
    fn fill_product_isolation_window(&mut self, param: Param) -> Result<(), MzMLParserError> {
        let window = self.isolation_window_builder();
        Self::populate_isolation_window(param, window)
    }

    /// Put a parameter-like instance into the current [`ScanWindow`]
    fn fill_scan_window(&mut self, param: Param) -> Result<(), MzMLParserError> {
        let window = self.scan_window_mut();
        match param.name.as_ref() {
            "scan window lower limit" => {
                window.lower_bound = param.to_f32().map_err(|e| {
                    MzMLParserError::from_param_value_parse(
                        e,
                        MzMLParserState::ScanWindow,
                        "scan window lower limit",
                        param.value.to_string(),
                    )
                })?;
            }
            "scan window upper limit" => {
                window.upper_bound = param.to_f32().map_err(|e| {
                    MzMLParserError::from_param_value_parse(
                        e,
                        MzMLParserState::ScanWindow,
                        "scan window upper limit",
                        param.value.to_string(),
                    )
                })?;
            }
            &_ => {}
        }
        Ok(())
    }

    fn borrow_metadata(
        self,
        instrument_configurations: &'a mut IncrementingIdMap,
        reference_param_groups: &'a HashMap<String, Vec<Param>>,
    ) -> Self;
}

macro_rules! xml_error {
    ($state:ident, $xml_err:ident) => {
        MzMLParserError::XMLError($state, $xml_err)
    };
    ($state:ident, $xml_err:ident, $ctx:expr) => {
        MzMLParserError::XMLErrorContext($state, $xml_err, $ctx)
    };
}

const BUFFER_SIZE: usize = 10000;

/// An accumulator for the attributes of a spectrum as it is read from an
/// mzML document.
///
/// While this type is public, it is unnecessary for most users. Instead
/// just use [`MzMLReaderType::read_next`].
pub struct MzMLSpectrumBuilder<
    'a,
    C: CentroidLike = CentroidPeak,
    D: DeconvolutedCentroidLike = DeconvolutedPeak,
> {
    pub params: ParamList,
    pub acquisition: Acquisition,
    pub precursor: Vec<Precursor>,
    pub products: Vec<Product>,
    pub arrays: BinaryArrayMap,
    pub current_array: DataArray,

    pub index: usize,
    pub entry_id: String,
    pub ms_level: u8,
    pub polarity: ScanPolarity,
    pub signal_continuity: SignalContinuity,
    pub has_precursor: bool,
    pub detail_level: DetailLevel,
    pub instrument_id_map: Option<&'a mut IncrementingIdMap>,
    pub run_level_data_processing: Option<Box<str>>,
    pub spectrum_data_processing_ref: Option<Box<str>>,
    pub reference_param_groups: Option<&'a HashMap<String, Vec<Param>>>,
    activation_builder: ActivationBuilder,
    isolation_window_builder: IsolationWindowBuilder,
    entry_type: EntryType,
    centroid_type: PhantomData<C>,
    deconvoluted_type: PhantomData<D>,
}

impl<C: CentroidLike, D: DeconvolutedCentroidLike> Default for MzMLSpectrumBuilder<'_, C, D> {
    fn default() -> Self {
        Self {
            params: Default::default(),
            acquisition: Default::default(),
            precursor: Default::default(),
            arrays: Default::default(),
            current_array: Default::default(),
            index: Default::default(),
            entry_id: Default::default(),
            ms_level: Default::default(),
            polarity: Default::default(),
            signal_continuity: Default::default(),
            has_precursor: Default::default(),
            detail_level: Default::default(),
            instrument_id_map: Default::default(),
            products: Default::default(),
            run_level_data_processing: None,
            spectrum_data_processing_ref: None,
            reference_param_groups: None,
            entry_type: Default::default(),
            centroid_type: PhantomData,
            deconvoluted_type: PhantomData,
            activation_builder: Default::default(),
            isolation_window_builder: Default::default(),
        }
    }
}

impl<C: CentroidLike, D: DeconvolutedCentroidLike> XMLParseBase for MzMLSpectrumBuilder<'_, C, D> {}
impl<C: CentroidLike, D: DeconvolutedCentroidLike> CVParamParse for MzMLSpectrumBuilder<'_, C, D> {}

#[doc(hidden)]
impl<'inner, C: CentroidLike, D: DeconvolutedCentroidLike>
    SpectrumBuilding<'inner, C, D, MultiLayerSpectrum<C, D>> for MzMLSpectrumBuilder<'inner, C, D>
{
    fn set_run_data_processing(&mut self, identifier: Option<Box<str>>) {
        self.run_level_data_processing = identifier;
    }

    fn isolation_window_mut(&mut self) -> &mut IsolationWindow {
        &mut self.precursor_mut().isolation_window
    }

    fn scan_window_mut(&mut self) -> &mut ScanWindow {
        let event = self.acquisition.last_scan_mut().unwrap();
        if event.scan_windows.is_empty() {
            event.scan_windows.push(ScanWindow::default());
        }
        event.scan_windows.last_mut().unwrap()
    }

    fn selected_ion_mut(&mut self) -> &mut SelectedIon {
        self.precursor_mut().ion_mut().unwrap()
    }

    fn current_array_mut(&mut self) -> &mut DataArray {
        &mut self.current_array
    }

    fn into_spectrum(self, spectrum: &mut MultiLayerSpectrum<C, D>) {
        let description = &mut spectrum.description;

        description.id = self.entry_id;
        description.index = self.index;
        description.signal_continuity = self.signal_continuity;
        description.ms_level = self.ms_level;
        description.polarity = self.polarity;

        description.params = self.params;
        description.acquisition = self.acquisition;
        if self.has_precursor {
            description.precursor = self.precursor;
        } else {
            description.precursor.clear();
        }

        spectrum.arrays = Some(self.arrays);
        spectrum.peaks = None;
        spectrum.deconvoluted_peaks = None;
    }

    fn fill_spectrum<P: ParamLike + Into<Param> + ParamValue>(
        &mut self,
        param: P,
    ) -> Result<(), MzMLParserError> {
        match param.name() {
            "ms level" => {
                self.ms_level = param.to_i32().map_err(|e| {
                    MzMLParserError::from_param_value_parse(
                        e,
                        MzMLParserState::Spectrum,
                        "ms level",
                        param.value().to_string(),
                    )
                })? as u8;
            }
            "positive scan" => {
                self.polarity = ScanPolarity::Positive;
            }
            "negative scan" => {
                self.polarity = ScanPolarity::Negative;
            }
            "profile spectrum" => {
                self.signal_continuity = SignalContinuity::Profile;
            }
            "centroid spectrum" => {
                self.signal_continuity = SignalContinuity::Centroid;
            }
            &_ => {
                self.params.push(param.into());
            }
        };
        Ok(())
    }

    fn borrow_metadata(
        mut self,
        instrument_configurations: &'inner mut IncrementingIdMap,
        reference_param_groups: &'inner HashMap<String, Vec<Param>>,
    ) -> Self {
        self.instrument_id_map = Some(instrument_configurations);
        self.reference_param_groups = Some(reference_param_groups);
        self
    }

    fn new_selected_ion(&mut self) -> &mut SelectedIon {
        let prec = self.precursor_mut();
        prec.last_ion_mut().unwrap()
    }

    fn into_chromatogram(self, chromatogram: &mut Chromatogram) {
        let description = chromatogram.description_mut();
        description.id = self.entry_id;
        description.index = self.index;
        description.polarity = self.polarity;
        description.ms_level = Some(self.ms_level);

        let mut params = Vec::with_capacity(self.params.len());
        for param in self.params.into_iter() {
            if param.is_controlled() {
                if param.is_ms() {
                    if let Some(chrom_type) =
                        ChromatogramType::from_accession(param.accession.unwrap())
                    {
                        description.chromatogram_type = chrom_type;
                    } else {
                        params.push(param)
                    }
                } else {
                    params.push(param)
                }
            } else {
                params.push(param)
            }
        }

        description.params = params;
        if self.has_precursor {
            description.precursor = self.precursor;
        }
        if !self.products.is_empty() {
            description.products = self.products;
        }

        chromatogram.arrays = self.arrays;
    }

    fn new_precursor_mut(&mut self) -> &mut Precursor {
        self.precursor.push(Default::default());
        self.precursor.last_mut().unwrap()
    }

    fn precursor_mut(&mut self) -> &mut Precursor {
        if self.precursor.is_empty() {
            self.new_precursor_mut()
        } else {
            self.precursor.last_mut().unwrap()
        }
    }

    fn product_isolation_window_mut(&mut self) -> &mut IsolationWindow {
        self.products
            .last_mut()
            .map(|v| &mut v.isolation_window)
            .unwrap()
    }

    fn new_product(&mut self) -> &mut Product {
        self.products.push(Product::default());
        self.products.last_mut().unwrap()
    }

    fn isolation_window_builder(&mut self) -> &mut IsolationWindowBuilder {
        &mut self.isolation_window_builder
    }
}

impl<
        'inner,
        C: CentroidLike + BuildFromArrayMap,
        D: DeconvolutedCentroidLike + BuildFromArrayMap,
    > MzMLSpectrumBuilder<'inner, C, D>
{
    /// Create a new default [`MzMLSpectrumBuilder`] with [`DetailLevel::Full`]
    pub fn new() -> MzMLSpectrumBuilder<'inner, C, D> {
        Self::with_detail_level(DetailLevel::Full)
    }

    pub fn set_run_data_processing(&mut self, identifier: Option<Box<str>>) {
        self.run_level_data_processing = identifier;
    }

    /// Create a new default [`MzMLSpectrumBuilder`] with the specified [`DetailLevel`] to control
    /// array loading
    pub fn with_detail_level(detail_level: DetailLevel) -> MzMLSpectrumBuilder<'inner, C, D> {
        Self {
            detail_level,
            ..Default::default()
        }
    }

    fn warning_context(&self) -> String {
        if self.is_spectrum_entry() {
            format!("spectrum entry {} ({})", self.index, self.entry_id)
        } else if self.is_chromatogram_entry() {
            format!("chromatogram entry {} ({})", self.index, self.entry_id)
        } else {
            format!("unknown entry {} ({})", self.index, self.entry_id)
        }
    }

    /// Discard all the accumulated data and revert to the default configuration
    pub fn _reset(&mut self) {
        self.params.clear();
        self.acquisition = Acquisition::default();
        self.arrays.clear();
        self.current_array.clear();
        self.entry_id.clear();
        self.entry_type = EntryType::Spectrum;

        self.precursor = Vec::new();
        self.index = 0;
        self.has_precursor = false;
        self.signal_continuity = SignalContinuity::Unknown;
        self.polarity = ScanPolarity::Unknown;
    }

    /// Specify what kind of [`EntryType`] we are parsing. This should be called by the driving parser
    pub fn set_entry_type(&mut self, entry_type: EntryType) {
        self.entry_type = entry_type;
    }

    /// Get the current [`EntryType`] to determine if we're parsing a spectrum or chromatogram element
    pub fn entry_type(&self) -> EntryType {
        self.entry_type
    }

    /// Are we currently parsing a `<spectrum>`?
    pub fn is_spectrum_entry(&self) -> bool {
        matches!(self.entry_type, EntryType::Spectrum)
    }

    /// Are we currently parsing a `<chromatogram>`?
    pub fn is_chromatogram_entry(&self) -> bool {
        matches!(self.entry_type, EntryType::Chromatogram)
    }

    /// Insert a [`Param`] into the entry being built routed by the provided [`MzMLParserState`]
    pub fn fill_param_into(
        &mut self,
        param: Param,
        state: MzMLParserState,
    ) -> Result<(), MzMLParserError> {
        match state {
            MzMLParserState::Spectrum => {
                self.fill_spectrum(param)?;
            }
            MzMLParserState::ScanList => {
                if param.is_controlled() {
                    if let Some(comb) = ScanCombination::from_accession(
                        param.controlled_vocabulary.unwrap(),
                        param.accession.unwrap(),
                    ) {
                        self.acquisition.combination = comb
                    } else {
                        self.acquisition.add_param(param)
                    }
                } else {
                    self.acquisition.add_param(param)
                }
            }
            MzMLParserState::Scan => {
                let event = self.acquisition.last_scan_mut().unwrap();
                match param.name.as_bytes() {
                    b"scan start time" => {
                        let value: f64 = param.to_f64().map_err(|e| {
                            MzMLParserError::from_param_value_parse(
                                e,
                                state,
                                "scan start time",
                                param.value.to_string(),
                            )
                        })?;
                        let value = match &param.unit {
                            Unit::Minute => value,
                            Unit::Second => value / 60.0,
                            Unit::Millisecond => value / 60000.0,
                            _ => {
                                warn!("Could not infer unit for {:?}", param);
                                value
                            }
                        };
                        event.start_time = value;
                    }
                    b"ion injection time" => {
                        event.injection_time = param.to_f64().map_err(|e| {
                            MzMLParserError::from_param_value_parse(
                                e,
                                state,
                                "ion injection time",
                                param.value.to_string(),
                            )
                        })? as f32;
                    }
                    _ => event.add_param(param),
                }
            }
            MzMLParserState::ScanWindowList => {
                self.acquisition.last_scan_mut().unwrap().add_param(param)
            }
            MzMLParserState::ScanWindow => {
                self.fill_scan_window(param)?;
            }
            MzMLParserState::IsolationWindow => {
                self.fill_isolation_window(param)?;
            }
            MzMLParserState::SelectedIon | MzMLParserState::SelectedIonList => {
                self.fill_selected_ion(param)?;
            }
            MzMLParserState::Activation => {
                self.activation_builder.param(param)?;
            }
            MzMLParserState::BinaryDataArrayList => {}
            MzMLParserState::BinaryDataArray => {
                self.fill_binary_data_array(param);
            }
            MzMLParserState::Precursor | MzMLParserState::PrecursorList => {
                warn!("cvParam found for {:?} where none are allowed", &state);
            }
            _ => {}
        };
        Ok(())
    }
}

impl<C: CentroidLike + BuildFromArrayMap, D: DeconvolutedCentroidLike + BuildFromArrayMap> MzMLSAX
    for MzMLSpectrumBuilder<'_, C, D>
{
    fn start_element(&mut self, event: &BytesStart, state: MzMLParserState) -> ParserResult {
        let elt_name = event.name();
        let tag = tag_to_state(elt_name.as_ref());
        if let Some(tag) = tag {
            match tag {
                MzMLParserState::Spectrum => {
                    self.set_entry_type(EntryType::Spectrum);
                    for attr_parsed in event.attributes() {
                        match attr_parsed {
                            Ok(attr) => match attr.key.as_ref() {
                                b"id" => {
                                    self.entry_id = match attr
                                        .normalized_value(XmlVersion::Implicit1_0)
                                        .map(|v| v.to_string())
                                        .or_else(|e| {
                                            log::trace!(
                                                "Detected non-UTF8 character in spectrum id: {e}"
                                            );
                                            Ok(escape(decode_latin1(&attr.value).as_ref()).into())
                                        }) {
                                        Ok(value) => value,
                                        Err(e) => {
                                            return Err(xml_error!(
                                                state,
                                                e,
                                                "Failed to decode spectrum id".into()
                                            ))
                                        }
                                    };
                                    trace!("Stored spectrum id = {}", self.entry_id);
                                }
                                b"index" => {
                                    self.index = String::from_utf8_lossy(&attr.value)
                                        .parse::<usize>()
                                        .map_err(|e| {
                                            MzMLParserError::from_int_parse(
                                                e, state, "index", "N/A",
                                            )
                                        })?;
                                    trace!("Stored spectrum index = {}", self.index);
                                }
                                b"dataProcessingRef" => {
                                    let ident: Box<str> =
                                        String::from_utf8_lossy(&attr.value).into();
                                    self.spectrum_data_processing_ref = Some(ident);
                                }
                                _ => {}
                            },
                            Err(msg) => {
                                return Err(self.handle_xml_error(msg.into(), state));
                            }
                        }
                    }
                    return Ok(MzMLParserState::Spectrum);
                }
                MzMLParserState::SpectrumList => {
                    return Ok(MzMLParserState::SpectrumList);
                }
                MzMLParserState::ScanList => {
                    return Ok(MzMLParserState::ScanList);
                }
                MzMLParserState::Scan => {
                    let mut scan_event = ScanEvent::default();
                    for attr_parsed in event.attributes() {
                        match attr_parsed {
                            Ok(attr) => {
                                if attr.key.as_ref() == b"instrumentConfigurationRef" {
                                    scan_event.instrument_configuration_id = self
                                        .instrument_id_map
                                        .as_mut()
                                        .expect("An instrument ID map was not provided")
                                        .get(
                                            &attr
                                                .normalized_value(XmlVersion::Implicit1_0)
                                                .map_err(|e| {
                                                    MzMLParserError::XMLErrorContext(
                                                        state,
                                                        e,
                                                        "instrumentConfigurationRef".into(),
                                                    )
                                                })?,
                                        );
                                } else if attr.key.as_ref() == b"spectrumRef" {
                                    let sref = attr
                                        .normalized_value(XmlVersion::Implicit1_0)
                                        .map_err(|e| {
                                            MzMLParserError::XMLErrorContext(
                                                state,
                                                e,
                                                "spectrumRef".into(),
                                            )
                                        })?;
                                    scan_event.spectrum_reference = Some(sref.into());
                                }
                            }
                            Err(msg) => return Err(self.handle_xml_error(msg.into(), state)),
                        }
                    }
                    self.acquisition.scans.push(scan_event);
                    return Ok(MzMLParserState::Scan);
                }
                MzMLParserState::ScanWindow => {
                    let window = ScanWindow::default();
                    self.acquisition
                        .last_scan_mut()
                        .expect("Scan window without scan")
                        .scan_windows
                        .push(window);
                    return Ok(MzMLParserState::ScanWindow);
                }
                MzMLParserState::ScanWindowList => {
                    return Ok(MzMLParserState::ScanWindowList);
                }
                MzMLParserState::PrecursorList => {
                    return Ok(MzMLParserState::PrecursorList);
                }
                MzMLParserState::Precursor => {
                    self.has_precursor = true;
                    self.new_precursor_mut();
                    for attr_parsed in event.attributes() {
                        match attr_parsed {
                            Ok(attr) => {
                                if attr.key.as_ref() == b"spectrumRef" {
                                    self.precursor_mut().precursor_id = Some(
                                        attr.normalized_value(XmlVersion::Implicit1_0)
                                            .map_err(|e| {
                                                MzMLParserError::XMLErrorContext(
                                                    state,
                                                    e,
                                                    "spectrumRef".into(),
                                                )
                                            })?
                                            .to_string(),
                                    );
                                }
                            }
                            Err(msg) => {
                                return Err(self.handle_xml_error(msg.into(), state));
                            }
                        }
                    }
                    return Ok(MzMLParserState::Precursor);
                }
                MzMLParserState::ProductList => {
                    return Ok(MzMLParserState::ProductList);
                }
                MzMLParserState::Product => {
                    self.new_product();
                    return Ok(MzMLParserState::Product);
                }
                MzMLParserState::IsolationWindow => {
                    if matches!(state, MzMLParserState::Product) {
                        return Ok(MzMLParserState::ProductIsolationWindow);
                    } else {
                        return Ok(MzMLParserState::IsolationWindow);
                    }
                }
                MzMLParserState::SelectedIonList => {
                    return Ok(MzMLParserState::SelectedIonList);
                }
                MzMLParserState::SelectedIon => {
                    return Ok(MzMLParserState::SelectedIon);
                }
                MzMLParserState::Activation => {
                    return Ok(MzMLParserState::Activation);
                }
                MzMLParserState::BinaryDataArrayList => {
                    return Ok(MzMLParserState::BinaryDataArrayList);
                }
                MzMLParserState::BinaryDataArray => {
                    let mut dp_set = false;
                    for attr_parsed in event.attributes() {
                        match attr_parsed {
                            Ok(attr) => {
                                if attr.key.as_ref() == b"dataProcessingRef" {
                                    match attr.normalized_value(XmlVersion::Implicit1_0) {
                                        Ok(v) => {
                                            self.current_array
                                                .set_data_processing_reference(Some(v.into()));
                                            dp_set = true;
                                            break;
                                        }
                                        Err(msg) => return Err(self.handle_xml_error(msg, state)),
                                    }
                                }
                            }
                            Err(msg) => {
                                return Err(self.handle_xml_error(msg.into(), state));
                            }
                        }
                    }
                    if !dp_set {
                        if let Some(dp_ref) = self.spectrum_data_processing_ref.as_ref() {
                            self.current_array
                                .set_data_processing_reference(Some(dp_ref.clone()));
                        } else if let Some(dp_ref) = self.run_level_data_processing.as_ref() {
                            self.current_array
                                .set_data_processing_reference(Some(dp_ref.clone()));
                        }
                    }

                    return Ok(MzMLParserState::BinaryDataArray);
                }
                MzMLParserState::Binary => {
                    return Ok(MzMLParserState::Binary);
                }
                MzMLParserState::ChromatogramList => return Ok(MzMLParserState::ChromatogramList),
                MzMLParserState::Chromatogram => {
                    self.set_entry_type(EntryType::Chromatogram);
                    for attr_parsed in event.attributes() {
                        match attr_parsed {
                            Ok(attr) => match attr.key.as_ref() {
                                b"id" => {
                                    self.entry_id = attr
                                        .normalized_value(XmlVersion::Implicit1_0)
                                        .map(|v| v.to_string())
                                        .or_else(|_| -> Result<String, quick_xml::Error> {
                                            log::trace!(
                                                "Detected non-UTF8 character in chromatogram id"
                                            );
                                            Ok(escape(decode_latin1(&attr.value).as_ref()).into())
                                        })
                                        .unwrap();
                                    trace!("Stored chromatogram id = {}", self.entry_id);
                                }
                                b"index" => {
                                    self.index = String::from_utf8_lossy(&attr.value)
                                        .parse::<usize>()
                                        .map_err(|e| {
                                            MzMLParserError::from_int_parse(
                                                e, state, "index", "N/A",
                                            )
                                        })?;
                                    trace!("Stored chromatogram index = {}", self.index);
                                }
                                _ => {}
                            },
                            Err(msg) => {
                                return Err(self.handle_xml_error(msg.into(), state));
                            }
                        }
                    }
                    return Ok(MzMLParserState::Chromatogram);
                }
                _ => {}
            }
        }
        Ok(state)
    }

    fn empty_element(
        &mut self,
        event: &BytesStart,
        state: MzMLParserState,
        reader_position: usize,
    ) -> ParserResult {
        let elt_name = event.name();
        match elt_name.as_ref() {
            b"referenceableParamGroupRef" => {
                for attr_parsed in event.attributes() {
                    match attr_parsed {
                        Ok(attr) => {
                            if attr.key.as_ref() == b"ref" {
                                let group_id = attr
                                    .normalized_value(XmlVersion::Implicit1_0)
                                    .map_err(|e| {
                                        MzMLParserError::XMLErrorContext(
                                            state,
                                            e,
                                            "failed to parse referenceableParamGroupRef reference"
                                                .into(),
                                        )
                                    })?
                                    .to_string();
                                if let Some(ref_param_groups) = self.reference_param_groups {
                                    let param_group = match ref_param_groups.get(&group_id) {
                                        Some(params) => params.clone(),
                                        None => {
                                            log::error!(
                                                "referenceableParamGroup {group_id} was not found"
                                            );
                                            Vec::new()
                                        }
                                    };

                                    for param in param_group {
                                        self.fill_param_into(param, state)?
                                    }
                                }
                            }
                        }
                        Err(msg) => {
                            return Err(self.handle_xml_error(msg.into(), state));
                        }
                    }
                }
            }
            // Inline the `fill_param_into` to avoid excessive copies.
            b"cvParam" | b"userParam" => {
                match Self::handle_param_borrowed(event, reader_position, state) {
                    Ok(param) => match state {
                        MzMLParserState::Spectrum | MzMLParserState::Chromatogram => {
                            self.fill_spectrum(param)?
                        }
                        MzMLParserState::ScanList => {
                            if param.is_controlled() {
                                if let Some(comb) = ScanCombination::from_accession(
                                    param.controlled_vocabulary.unwrap(),
                                    param.accession.unwrap(),
                                ) {
                                    self.acquisition.combination = comb
                                } else {
                                    self.acquisition.add_param(param.into())
                                }
                            } else {
                                self.acquisition.add_param(param.into())
                            }
                        }
                        MzMLParserState::Scan => match param.name.as_bytes() {
                            b"scan start time" => {
                                let value: f64 = param.to_f64().map_err(|e| {
                                    MzMLParserError::from_param_value_parse(
                                        e,
                                        state,
                                        "scan start time",
                                        param.value.to_string(),
                                    )
                                })?;
                                let value = match &param.unit {
                                    Unit::Minute => value,
                                    Unit::Second => value / 60.0,
                                    Unit::Millisecond => value / 60000.0,
                                    _ => {
                                        warn!(
                                            "Could not infer unit for {:?} for {}",
                                            param,
                                            self.warning_context()
                                        );
                                        value
                                    }
                                };
                                self.acquisition.last_scan_mut().unwrap().start_time = value;
                            }
                            b"ion injection time" => {
                                self.acquisition.last_scan_mut().unwrap().injection_time =
                                    param.to_f32().map_err(|e| {
                                        MzMLParserError::from_param_value_parse(
                                            e,
                                            state,
                                            "injection time",
                                            param.value.to_string(),
                                        )
                                    })?;
                            }
                            _ => self
                                .acquisition
                                .last_scan_mut()
                                .unwrap()
                                .add_param(param.into()),
                        },
                        MzMLParserState::ScanWindowList => self
                            .acquisition
                            .last_scan_mut()
                            .unwrap()
                            .add_param(param.into()),
                        MzMLParserState::ScanWindow => {
                            self.fill_scan_window(param.into())?;
                        }
                        MzMLParserState::IsolationWindow => {
                            self.fill_isolation_window(param.into())?;
                        }
                        MzMLParserState::ProductIsolationWindow => {
                            self.fill_product_isolation_window(param.into())?;
                        }
                        MzMLParserState::SelectedIon | MzMLParserState::SelectedIonList => {
                            self.fill_selected_ion(param.into())?;
                        }
                        MzMLParserState::Activation => {
                            self.activation_builder.param(param)?;
                        }
                        MzMLParserState::BinaryDataArrayList => {}
                        MzMLParserState::BinaryDataArray => {
                            self.fill_binary_data_array(param);
                        }
                        MzMLParserState::Precursor | MzMLParserState::PrecursorList => {
                            warn!("cvParam found for {:?} where none are allowed", &state);
                        }
                        _ => {
                            trace!("Skipping parameter found for {state:?}");
                        }
                    },
                    Err(err) => return Err(err),
                }
            }
            // Any other element starts and ends here, such as `<scan spectrumRef="..."/>`
            _ => {
                let inner = self.start_element(event, state)?;
                return self.end_element(&event.to_end(), inner);
            }
        }
        Ok(state)
    }

    fn end_element(&mut self, event: &BytesEnd, state: MzMLParserState) -> ParserResult {
        let tag = tag_to_state(event.as_ref());
        if let Some(tag) = tag {
            match tag {
                MzMLParserState::Spectrum => return Ok(MzMLParserState::SpectrumDone),
                MzMLParserState::Chromatogram => return Ok(MzMLParserState::ChromatogramDone),
                MzMLParserState::ScanList => return Ok(MzMLParserState::Spectrum),
                MzMLParserState::Scan => return Ok(MzMLParserState::ScanList),
                MzMLParserState::ScanWindow => return Ok(MzMLParserState::ScanWindowList),
                MzMLParserState::ScanWindowList => return Ok(MzMLParserState::Scan),
                MzMLParserState::PrecursorList => return Ok(MzMLParserState::Spectrum),
                MzMLParserState::Precursor => return Ok(MzMLParserState::PrecursorList),
                MzMLParserState::IsolationWindow => {
                    let window = mem::take(self.isolation_window_builder()).build();
                    if matches!(state, MzMLParserState::ProductIsolationWindow) {
                        *self.product_isolation_window_mut() = window;
                        return Ok(MzMLParserState::Product);
                    } else {
                        *self.isolation_window_mut() = window;
                        return Ok(MzMLParserState::Precursor);
                    }
                }
                MzMLParserState::Product => return Ok(MzMLParserState::ProductList),
                MzMLParserState::ProductList => return Ok(MzMLParserState::Spectrum),
                MzMLParserState::SelectedIonList => return Ok(MzMLParserState::Precursor),
                MzMLParserState::SelectedIon => return Ok(MzMLParserState::SelectedIonList),
                MzMLParserState::Activation => {
                    let mut tmp = Default::default();
                    mem::swap(&mut self.activation_builder, &mut tmp);
                    let activation = tmp.build()?;
                    self.precursor_mut().activation = activation;
                    return Ok(MzMLParserState::Precursor);
                }
                MzMLParserState::BinaryDataArrayList => {
                    return Ok(MzMLParserState::Spectrum);
                }
                MzMLParserState::BinaryDataArray => {
                    let mut array = mem::take(&mut self.current_array);
                    // Numpress decodes to doubles, whatever type is declared. ProteoWizard left the
                    // type out until 2015, and then declared linear arrays as 32-bit floats.
                    match array.compression {
                        BinaryCompressionType::NumpressLinear
                        | BinaryCompressionType::NumpressLinearZlib
                        | BinaryCompressionType::NumpressLinearZstd => {
                            array.dtype = BinaryDataArrayType::Float64;
                        }
                        BinaryCompressionType::NumpressSLOF
                        | BinaryCompressionType::NumpressSLOFZlib
                        | BinaryCompressionType::NumpressSLOFZstd
                        | BinaryCompressionType::NumpressPIC
                        | BinaryCompressionType::NumpressPICZlib
                        | BinaryCompressionType::NumpressPICZstd
                            if array.dtype == BinaryDataArrayType::Unknown =>
                        {
                            array.dtype = BinaryDataArrayType::Float64;
                        }
                        _ => {}
                    }
                    if self.detail_level == DetailLevel::Full {
                        array.decode_and_store().map_err(|e| {
                            let new_err =
                                MzMLParserError::ArrayDecodingError(state, array.name.clone(), e);
                            log::error!("Failed to decode mzML array: {new_err}");
                            new_err
                        })?;
                    }
                    self.arrays.add(array);
                    return Ok(MzMLParserState::BinaryDataArrayList);
                }
                MzMLParserState::Binary => return Ok(MzMLParserState::BinaryDataArray),
                MzMLParserState::SpectrumList => return Ok(MzMLParserState::SpectrumListDone),
                MzMLParserState::ChromatogramList => {
                    return Ok(MzMLParserState::ChromatogramListDone)
                }
                _ => {}
            };
        }
        Ok(state)
    }

    fn text(&mut self, event: &BytesText, state: MzMLParserState) -> ParserResult {
        if state == MzMLParserState::Binary && self.detail_level != DetailLevel::MetadataOnly {
            let decoded = event
                .decode()
                .map_err(|e| MzMLParserError::XMLError(state, e.into()))?;
            let bin = quick_xml::escape::unescape(&decoded)
                .map_err(|e| MzMLParserError::XMLError(state, e.into()))?;

            self.current_array
                .set_data(Bytes::from(bin.as_bytes()), self.current_array.compression)
                .map_err(|e| {
                    MzMLParserError::ArrayDecodingError(state, self.current_array.name.clone(), e)
                })?;
        }
        Ok(state)
    }
}

#[doc(hidden)]
impl<'a, C: CentroidLike, D: DeconvolutedCentroidLike> From<MzMLSpectrumBuilder<'a, C, D>>
    for CentroidSpectrumType<C>
where
    C: BuildFromArrayMap + BuildArrayMapFrom,
    D: BuildFromArrayMap + BuildArrayMapFrom,
{
    fn from(val: MzMLSpectrumBuilder<'a, C, D>) -> Self {
        let mut spec = MultiLayerSpectrum::<C, D>::default();
        val.into_spectrum(&mut spec);
        spec.try_into().unwrap()
    }
}

#[doc(hidden)]
impl<'a, C: CentroidLike, D: DeconvolutedCentroidLike> From<MzMLSpectrumBuilder<'a, C, D>>
    for MultiLayerSpectrum<C, D>
{
    fn from(val: MzMLSpectrumBuilder<'a, C, D>) -> Self {
        let mut spec = MultiLayerSpectrum::<C, D>::default();
        val.into_spectrum(&mut spec);
        spec
    }
}

#[doc(hidden)]
impl<'a> From<MzMLSpectrumBuilder<'a>> for RawSpectrum {
    fn from(val: MzMLSpectrumBuilder<'a>) -> Self {
        let mut spec = Spectrum::default();
        val.into_spectrum(&mut spec);
        spec.into()
    }
}

/**
An mzML parser that supports iteration and random access. The parser produces
[`MultiLayerSpectrum`] instances, which may be converted to [`RawSpectrum`](crate::spectrum::RawSpectrum)
or [`CentroidSpectrum`](crate::spectrum::CentroidSpectrum) as is appropriate to the data.

When the readable stream the parser is wrapped around supports [`io::Seek`],
additional random access operations are available.

Because mzML stores the numerical data arrays in common compressed buffer formats, it
is possible to defer decoding these until you need them with [`DetailLevel::Lazy`], unlike
most other formats.
*/
pub struct MzMLReaderType<
    R: Read,
    C: CentroidLike = CentroidPeak,
    D: DeconvolutedCentroidLike = DeconvolutedPeak,
> {
    /// The state the parser was in last.
    pub state: MzMLParserState,
    /// The raw reader
    handle: BufReader<R>,
    /// A place to store the last error the parser encountered
    error: Option<Box<MzMLParserError>>,
    /// A spectrum ID to byte offset for fast random access
    pub spectrum_index: OffsetIndex,
    pub chromatogram_index: Box<OffsetIndex>,
    /// The description of the file's contents and the previous data files that were
    /// consumed to produce it.
    pub(crate) file_description: FileDescription,
    /// A mapping of different instrument configurations (source, analyzer, detector) components
    /// by ID string.
    pub(crate) instrument_configurations: HashMap<u32, InstrumentConfiguration>,
    /// The different software components that were involved in the processing and creation of this
    /// file.
    pub(crate) softwares: Vec<Software>,
    pub(crate) samples: Vec<Sample>,
    /// The data processing and signal transformation operations performed on the raw data in previous
    /// source files to produce this file's contents.
    pub(crate) data_processings: Vec<DataProcessing>,
    pub(crate) scan_settings: Vec<ScanSettings>,
    /// A cache of repeated paramters
    pub reference_param_groups: HashMap<String, Vec<Param>>,
    pub detail_level: DetailLevel,

    // SpectrumList attributes
    pub run: MassSpectrometryRun,
    num_spectra: Option<u64>,

    buffer: Bytes,
    instrument_id_map: Box<IncrementingIdMap>,

    centroid_type: PhantomData<C>,
    deconvoluted_type: PhantomData<D>,
}

struct RestoreGuard<
    'a,
    R: Read + Seek,
    C: CentroidLike + BuildFromArrayMap,
    D: DeconvolutedCentroidLike + BuildFromArrayMap,
> {
    source: &'a mut MzMLReaderType<R, C, D>,
    s_state: MzMLParserState,
    s_offset: u64,
}

impl<
        'a,
        R: Read + Seek,
        C: CentroidLike + BuildFromArrayMap,
        D: DeconvolutedCentroidLike + BuildFromArrayMap,
    > RestoreGuard<'a, R, C, D>
{
    pub fn new(source: &'a mut MzMLReaderType<R, C, D>) -> io::Result<Self> {
        let s_offset = source.stream_position()?;
        let s_state = source.state;
        Ok(Self {
            source,
            s_offset,
            s_state,
        })
    }

    /// Run a function `f` that takes a mutable reference to the inner type that returns
    /// a value of type `U` that consumes the guard
    pub fn then<U>(self, f: impl FnOnce(&mut MzMLReaderType<R, C, D>) -> U) -> U {
        f(self.source)
    }
}

impl<
        'a,
        R: Read + Seek,
        C: CentroidLike + BuildFromArrayMap,
        D: DeconvolutedCentroidLike + BuildFromArrayMap,
    > DerefMut for RestoreGuard<'a, R, C, D>
{
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.source
    }
}

impl<
        'a,
        R: Read + Seek,
        C: CentroidLike + BuildFromArrayMap,
        D: DeconvolutedCentroidLike + BuildFromArrayMap,
    > Deref for RestoreGuard<'a, R, C, D>
{
    type Target = MzMLReaderType<R, C, D>;

    fn deref(&self) -> &Self::Target {
        self.source
    }
}

impl<
        'a,
        R: Read + Seek,
        C: CentroidLike + BuildFromArrayMap,
        D: DeconvolutedCentroidLike + BuildFromArrayMap,
    > Drop for RestoreGuard<'_, R, C, D>
{
    fn drop(&mut self) {
        if let Err(e) = self.source.seek(SeekFrom::Start(self.s_offset)) {
            log::error!("Failed to reset stream position of mzML reader during reset guard: {e}")
        }
        self.source.state = self.s_state;
    }
}

impl<
        R: Read + Seek,
        C: CentroidLike + BuildFromArrayMap,
        D: DeconvolutedCentroidLike + BuildFromArrayMap,
    > IntoIonMobilityFrameSource<C, D> for MzMLReaderType<R, C, D>
{
    type IonMobilityFrameSource<
        CF: FeatureLike<mzpeaks::MZ, mzpeaks::IonMobility>,
        DF: FeatureLike<mzpeaks::Mass, mzpeaks::IonMobility> + KnownCharge,
    > = Generic3DIonMobilityFrameSource<C, D, Self, CF, DF>;

    fn try_into_frame_source<
        CF: FeatureLike<mzpeaks::MZ, mzpeaks::IonMobility>,
        DF: FeatureLike<mzpeaks::Mass, mzpeaks::IonMobility> + KnownCharge,
    >(
        mut self,
    ) -> Result<Self::IonMobilityFrameSource<CF, DF>, crate::io::IntoIonMobilityFrameSourceError>
    {
        if let Some(state) = self.has_ion_mobility() {
            if matches!(state, HasIonMobility::Dimension) {
                Ok(Self::IonMobilityFrameSource::new(self))
            } else {
                Err(crate::io::IntoIonMobilityFrameSourceError::ConversionNotPossible)
            }
        } else {
            Err(crate::io::IntoIonMobilityFrameSourceError::NoIonMobilityFramesFound)
        }
    }
}

impl<
        'a,
        'b: 'a,
        R: Read,
        C: CentroidLike + BuildFromArrayMap,
        D: DeconvolutedCentroidLike + BuildFromArrayMap,
    > MzMLReaderType<R, C, D>
{
    /// Create a new [`MzMLReaderType`] instance, wrapping the [`io::Read`] handle
    /// provided with an [`io::BufReader`] and parses the metadata section of the file.
    pub fn new(file: R) -> MzMLReaderType<R, C, D> {
        Self::with_buffer_capacity_and_detail_level(file, BUFFER_SIZE, DetailLevel::Full)
    }

    /// Create a new [`MzMLReaderType`] instance from an [`io::BufReader`] instance directly
    /// and parses the metadata section of the file.
    pub fn from_buffered_and_detail_level(
        file: BufReader<R>,
        detail_level: DetailLevel,
    ) -> MzMLReaderType<R, C, D> {
        let mut inst = MzMLReaderType {
            handle: file,
            state: MzMLParserState::Start,
            error: None,
            buffer: Bytes::new(),
            spectrum_index: OffsetIndex::new("spectrum".to_owned()),
            chromatogram_index: Box::new(OffsetIndex::new("chromatogram".to_owned())),

            file_description: FileDescription::default(),
            scan_settings: Default::default(),
            instrument_configurations: HashMap::new(),
            softwares: Vec::new(),
            samples: Vec::new(),
            data_processings: Vec::new(),
            reference_param_groups: HashMap::new(),
            detail_level,

            centroid_type: PhantomData,
            deconvoluted_type: PhantomData,
            instrument_id_map: Box::new(IncrementingIdMap::default()),
            num_spectra: None,
            run: MassSpectrometryRun::default(),
        };
        match inst.parse_metadata() {
            Ok(()) => {}
            Err(_err) => {}
        }
        inst
    }

    /// Create a new [`MzMLReaderType`] instance, wrapping the [`io::Read`] handle
    /// provided with an [`io::BufReader`] with the requested buffer size and [`DetailLevel`],
    /// and parses the metadata section of the file.
    pub fn with_buffer_capacity_and_detail_level(
        file: R,
        capacity: usize,
        detail_level: DetailLevel,
    ) -> MzMLReaderType<R, C, D> {
        let handle = BufReader::with_capacity(capacity, file);
        Self::from_buffered_and_detail_level(handle, detail_level)
    }

    /**Parse the metadata section of the file using [`FileMetadataBuilder`]
     */
    fn parse_metadata(&mut self) -> Result<(), MzMLParserError> {
        let mut reader = Reader::from_reader(&mut self.handle);
        reader.config_mut().trim_text(true);
        let mut accumulator = FileMetadataBuilder {
            instrument_id_map: Some(&mut self.instrument_id_map),
            ..Default::default()
        };
        loop {
            match reader.read_event_into(&mut self.buffer) {
                Ok(Event::Start(ref e)) if !is_empty_element(e) => {
                    match accumulator.start_element(e, self.state) {
                        Ok(state) => {
                            self.state = state;
                            match &self.state {
                                MzMLParserState::SpectrumList
                                | MzMLParserState::ChromatogramList
                                | MzMLParserState::Spectrum
                                | MzMLParserState::ChromatogramDone => break,
                                MzMLParserState::ParserError => {
                                    log::error!(
                                        "Encountered an error while starting {:?}",
                                        String::from_utf8_lossy(&self.buffer)
                                    );
                                }
                                _ => {}
                            }
                        }
                        Err(message) => {
                            self.state = MzMLParserState::ParserError;
                            self.error = Some(Box::new(message));
                        }
                    };
                }
                Ok(Event::End(ref e)) => {
                    match accumulator.end_element(e, self.state) {
                        Ok(state) => {
                            self.state = state;
                        }
                        Err(message) => {
                            self.state = MzMLParserState::ParserError;
                            self.error = Some(Box::new(message));
                        }
                    };
                }
                Ok(Event::Text(ref e)) => {
                    match accumulator.text(e, self.state) {
                        Ok(state) => {
                            self.state = state;
                        }
                        Err(message) => {
                            self.state = MzMLParserState::ParserError;
                            self.error = Some(Box::new(message));
                        }
                    };
                }
                Ok(Event::Empty(ref e) | Event::Start(ref e)) => {
                    match accumulator.empty_element(
                        e,
                        self.state,
                        reader.buffer_position() as usize,
                    ) {
                        Ok(state) => {
                            self.state = state;
                        }
                        Err(message) => {
                            self.state = MzMLParserState::ParserError;
                            self.error = Some(Box::new(message));
                        }
                    }
                }
                Ok(Event::Eof) => {
                    break;
                }
                Err(err) => match &err {
                    XMLError::IllFormed(IllFormedError::MismatchedEndTag {
                        expected,
                        found: _found,
                    }) => {
                        if expected.is_empty() && self.state == MzMLParserState::Resume {
                            continue;
                        } else {
                            self.error = Some(Box::new(MzMLParserError::IncompleteElementError(
                                String::from_utf8_lossy(&self.buffer).to_string(),
                                self.state,
                            )));
                            self.state = MzMLParserState::ParserError;
                        }
                    }
                    _ => {
                        self.error = Some(Box::new(MzMLParserError::IncompleteElementError(
                            String::from_utf8_lossy(&self.buffer).to_string(),
                            self.state,
                        )));
                        self.state = MzMLParserState::ParserError;
                    }
                },
                _ => {}
            };
            self.buffer.clear();
            match self.state {
                MzMLParserState::SpectrumList | MzMLParserState::ParserError => {
                    break;
                }
                _ => {}
            };
        }
        self.file_description = accumulator.file_description;
        self.instrument_configurations = accumulator
            .instrument_configurations
            .into_iter()
            .map(|ic| (ic.id, ic))
            .collect();
        self.softwares = accumulator.softwares;
        self.samples = accumulator.samples;
        self.data_processings = accumulator.data_processings;
        self.reference_param_groups = accumulator.reference_param_groups;
        self.scan_settings = accumulator.scan_settings;
        self.run.id = accumulator.run_id;
        self.run.default_instrument_id = accumulator.default_instrument_config;
        self.run.default_source_file_id = accumulator.default_source_file;
        self.run.start_time = accumulator.start_timestamp;
        self.run.default_data_processing_id = accumulator.default_data_processing;
        self.num_spectra = accumulator.num_spectra;

        match self.state {
            MzMLParserState::SpectrumDone | MzMLParserState::ChromatogramDone => Ok(()),
            MzMLParserState::ParserError => {
                Err(*self
                    .error
                    .take()
                    .unwrap_or(Box::new(MzMLParserError::UnknownError(
                        MzMLParserState::ParserError,
                    ))))
            }
            _ => Err(MzMLParserError::IncompleteSpectrum),
        }
    }

    pub(crate) fn _parse_into<
        B: MzMLSAX + SpectrumBuilding<'a, C, D, MultiLayerSpectrum<C, D>> + 'a,
    >(
        &'b mut self,
        accumulator: B,
    ) -> Result<(B, usize), MzMLParserError> {
        if self.state == MzMLParserState::EOF {
            return Err(MzMLParserError::SectionOver("spectrum"));
        }

        let mut reader = Reader::from_reader(&mut self.handle);
        reader.config_mut().trim_text(true);
        let mut accumulator =
            accumulator.borrow_metadata(&mut self.instrument_id_map, &self.reference_param_groups);
        accumulator.set_run_data_processing(
            self.run
                .default_data_processing_id
                .clone()
                .map(|v| v.into_boxed_str()),
        );
        let mut offset: usize = 0;

        macro_rules! err_state {
            ($message:ident) => {{
                self.state = MzMLParserState::ParserError;
                self.error = Some(Box::new($message));
            }};
        }

        loop {
            match reader.read_event_into(&mut self.buffer) {
                Ok(Event::Start(ref e)) if !is_empty_element(e) => {
                    if log::log_enabled!(log::Level::Trace) {
                        log::trace!(
                            "Starting mzML element: {}",
                            String::from_utf8_lossy(e.name().as_ref())
                        );
                    }
                    match accumulator.start_element(e, self.state) {
                        Ok(state) => {
                            self.state = state;
                            if state == MzMLParserState::ParserError {
                                warn!(
                                    "Encountered an error while starting {:?}",
                                    String::from_utf8_lossy(&self.buffer)
                                );
                            }
                        }
                        Err(message) => err_state!(message),
                    };
                }
                Ok(Event::End(ref e)) => {
                    log::trace!(
                        "Ending mzML element: {}",
                        String::from_utf8_lossy(e.name().as_ref())
                    );
                    match accumulator.end_element(e, self.state) {
                        Ok(state) => {
                            self.state = state;
                        }
                        Err(message) => err_state!(message),
                    };
                }
                Ok(Event::Text(ref e)) => {
                    match accumulator.text(e, self.state) {
                        Ok(state) => {
                            self.state = state;
                        }
                        Err(message) => err_state!(message),
                    };
                }
                Ok(Event::Empty(ref e) | Event::Start(ref e)) => {
                    match accumulator.empty_element(
                        e,
                        self.state,
                        reader.buffer_position() as usize,
                    ) {
                        Ok(state) => {
                            self.state = state;
                        }
                        Err(message) => err_state!(message),
                    }
                }
                Ok(Event::Eof) => {
                    log::trace!("Reached EOF");
                    self.state = MzMLParserState::EOF;
                    break;
                }
                Err(err) => match &err {
                    XMLError::IllFormed(IllFormedError::MismatchedEndTag {
                        expected,
                        found: _found,
                    }) => {
                        log::trace!("Expected {expected}, found {_found}");
                        if expected.is_empty() && self.state == MzMLParserState::Resume {
                            continue;
                        } else {
                            self.error = Some(Box::new(MzMLParserError::IncompleteElementError(
                                String::from_utf8_lossy(&self.buffer).to_string(),
                                self.state,
                            )));
                            self.state = MzMLParserState::ParserError;
                            log::trace!("Expected element {expected}, found {_found}");
                        }
                    }
                    XMLError::IllFormed(IllFormedError::UnmatchedEndTag(tag))
                        if (tag == "chromatogramList" || tag == "spectrumList") =>
                    {
                        // log::error!("list tag found in state {0}", self.state);
                        self.state = MzMLParserState::ParserError;
                        if tag.starts_with("chrom") {
                            self.error =
                                Some(Box::new(MzMLParserError::SectionOver("chromatogram")))
                        } else {
                            self.error = Some(Box::new(MzMLParserError::SectionOver("spectrum")))
                        }
                    }
                    e => {
                        log::trace!("Error {e} {e:?}");
                        self.error = Some(Box::new(MzMLParserError::IncompleteElementError(
                            e.to_string(),
                            self.state,
                        )));
                        self.state = MzMLParserState::ParserError;
                    }
                },
                _ => {}
            };
            offset += self.buffer.len();
            self.buffer.clear();
            match self.state {
                MzMLParserState::SpectrumDone
                | MzMLParserState::ChromatogramDone
                | MzMLParserState::ParserError => {
                    break;
                }
                _ => {}
            };
        }
        match self.state {
            MzMLParserState::SpectrumDone | MzMLParserState::ChromatogramDone => {
                Ok((accumulator, offset))
            }
            MzMLParserState::ParserError if self.error.is_some() => {
                Err(*self.error.take().unwrap())
            }
            MzMLParserState::ParserError if self.error.is_none() => {
                warn!(
                    "Terminated with ParserError but no error set: {:?}",
                    self.error
                );
                Ok((accumulator, offset))
            }
            MzMLParserState::EOF => Err(MzMLParserError::EOF),
            _ => Err(MzMLParserError::IncompleteSpectrum),
        }
    }

    /// Read the next spectrum into `spectrum`, replacing its previous contents.
    /// This allocates memory to build the spectrum's attributes but then moves it
    /// into `spectrum` rather than copying it.
    pub fn read_into(
        &mut self,
        spectrum: &mut MultiLayerSpectrum<C, D>,
    ) -> Result<usize, MzMLParserError> {
        let accumulator = MzMLSpectrumBuilder::<C, D>::with_detail_level(self.detail_level);
        match self.state {
            MzMLParserState::SpectrumDone => {
                self.state = MzMLParserState::Resume;
            }
            MzMLParserState::ParserError => {
                log::error!("Starting parsing from error: {:?}", self.error);
            }
            state if state > MzMLParserState::SpectrumDone => {
                log::error!(
                    "Attempting to start parsing a spectrum in state {}",
                    self.state
                );
            }
            _ => {}
        }
        match self._parse_into(accumulator) {
            Ok((accumulator, sz)) => {
                accumulator.into_spectrum(spectrum);
                if self.detail_level == DetailLevel::Full {
                    if let Err(e) = spectrum.try_build_peaks() {
                        log::debug!("Failed to eagerly load peaks from centroid spectrum: {e}");
                    }
                }
                Ok(sz)
            }
            Err(err) => {
                match &err {
                    MzMLParserError::EOF => {}
                    MzMLParserError::IncompleteElementError(_err, MzMLParserState::Resume) => {}
                    MzMLParserError::SectionOver(_) => {}
                    err => log::error!("Error while reading mzML spectrum: {err}"),
                };
                Err(err)
            }
        }
    }

    /// Read the next spectrum directly. Used to implement iteration.
    pub fn read_next(&mut self) -> Option<MultiLayerSpectrum<C, D>> {
        if self.state >= MzMLParserState::SpectrumListDone {
            return None;
        }
        let mut spectrum = MultiLayerSpectrum::<C, D>::default();
        match self.read_into(&mut spectrum) {
            Ok(_sz) => {
                if !matches!(self.state, MzMLParserState::SpectrumDone) {
                    None
                } else {
                    Some(spectrum)
                }
            }
            Err(err) => {
                match err {
                    MzMLParserError::EOF | MzMLParserError::SectionOver(_) => {}
                    err => {
                        trace!("Failed to read next spectrum: {err}");
                    }
                }
                None
            }
        }
    }

    fn _read_next_chromatogram(&mut self) -> Result<Chromatogram, MzMLParserError> {
        let accumulator = MzMLSpectrumBuilder::<C, D>::with_detail_level(self.detail_level);

        match self.state {
            MzMLParserState::ChromatogramDone => {
                self.state = MzMLParserState::Resume;
            }
            MzMLParserState::ParserError => {
                warn!("Starting parsing from error: {:?}", self.error);
            }
            state
                if state > MzMLParserState::ChromatogramDone
                    && state < MzMLParserState::Chromatogram =>
            {
                warn!(
                    "Attempting to start parsing a spectrum in state {}",
                    self.state
                );
            }
            _ => {}
        }
        match self._parse_into(accumulator) {
            Ok((accumulator, _sz)) => {
                if accumulator.is_chromatogram_entry() {
                    let mut chrom = Chromatogram::default();
                    accumulator.into_chromatogram(&mut chrom);
                    Ok(chrom)
                } else {
                    Err(MzMLParserError::UnknownError(self.state))
                }
            }
            Err(err) => {
                log::error!("Error while reading mzML chromatogram: {err}");
                Err(err)
            }
        }
    }

    pub fn reinterpret<C1: CentroidLike, D1: DeconvolutedCentroidLike>(
        self,
    ) -> Result<MzMLReaderType<R, C1, D1>, ReinterpretPeakTypesError> {
        let this: MzMLReaderType<R, C1, D1> = MzMLReaderType {
            centroid_type: PhantomData::<C1>::default(),
            deconvoluted_type: PhantomData::<D1>::default(),
            buffer: self.buffer,
            state: self.state,
            chromatogram_index: self.chromatogram_index,
            handle: self.handle,
            error: self.error,
            spectrum_index: self.spectrum_index,
            file_description: self.file_description,
            instrument_configurations: self.instrument_configurations,
            softwares: self.softwares,
            samples: self.samples,
            data_processings: self.data_processings,
            scan_settings: self.scan_settings,
            reference_param_groups: self.reference_param_groups,
            detail_level: self.detail_level,
            run: self.run,
            num_spectra: self.num_spectra,
            instrument_id_map: self.instrument_id_map,
        };
        Ok(this)
    }
}

/// When the underlying stream supports random access, this type can read the index at the end of
/// an `indexedmzML` document and use the offset map to jump to immediately jump to a specific spectrum
impl<
        R: SeekRead,
        C: CentroidLike + BuildFromArrayMap,
        D: DeconvolutedCentroidLike + BuildFromArrayMap,
    > MzMLReaderType<R, C, D>
{
    pub fn check_stream(&mut self, next_tag: &str) -> Result<bool, MzMLParserError> {
        let position = match self.stream_position() {
            Ok(pos) => pos,
            Err(err) => return Err(MzMLParserError::IOError(self.state, err)),
        };
        let mut reader = Reader::from_reader(&mut self.handle);
        reader.config_mut().trim_text(true);
        let matched_tag = match reader.read_event_into(&mut self.buffer) {
            Ok(event) => match event {
                Event::Start(ref e) => {
                    trace!(
                        "From {}, the next element started was {}",
                        position,
                        String::from_utf8_lossy(e.name().0)
                    );
                    e.name().0 == next_tag.as_bytes()
                }
                Event::End(ref e) => {
                    trace!(
                        "From {}, the next element ended was {}",
                        position,
                        String::from_utf8_lossy(e.name().0)
                    );
                    false
                }
                Event::Empty(ref e) => {
                    trace!(
                        "From {}, the next empty element was {}",
                        position,
                        String::from_utf8_lossy(e.name().0)
                    );
                    e.name().0 == next_tag.as_bytes()
                }
                Event::Text(ref e) => {
                    trace!(
                        "From {}, the next was a text node of {} bytes",
                        position,
                        e.len()
                    );
                    false
                }
                Event::Eof => {
                    trace!("From {}, the next was EOF", position);
                    false
                }
                e => {
                    trace!("From {}, the next was {:?}", position, e);
                    false
                }
            },
            Err(err) => {
                self.buffer.clear();
                return Err(MzMLParserError::XMLError(self.state, err));
            }
        };
        self.buffer.clear();
        match self.seek(SeekFrom::Start(position)) {
            Ok(_) => {}
            Err(err) => return Err(MzMLParserError::IOError(self.state, err)),
        }
        Ok(matched_tag)
    }

    pub fn get_chromatogram_by_id(&mut self, id: &str) -> Option<Chromatogram> {
        let offset = self.chromatogram_index.get(id)?;
        RestoreGuard::new(self).ok()?.then(|this| {
            this.seek(SeekFrom::Start(offset))
                .inspect_err(|e| {
                    log::error!("Failed to seek to chromatogram {id} at offset {offset}: {e}")
                })
                .ok()?;
            debug_assert!(
                this.check_stream("chromatogram").unwrap(),
                "The next XML tag was not `chromatogram`"
            );
            this.state = MzMLParserState::Resume;
            this._read_next_chromatogram().ok()
        })
    }

    pub fn get_chromatogram_by_index(&mut self, index: usize) -> Option<Chromatogram> {
        let result = RestoreGuard::new(self).ok()?.then(|guard| {
            let (_key, offset) = guard.chromatogram_index.get_index(index)?;
            guard
                .seek(SeekFrom::Start(offset))
                .inspect_err(|e| {
                    log::error!("Failed to seek to chromatogram {index} at offset {offset}: {e}")
                })
                .ok()?;
            debug_assert!(
                guard.check_stream("chromatogram").unwrap(),
                "The next XML tag was not `chromatogram`"
            );
            guard.state = MzMLParserState::Resume;
            guard._read_next_chromatogram().ok()
        });
        result
    }

    pub fn iter_chromatograms(&mut self) -> ChromatogramIter<'_, R, C, D> {
        ChromatogramIter::new(self)
    }

    pub fn parse_array_types(&mut self) -> Result<ArrayTypesCollector, MzMLParserError> {
        let pos = self
            .stream_position()
            .map_err(|e| MzMLParserError::IOError(self.state, e))?;
        let mut reader = Reader::from_reader(&mut self.handle);
        reader.config_mut().trim_text(true);
        let mut accumulator = ArrayTypesCollector::default();
        let mut state = self.state;
        loop {
            match reader.read_event_into(&mut self.buffer) {
                Ok(Event::Start(ref e)) if !is_empty_element(e) => {
                    state = accumulator.start_element(e, state)?;
                }
                Ok(Event::Empty(ref e) | Event::Start(ref e)) => {
                    accumulator.empty_element(e, state, reader.buffer_position() as usize)?;
                }
                Ok(Event::End(ref e)) => {
                    let el = accumulator.end_element(e, state)?;
                    match el {
                        MzMLParserState::Run => {
                            break;
                        }
                        _ => {}
                    };
                }
                Ok(Event::Eof) => {
                    break;
                }
                Ok(_) => {}
                Err(ref err) => match err {
                    XMLError::IllFormed(IllFormedError::MismatchedEndTag {
                        expected,
                        found: _found,
                    }) => {
                        if expected.is_empty() && state == MzMLParserState::Resume {
                            continue;
                        } else {
                            self.error = Some(Box::new(MzMLParserError::IncompleteElementError(
                                String::from_utf8_lossy(&self.buffer).to_string(),
                                state,
                            )));
                            state = MzMLParserState::ParserError;
                        }
                    }
                    _ => {
                        self.error = Some(Box::new(MzMLParserError::IncompleteElementError(
                            String::from_utf8_lossy(&self.buffer).to_string(),
                            state,
                        )));
                        state = MzMLParserState::ParserError;
                    }
                },
            }
            self.buffer.clear();
        }
        self.buffer.clear();
        self.seek(SeekFrom::Start(pos))
            .map_err(|e| MzMLParserError::IOError(state, e))?;
        Ok(accumulator)
    }
}

impl<
        R: SeekRead,
        C: CentroidLike + BuildFromArrayMap,
        D: DeconvolutedCentroidLike + BuildFromArrayMap,
    > ChromatogramSource for MzMLReaderType<R, C, D>
{
    fn get_chromatogram_by_id(&mut self, id: &str) -> Option<Chromatogram> {
        self.get_chromatogram_by_id(id)
    }

    fn get_chromatogram_by_index(&mut self, index: usize) -> Option<Chromatogram> {
        self.get_chromatogram_by_index(index)
    }

    fn count_chromatograms(&self) -> usize {
        self.chromatogram_index.len()
    }
}

/// [`MzMLReaderType`] instances are [`Iterator`]s over [`MultiLayerSpectrum`]
impl<
        R: io::Read,
        C: CentroidLike + BuildFromArrayMap,
        D: DeconvolutedCentroidLike + BuildFromArrayMap,
    > Iterator for MzMLReaderType<R, C, D>
{
    type Item = MultiLayerSpectrum<C, D>;

    fn next(&mut self) -> Option<Self::Item> {
        self.read_next()
    }
}

/// They can also be used to fetch specific spectra by ID, index, or start
/// time when the underlying file stream supports [`io::Seek`].
impl<
        R: SeekRead,
        C: CentroidLike + BuildFromArrayMap,
        D: DeconvolutedCentroidLike + BuildFromArrayMap,
    > SpectrumSource<C, D, MultiLayerSpectrum<C, D>> for MzMLReaderType<R, C, D>
{
    /// Retrieve a spectrum by it's native ID
    fn get_spectrum_by_id(&mut self, id: &str) -> Option<MultiLayerSpectrum<C, D>> {
        let offset = self.spectrum_index.get(id)?;
        RestoreGuard::new(self).ok()?.then(|this| {
            this.seek(SeekFrom::Start(offset))
                .map_err(|e| {
                    log::error!("Failed to retrieve spectrum {id} from offset {offset}: {e}")
                })
                .ok()?;
            debug_assert!(
                this.check_stream("spectrum").unwrap(),
                "The next XML tag was not `spectrum`"
            );
            this.state = MzMLParserState::Resume;
            this.read_next()
        })
    }

    /// Retrieve a spectrum by it's integer index
    fn get_spectrum_by_index(&mut self, index: usize) -> Option<MultiLayerSpectrum<C, D>> {
        let (_id, offset) = self.spectrum_index.get_index(index)?;
        RestoreGuard::new(self).ok()?.then(|this| {
            this.seek(SeekFrom::Start(offset))
                .map_err(|e| {
                    log::error!("Failed to retrieve spectrum {index} from offset {offset}: {e}")
                })
                .ok()?;
            debug_assert!(
                this.check_stream("spectrum").unwrap(),
                "The next XML tag was not `spectrum`"
            );
            this.state = MzMLParserState::Resume;
            this.read_next()
        })
    }

    /// Return the data stream to the beginning
    fn reset(&mut self) {
        self.state = MzMLParserState::Resume;
        self.seek(SeekFrom::Start(0))
            .expect("Failed to reset file stream");
    }

    fn get_index(&self) -> &OffsetIndex {
        if !self.spectrum_index.init {
            warn!("Attempting to use an uninitialized offset index on MzMLReaderType")
        }
        &self.spectrum_index
    }

    fn set_index(&mut self, index: OffsetIndex) {
        self.spectrum_index = index
    }

    fn detail_level(&self) -> &DetailLevel {
        &self.detail_level
    }

    fn set_detail_level(&mut self, detail_level: DetailLevel) {
        self.detail_level = detail_level;
    }
}

/// The iterator can also be updated to move to a different location in the
/// stream efficiently.
impl<
        R: SeekRead,
        C: CentroidLike + BuildFromArrayMap,
        D: DeconvolutedCentroidLike + BuildFromArrayMap,
    > RandomAccessSpectrumIterator<C, D, MultiLayerSpectrum<C, D>> for MzMLReaderType<R, C, D>
{
    fn start_from_id(&mut self, id: &str) -> Result<&mut Self, SpectrumAccessError> {
        match self._offset_of_id(id) {
            Some(offset) => match self.seek(SeekFrom::Start(offset)) {
                Ok(_) => {
                    self.state = MzMLParserState::Resume;
                    Ok(self)
                }
                Err(err) => Err(SpectrumAccessError::IOError(Some(err))),
            },
            None => Err(SpectrumAccessError::SpectrumIdNotFound(id.to_string())),
        }
    }

    fn start_from_index(&mut self, index: usize) -> Result<&mut Self, SpectrumAccessError> {
        match self._offset_of_index(index) {
            Some(offset) => match self.seek(SeekFrom::Start(offset)) {
                Ok(_) => {
                    self.state = MzMLParserState::Resume;
                    Ok(self)
                }
                Err(err) => Err(SpectrumAccessError::IOError(Some(err))),
            },
            None => Err(SpectrumAccessError::SpectrumIndexNotFound(index)),
        }
    }

    fn start_from_time(&mut self, time: f64) -> Result<&mut Self, SpectrumAccessError> {
        match self._offset_of_time(time) {
            Some(offset) => match self.seek(SeekFrom::Start(offset)) {
                Ok(_) => {
                    self.state = MzMLParserState::Resume;
                    Ok(self)
                }
                Err(err) => Err(SpectrumAccessError::IOError(Some(err))),
            },
            None => Err(SpectrumAccessError::SpectrumNotFound),
        }
    }
}

impl<
        R: SeekRead,
        C: CentroidLike + BuildFromArrayMap,
        D: DeconvolutedCentroidLike + BuildFromArrayMap,
    > ArrayTypeDiscovery for MzMLReaderType<R, C, D>
{
    fn discover_spectrum_arrays(&mut self) -> Option<HashMap<(ArrayType, Unit), usize>> {
        self.parse_array_types().ok().map(|v| v.spectrum_counts)
    }

    fn discover_chromatogram_arrays(&mut self) -> Option<HashMap<(ArrayType, Unit), usize>> {
        self.parse_array_types().ok().map(|v| v.chromatogrma_counts)
    }
}

#[derive(Debug, Error)]
enum IndexRecoveryOperation {
    #[error("An end-of-line character to byte offset mismatch is suspected, the offsets are potentially corrupted")]
    EOLMismatchSuspected,
    #[error("An IO error occurred while trying to verify the byte offset index")]
    IOFailure(
        #[from]
        #[source]
        io::Error,
    ),
}

impl<
        R: SeekRead,
        C: CentroidLike + BuildFromArrayMap,
        D: DeconvolutedCentroidLike + BuildFromArrayMap,
    > MzMLReaderType<R, C, D>
{
    /// Construct a new MzMLReaderType and build an offset index
    /// using [`Self::build_index`]
    pub fn new_indexed(file: R) -> MzMLReaderType<R, C, D> {
        Self::with_buffer_capacity_and_detail_level_indexed(file, BUFFER_SIZE, DetailLevel::Full)
    }

    fn _read_index(&mut self) {
        if let Err(err) = self.read_index_from_end() {
            debug!("Failed to read index from the end of the file: {}", err);
            match self.seek(SeekFrom::Start(0)) {
                Ok(_) => {
                    self.build_index().expect("Failed to build offset index");
                    return;
                }
                Err(error) => {
                    panic!(
                        "Unrecoverable IO Error during file pointer reset {} while handling {:?}",
                        error, err
                    );
                }
            }
        }
        match self.verify_index() {
            Ok(()) => {
                // No extra work required, the index checks out.
            }
            Err(e) => match e {
                IndexRecoveryOperation::EOLMismatchSuspected => {
                    warn!("Rebuilding index, EOL mismatch suspected");
                    self.seek(SeekFrom::Start(0)).unwrap_or_else(|e| {
                        panic!("An IO error occurred while trying to recover the index: {e}")
                    });
                    self.build_index().expect("Failed to build offset index");
                }
                IndexRecoveryOperation::IOFailure(err) => {
                    panic!("An IO error occurred while validating the index: {err}")
                }
            },
        }
    }

    fn verify_index(&mut self) -> Result<(), IndexRecoveryOperation> {
        let n = self.spectrum_index.len();
        trace!("Verifying offset index of length {n}");
        let position = self.handle.stream_position()?;
        if n > 0 {
            // Try to pick a spectrum that's close to the beginning of the file to avoid large
            // amounts of wasted scanning for non-linear files, but pick one far enough in it would
            // be affected by byte drift.
            let center = (n / 2).min(100);
            trace!("Checking offset of {center}th spectrum");
            let s = self
                .with_detail_level(DetailLevel::MetadataOnly)
                .get_spectrum_by_index(center);
            let s_found = s.is_some_and(|s| s.index() == center);
            if s_found {
                self.seek(SeekFrom::Start(position))?;
                return Ok(());
            } else {
                match self.handle.fill_buf() {
                    Ok(buf) => {
                        if let Some(i) = buf.iter().position(|b| *b == b'\r') {
                            if let Some(b2) = buf.get(i + 1) {
                                let has_windows_eol = *b2 == b'\n';
                                if has_windows_eol {
                                    warn!("Carriage return line endings detected and offset index is not valid");
                                    self.seek(SeekFrom::Start(position))?;
                                    return Err(IndexRecoveryOperation::EOLMismatchSuspected);
                                }
                            }
                        }
                    }
                    Err(e) => return Err(IndexRecoveryOperation::IOFailure(e)),
                }
            }
        }
        self.seek(SeekFrom::Start(position))?;
        Ok(())
    }

    pub fn with_buffer_capacity_and_detail_level_indexed(
        file: R,
        capacity: usize,
        detail_level: DetailLevel,
    ) -> MzMLReaderType<R, C, D> {
        let mut reader = Self::with_buffer_capacity_and_detail_level(file, capacity, detail_level);
        reader._read_index();
        reader
    }

    pub fn seek(&mut self, pos: SeekFrom) -> io::Result<u64> {
        self.handle.seek(pos)
    }

    pub fn stream_position(&mut self) -> io::Result<u64> {
        self.handle.stream_position()
    }

    /// Read the checksum from the end of an `indexedmzML` document
    pub fn read_checksum(&mut self) -> io::Result<Option<String>> {
        let current_position = self.handle.stream_position()?;

        self.handle.seek(SeekFrom::End(-200))?;
        let mut buf = Bytes::new();
        self.handle.read_to_end(&mut buf)?;

        let pattern = regex::Regex::new("<fileChecksum>([0-9a-zA-Z]+)</fileChecksum>").unwrap();
        if let Some(captures) = pattern.captures(&String::from_utf8_lossy(&buf)) {
            if let Some(hit) = captures.get(1) {
                self.handle.seek(SeekFrom::Start(current_position))?;
                return Ok(Some(hit.as_str().to_string()));
            }
        }

        self.handle.seek(SeekFrom::Start(current_position))?;
        Ok(None)
    }

    /// Read the offset index at the end of an `<indexedmzML>` document,
    /// though this index may be malformed in some older files.
    pub fn read_index_from_end(&mut self) -> Result<u64, MzMLIndexingError> {
        let mut indexer = IndexedMzMLIndexExtractor::new();
        let current_position = match self.handle.stream_position() {
            Ok(position) => position,
            Err(err) => return Err(MzMLIndexingError::IOError(err)),
        };
        let offset = match indexer.find_offset_from_reader(&mut self.handle) {
            Ok(offset) => {
                if let Some(offset) = offset {
                    offset
                } else {
                    return Err(MzMLIndexingError::OffsetNotFound);
                }
            }
            Err(err) => return Err(err),
        };
        let mut indexer_state = IndexParserState::Start;
        self.handle
            .seek(SeekFrom::Start(offset))
            .expect("Failed to seek to the index offset");

        let mut reader = Reader::from_reader(&mut self.handle);
        reader.config_mut().trim_text(true);

        loop {
            match reader.read_event_into(&mut self.buffer) {
                Ok(Event::Start(ref e)) => {
                    match indexer.start_element(e, indexer_state) {
                        Ok(state) => {
                            indexer_state = state;
                            if matches!(indexer_state, IndexParserState::Done) {
                                break;
                            }
                        }
                        Err(err) => return Err(err),
                    };
                }
                Ok(Event::End(ref e)) => {
                    match indexer.end_element(e, indexer_state) {
                        Ok(state) => {
                            indexer_state = state;
                        }
                        Err(err) => return Err(err),
                    };
                }
                Ok(Event::Text(ref e)) => {
                    match indexer.text(e, indexer_state) {
                        Ok(state) => {
                            indexer_state = state;
                        }
                        Err(message) => return Err(MzMLIndexingError::XMLError(message)),
                    };
                }
                Ok(Event::Eof) => {
                    break;
                }
                Err(err) => return Err(MzMLIndexingError::XMLError(err)),
                _ => {}
            }
        }
        self.buffer.clear();
        if !self.index_fits(&indexer) {
            debug!("The index at the end of the file does not fit it");
            self.handle.seek(SeekFrom::Start(current_position))?;
            return Err(MzMLIndexingError::OffsetNotFound);
        }
        self.spectrum_index = indexer.spectrum_index;
        self.spectrum_index.init = true;
        *self.chromatogram_index = indexer.chromatogram_index;
        self.chromatogram_index.init = true;
        self.handle.seek(SeekFrom::Start(current_position))?;
        Ok(self.spectrum_index.len() as u64)
    }

    /// Check that the index is complete, and that its first and last entries lead to their elements.
    /// A file that was changed after it was indexed still has the old offsets.
    fn index_fits(&mut self, indexer: &IndexedMzMLIndexExtractor) -> bool {
        let spectra = &indexer.spectrum_index.offsets;
        let chromatograms = &indexer.chromatogram_index.offsets;
        if indexer.incomplete || (spectra.is_empty() && chromatograms.is_empty()) {
            return false;
        }
        for (tag, offsets) in [("spectrum", spectra), ("chromatogram", chromatograms)] {
            for (_, offset) in offsets.first().into_iter().chain(offsets.last()) {
                let found = self.handle.seek(SeekFrom::Start(*offset)).is_ok()
                    && matches!(self.check_stream(tag), Ok(true));
                if !found {
                    return false;
                }
            }
        }
        true
    }

    /// Builds an offset index to each `<spectrum>` and `<chromatogram>` XML element
    /// by doing a fast pre-scan of the XML file.
    pub fn build_index(&mut self) -> io::Result<u64> {
        super::build_record_index(
            &mut self.handle,
            &mut self.spectrum_index,
            &mut self.chromatogram_index,
            &mut self.buffer,
        )
    }
}

impl<C: CentroidLike + BuildFromArrayMap, D: DeconvolutedCentroidLike + BuildFromArrayMap>
    MZFileReader<C, D, MultiLayerSpectrum<C, D>> for MzMLReaderType<fs::File, C, D>
{
    fn open_file(source: fs::File) -> io::Result<Self> {
        Ok(Self::new_indexed(source))
    }

    fn construct_index_from_stream(&mut self) -> u64 {
        trace!("Constructing index from stream");
        if let Ok(count) = self.read_index_from_end() {
            trace!("Read {count} index entries from the end of the file");
            count
        } else {
            self.seek(SeekFrom::Start(0)).unwrap();
            if self.spectrum_index.is_empty() && !self.spectrum_index.init {
                self.build_index()
                    .expect("Failed to build index from stream")
            } else {
                trace!("Index already constructed, skipping full scan");
                self.spectrum_index.len() as u64
            }
        }
    }
}

impl<R: Read, C: CentroidLike, D: DeconvolutedCentroidLike> MSDataFileMetadata
    for MzMLReaderType<R, C, D>
{
    crate::impl_metadata_trait!();

    fn spectrum_count_hint(&self) -> Option<u64> {
        self.num_spectra
    }

    fn set_spectrum_count_hint(&mut self, _value: Option<u64>) {
        self.num_spectra = _value;
    }
}

/// A specialization of [`MzMLReaderType`] for the default peak types, for common use.
pub type MzMLReader<R> = MzMLReaderType<R, CentroidPeak, DeconvolutedPeak>;

pub(crate) fn is_mzml(buf: &[u8]) -> bool {
    let mut bufread = BufReader::new(io::Cursor::new(buf));
    let mut reader = Reader::from_reader(&mut bufread);
    let mut buffer = Vec::new();
    loop {
        match reader.read_event_into(&mut buffer) {
            Ok(Event::Start(ref e)) => {
                let elt_name = e.name();
                match elt_name.as_ref() {
                    b"mzML" => return true,
                    b"indexedmzML" => return true,
                    _ => {}
                }
            }
            Ok(Event::Eof) => return false,
            Ok(_) => {}
            Err(_) => return false,
        }
    }
}

pub struct ChromatogramIter<
    'a,
    R: SeekRead,
    C: CentroidLike + BuildFromArrayMap,
    D: DeconvolutedCentroidLike + BuildFromArrayMap,
> {
    reader: &'a mut MzMLReaderType<R, C, D>,
    index: usize,
}

impl<
        'a,
        R: SeekRead,
        C: CentroidLike + BuildFromArrayMap,
        D: DeconvolutedCentroidLike + BuildFromArrayMap,
    > ChromatogramIter<'a, R, C, D>
{
    pub fn new(reader: &'a mut MzMLReaderType<R, C, D>) -> Self {
        Self { reader, index: 0 }
    }
}

impl<
        R: SeekRead,
        C: CentroidLike + BuildFromArrayMap,
        D: DeconvolutedCentroidLike + BuildFromArrayMap,
    > Iterator for ChromatogramIter<'_, R, C, D>
{
    type Item = Chromatogram;

    fn next(&mut self) -> Option<Self::Item> {
        if self.index < self.reader.chromatogram_index.len() {
            let result = self.reader.get_chromatogram_by_index(self.index);
            self.index += 1;
            result
        } else {
            None
        }
    }
}

#[cfg(test)]
mod test {
    use super::super::reading_shared::with_end_tags;
    use super::*;
    use crate::io::traits::SpectrumGrouping;
    use crate::params::ControlledVocabulary;
    use crate::spectrum::spectrum_types::SpectrumLike;
    use std::fs;
    use std::path;

    #[test]
    fn test_read_into_replaces_spectrum() {
        for level in [DetailLevel::Full, DetailLevel::MetadataOnly] {
            let mut reader = MzMLReader::open_path("test/data/small.mzML").unwrap();
            let mut reference = MzMLReader::open_path("test/data/small.mzML").unwrap();
            reader.set_detail_level(level);
            reference.set_detail_level(level);
            let mut spectrum = MultiLayerSpectrum::default();
            for _ in 0..48 {
                let expected = reference.read_next().unwrap();
                reader.read_into(&mut spectrum).unwrap();
                assert_eq!(spectrum.description, expected.description);
                assert_eq!(spectrum.peaks, expected.peaks);
                assert_eq!(spectrum.deconvoluted_peaks, expected.deconvoluted_peaks);
                let actual = spectrum.arrays.as_ref().unwrap();
                let expected = expected.arrays.as_ref().unwrap();
                assert_eq!(actual.len(), expected.len());
                for (name, array) in expected.iter() {
                    let actual = actual.get(name).unwrap();
                    assert_eq!(actual.dtype, array.dtype);
                    assert_eq!(actual.compression, array.compression);
                    assert_eq!(actual.unit, array.unit);
                    assert_eq!(actual.params, array.params);
                    assert!(actual.data() == array.data());
                }
            }
        }
    }

    fn test_metadata<T: MSDataFileMetadata>(reader: &T) {
        assert_eq!(reader.data_processings().len(), 1);
        assert_eq!(reader.instrument_configurations().len(), 2);
        assert_eq!(reader.softwares().len(), 2);
        assert_eq!(reader.file_description().source_files.len(), 1);
        assert_eq!(reader.file_description().contents.len(), 2);

        assert!(reader
            .file_description()
            .get_param_by_accession("MS:1000579")
            .is_some());
        assert_eq!(reader.file_description().source_files[0].name, "small.RAW");

        assert!(reader.file_description().has_ms1_spectra());
        assert!(reader.file_description().has_msn_spectra());
        assert!(reader.file_description().has_contents());
        assert!(reader
            .file_description()
            .source_files
            .first()
            .unwrap()
            .native_id_format()
            .is_some());

        let config = reader.instrument_configurations().get(&0).unwrap();
        let comp = config.iter().find_map(|c| c.mass_analyzer()).unwrap();
        assert_eq!(comp.name(), "fourier transform ion cyclotron resonance");
        assert_eq!(
            config.components.get(1).unwrap().name(),
            Some("fourier transform ion cyclotron resonance")
        );

        let comp = config.iter().find_map(|c| c.detector()).unwrap();
        assert_eq!(comp.name(), "inductive detector");
        assert_eq!(
            config.components.get(2).unwrap().name(),
            Some("inductive detector")
        );

        let comp = config.iter().find_map(|c| c.ionization_type()).unwrap();
        assert_eq!(comp.name(), "electrospray ionization");
        assert_eq!(
            config.components.first().unwrap().name(),
            Some("electrospray ionization")
        );

        for comp in config.iter() {
            assert!(!comp.parent_types().is_empty());
        }

        assert_eq!(config.len(), 3);
        assert!(!config.is_empty());
        assert_eq!(config.last().unwrap().order, 3);

        assert_eq!(reader.samples().first().unwrap().number(), None);

        let run = reader.run_description().unwrap();
        let time = run.start_time.unwrap();
        let time = time.to_zoned_datetime(jiff::tz::TimeZone::UTC);
        assert_eq!(time.year(), 2005);
        assert_eq!(time.day(), 20);
        assert_eq!(time.hour(), 18);
    }

    #[test_log::test]
    fn reader_from_file() {
        let path = path::Path::new("./test/data/small.mzML");
        let file = fs::File::open(path).expect("Test file doesn't exist");
        let mut reader = MzMLReaderType::<_, CentroidPeak, DeconvolutedPeak>::new(file);
        let mut ms1_count = 0;
        let mut msn_count = 0;

        test_metadata(&reader);
        test_metadata(&reader.iter());

        for scan in reader {
            let level = scan.ms_level();
            if level == 1 {
                ms1_count += 1;
            } else {
                msn_count += 1;
            }
        }
        assert_eq!(ms1_count, 14);
        assert_eq!(msn_count, 34);
    }

    #[test_log::test]
    fn reader_from_file_indexed() {
        let path = path::Path::new("./test/data/small.mzML");
        let file = fs::File::open(path).expect("Test file doesn't exist");
        let mut reader = MzMLReaderType::<_, CentroidPeak, DeconvolutedPeak>::new_indexed(file);

        let n = reader.len();
        assert_eq!(n, 48);

        let mut ms1_count = 0;
        let mut msn_count = 0;

        for i in (0..n).rev() {
            let scan = reader.get_spectrum_by_index(i).expect("Missing spectrum");
            let level = scan.ms_level();
            if level == 1 {
                ms1_count += 1;
            } else {
                msn_count += 1;
            }
        }
        assert_eq!(ms1_count, 14);
        assert_eq!(msn_count, 34);

        test_metadata(&reader);
    }

    #[test]
    fn reader_from_path() {
        let path = path::Path::new("./test/data/small.mzML");
        let mut reader = MzMLReaderType::<_, CentroidPeak, DeconvolutedPeak>::open_path(path)
            .expect("Test file doesn't exist?");

        let n = reader.len();
        assert_eq!(n, 48);

        let mut ms1_count = 0;
        let mut msn_count = 0;

        for i in (0..n).rev() {
            let scan = match reader.get_spectrum_by_index(i) {
                Some(scan) => scan,
                None => {
                    if let Some(offset) = reader._offset_of_index(i) {
                        panic!(
                            "Failed to locate spectrum {} at offset {}, parser state {:?}",
                            i, offset, reader.state,
                        );
                    } else {
                        panic!("Failed to locate spectrum or offset {}", i);
                    }
                }
            };
            let filter_string = scan
                .acquisition()
                .first_scan()
                .unwrap()
                .get_param_by_accession("MS:1000512")
                .unwrap();
            let configs = scan.acquisition().instrument_configuration_ids();
            let conf = configs[0];
            if filter_string.value.to_string().contains("ITMS") {
                assert_eq!(conf, 1);
            } else {
                assert_eq!(conf, 0);
            }
            let level = scan.ms_level();
            if level == 1 {
                ms1_count += 1;
            } else {
                msn_count += 1;
            }
        }
        assert_eq!(ms1_count, 14);
        assert_eq!(msn_count, 34);
    }

    #[test]
    fn grouped_iteration() {
        let path = path::Path::new("./test/data/small.mzML");
        let mut reader = MzMLReaderType::<_, CentroidPeak, DeconvolutedPeak>::open_path(path)
            .expect("Test file doesn't exist?");

        let n = reader.len();
        assert_eq!(n, 48);

        let mut ms1_count = 0;
        let mut msn_count = 0;

        for group in reader.groups() {
            ms1_count += group.precursor.is_some() as usize;
            msn_count += group.products.len();
        }
        assert_eq!(ms1_count, 14);
        assert_eq!(msn_count, 34);

        test_metadata(&reader.groups());
    }

    #[test_log::test]
    fn find_offset() -> io::Result<()> {
        let path = path::Path::new("./test/data/small.mzML");
        let mut f = fs::File::open(path)?;

        let mut index = IndexedMzMLIndexExtractor::new();
        if let Ok(offset) = index.find_offset_from_reader(&mut f) {
            if let Some(offset) = offset {
                assert_eq!(offset, 3417691);
            } else {
                panic!("Failed to parse offset from element")
            }
        } else {
            panic!("Failed to find offset element")
        }

        Ok(())
    }

    #[test_log::test]
    fn read_index() -> io::Result<()> {
        let path = path::Path::new("./test/data/read_index_of.mzML");
        let file = fs::File::open(path)?;
        let mut reader = MzMLReader::new(file);
        match reader.read_index_from_end() {
            Ok(_count) => {}
            Err(err) => {
                panic!("Failed to parse out index {:?}", err);
            }
        };
        assert!(!reader.spectrum_index.is_empty());
        let mut reader2 = MzMLReader::new(fs::File::open(path)?);
        reader2.build_index().expect("Failed to build offset index");
        for (k, v) in reader2.spectrum_index.iter() {
            let v2 = reader.spectrum_index.get(k);
            assert_eq!(v2, Some(*v));
        }
        let checksum = reader2.read_checksum()?;
        assert_eq!(
            checksum,
            Some("148ffca890b2bc1701be942a91d7d8aad56c9557".to_string())
        );
        Ok(())
    }

    #[test_log::test]
    fn read_index_raw() -> io::Result<()> {
        let path = path::Path::new("./test/data/read_index_of.mzML");
        let file = fs::File::open(path)?;
        let mut reader = io::BufReader::new(file);

        let mut indexer = IndexedMzMLIndexExtractor::new();
        let offset = indexer
            .find_offset_from_reader(&mut reader)?
            .expect("Failed to find index offset");

        assert_eq!(3548711, offset);

        let stream_pos = reader.seek(SeekFrom::Start(offset))?;

        assert_eq!(offset, stream_pos);

        let mut buf = [0u8; 500];
        reader.read_exact(&mut buf)?;

        let decoded = String::from_utf8_lossy(&buf);
        let needle = r#"<indexList count="2">
<index name="spectrum">
<offset idRef="controllerType=0 controllerNumber=1 scan=1">5003</offset>
<offset idRef="controllerType=0 controllerNumber=1 scan=2">260791</offset>
<offset idRef="controllerType=0 controllerNumber=1 scan=3">451106</offset>
<offset idRef="controllerType=0 controllerNumber=1 scan=4">461270</offset>
<offset idRef="controllerType=0 controllerNumber=1 scan=5">476248</offset>
"#;
        for line in needle.split('\n') {
            assert!(
                decoded.contains(line),
                "Failed to find {} in {}",
                line,
                decoded
            );
        }

        Ok(())
    }

    #[test]
    fn test_random_access_iterator() -> io::Result<()> {
        let path = path::Path::new("./test/data/small.mzML");
        let mut reader = MzMLReaderType::<_, CentroidPeak, DeconvolutedPeak>::open_path(path)?;
        let mut counter = 0;
        // use an externally managed iterator, not the reader's own iterator trait
        for scan in reader.iter().start_from_index(30).expect("Seek failed") {
            counter += 1;
            assert!(scan.index() >= 30);
        }
        let n = reader.len();
        assert_eq!(n, counter + 30);

        // now exhaust the reader
        reader.reset();
        let mut i = 0;
        while let Some(_) = reader.next() {
            i += 1
        }
        // jump the reader back to the beginning and re-traverse it.
        let reread_count = reader.start_from_index(0)?.count();

        assert_eq!(n, i);
        assert_eq!(n, reread_count);
        Ok(())
    }

    #[test]
    fn test_random_access_failure() -> io::Result<()> {
        let path = path::Path::new("./test/data/small.mzML");
        let mut reader = MzMLReaderType::<_, CentroidPeak, DeconvolutedPeak>::open_path(path)?;

        let offset = reader._offset_of_index(20).unwrap().saturating_sub(200);
        reader.seek(SeekFrom::Start(offset))?;

        let found = reader.check_stream("spectrum")?;
        assert!(!found);

        let offset = reader._offset_of_index(20).unwrap();
        reader.seek(SeekFrom::Start(offset))?;
        let found = reader.check_stream("spectrum")?;
        assert!(found);
        Ok(())
    }

    #[test]
    fn test_get_by_index() -> io::Result<()> {
        let path = path::Path::new("./test/data/small.mzML");
        let mut reader = MzMLReader::open_path(path)?;
        let scan = reader.get_spectrum_by_index(0).unwrap();
        assert_eq!(scan.index(), 0);

        let scan = reader.get_spectrum_by_index(10).unwrap();
        assert_eq!(scan.index(), 10);

        let scan = reader.get_spectrum_by_index(30).unwrap();
        assert_eq!(scan.index(), 30);
        Ok(())
    }

    #[test]
    fn test_with_detail_level() -> io::Result<()> {
        let path = path::Path::new("./test/data/small.mzML");
        let mut reader = MzMLReader::open_path(path)?;
        assert_eq!(*reader.detail_level(), DetailLevel::Full);

        let scan_full = reader.get_spectrum_by_index(0).unwrap();
        scan_full
            .arrays
            .as_ref()
            .unwrap()
            .iter()
            .for_each(|(_, v)| {
                assert!(matches!(v.compression, BinaryCompressionType::Decoded));
            });

        reader.set_detail_level(DetailLevel::Lazy);
        let scan_lazy = reader.get_spectrum_by_index(0).unwrap();
        scan_lazy
            .arrays
            .as_ref()
            .unwrap()
            .iter()
            .for_each(|(_, v)| {
                assert!(matches!(v.compression, BinaryCompressionType::Zlib));
            });

        reader.detail_level = DetailLevel::MetadataOnly;
        let scan_lazy = reader.get_spectrum_by_index(0).unwrap();
        scan_lazy
            .arrays
            .as_ref()
            .unwrap()
            .iter()
            .for_each(|(_, v)| {
                assert!(matches!(v.compression, BinaryCompressionType::Zlib));
                assert!(v.data().is_empty());
            });

        Ok(())
    }

    #[test]
    fn test_time_lookup_detail_level() -> io::Result<()> {
        let mut reader = MzMLReader::open_path("test/data/small.mzML")?;
        for level in [
            DetailLevel::Full,
            DetailLevel::Lazy,
            DetailLevel::MetadataOnly,
        ] {
            reader.set_detail_level(level);
            for index in [0, 24, 47] {
                let expected = reader.get_spectrum_by_index(index).unwrap();
                let actual = reader.get_spectrum_by_time(expected.start_time()).unwrap();
                assert_eq!(actual.description, expected.description);
                assert_eq!(*reader.detail_level(), level);
                let actual = actual.arrays.as_ref().unwrap();
                let expected = expected.arrays.as_ref().unwrap();
                assert_eq!(actual.len(), expected.len());
                for (name, expected) in expected.iter() {
                    let actual = actual.get(name).unwrap();
                    assert!(
                        actual.data() == expected.data(),
                        "array {name:?}, detail {level:?}"
                    );
                    assert_eq!(actual.dtype, expected.dtype);
                    assert_eq!(actual.compression, expected.compression);
                    assert_eq!(actual.unit, expected.unit);
                    assert_eq!(actual.params, expected.params);
                }
            }
            let left = reader.get_spectrum_by_index(23).unwrap();
            let right = reader.get_spectrum_by_index(24).unwrap();
            let time = left.start_time() + (right.start_time() - left.start_time()) * 0.75;
            assert_eq!(reader.get_spectrum_by_time(time).unwrap().id(), right.id());
        }
        Ok(())
    }

    #[test]
    fn test_random_start() -> io::Result<()> {
        let path = path::Path::new("./test/data/batching_test.mzML");
        let mut reader = MzMLReader::open_path(path)?;

        let scan = reader
            .start_from_id("controllerType=0 controllerNumber=1 scan=25869")?
            .next()
            .unwrap();
        assert_eq!(scan.id(), "controllerType=0 controllerNumber=1 scan=25869");

        let scan2 = reader.start_from_index(scan.index())?.next().unwrap();
        assert_eq!(scan.index(), scan2.index());

        let scan2 = reader.start_from_time(scan.start_time())?.next().unwrap();
        assert_eq!(scan.start_time(), scan2.start_time());
        Ok(())
    }

    #[test]
    fn test_interleaved_groups() -> io::Result<()> {
        let path = path::Path::new("./test/data/batching_test.mzML");
        let mut reader = MzMLReader::open_path(path)?;
        let groups: Vec<_> = reader.groups().collect();
        let grp = &groups[10];
        let prec = grp.precursor().unwrap();
        assert_eq!(prec.id(), "controllerType=0 controllerNumber=1 scan=25869");
        assert_eq!(prec.index(), 129);
        let min_msn_idx = grp
            .products()
            .iter()
            .map(|scan| scan.index())
            .min()
            .unwrap();
        assert_eq!(min_msn_idx, 142);
        assert_eq!(groups.len(), 188);

        reader.reset();
        let mut it = reader.groups();

        RandomAccessSpectrumGroupingIterator::start_from_id(
            &mut it,
            "controllerType=0 controllerNumber=1 scan=25869",
        )?;
        let grp2 = it.next().unwrap();
        assert_eq!(
            grp2.precursor().map(|s| s.description()),
            grp.precursor().map(|s| s.description())
        );
        for (a, b) in grp2
            .products()
            .iter()
            .map(|s| s.description())
            .zip(grp.products().iter().map(|s| s.description()))
        {
            assert_eq!(*a, *b)
        }

        RandomAccessSpectrumGroupingIterator::start_from_index(
            &mut it,
            grp.precursor().unwrap().index(),
        )?;
        let grp2 = it.next().unwrap();
        assert_eq!(
            grp2.precursor().map(|s| s.description()),
            grp.precursor().map(|s| s.description())
        );
        for (a, b) in grp2
            .products()
            .iter()
            .map(|s| s.description())
            .zip(grp.products().iter().map(|s| s.description()))
        {
            assert_eq!(*a, *b)
        }

        RandomAccessSpectrumGroupingIterator::start_from_time(
            &mut it,
            grp.precursor().unwrap().start_time(),
        )?;
        let grp2 = it.next().unwrap();
        assert_eq!(
            grp2.precursor().map(|s| s.description()),
            grp.precursor().map(|s| s.description())
        );
        for (a, b) in grp2
            .products()
            .iter()
            .map(|s| s.description())
            .zip(grp.products().iter().map(|s| s.description()))
        {
            assert_eq!(*a, *b)
        }
        Ok(())
    }

    #[test_log::test]
    fn test_interleaved_into_groups() -> io::Result<()> {
        let path = path::Path::new("./test/data/batching_test.mzML");
        let reader = MzMLReader::open_path(path)?;
        let groups: Vec<_> = reader.into_groups().collect();
        let grp = &groups[10];
        let prec = grp.precursor().unwrap();
        assert_eq!(prec.id(), "controllerType=0 controllerNumber=1 scan=25869");
        assert_eq!(prec.index(), 129);
        let min_msn_idx = grp
            .products()
            .iter()
            .map(|scan| scan.index())
            .min()
            .unwrap();
        assert_eq!(min_msn_idx, 142);
        assert_eq!(groups.len(), 188);
        Ok(())
    }

    #[test]
    fn test_empty_param_group() {
        let text = fs::read_to_string("test/data/small.mzML").unwrap();
        let end_tag = "</referenceableParamGroup>";
        let start = text.find("<referenceableParamGroup ").unwrap();
        let end = text.find(end_tag).unwrap() + end_tag.len();
        for group in [
            r#"<referenceableParamGroup id="CommonInstrumentParams"/>"#,
            r#"<referenceableParamGroup id="CommonInstrumentParams"></referenceableParamGroup>"#,
        ] {
            let input = format!("{}{group}{}", &text[..start], &text[end..]);
            let mut reader = MzMLReader::new(io::Cursor::new(&input));
            let run = reader.run_description().unwrap();
            assert_eq!(run.id.as_deref(), Some("small"));
            assert_eq!(reader.instrument_configurations().len(), 2);
            assert_eq!(reader.by_ref().count(), 48);
        }
    }

    #[cfg(feature = "numpress")]
    #[test]
    fn test_numpress_declared_type() -> io::Result<()> {
        let float32 = r#"<cvParam cvRef="MS" accession="MS:1000521" name="32-bit float"/>"#;
        let mut reader = MzMLReader::open_path("test/data/small.mzML")?;
        let spectrum = reader.next().unwrap();
        for (compression, declared) in [
            (BinaryCompressionType::NumpressLinear, float32),
            (BinaryCompressionType::NumpressLinear, ""),
            (BinaryCompressionType::NumpressLinearZlib, float32),
            (BinaryCompressionType::NumpressSLOF, ""),
            (BinaryCompressionType::NumpressPIC, ""),
        ] {
            let mut bytes = Vec::new();
            let mut writer = crate::MzMLWriter::new_with_index(&mut bytes, false);
            writer.set_compression_method(
                ArrayType::MZArray,
                BinaryDataArrayType::Float64,
                compression,
            );
            writer.copy_metadata_from(&reader);
            writer.set_spectrum_count(1);
            writer.write(&spectrum).unwrap();
            writer.close()?;
            drop(writer);

            // The m/z array comes first, and is declared as 64-bit floats
            let text = String::from_utf8(bytes).unwrap();
            let start = text.find(r#"<cvParam accession="MS:1000523""#).unwrap();
            let end = start + text[start..].find("/>").unwrap() + 2;
            let input = format!("{}{declared}{}", &text[..start], &text[end..]);

            let expected = MzMLReader::new(io::Cursor::new(&text)).next().unwrap();
            let actual = MzMLReader::new(io::Cursor::new(&input)).next().unwrap();
            let expected = expected.raw_arrays().unwrap().mzs()?;
            let actual = actual.raw_arrays().unwrap().mzs()?;
            assert_eq!(expected.len(), 19913);
            assert_eq!(actual, expected, "{compression:?}");
        }
        Ok(())
    }

    #[test]
    fn test_empty_elements_with_end_tags() -> io::Result<()> {
        let text = with_end_tags(&fs::read_to_string("test/data/small.mzML")?);
        let mut expected = MzMLReader::open_path("test/data/small.mzML")?;
        let mut reader = MzMLReader::new(io::Cursor::new(&text));
        assert_eq!(reader.file_description(), expected.file_description());
        assert_eq!(reader.softwares(), expected.softwares());
        assert_eq!(reader.data_processings(), expected.data_processings());
        assert_eq!(
            reader.instrument_configurations(),
            expected.instrument_configurations()
        );
        let types = reader.parse_array_types().unwrap().spectrum_counts;
        assert_eq!(types, expected.parse_array_types().unwrap().spectrum_counts);

        let mut n = 0;
        for (a, b) in reader.by_ref().zip(expected.by_ref()) {
            assert_eq!(a.description(), b.description());
            let (a, b) = (a.arrays.unwrap(), b.arrays.unwrap());
            assert_eq!(a.mzs()?, b.mzs()?);
            assert_eq!(a.intensities()?, b.intensities()?);
            n += 1;
        }
        assert_eq!(n, 48);
        Ok(())
    }

    #[test]
    fn test_self_closing_elements() {
        let mut text = fs::read_to_string("test/data/small.mzML").unwrap();
        for (previous, element) in [
            ("</software>", r#"<software id="MSFragger" version="4.2"/>"#),
            ("</detector>", r#"<detector order="4"/>"#),
            ("</scan>", r#"<scan spectrumRef="frame=2 scan=648"/>"#),
        ] {
            let end = text.find(previous).unwrap() + previous.len();
            text.insert_str(end, element);
        }
        let mut expected = MzMLReader::open_path("test/data/small.mzML").unwrap();
        let mut reader = MzMLReader::new(io::Cursor::new(&text));
        assert_eq!(reader.softwares().len(), expected.softwares().len() + 1);
        assert!(reader.softwares().iter().any(|s| s.id == "MSFragger"));
        let components = &reader.instrument_configurations()[&0].components;
        assert_eq!(components.last().unwrap().order, 4);

        let spectrum = reader.next().unwrap();
        let scans = &spectrum.acquisition().scans;
        assert_eq!(scans.len(), 2);
        assert_eq!(scans[0], expected.next().unwrap().acquisition().scans[0]);
        assert_eq!(
            scans[1].spectrum_reference.as_deref(),
            Some("frame=2 scan=648")
        );
        assert_eq!(reader.count(), 47);
    }

    #[test]
    fn test_older_unit_name() {
        let text = fs::read_to_string("test/data/small.mzML").unwrap();
        // ThermoRawFileParser and Proteome Discoverer write the older name of this unit
        for unit in [
            r#"unitAccession="MS:1000131" unitName="number of counts""#,
            r#"unitName="number of counts" unitAccession="MS:1000131""#,
        ] {
            let current = r#"unitAccession="MS:1000131" unitName="number of detector counts""#;
            let input = text.replace(current, unit);
            let spectrum = MzMLReader::new(io::Cursor::new(&input)).next().unwrap();
            let arrays = spectrum.raw_arrays().unwrap();
            let array = arrays.get(&ArrayType::IntensityArray).unwrap();
            assert_eq!(array.unit, Unit::DetectorCounts, "{unit}");
            let mut params = spectrum.params().iter();
            let param = params.find(|p| p.name == "base peak intensity");
            assert_eq!(param.unwrap().unit, Unit::DetectorCounts, "{unit}");
        }
    }

    #[test]
    fn test_wrong_index_is_rebuilt() {
        let text = fs::read_to_string("test/data/small.mzML").unwrap();
        let (_, offset) = text.rsplit_once("<indexListOffset>").unwrap();
        let (offset, _) = offset.split_once('<').unwrap();
        let (_, tic) = text.rsplit_once(r#"<offset idRef="TIC">"#).unwrap();
        let (tic, _) = tic.split_once('<').unwrap();
        for input in [
            // The index is said to start after the end of the file
            text.replace(&format!(">{offset}<"), ">99999999<"),
            // The chromatogram is somewhere else
            text.replace(&format!(">{tic}<"), ">5000<"),
            // An entry has no ID
            text.replace(r#"<offset idRef="TIC">"#, r#"<offset idxRef="TIC">"#),
        ] {
            assert_ne!(input, text);
            let mut reader = MzMLReader::new_indexed(io::Cursor::new(&input));
            assert_eq!(reader.len(), 48);
            assert_eq!(reader.get_spectrum_by_index(47).unwrap().index(), 47);
            assert_eq!(reader.get_chromatogram_by_id("TIC").unwrap().id(), "TIC");
        }
    }

    #[test]
    fn test_build_index_finds_chromatograms() -> io::Result<()> {
        let text = fs::read_to_string("test/data/small.mzML")?;
        let between = |from: &str, to: &str| {
            let start = text.find(from).unwrap();
            start..text.find(to).unwrap() + to.len()
        };
        let unindexed = &text[between("<mzML ", "</mzML>")];
        let no_spectra = unindexed.replace(&text[between("<spectrumList ", "</spectrumList>")], "");

        let mut reference = MzMLReader::open_path("test/data/small.mzML")?;
        let expected = reference.get_chromatogram_by_id("TIC").unwrap();
        for (input, n) in [(unindexed, 48), (&no_spectra, 0)] {
            let mut reader = MzMLReader::new_indexed(io::Cursor::new(input));
            assert_eq!(reader.len(), n);
            assert_eq!(reader.by_ref().count(), n);
            assert_eq!(reader.count_chromatograms(), 1);
            for actual in [
                reader.get_chromatogram_by_id("TIC").unwrap(),
                reader.get_chromatogram_by_index(0).unwrap(),
            ] {
                assert_eq!(actual.time()?, expected.time()?);
                assert_eq!(actual.intensity()?, expected.intensity()?);
            }
        }
        Ok(())
    }

    #[test_log::test]
    fn test_get_chromatogram() -> io::Result<()> {
        let path = path::Path::new("./test/data/batching_test.mzML");
        let mut reader = MzMLReader::open_path(path)?;
        let chrom = reader.get_chromatogram_by_id("TIC").unwrap();
        assert_eq!(chrom.id(), "TIC");
        assert_eq!(chrom.index(), 0);
        assert_eq!(chrom.arrays.len(), 3);

        let key = ArrayType::NonStandardDataArray {
            name: Box::new("ms level".to_string()),
        };
        let arr = chrom.arrays.get(&key).unwrap();
        let view = arr.to_i64().unwrap();
        assert_eq!(view.len(), 73368);
        assert_eq!(chrom.time().unwrap().len(), 73368);

        let chrom2 = reader.get_chromatogram_by_index(0).unwrap();
        assert_eq!(chrom2.id(), "TIC");
        assert_eq!(chrom2.time()?.len(), 73368);

        reader.reset();
        assert_eq!(reader.chromatogram_index.len(), 1);
        let chrom3 = reader.iter_chromatograms().next().unwrap();
        assert_eq!(chrom3.id(), "TIC");
        assert_eq!(chrom3.time()?.len(), 73368);

        let chrom4 = ChromatogramSource::get_chromatogram_by_index(&mut reader, 0).unwrap();
        assert_eq!(chrom4.id(), "TIC");
        assert_eq!(chrom4.time()?.len(), 73368);

        let chrom5 = ChromatogramSource::get_chromatogram_by_id(&mut reader, "TIC").unwrap();
        assert_eq!(chrom5.id(), "TIC");
        assert_eq!(chrom5.time()?.len(), 73368);

        Ok(())
    }

    #[cfg(feature = "mzsignal")]
    #[test_log::test]
    fn test_averaging() -> io::Result<()> {
        use crate::spectrum::group::SpectrumAveragingIterator;

        let path = path::Path::new("./test/data/small.mzML");
        let mut reader = MzMLReader::open_path(path)?;
        let groups: Vec<_> = reader.groups().collect();

        reader.reset();
        let averaging_iter =
            SpectrumAveragingIterator::new(reader.groups(), 1, 100.0, 2200.0, 0.005);
        let avg_groups: Vec<_> = averaging_iter.collect();
        assert_eq!(groups.len(), avg_groups.len());

        let raw_tic = &groups[0].precursor.as_ref().unwrap().peaks().tic();

        let avg_group = &avg_groups[0];
        let prec = avg_group.precursor().unwrap();
        let prec_arrays = prec.arrays.as_ref().unwrap();

        let avg_mzs = prec_arrays.mzs()?;
        let avg_intens = prec_arrays.intensities()?;

        assert_eq!(avg_mzs.len(), avg_intens.len());

        let low = avg_mzs.first().unwrap();
        let high = avg_mzs.last().unwrap();
        eprintln!("{low} {high}");
        assert!((low - 100.0).abs() < 1e-3);
        assert!((high - (2200.0 - 0.005)).abs() < 1e-3);

        let tic = prec.peaks().tic();
        let base_peak = prec.peaks().base_peak();
        eprintln!("{base_peak:?} {tic} {raw_tic}");

        Ok(())
    }

    #[cfg(feature = "mzsignal")]
    #[test_log::test]
    fn test_averaging_deferred() -> io::Result<()> {
        let path = path::Path::new("./test/data/small.mzML");
        let mut reader = MzMLReader::open_path(path)?;
        let groups: Vec<_> = reader.groups().collect();

        reader.reset();
        // let averaging_iter =
        //     SpectrumAveragingIterator::new(reader.groups(), 1, 100.0, 2200.0, 0.005);
        let (averaging_iter, mut averager, reprofiler) =
            reader.groups().averaging_deferred(1, 100.0, 2200.0, 0.005);
        let avg_groups: Vec<_> = averaging_iter
            .map(|grp| {
                let (mut grp, arrays) = grp.reprofile_with_average_with(&mut averager, &reprofiler);
                *grp.precursor_mut().unwrap().arrays.as_mut().unwrap() = arrays.into();
                grp
            })
            .take(2)
            .collect();

        assert_eq!(2, avg_groups.len());

        let raw_tic = &groups[0].precursor.as_ref().unwrap().peaks().tic();
        let avg_group = &avg_groups[0];
        let prec = avg_group.precursor().unwrap();
        let prec_arrays = prec.arrays.as_ref().unwrap();

        let avg_mzs = prec_arrays.mzs()?;
        let avg_intens = prec_arrays.intensities()?;

        assert_eq!(avg_mzs.len(), avg_intens.len());

        let low = avg_mzs.first().unwrap();
        let high = avg_mzs.last().unwrap();
        eprintln!("{low} {high}");
        assert!((low - 100.0).abs() < 1e-3);
        assert!((high - (2200.0 - 0.005)).abs() < 1e-3);

        let tic = prec.peaks().tic();
        let base_peak = prec.peaks().base_peak();
        eprintln!("{base_peak:?} {tic} {raw_tic}");

        Ok(())
    }

    #[cfg(feature = "mzsignal")]
    #[test_log::test]
    fn test_averaging_deferred_partial() -> io::Result<()> {
        let path = path::Path::new("./test/data/small.mzML");
        let mut reader = MzMLReader::open_path(path)?;
        let groups: Vec<_> = reader.groups().collect();

        reader.reset();
        // let averaging_iter =
        //     SpectrumAveragingIterator::new(reader.groups(), 1, 100.0, 2200.0, 0.005);
        let (averaging_iter, mut averager, reprofiler) = reader
            .groups()
            .map(|mut grp| {
                grp.precursor_mut().unwrap().pick_peaks(1.0).unwrap();
                grp.precursor_mut()
                    .unwrap()
                    .description_mut()
                    .signal_continuity = SignalContinuity::Centroid;
                grp
            })
            .averaging_deferred(1, 100.0, 2200.0, 0.005);
        let avg_groups: Vec<_> = averaging_iter
            .map(|grp| {
                let grp = grp.reprofile_with(&reprofiler, 0.002);
                let (mut grp, ctx) = grp.average_with(&mut averager);
                *grp.precursor_mut().unwrap().arrays.as_mut().unwrap() = ctx.into();
                grp
            })
            .take(2)
            .collect();

        assert_eq!(2, avg_groups.len());

        let raw_tic = &groups[0].precursor.as_ref().unwrap().peaks().tic();
        let avg_group = &avg_groups[0];
        let prec = avg_group.precursor().unwrap();
        let prec_arrays = prec.arrays.as_ref().unwrap();

        let avg_mzs = prec_arrays.mzs()?;
        let avg_intens = prec_arrays.intensities()?;

        assert_eq!(avg_mzs.len(), avg_intens.len());

        let low = avg_mzs.first().unwrap();
        let high = avg_mzs.last().unwrap();
        eprintln!("{low} {high}");
        assert!((low - 100.0).abs() < 1e-3);
        assert!((high - (2200.0 - 0.005)).abs() < 1e-3);

        let tic = prec.peaks().tic();
        let base_peak = prec.peaks().base_peak();
        eprintln!("{base_peak:?} {tic} {raw_tic}");

        Ok(())
    }

    #[test_log::test]
    fn test_iterator_specialization() -> io::Result<()> {
        let path = path::Path::new("./test/data/small.mzML");
        let mut reader = MzMLReader::open_path(path)?;

        let spec = reader.nth(10).unwrap();
        reader.reset();
        let spec2 = reader.iter().nth(10).unwrap();
        assert_eq!(spec.id(), spec2.id());
        Ok(())
    }

    #[test]
    fn test_product_isolation_window() -> io::Result<()> {
        let window = |mz: f32| {
            format!(
                r#"<isolationWindow><cvParam cvRef="MS" accession="MS:1000827" name="isolation window target m/z" value="{mz}"/></isolationWindow>"#
            )
        };
        let text = fs::read_to_string("test/data/small.mzML")?;

        let tic = text.find("<chromatogram ").unwrap();
        let arrays = tic + text[tic..].find("<binaryDataArrayList").unwrap();
        let input = format!(
            "{}<precursor>{}<activation/></precursor><product>{}</product>{}",
            &text[..arrays],
            window(456.7),
            window(678.9),
            &text[arrays..]
        );
        let mut reader = MzMLReader::new(io::Cursor::new(&input));
        reader.chromatogram_index.insert("TIC", tic as u64);
        let chromatogram = reader.get_chromatogram_by_id("TIC").unwrap();
        let precursor = chromatogram.precursor().unwrap();
        assert_eq!(precursor.isolation_window.target, 456.7);
        let product = chromatogram.product().unwrap();
        assert_eq!(product.isolation_window.target, 678.9);
        assert_eq!(chromatogram.time()?.len(), 48);

        // In a spectrum, the product must leave the precursor alone
        let input = text.replace(
            "</precursorList>",
            &format!(
                r#"</precursorList><productList count="1"><product>{}</product></productList>"#,
                window(678.9)
            ),
        );
        let expected = MzMLReader::new(io::Cursor::new(&text));
        let mut n = 0;
        for (a, b) in MzMLReader::new(io::Cursor::new(&input)).zip(expected) {
            assert_eq!(a.description, b.description);
            assert_eq!(a.peaks, b.peaks);
            n += 1;
        }
        assert_eq!(n, 48);
        Ok(())
    }

    #[test_log::test]
    fn test_array_collection() -> io::Result<()> {
        let path = path::Path::new("./test/data/small.mzML");
        let mut reader = MzMLReader::open_path(path)?;
        let types = reader.parse_array_types()?;
        assert_eq!(types.spectrum_counts.len(), 2);

        let path = path::Path::new("./test/data/diaPASEF.mzML");
        let mut reader = MzMLReader::open_path(path)?;
        let types = reader.parse_array_types()?;
        assert_eq!(types.spectrum_counts.len(), 3);
        Ok(())
    }

    #[test]
    fn test_spectrum_builder() {
        let mut builder: MzMLSpectrumBuilder<'_, CentroidPeak, DeconvolutedPeak> =
            MzMLSpectrumBuilder::new();
        assert!(builder.is_spectrum_entry());
        assert!(!builder.is_chromatogram_entry());
        assert_eq!(builder.entry_type(), EntryType::Spectrum);
        assert_eq!(builder.warning_context(), "spectrum entry 0 ()");
        builder.set_entry_type(EntryType::Chromatogram);
        assert_eq!(builder.warning_context(), "chromatogram entry 0 ()");
        builder._reset();

        builder.fill_binary_data_array(ControlledVocabulary::MS.param(1002312, "numpress linear"));
        assert_eq!(
            builder.current_array.compression,
            BinaryCompressionType::NumpressLinear
        );

        let pairs = [
            (1000574, BinaryCompressionType::Zlib),
            (1000576, BinaryCompressionType::NoCompression),
            (1002312, BinaryCompressionType::NumpressLinear),
            (1002313, BinaryCompressionType::NumpressPIC),
            (1002314, BinaryCompressionType::NumpressSLOF),
            (1002746, BinaryCompressionType::NumpressLinearZlib),
            (1002747, BinaryCompressionType::NumpressPICZlib),
            (1002748, BinaryCompressionType::NumpressSLOFZlib),
            (1003089, BinaryCompressionType::DeltaPrediction),
            (1003090, BinaryCompressionType::LinearPrediction),
        ];

        for (acc, term) in pairs {
            builder.fill_binary_data_array(ControlledVocabulary::MS.param(acc, term.to_string()));
            assert_eq!(builder.current_array.compression, term);
            builder._reset();
        }

        let pairs = [
            (1000523, BinaryDataArrayType::Float64),
            (1000521, BinaryDataArrayType::Float32),
            (1000522, BinaryDataArrayType::Int64),
            (1000519, BinaryDataArrayType::Int32),
            (1001479, BinaryDataArrayType::ASCII),
        ];

        for (acc, term) in pairs {
            builder.fill_binary_data_array(ControlledVocabulary::MS.param(acc, term.to_string()));
            assert_eq!(builder.current_array.dtype, term);
            builder._reset();
        }
        let pairs = [
            (1002477, ArrayType::MeanDriftTimeArray, Unit::Millisecond),
            (
                1003006,
                ArrayType::MeanInverseReducedIonMobilityArray,
                Unit::VoltSecondPerSquareCentimeter,
            ),
            (1003007, ArrayType::RawIonMobilityArray, Unit::Unknown),
            (1003153, ArrayType::RawDriftTimeArray, Unit::Unknown),
            (
                1003156,
                ArrayType::DeconvolutedDriftTimeArray,
                Unit::Millisecond,
            ),
            (
                1003008,
                ArrayType::RawInverseReducedIonMobilityArray,
                Unit::VoltSecondPerSquareCentimeter,
            ),
            (
                1003154,
                ArrayType::DeconvolutedIonMobilityArray,
                Unit::Millisecond,
            ),
            (
                1003155,
                ArrayType::DeconvolutedInverseReducedIonMobilityArray,
                Unit::VoltSecondPerSquareCentimeter,
            ),
            (
                1000820,
                ArrayType::FlowRateArray,
                Unit::MicrolitersPerMinute,
            ),
            (1000821, ArrayType::PressureArray, Unit::Pascal),
            (1000822, ArrayType::TemperatureArray, Unit::Celsius),
            (1002529, ArrayType::ResolutionArray, Unit::Unknown),
            (1002530, ArrayType::BaselineArray, Unit::Unknown),
            (1002893, ArrayType::IonMobilityArray, Unit::Millisecond),
            (1004073, ArrayType::VoltageArray, Unit::Volt),
            (1004073, ArrayType::VoltageArray, Unit::Kilovolt),
            (1004075, ArrayType::ElectricCurrentArray, Unit::Ampere),
            (1004075, ArrayType::ElectricCurrentArray, Unit::Milliampere),
            (1004075, ArrayType::ElectricCurrentArray, Unit::Microampere),
            (1004077, ArrayType::SolventGradientArray, Unit::Percent),
            (1004079, ArrayType::ThermoPeakFlagsArray, Unit::Unknown),
        ];

        for (acc, term, unit) in pairs {
            builder.fill_binary_data_array(
                ControlledVocabulary::MS
                    .param(acc, term.to_string())
                    .with_unit_t(&unit),
            );
            assert_eq!(builder.current_array.name, term);
            assert_eq!(builder.current_array.unit, unit);
            builder._reset();
        }

        let param = ControlledVocabulary::MS.const_param(
            "ion injection time",
            crate::params::ValueRef::Float(50.0),
            0,
            Unit::Millisecond,
        );
        builder
            .fill_param_into(param.into(), MzMLParserState::Scan)
            .unwrap();
        assert_eq!(
            builder.acquisition.first_scan().unwrap().injection_time,
            50.0
        );

        let param = ControlledVocabulary::MS.const_param(
            "scan start time",
            crate::params::ValueRef::Float(50.0),
            0,
            Unit::Minute,
        );
        builder
            .fill_param_into(param.into(), MzMLParserState::Scan)
            .unwrap();
        assert_eq!(builder.acquisition.first_scan().unwrap().start_time, 50.0);

        let param = ScanCombination::NoCombination.to_param();
        builder
            .fill_param_into(param, MzMLParserState::ScanList)
            .unwrap();
        assert_eq!(
            builder.acquisition.combination,
            ScanCombination::NoCombination
        );

        builder._reset();

        let param = ControlledVocabulary::MS.const_param(
            "isolation window target m/z",
            crate::params::ValueRef::Float(50.0),
            1000827,
            Unit::MZ,
        );
        builder
            .fill_param_into(param.into(), MzMLParserState::IsolationWindow)
            .unwrap();
        builder
            .end_element(
                &BytesEnd::new("isolationWindow"),
                MzMLParserState::IsolationWindow,
            )
            .unwrap();
        assert_eq!(builder.isolation_window_mut().target, 50.0);
        assert_eq!(builder.isolation_window_mut().unit(), Unit::MZ);

        builder._reset();
        let param = ControlledVocabulary::MS.const_param(
            "isolation window lower limit",
            crate::params::ValueRef::Float(48.0),
            1000794,
            Unit::MZ,
        );
        builder
            .fill_param_into(param.into(), MzMLParserState::IsolationWindow)
            .unwrap();
        builder
            .end_element(
                &BytesEnd::new("isolationWindow"),
                MzMLParserState::IsolationWindow,
            )
            .unwrap();
        assert_eq!(builder.isolation_window_mut().lower_bound, 48.0);
        let param = ControlledVocabulary::MS.const_param(
            "isolation window upper limit",
            crate::params::ValueRef::Float(52.0),
            1000793,
            Unit::MZ,
        );
        builder
            .fill_param_into(param.into(), MzMLParserState::IsolationWindow)
            .unwrap();
        builder
            .end_element(
                &BytesEnd::new("isolationWindow"),
                MzMLParserState::IsolationWindow,
            )
            .unwrap();
        assert_eq!(builder.isolation_window_mut().upper_bound, 52.0);
    }

    #[test]
    fn interleave_iterator_and_offset() -> io::Result<()> {
        let path = path::Path::new("./test/data/small.mzML");
        let mut reader = MzMLReader::open_path(path)?;

        let _s1 = reader.next().unwrap();
        let _c1 = reader.get_chromatogram_by_index(0).unwrap();
        let _s2 = reader.next().unwrap();

        Ok(())
    }

    #[cfg(test)]
    mod isolation_window_offset_order {
        use super::*;
        use crate::spectrum::IsolationWindowState;
        use std::io;

        // ProteoWizard's Waters writer lists both offsets BEFORE the target m/z. The second offset
        // used to be dropped while the window sat in the `Offset` state, so the lower bound came out
        // as `target - 0`.
        const MZML: &str = r#"<?xml version="1.0" encoding="utf-8"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml" id="iw" version="1.1.0">
  <cvList count="1"><cv id="MS" fullName="PSI-MS" version="4.1.0" URI="https://raw.githubusercontent.com/HUPO-PSI/psi-ms-CV/master/psi-ms.obo"/></cvList>
  <fileDescription><fileContent><cvParam cvRef="MS" accession="MS:1000580" name="MSn spectrum" value=""/></fileContent></fileDescription>
  <softwareList count="1"><software id="sw" version="0"><cvParam cvRef="MS" accession="MS:1000615" name="ProteoWizard software" value=""/></software></softwareList>
  <instrumentConfigurationList count="1"><instrumentConfiguration id="ic"><cvParam cvRef="MS" accession="MS:1000031" name="instrument model" value=""/></instrumentConfiguration></instrumentConfigurationList>
  <dataProcessingList count="1"><dataProcessing id="dp"><processingMethod order="0" softwareRef="sw"><cvParam cvRef="MS" accession="MS:1000544" name="Conversion to mzML" value=""/></processingMethod></dataProcessing></dataProcessingList>
  <run id="run" defaultInstrumentConfigurationRef="ic">
    <spectrumList count="2" defaultDataProcessingRef="dp">
      <spectrum index="0" id="scan=1" defaultArrayLength="0">
        <cvParam cvRef="MS" accession="MS:1000580" name="MSn spectrum" value=""/>
        <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2"/>
        <precursorList count="1"><precursor><isolationWindow>
          <cvParam cvRef="MS" accession="MS:1000829" name="isolation window upper offset" value="3" unitCvRef="MS" unitAccession="MS:1000040" unitName="m/z"/>
          <cvParam cvRef="MS" accession="MS:1000828" name="isolation window lower offset" value="2" unitCvRef="MS" unitAccession="MS:1000040" unitName="m/z"/>
          <cvParam cvRef="MS" accession="MS:1000827" name="isolation window target m/z" value="500" unitCvRef="MS" unitAccession="MS:1000040" unitName="m/z"/>
        </isolationWindow></precursor></precursorList>
      </spectrum>
      <spectrum index="1" id="scan=2" defaultArrayLength="0">
        <cvParam cvRef="MS" accession="MS:1000580" name="MSn spectrum" value=""/>
        <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2"/>
        <precursorList count="1"><precursor><isolationWindow>
          <cvParam cvRef="MS" accession="MS:1000828" name="isolation window lower offset" value="2" unitCvRef="MS" unitAccession="MS:1000040" unitName="m/z"/>
          <cvParam cvRef="MS" accession="MS:1000829" name="isolation window upper offset" value="3" unitCvRef="MS" unitAccession="MS:1000040" unitName="m/z"/>
          <cvParam cvRef="MS" accession="MS:1000827" name="isolation window target m/z" value="500" unitCvRef="MS" unitAccession="MS:1000040" unitName="m/z"/>
        </isolationWindow></precursor></precursorList>
      </spectrum>
    </spectrumList>
  </run>
</mzML>"#;

        #[test]
        fn both_offsets_survive_when_listed_before_the_target() {
            let reader = MzMLReader::new(io::Cursor::new(MZML.as_bytes()));
            let windows: Vec<IsolationWindow> = reader
                .map(|s| s.precursor().expect("precursor").isolation_window.clone())
                .collect();
            assert_eq!(windows.len(), 2);
            for w in windows {
                assert!(
                    matches!(w.flags, IsolationWindowState::Complete),
                    "{:?}",
                    w.flags
                );
                assert_eq!(
                    (w.target, w.lower_bound, w.upper_bound),
                    (500.0, 498.0, 503.0)
                );
            }
        }
    }
}
