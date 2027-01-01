use std::{
    collections::HashMap,
    fs,
    io::{self, BufReader, Read, Seek, SeekFrom},
    marker::PhantomData,
    mem,
};

use log::{trace, warn};
use mzdata_meta::FileMetadataConfig;
use mzdata_spectrum::{HasIonMobility, IsolationWindowBuilder};
use quick_xml::{
    events::{BytesEnd, BytesStart, BytesText, Event},
    Error as XMLError, Reader,
};
use uuid::Uuid;

#[cfg(feature = "filename")]
use filename;

use crate::{
    io::{
        Generic3DIonMobilityFrameSource, OffsetIndex, mzml::{
            ArrayTypesCollector, CVParamParse, EntryType, FileMetadataBuilder, IncrementingIdMap,
            MzMLParserError, MzMLParserState, MzMLSAX, MzMLSpectrumBuilder, ParserResult,
            SpectrumBuilding, is_empty_element,
        }, traits::{ArrayTypeDiscovery, ReinterpretPeakTypesError}, utils::DetailLevel,
    }, params::{ControlledVocabulary, Param, ParamValue}, prelude::*, spectrum::{
        Chromatogram, IsolationWindow, Precursor, ScanWindow, SelectedIon, bindata::{ArrayType, BinaryCompressionType, BuildFromArrayMap}, spectrum_types::MultiLayerSpectrum,
    },
};
use mzpeaks::{prelude::*, CentroidPeak, DeconvolutedPeak};

/// Represents the two data storage modes in imzML
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum IbdDataMode {
    /// All spectra share the same m/z values
    Continuous,
    /// Each spectrum has its own m/z and intensity arrays
    Processed,
    Unknown,
}

#[derive(Debug, Default)]
pub struct ImzMLFileMetadata {
    pub uuid: Option<Uuid>,
    pub data_mode: Option<IbdDataMode>,
    pub ibd_checksum: Option<String>,
    pub ibd_checksum_type: Option<String>,
    pub ibd_file_name: Option<String>,
}

const BUFFER_SIZE: usize = 10000;

pub type Bytes = Vec<u8>;

#[derive(Debug, Default, Clone)]
pub struct DataRangeQuery {
    pub offset: usize,
    pub length: usize,
    pub encoded_length: Option<usize>,
}

/// Check if the buffer contains an imzML file by looking for the IMS controlled vocabulary
/// There isn't AFAIK a formal mechanism to identify imzML files other than the presence of
/// the IMS controlled vocabulary (CV) in the cvList section of the mzML file.
pub fn is_imzml(buffer: &[u8]) -> bool {
    let mut bufread = BufReader::new(io::Cursor::new(buffer));
    let mut reader = Reader::from_reader(&mut bufread);
    let mut buf = Vec::new();
    let mut in_cv_list = false;
    log::debug!("Checking for imzML format...");
    loop {
        match reader.read_event_into(&mut buf) {
            Ok(Event::Start(ref e)) | Ok(Event::Empty(ref e)) => {
                match e.name().as_ref() {
                    b"cvList" => {
                        in_cv_list = true;
                    }
                    b"cv" if in_cv_list => {
                        // Check if this cv element has id="IMS"
                        for attr in e.attributes() {
                            if let Ok(attr) = attr {
                                if attr.key.as_ref() == b"id" {
                                    if let Ok(value) =
                                        attr.normalized_value(quick_xml::XmlVersion::Implicit1_0)
                                    {
                                        if value.as_ref() == "IMS" {
                                            return true;
                                        }
                                    }
                                }
                            }
                        }
                    }
                    _ => {}
                }
            }
            Ok(Event::End(ref e)) => {
                if e.name().as_ref() == b"cvList" {
                    // If we've finished processing cvList and haven't found IMS, it's not imzML
                    return false;
                }
            }
            Ok(Event::Eof) => return false,
            Ok(_) => {}
            Err(e) => {
                log::debug!("XML parsing error while checking for imzML format: {}", e);
                return false;
            }
        }
        buf.clear();
    }
}

pub struct ImzMLSpectrumBuilder<
    'a,
    C: CentroidLike + BuildFromArrayMap,
    D: DeconvolutedCentroidLike + BuildFromArrayMap,
> {
    inner: MzMLSpectrumBuilder<'a, C, D>,
    current_ibd_param: DataRangeQuery,
}

impl<C: CentroidLike + BuildFromArrayMap, D: DeconvolutedCentroidLike + BuildFromArrayMap> Default
    for ImzMLSpectrumBuilder<'_, C, D>
{
    fn default() -> Self {
        Self {
            inner: Default::default(),
            current_ibd_param: DataRangeQuery::default(),
        }
    }
}

/**A SAX-style parser for building up the metadata section prior to the `<run>` element
of an mzML file.*/
#[derive(Debug, Default)]
pub struct ImzmlMetadataBuilder<'a> {
    pub mzml_metadata_builder: FileMetadataBuilder<'a>,
    pub imzml_metadata: ImzMLFileMetadata,
}

impl ImzmlMetadataBuilder<'_> {
    pub fn start_element(&mut self, event: &BytesStart, state: MzMLParserState) -> ParserResult {
        // Always delegate to the underlying builder
        self.mzml_metadata_builder.start_element(event, state)
    }

    pub fn empty_element(
        &mut self,
        event: &BytesStart,
        state: MzMLParserState,
        reader_position: usize,
    ) -> ParserResult {
        let elt_name = event.name();
        match elt_name.as_ref() {
            b"cvParam" | b"userParam" => {
                match &state {
                    MzMLParserState::FileContents => {
                        // Try to handle as IMS parameter first
                        match MzMLSpectrumBuilder::<CentroidPeak, DeconvolutedPeak>::handle_param(
                            event,
                            reader_position,
                            state,
                        ) {
                            Ok(param) => {
                                if param.is_controlled()
                                    && param.controlled_vocabulary
                                        == Some(ControlledVocabulary::IMS)
                                {
                                    // Handle IMS-specific parameters
                                    match param.accession.unwrap() {
                                        1000080 => {
                                            // Handle UUID...
                                            let uuid_string = param
                                                .value
                                                .as_str()
                                                .trim_matches(|c| c == '{' || c == '}')
                                                .to_string();
                                            match Uuid::parse_str(&uuid_string) {
                                                Ok(uuid) => self.imzml_metadata.uuid = Some(uuid),
                                                Err(e) => warn!(
                                                    "Failed to parse UUID '{}': {}",
                                                    uuid_string, e
                                                ),
                                            }
                                        }
                                        1000031 => {
                                            self.imzml_metadata.data_mode =
                                                Some(IbdDataMode::Processed);
                                        }
                                        1000030 => {
                                            self.imzml_metadata.data_mode =
                                                Some(IbdDataMode::Continuous);
                                        }
                                        1000090 => {
                                            self.imzml_metadata.ibd_checksum =
                                                Some(param.value.to_string());
                                            self.imzml_metadata.ibd_checksum_type =
                                                Some("MD5".to_string());
                                        }
                                        1000091 => {
                                            self.imzml_metadata.ibd_checksum =
                                                Some(param.value.to_string());
                                            self.imzml_metadata.ibd_checksum_type =
                                                Some("SHA1".to_string());
                                        }
                                        1000092 => {
                                            self.imzml_metadata.ibd_checksum =
                                                Some(param.value.to_string());
                                            self.imzml_metadata.ibd_checksum_type =
                                                Some("SHA256".to_string());
                                        }
                                        1000070 => {
                                            self.imzml_metadata.ibd_file_name =
                                                Some(param.value.to_string());
                                        }
                                        _ => {
                                            // Other IMS parameters - delegate to base builder
                                            return self.mzml_metadata_builder.empty_element(
                                                event,
                                                state,
                                                reader_position,
                                            );
                                        }
                                    }
                                    return Ok(state);
                                } else {
                                    // Non-IMS parameters - delegate to base builder
                                    return self.mzml_metadata_builder.empty_element(
                                        event,
                                        state,
                                        reader_position,
                                    );
                                }
                            }
                            Err(err) => return Err(err),
                        }
                    }
                    _ => {
                        return self.mzml_metadata_builder.empty_element(
                            event,
                            state,
                            reader_position,
                        );
                    }
                }
            }
            _ => {
                return self
                    .mzml_metadata_builder
                    .empty_element(event, state, reader_position);
            }
        }
    }

    // Add other missing methods for complete passthrough
    pub fn end_element(&mut self, event: &BytesEnd, state: MzMLParserState) -> ParserResult {
        self.mzml_metadata_builder.end_element(event, state)
    }

    pub fn text(&mut self, event: &BytesText, state: MzMLParserState) -> ParserResult {
        self.mzml_metadata_builder.text(event, state)
    }
}

impl<C: CentroidLike + BuildFromArrayMap, D: DeconvolutedCentroidLike + BuildFromArrayMap>
    ImzMLSpectrumBuilder<'_, C, D>
{
    pub fn new() -> Self {
        Self::default()
    }

    pub fn with_detail_level(detail_level: DetailLevel) -> Self {
        Self {
            inner: MzMLSpectrumBuilder::with_detail_level(detail_level),
            current_ibd_param: DataRangeQuery::default(),
        }
    }

    pub fn is_chromatogram_entry(&self) -> bool {
        self.inner.is_chromatogram_entry()
    }

    pub fn is_spectrum_entry(&self) -> bool {
        self.inner.is_spectrum_entry()
    }

    pub fn entry_type(&self) -> EntryType {
        self.inner.entry_type()
    }

    pub fn set_entry_type(&mut self, entry_type: EntryType) {
        self.inner.set_entry_type(entry_type)
    }
}

impl<'a, C: CentroidLike + BuildFromArrayMap, D: DeconvolutedCentroidLike + BuildFromArrayMap>
    SpectrumBuilding<'a, C, D, MultiLayerSpectrum<C, D>> for ImzMLSpectrumBuilder<'a, C, D>
{
    fn into_spectrum(self, spectrum: &mut MultiLayerSpectrum<C, D>) {
        self.inner.into_spectrum(spectrum);
    }

    fn into_chromatogram(self, chromatogram: &mut crate::spectrum::Chromatogram) {
        self.inner.into_chromatogram(chromatogram);
    }

    fn set_run_data_processing(&mut self, run_data_processing: Option<Box<str>>) {
        self.inner.set_run_data_processing(run_data_processing);
    }

    fn borrow_metadata(
        mut self,
        instrument_id_map: &'a mut IncrementingIdMap,
        reference_param_groups: &'a HashMap<String, Vec<Param>>,
    ) -> Self {
        self.inner = self
            .inner
            .borrow_metadata(instrument_id_map, reference_param_groups);
        self
    }

    fn fill_spectrum<P: ParamLike + Into<Param> + ParamValue>(&mut self, param: P) -> Result<(), MzMLParserError> {
        self.inner.fill_spectrum(param)
    }

    fn current_array_mut(&mut self) -> &mut crate::spectrum::bindata::DataArray {
        self.inner.current_array_mut()
    }

    fn precursor_mut(&mut self) -> &mut Precursor {
        self.inner.precursor_mut()
    }

    fn new_precursor_mut(&mut self) -> &mut Precursor {
        self.inner.new_precursor_mut()
    }

    fn new_selected_ion(&mut self) -> &mut SelectedIon {
        self.inner.new_selected_ion()
    }

    fn selected_ion_mut(&mut self) -> &mut SelectedIon {
        self.inner.selected_ion_mut()
    }

    fn scan_window_mut(&mut self) -> &mut ScanWindow {
        self.inner.scan_window_mut()
    }

    fn isolation_window_mut(&mut self) -> &mut IsolationWindow {
        self.inner.isolation_window_mut()
    }

    fn product_isolation_window_mut(&mut self) -> &mut IsolationWindow {
        self.inner.product_isolation_window_mut()
    }

    fn new_product(&mut self) -> &mut crate::spectrum::Product {
        self.inner.new_product()
    }

    fn isolation_window_builder(&mut self) -> &mut IsolationWindowBuilder {
        self.inner.isolation_window_builder()
    }
}

impl<'a, C: CentroidLike + BuildFromArrayMap, D: DeconvolutedCentroidLike + BuildFromArrayMap>
    MzMLSAX for ImzMLSpectrumBuilder<'a, C, D>
{
    fn start_element(
        &mut self,
        event: &quick_xml::events::BytesStart,
        state: MzMLParserState,
    ) -> crate::io::mzml::ParserResult {
        self.inner.start_element(event, state)
    }

    fn empty_element(
        &mut self,
        event: &quick_xml::events::BytesStart,
        state: MzMLParserState,
        reader_position: usize,
    ) -> ParserResult {
        let elt_name = event.name();
        match elt_name.as_ref() {
            b"cvParam" | b"userParam" => {
                match &state {
                    MzMLParserState::BinaryDataArray => {
                        match MzMLSpectrumBuilder::<'a, C, D>::handle_param(
                            event,
                            reader_position,
                            state,
                        ) {
                            Ok(param) => {
                                match &state {
                                    MzMLParserState::BinaryDataArray => {
                                        // Check if this is an IMS namespace parameter
                                        if param.is_controlled()
                                            && param.controlled_vocabulary
                                                == Some(ControlledVocabulary::IMS)
                                        {
                                            match param.accession.unwrap() {
                                                // IMS:1000102 - external offset
                                                1000102 => {
                                                    self.current_ibd_param.offset = param
                                                        .value
                                                        .to_u64()
                                                        .expect("Failed to extract external offset")
                                                        as usize
                                                }
                                                // IMS:1000103 - external array length
                                                1000103 => self.current_ibd_param.length =
                                                    param.value.to_u64().expect(
                                                        "Failed to extract external array length",
                                                    )
                                                        as usize,
                                                // IMS:1000104 - external encoded length
                                                1000104 => {
                                                    self.current_ibd_param.encoded_length = param
                                                        .value
                                                        .to_u64()
                                                        .ok()
                                                        .map(|v| v as usize);
                                                }
                                                _ => self.inner.fill_param_into(param, state)?,
                                            }
                                        } else {
                                            // Delegate all non-IMS parameters to the inner mzML parser
                                            self.inner.fill_param_into(param, state)?
                                        }
                                    }
                                    _ => self.inner.fill_param_into(param, state)?,
                                }
                                return Ok(state);
                            }
                            Err(err) => return Err(err),
                        }
                    }
                    _ => return self.inner.empty_element(event, state, reader_position),
                }
            }
            // Delegate the rest to the inner parser, such as referenceableParamGroupRef so that
            // array type/dtype get set
            _ => self.inner.empty_element(event, state, reader_position),
        }
    }

    fn end_element(&mut self, event: &BytesEnd, state: MzMLParserState) -> ParserResult {
        let elt_name = event.name();
        match elt_name.as_ref() {
            b"binaryDataArray" => {
                if self.current_ibd_param.offset == 0 && self.current_ibd_param.length == 0 {
                    return Err(MzMLParserError::IncompleteElementError(
                        "The external data offset and length were missing".to_owned(),
                        MzMLParserState::BinaryDataArray,
                    ));
                }

                let data_request = mem::take(&mut self.current_ibd_param);
                let array = self.inner.current_array_mut();

                // Store IBD info as parameters in the array with proper IMS CV tagging
                use crate::params::{ControlledVocabulary, Param};
                if array.params.is_none() {
                    array.params = Some(Box::new(Vec::new()));
                }
                let params = array.params.as_mut().unwrap();
                params.push(
                    Param::builder()
                        .name("external offset")
                        .controlled_vocabulary(ControlledVocabulary::IMS)
                        .accession(1000102)
                        .value(data_request.offset as i64)
                        .build(),
                );
                params.push(
                    Param::builder()
                        .name("external array length")
                        .controlled_vocabulary(ControlledVocabulary::IMS)
                        .accession(1000103)
                        .value(data_request.length as i64)
                        .build(),
                );
                if let Some(enc_len) = data_request.encoded_length {
                    params.push(
                        Param::builder()
                            .name("external encoded length")
                            .controlled_vocabulary(ControlledVocabulary::IMS)
                            .accession(1000104)
                            .value(enc_len as i64)
                            .build(),
                    );
                }
                if matches!(array.name, ArrayType::Unknown) {
                    return Err(MzMLParserError::IncompleteElementError(
                            format!("Binary data array type was not specified. Array has unit {:?} but no array type cvParam (MS:1000514 for m/z or MS:1000515 for intensity)", array.unit),
                            MzMLParserState::BinaryDataArray,
                        ));
                };
                // Don't read IBD data here - just store the metadata
            }
            _ => {}
        }
        // Delegate to inner parser
        self.inner.end_element(event, state)
    }

    fn text(&mut self, event: &BytesText, state: MzMLParserState) -> ParserResult {
        // For imzML, binary data comes from IBD file, not XML content
        // Skip any text content in <binary> tags
        if state == MzMLParserState::Binary {
            return Ok(state);
        }
        // Delegate other text events to inner parser
        self.inner.text(event, state)
    }
}

pub struct ImzMLReaderType<
    R: Read + Seek,
    S: Read + Seek,
    C: CentroidLike = CentroidPeak,
    D: DeconvolutedCentroidLike = DeconvolutedPeak,
> {
    /// The state the parser was in last.
    pub state: MzMLParserState,
    /// The raw reader
    handle: BufReader<R>,
    /// The IBD file reader
    ibd_handle: BufReader<S>,
    error: Option<Box<MzMLParserError>>,
    pub spectrum_index: OffsetIndex,
    pub chromatogram_index: Box<OffsetIndex>,
    pub(crate) file_metadata: FileMetadataConfig,
    pub(crate) reference_param_groups: HashMap<String, Vec<Param>>,
    pub detail_level: DetailLevel,

    num_spectra: Option<u64>,

    buffer: Bytes,
    instrument_id_map: Box<IncrementingIdMap>,

    centroid_type: PhantomData<C>,
    deconvoluted_type: PhantomData<D>,

    pub imzml_metadata: ImzMLFileMetadata,
}

impl<
        R: Read + Seek,
        S: Read + Seek,
        C: CentroidLike + BuildFromArrayMap,
        D: DeconvolutedCentroidLike + BuildFromArrayMap,
    > ArrayTypeDiscovery for ImzMLReaderType<R, S, C, D>
{
    fn discover_spectrum_arrays(
        &mut self,
    ) -> Option<HashMap<(ArrayType, mzdata_param::Unit), usize>> {
        Some(self.parse_array_types().ok()?.spectrum_counts)
    }

    fn discover_chromatogram_arrays(
        &mut self,
    ) -> Option<HashMap<(ArrayType, mzdata_param::Unit), usize>> {
        Some(self.parse_array_types().ok()?.chromatogrma_counts)
    }
}

impl<
        'a,
        'b: 'a,
        R: Read + Seek,
        S: Read + Seek,
        C: CentroidLike + BuildFromArrayMap,
        D: DeconvolutedCentroidLike + BuildFromArrayMap,
    > ImzMLReaderType<R, S, C, D>
{
    /// Create a new [`ImzMLReaderType`] instance, wrapping the [`io::Read`] handle
    /// provided with an [`io::BufReader`] and parses the metadata section of the file.
    ///
    /// Use [`Self::try_new`] to return metadata, IBD header and index errors.
    pub fn new(file: R, ibd_file: S) -> ImzMLReaderType<R, S, C, D> {
        Self::with_buffer_capacity_and_detail_level(file, ibd_file, BUFFER_SIZE, DetailLevel::Full)
    }

    /// Open an imzML/IBD pair, returning metadata, IBD header and index errors.
    /// UUID mismatches still produce a warning.
    pub fn try_new(file: R, ibd_file: S) -> io::Result<Self> {
        Self::try_with_buffer_capacity_and_detail_level(
            file,
            ibd_file,
            BUFFER_SIZE,
            DetailLevel::Full,
        )
    }

    /// Create a reader with the given buffer size and detail level.
    /// Use [`Self::try_with_buffer_capacity_and_detail_level`] to return opening errors.
    pub fn with_buffer_capacity_and_detail_level(
        file: R,
        ibd_file: S,
        capacity: usize,
        detail_level: DetailLevel,
    ) -> ImzMLReaderType<R, S, C, D> {
        let mut inst = Self::from_readers(file, ibd_file, capacity, detail_level);
        let _ = inst.parse_metadata();
        let _ = inst.check_ibd_file();
        inst.build_index();
        inst
    }

    /// Open an imzML/IBD pair with the given buffer size and detail level.
    /// Returns metadata, IBD header and index errors; UUID mismatches still warn.
    pub fn try_with_buffer_capacity_and_detail_level(
        file: R,
        ibd_file: S,
        capacity: usize,
        detail_level: DetailLevel,
    ) -> io::Result<Self> {
        let mut inst = Self::from_readers(file, ibd_file, capacity, detail_level);
        inst.parse_metadata()?;
        inst.check_ibd_file()?;
        crate::io::mzml::try_build_spectrum_index(
            &mut inst.handle,
            &mut inst.spectrum_index,
            &mut inst.buffer,
        )?;
        Ok(inst)
    }

    fn from_readers(file: R, ibd_file: S, capacity: usize, detail_level: DetailLevel) -> Self {
        let handle = BufReader::with_capacity(capacity, file);
        let ibd_handle = BufReader::with_capacity(capacity, ibd_file);
        ImzMLReaderType {
            handle,
            ibd_handle,
            state: MzMLParserState::Start,
            error: None,
            buffer: Bytes::new(),
            spectrum_index: OffsetIndex::new("spectrum".to_owned()),
            chromatogram_index: Box::new(OffsetIndex::new("chromatogram".to_owned())),
            reference_param_groups: Default::default(),
            file_metadata: FileMetadataConfig::default(),
            detail_level,

            centroid_type: PhantomData,
            deconvoluted_type: PhantomData,
            instrument_id_map: Box::new(IncrementingIdMap::default()),
            num_spectra: None,
            imzml_metadata: ImzMLFileMetadata::default(),
        }
    }

    /// Attempt to open the IBD file based on metadata or by deriving the filename
    fn check_ibd_file(&mut self) -> io::Result<()> {
        // Validate UUID if available
        if let Some(expected_uuid) = &self.imzml_metadata.uuid {
            let mut ibd_uuid_bytes = [0u8; 16];
            self.ibd_handle.read_exact(&mut ibd_uuid_bytes)?;
            let ibd_uuid = Uuid::from_bytes(ibd_uuid_bytes);
            if *expected_uuid != ibd_uuid {
                warn!(
                    "UUID mismatch between imzML ({}) and IBD ({})",
                    expected_uuid, ibd_uuid
                );
            }
        }
        // TODO check that the checksum matches if available

        Ok(())
    }

    /**Parse the metadata section of the file using [`ImzmlMetadataBuilder`]
     */
    fn parse_metadata(&mut self) -> Result<(), MzMLParserError> {
        let mut reader = Reader::from_reader(&mut self.handle);
        reader.config_mut().trim_text(true);
        let mut accumulator = ImzmlMetadataBuilder {
            mzml_metadata_builder: FileMetadataBuilder {
                instrument_id_map: Some(&mut self.instrument_id_map),
                ..Default::default()
            },
            imzml_metadata: ImzMLFileMetadata::default(),
        };
        loop {
            match reader.read_event_into(&mut self.buffer) {
                Ok(Event::Start(ref e)) if !is_empty_element(e) => {
                    match accumulator.start_element(e, self.state) {
                        Ok(state) => {
                            self.state = state;
                            match &self.state {
                                MzMLParserState::SpectrumList | MzMLParserState::Spectrum => break,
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
                Err(err) => {
                    match &err {
                        XMLError::IllFormed(
                            quick_xml::errors::IllFormedError::MismatchedEndTag {
                                expected, ..
                            },
                        ) if expected.is_empty() && self.state == MzMLParserState::Resume => {
                            continue
                        }
                        _ => {}
                    }
                    let error = match err {
                        XMLError::Io(err) => {
                            MzMLParserError::IOError(self.state, io::Error::new(err.kind(), err))
                        }
                        err => MzMLParserError::XMLErrorContext(
                            self.state,
                            err,
                            String::from_utf8_lossy(&self.buffer).to_string(),
                        ),
                    };
                    self.error = Some(Box::new(error));
                    self.state = MzMLParserState::ParserError;
                }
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
        if self.state == MzMLParserState::ParserError {
            return Err(*self.error.take().unwrap_or_else(|| {
                Box::new(MzMLParserError::UnknownError(MzMLParserState::ParserError))
            }));
        }
        // Extract standard mzML metadata (already present)
        self.file_metadata = accumulator.mzml_metadata_builder.as_file_metadata();
        self.reference_param_groups = accumulator.mzml_metadata_builder.reference_param_groups;
        self.num_spectra = accumulator.mzml_metadata_builder.num_spectra;

        let imzml_metadata = accumulator.imzml_metadata;

        // Validate required metadata
        let data_mode = imzml_metadata.data_mode.ok_or_else(|| {
            MzMLParserError::IncompleteElementError(
                "Missing required imzML data mode (IMS:1000030 or IMS:1000031)".to_string(),
                MzMLParserState::FileContents,
            )
        })?;
        self.imzml_metadata.data_mode = Some(data_mode);

        let uuid = imzml_metadata.uuid.ok_or_else(|| {
            MzMLParserError::IncompleteElementError(
                "Missing required imzML UUID (IMS:1000080)".to_string(),
                MzMLParserState::FileContents,
            )
        })?;
        self.imzml_metadata.uuid = Some(uuid);

        let checksum = imzml_metadata.ibd_checksum.ok_or_else(|| {
            MzMLParserError::IncompleteElementError(
                "Missing required imzML IBD checksum".to_string(),
                MzMLParserState::FileContents,
            )
        })?;
        let checksum_for_log = checksum.clone();
        self.imzml_metadata.ibd_checksum = Some(checksum);
        self.imzml_metadata.ibd_checksum_type = imzml_metadata.ibd_checksum_type;

        log::debug!(
            "Parsed imzML metadata - Mode: {:?}, UUID: {}, Checksum: {}",
            data_mode,
            uuid,
            checksum_for_log
        );

        match self.state {
            MzMLParserState::SpectrumList
            | MzMLParserState::Spectrum
            | MzMLParserState::SpectrumDone
            | MzMLParserState::ChromatogramDone => Ok(()),
            _ => Err(MzMLParserError::IncompleteSpectrum),
        }
    }

    pub(crate) fn _parse_into<
        B: MzMLSAX + SpectrumBuilding<'a, C, D, MultiLayerSpectrum<C, D>> + 'a,
    >(
        &'b mut self,
        mut accumulator: B,
    ) -> Result<(B, usize), MzMLParserError> {
        if self.state == MzMLParserState::EOF {
            return Err(MzMLParserError::SectionOver("spectrum"));
        }

        let mut reader = Reader::from_reader(&mut self.handle);
        reader.config_mut().trim_text(true);
        accumulator = accumulator.borrow_metadata(
            &mut self.instrument_id_map,
            &mut self.reference_param_groups,
        );
        accumulator.set_run_data_processing(
            self.file_metadata.run_description().unwrap()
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
                    XMLError::IllFormed(quick_xml::errors::IllFormedError::MismatchedEndTag {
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
                            log::trace!("Expected element {expected}, found {_found}");
                        }
                    }
                    e => {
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

    /// Populate a new [`Spectrum`] in-place on the next available spectrum data.
    /// This allocates memory to build the spectrum's attributes but then moves it
    /// into `spectrum` rather than copying it.
    pub fn read_into(
        &mut self,
        spectrum: &mut MultiLayerSpectrum<C, D>,
    ) -> Result<usize, MzMLParserError> {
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

        let detail_level = self.detail_level;
        let accumulator = ImzMLSpectrumBuilder::<C, D>::with_detail_level(detail_level);

        match self._parse_into(accumulator) {
            Ok((accumulator, sz)) => {
                accumulator.into_spectrum(spectrum);
                if detail_level != DetailLevel::MetadataOnly {
                    self.load_ibd_arrays(spectrum)?;
                }
                if detail_level == DetailLevel::Full {
                    if let Err(e) = spectrum.try_build_peaks() {
                        log::debug!("Failed to eagerly load peaks from centroid spectrum: {e}");
                    }
                }
                Ok(sz)
            }
            Err(err) => {
                match &err {
                    MzMLParserError::EOF => {}
                    err => log::error!("Error while reading ImzML spectrum: {err}"),
                };
                Err(err)
            }
        }
    }

    fn load_ibd_arrays(
        &mut self,
        spectrum: &mut MultiLayerSpectrum<C, D>,
    ) -> Result<(), MzMLParserError> {
        if let Some(ref mut arrays) = spectrum.arrays {
            for array in arrays.values_mut() {
                // Look for IBD parameters we stored during parsing
                let offset_param = array.params.as_ref().and_then(|params| {
                    params
                        .iter()
                        .find(|p| p.accession == Some(1000102)) // IMS:1000102 external offset
                        .and_then(|p| p.value.to_u64().ok())
                });

                let length_param = array.params.as_ref().and_then(|params| {
                    params
                        .iter()
                        .find(|p| p.accession == Some(1000103)) // IMS:1000103 external array length
                        .and_then(|p| p.value.to_u64().ok())
                });

                if let (Some(offset), Some(length)) = (offset_param, length_param) {
                    // Read from IBD file
                    use std::io::{Seek, SeekFrom};
                    self.ibd_handle.seek(SeekFrom::Start(offset)).map_err(|e| {
                        MzMLParserError::IOError(MzMLParserState::BinaryDataArray, e)
                    })?;

                    match array.compression {
                        // NoCompression in imzML IBD means raw, unencoded bytes of the native dtype
                        BinaryCompressionType::NoCompression | BinaryCompressionType::Decoded => {
                            let elem_size = array.dtype.size_of();
                            let total_bytes = (length as usize) * elem_size;
                            let mut buffer = vec![0u8; total_bytes];
                            self.ibd_handle.read_exact(&mut buffer).map_err(|e| {
                                MzMLParserError::IOError(MzMLParserState::BinaryDataArray, e)
                            })?;
                            array
                                .set_data(buffer.into(), array.compression)
                                .map_err(|e| {
                                    MzMLParserError::ArrayDecodingError(
                                        MzMLParserState::BinaryDataArray,
                                        array.name.clone(),
                                        e,
                                    )
                                })?;
                            array.compression = BinaryCompressionType::Decoded;
                        }
                        // Strictly speaking there are specific CVs for compression of the IBD rather than using the ones in the standard PSI ontology.
                        // For now this should be considered a TODO rather than trying something technically incorrect.
                        other => {
                            return Err(MzMLParserError::IncompleteElementError(
                                format!(
                                    "Unsupported compression type {:?} for imzML IBD data",
                                    other
                                ),
                                MzMLParserState::BinaryDataArray,
                            ));
                        }
                    }
                }
            }
        }
        Ok(())
    }

    /// Read the next spectrum directly. Used to implement iteration.
    pub fn read_next(&mut self) -> Option<MultiLayerSpectrum<C, D>> {
        if self.state == MzMLParserState::EOF {
            return None;
        }
        let mut spectrum = MultiLayerSpectrum::<C, D>::default();
        match self.read_into(&mut spectrum) {
            Ok(_sz) => Some(spectrum),
            Err(err) => {
                match err {
                    MzMLParserError::EOF => {}
                    err => {
                        trace!("Failed to read next spectrum: {err}");
                    }
                }
                None
            }
        }
    }

    /// Check that the next XML tag on the stream matches `next_tag` and then restore the stream
    /// position. This is used to sanity check random access jumps.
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
                    trace!("From {position}, the next start tag was {:?}", e.name());
                    e.name().0 == next_tag.as_bytes()
                }
                Event::End(ref e) => {
                    trace!("From {position}, the next end tag was {:?}", e.name());
                    false
                }
                Event::Empty(ref e) => {
                    trace!("From {position}, the next empty tag was {:?}", e.name());
                    e.name().0 == next_tag.as_bytes()
                }
                Event::Text(_) => {
                    trace!("From {position}, the next event was text");
                    false
                }
                Event::Eof => {
                    trace!("From {position}, the next was EOF");
                    false
                }
                e => {
                    trace!("From {position}, the next was {:?}", e);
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

    pub fn get_chromatogram_by_id(&mut self, id: &str) -> Option<Chromatogram> {
        let offset = self.chromatogram_index.get(id)?;
        let start = self
            .handle
            .stream_position()
            .expect("Failed to save checkpoint");
        self.seek(SeekFrom::Start(offset))
            .expect("Failed to move seek to offset");
        debug_assert!(
            self.check_stream("chromatogram").unwrap(),
            "The next XML tag was not `chromatogram`"
        );
        self.state = MzMLParserState::Resume;
        let result = self._read_next_chromatogram();
        self.seek(SeekFrom::Start(start))
            .expect("Failed to restore offset");
        result.ok()
    }

    pub fn get_chromatogram_by_index(&mut self, index: usize) -> Option<Chromatogram> {
        let (_key, offset) = self.chromatogram_index.get_index(index)?;
        let start = self
            .handle
            .stream_position()
            .expect("Failed to save checkpoint");
        self.seek(SeekFrom::Start(offset))
            .expect("Failed to move seek to offset");
        debug_assert!(
            self.check_stream("chromatogram").unwrap(),
            "The next XML tag was not `chromatogram`"
        );
        self.state = MzMLParserState::Resume;
        let result = self._read_next_chromatogram();
        self.seek(SeekFrom::Start(start))
            .expect("Failed to restore offset");
        result.ok()
    }

    pub fn iter_chromatograms(&mut self) -> ChromatogramIter<'_, R, S, C, D> {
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
                    XMLError::IllFormed(quick_xml::errors::IllFormedError::MismatchedEndTag {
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

    pub fn reinterpret<C1: CentroidLike, D1: DeconvolutedCentroidLike>(
        self,
    ) -> Result<ImzMLReaderType<R, S, C1, D1>, ReinterpretPeakTypesError> {
        let this: ImzMLReaderType<R, S, C1, D1> = ImzMLReaderType {
            centroid_type: PhantomData::default(),
            deconvoluted_type: PhantomData::default(),
            buffer: self.buffer,
            state: self.state,
            handle: self.handle,
            ibd_handle: self.ibd_handle,
            chromatogram_index: self.chromatogram_index,
            error: self.error,
            spectrum_index: self.spectrum_index,
            file_metadata: self.file_metadata,
            reference_param_groups: self.reference_param_groups,
            detail_level: self.detail_level,
            num_spectra: self.num_spectra,
            instrument_id_map: self.instrument_id_map,
            imzml_metadata: self.imzml_metadata,
        };
        Ok(this)
    }
}

impl<
        R: Read + Seek,
        S: Read + Seek,
        C: CentroidLike + BuildFromArrayMap,
        D: DeconvolutedCentroidLike + BuildFromArrayMap,
    > ChromatogramSource for ImzMLReaderType<R, S, C, D>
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

/// [`ImzMLReaderType`] instances are [`Iterator`]s over [`MultiLayerSpectrum`], like all
/// file format readers. This involves advancing the position of the internal imzML file
/// reader in-place without seeking.
impl<
        R: Read + Seek,
        S: Read + Seek,
        C: CentroidLike + BuildFromArrayMap,
        D: DeconvolutedCentroidLike + BuildFromArrayMap,
    > Iterator for ImzMLReaderType<R, S, C, D>
{
    type Item = MultiLayerSpectrum<C, D>;

    fn next(&mut self) -> Option<Self::Item> {
        self.read_next()
    }
}

/// They can also be used to fetch specific spectra by ID, index, or start
/// time when the underlying file stream supports [`io::Seek`].
impl<
        R: Read + Seek,
        S: Read + Seek,
        C: CentroidLike + BuildFromArrayMap,
        D: DeconvolutedCentroidLike + BuildFromArrayMap,
    > SpectrumSource<C, D, MultiLayerSpectrum<C, D>> for ImzMLReaderType<R, S, C, D>
{
    /// Retrieve a spectrum by it's native ID
    fn get_spectrum_by_id(&mut self, id: &str) -> Option<MultiLayerSpectrum<C, D>> {
        let offset = self.spectrum_index.get(id)?;
        let start = self
            .handle
            .stream_position()
            .expect("Failed to save checkpoint");
        self.handle
            .seek(SeekFrom::Start(offset))
            .expect("Failed to move seek to offset");
        // Skip check_stream for now - not implemented
        self.state = MzMLParserState::Resume;
        let result = self.read_next();
        self.handle
            .seek(SeekFrom::Start(start))
            .expect("Failed to restore offset");
        result
    }

    /// Retrieve a spectrum by it's integer index
    fn get_spectrum_by_index(&mut self, index: usize) -> Option<MultiLayerSpectrum<C, D>> {
        let (_id, offset) = self.spectrum_index.get_index(index)?;
        let byte_offset = offset;
        let start = self
            .handle
            .stream_position()
            .expect("Failed to save checkpoint");
        self.handle.seek(SeekFrom::Start(byte_offset)).ok()?;
        // Skip check_stream for now - not implemented
        self.state = MzMLParserState::Resume;
        let result = self.read_next();
        self.handle
            .seek(SeekFrom::Start(start))
            .expect("Failed to restore offset");
        result
    }

    /// Return the data stream to the beginning
    fn reset(&mut self) {
        self.state = MzMLParserState::Resume;
        self.handle
            .seek(SeekFrom::Start(0))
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
        R: Read + Seek,
        S: Read + Seek,
        C: CentroidLike + BuildFromArrayMap,
        D: DeconvolutedCentroidLike + BuildFromArrayMap,
    > RandomAccessSpectrumIterator<C, D, MultiLayerSpectrum<C, D>> for ImzMLReaderType<R, S, C, D>
{
    fn start_from_id(&mut self, id: &str) -> Result<&mut Self, SpectrumAccessError> {
        match self._offset_of_id(id) {
            Some(offset) => match self.handle.seek(SeekFrom::Start(offset)) {
                Ok(_) => Ok(self),
                Err(err) => Err(SpectrumAccessError::IOError(Some(err))),
            },
            None => Err(SpectrumAccessError::SpectrumIdNotFound(id.to_string())),
        }
    }

    fn start_from_index(&mut self, index: usize) -> Result<&mut Self, SpectrumAccessError> {
        match self._offset_of_index(index) {
            Some(offset) => match self.handle.seek(SeekFrom::Start(offset)) {
                Ok(_) => Ok(self),
                Err(err) => Err(SpectrumAccessError::IOError(Some(err))),
            },
            None => Err(SpectrumAccessError::SpectrumIndexNotFound(index)),
        }
    }

    fn start_from_time(&mut self, time: f64) -> Result<&mut Self, SpectrumAccessError> {
        match self._offset_of_time(time) {
            Some(offset) => match self.handle.seek(SeekFrom::Start(offset)) {
                Ok(_) => Ok(self),
                Err(err) => Err(SpectrumAccessError::IOError(Some(err))),
            },
            None => Err(SpectrumAccessError::SpectrumNotFound),
        }
    }
}

impl<
        R: Read + Seek,
        S: Read + Seek,
        C: CentroidLike + BuildFromArrayMap,
        D: DeconvolutedCentroidLike + BuildFromArrayMap,
    > ImzMLReaderType<R, S, C, D>
{
    /// Convenience wrappers mirroring the mzML reader
    pub fn seek(&mut self, pos: SeekFrom) -> io::Result<u64> {
        self.handle.seek(pos)
    }

    pub fn stream_position(&mut self) -> io::Result<u64> {
        self.handle.stream_position()
    }

    /// Builds an offset index to each `<spectrum>` XML element
    /// by doing a fast pre-scan of the XML file.
    pub fn build_index(&mut self) -> u64 {
        let n = crate::io::mzml::build_spectrum_index(
            &mut self.handle,
            &mut self.spectrum_index,
            &mut self.buffer,
        );
        self.file_metadata
            .set_spectrum_count_hint(Some(self.spectrum_index.len() as u64));
        n.expect("Failed to build index from stream")
    }
}

/// Iterator over chromatograms for imzML, paralleling the mzML implementation
pub struct ChromatogramIter<
    'a,
    R: Read + Seek,
    S: Read + Seek,
    C: CentroidLike + BuildFromArrayMap,
    D: DeconvolutedCentroidLike + BuildFromArrayMap,
> {
    reader: &'a mut ImzMLReaderType<R, S, C, D>,
    index: usize,
}

impl<
        'a,
        R: Read + Seek,
        S: Read + Seek,
        C: CentroidLike + BuildFromArrayMap,
        D: DeconvolutedCentroidLike + BuildFromArrayMap,
    > ChromatogramIter<'a, R, S, C, D>
{
    pub fn new(reader: &'a mut ImzMLReaderType<R, S, C, D>) -> Self {
        Self { reader, index: 0 }
    }
}

impl<
        R: Read + Seek,
        S: Read + Seek,
        C: CentroidLike + BuildFromArrayMap,
        D: DeconvolutedCentroidLike + BuildFromArrayMap,
    > Iterator for ChromatogramIter<'_, R, S, C, D>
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

/// For open_file we assume that the IBD file is named the same as the imzML file
impl<C: CentroidLike + BuildFromArrayMap, D: DeconvolutedCentroidLike + BuildFromArrayMap>
    MZFileReader<C, D, MultiLayerSpectrum<C, D>> for ImzMLReaderType<fs::File, fs::File, C, D>
{
    fn open_file(_source: fs::File) -> io::Result<Self> {
        #[cfg(feature = "filename")]
        {
            // Get the path from the file using the filename crate
            let xml_path = filename::file_name(&_source)?;

            // Derive IBD path from imzML path
            let mut ibd_path = xml_path.with_extension("ibd");
            if !ibd_path.exists() {
                // Try .IBD (uppercase)
                ibd_path = xml_path.with_extension("IBD");
                if !ibd_path.exists() {
                    return Err(io::Error::new(
                        io::ErrorKind::NotFound,
                        format!(
                            "Could not find associated IBD file for imzML at {}",
                            ibd_path.display()
                        ),
                    ));
                }
            }

            // Open the IBD file
            let ibd_file = fs::File::open(&ibd_path)?;

            // Create the reader with both files
            Self::try_new(_source, ibd_file)
        }
        #[cfg(not(feature = "filename"))]
        {
            // Cannot implement without filename feature
            Err(io::Error::new(
                io::ErrorKind::Unsupported,
                "Cannot open imzML from File handle without the `filename` feature - use open_path() or ImzMLReaderType::new() directly"
            ))
        }
    }

    fn open_path<P>(path: P) -> io::Result<Self>
    where
        P: Into<std::path::PathBuf> + Clone,
    {
        let path: std::path::PathBuf = path.into();
        let xml_file = fs::File::open(&path)?;
        let mut ibd_path = path.with_extension("ibd");
        if !ibd_path.exists() {
            ibd_path = path.with_extension("IBD");
        }
        let ibd_file = fs::File::open(&ibd_path)?;
        Self::try_new(xml_file, ibd_file)
    }

    fn construct_index_from_stream(&mut self) -> u64 {
        // Index should already be constructed during metadata parsing
        self.spectrum_index.len() as u64
    }
}

impl<R: Read + Seek, S: Read + Seek, C: CentroidLike, D: DeconvolutedCentroidLike>
    MSDataFileMetadata for ImzMLReaderType<R, S, C, D>
{
    crate::delegate_impl_metadata_trait!(file_metadata);
}

pub type ImzMLReader<R, S> = ImzMLReaderType<R, S, CentroidPeak, DeconvolutedPeak>;

impl<C: CentroidLike + BuildFromArrayMap, D: DeconvolutedCentroidLike + BuildFromArrayMap>
    IntoIonMobilityFrameSource<C, D> for ImzMLReaderType<fs::File, fs::File, C, D>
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
