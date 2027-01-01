use std::collections::HashMap;
use std::fmt::Display;
use std::io::SeekFrom;
use std::{io, mem};

use jiff::Timestamp;
use log::warn;
use mzdata_bindata::BinaryDataArrayType;
use mzdata_meta::{DissociationEnergyConversionError, FileMetadataConfig, MassSpectrometryRun};
use mzdata_param::ParamValueParseError;
use quick_xml::events::{BytesEnd, BytesStart, BytesText};
use quick_xml::Error as XMLError;

use thiserror::Error;

use super::reader::Bytes;
use crate::io::traits::SeekRead;
use crate::io::OffsetIndex;
use crate::meta::{
    Component, ComponentType, DataProcessing, FileDescription, InstrumentConfiguration,
    MassSpectrometerFileFormatTerm, NativeSpectrumIdentifierFormatTerm, ProcessingMethod, Sample,
    ScanSettings, Software, SourceFile,
};
use crate::params::{curie_to_num, ControlledVocabulary, Param, ParamCow, Unit};
use crate::prelude::*;
use crate::spectrum::{bindata::ArrayRetrievalError, ArrayType};

pub(crate) fn decode_latin1_escape(value: &[u8]) -> String {
    quick_xml::escape::escape(encoding_rs::mem::decode_latin1(value).as_ref()).into()
}

/**
The different states the [`MzMLReaderType`](crate::io::mzml::MzMLReaderType) can enter while parsing
different phases of the document. This information is really only
needed by the module consumer to determine where in the document an
error occurred.
*/
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
pub enum MzMLParserState {
    Start = 0,
    Resume,

    // Top-level metadata
    CVList,
    FileDescription,
    FileContents,
    SourceFileList,
    SourceFile,

    ScanSettingsList,
    ScanSettings,
    SourceFileRefList,
    TargetList,
    Target,

    ReferenceParamGroupList,
    ReferenceParamGroup,

    Sample,
    SampleList,

    SoftwareList,
    Software,

    InstrumentConfigurationList,
    InstrumentConfiguration,
    ComponentList,
    Source,
    Analyzer,
    Detector,

    DataProcessingList,
    DataProcessing,
    ProcessingMethod,

    Run,

    // Spectrum and Chromatogram List Elements
    Spectrum,

    SpectrumList,

    BinaryDataArrayList,
    BinaryDataArray,
    Binary,

    ScanList,
    Scan,
    ScanWindowList,
    ScanWindow,

    PrecursorList,
    Precursor,
    IsolationWindow,
    SelectedIonList,
    SelectedIon,
    Activation,

    ProductList,
    Product,
    ProductIsolationWindow,

    SpectrumDone,
    SpectrumListDone,

    ChromatogramList,
    Chromatogram,
    ChromatogramDone,
    ChromatogramListDone,

    Other,
    ParserError,
    EOF,
}

static MZML_TAGS_TO_STATE: phf::Map<&'static [u8], MzMLParserState> = phf::phf_map! {
    b"softwareList" => MzMLParserState::SoftwareList,
    b"precursor" => MzMLParserState::Precursor,
    b"sourceFileList" => MzMLParserState::SourceFileList,
    b"software" => MzMLParserState::Software,
    b"spectrumList" => MzMLParserState::SpectrumList,
    b"chromatogramList" => MzMLParserState::ChromatogramList,
    b"chromatogram" => MzMLParserState::Chromatogram,
    b"analyzer" => MzMLParserState::Analyzer,
    b"spectrum" => MzMLParserState::Spectrum,
    b"scanList" => MzMLParserState::ScanList,
    b"selectedIonList" => MzMLParserState::SelectedIonList,
    b"binary" => MzMLParserState::Binary,
    b"fileDescription" => MzMLParserState::FileDescription,
    b"binaryDataArrayList" => MzMLParserState::BinaryDataArrayList,
    b"dataProcessingList" => MzMLParserState::DataProcessingList,
    b"source" => MzMLParserState::Source,
    b"precursorList" => MzMLParserState::PrecursorList,
    b"product" => MzMLParserState::Product,
    b"productList" => MzMLParserState::ProductList,
    b"scan" => MzMLParserState::Scan,
    b"processingMethod" => MzMLParserState::ProcessingMethod,
    b"activation" => MzMLParserState::Activation,
    b"sourceFile" => MzMLParserState::SourceFile,
    b"selectedIon" => MzMLParserState::SelectedIon,
    b"dataProcessing" => MzMLParserState::DataProcessing,
    b"instrumentConfiguration" => MzMLParserState::InstrumentConfiguration,
    b"binaryDataArray" => MzMLParserState::BinaryDataArray,
    b"scanWindow" => MzMLParserState::ScanWindow,
    b"detector" => MzMLParserState::Detector,
    b"instrumentConfigurationList" => MzMLParserState::InstrumentConfigurationList,
    b"run" => MzMLParserState::Run,
    b"scanWindowList" => MzMLParserState::ScanWindowList,
    b"isolationWindow" => MzMLParserState::IsolationWindow,
    b"componentList" => MzMLParserState::ComponentList,
};

pub(crate) fn tag_to_state(tag: &[u8]) -> Option<MzMLParserState> {
    MZML_TAGS_TO_STATE.get(tag).copied()
}

impl Display for MzMLParserState {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_fmt(format_args!("{:?}", self))
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum EntryType {
    #[default]
    Spectrum,
    Chromatogram,
}

/**
All the ways that mzML parsing can go wrong
*/
#[derive(Debug, Error)]
pub enum MzMLParserError {
    #[error("An error occurred outside of normal conditions {0}")]
    UnknownError(MzMLParserState),
    #[error("An incomplete spectrum was parsed")]
    IncompleteSpectrum,
    #[error("An incomplete element {0} was encountered in {1}")]
    IncompleteElementError(String, MzMLParserState),
    #[error("An XML error {1} was encountered in {0}")]
    XMLError(MzMLParserState, #[source] XMLError),
    #[error("An XML error {1} was encountered in {0}: {2}")]
    XMLErrorContext(MzMLParserState, #[source] XMLError, String),
    #[error("Attempting to parse attribute {attribute_name} with value {value} as type {expected_type} failed in {state}")]
    ValueTypeCoercionError {
        state: MzMLParserState,
        attribute_name: String,
        value: String,
        expected_type: String,
    },
    #[error("Failed to convert dissociation energy term: {0}")]
    DissociationEnergyError(#[source] #[from] DissociationEnergyConversionError),
    #[error("Attempting to resolve reference {missing_key} in {collection_name} from state {state} failed")]
    MissingReferenceError {
        state: MzMLParserState,
        collection_name: String,
        missing_key: String,
    },
    #[error("An IO error {1} was encountered in {0}")]
    IOError(MzMLParserState, #[source] io::Error),
    #[error("The {0} section is over")]
    SectionOver(&'static str),
    #[error("Failed to decode {1}: {2} for {0}")]
    ArrayDecodingError(MzMLParserState, ArrayType, ArrayRetrievalError),
    #[error("Reached the end of the file")]
    EOF,
}

impl MzMLParserError {
    pub fn from_int_parse(
        e: core::num::ParseIntError,
        state: MzMLParserState,
        attribute_name: impl ToString,
        value: impl ToString,
    ) -> Self {
        Self::ValueTypeCoercionError {
            state,
            attribute_name: attribute_name.to_string(),
            value: value.to_string(),
            expected_type: format!("integer ({e})"),
        }
    }

    pub fn from_float_parse(
        e: core::num::ParseIntError,
        state: MzMLParserState,
        attribute_name: impl ToString,
        value: impl ToString,
    ) -> Self {
        Self::ValueTypeCoercionError {
            state,
            attribute_name: attribute_name.to_string(),
            value: value.to_string(),
            expected_type: format!("float ({e})"),
        }
    }

    pub fn from_param_value_parse(
        e: ParamValueParseError,
        state: MzMLParserState,
        attribute_name: impl ToString,
        value: impl ToString,
    ) -> Self {
        match e {
            ParamValueParseError::FailedToExtractFloat(e) => Self::ValueTypeCoercionError {
                state,
                attribute_name: attribute_name.to_string(),
                value: value.to_string(),
                expected_type: format!("integer ({})", e.unwrap_or_else(|| "N/A".into())),
            },
            ParamValueParseError::FailedToExtractInt(e) => Self::ValueTypeCoercionError {
                state,
                attribute_name: attribute_name.to_string(),
                value: value.to_string(),
                expected_type: format!("float ({})", e.unwrap_or_else(|| "N/A".into())),
            },
            ParamValueParseError::FailedToExtractString
            | ParamValueParseError::FailedToExtractBuffer => Self::ValueTypeCoercionError {
                state,
                attribute_name: attribute_name.to_string(),
                value: value.to_string(),
                expected_type: "string".into(),
            },
        }
    }
}

impl From<MzMLParserError> for io::Error {
    fn from(value: MzMLParserError) -> Self {
        match value {
            MzMLParserError::IOError(_, ref e) => io::Error::new(e.kind(), value),
            _ => io::Error::new(io::ErrorKind::InvalidData, value),
        }
    }
}

pub(crate) type ParserResult = Result<MzMLParserState, MzMLParserError>;

/**
Common XML error handling behaviors
*/
pub trait XMLParseBase {
    fn handle_xml_error(&self, error: quick_xml::Error, state: MzMLParserState) -> MzMLParserError {
        MzMLParserError::XMLError(state, error)
    }
}

/**
Common `CVParam` parsing behaviors
*/
pub trait CVParamParse: XMLParseBase {
    fn handle_param_borrowed<'inner, 'outer: 'inner + 'event, 'event: 'inner>(
        event: &'event BytesStart<'event>,
        reader_position: usize,
        state: MzMLParserState,
    ) -> Result<ParamCow<'inner>, MzMLParserError> {
        let mut name = None;
        let mut value = None;
        let mut accession = None;
        let mut controlled_vocabulary = None;
        let mut unit = Unit::Unknown;

        for attr_parsed in event.attributes() {
            match attr_parsed {
                Ok(attr) => match attr.key.as_ref() {
                    b"name" => {
                        name = Some(attr.normalized_value(quick_xml::XmlVersion::Implicit1_0).or_else(|_| {
                            log::debug!("Non-UTF-8 detected in parameter name at {reader_position} in state {state}");
                            Ok(decode_latin1_escape(&attr.value).into())
                        }).unwrap_or_else(|e: quick_xml::Error| {
                            panic!("Error decoding CV param name at {}: {}", reader_position, e)
                        }));
                    }
                    b"value" => {
                        value = Some(attr.normalized_value(quick_xml::XmlVersion::Implicit1_0).or_else(|_| {
                            log::debug!("Non-UTF-8 detected in parameter value at {reader_position} in state {state}");
                            Ok(decode_latin1_escape(&attr.value).into())
                        }).unwrap_or_else(|e: quick_xml::Error| {
                            panic!(
                                "Error decoding CV param value at {}: {}",
                                reader_position, e
                            )
                        }));
                    }
                    b"cvRef" => {
                        let cv_id = attr
                            .normalized_value(quick_xml::XmlVersion::Implicit1_0)
                            .unwrap_or_else(|e| {
                                panic!(
                                    "Error decoding CV param reference at {}: {}",
                                    reader_position, e
                                )
                            });
                        controlled_vocabulary = cv_id
                            .parse::<ControlledVocabulary>()
                            .unwrap_or_else(|_| {
                                panic!("Failed to parse controlled vocabulary ID {}", cv_id)
                            })
                            .as_option();
                    }
                    b"accession" => {
                        let v = attr
                            .normalized_value(quick_xml::XmlVersion::Implicit1_0)
                            .unwrap_or_else(|e| {
                                panic!(
                                    "Error decoding CV param accession at {}: {}",
                                    reader_position, e
                                )
                            });
                        let (_, acc) = curie_to_num(&v);
                        accession = acc;
                    }
                    b"unitName" => {
                        let v = attr.normalized_value(quick_xml::XmlVersion::Implicit1_0).or_else(|_| {
                            log::debug!("Non-UTF-8 detected in parameter unit name at {reader_position} in state {state}");
                            Ok(decode_latin1_escape(&attr.value).into())
                        }).unwrap_or_else(|e: quick_xml::Error| {
                            panic!(
                                "Error decoding CV param unit name at {}: {}",
                                reader_position, e
                            )
                        });
                        // Files may use an older name, so only the accession is known
                        match Unit::from_name(&v) {
                            Unit::Unknown => {}
                            known => unit = known,
                        }
                    }
                    b"unitAccession" => {
                        let v = attr
                            .normalized_value(quick_xml::XmlVersion::Implicit1_0)
                            .unwrap_or_else(|e| {
                                panic!(
                                    "Error decoding CV param unit name at {}: {}",
                                    reader_position, e
                                )
                            });
                        match Unit::from_accession(&v) {
                            Unit::Unknown => {}
                            known => unit = known,
                        }
                    }
                    b"unitCvRef" => {}
                    _ => {}
                },
                Err(msg) => return Err(MzMLParserError::XMLError(state, msg.into())),
            }
        }
        let param = ParamCow::new(
            name.unwrap(),
            value.unwrap_or_default().into(),
            accession,
            controlled_vocabulary,
            unit,
        );
        Ok(param)
    }

    fn handle_param(
        event: &BytesStart,
        reader_position: usize,
        state: MzMLParserState,
    ) -> Result<Param, MzMLParserError> {
        let mut param = Param::new();
        let mut unit_name = None;
        let mut unit_accession = None;
        for attr_parsed in event.attributes() {
            match attr_parsed {
                Ok(attr) => match attr.key.as_ref() {
                    b"name" => {
                        param.name = attr
                            .normalized_value(quick_xml::XmlVersion::Implicit1_0)
                            .or_else(|_| {
                                log::debug!("Non-UTF-8 detected in parameter name at {reader_position} in state {state}");
                                Ok(decode_latin1_escape(&attr.value).into())
                            })
                            .unwrap_or_else(|e: quick_xml::Error| {
                                panic!("Error decoding CV param name at {}: {}", reader_position, e)
                            })
                            .to_string();
                    }
                    b"value" => {
                        param.value = attr
                            .normalized_value(quick_xml::XmlVersion::Implicit1_0)
                            .or_else(|_| {
                                log::debug!("Non-UTF-8 detected in parameter value at {reader_position} in state {state}");
                                Ok(decode_latin1_escape(&attr.value).into())
                            })
                            .unwrap_or_else(|e: quick_xml::Error| {
                                panic!(
                                    "Error decoding CV param value at {}: {}",
                                    reader_position, e
                                )
                            })
                            .into();
                    }
                    b"cvRef" => {
                        let cv_id = attr
                            .normalized_value(quick_xml::XmlVersion::Implicit1_0)
                            .unwrap_or_else(|e| {
                                panic!(
                                    "Error decoding CV param reference at {}: {}",
                                    reader_position, e
                                )
                            });
                        param.controlled_vocabulary = cv_id
                            .parse::<ControlledVocabulary>()
                            .unwrap_or_else(|_| {
                                panic!("Failed to parse controlled vocabulary ID {}", cv_id)
                            })
                            .as_option();
                    }
                    b"accession" => {
                        let v = attr
                            .normalized_value(quick_xml::XmlVersion::Implicit1_0)
                            .unwrap_or_else(|e| {
                                panic!(
                                    "Error decoding CV param accession at {}: {}",
                                    reader_position, e
                                )
                            });
                        let (_, acc) = curie_to_num(&v);
                        param.accession = acc;
                    }
                    b"unitName" => {
                        let v = attr.normalized_value(quick_xml::XmlVersion::Implicit1_0).or_else(|_| {
                            log::debug!("Non-UTF-8 detected in parameter unit name at {reader_position} in state {state}");
                            Ok(decode_latin1_escape(&attr.value).into())
                        }).unwrap_or_else(|e: quick_xml::Error| {
                            panic!(
                                "Error decoding CV param unit name at {}: {}",
                                reader_position, e
                            )
                        });
                        unit_name = Some(Unit::from_name(&v));
                    }
                    b"unitAccession" => {
                        let v = attr
                            .normalized_value(quick_xml::XmlVersion::Implicit1_0)
                            .unwrap_or_else(|e| {
                                panic!(
                                    "Error decoding CV param unit name at {}: {}",
                                    reader_position, e
                                )
                            });
                        unit_accession = Some(Unit::from_accession(&v));
                    }
                    b"unitCvRef" => {}
                    _ => {}
                },
                Err(msg) => return Err(MzMLParserError::XMLError(state, msg.into())),
            }
        }
        if let Some(unit_acc) = unit_accession {
            match unit_acc {
                Unit::Unknown => {}
                _ => {
                    param.unit = unit_acc;
                }
            }
        }
        if let Some(unit_name) = unit_name {
            match unit_name {
                Unit::Unknown => {}
                _ => {
                    param.unit = unit_name;
                }
            }
        }
        Ok(param)
    }
}

/// Elements that never hold anything are handled by `empty_element`, also when they are written
/// with an end tag of their own, as in `<cvParam ...></cvParam>`
pub(crate) fn is_empty_element(event: &BytesStart) -> bool {
    matches!(
        event.name().as_ref(),
        b"cvParam"
            | b"userParam"
            | b"referenceableParamGroupRef"
            | b"softwareRef"
            | b"sourceFileRef"
    )
}

/// SAX-style start/end/text/empty event handlers
pub trait MzMLSAX {
    /// Called on opening tag of an XML element
    fn start_element(&mut self, event: &BytesStart, state: MzMLParserState) -> ParserResult;

    /// Called on a self-contained tag of an XML element `<... />`
    fn empty_element(
        &mut self,
        event: &BytesStart,
        state: MzMLParserState,
        reader_position: usize,
    ) -> ParserResult;

    /// Called on closing tag of an XML element
    fn end_element(&mut self, event: &BytesEnd, state: MzMLParserState) -> ParserResult;

    fn text(&mut self, event: &BytesText, state: MzMLParserState) -> ParserResult;
}

/// Errors that can occur while extracting the trailing index of an `indexedmzML` document
#[derive(Debug, Error)]
pub enum MzMLIndexingError {
    #[error("Offset index not found")]
    OffsetNotFound,
    #[error("XML error {0} occurred while reading out mzML index")]
    XMLError(
        #[from]
        #[source]
        XMLError,
    ),
    #[error("IO error {0} occurred while reading out mzML index")]
    IOError(
        #[from]
        #[source]
        io::Error,
    ),
}

impl From<MzMLIndexingError> for io::Error {
    fn from(value: MzMLIndexingError) -> Self {
        match value {
            MzMLIndexingError::OffsetNotFound => io::Error::new(io::ErrorKind::InvalidData, value),
            MzMLIndexingError::XMLError(e) => match &e {
                XMLError::Io(e) => io::Error::new(e.kind(), e.clone()),
                _ => io::Error::new(io::ErrorKind::InvalidData, e),
            },
            MzMLIndexingError::IOError(e) => e,
        }
    }
}

#[derive(Debug, Default, Clone)]
pub struct IndexedMzMLIndexExtractor {
    pub spectrum_index: OffsetIndex,
    pub chromatogram_index: OffsetIndex,
    pub state: IndexParserState,
    last_id: String,
    /// Whether an entry had to be left out because it has no ID
    pub(crate) incomplete: bool,
}

#[derive(Debug, Clone, Copy, Default)]
pub enum IndexParserState {
    #[default]
    Start,
    SeekingOffset,
    SpectrumIndexList,
    ChromatogramIndexList,
    Done,
}

impl Display for IndexParserState {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_fmt(format_args!("{:?}", self))
    }
}

impl XMLParseBase for IndexedMzMLIndexExtractor {}

impl IndexedMzMLIndexExtractor {
    pub fn new() -> IndexedMzMLIndexExtractor {
        IndexedMzMLIndexExtractor {
            spectrum_index: OffsetIndex::new("spectrum".into()),
            chromatogram_index: OffsetIndex::new("chromatogram".into()),
            last_id: String::new(),
            ..Default::default()
        }
    }

    pub fn find_offset_from_reader<R: SeekRead>(
        &mut self,
        reader: &mut R,
    ) -> Result<Option<u64>, MzMLIndexingError> {
        self.state = IndexParserState::SeekingOffset;
        reader.seek(SeekFrom::End(-200))?;
        let mut buf = Bytes::new();
        reader.read_to_end(&mut buf)?;
        let pattern = regex::Regex::new("<indexListOffset>(\\d+)</indexListOffset>").unwrap();
        if let Some(captures) = pattern.captures(&String::from_utf8_lossy(&buf)) {
            if let Some(offset) = captures.get(1) {
                if let Ok(offset) = offset.as_str().parse::<u64>() {
                    return Ok(Some(offset));
                }
            }
        }
        Ok(None)
    }

    pub fn start_element(
        &mut self,
        event: &BytesStart,
        state: IndexParserState,
    ) -> Result<IndexParserState, MzMLIndexingError> {
        let elt_name = event.name();
        match elt_name.as_ref() {
            b"offset" => {
                for attr_parsed in event.attributes() {
                    match attr_parsed {
                        Ok(attr) => {
                            if attr.key.as_ref() == b"idRef" {
                                self.last_id = attr
                                    .normalized_value(quick_xml::XmlVersion::Implicit1_0)
                                    .map(|v| v.to_string())
                                    .or_else(|_| -> Result<String, quick_xml::Error> {
                                        log::trace!("Detected non-UTF8 character in idRef");
                                        Ok(decode_latin1_escape(&attr.value))
                                    })
                                    .unwrap_or_else(|e| {
                                        panic!(
                                            "Error decoding idRef on offset {e} from bytes {:?}",
                                            attr.value
                                        )
                                    });
                            }
                        }
                        Err(err) => {
                            return Err(MzMLIndexingError::XMLError(err.into()));
                        }
                    }
                }
            }
            b"index" => {
                for attr_parsed in event.attributes() {
                    match attr_parsed {
                        Ok(attr) => {
                            if attr.key.as_ref() == b"name" {
                                let index_name = attr
                                    .normalized_value(quick_xml::XmlVersion::Implicit1_0)?
                                    .to_string();
                                match index_name.as_ref() {
                                    "spectrum" => {
                                        self.state = IndexParserState::SpectrumIndexList;
                                        return Ok(IndexParserState::SpectrumIndexList);
                                    }
                                    "chromatogram" => {
                                        self.state = IndexParserState::ChromatogramIndexList;
                                        return Ok(IndexParserState::ChromatogramIndexList);
                                    }
                                    _ => {}
                                }
                            }
                        }
                        Err(err) => {
                            return Err(MzMLIndexingError::XMLError(err.into()));
                        }
                    }
                }
            }
            b"indexList" => {}
            _ => {}
        }

        Ok(state)
    }

    pub fn end_element(
        &mut self,
        event: &BytesEnd,
        state: IndexParserState,
    ) -> Result<IndexParserState, MzMLIndexingError> {
        let elt_name = event.name();
        match elt_name.as_ref() {
            b"offset" => {}
            b"index" => {}
            b"indexList" => return Ok(IndexParserState::Done),
            _ => {}
        }
        Ok(state)
    }

    pub fn text(
        &mut self,
        event: &BytesText,
        state: IndexParserState,
    ) -> Result<IndexParserState, XMLError> {
        match state {
            IndexParserState::SpectrumIndexList => {
                let decoded = event.decode()?;
                let bin = quick_xml::escape::unescape(&decoded)?;
                if let Ok(offset) = bin.parse::<u64>() {
                    if !self.last_id.is_empty() {
                        let key = mem::take(&mut self.last_id);
                        self.spectrum_index.insert(key, offset);
                    } else {
                        warn!("Out of order text in index");
                        self.incomplete = true;
                    }
                }
            }
            IndexParserState::ChromatogramIndexList => {
                let decoded = event
                    .decode()?;
                let bin = quick_xml::escape::unescape(&decoded)?;
                if let Ok(offset) = bin.parse::<u64>() {
                    if !self.last_id.is_empty() {
                        let key = mem::take(&mut self.last_id);
                        self.chromatogram_index.insert(key, offset);
                    } else {
                        warn!("Out of order text in index");
                        self.incomplete = true;
                    }
                }
            }
            _ => {}
        }
        Ok(state)
    }
}

#[derive(Debug, Default)]
pub struct ArrayTypesCollector {
    pub spectrum_counts: HashMap<(ArrayType, Unit), usize>,
    pub chromatogrma_counts: HashMap<(ArrayType, Unit), usize>,
    current_array_type: Option<ArrayType>,
    current_array_unit: Unit,
    current_data_type: Option<BinaryDataArrayType>,
    state: EntryType,
    in_array: bool,
}

impl XMLParseBase for ArrayTypesCollector {}
impl CVParamParse for ArrayTypesCollector {}

impl MzMLSAX for ArrayTypesCollector {
    fn start_element(&mut self, event: &BytesStart, state: MzMLParserState) -> ParserResult {
        let next_elt = tag_to_state(event.name().as_ref());
        if let Some(next_elt) = next_elt {
            match next_elt {
                MzMLParserState::BinaryDataArray => self.in_array = true,
                MzMLParserState::Spectrum => self.state = EntryType::Spectrum,
                MzMLParserState::Chromatogram => self.state = EntryType::Chromatogram,
                _ => {}
            }
            Ok(next_elt)
        } else {
            Ok(state)
        }
    }

    fn empty_element(
        &mut self,
        event: &BytesStart,
        state: MzMLParserState,
        reader_position: usize,
    ) -> ParserResult {
        if self.in_array {
            let param = Self::handle_param_borrowed(event, reader_position, state)?;
            if let Some(curie) = param.curie() {
                if let Some(tp) = ArrayType::from_accession(curie) {
                    self.current_array_type = Some(tp);
                    self.current_array_unit = param.unit;
                } else if let Some(dt) = BinaryDataArrayType::from_accession(curie) {
                    self.current_data_type = Some(dt);
                }
            }
        }
        Ok(state)
    }

    fn end_element(&mut self, event: &BytesEnd, state: MzMLParserState) -> ParserResult {
        let last_elt = tag_to_state(event.name().as_ref());
        if let Some(last_elt) = last_elt {
            match last_elt {
                MzMLParserState::BinaryDataArray => {
                    if let Some(at) = self.current_array_type.take() {
                        let store = match self.state {
                            EntryType::Spectrum => &mut self.spectrum_counts,
                            EntryType::Chromatogram => &mut self.chromatogrma_counts,
                        };
                        *store.entry((at, self.current_array_unit)).or_default() += 1;
                    }
                    self.current_array_type = None;
                    self.current_array_unit = Unit::Unknown;
                    self.in_array = false;
                }
                _ => {}
            }
            Ok(last_elt)
        } else {
            Ok(state)
        }
    }

    fn text(&mut self, _event: &BytesText, state: MzMLParserState) -> ParserResult {
        Ok(state)
    }
}

/**A SAX-style parser for building up the metadata section prior to the `<run>` element
of an mzML file.*/
#[derive(Debug, Default)]
pub struct FileMetadataBuilder<'a> {
    pub file_description: FileDescription,
    pub instrument_configurations: Vec<InstrumentConfiguration>,
    pub softwares: Vec<Software>,
    pub samples: Vec<Sample>,
    pub scan_settings: Vec<ScanSettings>,
    pub data_processings: Vec<DataProcessing>,
    pub reference_param_groups: HashMap<String, Vec<Param>>,
    pub last_group: String,
    pub(crate) instrument_id_map: Option<&'a mut IncrementingIdMap>,

    // Run attributes
    pub run_id: Option<String>,
    pub default_instrument_config: Option<u32>,
    pub default_source_file: Option<String>,
    pub start_timestamp: Option<Timestamp>,
    pub run_parameters: Vec<Param>,

    // SpectrumList attributes
    pub num_spectra: Option<u64>,
    pub default_data_processing: Option<String>,
}

impl XMLParseBase for FileMetadataBuilder<'_> {}
impl CVParamParse for FileMetadataBuilder<'_> {}

impl FileMetadataBuilder<'_> {
    pub fn make_run(&self) -> MassSpectrometryRun {
        let mut this = MassSpectrometryRun::new(
            self.run_id.clone(),
            self.default_data_processing.clone(),
            self.default_instrument_config.clone(),
            self.default_source_file.clone(),
            self.start_timestamp.clone(),
        );
        this.params.extend(self.run_parameters.iter().cloned());
        this
    }
    pub fn as_file_metadata(&self) -> FileMetadataConfig {
        FileMetadataConfig::new(
            self.file_description.clone(),
            self.instrument_configurations
                .iter()
                .cloned()
                .map(|v| (v.id, v))
                .collect(),
            self.softwares.clone(),
            self.samples.clone(),
            self.scan_settings.clone(),
            self.data_processings.clone(),
            self.make_run(),
            self.num_spectra,
        )
    }

    pub fn start_element(&mut self, event: &BytesStart, state: MzMLParserState) -> ParserResult {
        let elt_name = event.name();
        match elt_name.as_ref() {
            b"fileDescription" => return Ok(MzMLParserState::FileDescription),
            b"fileContent" => return Ok(MzMLParserState::FileContents),
            b"sourceFileList" => return Ok(MzMLParserState::SourceFileList),
            b"sourceFile" => {
                let mut source_file = SourceFile::default();
                for attr_parsed in event.attributes() {
                    match attr_parsed {
                        Ok(attr) => {
                            if attr.key.as_ref() == b"id" {
                                source_file.id = attr
                                    .normalized_value(quick_xml::XmlVersion::Implicit1_0)
                                    .map_err(|e| {
                                        MzMLParserError::XMLErrorContext(state, e, "id".to_string())
                                    })?
                                    .to_string();
                            } else if attr.key.as_ref() == b"name" {
                                source_file.name = attr
                                    .normalized_value(quick_xml::XmlVersion::Implicit1_0)
                                    .map_err(|e| {
                                        MzMLParserError::XMLErrorContext(
                                            state,
                                            e,
                                            "name".to_string(),
                                        )
                                    })?
                                    .to_string();
                            } else if attr.key.as_ref() == b"location" {
                                source_file.location = attr
                                    .normalized_value(quick_xml::XmlVersion::Implicit1_0)
                                    .map_err(|e| {
                                        MzMLParserError::XMLErrorContext(
                                            state,
                                            e,
                                            "location".to_string(),
                                        )
                                    })?
                                    .to_string();
                            }
                        }
                        Err(msg) => {
                            return Err(self.handle_xml_error(msg.into(), state));
                        }
                    }
                }
                self.file_description.source_files.push(source_file);
                return Ok(MzMLParserState::SourceFile);
            }
            b"softwareList" => return Ok(MzMLParserState::SoftwareList),
            b"software" => {
                let mut software = Software::default();
                for attr_parsed in event.attributes() {
                    match attr_parsed {
                        Ok(attr) => {
                            if attr.key.as_ref() == b"id" {
                                software.id = attr
                                    .normalized_value(quick_xml::XmlVersion::Implicit1_0)
                                    .map_err(|e| {
                                        MzMLParserError::XMLErrorContext(state, e, "id".into())
                                    })?
                                    .to_string();
                            } else if attr.key.as_ref() == b"version" {
                                software.version = attr
                                    .normalized_value(quick_xml::XmlVersion::Implicit1_0)
                                    .map_err(|e| {
                                        MzMLParserError::XMLErrorContext(
                                            state,
                                            e,
                                            "version".to_string(),
                                        )
                                    })?
                                    .to_string();
                            }
                        }
                        Err(msg) => {
                            return Err(self.handle_xml_error(msg.into(), state));
                        }
                    }
                }
                self.softwares.push(software);
                return Ok(MzMLParserState::Software);
            }
            b"referenceableParamGroupList" => {
                return Ok(MzMLParserState::ReferenceParamGroupList);
            }
            b"referenceableParamGroup" => {
                for attr_parsed in event.attributes() {
                    match attr_parsed {
                        Ok(attr) => {
                            if attr.key.as_ref() == b"id" {
                                let key = attr
                                    .normalized_value(quick_xml::XmlVersion::Implicit1_0)
                                    .map_err(|e| {
                                        MzMLParserError::XMLErrorContext(state, e, "id".to_string())
                                    })?
                                    .to_string();
                                self.reference_param_groups.entry(key.clone()).or_default();
                                self.last_group = key;
                            }
                        }
                        Err(msg) => {
                            return Err(self.handle_xml_error(msg.into(), state));
                        }
                    }
                }
                return Ok(MzMLParserState::ReferenceParamGroup);
            }
            b"instrumentConfigurationList" => {
                return Ok(MzMLParserState::InstrumentConfigurationList)
            }
            b"instrumentConfiguration" => {
                let mut ic = InstrumentConfiguration::default();
                for attr_parsed in event.attributes() {
                    match attr_parsed {
                        Ok(attr) => match attr.key.as_ref() {
                            b"id" => {
                                let name = attr
                                    .normalized_value(quick_xml::XmlVersion::Implicit1_0)
                                    .map_err(|e| {
                                        MzMLParserError::XMLErrorContext(state, e, "id".to_string())
                                    })?;
                                ic.id = self
                                    .instrument_id_map
                                    .as_mut()
                                    .expect("An instrument ID map was not provided")
                                    .get(name.as_ref());
                                ic.name = Some(name.to_string());
                            }
                            b"scanSettingsRef" => {
                                let name = attr
                                    .normalized_value(quick_xml::XmlVersion::Implicit1_0)
                                    .map_err(|e| {
                                        MzMLParserError::XMLErrorContext(
                                            state,
                                            e,
                                            "scanSettingsRef".to_string(),
                                        )
                                    })?;
                                ic.scan_settings_reference = Some(name.to_string());
                            }
                            _ => {}
                        },
                        Err(msg) => {
                            return Err(self.handle_xml_error(msg.into(), state));
                        }
                    }
                }
                self.instrument_configurations.push(ic);
                return Ok(MzMLParserState::InstrumentConfiguration);
            }
            b"componentList" => return Ok(MzMLParserState::ComponentList),
            b"source" => {
                let mut source = Component {
                    component_type: ComponentType::IonSource,
                    ..Default::default()
                };
                for attr_parsed in event.attributes() {
                    match attr_parsed {
                        Ok(attr) => {
                            if attr.key.as_ref() == b"order" {
                                let order = attr
                                    .normalized_value(quick_xml::XmlVersion::Implicit1_0)
                                    .map_err(|e| {
                                        MzMLParserError::XMLErrorContext(
                                            state,
                                            e,
                                            "order".to_string(),
                                        )
                                    })?;

                                source.order = order.parse().map_err(|e| {
                                    MzMLParserError::from_int_parse(e, state, "order", order)
                                })?;
                            }
                        }
                        Err(msg) => {
                            return Err(self.handle_xml_error(msg.into(), state));
                        }
                    }
                }
                self.instrument_configurations
                    .last_mut()
                    .unwrap()
                    .components
                    .push(source);
                return Ok(MzMLParserState::Source);
            }
            b"analyzer" => {
                let mut analyzer = Component {
                    component_type: ComponentType::Analyzer,
                    ..Default::default()
                };
                for attr_parsed in event.attributes() {
                    match attr_parsed {
                        Ok(attr) => {
                            if attr.key.as_ref() == b"order" {
                                let order = attr
                                    .normalized_value(quick_xml::XmlVersion::Implicit1_0)
                                    .map_err(|e| {
                                        MzMLParserError::XMLErrorContext(
                                            state,
                                            e,
                                            "order".to_string(),
                                        )
                                    })?;

                                analyzer.order = order.parse().map_err(|e| {
                                    MzMLParserError::from_int_parse(e, state, "order", order)
                                })?;
                            }
                        }
                        Err(msg) => {
                            return Err(self.handle_xml_error(msg.into(), state));
                        }
                    }
                }
                self.instrument_configurations
                    .last_mut()
                    .unwrap()
                    .components
                    .push(analyzer);
                return Ok(MzMLParserState::Analyzer);
            }
            b"detector" => {
                let mut detector = Component {
                    component_type: ComponentType::Detector,
                    ..Default::default()
                };
                for attr_parsed in event.attributes() {
                    match attr_parsed {
                        Ok(attr) => {
                            if attr.key.as_ref() == b"order" {
                                let order = attr
                                    .normalized_value(quick_xml::XmlVersion::Implicit1_0)
                                    .map_err(|e| {
                                        MzMLParserError::XMLErrorContext(
                                            state,
                                            e,
                                            "order".to_string(),
                                        )
                                    })?;

                                detector.order = order.parse().map_err(|e| {
                                    MzMLParserError::from_int_parse(e, state, "order", order)
                                })?;
                            }
                        }
                        Err(msg) => {
                            return Err(self.handle_xml_error(msg.into(), state));
                        }
                    }
                }
                self.instrument_configurations
                    .last_mut()
                    .unwrap()
                    .components
                    .push(detector);
                return Ok(MzMLParserState::Detector);
            }
            b"sampleList" => return Ok(MzMLParserState::SampleList),
            b"sample" => {
                let mut sample = Sample::default();
                for attr_parsed in event.attributes() {
                    match attr_parsed {
                        Ok(attr) => {
                            if attr.key.as_ref() == b"id" {
                                sample.id = attr
                                    .normalized_value(quick_xml::XmlVersion::Implicit1_0)
                                    .map_err(|e| {
                                        MzMLParserError::XMLErrorContext(state, e, "id".to_string())
                                    })?
                                    .to_string();
                            } else if attr.key.as_ref() == b"name" {
                                sample.name = Some(
                                    attr.normalized_value(quick_xml::XmlVersion::Implicit1_0)
                                        .map_err(|e| {
                                            MzMLParserError::XMLErrorContext(
                                                state,
                                                e,
                                                "name".to_string(),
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
                self.samples.push(sample);
                return Ok(MzMLParserState::Sample);
            }
            b"dataProcessingList" => return Ok(MzMLParserState::DataProcessingList),
            b"dataProcessing" => {
                let mut dp = DataProcessing::default();
                let mut has_id = false;
                for attr_parsed in event.attributes() {
                    match attr_parsed {
                        Ok(attr) => {
                            if attr.key.as_ref() == b"id" {
                                dp.id = attr
                                    .normalized_value(quick_xml::XmlVersion::Implicit1_0)
                                    .map_err(|e| {
                                        MzMLParserError::XMLErrorContext(state, e, "id".to_string())
                                    })?
                                    .to_string();
                                has_id = true;
                            }
                        }
                        Err(msg) => {
                            return Err(self.handle_xml_error(msg.into(), state));
                        }
                    }
                }
                if !has_id {
                    log::error!("dataProcessing did not have an id attribute");
                }
                self.data_processings.push(dp);
                return Ok(MzMLParserState::DataProcessing);
            }
            b"processingMethod" => {
                let mut method = ProcessingMethod::default();
                for attr_parsed in event.attributes() {
                    match attr_parsed {
                        Ok(attr) => {
                            if attr.key.as_ref() == b"order" {
                                let order = attr
                                    .normalized_value(quick_xml::XmlVersion::Implicit1_0)
                                    .map_err(|e| {
                                        MzMLParserError::XMLErrorContext(
                                            state,
                                            e,
                                            "order".to_string(),
                                        )
                                    })?;
                                method.order = order.parse().map_err(|e| {
                                    MzMLParserError::from_int_parse(e, state, "order", order)
                                })?;
                            } else if attr.key.as_ref() == b"softwareRef" {
                                method.software_reference = attr
                                    .normalized_value(quick_xml::XmlVersion::Implicit1_0)
                                    .map_err(|e| {
                                        MzMLParserError::XMLErrorContext(
                                            state,
                                            e,
                                            "softwareRef".to_string(),
                                        )
                                    })?
                                    .to_string();
                            }
                        }
                        Err(msg) => {
                            return Err(self.handle_xml_error(msg.into(), state));
                        }
                    }
                }
                self.data_processings
                    .last_mut()
                    .unwrap()
                    .methods
                    .push(method);
                return Ok(MzMLParserState::ProcessingMethod);
            }
            b"run" => {
                let mut has_id = false;
                for attr in event.attributes().flatten() {
                    match attr.key.as_ref() {
                        b"id" => {
                            self.run_id = Some(
                                attr.normalized_value(quick_xml::XmlVersion::Implicit1_0)
                                    .map_err(|e| {
                                        MzMLParserError::XMLErrorContext(state, e, "id".to_string())
                                    })?
                                    .to_string(),
                            );
                            has_id = true;
                        }
                        b"defaultInstrumentConfigurationRef" => {
                            let value = attr
                                .normalized_value(quick_xml::XmlVersion::Implicit1_0)
                                .map_err(|e| {
                                MzMLParserError::XMLErrorContext(
                                    state,
                                    e,
                                    "defaultInstrumentConfigurationRef".to_string(),
                                )
                            })?;
                            self.default_instrument_config =
                                self.instrument_id_map.as_mut().map(|m| m.get(&value));
                        }
                        b"defaultSourceFileRef" => {
                            self.default_source_file = Some(
                                attr.normalized_value(quick_xml::XmlVersion::Implicit1_0)
                                    .map_err(|e| {
                                        MzMLParserError::XMLErrorContext(
                                            state,
                                            e,
                                            "defaultSourceFileRef".to_string(),
                                        )
                                    })?
                                    .to_string(),
                            );
                        }
                        b"startTimeStamp" => {
                            let val = attr
                                .normalized_value(quick_xml::XmlVersion::Implicit1_0)
                                .map_err(|e| {
                                    MzMLParserError::XMLErrorContext(
                                        state,
                                        e,
                                        "startTimeStamp".to_string(),
                                    )
                                })?;
                            let val = val.parse().inspect_err(
                                |e| {
                                    log::error!("Expected a dateTime value conforming to ISO 8601 standard: {e}");
                                }
                            ).ok();
                            self.start_timestamp = val;
                        }
                        _ => {}
                    }
                }
                if !has_id {
                    log::error!("run did not have an id attribute");
                }
                return Ok(MzMLParserState::Run);
            }
            b"spectrumList" => {
                for attr in event.attributes().flatten() {
                    match attr.key.as_ref() {
                        b"count" => {
                            self.num_spectra = attr
                                .normalized_value(quick_xml::XmlVersion::Implicit1_0)
                                .map_err(|e| {
                                    MzMLParserError::XMLErrorContext(state, e, "count".to_string())
                                })?
                                .parse()
                                .map_err(|e| {
                                    log::error!("Error parsing spectrum list size: {e}");
                                    e
                                })
                                .ok();
                        }
                        b"defaultDataProcessingRef" => {
                            let value = attr
                                .normalized_value(quick_xml::XmlVersion::Implicit1_0)
                                .map_err(|e| {
                                MzMLParserError::XMLErrorContext(
                                    state,
                                    e,
                                    "defaultDataProcessingRef".to_string(),
                                )
                            })?;
                            self.default_data_processing = Some(value.to_string())
                        }
                        _ => {}
                    }
                }
                return Ok(MzMLParserState::SpectrumList);
            }
            b"scanSettingsList" => return Ok(MzMLParserState::ScanSettingsList),
            b"scanSettings" => {
                let mut settings = ScanSettings::default();
                let mut has_id = false;
                for attr_parsed in event.attributes() {
                    match attr_parsed {
                        Ok(attr) => {
                            if attr.key.as_ref() == b"id" {
                                settings.id = attr
                                    .normalized_value(quick_xml::XmlVersion::Implicit1_0)
                                    .map_err(|e| {
                                        MzMLParserError::XMLErrorContext(state, e, "id".to_string())
                                    })?
                                    .to_string();
                                has_id = true;
                            }
                        }
                        Err(msg) => {
                            return Err(self.handle_xml_error(msg.into(), state));
                        }
                    }
                }
                if !has_id {
                    log::error!("scanSettings did not have an id attribute");
                }
                self.scan_settings.push(settings);
                return Ok(MzMLParserState::ScanSettings);
            }
            b"sourceFileRefList" => return Ok(MzMLParserState::SourceFileRefList),
            b"targetList" => return Ok(MzMLParserState::TargetList),
            b"target" => {
                self.scan_settings
                    .last_mut()
                    .unwrap()
                    .targets
                    .push(Default::default());
                return Ok(MzMLParserState::Target);
            }
            _ => {}
        }

        Ok(state)
    }

    pub fn fill_param_into(&mut self, param: Param, state: MzMLParserState) {
        match state {
            MzMLParserState::SourceFile => {
                let sf = self.file_description.source_files.last_mut().unwrap();
                if let Some(curie) = param.curie() {
                    if NativeSpectrumIdentifierFormatTerm::from_curie(&curie).is_some() {
                        sf.id_format = Some(param);
                    } else if MassSpectrometerFileFormatTerm::from_curie(&curie).is_some() {
                        sf.file_format = Some(param);
                    } else {
                        sf.add_param(param)
                    }
                } else {
                    sf.add_param(param)
                }
            }
            MzMLParserState::Sample => {
                let sample = self.samples.last_mut().unwrap();
                sample.add_param(param)
            }
            MzMLParserState::FileContents => {
                self.file_description.add_param(param);
            }
            MzMLParserState::Run => {
                self.run_parameters.push(param);
            }
            MzMLParserState::InstrumentConfiguration => {
                self.instrument_configurations
                    .last_mut()
                    .unwrap()
                    .add_param(param);
            }
            MzMLParserState::Software => self.softwares.last_mut().unwrap().add_param(param),
            MzMLParserState::ProcessingMethod => self
                .data_processings
                .last_mut()
                .unwrap()
                .methods
                .last_mut()
                .unwrap()
                .add_param(param),
            MzMLParserState::Detector | MzMLParserState::Analyzer | MzMLParserState::Source => self
                .instrument_configurations
                .last_mut()
                .unwrap()
                .components
                .last_mut()
                .unwrap()
                .add_param(param),
            MzMLParserState::ReferenceParamGroup => {
                self.reference_param_groups
                    .get_mut(&self.last_group)
                    .unwrap()
                    .push(param);
            }
            MzMLParserState::ScanSettings => {
                self.scan_settings.last_mut().unwrap().add_param(param);
            }
            MzMLParserState::Target => {
                self.scan_settings
                    .last_mut()
                    .unwrap()
                    .targets
                    .last_mut()
                    .unwrap()
                    .add_param(param);
            }
            _ => {}
        }
    }

    pub fn empty_element(
        &mut self,
        event: &BytesStart,
        state: MzMLParserState,
        reader_position: usize,
    ) -> ParserResult {
        let elt_name = event.name();
        match elt_name.as_ref() {
            b"cvParam" | b"userParam" => match Self::handle_param(event, reader_position, state) {
                Ok(param) => {
                    self.fill_param_into(param, state);
                    return Ok(state);
                }
                Err(err) => return Err(err),
            },
            b"softwareRef" => {
                if state == MzMLParserState::InstrumentConfiguration {
                    let ic = self.instrument_configurations.last_mut().unwrap();
                    for attr_parsed in event.attributes() {
                        match attr_parsed {
                            Ok(attr) => {
                                if attr.key.as_ref() == b"ref" {
                                    ic.software_reference = attr
                                        .normalized_value(quick_xml::XmlVersion::Implicit1_0)
                                        .map_err(|e| {
                                            MzMLParserError::XMLErrorContext(
                                                state,
                                                e,
                                                "ref".to_string(),
                                            )
                                        })?
                                        .to_string();
                                }
                            }
                            Err(msg) => {
                                return Err(self.handle_xml_error(msg.into(), state));
                            }
                        }
                    }
                }
            }
            b"referenceableParamGroupRef" => {
                for attr_parsed in event.attributes() {
                    match attr_parsed {
                        Ok(attr) => {
                            if attr.key.as_ref() == b"ref" {
                                let group_id = attr
                                    .normalized_value(quick_xml::XmlVersion::Implicit1_0)
                                    .map_err(|e| {
                                        MzMLParserError::XMLErrorContext(
                                            state,
                                            e,
                                            "ref".to_string(),
                                        )
                                    })?
                                    .to_string();

                                let param_group = match self.reference_param_groups.get(&group_id) {
                                    Some(params) => params.clone(),
                                    None => {
                                        return Err(MzMLParserError::MissingReferenceError {
                                            state,
                                            collection_name: "ReferenceableParamGroup".to_string(),
                                            missing_key: group_id.clone(),
                                        })
                                    }
                                };

                                for param in param_group {
                                    self.fill_param_into(param, state)
                                }
                            }
                        }
                        Err(msg) => {
                            return Err(self.handle_xml_error(msg.into(), state));
                        }
                    }
                }
            }
            b"sourceFileRef" => {
                if state == MzMLParserState::SourceFileRefList {
                    let settings = self.scan_settings.last_mut().unwrap();
                    for attr_parsed in event.attributes() {
                        match attr_parsed {
                            Ok(attr) => {
                                if attr.key.as_ref() == b"ref" {
                                    settings.source_file_refs.push(
                                        attr.normalized_value(quick_xml::XmlVersion::Implicit1_0)
                                            .map_err(|e| {
                                                MzMLParserError::XMLErrorContext(
                                                    state,
                                                    e,
                                                    "ref".to_string(),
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
                }
            }
            // Any other element starts and ends here, such as `<software id="..." version="..."/>`
            _ => {
                self.start_element(event, state)?;
            }
        }
        Ok(state)
    }

    pub fn end_element(&mut self, event: &BytesEnd, state: MzMLParserState) -> ParserResult {
        let elt_name = event.name();
        match elt_name.as_ref() {
            b"fileDescription" => return Ok(MzMLParserState::FileDescription),
            b"fileContent" => return Ok(MzMLParserState::FileDescription),
            b"sourceFile" => return Ok(MzMLParserState::SourceFileList),
            b"softwareList" => return Ok(MzMLParserState::SoftwareList),
            b"software" => return Ok(MzMLParserState::SoftwareList),
            b"sample" => return Ok(MzMLParserState::SampleList),
            b"sampleList" => return Ok(MzMLParserState::SampleList),
            b"referenceableParamGroupList" => {
                return Ok(MzMLParserState::ReferenceParamGroupList);
            }
            b"instrumentConfigurationList" => {
                return Ok(MzMLParserState::InstrumentConfigurationList)
            }
            b"instrumentConfiguration" => return Ok(MzMLParserState::InstrumentConfigurationList),
            b"componentList" => return Ok(MzMLParserState::InstrumentConfiguration),
            b"source" => return Ok(MzMLParserState::ComponentList),
            b"analyzer" => return Ok(MzMLParserState::ComponentList),
            b"detector" => return Ok(MzMLParserState::ComponentList),
            b"dataProcessingList" => return Ok(MzMLParserState::DataProcessingList),
            b"dataProcessing" => return Ok(MzMLParserState::DataProcessingList),
            b"processingMethod" => return Ok(MzMLParserState::DataProcessing),
            b"scanSettings" => return Ok(MzMLParserState::ScanSettingsList),
            b"scanSettingsList" => return Ok(MzMLParserState::ScanSettingsList),
            b"targetList" => return Ok(MzMLParserState::ScanSettings),
            b"sourceFileRefList" => return Ok(MzMLParserState::ScanSettings),
            b"target" => return Ok(MzMLParserState::TargetList),
            b"run" => {
                // TODO
            }
            _ => {}
        }
        Ok(state)
    }

    pub fn text(&mut self, _event: &BytesText, state: MzMLParserState) -> ParserResult {
        Ok(state)
    }
}

/// A mapping from [`String`] to [`u32`] that automatically increments when
/// a new key is provided. A relatively safe means of maintaining an internally
/// consistent mapping from a textual source ID to an in-memory numeric ID.
#[derive(Debug, Default, Clone)]
pub struct IncrementingIdMap {
    id_map: HashMap<String, u32>,
    next_id: u32,
}

impl IncrementingIdMap {
    /// Get the numeric ID for a textual ID, automatically issuing a new
    /// numeric ID when a new textual ID is provided.
    pub fn get(&mut self, key: &str) -> u32 {
        if let Some(value) = self.id_map.get(key) {
            *value
        } else {
            let value = self.next_id;
            self.id_map.insert(key.to_string(), self.next_id);
            self.next_id += 1;
            value
        }
    }
}

/// Builds an offset index to each `<spectrum>` XML element by doing a fast pre-scan
/// of an mzML or imzML file. This is a shared utility function used by both
/// [`MzMLReaderType`](crate::io::mzml::MzMLReaderType) and
/// [`ImzMLReaderType`](crate::io::imzml::ImzMLReaderType).
///
/// # Arguments
/// * `handle` - A seekable buffered reader positioned at any point in the file
/// * `spectrum_index` - The offset index to populate with spectrum ID -> byte offset mappings
/// * `buffer` - A reusable buffer for XML parsing
///
/// # Returns
/// The byte offset where indexing stopped (usually at the end of `<spectrumList>`)
pub fn build_spectrum_index<R: SeekRead>(
    handle: &mut io::BufReader<R>,
    spectrum_index: &mut OffsetIndex,
    buffer: &mut Bytes,
) -> io::Result<u64> {
    build_index_impl(handle, spectrum_index, None, buffer, false)
}

/// Like [`build_spectrum_index`], but also indexes each `<chromatogram>` XML element.
pub(crate) fn build_record_index<R: SeekRead>(
    handle: &mut io::BufReader<R>,
    spectrum_index: &mut OffsetIndex,
    chromatogram_index: &mut OffsetIndex,
    buffer: &mut Bytes,
) -> io::Result<u64> {
    build_index_impl(
        handle,
        spectrum_index,
        Some(chromatogram_index),
        buffer,
        false,
    )
}

#[cfg(feature = "imzml")]
pub(crate) fn try_build_spectrum_index<R: SeekRead>(
    handle: &mut io::BufReader<R>,
    spectrum_index: &mut OffsetIndex,
    buffer: &mut Bytes,
) -> io::Result<u64> {
    build_index_impl(handle, spectrum_index, None, buffer, true)
}

fn build_index_impl<R: SeekRead>(
    handle: &mut io::BufReader<R>,
    spectrum_index: &mut OffsetIndex,
    mut chromatogram_index: Option<&mut OffsetIndex>,
    buffer: &mut Bytes,
    stop_on_xml_error: bool,
) -> io::Result<u64> {
    use log::trace;
    use quick_xml::{events::Event, Reader};

    let start = handle.stream_position()?;
    trace!(
        "Starting to build offset index by traversing the file, storing last position as {start}"
    );
    handle.seek(SeekFrom::Start(0))?;
    let mut reader = Reader::from_reader(&mut *handle);
    reader.config_mut().trim_text(true);
    loop {
        match reader.read_event_into(buffer) {
            Ok(Event::Start(ref e)) => {
                let index = match e.name().as_ref() {
                    b"spectrum" => Some(&mut *spectrum_index),
                    b"chromatogram" => chromatogram_index.as_deref_mut(),
                    _ => None,
                };
                if let Some(index) = index {
                    // Hit a record, extract ID and save current offset
                    for attr_parsed in e.attributes() {
                        match attr_parsed {
                            Ok(attr) => {
                                if attr.key.as_ref() == b"id" {
                                    let scan_id = attr
                                        .normalized_value(quick_xml::XmlVersion::Implicit1_0)
                                        .map_err(|err| {
                                            io::Error::new(io::ErrorKind::InvalidData, err)
                                        })?
                                        .to_string();
                                    // This count is off by 2 because somehow the < and > bytes are removed?
                                    index.insert(
                                        scan_id,
                                        reader.buffer_position() - e.len() as u64 - 2,
                                    );
                                    break;
                                };
                            }
                            Err(_msg) => {}
                        }
                    }
                }
            }
            Ok(Event::End(ref e)) => {
                match e.name().as_ref() {
                    b"spectrumList" if chromatogram_index.is_none() => break,
                    b"run" => break,
                    _ => {}
                }
            }
            Ok(Event::Eof) => {
                break;
            }
            Err(err) if stop_on_xml_error => {
                let kind = match &err {
                    quick_xml::Error::Io(err) => err.kind(),
                    _ => io::ErrorKind::InvalidData,
                };
                return Err(io::Error::new(kind, err));
            }
            _ => {}
        };
        buffer.clear();
    }
    let offset = reader.buffer_position();
    trace!("Ended indexing scan at offset {offset}. Restoring starting position {start}");
    handle.seek(SeekFrom::Start(start))?;
    spectrum_index.init = true;
    let mut found = !spectrum_index.is_empty();
    if let Some(index) = chromatogram_index {
        index.init = true;
        found |= !index.is_empty();
    }
    if !found {
        warn!("A spectrum index was built but no entries were found")
    }
    Ok(offset)
}

/// Give every self-closing element an end tag of its own. Each has to be on a line of its own.
#[cfg(test)]
pub(crate) fn with_end_tags(text: &str) -> String {
    text.lines()
        .map(|line| match line.strip_suffix("/>") {
            Some(start) => {
                let name = start.trim_start()[1..].split(' ').next().unwrap();
                format!("{start}></{name}>\n")
            }
            None => format!("{line}\n"),
        })
        .collect()
}
