use std::collections::HashMap;
use std::io::SeekFrom;
use std::marker::PhantomData;
use std::mem;
use std::pin::Pin;

use futures::stream;
use tokio::io::{AsyncRead, AsyncReadExt, AsyncSeek, AsyncSeekExt, BufReader};
use tokio::{self, io};

use log::{debug, warn};

use quick_xml::{
    events::{BytesEnd, BytesStart, BytesText, Event},
    Error as XMLError, Reader,
};

use mzpeaks::{CentroidPeak, DeconvolutedPeak};

#[cfg(feature = "async")]
use crate::io::traits::AsyncMZFileReader;

use crate::{
    io::{
        traits::{
            AsyncRandomAccessSpectrumIterator, AsyncSpectrumSource,
            SpectrumStream, AsyncGeneric3DIonMobilityFrameSource, AsyncIntoIonMobilityFrameSource
        },
        utils::DetailLevel,
    },
    meta::{
        DataProcessing, FileDescription, InstrumentConfiguration, MSDataFileMetadata,
        MassSpectrometryRun, Sample, Software, ScanSettings,
    },
    params::Param,
    prelude::*,
    spectrum::{
        bindata::BuildFromArrayMap,
        spectrum_types::MultiLayerSpectrum,
        Chromatogram,
        HasIonMobility,
    },
};

use super::{
    super::offset_index::OffsetIndex,
    reader::{Bytes, MzMLSpectrumBuilder, SpectrumBuilding},
    reading_shared::{
        is_empty_element, FileMetadataBuilder, IncrementingIdMap, IndexParserState,
        MzMLIndexingError, MzMLParserError, MzMLParserState, MzMLSAX, XMLParseBase,
    },
};

// Need to learn more about async traits
// use super::super::traits::{
//     MZFileReader, RandomAccessSpectrumIterator, ScanAccessError, SpectrumSource,
// };

pub trait AsyncReadType: AsyncRead + AsyncReadExt {}

impl<T> AsyncReadType for T where T: AsyncRead + AsyncReadExt {}

const BUFFER_SIZE: usize = 10000;

/// An asynchronous version of [`MzMLReaderType`](crate::io::mzml::MzMLReaderType) that
/// works with the `tokio` runtime.
pub struct MzMLReaderType<
    R: AsyncReadType + Unpin,
    C: CentroidLike + Send + Sync = CentroidPeak,
    D: DeconvolutedCentroidLike + Send + Sync = DeconvolutedPeak,
> {
    /// The state the parser was in last.
    pub state: MzMLParserState,
    /// The raw reader
    handle: BufReader<R>,
    /// A place to store the last error the parser encountered
    error: Option<Box<MzMLParserError>>,
    /// A spectrum ID to byte offset for fast random access
    pub spectrum_index: OffsetIndex,
    pub chromatogram_index: OffsetIndex,
    /// The description of the file's contents and the previous data files that were
    /// consumed to produce it.
    pub(crate) file_description: FileDescription,
    /// A mapping of different instrument configurations (source, analyzer, detector) components
    /// by ID string.
    pub(crate) instrument_configurations: HashMap<u32, InstrumentConfiguration>,
    /// The different software components that were involved in the processing and creation of this
    /// file.
    pub(crate) softwares: Vec<Software>,
    pub(crate) scan_settings: Vec<ScanSettings>,
    pub(crate) samples: Vec<Sample>,
    /// The data processing and signal transformation operations performed on the raw data in previous
    /// source files to produce this file's contents.
    pub(crate) data_processings: Vec<DataProcessing>,
    /// A cache of repeated paramters
    pub reference_param_groups: HashMap<String, Vec<Param>>,

    pub detail_level: DetailLevel,

    pub(crate) instrument_id_map: Box<IncrementingIdMap>,

    pub run: MassSpectrometryRun,

    // SpectrumList attributes
    num_spectra: Option<u64>,

    buffer: Bytes,
    centroid_type: PhantomData<C>,
    deconvoluted_type: PhantomData<D>,
}

impl<
        'a,
        R: AsyncReadType + Unpin,
        C: CentroidLike + Send + Sync + BuildFromArrayMap,
        D: DeconvolutedCentroidLike + Send + Sync + BuildFromArrayMap,
    > MzMLReaderType<R, C, D>
{
    /// Create a new [`MzMLReaderType`] instance, wrapping the [`tokio::io::AsyncRead`] handle
    /// provided with an `[io::BufReader`] and parses the metadata section of the file.
    pub async fn new(file: R) -> MzMLReaderType<R, C, D> {
        Self::with_buffer_capacity_and_detail_level(file, BUFFER_SIZE, DetailLevel::Full).await
    }

    pub async fn with_buffer_capacity_and_detail_level(
        file: R,
        capacity: usize,
        detail_level: DetailLevel,
    ) -> MzMLReaderType<R, C, D> {
        let handle = BufReader::with_capacity(capacity, file);
        let mut inst = MzMLReaderType {
            handle,
            state: MzMLParserState::Start,
            error: None,
            buffer: Bytes::new(),
            spectrum_index: OffsetIndex::new("spectrum".to_owned()),
            chromatogram_index: OffsetIndex::new("chromatogram".into()),
            file_description: FileDescription::default(),
            instrument_configurations: HashMap::new(),
            softwares: Vec::new(),
            scan_settings: Vec::new(),
            samples: Vec::new(),
            data_processings: Vec::new(),
            reference_param_groups: HashMap::new(),
            detail_level,

            centroid_type: PhantomData,
            deconvoluted_type: PhantomData,
            instrument_id_map: IncrementingIdMap::default().into(),
            run: MassSpectrometryRun::default(),
            num_spectra: None,
        };
        match inst.parse_metadata().await {
            Ok(()) => {}
            Err(_err) => {}
        }
        inst
    }

    /**Parse the metadata section of the file using [`FileMetadataBuilder`]
     */
    async fn parse_metadata(&mut self) -> Result<(), MzMLParserError> {
        let mut reader = Reader::from_reader(&mut self.handle);
        reader.config_mut().trim_text(true);
        let mut accumulator = FileMetadataBuilder {
            instrument_id_map: Some(&mut self.instrument_id_map),
            ..Default::default()
        };
        loop {
            match reader.read_event_into_async(&mut self.buffer).await {
                Ok(Event::Start(ref e)) if !is_empty_element(e) => {
                    match accumulator.start_element(e, self.state) {
                        Ok(state) => {
                            self.state = state;
                            match &self.state {
                                MzMLParserState::Run
                                | MzMLParserState::SpectrumList
                                | MzMLParserState::Spectrum => break,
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
                    match accumulator.empty_element(e, self.state, reader.buffer_position() as usize) {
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
                        }
                    }
                    _ => {
                        self.error = Some(
                            MzMLParserError::IncompleteElementError(
                                String::from_utf8_lossy(&self.buffer).to_string(),
                                self.state,
                            )
                            .into(),
                        );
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

        self.run.id = accumulator.run_id;
        self.run.default_instrument_id = accumulator.default_instrument_config;
        self.run.default_source_file_id = accumulator.default_source_file;
        self.run.start_time = accumulator.start_timestamp;
        self.run.default_data_processing_id = accumulator.default_data_processing;
        self.num_spectra = accumulator.num_spectra;
        self.scan_settings = accumulator.scan_settings;

        match self.state {
            MzMLParserState::SpectrumDone => Ok(()),
            MzMLParserState::ParserError => Err(self
                .error
                .take()
                .map(|e| *e)
                .unwrap_or(MzMLParserError::UnknownError(MzMLParserState::ParserError))),
            _ => Err(MzMLParserError::IncompleteSpectrum),
        }
    }

    async fn _parse_into(
        &'a mut self,
        mut accumulator: MzMLSpectrumBuilder<'a, C, D>,
    ) -> Result<(usize, MzMLSpectrumBuilder<'a, C, D>), MzMLParserError> {
        let mut reader = Reader::from_reader(&mut self.handle);
        reader.config_mut().trim_text(true);
        accumulator.instrument_id_map = Some(&mut self.instrument_id_map);
        accumulator.reference_param_groups = Some(&self.reference_param_groups);
        if let Some(val) = self.run.default_data_processing_id.as_ref() {
            accumulator.set_run_data_processing(Some(val.clone().into()));
        }
        let mut offset: usize = 0;
        loop {
            let event = reader.read_event_into_async(&mut self.buffer).await;
            match event {
                Ok(Event::Start(ref e)) if !is_empty_element(e) => {
                    match accumulator.start_element(e, self.state) {
                        Ok(state) => {
                            if state == MzMLParserState::ParserError {
                                warn!(
                                    "Encountered an error while starting {:?}",
                                    String::from_utf8_lossy(&self.buffer)
                                );
                            }
                            self.state = state;
                        }
                        Err(message) => {
                            self.state = MzMLParserState::ParserError;
                            self.error = Some(message.into());
                        }
                    };
                }
                Ok(Event::End(ref e)) => {
                    match accumulator.end_element(e, self.state) {
                        Ok(state) => {
                            if log::log_enabled!(log::Level::Trace) {
                                log::trace!(
                                    "Ending mzML element: {}",
                                    String::from_utf8_lossy(e.name().as_ref())
                                );
                            }
                            self.state = state;
                        }
                        Err(message) => {
                            self.state = MzMLParserState::ParserError;
                            self.error = Some(message.into());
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
                            self.error = Some(message.into());
                        }
                    };
                }
                Ok(Event::Empty(ref e) | Event::Start(ref e)) => {
                    match accumulator.empty_element(e, self.state, reader.buffer_position() as usize) {
                        Ok(state) => {
                            self.state = state;
                        }
                        Err(message) => {
                            self.state = MzMLParserState::ParserError;
                            self.error = Some(message.into());
                        }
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
                            self.error = Some(
                                MzMLParserError::IncompleteElementError(
                                    String::from_utf8_lossy(&self.buffer)
                                        .into_owned()
                                        .to_string(),
                                    self.state,
                                )
                                .into(),
                            );
                            self.state = MzMLParserState::ParserError;
                            log::trace!("Expected element {expected}, found {_found}");
                        }
                    }
                    XMLError::IllFormed(quick_xml::errors::IllFormedError::UnmatchedEndTag(tag))
                        if tag == "spectrumList" || tag == "chromatogramList" =>
                    {
                        self.state = MzMLParserState::ParserError;
                        let section = if tag == "spectrumList" {
                            "spectrum"
                        } else {
                            "chromatogram"
                        };
                        self.error = Some(MzMLParserError::SectionOver(section).into());
                    }
                    _ => {
                        self.error = Some(
                            MzMLParserError::IncompleteElementError(
                                String::from_utf8_lossy(&self.buffer)
                                    .into_owned()
                                    .to_string(),
                                self.state,
                            )
                            .into(),
                        );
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
                Ok((offset, accumulator))
            }
            MzMLParserState::ParserError if self.error.is_some() => {
                Err(self.error.take().map(|e| *e).unwrap())
            }
            MzMLParserState::ParserError if self.error.is_none() => {
                warn!(
                    "Terminated with ParserError but no error set: {:?}",
                    self.error
                );
                Ok((offset, accumulator))
            }
            _ => Err(MzMLParserError::IncompleteSpectrum),
        }
    }

    /// Read the next spectrum into `spectrum`, replacing its previous contents.
    /// This allocates memory to build the spectrum's attributes but then moves it
    /// into `spectrum` rather than copying it.
    pub async fn read_into(
        &mut self,
        spectrum: &mut MultiLayerSpectrum<C, D>,
    ) -> Result<usize, MzMLParserError> {
        let accumulator = MzMLSpectrumBuilder::<C, D>::with_detail_level(self.detail_level);
        match self.state {
            MzMLParserState::SpectrumDone => {
                self.state = MzMLParserState::Resume;
            }
            MzMLParserState::ParserError => {
                warn!("Starting parsing from error: {:?}", self.error);
            }
            state if state > MzMLParserState::SpectrumDone => {
                warn!(
                    "Attempting to start parsing a spectrum in state {}",
                    self.state
                );
            }
            _ => {}
        }
        match self._parse_into(accumulator).await {
            // The spectra are over, and the next entry was a chromatogram
            Ok((_sz, accumulator)) if accumulator.is_chromatogram_entry() => {
                Err(MzMLParserError::SectionOver("spectrum"))
            }
            Ok((sz, accumulator)) => {
                accumulator.into_spectrum(spectrum);
                if self.detail_level == DetailLevel::Full {
                    if let Err(e) = spectrum.try_build_peaks() {
                        log::debug!("Failed to eagerly load peaks from centroid spectrum: {e}");
                    }
                }
                Ok(sz)
            }
            Err(err) => Err(err),
        }
    }

    /// Read the next spectrum directly. Used to implement iteration.
    pub async fn read_next(&mut self) -> Option<MultiLayerSpectrum<C, D>> {
        let mut spectrum = MultiLayerSpectrum::<C, D>::default();
        match self.read_into(&mut spectrum).await {
            Ok(_sz) => matches!(self.state, MzMLParserState::SpectrumDone).then_some(spectrum),
            Err(err) => {
                debug!("Failed to read next spectrum: {err}");
                None
            }
        }
    }

    async fn _read_next_chromatogram(&mut self) -> Result<Chromatogram, MzMLParserError> {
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
        match self._parse_into(accumulator).await {
            Ok((_sz, accumulator)) => {
                if accumulator.is_chromatogram_entry() {
                    let mut chrom = Chromatogram::default();
                    accumulator.into_chromatogram(&mut chrom);
                    Ok(chrom)
                } else {
                    Err(MzMLParserError::UnknownError(self.state))
                }
            }
            Err(err) => Err(err),
        }
    }
}

impl<
        R: AsyncReadType + Unpin,
        C: CentroidLike + Send + Sync,
        D: DeconvolutedCentroidLike + Send + Sync,
    > MSDataFileMetadata for MzMLReaderType<R, C, D>
{
    crate::impl_metadata_trait!();

    fn spectrum_count_hint(&self) -> Option<u64> {
        self.num_spectra
    }

    fn set_spectrum_count_hint(&mut self, _value: Option<u64>) {
        self.num_spectra = _value;
    }
}

/// A specialization of [`AsyncMzMLReaderType`](crate::io::mzml::AsyncMzMLReaderType) for the default peak types, for common use.
pub type MzMLReader<R> = MzMLReaderType<R, CentroidPeak, DeconvolutedPeak>;

#[derive(Debug, Default, Clone)]
struct IndexedMzMLIndexExtractor {
    spectrum_index: OffsetIndex,
    chromatogram_index: OffsetIndex,
    last_id: String,
}

impl XMLParseBase for IndexedMzMLIndexExtractor {}

impl IndexedMzMLIndexExtractor {
    pub fn new() -> IndexedMzMLIndexExtractor {
        IndexedMzMLIndexExtractor {
            spectrum_index: OffsetIndex::new("spectrum".into()),
            chromatogram_index: OffsetIndex::new("chromatogram".into()),
            last_id: String::new(),
        }
    }

    pub async fn find_offset_from_reader<R: AsyncReadType + AsyncSeek + AsyncSeekExt + Unpin>(
        &self,
        reader: &mut Pin<&mut R>,
    ) -> io::Result<Option<u64>> {
        reader.seek(SeekFrom::End(-200)).await?;
        let mut buf = Bytes::new();
        reader.read_to_end(&mut buf).await?;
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
    ) -> Result<IndexParserState, XMLError> {
        let elt_name = event.name();
        match elt_name.as_ref() {
            b"offset" => {
                for attr_parsed in event.attributes() {
                    match attr_parsed {
                        Ok(attr) => {
                            if attr.key.as_ref() == b"idRef" {
                                self.last_id = attr
                                    .normalized_value(quick_xml::XmlVersion::Implicit1_0)
                                    .expect("Error decoding idRef")
                                    .to_string();
                            }
                        }
                        Err(err) => {
                            return Err(err.into());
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
                                    .normalized_value(quick_xml::XmlVersion::Implicit1_0)
                                    .expect("Error decoding idRef")
                                    .to_string();
                                match index_name.as_ref() {
                                    "spectrum" => return Ok(IndexParserState::SpectrumIndexList),
                                    "chromatogram" => {
                                        return Ok(IndexParserState::ChromatogramIndexList)
                                    }
                                    _ => {}
                                }
                            }
                        }
                        Err(err) => {
                            return Err(err.into());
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
    ) -> Result<IndexParserState, XMLError> {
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
                let decoded = event
                    .decode()
                    .expect("Failed to decode spectrum offset");
                let bin = quick_xml::escape::unescape(&decoded)
                    .expect("Failed to unescape spectrum offset");
                if let Ok(offset) = bin.parse::<u64>() {
                    if !self.last_id.is_empty() {
                        let key = mem::take(&mut self.last_id);
                        self.spectrum_index.insert(key, offset);
                    } else {
                        warn!("Out of order text in index")
                    }
                }
            }
            IndexParserState::ChromatogramIndexList => {
                let decoded = event
                    .decode()
                    .expect("Failed to decode chromatogram offset");
                let bin = quick_xml::escape::unescape(&decoded)
                    .expect("Failed to unescape chromatogram offset");
                if let Ok(offset) = bin.parse::<u64>() {
                    if !self.last_id.is_empty() {
                        let key = mem::take(&mut self.last_id);
                        self.chromatogram_index.insert(key, offset);
                    } else {
                        warn!("Out of order text in index")
                    }
                }
            }
            _ => {}
        }
        Ok(state)
    }
}

/// When the underlying stream supports random access, this type can read the index at the end of
/// an `indexedmzML` document and use the offset map to jump to immediately jump to a specific spectrum.
///
/// **Note**: Because async traits are not yet stable, and this is currently the only asynchronous reader
/// in the library, this also re-creates the [`SpectrumSource`](crate::io::traits::SpectrumSource) API with
/// asynchronous execution.
impl<
        R: AsyncReadType + AsyncSeek + AsyncSeekExt + Unpin,
        C: CentroidLike + Send + Sync + BuildFromArrayMap,
        D: DeconvolutedCentroidLike + Send + Sync + BuildFromArrayMap,
    > MzMLReaderType<R, C, D>
{
    pub async fn new_indexed(file: R) -> MzMLReaderType<R, C, D> {
        let mut this = Self::new(file).await;
        this.read_index_from_end()
            .await
            .expect("Failed to read mzML index");
        this
    }

    pub fn as_stream(&mut self) -> impl SpectrumStream<C, D, MultiLayerSpectrum<C, D>> + '_ {
        Box::pin(stream::unfold(self, |reader| async {
            let spec = reader.read_next();
            spec.await.map(|val| (val, reader))
        }))
    }

    /// Jump to the end of the document and read the offset indices, if they are available
    pub async fn read_index_from_end(&mut self) -> Result<u64, MzMLIndexingError> {
        let mut indexer = IndexedMzMLIndexExtractor::new();
        let current_position = match self.handle.stream_position().await {
            Ok(position) => position,
            Err(err) => return Err(MzMLIndexingError::IOError(err)),
        };
        let mut handle = Pin::new(&mut self.handle);
        let offset = match indexer.find_offset_from_reader(&mut handle).await {
            Ok(offset) => {
                if let Some(offset) = offset {
                    offset
                } else {
                    return Err(MzMLIndexingError::OffsetNotFound);
                }
            }
            Err(err) => return Err(MzMLIndexingError::IOError(err)),
        };
        let mut indexer_state = IndexParserState::Start;
        self.handle
            .seek(SeekFrom::Start(offset))
            .await
            .expect("Failed to seek to the index offset");

        let mut reader = Reader::from_reader(&mut self.handle);
        reader.config_mut().trim_text(true);

        loop {
            match reader.read_event_into_async(&mut self.buffer).await {
                Ok(Event::Start(ref e)) => {
                    match indexer.start_element(e, indexer_state) {
                        Ok(state) => {
                            indexer_state = state;
                            if let IndexParserState::Done = &indexer_state {
                                break;
                            }
                        }
                        Err(message) => return Err(MzMLIndexingError::XMLError(message)),
                    };
                }
                Ok(Event::End(ref e)) => {
                    match indexer.end_element(e, indexer_state) {
                        Ok(state) => {
                            indexer_state = state;
                        }
                        Err(message) => return Err(MzMLIndexingError::XMLError(message)),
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
        self.spectrum_index = indexer.spectrum_index;
        self.spectrum_index.init = true;
        self.chromatogram_index = indexer.chromatogram_index;
        self.chromatogram_index.init = true;
        self.handle
            .seek(SeekFrom::Start(current_position))
            .await
            .unwrap();
        Ok(self.spectrum_index.len() as u64)
    }

    /// Helper method to support seeking to an ID
    fn _offset_of_id(&self, id: &str) -> Option<u64> {
        self.get_index().get(id)
    }

    /// Helper method to support seeking to an index
    fn _offset_of_index(&self, index: usize) -> Option<u64> {
        self.get_index()
            .get_index(index)
            .map(|(_id, offset)| offset)
    }

    /// Helper method to support seeking to a specific time.
    /// Considerably more complex than seeking by ID or index.
    async fn _offset_of_time(&mut self, time: f64) -> Option<u64> {
        let saved = self.detail_level;
        let reader = crate::io::traits::DetailLevelGuard::new(self, saved, |r, level| {
            r.detail_level = level
        });
        reader.source.detail_level = DetailLevel::MetadataOnly;
        match reader.source.get_spectrum_by_time(time).await {
            Some(scan) => reader.source._offset_of_index(scan.index()),
            None => None,
        }
    }

    /// Read the length of the spectrum offset index
    pub fn len(&self) -> usize {
        self.spectrum_index.len()
    }

    pub fn is_empty(&self) -> bool {
        self.spectrum_index.is_empty()
    }

    /// Retrieve a spectrum by its scan start time
    /// Considerably more complex than seeking by ID or index, this involves
    /// a binary search over the spectrum index and assumes that spectra are stored
    /// in chronological order.
    pub async fn get_spectrum_by_time(&mut self, time: f64) -> Option<MultiLayerSpectrum<C, D>> {
        let n = self.len();
        let mut lo: usize = 0;
        let mut hi: usize = n;

        let mut best_error: f64 = f64::INFINITY;
        let mut best_match: Option<MultiLayerSpectrum<_, _>> = None;

        if lo == hi {
            return None;
        }
        while hi != lo {
            let mid = (hi + lo) / 2;
            let scan = self.get_spectrum_by_index(mid).await?;
            let scan_time = scan.start_time();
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

    /// Retrieve a spectrum by it's native ID
    pub async fn get_spectrum_by_id(&mut self, id: &str) -> Option<MultiLayerSpectrum<C, D>> {
        let offset = self.spectrum_index.get(id)?;
        let state = self.state;
        let start = self
            .handle
            .stream_position()
            .await
            .expect("Failed to save checkpoint");
        self.handle
            .seek(SeekFrom::Start(offset))
            .await
            .expect("Failed to move seek to offset");
        self.state = MzMLParserState::Resume;
        let result = self.read_next().await;
        self.handle
            .seek(SeekFrom::Start(start))
            .await
            .expect("Failed to restore offset");
        self.state = state;
        result
    }

    /// Retrieve a spectrum by it's integer index
    pub async fn get_spectrum_by_index(
        &mut self,
        index: usize,
    ) -> Option<MultiLayerSpectrum<C, D>> {
        let (_id, offset) = self.spectrum_index.get_index(index)?;
        let byte_offset = offset;
        let state = self.state;
        let start = self
            .handle
            .stream_position()
            .await
            .expect("Failed to save checkpoint");
        self.handle.seek(SeekFrom::Start(byte_offset)).await.ok()?;
        self.state = MzMLParserState::Resume;
        let result = self.read_next().await;
        self.handle
            .seek(SeekFrom::Start(start))
            .await
            .expect("Failed to restore offset");
        self.state = state;
        result
    }

    /// Return the data stream to the beginning
    pub async fn reset(&mut self) {
        self.state = MzMLParserState::Resume;
        self.handle
            .seek(SeekFrom::Start(0))
            .await
            .expect("Failed to reset file stream");
    }

    pub async fn get_chromatogram_by_id(&mut self, id: &str) -> Option<Chromatogram> {
        let offset = self.chromatogram_index.get(id)?;
        let state = self.state;
        let start = self
            .handle
            .stream_position()
            .await
            .expect("Failed to save checkpoint");
        self.handle
            .seek(SeekFrom::Start(offset))
            .await
            .expect("Failed to move seek to offset");
        // debug_assert!(
        //     self.check_stream("chromatogram").unwrap(),
        //     "The next XML tag was not `chromatogram`"
        // );
        self.state = MzMLParserState::Resume;
        let result = self._read_next_chromatogram().await;
        self.handle
            .seek(SeekFrom::Start(start))
            .await
            .expect("Failed to restore offset");
        self.state = state;
        if let Ok(chrom) = result {
            Some(chrom)
        } else {
            None
        }
    }

    pub async fn get_chromatogram_by_index(&mut self, index: usize) -> Option<Chromatogram> {
        let (_key, offset) = self.chromatogram_index.get_index(index)?;
        let start = self
            .handle
            .stream_position()
            .await
            .expect("Failed to save checkpoint");
        let state = self.state;
        self.handle
            .seek(SeekFrom::Start(offset))
            .await
            .expect("Failed to move seek to offset");
        // debug_assert!(
        //     self.check_stream("chromatogram").unwrap(),
        //     "The next XML tag was not `chromatogram`"
        // );
        self.state = MzMLParserState::Resume;
        let result = self._read_next_chromatogram().await;
        self.handle
            .seek(SeekFrom::Start(start))
            .await
            .expect("Failed to restore offset");
        self.state = state;
        if let Ok(chrom) = result {
            Some(chrom)
        } else {
            None
        }
    }

    pub fn get_index(&self) -> &OffsetIndex {
        if !self.spectrum_index.init {
            warn!("Attempting to use an uninitialized offset index on MzMLReaderType")
        }
        &self.spectrum_index
    }

    pub fn set_index(&mut self, index: OffsetIndex) {
        self.spectrum_index = index
    }
}

impl<
        R: AsyncReadType + AsyncSeek + AsyncSeekExt + Unpin + Send,
        C: CentroidLike + Send + Sync + BuildFromArrayMap,
        D: DeconvolutedCentroidLike + Send + Sync + BuildFromArrayMap,
    > AsyncSpectrumSource<C, D, MultiLayerSpectrum<C, D>> for MzMLReaderType<R, C, D>
{
    async fn reset(&mut self) {
        self.reset().await;
    }

    async fn get_spectrum_by_id(&mut self, id: &str) -> Option<MultiLayerSpectrum<C, D>> {
        self.get_spectrum_by_id(id).await
    }

    async fn get_spectrum_by_index(&mut self, index: usize) -> Option<MultiLayerSpectrum<C, D>> {
        self.get_spectrum_by_index(index).await
    }

    fn detail_level(&self) -> &DetailLevel {
        &self.detail_level
    }

    fn set_detail_level(&mut self, detail_level: DetailLevel) {
        self.detail_level = detail_level;
    }

    fn get_index(&self) -> &OffsetIndex {
        &self.spectrum_index
    }

    fn set_index(&mut self, index: OffsetIndex) {
        self.spectrum_index = index;
    }

    async fn read_next(&mut self) -> Option<MultiLayerSpectrum<C, D>> {
        self.read_next().await
    }
}

impl<
        R: AsyncReadType + AsyncSeek + AsyncSeekExt + Unpin + Send,
        C: CentroidLike + Send + Sync + BuildFromArrayMap,
        D: DeconvolutedCentroidLike + Send + Sync + BuildFromArrayMap,
    > AsyncChromatogramSource for MzMLReaderType<R, C, D>
{
    fn get_chromatogram_by_id(&mut self, id: &str) -> impl std::future::Future<Output = Option<Chromatogram>> {
        self.get_chromatogram_by_id(id)
    }

    fn get_chromatogram_by_index(&mut self, index: usize) -> impl std::future::Future<Output = Option<Chromatogram>> {
        self.get_chromatogram_by_index(index)
    }

    fn count_chromatograms(&self) -> usize {
        self.chromatogram_index.len()
    }
}


#[cfg(feature = "async")]
impl<
        C: CentroidLike + Send + Sync + BuildFromArrayMap,
        D: DeconvolutedCentroidLike + Send + Sync + BuildFromArrayMap,
    > AsyncMZFileReader<C, D, MultiLayerSpectrum<C, D>> for MzMLReaderType<tokio::fs::File, C, D>
{
    async fn construct_index_from_stream(&mut self) -> u64 {
        match self.read_index_from_end().await {
            Ok(val) => val,
            Err(e) => {
                panic!("Building an index from byte stream not yet implemented. Failed to parse index: {}", e)
            }
        }
    }

    async fn open_file(source: tokio::fs::File) -> std::io::Result<Self> {
        Ok(Self::new(source).await)
    }
}

impl<
        R: AsyncReadType + AsyncSeek + AsyncSeekExt + Unpin + Send,
        C: CentroidLike + Send + Sync + BuildFromArrayMap,
        D: DeconvolutedCentroidLike + Send + Sync + BuildFromArrayMap,
    > AsyncRandomAccessSpectrumIterator<C, D, MultiLayerSpectrum<C, D>>
    for MzMLReaderType<R, C, D>
{
    async fn start_from_id(&mut self, id: &str) -> Result<&mut Self, SpectrumAccessError> {
        let idx = match self._offset_of_id(id) {
            Some(i) => i,
            None => {
                return Err(crate::io::SpectrumAccessError::SpectrumIdNotFound(
                    id.to_string(),
                ))
            }
        };

        self.handle
            .seek(SeekFrom::Start(idx))
            .await
            .map_err(|e| SpectrumAccessError::IOError(Some(e)))?;
        self.state = MzMLParserState::Resume;
        Ok(self)
    }

    async fn start_from_index(&mut self, index: usize) -> Result<&mut Self, SpectrumAccessError> {
        let idx = match self._offset_of_index(index) {
            Some(i) => i,
            None => return Err(crate::io::SpectrumAccessError::SpectrumIndexNotFound(index)),
        };

        self.handle
            .seek(SeekFrom::Start(idx))
            .await
            .map_err(|e| SpectrumAccessError::IOError(Some(e)))?;
        self.state = MzMLParserState::Resume;
        Ok(self)
    }

    async fn start_from_time(&mut self, time: f64) -> Result<&mut Self, SpectrumAccessError> {
        let idx = match self._offset_of_time(time).await {
            Some(i) => i,
            None => return Err(crate::io::SpectrumAccessError::SpectrumNotFound),
        };

        self.handle
            .seek(SeekFrom::Start(idx))
            .await
            .map_err(|e| SpectrumAccessError::IOError(Some(e)))?;
        self.state = MzMLParserState::Resume;
        Ok(self)
    }
}

impl<
        R: AsyncReadType + AsyncSeek + AsyncSeekExt + Unpin + Send,
        C: CentroidLike + Send + Sync + BuildFromArrayMap,
        D: DeconvolutedCentroidLike + Send + Sync + BuildFromArrayMap,
    > AsyncIntoIonMobilityFrameSource<C, D>
    for MzMLReaderType<R, C, D> {

    type IonMobilityFrameSource<
        CF: FeatureLike<mzpeaks::MZ, mzpeaks::IonMobility> + Send + Sync,
        DF: FeatureLike<mzpeaks::Mass, mzpeaks::IonMobility> + KnownCharge + Send + Sync,
    > = AsyncGeneric3DIonMobilityFrameSource<C, D, Self, CF, DF>;

    async fn try_into_frame_source<
        CF: FeatureLike<mzpeaks::MZ, mzpeaks::IonMobility> + Send + Sync,
        DF: FeatureLike<mzpeaks::Mass, mzpeaks::IonMobility> + KnownCharge + Send + Sync,
    >(
        mut self,
    ) -> Result<Self::IonMobilityFrameSource<CF, DF>, crate::io::IntoIonMobilityFrameSourceError>
    {
        match self.has_ion_mobility().await {
            Some(dim) => {
                if matches!(dim, HasIonMobility::Dimension) {
                    Ok(AsyncGeneric3DIonMobilityFrameSource::new(self))
                } else {
                    Err(crate::io::IntoIonMobilityFrameSourceError::ConversionNotPossible)
                }
            },
            None => Err(crate::io::IntoIonMobilityFrameSourceError::NoIonMobilityFramesFound),
        }
    }
}


#[cfg(test)]
mod test {
    use std::path;

    use super::super::reading_shared::with_end_tags;
    use super::*;
    use tokio::{fs, io};

    #[tokio::test]
    async fn test_read_into_replaces_spectrum() {
        for level in [
            DetailLevel::Full,
            DetailLevel::MetadataOnly,
        ] {
            let mut reader =
                MzMLReader::new(fs::File::open("test/data/small.mzML").await.unwrap()).await;
            let mut reference =
                MzMLReader::new(fs::File::open("test/data/small.mzML").await.unwrap()).await;
            reader.detail_level = level;
            reference.detail_level = level;
            let mut spectrum = MultiLayerSpectrum::default();
            for _ in 0..48 {
                let expected = reference.read_next().await.unwrap();
                reader.read_into(&mut spectrum).await.unwrap();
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

    #[cfg(feature = "async")]
    #[tokio::test]
    async fn test_empty_elements_with_end_tags() -> io::Result<()> {
        let text = with_end_tags(&fs::read_to_string("test/data/small.mzML").await?);
        let mut expected = MzMLReader::open_path("test/data/small.mzML").await?;
        let mut reader = MzMLReader::new(std::io::Cursor::new(&text)).await;
        assert_eq!(reader.softwares(), expected.softwares());
        assert_eq!(
            reader.instrument_configurations(),
            expected.instrument_configurations()
        );
        for _ in 0..48 {
            let a = reader.read_next().await.unwrap();
            let b = expected.read_next().await.unwrap();
            assert_eq!(a.description(), b.description());
            let (a, b) = (a.arrays.unwrap(), b.arrays.unwrap());
            assert_eq!(a.mzs()?, b.mzs()?);
            assert_eq!(a.intensities()?, b.intensities()?);
        }
        Ok(())
    }

    #[tokio::test]
    async fn test_empty_param_group() -> io::Result<()> {
        let text = std::fs::read_to_string("test/data/small.mzML")?;
        let end_tag = "</referenceableParamGroup>";
        let start = text.find("<referenceableParamGroup ").unwrap();
        let end = text.find(end_tag).unwrap() + end_tag.len();
        let group = r#"<referenceableParamGroup id="CommonInstrumentParams"/>"#;
        let input = format!("{}{group}{}", &text[..start], &text[end..]);

        let mut reader = MzMLReader::new(std::io::Cursor::new(&input)).await;
        let mut reference = MzMLReader::new(std::io::Cursor::new(&text)).await;
        assert_eq!(reader.run.id, reference.run.id);
        for _ in 0..48 {
            let expected = reference.read_next().await.unwrap();
            let actual = reader.read_next().await.unwrap();
            assert_eq!(actual.description, expected.description);
        }
        Ok(())
    }

    #[cfg(feature = "async")]
    #[tokio::test]
    async fn test_get_chromatogram() -> io::Result<()> {
        let mut reference = crate::MzMLReader::open_path("test/data/small.mzML")?;
        let expected = reference.get_chromatogram_by_index(0).unwrap();

        let mut reader = MzMLReader::open_path("test/data/small.mzML").await?;
        let actual = reader.get_chromatogram_by_index(0).await.unwrap();
        assert_eq!(actual.id(), expected.id());
        assert_eq!(actual.time()?, expected.time()?);
        assert_eq!(actual.intensity()?, expected.intensity()?);
        assert_eq!(reader.read_next().await.unwrap().index(), 0);
        assert!(reader.get_chromatogram_by_id("TIC").await.is_some());

        let mut n = 1;
        while let Some(spectrum) = reader.read_next().await {
            assert_eq!(spectrum.index(), n);
            n += 1;
        }
        assert_eq!(n, 48);
        Ok(())
    }

    #[cfg(feature = "async")]
    #[tokio::test]
    async fn test_param_group_in_spectra() {
        let polarity = r#"<cvParam cvRef="MS" accession="MS:1000130" name="positive scan" value=""/>"#;
        let text = std::fs::read_to_string("test/data/small.mzML").unwrap();
        let (header, spectra) = text.split_once("<spectrumList ").unwrap();
        let header = header.replacen(
            "</referenceableParamGroup>",
            &format!(
                r#"</referenceableParamGroup><referenceableParamGroup id="polarity">{polarity}</referenceableParamGroup>"#
            ),
            1,
        );
        assert!(spectra.contains(polarity));
        let spectra = spectra.replace(polarity, r#"<referenceableParamGroupRef ref="polarity"/>"#);
        let text = format!("{header}<spectrumList {spectra}");

        let mut expected = MzMLReader::open_path("test/data/small.mzML").await.unwrap();
        let mut reader = MzMLReader::new(std::io::Cursor::new(&text)).await;
        for _ in 0..48 {
            let a = reader.read_next().await.unwrap();
            let b = expected.read_next().await.unwrap();
            assert_eq!(a.description(), b.description());
        }
    }

    #[cfg(feature = "async")]
    #[tokio::test]
    async fn test_end_of_spectra() -> io::Result<()> {
        let mut reader = MzMLReader::open_path("test/data/small.mzML").await?;
        let mut spectrum = MultiLayerSpectrum::default();
        for _ in 0..48 {
            reader.read_into(&mut spectrum).await.unwrap();
        }
        // First the end of the list, then the chromatogram after it
        for _ in 0..2 {
            let end = reader.read_into(&mut spectrum).await;
            assert!(matches!(end, Err(MzMLParserError::SectionOver("spectrum"))), "{end:?}");
        }
        Ok(())
    }

    #[tokio::test]
    async fn test_only_chromatograms() -> io::Result<()> {
        let text = std::fs::read_to_string("test/data/small.mzML")?;
        let end_tag = "</spectrumList>";
        let start = text.find("<spectrumList ").unwrap();
        let end = text.find(end_tag).unwrap() + end_tag.len();
        let input = format!("{}{}", &text[..start], &text[end..]);
        let mut reader = MzMLReader::new(std::io::Cursor::new(&input)).await;
        for _ in 0..5 {
            assert!(reader.read_next().await.is_none());
        }
        Ok(())
    }

    #[tokio::test]
    async fn test_spectrum_detail_level() -> io::Result<()> {
        use std::io::Cursor;
        let input = std::fs::read("test/data/small.mzML")?;
        let mut reference = crate::MzMLReader::open_path("test/data/small.mzML")?;
        for level in [
            DetailLevel::Full,
            DetailLevel::MetadataOnly,
        ] {
            reference.set_detail_level(level);
            let expected =
                crate::io::SpectrumSource::get_spectrum_by_index(&mut reference, 0).unwrap();
            for route in ["next", "read_into", "index", "id", "time", "trait_time"] {
                let mut reader = MzMLReader::new_indexed(Cursor::new(&input)).await;
                reader.detail_level = level;
                let actual = match route {
                    "next" => reader.read_next().await.unwrap(),
                    "read_into" => {
                        let mut spectrum = MultiLayerSpectrum::default();
                        reader.read_into(&mut spectrum).await.unwrap();
                        spectrum
                    }
                    "index" => reader.get_spectrum_by_index(0).await.unwrap(),
                    "id" => reader.get_spectrum_by_id(expected.id()).await.unwrap(),
                    "time" => reader
                        .get_spectrum_by_time(expected.start_time())
                        .await
                        .unwrap(),
                    _ => AsyncSpectrumSource::get_spectrum_by_time(
                        &mut reader,
                        expected.start_time(),
                    )
                    .await
                    .unwrap(),
                };
                assert_eq!(actual.description, expected.description);
                assert_eq!(reader.detail_level, level);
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
        }
        Ok(())
    }

    #[tokio::test]
    async fn test_failed_detail_checks() -> io::Result<()> {
        use crate::io::AsyncIntoIonMobilityFrameSource;
        let input = std::fs::read("test/data/small.mzML")?;
        for level in [
            DetailLevel::Full,
            DetailLevel::MetadataOnly,
        ] {
            let mut reader = MzMLReader::new_indexed(std::io::Cursor::new(&input)).await;
            reader.detail_level = level;
            let mut index = OffsetIndex::new("spectrum".into());
            index.insert("invalid offset", u64::MAX);
            index.init = true;
            reader.set_index(index);
            assert!(AsyncSpectrumSource::get_spectrum_by_time(&mut reader, 1.0)
                .await
                .is_none());
            assert_eq!(reader.detail_level, level);
            assert!(
                AsyncIntoIonMobilityFrameSource::has_ion_mobility(&mut reader)
                    .await
                    .is_none()
            );
            assert_eq!(reader.detail_level, level);
        }
        Ok(())
    }

    #[tokio::test(flavor = "multi_thread", worker_threads = 4)]
    async fn test_trait() -> io::Result<()> {
        let path = path::Path::new("./test/data/read_index_of.mzML");
        let file = fs::File::open(path).await?;
        let mut reader = MzMLReader::new_indexed(file).await;

        let mut ms1_counter = 0;
        let mut msn_counter = 0;
        while let Some(spec) = AsyncSpectrumSource::read_next(&mut reader).await {
            if spec.ms_level() > 1 {
                msn_counter += 1;
            } else {
                ms1_counter += 1;
            }
        }

        assert_eq!(ms1_counter, 14);
        assert_eq!(msn_counter, 34);

        ms1_counter = 0;
        msn_counter = 0;
        for i in 0..reader.len() {
            let spec = AsyncSpectrumSource::get_spectrum_by_index(&mut reader, i)
                .await
                .unwrap();
            if spec.ms_level() > 1 {
                msn_counter += 1;
            } else {
                ms1_counter += 1;
            }
        }

        assert_eq!(ms1_counter, 14);
        assert_eq!(msn_counter, 34);
        Ok(())
    }

    #[tokio::test]
    async fn test_open() -> io::Result<()> {
        let path = path::Path::new("./test/data/read_index_of.mzML");
        let file = fs::File::open(path).await?;
        let mut reader = MzMLReader::new(file).await;

        let mut ms1_counter = 0;
        let mut msn_counter = 0;
        while let Some(spec) = reader.read_next().await {
            let filter_string = spec
                .acquisition()
                .first_scan()
                .unwrap()
                .get_param_by_accession("MS:1000512")
                .unwrap();
            let configs = spec.acquisition().instrument_configuration_ids();
            let conf = configs[0];
            if filter_string.value.to_str().contains("ITMS") {
                assert_eq!(conf, 1);
            } else {
                assert_eq!(conf, 0);
            }
            if spec.ms_level() > 1 {
                msn_counter += 1;
            } else {
                ms1_counter += 1;
            }
        }

        assert_eq!(ms1_counter, 14);
        assert_eq!(msn_counter, 34);

        Ok(())
    }
}
