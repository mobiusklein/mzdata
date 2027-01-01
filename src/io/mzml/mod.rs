//! Implements a parser for the PSI-MS mzML and indexedmzML XML file formats
//! for representing raw and processed mass spectra, providing a
//! [`RandomAccessSpectrumIterator`](crate::io::traits::RandomAccessSpectrumIterator)
//! interface for reading, and [`SpectrumWriter`](crate::io::traits::SpectrumWriter)
//! interface for writing.
//!
//! **Requires the `mzml` feature, enabled by default**
//!
//! The mzML format is standardized by the Proteomics Standards Initiative (PSI), with
//! a formal schema defined at <https://www.psidev.info/mzML>.
//!
//! This crate supports both reading and writing (indexed) mzML documents with spectra
//! of varying degrees of complexity (raw profiles, centroids, processed centroids), though
//! extensive customization of the coercion process relies on the [`BuildFromArrayMap`](crate::spectrum::bindata::BuildFromArrayMap) and
//! [`BuildArrayMapFrom`](crate::spectrum::bindata::BuildArrayMapFrom) traits
//! for reading and writing conversion to [`BinaryArrayMap`](crate::spectrum::bindata::BinaryArrayMap).
#![cfg(feature = "mzml")]
mod reader;
mod reading_shared;
mod writer;

#[cfg(feature = "async_partial")]
mod async_reader;

pub use reading_shared::{
    build_spectrum_index, CVParamParse, EntryType, FileMetadataBuilder, MzMLIndexingError,
    MzMLParserError, MzMLParserState, MzMLSAX, XMLParseBase, ArrayTypesCollector,
};

/// Re-exporting [`quick_xml::errors::Error`] for [`MzMLParserError`]
pub use quick_xml::errors::Error as XMLError;

pub(crate) use reading_shared::build_record_index;
#[cfg(feature = "imzml")]
pub(crate) use reading_shared::{is_empty_element, try_build_spectrum_index};
#[cfg(all(test, feature = "imzml"))]
pub(crate) use reading_shared::with_end_tags;

#[allow(unused)]
pub(crate) use reading_shared::{IncrementingIdMap, ParserResult};

pub use crate::io::mzml::reader::{
    ChromatogramIter, MzMLReader, MzMLReaderType, MzMLSpectrumBuilder, SpectrumBuilding,
};

pub(crate) use crate::io::mzml::reader::is_mzml;

pub use crate::io::mzml::writer::{MzMLWriter, MzMLWriterError, MzMLWriterState, MzMLWriterType, CompressionRegistry, ChromatogramCollector};

#[cfg(feature = "async_partial")]
pub use crate::io::mzml::async_reader::{
    MzMLReader as AsyncMzMLReader, MzMLReaderType as AsyncMzMLReaderType,
};
