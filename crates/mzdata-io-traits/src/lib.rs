//! The traits that `mzdata` uses to read and write mass spectrometry data files, without
//! any of the file formats themselves.
//!
//! This is a component of [`mzdata`](https://crates.io/crates/mzdata), which re-exports
//! most of it. Depend on this crate directly to implement a reader or writer for a new format
//! without depending on all of `mzdata`.
//!
//! - [`traits`] has the spectrum, chromatogram and ion mobility frame reading and writing traits,
//!   starting from [`SpectrumSource`], along with format-independent sources like [`MemorySpectrumSource`].
//! - [`group`] has the iterators that group precursors with their products, starting from
//!   [`SpectrumGroupingIterator`](group::SpectrumGroupingIterator).
//! - [`utils`] and [`compression`] have helpers for working with byte streams.

pub mod compression;
pub mod group;
mod offset_index;
pub mod traits;
pub mod utils;

pub use offset_index::OffsetIndex;
pub use traits::*;
pub use utils::{DetailLevel, PreBufferedStream};

#[cfg(feature = "checksum")]
pub use utils::checksum_file;

#[cfg(feature = "parallelism")]
pub use utils::ConcurrentLoader;
