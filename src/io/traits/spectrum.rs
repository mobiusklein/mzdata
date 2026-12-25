use std::collections::{HashMap, VecDeque};
use std::marker::PhantomData;
use std::ops::Index;

use std::{fs, io, path};


use log::warn;
use mzdata_bindata::ArrayType;
use mzdata_param::Unit;
use mzpeaks::{CentroidLike, CentroidPeak, DeconvolutedCentroidLike, DeconvolutedPeak};
use thiserror::Error;

use crate::io::{DetailLevel, OffsetIndex};
use crate::meta::{
    DataProcessing, FileDescription, FileMetadataConfig, InstrumentConfiguration,
    MassSpectrometryRun, Sample, Software,
};
use crate::prelude::MSDataFileMetadata;
use crate::spectrum::group::{SpectrumGroup, SpectrumGroupingIterator};
use crate::spectrum::spectrum_types::{MultiLayerSpectrum, SpectrumLike};

use super::{util::DetailLevelGuard, SpectrumGrouping, ResetGuard};

/// A base trait defining the behaviors of a source of spectra.
///
/// A [`SpectrumSource`] is the basis for many data access methods
/// in [`mzdata`](crate).
pub trait SpectrumSource<
    C: CentroidLike = CentroidPeak,
    D: DeconvolutedCentroidLike = DeconvolutedPeak,
    S: SpectrumLike<C, D> = MultiLayerSpectrum<C, D>,
>: Iterator<Item = S>
{
    /// Rewind the current position of the source to the beginning
    fn reset(&mut self);

    /// Get the [`DetailLevel`] the reader currently uses
    fn detail_level(&self) -> &DetailLevel;

    /// Set the [`DetailLevel`] for the reader, changing
    /// the amount of work done immediately on loading a
    /// spectrum.
    ///
    /// # Note
    /// Not all readers support all detail levels, and the
    /// behavior when requesting one of those levels will
    /// depend upon the underlying reader.
    fn set_detail_level(&mut self, detail_level: DetailLevel);

    /// Create a [`DetailLevelGuard`] instance wrapping this instance that will restore the current
    /// [`DetailLevel`] when it drops, but will have use `detail_level` while the guard lives.
    ///
    /// ```no_compile
    /// // `self` is at detail level `DetailLevel::Full`
    /// let mut this = self.with_detail_level(DetailLevel::MetadataOnly);
    /// let s = this.get_spectrum_by_index(0);
    /// drop(this); // the guard drops, restoring the detail level
    /// // `self` is again at detail level `DetailLevel::Full` but `s` was read with `DetailLevel::MetadataOnly`
    /// ```
    /// # See also
    /// [`Self::set_detail_level`] and note about reader types and detail levels
    fn with_detail_level(&mut self, detail_level: DetailLevel) -> DetailLevelGuard<'_, Self> where Self: Sized {
        let level = *self.detail_level();
        let mut guard = DetailLevelGuard::new(self, level, Self::set_detail_level);
        guard.set_detail_level(detail_level);
        guard
    }

    /// Create a [`ResetGuard`] instance wrapping this instance that will call [`Self::reset`] after
    /// the guard is dropped.
    fn reset_after(&mut self) -> ResetGuard<'_, Self> where Self: Sized {
        ResetGuard::new(self, Self::reset)
    }

    /// Retrieve a spectrum by it's native ID
    fn get_spectrum_by_id(&mut self, id: &str) -> Option<S>;

    /// Retrieve a spectrum by it's integer index
    fn get_spectrum_by_index(&mut self, index: usize) -> Option<S>;

    /// Retrieve a spectrum by its scan start time
    /// Considerably more complex than seeking by ID or index, this involves
    /// a binary search over the spectrum index and assumes that spectra are stored
    /// in chronological order.
    fn get_spectrum_by_time(&mut self, time: f64) -> Option<S> {
        let n = self.len();
        if n == 0 && !self.get_index().init {
            warn!("Attempting to use `get_spectrum_by_time` when the spectrum index has not been initialized.");
            return None;
        }
        let mut lo: usize = 0;
        let mut hi: usize = n;

        let mut best_error: f64 = f64::INFINITY;
        let mut best_match: Option<(usize, S)> = None;

        if lo == hi {
            return None;
        }

        let original_detail_level = *self.detail_level();
        let mut reader = DetailLevelGuard::new(self, original_detail_level, Self::set_detail_level);
        reader.set_detail_level(DetailLevel::MetadataOnly);
        let search_detail_level = *reader.detail_level();
        while hi != lo {
            let mid = (hi + lo) / 2;
            let scan = reader.get_spectrum_by_index(mid)?;
            let scan_time = scan.start_time();
            let err = (scan_time - time).abs();

            if err < best_error {
                best_error = err;
                best_match = Some((mid, scan));
            }
            if hi.saturating_sub(1) == lo {
                break;
            } else if scan_time > time {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        drop(reader);
        let (index, scan) = best_match?;
        if original_detail_level == search_detail_level {
            Some(scan)
        } else {
            self.get_spectrum_by_index(index)
        }
    }

    /// Retrieve the number of spectra in source file, usually by getting
    /// the length of the index. If the index isn't initialized, this will
    /// be 0.
    fn len(&self) -> usize {
        self.get_index().len()
    }

    fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Access the spectrum offset index to enumerate all spectra by ID
    fn get_index(&self) -> &OffsetIndex;

    /// Set the spectrum offset index. This method shouldn't be needed if not writing
    /// a new adapter
    fn set_index(&mut self, index: OffsetIndex);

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
    fn _offset_of_time(&mut self, time: f64) -> Option<u64> {
        let saved = *self.detail_level();
        let reader = DetailLevelGuard::new(self, saved, Self::set_detail_level);
        reader.source.set_detail_level(DetailLevel::MetadataOnly);
        match reader.source.get_spectrum_by_time(time) {
            Some(scan) => reader.source._offset_of_index(scan.index()),
            None => None,
        }
    }

    /// Open a new iterator over this stream
    fn iter(&mut self) -> SpectrumIterator<'_, C, D, S, Self>
    where
        Self: Sized,
    {
        SpectrumIterator::new(self)
    }

    /// Get the nth [`SpectrumGroup`] from this source
    fn get_group_by_index(&mut self, index: usize) -> Option<SpectrumGroup<C, D, S>>
    where
        Self: Sized,
    {
        self.groups().nth(index)
    }

    /// Create a new [`SpectrumIterator`] over `self` and use that state to drive a [`SpectrumGroupingIterator`]
    fn groups(&mut self) -> SpectrumGroupingIterator<SpectrumIterator<'_, C, D, S, Self>, C, D, S>
    where
        Self: Sized,
    {
        SpectrumGroupingIterator::new(self.iter())
    }

    /// Consume `self` to create a [`SpectrumGroupingIterator`]. This is ideal for non-rewindable streams
    /// like [`io::stdin`] which don't implement [`io::Seek`]
    fn into_groups(self) -> SpectrumGroupingIterator<Self, C, D, S>
    where
        Self: Sized,
    {
        SpectrumGroupingIterator::new(self)
    }
}

/// A generic iterator over a [`SpectrumSource`] implementer that assumes the
/// source has already been indexed. Otherwise, the source's own iterator
/// behavior should be used.
pub struct SpectrumIterator<
    'lifespan,
    C: CentroidLike,
    D: DeconvolutedCentroidLike,
    S: SpectrumLike<C, D>,
    R: SpectrumSource<C, D, S>,
> {
    source: &'lifespan mut R,
    spectrum_type: PhantomData<S>,
    centroid_type: PhantomData<C>,
    deconvoluted_type: PhantomData<D>,
    index: usize,
    back_index: usize,
}

impl<
        C: CentroidLike,
        D: DeconvolutedCentroidLike,
        R: SpectrumSource<C, D, S>,
        S: SpectrumLike<C, D>,
    > SpectrumIterator<'_, C, D, S, R>
{
    pub fn new(source: &mut R) -> SpectrumIterator<'_, C, D, S, R> {
        SpectrumIterator::<C, D, S, R> {
            source,
            index: 0,
            back_index: 0,
            spectrum_type: PhantomData,
            centroid_type: PhantomData,
            deconvoluted_type: PhantomData,
        }
    }
}

impl<
        C: CentroidLike,
        D: DeconvolutedCentroidLike,
        R: SpectrumSource<C, D, S>,
        S: SpectrumLike<C, D>,
    > Iterator for SpectrumIterator<'_, C, D, S, R>
{
    type Item = S;

    fn next(&mut self) -> Option<Self::Item> {
        if ExactSizeIterator::len(self) == 0 {
            return None;
        }
        let result = self.source.get_spectrum_by_index(self.index);
        self.index += 1;
        result
    }

    fn nth(&mut self, n: usize) -> Option<Self::Item> {
        self.index += n.min(ExactSizeIterator::len(self));
        self.next()
    }
}

impl<
        C: CentroidLike,
        D: DeconvolutedCentroidLike,
        R: SpectrumSource<C, D, S>,
        S: SpectrumLike<C, D>,
    > ExactSizeIterator for SpectrumIterator<'_, C, D, S, R>
{
    fn len(&self) -> usize {
        self.source
            .len()
            .saturating_sub(self.index)
            .saturating_sub(self.back_index)
    }
}

impl<
        C: CentroidLike,
        D: DeconvolutedCentroidLike,
        R: SpectrumSource<C, D, S>,
        S: SpectrumLike<C, D>,
    > DoubleEndedIterator for SpectrumIterator<'_, C, D, S, R>
{
    fn next_back(&mut self) -> Option<Self::Item> {
        if ExactSizeIterator::len(self) == 0 {
            return None;
        };
        let i = self.source.len() - (self.back_index + 1);
        let result = self.source.get_spectrum_by_index(i);
        self.back_index += 1;
        result
    }
}

impl<
        C: CentroidLike,
        D: DeconvolutedCentroidLike,
        S: SpectrumLike<C, D>,
        R: SpectrumSource<C, D, S>,
    > SpectrumSource<C, D, S> for SpectrumIterator<'_, C, D, S, R>
{
    fn reset(&mut self) {
        self.index = 0;
        self.back_index = 0;
    }

    fn get_spectrum_by_id(&mut self, id: &str) -> Option<S> {
        self.source.get_spectrum_by_id(id)
    }

    fn get_spectrum_by_index(&mut self, index: usize) -> Option<S> {
        self.source.get_spectrum_by_index(index)
    }

    fn get_spectrum_by_time(&mut self, time: f64) -> Option<S> {
        self.source.get_spectrum_by_time(time)
    }

    fn get_index(&self) -> &OffsetIndex {
        self.source.get_index()
    }

    fn set_index(&mut self, index: OffsetIndex) {
        self.source.set_index(index);
    }

    fn detail_level(&self) -> &DetailLevel {
        self.source.detail_level()
    }

    fn set_detail_level(&mut self, detail_level: DetailLevel) {
        self.source.set_detail_level(detail_level);
    }
}

/// If the underlying iterator implements [`MSDataFileMetadata`] then [`SpectrumIterator`] will
/// forward that implementation, assuming it is available.
impl<
        C: CentroidLike,
        D: DeconvolutedCentroidLike,
        R: SpectrumSource<C, D, S>,
        S: SpectrumLike<C, D>,
    > MSDataFileMetadata for SpectrumIterator<'_, C, D, S, R>
where
    R: MSDataFileMetadata,
{
    crate::delegate_impl_metadata_trait!(source);
}

/// A trait defining some helper methods to make efficient use of indices
/// automatic when opening a file from a path-like object.
pub trait MZFileReader<
    C: CentroidLike = CentroidPeak,
    D: DeconvolutedCentroidLike = DeconvolutedPeak,
    S: SpectrumLike<C, D> = MultiLayerSpectrum<C, D>,
>: SpectrumSource<C, D, S> + Sized
{
    /// An on-trait method of constructing an index. Assumed
    /// to be a trivial wrapper.
    fn construct_index_from_stream(&mut self) -> u64;

    #[cfg(feature = "serde")]
    /// Re-construct an offset index from this readable object, assuming
    /// it is a JSON stream over the serialized index.
    fn read_index(&mut self, reader: Box<dyn io::Read>) -> Result<&mut Self, serde_json::Error> {
        match OffsetIndex::from_reader(reader) {
            Ok(index) => {
                self.set_index(index);
                Ok(self)
            }
            Err(err) => Err(err),
        }
    }

    #[cfg(feature = "serde")]
    fn write_index(&self, writer: Box<dyn io::Write>) -> Result<&Self, serde_json::Error> {
        match self.get_index().to_writer(writer) {
            Ok(_) => Ok(self),
            Err(err) => Err(err),
        }
    }

    /// The preferred method of opening a file from a path-like object.
    /// This method will open the file at the provided path, test whether
    /// there is an accompanied index file next to it on the file system,
    /// and if not, build one and save it or otherwise read in the index.
    ///
    /// The index building process is usually neglible on "regular" IO file
    /// systems.
    fn open_path<P>(path: P) -> io::Result<Self>
    where
        P: Into<path::PathBuf> + Clone,
    {
        match fs::File::open(path.into()) {
            Ok(file) => {
                let mut reader = Self::open_file(file)?;
                reader.construct_index_from_stream();
                Ok(reader)
            }
            Err(err) => Err(err),
        }
    }

    /// Given a regular file, construct a new instance without indexing.
    fn open_file(source: fs::File) -> io::Result<Self>;
}

/// A helper to *suggest* which kinds of [`ArrayType`] are available from a data source.
///
/// The values are not intended to be exhaustive, only a hint to consumers about what is
/// present for some entries. For some formats, it is not possible to be exhaustive without
/// completely parsing the entire file, which is costly. The associated count for each instance
/// are not guaranteed to be materialized counts for every instance.
///
/// These methods may return `None`, which doesn't indicate the absence of the type of observation.
///
/// Finally, data sources may change what types they report depending upon what other settings they
/// carry. This allows them to make choices about what expensive operations are needed to answer the
/// question based upon what the user has already asked for.
pub trait ArrayTypeDiscovery {
    /// The types of arrays associated with spectra.
    fn discover_spectrum_arrays(&mut self) -> Option<HashMap<(ArrayType, Unit), usize>>;
    /// The types of arrays associated with chromatograms and trend over time data.
    fn discover_chromatogram_arrays(&mut self) -> Option<HashMap<(ArrayType, Unit), usize>>;
}

/// Errors that may occur when reading a spectrum from a [`RandomAccessSpectrumIterator`]
#[derive(Debug, Error)]
pub enum SpectrumAccessError {
    /// An undetermined error failing to locate the requested spectrum
    #[error("The requested spectrum was not found")]
    SpectrumNotFound,
    /// An error resolving a spectrum by it's native ID
    #[error("The requested spectrum native ID {0} was not found")]
    SpectrumIdNotFound(String),
    /// An error resolving a spectrum by it's index
    #[error("The requested spectrum index {0} was not found")]
    SpectrumIndexNotFound(usize),
    /// An I/O error prevented reading the spectrum, even if it could be found.
    #[error("I/O error occurred while reading: {0:?}")]
    IOError(#[source] Option<io::Error>),
}

impl From<SpectrumAccessError> for io::Error {
    fn from(value: SpectrumAccessError) -> Self {
        let s = value.to_string();
        match value {
            SpectrumAccessError::SpectrumNotFound => io::Error::new(io::ErrorKind::NotFound, s),
            SpectrumAccessError::SpectrumIdNotFound(_) => {
                io::Error::new(io::ErrorKind::NotFound, s)
            }
            SpectrumAccessError::SpectrumIndexNotFound(_) => {
                io::Error::new(io::ErrorKind::NotFound, s)
            }
            SpectrumAccessError::IOError(e) => match e {
                Some(e) => e,
                None => io::Error::other(s),
            },
        }
    }
}

/// An extension of [`SpectrumSource`] that supports relocatable iteration relative to a
/// specific spectrum coordinate or identifier.
pub trait RandomAccessSpectrumIterator<
    C: CentroidLike = CentroidPeak,
    D: DeconvolutedCentroidLike = DeconvolutedPeak,
    S: SpectrumLike<C, D> = MultiLayerSpectrum<C, D>,
>: SpectrumSource<C, D, S>
{
    /// Start iterating from the spectrum whose native ID matches `id`
    fn start_from_id(&mut self, id: &str) -> Result<&mut Self, SpectrumAccessError>;

    /// Start iterating from the spectrum whose index is `index`
    fn start_from_index(&mut self, index: usize) -> Result<&mut Self, SpectrumAccessError>;

    /// Start iterating from the spectrum starting closest to `time`
    fn start_from_time(&mut self, time: f64) -> Result<&mut Self, SpectrumAccessError>;
}

impl<
        C: CentroidLike,
        D: DeconvolutedCentroidLike,
        S: SpectrumLike<C, D>,
        R: SpectrumSource<C, D, S>,
    > RandomAccessSpectrumIterator<C, D, S> for SpectrumIterator<'_, C, D, S, R>
{
    /// Start iterating from the spectrum whose native ID matches `id`
    fn start_from_id(&mut self, id: &str) -> Result<&mut Self, SpectrumAccessError> {
        if let Some(scan) = self.get_spectrum_by_id(id) {
            self.index = scan.index();
            self.back_index = 0;
            Ok(self)
        } else if self.get_index().contains_key(id) {
            Err(SpectrumAccessError::IOError(None))
        } else {
            Err(SpectrumAccessError::SpectrumIdNotFound(id.to_string()))
        }
    }

    fn start_from_index(&mut self, index: usize) -> Result<&mut Self, SpectrumAccessError> {
        if index < self.source.len() {
            self.index = index;
            self.back_index = 0;
            Ok(self)
        } else {
            Err(SpectrumAccessError::SpectrumIndexNotFound(index))
        }
    }

    fn start_from_time(&mut self, time: f64) -> Result<&mut Self, SpectrumAccessError> {
        let scan = {
            let saved = *self.detail_level();
            let reader = DetailLevelGuard::new(self, saved, Self::set_detail_level);
            reader.source.set_detail_level(DetailLevel::MetadataOnly);
            reader.source.get_spectrum_by_time(time)
        };
        if let Some(scan) = scan {
            self.index = scan.index();
            self.back_index = 0;
            Ok(self)
        } else {
            let Some(last_index) = self.source.len().checked_sub(1) else {
                return Err(SpectrumAccessError::SpectrumNotFound);
            };
            match self.get_spectrum_by_index(last_index) {
                Some(scan) if scan.start_time() < time => {
                    Err(SpectrumAccessError::SpectrumNotFound)
                }
                _ => Err(SpectrumAccessError::IOError(None)),
            }
        }
    }
}

/// A union trait for [`SpectrumSource`] and [`RandomAccessSpectrumIterator`]
pub trait RandomAccessSpectrumSource<
    C: CentroidLike = CentroidPeak,
    D: DeconvolutedCentroidLike = DeconvolutedPeak,
    S: SpectrumLike<C, D> = MultiLayerSpectrum<C, D>,
>: SpectrumSource<C, D, S> + RandomAccessSpectrumIterator<C, D, S>
{
}

impl<
        C: CentroidLike,
        D: DeconvolutedCentroidLike,
        S: SpectrumLike<C, D>,
        T: SpectrumSource<C, D, S> + RandomAccessSpectrumIterator<C, D, S>,
    > RandomAccessSpectrumSource<C, D, S> for T
{
}

pub trait SpectrumSourceWithMetadata<
    C: CentroidLike = CentroidPeak,
    D: DeconvolutedCentroidLike = DeconvolutedPeak,
    S: SpectrumLike<C, D> = MultiLayerSpectrum<C, D>,
>: SpectrumSource<C, D, S> + MSDataFileMetadata
{
}

impl<
        C: CentroidLike,
        D: DeconvolutedCentroidLike,
        S: SpectrumLike<C, D>,
        T: SpectrumSource<C, D, S> + MSDataFileMetadata,
    > SpectrumSourceWithMetadata<C, D, S> for T
{
}

mod norev {
    use super::*;
    use std::sync::mpsc::Receiver;

    /// An alternative implementation of [`SpectrumSource`] for non-rewindable underlying iterators.
    ///
    /// When the source doesn't support [`io::Seek`](std::io::Seek), most reader types don't
    /// even implement [`SpectrumSource`], although they still implement
    /// [`Iterator`]. The [`StreamingSpectrumIterator`]
    /// wrapper does implement parts of [`SpectrumSource`] using less efficient
    /// mechanism, but in situations where it cannot satisfy the request, it will `panic` instead. It also,
    /// naturally doesn't support reading spectra that have already been seen as the stream cannot be reversed.
    pub struct StreamingSpectrumIterator<
        C: CentroidLike,
        D: DeconvolutedCentroidLike,
        S: SpectrumLike<C, D>,
        I: Iterator<Item = S>,
    > {
        source: I,
        buffer: VecDeque<S>,
        _index: OffsetIndex,
        _c: PhantomData<C>,
        _d: PhantomData<D>,
    }

    impl<C: CentroidLike + Send, D: DeconvolutedCentroidLike + Send, S: SpectrumLike<C, D> + Send>
        From<SpectrumReceiver<C, D, S>>
        for StreamingSpectrumIterator<C, D, S, SpectrumReceiver<C, D, S>>
    {
        fn from(value: SpectrumReceiver<C, D, S>) -> Self {
            Self::new(value)
        }
    }

    impl<C: CentroidLike + Send, D: DeconvolutedCentroidLike + Send, S: SpectrumLike<C, D> + Send>
        From<Receiver<S>> for StreamingSpectrumIterator<C, D, S, SpectrumReceiver<C, D, S>>
    {
        fn from(value: Receiver<S>) -> Self {
            Self::new(value.into())
        }
    }

    impl<
            C: CentroidLike,
            D: DeconvolutedCentroidLike,
            S: SpectrumLike<C, D>,
            I: Iterator<Item = S>,
        > SpectrumSource<C, D, S> for StreamingSpectrumIterator<C, D, S, I>
    {
        fn detail_level(&self) -> &DetailLevel {
            &DetailLevel::Full
        }

        fn set_detail_level(&mut self, _detail_level: DetailLevel) {}

        fn reset(&mut self) {
            panic!("Cannot reset StreamingSpectrumIterator")
        }

        fn iter(&mut self) -> SpectrumIterator<'_, C, D, S, Self>
        where
            Self: Sized,
        {
            panic!(
                "Cannot create a wrapping iterator for StreamingSpectrumIterator, just use it directly"
            )
        }

        fn get_spectrum_by_id(&mut self, id: &str) -> Option<S> {
            self.find(|s| s.id() == id)
        }

        fn get_spectrum_by_index(&mut self, index: usize) -> Option<S> {
            self.find(|s| s.index() == index)
        }

        fn get_spectrum_by_time(&mut self, time: f64) -> Option<S> {
            let mut placeholder: Option<S> = None;
            let mut delta = f64::INFINITY;
            while let Some(s) = self.next() {
                let new_delta = (s.start_time() - time).abs();
                if s.start_time() < time {
                    placeholder = Some(s);
                    delta = new_delta;
                } else if s.start_time() >= time {
                    if new_delta < delta {
                        return Some(s);
                    } else {
                        self.push_front(s);
                        return placeholder;
                    }
                }
            }
            None
        }

        fn get_index(&self) -> &OffsetIndex {
            &self._index
        }

        fn set_index(&mut self, index: OffsetIndex) {
            self._index = index
        }
    }

    impl<
            C: CentroidLike,
            D: DeconvolutedCentroidLike,
            S: SpectrumLike<C, D>,
            I: Iterator<Item = S>,
        > Iterator for StreamingSpectrumIterator<C, D, S, I>
    {
        type Item = S;

        fn next(&mut self) -> Option<Self::Item> {
            if !self.buffer.is_empty() {
                self.buffer.pop_front()
            } else {
                self.source.next()
            }
        }
    }

    impl<
            C: CentroidLike + From<CentroidPeak>,
            D: DeconvolutedCentroidLike + From<DeconvolutedPeak>,
            I: Iterator<Item = MultiLayerSpectrum<C, D>>,
        > super::super::frame::IntoIonMobilityFrameSource<C, D>
        for StreamingSpectrumIterator<C, D, MultiLayerSpectrum<C, D>, I>
    {
        type IonMobilityFrameSource<
            CF: mzpeaks::prelude::FeatureLike<mzpeaks::MZ, mzpeaks::IonMobility>,
            DF: mzpeaks::prelude::FeatureLike<mzpeaks::Mass, mzpeaks::IonMobility> + mzpeaks::KnownCharge,
        > = super::super::frame::Generic3DIonMobilityFrameSource<C, D, Self, CF, DF>;

        fn has_ion_mobility(&mut self) -> Option<crate::spectrum::HasIonMobility> {
            if self.buffer.is_empty() {
                self.populate_buffer(5);
            }

            self.buffer
                .iter()
                .map(|s| s.has_ion_mobility_class())
                .reduce(|a, b| a.max(b))
        }

        fn try_into_frame_source<
            CF: mzpeaks::prelude::FeatureLike<mzpeaks::MZ, mzpeaks::IonMobility>,
            DF: mzpeaks::prelude::FeatureLike<mzpeaks::Mass, mzpeaks::IonMobility> + mzpeaks::KnownCharge,
        >(
            mut self,
        ) -> Result<Self::IonMobilityFrameSource<CF, DF>, super::super::IntoIonMobilityFrameSourceError> {
            if let Some(state) = self.has_ion_mobility() {
                if matches!(state, crate::spectrum::HasIonMobility::Dimension) {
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
            C: CentroidLike,
            D: DeconvolutedCentroidLike,
            S: SpectrumLike<C, D>,
            I: Iterator<Item = S>,
        > StreamingSpectrumIterator<C, D, S, I>
    {
        pub fn new(source: I) -> Self {
            Self {
                source,
                buffer: VecDeque::new(),
                _index: OffsetIndex::new("spectrum".to_string()),
                _c: PhantomData,
                _d: PhantomData,
            }
        }

        pub fn get_inner(&self) -> &I {
            &self.source
        }

        pub fn get_mut(&mut self) -> &mut I {
            &mut self.source
        }

        /// Get an immutable iterator over the pre-filled buffer.
        ///
        /// ## See also
        /// [`StreamingSpectrumIterator::populate_buffer`]
        pub fn iter_buffer(&self) -> std::collections::vec_deque::Iter<'_, S> {
            self.buffer.iter()
        }

        /// Push a spectrum back into the stream in front of the buffer.
        ///
        /// ## Warning
        /// If the spectrum is *not* from the undelying stream of spectra, then
        /// any and all series metadata might be inconsistent.
        fn push_front(&mut self, spectrum: S) {
            self.buffer.push_front(spectrum);
        }

        /// Fill the buffer with at most `size` spectra
        pub fn populate_buffer(&mut self, size: usize) {
            for _ in 0..size {
                if let Some(value) = self.source.next() {
                    self.buffer.push_back(value);
                } else {
                    break;
                }
            }
        }
    }

    /// [`StreamingSpectrumIterator`] implements [`RandomAccessSpectrumIterator`] in a limited fashion
    /// by reading through successive spectra until the target spectrum is found. This will exhaust the
    /// underlying iterator if the requested coordinate is not found.
    impl<
            C: CentroidLike,
            D: DeconvolutedCentroidLike,
            S: SpectrumLike<C, D>,
            I: Iterator<Item = S>,
        > RandomAccessSpectrumIterator<C, D, S> for StreamingSpectrumIterator<C, D, S, I>
    {
        fn start_from_id(&mut self, id: &str) -> Result<&mut Self, SpectrumAccessError> {
            match self.get_spectrum_by_id(id) {
                Some(s) => {
                    self.push_front(s);
                    Ok(self)
                }
                None => Err(SpectrumAccessError::SpectrumIdNotFound(id.to_string())),
            }
        }

        fn start_from_index(&mut self, index: usize) -> Result<&mut Self, SpectrumAccessError> {
            match self.get_spectrum_by_index(index) {
                Some(s) => {
                    self.push_front(s);
                    Ok(self)
                }
                None => Err(SpectrumAccessError::SpectrumIndexNotFound(index)),
            }
        }

        fn start_from_time(&mut self, time: f64) -> Result<&mut Self, SpectrumAccessError> {
            match self.get_spectrum_by_time(time) {
                Some(s) => {
                    self.push_front(s);
                    Ok(self)
                }
                None => Err(SpectrumAccessError::SpectrumNotFound),
            }
        }
    }

    /// If the underlying iterator implements [`MSDataFileMetadata`] then [`StreamingSpectrumIterator`] will
    /// forward that implementation, assuming it is available.
    impl<
            C: CentroidLike,
            D: DeconvolutedCentroidLike,
            S: SpectrumLike<C, D>,
            I: Iterator<Item = S>,
        > MSDataFileMetadata for StreamingSpectrumIterator<C, D, S, I>
    where
        I: MSDataFileMetadata,
    {
        crate::delegate_impl_metadata_trait!(source);
    }

}

pub use norev::StreamingSpectrumIterator;

mod recv {
    use super::*;
    use std::sync::mpsc::Receiver;

    /// An in-memory communication, non-rewindable channel carrying spectra
    /// with associated metadata.
    ///
    /// This type is meant to be wrapped in a [`StreamingSpectrumIterator`] for
    /// compatibility with other interfaces.
    pub struct SpectrumReceiver<
        C: CentroidLike + Send,
        D: DeconvolutedCentroidLike + Send,
        S: SpectrumLike<C, D> + Send,
    > {
        receiver: Receiver<S>,
        file_metadata: FileMetadataConfig,
        _c: PhantomData<C>,
        _d: PhantomData<D>,
    }

    impl<C: CentroidLike + Send, D: DeconvolutedCentroidLike + Send, S: SpectrumLike<C, D> + Send>
        Iterator for SpectrumReceiver<C, D, S>
    {
        type Item = S;

        fn next(&mut self) -> Option<Self::Item> {
            match self.receiver.recv() {
                Ok(s) => Some(s),
                Err(e) => {
                    log::warn!("Failed to receive spectrum: {}", e);
                    None
                }
            }
        }
    }

    impl<C: CentroidLike + Send, D: DeconvolutedCentroidLike + Send, S: SpectrumLike<C, D> + Send>
        From<Receiver<S>> for SpectrumReceiver<C, D, S>
    {
        fn from(value: Receiver<S>) -> Self {
            Self {
                receiver: value,
                file_metadata: Default::default(),
                _c: PhantomData,
                _d: PhantomData,
            }
        }
    }

    impl<C: CentroidLike + Send, D: DeconvolutedCentroidLike + Send, S: SpectrumLike<C, D> + Send>
        MSDataFileMetadata for SpectrumReceiver<C, D, S>
    {
        crate::delegate_impl_metadata_trait!(file_metadata);
    }

    impl<C: CentroidLike + Send, D: DeconvolutedCentroidLike + Send, S: SpectrumLike<C, D> + Send>
        SpectrumReceiver<C, D, S>
    {
        #[allow(unused, clippy::too_many_arguments)]
        pub fn new(
            receiver: Receiver<S>,
            file_description: FileDescription,
            instrument_configurations: HashMap<u32, InstrumentConfiguration>,
            softwares: Vec<Software>,
            samples: Vec<Sample>,
            data_processings: Vec<DataProcessing>,
            run: MassSpectrometryRun,
            num_spectra: Option<u64>,
        ) -> Self {
            Self {
                receiver,
                file_metadata: FileMetadataConfig::new(
                    file_description,
                    instrument_configurations,
                    softwares,
                    samples,
                    Default::default(),
                    data_processings,
                    run,
                    num_spectra),
                _c: PhantomData,
                _d: PhantomData,
            }
        }
    }
}

pub use recv::SpectrumReceiver;

/// Analogous to to [`RandomAccessSpectrumIterator`], but for [`SpectrumGrouping`] implementations.
pub trait RandomAccessSpectrumGroupingIterator<
    C: CentroidLike = CentroidPeak,
    D: DeconvolutedCentroidLike = DeconvolutedPeak,
    S: SpectrumLike<C, D> = MultiLayerSpectrum<C, D>,
    G: SpectrumGrouping<C, D, S> = SpectrumGroup<C, D, S>,
>: Iterator<Item = G>
{
    fn start_from_id(&mut self, id: &str) -> Result<&mut Self, SpectrumAccessError>;
    fn start_from_index(&mut self, index: usize) -> Result<&mut Self, SpectrumAccessError>;
    fn start_from_time(&mut self, time: f64) -> Result<&mut Self, SpectrumAccessError>;
    fn reset_state(&mut self);
}

mod memory {
    use super::*;

    /// A collection of spectra held in memory but providing an interface
    /// identical to a data file. This structure owns its data, so in order
    /// to yield ownership for [`SpectrumSource`], they are cloned.
    #[derive(Debug, Default)]
    pub struct MemorySpectrumSource<
        C: CentroidLike = CentroidPeak,
        D: DeconvolutedCentroidLike = DeconvolutedPeak,
        S: SpectrumLike<C, D> = MultiLayerSpectrum<C, D>,
    > {
        spectra: VecDeque<S>,
        position: usize,
        offsets: OffsetIndex,
        _c: PhantomData<C>,
        _d: PhantomData<D>,
        metadata: FileMetadataConfig,
    }

    impl<C: CentroidLike, D: DeconvolutedCentroidLike, S: SpectrumLike<C, D>> MSDataFileMetadata
        for MemorySpectrumSource<C, D, S>
    {
        crate::delegate_impl_metadata_trait!(expr, x => { &x.metadata }, &mut => { &mut x.metadata });
    }

    impl<C: CentroidLike, D: DeconvolutedCentroidLike, S: SpectrumLike<C, D> + Clone>
        MemorySpectrumSource<C, D, S>
    {
        pub fn new(spectra: VecDeque<S>) -> Self {
            Self::new_with_metadata(spectra, Default::default())
        }

        pub fn new_with_metadata(spectra: VecDeque<S>, metadata: FileMetadataConfig) -> Self {
            let mut offsets = OffsetIndex::new("spectrum".to_string());
            spectra.iter().enumerate().for_each(|(i, s)| {
                offsets.insert(s.id().to_string(), i as u64);
            });

            Self {
                spectra,
                position: 0,
                offsets,
                metadata,
                _c: PhantomData,
                _d: PhantomData,
            }
        }
    }

    impl<C: CentroidLike, D: DeconvolutedCentroidLike, S: SpectrumLike<C, D> + Clone> Iterator
        for MemorySpectrumSource<C, D, S>
    {
        type Item = S;

        fn next(&mut self) -> Option<Self::Item> {
            if self.position < self.spectra.len() {
                let idx = self.position;
                self.position += 1;
                let value = self.spectra.index(idx);
                Some(value.clone())
            } else {
                None
            }
        }
    }

    impl<C: CentroidLike, D: DeconvolutedCentroidLike, S: SpectrumLike<C, D> + Clone>
        SpectrumSource<C, D, S> for MemorySpectrumSource<C, D, S>
    {
        fn reset(&mut self) {
            self.position = 0;
        }

        fn get_spectrum_by_id(&mut self, id: &str) -> Option<S> {
            self.offsets.get(id).map(|i| {
                let value = &self.spectra[i as usize];
                value.clone()
            })
        }

        fn get_spectrum_by_index(&mut self, index: usize) -> Option<S> {
            if index < self.len() {
                Some(self.spectra.index(index).clone())
            } else {
                None
            }
        }

        fn get_index(&self) -> &OffsetIndex {
            &self.offsets
        }

        fn set_index(&mut self, index: OffsetIndex) {
            self.offsets = index
        }

        fn detail_level(&self) -> &DetailLevel {
            &DetailLevel::Full
        }

        fn set_detail_level(&mut self, _detail_level: DetailLevel) {}
    }

    impl<C: CentroidLike, D: DeconvolutedCentroidLike, S: SpectrumLike<C, D> + Clone>
        RandomAccessSpectrumIterator<C, D, S> for MemorySpectrumSource<C, D, S>
    {
        fn start_from_id(&mut self, id: &str) -> Result<&mut Self, SpectrumAccessError> {
            match self.offsets.get(id) {
                Some(offset) => {
                    self.position = offset as usize;
                    Ok(self)
                }
                None => Err(SpectrumAccessError::SpectrumNotFound),
            }
        }

        fn start_from_index(&mut self, id: usize) -> Result<&mut Self, SpectrumAccessError> {
            match self.offsets.get_index(id) {
                Some((_, offset)) => {
                    self.position = offset as usize;
                    Ok(self)
                }
                None => Err(SpectrumAccessError::SpectrumNotFound),
            }
        }

        fn start_from_time(&mut self, time: f64) -> Result<&mut Self, SpectrumAccessError> {
            if let Some(scan) = self.get_spectrum_by_time(time) {
                self.position = scan.index();
                Ok(self)
            } else {
                Err(SpectrumAccessError::SpectrumNotFound)
            }
        }
    }

    impl<C: CentroidLike, D: DeconvolutedCentroidLike, S: SpectrumLike<C, D> + Clone> From<VecDeque<S>>
        for MemorySpectrumSource<C, D, S>
    {
        fn from(value: VecDeque<S>) -> Self {
            Self::new(value)
        }
    }
}

pub use memory::MemorySpectrumSource;

/// Common interface for spectrum writing
pub trait SpectrumWriter<
    C: CentroidLike = CentroidPeak,
    D: DeconvolutedCentroidLike = DeconvolutedPeak,
>
{
    /// Write out a single spectrum
    fn write<S: SpectrumLike<C, D> + 'static>(&mut self, spectrum: &S) -> io::Result<usize>;

    /// Write out a single owned spectrum.
    ///
    /// This may produce fewer copies for some implementations, but the default implementation
    /// just delegates to [`SpectrumWriter::write`]
    fn write_owned<S: SpectrumLike<C, D> + 'static>(&mut self, spectrum: S) -> io::Result<usize> {
        self.write(&spectrum)
    }

    /// As [`std::io::Write::flush`]
    fn flush(&mut self) -> io::Result<()>;

    /// Consume an [`Iterator`] over [`MultiLayerSpectrum`] references
    fn write_all<'b, S: SpectrumLike<C, D> + 'static, T: Iterator<Item = &'b S>>(
        &mut self,
        iterator: T,
    ) -> io::Result<usize> {
        let mut n = 0;
        for spectrum in iterator {
            n += self.write(spectrum)?;
        }
        Ok(n)
    }

    /// Consume an [`Iterator`] over [`MultiLayerSpectrum`]
    fn write_all_owned<S: SpectrumLike<C, D> + 'static, T: Iterator<Item = S>>(
        &mut self,
        iterator: T,
    ) -> io::Result<usize> {
        let mut n = 0;
        for spectrum in iterator {
            n += self.write_owned(spectrum)?;
        }
        Ok(n)
    }

    /// Write a [`SpectrumGroup`] out in order
    fn write_group<S: SpectrumLike<C, D> + 'static, G: SpectrumGrouping<C, D, S> + 'static>(
        &mut self,
        group: &G,
    ) -> io::Result<usize> {
        let mut n = 0;
        if let Some(precursor) = group.precursor() {
            n += self.write(precursor)?;
        }
        for product in group.products() {
            n += self.write(product)?;
        }
        Ok(n)
    }

    /// Write an owned [`SpectrumGroup`] out in order
    ///
    /// This may produce fewer copies for some implementations.
    fn write_group_owned<
        S: SpectrumLike<C, D> + 'static,
        G: SpectrumGrouping<C, D, S> + 'static,
    >(
        &mut self,
        group: G,
    ) -> io::Result<usize> {
        let (precursor, products) = group.into_parts();
        let mut n = 0;
        if let Some(precursor) = precursor {
            n += self.write_owned(precursor)?;
        }
        for product in products {
            n += self.write_owned(product)?;
        }
        Ok(n)
    }

    /// Consume an [`Iterator`] over [`SpectrumGroup`] references
    fn write_all_groups<
        'b,
        S: SpectrumLike<C, D> + 'static,
        G: SpectrumGrouping<C, D, S> + 'static,
        T: Iterator<Item = &'b G>,
    >(
        &mut self,
        iterator: T,
    ) -> io::Result<usize> {
        let mut n = 0;
        for group in iterator {
            n += self.write_group(group)?;
        }
        Ok(n)
    }

    /// Consume an [`Iterator`] over [`SpectrumGroup`]
    fn write_all_groups_owned<
        S: SpectrumLike<C, D> + 'static,
        G: SpectrumGrouping<C, D, S> + 'static,
        T: Iterator<Item = G>,
    >(
        &mut self,
        iterator: T,
    ) -> io::Result<usize> {
        let mut n = 0;
        for group in iterator {
            n += self.write_group_owned(group)?;
        }
        Ok(n)
    }

    /// Completes the data file format, preventing new data from being able incorporate additional
    /// data. Does not formally close the underlying writing stream.
    fn close(&mut self) -> io::Result<()>;
}

#[cfg(feature = "async_partial")]
mod async_traits {
    use std::future::Future;

    use futures::{
        stream::{self, FusedStream},
        Stream,
    };

    use super::*;

    pub trait AsyncSpectrumSource<
        C: CentroidLike = CentroidPeak,
        D: DeconvolutedCentroidLike = DeconvolutedPeak,
        S: SpectrumLike<C, D> = MultiLayerSpectrum<C, D>,
    >: Send
    {
        /// Rewind the current position of the source to the beginning
        fn reset(&mut self) -> impl Future<Output = ()>;

        /// Get the [`DetailLevel`] the reader currently uses
        fn detail_level(&self) -> &DetailLevel;

        /// Set the [`DetailLevel`] for the reader, changing
        /// the amount of work done immediately on loading a
        /// spectrum.
        ///
        /// # Note
        /// Not all readers support all detail levels, and the
        /// behavior when requesting one of those levels will
        /// depend upon the underlying reader.
        fn set_detail_level(&mut self, detail_level: DetailLevel);

        /// Create a [`DetailLevelGuard`] instance wrapping this instance that will restore the current
        /// [`DetailLevel`] when it drops, but will have use `detail_level` while the guard lives.
        ///
        /// # See also
        /// [`Self::set_detail_level`] and note about reader types and detail levels
        fn with_detail_level(&mut self, detail_level: DetailLevel) -> DetailLevelGuard<'_, Self> where Self: Sized {
            let level = *self.detail_level();
            let mut guard = DetailLevelGuard::new(self, level, Self::set_detail_level);
            guard.set_detail_level(detail_level);
            guard
        }

        /// Retrieve a spectrum by it's native ID
        fn get_spectrum_by_id(&mut self, id: &str) -> impl Future<Output = Option<S>>;

        /// Retrieve a spectrum by it's integer index
        fn get_spectrum_by_index(&mut self, index: usize) -> impl Future<Output = Option<S>>;

        /// Retrieve a spectrum by its scan start time
        /// Considerably more complex than seeking by ID or index, this involves
        /// a binary search over the spectrum index and assumes that spectra are stored
        /// in chronological order.
        #[allow(async_fn_in_trait)]
        async fn get_spectrum_by_time(&mut self, time: f64) -> Option<S> {
            {
                let n = self.len();
                if n == 0 && !self.get_index().init {
                    warn!("Attempting to use `get_spectrum_by_time` when the spectrum index has not been initialized.");
                    return None;
                }
                let mut lo: usize = 0;
                let mut hi: usize = n;

                let mut best_error: f64 = f64::INFINITY;
                let mut best_match: Option<(usize, S)> = None;

                if lo == hi {
                    return None;
                }

                let original_detail_level = *self.detail_level();
                let reader =
                    DetailLevelGuard::new(self, original_detail_level, Self::set_detail_level);
                reader.source.set_detail_level(DetailLevel::MetadataOnly);
                let search_detail_level = *reader.source.detail_level();
                while hi != lo {
                    let mid = (hi + lo) / 2;
                    let scan = reader.source.get_spectrum_by_index(mid).await?;
                    let scan_time = scan.start_time();
                    let err = (scan_time - time).abs();

                    if err < best_error {
                        best_error = err;
                        best_match = Some((mid, scan));
                    }
                    if hi.saturating_sub(1) == lo {
                        break;
                    } else if scan_time > time {
                        hi = mid;
                    } else {
                        lo = mid;
                    }
                }
                drop(reader);
                let (index, scan) = best_match?;
                if original_detail_level == search_detail_level {
                    Some(scan)
                } else {
                    self.get_spectrum_by_index(index).await
                }
            }
        }

        /// Retrieve the number of spectra in source file, usually by getting
        /// the length of the index. If the index isn't initialized, this will
        /// be 0.
        fn len(&self) -> usize {
            self.get_index().len()
        }

        fn is_empty(&self) -> bool {
            self.len() == 0
        }

        /// Access the spectrum offset index to enumerate all spectra by ID
        fn get_index(&self) -> &OffsetIndex;

        /// Set the spectrum offset index. This method shouldn't be needed if not writing
        /// a new adapter
        fn set_index(&mut self, index: OffsetIndex);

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
        #[allow(async_fn_in_trait)]
        async fn _offset_of_time(&mut self, time: f64) -> Option<u64> {
            {
                let saved = *self.detail_level();
                let reader = DetailLevelGuard::new(self, saved, Self::set_detail_level);
                reader.source.set_detail_level(DetailLevel::MetadataOnly);
                match reader.source.get_spectrum_by_time(time).await {
                    Some(scan) => reader.source._offset_of_index(scan.index()),
                    None => None,
                }
            }
        }

        fn read_next(&mut self) -> impl Future<Output = Option<S>>;

        /// Wrap this source in a [`Stream`] over its spectra
        ///
        /// The returned stream is [`Unpin`], so it can be driven directly with
        /// [`StreamExt::next`](futures::StreamExt::next) without pinning it first.
        fn as_stream(&mut self) -> impl SpectrumStream<C, D, S> + Unpin + '_ {
            Box::pin(stream::unfold(self, |reader| async {
                let spec = reader.read_next();
                spec.await.map(|val| (val, reader))
            }))
        }
    }

    pub trait AsyncRandomAccessSpectrumIterator<
        C: CentroidLike = CentroidPeak,
        D: DeconvolutedCentroidLike = DeconvolutedPeak,
        S: SpectrumLike<C, D> = MultiLayerSpectrum<C, D>,
    >: AsyncSpectrumSource<C, D, S> + Sized
    {
        fn start_from_id(
            &mut self,
            id: &str,
        ) -> impl Future<Output = Result<&mut Self, SpectrumAccessError>>;
        fn start_from_index(
            &mut self,
            index: usize,
        ) -> impl Future<Output = Result<&mut Self, SpectrumAccessError>>;
        fn start_from_time(
            &mut self,
            time: f64,
        ) -> impl Future<Output = Result<&mut Self, SpectrumAccessError>>;
    }



    #[cfg(feature = "async")]
    pub trait AsyncMZFileReader<
        C: CentroidLike = CentroidPeak,
        D: DeconvolutedCentroidLike = DeconvolutedPeak,
        S: SpectrumLike<C, D> = MultiLayerSpectrum<C, D>,
    >: AsyncSpectrumSource<C, D, S> + Sized
    {
        /// An on-trait method of constructing an index. Assumed
        /// to be a trivial wrapper.
        fn construct_index_from_stream(&mut self) -> impl Future<Output = u64>;

        /// The preferred method of opening a file from a path-like object.
        /// This method will open the file at the provided path, test whether
        /// there is an accompanied index file next to it on the file system,
        /// and if not, build one and save it or otherwise read in the index.
        ///
        /// The index building process is usually neglible on "regular" IO file
        /// systems.
        fn open_path<P>(path: P) -> impl Future<Output = io::Result<Self>>
        where
            P: Into<path::PathBuf>,
        {
            open_path_inner(path)
        }

        /// Given a regular file, construct a new instance without indexing.
        fn open_file(source: tokio::fs::File) -> impl Future<Output = io::Result<Self>>;
    }

    #[cfg(feature = "async")]
    pub(crate) async fn open_path_inner<
        C: CentroidLike,
        D: DeconvolutedCentroidLike,
        S: SpectrumLike<C, D>,
        R: AsyncSpectrumSource<C, D, S> + AsyncMZFileReader<C, D, S>,
        P: Into<path::PathBuf>,
    >(
        path: P,
    ) -> io::Result<R> {
        match tokio::fs::File::open(path.into()).await {
            Ok(file) => {
                let mut reader = R::open_file(file).await?;
                reader.construct_index_from_stream().await;
                Ok(reader)
            }
            Err(err) => Err(err),
        }
    }

    pub trait SpectrumStream<
        C: CentroidLike = CentroidPeak,
        D: DeconvolutedCentroidLike = DeconvolutedPeak,
        S: SpectrumLike<C, D> = MultiLayerSpectrum<C, D>,
    >: Stream<Item = S> + FusedStream
    {
    }

    impl<
            C: CentroidLike,
            D: DeconvolutedCentroidLike,
            S: SpectrumLike<C, D>,
            T: Stream<Item = S> + FusedStream,
        > SpectrumStream<C, D, S> for T
    {
    }
}

#[cfg(feature = "async_partial")]
pub use async_traits::{AsyncRandomAccessSpectrumIterator, AsyncSpectrumSource, SpectrumStream};

#[cfg(feature = "async")]
pub use async_traits::AsyncMZFileReader;



#[cfg(feature = "mzsignal")]
mod peak_picking {
    use super::*;

    use mzdata_bindata::BuildFromArrayMap;
    use mzdata_spectrum::MultiLayerSpectrum;
    use std::marker::PhantomData;

    /// A wrapper around [`SpectrumSource`] that picks peaks from
    /// the profile spectra and materializes peak lists.
    pub struct PeakPicking<
        R: SpectrumSource<C, D>,
        C: CentroidLike + From<mzsignal::FittedPeak>,
        D: DeconvolutedCentroidLike,
    > {
        inner: R,
        ms_level_to_signal_to_noise_filter: Vec<Option<f32>>,
        _t: PhantomData<(C, D)>,
    }

    impl<
            R: SpectrumSource<C, D>,
            C: CentroidLike + From<mzsignal::FittedPeak> + BuildFromArrayMap,
            D: DeconvolutedCentroidLike + BuildFromArrayMap,
        > RandomAccessSpectrumIterator<C, D> for PeakPicking<R, C, D>
    where
        R: RandomAccessSpectrumIterator<C, D>,
    {
        fn start_from_id(&mut self, id: &str) -> Result<&mut Self, SpectrumAccessError> {
            self.inner.start_from_id(id)?;
            Ok(self)
        }

        fn start_from_index(&mut self, index: usize) -> Result<&mut Self, SpectrumAccessError> {
            self.inner.start_from_index(index)?;
            Ok(self)
        }

        fn start_from_time(&mut self, time: f64) -> Result<&mut Self, SpectrumAccessError> {
            self.inner.start_from_time(time)?;
            Ok(self)
        }
    }

    impl<
            R: SpectrumSource<C, D>,
            C: CentroidLike + From<mzsignal::FittedPeak> + BuildFromArrayMap,
            D: DeconvolutedCentroidLike + BuildFromArrayMap,
        > MSDataFileMetadata for PeakPicking<R, C, D>
    where
        R: MSDataFileMetadata,
    {
        mzdata_meta::delegate_impl_metadata_trait!(inner);
    }

    impl<
            R: SpectrumSource<C, D>,
            C: CentroidLike + From<mzsignal::FittedPeak> + BuildFromArrayMap,
            D: DeconvolutedCentroidLike + BuildFromArrayMap,
        > Iterator for PeakPicking<R, C, D>
    {
        type Item = MultiLayerSpectrum<C, D>;

        fn next(&mut self) -> Option<Self::Item> {
            let mut s = self.inner.next()?;
            self.pick_peaks(&mut s);
            Some(s)
        }
    }

    impl<
            R: SpectrumSource<C, D>,
            C: CentroidLike + BuildFromArrayMap + From<mzsignal::FittedPeak>,
            D: DeconvolutedCentroidLike + BuildFromArrayMap,
        > SpectrumSource<C, D> for PeakPicking<R, C, D>
    {
        fn reset(&mut self) {
            self.inner.reset();
        }

        fn detail_level(&self) -> &crate::io::DetailLevel {
            self.inner.detail_level()
        }

        fn set_detail_level(&mut self, detail_level: crate::io::DetailLevel) {
            self.inner.set_detail_level(detail_level);
        }

        fn get_spectrum_by_id(&mut self, id: &str) -> Option<MultiLayerSpectrum<C, D>> {
            let mut s = self.inner.get_spectrum_by_id(id)?;
            self.pick_peaks(&mut s);
            Some(s)
        }

        fn get_spectrum_by_index(&mut self, index: usize) -> Option<MultiLayerSpectrum<C, D>> {
            let mut s = self.inner.get_spectrum_by_index(index)?;
            self.pick_peaks(&mut s);
            Some(s)
        }

        fn get_spectrum_by_time(&mut self, time: f64) -> Option<MultiLayerSpectrum<C, D>> {
            let mut s = self.inner.get_spectrum_by_time(time)?;
            self.pick_peaks(&mut s);
            Some(s)
        }

        fn get_index(&self) -> &crate::io::OffsetIndex {
            self.inner.get_index()
        }

        fn set_index(&mut self, index: crate::io::OffsetIndex) {
            self.inner.set_index(index);
        }
    }

    impl<
            R: SpectrumSource<C, D>,
            C: CentroidLike + BuildFromArrayMap + From<mzsignal::FittedPeak>,
            D: DeconvolutedCentroidLike + BuildFromArrayMap,
        > PeakPicking<R, C, D>
    {
        /// Create a new [`PeakPicking`] with a single signal to noise threshold for all spectra
        pub fn new(inner: R, signal_to_noise_threshold: f32) -> Self {
            Self {
                inner,
                _t: PhantomData,
                ms_level_to_signal_to_noise_filter: vec![Some(signal_to_noise_threshold)],
            }
        }

        /// Create a new [`PeakPicking`] with a per MS-level signal to noise threshold for all spectra
        pub fn new_with_per_ms_level_signal_to_noise_threshold(inner: R, mut signal_to_noise_threshold: Vec<Option<f32>>) -> Self {
            if signal_to_noise_threshold.is_empty() {
                log::warn!("Per MS level signal to noise threshold array is empty, defaulting to a threshold of 1.5 for all levels");
                signal_to_noise_threshold = vec![Some(1.5)];
            }
            Self {
                inner,
                _t: PhantomData,
                ms_level_to_signal_to_noise_filter: signal_to_noise_threshold
            }
        }

        /// Pick peaks for a specific spectrum if it can have peaks picked, and the MS level
        /// is configured or the default parameters are set.
        ///
        /// Returns `true` if peaks were picked, `false` otherwise.
        pub fn pick_peaks(&self, spectrum: &mut MultiLayerSpectrum<C, D>) -> bool {
            let needs_picking = if spectrum.signal_continuity().is_centroid() {
                MultiLayerSpectrum::try_build_peaks(spectrum).is_err()
            } else {
                spectrum.signal_continuity().is_profile()
            };
            if needs_picking {
                let snr_threshold = self
                    .ms_level_to_signal_to_noise_filter
                    .get(spectrum.ms_level() as usize)
                    .copied()
                    .unwrap_or_else(|| {
                        self.ms_level_to_signal_to_noise_filter
                            .first()
                            .copied()
                            .unwrap_or_default()
                    });
                if let Some(snr_threshold) = snr_threshold {
                    MultiLayerSpectrum::pick_peaks(
                        spectrum,
                        snr_threshold).is_ok()
                } else {
                    false
                }
            } else {
                false
            }
        }

        /// Get an immutable reference to the inner instance `R`
        pub fn get_ref(&self) -> &R {
            &self.inner
        }

        /// Get an mutable reference to the inner instance `R`
        pub fn get_mut(&mut self) -> &mut R {
            &mut self.inner
        }

        /// Consume the [`PeakPicking`] instance, retrieving the original `R` instance
        pub fn into_inner(self) -> R {
            self.inner
        }

        /// Get an immutable view of the signal to noise thresholds
        pub fn ms_level_to_signal_to_noise_filter(&self) -> &[Option<f32>] {
            &self.ms_level_to_signal_to_noise_filter
        }
    }
}

#[cfg(feature = "mzsignal")]
pub use peak_picking::PeakPicking;
