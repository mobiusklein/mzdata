//! Iterators and streams that group spectra or ion mobility frames together.

use std::{
    collections::{HashMap, VecDeque},
    marker::PhantomData,
};

use mzpeaks::{
    feature::FeatureLike, CentroidLike, CentroidPeak, DeconvolutedCentroidLike, DeconvolutedPeak,
    IonMobility, KnownCharge, Mass, MZ,
};

use mzdata_meta::MSDataFileMetadata;
use mzdata_spectrum::{
    IonMobilityFrameLike, MultiLayerIonMobilityFrame, MultiLayerSpectrum, SpectrumLike,
};

use crate::traits::{
    RandomAccessIonMobilityFrameGroupingIterator, RandomAccessIonMobilityFrameIterator,
    RandomAccessSpectrumGroupingIterator, RandomAccessSpectrumIterator, SpectrumAccessError,
};

mod mse_iter;
mod util;

pub use mzdata_spectrum::group::{
    IonMobilityFrameGroup, IonMobilityFrameGroupIntoIter, IonMobilityFrameGroupIter,
    IonMobilityFrameGrouping, SpectrumGroup, SpectrumGroupIntoIter, SpectrumGroupIter,
    SpectrumGrouping,
};

#[allow(unused)]
pub use mse_iter::{
    IonMobilityFrameMSEIterator, IonMobilityFrameMSEIteratorExt, SpectrumMSEIterator,
    SpectrumMSEIteratorExt,
};
pub(crate) use util::GenerationTracker;

const MAX_GROUP_DEPTH: u32 = 512u32;

/**
A wrapper for [`Iterator`]-implementors that will batch together
all MSn spectra with their associated MS1 spectrum, producing [`SpectrumGroup`]
instances.

This type emulates the same interface that [`Iterator`] exposes, save that instead
of yield individual [`SpectrumLike`], it yields [`SpectrumGroup`] instead.
*/
#[derive(Debug)]
pub struct SpectrumGroupingIterator<
    R: Iterator<Item = S>,
    C: CentroidLike = CentroidPeak,
    D: DeconvolutedCentroidLike = DeconvolutedPeak,
    S: SpectrumLike<C, D> = MultiLayerSpectrum<C, D>,
    G: SpectrumGrouping<C, D, S> = SpectrumGroup<C, D, S>,
> {
    pub source: R,
    queue: VecDeque<S>,
    product_mapping: HashMap<String, Vec<S>>,
    generation_tracker: GenerationTracker,
    buffering: usize,
    highest_ms_level: u8,
    generation: usize,
    depth: u32,
    passed_first_ms1: bool,
    pub max_ms1_seeking_depth: u32,
    phantom: PhantomData<S>,
    centroid_type: PhantomData<C>,
    deconvoluted_type: PhantomData<D>,
    grouping_type: PhantomData<G>,
}

const MISSING_SCAN_ID: &str = "___MISSING_PRECURSOR_ID___";

macro_rules! impl_ms_level_switching {
    () => {
        fn add_precursor(&mut self, scan: S) -> bool {
            self.queue.push_back(scan);
            self.queue.len() >= self.buffering
        }

        /// Add a product ion entry (MS level > 1), updating the precursor-product mapping
        fn add_product(&mut self, scan: S) {
            self.depth += 1;
            if let Some(precursor) = scan.precursor() {
                match precursor.precursor_id.as_ref() {
                    Some(prec_id) => {
                        let ent = self.product_mapping.entry(prec_id.clone());
                        self.generation_tracker
                            .add(prec_id.clone(), self.generation);
                        ent.or_default().push(scan);
                    }
                    None => {
                        let buffer = self
                            .product_mapping
                            .entry(MISSING_SCAN_ID.to_owned())
                            .or_default();
                        buffer.push(scan);
                        if buffer.len() % 1000 == 0 && !buffer.is_empty() {
                            log::warn!("Unassociated MSn scan buffer size is {}", buffer.len());
                        }
                    }
                }
            } else if !self.queue.is_empty() {
                // Consider replacing with normal get_mut to avoid re-copying
                let last = self.queue.back().unwrap();
                self.generation_tracker
                    .add(last.id().to_owned(), self.generation);
                self.product_mapping
                    .entry(last.id().to_owned())
                    .or_default()
                    .push(scan);
            } else {
                let ent = self.product_mapping.entry(MISSING_SCAN_ID.to_owned());
                let buffer = ent.or_default();
                buffer.push(scan);
                if buffer.len() % 1000 == 0 && !buffer.is_empty() {
                    log::warn!("Unassociated MSn scan buffer size is {}", buffer.len());
                }
            }
        }

        fn pop_precursor(&mut self, precursor_id: &str) -> Vec<S> {
            self.product_mapping
                .remove(precursor_id)
                .unwrap_or_default()
        }

        fn flush_first_ms1(&mut self, group: &mut G) {
            let current_ms1_time = group.precursor().unwrap().start_time();
            let mut ids_to_remove = Vec::new();
            for (prec_id, prods) in self.product_mapping.iter_mut() {
                let mut hold = vec![];
                for prod in prods.drain(..) {
                    if prod.start_time() <= current_ms1_time {
                        group.products_mut().push(prod);
                    } else {
                        hold.push(prod);
                    }
                }
                if hold.is_empty() {
                    ids_to_remove.push(prec_id.clone());
                } else {
                    prods.extend(hold);
                }
            }
            for prec_id in ids_to_remove {
                self.product_mapping.remove(&prec_id);
            }
        }

        fn flush_all_products(&mut self, group: &mut G) {
            for (_prec_id, prods) in self.product_mapping.drain() {
                group.products_mut().extend(prods);
            }
        }

        fn include_higher_msn(&mut self, group: &mut G) {
            let mut blocks = Vec::new();
            let mut new_block = Vec::new();
            for msn_spec in group.products() {
                new_block.extend(self.pop_precursor(msn_spec.id()));
            }
            blocks.push(new_block);
            for _ in 0..self.highest_ms_level - 2 {
                if let Some(last_block) = blocks.last() {
                    let mut new_block = Vec::new();
                    for msn_spec in last_block {
                        new_block.extend(self.pop_precursor(msn_spec.id()));
                    }
                    blocks.push(new_block);
                }
            }
            if !blocks.is_empty() {
                for block in blocks {
                    group.products_mut().extend(block);
                }
            }
        }

        fn flush_generations(&mut self, group: &mut G) {
            if self.buffering > self.generation {
                return;
            }
            for prec_id in self
                .generation_tracker
                .older_than(self.generation - self.buffering)
            {
                if let Some(prods) = self.product_mapping.remove(&prec_id) {
                    group.products_mut().extend(prods);
                }
            }
        }

        fn deque_group_without_precursor(&mut self) -> G {
            let mut group = G::default();
            self.flush_all_products(&mut group);
            self.generation += 1;
            self.depth = 0;
            group
        }

        fn deque_group(&mut self, flush_all: bool) -> Option<G> {
            let mut group = G::default();
            if let Some(precursor) = self.queue.pop_front() {
                group.set_precursor(precursor);
                let mut products = self.pop_precursor(group.precursor().unwrap().id());
                if self.product_mapping.contains_key(MISSING_SCAN_ID) {
                    products.extend(self.pop_precursor(MISSING_SCAN_ID));
                }
                group.products_mut().extend(products);

                self.flush_generations(&mut group);

                // Handle interleaving MS3 and up
                if self.highest_ms_level > 2 {
                    self.include_higher_msn(&mut group);
                }

                if !self.passed_first_ms1 && !self.queue.is_empty() {
                    self.flush_first_ms1(&mut group);
                }
                self.generation += 1;
                if flush_all {
                    self.flush_all_products(&mut group);
                }
                self.depth = 0;
                Some(group)
            } else {
                None
            }
        }

        /// Get an immutable view of the queue of entries that haven't been emitted yet
        pub fn queue(&self) -> &VecDeque<S> {
            &self.queue
        }

        /// Get an immutable view of the mapping from precursor to product entry relationships
        pub fn product_mapping(&self) -> &HashMap<String, Vec<S>> {
            &self.product_mapping
        }

        /// Set the maximum number of entries to pass without seeing an MS1 entry before emitting
        /// a group without a precursor
        pub fn set_max_ms1_seeking_depth(&mut self, max_ms1_seeking_depth: u32) {
            self.max_ms1_seeking_depth = max_ms1_seeking_depth;
        }

        /// Get the maximum number of entries to pass without seeing an MS1 entry before emitting
        /// a group without a precursor
        pub fn max_ms1_seeking_depth(&self) -> u32 {
            self.max_ms1_seeking_depth
        }

        /// Reset the internal storage as though this iterator hadn't ever been used
        pub fn clear(&mut self) {
            self.product_mapping.clear();
            self.queue.clear();
            self.generation_tracker.clear();
            self.generation = 0;
            self.depth = 0;
            self.passed_first_ms1 = false;
        }
    };
}

impl<
        R: Iterator<Item = S>,
        C: CentroidLike,
        D: DeconvolutedCentroidLike,
        S: SpectrumLike<C, D>,
        G: SpectrumGrouping<C, D, S>,
    > SpectrumGroupingIterator<R, C, D, S, G>
{
    /// Construct a new [`SpectrumGroupingIterator`] around a [`Iterator`] with a default
    /// buffering level of 3.
    pub fn new(source: R) -> SpectrumGroupingIterator<R, C, D, S, G> {
        SpectrumGroupingIterator::<R, C, D, S, G> {
            source,
            generation_tracker: GenerationTracker::default(),
            phantom: PhantomData,
            centroid_type: PhantomData,
            deconvoluted_type: PhantomData,
            grouping_type: PhantomData,
            buffering: 3,
            product_mapping: HashMap::new(),
            queue: VecDeque::new(),
            highest_ms_level: 0,
            generation: 0,
            depth: 0,
            max_ms1_seeking_depth: MAX_GROUP_DEPTH,
            passed_first_ms1: false,
        }
    }

    impl_ms_level_switching!();

    /**
    Retrieve the next group of spectra from the iterator, buffering all intermediate and
    interleaved spectra until the next complete group is available or the MS1 buffer is
    full.
    */
    pub fn next_group(&mut self) -> Option<G> {
        loop {
            if let Some(spectrum) = self.source.next() {
                let level = spectrum.ms_level();
                if level > self.highest_ms_level {
                    self.highest_ms_level = level;
                }
                if level > 1 {
                    self.add_product(spectrum);
                    if self.depth > self.max_ms1_seeking_depth {
                        return Some(self.deque_group_without_precursor());
                    }
                } else if self.add_precursor(spectrum) {
                    return self.deque_group(false);
                }
            } else {
                return match self.queue.len() {
                    d if d > 1 => self.deque_group(false),
                    1 => self.deque_group(true),
                    _ => {
                        if !self.product_mapping.is_empty() {
                            Some(self.deque_group_without_precursor())
                        } else {
                            None
                        }
                    }
                };
            }
        }
    }
}

impl<
        R: Iterator<Item = S>,
        C: CentroidLike,
        D: DeconvolutedCentroidLike,
        S: SpectrumLike<C, D>,
        G: SpectrumGrouping<C, D, S>,
    > Iterator for SpectrumGroupingIterator<R, C, D, S, G>
{
    type Item = G;

    fn next(&mut self) -> Option<Self::Item> {
        self.next_group()
    }
}

impl<
        R: RandomAccessSpectrumIterator<C, D, S>,
        C: CentroidLike,
        D: DeconvolutedCentroidLike,
        S: SpectrumLike<C, D>,
        G: SpectrumGrouping<C, D, S>,
    > SpectrumGroupingIterator<R, C, D, S, G>
{
    pub fn start_from_id(&mut self, id: &str) -> Result<&mut Self, SpectrumAccessError> {
        match self.source.start_from_id(id) {
            Ok(_) => {
                self.clear();
                Ok(self)
            }
            Err(err) => Err(err),
        }
    }

    pub fn start_from_index(&mut self, index: usize) -> Result<&mut Self, SpectrumAccessError> {
        match self.source.start_from_index(index) {
            Ok(_) => {
                self.clear();
                Ok(self)
            }
            Err(err) => Err(err),
        }
    }

    pub fn start_from_time(&mut self, time: f64) -> Result<&mut Self, SpectrumAccessError> {
        match self.source.start_from_time(time) {
            Ok(_) => {
                self.clear();
                Ok(self)
            }
            Err(err) => Err(err),
        }
    }
}

impl<
        R: RandomAccessSpectrumIterator<C, D, S>,
        C: CentroidLike,
        D: DeconvolutedCentroidLike,
        S: SpectrumLike<C, D>,
        G: SpectrumGrouping<C, D, S>,
    > RandomAccessSpectrumGroupingIterator<C, D, S, G> for SpectrumGroupingIterator<R, C, D, S, G>
{
    fn start_from_id(&mut self, id: &str) -> Result<&mut Self, SpectrumAccessError> {
        self.start_from_id(id)
    }

    fn start_from_index(&mut self, index: usize) -> Result<&mut Self, SpectrumAccessError> {
        self.start_from_index(index)
    }

    fn start_from_time(&mut self, time: f64) -> Result<&mut Self, SpectrumAccessError> {
        self.start_from_time(time)
    }

    fn reset_state(&mut self) {
        self.clear()
    }
}

impl<
        R: Iterator<Item = S>,
        C: CentroidLike,
        D: DeconvolutedCentroidLike,
        S: SpectrumLike<C, D>,
        G: SpectrumGrouping<C, D, S>,
    > MSDataFileMetadata for SpectrumGroupingIterator<R, C, D, S, G>
where
    R: MSDataFileMetadata,
{
    mzdata_meta::delegate_impl_metadata_trait!(source);
}

#[derive(Debug)]
pub struct IonMobilityFrameGroupingIterator<
    R: Iterator<Item = S>,
    C: FeatureLike<MZ, IonMobility>,
    D: FeatureLike<Mass, IonMobility> + KnownCharge,
    S: IonMobilityFrameLike<C, D> = MultiLayerIonMobilityFrame<C, D>,
    G: IonMobilityFrameGrouping<C, D, S> = IonMobilityFrameGroup<C, D, S>,
> {
    pub source: R,
    queue: VecDeque<S>,
    product_mapping: HashMap<String, Vec<S>>,
    generation_tracker: GenerationTracker,
    buffering: usize,
    highest_ms_level: u8,
    generation: usize,
    max_ms1_seeking_depth: u32,
    depth: u32,
    passed_first_ms1: bool,
    phantom: PhantomData<S>,
    centroid_type: PhantomData<C>,
    deconvoluted_type: PhantomData<D>,
    grouping_type: PhantomData<G>,
}

impl<
        R: Iterator<Item = S>,
        C: FeatureLike<MZ, IonMobility>,
        D: FeatureLike<Mass, IonMobility> + KnownCharge,
        S: IonMobilityFrameLike<C, D>,
        G: IonMobilityFrameGrouping<C, D, S>,
    > Iterator for IonMobilityFrameGroupingIterator<R, C, D, S, G>
{
    type Item = G;

    fn next(&mut self) -> Option<Self::Item> {
        self.next_group()
    }
}

impl<
        R: Iterator<Item = S>,
        C: FeatureLike<MZ, IonMobility>,
        D: FeatureLike<Mass, IonMobility> + KnownCharge,
        S: IonMobilityFrameLike<C, D>,
        G: IonMobilityFrameGrouping<C, D, S>,
    > IonMobilityFrameGroupingIterator<R, C, D, S, G>
{
    /// Construct a new [`IonMobilityFrameGroupingIterator`] around a [`Iterator`] with a default
    /// buffering level of 3.
    pub fn new(source: R) -> Self {
        Self {
            source,
            generation_tracker: GenerationTracker::default(),
            phantom: PhantomData,
            centroid_type: PhantomData,
            deconvoluted_type: PhantomData,
            grouping_type: PhantomData,
            buffering: 3,
            product_mapping: HashMap::new(),
            queue: VecDeque::new(),
            highest_ms_level: 0,
            generation: 0,
            depth: 0,
            max_ms1_seeking_depth: MAX_GROUP_DEPTH,
            passed_first_ms1: false,
        }
    }

    impl_ms_level_switching!();

    /**
    Retrieve the next group of spectra from the iterator, buffering all intermediate and
    interleaved spectra until the next complete group is available or the MS1 buffer is
    full.
    */
    pub fn next_group(&mut self) -> Option<G> {
        loop {
            if let Some(spectrum) = self.source.next() {
                let level = spectrum.ms_level();
                if level > self.highest_ms_level {
                    self.highest_ms_level = level;
                }
                if level > 1 {
                    self.add_product(spectrum);
                    if self.depth > self.max_ms1_seeking_depth {
                        return Some(self.deque_group_without_precursor());
                    }
                } else if self.add_precursor(spectrum) {
                    return self.deque_group(false);
                }
            } else {
                return match self.queue.len() {
                    d if d > 1 => self.deque_group(false),
                    1 => self.deque_group(true),
                    _ => {
                        if !self.product_mapping.is_empty() {
                            Some(self.deque_group_without_precursor())
                        } else {
                            None
                        }
                    }
                };
            }
        }
    }
}

impl<
        R: Iterator<Item = S>,
        C: FeatureLike<MZ, IonMobility>,
        D: FeatureLike<Mass, IonMobility> + KnownCharge,
        S: IonMobilityFrameLike<C, D>,
        G: IonMobilityFrameGrouping<C, D, S>,
    > MSDataFileMetadata for IonMobilityFrameGroupingIterator<R, C, D, S, G>
where
    R: MSDataFileMetadata,
{
    mzdata_meta::delegate_impl_metadata_trait!(source);
}

impl<
        R: RandomAccessIonMobilityFrameIterator<C, D, S>,
        C: FeatureLike<MZ, IonMobility>,
        D: FeatureLike<Mass, IonMobility> + KnownCharge,
        S: IonMobilityFrameLike<C, D>,
        G: IonMobilityFrameGrouping<C, D, S>,
    > RandomAccessIonMobilityFrameGroupingIterator<C, D, S, G>
    for IonMobilityFrameGroupingIterator<R, C, D, S, G>
{
    fn start_from_id(
        &mut self,
        id: &str,
    ) -> Result<&mut Self, crate::IonMobilityFrameAccessError> {
        match self.source.start_from_id(id) {
            Ok(_) => {
                self.clear();
                Ok(self)
            }
            Err(e) => Err(e),
        }
    }

    fn start_from_index(
        &mut self,
        index: usize,
    ) -> Result<&mut Self, crate::IonMobilityFrameAccessError> {
        match self.source.start_from_index(index) {
            Ok(_) => {
                self.clear();
                Ok(self)
            }
            Err(e) => Err(e),
        }
    }

    fn start_from_time(
        &mut self,
        time: f64,
    ) -> Result<&mut Self, crate::IonMobilityFrameAccessError> {
        match self.source.start_from_time(time) {
            Ok(_) => {
                self.clear();
                Ok(self)
            }
            Err(e) => Err(e),
        }
    }

    fn reset_state(&mut self) {
        self.clear()
    }
}

#[cfg(feature = "async_partial")]
mod async_impl {
    use super::*;

    use std::{pin::Pin, task::Poll};
    use futures::{Stream, ready};


    pub struct SpectrumGroupingStreamState<C: CentroidLike, D: DeconvolutedCentroidLike, S: SpectrumLike<C, D>, G: SpectrumGrouping<C, D, S>> {
            queue: VecDeque<S>,
            product_mapping: HashMap<String, Vec<S>>,
            generation_tracker: GenerationTracker,
            buffering: usize,
            highest_ms_level: u8,
            generation: usize,
            depth: u32,
            passed_first_ms1: bool,
            pub max_ms1_seeking_depth: u32,
            phantom: PhantomData<S>,
            centroid_type: PhantomData<C>,
            deconvoluted_type: PhantomData<D>,
            grouping_type: PhantomData<G>,
    }

    impl<C: CentroidLike, D: DeconvolutedCentroidLike, S: SpectrumLike<C, D>, G: SpectrumGrouping<C, D, S>> SpectrumGroupingStreamState<C, D, S, G> {
        pub fn new() -> Self {
            Self {
                generation_tracker: GenerationTracker::default(),
                phantom: PhantomData,
                centroid_type: PhantomData,
                deconvoluted_type: PhantomData,
                grouping_type: PhantomData,
                buffering: 3,
                product_mapping: HashMap::new(),
                queue: VecDeque::new(),
                highest_ms_level: 0,
                generation: 0,
                depth: 0,
                max_ms1_seeking_depth: MAX_GROUP_DEPTH,
                passed_first_ms1: false,
            }
        }

        impl_ms_level_switching!();

        fn feed_item(&mut self, spectrum: Option<S>) -> (Option<G>, bool) {
            if let Some(spectrum) = spectrum {
                let level = spectrum.ms_level();
                if level > self.highest_ms_level {
                    self.highest_ms_level = level;
                }
                if level > 1 {
                    self.add_product(spectrum);
                    if self.depth > self.max_ms1_seeking_depth {
                        return (Some(self.deque_group_without_precursor()), true);
                    }
                    else {
                        return (None, true)
                    }
                } else if self.add_precursor(spectrum) {
                    return (self.deque_group(false), true);
                } else {
                    return (None, true);
                }
            } else {
                return match self.queue.len() {
                    d if d > 1 => (self.deque_group(false), true),
                    1 => (self.deque_group(true), true),
                    _ => {
                        if !self.product_mapping.is_empty() {
                            (Some(self.deque_group_without_precursor()), true)
                        } else {
                            (None, false)
                        }
                    }
                };
            }

        }

    }

    pin_project_lite::pin_project! {
        #[must_use = "streams do nothing unless polled"]
        pub struct SpectrumGroupingStream<R: Stream<Item = S>, C: CentroidLike, D: DeconvolutedCentroidLike, S: SpectrumLike<C, D>, G: SpectrumGrouping<C, D, S>> {
            pub state: SpectrumGroupingStreamState<C, D, S, G>,
            #[pin]
            pub source: R,
        }
    }

    impl<R: Stream<Item = S>, C: CentroidLike, D: DeconvolutedCentroidLike, S: SpectrumLike<C, D>, G: SpectrumGrouping<C, D, S>>  SpectrumGroupingStream<R, C, D, S, G> {
        pub fn new(source: R) -> Self {
            Self {
                source,
                state: SpectrumGroupingStreamState::new()
            }
        }
    }

    impl<R: Stream<Item = S>, C: CentroidLike, D: DeconvolutedCentroidLike, S: SpectrumLike<C, D>, G: SpectrumGrouping<C, D, S>> Stream for SpectrumGroupingStream<R, C, D, S, G> {
        type Item = G;

        fn poll_next(self: Pin<&mut Self>, cx: &mut std::task::Context<'_>) -> Poll<Option<Self::Item>> {
            let this = self.project();
            let res = ready!(this.source.poll_next(cx));
            let (res, more) = this.state.feed_item(res);
            if res.is_some() {
                Poll::Ready(res)
            }
            else if more {
                Poll::Pending
            }
            else {
                Poll::Ready(None)
            }
        }
    }


    pub struct IonMobilityFrameGroupingStreamState<
        C: FeatureLike<MZ, IonMobility>,
        D: FeatureLike<Mass, IonMobility> + KnownCharge,
        S: IonMobilityFrameLike<C, D>,
        G: IonMobilityFrameGrouping<C, D, S>,
    > {
        queue: VecDeque<S>,
        product_mapping: HashMap<String, Vec<S>>,
        generation_tracker: GenerationTracker,
        buffering: usize,
        highest_ms_level: u8,
        generation: usize,
        depth: u32,
        passed_first_ms1: bool,
        pub max_ms1_seeking_depth: u32,
        phantom: PhantomData<S>,
        centroid_type: PhantomData<C>,
        deconvoluted_type: PhantomData<D>,
        grouping_type: PhantomData<G>,
    }

    impl<C: FeatureLike<MZ, IonMobility>, D: FeatureLike<Mass, IonMobility> + KnownCharge, S: IonMobilityFrameLike<C, D>, G: IonMobilityFrameGrouping<C, D, S>> IonMobilityFrameGroupingStreamState<C, D, S, G> {
        pub fn new() -> Self {
            Self {
                generation_tracker: GenerationTracker::default(),
                phantom: PhantomData,
                centroid_type: PhantomData,
                deconvoluted_type: PhantomData,
                grouping_type: PhantomData,
                buffering: 3,
                product_mapping: HashMap::new(),
                queue: VecDeque::new(),
                highest_ms_level: 0,
                generation: 0,
                depth: 0,
                max_ms1_seeking_depth: MAX_GROUP_DEPTH,
                passed_first_ms1: false,
            }
        }

        impl_ms_level_switching!();

        fn feed_item(&mut self, spectrum: Option<S>) -> (Option<G>, bool) {
            if let Some(spectrum) = spectrum {
                let level = spectrum.ms_level();
                if level > self.highest_ms_level {
                    self.highest_ms_level = level;
                }
                if level > 1 {
                    self.add_product(spectrum);
                    if self.depth > self.max_ms1_seeking_depth {
                        return (Some(self.deque_group_without_precursor()), true);
                    }
                    else {
                        return (None, true)
                    }
                } else if self.add_precursor(spectrum) {
                    return (self.deque_group(false), true);
                } else {
                    return (None, true);
                }
            } else {
                return match self.queue.len() {
                    d if d > 1 => (self.deque_group(false), true),
                    1 => (self.deque_group(true), true),
                    _ => {
                        if !self.product_mapping.is_empty() {
                            (Some(self.deque_group_without_precursor()), true)
                        } else {
                            (None, false)
                        }
                    }
                };
            }

        }

    }

    pub trait _DeconvFeature : FeatureLike<Mass, IonMobility> + KnownCharge {}
    impl<T: FeatureLike<Mass, IonMobility> + KnownCharge> _DeconvFeature for T {}

    pin_project_lite::pin_project! {
        #[must_use = "streams do nothing unless polled"]
        pub struct IonMobilityFrameGroupingStream<R: Stream<Item = S>, C: FeatureLike<MZ, IonMobility>, D: _DeconvFeature, S: IonMobilityFrameLike<C, D>, G: IonMobilityFrameGrouping<C, D, S>> {
            pub state: IonMobilityFrameGroupingStreamState<C, D, S, G>,
            #[pin]
            pub source: R,
        }
    }

    impl<R: Stream<Item = S>, C: FeatureLike<MZ, IonMobility>, D: _DeconvFeature, S: IonMobilityFrameLike<C, D>, G: IonMobilityFrameGrouping<C, D, S>> IonMobilityFrameGroupingStream<R, C, D, S, G> {
        pub fn new(source: R) -> Self {
            Self {
                source,
                state: IonMobilityFrameGroupingStreamState::new()
            }
        }
    }

    impl<R: Stream<Item = S>, C: FeatureLike<MZ, IonMobility>, D: _DeconvFeature, S: IonMobilityFrameLike<C, D>, G: IonMobilityFrameGrouping<C, D, S>> Stream for IonMobilityFrameGroupingStream<R, C, D, S, G> {
        type Item = G;

        fn poll_next(self: Pin<&mut Self>, cx: &mut std::task::Context<'_>) -> Poll<Option<Self::Item>> {
            let this = self.project();
            let res = ready!(this.source.poll_next(cx));
            let (res, more) = this.state.feed_item(res);
            if res.is_some() {
                Poll::Ready(res)
            }
            else if more {
                Poll::Pending
            }
            else {
                Poll::Ready(None)
            }
        }
    }
}
#[cfg(feature = "async_partial")]
pub use async_impl::{SpectrumGroupingStream, IonMobilityFrameGroupingStream};

#[cfg(test)]
mod test {
    use super::*;

    #[test]
    fn test_group_iter() {
        let group: SpectrumGroup<
            CentroidPeak,
            DeconvolutedPeak,
            MultiLayerSpectrum<CentroidPeak, DeconvolutedPeak>,
        > = SpectrumGroup::default();
        let entries: Vec<_> = group.iter().collect();
        assert_eq!(entries.len(), 0);
    }
}
