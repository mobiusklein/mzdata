pub use mzdata_io_traits::group::{
    IonMobilityFrameGroup, IonMobilityFrameGroupIntoIter, IonMobilityFrameGroupIter,
    IonMobilityFrameGrouping, IonMobilityFrameGroupingIterator, IonMobilityFrameMSEIteratorExt,
    SpectrumGroup, SpectrumGroupIntoIter, SpectrumGroupIter, SpectrumGrouping,
    SpectrumGroupingIterator, SpectrumMSEIteratorExt,
};

#[cfg(feature = "async_partial")]
pub use mzdata_io_traits::group::{IonMobilityFrameGroupingStream, SpectrumGroupingStream};

#[cfg(feature = "mzsignal")]
mod mzsignal_impl {
    use std::sync::Arc;

    use crate::spectrum::bindata::{to_bytes, BuildArrayMapFrom, BuildFromArrayMap};
    use crate::spectrum::{
        ArrayType, BinaryArrayMap, BinaryDataArrayType, DataArray, RefPeakDataLevel,
        SignalContinuity,
    };

    use std::{collections::VecDeque, marker::PhantomData};

    use crate::io::{RandomAccessSpectrumGroupingIterator, SpectrumAccessError};
    use crate::prelude::{MSDataFileMetadata, SpectrumLike};
    use crate::spectrum::MultiLayerSpectrum;

    use super::{SpectrumGroupIter, SpectrumGrouping};

    use log::warn;
    use mzpeaks::{CentroidLike, DeconvolutedCentroidLike, MZLocated, PeakCollection};
    use mzsignal::average::{average_signal, SignalAverager};
    use mzsignal::reprofile::{reprofile, PeakSetReprofiler, PeakShape, PeakShapeModel};
    use mzsignal::{ArrayPair, FittedPeak, MZGrid};

    const FWHM_DEFAULT: f32 = 0.01;

    /// Average a series of [`SpectrumLike`] together. The supplied dx will be used to [`reprofile`]
    /// centroid spectra. The resulting [`ArrayPair`] can be made into a [`BinaryArrayMap`] using
    /// `.into()`. Which in turn can be used to create a new [`MultiLayerSpectrum`] or
    /// [`RawSpectrum`](crate::spectrum::RawSpectrum). Internally it uses [`SpectrumLike::peaks`]
    /// to retrieve the spectrum data. Any deconvoluted spectra will be skipped.
    ///
    /// Note: only available with feature `mzsignal`.
    pub fn average_spectra<
        'lifetime,
        S: SpectrumLike<C, D> + 'lifetime,
        C: CentroidLike,
        D: DeconvolutedCentroidLike,
    >(
        spectra: impl IntoIterator<Item = &'lifetime S>,
        dx: f64,
    ) -> ArrayPair<'static> {
        let mut to_be_reprofiled = Vec::new();
        let mut profiles = Vec::new();

        for spectrum in spectra {
            match (spectrum.signal_continuity(), spectrum.peaks()) {
                (_, RefPeakDataLevel::Missing | RefPeakDataLevel::Deconvoluted(_)) => (),
                (SignalContinuity::Centroid, RefPeakDataLevel::RawData(_))
                | (_, RefPeakDataLevel::Centroid(_)) => {
                    to_be_reprofiled.push(
                        spectrum
                            .peaks()
                            .iter()
                            .map(|p| {
                                let mut f = FittedPeak::from(p.as_centroid());
                                f.full_width_at_half_max = FWHM_DEFAULT;
                                f
                            })
                            .collect::<Vec<_>>(),
                    );
                }
                (_, RefPeakDataLevel::RawData(array_map)) => {
                    let mzs = array_map.mzs().unwrap();
                    let intensities = array_map.intensities().unwrap();
                    profiles.push(ArrayPair::from((mzs, intensities)));
                }
            }
        }

        if !to_be_reprofiled.is_empty() {
            let mz_start = to_be_reprofiled
                .iter()
                .map(|p| p.first().map_or(f64::MAX, |p| p.mz))
                .min_by(f64::total_cmp)
                .unwrap_or_default();
            let mz_end = to_be_reprofiled
                .iter()
                .map(|p| p.last().map_or(f64::MIN, |p| p.mz))
                .max_by(f64::total_cmp)
                .unwrap_or_default();

            let reprofiler = PeakSetReprofiler::new(mz_start, mz_end, dx);

            for peaks in to_be_reprofiled {
                let models: Vec<PeakShapeModel> = peaks.iter().map(|p| p.into()).collect();
                if models.is_empty() {
                    profiles.push(ArrayPair::from((Vec::new(), Vec::new())));
                } else {
                    let arrays = reprofiler.reprofile_from_models(&models);
                    profiles.push(ArrayPair::from((
                        reprofiler.copy_mz_array(),
                        arrays.intensity_array.into_owned(),
                    )))
                }
            }
        }

        average_signal(&profiles, dx)
    }

    /// An easily shared pair of m/z and intensity arrays for use with [`SpectrumAveragingContext`]
    #[derive(Debug, Clone)]
    pub struct ArcArrays {
        pub mz_array: Arc<Vec<f64>>,
        pub intensity_array: Arc<Vec<f32>>,
        pub is_profile: bool,
    }

    impl ArcArrays {
        pub fn new(
            mz_array: Arc<Vec<f64>>,
            intensity_array: Arc<Vec<f32>>,
            is_profile: bool,
        ) -> Self {
            Self {
                mz_array,
                intensity_array,
                is_profile,
            }
        }

        pub fn reprofile_on(
            &self,
            reprofiler: &PeakSetReprofiler,
            fwhm: f32,
        ) -> ArrayPair<'static> {
            let models: Vec<_> = self
                .mz_array
                .iter()
                .zip(self.intensity_array.iter())
                .map(|(mz, inten)| {
                    PeakShapeModel::from_centroid(*mz, *inten, fwhm, PeakShape::Gaussian)
                })
                .collect();
            let profiles = reprofiler.reprofile_from_models(&models).to_owned();
            profiles
        }

        pub fn reprofile_with(mut self, reprofiler: &PeakSetReprofiler, fwhm: f32) -> Self {
            if self.is_profile {
                self
            } else {
                let profiles = self.reprofile_on(reprofiler, fwhm);
                self.mz_array = Arc::new(profiles.mz_array.into());
                self.intensity_array = Arc::new(profiles.intensity_array.into());
                self.is_profile = true;
                self
            }
        }
    }

    /// A wrapper around a [`SpectrumGrouping`] type that carries adjacent MS1 array data
    /// for later averaging.
    ///
    /// Produced by [`DeferredSpectrumAveragingIterator`].
    #[derive(Debug)]
    pub struct SpectrumAveragingContext<
        C: CentroidLike + BuildArrayMapFrom + BuildFromArrayMap,
        D: DeconvolutedCentroidLike + BuildArrayMapFrom + BuildFromArrayMap,
        G: SpectrumGrouping<C, D, MultiLayerSpectrum<C, D>>,
    > {
        pub group: G,
        pub ms1_context: Vec<ArcArrays>,
        _c: PhantomData<C>,
        _d: PhantomData<D>,
    }

    impl<
            C: CentroidLike + BuildArrayMapFrom + BuildFromArrayMap,
            D: DeconvolutedCentroidLike + BuildArrayMapFrom + BuildFromArrayMap,
            G: SpectrumGrouping<C, D, MultiLayerSpectrum<C, D>>,
        > Default for SpectrumAveragingContext<C, D, G>
    {
        fn default() -> Self {
            Self {
                group: Default::default(),
                ms1_context: Default::default(),
                _c: Default::default(),
                _d: Default::default(),
            }
        }
    }

    impl<
            C: CentroidLike + BuildArrayMapFrom + BuildFromArrayMap,
            D: DeconvolutedCentroidLike + BuildArrayMapFrom + BuildFromArrayMap,
            G: SpectrumGrouping<C, D, MultiLayerSpectrum<C, D>>,
        > SpectrumAveragingContext<C, D, G>
    {
        pub fn new(group: G, ms1_context: Vec<ArcArrays>) -> Self {
            Self {
                group,
                ms1_context,
                _c: PhantomData,
                _d: PhantomData,
            }
        }

        pub fn iter(
            &self,
        ) -> SpectrumGroupIter<'_, C, D, MultiLayerSpectrum<C, D>, SpectrumAveragingContext<C, D, G>>
        {
            SpectrumGroupIter::new(self)
        }

        pub fn reprofile_with(mut self, reprofiler: &PeakSetReprofiler, fwhm: f32) -> Self {
            if self.ms1_context.iter().all(|ctx| ctx.is_profile) {
                return self;
            }
            let ms1_context: Vec<_> = self
                .ms1_context
                .into_iter()
                .map(|ctx| ctx.reprofile_with(reprofiler, fwhm))
                .collect();
            self.ms1_context = ms1_context;
            self
        }

        pub fn reprofile_with_average_with(
            self,
            averager: &mut SignalAverager,
            reprofiler: &PeakSetReprofiler,
        ) -> (G, ArrayPair<'static>) {
            averager.array_pairs.clear();

            for arrays in self.ms1_context.iter() {
                if arrays.is_profile {
                    let mp = arrays.mz_array.as_ptr();
                    let ip = arrays.intensity_array.as_ptr();
                    let unsafe_mzs =
                        unsafe { std::slice::from_raw_parts(mp, arrays.mz_array.len()) };
                    let unsafe_intens =
                        unsafe { std::slice::from_raw_parts(ip, arrays.intensity_array.len()) };
                    let pair = ArrayPair::from((unsafe_mzs, unsafe_intens));
                    averager.push(pair);
                } else {
                    let pair = arrays.reprofile_on(reprofiler, 0.01);
                    averager.push(pair);
                }
            }

            let avg_intens = averager.interpolate();
            let mz_grid = averager.mz_grid.clone();

            let pair_avgd = ArrayPair::from((mz_grid, avg_intens));

            averager.array_pairs.clear();
            (self.group, pair_avgd)
        }

        pub fn average_with(self, averager: &mut SignalAverager) -> (G, ArrayPair<'static>) {
            averager.array_pairs.clear();

            for arrays in self.ms1_context.iter() {
                if arrays.is_profile {
                    let mp = arrays.mz_array.as_ptr();
                    let ip = arrays.intensity_array.as_ptr();
                    let unsafe_mzs =
                        unsafe { std::slice::from_raw_parts(mp, arrays.mz_array.len()) };
                    let unsafe_intens =
                        unsafe { std::slice::from_raw_parts(ip, arrays.intensity_array.len()) };
                    let pair = ArrayPair::from((unsafe_mzs, unsafe_intens));
                    averager.push(pair);
                } else {
                    let peaks: Vec<_> = arrays
                        .mz_array
                        .iter()
                        .zip(arrays.intensity_array.iter())
                        .map(|(mz, intensity)| FittedPeak {
                            mz: *mz,
                            intensity: *intensity,
                            full_width_at_half_max: FWHM_DEFAULT,
                            ..Default::default()
                        })
                        .collect();
                    let pair = reprofile(peaks.iter(), averager.dx).to_owned();
                    averager.push(pair);
                }
            }

            let avg_intens = averager.interpolate();
            let mz_grid = averager.mz_grid.clone();

            let pair_avgd = ArrayPair::from((mz_grid, avg_intens));

            averager.array_pairs.clear();
            (self.group, pair_avgd)
        }
    }

    impl<
            C: CentroidLike + BuildArrayMapFrom + BuildFromArrayMap,
            D: DeconvolutedCentroidLike + BuildArrayMapFrom + BuildFromArrayMap,
            G: SpectrumGrouping<C, D, MultiLayerSpectrum<C, D>>,
        > SpectrumGrouping<C, D, MultiLayerSpectrum<C, D>> for SpectrumAveragingContext<C, D, G>
    {
        fn precursor(&self) -> Option<&MultiLayerSpectrum<C, D>> {
            self.group.precursor()
        }

        fn precursor_mut(&mut self) -> Option<&mut MultiLayerSpectrum<C, D>> {
            self.group.precursor_mut()
        }

        fn set_precursor(&mut self, prec: MultiLayerSpectrum<C, D>) {
            self.group.set_precursor(prec);
        }

        fn products(&self) -> &[MultiLayerSpectrum<C, D>] {
            self.group.products()
        }

        fn products_mut(&mut self) -> &mut Vec<MultiLayerSpectrum<C, D>> {
            self.group.products_mut()
        }

        fn into_parts(
            self,
        ) -> (
            Option<MultiLayerSpectrum<C, D>>,
            Vec<MultiLayerSpectrum<C, D>>,
        ) {
            self.group.into_parts()
        }
    }

    /// An iterator over spectrum groups that collates data for signal averaging, but defers the
    /// computation to be done externally.
    ///
    /// For an eager averaging iterator, use [`SpectrumAveragingIterator`].
    pub struct DeferredSpectrumAveragingIterator<
        C: CentroidLike + BuildArrayMapFrom + BuildFromArrayMap,
        D: DeconvolutedCentroidLike + BuildArrayMapFrom + BuildFromArrayMap,
        R: Iterator<Item = G>,
        G: SpectrumGrouping<C, D, MultiLayerSpectrum<C, D>>,
    > {
        source: R,
        averaging_width_index: usize,
        buffer: VecDeque<G>,
        context_buffer: VecDeque<ArcArrays>,
        output_buffer: VecDeque<SpectrumAveragingContext<C, D, G>>,
    }

    /// If the underlying iterator implements [`MSDataFileMetadata`] then [`DeferredSpectrumAveragingIterator`] will
    /// forward that implementation, assuming it is available.
    impl<
            C: CentroidLike + BuildArrayMapFrom + BuildFromArrayMap,
            D: DeconvolutedCentroidLike + BuildArrayMapFrom + BuildFromArrayMap,
            R: Iterator<Item = G>,
            G: SpectrumGrouping<C, D, MultiLayerSpectrum<C, D>>,
        > MSDataFileMetadata for DeferredSpectrumAveragingIterator<C, D, R, G>
    where
        R: MSDataFileMetadata,
    {
        crate::delegate_impl_metadata_trait!(source);
    }

    impl<
            C: CentroidLike + BuildArrayMapFrom + BuildFromArrayMap,
            D: DeconvolutedCentroidLike + BuildArrayMapFrom + BuildFromArrayMap,
            R: Iterator<Item = G>,
            G: SpectrumGrouping<C, D, MultiLayerSpectrum<C, D>>,
        > Iterator for DeferredSpectrumAveragingIterator<C, D, R, G>
    {
        type Item = SpectrumAveragingContext<C, D, G>;

        fn next(&mut self) -> Option<Self::Item> {
            self.next_group()
        }
    }

    impl<
            C: CentroidLike + BuildArrayMapFrom + BuildFromArrayMap,
            D: DeconvolutedCentroidLike + BuildArrayMapFrom + BuildFromArrayMap,
            R: Iterator<Item = G>,
            G: SpectrumGrouping<C, D, MultiLayerSpectrum<C, D>>,
        > DeferredSpectrumAveragingIterator<C, D, R, G>
    {
        pub fn new(source: R, averaging_width_index: usize) -> Self {
            let mut inst = Self {
                source,
                averaging_width_index,
                buffer: VecDeque::with_capacity(averaging_width_index * 2 + 1),
                context_buffer: VecDeque::with_capacity(averaging_width_index * 2 + 1),
                output_buffer: VecDeque::with_capacity(averaging_width_index * 2 + 1),
            };
            inst.initial_feed();
            inst
        }

        fn reset_buffers(&mut self) {
            self.buffer.clear();
            self.context_buffer.clear();
            self.output_buffer.clear();
            self.initial_feed();
        }

        pub fn into_inner(self) -> R {
            self.source
        }

        pub fn get_ref(&self) -> &R {
            &self.source
        }

        const fn half_capacity(&self) -> usize {
            self.averaging_width_index + 1
        }

        const fn capacity(&self) -> usize {
            self.averaging_width_index * 2 + 1
        }

        fn copy_out_arrays(&self, group: &G) -> Option<ArcArrays> {
            group.precursor().and_then(|scan| {
                if scan.signal_continuity() == SignalContinuity::Profile {
                    if let Some(array_map) = scan.raw_arrays() {
                        let mz = array_map.mzs().unwrap().to_vec();
                        let inten = array_map.intensities().unwrap().to_vec();
                        let mz_a = Arc::new(mz);
                        let inten_a = Arc::new(inten);
                        Some(ArcArrays::new(mz_a, inten_a, true))
                    } else {
                        warn!("{} did not have raw data arrays", scan.id());
                        None
                    }
                } else if let Some(peaks) = &scan.peaks {
                    let mut mz = Vec::with_capacity(peaks.len());
                    let mut inten = Vec::with_capacity(peaks.len());
                    for p in peaks {
                        mz.push(p.mz());
                        inten.push(p.intensity());
                    }
                    let mz_a = Arc::new(mz);
                    let inten_a = Arc::new(inten);
                    Some(ArcArrays::new(mz_a, inten_a, false))
                } else if let Some(array_map) = scan.raw_arrays() {
                    let mz = array_map.mzs().unwrap().to_vec();
                    let inten = array_map.intensities().unwrap().to_vec();
                    let mz_a = Arc::new(mz);
                    let inten_a = Arc::new(inten);
                    Some(ArcArrays::new(mz_a, inten_a, false))
                } else {
                    warn!("{} did not have raw data arrays", scan.id());
                    None
                }
            })
        }

        /// Populate the context tracking buffers and pre-fill the output queue
        /// with the first productions
        fn initial_feed(&mut self) {
            for _ in 0..self.capacity() {
                let group_opt = self.source.next();
                self.buffer.extend(group_opt.into_iter());
            }
            let mut arrays = VecDeque::with_capacity(self.capacity());
            self.buffer.iter().for_each(|group| {
                if let Some(pair) = self.copy_out_arrays(group) {
                    arrays.push_back(pair)
                }
            });

            for _ in 0..self.half_capacity() {
                if let Some(pair) = arrays.pop_front() {
                    self.context_buffer.push_back(pair);
                }
            }
            let next_group = self._next_group_no_pop();
            self.output_buffer.extend(next_group);
            for _ in 0..self.averaging_width_index {
                if let Some(pair) = arrays.pop_front() {
                    self.context_buffer.push_back(pair);
                    let next_group = self._next_group_no_pop();
                    self.output_buffer.extend(next_group);
                }
            }
        }

        fn _next_group_no_pop(&mut self) -> Option<SpectrumAveragingContext<C, D, G>> {
            let ms1_context = self.process_block();
            self.buffer
                .pop_front()
                .map(|group| SpectrumAveragingContext::new(group, ms1_context))
        }

        fn update_group(&mut self) -> Option<SpectrumAveragingContext<C, D, G>> {
            let result = self._next_group_no_pop();
            if let Some(group) = self.source.next() {
                self.context_buffer.pop_front();
                if let Some(pair) = self.copy_out_arrays(&group) {
                    self.context_buffer.push_back(pair);
                }
                self.buffer.push_back(group);
            }
            result
        }

        fn process_block(&self) -> Vec<ArcArrays> {
            self.context_buffer.iter().cloned().collect()
        }

        fn next_group(&mut self) -> Option<SpectrumAveragingContext<C, D, G>> {
            if let Some(group) = self.output_buffer.pop_front() {
                Some(group)
            } else {
                self.update_group()
            }
        }
    }

    /// Wrap a `[SpectrumGroupingIterator]` to average MS1 spectra over, as the iterator is
    /// consumed.
    ///
    /// If any centroid spectra are included in the averaging, they will be transformed into
    /// profile spectra using [`PeakSetReprofiler`]
    pub struct SpectrumAveragingIterator<
        'lifespan,
        C: CentroidLike + BuildArrayMapFrom + BuildFromArrayMap,
        D: DeconvolutedCentroidLike + BuildArrayMapFrom + BuildFromArrayMap,
        G: SpectrumGrouping<C, D, MultiLayerSpectrum<C, D>>,
        R: Iterator<Item = G>,
    > {
        source: R,
        averaging_width_index: usize,
        buffer: VecDeque<G>,
        output_buffer: VecDeque<G>,
        averager: SignalAverager<'lifespan>,
        reprofiler: PeakSetReprofiler,
        _c: PhantomData<C>,
        _d: PhantomData<D>,
    }

    /// If the underlying iterator implements [`MSDataFileMetadata`] then [`SpectrumAveragingIterator`] will
    /// forward that implementation, assuming it is available.
    impl<
            C: CentroidLike + BuildArrayMapFrom + BuildFromArrayMap,
            D: DeconvolutedCentroidLike + BuildArrayMapFrom + BuildFromArrayMap,
            G: SpectrumGrouping<C, D, MultiLayerSpectrum<C, D>>,
            R: Iterator<Item = G>,
        > MSDataFileMetadata for SpectrumAveragingIterator<'_, C, D, G, R>
    where
        R: MSDataFileMetadata,
    {
        crate::delegate_impl_metadata_trait!(source);
    }

    impl<
            C: CentroidLike + BuildArrayMapFrom + BuildFromArrayMap,
            D: DeconvolutedCentroidLike + BuildArrayMapFrom + BuildFromArrayMap,
            G: SpectrumGrouping<C, D, MultiLayerSpectrum<C, D>>,
            R: Iterator<Item = G>,
        > SpectrumAveragingIterator<'_, C, D, G, R>
    {
        pub fn new(
            source: R,
            averaging_width_index: usize,
            mz_start: f64,
            mz_end: f64,
            dx: f64,
        ) -> Self {
            let mut inst = Self {
                source,
                averaging_width_index,
                buffer: VecDeque::with_capacity(averaging_width_index * 2 + 1),
                output_buffer: VecDeque::with_capacity(averaging_width_index * 2 + 1),
                averager: SignalAverager::new(mz_start, mz_end, dx),
                reprofiler: PeakSetReprofiler::new(mz_start, mz_end, dx),
                _c: PhantomData,
                _d: PhantomData,
            };
            inst.initial_feed();
            inst
        }

        fn reset_buffers(&mut self) {
            self.buffer.clear();
            self.output_buffer.clear();
            self.initial_feed();
        }

        pub fn into_inner(self) -> R {
            self.source
        }

        pub const fn get_ref(&self) -> &R {
            &self.source
        }

        const fn half_capacity(&self) -> usize {
            self.averaging_width_index + 1
        }

        const fn capacity(&self) -> usize {
            self.averaging_width_index * 2 + 1
        }

        fn copy_out_arrays(&self, group: &G) -> Option<ArrayPair<'static>> {
            group.precursor().and_then(|scan| {
                if scan.signal_continuity() == SignalContinuity::Profile {
                    if let Some(array_map) = scan.raw_arrays() {
                        let mz = array_map.mzs().unwrap().to_vec();
                        let inten = array_map.intensities().unwrap().to_vec();
                        Some(ArrayPair::from((mz, inten)))
                    } else {
                        warn!("{} did not have raw data arrays", scan.id());
                        None
                    }
                } else if let Some(peaks) = scan.peaks.as_ref() {
                    let fpeaks: Vec<_> = peaks
                        .iter()
                        .map(|p| {
                            let mut fp = FittedPeak::from(p.as_centroid());
                            fp.full_width_at_half_max = FWHM_DEFAULT;
                            PeakShapeModel {
                                peak: fp,
                                shape: PeakShape::Gaussian,
                            }
                        })
                        .collect();
                    let signal = self.reprofiler.reprofile(&fpeaks);
                    Some(ArrayPair::from((
                        signal.mz_array.to_vec(),
                        signal.intensity_array.to_vec(),
                    )))
                } else {
                    warn!(
                        "{} was not in profile mode but no centroids found",
                        scan.id()
                    );
                    None
                }
            })
        }

        /// Populate the context tracking buffers and pre-fill the output queue
        /// with the first productions
        fn initial_feed(&mut self) {
            for _ in 0..self.capacity() {
                let group_opt = self.source.next();
                self.buffer.extend(group_opt.into_iter());
            }
            let mut arrays = VecDeque::with_capacity(self.capacity());
            self.buffer.iter().for_each(|group| {
                if let Some(pair) = self.copy_out_arrays(group) {
                    arrays.push_back(pair)
                }
            });

            for _ in 0..self.half_capacity() {
                if let Some(pair) = arrays.pop_front() {
                    self.averager.push(pair);
                }
            }
            let next_group = self._next_group_no_pop();
            self.output_buffer.extend(next_group);
            for _ in 0..self.averaging_width_index {
                if let Some(pair) = arrays.pop_front() {
                    self.averager.push(pair);
                    let next_group = self._next_group_no_pop();
                    self.output_buffer.extend(next_group);
                }
            }
        }

        fn _next_group_no_pop(&mut self) -> Option<G> {
            let array_map = self.average_spectra();
            if let Some(mut group) = self.buffer.pop_front() {
                if let Some(precursor) = group.precursor_mut() {
                    precursor.arrays = Some(array_map);
                }
                Some(group)
            } else {
                None
            }
        }

        fn update_group(&mut self) -> Option<G> {
            let result = self._next_group_no_pop();
            if let Some(group) = self.source.next() {
                self.averager.pop();
                if let Some(pair) = self.copy_out_arrays(&group) {
                    self.averager.push(pair);
                }
                self.buffer.push_back(group);
            }
            result
        }

        fn average_spectra(&self) -> BinaryArrayMap {
            let first_intensity = self.averager.interpolate();
            let first_mz = self.averager.mz_grid.as_slice();

            let mz_array = DataArray::wrap(
                &ArrayType::MZArray,
                BinaryDataArrayType::Float64,
                to_bytes(first_mz),
            );
            let intensity_array = DataArray::wrap(
                &ArrayType::IntensityArray,
                BinaryDataArrayType::Float32,
                to_bytes(&first_intensity),
            );

            let mut array_map = BinaryArrayMap::new();
            array_map.add(mz_array);
            array_map.add(intensity_array);
            array_map
        }

        fn next_group(&mut self) -> Option<G> {
            if let Some(group) = self.output_buffer.pop_front() {
                Some(group)
            } else {
                self.update_group()
            }
        }
    }

    impl<
            C: CentroidLike + BuildArrayMapFrom + BuildFromArrayMap,
            D: DeconvolutedCentroidLike + BuildArrayMapFrom + BuildFromArrayMap,
            G: SpectrumGrouping<C, D, MultiLayerSpectrum<C, D>>,
            R: Iterator<Item = G>,
        > Iterator for SpectrumAveragingIterator<'_, C, D, G, R>
    {
        type Item = G;

        fn next(&mut self) -> Option<Self::Item> {
            self.next_group()
        }
    }

    impl<
            C: CentroidLike + BuildArrayMapFrom + BuildFromArrayMap,
            D: DeconvolutedCentroidLike + BuildArrayMapFrom + BuildFromArrayMap,
            G: SpectrumGrouping<C, D, MultiLayerSpectrum<C, D>>,
            R: RandomAccessSpectrumGroupingIterator<C, D, MultiLayerSpectrum<C, D>, G>,
        > RandomAccessSpectrumGroupingIterator<C, D, MultiLayerSpectrum<C, D>, G>
        for SpectrumAveragingIterator<'_, C, D, G, R>
    {
        fn reset_state(&mut self) {
            self.source.reset_state();
            self.reset_buffers()
        }

        fn start_from_id(&mut self, id: &str) -> Result<&mut Self, SpectrumAccessError> {
            match self.source.start_from_id(id) {
                Ok(_) => {
                    self.reset_state();
                    Ok(self)
                }
                Err(err) => Err(err),
            }
        }

        fn start_from_index(&mut self, index: usize) -> Result<&mut Self, SpectrumAccessError> {
            match self.source.start_from_index(index) {
                Ok(_) => {
                    self.reset_state();
                    Ok(self)
                }
                Err(err) => Err(err),
            }
        }

        fn start_from_time(&mut self, time: f64) -> Result<&mut Self, SpectrumAccessError> {
            match self.source.start_from_time(time) {
                Ok(_) => {
                    self.reset_state();
                    Ok(self)
                }
                Err(err) => Err(err),
            }
        }
    }

    impl<
            C: CentroidLike + BuildArrayMapFrom + BuildFromArrayMap,
            D: DeconvolutedCentroidLike + BuildArrayMapFrom + BuildFromArrayMap,
            R: RandomAccessSpectrumGroupingIterator<C, D, MultiLayerSpectrum<C, D>, G>,
            G: SpectrumGrouping<C, D, MultiLayerSpectrum<C, D>>,
        >
        RandomAccessSpectrumGroupingIterator<
            C,
            D,
            MultiLayerSpectrum<C, D>,
            SpectrumAveragingContext<C, D, G>,
        > for DeferredSpectrumAveragingIterator<C, D, R, G>
    {
        fn start_from_id(&mut self, id: &str) -> Result<&mut Self, SpectrumAccessError> {
            match self.source.start_from_id(id) {
                Ok(_) => {
                    self.reset_state();
                    Ok(self)
                }
                Err(err) => Err(err),
            }
        }

        fn start_from_index(&mut self, index: usize) -> Result<&mut Self, SpectrumAccessError> {
            match self.source.start_from_index(index) {
                Ok(_) => {
                    self.reset_state();
                    Ok(self)
                }
                Err(err) => Err(err),
            }
        }

        fn start_from_time(&mut self, time: f64) -> Result<&mut Self, SpectrumAccessError> {
            match self.source.start_from_time(time) {
                Ok(_) => {
                    self.reset_state();
                    Ok(self)
                }
                Err(err) => Err(err),
            }
        }

        fn reset_state(&mut self) {
            self.source.reset_state();
            self.reset_buffers();
        }
    }

    /// Adds signal averaging to an [`Iterator`] that produces [`SpectrumGrouping`] implementations
    /// of the appropriate type.
    pub trait SpectrumGroupAveraging<
        'lifespan,
        C: CentroidLike + BuildArrayMapFrom + BuildFromArrayMap,
        D: DeconvolutedCentroidLike + BuildArrayMapFrom + BuildFromArrayMap,
        G: SpectrumGrouping<C, D, MultiLayerSpectrum<C, D>>,
    >: Iterator<Item = G> + Sized
    {
        /// Average MS1 spectra across [`SpectrumGrouping`](crate::io::traits::SpectrumGrouping) from this iterator
        ///
        /// # Arguments
        ///
        /// * `averaging_width_index` - The number of groups before and after the current group to average MS1 scans across
        /// * `mz_start` - The minimum m/z to average from
        /// * `mz_end` - The maximum m/z to average up to
        /// * `dx` - The m/z spacing in the averaged spectra
        ///
        fn averaging(
            self,
            averaging_width_index: usize,
            mz_start: f64,
            mz_end: f64,
            dx: f64,
        ) -> SpectrumAveragingIterator<'lifespan, C, D, G, Self> {
            SpectrumAveragingIterator::new(self, averaging_width_index, mz_start, mz_end, dx)
        }

        /// Create an iterator that defers averaging MS1 spectra across [`SpectrumGrouping`](crate::io::traits::SpectrumGrouping)
        /// to a future point by separately returning the machinery for consuming the prepared data, i.e. on another thread.
        ///
        /// # Arguments
        ///
        /// * `averaging_width_index` - The number of groups before and after the current group to average MS1 scans across
        /// * `mz_start` - The minimum m/z to average from
        /// * `mz_end` - The maximum m/z to average up to
        /// * `dx` - The m/z spacing in the averaged spectra
        ///
        fn averaging_deferred(
            self,
            averaging_width_index: usize,
            mz_start: f64,
            mz_end: f64,
            dx: f64,
        ) -> (
            DeferredSpectrumAveragingIterator<C, D, Self, G>,
            SignalAverager<'lifespan>,
            PeakSetReprofiler,
        ) {
            let iter = DeferredSpectrumAveragingIterator::new(self, averaging_width_index);
            let averager = SignalAverager::new(mz_start, mz_end, dx);
            let reprofiler = PeakSetReprofiler::new(mz_start, mz_end, dx);
            (iter, averager, reprofiler)
        }
    }

    impl<
            T,
            C: CentroidLike + BuildArrayMapFrom + BuildFromArrayMap,
            D: DeconvolutedCentroidLike + BuildArrayMapFrom + BuildFromArrayMap,
            G: SpectrumGrouping<C, D, MultiLayerSpectrum<C, D>>,
        > SpectrumGroupAveraging<'_, C, D, G> for T
    where
        T: Iterator<Item = G>,
    {
    }
}

#[cfg(feature = "mzsignal")]
pub use mzsignal_impl::{
    average_spectra, DeferredSpectrumAveragingIterator, SpectrumAveragingIterator,
    SpectrumGroupAveraging,
};

#[cfg(feature = "mzml")]
#[cfg(test)]
mod test {
    #[cfg(feature = "mzsignal")]
    use super::average_spectra;
    #[allow(unused)]
    use mzpeaks::{CentroidPeak, DeconvolutedPeak};
    #[allow(unused)]
    use crate::{prelude::*, spectrum::SignalContinuity, MzMLReader, RawSpectrum};

    #[cfg(feature = "mzsignal")]
    #[test]
    fn test_average_single() {
        let mut reader = MzMLReader::open_path("./test/data/three_test_scans.mzML")
            .expect("Failed to open test file");
        reader.reset();
        let mut scan = reader.next().expect("Failed to read spectrum");
        scan.pick_peaks(1.0).unwrap();

        let scan = scan.into_centroid().unwrap();
        assert_eq!(scan.signal_continuity(), SignalContinuity::Centroid);

        let signal = average_spectra([&scan], 0.001);
        let mut spec = RawSpectrum::new(scan.description().clone(), signal.into());
        spec.description.signal_continuity = SignalContinuity::Profile;
        let tic = SpectrumLike::<CentroidPeak, DeconvolutedPeak>::peaks(&spec).tic();
        assert!(!tic.is_nan());
        assert!(tic > 0.0);
    }

    #[test]
    fn test_mse_iter() -> std::io::Result<()> {
        let reader = crate::MZReader::open_gzipped_read_seek(std::fs::File::open(
            "./test/data/5B8egg_500ng_30V450ms18msReal_Ramp3_01.mzML.gz",
        )?)?;

        let mut iter = reader.into_mse_iterator(1.into(), Default::default());
        let bat = iter.next().unwrap();
        assert!(bat.precursor().is_some());
        assert_eq!(bat.products().len(), 1);

        Ok(())
    }
}
