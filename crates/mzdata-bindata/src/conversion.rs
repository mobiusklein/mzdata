use std::{convert::TryInto, marker::PhantomData, mem};

use mzpeaks::{
    CentroidLike, CentroidPeak, CoordinateLike, DeconvolutedPeak, DeconvolutedPeakSet, IonMobility,
    MZ, MZPeakSetType, Mass, PeakSet,
    feature::{ChargedFeature, Feature},
    peak::{IonMobilityAwareCentroidPeak, IonMobilityAwareDeconvolutedPeak},
    prelude::*,
};

use mzdata_param::Unit;

use crate::utils::{mass_charge_ratio, neutral_mass};

use super::{
    BinaryArrayMap3D, ByteArrayView,
    array::DataArray,
    encodings::{ArrayRetrievalError, ArrayType, BinaryDataArrayType},
    map::BinaryArrayMap,
};

impl From<&PeakSet> for BinaryArrayMap {
    fn from(peaks: &PeakSet) -> BinaryArrayMap {
        let mut arrays = BinaryArrayMap::new();

        let mut mz_array = DataArray::from_name_type_size(
            &ArrayType::MZArray,
            BinaryDataArrayType::Float64,
            peaks.len() * BinaryDataArrayType::Float64.size_of(),
        );

        let mut intensity_array = DataArray::from_name_type_size(
            &ArrayType::IntensityArray,
            BinaryDataArrayType::Float32,
            peaks.len() * BinaryDataArrayType::Float32.size_of(),
        );

        for p in peaks.iter() {
            let mz: f64 = p.coordinate();
            let inten: f32 = p.intensity();

            let raw_bytes: [u8; mem::size_of::<f64>()] = mz.to_le_bytes();
            mz_array.data.extend(raw_bytes);

            let raw_bytes: [u8; mem::size_of::<f32>()] = inten.to_le_bytes();
            intensity_array.data.extend(raw_bytes);
        }

        arrays.add(mz_array);
        arrays.add(intensity_array);
        arrays
    }
}

impl<C: CentroidLike + From<CentroidPeak>> From<BinaryArrayMap> for MZPeakSetType<C> {
    fn from(arrays: BinaryArrayMap) -> MZPeakSetType<C> {
        (&arrays).into()
    }
}

impl<C: CentroidLike + From<CentroidPeak>> From<&BinaryArrayMap> for MZPeakSetType<C> {
    fn from(arrays: &BinaryArrayMap) -> MZPeakSetType<C> {
        let mz_array = arrays.mzs().unwrap();
        let intensity_array = arrays.intensities().unwrap();
        let mut peaks = Vec::with_capacity(mz_array.len());

        for (i, (mz, intensity)) in mz_array.iter().zip(intensity_array.iter()).enumerate() {
            peaks.push(
                CentroidPeak {
                    mz: *mz,
                    intensity: *intensity,
                    index: i as u32,
                }
                .into(),
            )
        }
        MZPeakSetType::<C>::new(peaks)
    }
}

impl From<&BinaryArrayMap> for DeconvolutedPeakSet {
    fn from(arrays: &BinaryArrayMap) -> DeconvolutedPeakSet {
        let mz_array = arrays.mzs().unwrap();
        let intensity_array = arrays.intensities().unwrap();
        let charge_array = arrays
            .charges()
            .expect("Charge state array is required for deconvoluted peaks");
        let mut peaks = Vec::with_capacity(mz_array.len());
        for (i, ((mz, intensity), charge)) in mz_array
            .iter()
            .zip(intensity_array.iter())
            .zip(charge_array.iter())
            .enumerate()
        {
            peaks.push(DeconvolutedPeak {
                neutral_mass: neutral_mass(*mz, *charge),
                intensity: *intensity,
                charge: *charge,
                index: i as u32,
            })
        }

        DeconvolutedPeakSet::new(peaks)
    }
}

impl From<&DeconvolutedPeakSet> for BinaryArrayMap {
    fn from(peaks: &DeconvolutedPeakSet) -> BinaryArrayMap {
        let mut arrays = BinaryArrayMap::new();

        let mut mz_array = DataArray::from_name_type_size(
            &ArrayType::MZArray,
            BinaryDataArrayType::Float64,
            peaks.len() * BinaryDataArrayType::Float64.size_of(),
        );

        let mut intensity_array = DataArray::from_name_type_size(
            &ArrayType::IntensityArray,
            BinaryDataArrayType::Float32,
            peaks.len() * BinaryDataArrayType::Float32.size_of(),
        );

        let mut charge_array = DataArray::from_name_type_size(
            &ArrayType::ChargeArray,
            BinaryDataArrayType::Int32,
            peaks.len() * BinaryDataArrayType::Int32.size_of(),
        );

        for p in peaks.iter() {
            let mz: f64 = p.mz();
            let inten: f32 = p.intensity();
            let charge = p.charge();

            let raw_bytes: [u8; mem::size_of::<f64>()] = mz.to_le_bytes();
            mz_array.data.extend_from_slice(&raw_bytes);

            let raw_bytes: [u8; mem::size_of::<f32>()] = inten.to_le_bytes();
            intensity_array.data.extend_from_slice(&raw_bytes);

            let raw_bytes: [u8; mem::size_of::<i32>()] = charge.to_le_bytes();
            charge_array.data.extend_from_slice(&raw_bytes);
        }

        arrays.add(mz_array);
        arrays.add(intensity_array);
        arrays.add(charge_array);
        arrays
    }
}

/// Whether or not sufficient arrays are available in a [`BinaryArrayMap`] to
/// construct a peak list using [`BuildFromArrayMap`] or [`BuildFromArrayMap3D`]
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum ArraysAvailable {
    /// The required arrays were not listed, so cannot say yes or no
    Unknown,
    /// All the required arrays are present
    Ok,
    /// The list off arrays that are missing
    MissingArrays(Vec<ArrayType>),
}

impl ArraysAvailable {
    pub const fn is_ok(&self) -> bool {
        matches!(self, Self::Ok)
    }
}

/// Represent an [`ArrayType`] or a class of them that may be required to build a [`BinaryArrayMap`]
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub enum ArraySpecification {
    /// A specific [`ArrayType`]
    ArrayType(ArrayType),
    /// One of any of the a list of [`ArrayType`]
    AnyOfArrayTypes(Vec<ArrayType>),
    /// Any [`ArrayType`] as long as [`ArrayType::is_ion_mobility`] is `true`
    AnyIonMobility,
}

impl From<Vec<ArrayType>> for ArraySpecification {
    fn from(v: Vec<ArrayType>) -> Self {
        Self::AnyOfArrayTypes(v)
    }
}

impl From<ArrayType> for ArraySpecification {
    fn from(v: ArrayType) -> Self {
        Self::ArrayType(v)
    }
}

impl ArraySpecification {
    pub fn extract<'a>(&self, arrays: &'a BinaryArrayMap) -> Option<&'a DataArray> {
        match self {
            ArraySpecification::ArrayType(array_type) => arrays.get(array_type),
            ArraySpecification::AnyOfArrayTypes(array_types) => {
                array_types.iter().find_map(|v| arrays.get(v))
            }
            ArraySpecification::AnyIonMobility => arrays
                .iter()
                .find_map(|(_, v)| v.name.is_ion_mobility().then_some(v)),
        }
    }
}

/// A trait for reconstructing a `Vec` of peaks or features from a [`BinaryArrayMap`].
///
/// This is the inverse of [`BuildArrayMapFrom`].
///
/// # Examples
/// ```
/// use mzpeaks::CentroidPeak;
/// use mzdata_bindata::{ArraysAvailable, BinaryArrayMap, BuildFromArrayMap};
///
/// let empty = BinaryArrayMap::new();
/// assert!(matches!(
///     CentroidPeak::has_arrays_for(&empty),
///     ArraysAvailable::MissingArrays(_)
/// ));
/// ```
pub trait BuildFromArrayMap: Sized {
    /// The arrays that are *required* to reconstruct this type
    ///
    /// The default implementation returns `None`.
    fn arrays_required() -> Option<Vec<ArrayType>> {
        None
    }

    /// A version of [`Self::arrays_required`] that uses [`ArraySpecification`]
    fn array_specifications() -> Option<Vec<ArraySpecification>> {
        Self::arrays_required().map(|arrays| arrays.into_iter().map(|v| v.into()).collect())
    }

    /// Try to build a [`Vec`] of [`Self`] from a [`BinaryArrayMap`].
    ///
    /// If arrays are absent or malformed, returns [`ArrayRetrievalError`]
    fn try_from_arrays(arrays: &BinaryArrayMap) -> Result<Vec<Self>, ArrayRetrievalError>;

    /// A shortcut form of [`Self::try_from_arrays`] that panics if it fails
    fn from_arrays(arrays: &BinaryArrayMap) -> Vec<Self> {
        Self::try_from_arrays(arrays).unwrap()
    }

    /// A pre-emptive check for the presence of the required arrays.
    fn has_arrays_for(arrays: &BinaryArrayMap) -> ArraysAvailable {
        if let Some(arrays_required) = Self::arrays_required() {
            let missing: Vec<_> = arrays_required
                .into_iter()
                .filter(|array_type| !arrays.has_array(array_type))
                .collect();
            if !missing.is_empty() {
                ArraysAvailable::MissingArrays(missing)
            } else {
                ArraysAvailable::Ok
            }
        } else {
            ArraysAvailable::Unknown
        }
    }
}

/// A trait for converting a slice of peaks or features into a [`BinaryArrayMap`].
///
/// This is the inverse of [`BuildFromArrayMap`].
///
/// # Examples
/// ```
/// use mzpeaks::CentroidPeak;
/// use mzdata_bindata::{ArrayType, BuildArrayMapFrom, BuildFromArrayMap};
///
/// let peaks = vec![
///     CentroidPeak::new(500.0, 1200.0, 0),
///     CentroidPeak::new(750.5, 800.0, 1),
/// ];
///
/// let arrays = CentroidPeak::as_arrays(&peaks);
/// assert!(arrays.has_array(&ArrayType::MZArray));
/// assert!(arrays.has_array(&ArrayType::IntensityArray));
///
/// let roundtripped = CentroidPeak::try_from_arrays(&arrays).unwrap();
/// assert_eq!(roundtripped.len(), 2);
/// assert_eq!(roundtripped[0].mz, 500.0);
/// ```
pub trait BuildArrayMapFrom: Sized {
    /// The [`ArrayType`] produced by this peak type when converted.
    ///
    /// The default implementation returns `None`.
    fn arrays_included(&self) -> Option<Vec<ArrayType>> {
        None
    }

    /// Serialize a slice of [`Self`] into a [`BinaryArrayMap`].
    ///
    /// This assumes that the operation cannot fail as all the data
    /// is available in memory already.
    fn as_arrays(source: &[Self]) -> BinaryArrayMap;
}

/// An extension of [`BuildArrayMapFrom`] that produces [`BinaryArrayMap3D`]
/// instead.
///
/// It is intended for use with ion mobility frames like [`MultiLayerIonMobilityFrame`](mzdata::MultiLayerIonMobilityFrame)
/// and feature types like [`Feature`](mzpeaks::feature::Feature).
pub trait BuildArrayMap3DFrom: BuildArrayMapFrom {
    /// Serialize a slice of [`Self`] into a [`BinaryArrayMap3D`].
    ///
    /// The default implementation just calls [`BuildArrayMapFrom::as_arrays`] and
    /// then reshapes them into a [`BinaryArrayMap3D`]. This leverages the requirement
    /// that a flat [`BinaryArrayMap`] can already be built from the same type, but may
    /// be more expensive than expected because it then makes copies of all of the data
    /// to re-arrange in a 3D layout.
    ///
    /// # Panics
    /// The default implementation panics if the intermediate [`BinaryArrayMap`] cannot
    /// actually be converted into a [`BinaryArrayMap3D`]
    fn as_arrays_3d(source: &[Self]) -> BinaryArrayMap3D {
        BuildArrayMapFrom::as_arrays(source).try_into().unwrap()
    }
}

/// An extension of [`BuildFromArrayMap`] that consumes [`BinaryArray3D`]
/// to build a [`Vec`] of [`Self`].
///
/// It is intended for use with ion mobility frames like [`MultiLayerIonMobilityFrame`](mzdata::MultiLayerIonMobilityFrame)
/// and feature types like [`Feature`](mzpeaks::feature::Feature).
pub trait BuildFromArrayMap3D: BuildFromArrayMap {
    /// Try to consume a [`BinaryArrayMap3D`] to build a `Vec` of [`Self`].
    ///
    /// The default implementation calls [`BinaryArrayMap3D::unstack`] and tries
    /// to use [`BuildFromArrayMap::try_from_arrays`]. A direct implementation
    /// would be much more efficient.
    fn try_from_arrays_3d(arrays: &BinaryArrayMap3D) -> Result<Vec<Self>, ArrayRetrievalError> {
        BuildFromArrayMap::try_from_arrays(&arrays.unstack()?)
    }

    /// A shortcut form of [`Self::try_from_arrays_3d`] that panics if it fails
    fn from_arrays_3d(arrays: &BinaryArrayMap3D) -> Vec<Self> {
        Self::try_from_arrays_3d(arrays).unwrap()
    }

    /// A pre-emptive check for the presence of the required arrays, particularly
    /// across all ion mobility points.
    ///
    /// Ion mobility arrays are not required to be present in each layer since the
    /// ion mobility dimension is stored separately.
    ///
    /// Returns [`ArraysAvailable::Ok`] if any non-empty layer has all of the required
    /// arrays. Otherwise, returns [`ArraysAvailable::MissingArrays`] listing every
    /// required array that is absent from at least one non-empty layer, in the order
    /// given by [`BuildFromArrayMap::arrays_required`]. If there are no non-empty layers,
    /// all required arrays are listed.
    fn has_arrays_3d_for(arrays: &BinaryArrayMap3D) -> ArraysAvailable {
        if let Some(arrays_required) = Self::arrays_required() {
            let arrays_required: Vec<_> = arrays_required
                .into_iter()
                .filter(|a| !a.is_ion_mobility())
                .collect();
            let mut missing_from_any_layer = vec![false; arrays_required.len()];
            let mut saw_layer = false;
            for (_, arr) in arrays.iter() {
                if arr.is_empty() {
                    continue;
                }
                saw_layer = true;
                let mut layer_complete = true;
                for (array_type, missing) in arrays_required
                    .iter()
                    .zip(missing_from_any_layer.iter_mut())
                {
                    if !arr.has_array(array_type) {
                        *missing = true;
                        layer_complete = false;
                    }
                }
                if layer_complete {
                    return ArraysAvailable::Ok;
                }
            }
            if !saw_layer {
                return ArraysAvailable::MissingArrays(arrays_required);
            }
            ArraysAvailable::MissingArrays(
                arrays_required
                    .into_iter()
                    .zip(missing_from_any_layer)
                    .filter_map(|(array_type, missing)| missing.then_some(array_type))
                    .collect(),
            )
        } else {
            ArraysAvailable::Unknown
        }
    }
}

// Basic peaks

/// The basic [`CentroidPeak`] implements [`BuildArrayMapFrom`]
impl BuildArrayMapFrom for CentroidPeak {
    /// [`CentroidPeak`] produces [`ArrayType::MZArray`] and [`ArrayType::IntensityArray`]
    fn arrays_included(&self) -> Option<Vec<ArrayType>> {
        Some(vec![ArrayType::MZArray, ArrayType::IntensityArray])
    }

    fn as_arrays(source: &[Self]) -> BinaryArrayMap {
        let mut arrays = BinaryArrayMap::new();

        let mut mz_array = DataArray::from_name_type_size(
            &ArrayType::MZArray,
            BinaryDataArrayType::Float64,
            source.len() * BinaryDataArrayType::Float64.size_of(),
        );
        mz_array.unit = Unit::MZ;

        let mut intensity_array = DataArray::from_name_type_size(
            &ArrayType::IntensityArray,
            BinaryDataArrayType::Float32,
            source.len() * BinaryDataArrayType::Float32.size_of(),
        );
        intensity_array.unit = Unit::DetectorCounts;

        for p in source.iter() {
            let mz: f64 = p.coordinate();
            let inten: f32 = p.intensity();

            let raw_bytes: [u8; mem::size_of::<f64>()] = mz.to_le_bytes();
            mz_array.data.extend_from_slice(&raw_bytes);

            let raw_bytes: [u8; mem::size_of::<f32>()] = inten.to_le_bytes();
            intensity_array.data.extend_from_slice(&raw_bytes);
        }

        arrays.add(mz_array);
        arrays.add(intensity_array);
        arrays
    }
}

impl BuildFromArrayMap for CentroidPeak {
    fn try_from_arrays(arrays: &BinaryArrayMap) -> Result<Vec<Self>, ArrayRetrievalError> {
        let mz_array = arrays.mzs()?;
        let intensity_array = arrays.intensities()?;
        let mut peaks = Vec::with_capacity(mz_array.len());

        for (i, (mz, intensity)) in mz_array.iter().zip(intensity_array.iter()).enumerate() {
            peaks.push(CentroidPeak {
                mz: *mz,
                intensity: *intensity,
                index: i as u32,
            })
        }
        Ok(peaks)
    }

    /// [`CentroidPeak`] requires [`ArrayType::MZArray`] and [`ArrayType::IntensityArray`]
    fn arrays_required() -> Option<Vec<ArrayType>> {
        Some(vec![ArrayType::MZArray, ArrayType::IntensityArray])
    }
}

/// The basic [`DeconvolutedPeak`] implements [`BuildArrayMapFrom`].
///
/// It produces the much more common [`ArrayType::MZArray`] instead of
/// [`ArrayType::MassArray`] for compatibility with other tools, and assumes
/// that the charge carrier is a proton.
impl BuildArrayMapFrom for DeconvolutedPeak {
    fn as_arrays(source: &[Self]) -> BinaryArrayMap {
        let mut arrays = BinaryArrayMap::new();

        let mut mz_array = DataArray::from_name_type_size(
            &ArrayType::MZArray,
            BinaryDataArrayType::Float64,
            source.len() * BinaryDataArrayType::Float64.size_of(),
        );
        mz_array.unit = Unit::MZ;

        let mut intensity_array = DataArray::from_name_type_size(
            &ArrayType::IntensityArray,
            BinaryDataArrayType::Float32,
            source.len() * BinaryDataArrayType::Float32.size_of(),
        );
        intensity_array.unit = Unit::DetectorCounts;

        let mut charge_array = DataArray::from_name_type_size(
            &ArrayType::ChargeArray,
            BinaryDataArrayType::Int32,
            source.len() * BinaryDataArrayType::Int32.size_of(),
        );

        for p in source.iter() {
            let mz: f64 = p.mz();
            let inten: f32 = p.intensity();
            let charge = p.charge();

            let raw_bytes: [u8; mem::size_of::<f64>()] = mz.to_le_bytes();
            mz_array.data.extend_from_slice(&raw_bytes);

            let raw_bytes: [u8; mem::size_of::<f32>()] = inten.to_le_bytes();
            intensity_array.data.extend_from_slice(&raw_bytes);

            let raw_bytes: [u8; mem::size_of::<i32>()] = charge.to_le_bytes();
            charge_array.data.extend_from_slice(&raw_bytes);
        }

        arrays.add(mz_array);
        arrays.add(intensity_array);
        arrays.add(charge_array);
        arrays
    }

    /// [`DeconvolutedPeak`] produces [`ArrayType::MZArray`], [`ArrayType::IntensityArray`]
    /// and [`ArrayType::ChargeArray`]
    fn arrays_included(&self) -> Option<Vec<ArrayType>> {
        Some(vec![
            ArrayType::MZArray,
            ArrayType::IntensityArray,
            ArrayType::ChargeArray,
        ])
    }
}

/// The basic [`DeconvolutedPeak`] implements [`BuildFromArrayMap`].
///
/// It assumes that the charge carrier was a proton when converting to neutral mass
/// from [`ArrayType::MZArray`].
impl BuildFromArrayMap for DeconvolutedPeak {
    fn try_from_arrays(arrays: &BinaryArrayMap) -> Result<Vec<Self>, ArrayRetrievalError> {
        let mz_array = arrays.mzs()?;
        let intensity_array = arrays.intensities()?;
        let charge_array = arrays.charges()?;
        let mut peaks = Vec::with_capacity(mz_array.len());
        for (i, ((mz, intensity), charge)) in mz_array
            .iter()
            .zip(intensity_array.iter())
            .zip(charge_array.iter())
            .enumerate()
        {
            peaks.push(DeconvolutedPeak {
                neutral_mass: neutral_mass(*mz, *charge),
                intensity: *intensity,
                charge: *charge,
                index: i as u32,
            })
        }

        Ok(peaks)
    }

    /// [`DeconvolutedPeak`] requires [`ArrayType::MZArray`], [`ArrayType::IntensityArray`]
    /// and [`ArrayType::ChargeArray`]
    fn arrays_required() -> Option<Vec<ArrayType>> {
        Some(vec![
            ArrayType::MZArray,
            ArrayType::IntensityArray,
            ArrayType::ChargeArray,
        ])
    }
}

pub fn feature_identifier_array() -> ArrayType {
    ArrayType::nonstandard("feature identifier array")
}

// Ion mobility features

/// [`Feature`] with an [`IonMobility`] dimension implement
/// [`BuildArrayMapFrom`].
///
/// It uses a non-standard "feature identifier array" which assigns
/// a unique integer identifier to all points belonging to the same
/// [`Feature`].
///
/// It also produces [`ArrayType::RawIonMobilityArray`] which does not have
/// an associated [`Unit`]. The caller *should* update this if context is available.
impl BuildArrayMapFrom for Feature<MZ, IonMobility> {
    /// [`Feature`] produces [`ArrayType::MZArray`] and [`ArrayType::IntensityArray`],
    /// [`ArrayType::RawIonMobilityArray`], and a non-standard "feature identifier array"
    fn arrays_included(&self) -> Option<Vec<ArrayType>> {
        Some(vec![
            ArrayType::MZArray,
            ArrayType::IntensityArray,
            ArrayType::RawIonMobilityArray,
            feature_identifier_array(),
        ])
    }

    /// [`Feature`] uses a non-standard "feature identifier array" which assigns
    /// a unique integer identifier to all points belonging to the same
    /// [`Feature`].
    ///
    /// It also produces [`ArrayType::RawIonMobilityArray`] which does not have
    /// an associated [`Unit`]. The caller *should* update these for consistency
    fn as_arrays(source: &[Self]) -> BinaryArrayMap {
        let mut arrays = BinaryArrayMap::new();
        let n: usize = source.iter().map(|f| f.len()).sum();

        let mut mz_array = DataArray::from_name_type_size(
            &ArrayType::MZArray,
            BinaryDataArrayType::Float64,
            n * BinaryDataArrayType::Float64.size_of(),
        );
        mz_array.unit = Unit::MZ;

        let mut intensity_array = DataArray::from_name_type_size(
            &ArrayType::IntensityArray,
            BinaryDataArrayType::Float32,
            n * BinaryDataArrayType::Float32.size_of(),
        );
        intensity_array.unit = Unit::DetectorCounts;

        let mut ion_mobility_array = DataArray::from_name_type_size(
            &ArrayType::RawIonMobilityArray,
            BinaryDataArrayType::Float64,
            n * BinaryDataArrayType::Float64.size_of(),
        );

        let mut marker_array = DataArray::from_name_type_size(
            &feature_identifier_array(),
            BinaryDataArrayType::Int32,
            n * BinaryDataArrayType::Int32.size_of(),
        );

        let mut acc = Vec::with_capacity(n);
        source.iter().enumerate().for_each(|(i, f)| {
            f.iter()
                .for_each(|(mz, im, inten)| acc.push((mz, im, inten, i)))
        });
        acc.sort_by(|(mz_a, im_a, _, key_a), (mz_b, im_b, _, key_b)| {
            mz_a.total_cmp(mz_b)
                .then(im_a.total_cmp(im_b))
                .then(key_a.cmp(key_b))
        });

        for (mz, im, inten, key) in acc.iter() {
            mz_array.extend_raw(&mz.to_le_bytes()).unwrap();
            intensity_array.extend_raw(&inten.to_le_bytes()).unwrap();
            ion_mobility_array.extend_raw(&im.to_le_bytes()).unwrap();
            marker_array
                .extend_raw(&(*key as i32).to_le_bytes())
                .unwrap();
        }

        arrays.add(mz_array);
        arrays.add(intensity_array);
        arrays.add(ion_mobility_array);
        arrays.add(marker_array);
        arrays
    }
}

/// [`Feature`] with an [`IonMobility`] dimension implement
/// [`BuildFromArrayMap`].
///
/// It requires a non-standard "feature identifier array" which assigns
/// a unique integer identifier to all points belonging to the same
/// [`Feature`].
///
/// While it explicitly requires [`ArrayType::RawIonMobilityArray`], it will accept
/// any raw ion mobility array type.
impl BuildFromArrayMap for Feature<MZ, IonMobility> {
    /// [`Feature`] requires [`ArrayType::MZArray`] and [`ArrayType::IntensityArray`],
    /// [`ArrayType::RawIonMobilityArray`], and a non-standard "feature identifier array"
    fn arrays_required() -> Option<Vec<ArrayType>> {
        Self::default().arrays_included()
    }

    fn array_specifications() -> Option<Vec<ArraySpecification>> {
        Self::arrays_required().map(|v| {
            v.into_iter()
                .map(|v| {
                    if v.is_ion_mobility() {
                        ArraySpecification::AnyIonMobility
                    } else {
                        v.into()
                    }
                })
                .collect()
        })
    }

    fn try_from_arrays(arrays: &BinaryArrayMap) -> Result<Vec<Self>, ArrayRetrievalError> {
        let mz_array = arrays.mzs()?;
        let intensity_array = arrays.intensities()?;
        let im_array = ArraySpecification::AnyIonMobility
            .extract(arrays)
            .ok_or(ArrayRetrievalError::NotFound(
                ArrayType::RawIonMobilityArray,
            ))?
            .to_f64()?;
        let array_key = feature_identifier_array();
        let marker_array = arrays
            .get(&array_key)
            .ok_or(ArrayRetrievalError::NotFound(array_key))?
            .to_i32()?;

        let n = marker_array
            .iter()
            .map(|i| *i as usize)
            .max()
            .map(|v| v + 1);

        let mut features = if let Some(n) = n {
            let mut features = Vec::with_capacity(n);
            features.resize(n, Feature::default());
            features
        } else {
            return Ok(Vec::new());
        };

        mz_array
            .iter()
            .zip(intensity_array.iter())
            .zip(im_array.iter())
            .zip(marker_array.iter())
            .for_each(|(((mz, inten), im), key)| {
                features[(*key) as usize].push_raw(*mz, *im, *inten);
            });

        Ok(features)
    }
}

/// [`ChargedFeature`] with an [`IonMobility`] dimension implement
/// [`BuildArrayMapFrom`].
///
/// It uses a non-standard "feature identifier array" which assigns
/// a unique integer identifier to all points belonging to the same
/// [`Feature`].
///
/// It also produces [`ArrayType::RawIonMobilityArray`] which does not have
/// an associated [`Unit`]. The caller *should* update this if context is available.
impl BuildArrayMapFrom for ChargedFeature<Mass, IonMobility> {
    /// [`ChargedFeature`] produces [`ArrayType::MZArray`], [`ArrayType::ChargeArray`],
    /// [`ArrayType::IntensityArray`], [`ArrayType::RawIonMobilityArray`], and a
    /// non-standard "feature identifier array"
    fn arrays_included(&self) -> Option<Vec<ArrayType>> {
        Some(vec![
            ArrayType::MZArray,
            ArrayType::IntensityArray,
            ArrayType::RawIonMobilityArray,
            ArrayType::ChargeArray,
            feature_identifier_array(),
        ])
    }

    /// [`ChargedFeature`] uses a non-standard "feature identifier array" which assigns
    /// a unique integer identifier to all points belonging to the same
    /// [`ChargedFeature`].
    ///
    /// Like [`DeconvolutedPeak`], [`ChargedFeature`] will compute its m/z value from
    /// neutral mass and charge, and assumes that the charge carrier is a proton.
    ///
    /// It also produces [`ArrayType::RawIonMobilityArray`] which does not have
    /// an associated [`Unit`]. The caller *should* update these for consistency
    fn as_arrays(source: &[Self]) -> BinaryArrayMap {
        let mut arrays = BinaryArrayMap::new();
        let n: usize = source.iter().map(|f| f.len()).sum();

        let mut mz_array = DataArray::from_name_type_size(
            &ArrayType::MZArray,
            BinaryDataArrayType::Float64,
            n * BinaryDataArrayType::Float64.size_of(),
        );
        mz_array.unit = Unit::MZ;

        let mut intensity_array = DataArray::from_name_type_size(
            &ArrayType::IntensityArray,
            BinaryDataArrayType::Float32,
            n * BinaryDataArrayType::Float32.size_of(),
        );
        intensity_array.unit = Unit::DetectorCounts;

        let mut charge_array = DataArray::from_name_type_size(
            &ArrayType::ChargeArray,
            BinaryDataArrayType::Int32,
            n * BinaryDataArrayType::Int32.size_of(),
        );

        let mut ion_mobility_array = DataArray::from_name_type_size(
            &ArrayType::RawIonMobilityArray,
            BinaryDataArrayType::Float64,
            n * BinaryDataArrayType::Float64.size_of(),
        );

        let mut marker_array = DataArray::from_name_type_size(
            &feature_identifier_array(),
            BinaryDataArrayType::Int32,
            n * BinaryDataArrayType::Int32.size_of(),
        );

        let mut acc = Vec::with_capacity(n);
        source.iter().enumerate().for_each(|(i, f)| {
            f.iter().for_each(|(mass, im, inten)| {
                acc.push((mass_charge_ratio(mass, f.charge), im, inten, f.charge, i))
            })
        });
        acc.sort_by(|(mz_a, im_a, _, _, key_a), (mz_b, im_b, _, _, key_b)| {
            mz_a.total_cmp(mz_b)
                .then(im_a.total_cmp(im_b))
                .then(key_a.cmp(key_b))
        });

        for (mz, im, inten, charge, key) in acc.iter() {
            mz_array.push(*mz).unwrap();
            intensity_array.push(*inten).unwrap();
            ion_mobility_array.push(*im).unwrap();
            charge_array.push(*charge).unwrap();
            marker_array.push(*key as i32).unwrap();
        }

        arrays.add(mz_array);
        arrays.add(intensity_array);
        arrays.add(ion_mobility_array);
        arrays.add(charge_array);
        arrays.add(marker_array);
        arrays
    }
}

/// [`ChargedFeature`] with an [`IonMobility`] dimension implement
/// [`BuildFromArrayMap`].
///
/// It requires a non-standard "feature identifier array" which assigns
/// a unique integer identifier to all points belonging to the same
/// [`Feature`].
///
/// Like [`DeconvolutedPeak`], [`ChargedFeature`] will compute its neutral mass from
/// m/z and assumes that the charge carrier is a proton.
///
/// While it explicitly requires [`ArrayType::RawIonMobilityArray`], it will accept
/// any raw ion mobility array type.
impl BuildFromArrayMap for ChargedFeature<Mass, IonMobility> {
    /// [`ChargedFeature`] requires [`ArrayType::MZArray`], [`ArrayType::ChargeArray`] and [`ArrayType::IntensityArray`],
    /// [`ArrayType::RawIonMobilityArray`], and a non-standard "feature identifier array"
    fn arrays_required() -> Option<Vec<ArrayType>> {
        Self::default().arrays_included()
    }

    fn array_specifications() -> Option<Vec<ArraySpecification>> {
        Self::arrays_required().map(|v| {
            v.into_iter()
                .map(|v| {
                    if v.is_ion_mobility() {
                        ArraySpecification::AnyIonMobility
                    } else {
                        v.into()
                    }
                })
                .collect()
        })
    }

    fn try_from_arrays(arrays: &BinaryArrayMap) -> Result<Vec<Self>, ArrayRetrievalError> {
        let mz_array = arrays.mzs()?;
        let intensity_array = arrays.intensities()?;

        let im_array = ArraySpecification::AnyIonMobility
            .extract(arrays)
            .ok_or(ArrayRetrievalError::NotFound(
                ArrayType::RawIonMobilityArray,
            ))?
            .to_f64()?;

        let charge_array = arrays
            .get(&ArrayType::ChargeArray)
            .ok_or(ArrayRetrievalError::NotFound(ArrayType::ChargeArray))?
            .to_i32()?;

        let array_key = feature_identifier_array();
        let marker_array = arrays
            .get(&array_key)
            .ok_or(ArrayRetrievalError::NotFound(array_key))?
            .to_i32()?;

        let n = marker_array
            .iter()
            .map(|i| *i as usize)
            .max()
            .map(|v| v + 1);

        let mut features = if let Some(n) = n {
            let mut features = Vec::with_capacity(n);
            features.resize(n, ChargedFeature::default());
            features
        } else {
            return Ok(Vec::new());
        };

        mz_array
            .iter()
            .zip(intensity_array.iter())
            .zip(im_array.iter().zip(charge_array.iter()))
            .zip(marker_array.iter())
            .for_each(|(((mz, inten), (im, charge)), key)| {
                let f = &mut features[(*key) as usize];
                if f.is_empty() {
                    f.charge = *charge;
                }
                f.push_raw(neutral_mass(*mz, *charge), *im, *inten);
            });

        Ok(features)
    }
}

/// [`Feature`] uses the default [`BuildArrayMap3DFrom`] implementation.
impl BuildArrayMap3DFrom for Feature<MZ, IonMobility> {}

/// Get the expected number of features and the number of rows that had values from
/// a feature identifier array
pub fn feature_identifier_count(
    arrays: &BinaryArrayMap3D,
    key: &ArrayType,
) -> Result<(usize, i32), ArrayRetrievalError> {
    let mut n: usize = 0;
    let mut had_values = 0;
    for (_, arr) in arrays.iter() {
        if arr.is_empty() {
            continue;
        }
        if let Some(arr) = arr.get(&key) {
            if let Some(i) = arr.iter_i32()?.map(|i| i as usize).max() {
                n = n.max(i);
                had_values += 1;
            }
        }
    }
    if had_values > 0 {
        n += 1;
    }
    Ok((n, had_values))
}

impl BuildFromArrayMap3D for Feature<MZ, IonMobility> {
    fn try_from_arrays_3d(arrays: &BinaryArrayMap3D) -> Result<Vec<Self>, ArrayRetrievalError> {
        let key = feature_identifier_array();
        let (n, had_values) = feature_identifier_count(arrays, &key)?;
        if had_values == 0 {
            return Ok(Vec::new());
        }
        let mut index = Vec::with_capacity(n);
        index.resize(n, Feature::default());

        for (im, arr) in arrays.iter() {
            if arr.is_empty() {
                continue;
            }

            let mz_array = arr.mzs()?;
            let intensity_array = arr.intensities()?;
            let marker_array = arr
                .get(&key)
                .ok_or_else(|| ArrayRetrievalError::NotFound(key.clone()))?
                .to_i32()?;

            for ((mz, inten), key_i) in mz_array
                .iter()
                .zip(intensity_array.iter())
                .zip(marker_array.iter())
            {
                index[(*key_i) as usize].push_raw(*mz, im, *inten);
            }
        }

        Ok(index)
    }
}

/// [`ChargedFeature`] uses the default [`BuildArrayMap3DFrom`] implementation.
impl BuildArrayMap3DFrom for ChargedFeature<Mass, IonMobility> {}

impl BuildFromArrayMap3D for ChargedFeature<Mass, IonMobility> {
    fn try_from_arrays_3d(arrays: &BinaryArrayMap3D) -> Result<Vec<Self>, ArrayRetrievalError> {
        let key = feature_identifier_array();
        let (n, had_values) = feature_identifier_count(arrays, &key)?;
        if had_values == 0 {
            return Ok(Vec::new());
        }
        let mut index = Vec::with_capacity(n);
        index.resize(n, ChargedFeature::default());

        for (im, arr) in arrays.iter() {
            if arr.is_empty() {
                continue;
            }

            let mz_array = arr.mzs()?;
            let intensity_array = arr.intensities()?;
            let marker_array = arr
                .get(&key)
                .ok_or_else(|| ArrayRetrievalError::NotFound(key.clone()))?
                .to_i32()?;
            let charge_array = arr.charges()?;

            for ((mz, inten), (charge, key_i)) in mz_array
                .iter()
                .zip(intensity_array.iter())
                .zip(charge_array.iter().zip(marker_array.iter()))
            {
                let f = &mut index[(*key_i) as usize];
                f.push_raw(neutral_mass(*mz, *charge), im, *inten);
                f.charge = *charge;
            }
        }

        Ok(index)
    }
}

/// A type-level description of a particular kind of ion mobility measurement.
///
/// Implementors are zero-sized marker types that pair an ion mobility [`ArrayType`]
/// with the [`Unit`] that array's values are expressed in. They carry no data and are
/// used as the `U` parameter of [`IonMobilityUnitPeak`] to select which array term
/// and unit are written when a collection of peaks is converted into a [`BinaryArrayMap`].
///
/// # Provided implementations
///
/// | Type | [`ION_MOBILITY_ARRAY_TYPE`](IonMobilityUnits::ION_MOBILITY_ARRAY_TYPE) | [`ION_MOBILITY_UNIT`](IonMobilityUnits::ION_MOBILITY_UNIT) |
/// |---|---|---|
/// | [`DriftTimeUnits`] | [`ArrayType::MeanDriftTimeArray`] | [`Unit::Millisecond`] |
/// | [`InverseKUnits`] | [`ArrayType::MeanInverseReducedIonMobilityArray`] | [`Unit::VoltSecondPerSquareCentimeter`] |
///
/// # Implementing your own marker
///
/// [`IonMobilityUnitPeak`] derives [`Debug`], [`Default`], and [`Clone`], so it only
/// implements those traits when the marker type does too. A custom marker should derive
/// them, along with any other trait the wrapped peak is expected to have:
///
/// ```rust,ignore
/// #[derive(Debug, Default, Clone, Copy, PartialEq, Eq, Hash)]
/// pub struct MyIonMobilityUnits();
///
/// impl IonMobilityUnits for MyIonMobilityUnits {
///     const ION_MOBILITY_UNIT: Unit = Unit::Millisecond;
///     const ION_MOBILITY_ARRAY_TYPE: ArrayType = ArrayType::MeanDriftTimeArray;
/// }
/// ```
pub trait IonMobilityUnits {
    /// The unit the ion mobility array's values are expressed in.
    const ION_MOBILITY_UNIT: Unit;
    /// The ion mobility array term to store the ion mobility values under.
    const ION_MOBILITY_ARRAY_TYPE: ArrayType;
}

/// An [`IonMobilityUnits`] marker for drift time ion mobility, stored as a
/// [`ArrayType::MeanDriftTimeArray`] in [`Unit::Millisecond`].
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq, Hash)]
pub struct DriftTimeUnits();

impl IonMobilityUnits for DriftTimeUnits {
    const ION_MOBILITY_UNIT: Unit = Unit::Millisecond;
    const ION_MOBILITY_ARRAY_TYPE: ArrayType = ArrayType::MeanDriftTimeArray;
}

/// An [`IonMobilityUnits`] marker for inverse reduced ion mobility ($1/K_0$), stored as a
/// [`ArrayType::MeanInverseReducedIonMobilityArray`] in [`Unit::VoltSecondPerSquareCentimeter`].
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq, Hash)]
pub struct InverseKUnits();

impl IonMobilityUnits for InverseKUnits {
    const ION_MOBILITY_UNIT: Unit = Unit::VoltSecondPerSquareCentimeter;
    const ION_MOBILITY_ARRAY_TYPE: ArrayType = ArrayType::MeanInverseReducedIonMobilityArray;
}

/// A peak type `T` tagged with a specific kind of ion mobility measurement `U`.
///
/// Generic ion mobility-aware peak types do not know what kind of ion mobility they
/// hold, so when they are converted into a [`BinaryArrayMap`] they cannot pick the
/// correct ion mobility array term or unit. This wrapper attaches that information at
/// the type level through an [`IonMobilityUnits`] marker `U`, without changing the
/// peak's in-memory representation. It is `#[repr(transparent)]` over `T`, and the
/// `U` parameter is held in a zero-sized [`PhantomData`].
///
/// # Trait support comes from `T`
///
/// The wrapper adds no peak behavior of its own. Every peak trait it implements is
/// forwarded to the wrapped `T`, and is only available when `T` implements it too:
///
/// - [`CoordinateLike<MZ>`], [`CoordinateLikeMut<MZ>`], and [`IndexedCoordinate<MZ>`]
/// - [`CoordinateLike<IonMobility>`] and [`CoordinateLikeMut<IonMobility>`]
/// - [`IntensityMeasurement`] and [`IntensityMeasurementMut`]
/// - [`KnownCharge`] and [`KnownChargeMut`]
/// - [`PartialEq`] and [`PartialOrd`]
/// - [`BuildArrayMapFrom`], which also requires `T: CoordinateLike<MZ> + CoordinateLike<IonMobility>`
///   and `U: IonMobilityUnits`
/// - [`BuildFromArrayMap`]
///
/// In particular, `T` must implement [`BuildArrayMapFrom`] and [`BuildFromArrayMap`]
/// for the wrapper to be converted to and from a [`BinaryArrayMap`]. The wrapper reuses
/// `T`'s conversions rather than replacing them.
///
/// # What the wrapper enforces
///
/// When converting peaks into a [`BinaryArrayMap`] with [`BuildArrayMapFrom::as_arrays`],
/// the arrays are first built by `T`, then the ion mobility array is made to match `U`:
///
/// - If `T` already produced an array named [`U::ION_MOBILITY_ARRAY_TYPE`](IonMobilityUnits::ION_MOBILITY_ARRAY_TYPE),
///   its unit is set to [`U::ION_MOBILITY_UNIT`](IonMobilityUnits::ION_MOBILITY_UNIT).
/// - Otherwise, the first array for which [`ArrayType::is_ion_mobility`] is true is
///   renamed to `U::ION_MOBILITY_ARRAY_TYPE` and its unit is set to `U::ION_MOBILITY_UNIT`.
///
/// [`BuildArrayMapFrom::arrays_included`] likewise reports `U::ION_MOBILITY_ARRAY_TYPE`
/// in place of the ion mobility array `T` reports.
///
/// This only relabels the array. The stored values are not converted between units,
/// so the ion mobility values held by `T` must already be in `U::ION_MOBILITY_UNIT`.
///
/// When reading peaks from a [`BinaryArrayMap`] with [`BuildFromArrayMap::try_from_arrays`],
/// the map is checked before `T` is asked to decode it:
///
/// - It must contain an array named `U::ION_MOBILITY_ARRAY_TYPE`, otherwise
///   [`ArrayRetrievalError::NotFound`] is returned.
/// - That array's unit must be `U::ION_MOBILITY_UNIT` or [`Unit::Unknown`], otherwise
///   [`ArrayRetrievalError::UnitMismatch`] is returned. An unknown unit is accepted
///   because the array term already implies the unit.
///
/// The decoding itself is then delegated entirely to `T`.
///
/// # Provided specializations
///
/// | Alias | `T` | `U` |
/// |---|---|---|
/// | [`DriftTimeCentroidPeak`] | [`IonMobilityAwareCentroidPeak`] | [`DriftTimeUnits`] |
/// | [`InverseReducedIonMobilityCentroidPeak`] | [`IonMobilityAwareCentroidPeak`] | [`InverseKUnits`] |
/// | [`DriftTimeDeconvolutedCentroidPeak`] | [`IonMobilityAwareDeconvolutedPeak`] | [`DriftTimeUnits`] |
/// | [`InverseReducedIonMobilityDeconvolutedCentroidPeak`] | [`IonMobilityAwareDeconvolutedPeak`] | [`InverseKUnits`] |
///
/// A wrapper can be made from a `T` with [`From`]:
///
/// ```rust,ignore
/// let peak: DriftTimeCentroidPeak = IonMobilityAwareCentroidPeak::default().into();
/// ```
#[derive(Debug, Default, Clone)]
#[repr(transparent)]
pub struct IonMobilityUnitPeak<T, U>(T, PhantomData<U>);

impl<T: PartialOrd, U> PartialOrd for IonMobilityUnitPeak<T, U> {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        self.0.partial_cmp(&other.0)
    }
}

impl<T: PartialEq, U> PartialEq for IonMobilityUnitPeak<T, U> {
    fn eq(&self, other: &Self) -> bool {
        self.0 == other.0
    }
}

impl<T, U> From<T> for IonMobilityUnitPeak<T, U> {
    fn from(value: T) -> Self {
        Self(value, PhantomData)
    }
}

impl<T, U> From<IonMobilityUnitPeak<T, U>> for CentroidPeak where T: IndexedCoordinate<MZ> + IntensityMeasurement {
    fn from(value: IonMobilityUnitPeak<T, U>) -> Self {
        value.as_centroid()
    }
}

impl<T, U> CoordinateLikeMut<MZ> for IonMobilityUnitPeak<T, U>
where
    T: CoordinateLikeMut<MZ>,
{
    fn coordinate_mut(&mut self) -> &mut f64 {
        <T as CoordinateLikeMut<MZ>>::coordinate_mut(&mut self.0)
    }
}

impl<T, U> CoordinateLikeMut<Mass> for IonMobilityUnitPeak<T, U>
where
    T: CoordinateLikeMut<Mass>,
{
    fn coordinate_mut(&mut self) -> &mut f64 {
        <T as CoordinateLikeMut<Mass>>::coordinate_mut(&mut self.0)
    }
}

impl<T, U> CoordinateLikeMut<IonMobility> for IonMobilityUnitPeak<T, U>
where
    T: CoordinateLikeMut<IonMobility>,
{
    fn coordinate_mut(&mut self) -> &mut f64 {
        <T as CoordinateLikeMut<IonMobility>>::coordinate_mut(&mut self.0)
    }
}

impl<T, U> IntensityMeasurementMut for IonMobilityUnitPeak<T, U>
where
    T: IntensityMeasurementMut,
{
    fn intensity_mut(&mut self) -> &mut f32 {
        <T as IntensityMeasurementMut>::intensity_mut(&mut self.0)
    }
}

impl<T, U> IntensityMeasurement for IonMobilityUnitPeak<T, U>
where
    T: IntensityMeasurement,
{
    fn intensity(&self) -> f32 {
        <T as IntensityMeasurement>::intensity(&self.0)
    }
}

impl<T, U> IndexedCoordinate<MZ> for IonMobilityUnitPeak<T, U>
where
    T: IndexedCoordinate<MZ>,
{
    fn get_index(&self) -> mzpeaks::IndexType {
        <T as IndexedCoordinate<MZ>>::get_index(&self.0)
    }

    fn set_index(&mut self, index: mzpeaks::IndexType) {
        <T as IndexedCoordinate<MZ>>::set_index(&mut self.0, index)
    }
}

impl<T, U> IndexedCoordinate<Mass> for IonMobilityUnitPeak<T, U>
where
    T: IndexedCoordinate<Mass>,
{
    fn get_index(&self) -> mzpeaks::IndexType {
        <T as IndexedCoordinate<Mass>>::get_index(&self.0)
    }

    fn set_index(&mut self, index: mzpeaks::IndexType) {
        <T as IndexedCoordinate<Mass>>::set_index(&mut self.0, index)
    }
}


impl<T, U> CoordinateLike<IonMobility> for IonMobilityUnitPeak<T, U>
where
    T: CoordinateLike<IonMobility>,
{
    fn coordinate(&self) -> f64 {
        <T as CoordinateLike<IonMobility>>::coordinate(&self.0)
    }
}

impl<T, U> CoordinateLike<MZ> for IonMobilityUnitPeak<T, U>
where
    T: CoordinateLike<MZ>,
{
    fn coordinate(&self) -> f64 {
        <T as CoordinateLike<MZ>>::coordinate(&self.0)
    }
}

impl<T, U> CoordinateLike<Mass> for IonMobilityUnitPeak<T, U>
where
    T: CoordinateLike<Mass>,
{
    fn coordinate(&self) -> f64 {
        <T as CoordinateLike<Mass>>::coordinate(&self.0)
    }
}

impl<T, U> KnownCharge for IonMobilityUnitPeak<T, U> where T: KnownCharge {
    fn charge(&self) -> i32 {
        self.0.charge()
    }
}

impl<T, U> KnownChargeMut for IonMobilityUnitPeak<T, U> where T: KnownChargeMut {
    fn charge_mut(&mut self) -> &mut i32 {
        self.0.charge_mut()
    }
}

impl<T, U> BuildArrayMapFrom for IonMobilityUnitPeak<T, U>
where
    T: BuildArrayMapFrom + CoordinateLike<MZ> + CoordinateLike<IonMobility>,
    U: IonMobilityUnits
{
    fn as_arrays(source: &[Self]) -> BinaryArrayMap {
        let those = unsafe { core::mem::transmute::<&[Self], &[T]>(source) };
        let mut arrays = T::as_arrays(those);
        if arrays.has_array(&U::ION_MOBILITY_ARRAY_TYPE) {
            let arr = arrays.get_mut(&U::ION_MOBILITY_ARRAY_TYPE).unwrap();
            arr.unit = U::ION_MOBILITY_UNIT;
            return arrays;
        }
        if let Some(key) = arrays.keys().find(|a| a.is_ion_mobility()).cloned() {
            let mut arr = arrays.remove(&key).unwrap();
            arr.name = U::ION_MOBILITY_ARRAY_TYPE;
            arr.unit = U::ION_MOBILITY_UNIT;
            arrays.add(arr);
        }
        arrays
    }

    fn arrays_included(&self) -> Option<Vec<ArrayType>> {
        self.0.arrays_included().map(|mut v| {
            let mut tmp = U::ION_MOBILITY_ARRAY_TYPE;
            for k in v.iter_mut() {
                if k.is_ion_mobility() {
                    core::mem::swap(k, &mut tmp);
                }
            }
            v
        })
    }
}

impl<T, U> BuildFromArrayMap for IonMobilityUnitPeak<T, U>
where
    T: BuildFromArrayMap,
    U: IonMobilityUnits,
{
    /// Checks that `arrays` holds a [`U::ION_MOBILITY_ARRAY_TYPE`](IonMobilityUnits::ION_MOBILITY_ARRAY_TYPE)
    /// array whose unit is [`U::ION_MOBILITY_UNIT`](IonMobilityUnits::ION_MOBILITY_UNIT) or
    /// [`Unit::Unknown`], then delegates to `T`.
    ///
    /// # Errors
    /// - [`ArrayRetrievalError::NotFound`] if the ion mobility array is missing.
    /// - [`ArrayRetrievalError::UnitMismatch`] if the ion mobility array has a different known unit.
    /// - Any error produced by `T`'s conversion.
    fn try_from_arrays(arrays: &BinaryArrayMap) -> Result<Vec<Self>, ArrayRetrievalError> {
        let im_array = arrays
            .get(&U::ION_MOBILITY_ARRAY_TYPE)
            .ok_or(ArrayRetrievalError::NotFound(U::ION_MOBILITY_ARRAY_TYPE))?;
        if im_array.unit != U::ION_MOBILITY_UNIT && im_array.unit != Unit::Unknown {
            return Err(ArrayRetrievalError::UnitMismatch(
                U::ION_MOBILITY_ARRAY_TYPE,
                U::ION_MOBILITY_UNIT,
                im_array.unit,
            ));
        }
        let peaks = T::try_from_arrays(arrays)?;
        let mut peaks = core::mem::ManuallyDrop::new(peaks);
        let (ptr, len, cap) = (peaks.as_mut_ptr(), peaks.len(), peaks.capacity());
        // SAFETY: IonMobilityUnitPeak<T, U> is repr(transparent) over T, so the pointer cast is sound
        Ok(unsafe { Vec::from_raw_parts(ptr.cast::<Self>(), len, cap) })
    }
}

/// An [`IonMobilityAwareCentroidPeak`] whose ion mobility is drift time, written as a
/// [`ArrayType::MeanDriftTimeArray`] in [`Unit::Millisecond`].
///
/// See [`IonMobilityUnitPeak`] for how the ion mobility array is labeled.
pub type DriftTimeCentroidPeak = IonMobilityUnitPeak<IonMobilityAwareCentroidPeak, DriftTimeUnits>;

/// An [`IonMobilityAwareCentroidPeak`] whose ion mobility is inverse reduced ion mobility
/// ($1/K_0$), written as a [`ArrayType::MeanInverseReducedIonMobilityArray`] in
/// [`Unit::VoltSecondPerSquareCentimeter`].
///
/// See [`IonMobilityUnitPeak`] for how the ion mobility array is labeled.
pub type InverseReducedIonMobilityCentroidPeak = IonMobilityUnitPeak<IonMobilityAwareCentroidPeak, InverseKUnits>;

/// An [`IonMobilityAwareDeconvolutedPeak`] whose ion mobility is drift time, written as a
/// [`ArrayType::MeanDriftTimeArray`] in [`Unit::Millisecond`].
///
/// See [`IonMobilityUnitPeak`] for how the ion mobility array is labeled.
pub type DriftTimeDeconvolutedCentroidPeak = IonMobilityUnitPeak<IonMobilityAwareDeconvolutedPeak, DriftTimeUnits>;

/// An [`IonMobilityAwareDeconvolutedPeak`] whose ion mobility is inverse reduced ion mobility
/// ($1/K_0$), written as a [`ArrayType::MeanInverseReducedIonMobilityArray`] in
/// [`Unit::VoltSecondPerSquareCentimeter`].
///
/// See [`IonMobilityUnitPeak`] for how the ion mobility array is labeled.
pub type InverseReducedIonMobilityDeconvolutedCentroidPeak = IonMobilityUnitPeak<IonMobilityAwareDeconvolutedPeak, InverseKUnits>;


/// TODO
impl BuildArrayMapFrom for IonMobilityAwareCentroidPeak {
    fn arrays_included(&self) -> Option<Vec<ArrayType>> {
        Some(vec![
            ArrayType::MZArray,
            ArrayType::IntensityArray,
            ArrayType::MeanIonMobilityArray,
        ])
    }

    fn as_arrays(source: &[Self]) -> BinaryArrayMap {
        let mut arrays = BinaryArrayMap::new();

        let mut mz_array = DataArray::from_name_type_size(
            &ArrayType::MZArray,
            BinaryDataArrayType::Float64,
            source.len() * BinaryDataArrayType::Float64.size_of(),
        );
        mz_array.unit = Unit::MZ;

        let mut intensity_array = DataArray::from_name_type_size(
            &ArrayType::IntensityArray,
            BinaryDataArrayType::Float32,
            source.len() * BinaryDataArrayType::Float32.size_of(),
        );
        intensity_array.unit = Unit::DetectorCounts;

        let mut im_array = DataArray::from_name_type_size(
            &ArrayType::MeanIonMobilityArray,
            BinaryDataArrayType::Float64,
            source.len() * BinaryDataArrayType::Float64.size_of(),
        );

        mz_array.extend_iter(source.iter().map(|p| p.mz())).unwrap();
        intensity_array
            .extend_iter(source.iter().map(|p| p.intensity()))
            .unwrap();
        im_array
            .extend_iter(source.iter().map(|p| p.ion_mobility))
            .unwrap();

        arrays.add(mz_array);
        arrays.add(intensity_array);
        arrays.add(im_array);
        arrays
    }
}

/// TODO
impl BuildFromArrayMap for IonMobilityAwareCentroidPeak {
    fn try_from_arrays(arrays: &BinaryArrayMap) -> Result<Vec<Self>, ArrayRetrievalError> {
        let mz_array = arrays.mzs()?;
        let intensity_array = arrays.intensities()?;
        let (im_array, _) = arrays.ion_mobility()?;
        let mut peaks = Vec::with_capacity(mz_array.len());

        for (i, (mz, (intensity, ion_mobility))) in mz_array
            .iter()
            .zip(intensity_array.iter().zip(im_array.iter()))
            .enumerate()
        {
            peaks.push(IonMobilityAwareCentroidPeak {
                mz: *mz,
                intensity: *intensity,
                index: i as u32,
                ion_mobility: *ion_mobility,
            })
        }
        Ok(peaks)
    }

    fn arrays_required() -> Option<Vec<ArrayType>> {
        Some(vec![
            ArrayType::MZArray,
            ArrayType::IntensityArray,
            ArrayType::MeanIonMobilityArray,
        ])
    }

    fn array_specifications() -> Option<Vec<ArraySpecification>> {
        Self::arrays_required().map(|v| {
            v.into_iter()
                .map(|v| {
                    if v.is_ion_mobility() {
                        ArraySpecification::AnyIonMobility
                    } else {
                        v.into()
                    }
                })
                .collect()
        })
    }
}

/// TODO
impl BuildArrayMapFrom for IonMobilityAwareDeconvolutedPeak {
    fn arrays_included(&self) -> Option<Vec<ArrayType>> {
        Some(vec![
            ArrayType::MZArray,
            ArrayType::IntensityArray,
            ArrayType::ChargeArray,
            ArrayType::MeanIonMobilityArray,
        ])
    }

    fn as_arrays(source: &[Self]) -> BinaryArrayMap {
        let mut arrays = BinaryArrayMap::new();

        let mut mz_array = DataArray::from_name_type_size(
            &ArrayType::MZArray,
            BinaryDataArrayType::Float64,
            source.len() * BinaryDataArrayType::Float64.size_of(),
        );
        mz_array.unit = Unit::MZ;

        let mut intensity_array = DataArray::from_name_type_size(
            &ArrayType::IntensityArray,
            BinaryDataArrayType::Float32,
            source.len() * BinaryDataArrayType::Float32.size_of(),
        );
        intensity_array.unit = Unit::DetectorCounts;

        let mut charge_array = DataArray::from_name_type_size(
            &ArrayType::ChargeArray,
            BinaryDataArrayType::Int32,
            source.len() * BinaryDataArrayType::Int32.size_of(),
        );

        let mut im_array = DataArray::from_name_type_size(
            &ArrayType::MeanIonMobilityArray,
            BinaryDataArrayType::Float64,
            source.len() * BinaryDataArrayType::Float64.size_of(),
        );

        mz_array.extend_iter(source.iter().map(|p| p.mz())).unwrap();
        intensity_array
            .extend_iter(source.iter().map(|p| p.intensity()))
            .unwrap();
        im_array
            .extend_iter(source.iter().map(|p| p.ion_mobility))
            .unwrap();
        charge_array
            .extend_iter(source.iter().map(|p| p.charge))
            .unwrap();

        arrays.add(mz_array);
        arrays.add(intensity_array);
        arrays.add(im_array);
        arrays.add(charge_array);
        arrays
    }
}

/// TODO
impl BuildFromArrayMap for IonMobilityAwareDeconvolutedPeak {
    fn try_from_arrays(arrays: &BinaryArrayMap) -> Result<Vec<Self>, ArrayRetrievalError> {
        let mz_array = arrays.mzs()?;
        let intensity_array = arrays.intensities()?;
        let charge_array = arrays.charges()?;
        let (im_array, _) = arrays.ion_mobility()?;
        let mut peaks = Vec::with_capacity(mz_array.len());

        for (i, (mz, (intensity, (ion_mobility, charge)))) in mz_array
            .iter()
            .zip(
                intensity_array
                    .iter()
                    .zip(im_array.iter().zip(charge_array.iter())),
            )
            .enumerate()
        {
            let mass = neutral_mass(*mz, *charge);
            peaks.push(IonMobilityAwareDeconvolutedPeak {
                neutral_mass: mass,
                intensity: *intensity,
                index: i as u32,
                ion_mobility: *ion_mobility,
                charge: *charge,
            })
        }
        Ok(peaks)
    }

    fn arrays_required() -> Option<Vec<ArrayType>> {
        Some(vec![
            ArrayType::MZArray,
            ArrayType::IntensityArray,
            ArrayType::ChargeArray,
            ArrayType::MeanIonMobilityArray,
        ])
    }

    fn array_specifications() -> Option<Vec<ArraySpecification>> {
        Self::arrays_required().map(|v| {
            v.into_iter()
                .map(|v| {
                    if v.is_ion_mobility() {
                        ArraySpecification::AnyIonMobility
                    } else {
                        v.into()
                    }
                })
                .collect()
        })
    }
}

#[cfg(feature = "mzsignal")]
/// [`mzsignal::FittedPeak`] implements [`BuildArrayMapFrom`], which will
/// produce [`ArrayType::MZArray`], [`ArrayType::IntensityArray`], and
/// [`ArrayType::SignalToNoiseArray`]. All other properties will be lost
impl BuildArrayMapFrom for mzsignal::FittedPeak {
    fn arrays_included(&self) -> Option<Vec<ArrayType>> {
        Some(vec![
            ArrayType::MZArray,
            ArrayType::IntensityArray,
            ArrayType::SignalToNoiseArray,
        ])
    }

    fn as_arrays(source: &[Self]) -> BinaryArrayMap {
        let mut arrays = BinaryArrayMap::new();

        let mut mz_array = DataArray::from_name_type_size(
            &ArrayType::MZArray,
            BinaryDataArrayType::Float64,
            source.len() * BinaryDataArrayType::Float64.size_of(),
        );
        mz_array.unit = Unit::MZ;

        let mut intensity_array = DataArray::from_name_type_size(
            &ArrayType::IntensityArray,
            BinaryDataArrayType::Float32,
            source.len() * BinaryDataArrayType::Float32.size_of(),
        );
        intensity_array.unit = Unit::DetectorCounts;

        let mut snr_array = DataArray::from_name_type_size(
            &ArrayType::SignalToNoiseArray,
            BinaryDataArrayType::Float32,
            source.len() * BinaryDataArrayType::Float32.size_of(),
        );

        for p in source.iter() {
            let mz: f64 = p.coordinate();
            let inten: f32 = p.intensity();
            mz_array.push(mz).unwrap();
            intensity_array.push(inten).unwrap();
            snr_array.push(p.signal_to_noise).unwrap();
        }

        arrays.add(mz_array);
        arrays.add(intensity_array);
        arrays.add(snr_array);
        arrays
    }
}

#[cfg(feature = "mzsignal")]
/// [`mzsignal::FittedPeak`] implements [`BuildFromArrayMap`], which will
/// use [`ArrayType::MZArray`], [`ArrayType::IntensityArray`], and
/// look for [`ArrayType::SignalToNoiseArray`] but will default to 0.0 if it
/// is absent. The index is the position in the arrays. All other properties
/// are forced to 0.0.
impl BuildFromArrayMap for mzsignal::FittedPeak {
    fn arrays_required() -> Option<Vec<ArrayType>> {
        CentroidPeak::arrays_required()
    }

    fn try_from_arrays(arrays: &BinaryArrayMap) -> Result<Vec<Self>, ArrayRetrievalError> {
        let mzs = arrays.mzs()?;
        let intens = arrays.intensities()?;
        let snrs = arrays
            .get(&ArrayType::SignalToNoiseArray)
            .and_then(|a| a.to_f32().ok());

        let n = mzs.len();

        let mut out = Vec::with_capacity(n);
        for (i, (mz, inten)) in mzs.iter().copied().zip(intens.iter().copied()).enumerate() {
            out.push(mzsignal::FittedPeak::new(
                mz,
                inten,
                i as u32,
                snrs.as_ref()
                    .and_then(|v| v.get(i).copied())
                    .unwrap_or_default(),
                0.0,
            ))
        }
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const FEATURE_ID: &str = "feature identifier array";

    fn assert_close(a: f64, b: f64, tol: f64) {
        assert!((a - b).abs() <= tol, "{a} != {b} within {tol}");
    }

    fn centroids() -> Vec<CentroidPeak> {
        vec![
            CentroidPeak::new(100.5, 300.0, 0),
            CentroidPeak::new(200.25, 1200.0, 1),
            CentroidPeak::new(350.125, 50.0, 2),
        ]
    }

    fn deconvoluted() -> Vec<DeconvolutedPeak> {
        vec![
            DeconvolutedPeak::new(998.5, 500.0, 1, 0),
            DeconvolutedPeak::new(1500.75, 250.0, 2, 1),
            DeconvolutedPeak::new(2400.0, 75.0, 3, 2),
        ]
    }

    /// Two features that share the ion mobility value 0.9 so that the
    /// stacked layout has a layer with points from more than one feature.
    fn im_features() -> Vec<Feature<MZ, IonMobility>> {
        vec![
            Feature::new(
                vec![500.0, 500.01, 500.02],
                vec![0.8, 0.9, 1.0],
                vec![10.0, 20.0, 15.0],
            ),
            Feature::new(vec![700.0, 700.01], vec![0.85, 0.9], vec![5.0, 8.0]),
        ]
    }

    fn charged_im_features() -> Vec<ChargedFeature<Mass, IonMobility>> {
        vec![
            ChargedFeature::new(
                Feature::new(
                    vec![1000.0, 1000.02, 1000.04],
                    vec![0.8, 0.9, 1.0],
                    vec![10.0, 20.0, 15.0],
                ),
                2,
            ),
            ChargedFeature::new(
                Feature::new(vec![1400.0, 1400.03], vec![0.85, 0.9], vec![5.0, 8.0]),
                3,
            ),
        ]
    }

    fn assert_charged_features_close(
        observed: &[ChargedFeature<Mass, IonMobility>],
        expected: &[ChargedFeature<Mass, IonMobility>],
    ) {
        assert_eq!(observed.len(), expected.len());
        for (o, e) in observed.iter().zip(expected.iter()) {
            assert_eq!(o.charge, e.charge);
            assert_eq!(o.len(), e.len());
            for ((om, oim, oi), (em, eim, ei)) in o.iter().zip(e.iter()) {
                assert_close(om, em, 1e-9);
                assert_eq!(oim, eim);
                assert_eq!(oi, ei);
            }
        }
    }

    fn marker_values(arrays: &BinaryArrayMap) -> Vec<i32> {
        arrays
            .get(&ArrayType::nonstandard(FEATURE_ID))
            .unwrap()
            .to_i32()
            .unwrap()
            .to_vec()
    }

    // From/Into impls

    #[test]
    fn test_from_peak_set_for_array_map() {
        let peaks = PeakSet::new(centroids());
        let arrays: BinaryArrayMap = (&peaks).into();
        assert_eq!(arrays.len(), 2);
        assert_eq!(&*arrays.mzs().unwrap(), &[100.5, 200.25, 350.125]);
        assert_eq!(&*arrays.intensities().unwrap(), &[300.0, 1200.0, 50.0]);
        assert_eq!(
            arrays.get(&ArrayType::MZArray).unwrap().dtype(),
            BinaryDataArrayType::Float64
        );
        assert_eq!(
            arrays.get(&ArrayType::IntensityArray).unwrap().dtype(),
            BinaryDataArrayType::Float32
        );
    }

    #[test]
    fn test_from_array_map_ref_for_mz_peak_set() {
        let arrays = CentroidPeak::as_arrays(&centroids());
        let peaks: MZPeakSetType<CentroidPeak> = (&arrays).into();
        assert_eq!(peaks.len(), 3);
        for (i, (p, e)) in peaks.iter().zip(centroids().iter()).enumerate() {
            assert_eq!(p.mz, e.mz);
            assert_eq!(p.intensity, e.intensity);
            assert_eq!(p.index, i as u32);
        }
    }

    #[test]
    fn test_from_array_map_owned_for_mz_peak_set() {
        let arrays = CentroidPeak::as_arrays(&centroids());
        let peaks: MZPeakSetType<CentroidPeak> = arrays.into();
        assert_eq!(peaks.len(), 3);
        assert_eq!(peaks[1].mz, 200.25);
        assert_eq!(peaks[1].intensity, 1200.0);
    }

    #[test]
    #[should_panic]
    fn test_from_array_map_for_mz_peak_set_missing_arrays_panics() {
        let arrays = BinaryArrayMap::new();
        let _peaks: MZPeakSetType<CentroidPeak> = (&arrays).into();
    }

    #[test]
    fn test_from_deconvoluted_peak_set_for_array_map() {
        let peaks = DeconvolutedPeakSet::new(deconvoluted());
        let arrays: BinaryArrayMap = (&peaks).into();
        assert_eq!(arrays.len(), 3);
        let mzs = arrays.mzs().unwrap();
        for (mz, p) in mzs.iter().zip(peaks.iter()) {
            assert_close(*mz, p.mz(), 1e-12);
        }
        assert_eq!(&*arrays.charges().unwrap(), &[1, 2, 3]);
        assert_eq!(&*arrays.intensities().unwrap(), &[500.0, 250.0, 75.0]);
    }

    #[test]
    fn test_from_array_map_for_deconvoluted_peak_set() {
        let source = DeconvolutedPeakSet::new(deconvoluted());
        let arrays: BinaryArrayMap = (&source).into();
        let peaks: DeconvolutedPeakSet = (&arrays).into();
        assert_eq!(peaks.len(), source.len());
        for (p, e) in peaks.iter().zip(source.iter()) {
            assert_close(p.neutral_mass, e.neutral_mass, 1e-5);
            assert_eq!(p.charge, e.charge);
            assert_eq!(p.intensity, e.intensity);
        }
    }

    #[test]
    #[should_panic(expected = "Charge state array is required")]
    fn test_from_array_map_for_deconvoluted_peak_set_missing_charge_panics() {
        let arrays = CentroidPeak::as_arrays(&centroids());
        let _peaks: DeconvolutedPeakSet = (&arrays).into();
    }

    // CentroidPeak

    #[test]
    fn test_centroid_peak_as_arrays() {
        let peaks = centroids();
        let arrays = CentroidPeak::as_arrays(&peaks);
        let included = peaks[0].arrays_included().unwrap();
        assert_eq!(arrays.len(), included.len());
        for array_type in included.iter() {
            assert!(arrays.has_array(array_type), "missing {array_type:?}");
        }
        assert_eq!(arrays.get(&ArrayType::MZArray).unwrap().unit, Unit::MZ);
        assert_eq!(
            arrays.get(&ArrayType::IntensityArray).unwrap().unit,
            Unit::DetectorCounts
        );
        assert_eq!(&*arrays.mzs().unwrap(), &[100.5, 200.25, 350.125]);
        assert_eq!(&*arrays.intensities().unwrap(), &[300.0, 1200.0, 50.0]);
    }

    #[test]
    fn test_centroid_peak_as_arrays_empty() {
        let arrays = CentroidPeak::as_arrays(&[]);
        assert_eq!(arrays.mzs().unwrap().len(), 0);
        assert_eq!(arrays.intensities().unwrap().len(), 0);
        assert!(CentroidPeak::try_from_arrays(&arrays).unwrap().is_empty());
    }

    #[test]
    fn test_centroid_peak_try_from_arrays() {
        let peaks = centroids();
        let arrays = CentroidPeak::as_arrays(&peaks);
        assert_eq!(CentroidPeak::has_arrays_for(&arrays), ArraysAvailable::Ok);
        let roundtripped = CentroidPeak::try_from_arrays(&arrays).unwrap();
        assert_eq!(roundtripped, peaks);
        assert_eq!(CentroidPeak::from_arrays(&arrays), peaks);
    }

    #[test]
    fn test_centroid_peak_try_from_arrays_missing() {
        let mut arrays = BinaryArrayMap::new();
        let mut mz_array =
            DataArray::from_name_and_type(&ArrayType::MZArray, BinaryDataArrayType::Float64);
        mz_array.push(100.0f64).unwrap();
        arrays.add(mz_array);

        assert_eq!(
            CentroidPeak::has_arrays_for(&arrays),
            ArraysAvailable::MissingArrays(vec![ArrayType::IntensityArray])
        );
        assert!(matches!(
            CentroidPeak::try_from_arrays(&arrays),
            Err(ArrayRetrievalError::NotFound(ArrayType::IntensityArray))
        ));
    }

    #[test]
    #[should_panic]
    fn test_centroid_peak_from_arrays_panics_when_missing() {
        CentroidPeak::from_arrays(&BinaryArrayMap::new());
    }

    // DeconvolutedPeak

    #[test]
    fn test_deconvoluted_peak_as_arrays() {
        let peaks = deconvoluted();
        let arrays = DeconvolutedPeak::as_arrays(&peaks);
        let included = peaks[0].arrays_included().unwrap();
        assert_eq!(arrays.len(), included.len());
        for array_type in included.iter() {
            assert!(arrays.has_array(array_type), "missing {array_type:?}");
        }
        assert_eq!(arrays.get(&ArrayType::MZArray).unwrap().unit, Unit::MZ);
        assert_eq!(
            arrays.get(&ArrayType::IntensityArray).unwrap().unit,
            Unit::DetectorCounts
        );
        let mzs = arrays.mzs().unwrap();
        for (mz, p) in mzs.iter().zip(peaks.iter()) {
            assert_close(*mz, p.mz(), 1e-12);
        }
        assert_eq!(&*arrays.charges().unwrap(), &[1, 2, 3]);
        assert_eq!(&*arrays.intensities().unwrap(), &[500.0, 250.0, 75.0]);
    }

    #[test]
    fn test_deconvoluted_peak_try_from_arrays() {
        let peaks = deconvoluted();
        let arrays = DeconvolutedPeak::as_arrays(&peaks);
        assert_eq!(
            DeconvolutedPeak::has_arrays_for(&arrays),
            ArraysAvailable::Ok
        );
        let roundtripped = DeconvolutedPeak::try_from_arrays(&arrays).unwrap();
        assert_eq!(roundtripped.len(), peaks.len());
        for (i, (p, e)) in roundtripped.iter().zip(peaks.iter()).enumerate() {
            // `DeconvolutedPeak::mz` uses `mzpeaks`' proton mass while `neutral_mass`
            // here uses `crate::utils`', which differ at the 1e-7 place.
            assert_close(p.neutral_mass, e.neutral_mass, 1e-5);
            assert_eq!(p.charge, e.charge);
            assert_eq!(p.intensity, e.intensity);
            assert_eq!(p.index, i as u32);
        }
    }

    #[test]
    fn test_deconvoluted_peak_try_from_arrays_missing_charge() {
        let arrays = CentroidPeak::as_arrays(&centroids());
        assert_eq!(
            DeconvolutedPeak::has_arrays_for(&arrays),
            ArraysAvailable::MissingArrays(vec![ArrayType::ChargeArray])
        );
        assert!(matches!(
            DeconvolutedPeak::try_from_arrays(&arrays),
            Err(ArrayRetrievalError::NotFound(ArrayType::ChargeArray))
        ));
    }

    // Feature<MZ, IonMobility>

    #[test]
    fn test_feature_as_arrays() {
        let features = im_features();
        let arrays = Feature::as_arrays(&features);
        let included = features[0].arrays_included().unwrap();
        assert_eq!(arrays.len(), included.len());
        for array_type in included.iter() {
            assert!(arrays.has_array(array_type), "missing {array_type:?}");
        }
        assert_eq!(arrays.get(&ArrayType::MZArray).unwrap().unit, Unit::MZ);
        assert_eq!(
            arrays.get(&ArrayType::IntensityArray).unwrap().unit,
            Unit::DetectorCounts
        );

        // Points are flattened and sorted by m/z, then ion mobility
        assert_eq!(
            &*arrays.mzs().unwrap(),
            &[500.0, 500.01, 500.02, 700.0, 700.01]
        );
        assert_eq!(
            &*arrays.intensities().unwrap(),
            &[10.0, 20.0, 15.0, 5.0, 8.0]
        );
        let (ims, im_type) = arrays.ion_mobility().unwrap();
        assert_eq!(im_type, ArrayType::RawIonMobilityArray);
        assert_eq!(&*ims, &[0.8, 0.9, 1.0, 0.85, 0.9]);
        assert_eq!(marker_values(&arrays), vec![0, 0, 0, 1, 1]);
    }

    #[test]
    fn test_feature_as_arrays_sorts_interleaved_points() {
        let features = vec![
            Feature::new(vec![600.0, 400.0], vec![0.8, 0.9], vec![1.0, 2.0]),
            Feature::new(vec![500.0], vec![0.85], vec![3.0]),
        ];
        let arrays = Feature::as_arrays(&features);
        assert_eq!(&*arrays.mzs().unwrap(), &[400.0, 500.0, 600.0]);
        assert_eq!(&*arrays.ion_mobility().unwrap().0, &[0.9, 0.85, 0.8]);
        assert_eq!(&*arrays.intensities().unwrap(), &[2.0, 3.0, 1.0]);
        assert_eq!(marker_values(&arrays), vec![0, 1, 0]);
    }

    #[test]
    fn test_feature_try_from_arrays() {
        let features = im_features();
        let arrays = Feature::as_arrays(&features);
        assert_eq!(
            Feature::<MZ, IonMobility>::has_arrays_for(&arrays),
            ArraysAvailable::Ok
        );
        let roundtripped = Feature::<MZ, IonMobility>::try_from_arrays(&arrays).unwrap();
        assert_eq!(roundtripped, features);
    }

    #[test]
    fn test_feature_try_from_arrays_accepts_other_raw_im_arrays() {
        let features = im_features();
        let source = Feature::as_arrays(&features);
        for im_type in [
            ArrayType::RawDriftTimeArray,
            ArrayType::RawInverseReducedIonMobilityArray,
        ] {
            let mut arrays = BinaryArrayMap::new();
            for (k, v) in source.iter() {
                let mut v = v.clone();
                if *k == ArrayType::RawIonMobilityArray {
                    v.name = im_type.clone();
                }
                arrays.add(v);
            }
            let roundtripped = Feature::<MZ, IonMobility>::try_from_arrays(&arrays).unwrap();
            assert_eq!(roundtripped, features, "failed for {im_type:?}");
        }
    }

    #[test]
    fn test_feature_try_from_arrays_empty() {
        let arrays = Feature::<MZ, IonMobility>::as_arrays(&[]);
        let features = Feature::<MZ, IonMobility>::try_from_arrays(&arrays).unwrap();
        assert!(features.is_empty());
    }

    #[test]
    fn test_feature_try_from_arrays_missing() {
        let arrays = CentroidPeak::as_arrays(&centroids());
        match Feature::<MZ, IonMobility>::has_arrays_for(&arrays) {
            ArraysAvailable::MissingArrays(missing) => {
                assert_eq!(missing.len(), 2);
                assert!(missing.contains(&ArrayType::RawIonMobilityArray));
                assert!(missing.contains(&ArrayType::nonstandard(FEATURE_ID)));
            }
            other => panic!("Expected missing arrays, got {other:?}"),
        }
        assert!(matches!(
            Feature::<MZ, IonMobility>::try_from_arrays(&arrays),
            Err(ArrayRetrievalError::NotFound(
                ArrayType::RawIonMobilityArray
            ))
        ));

        // Ion mobility present, but no feature identifier array
        let mut arrays = Feature::as_arrays(&im_features());
        let mut without_marker = BinaryArrayMap::new();
        for (k, v) in arrays.iter_mut() {
            if *k != ArrayType::nonstandard(FEATURE_ID) {
                without_marker.add(v.clone());
            }
        }
        assert!(matches!(
            Feature::<MZ, IonMobility>::try_from_arrays(&without_marker),
            Err(ArrayRetrievalError::NotFound(
                ArrayType::NonStandardDataArray { .. }
            ))
        ));
    }

    // ChargedFeature<Mass, IonMobility>

    #[test]
    fn test_charged_feature_as_arrays() {
        let features = charged_im_features();
        let arrays = ChargedFeature::as_arrays(&features);
        let included = features[0].arrays_included().unwrap();
        assert_eq!(arrays.len(), included.len());
        for array_type in included.iter() {
            assert!(arrays.has_array(array_type), "missing {array_type:?}");
        }
        assert_eq!(arrays.get(&ArrayType::MZArray).unwrap().unit, Unit::MZ);
        assert_eq!(
            arrays.get(&ArrayType::IntensityArray).unwrap().unit,
            Unit::DetectorCounts
        );

        // Feature 0 (z=2) has m/z ~501, feature 1 (z=3) has m/z ~467.7, so the
        // second feature's points sort first.
        let expected_mzs: Vec<f64> = [
            (1400.0, 3),
            (1400.03, 3),
            (1000.0, 2),
            (1000.02, 2),
            (1000.04, 2),
        ]
        .into_iter()
        .map(|(m, z)| mass_charge_ratio(m, z))
        .collect();
        let mzs = arrays.mzs().unwrap();
        assert_eq!(mzs.len(), expected_mzs.len());
        for (mz, e) in mzs.iter().zip(expected_mzs.iter()) {
            assert_close(*mz, *e, 1e-12);
        }
        assert_eq!(&*arrays.charges().unwrap(), &[3, 3, 2, 2, 2]);
        assert_eq!(
            &*arrays.ion_mobility().unwrap().0,
            &[0.85, 0.9, 0.8, 0.9, 1.0]
        );
        assert_eq!(
            &*arrays.intensities().unwrap(),
            &[5.0, 8.0, 10.0, 20.0, 15.0]
        );
        assert_eq!(marker_values(&arrays), vec![1, 1, 0, 0, 0]);
    }

    #[test]
    fn test_charged_feature_try_from_arrays() {
        let features = charged_im_features();
        let arrays = ChargedFeature::as_arrays(&features);
        assert_eq!(
            ChargedFeature::<Mass, IonMobility>::has_arrays_for(&arrays),
            ArraysAvailable::Ok
        );
        let roundtripped = ChargedFeature::<Mass, IonMobility>::try_from_arrays(&arrays).unwrap();
        assert_charged_features_close(&roundtripped, &features);
    }

    #[test]
    fn test_charged_feature_try_from_arrays_empty() {
        let arrays = ChargedFeature::<Mass, IonMobility>::as_arrays(&[]);
        let features = ChargedFeature::<Mass, IonMobility>::try_from_arrays(&arrays).unwrap();
        assert!(features.is_empty());
    }

    #[test]
    fn test_charged_feature_try_from_arrays_missing_charge() {
        let arrays = Feature::as_arrays(&im_features());
        assert_eq!(
            ChargedFeature::<Mass, IonMobility>::has_arrays_for(&arrays),
            ArraysAvailable::MissingArrays(vec![ArrayType::ChargeArray])
        );
        assert!(matches!(
            ChargedFeature::<Mass, IonMobility>::try_from_arrays(&arrays),
            Err(ArrayRetrievalError::NotFound(ArrayType::ChargeArray))
        ));
    }

    // 3D layouts

    #[test]
    fn test_feature_identifier_count() {
        let key = ArrayType::nonstandard(FEATURE_ID);

        let arrays = Feature::as_arrays_3d(&im_features());
        // Four distinct ion mobility values, two features
        assert_eq!(feature_identifier_count(&arrays, &key).unwrap(), (2, 4));

        let empty = BinaryArrayMap3D::default();
        assert_eq!(feature_identifier_count(&empty, &key).unwrap(), (0, 0));

        let other_key = ArrayType::nonstandard("not present");
        assert_eq!(
            feature_identifier_count(&arrays, &other_key).unwrap(),
            (0, 0)
        );
    }

    #[test]
    fn test_feature_as_arrays_3d() {
        let arrays = Feature::as_arrays_3d(&im_features());
        assert_eq!(arrays.ion_mobility_type, ArrayType::RawIonMobilityArray);
        assert_eq!(arrays.ion_mobility_dimension, vec![0.8, 0.85, 0.9, 1.0]);

        let layer = arrays.get_ion_mobility(0.9).unwrap();
        assert_eq!(&*layer.mzs().unwrap(), &[500.01, 700.01]);
        assert_eq!(&*layer.intensities().unwrap(), &[20.0, 8.0]);
        assert_eq!(marker_values(layer), vec![0, 1]);

        let layer = arrays.get_ion_mobility(0.85).unwrap();
        assert_eq!(&*layer.mzs().unwrap(), &[700.0]);
        assert_eq!(marker_values(layer), vec![1]);
    }

    #[test]
    fn test_feature_try_from_arrays_3d() {
        let features = im_features();
        let arrays = Feature::as_arrays_3d(&features);
        assert_eq!(
            Feature::<MZ, IonMobility>::has_arrays_3d_for(&arrays),
            ArraysAvailable::Ok
        );
        let roundtripped = Feature::<MZ, IonMobility>::try_from_arrays_3d(&arrays).unwrap();
        assert_eq!(roundtripped, features);
        assert_eq!(
            Feature::<MZ, IonMobility>::from_arrays_3d(&arrays),
            features
        );
    }

    #[test]
    fn test_feature_has_arrays_3d_for_missing() {
        let source = Feature::as_arrays(&im_features());
        let mut without_marker = BinaryArrayMap::new();
        for (k, v) in source.iter() {
            if *k != ArrayType::nonstandard(FEATURE_ID) {
                without_marker.add(v.clone());
            }
        }
        let arrays: BinaryArrayMap3D = without_marker.try_into().unwrap();
        assert_eq!(
            Feature::<MZ, IonMobility>::has_arrays_3d_for(&arrays),
            ArraysAvailable::MissingArrays(vec![ArrayType::nonstandard(FEATURE_ID)])
        );
    }

    #[test]
    fn test_feature_has_arrays_3d_for_split_across_layers() {
        // Every required array appears in some layer, but no layer has all of them
        let mut layer_a = BinaryArrayMap::new();
        let mut mz_array =
            DataArray::from_name_and_type(&ArrayType::MZArray, BinaryDataArrayType::Float64);
        mz_array.push(500.0f64).unwrap();
        let mut intensity_array =
            DataArray::from_name_and_type(&ArrayType::IntensityArray, BinaryDataArrayType::Float32);
        intensity_array.push(10.0f32).unwrap();
        layer_a.add(mz_array.clone());
        layer_a.add(intensity_array);

        let mut layer_b = BinaryArrayMap::new();
        let mut marker_array = DataArray::from_name_and_type(
            &ArrayType::nonstandard(FEATURE_ID),
            BinaryDataArrayType::Int32,
        );
        marker_array.push(0i32).unwrap();
        layer_b.add(mz_array);
        layer_b.add(marker_array);

        let arrays = BinaryArrayMap3D::from_ion_mobility_dimension_and_arrays(
            vec![0.8, 0.9],
            ArrayType::RawIonMobilityArray,
            Unit::Unknown,
            vec![layer_a, layer_b],
        );
        assert_eq!(
            Feature::<MZ, IonMobility>::has_arrays_3d_for(&arrays),
            ArraysAvailable::MissingArrays(vec![
                ArrayType::IntensityArray,
                ArrayType::nonstandard(FEATURE_ID),
            ])
        );
    }

    #[test]
    fn test_feature_has_arrays_3d_for_no_layers() {
        let arrays = BinaryArrayMap3D::default();
        assert_eq!(
            Feature::<MZ, IonMobility>::has_arrays_3d_for(&arrays),
            ArraysAvailable::MissingArrays(vec![
                ArrayType::MZArray,
                ArrayType::IntensityArray,
                ArrayType::nonstandard(FEATURE_ID),
            ])
        );
    }

    #[test]
    fn test_charged_feature_as_arrays_3d() {
        let arrays = ChargedFeature::as_arrays_3d(&charged_im_features());
        assert_eq!(arrays.ion_mobility_type, ArrayType::RawIonMobilityArray);
        assert_eq!(arrays.ion_mobility_dimension, vec![0.8, 0.85, 0.9, 1.0]);

        let layer = arrays.get_ion_mobility(0.9).unwrap();
        assert_eq!(&*layer.charges().unwrap(), &[3, 2]);
        assert_eq!(&*layer.intensities().unwrap(), &[8.0, 20.0]);
        assert_eq!(marker_values(layer), vec![1, 0]);
    }

    #[test]
    fn test_charged_feature_try_from_arrays_3d() {
        let features = charged_im_features();
        let arrays = ChargedFeature::as_arrays_3d(&features);
        assert_eq!(
            ChargedFeature::<Mass, IonMobility>::has_arrays_3d_for(&arrays),
            ArraysAvailable::Ok
        );
        let roundtripped =
            ChargedFeature::<Mass, IonMobility>::try_from_arrays_3d(&arrays).unwrap();
        assert_charged_features_close(&roundtripped, &features);
    }

    // Ion mobility-aware peaks

    fn im_centroids() -> Vec<IonMobilityAwareCentroidPeak> {
        vec![
            IonMobilityAwareCentroidPeak::new(100.5, 0.8, 300.0, 0),
            IonMobilityAwareCentroidPeak::new(200.25, 0.95, 1200.0, 1),
            IonMobilityAwareCentroidPeak::new(350.125, 1.1, 50.0, 2),
        ]
    }

    fn im_deconvoluted() -> Vec<IonMobilityAwareDeconvolutedPeak> {
        vec![
            IonMobilityAwareDeconvolutedPeak::new(998.5, 0.8, 1, 500.0, 0),
            IonMobilityAwareDeconvolutedPeak::new(1500.75, 0.95, 2, 250.0, 1),
            IonMobilityAwareDeconvolutedPeak::new(2400.0, 1.1, 3, 75.0, 2),
        ]
    }

    #[test]
    fn test_im_centroid_peak_as_arrays() {
        let peaks = im_centroids();
        let arrays = IonMobilityAwareCentroidPeak::as_arrays(&peaks);
        let included = peaks[0].arrays_included().unwrap();
        assert_eq!(arrays.len(), included.len());
        for array_type in included.iter() {
            assert!(arrays.has_array(array_type), "missing {array_type:?}");
        }
        assert_eq!(&*arrays.mzs().unwrap(), &[100.5, 200.25, 350.125]);
        assert_eq!(&*arrays.intensities().unwrap(), &[300.0, 1200.0, 50.0]);
        let (ims, im_type) = arrays.ion_mobility().unwrap();
        assert_eq!(im_type, ArrayType::MeanIonMobilityArray);
        assert_eq!(&*ims, &[0.8, 0.95, 1.1]);
    }

    #[test]
    fn test_im_centroid_peak_try_from_arrays() {
        let peaks = im_centroids();
        let arrays = IonMobilityAwareCentroidPeak::as_arrays(&peaks);
        assert_eq!(
            IonMobilityAwareCentroidPeak::has_arrays_for(&arrays),
            ArraysAvailable::Ok
        );
        let roundtripped = IonMobilityAwareCentroidPeak::try_from_arrays(&arrays).unwrap();
        assert_eq!(roundtripped, peaks);
    }

    #[test]
    fn test_im_centroid_peak_try_from_arrays_missing() {
        let arrays = CentroidPeak::as_arrays(&centroids());
        assert_eq!(
            IonMobilityAwareCentroidPeak::has_arrays_for(&arrays),
            ArraysAvailable::MissingArrays(vec![ArrayType::MeanIonMobilityArray])
        );
        assert!(matches!(
            IonMobilityAwareCentroidPeak::try_from_arrays(&arrays),
            Err(ArrayRetrievalError::NotFound(_))
        ));
    }

    #[test]
    fn test_im_deconvoluted_peak_as_arrays() {
        let peaks = im_deconvoluted();
        let arrays = IonMobilityAwareDeconvolutedPeak::as_arrays(&peaks);
        let included = peaks[0].arrays_included().unwrap();
        assert_eq!(arrays.len(), included.len());
        for array_type in included.iter() {
            assert!(arrays.has_array(array_type), "missing {array_type:?}");
        }
        let mzs = arrays.mzs().unwrap();
        for (mz, p) in mzs.iter().zip(peaks.iter()) {
            assert_close(*mz, p.mz(), 1e-12);
        }
        assert_eq!(&*arrays.charges().unwrap(), &[1, 2, 3]);
        assert_eq!(&*arrays.intensities().unwrap(), &[500.0, 250.0, 75.0]);
        let (ims, im_type) = arrays.ion_mobility().unwrap();
        assert_eq!(im_type, ArrayType::MeanIonMobilityArray);
        assert_eq!(&*ims, &[0.8, 0.95, 1.1]);
    }

    #[test]
    fn test_im_deconvoluted_peak_try_from_arrays() {
        let peaks = im_deconvoluted();
        let arrays = IonMobilityAwareDeconvolutedPeak::as_arrays(&peaks);
        assert_eq!(
            IonMobilityAwareDeconvolutedPeak::has_arrays_for(&arrays),
            ArraysAvailable::Ok
        );
        let roundtripped = IonMobilityAwareDeconvolutedPeak::try_from_arrays(&arrays).unwrap();
        assert_eq!(roundtripped.len(), peaks.len());
        for (i, (p, e)) in roundtripped.iter().zip(peaks.iter()).enumerate() {
            // See `test_deconvoluted_peak_try_from_arrays` for the tolerance
            assert_close(p.neutral_mass, e.neutral_mass, 1e-5);
            assert_eq!(p.ion_mobility, e.ion_mobility);
            assert_eq!(p.charge, e.charge);
            assert_eq!(p.intensity, e.intensity);
            assert_eq!(p.index, i as u32);
        }
    }

    #[test]
    fn test_im_deconvoluted_peak_try_from_arrays_missing() {
        let arrays = DeconvolutedPeak::as_arrays(&deconvoluted());
        assert_eq!(
            IonMobilityAwareDeconvolutedPeak::has_arrays_for(&arrays),
            ArraysAvailable::MissingArrays(vec![ArrayType::MeanIonMobilityArray])
        );
        assert!(IonMobilityAwareDeconvolutedPeak::try_from_arrays(&arrays).is_err());
    }

    // mzsignal

    #[cfg(feature = "mzsignal")]
    fn fitted_peaks() -> Vec<mzsignal::FittedPeak> {
        vec![
            mzsignal::FittedPeak::new(100.5, 300.0, 0, 3.5, 0.01),
            mzsignal::FittedPeak::new(200.25, 1200.0, 1, 12.0, 0.02),
        ]
    }

    #[cfg(feature = "mzsignal")]
    #[test]
    fn test_fitted_peak_as_arrays() {
        let peaks = fitted_peaks();
        let arrays = mzsignal::FittedPeak::as_arrays(&peaks);
        let included = peaks[0].arrays_included().unwrap();
        assert_eq!(arrays.len(), included.len());
        for array_type in included.iter() {
            assert!(arrays.has_array(array_type), "missing {array_type:?}");
        }
        assert_eq!(&*arrays.mzs().unwrap(), &[100.5, 200.25]);
        assert_eq!(&*arrays.intensities().unwrap(), &[300.0, 1200.0]);
        assert_eq!(
            &*arrays
                .get(&ArrayType::SignalToNoiseArray)
                .unwrap()
                .to_f32()
                .unwrap(),
            &[3.5, 12.0]
        );
    }

    #[cfg(feature = "mzsignal")]
    #[test]
    fn test_fitted_peak_try_from_arrays() {
        let peaks = fitted_peaks();
        let arrays = mzsignal::FittedPeak::as_arrays(&peaks);
        assert_eq!(
            mzsignal::FittedPeak::has_arrays_for(&arrays),
            ArraysAvailable::Ok
        );
        let roundtripped = mzsignal::FittedPeak::try_from_arrays(&arrays).unwrap();
        assert_eq!(roundtripped.len(), peaks.len());
        for (i, (p, e)) in roundtripped.iter().zip(peaks.iter()).enumerate() {
            assert_eq!(p.mz, e.mz);
            assert_eq!(p.intensity, e.intensity);
            assert_eq!(p.index, i as u32);
            assert_eq!(p.signal_to_noise, e.signal_to_noise);
            assert_eq!(p.full_width_at_half_max, 0.0);
        }
    }

    #[cfg(feature = "mzsignal")]
    #[test]
    fn test_fitted_peak_try_from_arrays_without_snr() {
        let arrays = CentroidPeak::as_arrays(&centroids());
        let peaks = mzsignal::FittedPeak::try_from_arrays(&arrays).unwrap();
        assert_eq!(peaks.len(), 3);
        for (p, e) in peaks.iter().zip(centroids().iter()) {
            assert_eq!(p.mz, e.mz);
            assert_eq!(p.intensity, e.intensity);
            assert_eq!(p.signal_to_noise, 0.0);
        }
    }

    // IonMobilityUnitPeak

    fn drift_time_centroids() -> Vec<DriftTimeCentroidPeak> {
        [(100.5, 300.0, 12.5), (200.25, 1200.0, 14.0), (350.125, 50.0, 20.75)]
            .into_iter()
            .enumerate()
            .map(|(i, (mz, intensity, ion_mobility))| {
                IonMobilityAwareCentroidPeak {
                    mz,
                    intensity,
                    index: i as u32,
                    ion_mobility,
                }
                .into()
            })
            .collect()
    }

    #[test]
    fn test_ion_mobility_unit_peak_roundtrip() {
        let peaks = drift_time_centroids();
        let arrays = DriftTimeCentroidPeak::as_arrays(&peaks);

        let im_array = arrays.get(&ArrayType::MeanDriftTimeArray).unwrap();
        assert_eq!(im_array.unit, Unit::Millisecond);

        let roundtripped = DriftTimeCentroidPeak::try_from_arrays(&arrays).unwrap();
        assert_eq!(roundtripped.len(), peaks.len());
        for (p, e) in roundtripped.iter().zip(peaks.iter()) {
            assert_eq!(p.0.mz, e.0.mz);
            assert_eq!(p.0.intensity, e.0.intensity);
            assert_eq!(p.0.ion_mobility, e.0.ion_mobility);
        }
    }

    #[test]
    fn test_ion_mobility_unit_peak_wrong_array_type() {
        let arrays = DriftTimeCentroidPeak::as_arrays(&drift_time_centroids());

        assert_eq!(
            InverseReducedIonMobilityCentroidPeak::try_from_arrays(&arrays),
            Err(ArrayRetrievalError::NotFound(
                ArrayType::MeanInverseReducedIonMobilityArray
            ))
        );
    }

    #[test]
    fn test_ion_mobility_unit_peak_wrong_unit() {
        let mut arrays = DriftTimeCentroidPeak::as_arrays(&drift_time_centroids());
        arrays.get_mut(&ArrayType::MeanDriftTimeArray).unwrap().unit = Unit::Second;

        assert_eq!(
            DriftTimeCentroidPeak::try_from_arrays(&arrays),
            Err(ArrayRetrievalError::UnitMismatch(
                ArrayType::MeanDriftTimeArray,
                Unit::Millisecond,
                Unit::Second,
            ))
        );
    }

    #[test]
    fn test_ion_mobility_unit_peak_unknown_unit_accepted() {
        let peaks = drift_time_centroids();
        let mut arrays = DriftTimeCentroidPeak::as_arrays(&peaks);
        arrays.get_mut(&ArrayType::MeanDriftTimeArray).unwrap().unit = Unit::Unknown;

        let decoded = DriftTimeCentroidPeak::try_from_arrays(&arrays).unwrap();
        assert_eq!(decoded.len(), peaks.len());
    }
}
