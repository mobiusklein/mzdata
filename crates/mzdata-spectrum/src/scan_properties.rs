use std::borrow::Cow;
use std::collections::{HashMap, HashSet};
use std::fmt::Display;

use log::warn;
use num_traits::Float;

// use super::spectrum_types::{CentroidPeakAdapting, DeconvolutedPeakAdapting, SpectrumLike};
// use crate::io::traits::SpectrumSource;
use crate::params::{
    AccessionIntCode, CURIE, ControlledVocabulary, Param, ParamDescribed, ParamLike, ParamValue,
    Unit,
};
use mzdata_meta::{
    DissociationEnergy, DissociationEnergyBuilderState, DissociationEnergyConversionError,
    DissociationMethodTerm,
};
use mzdata_param::{
    ParamList, ValueRef, curie, find_param_method, impl_param_described,
    impl_param_described_deferred,
};

/**
Describe the initialization stage of an isolation window
*/
#[derive(Debug, Clone, Copy, Default)]
#[repr(i8)]
pub enum IsolationWindowState {
    /// The isolation window hasn't been populated at all yet
    #[default]
    Unknown = 0,
    /// The isolation window is defined in terms of offsets relative
    /// to an isolation target
    Offset,
    /// The isolation window is defined in terms of absolute bounds. This
    /// configuration uses deprecated controlled vocabulary terms.
    Explicit,
    /// The isolation window is completely specified, either in terms of the
    /// isolation target with optional relative boundaries or explicit boundaries
    Complete,
    /// No isolation is explicitly specified, meaning all ions were fragmented,
    /// intentionally selecting everything.
    NoIsolation,
}

impl Display for IsolationWindowState {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{:?}", self)
    }
}

#[derive(Debug, Default, Clone, Copy)]
enum BoundSet<T> {
    #[default]
    None,
    Offset(T),
    Explicit(T),
}

/// A helper type that aggregates state to eventually construct an [`IsolationWindow`].
///
/// If relative offsets are used, they will materialize +/- relative to [`Self::target`].
/// If the deprecated absolute limits are used, they are taken as-is. The relative and
/// absolute APIs should not be mixed as the state machine does not track absolute/relative
/// bounds independently.
///
/// ```
/// use mzdata_spectrum::{IsolationWindow, IsolationWindowBuilder};
///
/// let state = IsolationWindowBuilder::default()
///     .lower_offset(2.0)
///     .upper_offset(3.0)
///     .target(500.0).build();
/// assert_eq!(state.lower_bound, 498.0);
/// assert_eq!(state.upper_bound, 503.0);
/// assert_eq!(state.target, 500.0);
/// ```

#[derive(Debug, Default)]
pub struct IsolationWindowBuilder {
    lower_bound: BoundSet<f32>,
    target: Option<f32>,
    upper_bound: BoundSet<f32>,
    flags: IsolationWindowState,
    params: ParamList,
    unit: Unit,
}

impl IsolationWindowBuilder {
    /// Set the lower offset relative to the [`Self::target`]
    pub fn lower_offset(&mut self, lower_bound: f32) -> &mut Self {
        match self.lower_bound {
            BoundSet::Offset(value) | BoundSet::Explicit(value) => {
                log::error!(
                    "Received multiple values for isolation window lower offset, had {value}, got {:?}",
                    self.lower_bound
                );
                self.lower_bound = BoundSet::Offset(lower_bound)
            }
            BoundSet::None => {
                self.lower_bound = BoundSet::Offset(lower_bound);
            }
        }
        self
    }

    /// Set the upper offset relative to the [`Self::target`]
    pub fn upper_offset(&mut self, upper_bound: f32) -> &mut Self {
        match self.upper_bound {
            BoundSet::Offset(value) | BoundSet::Explicit(value) => {
                log::error!(
                    "Received multiple values for isolation window upper offset, had {value}, got {:?}",
                    self.upper_bound
                );
                self.upper_bound = BoundSet::Offset(upper_bound)
            }
            BoundSet::None => {
                self.upper_bound = BoundSet::Offset(upper_bound);
            }
        }
        self
    }

    /// Set the explicit upper limit
    pub fn upper_limit(&mut self, upper_bound: f32) -> &mut Self {
        match self.upper_bound {
            BoundSet::Offset(value) | BoundSet::Explicit(value) => {
                log::error!(
                    "Received multiple values for isolation window upper offset, had {value}, got {:?}",
                    self.upper_bound
                );
                self.upper_bound = BoundSet::Explicit(upper_bound)
            }
            BoundSet::None => {
                self.upper_bound = BoundSet::Explicit(upper_bound);
            }
        }
        self
    }

    /// Set the explicit lower limit
    pub fn lower_limit(&mut self, lower_bound: f32) -> &mut Self {
        match self.lower_bound {
            BoundSet::Offset(value) | BoundSet::Explicit(value) => {
                log::error!(
                    "Received multiple values for isolation window lower offset, had {value}, got {:?}",
                    self.lower_bound
                );
                self.lower_bound = BoundSet::Explicit(lower_bound)
            }
            BoundSet::None => {
                self.lower_bound = BoundSet::Explicit(lower_bound);
            }
        }
        self
    }

    /// Set the target value
    pub fn target(&mut self, target: f32) -> &mut Self {
        match self.target.as_mut() {
            Some(value) => {
                log::error!(
                    "Received multiple values for isolation window target, had {value}, got {target}"
                );
            }
            None => self.target = Some(target),
        }
        self
    }

    /// Set no isolation, MSe/all ions fragmentation
    pub const fn no_isolation(&mut self) -> &mut Self {
        self.flags = IsolationWindowState::NoIsolation;
        self
    }

    /// Set the isolation window unit
    pub const fn unit(&mut self, unit: Unit) -> &mut Self {
        if unit.is_unknown() {
            return self;
        }
        self.unit = unit;
        self
    }

    /// Add a [`Param`]
    pub fn param(&mut self, param: Param) -> &mut Self {
        self.params.add_param(param);
        self
    }

    /// Consume the builder to create an [`IsolationWindow`]
    pub fn build(self) -> IsolationWindow {
        let mut state = IsolationWindow::default();
        state.flags = self.flags;
        state.unit = self.unit;
        if !self.params.is_empty() {
            state.params = Some(Box::new(self.params))
        }
        if let Some(target) = self.target {
            state.target = target;
            let mut i = 2;
            match self.lower_bound {
                BoundSet::None => {
                    i -= 1;
                    state.lower_bound = target;
                },
                BoundSet::Offset(lower) => state.lower_bound = target - lower,
                BoundSet::Explicit(lower) => state.lower_bound = lower,
            }

            match self.upper_bound {
                BoundSet::None => {
                    i -= 1;
                    state.upper_bound = target;
                },
                BoundSet::Offset(upper) => state.upper_bound = target + upper,
                BoundSet::Explicit(upper) => state.upper_bound = upper,
            }

            if !matches!(state.flags, IsolationWindowState::NoIsolation) {
                if i == 2 {
                    state.flags = IsolationWindowState::Complete;
                } else {
                    if matches!(self.lower_bound, BoundSet::Offset(_))
                        || matches!(self.upper_bound, BoundSet::Offset(_))
                    {
                        state.flags = IsolationWindowState::Offset;
                    } else if matches!(self.lower_bound, BoundSet::Explicit(_))
                        || matches!(self.upper_bound, BoundSet::Explicit(_))
                    {
                        state.flags = IsolationWindowState::Explicit;
                    }
                }
            }
        } else {
            match self.lower_bound {
                BoundSet::None => {}
                BoundSet::Offset(lower) => log::warn!(
                    "Building isolation window without target, got relative lower offset {0} without target",
                    lower
                ),
                BoundSet::Explicit(lower) => state.lower_bound = lower,
            }

            match self.upper_bound {
                BoundSet::None => {}
                BoundSet::Offset(upper) => log::warn!(
                    "Building isolation window without target, got relative upper offset {0} without target",
                    upper
                ),
                BoundSet::Explicit(upper) => state.upper_bound = upper,
            }
        }

        state
    }
}

impl From<IsolationWindowBuilder> for IsolationWindow {
    fn from(value: IsolationWindowBuilder) -> Self {
        value.build()
    }
}

#[derive(Default, Debug, Clone)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
/// The interval around the precursor ion that was isolated in the precursor scan.
/// Although an isolation window may be specified either with explicit bounds or
/// offsets from the target, this data structure always uses explicit bounds once
/// it is in a [`IsolationWindowState::Complete`]. If [`Self::flags`] is
/// [`IsolationWindowState::NoIsolation`], then the assumption is that the bounds
/// are undefined and that there is no target.
pub struct IsolationWindow {
    /// The recorded isolation window target m/z, which may actually be outside the window
    pub target: f32,
    /// The lower m/z boundary of the isolation window.
    pub lower_bound: f32,
    /// The upper m/z boundary of the isolation window.
    pub upper_bound: f32,
    /// Describes the decision making process used to establish the bounds of the
    /// window from the source file.
    #[cfg_attr(feature = "serde", serde(skip))]
    pub flags: IsolationWindowState,
    unit: Unit,
    params: Option<Box<Vec<Param>>>,
}

impl IsolationWindow {
    pub const fn new(
        target: f32,
        lower_bound: f32,
        upper_bound: f32,
        flags: IsolationWindowState,
    ) -> Self {
        Self {
            target,
            lower_bound,
            upper_bound,
            flags,
            unit: Unit::Unknown,
            params: None,
        }
    }

    /// Get the unit of the isolation window
    pub const fn unit(&self) -> Unit {
        self.unit
    }

    /// Get mutable access to unit of the isolation window
    pub const fn unit_mut(&mut self) -> &mut Unit {
        &mut self.unit
    }

    /// Create an isolation window that is in the "no isolation" state.
    pub const fn full() -> Self {
        Self::new(0.0, 0.0, 0.0, IsolationWindowState::NoIsolation)
    }

    /// Check if there is a registered intent to isolate nothing
    pub const fn has_isolation(&self) -> bool {
        !matches!(self.flags, IsolationWindowState::NoIsolation)
    }

    /// Create a new isolation window around `target` with width `radius`
    /// units above and below the `target`
    pub const fn around(target: f32, radius: f32) -> Self {
        let lower_bound = target - radius;
        let upper_bound = target + radius;
        Self::new(
            target,
            lower_bound,
            upper_bound,
            IsolationWindowState::Complete,
        )
    }

    /// Test if `point` is within the isolation window
    pub fn contains<F: Float>(&self, point: F) -> bool {
        let point = point.to_f32().unwrap();
        self.lower_bound <= point && point <= self.upper_bound
    }

    /// Check if the isolation window has any width, or is just a single point at the
    /// target. This often means that the bounds are unknown or unspecified. This is
    /// distinct from [`Self::has_isolation`]
    pub const fn is_empty(&self) -> bool {
        self.lower_bound == 0.0 && self.upper_bound == 0.0 && self.has_isolation()
    }
}

impl_param_described_deferred!(IsolationWindow);

impl PartialEq for IsolationWindow {
    fn eq(&self, other: &Self) -> bool {
        self.target == other.target
            && self.lower_bound == other.lower_bound
            && self.upper_bound == other.upper_bound
    }
}

/// The m/z range which was scanned
#[derive(Default, Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct ScanWindow {
    /// The minimum m/z scanned
    pub lower_bound: f32,
    /// The maximum m/z scanned
    pub upper_bound: f32,
}

impl ScanWindow {
    pub const fn new(lower_bound: f32, upper_bound: f32) -> Self {
        Self {
            lower_bound,
            upper_bound,
        }
    }

    /// Test if `point` is between [`Self::lower_bound`] and [`Self::upper_bound`]
    pub fn contains<F: Float>(&self, point: F) -> bool {
        let point = point.to_f32().unwrap();
        self.lower_bound <= point && point <= self.upper_bound
    }

    /// Test if [`Self::lower_bound`] and [`Self::upper_bound`] are both equal to 0.
    pub fn is_empty(&self) -> bool {
        self.lower_bound == 0.0 && self.upper_bound == 0.0
    }
}

type ScanWindowList = Vec<ScanWindow>;

#[derive(Default, Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
/// Describes a single scan event. Unless additional post-processing is done,
/// there is usually only one event per spectrum.
pub struct ScanEvent {
    /// When did the scan start acquisition relative to the run start, in minutes
    pub start_time: f64,
    /// The time spent filling the ion trapping device, in milliseconds
    pub injection_time: f32,
    /// The windows of the primary axis covered by this event
    pub scan_windows: ScanWindowList,
    /// The identifier of the [`InstrumentConfiguration`](crate::meta::InstrumentConfiguration) associated
    /// with the event
    pub instrument_configuration_id: u32,
    /// Lazily initialized [`ParamList`]
    pub params: Option<Box<ParamList>>,
    /// The identifier for another spectrum in the current run or another file.
    pub spectrum_reference: Option<Box<str>>,
}

pub(crate) const ION_MOBILITY_SCAN_TERMS: [CURIE; 4] = [
    // ion mobility drift time
    curie!(MS:1002476),
    // inverse reduced ion mobility drift time
    curie!(MS:1002815),
    // FAIMS compensation voltage
    curie!(MS:1001581),
    // SELEXION compensation voltage
    curie!(MS:1003371),
];

/// Describes an entity that may have a point-level ion mobility coordinate.
///
/// The default implementation searches for the following ion mobility kinds in attached
/// [`Param`]s:
/// - MS:1002476 ion mobility drift time (milliseconds)
/// - MS:1002815 inverse reduced ion mobility (Vs/cm^2)
/// - MS:1001581 FAIMS compensation voltage (volts)
/// - MS:1003371 SELEXION compensation voltage (volts)
pub trait IonMobilityMeasure: ParamDescribed {
    /// Get the ion mobility coordinate, if one is available.
    fn ion_mobility(&'_ self) -> Option<f64> {
        for u in ION_MOBILITY_SCAN_TERMS {
            if let Some(v) = self.get_param_by_curie(&u).map(|p| p.value()) {
                return v.to_f64().map(Some).unwrap_or_else(|e| {
                    warn!("Failed to parse ion mobility {u} value {v}: {e}");
                    None
                });
            }
        }
        None
    }

    /// Test if an ion mobility value is present
    fn has_ion_mobility(&self) -> bool {
        self.ion_mobility().is_some()
    }

    /// Get the raw [`Param`] representation of the ion mobility measure
    /// with the unit
    fn ion_mobility_type(&self) -> Option<&Param> {
        for u in ION_MOBILITY_SCAN_TERMS {
            if let Some(v) = self.get_param_by_curie(&u) {
                return Some(v);
            }
        }
        None
    }
}

pub(crate) const PRESET_SCAN_CONFIGURATION: CURIE = curie!(MS:1000616);
pub(crate) const MASS_RESOLUTION: CURIE = curie!(MS:1000011);
pub(crate) const FILTER_STRING: CURIE = curie!(MS:1000512);
pub(crate) const SCAN_TITLE: CURIE = curie!(MS:1000499);

impl ScanEvent {
    pub fn new(
        start_time: f64,
        injection_time: f32,
        scan_windows: ScanWindowList,
        instrument_configuration_id: u32,
        params: Option<Box<ParamList>>,
    ) -> Self {
        Self {
            start_time,
            injection_time,
            scan_windows,
            instrument_configuration_id,
            params,
            spectrum_reference: None,
        }
    }

    find_param_method!(
        filter_string,
        &FILTER_STRING,
        |p| { p.as_str() },
        Option<Cow<'_, str>>,
        "Fetch the filter string for this scan, if available"
    );
    find_param_method!(
        resolution,
        &MASS_RESOLUTION,
        |p| { mzdata_param::ParamLike::value(p) },
        Option<ValueRef<'_>>,
        "Get the mass resolution value, if available"
    );
    find_param_method!(
        scan_configuration,
        &PRESET_SCAN_CONFIGURATION,
        |p| { mzdata_param::ParamLike::value(p) },
        Option<ValueRef<'_>>,
        "Get the preset scan configuration identifier, if available"
    );
}

impl IonMobilityMeasure for ScanEvent {}

type ScanEventList = Vec<ScanEvent>;

/// Represents means by which a spectrum is generated using
/// one or more instrument analyzers
#[derive(Debug, Clone, Copy, Hash, PartialEq, Eq, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum ScanCombination {
    // MS:1000795
    #[default]
    NoCombination,
    // MS:1000571
    Sum,
    // MS:1000573
    Median,
}

impl Display for ScanCombination {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{:?}", self)
    }
}

impl ScanCombination {
    pub fn from_accession(
        controlled_vocabulary: ControlledVocabulary,
        accession: AccessionIntCode,
    ) -> Option<ScanCombination> {
        match controlled_vocabulary {
            ControlledVocabulary::MS => match accession {
                1000795 => Some(Self::NoCombination),
                1000571 => Some(Self::Sum),
                1000573 => Some(Self::Median),
                _ => None,
            },
            _ => None,
        }
    }

    pub const fn name(&self) -> &str {
        match self {
            ScanCombination::NoCombination => "no combination",
            ScanCombination::Sum => "sum of spectra",
            ScanCombination::Median => "median of spectra",
        }
    }

    pub const fn accession(&self) -> AccessionIntCode {
        match self {
            ScanCombination::NoCombination => 1000795,
            ScanCombination::Sum => 1000571,
            ScanCombination::Median => 1000573,
        }
    }

    pub fn to_param(&self) -> Param {
        Param {
            name: self.name().to_string(),
            value: Default::default(),
            accession: Some(self.accession()),
            controlled_vocabulary: Some(ControlledVocabulary::MS),
            unit: Unit::Unknown,
        }
    }
}

#[derive(Default, Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
/// Describe the series of acquisition events that constructed the spectrum
/// being described.
pub struct Acquisition {
    /// The list of scans that were acquired and combined to make a spectrum
    pub scans: ScanEventList,
    /// How the scans were combined to make the single spectrum.
    pub combination: ScanCombination,
    /// Lazily initialized [`ParamList`]
    pub params: Option<Box<ParamList>>,
}

impl Acquisition {
    /// Get the [`ScanEvent::start_time`] of [`Self::first_scan`] or 0.0 if empty.
    pub fn start_time(&self) -> f64 {
        self.first_scan().map(|v| v.start_time).unwrap_or_default()
    }

    /// An alias of `self.scans.first()`
    pub fn first_scan(&self) -> Option<&ScanEvent> {
        self.scans.first()
    }

    /// If the `self.scans.is_empty()`, create a new default [`ScanEvent`], and then
    /// `self.scans.first_mut()`
    pub fn first_scan_mut(&mut self) -> Option<&mut ScanEvent> {
        if self.scans.is_empty() {
            self.scans.push(ScanEvent::default());
        }
        self.scans.first_mut()
    }

    /// As [`Self::first_scan`] but for `last`
    pub fn last_scan(&self) -> Option<&ScanEvent> {
        self.scans.last()
    }

    /// As [`Self::first_scan_mut`] but for `last`. Also creates a [`ScanEvent`]
    /// if it is missing.
    pub fn last_scan_mut(&mut self) -> Option<&mut ScanEvent> {
        if self.scans.is_empty() {
            self.scans.push(ScanEvent::default());
        }
        self.scans.last_mut()
    }

    /// Get the list of [`InstrumentConfiguration::id`] referenced by this set of scans
    pub fn instrument_configuration_ids(&self) -> Vec<u32> {
        self.scans
            .iter()
            .map(|s| s.instrument_configuration_id)
            .collect()
    }

    /// The number of scans in the acquisition
    pub const fn len(&self) -> usize {
        self.scans.len()
    }

    /// An alias for `self.scans.is_empty()`
    pub fn is_empty(&self) -> bool {
        self.scans.is_empty()
    }

    /// Iterate over references in [`Self::scans`]
    pub fn iter(&self) -> std::slice::Iter<'_, ScanEvent> {
        self.scans.iter()
    }

    /// Iterate over mutable references in [`Self::scans`]
    pub fn iter_mut(&mut self) -> std::slice::IterMut<'_, ScanEvent> {
        self.scans.iter_mut()
    }
}

/// Describe the precursor ion that this entity represents
pub trait IonProperties {
    /// The selected ion m/z
    fn mz(&self) -> f64;
    /// The selected ion's estimated neutral mass, given the m/z and charge
    fn neutral_mass(&self) -> f64;
    /// The expected charge state of the selected ion, if known
    fn charge(&self) -> Option<i32>;
    fn has_charge(&self) -> bool {
        self.charge().is_some()
    }
}

#[derive(Debug, Clone, Default, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
/// Describes a single selected ion from a precursor isolation
pub struct SelectedIon {
    /// The selected ion's m/z as reported, may not be the monoisotopic peak.
    pub mz: f64,
    /// The reported intensity of the selected ion's peak
    pub intensity: f32,
    /// The reported precursor ion's charge state. May be absent in
    /// some source files.
    pub charge: Option<i32>,
    /// Additional lazily initialized [`ParamList`]
    pub params: Option<Box<ParamList>>,
}

impl IonProperties for SelectedIon {
    #[inline]
    fn mz(&self) -> f64 {
        self.mz
    }

    #[inline]
    fn neutral_mass(&self) -> f64 {
        mzdata_bindata::utils::neutral_mass(self.mz, self.charge.unwrap_or(1))
    }

    #[inline]
    fn charge(&self) -> Option<i32> {
        self.charge
    }
}

impl IonMobilityMeasure for SelectedIon {}

/// A stateful builder for [`Activation`]
#[derive(Debug, Default)]
pub struct ActivationBuilder {
    /// The dissociation methods used
    methods: Vec<DissociationMethodTerm>,
    /// The energy used to dissociate the precursor(s). This will eventually cease to be a raw `f32`.
    energy: DissociationEnergyBuilderState,
    /// Any additional [`Param`] describing the activation process
    params: ParamList,
}

impl ActivationBuilder {
    /// Consume a [`Param`] and update internal state, routing it to one of the relevant accumulators
    pub fn param<T: ParamLike + Into<Param>>(
        &mut self,
        p: T,
    ) -> Result<(), DissociationEnergyConversionError> {
        if let Some(t) = p
            .curie()
            .as_ref()
            .and_then(DissociationMethodTerm::from_curie)
        {
            self.methods.push(t);
        } else {
            if !self.energy.param_if(&p)? {
                self.params.push(p.into());
            }
        }
        Ok(())
    }

    /// Add a [`DissociationMethodTerm`] term directly without converting from a [`Param`].
    pub fn method(&mut self, method: DissociationMethodTerm) {
        self.methods.push(method)
    }

    /// Consume the builder to create [`Activation`].
    ///
    /// If no dissociation energy is provided, a default value will be used.
    pub fn build(self) -> Result<Activation, DissociationEnergyConversionError> {
        let mut this = Activation::default();
        this.methods = self.methods;
        this.params = self.params;
        this.energy = self.energy.build().or_else(|e| match e {
            DissociationEnergyConversionError::NotEnergy(_) => {
                log::warn!("No dissociation energy provided for activation. Producing default.");
                Ok(DissociationEnergy::Energy {
                    energy: 0.0,
                    unit: Unit::Electronvolt,
                })
            }
            _ => Err(e),
        })?;
        Ok(this)
    }
}

#[derive(Debug, Default, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
/// Describes the activation method used to dissociate the precursor ion
pub struct Activation {
    /// The dissociation methods used
    methods: Vec<DissociationMethodTerm>,
    /// The energy used to dissociate the precursor(s). This will eventually cease to be a raw `f32`.
    energy: DissociationEnergy,
    /// Any additional [`Param`] describing the activation process
    params: ParamList,
}

impl Activation {
    pub fn new(
        methods: Vec<DissociationMethodTerm>,
        energy: DissociationEnergy,
        params: ParamList,
    ) -> Self {
        Self {
            methods,
            energy,
            params,
        }
    }

    /// Create a new [`ActivationBuilder`] to incrementally construct an [`Activation`]
    /// instance.
    pub fn builder() -> ActivationBuilder {
        ActivationBuilder::default()
    }

    /// Get a reference to the first activation method, if it exists
    pub fn method(&self) -> Option<&DissociationMethodTerm> {
        self.methods.first()
    }

    /// The scalar energy used to dissociate the precursor(s), or an abstraction there-of.
    ///
    /// This is a compatibility method. See [`Self::dissociation_energy`] for the complete description
    pub fn energy(&self) -> f32 {
        self.energy.energy()
    }

    /// The dissociation energy's unit
    pub fn unit(&self) -> Unit {
        self.energy.unit()
    }

    /// The complete dissociation energy
    pub fn dissociation_energy(&self) -> &DissociationEnergy {
        &self.energy
    }

    /// Set the [`DissociationEnergy`] to
    pub fn set_energy(&mut self, value: impl Into<DissociationEnergy>) {
        self.energy = value.into();
    }

    /// Get a mutable reference to the first activation method, if it exists
    pub fn method_mut(&mut self) -> Option<&mut DissociationMethodTerm> {
        self.methods.first_mut()
    }

    /// Get a slice over all of the activation methods used.
    pub fn methods(&self) -> &[DissociationMethodTerm] {
        &self.methods
    }

    /// Get a mutable reference to a [`Vec`] of activation methods, which may be useful
    /// for adding or removing methods.
    pub fn methods_mut(&mut self) -> &mut Vec<DissociationMethodTerm> {
        &mut self.methods
    }

    /// Get the first supplemental method, if one exists
    pub fn supplemental_method(&self) -> Option<&DissociationMethodTerm> {
        self.methods.iter().find(|t| t.is_supplemental())
    }

    /// Check if multiple dissociation methods were used
    pub fn is_combined(&self) -> bool {
        self.methods.len() > 1
    }

    /// Check if a [`ParamLike`] type references an activation method
    pub fn is_param_activation<P: ParamLike>(p: &P) -> bool {
        if p.is_controlled() && p.controlled_vocabulary().unwrap() == ControlledVocabulary::MS {
            Self::accession_to_activation(p.accession().unwrap())
        } else {
            false
        }
    }

    /// Translate an integer accession ID into a [`DissociationMethodTerm`] if possible to detect
    /// if it refers to a dissociation method.
    pub fn accession_to_activation(accession: AccessionIntCode) -> bool {
        DissociationMethodTerm::from_accession(accession).is_some()
    }
}

#[derive(Debug, Default, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
/// Describes the precursor ion of the owning spectrum.
pub struct Precursor {
    /// Describes the selected ion's properties
    pub ions: Vec<SelectedIon>,
    /// Describes the isolation window around the selected ion
    pub isolation_window: IsolationWindow,
    /// The precursor scan ID, if given
    pub precursor_id: Option<String>,
    /// The product scan ID, if given
    pub product_id: Option<String>,
    /// The activation process applied to the precursor ion
    pub activation: Activation,
}

impl Precursor {
    // /// Given a [`SpectrumSource`] object, look up the precursor scan in it.
    // /// This is useful when examining the area *around* where the precursor
    // /// ion was or to obtain a snapshot of the retention time when the spectrum
    // /// was scheduled.
    // pub fn precursor_spectrum<C, D, S, R>(&self, source: &mut R) -> Option<S>
    // where
    //     C: CentroidPeakAdapting,
    //     D: DeconvolutedPeakAdapting,
    //     S: SpectrumLike<C, D>,
    //     R: SpectrumSource<C, D, S>,
    // {
    //     match self.precursor_id.as_ref() {
    //         Some(id) => source.get_spectrum_by_id(id),
    //         None => None,
    //     }
    // }

    /// Check if this precursor selection selected any ions
    pub fn has_ions(&self) -> bool {
        !self.ions.is_empty()
    }

    // /// Given a [`SpectrumSource`] object, look up the product scan in it.
    // /// This is rarely needed unless you have manually separated [`Precursor`]
    // /// objects from their spectra.
    // pub fn product_spectrum<C, D, S, R>(&self, source: &mut R) -> Option<S>
    // where
    //     C: CentroidPeakAdapting,
    //     D: DeconvolutedPeakAdapting,
    //     S: SpectrumLike<C, D>,
    //     R: SpectrumSource<C, D, S>,
    // {
    //     match self.product_id.as_ref() {
    //         Some(id) => source.get_spectrum_by_id(id),
    //         None => None,
    //     }
    // }
}

/**
A trait for abstracting over how a precursor ion is described, immutably.
*/
pub trait PrecursorSelection {
    /// Describes the selected ion's properties
    fn ion(&self) -> Option<&SelectedIon>;
    /// Describes the isolation window around the selected ion
    fn isolation_window(&self) -> &IsolationWindow;
    /// The precursor scan ID, if available
    fn precursor_id(&self) -> Option<&str>;
    /// The product scan ID, if available
    fn product_id(&self) -> Option<&str>;
    /// The activation process applied to the precursor ion
    fn activation(&self) -> &Activation;

    fn iter(&self) -> impl Iterator<Item = &SelectedIon>;

    /// Check if this precursor selection selected any ions
    fn has_ions(&self) -> bool {
        self.iter().count() > 0
    }

    fn last_ion(&self) -> Option<&SelectedIon> {
        self.iter().last()
    }

    fn iter_mut(&mut self) -> impl Iterator<Item = &mut SelectedIon>;
    fn ion_mut(&mut self) -> Option<&mut SelectedIon>;
    fn activation_mut(&mut self) -> &mut Activation;
    fn isolation_window_mut(&mut self) -> &mut IsolationWindow;
    fn add_ion(&mut self, ion: SelectedIon);
    fn last_ion_mut(&mut self) -> Option<&mut SelectedIon> {
        self.iter_mut().last()
    }
}

impl PrecursorSelection for Precursor {
    fn ion(&self) -> Option<&SelectedIon> {
        self.ions.first()
    }

    fn isolation_window(&self) -> &IsolationWindow {
        &self.isolation_window
    }

    fn precursor_id(&self) -> Option<&str> {
        self.precursor_id.as_deref()
    }

    fn product_id(&self) -> Option<&str> {
        self.product_id.as_deref()
    }

    fn activation(&self) -> &Activation {
        &self.activation
    }

    fn ion_mut(&mut self) -> Option<&mut SelectedIon> {
        if self.ions.is_empty() {
            self.ions.push(SelectedIon::default())
        }
        self.ions.first_mut()
    }

    fn activation_mut(&mut self) -> &mut Activation {
        &mut self.activation
    }

    fn isolation_window_mut(&mut self) -> &mut IsolationWindow {
        &mut self.isolation_window
    }

    fn iter(&self) -> impl Iterator<Item = &SelectedIon> {
        self.ions.iter()
    }

    fn iter_mut(&mut self) -> impl Iterator<Item = &mut SelectedIon> {
        self.ions.iter_mut()
    }

    fn add_ion(&mut self, ion: SelectedIon) {
        self.ions.push(ion);
    }

    fn last_ion_mut(&mut self) -> Option<&mut SelectedIon> {
        if self.ions.is_empty() {
            self.ions.push(SelectedIon::default())
        }
        self.iter_mut().last()
    }
}

/**
Describes the polarity of a mass spectrum. A spectrum is either `Positive` (1+), `Negative` (-1)
or `Unknown` (0). The `Unknown` state is the default.
*/
#[repr(i8)]
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd, Eq, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum ScanPolarity {
    #[default]
    /// The polarity of the spectrum is unknown
    Unknown = 0,
    /// The polarity is positive, where charge states represent the addition of positive charge
    Positive = 1,
    /// The polarity is negative, where the charge states reprsent the addition of electrons or other
    /// negatively charged adduction
    Negative = -1,
}

impl ScanPolarity {
    /// Get a signed integer representing the polarity of the spectrum. This
    /// assumes that unknown spectra are more likely to be positive so it
    /// is distinct from the raw integer value of the enum where [`Unknown`](Self::Unknown)
    /// is 0.
    pub fn sign(&self) -> i32 {
        match self {
            ScanPolarity::Unknown => 1,
            ScanPolarity::Positive => 1,
            ScanPolarity::Negative => -1,
        }
    }
}

impl Display for ScanPolarity {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{:?}", self)
    }
}

/**
Describes the initial representation of the signal of a spectrum.

Though most formats explicitly have a method of either conveying a processing level
or an assumed level, the `Unknown` option is retained for partial initialization.
*/
#[repr(u8)]
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd, Default, Hash, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum SignalContinuity {
    #[default]
    Unknown = 0,
    /// The spectrum is centroided, indicating that its primary representation is that of a
    /// discrete peak list. There may be multiple peak lists and a profile spectrum may still
    /// be present on the same spectrum.
    Centroid = 3,
    /// The spectrum is profile, indicating that its primary representation is a continuous
    /// profile.
    Profile = 5,
}

impl SignalContinuity {
    pub const fn is_profile(&self) -> bool {
        matches!(self, Self::Profile)
    }

    pub const fn is_centroid(&self) -> bool {
        matches!(self, Self::Centroid)
    }
}

impl Display for SignalContinuity {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{:?}", self)
    }
}

/// An adapter type to make it possible to pass an `Option<Precursor>`, `Vec<Precursor>`,
/// or [`Precursor`] in an argument context.
#[derive(Debug)]
pub enum AsPrecursorCollection {
    /// A single [`Precursor`]
    Single(Option<Precursor>),
    /// Multiple [`Precursor`], denoting higher order MSn
    Multiple(Vec<Precursor>),
}

impl From<AsPrecursorCollection> for Vec<Precursor> {
    fn from(value: AsPrecursorCollection) -> Self {
        match value {
            AsPrecursorCollection::Single(precursor) => {
                precursor.map(|v| vec![v]).unwrap_or_default()
            }
            AsPrecursorCollection::Multiple(precursors) => precursors,
        }
    }
}

impl From<Precursor> for AsPrecursorCollection {
    fn from(value: Precursor) -> Self {
        Self::Single(Some(value))
    }
}

impl From<Option<Precursor>> for AsPrecursorCollection {
    fn from(value: Option<Precursor>) -> Self {
        Self::Single(value)
    }
}

impl From<Vec<Precursor>> for AsPrecursorCollection {
    fn from(value: Vec<Precursor>) -> Self {
        Self::Multiple(value)
    }
}

/**
The set of descriptive metadata that give context for how a mass spectrum was acquired
within a particular run. This forms the basis for a large portion of the [`SpectrumLike`]
trait.
*/
#[derive(Debug, Default, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct SpectrumDescription {
    /// The spectrum's native identifier
    pub id: String,
    /// The ordinal sequence number for the spectrum
    pub index: usize,
    /// The degree of exponentiation of the spectrum, e.g MS1, MS2, MS3, etc
    pub ms_level: u8,

    /// The spectrum is in positive or negative mode
    pub polarity: ScanPolarity,

    /// The spectrum's main representation is as a peak list or a continuous
    /// profile
    pub signal_continuity: SignalContinuity,

    /// A set of controlled or uncontrolled descriptors of the spectrum not already
    /// covered by fields
    pub params: ParamList,

    /// A description of how the spectrum was acquired including time, scan windows, and more
    pub acquisition: Acquisition,

    /// The parent ion or ions and their isolation and activation description
    pub precursor: Vec<Precursor>,
}

impl SpectrumDescription {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        id: String,
        index: usize,
        ms_level: u8,
        polarity: ScanPolarity,
        signal_continuity: SignalContinuity,
        params: ParamList,
        acquisition: Acquisition,
        precursor: impl Into<AsPrecursorCollection>,
    ) -> Self {
        Self {
            id,
            index,
            ms_level,
            polarity,
            signal_continuity,
            params,
            acquisition,
            precursor: precursor.into().into(),
        }
    }

    find_param_method!(title, &SCAN_TITLE, |p| p.as_str(), Option<Cow<'_, str>>);

    /// Find the type of spectrum described.
    ///
    /// A spectrum in `mzdata` is *usually* a mass spectrum of some sort, but that's not guaranteed
    /// to be the case. `mzdata` can handle non-MS spectra, but little of the signal processing
    /// machinery it provides currently supports those other kinds of data.
    pub fn spectrum_type(&self) -> Option<mzdata_meta::SpectrumType> {
        const SPECTRUM_TYPES: &[(mzdata_meta::SpectrumType, crate::params::ParamCow<'static>)] =
            mzdata_meta::SpectrumType::all_types();

        let conv_table: HashMap<CURIE, mzdata_meta::SpectrumType> = SPECTRUM_TYPES
            .iter()
            .map(|(t, v)| (v.curie().unwrap(), *t))
            .collect();

        for param in self.params().iter() {
            if let Some(c) = param.curie() {
                if let Some(t) = conv_table.get(&c) {
                    return Some(*t);
                }
            }
        }
        None
    }

    /// Set the kind of spectrum represented.
    pub fn set_spectrum_type(&mut self, spectrum_type: mzdata_meta::SpectrumType) {
        const SPECTRUM_TYPES: &[(mzdata_meta::SpectrumType, crate::params::ParamCow<'static>)] =
            mzdata_meta::SpectrumType::all_types();

        let to_insert: crate::params::ParamCow<'_> = spectrum_type.to_param();

        let conv_table: HashSet<CURIE> = SPECTRUM_TYPES
            .iter()
            .map(|(_, v)| v.curie().unwrap())
            .collect();

        for param in self.params_mut().iter_mut() {
            if let Some(c) = param.curie() {
                if conv_table.contains(&c) {
                    *param = to_insert.into();
                    return;
                }
            }
        }

        self.add_param(to_insert.into());
    }
}

impl_param_described!(Activation, SpectrumDescription);
impl_param_described_deferred!(SelectedIon, Acquisition, ScanEvent);

/// Types of chromatograms enumerated in the PSI-MS controlled vocabulary
#[derive(Debug, Clone, Copy, PartialEq, Default, Eq, PartialOrd, Ord, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum ChromatogramType {
    #[default]
    Unknown,
    /// The sum of all intensity at each time point
    TotalIonCurrentChromatogram,
    /// The most intense peak at each time point
    BasePeakChromatogram,
    /// The intensity of selected ion at each time point
    SelectedIonCurrentChromatogram,
    /// The intensity of selected ion at each time point
    SelectedIonMonitoringChromatogram,
    /// The intensity of selected ion and its products at each time point
    SelectedReactionMonitoringChromatogram,
    AbsorptionChromatogram,
    EmissionChromatogram,
    /// The flow rate at each time point
    FlowRateChromatogram,
    /// The pressure at each time point
    PressureChromatogram,
    /// The temperature of an element at each time point
    TemperatureChromatogram,
    /// The intensity of the signal for a specific wavelength of EMR at each time point
    ElectromagneticRadiationChromatogram,
    /// An electric potential of the instrument at each time point, such as a spray, capillary,
    /// emitter or lens voltage
    VoltageTimeSeries,
    /// An electric current of the instrument at each time point, such as a spray, corona discharge
    /// or filament emission current
    ElectricCurrentTimeSeries,
    /// The percentage of the pump flow delivered by one solvent channel (such as %B) at each time point
    SolventGradientChromatogram,
    /// The signal at each time point of a chromatography detector other than a mass spectrometer or
    /// an EMR detector, such as a charged aerosol, refractive index or conductivity detector
    DetectorSignalChromatogram,
}

impl ChromatogramType {
    /// Detect that a "chromatogram type" term mapping is actually a "time series", not coupled to the
    /// separation phase of the instrument
    pub fn is_time_series(&self) -> bool {
        matches!(
            self,
            Self::VoltageTimeSeries | Self::ElectricCurrentTimeSeries
        )
    }

    /// Construct a [`ChromatogramType`] from a PSI-MS controlled vocabulary ID
    pub fn from_accession(accession: AccessionIntCode) -> Option<Self> {
        let tp = match accession {
            1000235 => Self::TotalIonCurrentChromatogram,
            1000628 => Self::BasePeakChromatogram,
            1000627 => Self::SelectedIonCurrentChromatogram,
            1001472 => Self::SelectedIonMonitoringChromatogram,
            1001473 => Self::SelectedReactionMonitoringChromatogram,
            1000812 => Self::AbsorptionChromatogram,
            1000813 => Self::EmissionChromatogram,
            1003020 => Self::FlowRateChromatogram,
            1003019 => Self::PressureChromatogram,
            1000811 => Self::ElectromagneticRadiationChromatogram,
            1000626 => Self::Unknown,
            1002715 => Self::TemperatureChromatogram,
            1004072 => Self::VoltageTimeSeries,
            1004074 => Self::ElectricCurrentTimeSeries,
            1004076 => Self::SolventGradientChromatogram,
            1004078 => Self::DetectorSignalChromatogram,
            _ => return None,
        };
        Some(tp)
    }

    /// Construct a [`ChromatogramType`] from a PSI-MS controlled vocabulary [`CURIE`]
    pub fn from_curie(curie: CURIE) -> Option<Self> {
        match curie.controlled_vocabulary() {
            ControlledVocabulary::MS => Self::from_accession(curie.accession_int()),
            _ => None,
        }
    }

    /// Test if the chromatogram is a measure of EMR
    pub fn is_electromagnetic_radiation(&self) -> bool {
        matches!(
            self,
            Self::AbsorptionChromatogram
                | Self::EmissionChromatogram
                | Self::ElectromagneticRadiationChromatogram
        )
    }

    /// Test if the chromatogram is an aggregation across multiple elements, specifically
    /// [`Self::TotalIonCurrentChromatogram`] or [`Self::BasePeakChromatogram`]
    pub fn is_aggregate(&self) -> bool {
        matches!(
            self,
            Self::TotalIonCurrentChromatogram | Self::BasePeakChromatogram
        )
    }

    /// Test if the chromatogram tracks an ionization process
    pub fn is_ion_current(&self) -> bool {
        matches!(
            self,
            Self::SelectedIonCurrentChromatogram
                | Self::SelectedIonMonitoringChromatogram
                | Self::SelectedReactionMonitoringChromatogram
                | Self::TotalIonCurrentChromatogram
                | Self::BasePeakChromatogram
        )
    }

    /// Convert this [`ChromatogramType`] to a [`CURIE`]
    pub fn to_curie(&self) -> CURIE {
        match self {
            Self::TotalIonCurrentChromatogram => CURIE::new(ControlledVocabulary::MS, 1000235),
            Self::BasePeakChromatogram => CURIE::new(ControlledVocabulary::MS, 1000628),
            Self::SelectedIonCurrentChromatogram => CURIE::new(ControlledVocabulary::MS, 1000627),
            Self::SelectedIonMonitoringChromatogram => {
                CURIE::new(ControlledVocabulary::MS, 1001472)
            }
            Self::SelectedReactionMonitoringChromatogram => {
                CURIE::new(ControlledVocabulary::MS, 1001473)
            }
            Self::AbsorptionChromatogram => CURIE::new(ControlledVocabulary::MS, 1000812),
            Self::ElectromagneticRadiationChromatogram => {
                CURIE::new(ControlledVocabulary::MS, 1000811)
            }
            Self::EmissionChromatogram => CURIE::new(ControlledVocabulary::MS, 1000813),
            Self::FlowRateChromatogram => CURIE::new(ControlledVocabulary::MS, 1003020),
            Self::PressureChromatogram => CURIE::new(ControlledVocabulary::MS, 1003019),
            Self::TemperatureChromatogram => CURIE::new(ControlledVocabulary::MS, 1002715),
            Self::VoltageTimeSeries => CURIE::new(ControlledVocabulary::MS, 1004072),
            Self::ElectricCurrentTimeSeries => CURIE::new(ControlledVocabulary::MS, 1004074),
            Self::SolventGradientChromatogram => CURIE::new(ControlledVocabulary::MS, 1004076),
            Self::DetectorSignalChromatogram => CURIE::new(ControlledVocabulary::MS, 1004078),
            Self::Unknown => CURIE::new(ControlledVocabulary::MS, 1000626),
        }
    }

    /// Convert this [`ChromatogramType`] to a [`Param`]
    pub fn to_param(&self) -> Param {
        let name = match self {
            Self::TotalIonCurrentChromatogram => "total ion current chromatogram",
            Self::BasePeakChromatogram => "basepeak chromatogram",
            Self::SelectedIonCurrentChromatogram => "selected ion current chromatogram",
            Self::SelectedIonMonitoringChromatogram => "selected ion monitoring chromatogram",
            Self::SelectedReactionMonitoringChromatogram => "selected reaction monitoring chromatogram",
            Self::AbsorptionChromatogram => "absorption chromatogram",
            Self::ElectromagneticRadiationChromatogram => "electromagnetic radiation chromatogram",
            Self::EmissionChromatogram => "emission chromatogram",
            Self::FlowRateChromatogram => "flow rate chromatogram",
            Self::PressureChromatogram => "pressure chromatogram",
            Self::TemperatureChromatogram => "temperature chromatogram",
            Self::VoltageTimeSeries => "voltage time series",
            Self::ElectricCurrentTimeSeries => "electric current time series",
            Self::SolventGradientChromatogram => "solvent gradient chromatogram",
            Self::DetectorSignalChromatogram => "detector signal chromatogram",
            Self::Unknown => "chromatogram type",
        };
        ControlledVocabulary::MS.param(self.to_curie(), name)
    }
}

/// A product ion isolated in lock-step from the precursor, as in selected reaction monitoring (SRM)
/// or multiple reaction monitoring (MRM).
#[derive(Debug, Default, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct Product {
    /// The product ion's isolation window.
    pub isolation_window: IsolationWindow,
}

impl From<IsolationWindow> for Product {
    fn from(isolation_window: IsolationWindow) -> Self {
        Self { isolation_window }
    }
}

impl Product {
    pub fn new(isolation_window: IsolationWindow) -> Self {
        Self { isolation_window }
    }
}

/// The set of descriptive metadata that give context for how a chromatogram was
/// recorded.
///
/// Chromatograms record measures over time, and may be derived from mass spectra or
/// other forms of detectors.
#[derive(Debug, Default, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct ChromatogramDescription {
    /// The locally unique identifier for this chromatogram
    pub id: String,
    /// The ordinal index for this chromatogram
    pub index: usize,
    /// The MS level, if any, for this chromatogram
    pub ms_level: Option<u8>,
    /// The MS polarity, if any, for this chromatogram
    pub polarity: ScanPolarity,
    /// The kind of chromatogram this is
    pub chromatogram_type: ChromatogramType,

    /// Additional [`Param`] that describe this chromatogram
    pub params: ParamList,
    /// Any [`Precursor`] that describe the derivation of this chromatogram
    pub precursor: Vec<Precursor>,
    /// Any reaction monitoring linked to this chromatogram
    pub products: Vec<Product>,
}

impl ChromatogramDescription {
    /// See [`ChromatogramType::is_aggregate`]
    pub fn is_aggregate(&self) -> bool {
        self.chromatogram_type.is_aggregate()
    }

    /// See [`ChromatogramType::is_electromagnetic_radiation`]
    pub fn is_electromagnetic_radiation(&self) -> bool {
        self.chromatogram_type.is_electromagnetic_radiation()
    }

    /// See [`ChromatogramType::is_ion_current`]
    pub fn is_ion_current(&self) -> bool {
        self.chromatogram_type.is_ion_current()
    }
}

impl_param_described!(ChromatogramDescription);

#[cfg(test)]
mod contains_tests {
    use num_traits::Zero;

    use super::*;

    #[test]
    fn isolation_window_builder_target_only() {
        let mut this: IsolationWindow;
        let mut builder = IsolationWindowBuilder::default();
        builder.target(500.0);
        this = builder.into();
        assert_eq!(this.target, 500.0);
        assert!(this.upper_bound.is_zero());
        assert!(this.lower_bound.is_zero());

        builder = IsolationWindowBuilder::default();
        builder.target(500.0).lower_offset(2.0);
        this = builder.into();
        assert_eq!(this.target, 500.0);
        assert!(this.upper_bound.is_zero());
        assert_eq!(this.lower_bound, 498.0);
    }

    #[test]
    fn chromatogram_type_curie_round_trip() {
        let pairs = [
            (1001472, ChromatogramType::SelectedIonMonitoringChromatogram),
            (
                1001473,
                ChromatogramType::SelectedReactionMonitoringChromatogram,
            ),
            (1004072, ChromatogramType::VoltageTimeSeries),
            (1004074, ChromatogramType::ElectricCurrentTimeSeries),
            (1004076, ChromatogramType::SolventGradientChromatogram),
            (1004078, ChromatogramType::DetectorSignalChromatogram),
        ];

        for (accession, tp) in pairs {
            let curie = CURIE::new(ControlledVocabulary::MS, accession);
            assert_eq!(tp.to_curie(), curie);
            assert_eq!(ChromatogramType::from_curie(curie), Some(tp));
        }
    }

    // Regression tests for the isolation/scan-window `contains` membership check. A prior bug used
    // `lower <= point && upper <= point`, which wrongly excluded interior points and wrongly included
    // points above the window; `contains` must be an inclusive `[lower, upper]` test.

    #[test]
    fn isolation_window_contains_is_inclusive_range() {
        let window = IsolationWindow::around(810.789, 1.0); // [809.789, 811.789]
        assert!(window.contains(window.target), "target must be inside");
        assert!(
            window.contains(window.lower_bound),
            "lower bound is inclusive"
        );
        assert!(
            window.contains(window.upper_bound),
            "upper bound is inclusive"
        );
        assert!(window.contains(810.0_f64), "interior point");
        assert!(!window.contains(809.0_f64), "below the lower bound");
        assert!(!window.contains(812.0_f64), "above the upper bound");
    }

    #[test]
    fn scan_window_contains_is_inclusive_range() {
        let window = ScanWindow::new(200.0, 2000.0);
        assert!(window.contains(1100.0_f64), "interior point");
        assert!(window.contains(200.0_f64), "lower bound is inclusive");
        assert!(window.contains(2000.0_f64), "upper bound is inclusive");
        assert!(!window.contains(199.0_f64), "below the lower bound");
        assert!(
            !window.contains(2500.0_f64),
            "above the upper bound (the old bug returned true here)"
        );
    }

    #[test]
    fn isolation_window_builder_is_order_invariant() {
        let mut window = IsolationWindowBuilder::default();
        window.lower_offset(0.0).target(50.0).upper_limit(100.0);
        let window = window.build();
        assert_eq!(window.lower_bound, 50.0);
        assert_eq!(window.upper_bound, 100.0);
        assert_eq!(window.target, 50.0);

        let mut window2 = IsolationWindowBuilder::default();
        window2.target(50.0).upper_offset(0.0);
        let window2 = window2.build();
        assert_eq!(window2.lower_bound, 50.0);
        assert_eq!(window2.upper_bound, 50.0);
        assert_eq!(window2.target, 50.0);

    }
}
