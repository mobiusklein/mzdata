use std::fmt::Display;

use mzdata_param::{
    CURIE, Param, ParamCow, ParamLike, ParamValue, ParamValueParseError, Unit, Value, ValueRef,
};

crate::cvmap! {
    #[flag_type=i32]
    #[allow(unused)]
    #[doc = "A method used for dissociation or fragmentation."]
    #[derive(Debug, Clone, Copy, PartialEq, Eq)]
    #[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
    /*[[[cog
    import cog
    import subprocess
    buf = subprocess.check_output(['python', 'cv/extract_activation.py']).decode('utf8')
    for line in buf.splitlines():
        cog.outl(line)
    ]]]*/
    pub enum DissociationMethodTerm {
        #[term(cv=MS, accession=1000044, name="dissociation method", flags={0}, parents={[]})]
        #[doc = "dissociation method - Fragmentation method used for dissociation or fragmentation."]
        DissociationMethod,
        #[term(cv=MS, accession=1000133, name="collision-induced dissociation", flags={0}, parents={["MS:1000044"]})]
        #[doc = "collision-induced dissociation - The dissociation of an ion after collisional excitation. The term collisional-activated dissociation is not recommended."]
        CollisionInducedDissociation,
        #[term(cv=MS, accession=1000134, name="plasma desorption", flags={0}, parents={["MS:1000044"]})]
        #[doc = "plasma desorption - The ionization of material in a solid sample by bombarding it with ionic or neutral atoms formed as a result of the fission of a suitable nuclide, typically 252Cf. Synonymous with fission fragment ionization."]
        PlasmaDesorption,
        #[term(cv=MS, accession=1000135, name="post-source decay", flags={0}, parents={["MS:1000044"]})]
        #[doc = "post-source decay - A technique specific to reflectron time-of-flight mass spectrometers where product ions of metastable transitions or collision-induced dissociations generated in the drift tube prior to entering the reflectron are m/z separated to yield product ion spectra."]
        PostSourceDecay,
        #[term(cv=MS, accession=1000136, name="surface-induced dissociation", flags={0}, parents={["MS:1000044"]})]
        #[doc = "surface-induced dissociation - Fragmentation that results from the collision of an ion with a surface."]
        SurfaceInducedDissociation,
        #[term(cv=MS, accession=1000242, name="blackbody infrared radiative dissociation", flags={0}, parents={["MS:1000044"]})]
        #[doc = "blackbody infrared radiative dissociation - A special case of infrared multiphoton dissociation wherein excitation of the reactant ion is caused by absorption of infrared photons radiating from heated blackbody surroundings, which are usually the walls of a vacuum chamber. See also infrared multiphoton dissociation."]
        BlackbodyInfraredRadiativeDissociation,
        #[term(cv=MS, accession=1000250, name="electron capture dissociation", flags={0}, parents={["MS:1000044"]})]
        #[doc = "electron capture dissociation - A process in which a multiply protonated molecules interacts with a low energy electrons. Capture of the electron leads the liberation of energy and a reduction in charge state of the ion with the production of the (M + nH) (n-1)+ odd electron ion, which readily fragments."]
        ElectronCaptureDissociation,
        #[term(cv=MS, accession=1000262, name="infrared multiphoton dissociation", flags={0}, parents={["MS:1000435"]})]
        #[doc = "infrared multiphoton dissociation - Multiphoton ionization where the reactant ion dissociates as a result of the absorption of multiple infrared photons."]
        InfraredMultiphotonDissociation,
        #[term(cv=MS, accession=1000282, name="sustained off-resonance irradiation", flags={0}, parents={["MS:1000044"]})]
        #[doc = "sustained off-resonance irradiation - A technique associated with Fourier transform ion cyclotron resonance (FT-ICR) mass spectrometry to carry out ion/neutral reactions such as low-energy collision-induced dissociation. A radio-frequency electric field of slightly off-resonance to the cyclotron frequency of the reactant ion cyclically accelerates and decelerates the reactant ion that is confined in the Penning ion trap. The ion's orbit does not exceed the dimensions of ion trap while the ion undergoes an ion/neutral species process that produces a high average translational energy for an extended time."]
        SustainedOffResonanceIrradiation,
        #[term(cv=MS, accession=1000422, name="beam-type collision-induced dissociation", flags={0}, parents={["MS:1000133"]})]
        #[doc = "beam-type collision-induced dissociation - A collision-induced dissociation process that occurs in a beam-type collision cell."]
        BeamTypeCollisionInducedDissociation,
        #[term(cv=MS, accession=1000433, name="low-energy collision-induced dissociation", flags={0}, parents={["MS:1000044"]})]
        #[doc = "low-energy collision-induced dissociation - A collision-induced dissociation process wherein the precursor ion has the translational energy lower than approximately 1000 eV. This process typically requires multiple collisions and the collisional excitation is cumulative."]
        LowEnergyCollisionInducedDissociation,
        #[term(cv=MS, accession=1000435, name="photodissociation", flags={0}, parents={["MS:1000044"]})]
        #[doc = "photodissociation - A process wherein the reactant ion is dissociated as a result of absorption of one or more photons."]
        Photodissociation,
        #[term(cv=MS, accession=1000598, name="electron transfer dissociation", flags={0}, parents={["MS:1000044"]})]
        #[doc = "electron transfer dissociation - A process to fragment ions in a mass spectrometer by inducing fragmentation of cations (e.g. peptides or proteins) by transferring electrons from radical-anions."]
        ElectronTransferDissociation,
        #[term(cv=MS, accession=1000599, name="pulsed q dissociation", flags={0}, parents={["MS:1000044"]})]
        #[doc = "pulsed q dissociation - A process that involves precursor ion activation at high Q, a time delay to allow the precursor to fragment, then a rapid pulse to low Q where all fragment ions are trapped. The product ions can then be scanned out of the ion trap and detected."]
        PulsedQDissociation,
        #[term(cv=MS, accession=1001880, name="in-source collision-induced dissociation", flags={0}, parents={["MS:1000044"]})]
        #[doc = "in-source collision-induced dissociation - The dissociation of an ion as a result of collisional excitation during ion transfer from an atmospheric pressure ion source and the mass spectrometer vacuum."]
        InSourceCollisionInducedDissociation,
        #[term(cv=MS, accession=1002000, name="LIFT", flags={0}, parents={["MS:1000044"]})]
        #[doc = "LIFT - A Bruker's proprietary technique where molecular ions are initially accelerated at lower energy, then collide with inert gas in a collision cell that is then 'lifted' to high potential. The use of inert gas is optional, as it could lift also fragments provided by LID."]
        LIFT,
        #[term(cv=MS, accession=1002472, name="trap-type collision-induced dissociation", flags={0}, parents={["MS:1000133"]})]
        #[doc = "trap-type collision-induced dissociation - A collision-induced dissociation process that occurs in a trap-type collision cell."]
        TrapTypeCollisionInducedDissociation,
        #[term(cv=MS, accession=1002481, name="higher energy beam-type collision-induced dissociation", flags={0}, parents={["MS:1000422"]})]
        #[doc = "higher energy beam-type collision-induced dissociation - A collision-induced dissociation process wherein the projectile ion has the translational energy higher than approximately 1000 eV."]
        HigherEnergyBeamTypeCollisionInducedDissociation,
        #[term(cv=MS, accession=1002678, name="supplemental beam-type collision-induced dissociation", flags={0}, parents={["MS:1000422"]})]
        #[doc = "supplemental beam-type collision-induced dissociation - A supplemental collision-induced dissociation process that occurs in a beam-type collision cell in addition to another primary type of dissociation."]
        SupplementalBeamTypeCollisionInducedDissociation,
        #[term(cv=MS, accession=1002679, name="supplemental collision-induced dissociation", flags={0}, parents={["MS:1000133"]})]
        #[doc = "supplemental collision-induced dissociation - The dissociation of an ion after supplemental collisional excitation."]
        SupplementalCollisionInducedDissociation,
        #[term(cv=MS, accession=1003246, name="ultraviolet photodissociation", flags={0}, parents={["MS:1000435"]})]
        #[doc = "ultraviolet photodissociation - Multiphoton ionization where the reactant ion dissociates as a result of the absorption of multiple UV photons."]
        UltravioletPhotodissociation,
        #[term(cv=MS, accession=1003247, name="negative electron transfer dissociation", flags={0}, parents={["MS:1000044"]})]
        #[doc = "negative electron transfer dissociation - A process to fragment ions in a mass spectrometer by inducing fragmentation of anions (e.g. peptides or proteins) by transferring electrons to a radical-cation."]
        NegativeElectronTransferDissociation,
        #[term(cv=MS, accession=1003294, name="electron activated dissociation", flags={0}, parents={["MS:1000250"]})]
        #[doc = "electron activated dissociation - A process to fragment ions in a high intensity electron beam which results in a dissociation of various analytes ranging from singly charged small molecules to multiply protonated proteins."]
        ElectronActivatedDissociation,
    }
    //[[[end]]] (sum: wPbHz8tdQw)
}

impl DissociationMethodTerm {
    /// Test if the dissociation method is based upon the transfer of electrons to or from
    /// a radical ion reagent
    pub const fn is_electronic(&self) -> bool {
        matches!(
            self,
            Self::ElectronActivatedDissociation
                | Self::ElectronCaptureDissociation
                | Self::ElectronTransferDissociation
                | Self::NegativeElectronTransferDissociation
        )
    }

    /// Whether or not the dissociation method is supplemental
    pub const fn is_supplemental(&self) -> bool {
        matches!(self, Self::SupplementalCollisionInducedDissociation
                    | Self::SupplementalBeamTypeCollisionInducedDissociation)
    }

    /// Test if the dissociation method is based upon a reaction following collision with a neutral gas
    pub const fn is_collisional(&self) -> bool {
        matches!(
            self,
            Self::CollisionInducedDissociation
                | Self::LowEnergyCollisionInducedDissociation
                | Self::BeamTypeCollisionInducedDissociation
                | Self::TrapTypeCollisionInducedDissociation
                | Self::InSourceCollisionInducedDissociation
                | Self::SupplementalBeamTypeCollisionInducedDissociation
                | Self::SupplementalCollisionInducedDissociation
                | Self::HigherEnergyBeamTypeCollisionInducedDissociation
        )
    }
}

#[doc = "Energy for an ion experiencing some form of dissociation"]
#[derive(Debug, Clone, PartialEq, PartialOrd)]
pub enum DissociationEnergyTerm {
    #[doc = "collision energy - Energy for an ion experiencing collision with a stationary gas particle resulting in dissociation of the ion."]
    CollisionEnergy,
    #[doc = "normalized collision energy - Instrument setting, expressed in percent, for adjusting collisional energies of ions in an effort to provide equivalent excitation of all ions."]
    NormalizedCollisionEnergy,
    #[doc = "collision energy ramp start - Collision energy at the start of the collision energy ramp."]
    CollisionEnergyRampStart,
    #[doc = "collision energy ramp end - Collision energy at the end of the collision energy ramp."]
    CollisionEnergyRampEnd,
    #[doc = "percent collision energy ramp start - Collision energy at the start of the collision energy ramp in percent, normalized to the mass of the ion."]
    PercentCollisionEnergyRampStart,
    #[doc = "percent collision energy ramp end - Collision energy at the end of the collision energy ramp in percent, normalized to the mass of the ion."]
    PercentCollisionEnergyRampEnd,
    #[doc = "supplemental collision energy - Energy for an ion experiencing supplemental collision with a stationary gas particle resulting in dissociation of the ion."]
    SupplementalCollisionEnergy,
    #[doc = "electron beam energy - The kinetic energy of the electron beam used in dissociation methods induced by a free electron beam, such as electron-capture dissociation (ECD), electron-detachment dissociation (EDD), and electron-activated dissociation (EAD)."]
    ElectronBeamEnergy,
    #[doc = "collision energy steps - The set of collision energies applied to the precursor ions of a single spectrum, whose fragment ions are recorded together in that spectrum (stepped collision energy). Given in electronvolts, or in percent for normalized collision energies."]
    CollisionEnergySteps,
}

#[doc = r" These methods are part of the controlled vocabulary mapping"]
impl DissociationEnergyTerm {
    #[doc = r" Retrieve the accession number for this term, independent of its controlled vocabulary"]
    pub const fn accession(&self) -> crate::params::AccessionIntCode {
        match self {
            Self::CollisionEnergy => 1000045,
            Self::NormalizedCollisionEnergy => 1000138,
            Self::CollisionEnergyRampStart => 1002013,
            Self::CollisionEnergyRampEnd => 1002014,
            Self::PercentCollisionEnergyRampStart => 1002218,
            Self::PercentCollisionEnergyRampEnd => 1002219,
            Self::SupplementalCollisionEnergy => 1002680,
            Self::ElectronBeamEnergy => 1003410,
            Self::CollisionEnergySteps => 1004055,
        }
    }
    pub const fn curie(&self) -> crate::params::CURIE {
        crate::params::CURIE::new(self.controlled_vocabulary(), self.accession())
    }
    #[doc = r" Retrieve the controlled vocabulary this term belongs to"]
    pub const fn controlled_vocabulary(&self) -> crate::params::ControlledVocabulary {
        match self {
            Self::CollisionEnergy => crate::params::ControlledVocabulary::MS,
            Self::NormalizedCollisionEnergy => crate::params::ControlledVocabulary::MS,
            Self::CollisionEnergyRampStart => crate::params::ControlledVocabulary::MS,
            Self::CollisionEnergyRampEnd => crate::params::ControlledVocabulary::MS,
            Self::PercentCollisionEnergyRampStart => crate::params::ControlledVocabulary::MS,
            Self::PercentCollisionEnergyRampEnd => crate::params::ControlledVocabulary::MS,
            Self::SupplementalCollisionEnergy => crate::params::ControlledVocabulary::MS,
            Self::ElectronBeamEnergy => crate::params::ControlledVocabulary::MS,
            Self::CollisionEnergySteps => crate::params::ControlledVocabulary::MS,
        }
    }
    #[doc = r" Retrieve the plain text human readable name for this term"]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::CollisionEnergy => "collision energy",
            Self::NormalizedCollisionEnergy => "normalized collision energy",
            Self::CollisionEnergyRampStart => "collision energy ramp start",
            Self::CollisionEnergyRampEnd => "collision energy ramp end",
            Self::PercentCollisionEnergyRampStart => "percent collision energy ramp start",
            Self::PercentCollisionEnergyRampEnd => "percent collision energy ramp end",
            Self::SupplementalCollisionEnergy => "supplemental collision energy",
            Self::ElectronBeamEnergy => "electron beam energy",
            Self::CollisionEnergySteps => "collision energy steps",
        }
    }
    #[doc = r" Attempt to map a string by name to retrieve one of the terms from this"]
    #[doc = r" set."]
    #[doc = r""]
    #[doc = r" If no match is found, [`None`] is returned."]
    pub fn from_name(name: &str) -> Option<Self> {
        match name {
            "collision energy" => Some(Self::CollisionEnergy),
            "normalized collision energy" => Some(Self::NormalizedCollisionEnergy),
            "collision energy ramp start" => Some(Self::CollisionEnergyRampStart),
            "collision energy ramp end" => Some(Self::CollisionEnergyRampEnd),
            "percent collision energy ramp start" => Some(Self::PercentCollisionEnergyRampStart),
            "percent collision energy ramp end" => Some(Self::PercentCollisionEnergyRampEnd),
            "supplemental collision energy" => Some(Self::SupplementalCollisionEnergy),
            "electron beam energy" => Some(Self::ElectronBeamEnergy),
            "collision energy steps" => Some(Self::CollisionEnergySteps),
            _ => None,
        }
    }
    #[doc = r" Attempt to map the numeric accession number to retrieve one of the terms from this"]
    #[doc = r" set."]
    #[doc = r""]
    #[doc = r" If no match is found, [`None`] is returned."]
    pub const fn from_accession(accession: crate::params::AccessionIntCode) -> Option<Self> {
        match accession {
            1000045 => Some(Self::CollisionEnergy),
            1000138 => Some(Self::NormalizedCollisionEnergy),
            1002013 => Some(Self::CollisionEnergyRampStart),
            1002014 => Some(Self::CollisionEnergyRampEnd),
            1002218 => Some(Self::PercentCollisionEnergyRampStart),
            1002219 => Some(Self::PercentCollisionEnergyRampEnd),
            1002680 => Some(Self::SupplementalCollisionEnergy),
            1003410 => Some(Self::ElectronBeamEnergy),
            1004055 => Some(Self::CollisionEnergySteps),
            _ => None,
        }
    }

    #[doc = r" Convert this term into a [`ParamCow`](crate::params::ParamCow) a specific boxed value."]
    pub const fn to_param_value(&self, value: ValueRef<'static>) -> ParamCow<'static> {
        ParamCow::const_new(
            self.name(),
            value,
            Some(self.accession()),
            Some(self.controlled_vocabulary()),
            crate::params::Unit::Unknown,
        )
    }
    #[doc = r" Convert a [`CURIE`]($crate::params::CURIE) by accession."]
    #[doc = r""]
    #[doc = r" If no match is found, [`None`] is returned."]
    pub fn from_curie(curie: &crate::params::CURIE) -> Option<Self> {
        if matches!(
            curie.controlled_vocabulary,
            crate::params::ControlledVocabulary::MS
        ) {
            Self::from_accession(curie.accession)
        } else {
            None
        }
    }
    #[doc = r" Attempt to convert a [`ParamCow`](crate::params::ParamCow) to a term from this set."]
    #[doc = r""]
    #[doc = r" If no match is found, [`None`] is returned."]
    #[doc = r""]
    #[doc = r" # Note"]
    #[doc = r" This method can be called in `const` contexts, requiring the type be [`ParamCow`](crate::params::ParamCow) with a `'static`"]
    #[doc = r" lifetime parameter, but the regular [`From`] trait is implemented for all [`ParamLike`](crate::params::ParamLike) types."]
    pub fn from_param(p: &ParamCow<'static>) -> Option<Self> {
        if let Some(acc) = p.accession {
            Self::from_accession(acc)
        } else {
            None
        }
    }

    /// Whether the
    pub fn single_term_value(&self) -> bool {
        match self {
            Self::CollisionEnergy => true,
            Self::NormalizedCollisionEnergy => true,
            Self::CollisionEnergyRampStart => false,
            Self::CollisionEnergyRampEnd => false,
            Self::PercentCollisionEnergyRampStart => false,
            Self::PercentCollisionEnergyRampEnd => false,
            Self::SupplementalCollisionEnergy => false,
            Self::ElectronBeamEnergy => true,
            Self::CollisionEnergySteps => true,
        }
    }
    #[doc = r" Retrieve the list of zero or more terms in the set which are"]
    #[doc = r" parents of this term."]
    pub fn parents(&self) -> Vec<Self> {
        match self {
            Self::CollisionEnergy => { ["MS:1000510"] }
                .iter()
                .flat_map(|s: &&str| {
                    let curie = s.parse::<crate::params::CURIE>().unwrap();
                    Self::from_accession(curie.accession)
                })
                .collect(),
            Self::NormalizedCollisionEnergy => { ["MS:1000510"] }
                .iter()
                .flat_map(|s: &&str| {
                    let curie = s.parse::<crate::params::CURIE>().unwrap();
                    Self::from_accession(curie.accession)
                })
                .collect(),
            Self::CollisionEnergyRampStart => { ["MS:1000045"] }
                .iter()
                .flat_map(|s: &&str| {
                    let curie = s.parse::<crate::params::CURIE>().unwrap();
                    Self::from_accession(curie.accession)
                })
                .collect(),
            Self::CollisionEnergyRampEnd => { ["MS:1000045"] }
                .iter()
                .flat_map(|s: &&str| {
                    let curie = s.parse::<crate::params::CURIE>().unwrap();
                    Self::from_accession(curie.accession)
                })
                .collect(),
            Self::PercentCollisionEnergyRampStart => { ["MS:1000138"] }
                .iter()
                .flat_map(|s: &&str| {
                    let curie = s.parse::<crate::params::CURIE>().unwrap();
                    Self::from_accession(curie.accession)
                })
                .collect(),
            Self::PercentCollisionEnergyRampEnd => { ["MS:1000138"] }
                .iter()
                .flat_map(|s: &&str| {
                    let curie = s.parse::<crate::params::CURIE>().unwrap();
                    Self::from_accession(curie.accession)
                })
                .collect(),
            Self::SupplementalCollisionEnergy => { ["MS:1000510"] }
                .iter()
                .flat_map(|s: &&str| {
                    let curie = s.parse::<crate::params::CURIE>().unwrap();
                    Self::from_accession(curie.accession)
                })
                .collect(),
            Self::ElectronBeamEnergy => { ["MS:1000510"] }
                .iter()
                .flat_map(|s: &&str| {
                    let curie = s.parse::<crate::params::CURIE>().unwrap();
                    Self::from_accession(curie.accession)
                })
                .collect(),
            Self::CollisionEnergySteps => { ["MS:1000510"] }
                .iter()
                .flat_map(|s: &&str| {
                    let curie = s.parse::<crate::params::CURIE>().unwrap();
                    Self::from_accession(curie.accession)
                })
                .collect(),
        }
    }
}
impl<P> From<P> for DissociationEnergyTerm
where
    P: ParamLike,
{
    fn from(value: P) -> Self {
        Self::from_curie(&value.curie().expect(concat!(
            "Cannot convert an uncontrolled parameter to ",
            stringify!(DissociationEnergyTerm)
        )))
        .unwrap_or_else(|| {
            panic!(
                "Could not map {:?}:{} to {}",
                value.controlled_vocabulary().unwrap(),
                value.accession().unwrap(),
                stringify!(DissociationEnergyTerm)
            )
        })
    }
}

impl Display for DissociationEnergyTerm {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{:?}", self)
    }
}

impl DissociationEnergyTerm {
    /// Is the collision energy supplemental to another dissociation method?
    pub const fn is_supplemental(&self) -> bool {
        matches!(self, Self::SupplementalCollisionEnergy)
    }

    /// Is this the start of an energy ramp?
    pub const fn is_ramp_start(&self) -> bool {
        matches!(
            self,
            Self::CollisionEnergyRampStart | Self::PercentCollisionEnergyRampStart
        )
    }

    /// Is this the end of an energy ramp?
    pub const fn is_ramp_end(&self) -> bool {
        matches!(
            self,
            Self::CollisionEnergyRampEnd | Self::PercentCollisionEnergyRampEnd
        )
    }
}

#[derive(Debug, Default, Clone, PartialEq, PartialOrd)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct NonEmptySlice<T>(Box<[T]>);

impl<T> AsRef<[T]> for NonEmptySlice<T> {
    fn as_ref(&self) -> &[T] {
        <Box<[T]> as AsRef<[T]>>::as_ref(&self.0)
    }
}

impl<T> From<T> for NonEmptySlice<T> {
    fn from(value: T) -> Self {
        Self(Box::new([value]))
    }
}

#[derive(Debug, thiserror::Error)]
pub enum NonEmptyError {
    #[error("NonEmpty can only be created from a scalar or a non-empty collection")]
    EmptyValue,
}

impl<T: Clone> TryFrom<Box<[T]>> for NonEmptySlice<T> {
    type Error = NonEmptyError;

    fn try_from(value: Box<[T]>) -> Result<Self, Self::Error> {
        if value.is_empty() {
            Err(NonEmptyError::EmptyValue)
        } else {
            Ok(Self(value.to_vec().into_boxed_slice()))
        }
    }
}

impl<T> TryFrom<Vec<T>> for NonEmptySlice<T> {
    type Error = NonEmptyError;

    fn try_from(value: Vec<T>) -> Result<Self, Self::Error> {
        if value.is_empty() {
            Err(NonEmptyError::EmptyValue)
        } else {
            Ok(Self(value.into_boxed_slice()))
        }
    }
}

impl<T> core::ops::Index<usize> for NonEmptySlice<T> {
    type Output = T;

    fn index(&self, index: usize) -> &Self::Output {
        self.0.index(index)
    }
}

impl<T> core::ops::IndexMut<usize> for NonEmptySlice<T> {
    fn index_mut(&mut self, index: usize) -> &mut Self::Output {
        self.0.index_mut(index)
    }
}

impl<T> NonEmptySlice<T> {
    pub const fn first(&self) -> Option<&T> {
        self.0.first()
    }

    pub const fn last(&self) -> Option<&T> {
        self.0.last()
    }

    pub const fn len(&self) -> usize {
        self.0.len()
    }

    pub fn iter(&self) -> std::slice::Iter<'_, T> {
        self.0.iter()
    }

    pub const fn is_empty(&self) -> bool {
        self.0.is_empty()
    }
}

/// The unit determines if the energy is electronvolts (eV) or percent (neV)
#[derive(Debug, Clone, PartialEq, PartialOrd)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum DissociationEnergy {
    /// The basic form, a single collision or dissociation energy used.
    Energy {
        energy: f32,
        unit: Unit,
    },
    /// A ramp between a start and end energy.
    Ramp {
        start: f32,
        end: f32,
        unit: Unit,
    },
    /// When two dissociation energies from distinct methods are used, one being explicitly
    /// supplemental. These may have different units.
    Combined {
        primary: Box<DissociationEnergy>,
        supplementary: Box<DissociationEnergy>,
    },
    /// The same dissociation method, applied at multiple energy levels, all with the same unit.
    Stepped {
        steps: NonEmptySlice<f32>,
        unit: Unit,
    },
}

impl Default for DissociationEnergy {
    fn default() -> Self {
        Self::Energy {
            energy: 0.0,
            unit: Unit::Electronvolt,
        }
    }
}

impl DissociationEnergy {
    /// Get a scalar value for the
    pub fn energy(&self) -> f32 {
        match self {
            DissociationEnergy::Energy { energy, unit: _ } => *energy,
            DissociationEnergy::Ramp {
                start,
                end,
                unit: _,
            } => (start + end) / 2.0,
            DissociationEnergy::Combined {
                primary,
                supplementary: _,
            } => primary.energy(),
            DissociationEnergy::Stepped { steps, unit: _ } => {
                steps.iter().sum::<f32>() / steps.len() as f32
            }
        }
    }

    pub fn unit(&self) -> Unit {
        match self {
            DissociationEnergy::Energy { energy: _, unit } => *unit,
            DissociationEnergy::Ramp {
                start: _,
                end: _,
                unit,
            } => *unit,
            DissociationEnergy::Combined {
                primary,
                supplementary: _,
            } => primary.unit(),
            DissociationEnergy::Stepped { steps: _, unit } => *unit,
        }
    }

    pub fn ramp(&self) -> Option<(f32, f32)> {
        if let Self::Ramp { start, end, unit: _ } = self {
            Some((*start, *end))
        } else {
            None
        }
    }

    pub fn steps(&self) -> Option<&[f32]> {
        if let Self::Stepped { steps, unit: _ } = self {
            Some(steps.as_ref())
        } else {
            None
        }
    }

    pub fn supplementary(&self) -> Option<&DissociationEnergy> {
        if let Self::Combined {
            primary: _,
            supplementary,
        } = self
        {
            Some(supplementary)
        } else {
            None
        }
    }

    pub fn to_params(&self) -> Vec<Param> {
        match self {
            DissociationEnergy::Energy { energy, unit } => {
                let mut t = DissociationEnergyTerm::CollisionEnergy.to_param_value(ValueRef::Float(*energy as f64));
                t.unit = *unit;
                vec![t.into()]
            },
            DissociationEnergy::Ramp { start, end, unit } => {
                match unit {
                    Unit::Electronvolt => {
                        let mut start = DissociationEnergyTerm::CollisionEnergyRampStart.to_param_value(ValueRef::Float(*start as f64));
                        let mut end = DissociationEnergyTerm::CollisionEnergyRampStart.to_param_value(ValueRef::Float(*end as f64));
                        start.unit = *unit;
                        end.unit = *unit;
                        vec![start.into(), end.into()]
                    },
                    Unit::Percent => {
                        let mut start = DissociationEnergyTerm::CollisionEnergyRampStart.to_param_value(ValueRef::Float(*start as f64));
                        let mut end = DissociationEnergyTerm::CollisionEnergyRampStart.to_param_value(ValueRef::Float(*end as f64));
                        start.unit = *unit;
                        end.unit = *unit;
                        vec![start.into(), end.into()]
                    },
                    _ => unimplemented!("{unit} is not supported when converting to dissociation energy ramps")
                }
            },
            DissociationEnergy::Combined { primary, supplementary } => {
                let mut out = primary.to_params();
                out.extend(supplementary.to_params());
                out
            },
            DissociationEnergy::Stepped { steps, unit } => {
                let steps = ValueRef::List(steps.iter().map(|v| Value::Float(*v as f64)).collect());
                let mut t = DissociationEnergyTerm::CollisionEnergySteps.to_param_value(steps);
                t.unit = *unit;
                vec![t.into()]
            },
        }
    }
}

/// A `f32` is directly converted into a [`DissociationEnergy::Energy`] variant
impl From<f32> for DissociationEnergy {
    fn from(value: f32) -> Self {
        Self::Energy {
            energy: value,
            unit: Unit::Electronvolt,
        }
    }
}

#[derive(Debug, thiserror::Error)]
pub enum DissociationEnergyConversionError {
    #[error("Could not convert the value to float: {0}")]
    ValueError(
        #[from]
        #[source]
        ParamValueParseError,
    ),
    #[error("The CURIE {0:?} does not fully define a collision energy")]
    NotEnergy(Option<CURIE>),
    #[error("Expected more than one value for this collision energy term")]
    TooFewValues(
        #[from]
        #[source]
        NonEmptyError,
    ),
    #[error("The provided unit {0} is not valid")]
    InvalidUnit(Unit),
    #[error("A partial ramp was defined with points {0:?} and {1:?}")]
    IncompleteRamp(Option<f32>, Option<f32>),
    #[error("Only a supplemental energy with unit {0} was provided, no primary energy was found")]
    SupplementalOnly(Unit),
}

macro_rules! energy_from_param {
    ($p:ty) => {
        impl<'a> TryFrom<&'a $p> for DissociationEnergy {
            type Error = DissociationEnergyConversionError;

            fn try_from(value: &'a $p) -> Result<Self, Self::Error> {
                if let Some(term) = value.curie().as_ref().and_then(DissociationEnergyTerm::from_curie) {
                    match term {
                        DissociationEnergyTerm::CollisionEnergy => Ok(Self::Energy { energy: value.value().to_f32()?, unit: Unit::Electronvolt }),
                        DissociationEnergyTerm::NormalizedCollisionEnergy => Ok(Self::Energy { energy: value.value().to_f32()?, unit: Unit::Percent }),
                        DissociationEnergyTerm::CollisionEnergyRampStart => Err(DissociationEnergyConversionError::NotEnergy(value.curie())),
                        DissociationEnergyTerm::CollisionEnergyRampEnd => Err(DissociationEnergyConversionError::NotEnergy(value.curie())),
                        DissociationEnergyTerm::PercentCollisionEnergyRampStart => Err(DissociationEnergyConversionError::NotEnergy(value.curie())),
                        DissociationEnergyTerm::PercentCollisionEnergyRampEnd => Err(DissociationEnergyConversionError::NotEnergy(value.curie())),
                        DissociationEnergyTerm::SupplementalCollisionEnergy => Err(DissociationEnergyConversionError::NotEnergy(value.curie())),
                        DissociationEnergyTerm::ElectronBeamEnergy => Ok(Self::Energy { energy: value.value().to_f32()?, unit: Unit::Electronvolt }),
                        DissociationEnergyTerm::CollisionEnergySteps => {
                            let vals: Result<Vec<_>, ParamValueParseError> = value.value().as_vec_of::<f32>();
                            let steps: NonEmptySlice<f32> = vals?.try_into()?;
                            let unit = match value.unit() {
                                Unit::Electronvolt | Unit::Percent => value.unit(),
                                _ => {
                                    log::debug!("{0} unit provided for collision energy, defaulting to electronvolts", value.unit());
                                    Unit::Electronvolt
                                }
                            };
                            Ok(Self::Stepped { steps, unit })
                        },
                    }
                } else {
                    Err(DissociationEnergyConversionError::NotEnergy(value.curie()))
                }
            }
        }
    };
}

energy_from_param!(Param);
energy_from_param!(ParamCow<'_>);

#[derive(Debug)]
pub struct DissociationEnergyBuilder<'a, T: ParamLike + 'a, I: Iterator<Item = &'a T>>(I);

impl<'a, T: ParamLike + 'a> From<&'a [T]>
    for DissociationEnergyBuilder<'a, T, core::slice::Iter<'a, T>>
{
    fn from(value: &'a [T]) -> Self {
        Self::new(value.iter())
    }
}

impl<'a, T: ParamLike + 'a, I: Iterator<Item = &'a T>> DissociationEnergyBuilder<'a, T, I> {
    pub fn new(items: I) -> Self {
        Self(items)
    }

    pub fn build(self) -> Result<DissociationEnergy, DissociationEnergyConversionError> {
        let mut state = DissociationEnergyBuilderState::default();
        state = self
            .0
            .fold(Ok(state), |state, p| state.and_then(|s| s.param(p)))?;
        state.build()
    }
}

impl<'a, T: ParamLike + 'a> TryFrom<&'a [T]> for DissociationEnergy {
    type Error = DissociationEnergyConversionError;

    fn try_from(value: &'a [T]) -> Result<Self, Self::Error> {
        DissociationEnergyBuilder::from(value).build()
    }
}

#[derive(Debug, Default)]
pub struct DissociationEnergyBuilderState {
    energy: Option<f32>,
    ramp_start: Option<f32>,
    ramp_end: Option<f32>,
    steps: Option<NonEmptySlice<f32>>,
    supplemental: Option<f32>,
    unit: Unit,
    supplemental_unit: Unit,
}

impl DissociationEnergyBuilderState {
    fn unit_or_match(&mut self, value: Unit) {
        if matches!(self.unit, Unit::Unknown) {
            self.unit = value;
        } else if self.unit != value {
            log::debug!(
                "While constructing dissociation energy, found conflicting units {0} and {1}",
                self.unit,
                value
            );
        }
    }

    fn default_unit(&mut self, p: &impl ParamLike, default: Unit) {
        let _unit = p.unit();
        self.unit_or_match(if _unit == Unit::Unknown {
            log::debug!(
                "No unit was provided for {0:?}|{1}={2}, defaulting to {3}",
                p.curie(),
                p.name(),
                p.value(),
                default
            );
            default
        } else {
            _unit
        });
    }

    fn supplementary_energy(&self) -> Option<DissociationEnergy> {
        self.supplemental.map(|v| DissociationEnergy::Energy {
            energy: v,
            unit: self.supplemental_unit,
        })
    }

    fn main_energy(self) -> Result<DissociationEnergy, DissociationEnergyConversionError> {
        let unit = self.unit;
        if let Some(start) = self.ramp_start
            && let Some(end) = self.ramp_end
        {
            Ok(DissociationEnergy::Ramp { start, end, unit })
        } else if let Some(steps) = self.steps {
            Ok(DissociationEnergy::Stepped { steps, unit })
        } else if let Some(energy) = self.energy {
            Ok(DissociationEnergy::Energy { energy, unit })
        } else if self.ramp_start.is_some() || self.ramp_end.is_some() {
            Err(DissociationEnergyConversionError::IncompleteRamp(
                self.ramp_start,
                self.ramp_end,
            ))
        } else {
            Err(DissociationEnergyConversionError::NotEnergy(None))
        }
    }

    fn update(
        &mut self,
        param: &impl ParamLike,
        term: DissociationEnergyTerm,
    ) -> Result<(), DissociationEnergyConversionError> {
        match term {
            DissociationEnergyTerm::CollisionEnergy
            | DissociationEnergyTerm::ElectronBeamEnergy => {
                if let Some(e) = self.energy {
                    log::warn!("Multiple collision energy terms found, previously had energy {e}, got {:?}|{}={:?}", param.curie(), param.name(), param.value())
                }
                self.energy = Some(param.value().to_f32()?);
                self.default_unit(param, Unit::Electronvolt);
            }
            DissociationEnergyTerm::NormalizedCollisionEnergy => {
                if let Some(e) = self.energy {
                    log::warn!("Multiple collision energy terms found, previously had energy {e}, got {:?}|{}={:?}", param.curie(), param.name(), param.value())
                }
                self.energy = Some(param.value().to_f32()?);
                self.default_unit(param, Unit::Percent);
            }
            DissociationEnergyTerm::CollisionEnergyRampStart => {
                if let Some(e) = self.ramp_start {
                    log::warn!("Multiple collision energy ramp start terms found, previously had energy {e}, got {:?}|{}={:?}", param.curie(), param.name(), param.value())
                }
                self.ramp_start = Some(param.value().to_f32()?);
                self.default_unit(param, Unit::Electronvolt);
            }
            DissociationEnergyTerm::CollisionEnergyRampEnd => {
                if let Some(e) = self.ramp_end {
                    log::warn!("Multiple collision energy ramp end terms found, previously had energy {e}, got {:?}|{}={:?}", param.curie(), param.name(), param.value())
                }
                self.ramp_end = Some(param.value().to_f32()?);
                self.default_unit(param, Unit::Electronvolt);
            }
            DissociationEnergyTerm::PercentCollisionEnergyRampStart => {
                if let Some(e) = self.ramp_start {
                    log::warn!("Multiple collision energy ramp start terms found, previously had energy {e}, got {:?}|{}={:?}", param.curie(), param.name(), param.value())
                }
                self.ramp_start = Some(param.value().to_f32()?);
                self.default_unit(param, Unit::Percent);
            }
            DissociationEnergyTerm::PercentCollisionEnergyRampEnd => {
                if let Some(e) = self.ramp_start {
                    log::warn!("Multiple collision energy ramp start terms found, previously had energy {e}, got {:?}|{}={:?}", param.curie(), param.name(), param.value())
                }
                self.ramp_end = Some(param.value().to_f32()?);
                self.default_unit(param, Unit::Percent);
            }
            DissociationEnergyTerm::SupplementalCollisionEnergy => {
                if let Some(e) = self.supplemental {
                    log::warn!("Multiple supplemental collision energy terms found, previously had energy {e}, got {:?}|{}={:?}", param.curie(), param.name(), param.value())
                }
                self.supplemental = Some(param.value().to_f32()?);
                self.supplemental_unit = match param.unit() {
                    Unit::Unknown => {
                        log::debug!(
                            "No unit was provided for {0:?}|{1}={2}, defaulting to {3}",
                            param.curie(),
                            param.name(),
                            param.value(),
                            Unit::Electronvolt
                        );
                        Unit::Electronvolt
                    }
                    x => x,
                };
            }
            DissociationEnergyTerm::CollisionEnergySteps => {
                if let Some(e) = self.steps.as_ref() {
                    log::warn!("Multiple stepped collision energy terms found, previously had energy {e:?}, got {:?}|{}={:?}", param.curie(), param.name(), param.value())
                }
                let values: Result<Vec<_>, _> = param
                    .value()
                    .as_slice()
                    .iter()
                    .map(|v| v.to_f32())
                    .collect();
                self.steps = Some(values?.try_into()?);
                self.default_unit(param, Unit::Electronvolt);
            }
        }
        Ok(())
    }

    pub fn param(
        mut self,
        param: &impl ParamLike,
    ) -> Result<Self, DissociationEnergyConversionError> {
        if let Some(term) = param
            .curie()
            .as_ref()
            .and_then(DissociationEnergyTerm::from_curie)
        {
            self.update(param, term)?;
        }
        Ok(self)
    }

    pub fn build(self) -> Result<DissociationEnergy, DissociationEnergyConversionError> {
        let supplemental = self.supplementary_energy();
        let main = self.main_energy()?;
        match supplemental {
            Some(supplemental) => Ok(DissociationEnergy::Combined {
                primary: Box::new(main),
                supplementary: Box::new(supplemental),
            }),
            None => Ok(main),
        }
    }

    pub fn param_if(
        &mut self,
        param: &impl ParamLike,
    ) -> Result<bool, DissociationEnergyConversionError> {
        if let Some(term) = param
            .curie()
            .as_ref()
            .and_then(DissociationEnergyTerm::from_curie)
        {
            self.update(param, term)?;
            Ok(true)
        } else {
            Ok(false)
        }
    }
}

pub struct DissociationEnergyBuildFilter<T: ParamLike, I: Iterator<Item=T>> {
    state: Result<DissociationEnergyBuilderState, DissociationEnergyConversionError>,
    iter: I
}

impl<T: ParamLike, I: Iterator<Item=T>> Iterator for DissociationEnergyBuildFilter<T, I> {
    type Item = T;

    fn next(&mut self) -> Option<Self::Item> {
        while let Some(item) = self.iter.next() {
            match self.state.as_mut() {
                Ok(state) => {
                    match state.param_if(&item) {
                        Ok(used) => {
                            if !used {
                                return Some(item);
                            }
                        },
                        Err(err) => {
                            self.state = Err(err);
                            return Some(item)
                        },
                    }
                },
                Err(_) => {
                    return Some(item)
                },
            }
        }
        None
    }
}

impl<T: ParamLike, I: Iterator<Item=T>> DissociationEnergyBuildFilter<T, I> {
    pub fn new(iter: I) -> Self {
        Self {
            state: Ok(DissociationEnergyBuilderState::default()),
            iter
        }
    }

    pub fn build(self) -> Result<DissociationEnergy, DissociationEnergyConversionError> {
        self.state.and_then(|v| v.build())
    }
}



#[cfg(test)]
mod test {
    use super::*;

    #[test]
    fn test_categories() {
        assert!(DissociationMethodTerm::CollisionInducedDissociation.is_collisional());
        assert!(DissociationMethodTerm::BeamTypeCollisionInducedDissociation.is_collisional());
        assert!(!DissociationMethodTerm::BeamTypeCollisionInducedDissociation.is_electronic());
        assert!(!DissociationMethodTerm::ElectronTransferDissociation.is_collisional());
        assert!(DissociationMethodTerm::ElectronTransferDissociation.is_electronic());

        assert_eq!(
            DissociationEnergyTerm::CollisionEnergy.to_string(),
            "CollisionEnergy"
        );

        assert!(!DissociationEnergyTerm::CollisionEnergy.is_ramp_end());
        assert!(!DissociationEnergyTerm::NormalizedCollisionEnergy.is_ramp_start());
    }
}
