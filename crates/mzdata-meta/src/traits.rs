use std::{
    collections::HashMap,
    ops::{Deref, DerefMut},
};

use super::{
    DataProcessing, FileDescription, InstrumentConfiguration, MassSpectrometryRun, Sample,
    ScanSettings, Software,
};

/// Mass spectrometry data files have several facets of descriptive metadata
pub trait MSDataFileMetadata {
    /// The series of [`DataProcessing`] workflows applied to spectra in
    /// this data file.
    fn data_processings(&self) -> &Vec<DataProcessing>;
    /// A mapping over different [`InstrumentConfiguration`] modes that spectra
    /// were acquired under.
    fn instrument_configurations(&self) -> &HashMap<u32, InstrumentConfiguration>;
    /// A description of the contents and the sources for this mass spectrometry
    /// data file.
    fn file_description(&self) -> &FileDescription;
    /// The series of [`Software`] applied to the data file to apply different
    /// [`DataProcessing`] methods.
    fn softwares(&self) -> &Vec<Software>;

    /// A list of sample descriptions that were measured in this data file if
    /// available.
    fn samples(&self) -> &Vec<Sample>;

    /// A list of scan settings in [`ScanSettings`] pre-configured by the instrument
    ///  operator prior to the start of data acquisition.
    ///
    /// This information is relatively unstructured and unless manually specified will be absent
    /// from most formats.
    fn scan_settings(&self) -> Option<&Vec<ScanSettings>> {
        None
    }

    /// Mutably access the [`DataProcessing`] list for this data file
    fn data_processings_mut(&mut self) -> &mut Vec<DataProcessing>;
    /// Mutably access the [`InstrumentConfiguration`] mapping for this data file
    fn instrument_configurations_mut(&mut self) -> &mut HashMap<u32, InstrumentConfiguration>;
    /// Mutably access the [`FileDescription`] description of the contents and the
    /// sources for this mass spectrometry data file.
    fn file_description_mut(&mut self) -> &mut FileDescription;
    /// Mutably access the list of [`Software`] of this data file.
    fn softwares_mut(&mut self) -> &mut Vec<Software>;
    fn samples_mut(&mut self) -> &mut Vec<Sample>;

    /// Mutably access the list of [`ScanSettings`] for this dataset. Most formats do not
    /// possess a related concept and will not carry one.
    fn scan_settings_mut(&mut self) -> Option<&mut Vec<ScanSettings>> {
        None
    }

    /// Copy the metadata from another [`MSDataFileMetadata`] implementation into
    /// this one.
    fn copy_metadata_from(&mut self, source: &impl MSDataFileMetadata)
    where
        Self: Sized,
    {
        *self.data_processings_mut() = source.data_processings().clone();
        *self.instrument_configurations_mut() = source.instrument_configurations().clone();
        *self.file_description_mut() = source.file_description().clone();
        *self.softwares_mut() = source.softwares().clone();
        *self.samples_mut() = source.samples().clone();
        self.set_spectrum_count_hint(source.spectrum_count_hint());

        if let Some(settings) = source.scan_settings() {
            match self.scan_settings_mut() {
                Some(mine) => *mine = settings.clone(),
                None => {
                    log::debug!("Cannot store scan settings on this type of data file");
                }
            }
        }

        match source.run_description() {
            Some(run) => {
                self.set_run_description(run.clone());
            }
            None => {
                self.set_run_description(Default::default());
            }
        }
    }

    /// A hint about how many spectra are in this data file
    fn spectrum_count_hint(&self) -> Option<u64> {
        None
    }

    /// Set the hint if it is available to be set
    fn set_spectrum_count_hint(&mut self, _value: Option<u64>) {}

    /// Access the [`MassSpectrometryRun`] metadata record if it is available
    fn run_description(&self) -> Option<&MassSpectrometryRun> {
        None
    }

    /// Mutably access the [`MassSpectrometryRun`] metadata record if it is available
    fn run_description_mut(&mut self) -> Option<&mut MassSpectrometryRun> {
        None
    }

    /// Set the [`MassSpectrometryRun`] metadata record even if one does not yet
    /// exist.
    ///
    /// This is a no-op if the underlying type does not store the run itself
    fn set_run_description(&mut self, _run: MassSpectrometryRun) {}

    /// Get the name of the primary source file, if available
    fn source_file_name(&self) -> Option<&str> {
        self.file_description()
            .source_files
            .first()
            .map(|s| s.name.as_str())
    }
}

/// A helper data structure for implementing [`MSDataFileMetadata`] in a single common
/// implementation.
#[derive(Debug, Default, Clone)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct FileMetadataConfig {
    /// The description of the file's contents and the previous data files that were
    /// consumed to produce it.
    pub(crate) file_description: FileDescription,

    /// A mapping of different instrument configurations (source, analyzer, detector) components
    /// by ID string.
    pub(crate) instrument_configurations: HashMap<u32, InstrumentConfiguration>,

    /// The different software components that were involved in the processing and creation of this
    /// file.
    pub(crate) softwares: Vec<Software>,

    /// The list of samples which were analyzed in this file
    pub(crate) samples: Vec<Sample>,

    /// The list of shared parameters that describe scans in this file
    pub(crate) scan_settings: Vec<ScanSettings>,

    /// The data processing and signal transformation operations performed on the raw data in previous
    /// source files to produce this file's contents.
    pub(crate) data_processings: Vec<DataProcessing>,

    /// MS run attributes
    pub(crate) run: MassSpectrometryRun,

    /// The number of spectra in the run
    pub(crate) num_spectra: Option<u64>,
}

impl FileMetadataConfig {
    /// Create a [`FileMetadataConfigBuilder`] to incrementally build a [`FileMetadataConfig`]
    pub fn builder() -> FileMetadataConfigBuilder {
        FileMetadataConfigBuilder::default()
    }

    /// Create a new [`FileMetadataConfig`] from all of its parts.
    ///
    /// # See also
    /// - [`FileMetadataConfig::builder`]
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        file_description: FileDescription,
        instrument_configurations: HashMap<u32, InstrumentConfiguration>,
        softwares: Vec<Software>,
        samples: Vec<Sample>,
        scan_settings: Vec<ScanSettings>,
        data_processings: Vec<DataProcessing>,
        run: MassSpectrometryRun,
        num_spectra: Option<u64>,
    ) -> Self {
        Self {
            file_description,
            instrument_configurations,
            softwares,
            samples,
            scan_settings,
            data_processings,
            run,
            num_spectra,
        }
    }

    /// Decompose this [`FileMetadataConfig`] into its parts, in the same order
    /// as the arguments to [`FileMetadataConfig::new`].
    #[allow(clippy::type_complexity)]
    pub fn into_parts(
        self,
    ) -> (
        FileDescription,
        HashMap<u32, InstrumentConfiguration>,
        Vec<Software>,
        Vec<Sample>,
        Vec<ScanSettings>,
        Vec<DataProcessing>,
        MassSpectrometryRun,
        Option<u64>,
    ) {
        (
            self.file_description,
            self.instrument_configurations,
            self.softwares,
            self.samples,
            self.scan_settings,
            self.data_processings,
            self.run,
            self.num_spectra,
        )
    }
}

/// Incrementally build up a [`FileMetadataConfig`]
///
/// Any facet that is not set will be left as its default value.
#[derive(Debug, Default, Clone)]
pub struct FileMetadataConfigBuilder {
    file_description: FileDescription,
    instrument_configurations: HashMap<u32, InstrumentConfiguration>,
    softwares: Vec<Software>,
    samples: Vec<Sample>,
    scan_settings: Vec<ScanSettings>,
    data_processings: Vec<DataProcessing>,
    run: MassSpectrometryRun,
    num_spectra: Option<u64>,
}

impl FileMetadataConfigBuilder {
    /// Create a new, empty builder
    pub fn new() -> Self {
        Self::default()
    }

    /// Set the [`FileDescription`]
    pub fn file_description(mut self, file_description: FileDescription) -> Self {
        self.file_description = file_description;
        self
    }

    /// Set the [`InstrumentConfiguration`] mapping, replacing any existing entries
    pub fn instrument_configurations(
        mut self,
        instrument_configurations: HashMap<u32, InstrumentConfiguration>,
    ) -> Self {
        self.instrument_configurations = instrument_configurations;
        self
    }

    /// Add an [`InstrumentConfiguration`], keyed by its [`InstrumentConfiguration::id`].
    ///
    /// If a configuration with the same `id` is already present, it is replaced.
    pub fn add_instrument_configuration(
        mut self,
        instrument_configuration: InstrumentConfiguration,
    ) -> Self {
        self.instrument_configurations
            .insert(instrument_configuration.id, instrument_configuration);
        self
    }

    /// Set the list of [`Software`], replacing any existing entries
    pub fn softwares(mut self, softwares: Vec<Software>) -> Self {
        self.softwares = softwares;
        self
    }

    /// Append a [`Software`] to the list of software
    pub fn add_software(mut self, software: Software) -> Self {
        self.softwares.push(software);
        self
    }

    /// Set the list of [`Sample`], replacing any existing entries
    pub fn samples(mut self, samples: Vec<Sample>) -> Self {
        self.samples = samples;
        self
    }

    /// Append a [`Sample`] to the list of samples
    pub fn add_sample(mut self, sample: Sample) -> Self {
        self.samples.push(sample);
        self
    }

    /// Set the list of [`ScanSettings`], replacing any existing entries
    pub fn scan_settings(mut self, scan_settings: Vec<ScanSettings>) -> Self {
        self.scan_settings = scan_settings;
        self
    }

    /// Append a [`ScanSettings`] to the list of scan settings
    pub fn add_scan_settings(mut self, scan_settings: ScanSettings) -> Self {
        self.scan_settings.push(scan_settings);
        self
    }

    /// Set the list of [`DataProcessing`], replacing any existing entries
    pub fn data_processings(mut self, data_processings: Vec<DataProcessing>) -> Self {
        self.data_processings = data_processings;
        self
    }

    /// Append a [`DataProcessing`] to the list of data processing workflows
    pub fn add_data_processing(mut self, data_processing: DataProcessing) -> Self {
        self.data_processings.push(data_processing);
        self
    }

    /// Set the [`MassSpectrometryRun`] description
    pub fn run(mut self, run: MassSpectrometryRun) -> Self {
        self.run = run;
        self
    }

    /// Set the spectrum count hint
    pub fn spectrum_count_hint(mut self, num_spectra: Option<u64>) -> Self {
        self.num_spectra = num_spectra;
        self
    }

    /// Consume the builder to produce a [`FileMetadataConfig`]
    pub fn build(self) -> FileMetadataConfig {
        FileMetadataConfig {
            file_description: self.file_description,
            instrument_configurations: self.instrument_configurations,
            softwares: self.softwares,
            samples: self.samples,
            scan_settings: self.scan_settings,
            data_processings: self.data_processings,
            run: self.run,
            num_spectra: self.num_spectra,
        }
    }
}

impl From<FileMetadataConfigBuilder> for FileMetadataConfig {
    fn from(value: FileMetadataConfigBuilder) -> Self {
        value.build()
    }
}

impl<T> From<&T> for FileMetadataConfig
where
    T: MSDataFileMetadata,
{
    fn from(value: &T) -> Self {
        let mut this = Self::default();
        this.copy_metadata_from(value);
        this
    }
}

impl MSDataFileMetadata for FileMetadataConfig {
    fn data_processings(&self) -> &Vec<crate::DataProcessing> {
        &self.data_processings
    }
    fn instrument_configurations(
        &self,
    ) -> &std::collections::HashMap<u32, crate::InstrumentConfiguration> {
        &self.instrument_configurations
    }
    fn file_description(&self) -> &crate::FileDescription {
        &self.file_description
    }
    fn softwares(&self) -> &Vec<crate::Software> {
        &self.softwares
    }
    fn data_processings_mut(&mut self) -> &mut Vec<crate::DataProcessing> {
        &mut self.data_processings
    }
    fn instrument_configurations_mut(
        &mut self,
    ) -> &mut std::collections::HashMap<u32, crate::InstrumentConfiguration> {
        &mut self.instrument_configurations
    }
    fn file_description_mut(&mut self) -> &mut crate::FileDescription {
        &mut self.file_description
    }

    fn softwares_mut(&mut self) -> &mut Vec<crate::Software> {
        &mut self.softwares
    }

    fn samples(&self) -> &Vec<crate::Sample> {
        &self.samples
    }

    fn samples_mut(&mut self) -> &mut Vec<crate::Sample> {
        &mut self.samples
    }

    fn run_description(&self) -> Option<&crate::MassSpectrometryRun> {
        Some(&self.run)
    }

    fn run_description_mut(&mut self) -> Option<&mut crate::MassSpectrometryRun> {
        Some(&mut self.run)
    }

    fn set_run_description(&mut self, run: crate::MassSpectrometryRun) {
        self.run = run;
    }

    fn scan_settings(&self) -> Option<&Vec<crate::ScanSettings>> {
        Some(&self.scan_settings)
    }

    fn scan_settings_mut(&mut self) -> Option<&mut Vec<crate::ScanSettings>> {
        Some(&mut self.scan_settings)
    }

    fn set_spectrum_count_hint(&mut self, _value: Option<u64>) {
        self.num_spectra = _value
    }

    fn spectrum_count_hint(&self) -> Option<u64> {
        self.num_spectra
    }
}

#[macro_export]
/// Assumes a field for the non-`Option` facets of the [`MSDataFileMetadata`]
/// implementation are present. Passing an extra level `extended` token implements
/// the optional methods.
macro_rules! impl_metadata_trait {
    (extended) => {
        $crate::impl_metadata_trait!();
    };
    () => {
        fn data_processings(&self) -> &Vec<$crate::DataProcessing> {
            &self.data_processings
        }

        fn instrument_configurations(
            &self,
        ) -> &std::collections::HashMap<u32, $crate::InstrumentConfiguration> {
            &self.instrument_configurations
        }
        fn file_description(&self) -> &$crate::FileDescription {
            &self.file_description
        }
        fn softwares(&self) -> &Vec<$crate::Software> {
            &self.softwares
        }

        fn data_processings_mut(&mut self) -> &mut Vec<$crate::DataProcessing> {
            &mut self.data_processings
        }

        fn instrument_configurations_mut(
            &mut self,
        ) -> &mut std::collections::HashMap<u32, $crate::InstrumentConfiguration> {
            &mut self.instrument_configurations
        }

        fn file_description_mut(&mut self) -> &mut $crate::FileDescription {
            &mut self.file_description
        }

        fn softwares_mut(&mut self) -> &mut Vec<$crate::Software> {
            &mut self.softwares
        }

        fn samples(&self) -> &Vec<$crate::Sample> {
            &self.samples
        }

        fn samples_mut(&mut self) -> &mut Vec<$crate::Sample> {
            &mut self.samples
        }

        fn run_description(&self) -> Option<&$crate::MassSpectrometryRun> {
            Some(&self.run)
        }

        fn run_description_mut(&mut self) -> Option<&mut $crate::MassSpectrometryRun> {
            Some(&mut self.run)
        }

        fn scan_settings(&self) -> Option<&Vec<$crate::ScanSettings>> {
            Some(&self.scan_settings)
        }

        fn scan_settings_mut(&mut self) -> Option<&mut Vec<$crate::ScanSettings>> {
            Some(&mut self.scan_settings)
        }

        fn set_run_description(&mut self, run: $crate::MassSpectrometryRun) {
            self.run = run;
        }
    };
}

#[macro_export]
/// Delegates the implementation of [`MSDataFileMetadata`] to a member. Passing an extra
/// level `extended` token implements the optional methods.
macro_rules! delegate_impl_metadata_trait {

    (expr, $self:ident => $impl:tt, &mut => $mut_impl:tt) => {

        fn data_processings(&self) -> &Vec<$crate::DataProcessing> {
            let $self = self;
            let step = $impl;
            step.data_processings()
        }

        fn instrument_configurations(&self) -> &std::collections::HashMap<u32, $crate::InstrumentConfiguration> {
            let $self = self;
            let step = $impl;
            step.instrument_configurations()
        }

        fn file_description(&self) -> &$crate::FileDescription {
            let $self = self;
            let step = $impl;
            step.file_description()
        }

        fn softwares(&self) -> &Vec<$crate::Software> {
            let $self = self;
            let step = $impl;
            step.softwares()
        }

        fn samples(&self) -> &Vec<$crate::Sample> {
            let $self = self;
            let step = $impl;
            step.samples()
        }

        fn data_processings_mut(&mut self) -> &mut Vec<$crate::DataProcessing> {
            let $self = self;
            let step = $mut_impl;
            step.data_processings_mut()
        }

        fn instrument_configurations_mut(&mut self) -> &mut std::collections::HashMap<u32, $crate::InstrumentConfiguration> {
            let $self = self;
            let step = $mut_impl;
            step.instrument_configurations_mut()
        }

        fn file_description_mut(&mut self) -> &mut $crate::FileDescription {
            let $self = self;
            let step = $mut_impl;
            step.file_description_mut()
        }

        fn softwares_mut(&mut self) -> &mut Vec<$crate::Software> {
            let $self = self;
            let step = $mut_impl;
            step.softwares_mut()
        }

        fn samples_mut(&mut self) -> &mut Vec<$crate::Sample> {
            let $self = self;
            let step = $mut_impl;
            step.samples_mut()
        }

        fn spectrum_count_hint(&self) -> Option<u64> {
            let $self = self;
            let step = $impl;
            step.spectrum_count_hint()
        }

        fn set_spectrum_count_hint(&mut self, _value: Option<u64>) {
            let $self = self;
            let step = $mut_impl;
            step.set_spectrum_count_hint(_value);
        }

        fn run_description(&self) -> Option<&$crate::MassSpectrometryRun> {
            let $self = self;
            let step = $impl;
            step.run_description()
        }

        fn run_description_mut(&mut self) -> Option<&mut $crate::MassSpectrometryRun> {
            let $self = self;
            let step = $mut_impl;
            step.run_description_mut()
        }

        fn set_run_description(&mut self, run: $crate::MassSpectrometryRun) {
            let $self = self;
            let step = $mut_impl;
            step.set_run_description(run);
        }

        fn source_file_name(&self) -> Option<&str> {
            let $self = self;
            let step = $impl;
            step.source_file_name()
        }

        fn scan_settings(&self) -> Option<&Vec<$crate::ScanSettings>> {
            let $self = self;
            let step = $impl;
            step.scan_settings()
        }

        fn scan_settings_mut(&mut self) -> Option<&mut Vec<$crate::ScanSettings>> {
            let $self = self;
            let step = $mut_impl;
            step.scan_settings_mut()
        }
    };
    ($src:tt, extended) => {
        $crate::delegate_impl_metadata_trait!($src);
    };
    ($src:tt) => {
        $crate::delegate_impl_metadata_trait!(expr, this => { &this.$src }, &mut => { &mut this.$src });
    };
}

impl<T: MSDataFileMetadata> MSDataFileMetadata for Box<T> {
    delegate_impl_metadata_trait!(expr, x => { x.deref() }, &mut => { x.deref_mut() });
}

/// [`MSDataFileMetadata`] may be accessed on [`std::sync::Arc`] wrapping types that implement the trait,
/// but attempting to use the mutable methods will panic if the underlying instance is already shared.
impl<T: MSDataFileMetadata> MSDataFileMetadata for std::sync::Arc<T> {
    delegate_impl_metadata_trait!(expr, x => { x.deref() }, &mut => { std::sync::Arc::get_mut(x).unwrap_or_else(|| panic!("Attempting to modify `MSDataFileMetadata` via a shared reference")) });
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_builder() {
        let ic1 = InstrumentConfiguration {
            id: 1,
            ..Default::default()
        };
        let ic2 = InstrumentConfiguration {
            id: 2,
            ..Default::default()
        };
        let sw = Software {
            id: "sw1".to_string(),
            ..Default::default()
        };
        let dp = DataProcessing {
            id: "dp1".to_string(),
            ..Default::default()
        };
        let sample = Sample {
            id: "s1".to_string(),
            ..Default::default()
        };
        let settings = ScanSettings {
            id: "ss1".to_string(),
            ..Default::default()
        };
        let run = MassSpectrometryRun {
            id: Some("run1".to_string()),
            ..Default::default()
        };

        let config = FileMetadataConfig::builder()
            .add_instrument_configuration(ic1.clone())
            .add_instrument_configuration(ic2.clone())
            .add_software(sw.clone())
            .add_data_processing(dp.clone())
            .add_sample(sample.clone())
            .add_scan_settings(settings)
            .run(run.clone())
            .spectrum_count_hint(Some(42))
            .build();

        assert_eq!(config.instrument_configurations().len(), 2);
        assert_eq!(config.instrument_configurations().get(&1), Some(&ic1));
        assert_eq!(config.instrument_configurations().get(&2), Some(&ic2));
        assert_eq!(config.softwares(), &vec![sw]);
        assert_eq!(config.data_processings(), &vec![dp]);
        assert_eq!(config.samples(), &vec![sample]);
        assert_eq!(config.scan_settings().unwrap().len(), 1);
        assert_eq!(config.scan_settings().unwrap()[0].id, "ss1");
        assert_eq!(config.run_description(), Some(&run));
        assert_eq!(config.spectrum_count_hint(), Some(42));
        assert_eq!(config.file_description(), &FileDescription::default());
    }

    #[test]
    fn test_builder_setters_replace() {
        let config = FileMetadataConfig::builder()
            .add_software(Software {
                id: "old".to_string(),
                ..Default::default()
            })
            .softwares(vec![Software {
                id: "new".to_string(),
                ..Default::default()
            }])
            .build();
        assert_eq!(config.softwares().len(), 1);
        assert_eq!(config.softwares()[0].id, "new");

        let config: FileMetadataConfig = FileMetadataConfigBuilder::new().into();
        assert!(config.softwares().is_empty());
        assert_eq!(config.spectrum_count_hint(), None);
    }

    #[test]
    fn test_into_parts_roundtrip() {
        let ic = InstrumentConfiguration {
            id: 3,
            ..Default::default()
        };
        let sw = Software {
            id: "sw1".to_string(),
            ..Default::default()
        };
        let run = MassSpectrometryRun {
            id: Some("run1".to_string()),
            ..Default::default()
        };
        let config = FileMetadataConfig::builder()
            .add_instrument_configuration(ic.clone())
            .add_software(sw.clone())
            .add_scan_settings(ScanSettings {
                id: "ss1".to_string(),
                ..Default::default()
            })
            .run(run.clone())
            .spectrum_count_hint(Some(7))
            .build();

        let (
            file_description,
            instrument_configurations,
            softwares,
            samples,
            scan_settings,
            data_processings,
            run_out,
            num_spectra,
        ) = config.into_parts();

        assert_eq!(file_description, FileDescription::default());
        assert_eq!(instrument_configurations.get(&3), Some(&ic));
        assert_eq!(softwares, vec![sw.clone()]);
        assert!(samples.is_empty());
        assert_eq!(scan_settings.len(), 1);
        assert_eq!(scan_settings[0].id, "ss1");
        assert!(data_processings.is_empty());
        assert_eq!(run_out, run);
        assert_eq!(num_spectra, Some(7));

        let rebuilt = FileMetadataConfig::new(
            file_description,
            instrument_configurations,
            softwares,
            samples,
            scan_settings,
            data_processings,
            run_out,
            num_spectra,
        );
        assert_eq!(rebuilt.softwares(), &vec![sw]);
        assert_eq!(rebuilt.run_description(), Some(&run));
        assert_eq!(rebuilt.spectrum_count_hint(), Some(7));
    }
}
