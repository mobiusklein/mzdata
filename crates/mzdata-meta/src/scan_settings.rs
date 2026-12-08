use crate::params::Param;

#[derive(Debug, Default, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct Target {
    pub id: Option<String>,
    pub params: Vec<Param>
}

impl FromIterator<Param> for Target {
    fn from_iter<T: IntoIterator<Item = Param>>(iter: T) -> Self {
        let params = Vec::from_iter(iter);
        Self::new(None, params)
    }
}

impl Target {
    pub fn new(id: Option<String>, params: Vec<Param>) -> Self {
        Self { id, params }
    }
}

crate::impl_param_described!(Target);

/// Description of the acquisition settings of the instrument prior to the start of the run
#[derive(Debug, Default, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct ScanSettings {
    /// A unique identifier
    pub id: String,
    /// List with the source files containing the acquisition settings
    pub source_file_refs: Vec<String>,
    /// Target list (or 'inclusion list') configured prior to the run
    pub targets: Vec<Target>,
    /// The controlled vocabulary and user parameters of the settings
    pub params: Vec<Param>,
}

impl ScanSettings {
    pub fn new(id: String, params: Vec<Param>, source_file_refs: Vec<String>, targets: Vec<Target>) -> Self {
        Self { id, params, source_file_refs, targets }
    }
}

crate::impl_param_described!(ScanSettings);