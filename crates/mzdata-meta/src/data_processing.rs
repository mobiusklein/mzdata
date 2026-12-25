#![allow(unused)]
use std::fmt::Display;

use mzdata_param::ParamLike;

use crate::{impl_param_described, FindTerm};
use crate::params::{ControlledVocabulary, Param, ParamCow, ParamList};

use super::Software;

/// Describe a data processing method stage tied to a specific piece of [`Software`]
///
/// See <https://peptideatlas.org/tmp/mzML1.1.0.html#processingMethod>
#[derive(Debug, Clone, Default, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct ProcessingMethod {
    /// The order of application of this method in the processing pipeline
    pub order: i8,
    /// The software used
    pub software_reference: String,
    /// Controlled vocabulary and user parameters
    pub params: ParamList,
}

impl FindTerm for ProcessingMethod {}

impl ProcessingMethod {
    pub fn new(order: i8, software_reference: String, params: ParamList) -> Self {
        Self { order, software_reference, params }
    }

    pub fn actions(&self) -> impl Iterator<Item = DataTransformationAction> + '_ {
        self.params.iter().flat_map(|v| {
            if let Some(acc) = v.accession && v.controlled_vocabulary() == Some(ControlledVocabulary::MS) {
                if let Some(act) = DataProcessingAction::from_accession(acc) {
                    Some(DataTransformationAction::DataProcessingAction(act))
                } else if let Some(act) = FormatConversion::from_accession(acc) {
                    Some(DataTransformationAction::FormatConversion(act))
                } else {
                    None
                }
            } else {
                None
            }
        })
    }
}

/// Describe a complete data processing method, a series of [`ProcessingMethod`] transformations
/// through a pipeline of [`Software`].
///
/// See <https://peptideatlas.org/tmp/mzML1.1.0.html#dataProcessing>
#[derive(Debug, Clone, Default, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct DataProcessing {
    /// The identifier for this data processing pipeline
    pub id: String,
    /// The set of processing steps applied
    pub methods: Vec<ProcessingMethod>,
}

impl IntoIterator for DataProcessing {
    type Item = ProcessingMethod;

    type IntoIter = std::vec::IntoIter<ProcessingMethod>;

    fn into_iter(self) -> Self::IntoIter {
        self.methods.into_iter()
    }
}

impl<'a> IntoIterator for &'a DataProcessing {
    type Item = &'a ProcessingMethod;

    type IntoIter = std::slice::Iter<'a, ProcessingMethod>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

impl_param_described!(ProcessingMethod);

impl DataProcessing {
    /// Add a new [`ProcessingMethod`] to this processing pipeline. Its [`ProcessingMethod::order`] is set
    /// to the highest value of `order` in this pipeline plus one.
    pub fn push(&mut self, mut method: ProcessingMethod) {
        method.order = self.highest_order() + 1;
        self.methods.push(method)
    }

    /// Iterate over [`ProcessingMethod`]s in this pipeline
    pub fn iter(&self) -> std::slice::Iter<'_, ProcessingMethod> {
        self.methods.iter()
    }

    /// Iterate over [`ProcessingMethod`]s in this pipeline, mutably
    pub fn iter_mut(&mut self) -> std::slice::IterMut<'_, ProcessingMethod> {
        self.methods.iter_mut()
    }

    /// The number of steps in this pipeline
    pub fn len(&self) -> usize {
        self.methods.len()
    }

    pub fn is_empty(&self) -> bool {
        self.methods.is_empty()
    }

    /// Find the highest [`ProcessingMethod::order`] in this pipeline
    pub fn highest_order(&self) -> i8 {
        self.iter().map(|p| p.order).max().unwrap_or_default()
    }

    pub fn remove(&mut self, index: usize) -> ProcessingMethod {
        self.methods.remove(index)
    }
}

/// A root type for data transformations
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub enum DataTransformationAction {
    FormatConversion(FormatConversion),
    DataProcessingAction(DataProcessingAction),
    Other(Param),
}

impl Display for DataTransformationAction {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{:?}", self)
    }
}

/// A compile time checkable list mapping to [`MS:1000543|data processing action`](http://purl.obolibrary.org/obo/MS_1000543)
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum DataProcessingAction {
    Deisotoping,
    ChargeDeconvolution,
    PeakPicking,
    Smoothing,
    BaselineReduction,
    ChargeStateCalculation,
    PrecursorRecalculation,
    IntensityNormalization,
    MZCalibration,
    DataFiltering,
    AdductDeconvolution,
    IonMobilityDeconvolution,
}

impl From<DataProcessingAction> for Param {
    fn from(value: DataProcessingAction) -> Self {
        value.as_param_const().into()
    }
}

impl From<DataProcessingAction> for ParamCow<'static> {
    fn from(value: DataProcessingAction) -> Self {
        value.as_param_const()
    }
}

impl Display for DataProcessingAction {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{:?}", self)
    }
}

impl DataProcessingAction {
    pub const fn as_param_const(&self) -> ParamCow<'static> {
        const CV: ControlledVocabulary = ControlledVocabulary::MS;

        match self {
            DataProcessingAction::Deisotoping => CV.const_param_ident("deisotoping", 1000033),
            DataProcessingAction::ChargeDeconvolution => {
                CV.const_param_ident("charge deconvolution", 1000034)
            }
            DataProcessingAction::PeakPicking => CV.const_param_ident("peak picking", 1000035),
            DataProcessingAction::Smoothing => CV.const_param_ident("smoothing", 1000592),
            DataProcessingAction::BaselineReduction => {
                CV.const_param_ident("baseline reduction", 1000593)
            }
            DataProcessingAction::ChargeStateCalculation => {
                CV.const_param_ident("charge state calculation", 1000778)
            }
            DataProcessingAction::PrecursorRecalculation => {
                CV.const_param_ident("precursor recalculation", 1000780)
            }
            DataProcessingAction::IntensityNormalization => {
                CV.const_param_ident("intensity normalization", 1001484)
            }
            DataProcessingAction::MZCalibration => CV.const_param_ident("m/z calibration", 1001485),
            DataProcessingAction::DataFiltering => CV.const_param_ident("data filtering", 1001486),
            DataProcessingAction::AdductDeconvolution => {
                CV.const_param_ident("adduct deconvolution", 1003220)
            }
            DataProcessingAction::IonMobilityDeconvolution => {
                CV.const_param_ident("ion mobility deconvolution", 1003222)
            }
        }
    }

    pub const fn from_accession(accession: u32) -> Option<DataProcessingAction> {
        match accession {
            1000033 => Some(DataProcessingAction::Deisotoping),
            1000034 => Some(DataProcessingAction::ChargeDeconvolution),
            1000035 => Some(DataProcessingAction::PeakPicking),
            1000592 => Some(DataProcessingAction::Smoothing),
            1000593 => Some(DataProcessingAction::BaselineReduction),
            1000778 => Some(DataProcessingAction::ChargeStateCalculation),
            1000780 => Some(DataProcessingAction::PrecursorRecalculation),
            1001484 => Some(DataProcessingAction::IntensityNormalization),
            1001485 => Some(DataProcessingAction::MZCalibration),
            1001486 => Some(DataProcessingAction::DataFiltering),
            1003220 => Some(DataProcessingAction::AdductDeconvolution),
            1003222 => Some(DataProcessingAction::IonMobilityDeconvolution),
            _ => None,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum FormatConversion {
    ConversionToMzML,
    ConversionToMzMLb,
}

impl Display for FormatConversion {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{:?}", self)
    }
}

impl From<FormatConversion> for Param {
    fn from(value: FormatConversion) -> Self {
        value.to_param_const().into()
    }
}

impl From<FormatConversion> for ParamCow<'static> {
    fn from(value: FormatConversion) -> Self {
        value.to_param_const()
    }
}

impl FormatConversion {
    pub const fn to_param_const(&self) -> ParamCow<'static> {
        const CV: ControlledVocabulary = ControlledVocabulary::MS;

        match self {
            FormatConversion::ConversionToMzML => {
                CV.const_param_ident("Conversion to mzML", 1000544)
            }
            FormatConversion::ConversionToMzMLb => {
                CV.const_param_ident("Conversion to mzMLb", 1002839)
            }
        }
    }

    pub const fn from_accession(accession: u32) -> Option<FormatConversion> {
        match accession {
            1000544 => Some(Self::ConversionToMzML),
            1002839 => Some(Self::ConversionToMzMLb),
            _ => None,
        }
    }
}
