use std::{io, ops::{Deref, DerefMut}};

use crate::io::DetailLevel;

pub trait SeekRead: io::Read + io::Seek {}
impl<T: io::Read + io::Seek> SeekRead for T {}

/// Restore a temporary detail setting on early returns and dropped futures.
///
/// ```no_compile
/// // `self` is a SpectrumSource with `DetailLevel::Full` here
/// let spectrum = {
///     let level = *self.detail_level();
///     let mut guard = DetailLevelGuard::new(self, level, SpectrumSource::set_detail_level);
///     guard.set_detail_level(DetailLevel::MetadataOnly);
///     guard.get_spectrum_by_index(0)
/// };
/// // `spectrum` is loaded without its array data
/// // `self` once again has `DetailLevel::Full`
/// ```
///
/// Convenience wrappers are provided by the base traits like [`SpectrumSource`](super::SpectrumSource)
/// to make this a one-line invocation.
///
/// # See also
/// [`SpectrumSource::with_detail_level`](super::SpectrumSource::with_detail_level)
/// [`IonMobilityFrameSource::with_detail_level`](super::IonMobilityFrameSource::with_detail_level)
pub struct DetailLevelGuard<'a, T: ?Sized> {
    pub source: &'a mut T,
    saved: DetailLevel,
    restore: fn(&mut T, DetailLevel),
}

impl<'a, T: ?Sized> DerefMut for DetailLevelGuard<'a, T> {
    fn deref_mut(&mut self) -> &mut Self::Target {
        self.source
    }
}

impl<'a, T: ?Sized> Deref for DetailLevelGuard<'a, T> {
    type Target = T;

    fn deref(&self) -> &Self::Target {
        self.source
    }
}

impl<'a, T: ?Sized> DetailLevelGuard<'a, T> {
    pub fn new(source: &'a mut T, saved: DetailLevel, restore: fn(&mut T, DetailLevel)) -> Self {
        Self {
            source,
            saved,
            restore,
        }
    }

    /// Run a function `f` that takes a mutable reference to the inner type that returns
    /// a value of type `U` that consumes the guard
    pub fn then<U>(self, f: fn(&mut T) -> U) -> U {
        f(self.source)
    }
}

impl<T: ?Sized> Drop for DetailLevelGuard<'_, T> {
    fn drop(&mut self) {
        (self.restore)(self.source, self.saved);
    }
}

/// Reset the inner type that will have its file position reset after this
/// guard is dropped.
///
/// Convenience wrappers are provided by the base traits like [`SpectrumSource`](super::SpectrumSource)
/// to make this a one-line invocation.
///
/// # See also
/// [`SpectrumSource::reset_after`](super::SpectrumSource::reset_after)
/// [`IonMobilityFrameSource::reset_after`](super::IonMobilityFrameSource::reset_after)
pub struct ResetGuard<'a, T: ?Sized> {
    pub source: &'a mut T,
    restore: fn(&mut T),
}

impl<'a, T: ?Sized> ResetGuard<'a, T> {
    pub fn new(source: &'a mut T, restore: fn(&mut T)) -> Self {
        Self { source, restore }
    }

    /// Run a function `f` that takes a mutable reference to the inner type that returns
    /// a value of type `U` that consumes the guard
    pub fn then<U>(self, f: fn(&mut T) -> U) -> U {
        f(self.source)
    }
}

impl<'a, T: ?Sized> DerefMut for ResetGuard<'a, T> {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.source
    }
}

impl<'a, T: ?Sized> Deref for ResetGuard<'a, T> {
    type Target = T;

    fn deref(&self) -> &Self::Target {
        self.source
    }
}

impl<T: ?Sized> Drop for ResetGuard<'_, T> {
    fn drop(&mut self) {
        (self.restore)(self.source);
    }
}


#[derive(Debug, Clone, thiserror::Error)]
pub enum ReinterpretPeakTypesError {
    #[error("There is not enough information to convert peak types: {0}")]
    InsufficientInformation(String)
}
