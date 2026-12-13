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
}

impl<T: ?Sized> Drop for DetailLevelGuard<'_, T> {
    fn drop(&mut self) {
        (self.restore)(self.source, self.saved);
    }
}
