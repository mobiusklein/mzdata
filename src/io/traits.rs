//! The I/O traits, re-exported from [`mzdata_io_traits`], along with adapters that
//! need more than that crate provides.

#[cfg(feature = "mzsignal")]
mod peak_picking;

pub use mzdata_io_traits::traits::{
    MZFileReader, MemorySpectrumSource, RandomAccessSpectrumGroupingIterator,
    RandomAccessSpectrumIterator, RandomAccessSpectrumSource, SpectrumAccessError,
    SpectrumIterator, SpectrumReceiver, SpectrumSource,
    SpectrumSourceWithMetadata, SpectrumWriter, StreamingSpectrumIterator,
    ArrayTypeDiscovery,
};
pub use mzdata_io_traits::traits::{DetailLevelGuard, SeekRead, ResetGuard, ReinterpretPeakTypesError};

pub use mzdata_io_traits::traits::{
    BorrowedGeneric3DIonMobilityFrameSource, Generic3DIonMobilityFrameSource,
    IonMobilityFrameAccessError, IonMobilityFrameIterator,
    IonMobilityFrameSource, IonMobilityFrameWriter, RandomAccessIonMobilityFrameIterator,
    RandomAccessIonMobilityFrameGroupingIterator,
    IntoIonMobilityFrameSourceError,
    IntoIonMobilityFrameSource
};

pub use mzdata_io_traits::traits::{ChromatogramIterator, ChromatogramSource};

pub use mzdata_io_traits::group::{SpectrumGrouping, IonMobilityFrameGrouping};

#[cfg(feature = "async_partial")]
pub use mzdata_io_traits::traits::{AsyncSpectrumSource, AsyncRandomAccessSpectrumIterator, SpectrumStream};

#[cfg(feature = "async_partial")]
pub use mzdata_io_traits::traits::AsyncChromatogramSource;

#[cfg(feature = "async_partial")]
pub use mzdata_io_traits::traits::{
    AsyncGeneric3DIonMobilityFrameSource, AsyncIntoIonMobilityFrameSource,
    AsyncIonMobilityFrameSource, AsyncRandomAccessIonMobilityFrameIterator, IonMobilityFrameStream,
};

#[cfg(feature = "mzsignal")]
pub use peak_picking::PeakPicking;

#[cfg(feature = "async")]
pub use mzdata_io_traits::traits::AsyncMZFileReader;

// Tests here need a concrete reader. The rest are in `mzdata-io-traits`.
#[cfg(all(test, feature = "mzml"))]
mod test {
    use super::*;

    #[test]
    fn test_failed_detail_checks() -> std::io::Result<()> {
        use crate::io::{DetailLevel, OffsetIndex};
        for level in [
            DetailLevel::Full,
            DetailLevel::Lazy,
            DetailLevel::MetadataOnly,
        ] {
            let mut reader = crate::MzMLReader::open_path("test/data/small.mzML")?;
            reader.set_detail_level(level);
            let mut index = OffsetIndex::new("spectrum".into());
            index.insert("invalid offset", u64::MAX);
            index.init = true;
            reader.set_index(index);
            assert!(reader.get_spectrum_by_time(1.0).is_none());
            assert_eq!(*reader.detail_level(), level);
            assert!(reader.has_ion_mobility().is_none());
            assert_eq!(*reader.detail_level(), level);
            reader.set_index(OffsetIndex::new("spectrum".into()));
            assert!(reader.get_spectrum_by_time(1.0).is_none());
            assert_eq!(
                reader.has_ion_mobility(),
                Some(crate::spectrum::HasIonMobility::None)
            );
            assert_eq!(*reader.detail_level(), level);
        }
        Ok(())
    }
}
