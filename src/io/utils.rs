pub use mzdata_io_traits::utils::{DetailLevel, PreBufferedStream};

#[cfg(feature = "checksum")]
pub use mzdata_io_traits::utils::checksum_file;
#[cfg(feature = "mzml")]
pub(crate) use mzdata_io_traits::utils::SHA1HashingStream;

#[cfg(feature = "parallelism")]
pub use mzdata_io_traits::utils::ConcurrentLoader;

// Tests here need a concrete reader. The rest are in `mzdata-io-traits`.
#[cfg(all(test, feature = "parallelism", feature = "mzml"))]
mod test {
    use std::{fs, io};

    use super::*;

    #[test]
    fn test_parallel_load() -> io::Result<()> {
        use crate::prelude::*;

        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .unwrap();
        for num_threads in [Some(4), Some(0), None] {
            let loader =
                ConcurrentLoader::new("./test/data/batching_test.mzML".into(), num_threads);
            let spectra = pool.install(|| loader.load::<crate::MzMLReader<fs::File>, _, _, _>())?;
            assert_eq!(spectra.len(), 2232);
            for (index, spectrum) in spectra.iter().enumerate() {
                assert_eq!(spectrum.index(), index);
            }
        }

        Ok(())
    }
}
