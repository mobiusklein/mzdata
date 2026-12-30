//! Reader implementation for Thermo RAW files, [`ThermoRawReaderType`].
//!
//! **Requires the `thermo` feature**
//!
//! Depends upon the [`thermorawfilereader`] crate which manages the self-hosted `.NET`
//! runtime. You must still have a working [`.NET 8`](https://dotnet.microsoft.com/en-us/download/dotnet/8.0) runtime installed on the machine you
//! wish to run this on until Thermo's library supports .NET ahead-of-time compilation. For scripted installation of the .NET runtime
//! see <https://dotnet.microsoft.com/en-us/download/dotnet/scripts>.
//!
//! ```no_run
//! use std::io;
//!
//! use mzdata::prelude::*;
//! use mzdata::io::ThermoRawReader;
//!
//! # fn main() -> io::Result<()> {
//! let mut reader = ThermoRawReader::open_path("./test/data/small.RAW")?;
//! let scan = reader.get_spectrum_by_index(0).unwrap();
//! assert_eq!(scan.index(), 0);
//! assert_eq!(reader.len(), 48);
//! #    Ok(())
//! # }
//! ```
//! # Licensing
//! By using this library, you agree to the [RawFileReader License](https://github.com/thermofisherlsms/RawFileReader/blob/main/License.doc)
//!
//! # Instrument configuration database
//! Like other tooling that works with instrument vendor files, as new instruments are released, information about the model names and their
//! components takes time to percolate through the ecosystem. If `mzdata` encounters an instrument it doesn't recognize, it won't know how to
//! fill in the [`InstrumentConfiguration`](crate::meta::InstrumentConfiguration) for that instrument, and will `panic` by default. Set the
//! `MZDATA_IGNORE_UNKNOWN_INSTRUMENT` environment variable to `ignore` to tell the library to just assume this is the default (empty) instrument
//! configuration and carry on with a warning, or `silent` to suppress the warning too. Not all APIs may know how to cope with this!

pub use mzdata_thermo::*;




#[cfg(test)]
mod test {
    use super::*;

    use std::fs;
    use std::io;

    use mzdata_bindata::ArrayType;
    use mzdata_io_traits::DetailLevel;
    use mzdata_spectrum::ScanPolarity;
    use mzdata_spectrum::SignalContinuity;

    use crate::MzMLReader;
    use crate::prelude::*;

    #[test]
    fn test_read_metadata() -> io::Result<()> {
        let reader = ThermoRawReader::open_path("./test/data/small.RAW")?;
        let sf = &reader.file_description().source_files[0];
        assert_eq!(sf.id, "RAW1");
        assert_eq!(sf.name, "small.RAW");
        assert_eq!(reader.source_file_name().unwrap(), sf.name);
        assert_eq!(
            sf.get_param_by_name("SHA-1").unwrap().value,
            "b43e9286b40e8b5dbc0dfa2e428495769ca96a96"
        );

        assert!(
            reader
                .file_description()
                .get_param_by_accession("MS:1000579")
                .is_some()
        );
        assert!(
            reader
                .file_description()
                .get_param_by_accession("MS:1000580")
                .is_some()
        );

        let confs = reader.instrument_configurations();
        assert_eq!(confs.len(), 2);

        let conf = confs.get(&0).unwrap();
        assert_eq!(conf.id, 0);
        assert_eq!(conf.components.len(), 3);
        assert_eq!(conf.software_reference, "thermo_xcalibur");
        assert_eq!(
            conf.get_param_by_accession("MS:1000448").unwrap().name(),
            "LTQ FT"
        );

        let sw = reader
            .softwares()
            .iter()
            .find(|s| s.id == "thermo_xcalibur")
            .unwrap();
        assert!(sw.is_acquisition());
        assert!(sw.is_data_processing());

        assert_eq!(reader.samples().len(), 1);

        assert_eq!(reader.spectrum_count_hint(), Some(reader.len() as u64));

        Ok(())
    }

    #[test]
    fn test_vs_mzml() -> io::Result<()> {
        let reader = ThermoRawReader::open_path("./test/data/small.RAW")?;
        let ref_reader = MzMLReader::open_path("./test/data/small.mzML")?;

        let spectra: Vec<_> = reader.collect();
        let ref_spectra: Vec<_> = ref_reader.collect();

        assert_eq!(spectra.len(), ref_spectra.len());

        spectra.iter().zip(ref_spectra.iter()).for_each(|(s, r)| {
            assert_eq!(s.id(), r.id());
            assert_eq!(s.index(), r.index());
            assert_eq!(s.ms_level(), r.ms_level());
            assert!(
                (s.start_time() - r.start_time()).abs() < 1e-3,
                "{} - {} = {}",
                s.start_time(),
                r.start_time(),
                s.start_time() - r.start_time()
            );
            if s.ms_level() == 2 {
                let prec_s = s.precursor().unwrap();
                let prec_r = r.precursor().unwrap();
                assert_eq!(prec_r.precursor_id, prec_s.precursor_id);
                assert_eq!(prec_r.activation, prec_s.activation);
                assert_eq!(prec_r.isolation_window, prec_s.isolation_window);

                let ps = s.precursor().unwrap().ion().unwrap();
                let pr = r.precursor().unwrap().ion().unwrap();
                assert!(
                    (ps.mz() - pr.mz()).abs() < 1e-3,
                    "{} - {} = {}",
                    ps.mz(),
                    pr.mz(),
                    ps.mz() - pr.mz()
                );
                assert_eq!(ps.charge, pr.charge);
            }
        });

        for i in [0, 1, 3, 5, 10, 20, 30] {
            let s1 = &spectra[i];
            let r1 = &ref_spectra[i];

            if s1.raw_arrays().is_some() {
                let as1 = s1.raw_arrays().unwrap();
                let ar1 = r1.raw_arrays().unwrap();

                assert_eq!(as1.mzs().unwrap().len(), ar1.mzs().unwrap().len());
                as1.mzs()
                    .unwrap()
                    .iter()
                    .enumerate()
                    .zip(ar1.mzs().unwrap().iter())
                    .for_each(|((i, s), r)| {
                        assert!((s - r).abs() < 1e-3, "[{i}]{s} - {r} = {}", s - r);
                    });
                assert_eq!(as1.intensities().unwrap().len(), as1.mzs().unwrap().len());
                as1.intensities()
                    .unwrap()
                    .iter()
                    .enumerate()
                    .zip(ar1.intensities().unwrap().iter())
                    .for_each(|((i, s), r)| {
                        assert!((s - r).abs() < 1e-3, "[{i}]{s} - {r} = {}", s - r);
                    });
            } else {
                for (i, (a, b)) in s1.peaks().iter().zip(r1.peaks().iter()).enumerate() {
                    let e = a.mz - b.mz;
                    assert!(e.abs() < 1e-3, "[{i}]{} - {} = {e}", a.mz, b.mz);
                    let e = a.intensity - b.intensity;
                    assert!(
                        e.abs() < 1e-3,
                        "[{i}]{} - {} = {e}",
                        a.intensity,
                        b.intensity
                    );
                }
            }
        }

        Ok(())
    }

    #[test]
    fn test_read_spectra() -> io::Result<()> {
        let mut reader = ThermoRawReader::new_with_detail_level_and_centroiding(
            "./test/data/small.RAW",
            DetailLevel::Lazy,
            false,
        )?;
        assert_eq!(reader.len(), 48);

        let groups: Vec<_> = reader.groups().collect();
        assert_eq!(groups.len(), 14);

        let spec = reader.get_spectrum_by_index(0).unwrap();
        let first_sid = spec.id();
        assert_eq!(spec.peaks().len(), 19913);
        assert!(
            (spec.peaks().tic() - 71263170.0).abs() < 1.0,
            "TIC = {}, diff {}",
            spec.peaks().tic(),
            spec.peaks().tic() - 71263170.0
        );

        let bp = spec.peaks().base_peak();
        assert!(
            (bp.mz - 810.41547).abs() < 1e-3,
            "Base Peak m/z = {}, Diff = {}",
            bp.mz,
            bp.mz - 810.41547
        );

        assert_eq!(spec.ms_level(), 1);
        assert_eq!(spec.signal_continuity(), SignalContinuity::Profile);
        assert_eq!(spec.polarity(), ScanPolarity::Positive);

        let event = spec.acquisition().first_scan().unwrap();
        assert_eq!(1, event.instrument_configuration_id);

        assert!((event.injection_time - 68.227486).abs() < 1e-3);
        assert!((event.start_time - 0.004935).abs() < 1e-3);

        for _ in reader.instrument_configurations().iter() {}

        assert!(!reader.get_centroiding());
        reader.set_centroiding(true);
        assert!(reader.get_centroiding());
        let spec_centr = reader.get_spectrum_by_index(spec.index()).unwrap();
        assert_eq!(spec_centr.signal_continuity(), SignalContinuity::Centroid);
        assert!(spec_centr.peaks.is_some());

        let scan = reader.start_from_index(20).unwrap().next().unwrap();
        assert_eq!(scan.index(), 20);
        let time = scan.start_time();
        let scan = reader
            .start_from_id(first_sid)
            .ok()
            .and_then(|it| it.next())
            .unwrap();
        assert_eq!(scan.index(), 0);
        let scan = reader
            .start_from_time(time)
            .ok()
            .and_then(|it| it.next())
            .unwrap();
        assert_eq!(scan.index(), 20);

        reader.reset();
        Ok(())
    }

    #[test]
    fn test_sniff() -> io::Result<()> {
        let mut handle = fs::File::open("./test/data/small.RAW")?;
        let mut buf: [u8; 128] = [0; 128];
        handle.read_exact(&mut buf)?;
        assert!(is_thermo_raw_prefix(&buf));
        buf.reverse();
        assert!(!is_thermo_raw_prefix(&buf));
        Ok(())
    }

    #[test]
    fn test_read_chromatograms() -> io::Result<()> {
        let mut reader = ThermoRawReader::open_path("./test/data/small.RAW")?;
        let tic = reader.get_chromatogram_by_id("TIC").unwrap();
        let exp_n = reader.len();
        let obs_n = tic.time()?.len();
        assert_eq!(obs_n, exp_n);

        let tic = reader.get_chromatogram_by_id("BPC").unwrap();
        let exp_n = reader.len();
        let obs_n = tic.time()?.len();
        assert_eq!(obs_n, exp_n);

        let tic = reader.get_chromatogram_by_index(0).unwrap();
        let exp_n = reader.len();
        let obs_n = tic.time()?.len();
        assert_eq!(obs_n, exp_n);

        let tic = reader.get_chromatogram_by_index(1).unwrap();
        let exp_n = reader.len();
        let obs_n = tic.time()?.len();
        assert_eq!(obs_n, exp_n);

        assert_eq!(reader.iter_chromatograms().count(), 2);
        Ok(())
    }

    #[test]
    fn test_extended_data_model() -> io::Result<()> {
        let mut reader = ThermoRawReader::open_path("./test/data/small.RAW")?;
        reader.set_centroiding(true);
        reader.set_load_extended_spectrum_data(true);

        let spec = reader.get_spectrum_by_index(0).unwrap();
        let arrays = spec.arrays.as_ref().unwrap();
        assert!(
            arrays
                .iter()
                .find(|(k, _)| **k == ArrayType::ChargeArray)
                .is_some()
        );
        assert!(
            arrays
                .iter()
                .find(|(k, _)| **k == ArrayType::SignalToNoiseArray)
                .is_some()
        );
        assert!(
            arrays
                .iter()
                .find(|(k, _)| **k == ArrayType::BaselineArray)
                .is_some()
        );
        Ok(())
    }
}