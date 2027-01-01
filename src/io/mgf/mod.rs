//! Read and write [MGF](https://www.matrixscience.com/help/data_file_help.html#GEN) files.
//! Supports random access when reading from a source that supports [`io::Seek`](std::io::Seek).
//!
//! **Requires the `mgf` feature, enabled by default**
#![cfg(feature = "mgf")]
mod reader;
mod writer;

pub use reader::{
    DefaultTitleIndexing, DefaultTitleParser, MGFError, MGFParserState, MGFReader, MGFReaderType,
    ScansIndexing, TPPTitleParser, TPPTitleParsingNativeIDIndexing,
    TPPTitleParsingScanNumberIndexing, MGFIndexing, MGFTitle,
};
pub use writer::{
    MGFHeaderStyle, MGFWriter, MGFWriterType, MZDataMGFStyle, SimpleMGFStyle, SimpleMGFWriter,
    SimpleMGFWriterType,
};

#[cfg(feature = "async_partial")]
mod async_reader;

#[cfg(feature = "async_partial")]
pub use crate::io::mgf::async_reader::{
    MGFReader as AsyncMGFReader, MGFReaderType as AsyncMGFReaderType,
};

pub fn is_mgf(buf: &[u8]) -> bool {
    let needle = b"BEGIN IONS";
    buf.windows(needle.len()).any(|window| window == needle)
}

#[cfg(test)]
mod test {
    use crate::io::mgf::reader::{
        TPPTitleParsingNativeIDIndexing, TPPTitleParsingScanNumberIndexing,
    };
    use crate::io::DetailLevel;
    use crate::spectrum::RefPeakDataLevel;
    use crate::CentroidSpectrum;
    use crate::{io::RestartableGzDecoder, prelude::*};
    use mzpeaks::{CentroidPeak, DeconvolutedPeak, IndexedCoordinate};

    use super::*;
    use std::{fs, io, path};

    const READ_INTO_MGF: &[u8] = b"BEGIN IONS\nTITLE=charged\nPEPMASS=400\n100 10 2\nEND IONS\nBEGIN IONS\nTITLE=centroid\nPEPMASS=500\n200 20\nEND IONS\nBEGIN IONS\nTITLE=charged again\nPEPMASS=600\n300 30 3\nEND IONS\nBEGIN IONS\nTITLE=empty\nPEPMASS=700\nEND IONS\n";

    const COMMENTED_MGF: &[u8] = b"# Mascot Distiller\n; peak list\nMASS=Monoisotopic\n! comment\n/ comment\nBEGIN IONS\nTITLE=first\nPEPMASS=400\n100 10\nEND IONS\n# between spectra\nBEGIN IONS\nTITLE=second\nPEPMASS=500\n200 20\nEND IONS\n";
    const UNCOMMENTED_MGF: &[u8] = b"MASS=Monoisotopic\nBEGIN IONS\nTITLE=first\nPEPMASS=400\n100 10\nEND IONS\nBEGIN IONS\nTITLE=second\nPEPMASS=500\n200 20\nEND IONS\n";
    const PEAKLESS_MGF: &[u8] = b"BEGIN IONS\nTITLE=first\nPEPMASS=400\n100 10\nEND IONS\nBEGIN IONS\nTITLE=no peaks\nPEPMASS=500\nEND IONS\nBEGIN IONS\nEND IONS\nBEGIN IONS\nTITLE=last\nPEPMASS=600\n300 30\n310 31\nEND IONS\n";

    fn check_peakless(spectra: &[crate::spectrum::MultiLayerSpectrum]) {
        let ids: Vec<&str> = spectra.iter().map(|s| s.id()).collect();
        assert_eq!(ids, ["first", "no peaks", "last"]);
        let indices: Vec<usize> = spectra.iter().map(|s| s.index()).collect();
        assert_eq!(indices, [0, 1, 2]);
        let peaks: Vec<usize> = spectra.iter().map(|s| s.peaks().len()).collect();
        assert_eq!(peaks, [1, 0, 2]);
        for (spectrum, mz) in spectra.iter().zip([400.0, 500.0, 600.0]) {
            let precursors = &spectrum.description().precursor;
            assert_eq!(precursors.len(), 1, "{}", spectrum.id());
            assert_eq!(precursors[0].ions[0].mz, mz);
        }
    }

    #[test]
    fn test_comments_outside_spectra_are_skipped() {
        for level in [
            DetailLevel::Full,
            DetailLevel::Lazy,
            DetailLevel::MetadataOnly,
        ] {
            let mut reader = MGFReader::new(io::Cursor::new(COMMENTED_MGF));
            let mut reference = MGFReader::new(io::Cursor::new(UNCOMMENTED_MGF));
            reader.set_detail_level(level);
            reference.set_detail_level(level);
            let spectra: Vec<_> = reader.collect();
            let expected: Vec<_> = reference.collect();
            assert_eq!(expected.len(), 2);
            assert_eq!(spectra.len(), expected.len());
            for (spectrum, expected) in spectra.iter().zip(expected.iter()) {
                assert_eq!(spectrum.description, expected.description);
                assert_eq!(spectrum.peaks, expected.peaks);
            }
        }

        let mut reader = MGFReader::new(io::Cursor::new(COMMENTED_MGF));
        let mut spectrum = crate::spectrum::MultiLayerSpectrum::default();
        reader.read_into(&mut spectrum).unwrap();
        assert_eq!(spectrum.id(), "first");
    }

    #[test]
    fn test_unknown_line_before_first_spectrum_is_an_error() {
        let mgf = b"not an MGF line\nBEGIN IONS\nTITLE=first\n100 10\nEND IONS\n";
        let mut reader = MGFReader::new(io::Cursor::new(mgf));
        let mut spectrum = crate::spectrum::MultiLayerSpectrum::default();
        let err = reader.read_into(&mut spectrum).unwrap_err();
        assert!(matches!(err, MGFError::MalformedHeaderLine(_)), "{err}");

        let mgf = b"BEGIN IONS\nTITLE=first\n# comment\n100 10\nEND IONS\n";
        let mut reader = MGFReader::new(io::Cursor::new(mgf));
        let err = reader.read_into(&mut spectrum).unwrap_err();
        assert!(matches!(err, MGFError::MalformedHeaderLine(_)), "{err}");
    }

    #[test]
    fn test_peakless_spectrum_is_not_merged_into_the_next() {
        let spectra: Vec<_> = MGFReader::new(io::Cursor::new(PEAKLESS_MGF)).collect();
        check_peakless(&spectra);

        let mut reader = MGFReader::new(io::Cursor::new(PEAKLESS_MGF));
        let mut spectrum = crate::spectrum::MultiLayerSpectrum::default();
        for expected in spectra.iter() {
            reader.read_into(&mut spectrum).unwrap();
            assert_eq!(spectrum.description, expected.description);
            assert_eq!(spectrum.peaks, expected.peaks);
        }

        let mut reader = MGFReader::new_indexed(io::Cursor::new(PEAKLESS_MGF));
        assert_eq!(reader.len(), 3);
        let scan = reader.get_spectrum_by_id("no peaks").unwrap();
        assert!(scan.peaks().is_empty());
        assert_eq!(scan.description().precursor.len(), 1);
        let scan = reader.get_spectrum_by_index(2).unwrap();
        assert_eq!(scan.id(), "last");
    }

    #[test]
    fn test_read_into_replaces_spectrum() {
        use crate::spectrum::{BinaryArrayMap, MultiLayerSpectrum};

        for level in [
            DetailLevel::Full,
            DetailLevel::Lazy,
            DetailLevel::MetadataOnly,
        ] {
            let mut reader = MGFReader::new(io::Cursor::new(READ_INTO_MGF));
            let mut reference = MGFReader::new(io::Cursor::new(READ_INTO_MGF));
            reader.set_detail_level(level);
            reference.set_detail_level(level);
            let mut spectrum = MultiLayerSpectrum {
                arrays: Some(BinaryArrayMap::new()),
                ..Default::default()
            };
            for _ in 0..4 {
                let expected = reference.read_next().unwrap();
                reader.read_into(&mut spectrum).unwrap();
                assert_eq!(spectrum.description, expected.description);
                assert_eq!(spectrum.peaks, expected.peaks);
                assert_eq!(spectrum.deconvoluted_peaks, expected.deconvoluted_peaks);
                assert!(spectrum.arrays.is_none());
            }
            let previous = spectrum.clone();
            assert!(reader.read_into(&mut spectrum).is_err());
            assert_eq!(spectrum.description, previous.description);
            assert_eq!(spectrum.peaks, previous.peaks);
            assert_eq!(spectrum.deconvoluted_peaks, previous.deconvoluted_peaks);
        }
    }

    #[test]
    fn test_repositioning() {
        let bytes = std::fs::read("./test/data/small.mgf").unwrap();
        for level in [
            DetailLevel::Full,
            DetailLevel::Lazy,
            DetailLevel::MetadataOnly,
        ] {
            let mut reader = MGFReader::new_indexed(io::Cursor::new(&bytes));
            reader.detail_level = level;
            let mut expected = Vec::new();
            while let Some(scan) = reader.read_next() {
                expected.push(scan);
            }
            assert_eq!(expected.len(), 35);
            assert_eq!(expected[0].id(), "small.3.3.");
            for index in [0, 17, 34] {
                let scan = reader.get_spectrum_by_index(index).unwrap();
                assert_eq!(scan.description, expected[index].description);
                assert_eq!(scan.peaks, expected[index].peaks);
                assert!(reader.read_next().is_none());
            }
            reader.reset();
            assert_eq!(reader.read_next().unwrap().index(), 0);
            for lookup in 0..3 {
                let scan = match lookup {
                    0 => reader.get_spectrum_by_id(expected[17].id()),
                    1 => reader.get_spectrum_by_index(17),
                    _ => reader.get_spectrum_by_time(expected[17].start_time()),
                }
                .unwrap();
                assert_eq!(scan.description, expected[17].description);
                if lookup < 2 {
                    assert_eq!(scan.peaks, expected[17].peaks);
                }
                let next = reader.read_next().unwrap();
                assert_eq!(next.description, expected[lookup + 1].description);
                assert_eq!(next.peaks, expected[lookup + 1].peaks);
            }
            assert!(reader.get_spectrum_by_id("missing").is_none());
            assert!(reader.get_spectrum_by_index(35).is_none());
            assert!(reader.start_from_index(35).is_err());
            assert_eq!(reader.read_next().unwrap().index(), 4);
            for seek in 0..3 {
                while reader.read_next().is_some() {}
                match seek {
                    0 => {
                        reader.start_from_id(expected[17].id()).unwrap();
                    }
                    1 => {
                        reader.start_from_index(17).unwrap();
                    }
                    _ => {
                        reader.start_from_time(expected[17].start_time()).unwrap();
                    }
                }
                let scan = reader.read_next().unwrap();
                assert_eq!(scan.description, expected[17].description);
                assert_eq!(scan.peaks, expected[17].peaks);
                assert_eq!(reader.read_next().unwrap().index(), 18);
            }
            reader.reset();
            let mut scan = reader.read_next().unwrap();
            reader.get_spectrum_by_index(34).unwrap();
            reader.read_into(&mut scan).unwrap();
            assert_eq!(scan.description, expected[1].description);
            assert_eq!(scan.peaks, expected[1].peaks);
        }
    }

    #[test]
    fn test_reader() {
        let path = path::Path::new("./test/data/small.mgf");
        let file = fs::File::open(path).expect("Test file doesn't exist");
        let reader = MGFReaderType::<_>::new(file);
        let mut ms1_count = 0;
        let mut msn_count = 0;
        for scan in reader {
            let level = scan.ms_level();
            if level == 1 {
                ms1_count += 1;
            } else {
                msn_count += 1;
            }
        }
        assert_eq!(ms1_count, 0);
        assert_eq!(msn_count, 35);
    }

    #[test]
    fn test_reader_indexed() {
        let path = path::Path::new("./test/data/small.mgf");
        let file = fs::File::open(path).expect("Test file doesn't exist");
        let mut reader = MGFReaderType::<_, CentroidPeak, DeconvolutedPeak>::new_indexed(file);

        let n = reader.len();
        let mut ms1_count = 0;
        let mut msn_count = 0;

        for i in (0..n).rev() {
            let scan = reader.get_spectrum_by_index(i).expect("Missing spectrum");
            let level = scan.ms_level();
            if level == 1 {
                ms1_count += 1;
            } else {
                msn_count += 1;
            }
            let centroided: CentroidSpectrum = scan.try_into().unwrap();
            centroided.peaks.iter().for_each(|p| {
                (centroided.peaks[p.get_index() as usize]).mz();
            })
        }
        assert_eq!(ms1_count, 0);
        assert_eq!(msn_count, 35);
    }

    #[test]
    fn test_writer() -> io::Result<()> {
        let buff: Vec<u8> = Vec::new();
        let inner_writer = io::Cursor::new(buff);
        let mut writer = MGFWriter::new(inner_writer);

        let path = path::Path::new("./test/data/small.mgf");
        let file = fs::File::open(path).expect("Test file doesn't exist");
        let mut reader = MGFReader::new(file);

        for scan in reader.iter() {
            writer.write(&scan)?;
        }
        writer.flush()?;
        let inner_writer = writer.handle.into_inner()?;
        let buffer = inner_writer.into_inner();
        let reader2 = MGFReader::new(io::Cursor::new(buffer));
        assert_eq!(reader2.len(), reader.len());

        // Not including platform-specific line endings
        Ok(())
    }

    #[test]
    fn test_read_unsupported() -> io::Result<()> {
        let path = path::Path::new("./test/data/small.mgf");
        let file = fs::File::open(path).expect("Test file doesn't exist");
        let mut reader = MGFReaderType::<_>::new(file);

        assert!(reader.get_chromatogram_by_id("not real").is_none());
        assert!(reader.get_chromatogram_by_index(0).is_none());
        assert!(reader.spectrum_count_hint().is_none());

        reader = MGFReaderType::<_>::open_path(path)?;
        assert_eq!(reader.spectrum_count_hint().unwrap() as usize, reader.len());

        assert!(reader.run_description().is_some());
        Ok(())
    }

    #[test_log::test]
    fn test_reader_tpp_native_id() {
        let path = path::Path::new("./test/data/tpp/small.mgf");
        let file = fs::File::open(path).expect("Test file doesn't exist");
        let mut reader = MGFReaderType::<_, CentroidPeak, DeconvolutedPeak>::new_indexed_with(
            file,
            Box::new(TPPTitleParsingNativeIDIndexing::default()),
        );

        let mut ms1_count = 0;
        let mut msn_count = 0;

        let scan = reader
            .get_spectrum_by_id("controllerType=0 controllerNumber=1 scan=48")
            .expect("Failed to retrieve by ID");
        assert_eq!(scan.index(), 33);

        for (k, _) in reader.get_index().clone().iter().rev() {
            let scan = reader.get_spectrum_by_id(k).expect("Missing spectrum");
            let level = scan.ms_level();
            if level == 1 {
                ms1_count += 1;
            } else {
                msn_count += 1;
            }
            let centroided: CentroidSpectrum = scan.try_into().unwrap();
            centroided.peaks.iter().for_each(|p| {
                (centroided.peaks[p.get_index() as usize]).mz();
            })
        }
        assert_eq!(ms1_count, 0);
        assert_eq!(msn_count, 34);
    }

    #[test_log::test]
    fn test_reader_tpp_scan_num() {
        let path = path::Path::new("./test/data/tpp/small.mgf");
        let file = fs::File::open(path).expect("Test file doesn't exist");
        let mut reader = MGFReaderType::<_, CentroidPeak, DeconvolutedPeak>::new_indexed_with(
            file,
            Box::new(TPPTitleParsingScanNumberIndexing::default()),
        );

        let mut ms1_count = 0;
        let mut msn_count = 0;

        let scan = reader
            .get_spectrum_by_id("48")
            .expect("Failed to retrieve by ID");
        assert_eq!(scan.index(), 33);

        for (k, _) in reader.get_index().clone().iter().rev() {
            let scan = reader.get_spectrum_by_id(k).expect("Missing spectrum");
            let level = scan.ms_level();
            if level == 1 {
                ms1_count += 1;
            } else {
                msn_count += 1;
            }
            let centroided: CentroidSpectrum = scan.try_into().unwrap();
            centroided.peaks.iter().for_each(|p| {
                (centroided.peaks[p.get_index() as usize]).mz();
            })
        }
        assert_eq!(ms1_count, 0);
        assert_eq!(msn_count, 34);
    }

    #[test]
    fn test_precursor_charge_header_order() {
        const MGF: &[u8] = b"BEGIN IONS\nTITLE=before\nCHARGE=2+\nPEPMASS=400 10\n100 10\nEND IONS\nBEGIN IONS\nTITLE=after\nPEPMASS=400 10\nCHARGE=2+\n100 10\nEND IONS\n";
        let spectra: Vec<_> = MGFReader::new(io::Cursor::new(MGF)).collect();
        assert_eq!(spectra.len(), 2);
        for spectrum in spectra {
            assert_eq!(spectrum.precursor_iter().count(), 1, "{}", spectrum.id());
            let ion = spectrum.precursor().unwrap().ion().unwrap();
            assert_eq!(ion.mz, 400.0);
            assert_eq!(ion.intensity, 10.0);
            assert_eq!(ion.charge, Some(2));
        }
    }

    /// A spectrum for each header line, each followed by an ordinary one
    fn with_headers(headers: &[&str]) -> String {
        headers
            .iter()
            .map(|h| format!("BEGIN IONS\nTITLE={h}\nPEPMASS=400 10\n{h}\n100 10\nEND IONS\nBEGIN IONS\nTITLE=next\nPEPMASS=500\n200 20\nEND IONS\n"))
            .collect()
    }

    /// A charge, or the possible ones when there are several
    const CHARGES: [(&str, &[i32]); 7] = [
        ("CHARGE=2", &[2]),
        ("CHARGE=-2", &[-2]),
        ("CHARGE=2+", &[2]),
        ("CHARGE=2-", &[-2]),
        ("CHARGE=2+ and 3+", &[2, 3]),
        ("CHARGE=2-, 3- and 4-", &[-2, -3, -4]),
        ("CHARGE=1,2,3", &[1, 2, 3]),
    ];

    /// A time, or the first and last one when there are several
    const TIMES: [(&str, &[f64]); 6] = [
        ("RTINSECONDS=60.5", &[60.5]),
        ("RTINSECONDS=-1.0", &[-1.0]),
        ("RTINSECONDS=95-97", &[95.0, 97.0]),
        ("RTINSECONDS=1e-3-5", &[1e-3, 5.0]),
        ("RTINSECONDS=95,96", &[95.0, 96.0]),
        ("RTINSECONDS=95-97,99-101.5", &[95.0, 101.5]),
    ];

    #[test]
    fn test_charge_and_time_headers() {
        let headers: Vec<_> = CHARGES.iter().map(|c| c.0).chain(TIMES.iter().map(|t| t.0)).collect();
        let spectra: Vec<_> = MGFReader::new(io::Cursor::new(with_headers(&headers))).collect();
        assert_eq!(spectra.len(), headers.len() * 2);
        let (charged, timed) = spectra.split_at(CHARGES.len() * 2);
        for (pair, (header, charges)) in charged.chunks(2).zip(CHARGES) {
            let ion = pair[0].precursor().unwrap().ion().unwrap();
            let possible: Vec<_> = ion
                .params()
                .iter()
                .filter(|p| p.curie() == Some(crate::curie!(MS:1000633)))
                .map(|p| p.to_i32().unwrap())
                .collect();
            if let [charge] = charges {
                assert_eq!(ion.charge, Some(*charge), "{header}");
                assert!(possible.is_empty(), "{header}");
            } else {
                assert_eq!(ion.charge, None, "{header}");
                assert_eq!(possible, charges, "{header}");
            }
            let next = pair[1].precursor().unwrap().ion().unwrap();
            assert!(next.charge.is_none() && next.params().is_empty());
        }
        for (pair, (header, seconds)) in timed.chunks(2).zip(TIMES) {
            let scans = pair[0].acquisition();
            assert_eq!(scans.len(), seconds.len(), "{header}");
            for (scan, time) in scans.iter().zip(seconds) {
                assert!((scan.start_time * 60.0 - time).abs() < 1e-9, "{header}");
            }
            assert!(pair[1].acquisition().is_empty());
        }

        // A charge may come before the ion it belongs to, and the one in PEPMASS counts
        for (lines, charge, n) in [
            ("CHARGE=2+ and 3+\nPEPMASS=400 10", None, 2),
            ("CHARGE=2+ and 3+\nPEPMASS=400 10 2+", Some(2), 0),
        ] {
            let mgf = format!("BEGIN IONS\nTITLE=a\n{lines}\n100 10\nEND IONS\n");
            let scan = MGFReader::new(io::Cursor::new(mgf)).next().unwrap();
            let ion = scan.precursor().unwrap().ion().unwrap();
            assert_eq!((ion.charge, ion.params().len()), (charge, n), "{lines}");
        }

        for bad in [
            "CHARGE=x", "CHARGE=-2-", "CHARGE=2+ and x", "RTINSECONDS=soon", "RTINSECONDS=95-", "RTINSECONDS=95,x",
        ] {
            let mut reader = MGFReader::new(io::Cursor::new(with_headers(&[bad])));
            let err = reader.read_into(&mut Default::default()).unwrap_err();
            assert!(matches!(err, MGFError::MalformedHeaderLine(_)), "{bad}: {err}");
        }
    }

    const SIGNED_PEAKS_MGF: &[u8] = b"BEGIN IONS\nTITLE=signed\nPEPMASS=400\n100 10 1+\n200 20 2-\n300 30 3\nEND IONS\nBEGIN IONS\nTITLE=unsigned\nPEPMASS=400\n100 10 1\n200 20 -2\n300 30 3\nEND IONS\n";

    #[test]
    fn test_signed_fragment_charges() {
        let spectra: Vec<_> = MGFReader::new(io::Cursor::new(SIGNED_PEAKS_MGF)).collect();
        assert_eq!(spectra.len(), 2);
        let peaks = spectra[0].deconvoluted_peaks.as_ref().unwrap();
        assert_eq!(peaks.len(), 3);
        assert_eq!(Some(peaks), spectra[1].deconvoluted_peaks.as_ref());
    }

    #[test]
    fn test_read_charged_complex() -> io::Result<()> {
        let fh = io::BufReader::new(fs::File::open("./test/data/processed_batch.mgf.gz")?);
        let fh = RestartableGzDecoder::new(fh);
        let mut reader = MGFReader::new_indexed(fh);

        let mut scan = reader.next().unwrap();
        scan.try_build_deconvoluted_centroids().unwrap();
        assert!(matches!(scan.peaks(), RefPeakDataLevel::Deconvoluted(_)));
        scan.try_build_centroids()
            .expect_err("Expected not to find");
        assert!(matches!(scan.peaks(), RefPeakDataLevel::Deconvoluted(_)));
        scan.update_summaries();

        assert_eq!(scan.index(), 0);
        let summaries = scan.peaks().fetch_summaries();
        assert!(
            (summaries.tic - 3758148.3).abs() < 1e-3,
            "TIC error {}",
            summaries.tic - 3758148.3
        );
        assert!(
            (summaries.base_peak.mz - 443.2600402832031).abs() < 1e-3,
            "BP m/z {}",
            (summaries.base_peak.mz - 443.2600402832031)
        );
        assert!(
            (summaries.mz_range.0 > 120.0 && summaries.mz_range.0 < 120.1),
            "{:?}",
            summaries.mz_range
        );
        assert_eq!(summaries.count, 492);

        reader.read_into(&mut scan).unwrap();
        assert_eq!(scan.index(), 1);

        let sid = "MouseBrain-Z-T-1.25740.25740.2 File:\"MouseBrain-Z-T-1.raw\", NativeID:\"controllerType=0 controllerNumber=1 scan=25740\"";
        scan = reader.get_spectrum_by_id(sid).unwrap();
        assert_eq!(scan.id(), sid);
        assert_eq!(scan.index(), 0);
        reader.reset();

        assert_eq!(*reader.detail_level(), DetailLevel::Full);
        scan = reader.start_from_index(30).unwrap().next().unwrap();
        assert!(!scan.peaks().is_empty());
        assert_eq!(scan.index(), 30);
        let time = scan.start_time();

        reader.set_detail_level(DetailLevel::MetadataOnly);
        scan = reader.start_from_id(sid).unwrap().next().unwrap();
        assert_eq!(scan.index(), 0);
        assert!(scan.peaks().is_empty());

        scan = reader.start_from_time(time).unwrap().next().unwrap();
        assert_eq!(scan.index(), 30);
        assert!(scan.peaks().is_empty());
        Ok(())
    }

    #[cfg(feature = "async")]
    mod async_tests {
        use super::*;
        use futures::StreamExt;
        use tokio::fs;



        #[tokio::test]
        async fn test_charges_and_times_match_sync_reader() {
            let headers: Vec<_> = CHARGES.iter().map(|c| c.0).chain(TIMES.iter().map(|t| t.0)).collect();
            let mut mgf = with_headers(&headers).into_bytes();
            mgf.extend_from_slice(SIGNED_PEAKS_MGF);
            let mut reader = AsyncMGFReader::new(io::Cursor::new(&mgf)).await;
            for expected in MGFReader::new(io::Cursor::new(&mgf)) {
                let actual = reader.read_next().await.unwrap();
                assert_eq!(actual.description, expected.description);
                assert_eq!(actual.peaks, expected.peaks);
                assert_eq!(actual.deconvoluted_peaks, expected.deconvoluted_peaks);
            }
            assert!(reader.read_next().await.is_none());
        }

        #[tokio::test]
        async fn test_repositioning() {
            use crate::io::AsyncRandomAccessSpectrumIterator;
            let bytes = std::fs::read("./test/data/small.mgf").unwrap();
            for level in [
                DetailLevel::Full,
                DetailLevel::Lazy,
                DetailLevel::MetadataOnly,
            ] {
                let mut reader = AsyncMGFReader::new_indexed(io::Cursor::new(&bytes)).await;
                reader.detail_level = level;
                let mut expected = Vec::new();
                while let Some(scan) = reader.read_next().await {
                    expected.push(scan);
                }
                assert_eq!(expected.len(), 35);
                assert_eq!(expected[0].id(), "small.3.3.");
                for index in [0, 17, 34] {
                    let scan = reader.get_spectrum_by_index(index).await.unwrap();
                    assert_eq!(scan.description, expected[index].description);
                    assert_eq!(scan.peaks, expected[index].peaks);
                    assert!(reader.read_next().await.is_none());
                }
                reader.reset().await;
                assert_eq!(reader.read_next().await.unwrap().index(), 0);
                for lookup in 0..3 {
                    let scan = match lookup {
                        0 => reader.get_spectrum_by_id(expected[17].id()).await,
                        1 => reader.get_spectrum_by_index(17).await,
                        _ => reader.get_spectrum_by_time(expected[17].start_time()).await,
                    }
                    .unwrap();
                    assert_eq!(scan.description, expected[17].description);
                    assert_eq!(scan.peaks, expected[17].peaks);
                    let next = reader.read_next().await.unwrap();
                    assert_eq!(next.description, expected[lookup + 1].description);
                    assert_eq!(next.peaks, expected[lookup + 1].peaks);
                }
                assert!(reader.get_spectrum_by_id("missing").await.is_none());
                assert!(reader.get_spectrum_by_index(35).await.is_none());
                assert!(reader.start_from_index(35).await.is_err());
                assert_eq!(reader.read_next().await.unwrap().index(), 4);
                for seek in 0..3 {
                    while reader.read_next().await.is_some() {}
                    match seek {
                        0 => {
                            reader.start_from_id(expected[17].id()).await.unwrap();
                        }
                        1 => {
                            reader.start_from_index(17).await.unwrap();
                        }
                        _ => {
                            reader
                                .start_from_time(expected[17].start_time())
                                .await
                                .unwrap();
                        }
                    }
                    let scan = reader.read_next().await.unwrap();
                    assert_eq!(scan.description, expected[17].description);
                    assert_eq!(scan.peaks, expected[17].peaks);
                    assert_eq!(reader.read_next().await.unwrap().index(), 18);
                }
                reader.reset().await;
                let mut scan = reader.read_next().await.unwrap();
                reader.get_spectrum_by_index(34).await.unwrap();
                reader.read_into(&mut scan).await.unwrap();
                assert_eq!(scan.description, expected[1].description);
                assert_eq!(scan.peaks, expected[1].peaks);
            }
        }
        #[tokio::test]
        async fn test_read_into_replaces_spectrum() {
            use crate::spectrum::{BinaryArrayMap, MultiLayerSpectrum};

            let mut reader = AsyncMGFReader::new(io::Cursor::new(READ_INTO_MGF)).await;
            let mut reference = AsyncMGFReader::new(io::Cursor::new(READ_INTO_MGF)).await;
            let mut spectrum = MultiLayerSpectrum {
                arrays: Some(BinaryArrayMap::new()),
                ..Default::default()
            };
            for _ in 0..4 {
                let expected = reference.read_next().await.unwrap();
                reader.read_into(&mut spectrum).await.unwrap();
                assert_eq!(spectrum.description, expected.description);
                assert_eq!(spectrum.peaks, expected.peaks);
                assert_eq!(spectrum.deconvoluted_peaks, expected.deconvoluted_peaks);
                assert!(spectrum.arrays.is_none());
            }
            let previous = spectrum.clone();
            assert!(reader.read_into(&mut spectrum).await.is_err());
            assert_eq!(spectrum.description, previous.description);
            assert_eq!(spectrum.peaks, previous.peaks);
            assert_eq!(spectrum.deconvoluted_peaks, previous.deconvoluted_peaks);
        }

        #[tokio::test]
        async fn test_spectrum_detail_level() -> std::io::Result<()> {
            use crate::io::AsyncSpectrumSource;
            let input = std::fs::read("test/data/small.mgf")?;
            let mut reference = MGFReader::open_path("test/data/small.mgf")?;
            for level in [
                DetailLevel::Full,
                DetailLevel::Lazy,
                DetailLevel::MetadataOnly,
            ] {
                reference.set_detail_level(level);
                let expected = reference.get_spectrum_by_index(0).unwrap();
                assert_eq!(
                    reference
                        .get_spectrum_by_time(expected.start_time())
                        .unwrap()
                        .peaks,
                    expected.peaks
                );
                for route in ["next", "read_into", "index", "id", "time", "trait_time"] {
                    let mut reader =
                        AsyncMGFReader::new_indexed(std::io::Cursor::new(&input)).await;
                    reader.detail_level = level;
                    let actual = match route {
                        "next" => reader.read_next().await.unwrap(),
                        "read_into" => {
                            let mut spectrum = crate::spectrum::MultiLayerSpectrum::default();
                            reader.read_into(&mut spectrum).await.unwrap();
                            spectrum
                        }
                        "index" => reader.get_spectrum_by_index(0).await.unwrap(),
                        "id" => reader.get_spectrum_by_id(expected.id()).await.unwrap(),
                        "time" => reader
                            .get_spectrum_by_time(expected.start_time())
                            .await
                            .unwrap(),
                        _ => AsyncSpectrumSource::get_spectrum_by_time(
                            &mut reader,
                            expected.start_time(),
                        )
                        .await
                        .unwrap(),
                    };
                    assert_eq!(actual.description, expected.description);
                    assert_eq!(actual.peaks, expected.peaks);
                    assert_eq!(reader.detail_level, level);
                }
            }
            Ok(())
        }

        #[tokio::test]
        async fn test_comments_and_peakless_spectra() {
            let mut reader = AsyncMGFReader::new(io::Cursor::new(COMMENTED_MGF)).await;
            let mut ids = Vec::new();
            while let Some(scan) = reader.read_next().await {
                ids.push(scan.id().to_string());
            }
            assert_eq!(ids, ["first", "second"]);

            let mut reader = AsyncMGFReader::new(io::Cursor::new(PEAKLESS_MGF)).await;
            let mut spectra = Vec::new();
            while let Some(scan) = reader.read_next().await {
                spectra.push(scan);
            }
            check_peakless(&spectra);
        }

        #[tokio::test]
        async fn test_reader() {
            let path = path::Path::new("./test/data/small.mgf");
            let file = fs::File::open(path).await.expect("Test file doesn't exist");
            let mut reader = AsyncMGFReaderType::<_>::new(file).await;
            let mut ms1_count = 0;
            let mut msn_count = 0;
            while let Some(scan) = reader.read_next().await {
                let level = scan.ms_level();
                if level == 1 {
                    ms1_count += 1;
                } else {
                    msn_count += 1;
                }
            }
            assert_eq!(ms1_count, 0);
            assert_eq!(msn_count, 35);
        }

        #[tokio::test]
        async fn test_reader_indexed() {
            let path = path::Path::new("./test/data/small.mgf");
            let file = fs::File::open(path).await.expect("Test file doesn't exist");
            let mut reader =
                AsyncMGFReaderType::<_, CentroidPeak, DeconvolutedPeak>::new_indexed(file).await;

            let n = reader.len();
            let mut ms1_count = 0;
            let mut msn_count = 0;

            for i in (0..n).rev() {
                let scan = reader.get_spectrum_by_index(i).await.unwrap();
                let level = scan.ms_level();
                if level == 1 {
                    ms1_count += 1;
                } else {
                    msn_count += 1;
                }
                let centroided: CentroidSpectrum = scan.try_into().unwrap();
                centroided.peaks.iter().for_each(|p| {
                    (centroided.peaks[p.get_index() as usize]).mz();
                })
            }
            assert_eq!(ms1_count, 0);
            assert_eq!(msn_count, 35);

            ms1_count = 0;
            msn_count = 0;
            reader.reset().await;

            let mut stream = reader.as_stream();
            while let Some(scan) = stream.next().await {
                let level = scan.ms_level();
                if level == 1 {
                    ms1_count += 1;
                } else {
                    msn_count += 1;
                }
                let centroided: CentroidSpectrum = scan.try_into().unwrap();
                centroided.peaks.iter().for_each(|p| {
                    (centroided.peaks[p.get_index() as usize]).mz();
                })
            }

            assert_eq!(ms1_count, 0);
            assert_eq!(msn_count, 35);
        }
    }
}
