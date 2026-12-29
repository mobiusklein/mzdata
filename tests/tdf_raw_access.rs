#![cfg(feature = "bruker_tdf")]

use mzdata::io::tdf::{TDFFrameReader, TDFSpectrumReader};
use mzdata::prelude::{MSDataFileMetadata, ParamDescribed, SpectrumLike};
use std::path::Path;

const PATH: &str = "test/data/diaPASEF.d";

#[test]
fn borrow_physical_frames_from_spectrum_reader() {
    let mut spectra = TDFSpectrumReader::new(PATH).unwrap();
    assert_eq!(spectra.len(), 9);
    let frames = spectra.frame_reader();
    assert_eq!(frames.raw_metadata().compression_type, 2);
    let raw = frames.raw_frame_reader();
    assert_eq!(raw.len(), 5);
    let frame = raw.get(1).unwrap();
    assert_eq!(frame.index, 2);
    assert_eq!(frame.scan_offsets.len(), 928);
    assert_eq!(frame.scan_offsets.last(), Some(&9365));
    assert_eq!(frame.tof_indices.len(), 9365);
    assert_eq!(frame.intensities.len(), 9365);
    assert!(!frame.quadrupole_settings.scan_starts.is_empty());
    assert_eq!(spectra.len(), 9);
}

#[test]
fn source_file_checksums() {
    let enabled = TDFFrameReader::new_with_checksums(PATH, true).unwrap();
    let disabled = TDFFrameReader::new_with_checksums(PATH, false).unwrap();
    let mut description = enabled.file_description().clone();
    assert_eq!(description.source_files.len(), 2);
    for (source, name) in description
        .source_files
        .iter_mut()
        .zip(["analysis.tdf", "analysis.tdf_bin"])
    {
        assert_eq!(source.name, name);
        let sha1 = source
            .remove_param_by_curie(&mzdata::curie!(MS:1000569))
            .unwrap();
        let expected = mzdata::io::checksum_file(&Path::new(PATH).join(name)).unwrap();
        assert_eq!(sha1.value.to_string(), expected);
    }
    assert_eq!(&description, disabled.file_description());

    let default = if cfg!(debug_assertions) {
        &disabled
    } else {
        &enabled
    };
    assert_eq!(
        TDFFrameReader::new(PATH).unwrap().file_description(),
        default.file_description()
    );
    assert_eq!(
        TDFSpectrumReader::new(PATH).unwrap().file_description(),
        default.file_description()
    );
}

#[test]
fn spectrum_reader_checksum_modes() {
    let mut enabled = TDFSpectrumReader::new_with_checksums(PATH, true).unwrap();
    let mut disabled = TDFSpectrumReader::new_with_checksums(PATH, false).unwrap();
    for (reader, compute_checksums) in [(&mut enabled, true), (&mut disabled, false)] {
        let frames = TDFFrameReader::new_with_checksums(PATH, compute_checksums).unwrap();
        assert_eq!(reader.file_description(), frames.file_description());
        assert_eq!(reader.len(), 9);
        assert_eq!(reader.next().unwrap().index(), 0);
    }
    let a = enabled.frame_reader().raw_frame_reader().get(1).unwrap();
    let b = disabled.frame_reader().raw_frame_reader().get(1).unwrap();
    assert_eq!(a.scan_offsets, b.scan_offsets);
    assert_eq!(a.tof_indices, b.tof_indices);
    assert_eq!(a.intensities, b.intensities);
}
