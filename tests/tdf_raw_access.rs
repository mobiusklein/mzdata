#![cfg(feature = "bruker_tdf")]

use mzdata::io::tdf::TDFSpectrumReader;

#[test]
fn borrow_physical_frames_from_spectrum_reader() {
    let mut spectra = TDFSpectrumReader::new("test/data/diaPASEF.d").unwrap();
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
