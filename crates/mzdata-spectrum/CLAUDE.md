# mzdata-spectrum - spectra, frames and chromatograms

Public path in the root crate: `mzdata::spectrum`. Has no I/O.

## Where to look

| Task | File |
|---|---|
| `SpectrumLike` and the four spectrum types, conversions, peak picking | `src/spectrum_types.rs` |
| `PeakDataLevel`, `RefPeakDataLevel`, summaries (TIC, base peak) | `src/peaks.rs` |
| `SpectrumDescription`, precursors, isolation windows, scan events, chromatogram description | `src/scan_properties.rs` |
| `IonMobilityFrameLike`, `MultiLayerIonMobilityFrame`, feature extraction | `src/frame.rs` |
| `Chromatogram` | `src/chromatogram.rs` |
| `SpectrumGroup`, `IonMobilityFrameGroup` and their traits | `src/group/` |

## This crate or the root crate?

Data structures and conversions go here. Grouping and MSE iterators go in `mzdata-io-traits`. Anything else that needs `SpectrumSource`
or another I/O trait goes in the root crate's `src/spectrum/`: averaging, `PrecursorRetrieval` and `Collator`. New public items here must also be re-exported by the
matching module in `src/spectrum/` and by `src/spectrum.rs`, which list names explicitly.

Tests that need to read a file also live in the root crate's `src/spectrum/`, because this crate cannot depend on the readers.

## Which layer wins

`MultiLayerSpectrum` can hold arrays, centroids and deconvoluted peaks at once. Methods do not all prefer the same one:

| Method | Order of preference |
|---|---|
| `peaks()`, `into_peaks_and_description()` | deconvoluted, centroid, arrays |
| `reinterpret()` | deconvoluted, centroid, arrays |
| `into_raw()` | **arrays**, deconvoluted, centroid |
| `into_centroid()` | centroid, then arrays if `signal_continuity` is `Centroid` |

- `into_raw()` returns the original arrays even when peaks were edited or picked later.
- `reinterpret()` leaves the data as arrays. Call `try_build_peaks()` to get peaks of the new type.
- `into_peaks_and_description()` and `from_spectrum_like()` keep only the winning layer.

## Other pitfalls

- `try_build_peaks`, `try_build_centroids` and `try_build_deconvoluted_centroids` depend on `signal_continuity`. For a profile spectrum the first returns the existing level unchanged; the other two return `NotCentroided` unless already built. Use `pick_peaks` for profile data.
- Peak picking does not change `signal_continuity`. Set it yourself if the result should count as centroid.
- Peak picking, denoising and reprofiling need `mzsignal` and one linear algebra backend.
- `precursor` is a `Vec`. `precursor()` returns only one; use `precursor_iter()` for all.
- `SpectrumDescription` and `IonMobilityFrameDescription` are separate structs with nearly the same fields. Update both, and the `From` impls between them in `src/frame.rs`.
- `RawSpectrum` has inherent copies of many `SpectrumLike` methods, so a trait change may need both.
