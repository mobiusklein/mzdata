# src/io - format readers and writers

Loaded in addition to the root `CLAUDE.md`, which has the table of formats, features and capabilities.

## Where to look

| Task | File |
|---|---|
| Detect a format from a path or byte prefix | `infer_format/inference.rs` |
| Open any format, or add a method to `MZReader` | `infer_format/dispatch.rs` |
| Path, stdin or channel to reader or writer (`Source`, `Sink`) | `infer_format/pipeline.rs` |
| I/O traits, `OffsetIndex`, `DetailLevel`, guards, stream and gzip helpers | `crates/mzdata-io-traits/`; see its `CLAUDE.md` |
| `PeakPicking` | `traits/peak_picking.rs` |
| mzML state machine traits, file metadata parsing, index parsing | `mzml/reading_shared.rs` |
| mzML spectrum construction (`SpectrumBuilding`, `MzMLSpectrumBuilder`) | `mzml/reader.rs` |
| Thermo instrument model to component mapping | `thermo/instruments.rs` |

`traits.rs`, `utils.rs`, `offset_index.rs` and `compression.rs` here only re-export `mzdata-io-traits`. They also hold the tests of
that code that need a concrete reader.

## Invariants

- `len()`, `get_spectrum_by_time` and `iter()` rely on the `OffsetIndex`. An index that was never built has length 0 and `init == false`.
- `OffsetIndex` maps native ID to an offset, in file order. Position in the map is the spectrum index.
- `get_spectrum_by_time` is a binary search that assumes spectra are in chronological order, and returns the closest match.
- When changing the detail level temporarily, use `with_detail_level` or `DetailLevelGuard` so it is restored on early return. Do not save and restore it by hand.
- `DetailLevel` support varies by reader. The Thermo reader treats `Lazy` as `Full`.
- `MZReader::open_path` and `open_read_seek` reject gzipped input. Use `open_gzipped_read_seek` or `open_read_seek_generic`; seeking backwards in gzip is slow.
- Only mzML and MGF can be opened from an arbitrary stream. Other formats need a path.
- `open_read` returns a forward-only `StreamingSpectrumIterator` with no index.

## Pitfalls

- imzML documents are also valid-looking mzML. `infer_from_prefix` must test `is_imzml` before `is_mzml`, and keeps reading before it settles on mzML.
- The sync and async readers for a format are separate implementations. Apply parsing fixes to both `reader.rs` and `async_reader.rs`, or put the code in `reading_shared.rs`.
- The imzML and mzMLb readers wrap `MzMLSpectrumBuilder`. Changes to it, `MzMLSAX` or `SpectrumBuilding` affect all three formats. Test with `imzml` and `mzmlb` enabled.
- `mzml/writer.rs` and `mzmlb/writer.rs` each define their own XML helper macros and writing logic.
- mzMLb support is deprecated and will not be updated. Do not extend it for new array types or features; its writer panics on array types it does not list.
- mzMLb has no `reinterpret`; the dispatcher returns `ReinterpretPeakTypesError` for it.
- `thermo` panics on an unrecognized instrument model unless `MZDATA_IGNORE_UNKNOWN_INSTRUMENT` is `ignore` or `silent`. It needs a .NET 8 runtime.
- `thermo/reader.rs` has a `sealed` module (real) and a `stub` module (feature `doc-only`). Keep their public signatures in step.

## Adding a format

1. Add the feature and optional dependencies in the root `Cargo.toml`, and the module and re-exports in `io/mod.rs`.
2. Implement `Iterator`, `SpectrumSource`, `MSDataFileMetadata`, `RandomAccessSpectrumIterator`, `MZFileReader`, `ChromatogramSource`, `ArrayTypeDiscovery` and, if the format can hold ion mobility data, `IntoIonMobilityFrameSource`.
3. In `inference.rs`, add a `MassSpectrometryFormat` variant, its CV term, and its extension and prefix detection.
4. In `dispatch.rs`, add the variant to `MZReaderType`, to `msfmt_dispatch!` and `msfmt_dispatch_cap!`, and to every hand-written `match`: `as_format`, `reinterpret`, `open_path`, `open_file`, chromatogram access, array discovery and `try_into_frame_source`. Add it to `IMMZReaderType` and `immsfmt_dispatch!` if it can hold ion mobility frames, and to `AsyncMZReaderType` if it has an async reader.
5. In `pipeline.rs`, add it to `Source` handling, and to `Sink` if it has a writer.
6. Add a small file to `test/data/` and an inference test in `infer_format/mod.rs`.

Several of those matches have a wildcard arm, so the compiler will not report every place that was missed. Search for an existing variant such as `IMzML` to find them.
