# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Instructions

- Never make commits on my behalf.
- Do not guess. Always ask for clarification.
- If something does not look correct, ask about it.
- Never use em-dashes, non-ASCII characters, or other glyphs.
  Prefer LaTeX notation where a non-ASCII character must be used

## Commands

**Test suite** (uses `cargo nextest` across the root workspace, library tests only):
```
just test
```

**Run a single test** (replace `<test_name>` with the test function name; add `-p <crate>` and that crate's own features for a component crate):
```
cargo nextest run --lib --features nalgebra,parallelism,mzsignal,zlib-ng-compat,thermo,async,numpress,bruker_tdf,imzml,cv <test_name>
```

**Docs** (quick, no deps):
```
just quick-docs
```

**Docs** (most features, plus component crates):
```
just docs
```

**Test coverage**:
```
just test-coverage
```

## Architecture

### Crate layout

Dependencies point downward only. Each layer may use the ones below it:

```
pymzdata, mzdata-wasm, mzdata-spectra   (consumers of mzdata)
mzdata                                  (root: file formats, dispatch, averaging)
mzdata-io-traits                        (I/O traits, grouping iterators)
mzdata-spectrum                         (spectra, frames, chromatograms)
mzdata-meta                             (run metadata)
mzdata-bindata                          (binary arrays)
mzdata-param                            (CV terms, values, units)
```

- **`mzdata`** (root, `src/`) - the main library; the file format readers and writers, format dispatch, and signal averaging live here.
- **`crates/mzdata-param`** - the controlled vocabulary infrastructure, units, and algebraic parameter values.
- **`crates/mzdata-bindata`** - the binary data array mapping and coercion: `DataArray`, `BinaryArrayMap`, `BinaryArrayMap3D`, `ArrayType`,
  and the `BuildArrayMapFrom` / `BuildFromArrayMap` traits for converting to and from peak collections.
- **`crates/mzdata-meta`** - the data structures for describing mass spectrometry runs.
- **`crates/mzdata-spectrum`** - the data structures for describing individual mass spectra, chromatograms and ion mobility frames.
- **`crates/mzdata-io-traits`** - the reader and writer traits, format-independent sources, `OffsetIndex`, `DetailLevel`, stream helpers,
  and the grouping and MSE iterators. Has no file formats, and does not depend on `mzsignal`.
- **`crates/mzdata-spectra`** - re-exports `mzdata` with default features off, so no mzML or MGF support. The `mzdata::io` traits and helper types are still present.
- **`crates/cvbuild`** - internal binary that compiles the PSI-MS OBO file into `crates/mzdata-param/src/ms.dat`.
- **`crates/pymzdata`** - PyO3 Python bindings.
- **`crates/mzdata-wasm`** - wasm-bindgen WebAssembly bindings, with a TypeScript wrapper in `mzdata_ts/`.

`pymzdata` and `mzdata-wasm` are each their own workspace with their own `Cargo.lock`. Root `cargo` commands and
`just test` do not build them, so check them separately after changing a public API of `mzdata`.

The root crate and `mzdata-spectra` use edition 2021; the other crates use edition 2024.

### Nested notes

These directories have their own `CLAUDE.md` with file maps, invariants, pitfalls and how-to steps. Read the relevant one before working in that area:

`src/io/`, `crates/mzdata-param/`, `crates/mzdata-bindata/`, `crates/mzdata-meta/`, `crates/mzdata-spectrum/`, `crates/mzdata-io-traits/`, `crates/pymzdata/`, `crates/mzdata-wasm/`

Keep this file to what applies across the repository, and put details in the nested files.

### Facade modules

The root crate re-exports the component crates, so a type's public path is often not where it is defined.
Edit the definition in the component crate:

| Public path | Defined in |
|---|---|
| `mzdata::params` | `mzdata-param` |
| `mzdata::meta` | `mzdata-meta` |
| `mzdata::spectrum::bindata` | `mzdata-bindata` |
| `mzdata::spectrum` | `mzdata-spectrum`, the grouping iterators from `mzdata-io-traits`, plus root-only additions in `src/spectrum/` |
| `mzdata::io` traits and stream helpers, `mzdata::prelude` I/O traits | `mzdata-io-traits`, plus `PeakPicking` in `src/io/traits/peak_picking.rs` |

Root-only code in `src/spectrum/` includes the averaging iterators (`group.rs`), `PrecursorRetrieval`
(`scan_properties.rs`), and `Collator` (`utils.rs`).

### `src/io/` - format I/O

Each supported format lives in its own submodule. Readers are generic over the centroid peak type `C` and deconvoluted peak type `D`;
those that read from an arbitrary stream are also generic over a `Read + Seek` type `R`. Most have a `reinterpret` method that changes `C` and `D`.

| Module | Format | Feature | Writer | Async reader |
|---|---|---|---|---|
| `io/mzml/` | mzML, indexedmzML | `mzml` (default) | yes | yes |
| `io/mgf/` | MGF | `mgf` (default) | yes | yes |
| `io/imzml/` | imzML | `imzml` | no | no |
| `io/mzmlb/` | mzMLb / HDF5 | `mzmlb` | yes | no |
| `io/thermo/` | Thermo RAW | `thermo` | no | yes |
| `io/tdf/` | Bruker TDF | `bruker_tdf` | no | no |

- `io/mzml/reading_shared.rs` holds parsing code shared by the sync and async mzML readers. The imzML and mzMLb readers build on the mzML parser.
- `io/tdf/` has both `TDFFrameReaderType` (ion mobility frames) and `TDFSpectrumReaderType` (spectra).
- `io/proxi.rs` (feature `proxi`) fetches spectra from remote PROXI services; `io/usi.rs` parses Universal Spectrum Identifiers.
- `DetailLevel` (`crates/mzdata-io-traits/src/utils.rs`) controls whether readers decode peak data eagerly (`Full`, the default), defer it (`Lazy`), or skip it (`MetadataOnly`).

**Format dispatch** (`io/infer_format/`): `inference.rs` detects formats and `dispatch.rs` defines the dispatching readers.
`MZReaderType<R, C, D>` is a `#[non_exhaustive]` enum whose variants are each concrete reader type guarded by their feature flag.
`MZReader<File>` is the canonical type alias for the common case. Open it via `MZReader::open_path(...)`, which requires importing
the `MZFileReader` trait from `mzdata::prelude`. `IMMZReaderType` is the ion mobility frame equivalent; get one by calling
`try_into_frame_source()` on an `MZReader`. `pipeline.rs` has `Source`, `Sink` and `MassSpectrometryReadWriteProcess` for read-transform-write programs.

`mz_read!` / `mz_write!` macros (in `io/shorthand.rs`, feature `shorthand`) are zero-overhead alternatives that avoid the `enum` dispatch but constrain the reader to a limited scope. Usage is discouraged outside of throwaway code.

### `mzdata-io-traits` - reader/writer traits

- `SpectrumSource<C, D, S>` - base trait; extends `Iterator<Item=S>`, provides `get_spectrum_by_id/index/time`
- `RandomAccessSpectrumIterator` - adds `start_from_*` methods
- `MZFileReader` - adds `open_path` (must be in scope to call `.open_path`)
- `SpectrumWriter` - base writing trait
- `ChromatogramSource` - chromatogram access
- `IonMobilityFrameSource`, `RandomAccessIonMobilityFrameIterator`, `IonMobilityFrameWriter` - ion mobility frame counterparts
- `IntoIonMobilityFrameSource` - converts a spectrum source into a frame source. `Generic3DIonMobilityFrameSource` does this for any `SpectrumSource`.
- `Async*` counterparts of the source traits need feature `async_partial`. `AsyncMZFileReader` needs `async`, which adds `tokio` file system support.

`MSDataFileMetadata`, the file-level metadata trait (instrument config, data processing, file description, software list), is defined in `mzdata-meta`.

Most traits intended for day-to-day use are re-exported from `mzdata::prelude`. Start with `use mzdata::prelude::*`.

### Spectrum data model - `mzdata-spectrum`, `mzdata-bindata`

Four spectrum representations:

| Type | Contents |
|---|---|
| `RawSpectrum` | `SpectrumDescription` + `BinaryArrayMap` |
| `CentroidSpectrumType<C>` | `SpectrumDescription` + decoded centroid m/z peak list |
| `DeconvolutedSpectrumType<D>` | `SpectrumDescription` + decoded deconvoluted neutral mass and charge peak list |
| `MultiLayerSpectrum<C, D>` | `SpectrumDescription` + optional arrays + optional centroid peaks + optional deconvoluted peaks |

`MultiLayerSpectrum` is the standard interchange type. `Spectrum` / `CentroidSpectrum` / `DeconvolutedSpectrum` are type aliases with default peak types.
`MultiLayerIonMobilityFrame` is the ion mobility equivalent and holds features instead of peaks.

`BinaryArrayMap` (`crates/mzdata-bindata/src/map.rs`) stores `DataArray` values keyed by `ArrayType` (m/z, intensity, charge, ion mobility, etc.).
Readers normally decode arrays eagerly. Under `DetailLevel::Lazy` arrays may still be encoded, and each access re-decodes the
whole buffer until `DataArray::decode_and_store` is called. `BinaryArrayMap3D` splits arrays by ion mobility.

`SpectrumGroup<C, D, S>` pairs one optional precursor spectrum with a `Vec` of product spectra. Readers expose a grouping iterator via `SpectrumSource`.

### Parameters and metadata - `mzdata-param`, `mzdata-meta`

`Param` represents a single controlled vocabulary term or user parameter with an optional value; `ParamCow` is its borrowing equivalent.
`ParamDescribed` (from prelude) provides `.params()` / `.add_param()` etc. on any type decorated with CV terms. The `curie!(MS:XXXXXXX)` macro constructs a CV reference inline.

`mzdata-meta` holds `InstrumentConfiguration`, `DataProcessing`, `Software`, `FileDescription`, `Sample`, `ScanSettings` and `MassSpectrometryRun`.
Its `cvmap!` macro defines enums whose variants map to CV terms (`CvMapped`).

### Generated code

Do not hand-edit these; change the source or generator and regenerate:

- `crates/mzdata-param/src/ms.dat` is built from `cv/psi-ms.obo.gz` by `cvbuild` (`just update-cv-build`). `just update-cv` downloads the latest OBO file first. It is embedded only with feature `cv`.
- Blocks between `[[[cog` and `[[[end]]]` markers in `mzdata-meta` and `src/io/mzml/writer.rs` are written by the `cv/extract_*.py` scripts (`just update-cv-terms`).

## Key features

Feature flags control which formats and backends are compiled in; see `[features]` in `Cargo.toml`. The test suite enables:
`nalgebra,parallelism,mzsignal,zlib-ng-compat,thermo,async,numpress,bruker_tdf,imzml,cv`

Signal processing (`mzsignal` crate) requires one linear-algebra backend: `nalgebra` (pure Rust, preferred), `openblas`, `netlib`, or `intel-mkl`.

When adding a feature to a component crate, check whether the root `Cargo.toml` needs to forward it.

## Testing conventions

- Tests live in the same module as the type they test (standard Rust co-location with `#[cfg(test)] mod tests { ... }`).
- Test data files are in `test/data/`.
- The `imzml` module keeps its tests in a separate `src/io/imzml/tests.rs` file (declared as `mod tests;`).
- Integration tests are in `tests/`. `just test` passes `--lib`, so it skips them, and nextest does not run doc tests.
- `just test` does not enable `mzmlb` or `proxi`, so those modules need a separate run with their feature enabled.
- Python binding tests are in `crates/pymzdata/tests/` (`just pytest`).
