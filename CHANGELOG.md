# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog],
and this project adheres to [Semantic Versioning].

## [0.72.0] - 2026-12-28

### Added

- Add `ArrayTypeDiscovery` trait to help find `ArrayType` in a source file
- Add `reinterpret` to many reader types, and reduced the number of terminal `expect` or `unrwrap` in parser internals

### Changed

- Upgrade PSI-MS CV to v4.2.24

### Documentation

- Trivial documentation for `DataProcessing`

### Fixed

- Re-export `DetailLevelGuard`, `ResetGuard`
- Expose the underlying timsrust frame reader and metadata (#74)

## [0.71.0] - 2026-12-22

### Added

- Add `FromIterator` to `DataArray` for iterators over canonical data types and strings and `PartialEq`
- Add `ArraySpecification` type which lets types declare more flexible array requirements that may be one of a set of arrays to satisfy a required dimension. `BuildFromArrayMap::array_specifications` may specify these, but by default is just a copy of `arrays_required`.
Any type that required a particular ion mobility array type now will accept any ion mobility array type. We cannot be so picky.
- Added more utility method and trait implementations to `BinaryArraymap` to mirror the `HashMap`-like API
- Re-arrange how `PeakDataLevel::try_build_peaks` works to try to support more flexible array types by handling errors after they occur instead of looking first for a narrow list of arrays.
- Add re-export of dependent error types to `mzml` module to make XML error handling easier in downstream libraries
- Add minimal support for PRM-PASEF data. start detecting Diagonal-PASEF
- Add unit and array type aware ion mobility peak type wrappers to facilitate better array type inference without breaking the data model.
- Add `CvMapped`, `FindTerm` to the top-level prelude
- Add `reset_after` to `SpectrumSource` and `IonMobilityFrameSource`
- Add `AsyncRandomAccessIonMobilityFrameIterator` and `AsyncMZFileReader` to prelude
- Add `ChromatogramSource` implementation to `Generic3DIonMobilityFrameSource`, `BorrowedGeneric3DIonMobilityFrameSource` and `IMMZReaderType`

### Changed

- Made `ArrayRetrievalError` non-exhaustive
- Move `MZReaderType::open_read_seek_generic` to a specialized `impl` block, fixing type inference on `R`
- Switch `PrecursorSelection::precursor_id` and `::product_id` to return `Option<&str>` from `Option<&String>`

### Documentation

- Improve documentation of param getters of `ScanEvent`

### Fixed

- Make `DetailLevelGuard` public, add to `*Source` trait APIs as `with_detail_level`
- Change `TDFSpectrumReaderType` to use `InverseReducedIonMobilityCentroidPeak` for its peak type by default and preserve the ion mobility centroiding produced, at the cost of requiring a `BuildFromArrayMap` bound plus an extra copy step.
- Upgrade to `thermorawfilereader` v0.9.0
- `MZReaderBuilder` properly sets `detail_level` on all of its build paths.
- `TDFSpectrumReaderType::try_into_frame_source` preserves `export_models_as_params`

## [0.70.1] - 2026-12-08

### Fixed

- Re-export `Target` from `mzdata_meta`

## [0.70.0] - 2026-12-07

### Added

- Add `FileMetadataConfigBuilder` builder for `FileMetadataConfig`
- Add term enum resolving methods to most `mzdata-meta` types using the crate-level traits `CvMapped` and `FindTerm`
- Add support for parsing run-level mzML parameters
- Fix unsupported CURIE prefix detection at parse time instead of at use time
- Add `Unit::name` and `Unit::controlled_vocabulary` const methods
- Add `get_params_by_curie`, `has_param` and `remove_param_by_curie` to `ParamDescribed`
- Add more interoperability between `Value` and `ValueRef`
- Add rudimentary support for ion mobility frames in imzML

### Changed

- `ParamValue::to_i32`  now fails when overflow would occur
- Reduce exposure to `bincode` and `mzcv` implementation details in `mzdata_params::cv`
- Update PSI-MS CV version
- Make `ControlledVocabulary` enum non-exhaustive
- `DataArray::data` is no longer public! Route changes through update methods like `extend_iter` or bulk buffer setting with `set_data`.
- `RandomAccessSpectrumGroupingIterator` now returns a mutable reference to self, borrow checker is smarter now
- Moved shorthand macros behind `shorthand` feature

### Fixed

- Consolidate MSFileMetadata implementations across formats, fix silent data loss in setting run-level properties
- Consistent source file path in Thermo reader
- Write `ScanSettings` correctly in mzML
- Fix truncated unit accessions and trailing spaces
- Update common term traits and behavior
- `get_param_by_accession` no longer matches uncontrolled parameters when the query accession is malformed
- Make `Value::wrap` parse booleans, `Value::List` writes comma separated list
- `AccessionLike` arguments now properly automatically accept `CURIE`
- Skip MGF comments before spectra and keep peakless spectra apart (#72)
- `BinaryArrayMap::search` and `::ion_mobility_mut`
- Exercise the peak conversion traits in unit tests, cover edge cases in `mzpeaks::Feature` encoding
- Fix trait bound to make `SimpleMGFWriter` implement `SpectrumWriter`
- Re-export `IsolationWindowBuilder`

### Removed

- Remove `ValueRef::wrap`, this method is misleading, better to use literal construction

## [0.69.1] - 2026-12-04

### Changed

- Upgrade `thermorawfilereader` v0.8.3
- Upgrade to `thermorawfilereader.rs` v0.8.7, switch from `chrono` to `jiff` for time

## [0.69.0] - 2026-11-30

### Added

- Add `scan_settings_reference` to `InstrumentConfiguration`

### Changed

- Upgrade `thermorawfilereader` to v0.8.1

### Fixed

- Trim trailer values and compare zero sentinels numerically (#71)
* fix(thermo): trim trailer values and compare zero sentinels numerically

The trailer! macro and its guards compared raw strings, but RawFileReader returns values
space-padded and in decimal form:
- Monoisotopic M/Z of "0.0000" never equals "0", so a zero m/z was kept as a parameter
  (all 34 MS2 in test/data/small.RAW; all 13,004 MS3 in MSV000096674 ec04479).
- A blank HCD Energy is a run of spaces and passed is_empty().
- "45.0" plus padding parsed as a string, not a float.
Trim before the empty check and parse, and compare the guards numerically.

* change: upgrade to `thermorawfilereader.rs` v0.8.2 for bug fixes

* feature: refactor trailer value parsing to reduce repeated work

---------

## [0.68.0] - 2026-10-25

### Added

- Add a deferred parameter list and deferred `ParamDescribed` to `IsolationWindow` and associated `param` method to `IsolationWindowBuilder`
- Add `Param` list to `MassSpectrometryRun`
- Add `IonMobilityFrameGroupingStream` for parity
- Add additional `ParamDescribed` wrappers to python bindings

### Changed

- Update bundled PSI-MS CV to v4.2.11

### Fixed

- Write out IsolationWindow::parameters in mzML

## [0.67.4] - 2026-10-10

### Fixed

- Fix isolation window boundaries when no offsets or limits provided

## [0.67.3] - 2026-10-05

### Added

- Count remaining iterator items and prevent repeated peaks (#64)
Subtract consumed items from iterator lengths, cap oversized indexed skips, and stop front/back peak reads when their positions meet. Keep chromatogram iteration exhausted after returning None.

Preserve full source counts for seeking and the existing peak and reader size hints. Add regression tests in the existing source files.

### Fixed

- Check binary array casts and unaligned reads (#60)
- Preserve bytes when opening streams (#61)
- Use requested detail levels in time lookups and async reads (#62)
- Correct mzML checksums and return file read errors (#63)
- Replace old spectrum data in read_into (#65)
- Return errors for empty iterator time seeks (#67)
- Restore MGF reader state after seeking (#66)
- Size loader chunks for the current Rayon pool (#68)
- Return imzML opening errors (#69)

### Removed

- Forward serde and compression features (#59)
* fix: forward serde features in model crates

* fix: preserve requested compression backends

* chore: remove unused direct memchr dependency

* chore: stop requesting quick-xml serialization

## [0.67.2] - 2026-09-29

### Added

- Add phf to reduce string matching
- Add `AsyncChromatogramSource`

### Changed

- Use `highest oberserved ion mobility` and equivalent instead of custom params in TDF

### Fixed

- Experimenting with async grouping stream
- Provide vectorizable calibration helpers for TDF
- Reduce overhead when calling `BinaryArrayMap::sort_from_indices`

## [0.67.1] - 2026-09-18

### Added

- Add `BinaryArrayMap3D::params_of` and siblings to bridge the gap between the parameter lists of `DataArray` that are split across the ion mobility dimension.

### Fixed

- Allow TDF readers to opt in to export their calibration models as CV parameters. They will use provisional IDs until ready.

## [0.67.0] - 2026-09-16

### Changed

- TimsTOF calibration credits m/z model to `rustims`, use the same impl for model types 1 and 2

### Documentation

- Massive update to the `mzdata_bindata` docs
- Minor update to calibration

## [0.66.7] - 2026-09-11

### Added

- Keep both isolation window offsets when they precede the target m/z (#58)
`populate_isolation_window` moved the window to `IsolationWindowState::Offset`
on the first offset param and dropped the second one (`_ => {}`), so once the
target arrived the missing offset resolved as 0 and one bound collapsed onto
the target. ProteoWizard's Waters writer emits `upper offset, lower offset,
target` in that order, so every pwiz Waters MSe mzML read back with
`lower_bound == target`.

Store the second offset while in `Offset`; the target arm already resolves
both bounds. Adds an inline two-spectrum mzML test covering both orders.
- Expand isolation window adjustments to handle both the preferred and deprecated code paths, support no isolation flag
- Add `IsolationWindowBuilder` to deduplicate isolation window building logic
- Add `PeakPicking` wrapper to transparently add peak picking behavior to `SpectrumSource` implementations

### Changed

- Rename bruker_tdf::MzCalbrationModel1 to 2, to reflect the actual version handled

## [0.66.6] - 2026-08-30

### Added

- Add  `curie` const function to `cvmap` enums
- Add support for supplemental activation in `thermo` reader
- Add `__getitem__` to `pymzdata::MZReader`

### Changed

- Update wasm wrapper to be consistently async

## [0.66.5] - 2026-08-22

### Changed

- Disable tdf mz calibration models, not consistently better

## [0.66.4] - 2026-08-20

### Fixed

- Properly export `MzCalibrationModel1`, `TimsCalibrationModel1` types

## [0.66.3] - 2026-08-20

### Added

- Add conversion traits to `Value::List` and `ValueRef::List`
- Add `as_format` to `AsyncMZReaderType`
- Add `AsyncIonMobilityFrameSource`
- Add `AsyncGeneric3DIonMobilityFrameSource` and `AsyncIntoIonMobilityFrameSource`
- Add impl of `AsyncIntoIonMobilityFrameSource ` for `AsyncMZReaderType` and `AsyncMzMLReaderType`

### Documentation

- Restore old wrapper module for `params`, copy module docs
- Rewrite module comment

### Fixed

- Fix up doctest when cached CV is not available
- Implement timstof calibration
- Enabling `serde` feature properly makes `mzdata-spectrum` defined types serializable
- Expose timstof calibration parameters

## [0.66.2] - 2026-08-16

### Documentation

- Massive documentation update for `mzdata_param`

### Removed

- Remove mzmlb from docsrs, enable cv

## [0.66.1] - 2026-08-15

### Fixed

- Restore `numpress` feature pipeline

## [0.66.0] - 2026-08-15

### Added

- Add `reset` to `pymzdata.MZReader` and `pymzdata.IMZReader`
- Add `IndexArray`

### Changed

- Factor several submodules into sub-crates to allow controlled vocabulary factorization with static data
- Update publishing workflow
- Factor spectrum submodule into a separate crate covering just those specific modules independent of all IO. Retain IO modifiers and tests in the main crate
- Move `SpectrumGroup` and associated types to `mzdata-spectrum`, leaving iterators producing them in the main crate

### Documentation

- Describe pymzdata bindings (#57)

### Fixed

- Fix CI errors
- Fix CI errors

## [0.65.4] - 2026-07-14

### Fixed

- IndexedmzML `fileChecksum` is now SHA-1 as required by the XSD, no longer MD5

### Removed

- Upgrade quick-xml 0.30 -> 0.41 (RUSTSEC-2026-0194) (#53)
Clears RUSTSEC-2026-0194 (quadratic run time when checking a start tag
for duplicate attribute names), which is reachable here: every
BytesStart::attributes() call in the mzML/imzML reading path uses the
default checked iterator (.with_checks(false) is never used), so a
crafted mzML/imzML file with a start tag carrying a large number of
attributes can pin a parsing thread for minutes (per the advisory's own
measurements). RUSTSEC-2026-0195 (unbounded NsReader namespace
allocation) does not apply - this crate never uses NsReader, only the
plain Reader.

API changes needed for the bump:
- escape::escape() no longer accepts a `&&str` (one macro fix in
  writer.rs's attrib! macro, which accounts for the bulk of the diff
  once the compiler stops cascading past it).
- Reader::trim_text() moved to Reader::config_mut().trim_text().
- BytesText::unescape() was removed; replaced with
  decode() + escape::unescape(), which is what unescape() did
  internally (decode via the reader's Decoder, then unescape XML
  entities) - same behavior, no shortcut taken.
- Attribute::unescape_value() is deprecated in favor of
  normalized_value(XmlVersion::Implicit1_0), which is what
  unescape_value() delegates to internally - so this is a like-for-like
  swap, not a behavior change.
- Error::EndEventMismatch moved under
  Error::IllFormed(IllFormedError::MismatchedEndTag { .. }); field
  names/types are unchanged.
- Reader::buffer_position() changed from usize to u64; added casts at
  the two call sites that need it.

## [0.65.3] - 2026-07-11

### Changed

- Require `precursor_iter` be an `ExactSizeIterator`

### Fixed

- Fix `thermo` precursor_id/spectrumRef value (GH #52)

## [0.65.2] - 2026-06-21

### Fixed

- Label each scan's peaks with its own ion mobility (#51)
* fix(tdf): label each scan's peaks with its own ion mobility

Follow-up to #50. process_3d_slice took the drift from the loop position
(convert(i + first_scan)), tagging each scan's peaks with the next scan's
1/K0. Indexing scans directly labels each peak with its own scan's mobility.
Peak counts and m/z are unchanged.

## [0.65.1] - 2026-06-21

### Fixed

- Process_3d_slice mis-slices MS2/DIA frames (duplicates peaks at wrong mobility) (#50)
* fix(tdf): correct scan-offset slicing in process_3d_slice

scan_offsets holds cumulative peak offsets, not scan indices; seeding
scan_begin with the scan index first_scan only works when first_scan == 0
(MS1 / first window). Every PASEF/DIA MS2 window (first_scan > 0) read
tof_indices[first_scan..scan_offsets[first_scan]] on its first iteration,
prepending all earlier scans' peaks stamped with one wrong mobility and
inflating per-frame MS2 peak counts ~1.4-2.0x.

### Removed

- Remove `BuildFromArrayMap` and `BuildArrayMapFrom` requirement for `MultiLayerSpectrum::new`

## [0.65.0] - 2026-06-18

### Added

- Add missing imports
- Add Product type and include it in mzML parsing

### Fixed

- When reading an mzML-ish file that contains no spectra, the parser no longer emits a single "dummy" spectrum.

## [0.64.1] - 2026-06-07

### Added

- Add quadrupole bounds array types

### Documentation

- Update spectrum and ion mobility tutorial

## [0.64.0] - 2026-06-05

### Added

- Add scan settings to autogenerated delegated metadata impl of `MSDataFileMetadata`

### Fixed

- Update PSI-MS CV and `imzml`
- Test `scan_settings` accessors

## [0.63.5] - 2026-05-12

### Added

- Add new `List` variant to `Value` and equivalent types, as well as `ParamValue` trait
- Add modest support for proper handling of endianness in `DataArray`
- Upgrade to `thermorawfilereader.rs` v0.7.0 which fixes charge states and macOS ARM support
- Add MSE iterator behavior `SpectrumMSEIterator`  and `into_mse_iterator` for spectrum and ion mobility frame iterators

### Changed

- Upgrade `mzsignal` version to v1.1.9
- Implementation detail `to_bytes` always uses little endian bytes
- Upgrade `mzsignal` to v1.1.10
- Upgrade `reqwest` to v0.13

### Fixed

- Reduce `DataArray` size by 1 byte
- Convert non-finite charge state values to 0

## [0.63.4] - 2026-03-31

### Added

- Add `ChromatogramType::ElectromagneticRadiationChromatogram`
- Add additional metric length, hertz, and volume `Unit`
- Add `Ord` and `Hash` impls to `SpectrumType`
- Add `is_profile` and `is_centroid` predicates to `SignalContinuity`
- Add finalized accession codes for Zstd based compression methods
- Add file-level metadata to the Python API
- Update `thermorawfilereader` to v0.6.0, add Excedion to the instrument database, add `MZDATA_IGNORE_UNKNOWN_INSTRUMENT` to support ignoring unknown instrument models

### Changed

- Deprecate `main.rs`, point to `mzinfo.rs` example

### Fixed

- Start python bindings, vis wasm

## [0.63.3] - 2025-12-06

### Fixed

- Propagate units in `BinaryArrayMap3D::stack`

## [0.63.2] - 2025-12-03

### Added

- Support latin1 in mzML param names and values too

## [0.63.1] - 2025-12-01

### Added

- Support latin1 characters for identifiers in spectra and chromatograms for mzML (#47)

### Fixed

- Fix trait method name on count_chromatograms for MzMLb reader

## [0.63.0] - 2025-11-22

### Added

- Add more chromatogram types to `ThermoRawReaderType`
- Add `ChromatogramSource::count_chromatograms`

### Changed

- Upgrade to PSI-MS CV 4.1.217

### Fixed

- Fix `ChromatogramType::Unknown` accession

## [0.62.1] - 2025-11-07

### Added

- Add units to Thermo reader arrays

## [0.62.0] - 2025-11-06

### Fixed

- Properly set units on Bruker TDF arrays
- Use a much faster algorithm in `BinaryArray3D::unstack`

## [0.61.0] - 2025-11-02

### Added

- Add `MZReaderType::open_read_generic` and `MZReaderType::open_read_seek_generic` to abstract away compression
- Add `ConcurrentLoader` utility, still too low level
- Add support for imzML (#36) contributed by @poshul
- Add more documentation for recent features

### Changed

- Breaking change to make `PrecursorSelection` safer with fewer precondition assumptions about the existence of selected ions

### Fixed

- Fix error in `BinaryArrayMap3D::unstack` skipping some m/z values

### Removed

- Breaking change that removes automatic `IonProperties` implementation from all `PrecursorSelection` implementation

## [0.60.3] - 2025-10-12

### Changed

- `AsyncSpectrumSource::get_spectrum_by_index` no longer required to be `Send`

## [0.60.2] - 2025-10-12

### Added

- Add more detail about how mzML works with `DetailLevel::Lazy`
- Add `MZReaderType::open_spectra` for easily converting a collection of spectra into an `MZReaderType`

### Documentation

- Grammar

### Fixed

- Simplified curie macro (#39)
- Update the README example code to use `MZReader` instead of the `mz_read` macro
- Fix `async_partial` compilation

## [0.60.0] - 2025-10-07

### Documentation

- Document the feature flags

### Fixed

- Fix a collection of inconsistent function and trait documentation
- Make `mzmlb` build again
- Fix shorthand macros to work in scopes that do not return `io::Result`
- Do not test HDF5 static linkage on Windows
- Don't call fs::File::open on directories while inferring file format (#34)
- Refactored the units to use a macro for guarenteed round tripping (#35)

## [0.59.2] - 2025-09-21

### Added

- Add attribute to hold data processing method references to `DataArray` instances.
- Add precursor stack manipulation tools to `SpectrumLike` and similar.

## [0.59.1] - 2025-09-18

### Added

- Add charge state to all peptides in PROXI queries in tests, some servers appear to require them now

### Fixed

- Fix trait impl for mzMLb
- Fix PROXI clients for several backends that require HTTPS requests and which serve non-compliant error messages

## [0.59.0] - 2025-09-18

### Changed

- Change `SpectrumDescription::precursor` from `Option<Precursor>` to `Vec<Precursor>`, and same for related types.

## [0.58.2] - 2025-09-13

### Added

- Add `TryFrom<&BinaryArrayMap>` for `PeakDataLevel`

## [0.58.1] - 2025-09-12

### Added

- Add MGF title parsing machinery to public API of `mzdata::io::mgf`
- Add conversion from `mzdata::params::Value` to `serde_json::Value` when the appropriate feature is enabled

### Documentation

- Expand on the tutorial documentation
- Update documentation
- Update documentation

## [0.58.0] - 2025-08-24

### Added

- Add configurable indexing and title parsing strategies for `MGFReaderType`  via `MGFIndexing` trait.
- Add `from_accession` method to `BinaryCompressionType`
- Add units to peak to array conversion

## [0.57.1] - 2025-08-17

### Added

- Add `SpectrumType` and related machinery for spectrum classification

## [0.57.0] - 2025-08-03

### Added

- Add `get_data_arrays_for` to `ThermoRawReaderType` for loading data arrays without the additional metadata
- Add `iter_buffer` to `StreamingSpectrumIterator` to borrow the spectrum buffer

## [0.56.0] - 2025-07-20

### Fixed

- Fix bug in `BinaryArrayMap3D::unstack`

## [0.55.0] - 2025-07-17

### Added

- Add `ChromatogramLike` to the prelude
- Add `ArrayType::from_accession` and `BinaryDataArrayType::from_accession` to convert from CURIEs
- Add ISQ7000, Orbitrap Exploris GC 240, support multiple FAIMS voltages (#26)
* Add Orbitrap Exploris GC 240, to supported instruments. Added some debugging statements to make diagnosing missing instrument types easier in the future

* Add ISQ 7000, fix typo in reverse_transpose

* remove unknown detector type, bump number of instruments

* support multiple CompensationVoltageValues

* Add handling of FAIMS start and end ramp, add warning if there are more than 2 faims voltages

* Update Cargo.toml

---------
- Add support for `ScanSettings` section; fix bug in decompression of Numpress

### Fixed

- Fix recognition of wavelength array in mzML

## [0.53.0] - 2025-05-26

### Added

- Add prototype Zstandard, Numpress, and dictionary-based binary data array compression methods (#24)
* add more `MS-Numpress` encodings
* feature: add units to common arrays
* change: change TDF peak collapsing to be off by default
* doc: document the behavior of `TDFSpectrumReaderType`
* feature: add byte shuffling to the dictionary encoding
* chore: pin Rust toolchain version in test to 1.86 due to hostfxr-sys + syn issue

## [0.52.0] - 2025-04-08

### Added

- Add temperature and pressure units
- Avoid attempting to serialize a parameter value that is a buffer.

### Changed

- Change the order of merges in TDF peak flattening

### Fixed

- Change attribute newline detection to use `memchr`
- Do not try to marshal peaks if peaks already exist with `MultiLayerSpectrum::try_build_peaks`
- Do not include a tag when serializing `PROXIAccession`
- Fix comparison in `HasIonMobility`

### Removed

- Remove newline escaping in mzML attribute values, trust the XML library to escape what needs to be

## [0.51.0] - 2025-03-27

### Added

- Add temperature and pressure units
- Avoid attempting to serialize a parameter value that is a buffer.

### Fixed

- Change attribute newline detection to use `memchr`

### Removed

- Remove newline escaping in mzML attribute values, trust the XML library to escape what needs to be

## [0.50.0] - 2025-03-20

### Added

- Add a more efficient implementation of `nth` to some `SpectrumSource`-based iterators and add `get_group_by_index` to `SpectrumSource`
- Add `MZReaderType::open_gzipped_read_seek` to conveniently handle gzipped files
- Add `MZReaderType::open_gzipped_read` to read non-seek-able gzipped streams. Less efficient buffering but does the job.

### Changed

- Change `BinaryArrayMap3D`'s serialization to serialize IM-array map pairs in an array instead of a map, requiring `serde_with`

## [0.49.0] - 2025-03-12

### Added

- Add basic tests for Bruker TDF file reading

### Changed

- Changed `MZReaderType::Unknown` to require `Sync`

## [0.48.3] - 2025-03-12

### Added

- Add BrukerTDF support to `MZReaderType::open_path`

## [0.48.2] - 2025-02-20

### Added

- Add proper handling of TDF DIA windows

## [0.48.1] - 2025-02-19

### Fixed

- Fix reading of DIA TDF files

## [0.48.0] - 2025-02-18

### Added

- Add ion mobility unit propagation to `IonMobilityFrameLike` types

### Fixed

- Upgrade minimum `mzsignal` version to fix malformed mz peak picking numerical errors
- Formally use the expanded ion mobility `ArrayType`s, can't solve units

### Removed

- Remove the requirement for `Default` on peak types throughout the library

## [0.47.0] - 2025-02-15

### Added

- Add chromatogram data reader to `bruker_tdf`

### Changed

- `Generic3DIonMobilityFrameSource::next` will skip spectra without ion mobility dimension

## [0.46.1] - 2025-02-11

### Added

- Add automatic item count caching prior to compressing a `DataArray`

### Documentation

- Improve documentation about file format-related features

## [0.46.0] - 2025-02-09

### Fixed

- Fix `mz_read` and `mz_write` macro feature leakage

## [0.45.0] - 2025-02-08

### Changed

- Refactor to allow completely disabling parser machinery and create proxy crate `mzdata-spectra` to re-export the remaining symbols (#21)

## [0.44.0] - 2025-02-02

### Added

- Add `BuildArrayMap3DFrom` and `BuildFromArrayMap3D` to the prelude

### Fixed

- Fix first instrument configuration to in TDF to count ID from 0
- Prevent TDF reader index-out-of-bounds slice in `FrameToArrayMapper`

## [0.43.0] - 2025-02-01

### Added

- Add `IntoIonMobilityFrameSource` for `StreamingSpectrumIterator`

### Fixed

- Fix error in `is_tdf`

## [0.42.0] - 2025-01-26

### Added

- Add `AsyncThermoRawReaderType` and `AsyncMZReaderType`, with associated supporting types
- Add support for more `ArrayType`s
- Add optional arrays when available to Thermo data
- Add `MultiLayerIonMobilityFrame::try_build_features`
- Add `FileMetadataConfig` to consolidate `MSDataFileMetadata` details into a single type that's easier to compose.
- Async thermo import in doc-only mode
- Add ion mobility frame dispatch via `IntoIonMobilityFrameSource` and `IMMZReaderType`

### Fixed

- Fix off-by-one error in feature conversion

## [0.41.0] - 2025-01-02

### Added

- Add `AsyncSpectrumSource` trait and add `async_partial` for WASM-compatibility
- Add feature-gated `serde` support for `mzdata` types

### Fixed

- Make USI provenance identifer parsing more robust and abstract over repository codes
* Fixed parsing bug for USI continaining a 'shielded' colon.

* Changed USI parsing of provinances to use hardcoded provinance identifiers

* Moved to rsplit_once

* Handled provenance repositories better

## [0.40.0] - 2024-12-15

### Added

- Add `AsyncMGFReaderType`

### Fixed

- Make mzML parser tolerate some misformatted XML attributes better

## [0.39.0] - 2024-11-30

### Added

- Add EFO, OBI, HANCESTRO and BFO controlled vocabularies
- Add NCIT, BTO, and PRIDE to `ControlledVocabulary`

### Fixed

- Incrementally move towards decoupling `CURIE` from `u32`
- Fix `FileMetadataBuilder` consumption to set mzML spectrum count hint

## [0.38.0] - 2024-11-30

### Added

- Add `set_spectrum_count_hint` to `MSDataFileMetadata`

## [0.37.0] - 2024-11-29

### Added

- Add `detail_level` manipulation to `SpectrumSource` and equivalents
- Add `has_ion_mobility_dimension` to `SpectrumLike`
- MSV collections appear to be unsupported by PROXI backends, and the MassiVE server is broken
- Add Bruker TDF support
- Add more documentation and tutorial

### Changed

- MzML(b) readers attempt to eagerly instantiate peak lists with `try_build_peaks`

### Fixed

- Include `source_file_name` to `delegate_impl_metadata_trait`
- Thermo and MZReaderType time random access fixes
- Fix parameter conversion for mzML in `MassSpectrometryFormat::as_param`
- Fix typo in `ChromatogramLike::chromatogram_type`
- Fix FWHM assignment during reprofiling in `average_spectra` (GH #17)

## [0.36.0] - 2024-11-11

### Added

- Adjust test using `extract_features_simple` for new `mzsignal` behavior

### Fixed

- Upgrade to `mzpeaks v0.23.0`  and `mzsignal v0.26.0` and organize dependencies
- Split the `thermo` implementation so it does not require a .NET library during documentation building
- Refactor scan unit grouping trait locations, preserve import paths
- Upgrade to `mzsignal v0.27.0`

## [0.35.0] - 2024-11-01

### Added

- Add `ParamBuilder` to make building `Param` easier
- Add `unit_mut` to `ByteArrayViewMut`
- Add error handling logic to nativeID format parsing logic
- Add `MZReaderBuilder` type to the public API
- Add more metadata types to the public API
- Add `spectrum_reference` to `ScanEvent`
- Add source-manipulation functions to `Generic3DIonMobilityFrameSource`
- Added method to retrieve the raw spectrum from any USI (#15)
    * Added `USI::download_spectrum_blocking` and `USI::download_spectrum_async` to retrieve the designated spectrum from a PROXI server

### Changed

- Change the hashing function for `mzdata::spectrum::Collator` to `IdentityHasher`

### Fixed

- Fix multiple errors in `BinaryArrayMap3D`

## [0.35.0] - 2024-11-01

### Added

- Add `ParamBuilder` to make building `Param` easier
- Add `unit_mut` to `ByteArrayViewMut`
- Add error handling logic to nativeID format parsing logic
- Add `MZReaderBuilder` type to the public API
- Add more metadata types to the public API
- Add `spectrum_reference` to `ScanEvent`
- Add source-manipulation functions to `Generic3DIonMobilityFrameSource`
- Added method to retrieve the raw spectrum from any USI (#15)
    * Added `USI::download_spectrum_blocking` and `USI::download_spectrum_async` to retrieve the designated spectrum from a PROXI server

### Changed

- Change the hashing function for `mzdata::spectrum::Collator` to `IdentityHasher`

### Fixed

- Fix multiple errors in `BinaryArrayMap3D`

## [0.34.0] - 2024-10-31

### Fixed

- Fix parsing precursor charge in MGF files (#13)
* fix parsing precursor charge in MGF files

  This fixes two issues:
  - the charge value in the PEPMASS header can have the same suffixed
    format as the CHARGE header
  - the order of the headers isn't determined, so the charge value should
    still be saved correctly if the CHARGE header is before the PEPMASS
    header

## [0.33.0] - 2024-10-17

### Fixed

- Fixed crash while mgf parsing (#12)
* Fixed rare crash while mgf parsing
* Fixed silent error that returns an unfinished spectrum
* Handle charge when the sign is at the tail

## [0.32.0] - 2024-10-14

### Added

- Add some Thermo scan trailer values to `ThermoRawReaderType`
- Add `NativeSpectrumIdentifierFormatTerm::format`

### Changed

- Upgraded `mzpeaks` and `mzsignal` dependencies

## [0.31.0] - 2024-10-03

### Changed

- Upgrade to `thermorawfilereader` v0.3.0

### Fixed

- Test on thermo feature instead of dependency (#10)
- Fix `mass_charge_ratio` order of operations error

## [0.30.0] - 2024-09-23

### Added

- Add `MZReaderBuilder` to make configuring `MZReader`s easier
- Add CV-derived dissociation methods and energies, update vendored PSI-MS CV
- Add more descriptive failure messages when parsing MGF files
- Add more descriptive errors and failure messages when encountering errors while parsing mzML files

### Fixed

- Publicly re-export `mzpeaks` dependency to guarantee `mz_read` works (#9)
Prevent downstream users needing to declare a dependency on mzpeaks when
using mz_read macro. This also prevents potential version mismatches.

## [0.29.0] - 2024-09-07

### Added

- Add PROXI format parser/serializer in `mzdata:io:proxi`, no network request feature.

### Changed

- Upgrade `thermorawfilereader` to v0.2.9, theoretically making an absent .NET framework to be non-fatal
- Upgrade `mzsignal` and enable new AVX feature

### Fixed

- Change `average_spectra` to take an iterator over `SpectrumLike` (#6)
* Allowed average from an iterator and added more documentation

---------

## [0.28.1] - 2024-09-01

### Fixed

- Revert `mzsignal` change to fix downstream crashes while averaging

## [0.28.0] - 2024-08-30

### Added

- Add `PeakDataIterDispatch` to the public API
- Add more descriptive documentation for `meta`-metadata types.

### Changed

- Upgraded `mzpeaks` v0.20.0, `mzsignal` v0.21.0, `thermorawfilereader` v0.2.7

## [0.27.0] - 2024-08-25

### Added

- Add dispatching implementation to `PeakDataIter` and `RefPeakDataIter`
- Add basic `USI` parsing

### Fixed

- Do not `panic` when requested MGF  ID not in the index (#5)
- Port #5 to all other reader types

## [0.26.0] - 2024-08-10

### Added

- Added `Unit::VoltSecondPerSquareCentimeter`
- Added `BinaryArrayMap3D::ion_mobility_unit`
- Add `get` and `iter` methods for `PeakDataLevel` and `RefPeakDataLevel`
- Add tutorial for spectrum types
- Add `Sample` to the `MSDataFileMetadata`
- Add basic `usi` parsing.

### Changed

- Change `MzMLWriterType` methods to be generic to peaks.
  All the writing methods are generic over peak types
  so long as they satisfy the `BuildArrayMapFrom` constraint.
  The type still needs type parameters for default behavior.
  This may cause parameter inference issues for `RawSpectrum`
  in which case use `SpectrumWriter::write`.

### Documentation

- More docs

### Fixed

- Fix mzpeaks API breakage

## [0.25.0] - 2024-07-26

### Added

- Add `NativeSpectrumIdentifierFormatTerm` and `MassSpectrometerFileFormatTerm` enums for CV subsets
	- `NativeSpectrumIdentifierFormatTerm` corresponds to "native spectrum identifier format" and
	  includes a regular expression from the controlled vocabulary
	  for parsing ids.
	- `MassSpectrometerFileFormatTerm` corresponds to "mass spectrometer file format". No extra
	  behavior.
- Add `IonMobilityFrameGroup` plus associated iterators and traits.
- Add `BuildArrayMap3DFrom` and `BuildFromArrayMap3D` traits
- Add `IonMobilityFrameWriter` trait
- Add `read_checksum` to `MzMLReaderType`
- Add `BuildArrayMap3DFrom` and `BuildFromArrayMap3D` to the public API
- Add `IonMobilityFrameWriter` implementation for mzML and mzMLb
    - `FeatureDataLevel` and `RefFeatureDataLevel` to mirror the peak set equivalents for `IonMobilityFrameLike`
    - Implement `From<MultiLayerIonMobilityFrame>` for `RawSpectrum` to let `IonMobilityFrameWriter` re-use most of `SpectrumWriter`.

### Changed

- Change `RawSpectrum` to be `SpectrumLike` over all peak types.
- Upgrade controlled vocabulary
- Rename methods of `IonMobilityFrameWriter` to not clash with `SpectrumWriter`

### Fixed

- Fixed error in setting highest observed m/z in `SpectrumLike::update_summaries`

## [0.24.0] - 2024-07-18

### Changed

- Upgrade `mzsignal` to v0.18.0

## [0.23.0] - 2024-07-17

### Changed

- Upgraded `serde`, `rayon`

### Fixed

- Don't write duplicate CV params about MS level
- Write the correct size of the chromatogram list in mzML
- Fix up type names in the spectrum documentation

## [0.22.0] - 2024-07-16

### Added

- Add owning variants for `write_all` `SpectrumWriter`
- Add `ChromatogramSource` trait for producing `Chromatogram`s
- Add `name` and `unit` to `ByteArrayView`

### Changed

- Change `OffsetIndex` key to `Box<str>`
	This reduces memory consumption.
- Upgraded `mzsignal` minimum version

### Fixed

- Fix error in search-by-time methods

## [0.21.0] - 2024-07-01

### Added

- Add Dimensionless to `Unit` for arrays without units
- Add ion mobility stacked spectra support, initial build out of trait system.
- Add Boolean variant to `ParamValue` types

### Fixed

- Fixed #3 empty spectrum from trailing newlines in MGF

## [0.20.0] - 2024-05-30

### Fixed

- Handle unknown mass analyzers slightly more gracefully.
- Actually use the fast path when pre-encoding arrays

## [0.19.0] - 2024-05-26

### Added

- Add more convenience methods for populating `InstrumentConfiguration` and `ParamDescribed` types
- Support writing to STDOUT properly in `mzconvert` example

### Fixed

- Fixed the creation of `InstrumentConfiguration` from Thermo RAW files

## [0.18.0] - 2024-05-25

### Changed

- Upgraded `mzpeaks` minimum version to 0.12.0, `mzsignal` minimum version to 0.13.0
- Change how spectrum summary descriptions are calculated
	- Do not pre-emptively re-calculate summaries when writing to avoid decoding overhead.
	- Added `update_summaries` to `SpectrumLike` and `fetch_summaries` to `RefPeakDataLevel` to do
	  this work.
- Upgrade mzsignal minimum version to 0.14.0

### Fixed

- Fix changelog

## [0.17.0] - 2024-05-18

### Changed

- Upgraded `mzpeaks` minimum version to 0.12.0, `mzsignal` minimum version to 0.13.0
- Change how spectrum summary descriptions are calculated
	- Do not pre-emptively re-calculate summaries when writing to avoid decoding overhead.
	- Added `update_summaries` to `SpectrumLike` and `fetch_summaries` to `RefPeakDataLevel` to do
	  this work.

### Fixed

- Fix changelog

## [0.16.0] - 2024-05-07

### Added

- Added Thermo instrument methods to Thermo instrumentConfiguration
- Add `Hash` implementation for `Param`, `Value`, and associated ref types
- Add `referenceParamGroup` inference for `instrumentConfiguration` when writing mzML, and escape newlines in `Param` values

### Fixed

- Properly set compression in store_compressed
- Empty buffer coercion failure on Linux (#2)
- Prevent slice coercion from failing in coerce_mut
- Prevent potential unwrap failures in PeakData.base_peak when dealing with unorderable floats

## [0.15.0] - 2024-05-02

### Added

- Added `store_compressed` to `DataArray` to support compression at-will
- Added `encode_array` to specify compression state of a `DataArray` in `BinaryArrayMap`

### Changed

- Export the utils module for convenience

### Documentation

- Add documentation for more of the param module
- Simplify and document peak type blanket traits
- Document new compression methods

### Fixed

- MGF spectra are properly classified as MS2 and centroid
- PeakDataLevel is now exported as was originally intended

### Maintenance

- Use git-cliff

## [0.14.0] - 2024-04-25

### Added
- Added dependency on `chrono` to parse the `startTimeStamp` in mzML(b), and the equivalent Thermo property.
- Added more conversion convenience methods for parameter-like enums:
  - `MassSpectrometryFormat`
  - `FormatConversion`
- Added `mzdata::meta::custom_software_name` convenience for creating a CV parameter describing an unreleased tool.
  Helpers to deal with *published* tools will be worked on soon.
- Added `MassSpectrometryRun` to `ThermoRawReaderType`.
- Added `Value` and `ValueRef` types which are used to hold `cvParam`/`userParam` values with eager parsing. While
  not an actual space savings, this removes the need to repeatedly parse values if they are accessed more than once.
  They support coercion via the `ParamValue` trait in the prelude. `Param` and `ParamCow` also implement this trait
  and delegate it to their `value` field.
- Added `ion_mobility`, `filter_string`, and `mass_resolution` methods to `ScanEvent` that perform `cvParam` look ups.
- Added `MGFStyle` traits and marker types that control how MGF spectrum headers are populated. The default behavior
  is now encapsulated in the default style, `MZDataMGFStyle`.
- Added `SoftwareTerm` enumeration generated from the [`psi-ms.obo`](https://github.com/HUPO-PSI/psi-ms-CV).

### Changed
- The `MassSpectrometryRun.start_time` field is now a `chrono::DateTime` instead of `String`.
- `Param` and `ParamCow` now store their values as `Value`/`ValueRef`, which eagerly parse their values
  to elide the parsing cost on repeated access.
- `CURIE` can now be constructed with the `mzdata::curie` macro
- `MGFWriterType` now takes a fourth template parameter, a type implementing the `MGFStyle` trait. This
  is parameterized by default.
- The `MGFWriterType`'s public API has been expanded and the internal responsibilities refactored so that
  the `write_header` and `write_peaks` methods are more succinct.

## [0.13.0] - 2024-03-28

### Added
- `MGFReaderType` and `MGFWriterType` implement `MSDataFileMetadata`
- `ThermoRawFileReader` has been added to read Thermo RAW files when the .NET 8 runtime is available, using [`thermorawfilereader`](https://crates.io/crates/thermorawfilereader/0.2.1)
- `Source` and `Sink` algebraic types to represent things that spectra can be read from or written to.
- `mz_read` and `mz_write` are macros to open files for reading and writing in unboxed context, but which
  only live within a scoped closure.
- `MassSpectrometryReadWriteProcess` trait for orchestrating reading from a `Source`, writing to a `Sink`, and transforming the
  data through an arbitrary function specified as part of the trait implementation. Like `mz_read`/`mz_write`, the scope enclosed
  by the trait method.

### Changed
- `MGFWriterType` now generates a spectrum title when one is absent, rather than defaulting to
  the spectrum's native ID.
- `CURIE` can now be compared to `Param`
- Renamed `ScanWriter` to `SpectrumWriter` and `ScanSource` to `SpectrumSource` for consistency with other trait naming conventions.
- `MZFileReader::open_file` now returns an `io::Result` in keeping with the idea that reading a `File` might fail as well,
  even if it is already open, because it is the wrong type of file. This also allows file formats that cannot be read from
  arbitrary `io::Read` objects to signal failure without crashing the whole system.
- `Collator`, `std::sync::mpsc::{Sender, SyncSender}` now implement `SpectrumWriter` when properly parameterized.
- `PeakDataLevel` has been refactored into two types, `PeakDataLevel` is an owning type and `RefPeakDataLevel`
  is a borrowing type.

### Deprecated

### Removed

### Fixed

### Security


## [0.12.0] - 2024-01-29

### Changed
- Require a newer version of `mzsignal`, fixing the rather embarrassing error of swapping FWHM
  and SNR during peak picking.
- Thicken the use of internal abstraction around `PrecursorSelection` for the future of allowing
  more than one `SelectedIon` per `Precursor`.

## [0.11.0] - 2024-01-24

### Added
- Added an `hdf5_static` flag to build the HDF5 library from source at build time.

### Removed
- Removed `SpectrumLike` from the crate root, it is more appropriately imported with
  the rest of the prelude.


## [0.9.0] - 2024-01-20

### Added
- `RestartableGzDecoder` added to `mzdata::io` to provide an `io::Seek` compatible GZIP decompressor,
  with the caveat that seeking backwards requires re-reading everything read thus far and that seeks
  cannot be relative to the EOF.
- Added documentation to more examples.

### Fixed
- `infer_from_stream` handles compressed streams correctly without triggering an unexpected EOF error.
- `MGFWriterType` properly formats additional annotations.

## [0.8.0] - 2024-01-10

### Added
- Added `close` to the `SpectrumWriter` trait which "closes" the formatted structure of the file. As Rust lacks a notion of a "closed"
  `io::Write`, the underlying writer isn't actually "closed" until the whole struct is dropped.
- Added `Drop` implementation for `MzMLWriterType` and `MzMLbWriterType` which ensures that the `close` method is called to make the
  resulting file well-formed.
- Added new peak picking methods `MultiLayerSpectrum::pick_peaks_in_intervals` and `RawSpectrum::pick_peaks_in_intervals_into` that
  pick peaks only in selected m/z regions.
- Added `MassSpectrometryRun` to record information found on or near the `<run>` element in mzML which includes several default values
  otherwise absent from the data model. It is accessible via `MSDataFileMetadata::run_description` trait method, included in the prelude.
- Added the `MSDataFileMetadata::spectrum_count_hint` which returns the total number of spectra in the file, if available.
- Added `MSDataFileMetadata` implementations for `SpectrumIterator`, `StreamingSpectrumIterator`, and `SpectrumGroupingIterator` where
  their sources do.
- `SpectrumGroupingIterator` and other such iterator support `RandomAccessSpectrumGroupingIterator`.

### Changed
- `SpectrumWriter` no longer applies a lifespan requirement on individual writing operations.
- `filename` is no longer a required dependency, it is only needed to use `MzMLbReaderType::from_file` which otherwise
  panics. It introduces unpredictable and difficult to diagnose compilation errors.
- `MGFWriterType` skips MS1 spectra automatically.

### Fixed
- Properly track whether the `spectrumList` has been finished by mzML parsers.
- Iteration over `SpectrumGrouping` when there are missing components has been fixed.
- Binary data arrays may panic if empty on certain platforms with certain compression schemes.


## [0.7.0] - 2023-12-25

### Added

- Limited async mzML reader support
- mzMLb read and write support
- Reading mzML and MGF from `STDIN`. HDF5, and ergo mzMLb is not supported on non-seek-able I/O devices. See the `from_stdin` example.
- Parsing of mzML `run` and `spectrumList` metadata, although they are still not a part of the common data model
- Spectrum averaging now has eager `averaging` and `averaging_deferred` adapter implementations as iterator adapters on `SpectrumGroupIterator`.
  The deferred adapter is preferred for distributing the process with `rayon`. See the `averaging_writer` example.
- Added ordered parallel iteration collation with `mzdata::spectrum::Collator` to make consuming `rayon` iterators easier while preserving the
  original order. See `averaging_writer` example.
- The mzML and mzMLb writers now write the total ion chromatogram and base peak chromatogram

### Changed

- `RandomAccessScanIterator` methods now return mutable references to self, making them actually useful in a chain.
- Make some window size attributes smaller as they do not require double precision.
- Clean up the internal implementation of the various internal `SpectrumBuilder` types.
- Factor up `mzdata::spectrum::signal` to be less monolithic and a complete redesign of the traits used to convert `mzpeaks` to and from binary arrays.
- Massive refactoring of `mzdata::io::traits` to make more traits depend upon `SpectrumSource` instead of `SpectrumIterator` and to make things slightly less verbose.
- Switched the default `mzsignal` backend to `nalgebra` instead of `intel-mkl` for simplicity.

## [0.5.0] - 2021-09-22

### Added

- MzML writing via `mzdata::io::mzml::MzMLWriter`
- Added feature flags to allow the user to choose amongst more `flate2` backends (zlib _default_, zlib-ng-compat, miniz_oxide)
- Grouped iteration mode for connecting precursor and product spectra over an iterator stream using the `groups` method of `SpectrumSource`.

### Changed

- Re-structuring and renaming of the various iterator mechanisms for more
  consistency. `ScanIterator` -> `SpectrumIterator`, et cetera. Minor refactoring
  of this sort expected to come for `SpectrumSource` as responsibilities are worked out.

### Deprecated

### Removed

### Fixed

- Fixed documentation in several places, particularly where it was substantially out of date.

### Security

<!-- Links -->

[keep a changelog]: https://keepachangelog.com/en/1.0.0/
[semantic versioning]: https://semver.org/spec/v2.0.0.html

<!-- Versions -->

[unreleased]: https://github.com/mobiusklein/mzdata/compare/v0.72.0...HEAD
[0.72.0]: https://github.com/mobiusklein/mzdata/compare/v0.71.0...v0.72.0
[0.71.0]: https://github.com/mobiusklein/mzdata/compare/v0.70.1...v0.71.0
[0.70.1]: https://github.com/mobiusklein/mzdata/compare/v0.70.0...v0.70.1
[0.70.0]: https://github.com/mobiusklein/mzdata/compare/v0.69.1...v0.70.0
[0.69.1]: https://github.com/mobiusklein/mzdata/compare/v0.69.0...v0.69.1
[0.69.0]: https://github.com/mobiusklein/mzdata/compare/v0.68.0...v0.69.0
[0.68.0]: https://github.com/mobiusklein/mzdata/compare/v0.67.4...v0.68.0
[0.67.4]: https://github.com/mobiusklein/mzdata/compare/v0.67.3...v0.67.4
[0.67.3]: https://github.com/mobiusklein/mzdata/compare/v0.67.2...v0.67.3
[0.67.2]: https://github.com/mobiusklein/mzdata/compare/v0.67.1...v0.67.2
[0.67.1]: https://github.com/mobiusklein/mzdata/compare/v0.67.0...v0.67.1
[0.67.0]: https://github.com/mobiusklein/mzdata/compare/v0.66.7...v0.67.0
[0.66.7]: https://github.com/mobiusklein/mzdata/compare/v0.66.6...v0.66.7
[0.66.6]: https://github.com/mobiusklein/mzdata/compare/v0.66.5...v0.66.6
[0.66.5]: https://github.com/mobiusklein/mzdata/compare/v0.66.4...v0.66.5
[0.66.4]: https://github.com/mobiusklein/mzdata/compare/v0.66.3...v0.66.4
[0.66.3]: https://github.com/mobiusklein/mzdata/compare/v0.66.2...v0.66.3
[0.66.2]: https://github.com/mobiusklein/mzdata/compare/v0.66.1...v0.66.2
[0.66.1]: https://github.com/mobiusklein/mzdata/compare/v0.66.0...v0.66.1
[0.66.0]: https://github.com/mobiusklein/mzdata/compare/v0.66.0...v0.66.0
[0.66.0]: https://github.com/mobiusklein/mzdata/compare/v0.66.0...v0.66.0
[0.66.0]: https://github.com/mobiusklein/mzdata/compare/v0.65.5...v0.66.0
[0.65.5]: https://github.com/mobiusklein/mzdata/compare/v0.65.4...v0.65.5
[0.65.4]: https://github.com/mobiusklein/mzdata/compare/v0.65.4...v0.65.4
[0.65.4]: https://github.com/mobiusklein/mzdata/compare/v0.65.3...v0.65.4
[0.65.3]: https://github.com/mobiusklein/mzdata/compare/v0.65.2...v0.65.3
[0.65.2]: https://github.com/mobiusklein/mzdata/compare/v0.65.1...v0.65.2
[0.65.1]: https://github.com/mobiusklein/mzdata/compare/v0.65.0...v0.65.1
[0.65.0]: https://github.com/mobiusklein/mzdata/compare/v0.64.1...v0.65.0
[0.64.1]: https://github.com/mobiusklein/mzdata/compare/v0.64.0...v0.64.1
[0.64.0]: https://github.com/mobiusklein/mzdata/compare/v0.63.5...v0.64.0
[0.63.5]: https://github.com/mobiusklein/mzdata/compare/v0.63.4...v0.63.5
[0.63.4]: https://github.com/mobiusklein/mzdata/compare/v0.63.3...v0.63.4
[0.63.3]: https://github.com/mobiusklein/mzdata/compare/v0.63.2...v0.63.3
[0.63.2]: https://github.com/mobiusklein/mzdata/compare/v0.63.1...v0.63.2
[0.63.1]: https://github.com/mobiusklein/mzdata/compare/v0.63.0...v0.63.1
[0.63.0]: https://github.com/mobiusklein/mzdata/compare/v0.62.1...v0.63.0
[0.62.1]: https://github.com/mobiusklein/mzdata/compare/v0.62.0...v0.62.1
[0.62.0]: https://github.com/mobiusklein/mzdata/compare/v0.61.0...v0.62.0
[0.61.0]: https://github.com/mobiusklein/mzdata/compare/v0.60.3...v0.61.0
[0.60.3]: https://github.com/mobiusklein/mzdata/compare/v0.60.2...v0.60.3
[0.60.2]: https://github.com/mobiusklein/mzdata/compare/v0.60.1...v0.60.2
[0.60.1]: https://github.com/mobiusklein/mzdata/compare/v0.60.0...v0.60.1
[0.60.0]: https://github.com/mobiusklein/mzdata/compare/v0.59.2...v0.60.0
[0.59.2]: https://github.com/mobiusklein/mzdata/compare/v0.59.1...v0.59.2
[0.59.1]: https://github.com/mobiusklein/mzdata/compare/v0.59.0...v0.59.1
[0.59.0]: https://github.com/mobiusklein/mzdata/compare/v0.58.2...v0.59.0
[0.58.2]: https://github.com/mobiusklein/mzdata/compare/v0.58.1...v0.58.2
[0.58.1]: https://github.com/mobiusklein/mzdata/compare/v0.58.0...v0.58.1
[0.58.0]: https://github.com/mobiusklein/mzdata/compare/v0.57.1...v0.58.0
[0.57.1]: https://github.com/mobiusklein/mzdata/compare/v0.57.0...v0.57.1
[0.57.0]: https://github.com/mobiusklein/mzdata/compare/v0.56.0...v0.57.0
[0.56.0]: https://github.com/mobiusklein/mzdata/compare/v0.55.0...v0.56.0
[0.55.0]: https://github.com/mobiusklein/mzdata/compare/v0.54.0...v0.55.0
[0.54.0]: https://github.com/mobiusklein/mzdata/compare/v0.53.0...v0.54.0
[0.53.0]: https://github.com/mobiusklein/mzdata/compare/v0.52.0...v0.53.0
[0.52.0]: https://github.com/mobiusklein/mzdata/compare/v0.51.0...v0.52.0
[0.51.0]: https://github.com/mobiusklein/mzdata/compare/v0.50.0...v0.51.0
[0.50.0]: https://github.com/mobiusklein/mzdata/compare/v0.49.0...v0.50.0
[0.49.0]: https://github.com/mobiusklein/mzdata/compare/v0.48.3...v0.49.0
[0.48.3]: https://github.com/mobiusklein/mzdata/compare/v0.48.2...v0.48.3
[0.48.2]: https://github.com/mobiusklein/mzdata/compare/v0.48.1...v0.48.2
[0.48.1]: https://github.com/mobiusklein/mzdata/compare/v0.48.0...v0.48.1
[0.48.0]: https://github.com/mobiusklein/mzdata/compare/v0.47.0...v0.48.0
[0.47.0]: https://github.com/mobiusklein/mzdata/compare/v0.46.1...v0.47.0
[0.46.1]: https://github.com/mobiusklein/mzdata/compare/v0.46.0...v0.46.1
[0.46.0]: https://github.com/mobiusklein/mzdata/compare/v0.45.0...v0.46.0
[0.45.0]: https://github.com/mobiusklein/mzdata/compare/v0.44.0...v0.45.0
[0.44.0]: https://github.com/mobiusklein/mzdata/compare/v0.43.0...v0.44.0
[0.43.0]: https://github.com/mobiusklein/mzdata/compare/v0.42.0...v0.43.0
[0.42.0]: https://github.com/mobiusklein/mzdata/compare/v0.41.0...v0.42.0
[0.41.0]: https://github.com/mobiusklein/mzdata/compare/v0.40.0...v0.41.0
[0.40.0]: https://github.com/mobiusklein/mzdata/compare/v0.39.0...v0.40.0
[0.39.0]: https://github.com/mobiusklein/mzdata/compare/v0.38.0...v0.39.0
[0.38.0]: https://github.com/mobiusklein/mzdata/compare/v0.37.0...v0.38.0
[0.37.0]: https://github.com/mobiusklein/mzdata/compare/v0.36.0...v0.37.0
[0.36.0]: https://github.com/mobiusklein/mzdata/compare/v0.35.0...v0.36.0
[0.35.0]: https://github.com/mobiusklein/mzdata/compare/v0.35.0...v0.35.0
[0.35.0]: https://github.com/mobiusklein/mzdata/compare/v0.34.0...v0.35.0
[0.34.0]: https://github.com/mobiusklein/mzdata/compare/v0.33.0...v0.34.0
[0.33.0]: https://github.com/mobiusklein/mzdata/compare/v0.32.0...v0.33.0
[0.32.0]: https://github.com/mobiusklein/mzdata/compare/v0.31.0...v0.32.0
[0.31.0]: https://github.com/mobiusklein/mzdata/compare/v0.30.0...v0.31.0
[0.30.0]: https://github.com/mobiusklein/mzdata/compare/v0.29.0...v0.30.0
[0.29.0]: https://github.com/mobiusklein/mzdata/compare/v0.28.1...v0.29.0
[0.28.1]: https://github.com/mobiusklein/mzdata/compare/v0.28.0...v0.28.1
[0.28.0]: https://github.com/mobiusklein/mzdata/compare/v0.27.0...v0.28.0
[0.27.0]: https://github.com/mobiusklein/mzdata/compare/v0.26.0...v0.27.0
[0.26.0]: https://github.com/mobiusklein/mzdata/compare/v0.25.0...v0.26.0
[0.25.0]: https://github.com/mobiusklein/mzdata/compare/v0.24.0...v0.25.0
[0.24.0]: https://github.com/mobiusklein/mzdata/compare/v0.23.0...v0.24.0
[0.23.0]: https://github.com/mobiusklein/mzdata/compare/v0.22.0...v0.23.0
[0.22.0]: https://github.com/mobiusklein/mzdata/compare/v0.21.0...v0.22.0
[0.21.0]: https://github.com/mobiusklein/mzdata/compare/v0.20.0...v0.21.0
[0.20.0]: https://github.com/mobiusklein/mzdata/compare/v0.19.0...v0.20.0
[0.19.0]: https://github.com/mobiusklein/mzdata/compare/v0.18.0...v0.19.0
[0.18.0]: https://github.com/mobiusklein/mzdata/compare/v0.17.0...v0.18.0
[0.17.0]: https://github.com/mobiusklein/mzdata/compare/v0.16.0...v0.17.0
[0.16.0]: https://github.com/mobiusklein/mzdata/compare/v0.15.0...v0.16.0
[0.15.0]: https://github.com/mobiusklein/mzdata/compare/v0.14.0...v0.15.0
[0.14.0]: https://github.com/mobiusklein/mzdata/compare/v0.13.0...v0.14.0
[0.13.0]: https://github.com/mobiusklein/mzdata/compare/v0.12.0...v0.13.0
[0.12.0]: https://github.com/mobiusklein/mzdata/compare/v0.11.0...v0.12.0
[0.11.0]: https://github.com/mobiusklein/mzdata/compare/v0.10.0...v0.11.0
[0.10.0]: https://github.com/mobiusklein/mzdata/compare/v0.9.0...v0.10.0
[0.9.0]: https://github.com/mobiusklein/mzdata/compare/v0.8.0...v0.9.0
[0.8.0]: https://github.com/mobiusklein/mzdata/compare/v0.7.0...v0.8.0
[0.7.0]: https://github.com/mobiusklein/mzdata/compare/v0.5.0...v0.7.0
[0.5.0]: https://github.com/mobiusklein/mzdata/compare/v0.1.0...v0.5.0
[0.1.0]: https://github.com/mobiusklein/mzdata/releases/tag/v0.1.0