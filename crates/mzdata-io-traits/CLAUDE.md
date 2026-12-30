# mzdata-io-traits - reader and writer traits, grouping iterators

Public paths in the root crate: `mzdata::io`, `mzdata::prelude`, and `mzdata::spectrum` for the grouping iterators. Has no file formats.

## Where to look

| Task | File |
|---|---|
| Spectrum traits, `MemorySpectrumSource`, `StreamingSpectrumIterator` | `src/traits/spectrum.rs` |
| Ion mobility frame traits, `Generic3DIonMobilityFrameSource` | `src/traits/frame.rs` |
| `ChromatogramSource` | `src/traits/chromatogram.rs` |
| `SpectrumWriter` for `Sender` and `SyncSender` | `src/traits/channel.rs` |
| `DetailLevelGuard`, `ResetGuard`, `ReinterpretPeakTypesError` | `src/traits/util.rs` |
| Precursor and product grouping, sync and async | `src/group.rs` |
| MS^e grouping | `src/group/mse_iter.rs` |
| `DetailLevel`, `PreBufferedStream`, `ConcurrentLoader`, checksums | `src/utils.rs` |
| `RestartableGzDecoder` | `src/compression.rs` |

## This crate or the root crate?

- Code that needs only the traits and the data model can go here. Anything that needs a concrete reader, or `mzsignal`, goes in the root crate.
- `groups()` and `into_groups()` return the grouping iterators by value, so the iterators cannot be separated from the traits.
- Implementing one of these traits for a type from another library, such as a standard library channel, must be done here because of the orphan rule.
- The root crate lists its re-exports by name. Add new public items to `src/io/traits.rs`, `src/io/mod.rs`, `src/spectrum/group.rs` or `src/prelude.rs` as needed.

## Pitfalls

- The root crate must forward its features here. `serde` adds methods to `MZFileReader`, and `async` adds `AsyncMZFileReader`.
- Do not add `mzdata` as a dev-dependency. Its readers would implement a second copy of these traits. Tests that need a reader go in the matching module of the root crate.
- Test data is at `../../test/data/`, relative to this crate.
