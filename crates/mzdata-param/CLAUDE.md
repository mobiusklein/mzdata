# mzdata-param - controlled vocabulary parameters

Public path in the root crate: `mzdata::params`. The base of the workspace: it depends on no other workspace crate, and every other one uses it.
The crate docs in `src/lib.rs` have worked examples.

## Where to look

| Task | File |
|---|---|
| `ParamLike`, `ParamDescribed`, `ParamDescribedRead`, exported macros | `src/lib.rs` |
| `Param`, `ParamBuilder` / `ParamCow` | `src/param.rs` / `src/param_cow.rs` |
| `Value` and `ParamValue` / `ValueRef` | `src/value.rs` / `src/value_ref.rs` |
| `CURIE`, `ControlledVocabulary` | `src/curie_.rs` |
| `Unit` | `src/units.rs` |
| `MSVocabulary`, term hierarchy lookups | `src/cv.rs` (feature `cv`) |

## Conventions

- Look terms up with `curie!(MS:1000016)` and `get_param_by_curie`, not by name. `curie!` also works in `match` patterns.
- Comparing a `CURIE` with a param checks identity only. Comparing two params also checks name, value and unit.
- Use `ParamCow` for `const` terms and borrowed data, `Param` for owned data. Write generic code against `ParamLike` and `ParamValue`.
- `ParamValue` conversions such as `to_f64` coerce on demand and return a `Result`.
- `impl_param_described!` needs a field `params: ParamList`. `impl_param_described_deferred!` needs `params: Option<Box<ParamList>>`.
- `find_param_method!` generates typed accessors on types that implement `ParamDescribed`.

## Pitfalls

- Owned and borrowed types come in pairs. A change to `Value` or `Param` usually needs the same change in `ValueRef` or `ParamCow`.
- `ControlledVocabulary::prefix` and `as_bytes` panic on `Unknown`.
- `ControlledVocabulary::IMS` exists only with feature `imzml`, so gate match arms that name it.
- To add a unit, add a row to `units![...]`. Accession and name are each given twice, as a string and as a byte string, and must agree.
- `src/ms.dat` is generated; see "Generated code" in the root `CLAUDE.md`. Its format depends on `MSTerm`, `VocabularyData` and `bincode`, so run `just update-cv-build` after changing those types.
- `cv` provides `MSVocabulary`. The embedded snapshot also needs `static_data`, which itself enables `cv`. The root `cv` feature turns on both.
