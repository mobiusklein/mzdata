# pymzdata - Python bindings

PyO3 extension module. It is a separate workspace with its own `Cargo.lock`, so root `cargo` commands and `just test` do not cover it.

## Commands

From the repository root:

```
just maturin-dev    # debug build, installed into the active Python environment
just pytest         # debug build, then run the tests
cargo check --manifest-path crates/pymzdata/Cargo.toml
```

The tests need the `test` extra from `pyproject.toml`. They read `test/data/` at the repository root.

## Where to look

| Task | File |
|---|---|
| Module registration | `src/lib.rs` |
| `MZReader`, `IMMZReader`, `DetailLevel` | `src/reader.rs` |
| `Spectrum`, `IonMobilityFrame`, NumPy conversion | `src/spectrum.rs` |
| `Param`, precursors, isolation windows, scan events | `src/params.rs` |
| Instrument, software, sample and run metadata | `src/meta.rs` |

## Patterns

- Wrappers are Rust types named `PyX` around an `mzdata` type, exposed as `X` with `#[pyclass(name = "X", module = "pymzdata")]`.
- Every new class must also be registered with `add_class` in `src/lib.rs`.
- Readers hold `Option<...>`, where `None` means closed. Call `require_open()?` first in methods that need the reader.
- `into_frame_reader` moves the inner reader out and leaves the original closed.
- Convert Rust errors to Python exceptions: `PyIOError` for opening files, `PyRuntimeError` for closed readers and failed processing, `PyValueError` for bad arguments. Do not let a user error panic.
- Return arrays with the `numpy` crate. Pick the element type from `dtype`, as `data_array_to_pyarray` does.

## Pitfalls

- `mz_array()` and `intensity_array()` read only the raw arrays. `centroid_peaks()` and `deconvoluted_peaks()` read only those layers. Each returns `None` if its layer is absent.
- `mzdata` features are fixed in the dependency line of `Cargo.toml`. This crate's own `[features]` are empty and do not turn anything on, so do not add `cfg(feature = ...)` guards for them.
- The compression backend is `zlib-rs`, not the root default, so that wheels build without a C toolchain.
- The wheel is `abi3-py39`. Use only APIs available in the Python 3.9 stable ABI.

Prefer tests that check invariants over hard-coded numbers. `tests/test_pyteomics_parity.py` checks values against an independent reader.
