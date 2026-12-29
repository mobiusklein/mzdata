# mzdata-wasm - WebAssembly and TypeScript bindings

A separate workspace with its own `Cargo.lock`, so root `cargo` commands and `just test` do not cover it. There are no automated tests here.

## Commands

From this directory, in this order, because the TypeScript package depends on the generated `pkg/`:

```
just wasm-dev    # debug build into pkg/ (just wasm for release)
just lib         # npm install and build mzdata_ts/
```

## Where to look

| Task | File |
|---|---|
| Exported data types (`WebSpectrum`, `WebParam`, ...) | `src/binds.rs` |
| Readers | `src/mem_reader.rs` |
| `WebIO`: async reads and seeks over `Blob`, `File` and buffers | `src/blobio.rs` |
| MGF and mzML text output | `src/mem_writer.rs` |
| TypeScript wrappers and public exports | `mzdata_ts/src/` |

`pkg/` and `mzdata_ts/dist/` are build output. Do not edit them.

## Patterns

- `mem_reader.rs` has two families. `MemWebMZReader` and `MemWebIMMZReader` are synchronous over an in-memory buffer. `WebMZReader` and `WebIMMZReader` are asynchronous over `WebIO`, and are the ones the TypeScript package wraps.
- `src/lib.rs` re-exports the `Mem*` types to Rust under the names `WebMZReader` and `WebIMMZReader`. In JavaScript those names mean the asynchronous types.
- An exported item may need three edits: the Rust binding, the wrapper in `mzdata_ts/src/`, and the export list in `mzdata_ts/src/index.ts`.
- Return `Result<_, JsError>` for failures the caller can handle.
- wasm-bindgen moves a value passed by value, which leaves the JavaScript object unusable. The TypeScript writers call `copy()` on each spectrum first for this reason.

## Limits

- Only mzML and MGF can be opened. The `imzml` feature is on, but imzML needs a file path.
- `mzdata` is used with `async_partial`, not `async`, because `tokio` file system access is unavailable in the browser.
- Thermo and Bruker support cannot be enabled here, since they need native dependencies.
