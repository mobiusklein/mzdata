# mzdata-bindata - binary data arrays

Public path in the root crate: `mzdata::spectrum::bindata`. Depends only on `mzdata-param` within the workspace.

## Where to look

| Task | File |
|---|---|
| `DataArray`: storage, compression, decompression | `src/array.rs` |
| `ArrayType`, `BinaryDataArrayType`, `BinaryCompressionType`, codecs | `src/encodings.rs` |
| `BinaryArrayMap`, `BinaryArrayMap3D`, sorting, stacking | `src/map.rs` |
| Typed views (`to_f64`, `coerce`, `convert`) | `src/traits.rs` |
| Peak and feature types to and from arrays | `src/conversion.rs` |

The crate docs in `src/lib.rs` describe each compression method.

## Storage states

`DataArray` holds bytes plus `compression`, which says how to read them:

- `Decoded` - native values as bytes, ready to use. This is the default.
- `NoCompression` - **still base64 encoded**, just not compressed. It is not the same as `Decoded`.
- Anything else - compressed, then base64 encoded.

`decode()` borrows when the data are `Decoded` and otherwise allocates a fresh buffer on every call. Call `decode_and_store()`, or
`BinaryArrayMap::decode_all_arrays()`, before repeated access.

## Invariants

- `coerce::<T>()` reinterprets bytes and requires `T` to match `dtype`. `convert` and the `to_*` methods cast values and copy when the types differ.
- `store_as` changes `dtype` and leaves the array decoded. Narrowing loses precision.
- Bytes are little endian. Big endian targets have separate `cfg(target_endian = "big")` branches; `BinaryCompressionType::is_endian_aware` says which codecs handle byte order themselves.
- `mzs()` returns f64, `intensities()` f32 and `charges()` i32. Arrays stored as another type are cast into a copy on each call, so build arrays with these types. `mzs_mut` and `intensities_mut` decode the array and change its stored `dtype` to match.
- Numpress linear works only on f64 data and needs sorted values. `NumpressLinear` encoding panics for other types.
- `BinaryArrayMap3D` keeps `ParamList`s in separate storage (`params_of`), because each array is split across ion mobility bins. `stack` and `unstack` move them.

## Conversion traits

- `BuildArrayMapFrom` (peaks to arrays) and `BuildFromArrayMap` (arrays to peaks) are inverses. Implement both for a custom peak type and add a round-trip test.
- Implement `arrays_required()`. Its default is `None`, which makes `has_arrays_for` return `Unknown`.
- `from_arrays` panics on missing arrays. Prefer `try_from_arrays`.
- The `*3D` traits are for ion mobility features. The default `as_arrays_3d` goes through a flat map and copies everything.
- `DeconvolutedPeak` stores neutral mass, but its arrays hold m/z and charge.

## Adding a compression method

1. Add the variant to `BinaryCompressionType`, and to `COMPRESSION_METHODS`, `accession`, `from_accession` and `is_endian_aware`.
2. Handle it in `DataArray::decode` and `DataArray::try_encode_bytestring`, behind the right feature.
3. Handle its accession in `SpectrumBuilding::fill_binary_data_array` (`src/io/mzml/reader.rs` in the root crate), then check the mzML and mzMLb writers.

## Features

`zstd`, `numpress`, `mzsignal` and `rayon` are optional. Unsupported codecs return `ArrayRetrievalError::DecompressionError`.
`just test` enables `numpress` but not `zstd`, so run with `zstd` after changing those codecs:

```
cargo nextest run -p mzdata-bindata --features zstd,numpress
```
