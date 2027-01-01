/** Instantiate a WebAssembly module from the base64 `data:` URL that `vite-plugin-wasm` embeds under Vitest. */
export default async function initWasm(imports, url) {
  const bytes = Buffer.from(url.slice(url.indexOf(",") + 1), "base64");
  const { instance } = await WebAssembly.instantiate(bytes, imports);
  return instance.exports;
}
