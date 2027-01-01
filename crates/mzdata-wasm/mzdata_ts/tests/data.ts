import { readFile } from "node:fs/promises";

/** The reference data shared with the Rust and Python test suites, `test/data` in the repository root. */
const DATA_DIR = new URL("../../../../test/data/", import.meta.url);

/** Read a reference file into a buffer that holds that file and nothing else. */
export async function loadBytes(name: string): Promise<Uint8Array> {
  return new Uint8Array(await readFile(new URL(name, DATA_DIR)));
}
