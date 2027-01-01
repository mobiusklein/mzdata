import { beforeAll, expect, test } from "vitest";
import { MZReader, Spectrum, writeMGF, writeMzML } from "../src/index";
import { loadBytes } from "./data";

let reader: MZReader;
let spectra: Spectrum[];

const peaks = (spectrum: Spectrum) => spectrum.toArray().map((p) => [p.mz, p.intensity]);
const reopen = (text: string) => MZReader.fromByteArray(new TextEncoder().encode(text));

beforeAll(async () => {
  reader = await MZReader.fromByteArray(await loadBytes("small.mzML"));
  spectra = [(await reader.at(2))!, (await reader.at(3))!];
});

test("writeMzML output can be read back", async () => {
  const copy = await reopen(writeMzML(spectra, reader));
  expect(copy.fileFormat()).toBe("MzML");
  expect(copy.length).toBe(2);
  for (const [i, original] of spectra.entries()) {
    const spectrum = (await copy.at(i))!;
    expect(spectrum.id).toBe(original.id);
    expect(spectrum.startTime).toBeCloseTo(original.startTime, 9);
    expect(spectrum.precursor!.ions[0].mz).toBe(original.precursor!.ions[0].mz);
    expect(peaks(spectrum)).toEqual(peaks(original));
  }
});

test("writeMGF output can be read back", async () => {
  const copy = await reopen(writeMGF(spectra));
  expect(copy.fileFormat()).toBe("MGF");
  expect(copy.length).toBe(2);
  for (const [i, original] of spectra.entries()) {
    const spectrum = (await copy.at(i))!;
    expect(spectrum.length).toBe(original.length);
    expect(spectrum.precursor!.ions[0].mz).toBeCloseTo(original.precursor!.ions[0].mz, 6);
    expect(spectrum.basePeak().mz).toBeCloseTo(original.basePeak().mz, 6);
  }
});

test("writing leaves the spectra usable", () => {
  writeMGF(spectra);
  writeMzML(spectra, reader);
  expect(spectra[0].length).toBe(485);
});
