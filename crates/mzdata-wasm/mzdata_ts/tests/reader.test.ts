import { beforeAll, describe, expect, test } from "vitest";
import { MZReader, wasm } from "../src/index";
import { loadBytes } from "./data";

const scanId = (scan: number) => `controllerType=0 controllerNumber=1 scan=${scan}`;

let mzml: Uint8Array;
let mgf: Uint8Array;

beforeAll(async () => {
  [mzml, mgf] = await Promise.all([loadBytes("small.mzML"), loadBytes("small.mgf")]);
});

describe("opening a file", () => {
  test.each([
    ["fromByteArray", () => MZReader.fromByteArray(mzml)],
    ["fromBuffer", () => MZReader.fromBuffer(mzml.buffer)],
    ["fromBlob", () => MZReader.fromBlob(new Blob([mzml]))],
    ["fromFile", () => MZReader.fromFile(new File([mzml], "small.mzML"))],
  ])("%s reads mzML", async (_name, open) => {
    const reader = await open();
    expect(reader.fileFormat()).toBe("MzML");
    expect(reader.length).toBe(48);
    expect((await reader.at(0))?.id).toBe(scanId(1));
  });

  test("fromByteArray respects the bounds of a view into a larger buffer", async () => {
    const padded = new Uint8Array(mgf.length + 64);
    padded.set(mgf, 32);
    const reader = await MZReader.fromByteArray(padded.subarray(32, 32 + mgf.length));
    expect(reader.length).toBe(35);
  });

  test("rejects data in an unknown format", async () => {
    const bytes = new TextEncoder().encode("this is not a mass spectrometry data file");
    await expect(MZReader.fromByteArray(bytes)).rejects.toThrow();
  });
});

describe("random access", () => {
  let reader: MZReader;

  beforeAll(async () => {
    reader = await MZReader.fromByteArray(mzml);
  });

  test("by index", async () => {
    const spectrum = await reader.getSpectrumByIndex(47);
    expect(spectrum?.index).toBe(47);
    expect(spectrum?.id).toBe(scanId(48));
  });

  test("by id", async () => {
    const spectrum = await reader.getSpectrumById(scanId(3));
    expect(spectrum?.index).toBe(2);
  });

  test("by time", async () => {
    const spectrum = await reader.getSpectrumByTime(0.487236666667);
    expect(spectrum?.index).toBe(47);
  });

  test("returns undefined for a spectrum that does not exist", async () => {
    expect(await reader.getSpectrumByIndex(48)).toBeUndefined();
    expect(await reader.getSpectrumById("missing")).toBeUndefined();
  });
});

test("iterates over every spectrum in order", async () => {
  const reader = await MZReader.fromByteArray(mzml);
  const indices: number[] = [];
  const levels: Record<number, number> = {};
  for await (const spectrum of reader) {
    indices.push(spectrum!.index);
    levels[spectrum!.msLevel] = (levels[spectrum!.msLevel] ?? 0) + 1;
  }
  expect(indices).toEqual(Array.from({ length: 48 }, (_, i) => i));
  expect(levels).toEqual({ 1: 14, 2: 34 });
});

test("setDataLoading(false) skips the peak data", async () => {
  const reader = (await MZReader.fromByteArray(mzml)).setDataLoading(false);
  const spectrum = await reader.at(0);
  expect(spectrum?.id).toBe(scanId(1));
  expect(spectrum?.length).toBe(0);

  reader.setDataLoading(true);
  expect((await reader.at(0))?.length).toBe(19913);
});

test("setPeakPicking(true) centroids profile spectra", async () => {
  const reader = (await MZReader.fromByteArray(mzml)).setPeakPicking(true);
  const spectrum = (await reader.at(0))!;
  expect(spectrum.isProfile).toBe(false);
  expect(spectrum.centroidPeaks()!.length).toBeGreaterThan(0);
  expect(spectrum.basePeak().mz).toBeCloseTo(810.415, 2);
});

test("reads MGF", async () => {
  const reader = await MZReader.fromByteArray(mgf);
  expect(reader.fileFormat()).toBe("MGF");
  expect(reader.length).toBe(35);

  const first = (await reader.at(0))!;
  expect(first.id).toBe("small.3.3.");
  expect(first.msLevel).toBe(2);
  expect(first.length).toBe(485);
  expect(first.startTime).toBeCloseTo(0.6731 / 60, 6);
  expect(first.precursor!.ions[0].mz).toBeCloseTo(810.789428710938, 9);
  expect(first.basePeak().mz).toBeCloseTo(736.637085, 6);

  const last = (await reader.at(34))!;
  expect(last.id).toBe("charge before pepmass");
  expect(last.length).toBe(6);
});

test("reads an MGF precursor whose charge comes before its m/z", async () => {
  const reader = await MZReader.fromByteArray(mgf);
  const spectrum = (await reader.getSpectrumById("charge before pepmass"))!;
  const [ion] = spectrum.precursor!.ions;
  expect(ion.mz).toBeCloseTo(475.137295, 6);
  expect(ion.charge).toBe(2);
});

describe("the synchronous in-memory reader", () => {
  test("matches the asynchronous reader", async () => {
    const sync = wasm.MemWebMZReader.from_buffer(mzml);
    const async_ = await MZReader.fromByteArray(mzml);
    expect(sync.length).toBe(async_.length);
    for (const i of [0, 2, 47]) {
      const a = sync.get_spectrum_by_index(i)!;
      const b = (await async_.at(i))!;
      expect(a.id).toBe(b.id);
      expect(a.startTime).toBe(b.startTime);
      expect(a.rawArrays()).toEqual(b.rawArrays());
    }
  });

  test("groups a precursor with its products", () => {
    // The first two spectra are both MS1, so the first group has no products.
    const sync = wasm.MemWebMZReader.from_buffer(mzml);
    const group = sync.group_at(1) as { precursor: wasm.Spectrum; products: wasm.Spectrum[] };
    expect(group.precursor.msLevel).toBe(1);
    expect(group.products).toHaveLength(5);
    for (const product of group.products) {
      expect(product.msLevel).toBe(2);
      expect(product.precursor!.precursorScanID).toBe(group.precursor.id);
    }
  });
});
