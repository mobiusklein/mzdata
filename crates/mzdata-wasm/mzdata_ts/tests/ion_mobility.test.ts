import { beforeAll, expect, test } from "vitest";
import { IMMZReader, MZReader } from "../src/index";
import { loadBytes } from "./data";

let diaPASEF: Uint8Array;

beforeAll(async () => {
  diaPASEF = await loadBytes("diaPASEF.mzML");
});

test("detects an ion mobility dimension", async () => {
  const reader = await MZReader.fromByteArray(diaPASEF);
  expect(reader.length).toBe(9);
  expect(await reader.hasIonMobility()).toBe(true);
  expect(await reader.asIonMobilityReader()).toBeInstanceOf(IMMZReader);
});

test("does not open a file without ion mobility as frames", async () => {
  const bytes = await loadBytes("small.mzML");
  const reader = await MZReader.fromByteArray(bytes);
  expect(await reader.hasIonMobility()).toBe(false);
  expect(await reader.asIonMobilityReader()).toBeNull();
  await expect(IMMZReader.fromByteArray(bytes)).rejects.toThrow("No ion mobility data detected");
});

test("reads a frame split by ion mobility", async () => {
  const { reader } = await IMMZReader.fromByteArray(diaPASEF);
  expect(reader.length).toBe(9);

  const frame = (await reader.get_frame_by_index(1))!;
  expect(frame.id).toBe("merged=1 frame=2 scanStart=1 scanEnd=648");
  expect(frame.msLevel).toBe(2);
  // The file gives the time in seconds. `startTime` is always in minutes.
  expect(frame.startTime).toBeCloseTo(3866.398298894222 / 60, 6);
  expect(frame.precursor!.ions[0].mz).toBe(813);

  const bins = frame.rawArrays() as { "m/z array": Float64Array; "ion mobility": number }[];
  expect(bins).toHaveLength(562);
  expect(bins.reduce((n, bin) => n + bin["m/z array"].length, 0)).toBe(8377);
  const mobility = bins.map((bin) => bin["ion mobility"]);
  expect(Math.min(...mobility)).toBeCloseTo(0.9184670212375267, 9);
  expect(Math.max(...mobility)).toBeCloseTo(1.6010956012790702, 9);
});

test("converts a spectrum to a frame and extracts features", async () => {
  const reader = await MZReader.fromByteArray(diaPASEF);
  const spectrum = (await reader.at(1))!;
  expect(spectrum.hasIonMobilityDimension()).toBe(true);

  const frame = spectrum.asIonMobilityFrame();
  expect(frame.id).toBe(spectrum.id);
  frame.extractFeatures(3, 0.1);
  const features = frame.features()!;
  expect(features.length).toBeGreaterThan(0);
  for (const feature of features) {
    expect(feature.length).toBeGreaterThanOrEqual(3);
    expect(feature.endTime!).toBeGreaterThan(feature.startTime!);
  }
});
