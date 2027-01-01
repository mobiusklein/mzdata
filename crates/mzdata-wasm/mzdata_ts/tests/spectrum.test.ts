import { beforeAll, describe, expect, test } from "vitest";
import { MZReader, SignalContinuity, Spectrum, Tolerance } from "../src/index";
import { loadBytes } from "./data";

// Expected values come from the cvParams and binary arrays in `small.mzML`.
let ms1: Spectrum;
let ms2: Spectrum;

beforeAll(async () => {
  const reader = await MZReader.fromByteArray(await loadBytes("small.mzML"));
  ms1 = (await reader.at(0))!;
  ms2 = (await reader.at(2))!;
});

describe("a profile MS1 spectrum", () => {
  test("describes the scan", () => {
    expect(ms1.msLevel).toBe(1);
    expect(ms1.isProfile).toBe(true);
    expect(ms1.signalContinuity).toBe(SignalContinuity.Profile);
    expect(ms1.startTime).toBeCloseTo(0.004935, 9);
    expect(ms1.precursor).toBeUndefined();

    const [event] = ms1.scanEvents;
    expect(event.filterString()).toBe("FTMS + p ESI Full ms [200.00-2000.00]");
    expect(event.injectionTime).toBeCloseTo(68.227485656738, 4);
    expect(event.scanWindows.map((w) => [w.lowerBound, w.upperBound])).toEqual([[200, 2000]]);
  });

  test("exposes its arrays", () => {
    const arrays = ms1.rawArrays() as Record<string, Float64Array>;
    expect(Object.keys(arrays).sort()).toEqual(["intensity array", "m/z array"]);
    expect(arrays["m/z array"]).toBeInstanceOf(Float64Array);
    expect(arrays["intensity array"]).toBeInstanceOf(Float64Array);
    expect(arrays["m/z array"].length).toBe(19913);
    expect(arrays["intensity array"].length).toBe(19913);
    expect(arrays["m/z array"][0]).toBe(200.00018816645024);
  });

  test("picks peaks on a copy without changing the original", () => {
    const copy = ms1.copy();
    copy.pickPeaks(1.0);
    expect(copy.centroidPeaks()!.length).toBeGreaterThan(0);
    expect(ms1.centroidPeaks()).toBeUndefined();
  });
});

describe("a centroid MS2 spectrum", () => {
  test("describes the scan", () => {
    expect(ms2.msLevel).toBe(2);
    expect(ms2.isProfile).toBe(false);
    expect(ms2.signalContinuity).toBe(SignalContinuity.Centroid);
  });

  test("describes the precursor", () => {
    const precursor = ms2.precursor!;
    expect(precursor.ions).toHaveLength(1);
    expect(precursor.ions[0].mz).toBeCloseTo(810.789428710938, 9);
    expect(precursor.ions[0].charge).toBeUndefined();
    expect(precursor.isolationWindow.lowerBound).toBeCloseTo(809.7894, 3);
    expect(precursor.isolationWindow.upperBound).toBeCloseTo(811.7894, 3);
    expect(precursor.isolationWindow.contains(810.789)).toBe(true);
    expect(precursor.isolationWindow.contains(900)).toBe(false);
    expect(precursor.activation.method).toBe("collision-induced dissociation");
    expect(precursor.activation.energy).toBe(35);
  });

  test("exposes its peaks", () => {
    expect(ms2.length).toBe(485);
    expect(ms2.toArray()).toHaveLength(485);
    expect(ms2.centroidPeaks()).toHaveLength(485);
    expect(ms2.deconvolutedPeaks()).toBeUndefined();
    expect(ms2.at(0)!.mz).toBe(231.3888397216797);
    expect(ms2.at(485)).toBeUndefined();
    expect(ms2.basePeak().mz).toBe(736.6370849609375);
    expect(ms2.basePeak().intensity).toBe(161140.859375);
    expect(ms2.tic() / 586278.85336).toBeCloseTo(1, 5);
  });

  test("searches its peaks", () => {
    const tolerance = Tolerance.ppm(10);
    expect(ms2.hasPeak(736.637, tolerance)!.intensity).toBe(161140.859375);
    expect(ms2.hasPeak(100, tolerance)).toBeUndefined();
    expect(ms2.allPeaksFor(736.637, tolerance)).toHaveLength(1);

    const expected = ms2.toArray().filter((p) => p.mz >= 700 && p.mz <= 750);
    expect(ms2.between(700, 750).map((p) => p.mz)).toEqual(expected.map((p) => p.mz));
  });

  test("finds a param by accession", () => {
    const param = ms2.params().find((p) => p.id === "MS:1000505")!;
    expect(param.name).toBe("base peak intensity");
    expect(param.value).toBeCloseTo(161140.859375, 3);
  });

  test("survives a JSON round trip", () => {
    const copy = Spectrum.fromJSON(ms2.toJSON());
    expect(copy.id).toBe(ms2.id);
    expect(copy.toArray().map((p) => [p.mz, p.intensity])).toEqual(
      ms2.toArray().map((p) => [p.mz, p.intensity]),
    );
  });
});

describe("Tolerance", () => {
  test.each([
    ["10ppm", 10],
    ["0.02Da", 0.02],
  ])("parses %s", (text, value) => {
    expect(Tolerance.parse(text).tol()).toBe(value);
  });

  test("rejects malformed text", () => {
    expect(() => Tolerance.parse("wide")).toThrow();
  });
});
