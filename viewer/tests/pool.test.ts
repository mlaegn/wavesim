import { describe, expect, it } from "vitest";
import { openPool, parsePool, peelShare, riderAt, type PoolRide } from "../src/pool";
import { runFromBuffers } from "../src/run";

const broke = (x: number, y: number, t: number, speed: number | null) => ({
  x_m: x,
  y_m: y,
  t_s: t,
  depth_m: 0.5,
  height_m: 1.2,
  peel_speed_ms: speed,
});

/** Half a pool of 2 x 4 cells of 2 m, over two frames; its wave breaks on three of the four rows. */
function half(over: Record<string, unknown> = {}, mirrored = true) {
  const buf = (values: number[]) => new Float32Array(values).buffer as ArrayBuffer;
  const header = {
    format: "wavesim-run",
    version: 1,
    name: "t",
    nx: 2,
    ny: 4,
    dx: 2,
    dy: 2,
    bed: "bed.f32",
    frames: "frames.f32",
    fields: ["eta", "breaking"],
    dtype: "f32-le",
    frame_count: 2,
    times: [0, 1],
    frame: { crs: "local", origin_easting: 0, origin_northing: 0, x_bearing_deg: 0 },
    waves: { pool_spec: { mirrored } },
    pool: {
      break_line: [broke(1, 1, 10, 8), broke(2, 3, 10.5, 8), broke(3, 5, 11.5, 12), null],
      rides: [{ from_m: [1, 1], to_m: [2, 3], length_m: 40, duration_s: 5, height_m: 1.1 }],
      riders: 1,
      energy_j: 3.6e6,
      reset_s: null,
      waves_per_hour: null,
      settings: { max_speed_ms: 10, min_ride_m: 30 },
      ...over,
    },
  };
  // Each value says its frame, field and cell.
  const frames = Array.from({ length: 32 }, (_, n) => n / 64);
  return runFromBuffers(header, buf([-8, -7, -6, -5, -4, -3, -2, -1]), buf(frames));
}

describe("the pool block", () => {
  it("is read with the break line under each ride", () => {
    const pool = parsePool(half());
    expect(pool?.breakLine.map((p) => p.y)).toEqual([1, 3, 5]);
    expect(pool?.rides[0]?.line.map((p) => p.t)).toEqual([10, 10.5]);
    expect(pool?.mirrored).toBe(true);
    expect(pool?.resetS).toBeNull();
  });

  it("is missing from any other run, and refused when it lacks a number", () => {
    const run = half();
    expect(parsePool(Object.assign(run, { header: { ...run.header, pool: null } }))).toBeNull();
    expect(() => parsePool(half({ riders: "one" }))).toThrow(/riders/);
  });

  it("puts a ride that goes towards -y in the order it is ridden", () => {
    const back = { from_m: [2, 3], to_m: [1, 1], length_m: 40, duration_s: 5, height_m: 1 };
    expect(parsePool(half({ rides: [back] }))?.rides[0]?.line.map((p) => p.y)).toEqual([3, 1]);
  });
});

describe("half a pool", () => {
  it("is shown whole: its mirror image below it, in every field of every frame", () => {
    const one = half();
    const { run } = openPool(one);
    expect([run.header.nx, run.header.ny]).toEqual([2, 8]);
    expect(Array.from(run.bed)).toEqual([-2, -1, -4, -3, -6, -5, -8, -7, -8, -7, -6, -5, -4, -3, -2, -1]);
    for (const [name, k] of [["eta", 0], ["eta", 1], ["breaking", 1]] as const) {
      const [from, to] = [one.field(name, k), run.field(name, k)];
      expect(Array.from(to.subarray(8))).toEqual(Array.from(from));
      for (let j = 0; j < 4; j++) expect(to[(3 - j) * 2 + 1]).toBe(from[j * 2 + 1]);
    }
  });

  it("gives a ride each way, twice the surfers and twice the energy", () => {
    const { pool } = openPool(half());
    expect(pool?.breakLine.map((p) => p.y)).toEqual([3, 5, 7, 9, 11, 13]);
    expect(pool?.breakLine.map((p) => p.speed)).toEqual([-12, -8, -8, 8, 8, 12]);
    expect(pool?.rides.map((r) => [r.from, r.to])).toEqual([
      [[1, 9], [2, 11]],
      [[1, 7], [2, 5]],
    ]);
    expect(pool?.rides[1]?.line.map((p) => p.y)).toEqual([7, 5]);
    expect([pool?.riders, pool?.energyJ]).toEqual([2, 7.2e6]);
  });

  it("is left alone when it is a whole pool", () => {
    const one = half({}, false);
    const { run, pool } = openPool(one);
    expect(run).toBe(one);
    expect(pool?.riders).toBe(1);
  });
});

describe("a front that moves its own width between frames", () => {
  it("is at full strength somewhere at every moment", () => {
    const run = half();
    // Broken in the first cell in one frame, in the last in the next.
    run.field("breaking", 0).set([1, 0, 0, 0, 0, 0, 0, 0]);
    run.field("breaking", 1).set([0, 0, 0, 0, 0, 0, 0, 1]);
    const out = new Float32Array(8);
    const ends = (t: number) => {
      run.sampleBreakingInto(t, out);
      return [out[0], out[7]];
    };
    expect(ends(-1)).toEqual([1, 0]);
    expect(ends(0)).toEqual([1, 0]);
    expect(ends(0.25)).toEqual([1, 0.5]);
    expect(ends(0.5)).toEqual([1, 1]);
    expect(ends(0.75)).toEqual([0.5, 1]);
    expect(ends(1)).toEqual([0, 1]);
    expect(ends(9)).toEqual([0, 1]);
  });
});

describe("a surfer", () => {
  it("waits at the start, moves with the break, and stays at the end", () => {
    const ride = parsePool(half())?.rides[0] as PoolRide;
    expect(riderAt(ride, 0)).toEqual([1, 1]);
    expect(riderAt(ride, 10.25)).toEqual([1.5, 2]);
    expect(riderAt(ride, 99)).toEqual([2, 3]);
  });
});

describe("peel speed", () => {
  it("runs from 0 at 4 m/s to 1 at the fastest that can be ridden, either way along", () => {
    expect(peelShare(3, 10)).toBe(0);
    expect(peelShare(7, 10)).toBe(0.5);
    expect(peelShare(-7, 10)).toBe(0.5);
    expect(peelShare(10, 10)).toBe(1);
  });

  it("has no place on the scale beyond that, or where the wave breaks all at once", () => {
    expect(peelShare(10.1, 10)).toBeNull();
    expect(peelShare(null, 10)).toBeNull();
  });
});
