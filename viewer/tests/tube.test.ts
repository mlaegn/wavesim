import { describe, expect, it } from "vitest";
import type { PoolBreak } from "../src/pool";
import { sliceFromBuffers, type Slice } from "../src/slice";
import { blend, coverOf, profileAt, sectionOf, smoothLine, tubeAt, type Profile, type Window } from "../src/tube";

/**
 * A slice of a pool run, as `wavesim slice --pool` writes it: two frames of a straight, flat
 * surface from x = 0 to 40, eleven nodes, the second frame 0.1 m higher. Its hand-off starts at
 * slice x = 10 and walks the pool along (x, y) = (60 + 0.8 k, 20 + 0.6 k), so its heading is
 * (0.8, 0.6) everywhere.
 */
function poolSlice(breakY = 20, breakT = 5, pool = "basin-t"): Slice {
  const nodes = 11;
  const xs = Array.from({ length: nodes }, (_, i) => 4 * i);
  const frame = (z: number, speed: number): number[] => [...xs, ...xs.map(() => z), ...xs.map(() => speed)];
  const values = [...frame(0, 1), ...frame(0.1, 2)];
  const header = {
    format: "wavesim-slice",
    version: 1,
    name: "slice-tube-test",
    bed: [
      [0, -2],
      [40, -0.5],
    ],
    nodes,
    frames: "frames.f32",
    fields: ["x", "z", "speed"],
    dtype: "<f4",
    frame_count: 2,
    times: [4, 6],
    wave: {
      depth: 2,
      height: 0.5,
      g: 9.81,
      pool,
      handoff: { start: 10 },
      section: {
        break_at: 22,
        break_point: { x_m: 70, y_m: breakY, t_s: breakT },
        path_every_m: 1,
        path: Array.from({ length: 30 }, (_, k) => [60 + 0.8 * k, 20 + 0.6 * k]),
      },
    },
    ended: "landed",
  };
  return sliceFromBuffers(header, new Float32Array(values).buffer);
}

const small: Window = { from: -8, to: 8, lead: 1, points: 9 };

const row = (y: number, t: number, x = 70): PoolBreak => ({ x, y, t, depth: 1, height: 0.5, speed: 6 });

describe("a slice placed in its pool", () => {
  it("sits at its break, with the wave's heading there and the slice's own times", () => {
    const s = sectionOf(poolSlice(), "basin-t");
    expect(s).not.toBeNull();
    expect(s?.breakAt).toBe(22);
    expect([s?.breakX, s?.breakY, s?.breakT]).toEqual([70, 20, 5]);
    expect(s?.dir[0]).toBeCloseTo(0.8, 6);
    expect(s?.dir[1]).toBeCloseTo(0.6, 6);
    expect([s?.start, s?.end]).toEqual([4, 6]);
    expect(s?.speed).toBeCloseTo(Math.sqrt(9.81 * 2.5), 9);
  });

  it("is not a section of another pool, nor of no pool", () => {
    expect(sectionOf(poolSlice(), "basin-b")).toBeNull();
    const plain = poolSlice();
    delete (plain.header.wave as Record<string, unknown>).section;
    expect(sectionOf(plain)).toBeNull();
  });
});

describe("a section's surface", () => {
  it("is cut to the window around the break and measured from it, evenly along the surface", () => {
    const s = sectionOf(poolSlice()) as NonNullable<ReturnType<typeof sectionOf>>;
    const p = profileAt(s, 5, small) as Profile;
    // Nodes at 16, 20, 24, 28 are within 22 ± 8: from 16 - 22 = -6 to 28 - 22 = 6.
    expect(p.xi[0]).toBeCloseTo(-6, 5);
    expect(p.xi[8]).toBeCloseTo(6, 5);
    expect(p.xi[4]).toBeCloseTo(0, 5);
    // Half way between the frames: z 0.05, speed 1.5 of the wave's.
    expect(p.z[4]).toBeCloseTo(0.05, 6);
    expect(p.speed[4]).toBeCloseTo(1.5 / s.speed, 6);
  });

  it("is not there outside the slice's time", () => {
    const s = sectionOf(poolSlice()) as NonNullable<ReturnType<typeof sectionOf>>;
    expect(profileAt(s, 3.9, small)).toBeNull();
    expect(profileAt(s, 6.1, small)).toBeNull();
  });

  it("blends point by point", () => {
    const a: Profile = { xi: Float32Array.of(0, 1), z: Float32Array.of(0, 0), speed: Float32Array.of(0, 1) };
    const b: Profile = { xi: Float32Array.of(2, 3), z: Float32Array.of(1, 1), speed: Float32Array.of(1, 1) };
    const m = blend(a, b, 0.25);
    expect(Array.from(m.xi)).toEqual([0.5, 1.5]);
    expect(Array.from(m.z)).toEqual([0.25, 0.25]);
    expect(Array.from(m.speed)).toEqual([0.25, 1]);
  });
});

describe("the water over the tube", () => {
  it("is none on an open face and full under a lip that comes back over it", () => {
    // Up the face, over and back down in front of it: x out to 1 and back to 0.2.
    const xs = [-2, -1, 0, 0.2, 0.4, 0.6, 0.8, 1, 1.2, 1.2, 1, 0.8, 0.6, 0.4, 0.2];
    const zs = [0, 0, 0.1, 0.3, 0.5, 0.7, 0.9, 1, 1, 0.9, 0.85, 0.8, 0.75, 0.7, 0.65];
    const profile: Profile = { xi: Float32Array.from(xs), z: Float32Array.from(zs), speed: new Float32Array(xs.length) };
    const cover = coverOf(profile, 0.4);
    expect(cover[0]).toBe(0);
    expect(cover[1]).toBe(0);
    // The face at x = 0.2, z = 0.3 has the lip 0.35 m above it.
    expect(cover[3]).toBeCloseTo(0.35 / 0.4, 5);
    // The top of the lip has nothing above it.
    expect(cover[7]).toBe(0);
  });
});

describe("the break line under the tube", () => {
  it("is smoothed to a straight line where it steps by a cell", () => {
    const line = [0, 1, 2, 3, 4, 5, 6].map((k) => row(k, 10 + 0.1 * k + (k % 2 ? 0.03 : 0), 50 + k + (k % 2 ? 0.5 : 0)));
    // Steps of 1.5 and 0.5 m, 0.13 and 0.07 s, become steps of about 1 m and 0.1 s.
    const smooth = smoothLine(line, 2.5);
    for (let k = 2; k < 4; k++) {
      const [a, b] = [smooth[k] as PoolBreak, smooth[k + 1] as PoolBreak];
      expect(Math.abs(b.x - a.x - 1)).toBeLessThan(0.15);
      expect(Math.abs(b.t - a.t - 0.1)).toBeLessThan(0.01);
    }
  });

  it("is not smoothed across a gap", () => {
    const line = [row(0, 1, 10), row(1, 1, 10), row(5, 9, 90), row(6, 9, 90)];
    const smooth = smoothLine(line, 10);
    expect(smooth.map((p) => p.x)).toEqual([10, 10, 90, 90]);
  });
});

describe("the tube along the break line", () => {
  it("shows each row at the same moment of its own break, from just before it", () => {
    const s = sectionOf(poolSlice(20, 5)) as NonNullable<ReturnType<typeof sectionOf>>;
    // Rows breaking at 5, 5.5 and 7 s; at t = 5.5 the last is 1.5 s off, more than the lead.
    const rows = tubeAt([s], [row(20, 5), row(21, 5.5), row(22, 7)], 5.5, small);
    expect(rows[0]?.profile.z[4]).toBeCloseTo(0.075, 6);
    expect(rows[1]?.profile.z[4]).toBeCloseTo(0.05, 6);
    expect(rows[2]).toBeNull();
    expect(rows[0]?.dir[0]).toBeCloseTo(0.8, 6);
  });

  it("blends the two sections either side by how far the row is between them", () => {
    const a = sectionOf(poolSlice(20, 5)) as NonNullable<ReturnType<typeof sectionOf>>;
    const b = sectionOf(poolSlice(40, 5)) as NonNullable<ReturnType<typeof sectionOf>>;
    // Shift b's surface up by 0.4 m so the blend shows.
    const bz = b.slice.field(0, 1);
    bz.fill(0.4);
    b.slice.field(1, 1).fill(0.5);
    const [r] = tubeAt([b, a], [row(25, 5)], 5, small);
    // A quarter of the way from a (z 0.05 at its break) to b (0.45).
    expect(r?.profile.z[4]).toBeCloseTo(0.05 + 0.25 * 0.4, 5);
  });
});
