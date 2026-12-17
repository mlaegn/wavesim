import { describe, expect, it } from "vitest";
import type { PoolBreak } from "../src/pool";
import { sliceFromBuffers, type Slice } from "../src/slice";
import { blend, coverOf, profileAt, sectionOf, smoothLine, tubeAt, type Profile, type Window } from "../src/tube";

/** A profile of these points, all kept, no foam. */
const profileOf = (xi: number[], z: number[], speed: number[] = xi.map(() => 0)): Profile => ({
  xi: Float32Array.from(xi),
  z: Float32Array.from(z),
  speed: Float32Array.from(speed),
  keep: new Float32Array(xi.length).fill(1),
  foam: new Float32Array(xi.length),
});

/**
 * A slice of a pool run, as `wavesim slice --pool` writes it: two frames of a straight, flat
 * surface from x = 0 to 40, eleven nodes, the second frame 0.1 m higher, with its crest at the
 * last node, past the break, so the window stays on the break. Its hand-off starts at slice x = 10
 * and walks the pool along (x, y) = (60 + 0.8 k, 20 + 0.6 k), so its heading is (0.8, 0.6)
 * everywhere.
 */
function poolSlice(breakY = 20, breakT = 5, pool = "basin-t"): Slice {
  const nodes = 11;
  const xs = Array.from({ length: nodes }, (_, i) => 4 * i);
  const frame = (z: number, speed: number): number[] => [
    ...xs,
    ...xs.map((_, i) => (i === nodes - 1 ? z + 0.5 : z)),
    ...xs.map(() => speed),
  ];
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

const small: Window = { from: -8, to: 8, lead: 1, settle: 2, edge: 1.5, points: 9 };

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

  it("is not there before the slice starts, nor once its whitewater has settled", () => {
    const s = sectionOf(poolSlice()) as NonNullable<ReturnType<typeof sectionOf>>;
    expect(profileAt(s, 3.9, small)).toBeNull();
    expect(profileAt(s, 6 + small.settle + 0.1, small)).toBeNull();
  });

  it("is eased into the pool run's surface at its ends and in its first half second", () => {
    const s = sectionOf(poolSlice()) as NonNullable<ReturnType<typeof sectionOf>>;
    const p = profileAt(s, 5, small) as Profile;
    // The window is 14 to 30; its nodes run 16 to 28, 2 m in from each end, past the 1.5 m eased.
    expect(p.keep[0]).toBe(1);
    expect(p.keep[4]).toBe(1);
    const wide = profileAt(s, 5, { ...small, edge: 4 }) as Profile;
    expect(wide.keep[0]).toBeCloseTo(0.5, 6);
    expect(wide.keep[4]).toBe(1);
    // A quarter of a second in, half way.
    expect((profileAt(s, 4.25, small) as Profile).keep[4]).toBeCloseTo(0.5, 6);
  });

  it("follows the crest in, until the crest passes the break", () => {
    const s = sectionOf(poolSlice()) as NonNullable<ReturnType<typeof sectionOf>>;
    // Lower the last node, so the crest is the first node, at x = 0: the window is -8 to 8.
    for (const k of [0, 1]) s.slice.field(k, 1)[10] = 0;
    s.slice.field(0, 1)[0] = 0.3;
    s.slice.field(1, 1)[0] = 0.4;
    const p = profileAt(s, 5, small) as Profile;
    // Nodes 0, 4 and 8 are in it, measured from the break at 22.
    expect(p.xi[0]).toBeCloseTo(-22, 5);
    expect(p.xi[8]).toBeCloseTo(-14, 5);
  });

  it("blends point by point", () => {
    const a = profileOf([0, 1], [0, 0], [0, 1]);
    const b = profileOf([2, 3], [1, 1], [1, 1]);
    const m = blend(a, b, 0.25);
    expect(Array.from(m.xi)).toEqual([0.5, 1.5]);
    expect(Array.from(m.z)).toEqual([0.25, 0.25]);
    expect(Array.from(m.speed)).toEqual([0.25, 1]);
  });
});

describe("the whitewater after the lip lands", () => {
  it("runs shoreward as a bore, white over the broken part, and sinks into the pool run", () => {
    const s = sectionOf(poolSlice()) as NonNullable<ReturnType<typeof sectionOf>>;
    const last = profileAt(s, 6, small) as Profile;
    const p = profileAt(s, 7, small) as Profile;
    // sqrt(g (depth at the break + crest)): 1.175 m of still water at x = 22, the crest 0.1 m up.
    const speed = Math.sqrt(9.81 * (1.175 + 0.1));
    expect((p.xi[0] as number) - (last.xi[0] as number)).toBeCloseTo(speed, 4);
    // With no curl or landing in the file: white from a metre behind the break to 3 m past it,
    // with soft edges, and thinning from 0.7 s on (35% of settling) to 30% at the end.
    const u = (1 - 0.7) / (2 - 0.7);
    expect(p.foam[0]).toBe(0);
    expect(p.foam[4]).toBeCloseTo(1 - 0.7 * u * u * (3 - 2 * u), 6);
    expect(p.foam[8]).toBe(0);
    expect((profileAt(s, 6 + small.settle, small) as Profile).foam[4]).toBeCloseTo(0.3, 6);
    // Half way through settling, half kept.
    expect(p.keep[4]).toBeCloseTo(0.5, 6);
    expect((profileAt(s, 6 + small.settle, small) as Profile).keep[4]).toBe(0);
  });
});

describe("the water over the tube", () => {
  it("is none on an open face and full under a lip that comes back over it", () => {
    // Up the face, over and back down in front of it: x out to 1 and back to 0.2.
    const xs = [-2, -1, 0, 0.2, 0.4, 0.6, 0.8, 1, 1.2, 1.2, 1, 0.8, 0.6, 0.4, 0.2];
    const zs = [0, 0, 0.1, 0.3, 0.5, 0.7, 0.9, 1, 1, 0.9, 0.85, 0.8, 0.75, 0.7, 0.65];
    const profile = profileOf(xs, zs);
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
