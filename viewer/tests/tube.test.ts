import { describe, expect, it } from "vitest";
import type { PoolBreak } from "../src/pool";
import { sliceFromBuffers, type Slice } from "../src/slice";
import { blend, coverOf, lipEdge, profileAt, sectionOf, shadeOf, shotPlaces, SHOTS, smoothLine, sprayAt, tubeAt, type Emitter, type Profile, type Window } from "../src/tube";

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
  it("is cut to the window around the break, between nodes, and measured from it, spaced as the nodes are", () => {
    const s = sectionOf(poolSlice()) as NonNullable<ReturnType<typeof sectionOf>>;
    const p = profileAt(s, 5, small) as Profile;
    // The window is 22 ± 8, cut where the surface crosses 14 and 30: -8 to 8 from the break. The
    // nodes are 4 m apart, so the points are evenly spaced, 2 m apart.
    expect(p.xi[0]).toBeCloseTo(-8, 5);
    expect(p.xi[8]).toBeCloseTo(8, 5);
    expect(p.xi[1]).toBeCloseTo(-6, 5);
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
    // The window is 14 to 30, and so are the points: none kept at its ends, all 2 m in, past the
    // 1.5 m eased; with 4 m eased, half.
    expect(p.keep[0]).toBe(0);
    expect(p.keep[1]).toBe(1);
    expect(p.keep[4]).toBe(1);
    const wide = profileAt(s, 5, { ...small, edge: 4 }) as Profile;
    expect(wide.keep[1]).toBeCloseTo(0.5, 6);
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

  it("reaches shoreward to two metres past where the lip lands, however far that is", () => {
    const s = sectionOf(poolSlice()) as NonNullable<ReturnType<typeof sectionOf>>;
    s.slice.header.landing = { time: 6, x: 35, z: 0, throw: 9, tube_area: 1, tube_width: 2, tube_height: 1 };
    const p = profileAt(s, 5, small) as Profile;
    // From 22 - 8 to 35 + 2: -8 to 15 from the break.
    expect(p.xi[0]).toBeCloseTo(-8, 5);
    expect(p.xi[8]).toBeCloseTo(15, 5);
  });

  it("puts a thrown lip's tip at the middle point of every row", () => {
    // Twelve nodes: up the back to a crest at x = 22, out over the front to a tip at 24, back under
    // it to 22.6, and down the face ahead. The same in both frames.
    const xs = [0, 4, 8, 12, 16, 20, 22, 24, 23.2, 22.6, 26, 30];
    const zs = [0, 0, 0, 0.1, 0.4, 0.9, 1.2, 1.0, 0.7, 0.5, 0, 0];
    const s = sectionOf(poolSlice()) as NonNullable<ReturnType<typeof sectionOf>>;
    const nodes = xs.length;
    const frame = [...xs, ...zs, ...xs.map(() => 1)];
    const slice = sliceFromBuffers({ ...s.slice.header, nodes, frame_count: 2 }, new Float32Array([...frame, ...frame]).buffer);
    const lip = { ...s, slice };
    const p = profileAt(lip, 5, small) as Profile;
    // Thrown 1.4 m back under itself, far more than 0.2 of the crest: the tip is pinned, at point 5
    // of 9, 2 m past the break.
    expect(p.xi[5]).toBeCloseTo(2, 5);
    expect(p.z[5]).toBeCloseTo(1.0, 5);
    // And it is white there, and nowhere far from it.
    expect(p.foam[5]).toBeCloseTo(1, 5);
    expect(p.foam[0]).toBe(0);
    expect(p.foam[8]).toBe(0);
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

describe("the lip's edge", () => {
  // Up to a crest, out over the front to a tip at x = 3.5, and back under to 2.5.
  const xs = [0, 1, 2, 3, 3.5, 3.2, 2.8, 2.5];
  const zs = [0, 0.5, 1, 1.2, 1.0, 0.8, 0.7, 0.65];

  it("is white at the tip, within 0.15 of the crest's height of it, and nowhere else", () => {
    const p = profileOf(xs, zs);
    lipEdge(p);
    expect(p.foam[4]).toBe(1);
    // 0.36 m along the surface from the tip, past 0.18.
    expect(p.foam[5]).toBe(0);
    expect(p.foam[2]).toBe(0);
  });

  it("is not white on a wave that has not turned over, and less white on a lip only just thrown", () => {
    const open = profileOf([0, 1, 2, 3, 4], [0, 0.5, 1, 1.2, 0]);
    lipEdge(open);
    expect(Array.from(open.foam).every((f) => f === 0)).toBe(true);
    // Back under itself by 0.1 m: between 0.03 and 0.2 of the 1.2 m crest.
    const just = profileOf([0, 1, 2, 3, 3.5, 3.45, 3.4], [0, 0.5, 1, 1.2, 1.0, 0.8, 0.7]);
    lipEdge(just);
    expect(just.foam[4]).toBeGreaterThan(0);
    expect(just.foam[4]).toBeLessThan(1);
  });

  it("shades the inside of the tube with a soft edge", () => {
    const xsTube = [-2, -1, 0, 0.2, 0.4, 0.6, 0.8, 1, 1.2, 1.2, 1, 0.8, 0.6, 0.4, 0.2];
    const zsTube = [0, 0, 0.1, 0.3, 0.5, 0.7, 0.9, 1, 1, 0.9, 0.85, 0.8, 0.75, 0.7, 0.65];
    const p = profileOf(xsTube, zsTube);
    const hard = coverOf(p);
    const soft = shadeOf(p);
    // Averaged over 0.3 m either way: never past the hard shade's range, and in between where it steps.
    for (let i = 0; i < soft.length; i++) {
      expect(soft[i]).toBeGreaterThanOrEqual(0);
      expect(soft[i]).toBeLessThanOrEqual(1);
    }
    expect(hard[1]).toBe(0);
    expect(soft[2]).toBeGreaterThan(0);
    expect(soft[2]).toBeLessThan(hard[3] as number);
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

describe("shotPlaces", () => {
  // A break line running up y, the wave heading up x: ahead is +y, in front of the wave is +x.
  const centre = { x: 100, y: 50 };
  const big = shotPlaces(centre, [0, 1], [1, 0], 2.5, 1.3);
  const small = shotPlaces(centre, [0, 1], [1, 0], 1.25, 0.7);

  it("looks at the tube's middle from ahead of it and in front of the wave", () => {
    for (const shot of SHOTS) {
      const { target, camera } = big[shot];
      expect([target[0], target[2]]).toEqual([100, 50]);
      expect(camera[0]).toBeGreaterThan(100); // in front of the wave, where it has not yet come
      expect(camera[2]).toBeGreaterThan(50); // ahead along the break line, where it has yet to break
      expect(camera[1]).toBeGreaterThan(0.5);
    }
  });

  it("stands the channel shot well off the break with a long lens", () => {
    const { camera, lens } = big.channel;
    expect(camera).toEqual([114, 1.375, 70]);
    expect(lens).toBeLessThan(30);
    expect(big.shoulder.lens).toBeGreaterThan(60);
  });

  it("puts the drone above the wave, looking down", () => {
    expect(big.drone.camera[1]).toBeCloseTo(7);
    expect(big.drone.camera[1]).toBeGreaterThan(3 * big.drone.target[1]);
  });

  it("scales with the wave, so a smaller one fills the picture alike", () => {
    const away = (p: { target: number[]; camera: number[] }) => Math.hypot(p.camera[0]! - p.target[0]!, p.camera[2]! - p.target[2]!);
    for (const shot of SHOTS) expect(away(small[shot]) / away(big[shot])).toBeCloseTo(0.5);
    expect(small.channel.camera[1]).toBe(0.8); // eye height no lower than 0.8 m
  });
});

describe("sprayAt", () => {
  const lip: Emitter = { x: 10, y: 20, height: 2, ux: 1, uy: 0, white: 1 };

  it("throws three drops from each emitter, forward and up, falling under gravity", () => {
    const { at, glow, count } = sprayAt([lip], 3.3, 8, 100);
    expect(count).toBe(3);
    for (let n = 0; n < count; n++) {
      expect(at[3 * n]!).toBeGreaterThanOrEqual(10); // carried forward with the wave
      expect(glow[n]!).toBeGreaterThanOrEqual(0);
      expect(glow[n]!).toBeLessThanOrEqual(1);
      // Thrown up at no more than 3.2 m/s, it rises no more than 3.2² / 2g above the lip.
      expect(at[3 * n + 1]!).toBeLessThanOrEqual(2 + (3.2 * 3.2) / (2 * 9.81) + 1e-6);
    }
  });

  it("is the same at the same moment, and moves smoothly as time runs", () => {
    const a = sprayAt([lip], 5, 8, 100);
    expect(sprayAt([lip], 5, 8, 100).at).toEqual(a.at);
    const b = sprayAt([lip], 5.01, 8, 100);
    const moved = Math.max(...Array.from(a.at, (v, i) => Math.abs(v - (b.at[i] as number))));
    expect(moved).toBeLessThan(0.2);
  });

  it("stops at the most drops asked for", () => {
    expect(sprayAt([lip, { ...lip, x: 12 }, { ...lip, x: 14 }], 1, 8, 4).count).toBe(4);
  });
});
