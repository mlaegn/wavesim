import { describe, expect, it } from "vitest";
import { CfdError, copyAcross, depthAt, floorAt, meshFromBuffer, parseCfd, shiftAt } from "../src/cfd";

const META = {
  source: "basilisk-pool-peel20",
  code: "basilisk",
  angle_deg: 20,
  width_m: 16.125,
  finest_m: 0.063,
  profile: [
    [0, 8],
    [120, 8],
    [162, 1],
    [258, 1],
  ],
  frames: [
    { t: 10, file: "surface-000.bin", vertices: 3, triangles: 1 },
    { t: 10.2, file: "surface-001.bin", vertices: 3, triangles: 1 },
  ],
};

/** One frame in tools/cfd_surface.py's layout: positions, normals, then triangles. */
function frameBytes(indices = [0, 1, 2]): ArrayBuffer {
  const buffer = new ArrayBuffer((9 + 9 + 3) * 4);
  new Float32Array(buffer, 0, 9).set([0, 0, 0, 0, 0, 1, 1, 0, 0]);
  new Float32Array(buffer, 36, 9).set([0, 1, 0, 0, 1, 0, 0, 1, 0]);
  new Uint32Array(buffer, 72, 3).set(indices);
  return buffer;
}

describe("parseCfd", () => {
  it("reads the run and its frames", () => {
    const run = parseCfd(META);
    expect(run.angleDeg).toBe(20);
    expect(run.widthM).toBe(16.125);
    expect(run.frames.map((f) => f.t)).toEqual([10, 10.2]);
  });

  it("refuses frames out of order, paths and missing fields", () => {
    expect(() => parseCfd({ ...META, frames: [...META.frames].reverse() })).toThrow(CfdError);
    expect(() => parseCfd({ ...META, frames: [{ ...META.frames[0], file: "../x.bin" }] })).toThrow(CfdError);
    expect(() => parseCfd({ ...META, width_m: "wide" })).toThrow(CfdError);
    expect(() => parseCfd({ ...META, frames: [] })).toThrow(CfdError);
  });
});

describe("meshFromBuffer", () => {
  const frame = parseCfd(META).frames[0]!;

  it("splits a frame into corners, normals and triangles", () => {
    const mesh = meshFromBuffer(frameBytes(), frame);
    expect(Array.from(mesh.positions.slice(3, 6))).toEqual([0, 0, 1]);
    expect(Array.from(mesh.normals.slice(0, 3))).toEqual([0, 1, 0]);
    expect(Array.from(mesh.indices)).toEqual([0, 1, 2]);
  });

  it("reads the speeds between the normals and the triangles when the run has them", () => {
    const buffer = new ArrayBuffer((9 + 9 + 3 + 3) * 4);
    new Float32Array(buffer, 0, 9).set([0, 0, 0, 0, 0, 1, 1, 0, 0]);
    new Float32Array(buffer, 36, 9).set([0, 1, 0, 0, 1, 0, 0, 1, 0]);
    new Float32Array(buffer, 72, 3).set([1.5, 2.5, 9]);
    new Uint32Array(buffer, 84, 3).set([2, 1, 0]);
    const mesh = meshFromBuffer(buffer, frame, true);
    expect(Array.from(mesh.speeds!)).toEqual([1.5, 2.5, 9]);
    expect(Array.from(mesh.indices)).toEqual([2, 1, 0]);
    expect(meshFromBuffer(frameBytes(), frame).speeds).toBeNull();
    expect(() => meshFromBuffer(frameBytes(), frame, true)).toThrow(CfdError);
  });

  it("reads the drops after the triangles, none in a frame converted before them", () => {
    expect(meshFromBuffer(frameBytes(), frame).drops.length).toBe(0);
    const buffer = new ArrayBuffer((9 + 9 + 3 + 10) * 4);
    new Uint8Array(buffer).set(new Uint8Array(frameBytes()));
    new Float32Array(buffer, 84, 10).set([1, 2, 3, 0.2, 7, 4, 5, 6, 0.1, 8]);
    const mesh = meshFromBuffer(buffer, { ...frame, drops: 2 });
    expect(Array.from(mesh.drops)).toEqual([1, 2, 3, Math.fround(0.2), 7, 4, 5, 6, Math.fround(0.1), 8]);
    expect(parseCfd({ ...META, frames: [{ ...META.frames[0], drops: 2 }] }).frames[0]!.drops).toBe(2);
    expect(parseCfd(META).frames[0]!.drops).toBe(0);
  });

  it("refuses a frame of the wrong size or pointing past its corners", () => {
    expect(() => meshFromBuffer(new ArrayBuffer(8), frame)).toThrow(CfdError);
    expect(() => meshFromBuffer(frameBytes([0, 1, 3]), frame)).toThrow(CfdError);
  });
});

describe("the floor and the copies", () => {
  const run = parseCfd(META);

  it("follows the profile, flat beyond its ends", () => {
    expect(depthAt(run.profile, -5)).toBe(8);
    expect(depthAt(run.profile, 141)).toBeCloseTo(4.5);
    expect(depthAt(run.profile, 300)).toBe(1);
  });

  it("shifts the floor shoreward by z tan(angle) across the strip", () => {
    const z = 10;
    expect(floorAt(run, 141 + z * Math.tan((20 * Math.PI) / 180), z)).toBeCloseTo(-4.5);
  });

  it("stops turning the reef where the run says it does", () => {
    const turned = parseCfd({ ...META, angle_deg: 45, turned_to_m: 40 });
    expect(turned.turnedToM).toBe(40);
    expect(shiftAt(turned, 10)).toBeCloseTo(10);
    expect(shiftAt(turned, 100)).toBeCloseTo(40);
    expect(floorAt(turned, 141 + 40, 100)).toBeCloseTo(-4.5);
    expect(shiftAt(run, 100)).toBeCloseTo(100 * Math.tan((20 * Math.PI) / 180));
  });

  it("mirrors every other copy about the walls between them", () => {
    const w = run.widthM;
    const at = (k: number, z: number) => {
      const { offset, sign } = copyAcross(k, w);
      return offset + sign * z;
    };
    // Each wall is shared: the copies meet there with the same z of the strip.
    expect(at(0, w)).toBeCloseTo(at(1, w));
    expect(at(-1, 0)).toBeCloseTo(at(0, 0));
    expect(at(1, 0)).toBeCloseTo(2 * w);
    expect(at(-2, 0)).toBeCloseTo(-2 * w);
    expect(at(-2, w)).toBeCloseTo(at(-1, w));
  });
});
