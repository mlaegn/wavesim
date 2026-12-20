/**
 * A 3D two-phase run's water surface (Basilisk), as `tools/cfd_surface.py` writes it: `cfd.json`
 * and one mesh per frame. Basilisk's axes are kept: x along the strip towards the shore, y up
 * from the still water, z across the strip.
 */

export class CfdError extends Error {}

export interface CfdFrame {
  /** Seconds since the run started. */
  t: number;
  file: string;
  vertices: number;
  triangles: number;
  /** Drops of spray, written after the triangles; 0 in runs converted before they were split off. */
  drops: number;
}

export interface CfdRun {
  source: string;
  code: string;
  /** The angle between the depth lines and the incoming crest. */
  angleDeg: number;
  /** The strip's width across, between its two mirror walls. */
  widthM: number;
  finestM: number;
  /** Depth (m) against x (m), before the depth lines are turned. */
  profile: [number, number][];
  /** How far across the depth lines turn; beyond, the reef runs straight. Null: all the way. */
  turnedToM: number | null;
  /** The wave's speed offshore, which the water's speed is shown against. */
  waveSpeedMs: number | null;
  /** Where along the reef (x at z = 0) the break happens, if the run says. */
  bandM: [number, number] | null;
  /** Whether each frame holds the water's speed at its corners. */
  speeds: boolean;
  frames: CfdFrame[];
}

export interface CfdMesh {
  positions: Float32Array;
  normals: Float32Array;
  /** The water's speed at each corner, m/s, if the run wrote it. */
  speeds: Float32Array | null;
  indices: Uint32Array;
  /** Five float32 per drop: x, y, z, radius (m), speed (m/s, 0 if the run has none). */
  drops: Float32Array;
}

const num = (v: unknown, what: string): number => {
  if (typeof v !== "number" || !Number.isFinite(v)) throw new CfdError(`cfd.json: ${what} is not a number`);
  return v;
};

export function parseCfd(json: unknown): CfdRun {
  if (!json || typeof json !== "object") throw new CfdError("cfd.json is not an object");
  const o = json as Record<string, unknown>;
  if (!Array.isArray(o.frames) || o.frames.length === 0) throw new CfdError("cfd.json: no frames");
  if (!Array.isArray(o.profile) || o.profile.length < 2) throw new CfdError("cfd.json: no floor profile");
  const frames = o.frames.map((f, i) => {
    const r = f as Record<string, unknown>;
    if (typeof r.file !== "string" || r.file.includes("/")) throw new CfdError(`cfd.json: frame ${i} has no file`);
    return {
      t: num(r.t, `frame ${i}'s time`),
      file: r.file,
      vertices: num(r.vertices, `frame ${i}'s corners`),
      triangles: num(r.triangles, `frame ${i}'s triangles`),
      drops: r.drops == null ? 0 : num(r.drops, `frame ${i}'s drops`),
    };
  });
  for (let i = 1; i < frames.length; i++) {
    if (frames[i]!.t <= frames[i - 1]!.t) throw new CfdError("cfd.json: frames out of time order");
  }
  return {
    source: typeof o.source === "string" ? o.source : "",
    code: typeof o.code === "string" ? o.code : "basilisk",
    angleDeg: num(o.angle_deg, "angle_deg"),
    widthM: num(o.width_m, "width_m"),
    finestM: num(o.finest_m, "finest_m"),
    profile: o.profile.map((p, i) => {
      if (!Array.isArray(p) || p.length !== 2) throw new CfdError(`cfd.json: profile point ${i}`);
      return [num(p[0], "profile x"), num(p[1], "profile depth")] as [number, number];
    }),
    turnedToM: o.turned_to_m == null ? null : num(o.turned_to_m, "turned_to_m"),
    waveSpeedMs: o.wave_speed_ms == null ? null : num(o.wave_speed_ms, "wave_speed_ms"),
    bandM:
      Array.isArray(o.band_m) && o.band_m.length === 2
        ? [num(o.band_m[0], "band_m"), num(o.band_m[1], "band_m")]
        : null,
    speeds: o.speeds === true,
    frames,
  };
}

/**
 * One frame's bytes: positions and normals (3 float32 per corner), the speeds (1 float32 per
 * corner) if the run has them, triangles (3 uint32), then drops (5 float32).
 */
export function meshFromBuffer(buffer: ArrayBuffer, frame: CfdFrame, speeds = false): CfdMesh {
  const v = frame.vertices * 3;
  const s = speeds ? frame.vertices : 0;
  const want = (2 * v + s + frame.triangles * 3 + frame.drops * 5) * 4;
  if (buffer.byteLength !== want) {
    throw new CfdError(`${frame.file}: ${buffer.byteLength} bytes, expected ${want}`);
  }
  const indices = new Uint32Array(buffer, 4 * (2 * v + s), frame.triangles * 3);
  for (let i = 0; i < indices.length; i++) {
    if (indices[i]! >= frame.vertices) throw new CfdError(`${frame.file}: a triangle points past the last corner`);
  }
  return {
    positions: new Float32Array(buffer, 0, v),
    normals: new Float32Array(buffer, 4 * v, v),
    speeds: speeds ? new Float32Array(buffer, 8 * v, s) : null,
    indices,
    drops: new Float32Array(buffer, 4 * (2 * v + s + frame.triangles * 3), frame.drops * 5),
  };
}

/** Depth of the floor at x along the profile, flat beyond its ends. */
export function depthAt(profile: [number, number][], x: number): number {
  if (x <= profile[0]![0]) return profile[0]![1];
  for (let i = 1; i < profile.length; i++) {
    const [x0, d0] = profile[i - 1]!;
    const [x1, d1] = profile[i]!;
    if (x <= x1) return x1 === x0 ? d1 : d0 + ((d1 - d0) * (x - x0)) / (x1 - x0);
  }
  return profile[profile.length - 1]![1];
}

/** How far shoreward the reef is shifted at z: z tan(angle), up to where it stops turning. */
export function shiftAt(run: CfdRun, z: number): number {
  const turned = run.turnedToM == null ? z : Math.min(Math.max(z, 0), run.turnedToM);
  return turned * Math.tan((run.angleDeg * Math.PI) / 180);
}

/**
 * The floor's height under (x, z): the profile shifted shoreward by z tan(angle), so its depth
 * lines lie at the angle to the crest (as `pool-peel.c` and `basin-peel.c` set it).
 */
export function floorAt(run: CfdRun, x: number, z: number): number {
  return -depthAt(run.profile, x - shiftAt(run, z));
}

/**
 * Where copy k of the strip lies across: the run is one strip between mirror walls, so the
 * water beyond each wall is the strip's mirror image. Copy 0 is the strip itself, odd copies
 * are mirrored. Returns z' = offset + sign·z.
 */
export function copyAcross(k: number, width: number): { offset: number; sign: 1 | -1 } {
  const odd = ((k % 2) + 2) % 2 === 1;
  return odd ? { offset: (k + 1) * width, sign: -1 } : { offset: k * width, sign: 1 };
}
