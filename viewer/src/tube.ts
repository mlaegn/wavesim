/**
 * A pool's tube in 3D, from its slices. The pool run cannot show a lip: it knows one height per
 * cell, so its wave breaks as a steep front. A slice (`wavesim slice --pool`) follows the same wave
 * along its path in a vertical section and lets it overturn. Here each row of the break line gets
 * the section of the slice nearest it, or a blend of the two either side, at the same moment of its
 * own break: the break reaches each row at the time the pool run says, and the slice's wave is
 * shifted in time by as much. So the tube peels along the reef as the pool run's break does, with
 * the shape the slices give it.
 *
 * Ahead of its break each row shows the slice's wave coming in, in a window that follows its crest;
 * after the lip lands, where the slice stops, the row goes on as whitewater for `settle` seconds:
 * the tube fills, the broken water runs shoreward and sinks into the pool run's own surface. That
 * part is drawn, not computed. Each row is weighted towards the pool run's surface at its ends
 * (`keep`), so it meets the water around it without a step.
 *
 * That is an approximation in three ways, which the page says: between slices the shape is
 * blended, not computed; each section is laid out straight along the wave's heading at its break;
 * and the whitewater is drawn.
 *
 * No DOM and no WebGL here, so it can be tested in Node.
 */

import type { PoolBreak } from "./pool";
import type { Slice } from "./slice";

/** A slice of a pool run, placed in the pool. Coordinates are of the half the run holds. */
export interface Section {
  slice: Slice;
  /** The slice's `x` where the pool run's wave breaks on this section. */
  breakAt: number;
  /** Where and when that is, in the pool. */
  breakX: number;
  breakY: number;
  breakT: number;
  /** The wave's heading there, a unit vector in the pool's `(x, y)`. */
  dir: [number, number];
  /** The slice's first and last time, s. */
  start: number;
  end: number;
  /** The long-wave speed offshore, m/s, which the water's speed is a share of. */
  speed: number;
}

const isNumber = (v: unknown): v is number => typeof v === "number" && Number.isFinite(v);
const isRecord = (v: unknown): v is Record<string, unknown> => typeof v === "object" && v !== null && !Array.isArray(v);

/**
 * Where a slice sits in a pool, from the `section` its hand-off wrote, or `null` for a slice that
 * is not of a pool run, or of a different pool than `pool` (its name).
 */
export function sectionOf(slice: Slice, pool?: string): Section | null {
  const wave = slice.header.wave;
  if (pool !== undefined && wave.pool !== pool) return null;
  const section = wave.section;
  const handoff = wave.handoff;
  if (!isRecord(section) || !isRecord(handoff)) return null;
  const point = section.break_point;
  const path = section.path;
  const every = section.path_every_m;
  const start = handoff.start;
  if (!isRecord(point) || !Array.isArray(path) || !isNumber(every) || every <= 0 || !isNumber(start)) return null;
  const breakAt = section.break_at;
  const [x, y, t] = [point.x_m, point.y_m, point.t_s];
  if (!isNumber(breakAt) || !isNumber(x) || !isNumber(y) || !isNumber(t)) return null;
  const at = (k: number): [number, number] | null => {
    const p = path[Math.min(Math.max(k, 0), path.length - 1)];
    return Array.isArray(p) && isNumber(p[0]) && isNumber(p[1]) ? [p[0], p[1]] : null;
  };
  // The path is the wave's, a point every `every` metres from the slice's start: its heading at the
  // break is the step that spans it.
  const k = Math.floor((breakAt - start) / every);
  const [a, b] = [at(k), at(k + 1)];
  if (!a || !b) return null;
  const [dx, dy] = [b[0] - a[0], b[1] - a[1]];
  const length = Math.hypot(dx, dy);
  if (!(length > 0)) return null;
  return {
    slice,
    breakAt,
    breakX: x,
    breakY: y,
    breakT: t,
    dir: [dx / length, dy / length],
    start: slice.start,
    end: slice.duration,
    speed: slice.waveSpeed,
  };
}

/** One section of the surface: distance along the wave's heading from its break, height, and the
 * water's speed as a share of the wave's. As many points in each, evenly spaced along the surface. */
export interface Profile {
  xi: Float32Array;
  z: Float32Array;
  speed: Float32Array;
  /** How much of this shape to keep, 0 to 1: 0 is the pool run's surface at the same place. */
  keep: Float32Array;
  /** White water, 0 to 1: the lip's thrown edge, and the whitewater after it lands. */
  foam: Float32Array;
}

/** The part of the tube shown, along the wave's heading from where it breaks, m. */
export interface Window {
  /** Seaward end (negative) and shoreward end. */
  from: number;
  to: number;
  /** How long before its break a row is shown from the slice, at most, s. */
  lead: number;
  /** How long a row goes on as whitewater after its slice ends, s. */
  settle: number;
  /** Over how many metres at each end a row is eased into the pool run's surface. */
  edge: number;
  /** Points in each section. */
  points: number;
}

export const WINDOW: Window = { from: -12, to: 8, lead: 6, settle: 2.5, edge: 1.5, points: 128 };

const smoothstep = (a: number, b: number, x: number): number => {
  const u = Math.min(Math.max((x - a) / (b - a), 0), 1);
  return u * u * (3 - 2 * u);
};

/**
 * The section's surface at slice time `tau`, resampled to `window.points` points evenly spaced
 * along it: up to its end, the slice's own, from `window.from` to `window.to` of its crest (or of
 * its break, once the crest is past it); for `window.settle` seconds after, whitewater (see
 * `whitewater`). `null` before the slice starts and once it has settled, or where too little of it
 * is in the window.
 */
export function profileAt(section: Section, tau: number, window: Window = WINDOW): Profile | null {
  if (tau < section.start || tau > section.end + window.settle) return null;
  if (tau > section.end) {
    const last = surfaceAt(section, section.end, window);
    return last && whitewater(section, last, tau - section.end, window);
  }
  const profile = surfaceAt(section, tau, window);
  if (!profile) return null;
  // Eased in from the pool run's surface over its first half second: they are the same wave there.
  const fade = smoothstep(section.start, section.start + 0.5, tau);
  for (let i = 0; i < profile.keep.length; i++) profile.keep[i] = (profile.keep[i] as number) * fade;
  return profile;
}

/** The slice's surface at `tau` in the window around its crest, eased into the pool run at its ends. */
function surfaceAt(section: Section, tau: number, window: Window): Profile | null {
  const { slice } = section;
  const times = slice.header.times;
  const last = times.length - 1;
  let k = 0;
  while (k < last && (times[k + 1] as number) <= tau) k++;
  const k1 = Math.min(k + 1, last);
  const span = (times[k1] as number) - (times[k] as number);
  const w = span > 0 ? Math.min(1, Math.max(0, (tau - (times[k] as number)) / span)) : 0;
  const [x0, x1] = [slice.field(k, 0), slice.field(k1, 0)];
  const [z0, z1] = [slice.field(k, 1), slice.field(k1, 1)];
  const [s0, s1] = [slice.field(k, 2), slice.field(k1, 2)];
  const lerp = (a: Float32Array, b: Float32Array, i: number): number => (a[i] as number) + ((b[i] as number) - (a[i] as number)) * w;

  // The window follows the crest in, and stops at the break.
  const n = slice.header.nodes;
  let top = 0;
  for (let i = 1; i < n; i++) if (lerp(z0, z1, i) > lerp(z0, z1, top)) top = i;
  const centre = Math.min(lerp(x0, x1, top), section.breakAt);
  // The run of nodes from the first in the window to the last: the chain goes from wall to wall, so
  // a lip that turns back on itself stays whole between them. Its ends are taken between nodes,
  // where the surface crosses the window's ends, so they move smoothly as the window does.
  // Shoreward, at least to two metres past where the lip lands: a big wave throws it further than
  // the window's own reach from its break.
  const landing = slice.header.landing?.x;
  const reach = landing === undefined ? -Infinity : landing + 2;
  const [lo, hi] = [centre + window.from, Math.max(centre + window.to, reach)];
  let first = -1;
  let lastIn = -1;
  for (let i = 0; i < n; i++) {
    const x = lerp(x0, x1, i);
    if (x >= lo && x <= hi) {
      if (first < 0) first = i;
      lastIn = i;
    }
  }
  if (first < 0 || lastIn - first < 2) return null;
  const cross = (i: number, j: number, at: number): number => {
    const [a, b] = [lerp(x0, x1, i), lerp(x0, x1, j)];
    return b !== a ? Math.min(Math.max((at - a) / (b - a), 0), 1) : 0;
  };
  const start = first > 0 ? first - 1 + cross(first - 1, first, lo) : first;
  const end = lastIn + 1 < n ? lastIn + cross(lastIn, lastIn + 1, hi) : lastIn;
  // Points spaced as the slice's own nodes are, dense where the surface bends. Once the crest has
  // turned over, in two runs that meet at the same point of every row, the lip's tip: rows a moment
  // apart, laid side by side, then join tip to tip, rather than one row's tip to a point part way up
  // the next one's lip. Eased in as the lip grows, so rows either side of where it first turns over
  // join smoothly too.
  const points = window.points;
  let crest = 0;
  for (let i = 0; i < n; i++) crest = Math.max(crest, lerp(z0, z1, i));
  let tip = -1;
  let thrown = 0;
  for (let i = Math.max(top, 1); i + 1 < n && i < end && tip < 0; i++) {
    if (lerp(x0, x1, i + 1) >= lerp(x0, x1, i)) continue;
    let back = lerp(x0, x1, i);
    for (let j = i + 1; j < n && lerp(x0, x1, j) <= back + 1e-6; j++) back = lerp(x0, x1, j);
    tip = i;
    thrown = lerp(x0, x1, i) - back;
  }
  const pin = Math.round(window.points * 0.5);
  const pinned = tip > start + 1 && tip < end - 1 ? smoothstep(0, 0.2 * Math.max(crest, 0.1), thrown) : 0;
  const param = (p: number): number => {
    const even = start + ((end - start) * p) / (points - 1);
    if (pinned === 0) return even;
    const two = p <= pin ? start + ((tip - start) * p) / pin : tip + ((end - tip) * (p - pin)) / (points - 1 - pin);
    return even + (two - even) * pinned;
  };
  const profile: Profile = {
    xi: new Float32Array(points),
    z: new Float32Array(points),
    speed: new Float32Array(points),
    keep: new Float32Array(points).fill(1),
    foam: new Float32Array(points),
  };
  for (let p = 0; p < points; p++) {
    const u = param(p);
    const i = Math.min(Math.floor(u), n - 2);
    const f = u - i;
    const at = (a: Float32Array, b: Float32Array): number => lerp(a, b, i) + (lerp(a, b, i + 1) - lerp(a, b, i)) * f;
    profile.xi[p] = at(x0, x1) - section.breakAt;
    profile.z[p] = at(z0, z1);
    profile.speed[p] = at(s0, s1) / section.speed;
  }
  lipEdge(profile);
  // Into the pool run's surface at the ends, by distance from the window's ends.
  const [a, b] = [lo - section.breakAt, hi - section.breakAt];
  for (let i = 0; i < window.points; i++) {
    const x = profile.xi[i] as number;
    profile.keep[i] = smoothstep(a, a + window.edge, x) * smoothstep(b, b - window.edge, x);
  }
  return profile;
}

/**
 * White on the lip's thrown edge: once the crest has turned over, the surface runs shoreward over
 * the top and back under itself, and where it turns back is the lip's edge, thin and torn into
 * spray. White within 0.15 of the crest's height of it along the surface, either way, and nowhere
 * else: the curling water behind it is green, however fast it moves. It grows as the lip is thrown,
 * full once its edge stands 0.2 of the crest's height out from the water under it. Drawn, not computed.
 */
export function lipEdge(profile: Profile): void {
  const { xi, z, foam } = profile;
  const n = xi.length;
  let crest = 0;
  for (let i = 0; i < n; i++) crest = Math.max(crest, z[i] as number);
  if (crest <= 0) return;
  // The first point past which the surface runs back seaward, and keeps going for a few
  // centimetres: a ripple does not count.
  let tip = -1;
  let thrown = 0;
  for (let i = 1; i + 1 < n && tip < 0; i++) {
    if ((xi[i] as number) < (xi[i - 1] as number) || (xi[i + 1] as number) >= (xi[i] as number)) continue;
    let back = xi[i] as number;
    for (let j = i + 1; j < n && (xi[j] as number) <= back + 1e-6; j++) back = xi[j] as number;
    if ((xi[i] as number) - back > 0.03 * crest) {
      tip = i;
      thrown = (xi[i] as number) - back;
    }
  }
  if (tip < 0) return;
  // As white as the lip is thrown: none where it has only just turned over.
  const grown = smoothstep(0.03 * crest, 0.2 * crest, thrown);
  const reach = 0.15 * crest;
  const along = (i: number, j: number): number => {
    let d = 0;
    const [a, b] = i < j ? [i, j] : [j, i];
    for (let k = a; k < b; k++) d += Math.hypot((xi[k + 1] as number) - (xi[k] as number), (z[k + 1] as number) - (z[k] as number));
    return d;
  };
  for (let i = 0; i < n; i++) {
    const d = along(i, tip);
    if (d < reach) foam[i] = Math.max(foam[i] as number, grown * (1 - smoothstep(0, reach, d)));
  }
}

/**
 * The broken wave `age` seconds after the slice's last frame `last`, which is where the lip has
 * landed: the tube under it fills with foam within 0.4 s, the whole runs shoreward as a bore does,
 * at `sqrt(g (depth + crest))`, and sinks into the pool run's surface by `window.settle`. White
 * over the broken part, from a metre seaward of where the face stood vertical to two metres past
 * where the lip landed, with soft edges, which swells into a roller a quarter of a crest high; the
 * foam thins as it settles, to under a third by the end. Drawn, not computed.
 */
export function whitewater(section: Section, last: Profile, age: number, window: Window = WINDOW): Profile {
  const { slice } = section;
  const n = last.xi.length;
  const over = overOf(last);
  const fill = smoothstep(0, 0.4, age);
  let crest = 0;
  for (let i = 0; i < n; i++) crest = Math.max(crest, last.z[i] as number);
  const g = isNumber(slice.header.wave.g) ? slice.header.wave.g : 9.81;
  const speed = Math.sqrt(g * Math.max(depthAt(slice, section.breakAt) + crest, 0));
  const shift = speed * age;
  const curl = (slice.header.curl?.x ?? section.breakAt) - section.breakAt;
  const land = (slice.header.landing?.x ?? section.breakAt + 1) - section.breakAt;
  const [back, front] = [curl - 1, land + 2];
  const sink = 1 - smoothstep(0, window.settle, age);
  const thin = 1 - 0.7 * smoothstep(0.35 * window.settle, window.settle, age);
  const out: Profile = {
    xi: new Float32Array(n),
    z: new Float32Array(n),
    speed: new Float32Array(n),
    keep: new Float32Array(n),
    foam: new Float32Array(n),
  };
  for (let i = 0; i < n; i++) {
    const x = last.xi[i] as number;
    out.xi[i] = x + shift;
    const white = smoothstep(back - 1, back + 1, x) * (1 - smoothstep(front - 2, front, x)) * thin;
    const roller = Math.sin(Math.PI * Math.min(Math.max((x - back) / (front - back), 0), 1));
    out.z[i] = (last.z[i] as number) + (over[i] as number) * fill + 0.25 * crest * roller * fill;
    out.speed[i] = last.speed[i] as number;
    out.keep[i] = (last.keep[i] as number) * sink;
    out.foam[i] = white;
  }
  return out;
}

/** Still water's depth under slice `x`, from the slice's bed. */
function depthAt(slice: Slice, x: number): number {
  const bed = slice.header.bed;
  for (let k = 0; k + 1 < bed.length; k++) {
    const [[x0, z0], [x1, z1]] = [bed[k] as [number, number], bed[k + 1] as [number, number]];
    if (x >= x0 && x <= x1) return -(x1 > x0 ? z0 + ((z1 - z0) * (x - x0)) / (x1 - x0) : z0);
  }
  return -((x < (bed[0] as [number, number])[0] ? bed[0] : bed[bed.length - 1]) as [number, number])[1];
}

/** Point by point, `a` and `b` mixed: `w` of `b`. */
export function blend(a: Profile, b: Profile, w: number): Profile {
  const mix = (u: Float32Array, v: Float32Array): Float32Array => u.map((x, i) => x + ((v[i] as number) - x) * w);
  return {
    xi: mix(a.xi, b.xi),
    z: mix(a.z, b.z),
    speed: mix(a.speed, b.speed),
    keep: mix(a.keep, b.keep),
    foam: mix(a.foam, b.foam),
  };
}

/**
 * The break line with where and when each row breaks smoothed by a straight line fitted to the rows
 * within `reach` metres of it. The pool run finds both to a cell and a time step, so neighbouring
 * rows step by half a cell, which a tube laid along them would show as a saw. A gap in the line, or
 * a jump of more than `jump` metres in `y`, ends a stretch, and no fit reaches across it.
 */
export function smoothLine(line: PoolBreak[], reach = 2.5, jump = 1.5): PoolBreak[] {
  const out = line.map((p) => ({ ...p }));
  let from = 0;
  for (let n = 1; n <= line.length; n++) {
    const ends = n === line.length || Math.abs((line[n] as PoolBreak).y - (line[n - 1] as PoolBreak).y) > jump;
    if (!ends) continue;
    for (let i = from; i < n; i++) {
      const y0 = (line[i] as PoolBreak).y;
      let [sw, sy, sx, st, syy, syx, syt] = [0, 0, 0, 0, 0, 0, 0];
      for (let k = from; k < n; k++) {
        const p = line[k] as PoolBreak;
        const d = p.y - y0;
        if (Math.abs(d) > reach) continue;
        sw += 1;
        sy += d;
        sx += p.x;
        st += p.t;
        syy += d * d;
        syx += d * p.x;
        syt += d * p.t;
      }
      // The fitted line's value at the row itself: its intercept.
      const det = sw * syy - sy * sy;
      const at = (s: number, sd: number): number => (det > 1e-12 ? (s * syy - sy * sd) / det : s / sw);
      const q = out[i] as PoolBreak;
      q.x = at(sx, syx);
      q.t = at(st, syt);
    }
    from = n;
  }
  return out;
}

/**
 * How much water hangs over each point of a profile, 0 to 1: the height of the profile above the
 * point, where the profile comes back over it, against `full` metres. It is 0 on the open face and
 * on the back of the wave, and rises under the lip, so a renderer can shade the inside of the tube.
 */
export function coverOf(profile: Profile, full = 0.4): Float32Array {
  return overOf(profile).map((over) => Math.min(1, over / full));
}

/**
 * How shaded each point is inside the tube, 0 to 1: `coverOf`, averaged along the surface over 0.3 of
 * the crest's height either way. The edge of the shade then comes in gradually from the tube's mouth,
 * and rows a moment apart, whose lips have been thrown a little differently, shade alike rather than
 * leaving a row of teeth along it.
 */
export function shadeOf(profile: Profile): Float32Array {
  const { xi, z } = profile;
  const n = xi.length;
  const cover = coverOf(profile);
  let crest = 0;
  for (let i = 0; i < n; i++) crest = Math.max(crest, z[i] as number);
  const reach = 0.3 * Math.max(crest, 0.1);
  const along = new Float64Array(n);
  for (let i = 1; i < n; i++) along[i] = (along[i - 1] as number) + Math.hypot((xi[i] as number) - (xi[i - 1] as number), (z[i] as number) - (z[i - 1] as number));
  const out = new Float32Array(n);
  let [lo, hi, sum] = [0, -1, 0];
  for (let i = 0; i < n; i++) {
    const at = along[i] as number;
    while (hi + 1 < n && (along[hi + 1] as number) <= at + reach) sum += cover[++hi] as number;
    while ((along[lo] as number) < at - reach) sum -= cover[lo++] as number;
    out[i] = sum / (hi - lo + 1);
  }
  return out;
}

/** The height of the profile above each of its points, where it comes back over it, m; else 0. */
function overOf(profile: Pick<Profile, "xi" | "z">): Float32Array {
  const { xi, z } = profile;
  const n = xi.length;
  const cover = new Float32Array(n);
  // Closer than this along the profile is the same stretch of surface, not water above it.
  const apart = 4;
  for (let i = 0; i < n; i++) {
    const [xa, za] = [xi[i] as number, z[i] as number];
    let over = 0;
    for (let k = 0; k + 1 < n; k++) {
      if (Math.abs(k - i) < apart) continue;
      const [x0, x1] = [xi[k] as number, xi[k + 1] as number];
      if ((x0 - xa) * (x1 - xa) > 0) continue;
      const w = x1 === x0 ? 0 : (xa - x0) / (x1 - x0);
      const above = (z[k] as number) + w * ((z[k + 1] as number) - (z[k] as number)) - za;
      over = Math.max(over, above);
    }
    cover[i] = over;
  }
  return cover;
}

/** A row of the break line with its section of tube: where it breaks, the heading, and the surface. */
export interface TubeRow {
  x: number;
  y: number;
  dir: [number, number];
  profile: Profile;
}

/**
 * The tube at pool time `t`: one row for each point of the break line whose own break is near
 * enough (from `window.lead` before it, or its slice's start, to `window.settle` after its slice's
 * end), `null` for the rest. `sections`
 * are of the same half as `line`, in any order.
 */
export function tubeAt(sections: Section[], line: PoolBreak[], t: number, window: Window = WINDOW): (TubeRow | null)[] {
  const sorted = [...sections].sort((a, b) => a.breakY - b.breakY);
  if (sorted.length === 0) return line.map(() => null);
  return line.map((p) => {
    // The sections either side of this row, and how far it is from the first towards the second.
    let hi = sorted.findIndex((s) => s.breakY >= p.y);
    if (hi < 0) hi = sorted.length - 1;
    const lo = Math.max(hi - 1, 0);
    const [a, b] = [sorted[lo] as Section, sorted[hi] as Section];
    const w = b.breakY > a.breakY ? Math.min(Math.max((p.y - a.breakY) / (b.breakY - a.breakY), 0), 1) : 0;
    const at = (s: Section): Profile | null => {
      // The same moment of its own break as this row is of its.
      const tau = t - p.t + s.breakT;
      return tau < s.breakT - window.lead ? null : profileAt(s, tau, window);
    };
    const [pa, pb] = [w < 1 ? at(a) : null, w > 0 ? at(b) : null];
    // Where only one is in its time, that one: on basin A every slice's lip lands 0.7 to 0.9 s
    // after its break, so they leave off nearly together, and whitewater follows for as long.
    const profile = pa && pb ? blend(pa, pb, w) : (pa ?? pb);
    if (!profile) return null;
    const dx = a.dir[0] + (b.dir[0] - a.dir[0]) * w;
    const dy = a.dir[1] + (b.dir[1] - a.dir[1]) * w;
    const length = Math.hypot(dx, dy);
    return { x: p.x, y: p.y, dir: [dx / length, dy / length], profile };
  });
}

/** The views of a pool's tube from the slices, each placed relative to its break. */
export type Shot = "channel" | "drone" | "shoulder";
export const SHOTS: Shot[] = ["channel", "drone", "shoulder"];

/** Where a shot puts the camera, once: `[x, height, y]` in metres, and the lens in degrees top to bottom. */
export interface ShotPlace {
  target: [number, number, number];
  camera: [number, number, number];
  lens: number;
}

/**
 * Where each shot stands to look at a tube whose middle is at `centre`, the break line running
 * `along` (towards where it has yet to break) and the wave heading `dir`, both unit vectors, for a
 * wave of crest `crest` and a tube `tube` tall, m. Distances scale with the wave (`k` is its crest
 * against 2.5 m), so a small wave and a big one fill the picture alike:
 *
 * - **channel**: as a surf photographer would take it, from the side of the break in front of the
 *   wave, 8 crests ahead along the break line and 5.6 out from it, at eye height, with a long lens,
 *   so the barrel shows with the whitewater behind it;
 * - **drone**: 7 k m up, 14 k m ahead and 6 k m in front of the curl, looking down into it;
 * - **shoulder**: on the water ahead of the curl, 9 k m along and 2.5 k m out, with a wide lens.
 *
 * Eye height is half the crest, within 0.8 to 1.5 m.
 */
export function shotPlaces(
  centre: { x: number; y: number },
  along: [number, number],
  dir: [number, number],
  crest: number,
  tube: number,
): Record<Shot, ShotPlace> {
  const k = Math.max(crest / 2.5, 0.4);
  const [ax, ay] = along;
  const [ux, uy] = dir;
  const at = (forward: number, out: number, height: number): [number, number, number] => [
    centre.x + forward * ax + out * ux,
    height,
    centre.y + forward * ay + out * uy,
  ];
  const eye = Math.min(Math.max(0.55 * crest, 0.8), 1.5);
  return {
    channel: { target: [centre.x, 0.8 * tube, centre.y], camera: at(8 * crest, 5.6 * crest, eye), lens: 26 },
    drone: { target: [centre.x, 0.3 * tube, centre.y], camera: at(14 * k, 6 * k, 7 * k), lens: 42 },
    shoulder: { target: [centre.x, 0.67 * tube, centre.y], camera: at(9 * k, 2.5 * k, eye), lens: 70 },
  };
}

/** A point of the band that throws spray: where it is (`height` in metres, unstretched), the way its wave runs, and how white it is, 0 to 1. */
export interface Emitter {
  x: number;
  y: number;
  height: number;
  ux: number;
  uy: number;
  white: number;
}

/** How long a drop flies, s. */
export const SPRAY_LIFE = 0.8;

/** A repeatable random number in [0, 1) for a whole number. */
function rand(n: number): number {
  const s = Math.sin(n * 12.9898 + 78.233) * 43758.5453;
  return s - Math.floor(s);
}

/**
 * Spray off the lip and the whitewater, drawn, not computed: three drops from each emitter, thrown
 * forward with the wave at a quarter to three fifths of `speed`, up at 1.2 to 3.2 m/s and a little
 * to the side, falling under gravity for `SPRAY_LIFE` seconds, then thrown again. Each drop's
 * moment in that cycle comes from where its emitter is (to the half metre) and the time, so the
 * spray is the same each time the run is shown at a moment, and moves smoothly as it plays.
 * Positions are `[x, height, y]` in metres; `glow` fades from the emitter's whiteness to 0.
 */
export function sprayAt(emitters: Emitter[], time: number, speed: number, max: number): { at: Float32Array; glow: Float32Array; count: number } {
  const drops = Math.min(emitters.length * 3, max);
  const at = new Float32Array(3 * drops);
  const glow = new Float32Array(drops);
  let n = 0;
  for (const e of emitters) {
    const cell = Math.round(e.x * 2) * 7919 + Math.round(e.y * 2) * 104729;
    for (let j = 0; j < 3 && n < drops; j++) {
      const seed = cell * 3 + j;
      const age = ((((time / SPRAY_LIFE + rand(seed)) % 1) + 1) % 1) * SPRAY_LIFE;
      const forward = speed * (0.25 + 0.35 * rand(seed + 1));
      const up = 1.2 + 2 * rand(seed + 2);
      const aside = rand(seed + 3) - 0.5;
      at[3 * n] = e.x + (forward * e.ux - aside * e.uy) * age;
      at[3 * n + 1] = e.height + up * age - 4.905 * age * age;
      at[3 * n + 2] = e.y + (forward * e.uy + aside * e.ux) * age;
      const left = 1 - age / SPRAY_LIFE;
      glow[n] = e.white * left * left;
      n++;
    }
  }
  return { at, glow, count: n };
}
