/**
 * What a pool run says one wave gave its surfers: the `pool` block of its header, specified in
 * docs/data-format.md. No DOM and no WebGL here, so it can be tested in Node.
 */

import { isRecord, RunError, type Run } from "./run";

/** Where the wave breaks on one row of cells. */
export interface PoolBreak {
  x: number;
  y: number;
  /** When, s. */
  t: number;
  /** Still water there, m. */
  depth: number;
  /** The crest above still water, m. */
  height: number | null;
  /** How fast the break runs along its line, m/s; `null` where the wave breaks all at once. */
  speed: number | null;
}

export interface PoolRide {
  from: [number, number];
  to: [number, number];
  /** Along the break line, m. */
  length: number;
  duration: number;
  height: number;
  /** The break line under it, in the order the break runs. */
  line: PoolBreak[];
}

export interface Pool {
  breakLine: PoolBreak[];
  /** The longest first. */
  rides: PoolRide[];
  /** Rides long enough for a surfer of their own. */
  riders: number;
  energyJ: number | null;
  resetS: number | null;
  wavesPerHour: number | null;
  /** The fastest break that can be ridden, m/s, and the shortest ride that counts, m. */
  maxSpeed: number;
  minRide: number;
  /** The run is of one half of the pool, whose centre line is `y = 0`. */
  mirrored: boolean;
}

function need(o: Record<string, unknown>, key: string): number {
  const v = o[key];
  if (typeof v !== "number") throw new RunError(`run.json: "pool" has no number "${key}"`);
  return v;
}

const maybe = (v: unknown): number | null => (typeof v === "number" ? v : null);

const list = (v: unknown): Record<string, unknown>[] => (Array.isArray(v) ? v.filter(isRecord) : []);

function point(v: unknown): [number, number] {
  if (Array.isArray(v) && typeof v[0] === "number" && typeof v[1] === "number") return [v[0], v[1]];
  throw new RunError('run.json: a ride in "pool" has no start or no end');
}

/** The run's `pool` block, or `null` for a run that is not a pool's. */
export function parsePool(run: Run): Pool | null {
  const raw = run.header.pool;
  if (!isRecord(raw)) return null;
  const settings = isRecord(raw.settings) ? raw.settings : {};
  const spec = run.header.waves.pool_spec;
  const breakLine = list(raw.break_line).map((p) => ({
    x: need(p, "x_m"),
    y: need(p, "y_m"),
    t: need(p, "t_s"),
    depth: need(p, "depth_m"),
    height: maybe(p.height_m),
    speed: maybe(p.peel_speed_ms),
  }));
  const rides = list(raw.rides).map((r) => {
    const [from, to] = [point(r.from_m), point(r.to_m)];
    const [low, high] = [Math.min(from[1], to[1]), Math.max(from[1], to[1])];
    const line = breakLine.filter((p) => p.y >= low - 1e-6 && p.y <= high + 1e-6);
    if (from[1] > to[1]) line.reverse();
    return {
      from,
      to,
      line,
      length: need(r, "length_m"),
      duration: need(r, "duration_s"),
      height: need(r, "height_m"),
    };
  });
  return {
    breakLine,
    rides,
    riders: need(raw, "riders"),
    energyJ: maybe(raw.energy_j),
    resetS: maybe(raw.reset_s),
    wavesPerHour: maybe(raw.waves_per_hour),
    maxSpeed: need(settings, "max_speed_ms"),
    minRide: need(settings, "min_ride_m"),
    mirrored: isRecord(spec) && spec.mirrored === true,
  };
}

/**
 * The whole pool from its half: the half it has moves up by its `width`, and its mirror image goes
 * below. Both halves ride and hold water alike.
 */
export function wholePool(half: Pool, width: number): Pool {
  const at = (p: PoolBreak, side: number): PoolBreak => ({
    ...p,
    y: width + side * p.y,
    speed: p.speed === null ? null : side * p.speed,
  });
  const ride = (r: PoolRide, side: number): PoolRide => ({
    ...r,
    from: [r.from[0], width + side * r.from[1]],
    to: [r.to[0], width + side * r.to[1]],
    line: r.line.map((p) => at(p, side)),
  });
  return {
    ...half,
    breakLine: [...half.breakLine.map((p) => at(p, -1)).reverse(), ...half.breakLine.map((p) => at(p, 1))],
    rides: half.rides.flatMap((r) => [ride(r, 1), ride(r, -1)]),
    riders: 2 * half.riders,
    energyJ: half.energyJ === null ? null : 2 * half.energyJ,
    mirrored: false,
  };
}

/** A run as it is shown: with its pool, if it is one, and all of it where it holds one half. */
export function openPool(run: Run): { run: Run; pool: Pool | null } {
  const pool = parsePool(run);
  if (!pool?.mirrored) return { run, pool };
  return { run: run.withMirrorImage(), pool: wholePool(pool, run.header.ny * run.header.dy) };
}

/**
 * Where a surfer on the ride is at `t` seconds: where the wave is breaking then, or waiting at its
 * start, or at its end.
 */
export function riderAt(ride: PoolRide, t: number): [number, number] {
  const { line } = ride;
  const next = line.findIndex((p) => p.t > t);
  if (next === 0) return ride.from;
  if (next < 0) return ride.to;
  const [a, b] = [line[next - 1] as PoolBreak, line[next] as PoolBreak];
  const u = b.t > a.t ? Math.max((t - a.t) / (b.t - a.t), 0) : 1;
  return [a.x + u * (b.x - a.x), a.y + u * (b.y - a.y)];
}

/** Peel speeds the colours run between, m/s; a faster break than can be ridden has its own. */
export const SLOW_PEEL = 4;

/**
 * How fast a break peels, from 0 (`SLOW_PEEL` and under) to 1 (as fast as can be ridden); `null`
 * where it is faster than that, or breaks all at once.
 */
export function peelShare(speed: number | null, maxSpeed: number): number | null {
  if (speed === null || Math.abs(speed) > maxSpeed) return null;
  return Math.min(Math.max((Math.abs(speed) - SLOW_PEEL) / (maxSpeed - SLOW_PEEL), 0), 1);
}
