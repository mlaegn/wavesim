/**
 * The pool's menu of waves (docs/pool/wave-menu.md), and what a switch from one wave to the next
 * keeps, so that they are compared like for like. No DOM and no WebGL here, so it can be tested in
 * Node.
 */

import type { Pool } from "./pool";
import type { Run } from "./run";

export interface MenuWave {
  label: string;
  /** The pool's name, which is its run's folder. */
  pool: string;
  /** What sets it apart, for the button's tooltip. */
  about: string;
}

/** The waves chosen so far, from the softest to the hardest. */
export const MENU: MenuWave[] = [
  { label: "Mellow", pool: "menu-mellow-4m", about: "A 1.2 m wave in a pool 4 m deep: smaller and slower, with a thin lip" },
  {
    label: "Barrel",
    pool: "basin-a-big",
    about: "A 2.2 m wave in a pool 6 m deep. The wedge is this wave's peak in the middle of the pool, where its two arms meet",
  },
  { label: "Heavy", pool: "menu-heavy", about: "The barrel's 2.2 m wave on a shallower shelf, 0.5 m deep: a thicker lip" },
];

/**
 * The menu's waves among the runs listed, each with its run: the pool's own in `pool/` if it is
 * there, else any of its name (an export of it).
 */
export function menuRuns(names: string[]): { wave: MenuWave; run: string }[] {
  return MENU.flatMap((wave) => {
    const run = names.find((n) => n === `pool/${wave.pool}`) ?? names.find((n) => n.split("/").pop() === wave.pool);
    return run === undefined ? [] : [{ wave, run }];
  });
}

/** Whether two runs cover the same box, so that a place in one is the same place in the other. */
export function sameBox(a: Run, b: Run): boolean {
  const size = ({ nx, ny, dx, dy }: Run["header"]) => [nx * dx, ny * dy] as const;
  const [[ax, ay], [bx, by]] = [size(a.header), size(b.header)];
  return Math.abs(ax - bx) < 1e-6 && Math.abs(ay - by) < 1e-6;
}

/** When the wave first breaks anywhere in the pool, s; `null` if it never does. */
export function firstBreak(pool: Pool): number | null {
  return pool.breakLine.reduce<number | null>((first, p) => (first === null || p.t < first ? p.t : first), null);
}

/** Where the camera is and what it looks at, `[x, height, y]` in metres, and the lens in degrees. */
export interface Pose {
  camera: [number, number, number];
  target: [number, number, number];
  lens: number;
}

/**
 * The pose moved along the water as far as `to` is from `from`: from beside one wave's break to the
 * same place beside another's. The height, the distance and the lens stay, so a smaller wave looks
 * smaller.
 */
export function carried(pose: Pose, from: [number, number, number], to: [number, number, number]): Pose {
  const [dx, dy] = [to[0] - from[0], to[2] - from[2]];
  const move = ([x, z, y]: [number, number, number]): [number, number, number] => [x + dx, z, y + dy];
  return { camera: move(pose.camera), target: move(pose.target), lens: pose.lens };
}
