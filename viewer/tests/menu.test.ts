import { describe, expect, it } from "vitest";
import { carried, firstBreak, MENU, menuRuns, sameBox, type Pose } from "../src/menu";
import type { Pool } from "../src/pool";
import type { Run } from "../src/run";

describe("the menu", () => {
  it("finds each wave's own run, not its export or a pool of a like name", () => {
    const names = ["export/basin-a-big", "pipeline", "pool/basin-a", "pool/basin-a-big", "pool/menu-heavy", "pool/menu-mellow"];
    expect(menuRuns(names).map((m) => [m.wave.label, m.run])).toEqual([
      ["Barrel", "pool/basin-a-big"],
      ["Heavy", "pool/menu-heavy"],
    ]);
  });

  it("takes an export where that is all there is, as on a static site", () => {
    expect(menuRuns(["menu-heavy", "export/menu-mellow-4m"]).map((m) => m.run)).toEqual(["export/menu-mellow-4m", "menu-heavy"]);
    expect(menuRuns(["pipeline"])).toEqual([]);
  });

  it("names each pool once", () => {
    expect(new Set(MENU.map((w) => w.pool)).size).toBe(MENU.length);
  });
});

describe("a switch between waves", () => {
  const run = (nx: number, ny: number, dx: number) => ({ header: { nx, ny, dx, dy: dx } }) as Run;

  it("keeps the view only between pools of one size, whatever their cells", () => {
    expect(sameBox(run(540, 240, 0.5), run(270, 120, 1))).toBe(true);
    expect(sameBox(run(540, 240, 0.5), run(540, 120, 0.5))).toBe(false);
  });

  it("lines the waves up by when each first breaks", () => {
    const pool = (...t: number[]) => ({ breakLine: t.map((at) => ({ t: at })) }) as Pool;
    expect(firstBreak(pool(18.4, 17.9, 30))).toBe(17.9);
    expect(firstBreak(pool())).toBeNull();
  });

  it("moves the camera with the break, and neither nearer nor higher", () => {
    const pose: Pose = { camera: [110, 1.3, 90], target: [100, 0.8, 80], lens: 26 };
    const moved = carried(pose, [101, 1, 79], [121, 0.4, 74]);
    expect(moved).toEqual({ camera: [130, 1.3, 85], target: [120, 0.8, 75], lens: 26 });
    expect(carried(moved, [121, 0.4, 74], [101, 1, 79])).toEqual(pose);
  });
});
