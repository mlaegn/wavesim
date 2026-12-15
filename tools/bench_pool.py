"""One pool wave in wavesim, FUNWAVE-TVD and SWASH, measured the same way (docs/pool/plan.md, step 12).

    prepare <wavesim run> <out>           inputs for both models on wavesim's own grid and floor
    convert funwave|swash <model output> <wavesim run> <out>
                                          the model's surface as a wavesim run, for `wavesim pool measure`
    crest <run>                           the incoming crest on the flat, kept in <run>/crest.json
    compare <wavesim run> <funwave run> <swash run> [--summary file]
                                          the three break lines side by side, against the bounds

Each model's frames become a wavesim run of the same grid, and `wavesim pool measure` reads all three
the same way, wavesim's own included: where each row breaks, how fast the break runs along the reef,
and how high the wave is there. `.github/workflows/bench.yml` runs it all on GitHub's machines.

The wave. wavesim's modules push water in at the wall `x = 0`, as much per metre as a solitary wave
carries past a point: `q(t) = c H sech^2(k c (t - t0))`. SWASH takes exactly that, as a discharge
through its west boundary. FUNWAVE-TVD sends a solitary wave in from its left boundary
(`WAVEMAKER = LEF_SOL`), the shape of its own equations. The crest each brings is measured on the flat
floor, 15 m from the wall, and reported beside the rest.
"""

import argparse
import json
import math
import re
import shutil
import sys
from pathlib import Path

import numpy as np

G = 9.81
# Bounds set before the first runs (plan, step 12): on the reef's arm, every row's break point within
# 2 m, the median peel speed and the median height at the break within 10%.
BREAK_M, PEEL, HEIGHT = 2.0, 0.10, 0.10
# The arm: away from the reef's point and the far wall, where the break line bends.
ARM_FROM_M, ARM_WALL_M = 15.0, 5.0
# Where the incoming crest is read: on the flat floor, past where FUNWAVE-TVD's wave starts.
FLAT_X_M = 50.0
# FUNWAVE-TVD's solitary wave starts whole at t = 0, its crest this far from the wall (INI_SOL): its
# wall sets the surface alone (LEF_SOL), and gave a wave of 0.85 m for 1.2. Its clock is then set so
# that its crest passes here when wavesim's does.
FUNWAVE_START_M = 35.0
# The push is followed this many of the solitary wave's time scales either side of its peak, as
# wavesim's modules follow it (`PUSH_REACH` in crates/wavesim/src/pool/spec.rs).
PUSH_REACH = 5.0

HERE = Path(__file__).resolve().parent
CASES = HERE.parent / "cases" / "bench-pool"


def read_run(run: Path):
    header = json.loads((run / "run.json").read_text())
    nx, ny = header["nx"], header["ny"]
    bed = np.fromfile(run / header["bed"], "<f4").reshape(ny, nx)
    return header, bed


def frames(run: Path, header) -> np.ndarray:
    nx, ny, fields = header["nx"], header["ny"], header["fields"]
    data = np.fromfile(run / header["frames"], "<f4").reshape(header["frame_count"], len(fields), ny, nx)
    return data[:, fields.index("eta")]


def celerity(spec) -> float:
    """A solitary wave's speed, sqrt(g (d + H))."""
    return math.sqrt(G * (spec["depth_m"] + spec["wave"]["height_m"]))


def push(spec) -> tuple[np.ndarray, np.ndarray]:
    """The discharge per metre wavesim's modules push in, fired together: times and values."""
    h, d = spec["wave"]["height_m"], spec["depth_m"]
    c = celerity(spec)
    rate = math.sqrt(3 * h / (4 * d * d * (d + h))) * c
    peak = PUSH_REACH / rate
    t = np.arange(0.0, 2 * peak + 1e-9, 0.02)
    return t, c * h / np.cosh(rate * (t - peak)) ** 2


def hhmmss(t: float) -> str:
    """SWASH's time code 7, `hhmmss.mmm`."""
    whole = int(t)
    ms = round((t - whole) * 1000)
    if ms == 1000:
        whole, ms = whole + 1, 0
    return f"{whole // 3600:02d}{whole // 60 % 60:02d}{whole % 60:02d}.{ms:03d}"


def fill(template: Path, values: dict) -> str:
    text = template.read_text()
    for key, value in values.items():
        text = text.replace("{" + key + "}", str(value))
    left = re.findall(r"\{[a-z_]+\}", text)
    if left:
        raise SystemExit(f"{template}: nothing to fill {left} with")
    return text


def prepare(run: Path, out: Path, total_s: float, every_s: float, funwave_switch: float = 0.8) -> None:
    """FUNWAVE-TVD and SWASH inputs for the wave in a wavesim run. `funwave_switch` is FUNWAVE-TVD's
    SWE_ETA_DEP: it drops its dispersive terms in a cell where the surface stands more than this
    times the still depth. 0.8 is its default; anything else is a diagnostic, not the benchmark."""
    header, bed = read_run(run)
    spec = header["waves"]["pool_spec"]
    if spec["modules"].get("delay_s", 0.0) != 0.0:
        raise SystemExit("the modules fire in turn: only a wave made all at once is benchmarked")
    ny, nx = bed.shape
    dx = header["dx"]
    depth = -bed.astype(np.float64)
    beach = spec["beach"]["width_m"] if spec.get("beach") else 0.0
    t, q = push(spec)
    values = {
        "name": spec["name"], "nx": nx, "ny": ny, "dx": dx, "total_s": total_s, "every_s": every_s,
        "height_m": spec["wave"]["height_m"], "depth_m": spec["depth_m"], "beach_m": beach,
        "start_m": FUNWAVE_START_M, "swe_eta_dep": funwave_switch,
        # SWASH's grid has its points at wavesim's cell centres.
        "x0": dx / 2, "y0": dx / 2, "xlen": (nx - 1) * dx, "ylen": (ny - 1) * dx,
        "mx": nx - 1, "my": ny - 1, "end": hhmmss(total_s),
    }
    fw, sw = out / "funwave", out / "swash"
    fw.mkdir(parents=True, exist_ok=True)
    sw.mkdir(parents=True, exist_ok=True)
    # Both read rows from the south (y = 0) up, x along each, depth positive downward.
    np.savetxt(fw / "depth.txt", depth, fmt="%.4f")
    np.savetxt(sw / "bottom.txt", depth, fmt="%.4f")
    (fw / "input.txt").write_text(fill(CASES / "funwave.txt", values))
    (sw / "pool.sws").write_text(fill(CASES / "swash.sws", values))
    (sw / "west.bnd").write_text("".join(f"{hhmmss(a)} {b:.6f}\n" for a, b in zip(t, q)))
    print(f"wrote {fw} and {sw}: {nx} x {ny} cells of {dx} m, {total_s} s, frames {every_s} s apart")


def funwave_frames(folder: Path, nx: int, ny: int, every_s: float):
    """FUNWAVE-TVD's `eta_00000`, `eta_00001`, ... in binary: raw doubles, x fastest, south first.
    It writes a frame at the first step past each `every_s`, and says when in what it prints
    (`PRINTING FILE NO. n TIME/TOTAL: t`), kept in `funwave.log`; without that, frame `k` is taken
    to be at `k * every_s`, a step early at most."""
    files = sorted(folder.glob("eta_[0-9][0-9][0-9][0-9][0-9]"))
    if not files:
        raise SystemExit(f"{folder}: no eta_ files")
    out = []
    for f in files:
        raw = np.fromfile(f, "<f8")
        if raw.size != nx * ny:
            raise SystemExit(f"{f}: {raw.size} values, not {nx} x {ny}")
        out.append(raw.reshape(ny, nx))
    numbers = [int(f.name.split("_")[1]) for f in files]
    said = {}
    log = folder / "funwave.log"
    if log.exists():
        for m in re.finditer(r"PRINTING FILE NO\.\s*(\d+)\s+TIME/TOTAL:\s*([-+.\dEe]+)", log.read_text()):
            said[int(m.group(1))] = float(m.group(2))
    return np.array([said.get(n, n * every_s) for n in numbers]), np.stack(out)


def swash_frames(folder: Path, bed: np.ndarray):
    """SWASH's `eta.mat`: one `Watlev_hhmmss_mmm` per frame. Its bottom, `bed.mat`, says which way up
    the arrays are."""
    from scipy.io import loadmat

    ny, nx = bed.shape
    mat = loadmat(folder / "eta.mat")
    names = sorted(k for k in mat if k.startswith("Watlev_"))
    if not names:
        raise SystemExit(f"{folder / 'eta.mat'}: no Watlev_ fields")

    def when(name: str) -> float:
        _, hms, ms = name.split("_")
        return int(hms[:2]) * 3600 + int(hms[2:4]) * 60 + int(hms[4:6]) + int(ms) / 1000

    bottom = next(v for k, v in loadmat(folder / "bed.mat").items() if k.startswith("Botlev"))
    if bottom.shape == (nx, ny):
        turn = np.transpose
    elif bottom.shape == (ny, nx):
        turn = np.asarray
    else:
        raise SystemExit(f"SWASH's bottom is {bottom.shape}, not {ny} x {nx}")
    bottom = turn(bottom)
    if np.abs(bottom[::-1] - (-bed)).max() < np.abs(bottom - (-bed)).max():
        flip = True
    else:
        flip = False
    worst = np.abs((bottom[::-1] if flip else bottom) - (-bed)).max()
    if worst > 0.01:
        raise SystemExit(f"SWASH's bottom is up to {worst:.3f} m off the pool's")
    eta = np.stack([turn(mat[n])[::-1] if flip else turn(mat[n]) for n in names])
    return np.array([when(n) for n in names]), eta


def convert(model: str, output: Path, run: Path, out: Path, every_s: float) -> None:
    header, bed = read_run(run)
    ny, nx = bed.shape
    if model == "funwave":
        times, eta = funwave_frames(output, nx, ny, every_s)
        # Its crest starts at FUNWAVE_START_M; wavesim's passes there later.
        passes = json.loads((run / "crest.json").read_text())["passes_start_s"]
        times = times + passes
        about = "FUNWAVE-TVD, fully nonlinear Boussinesq, shock-capturing breaking"
    else:
        times, eta = swash_frames(output, bed)
        about = "SWASH, non-hydrostatic, 2 layers, its breaking switch"
    # Where the water is dry a run's surface is its bed.
    eta = np.where(eta < -50, bed, eta)
    eta = np.maximum(eta, bed)
    out.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(run / header["bed"], out / "bed.f32")
    eta.astype("<f4").tofile(out / "frames.f32")
    waves = dict(header["waves"], model=about, converted_from=str(output))
    new = dict(header, name=f"{header['name']}-{model}", fields=["eta"], frame_count=len(times),
               times=[float(t) for t in times], waves=waves, bed="bed.f32", frames="frames.f32",
               source={"model": model})
    for key in ("stats", "pool"):
        new.pop(key, None)
    (out / "run.json").write_text(json.dumps(new, indent=1) + "\n")
    print(f"wrote {out}: {len(times)} frames from {times[0]:.2f} to {times[-1]:.2f} s")


def incoming(run: Path) -> float:
    """The crest on the flat floor, FLAT_X_M from the wall, averaged across the pool."""
    header, _ = read_run(run)
    i = min(int(FLAT_X_M / header["dx"]), header["nx"] - 1)
    return float(frames(run, header)[:, :, i].max(axis=0).mean())


def passes(run: Path, x_m: float) -> float:
    """When the crest passes `x_m`, averaged across the pool."""
    header, _ = read_run(run)
    i = min(int(x_m / header["dx"]), header["nx"] - 1)
    times = np.array(header["times"], float)
    return float(times[frames(run, header)[:, :, i].argmax(axis=0)].mean())


ROWS_Y_M = (20.0, 35.0, 50.0)


def rows(run: Path) -> str:
    """The surface along three rows of the arm at every frame, kept in `rows.npz` to look at, and a
    line per row: the steepest front it reached and where, and the highest surface over the reef."""
    header, bed = read_run(run)
    eta = frames(run, header)
    dx, ny = header["dx"], header["ny"]
    times = np.array(header["times"], float)
    kept, lines = {"times": times, "x_m": (np.arange(header["nx"]) + 0.5) * dx}, []
    for y in ROWS_Y_M:
        j = min(int(y / header["dy"]), ny - 1)
        row = eta[:, j, :]
        kept[f"eta_{y:.0f}"], kept[f"bed_{y:.0f}"] = row, bed[j]
        # The front faces down-pool: the surface falls with x where the wave runs in.
        wet = (row[:, 1:] - bed[j][1:]) > 0.05
        front = np.where(wet, -(row[:, 1:] - row[:, :-1]) / dx, 0.0)
        k, i = np.unravel_index(np.argmax(front), front.shape)
        lines.append(f"row y = {y:.0f} m: steepest front {np.degrees(np.arctan(front[k, i])):.1f} degrees "
                     f"at x = {(i + 1) * dx:.1f} m, t = {times[k]:.2f} s; highest surface {row.max():.3f} m")
    np.savez_compressed(run / "rows.npz", **kept)
    return "\n".join(f"{run}: {line}" for line in lines)


def crest_of(run: Path) -> float:
    """The incoming crest, from `crest.json` if `crest` wrote one, or from the frames."""
    kept = run / "crest.json"
    return json.loads(kept.read_text())["crest_m"] if kept.exists() else incoming(run)


def arm(points, width: float):
    return {round(p["y_m"], 3): p for p in points if p and ARM_FROM_M <= p["y_m"] <= width - ARM_WALL_M}


def compare(runs: dict, summary: Path | None) -> bool:
    measured = {k: json.loads((r / "measured.json").read_text()) for k, r in runs.items()}
    width = json.loads((runs["wavesim"] / "run.json").read_text())["waves"]["pool_spec"]["width_m"]
    lines = {k: arm(m["break_line"], width) for k, m in measured.items()}
    rows = sorted(set.intersection(*(set(v) for v in lines.values())))
    if not rows:
        raise SystemExit("no row of the arm breaks in all three")

    def median(name, model):
        v = [abs(lines[model][y][name]) for y in rows if lines[model][y][name] is not None]
        return float(np.median(v)) if v else float("nan")

    report, ok = [], True
    steep = {m.get("steep_deg") for m in measured.values()}
    if len(steep) != 1:
        raise SystemExit(f"the three are measured at different front slopes: {sorted(map(str, steep))}")
    steep = steep.pop()
    report.append(f"On the reef's arm, {ARM_FROM_M:.0f} m from the point to {ARM_WALL_M:.0f} m from the "
                  f"wall: {len(rows)} rows that break in all three, a front of {steep} degrees counting "
                  f"as breaking.\n")
    report.append("| | wavesim | FUNWAVE-TVD | SWASH |")
    report.append("|---|---|---|---|")
    crest = {k: crest_of(r) for k, r in runs.items()}
    report.append(f"| Crest on the flat, {FLAT_X_M:.0f} m in | " + " | ".join(f"{crest[k]:.3f} m" for k in runs) + " |")
    peel = {k: median("peel_speed_ms", k) for k in runs}
    report.append("| Peel speed (median) | " + " | ".join(f"{peel[k]:.2f} m/s" for k in runs) + " |")
    height = {k: median("height_m", k) for k in runs}
    report.append("| Height at the break (median) | " + " | ".join(f"{height[k]:.3f} m" for k in runs) + " |")
    depth = {k: median("depth_m", k) for k in runs}
    report.append("| Depth at the break (median) | " + " | ".join(f"{depth[k]:.2f} m" for k in runs) + " |")
    lag = {k: float(np.median([lines[k][y]["t_s"] - lines["wavesim"][y]["t_s"] for y in rows])) for k in runs}
    report.append("| Breaks later than wavesim (median) | " + " | ".join(f"{lag[k]:+.2f} s" for k in runs) + " |")
    report.append("")
    report.append(f"Bounds, set before the runs: every row's break point within {BREAK_M:.0f} m, the median "
                  f"peel speed and height at the break within {PEEL:.0%} and {HEIGHT:.0%}.\n")
    report.append("| Against wavesim | Break point, worst row | Median | Peel speed | Height at the break | Within the bounds |")
    report.append("|---|---|---|---|---|---|")
    for k in runs:
        if k == "wavesim":
            continue
        apart = [abs(lines[k][y]["x_m"] - lines["wavesim"][y]["x_m"]) for y in rows]
        p = peel[k] / peel["wavesim"] - 1
        h = height[k] / height["wavesim"] - 1
        within = max(apart) <= BREAK_M and abs(p) <= PEEL and abs(h) <= HEIGHT
        ok &= within
        report.append(f"| {k} | {max(apart):.2f} m | {np.median(apart):.2f} m | {p:+.1%} | {h:+.1%} | "
                      f"{'yes' if within else 'no'} |")
    own = runs["wavesim"] / "measured-30.json"
    if own.exists():
        line = arm(json.loads(own.read_text())["break_line"], width)
        at = [y for y in rows if y in line]
        ahead = [line[y]["x_m"] - lines["wavesim"][y]["x_m"] for y in at]
        own_peel = [abs(line[y]["peel_speed_ms"]) for y in at if line[y]["peel_speed_ms"] is not None]
        report.append("")
        report.append(f"wavesim at its own front of 30 degrees, on {len(at)} of those rows: it breaks "
                      f"{np.median(ahead):.2f} m further in (median), peeling at "
                      f"{np.median(own_peel):.2f} m/s.")
    text = "\n".join(report) + "\n"
    print(text)
    if summary:
        with summary.open("a") as f:
            f.write("## Basin A in three models\n\n" + text)
    (runs["wavesim"].parent / "bench.json").write_text(json.dumps({
        "rows": rows, "crest_m": crest, "peel_ms": peel, "height_m": height, "depth_m": depth,
        "later_s": lag, "within": ok, "steep_deg": steep,
        "bounds": {"break_m": BREAK_M, "peel": PEEL, "height": HEIGHT},
    }, indent=1) + "\n")
    return ok


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="what", required=True)
    a = sub.add_parser("prepare")
    a.add_argument("run", type=Path)
    a.add_argument("out", type=Path)
    a.add_argument("--total", type=float, default=35.0)
    a.add_argument("--every", type=float, default=0.05)
    a.add_argument("--funwave-switch", type=float, default=0.8)
    b = sub.add_parser("convert")
    b.add_argument("model", choices=["funwave", "swash"])
    b.add_argument("output", type=Path)
    b.add_argument("run", type=Path)
    b.add_argument("out", type=Path)
    b.add_argument("--every", type=float, default=0.05)
    d = sub.add_parser("crest")
    d.add_argument("run", type=Path)
    c = sub.add_parser("compare")
    c.add_argument("wavesim", type=Path)
    c.add_argument("funwave", type=Path)
    c.add_argument("swash", type=Path)
    c.add_argument("--summary", type=Path)
    args = p.parse_args(argv)
    if args.what == "prepare":
        prepare(args.run, args.out, args.total, args.every, args.funwave_switch)
    elif args.what == "convert":
        convert(args.model, args.output, args.run, args.out, args.every)
    elif args.what == "crest":
        crest = incoming(args.run)
        (args.run / "crest.json").write_text(json.dumps({
            "crest_m": crest, "at_x_m": FLAT_X_M,
            "passes_start_s": passes(args.run, FUNWAVE_START_M), "start_m": FUNWAVE_START_M}) + "\n")
        print(f"{args.run}: the crest is {crest:.3f} m on the flat, {FLAT_X_M:.0f} m in")
        print(rows(args.run))
    else:
        runs = {"wavesim": args.wavesim, "funwave": args.funwave, "swash": args.swash}
        return 0 if compare(runs, args.summary) else 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
