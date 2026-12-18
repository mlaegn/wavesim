"""A 3D Basilisk run's water surface, for the viewer's 3D-run page (docs/viewer.md).

    uv run -q --python 3.12 --with numpy python tools/cfd_surface.py <basilisk run> <out>

`cases/v1-basilisk/pool-peel.c` writes the surface every 0.2 s as `facets-<t>.txt`: Basilisk's
`output_facets`, one polygon per cut cell (three to six corners, one per line, `x y z`, a blank line
after each). `basin-peel.c` writes the same with a fourth number on each line, the speed of the
water in that cell, and under MPI one file per process (`facets-<t>-<rank>.txt`), which are read
together. Each frame becomes a mesh the viewer reads straight into the GPU:

- the polygons are cut into triangles from their first corner;
- corners closer than an eighth of the finest cell become one, so the mesh is joined where
  neighbouring cells' facets meet and can be shaded smoothly; triangles that shrink to a line are
  dropped; a joined corner's speed is the mean of the speeds written for it;
- each corner gets the area-weighted mean of its triangles' normals, turned to point out of the
  water (up, where the water is near its still level).

`<out>/cfd.json` describes the run (the strip's width, the angle of its depth lines and how far
along it they turn, the floor's profile along x, the finest cell, the wave's speed offshore) and
lists the frames; `<out>/surface-<n>.bin` holds one frame: positions (float32, 3 per corner),
normals (float32, 3 per corner), the speeds (float32, 1 per corner) if the run wrote them, then
triangles (uint32, 3 each), with the counts in cfd.json. Basilisk's axes are kept: x along the
strip towards the shore, y up from the still water, z across the strip.
"""

import argparse
import json
import re
from pathlib import Path

import numpy as np

FRAME = re.compile(r"facets-([0-9.]+?)(?:-(\d+))?\.txt$")


def read_facets(paths: list[Path]) -> tuple[np.ndarray, np.ndarray]:
    """The corners of every polygon in the files (x y z, and the speed if written) and, per
    polygon, how many there are."""
    corners: list[list[float]] = []
    counts: list[int] = []
    for path in paths:
        n = 0
        for line in path.read_text().splitlines():
            if line.strip():
                corners.append([float(v) for v in line.split()])
                n += 1
            elif n:
                counts.append(n)
                n = 0
        if n:
            counts.append(n)
    if len({len(c) for c in corners}) > 1:
        raise SystemExit(f"{paths[0].name}: lines of different lengths")
    return np.asarray(corners, dtype=np.float64), np.asarray(counts, dtype=np.int64)


def frames_in(run: Path) -> list[tuple[float, list[Path]]]:
    """The frames' times, each with its files (one, or one per process)."""
    by_time: dict[str, list[Path]] = {}
    for path in run.glob("facets-*.txt"):
        m = FRAME.match(path.name)
        if m:
            by_time.setdefault(m[1], []).append(path)
    return sorted((float(t), sorted(paths)) for t, paths in by_time.items())


def triangulate(counts: np.ndarray) -> np.ndarray:
    """Triangles (as corner numbers) fanned from each polygon's first corner."""
    starts = np.concatenate([[0], np.cumsum(counts)[:-1]])
    tris = []
    for k in range(1, int(counts.max()) - 1):
        has = counts > k + 1
        s = starts[has]
        tris.append(np.stack([s, s + k, s + k + 1], axis=1))
    return np.concatenate(tris)


def weld(points: np.ndarray, tris: np.ndarray, within: float, speeds: np.ndarray | None = None):
    """Join corners within `within` of each other (their speeds averaged); drop triangles left
    without area."""
    keys = np.round(points / within).astype(np.int64)
    _, first, inverse = np.unique(keys, axis=0, return_index=True, return_inverse=True)
    inverse = inverse.reshape(-1)
    joined = None
    if speeds is not None:
        joined = np.bincount(inverse, weights=speeds) / np.bincount(inverse)
    tris = inverse[tris]
    whole = (tris[:, 0] != tris[:, 1]) & (tris[:, 1] != tris[:, 2]) & (tris[:, 0] != tris[:, 2])
    return points[first], tris[whole], joined


def normals(points: np.ndarray, tris: np.ndarray) -> np.ndarray:
    """Area-weighted corner normals."""
    a, b, c = points[tris[:, 0]], points[tris[:, 1]], points[tris[:, 2]]
    face = np.cross(b - a, c - a)
    out = np.zeros_like(points)
    for k in range(3):
        np.add.at(out, tris[:, k], face)
    length = np.linalg.norm(out, axis=1, keepdims=True)
    out /= np.where(length > 0, length, 1)
    return out


def convert(run: Path, out: Path) -> dict:
    case = json.loads((run / "case.json").read_text())
    frames_found = frames_in(run)
    if not frames_found:
        raise SystemExit(f"no facets-<t>.txt in {run}")
    out.mkdir(parents=True, exist_ok=True)
    frames = []
    with_speeds = None
    for n, (t, paths) in enumerate(frames_found):
        corners, counts = read_facets(paths)
        has_speed = corners.shape[1] == 4
        if with_speeds is None:
            with_speeds = has_speed
        elif with_speeds != has_speed:
            raise SystemExit(f"{paths[0].name}: some frames have speeds and some do not")
        points, tris, speeds = weld(
            corners[:, :3], triangulate(counts), case["dx"] / 8, corners[:, 3] if has_speed else None
        )
        norm = normals(points, tris)
        # Basilisk orders each polygon's corners the same way round, but which way depends on how
        # the normal is defined: make the water near its still level face up.
        calm = np.abs(points[:, 1]) < 0.15
        if calm.any() and norm[calm, 1].mean() < 0:
            norm = -norm
            tris = tris[:, [0, 2, 1]]
        name = f"surface-{n:03d}.bin"
        with open(out / name, "wb") as f:
            f.write(points.astype("<f4").tobytes())
            f.write(norm.astype("<f4").tobytes())
            if speeds is not None:
                f.write(speeds.astype("<f4").tobytes())
            f.write(tris.astype("<u4").tobytes())
        frames.append({"t": t, "file": name, "vertices": len(points), "triangles": len(tris)})
        print(f"t {t:.3f}: {len(paths)} file(s), {len(counts)} facets, {len(points)} corners, {len(tris)} triangles")
    meta = {
        "source": run.name,
        "code": case.get("code", "basilisk"),
        "angle_deg": case["angle"],
        "width_m": case["width"],
        "finest_m": case["dx"],
        "profile": case["profile"],
        "coarse": case.get("coarse"),
        "turned_to_m": case.get("turned_to"),
        "band_m": case.get("band"),
        "wave_speed_ms": case.get("wave_speed"),
        "speeds": bool(with_speeds),
        "frames": frames,
    }
    (out / "cfd.json").write_text(json.dumps(meta, indent=1))
    return meta


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("run", type=Path, help="a Basilisk run folder holding case.json and facets-<t>[-<rank>].txt")
    parser.add_argument("out", type=Path, help="the folder to write cfd.json and the frames to")
    args = parser.parse_args()
    convert(args.run, args.out)


if __name__ == "__main__":
    main()
