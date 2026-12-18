"""A 3D Basilisk run's water surface, for the viewer's 3D-run page (docs/viewer.md).

    uv run -q --python 3.12 --with numpy python tools/cfd_surface.py <basilisk run> <out>

`cases/v1-basilisk/pool-peel.c` writes the surface every 0.2 s as `facets-<t>.txt`: Basilisk's
`output_facets`, one polygon per cut cell (three to six corners, one per line, `x y z`, a blank line
after each). Each frame becomes a mesh the viewer reads straight into the GPU:

- the polygons are cut into triangles from their first corner;
- corners closer than WELD_M (an eighth of the finest cell) become one, so the mesh is joined
  where neighbouring cells' facets meet and can be shaded smoothly; triangles that shrink to a
  line are dropped;
- each corner gets the area-weighted mean of its triangles' normals, turned to point out of the
  water (up, on the still water far from the break).

`<out>/cfd.json` describes the run (the strip's width, the angle of its depth lines, the floor's
profile along x, the finest cell) and lists the frames; `<out>/surface-<n>.bin` holds one frame:
positions (float32, 3 per corner), normals (float32, 3 per corner), then triangles (uint32, 3
each), with the counts in cfd.json. Basilisk's axes are kept: x along the strip towards the
shore, y up from the still water, z across the strip.
"""

import argparse
import json
import re
from pathlib import Path

import numpy as np

WELD_M = 0.063 / 8


def read_facets(path: Path) -> tuple[np.ndarray, np.ndarray]:
    """The corners of every polygon and, per polygon, how many there are."""
    corners: list[list[float]] = []
    counts: list[int] = []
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
    return np.asarray(corners, dtype=np.float64), np.asarray(counts, dtype=np.int64)


def triangulate(counts: np.ndarray) -> np.ndarray:
    """Triangles (as corner numbers) fanned from each polygon's first corner."""
    starts = np.concatenate([[0], np.cumsum(counts)[:-1]])
    tris = []
    for k in range(1, int(counts.max()) - 1):
        has = counts > k + 1
        s = starts[has]
        tris.append(np.stack([s, s + k, s + k + 1], axis=1))
    return np.concatenate(tris)


def weld(points: np.ndarray, tris: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Join corners within WELD_M of each other; drop triangles left without area."""
    keys = np.round(points / WELD_M).astype(np.int64)
    _, first, inverse = np.unique(keys, axis=0, return_index=True, return_inverse=True)
    inverse = inverse.reshape(-1)
    tris = inverse[tris]
    whole = (tris[:, 0] != tris[:, 1]) & (tris[:, 1] != tris[:, 2]) & (tris[:, 0] != tris[:, 2])
    return points[first], tris[whole]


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
    files = sorted(run.glob("facets-*.txt"), key=lambda p: float(re.search(r"facets-(.*)\.txt", p.name)[1]))
    if not files:
        raise SystemExit(f"no facets-<t>.txt in {run}")
    out.mkdir(parents=True, exist_ok=True)
    frames = []
    for n, path in enumerate(files):
        t = float(re.search(r"facets-(.*)\.txt", path.name)[1])
        corners, counts = read_facets(path)
        points, tris = weld(corners, triangulate(counts))
        norm = normals(points, tris)
        # Basilisk orders each polygon's corners the same way round, but which way depends on how
        # the normal is defined: make the still water far offshore face up.
        far = points[:, 0] < 100
        if far.any() and norm[far, 1].mean() < 0:
            norm = -norm
            tris = tris[:, [0, 2, 1]]
        name = f"surface-{n:03d}.bin"
        with open(out / name, "wb") as f:
            f.write(points.astype("<f4").tobytes())
            f.write(norm.astype("<f4").tobytes())
            f.write(tris.astype("<u4").tobytes())
        frames.append({"t": t, "file": name, "vertices": len(points), "triangles": len(tris)})
        print(f"{path.name}: {len(counts)} facets, {len(points)} corners, {len(tris)} triangles")
    meta = {
        "source": run.name,
        "code": case.get("code", "basilisk"),
        "angle_deg": case["angle"],
        "width_m": case["width"],
        "finest_m": case["dx"],
        "profile": case["profile"],
        "coarse": case.get("coarse"),
        "frames": frames,
    }
    (out / "cfd.json").write_text(json.dumps(meta, indent=1))
    return meta


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("run", type=Path, help="a Basilisk run folder holding case.json and facets-<t>.txt")
    parser.add_argument("out", type=Path, help="the folder to write cfd.json and the frames to")
    args = parser.parse_args()
    convert(args.run, args.out)


if __name__ == "__main__":
    main()
