"""A 3D Basilisk run's water surface, for the viewer's 3D-run page (docs/viewer.md).

    uv run -q --python 3.12 --with numpy --with scipy python tools/cfd_surface.py <basilisk run> <out>

`cases/v1-basilisk/pool-peel.c` writes the surface every 0.2 s as `facets-<t>.txt`: Basilisk's
`output_facets`, one polygon per cut cell (three to six corners, one per line, `x y z`, a blank line
after each). `basin-peel.c` writes the same with a fourth number on each line, the speed of the
water in that cell, and under MPI one file per process (`facets-<t>-<rank>.txt`), which are read
together. Each frame becomes a mesh the viewer reads straight into the GPU:

- the polygons are cut into triangles from their first corner;
- corners closer than a quarter of the finest cell become one (in chains), so the mesh is joined
  where neighbouring cells' facets meet and can be shaded smoothly; triangles that shrink to a line are
  dropped; a joined corner's speed is the mean of the speeds written for it;
- cracks are stitched: neighbouring cells' facets are cut separately and do not always meet, by
  up to about half a cell, so corners on open edges within 0.7 of the finest cell of each other
  are joined too. Through those cracks the lip showed the black sky behind it as dark specks;
- the water is turned to face out (up, where it is near its still level);
- small gaps left are closed: a loop of at most 16 open edges, under a metre round, is filled
  with triangles;
- pieces smaller than a metre across are taken out of the mesh. A piece facing outwards is a drop
  of spray and is kept as a ball (its centre, the radius of a sphere of its area, its mean speed);
  one facing inwards is a bubble of air under the water and is left out;
- the rest is smoothed (Taubin's λ|μ filter, which does not shrink it): the facets are flat per
  cell, so at a few cells per metre the surface shows the cells as steps. Corners on an open
  edge stay where they are: the run's walls, and the many seams where neighbouring cells' facets
  do not quite meet (cells of different sizes), which would open into cracks if moved. The speeds
  are smoothed the same way;
- each corner gets the area-weighted mean of its triangles' normals.

`<out>/cfd.json` describes the run (the strip's width, the angle of its depth lines and how far
along it they turn, the floor's profile along x, the finest cell, the wave's speed offshore) and
lists the frames; `<out>/surface-<n>.bin` holds one frame: positions (float32, 3 per corner),
normals (float32, 3 per corner), the speeds (float32, 1 per corner) if the run wrote them,
triangles (uint32, 3 each), then the drops (float32, 5 each: x, y, z, radius, speed), with the
counts in cfd.json. Basilisk's axes are kept: x along the
strip towards the shore, y up from the still water, z across the strip.
"""

import argparse
import json
import re
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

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
    without area. Corners are joined by distance, in chains: rounding them to a grid instead
    leaves two corners a hair apart unjoined whenever a grid line falls between them, which left
    a quarter of the edges open."""
    pairs = cKDTree(points).query_pairs(within, output_type="ndarray")
    n = len(points)
    graph = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(n, n))
    _, inverse = connected_components(graph, directed=False)
    _, first = np.unique(inverse, return_index=True)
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


#: Pieces of surface smaller than this across are drops or bubbles, not the wave.
DROP_M = 1.0
#: Taubin's two steps, and how many times each pair is applied.
TAUBIN = (0.5, -0.53, 6)


def edges_of(tris: np.ndarray) -> np.ndarray:
    """Every edge once, as (smaller corner, larger corner), and how many triangles share it."""
    e = np.sort(np.concatenate([tris[:, [0, 1]], tris[:, [1, 2]], tris[:, [2, 0]]]), axis=1)
    return np.unique(e, axis=0, return_counts=True)


#: Corners on open edges this close, as a share of the finest cell, are stitched together.
STITCH = 0.7


def stitch(points: np.ndarray, tris: np.ndarray, within: float):
    """Join corners on open edges within `within` of each other (in chains), and drop the
    triangles left without area. Returns the corners kept and, for every corner, its new number."""
    n = len(points)
    e, count = edges_of(tris)
    rim = np.unique(e[count == 1].reshape(-1))
    pairs = cKDTree(points[rim]).query_pairs(within, output_type="ndarray")
    graph = coo_matrix((np.ones(len(pairs)), (rim[pairs[:, 0]], rim[pairs[:, 1]])), shape=(n, n))
    _, label = connected_components(graph, directed=False)
    _, first = np.unique(label, return_index=True)
    t = label[tris]
    whole = (t[:, 0] != t[:, 1]) & (t[:, 1] != t[:, 2]) & (t[:, 0] != t[:, 2])
    return first, label, t[whole]


#: The largest gap closed: its open edges, and its length round.
GAP_EDGES = 16
GAP_M = 1.0


def close_gaps(points, tris):
    """The triangles with every small gap filled: each loop of open edges (followed the way the
    triangles beside it run) of at most GAP_EDGES edges and GAP_M round, fanned from its first
    corner and wound to face the way its neighbours do. Loops through a corner where two open
    edges leave are left alone."""
    directed = np.concatenate([tris[:, [0, 1]], tris[:, [1, 2]], tris[:, [2, 0]]])
    e, count = edges_of(tris)
    open_set = {(int(a), int(b)) for a, b in e[count == 1]}
    nxt: dict[int, int] = {}
    branching: set[int] = set()
    for a, b in directed:
        a, b = int(a), int(b)
        if (min(a, b), max(a, b)) in open_set:
            if a in nxt:
                branching.add(a)
            nxt[a] = b
    seen: set[int] = set()
    fill = []
    for start in nxt:
        if start in seen or start in branching:
            continue
        loop = [start]
        v = nxt[start]
        while v != start and v in nxt and v not in branching and v not in seen and len(loop) <= GAP_EDGES:
            loop.append(v)
            v = nxt[v]
        seen.update(loop)
        if v != start or len(loop) < 3 or len(loop) > GAP_EDGES:
            continue
        ring = points[loop]
        if np.linalg.norm(ring - np.roll(ring, -1, axis=0), axis=1).sum() > GAP_M:
            continue
        # The loop runs as the triangles beside it do, so a triangle filling it runs backwards.
        fill += [[loop[0], loop[i + 1], loop[i]] for i in range(1, len(loop) - 1)]
    if not fill:
        return tris
    return np.concatenate([tris, np.asarray(fill, dtype=tris.dtype)])


def split_drops(points, tris, speeds):
    """The mesh without the pieces under DROP_M across, its corners renumbered, and the drops
    among those pieces: x, y, z, radius, speed (0 if the run has no speeds)."""
    n = len(points)
    graph = coo_matrix((np.ones(3 * len(tris)), (tris.reshape(-1), np.roll(tris, 1, axis=1).reshape(-1))), shape=(n, n))
    _, label = connected_components(graph, directed=False)
    used = np.zeros(n, bool)
    used[tris] = True
    lo = np.full((label.max() + 1, 3), np.inf)
    hi = np.full((label.max() + 1, 3), -np.inf)
    np.minimum.at(lo, label[used], points[used])
    np.maximum.at(hi, label[used], points[used])
    small = (hi - lo).max(axis=1) < DROP_M
    tri_label = label[tris[:, 0]]
    in_small = small[tri_label]
    drops = []
    if in_small.any():
        a, b, c = (points[tris[in_small, k]] for k in range(3))
        cross = np.cross(b - a, c - a)
        area = 0.5 * np.linalg.norm(cross, axis=1)
        mid = (a + b + c) / 3
        lab = tri_label[in_small]
        for piece in np.unique(lab):
            m = lab == piece
            total = area[m].sum()
            if total <= 0:
                continue
            centre = (mid[m] * area[m, None]).sum(axis=0) / total
            # Facing out of the water: outwards for a drop, inwards for a bubble.
            if np.einsum("ij,ij->", cross[m], mid[m] - centre) <= 0:
                continue
            corners = np.unique(tris[in_small][m])
            speed = float(speeds[corners].mean()) if speeds is not None else 0.0
            drops.append([*centre, np.sqrt(total / (4 * np.pi)), speed])
    keep = tris[~in_small]
    old = np.unique(keep)
    new = np.full(n, -1)
    new[old] = np.arange(len(old))
    return (
        points[old],
        new[keep],
        speeds[old] if speeds is not None else None,
        np.asarray(drops, dtype=np.float64).reshape(-1, 5),
    )


def smooth(points, tris, speeds):
    """Taubin's smoothing of the corners (and the speeds), the mesh's open edges held still."""
    n = len(points)
    e, count = edges_of(tris)
    rows = np.concatenate([e[:, 0], e[:, 1]])
    cols = np.concatenate([e[:, 1], e[:, 0]])
    adj = coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, n)).tocsr()
    degree = np.asarray(adj.sum(axis=1)).reshape(-1)
    free = degree > 0
    free[e[count == 1].reshape(-1)] = False
    step = np.where(free, 1 / np.maximum(degree, 1), 0)[:, None]
    p = points.copy()
    s = speeds[:, None].copy() if speeds is not None else None
    lam, mu, times = TAUBIN
    for _ in range(times):
        for k in (lam, mu):
            p = p + k * (step * (adj @ p) - np.where(free[:, None], p, 0))
            if s is not None:
                s = s + k * (step * (adj @ s) - np.where(free[:, None], s, 0))
    return p, (s.reshape(-1) if s is not None else None)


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
            corners[:, :3], triangulate(counts), case["dx"] / 4, corners[:, 3] if has_speed else None
        )
        first, label, tris = stitch(points, tris, STITCH * case["dx"])
        if speeds is not None:
            speeds = np.bincount(label, weights=speeds) / np.bincount(label)
        points = points[first]
        norm = normals(points, tris)
        # Basilisk orders each polygon's corners the same way round, but which way depends on how
        # the normal is defined: make the water near its still level face up.
        calm = np.abs(points[:, 1]) < 0.15
        if calm.any() and norm[calm, 1].mean() < 0:
            tris = tris[:, [0, 2, 1]]
        tris = close_gaps(points, tris)
        points, tris, speeds, drops = split_drops(points, tris, speeds)
        points, speeds = smooth(points, tris, speeds)
        norm = normals(points, tris)
        name = f"surface-{n:03d}.bin"
        with open(out / name, "wb") as f:
            f.write(points.astype("<f4").tobytes())
            f.write(norm.astype("<f4").tobytes())
            if speeds is not None:
                f.write(speeds.astype("<f4").tobytes())
            f.write(tris.astype("<u4").tobytes())
            f.write(drops.astype("<f4").tobytes())
        frames.append({"t": t, "file": name, "vertices": len(points), "triangles": len(tris), "drops": len(drops)})
        print(f"t {t:.3f}: {len(paths)} file(s), {len(counts)} facets, {len(points)} corners, "
              f"{len(tris)} triangles, {len(drops)} drops")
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
