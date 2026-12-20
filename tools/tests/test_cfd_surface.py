"""The 3D surface converter must turn Basilisk's facets into one joined mesh with its normals up.

Two flat squares of still water side by side, as two cut cells would write them (a quad each, the
corners on their shared edge written twice, a hair apart), and a triangle, written either way
round: the mesh must join the shared corners, cut the quads into triangles, point every normal
up, and write the bytes the viewer reads (viewer/tests/cfd.test.ts reads the same layout). Small pieces are
split off as drops, and the rest smoothed with its edges held still.
"""

import json
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import cfd_surface  # noqa: E402

FACETS = """0 0 0
0 0 1
1 0 1
1 0 0

1 0 0
1.000001 0 1
2 0 1
2 0 0

2 0 0
2 0 1
3 0 0

"""


def reversed_facets() -> str:
    """The same polygons with their corners the other way round: normals down before the fix."""
    blocks = [b.splitlines() for b in FACETS.strip().split("\n\n")]
    return "\n\n".join("\n".join(reversed(b)) for b in blocks) + "\n\n"


def write_run(dir: Path, facets: str = FACETS) -> Path:
    run = dir / "run"
    run.mkdir()
    case = {"code": "basilisk", "angle": 20, "width": 1.0, "dx": 0.063, "profile": [[0, 8], [3, 8]]}
    (run / "case.json").write_text(json.dumps(case))
    (run / "facets-10.000.txt").write_text(facets)
    (run / "facets-10.200.txt").write_text(facets)
    return run


@pytest.mark.parametrize("facets", [FACETS, reversed_facets()], ids=["up", "down"])
def test_joins_cuts_and_points_up(tmp_path, facets):
    meta = cfd_surface.convert(write_run(tmp_path, facets), tmp_path / "out")
    assert [f["t"] for f in meta["frames"]] == [10.0, 10.2]
    f = meta["frames"][0]
    # Eleven corners written; the shared edge's and the triangle's own on x = 2 joined: 7 left.
    assert f["vertices"] == 7
    assert f["triangles"] == 2 + 2 + 1
    raw = (tmp_path / "out" / f["file"]).read_bytes()
    v, t = f["vertices"], f["triangles"]
    assert len(raw) == (6 * v + 3 * t) * 4
    pos = np.frombuffer(raw, "<f4", 3 * v).reshape(v, 3)
    nrm = np.frombuffer(raw, "<f4", 3 * v, 12 * v).reshape(v, 3)
    tri = np.frombuffer(raw, "<u4", 3 * t, 24 * v).reshape(t, 3)
    assert np.allclose(nrm, [0, 1, 0], atol=1e-6)
    assert tri.max() < v
    # Every triangle winds so that its own normal is up, as the corners' are.
    a, b, c = pos[tri[:, 0]], pos[tri[:, 1]], pos[tri[:, 2]]
    assert (np.cross(b - a, c - a)[:, 1] > 0).all()
    assert meta["angle_deg"] == 20 and meta["width_m"] == 1.0


def test_polygons_fan_from_their_first_corner():
    tris = cfd_surface.triangulate(np.array([3, 5]))
    assert tris.tolist() == [[0, 1, 2], [3, 4, 5], [3, 5, 6], [3, 6, 7]]


def test_speeds_and_one_file_per_process(tmp_path):
    """basin-peel.c under MPI: a speed on every line, each process's cells in a file of its own."""
    run = tmp_path / "run"
    run.mkdir()
    case = {"code": "basilisk", "angle": 66, "width": 256, "dx": 0.125, "profile": [[0, 6], [256, 6]],
            "turned_to": 40, "wave_speed": 8.97}
    (run / "case.json").write_text(json.dumps(case))
    # The first square on process 0, the second on process 1; the shared edge's corners are
    # written once by each, at speeds 2 and 4.
    (run / "facets-8.000-0.txt").write_text("0 0 0 1\n0 0 1 1\n1 0 1 2\n1 0 0 2\n\n")
    (run / "facets-8.000-1.txt").write_text("1 0 0 4\n1 0 1 4\n2 0 1 5\n2 0 0 5\n\n")
    meta = cfd_surface.convert(run, tmp_path / "out")
    assert meta["speeds"] and meta["turned_to_m"] == 40 and meta["wave_speed_ms"] == 8.97
    assert len(meta["frames"]) == 1
    f = meta["frames"][0]
    v, t = f["vertices"], f["triangles"]
    assert (v, t) == (6, 4)
    raw = (tmp_path / "out" / f["file"]).read_bytes()
    assert len(raw) == (7 * v + 3 * t) * 4
    pos = np.frombuffer(raw, "<f4", 3 * v).reshape(v, 3)
    speed = np.frombuffer(raw, "<f4", v, 24 * v)
    by_x = {round(float(x)): [] for x in pos[:, 0]}
    for x, s in zip(pos[:, 0], speed):
        by_x[round(float(x))].append(float(s))
    assert by_x == {0: [1, 1], 1: [3, 3], 2: [5, 5]}


def octahedron(centre, r, outward=True):
    """A closed piece, its triangles facing out (a drop) or in (a bubble)."""
    c = np.asarray(centre, float)
    pts = c + r * np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]], float)
    tris = np.array([[0, 2, 4], [2, 1, 4], [1, 3, 4], [3, 0, 4], [2, 0, 5], [1, 2, 5], [3, 1, 5], [0, 3, 5]])
    return pts, (tris if outward else tris[:, [0, 2, 1]])


def sheet(n=9, size=4.0):
    """A flat square of still water, n by n corners, triangles facing up."""
    xs = np.linspace(0, size, n)
    pts = np.array([[x, 0.0, z] for z in xs for x in xs])
    tris = []
    for j in range(n - 1):
        for i in range(n - 1):
            a = j * n + i
            tris += [[a, a + n, a + 1], [a + 1, a + n, a + n + 1]]
    return pts, np.array(tris)


def test_drops_are_kept_as_balls_and_bubbles_left_out():
    sp, st = sheet()
    dp, dt = octahedron([2, 2, 2], 0.2, outward=True)
    bp, bt = octahedron([2, -1, 2], 0.2, outward=False)
    pts = np.concatenate([sp, dp, bp])
    tris = np.concatenate([st, dt + len(sp), bt + len(sp) + len(dp)])
    speeds = np.concatenate([np.zeros(len(sp)), np.full(len(dp), 7.0), np.full(len(bp), 3.0)])
    p, t, s, drops = cfd_surface.split_drops(pts, tris, speeds)
    assert len(p) == len(sp) and len(t) == len(st) and t.max() == len(p) - 1
    assert np.allclose(p, sp) and (s == 0).all()
    assert drops.shape == (1, 5)
    x, y, z, r, v = drops[0]
    assert np.allclose([x, y, z], [2, 2, 2]) and v == 7.0
    # An octahedron of radius 0.2 has area 4√3·0.2²; the ball of that area is a little smaller.
    assert r == pytest.approx(np.sqrt(4 * np.sqrt(3) * 0.04 / (4 * np.pi)))


def test_smoothing_flattens_a_step_and_holds_the_edges():
    pts, tris = sheet()
    bumped = pts.copy()
    middle = 4 * 9 + 4
    bumped[middle, 1] = 0.5
    p, s = cfd_surface.smooth(bumped, tris, np.where(np.arange(len(pts)) == middle, 10.0, 0.0))
    assert p[middle, 1] < 0.2
    edge = (pts[:, 0] == 0) | (pts[:, 0] == 4) | (pts[:, 2] == 0) | (pts[:, 2] == 4)
    assert np.array_equal(p[edge], pts[edge])
    assert s[middle] < 4.0 and np.isclose(s.sum(), 10.0, rtol=0.3)



def test_small_gaps_are_closed_facing_up_and_the_outer_edge_is_not():
    pts, tris = sheet(size=0.8)  # corners 10 cm apart: the gap is 0.68 m round
    middle = 4 * 9 + 4
    holed = tris[~(tris == middle).any(axis=1)]
    closed = cfd_surface.close_gaps(pts, holed)
    # The six triangles round the middle corner went; its ring of six open edges gets four.
    assert len(closed) == len(holed) + 4
    _, count = cfd_surface.edges_of(closed)
    assert (count == 1).sum() == 4 * 8  # only the sheet's own outer edge is open
    a, b, c = pts[closed[:, 0]], pts[closed[:, 1]], pts[closed[:, 2]]
    assert (np.cross(b - a, c - a)[:, 1] > 0).all()
    # The same gap at 50 cm spacing is 3.4 m round: too big to be a seam, left open.
    big, big_tris = sheet()
    big_holed = big_tris[~(big_tris == middle).any(axis=1)]
    assert len(cfd_surface.close_gaps(big, big_holed)) == len(big_holed)


def test_a_crack_between_two_cells_is_stitched():
    """Two cells' facets whose shared edge's corners came out 6 cm apart (finest cell 12.5 cm)."""
    pts = np.array([[0, 0, 0], [0, 0, 1], [1, 0, 1], [1, 0, 0],
                    [1.06, 0, 0], [1.06, 0, 1], [2, 0, 1], [2, 0, 0]], float)
    tris = np.array([[0, 1, 2], [0, 2, 3], [4, 5, 6], [4, 6, 7]])
    first, label, t = cfd_surface.stitch(pts, tris, 0.7 * 0.125)
    assert len(first) == 6 and len(t) == 4
    _, count = cfd_surface.edges_of(t)
    assert (count == 2).sum() == 3  # each square's diagonal, and the edge they now share
