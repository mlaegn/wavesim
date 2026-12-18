"""The 3D surface converter must turn Basilisk's facets into one joined mesh with its normals up.

Two flat squares of still water side by side, as two cut cells would write them (a quad each, the
corners on their shared edge written twice, a hair apart), and a triangle, written either way
round: the mesh must join the shared corners, cut the quads into triangles, point every normal
up, and write the bytes the viewer reads (viewer/tests/cfd.test.ts reads the same layout).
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
