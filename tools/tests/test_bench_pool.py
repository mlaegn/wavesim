"""The pool benchmark's tool must hand both models wavesim's own pool, and read their surfaces back
as wavesim runs without turning or shifting them.

A made-up pool run 12 x 8 cells, its floor sloping along x and y so that a flip shows. Each model's
output is made up from a known surface, written the way that model writes it.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import bench_pool  # noqa: E402

NX, NY, DX = 12, 8, 0.5
SPEC = {
    "name": "tiny", "depth_m": 4.0, "width_m": NY * DX, "wave": {"height_m": 1.2},
    "modules": {"count": 4, "delay_s": 0.0}, "beach": {"width_m": 2.0, "strength": 1.5},
}


def surface(t: float) -> np.ndarray:
    x = (np.arange(NX) + 0.5) * DX
    y = (np.arange(NY) + 0.5) * DX
    return (0.1 * np.sin(x - t)[None, :] + 0.01 * y[:, None]).astype("<f4")


def wavesim_run(dir: Path) -> np.ndarray:
    dir.mkdir()
    x = (np.arange(NX) + 0.5) * DX
    y = (np.arange(NY) + 0.5) * DX
    bed = -(4.0 - 0.2 * x[None, :] - 0.05 * y[:, None]).astype("<f4")
    bed.tofile(dir / "bed.f32")
    np.stack([surface(0.0), surface(0.5)]).tofile(dir / "frames.f32")
    (dir / "run.json").write_text(json.dumps({
        "format": "wavesim-run", "version": 1, "name": "tiny", "nx": NX, "ny": NY, "dx": DX, "dy": DX,
        "bed": "bed.f32", "frames": "frames.f32", "fields": ["eta"], "dtype": "f32-le",
        "layout": "row-major, y outer", "frame_count": 2, "times": [0.0, 0.5], "frame": {},
        "waves": {"pool_spec": SPEC}, "pool": {"break_line": []},
    }))
    return bed


def test_the_push_is_a_solitary_wave_s_flux():
    t, q = bench_pool.push(SPEC)
    c = np.sqrt(9.81 * 5.2)
    assert q.max() == pytest.approx(c * 1.2, rel=1e-4)
    # As much water as the solitary wave holds per metre of crest, 2 H / k with wavesim's
    # k = sqrt(3 H / (4 d^2 (d + H))), less the sliver of its tails past five time scales.
    held = 2 * 1.2 / np.sqrt(3 * 1.2 / (4 * 16 * 5.2))
    assert np.trapezoid(q, t) == pytest.approx(held, rel=2e-3)


def test_swash_s_time_code():
    assert bench_pool.hhmmss(0.0) == "000000.000"
    assert bench_pool.hhmmss(12.35) == "000012.350"
    assert bench_pool.hhmmss(3725.9999) == "010206.000"


def test_both_models_get_wavesim_s_floor_and_wave(tmp_path):
    bed = wavesim_run(tmp_path / "run")
    bench_pool.prepare(tmp_path / "run", tmp_path / "in", 10.0, 0.05)
    for f in ("funwave/depth.txt", "swash/bottom.txt"):
        depth = np.loadtxt(tmp_path / "in" / f)
        np.testing.assert_allclose(depth, -bed, atol=1e-4)
    fw = (tmp_path / "in/funwave/input.txt").read_text()
    for line in ("Mglob = 12", "Nglob = 8", "DX = 0.5", "AMP = 1.2", "DEP = 4.0", "Sponge_east_width = 2.0",
                 "PLOT_INTV = 0.05", "TOTAL_TIME = 10.0"):
        assert line in fw
    assert "WAVEMAKER = INI_SOL" in fw and f"XWAVEMAKER = {bench_pool.FUNWAVE_START_M}" in fw
    assert "SWE_ETA_DEP = 0.8\n" in fw
    bench_pool.prepare(tmp_path / "run", tmp_path / "moved", 10.0, 0.05, funwave_switch=50.0)
    assert "SWE_ETA_DEP = 50.0\n" in (tmp_path / "moved/funwave/input.txt").read_text()
    sw = (tmp_path / "in/swash/pool.sws").read_text()
    assert "CGRID REGULAR 0.25 0.25 0. 5.5 3.5 11 7" in sw
    assert "SPONGELAYER EAST 2.0" in sw and "COMPUTE 000000.000 0.01 SEC 000010.000" in sw
    first = (tmp_path / "in/swash/west.bnd").read_text().splitlines()[0].split()
    assert first[0] == "000000.000" and float(first[1]) < 0.01


def test_a_pool_whose_modules_fire_in_turn_is_not_benchmarked(tmp_path):
    wavesim_run(tmp_path / "run")
    header = json.loads((tmp_path / "run/run.json").read_text())
    header["waves"]["pool_spec"]["modules"]["delay_s"] = 0.1
    (tmp_path / "run/run.json").write_text(json.dumps(header))
    with pytest.raises(SystemExit, match="in turn"):
        bench_pool.prepare(tmp_path / "run", tmp_path / "in", 10.0, 0.05)


def test_funwave_s_frames_come_back_as_a_run(tmp_path):
    wavesim_run(tmp_path / "run")
    out = tmp_path / "fw-output"
    out.mkdir()
    for k in range(3):
        surface(k * 0.05).astype("<f8").tofile(out / f"eta_{k:05d}")
    # Its wave starts at FUNWAVE_START_M, which wavesim's crest passes at 7 s: its clock starts there.
    (tmp_path / "run/crest.json").write_text(json.dumps({"crest_m": 1.2, "passes_start_s": 7.0}))
    bench_pool.convert("funwave", out, tmp_path / "run", tmp_path / "fw", 0.05)
    header = json.loads((tmp_path / "fw/run.json").read_text())
    assert header["times"] == pytest.approx([7.0, 7.05, 7.1])
    # Where it said when it wrote them, those times.
    (out / "funwave.log").write_text(
        " PRINTING FILE NO.     1 TIME/TOTAL:      0.053/    10.000\n"
        " PRINTING FILE NO.     2 TIME/TOTAL:      0.104/    10.000\n")
    bench_pool.convert("funwave", out, tmp_path / "run", tmp_path / "fw", 0.05)
    header = json.loads((tmp_path / "fw/run.json").read_text())
    assert header["times"] == pytest.approx([7.0, 7.053, 7.104])
    assert header["fields"] == ["eta"] and "pool" not in header
    assert header["waves"]["pool_spec"] == SPEC
    eta = bench_pool.frames(tmp_path / "fw", header)
    np.testing.assert_allclose(eta[2], surface(0.1), atol=1e-6)


@pytest.mark.parametrize("upside_down", [False, True])
def test_swash_s_frames_come_back_the_right_way_up(tmp_path, upside_down):
    from scipy.io import savemat

    bed = wavesim_run(tmp_path / "run")
    out = tmp_path / "sw-output"
    out.mkdir()
    turn = (lambda a: a[::-1]) if upside_down else (lambda a: a)
    savemat(out / "bed.mat", {"Botlev": turn(-bed).astype("f8")})
    savemat(out / "eta.mat", {"Watlev_000000_000": turn(surface(0.0)),
                              "Watlev_000001_250": turn(surface(1.25))})
    bench_pool.convert("swash", out, tmp_path / "run", tmp_path / "sw", 0.05)
    header = json.loads((tmp_path / "sw/run.json").read_text())
    assert header["times"] == pytest.approx([0.0, 1.25])
    eta = bench_pool.frames(tmp_path / "sw", header)
    np.testing.assert_allclose(eta[1], surface(1.25), atol=1e-6)


def measured(dir: Path, x: float, peel: float, height: float, t: float, steep=15.0, name="measured.json"):
    line = [{"x_m": x + 0.01 * j, "y_m": j + 0.5, "t_s": t + j / peel, "depth_m": 0.5, "height_m": height,
             "along_m": float(j), "peel_speed_ms": peel, "peel_angle_deg": None, "front_speed_ms": None}
            for j in range(60)]
    (dir / name).write_text(json.dumps({"break_line": line, "steep_deg": steep}))


def test_three_break_lines_are_compared_on_the_arm(tmp_path):
    runs = {}
    for name, x, peel, height, t in [("wavesim", 90.0, 8.5, 1.10, 20.0), ("funwave", 91.0, 9.0, 1.15, 20.4),
                                     ("swash", 93.0, 7.0, 1.10, 19.8)]:
        wavesim_run(tmp_path / name)
        header = json.loads((tmp_path / name / "run.json").read_text())
        header["waves"]["pool_spec"]["width_m"] = 60.0
        (tmp_path / name / "run.json").write_text(json.dumps(header))
        measured(tmp_path / name, x, peel, height, t)
        runs[name] = tmp_path / name
    # wavesim at its own 30 degrees, 5 m further in.
    measured(tmp_path / "wavesim", 95.0, 8.6, 1.2, 21.0, steep=30.0, name="measured-30.json")
    summary = tmp_path / "summary.md"
    # SWASH breaks 3 m further on and peels 18% slower: outside the bounds.
    assert not bench_pool.compare(runs, summary)
    result = json.loads((tmp_path / "bench.json").read_text())
    assert result["rows"] == [j + 0.5 for j in range(15, 55)]
    assert result["peel_ms"] == {"wavesim": 8.5, "funwave": 9.0, "swash": 7.0}
    later = np.median([0.4 + y * (1 / 9.0 - 1 / 8.5) for y in range(15, 55)])
    assert result["later_s"]["funwave"] == pytest.approx(later)
    text = summary.read_text()
    assert "| funwave | 1.00 m |" in text and "| yes |" in text and "| no |" in text
    assert "a front of 15.0 degrees counting as breaking" in text and result["steep_deg"] == 15.0
    assert "it breaks 5.00 m further in (median), peeling at 8.60 m/s" in text
    # Three measured at different slopes are not compared.
    measured(tmp_path / "swash", 93.0, 7.0, 1.10, 19.8, steep=30.0)
    with pytest.raises(SystemExit, match="different front slopes"):
        bench_pool.compare(runs, None)


def test_rows_finds_the_steepest_front_and_keeps_the_rows(tmp_path):
    # A step 1 m high falling over one cell of 0.5 m, running in down x: a front of 63 degrees.
    nx, ny, dx = 40, 120, 0.5
    bed = np.full((ny, nx), -4.0, np.float32)
    eta = np.zeros((2, ny, nx), np.float32)
    eta[1, :, :20] = 1.0
    run = tmp_path / "run"
    run.mkdir()
    bed.tofile(run / "bed.f32")
    eta.tofile(run / "frames.f32")
    (run / "run.json").write_text(json.dumps({
        "nx": nx, "ny": ny, "dx": dx, "dy": dx, "bed": "bed.f32", "frames": "frames.f32",
        "frame_count": 2, "fields": ["eta"], "times": [0.0, 0.5]}))
    said = bench_pool.rows(run)
    assert "steepest front 63.4 degrees at x = 10.0 m, t = 0.50 s" in said
    kept = np.load(run / "rows.npz")
    assert kept["eta_35"].shape == (2, nx) and kept["times"].tolist() == [0.0, 0.5]
