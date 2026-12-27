# Data formats

Three main formats connect the pieces: a **bed file**, written by the fetch tool and read by the solver; a **run**, written by the solver and meant for a viewer; and a **slice**, one wave breaking side-on, written by `wavesim slice` for the viewer's side view. Each is a small JSON header next to raw little-endian data, `float32` except in an exported run, so anything that can read JSON and bytes can read them (Rust, Python, JavaScript).

All have `format` and `version` fields. Readers must reject a `format` they do not know and a `version` they do not support.

## Coordinate frame

Grids are metric and rotated so the interesting direction is `+x`:

- `+x` points along a compass bearing (`x_bearing_deg`, degrees clockwise from north). It is the direction the waves travel, towards the beach.
- `+y` is 90° counter-clockwise from `+x`. The frame is right-handed.
- Cell `(i, j)` covers `[i·dx, (i+1)·dx] × [j·dy, (j+1)·dy]`; the origin is the lower-left corner of the domain.
- `frame.origin_easting` / `origin_northing` place that corner in `frame.crs` (a projected CRS in metres), so a viewer can put the grid back on a map.

Because the swell direction is fixed by the frame, a different swell direction means fetching the bed again with a different `bearing`.

Two approximations, both far below a cell and the swell direction's own uncertainty:

- The bearing is applied in the UTM grid, whose north differs from true north by the meridian convergence: about 0.35° at Pipeline and 0.26° at Coxos.
- The tools read a raster's longitudes and latitudes as WGS84 (EPSG:4326), and `merge_bed.py` stamps that on what it writes, whatever the source's datum. The USACE lidar for Hawaii is in NAD83(PA11) (its VRT is named `…EPSG-6322`), about a metre from WGS84 there.

## Bed file (`wavesim-bed`, version 1)

`data/<name>.json` plus `data/<name>.f32`.

```json
{
  "format": "wavesim-bed",
  "version": 1,
  "name": "pipeline",
  "description": "Banzai Pipeline, Oahu North Shore, Hawaii",
  "nx": 500, "ny": 400, "dx": 3.0, "dy": 3.0,
  "data": "pipeline.f32",
  "dtype": "f32-le",
  "layout": "row-major, y outer (increasing), x inner (increasing)",
  "units": "metres above mean sea level; negative is underwater",
  "frame": {
    "crs": "EPSG:32604",
    "origin_easting": 0.0, "origin_northing": 0.0,
    "x_bearing_deg": 130.0,
    "note": "..."
  },
  "stats": { "min": -14.6, "max": 10.0, "cells_clipped_above": 23847, "cells_clipped_below": 0 },
  "source": { "name": "...", "url": "...", "datum": "...", "attribution": "...", "retrieved": "2026-09-30" }
}
```

The data file holds exactly `nx · ny` values: element `j·nx + i` is the bed elevation of cell `(i, j)`. There must be no gaps; the reader rejects NaN and infinite values and any file of the wrong length.

`stats.cells_clipped_above` / `below` count cells the fetch tool flattened to `clip_above` / `clip_below` from `spots.toml`. Land higher than the ceiling is flattened because waves never reach it; deep water is flattened to keep the time step large.

## Run (`wavesim-run`, versions 1 and 2)

A directory written by `wavesim run`:

```text
out/pipeline/
├── run.json     # header
├── bed.f32      # copy of the bed, same layout as a bed file's data
└── frames.f32   # frame_count frames, back to back
```

`run.json` carries `nx`, `ny`, `dx`, `dy`, `frame` (copied from the bed), `source`, `frame_count`, `times` (seconds, one per frame), `fields` and `waves` (the settings used: wave height, period, tide, wave-maker position, sponge widths, friction).

`fields` lists what each frame contains, in order. `wavesim run` writes `["eta", "breaking"]`:

- **`eta`** is the free-surface elevation in metres above mean sea level. Where a cell is dry, `eta` equals the bed elevation, so `depth = max(eta − bed, 0)` and a cell is wet where `eta > bed`.
- **`breaking`** is how close each cell is to breaking, from 0 to 1. It is the switch that turns the dispersive terms off: 0 for smooth water, rising to 1 where the surface is steep or tall for its depth, and 0 where there is too little water (under 5 cm) to carry a wave. A value above about 0.8 means the model treats the wave as breaking there. Mid values (0.3 to 0.6) mean *tall or steep for this depth, not yet breaking*. With `--dispersive false` it is the same criteria applied to plain shallow water.

A frame is the blocks of its fields, one after another, each `nx · ny` values in the same layout as the bed; field `f` of frame `k` starts at value `(k · len(fields) + f) · nx · ny`. A reader must look fields up by name, not assume `eta` comes first.

`waves` also records `maker_x_m` (the wave-maker line), `maker_sigma_m` (the source's Gaussian width), `maker_depth_m` and `maker_depth_min_m` (the depth there along the middle row, and the shallowest along the line), `maker_second_harmonic` (the second harmonic a sinusoid lacks there, relative to the wave), `sponge_offshore_cells` (the absorbing strip behind the maker), `cropped_offshore_m` (how much of the bed file's offshore end the run left out; `nx`, the bed and `frame.origin_*` describe the cropped grid), `side_margin_cells` (rows along each side that a viewer should trim: the sides are walls, which mirror the bed, and the middle half of the width is what to look at), and `near_field_end_m`, the distance along `x` past which the wave-maker's own bump has died away (six source widths beyond the line). **Seaward of `near_field_end_m` the surface is the source and the sponge, not sea**; a viewer should start there. Runs written before the sides were walls record `sponge_side_cells` instead of `side_margin_cells`, the width of absorbing strips along them, which a viewer should trim the same way.

**Statistics.** Frames sample a breaking wave only now and then (frames 2 s apart catch about 40% of the cells that break), so a run also records, at every step over the last four wave periods, `stats.f32`: one block per field in the order `run.json`'s `stats.fields` gives, laid out like a frame. `break_fraction` is the fraction of that time each cell read as breaking (the `breaking` field at 0.8 or more); `eta_max` and `eta_min` are the highest and lowest the surface got there; and `wave_height` is the crest-to-trough height of each wave, period by period, averaged, which unlike `eta_max - eta_min` is not inflated by a slow change of the mean level; `harmonic_re` and `harmonic_im` are the swell's first harmonic, the least-squares fit of `eta = m + a cos(w t) + b sin(w t)` over the window as the complex amplitude `a - i b`, so that a wave travelling along +x reads `exp(-i k x)`. `stats.from_s` and `stats.to_s` give the window. A run that stopped before the window has no `stats`.

Runs with `wave_height` also record in `waves`: `break_line`, one entry per row, `null` or where the wave is tallest between the wave-maker's bump (or the relaxation zone) and the shore, in water at least 0.3 m deep (or the shoreward-most cell within 3% of that height, so that a hump far out that is a per cent taller does not win): `x_m`, `depth_m` (still water), `height_m` (per wave), `slope` (the bed's mean rise per metre over the half wavelength seaward of it, `T sqrt(g h)` at that depth), `surf_similarity` (Battjes' number, `slope / sqrt(height / (g T^2 / 2 pi))`) `breaker` (`"spilling"` below 0.4, `"plunging"` to 2.0, `"surging"` above), `reflection` (the reflected swell's amplitude over the incident one, fitted to the first harmonic over the wavelength seaward of the break point; `null` where it cannot be fitted) and `shore_break` (`true` where the shoreline is less than half a wavelength beyond the break point, so that the wave breaks onto the shore and its breaker type says little). Runs written before the types existed have `[x_m, depth_m, height_m]` instead, and `wavesim breaks <run>` brings them up to date (for a run without `harmonic_re` it fits the first harmonic to the frames in the window); `waves_recorded`, the number of waves averaged; and `unsettled_per_period`, how much the per-wave height still changed per period over those waves (the median over the sea in the middle half of the width), which should be under 0.03.

**Pool runs.** A run of one wave in a pool has a `pool` block in `run.json`, beside `stats`. `wavesim pool` writes it; its code is `crates/wavesim/src/pool/metrics.rs`. `x` and `y` are metres from the grid's corner. The pool's file is kept whole in `waves.pool_spec`; where that says `mirrored`, the run and every number in the block are of one half of the pool. `stats.f32` then also has, per cell, `arrival` and `steep` (s: when the surface first rose by half the wave's height, and when the front was first steeper than 30 degrees) and `crest` (m above still water). The end of the run is when the pool had been calm for 10 s, or the file's `max_duration_s`.

- `settings`: what the numbers below were judged by. `depth_m` and `height_m` (where the wave is made), `from_x_m` (breaks are looked for past this), `window_m` (how much of the break line a peel speed is taken over), `min_height_m` and `max_speed_ms` (what can be ridden), `min_ride_m` (the shortest ride worth a surfer of its own).
- `break_line`: one entry per row, `null` where the wave does not break, otherwise the place where its front is first steeper than 30 degrees: `x_m`, `y_m`, `t_s`, `depth_m` (still water), `height_m` (the crest above still water; `null` if it never rose by the arrival mark), `along_m` (arc length from the start of that unbroken stretch), `peel_speed_ms` (along the line, positive towards +y; `null` where it breaks all at once or the stretch is under three rows), `peel_angle_deg` (between the wave's front and the line: 0 breaks all at once) and `front_speed_ms`.
- `rides`: every stretch tall and slow enough to ride, the longest first: `from_m` and `to_m` (`[x, y]`, in the direction the break runs), `length_m`, `duration_s`, `height_m` (the mean along it).
- `riders`: how many rides are at least `min_ride_m` long.
- `energy_j` (the water's energy in one wave), `reset_s` (from the break until less than 2% of that is left and the water moves at under 0.1 m/s) and `waves_per_hour`; each `null` if the run did not measure it.

**Measured from frames.** `wavesim pool measure <run> [--pool <file>] [--steep-deg <angle>] [--out <file>]` finds the same `break_line`, `rides` and `riders` from the frames of any run that has `eta`: wavesim's own, or another model's turned into a wavesim run (`tools/bench_pool.py convert`, whose `run.json` has `source.model`, `"funwave"` or `"swash"`, and `fields` `["eta"]` alone). It writes `measured.json` in the run's folder unless `--out` says otherwise: `settings`, `break_line`, `rides` and `riders` as above, `energy_j`, `reset_s` and `waves_per_hour` as `null`, and `steep_deg`, the front's slope that counted as breaking (30 unless `--steep-deg` said otherwise). The pool is the one in the run's `waves.pool_spec`, or `--pool`.

**The benchmark's files** (`tools/bench_pool.py`, step 12 of [the pool plan](pool/plan.md)). Beside each model's run and its `measured.json`:

- `crest.json`: `crest_m`, the incoming crest's height averaged across the pool where it passes `at_x_m` on the flat floor; `passes_start_s`, when it passes `start_m` (wavesim's run only; FUNWAVE-TVD's times are shifted by it).
- `rows.npz`: `times` (s), `x_m`, and for the rows `y` = 20, 35 and 50 m, `eta_<y>` (m, one row per frame) and `bed_<y>` (m, below still water negative).
- `bench.json`, from `compare`: the arm's `rows` (their `y_m`) that break in all three; per model (`wavesim`, `funwave`, `swash`) `crest_m`, the medians `peel_ms`, `height_m` and `depth_m`, and `later_s` (when each row breaks against wavesim's, the median); `steep_deg`; the `bounds` (`break_m`, and `peel` and `height` as fractions); and `within`, whether both models met them.

**Pool files.** What `wavesim pool` reads, e.g. [`pools/basin-a.json`](../pools/basin-a.json). Lengths are in metres; `x` runs from the modules (0) to the beach and `y` across the pool. A field it does not know is an error, so a misspelt one is not silently ignored.

| Field | What it is |
|---|---|
| `format`, `version` | `"wavesim-pool"`, 1 |
| `name`, `description` | the name is also the default output directory, `out/pool/<name>` |
| `length_m`, `width_m`, `cell_m` | the basin, a whole number of cells each way. The wave must be at least 2.4 cells high, or it cannot be seen to break |
| `depth_m` | still water where the wave is made |
| `mirrored` | `true` if this is half of a symmetric pool whose centre line is `y = 0` (default `false`) |
| `wave.height_m` | the crest above still water where it is made; at most 0.28 of the total depth there |
| `modules.count`, `modules.delay_s`, `modules.taper` | equal modules along the whole of `x = 0`, each pushing `delay_s` after its neighbour (default 0, all together); `taper` (default 0, all alike) makes the strongest push `1 + |taper|` times as hard as the weakest, in equal steps, stronger going up in `y` if it is positive and going down if negative. The weakest makes `wave.height_m` |
| `reef.point_m`, `reef.angle_deg` | the reef's foot: from the point `[x, y]` it falls back both ways at this angle to the modules |
| `reef.ramps` | its slopes from the foot up, each `[run, depth]`: how far it runs per metre it rises, measured straight up the slope, and the depth it rises to. The last depth is the shelf's |
| `reef.bulges` | places where the reef stands out of its straight line towards the modules, to gather the wave into a peak, each `{at_m, reach_m, width_m}`: its tip across the pool, how far out it stands there, and its width from end to end. The whole slope moves with it, as a cosine squared, so its sides are steeper than the ramps say, and may not come out steeper than 1 in 1. Left out, the reef is straight |
| `beach.width_m`, `beach.strength` | a strip along the far end that absorbs the wave, and how fast it does at the wall (1/s). Left out, the far end is a wall |
| `ride.min_height_m`, `ride.max_speed_ms`, `ride.min_length_m` | what counts as a ride (defaults 0.6, 10 and 30) |
| `max_duration_s`, `frame_interval_s` | the run stops when the pool is calm, and no later than this; how often it writes a frame |

**Design files.** What `wavesim pool design` reads, e.g. [`pools/basin-a-beginner.json`](../pools/basin-a-beginner.json): which numbers of a pool may change, and the wave wanted. A field it does not know is an error.

| Field | What it is |
|---|---|
| `format`, `version` | `"wavesim-pool-design"`, 1 |
| `name`, `description` | the name is also the default output directory, `out/design/<name>`, and ends the best pool's name |
| `pool` | the pool file it starts from, from the design file's own folder |
| `vary` | 1 to 7 of `{what, from, to, start}`: `what` is one of `reef_angle_deg`, `reef_x_m` (the reef's point, down the pool), `ramp_run` and `shelf_m` (the last ramp's `[run, depth]`), `wave_height_m`, `module_delay_s` and `module_taper`; `start` is optional |
| `aim.peel_speed_ms` | `[slowest, fastest]` wanted, m/s |
| `aim.length_m`, `aim.height_m` | how far along the break that peel must hold unbroken, and the lowest crest wanted where it breaks (each default 0, no aim) |
| `aim.energy_weight` | how much the wave's energy counts, as a share of the first version's (default 0.1) |
| `max_runs`, `frame_interval_s` | the most pool runs it may make, and how often each writes a frame (default 5 s) |

Where `start` is left out a number starts from the pool's own value, except for the reef's angle, or the modules' delay if the angle is not varied: those start where a long straight reef would peel at the middle of the speeds wanted, at `c / sin θ`.

A design writes `design.json` (`format` `"wavesim-pool-design-log"`) after every run: the `design`, the `pool`'s name, what it `varies`, `tried`, one entry per version with its `values` (in the order of `vary`), its `outcome` (`"ran"`, `"outside the limits"` or `"refused: "` and the pool's own reason), its `score` (`total`, then `peel`, `height`, `length` and `energy`, the parts it is the sum of, and `stretch_m`, `median_peel_ms`, `mean_height_m`, `energy_kwh`), its `wall_seconds` and its `run` directory; and `best`, the index of the best that ran. `best.json` is that version as a pool file.

**Exported runs (version 2).** `wavesim export <run>` writes a pool run again, small enough for a web page. It averages the surface and the bed over blocks of cells (2 x 2 unless `--coarsen` says otherwise), which keeps the water's volume, takes the largest `breaking` of each block, and stops at `--until` seconds if that is given. Its files are `run.json`, `bed.bin` and `frames.bin`. `version` is 2, `dtype` is `"packed"`, and `encoding` says how the bed and each field are stored, by name:

| `encoding` | One value |
|---|---|
| `"f32-le"` | a little-endian `float32`, as in version 1 |
| `"i16-mm"` | a little-endian `int16` of whole millimetres, for metres within 32.767 of zero |
| `"u8-unit"` | one byte of 255ths, for a share from 0 to 1 |

The bed and `eta` are in `"i16-mm"`, so `eta` still equals the bed where a cell is dry, and `breaking` is in `"u8-unit"`. The blocks follow one another as in version 1 without padding, so an `int16` can start at an odd byte. The `pool` block is the run's own: its `break_line` still has one entry per row of the finer cells, so look places up by their `y_m`. `waves` gains `exported_from_cell_m` and `run_end_s`, when the whole run ended. There is no `stats`.

**Nested runs.** `wavesim run` writes the reef, on the bed's own cells, as the run in the output directory, and the coarse run that carried the swell across the shelf, with the wave-maker, as a run of its own in `coarse/` inside it. The reef's run has no wave-maker; its `waves` record `nested_in` (`"coarse"`), `coarse_cell_m`, `fine_start_s` (its first frame is then, not at 0), `edge_depth_m` (the depth where the reef grid begins), `zone_offshore_cells` (the relaxation zone along its offshore edge, which is the coarse run, not this one; `near_field_end_m` is its end, and `sponge_offshore_cells` its width, so a viewer starts past it and marks it as a model zone) and `coarse_breaking_in_zone` (the largest fraction of the time the coarse run spent breaking under that zone, in the middle half of the width, which should be 0). A reader must not assume `times` starts at 0.

**Writing over a run.** A run into a directory that already holds one replaces it: before its first frame it removes the old run's `run.json`, `bed.f32`, `frames.f32` and `stats.f32` (or `bed.bin` and `frames.bin`), its `handoff_y*.json` lines, and those four files in `coarse/` (and `coarse/` itself if nothing else is in it), so nothing of the old run is read as the new one's. Other files in the directory are kept. `run.json` is written last, so a run that stopped part-way, crashed or killed, has frames but no header, and cannot be read; one stopped by `--max-minutes` finishes normally and says so (`truncated`).

## Reading a run

Version 1; for version 2 read each block by its `encoding`.

Python:

```python
import json, numpy as np
h = json.load(open("out/pipeline/run.json"))
frames = np.memmap("out/pipeline/frames.f32", dtype="<f4", mode="r",
                   shape=(h["frame_count"], len(h["fields"]), h["ny"], h["nx"]))
eta = frames[:, h["fields"].index("eta")]
breaking = frames[:, h["fields"].index("breaking")]
bed = np.fromfile("out/pipeline/bed.f32", dtype="<f4").reshape(h["ny"], h["nx"])
depth = np.maximum(eta[10] - bed, 0)
```

JavaScript:

```js
const h = await (await fetch("run.json")).json();
const frames = new Float32Array(await (await fetch("frames.f32")).arrayBuffer());
const field = (name, k) => {
  const f = h.fields.indexOf(name), n = h.nx * h.ny;
  return frames.subarray((k * h.fields.length + f) * n, (k * h.fields.length + f + 1) * n);
};
```

`Float32Array` uses the machine's byte order, which is little-endian on every current browser and desktop CPU.

## Slice (`wavesim-slice`, version 1)

A directory written by `wavesim slice`: one wave breaking in a vertical slice, seen side-on, over a made-up seabed between two walls.

```text
out/slice-reef/
├── slice.json   # header
└── frames.f32   # frame_count frames, back to back
```

`slice.json` carries `bed`, the seabed from the left wall to the right one as `[x, z]` points in metres (`z` up from still water, so the bed is negative); `nodes`, the number of surface nodes in every frame, from the left wall to the right one; `fields`, always `["x", "z", "speed"]`; `frame_count` and `times` (seconds, one per frame); and `wave`, the settings: `case`, `depth` (offshore), `height` (the solitary wave's crest above still water), `crest` (where it started), `g`, `finest` (the closest node spacing), `profile` (the seabed as `[x, depth]` points, from where the slice begins) and `handoff`, `null` or, when the main model carried the wave first, the crest's `depth` at the hand-off, its `time` and `crest` position, where the slice begins (`start`), the main model's `cell` size and its `approach_steps`. After a hand-off `times` starts at the hand-off, not at 0.

A section of a pool run (`wavesim slice --pool`) has `case` `"pool"`, `wave` `"pool"`, `pool` (the pool's name), `depth` and `height` (where the wave is made), and `section`: the `run` it was cut from, the row `y`, the run's `break_point` there (as in its `pool` block), and along the slice, in metres, where the break point is (`break_at`) and the reef's foot (`foot_at`); `heading_deg` and `heading_start_deg`, the wave's heading at the break point and where the slice begins (degrees from `+x` towards `+y`); and `path`, the path's `[x, y]` points in the pool every `path_every_m` metres from where the slice begins. Its `handoff` adds the hand-off `point` in the pool, the handed `crest_height` and the first run's there (`run_crest_height`), and `crest_over_depth`. Its `x` is the distance along the path.

A frame is the node's `x` for every node, then every `z`, then every `speed` (the water's speed there, m/s): field `f` of frame `k` starts at value `(3k + f) · nodes`. The surface is a chain, not a function of `x`: where a lip folds over, `x` runs backwards. Frames come every few steps of the solver, and its steps shorten as a lip forms, so frames crowd where the wave breaks; `times` is not evenly spaced.

`ended` says why the run stopped: `landed` (the lip reached the water, where this way of computing ends), `wall` (the wave reached the shallow wall without landing), `no landing: ...` (the lip was still in the air three times as long after the curl as a stone dropped from the crest takes to reach the seabed; on every slice that landed it took at most 2.3 times that), `time limit`, or `failed: ...`. `curl`, if present, is the moment the front face first passed vertical: `time`, `x`, `crest` (the crest's height then) and `depth` (the still-water depth under the vertical face). `landing`, if present, is the moment the lip landed: `time`, `x` and `z` of the landing, `throw` (how far forward of `curl.x` it landed), and the tube it closed off: `tube_area` (m² per metre of crest), `tube_width` and `tube_height` (the sides of the box around it, squared to the axes), and, in slices written since they were added, `tube_length` and `tube_breadth` (the long and short axes, end to end, of its equivalent ellipse: the one with the tube's centroid and second moments of area), `tube_tilt` (the long axis's angle above the horizontal in degrees, positive where it rises towards `+x`) and `vortex_ratio` (`tube_length / tube_breadth`, Mead & Black's 2001 measure of breaking intensity), and, in slices written since they were added, the lip's thickness: `lip_roof` (from the tube's highest point up to the wave's outer surface, where the lip leaves the crest, m) and `lip_curtain` (across the falling lip halfway between where it lands and the tube's roof, m), each the shortest distance from the lip's underside to its outer side. Both are left out when the loop the landing closes has its highest point at one of its ends: then it is a sliver where the lip's end folded onto the lip, not a tube. `wavesim tube <slice>...` measures all of these again from a slice's last frame, so it works on older slices too.

## Line (`wavesim-line`, version 1)

One cross-shore line of a bed file's frame, sampled from a finer DEM by `tools/fetch_line.py`: `bed` (the bed file it belongs to), `y` (metres along the shore in that frame), `step`, `width` (0 for one line; otherwise the line is the average of parallel lines a metre apart across a strip that wide, centred on `y`, and a point is `null` if any of them has no data there), and three lists of equal length: `x` (metres along `+x`), `z` (the finer DEM's elevation above local mean sea level, `null` where it has no data) and `z_bed` (the bed file's own, along the same line, for comparison). `source` records the DEM's `url`, when it was read and how many points it was `missing`.

## Hand-off (`wavesim-handoff`, version 1)

One line of a run's sea at one moment, written by `wavesim run --handoff-y` as `handoff_y<y>.json` in the run: the first time, once the sea has settled (the run's last four periods), that a crest passes the hand-off point, the last point of the line after which the water stays shallower than `depth`. It has `tide_m` (the run's still-water level above mean sea level, which `eta` and `bed` are relative to), `wave_height_m` and `wave_period_s` (the run's swell), `y` (asked for), `row_y` (the centre of the grid row used), `depth`, `time`, `crest` (where the hand-off point is, the crest having just passed it), and lists `x` (the bed file's frame), `eta` (the surface above still water; 0 where dry), `ubar` (the depth-averaged velocity along `+x`, `hu / h`) and `bed` (the run's bed, relative to still water; behind the wave-maker it is flattened under the sponge), and `broke_seaward_at`: `null`, or where (in the bed file's frame) the settled sea broke seaward of the hand-off point on that row, past the fine grid's relaxation zone, in which case the saved wave had already broken once. The file is written when the run ends. `wavesim slice --line ... --handoff-file ...` starts from it, and refuses one whose `broke_seaward_at` is set (a file without the field is taken as `null`). It lowers the line, which is relative to mean sea level, by `tide_m`, so the wave goes over the water it was saved in, and takes the swell's period from `wave_period_s`; a `--period` that differs is an error. A file from before these fields existed takes them from the `run.json` beside it, and without one it is refused for want of a tide, or asks for `--period`.

## Spot registry (`spots.toml`)

One table per spot, read by `tools/fetch_spot.py` (and by `tools/merge_bed.py` for its `merge` table):

| Key | Meaning |
|---|---|
| `url` | GeoTIFF to crop; must be tiled (range requests) and in lon/lat degrees |
| `lat`, `lon` | Anchor point, normally on the shoreline |
| `utm_crs` | Projected CRS in metres used for the grid |
| `bearing` | Compass bearing `+x` points along |
| `offshore_m`, `onshore_m` | Domain extent seaward and landward of the anchor, along `+x` |
| `width_m` | Domain extent along `y`, centred on the anchor |
| `cell_m` | Cell size |
| `clip_above`, `clip_below` | Elevation limits, in metres (optional) |
| `datum`, `source`, `attribution`, `description` | Recorded in the header |
| `merge.fine`, `merge.coarse` | Optional. Two rasters for `tools/merge_bed.py` to merge into the file at `url`: the fine one where it has data, the coarse one interpolated bilinearly in its gaps, on the fine one's grid. Anything GDAL reads, such as `netcdf:<file>:elevation` |
| `merge.shift_m` | Added to both, to bring them onto mean sea level (Coxos: −2.0, from lowest astronomical tide) |
| `merge.bounds` | Optional `[west, south, east, north]` in degrees; the coarse raster's extent by default |

`fetch_spot.py --from <deg>` overrides `bearing` with the swell's direction at the wave-maker (the bearing is that plus 180°) and adds `_<deg>` to the file name; `--width` overrides `width_m`, adding `_w<m>`.
