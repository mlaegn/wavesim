# Forecast tables: wavesim as a per-spot transfer function for gogo

A scope, written 2026-11-03. Nothing here is built. It says what a table would hold, what it
would cost to compute, what wavesim has to gain first, which spots have a seabed good enough to
run it on, how gogo would use it, and how gogo's session ratings would become the first
real-world check of wavesim.

**Parked 2026-11-04.** The tables were for gogo's score, which cannot measure a change like this
until it has far more labels, and they cost about 600 runs per spot. wavesim reaches gogo through
[spot-sheets.md](spot-sheets.md) instead: a few runs per spot, shown as information on the spot
page. The findings here still hold and that plan links to them: the Coxos check (section 4),
the climatology count and the sea-level offset (section 2), direction and the side walls
(section 3). The next steps at the end are kept as they were, for if the tables come back.

## In short

- **The table.** For one spot it maps the offshore swell (height, period, direction) and the
  tide to the wave at the spot: how tall it is when it breaks, where and in what depth, its surf
  similarity (spilling or plunging), and its peel angle. Four axes, about 10 × 6 × 6 × 3 points;
  gogo would read it the way it already reads `rays.json`, by interpolating in plain Python at
  score time.
- **The bathymetry and gogo's spots don't overlap well.** The good beds (NOAA 3 m, USACE 1 m)
  are in Hawaii, and gogo's 16 spots are all on the Lisbon–Ericeira–Peniche coast. For that
  coast, the 2011 DGT/APA coastal LiDAR, published by EMODnet at about 15 m, covers the surf
  zone of every gogo spot. It reaches about 0.5 to 1 km out and 5 to 12 m deep. The Coxos run
  (`out/coxos_2m13s_300`) used it. That is good enough for reefs and points, but not for sand,
  whose bars have moved since 2011.
- **Compute.** About 25 minutes per run on 3 efficiency-core threads. A 40-run pilot at Coxos
  takes about two nights on the laptop. A full table for one spot, cut down to the swells that
  actually happen there, is about 600 runs at Coxos (counted, section 2): about 32 nights, or
  about a day on a rented 16-vCPU machine for some ten euros.
- **wavesim needs a few things first.** With today's side walls, one bed cannot serve every
  direction, so a direction needs its own bed (a re-crop). It also needs a mode that keeps only
  statistics, because one run's frames are 150 to 440 MB. It needs an in-run harmonic
  accumulator, so the peel angle can be computed without frames, a batch driver, wall time in
  `run.json`, and a defined lineup per spot. Spectral input is a separate research step.
  Spreading the forecast across the table's own axes gets most of the benefit for free.
- **gogo's gate.** gogo is in Stage 3, but its Stage 1 gate (about 100 real labels) is not met,
  and on 2026-10-14 it decided not to do break-scale physics until labels show a tide × size
  interaction that the low/mid/high classes miss. So wavesim can build the table now. In gogo it
  can at most be a candidate that serving never sets, and only once Max reopens that decision.
  It ships only on a backtest number from real same-day pairs.

## 1. The table

### Inputs and axes

The input is what gogo already stores for each hour (`HourForecast`): `swell_height_m`,
`swell_period_s` (the mean period; `swell_peak_period_s` where it is forecast), `swell_from_deg`,
and `sea_level_m`, read 32 minutes back (`tide.SEA_LEVEL_LEAD`). Like `rays.py`, the table
treats the forecast cell as open sea. Section 3 covers how that open-sea swell gets to
wavesim's wave-maker, which sits 1 to 3 km out in 23 to 35 m of water. Which period field feeds
the table should be a candidate option tested by the backtest, not a choice made here: the two
fields are a median 1.5 s apart on this coast (gogo S6), and 2.8 s in the reanalysis at the
Coxos and Ribeira cells. Open-Meteo's sea level is not centred on mean sea level: from 2023 to
2026 it averages −0.38 m at both cells (−0.37 to −0.40 in every year). The bed is on MSL, so the
table is read with the sea level less its long-run mean, or every lookup is 0.38 m too low.
gogo's tide phase reads the cycle, not the level, so it is unaffected.

The axes for Coxos, the first spot (gogo's spec: swell from 270–340°, 1.2–3.5 m, at least 10 s,
low and mid tide):

| Axis | Range | Step | Points | Why this resolution |
|---|---|---|---|---|
| Direction (open sea) | 260–350° | 10° | 10 | The spot's window and 10° past each edge. Direction matters most: on Pipeline, turning a 3.5 m, 16 s swell 20° moved the median break from 5.4 to 8.6 m deep and the rows plunging from 88 to 1 of 200. 10° is the coarsest step worth trying, and the pilot checks it at the 5° midpoints. |
| Period | 8–18 s | 2 s | 6 | Breaking height goes about as T^0.4 (Komar & Gaughan), which is smooth. Starts 2 s under the spot's minimum, so the veto edge is inside the table. |
| Height | 0.75–4.5 m | ×1.43 | 6: 0.75, 1.1, 1.6, 2.25, 3.2, 4.5 | Geometric, because the break changes in kind at the top: on Pipeline a 5 m swell moved to the outer reef 450–570 m further out. |
| Tide (sea level) | −1.2 to +1.2 m | 1.2 m | 3 | At Coxos, going from mid tide to −1.2 m moved the median break depth from 5.1 to 4.3 m and the plunging rows from 54 to 42 of 200 (the two existing runs), so the tide moves the break but not abruptly. At spring extremes beyond ±1.2 m the table holds its edge value and flags it. |

That is 1,080 points in full. gogo's `rays.json` uses 5° × 1 s, and wavesim cannot afford that;
section 2 shows how the full count is cut down to the swells that actually happen.

### Outputs at each point

A run covers 1.2 km of coast, but a spot is a few hundred metres of it. Each spot needs a
**lineup**: the rows (a `y` range) and the stretch of `x` where people take off, drawn once in
the bed's frame. Every output is summarised over those rows only.

| Output | From | Unit |
|---|---|---|
| Break height: median and 90th percentile over the lineup rows | `break_line[].height_m`: crest to trough, the tallest wave on the row | m |
| Where it breaks: distance offshore of the 0 m (MSL) contour, median; and the lat/lon of the median break point, for display | `break_line[].x_m` and the bed | m |
| Depth at the break, still water at that tide | `break_line[].depth_m` | m |
| Surf similarity at the break: median, 10th–90th percentile, and the share of rows that plunge | `break_line[].surf_similarity` (Battjes' ξ_b; wavesim's thresholds are 0.4 and 2.0) | – |
| Breaker type | From the interpolated ξ_b. Interpolate the number, never the label. | – |
| Peel angle: median and middle half; the share of rows under 10° (closing out) | `tools/direction.py` | ° |
| Wave direction at the break, relative to `+x` | `tools/direction.py` | ° |
| How uneven the crest is: the largest change in break height over 60 m along the shore | `tools/direction.py` | m |
| Quality flags | `run.json`: `unsettled_per_period` > 3%, `truncated`, `coarse_breaking_in_zone`, lineup rows breaking deeper than 10 m | – |
| Provenance | wavesim commit, the bed file's hash, the run options, the platform, the wall time | – |

The peel angle is the angle between the crest and the line of break points, as
`tools/direction.py` defines it: 0 when the wave breaks all at once along that line, larger the
more it peels. In the surfing-science literature (Walker 1974; Hutt, Black & Mead 2001), smaller
peel angles mean faster, harder waves, and near 0 a close-out.

### The file, and reading it each hour

Follow `rays.json`: a package-data file, `src/gogo/data/breaks.json`, with one entry per
tabulated spot (axes, outputs as arrays, provenance), read by a small module, `gogo/breaks.py`,
in plain Python. At about 15 numbers per point and 1,080 points, one spot is 100–200 KB of JSON.

- **Interpolation.** Multilinear in all four axes (the 16 corners around the hour). Direction
  wraps at north as in `rays.factor`. Interpolate the numbers (height, depth, ξ_b, peel) and
  derive the breaker type and the close-out flag afterwards.
- **Outside the table.** Hold the edge value and set a flag, never extrapolate. An hour outside
  a spot's table falls back to the incumbent score for that spot and says so in the reasons. A
  missing table must not become a veto, because a wrong veto leaves no trace (gogo's
  censoring trap).
- **Cost.** One lookup per tabulated spot per hour, which is microseconds. No change to the
  worker.

**I'd compute it from `forecast_snapshots`, not store it in them.** The brief put the table into
`forecast_snapshots` as a feature. gogo's own rules argue against writing it there. Snapshots
record what Open-Meteo said, deduplicated by payload. The table's output is a deterministic
function of fields already stored plus a table version, so it can be recomputed for any past
as-of, and by gogo's rule of asymmetric recoverability ("store the forecast fields now, score
them later") it can wait. Writing it into the payload would append a new row for every
(cell, hour) each time the table changes, which would break the dedup. It would tie the history
to one table version. And snapshots are per grid cell while the table is per spot. If a stored
copy is ever needed for speed, it belongs in its own derived table keyed on
`(spot, valid_at, fetched_at, table_version)`.

## 2. Compute

### What runs cost today

`run.json` does not record wall time. The times below come from the run directories' file
times: the bed is written at the start and the frames at the end. They match the README of the time where it
quoted a figure (11.7, 25 and 57 minutes). All of them ran on 3 threads on the efficiency cores.

| Run | Swell | Fine grid (3 m cells) | Simulated | Wall time |
|---|---|---|---|---|
| `pipeline_swell_1.5m16s_h9` | 1.5 m, 16 s | 189 × 400 | 344 s | 10.2 min |
| `pipeline_new` | 2.5 m, 14 s | 179 × 400 | 328 s | 11.7 min |
| `coxos_2m13s_300_low` | 2 m, 13 s, tide −1.2 m | 438 × 400 | 282 s | 21.1 min |
| `coxos_2m13s_300` | 2 m, 13 s, mid tide | 423 × 400 | 271 s | 22.7 min |
| `pipeline_b110_3.5m16s` | 3.5 m, 16 s from 290° | 315 × 400 | 388 s | 24.6 min |
| `pipeline_swell_5m16s` | 5 m, 16 s | 494 × 400 | 401 s | 56.6 min |

Bigger and longer swells cost more three ways: the wave-maker moves deeper, so the domain
lengthens; the run lasts longer, because the swell travels further and its period is longer;
and taller waves shrink the time step. At Coxos, plan on 12–15 minutes for the small corners of
the table, 20–25 minutes for the middle, and 50–70 minutes for 4.5 m at 16–18 s. **A mean of
about 25 minutes per run** is the planning figure below.

### How many runs

| Plan | Points | Runs | Laptop: one run at a time on the efficiency cores, about 19 runs per 8-hour night | Rented 16 vCPU, about 30 runs an hour |
|---|---|---|---|---|
| Pilot, Coxos | 3 directions (290, 310, 330°) × 3 periods (10, 13, 16 s) × 2 heights (1.5, 3 m) × 2 tides (±1.2 m), plus 4 midpoints | 40 | 2 nights | 1–2 h |
| Coxos, full factorial | 10 × 6 × 6 × 3 | 1,080 | 57 nights | 1.5 days |
| **Coxos, cut to its climatology** | the points an interpolation reads for an hour in gogo's window, 2023–2026, either period field | **~600** | **~32 nights** | **~20 h** |
| Ribeira, the same way | its window is wider (250–355°, from 0.8 m and 8 s) | ~960 | ~50 nights | ~32 h |
| Five reef spots, each cut to its climatology | | ~3,000–4,500 | not on the laptop | ~4–6 days |

**Cutting to the climatology** (counted 2026-11-04). The hours are Open-Meteo's marine archive
at the Coxos and Ribeira cells, the source, cells and fields `gogo backfill` uses, for 2023-01
to 2026-10 (3.8 years, 33,000 hours each; tide exists from 2023), with the sea level read 32
minutes back and re-centred as above. A point is needed if a multilinear lookup for some hour
reads it with a weight above zero, with the top of the height and period axes and the tide
beyond ±1.2 m held at the edge. The counts, for Coxos:

| Hours counted | Mean period | Peak period | Either |
|---|---|---|---|
| In the table's box (260–350°, from 0.75 m and 8 s) | 821 | 1,006 | |
| In gogo's window (270–340°, 1.2–3.5 m, from 10 s) | 462 | 597 | **597** |
| In the window, points read by at least 5 hours | 403 | 577 | 582 |
| In the window, gogo's one backfilled year only (2025-09 to 2026-08) | 392 | 551 | |

The cut keeps 55% of the 1,080, not the guessed third, because the spot's window already is the cut:

- **Inside the window, nearly every swell happens.** The window reaches 8 directions × 5
  periods × 5 heights = 200 swells, and hours read 199 of them. Tide cuts nothing either:
  every swell turns up at every tide, so 597 points are 199 swells × 3 tides. What the count
  removes from the 1,080 is the margin outside the window (260° and 350°, 0.75 m, 8 s), which
  a lookup never reads while the window vetoes those hours. If a candidate drops the veto, or
  uses gogo's direction taper past the window's edge, the margin is back: 1,006 points.
- **The period field moves the count by a quarter.** Peak periods run 2.8 s above mean periods
  here, so 45% of Coxos's hours clear its 10 s minimum on the peak period and 13% on the mean.
  Peak's set holds all of mean's (the union is 597), so a table built for peak serves either.
- **One year is nearly enough.** gogo's backfilled year reads 551 of the 597; the other three
  years add 8% (18% for the mean period). Count from the multi-year archive anyway.

Dropping the points that fewer than 5 hours in four years read saves only 15 runs. The way to
a smaller table is a coarser axis, if the pilot shows the outputs are smooth enough: 3 s
periods (10, 13, 16, 19 inside Coxos's window) instead of 2 s would take a fifth off.
The counting script and its output are kept with the hand-over note.

### Where to run them

- **The laptop, overnight, on the efficiency cores.** This is the setup the laptop compute rule
  allows: background priority, 3 threads, one run at a time, quiet. Running two at once would
  double the rate, but it would occupy every efficiency core, so it needs Max's OK first. A pilot
  and a two-spot table fit in a month of nights, which is slow but costs nothing.
- **A rented machine.** Hetzner bills its dedicated-vCPU cloud servers by the hour, and a
  16-vCPU one costs well under a euro an hour (check the current list). wavesim's threading
  scales as about threads^0.8 and tops out around 6, so throughput comes from running several
  independent runs at once, each on 4 threads. docs/development.md puts a performance core at 3.5 times
  an efficiency core. If a server thread is about as fast, a run takes about 8 minutes and four
  at once give about 30 runs an hour. That makes Coxos's table about a day and some ten euros.
  First do one calibration run there: `estimate_seconds` is calibrated on an M5, and the budget
  guard would mis-estimate on another CPU.
- **Not the gogo box.** It is a 2-vCPU product host, and its job is the hourly worker.

**Two practical points.** Disk: one 2D run writes 150–440 MB of frames (`out/` is 5.1 GB
today), so 600 runs would be about 155 GB. A table run must keep statistics only (section 3).
Reproducibility: results are byte-identical across thread counts, but not necessarily across
CPU architectures, because `sin` and `exp` come from the platform's libm. Record the platform in
the provenance, and run a few points on both machines to bound the difference.

## 3. What wavesim needs first

### Direction: can one bed serve every direction?

**Not with today's side walls.** The wave-maker supports oblique incidence. `Drive` in
[`crates/wavecore/src/forcing.rs`](../../crates/wavecore/src/forcing.rs) sets
`k_y = k sin θ`, drives the phase `ωt − k_y y`, and divides the flux by `cos θ`. The Snell and
wave-action test checks it, in shallow water with periodic `y`. Three things stop it serving a
real bed:

1. `wavesim run` never uses it: it builds the maker with `angle: 0.0`
   ([`crates/wavesim/src/ocean/swell.rs`](../../crates/wavesim/src/ocean/swell.rs)).
2. The sides are walls, and a wall mirrors. A swell at θ reflects off each side wall as one at
   −θ, so the domain fills with the crossing pair, a pattern that stands along the shore. The
   wall is exact only for θ = 0 over a bed that is uniform along the shore, which is why it was
   chosen.
3. Periodic `y` lets an oblique wave through, but the bed must then be periodic too, and it must
   satisfy `k_y · L_y = 2πn`. On a 1.2 km box that quantises the direction to steps of about 9°
   for a 13 s swell in 25 m of water. A real reef is not periodic, and joining its two sides
   makes a seam that waves would refract on.

The options:

- **A. One bed per direction (recommended for now).** `tools/fetch_spot.py` crops and rotates a
  bed to any bearing, from a URL or a local GeoTIFF. That takes under a minute and about a
  megabyte. The 290° Pipeline run did exactly this. The cost is geometry: as the swell turns away
  from the shore normal, the shoreline crosses the box at an angle, so the box needs more water
  offshore and more land inland, and the walls mirror a shore that is not square to them. At 20°
  on Pipeline, a box twice as wide agreed within 9% (median). Beyond 20° this is untested, so
  repeat that double-width check at each spot's two extreme directions.
- **B. One bed, an oblique maker, and new side boundaries.** For example, relaxation strips along
  the sides, offshore of the surf zone, pulling towards the incoming oblique wave. This is real
  numerics work with known-answer tests to write first. One such test: an oblique swell over an
  alongshore-uniform beach must give rows that are exact phase-shifted copies of each other. The
  docs already record that oblique waves with dispersion are untested, and that relaxing the
  fine grid's sides towards the coarse run failed (13–22% off near the break). B is worth doing
  only together with directional spreading (below), which needs it anyway.

**Which direction the table's axis means.** The open sea is tens of kilometres beyond the box,
and the shelf in between refracts the swell before it reaches the wave-maker. gogo's ray tracer
(`scripts/wave_rays.py`) already carries swell from open sea to 10 m off each spot. Traced
instead to the wave-maker's depth (23–35 m), and made to report the mean local direction there
as well as the height factor, it would map gogo's open-sea direction onto each run's bearing. At
Ericeira's open spots that correction is small: the rays give Coxos 0.82–1.04 of the open-sea
height across its window at 10–16 s. At sheltered spots, where the Peniche peninsula or Cabo
Raso stands tens of kilometres off, it is the larger part of the effect. This change belongs in
gogo's scripts, not in wavesim.

### Irregular and spectral input

The input is one monochromatic swell, and [limitations.md](../limitations.md) lists that as a limitation. There are three
levels of doing better:

1. **Monochromatic, with a stated convention (v1).** Run a regular wave of height Hs at the
   chosen period, and say so in the table's metadata. The error, mainly that every wave breaks
   in the same place, is part of what the labels then calibrate.
2. **Spread at read time (v1, free).** Weight the table across its own axes when reading it:
   over height by a Rayleigh distribution of individual waves around Hs, over direction by the
   cos^2s spread gogo's rays use (s = 20), over period by the ±12% the rays use. This gives a
   share of waves breaking here rather than further out, for example "the sets break on the outer
   reef", with no new runs. What it misses is everything waves do to each other: groups, surf
   beat, the change in setup, and a broken set wave changing the one behind it.
3. **True irregular input (a later research step).** The source is linear in its strength, so
   the maker could sum many `Drive`s, one per frequency (and direction) component, each with its
   own group speed and Gaussian roll-off, at random phases. That needs:
   - longer runs, 100–200 waves instead of the 4 a run records now, so about 6–10 times the
     cost, and several random seeds;
   - new break statistics: Hs from the variance in each cell, where Hs peaks, and the share of
     time each cell spends breaking (`stats.f32` already holds `break_fraction`);
   - attention to the long waves bound to the groups, for the same reason the maker sits where
     the second harmonic is under 10%;
   - option B above for directional spread, because with walls every oblique component is
     mirrored;
   - tests with known answers first, for example a JONSWAP sea keeping its spectrum over a flat
     bed, and Battjes–Janssen's height decay on a plane beach.

Recommendation: v1 is levels 1 and 2. Level 3 is worth it only if the labels show that v1's
errors depend on the sea state (for example, wrong on long-period groundswell, right on
windswell).

### Other things found

- **Peel needs frames today.** `tools/direction.py` takes the phase at the swell's frequency from
  the stored frames over the last periods. An accumulator in the run (the complex amplitude at ω
  in every cell over the statistics window, two more fields in `stats.f32`) would give
  direction and peel from the statistics alone. A `--no-frames` mode could then keep a table
  run at a few MB.
- **Wall time is not in `run.json`.** Record the estimate and the actual time. Budgeting a batch
  needs them, and they show when `estimate_seconds` drifts.
- **A batch driver.** Something like `wavesim table <spot> --plan plan.toml`. It would be
  resumable (skip a point whose inputs hash to a finished run), run one point at a time on the
  efficiency cores, keep no frames, and write one summary row per run. A reducer would then
  turn those rows into `breaks.json` with the provenance attached.
- **The lineup per spot.** The rows and `x` range, in `spots.toml`, beside the bed.
- **Coxos is not reproducible yet.** It is not in `spots.toml`. Its bed was cropped from
  `data/coxos/coxos_seabed_msl.tif`, a merge of the EMODnet HR LiDAR (~15 m) and the EMODnet DTM
  (~115 m), shifted to mean sea level. That merge is not a tool in `tools/` yet, so a re-crop
  per direction depends on it becoming one.
- **The datum.** The Coxos bed's datum is "lowest astronomical tide + 2.0 m, approximate". A
  0.3 m error there moves the tide axis by a quarter of a step. Check it against the
  Hidrográfico's mean sea level at Cascais and Peniche (gogo's `scripts/tide_check.py` already
  reads that source).
- **Some Coxos rows break deep.** Of the 200 trusted rows, 6 (y = 301.5–310.5 and 394.5–397.5 m)
  break in 10–12 m of water, 470–500 m along `x`, far outside the rest (median 5.1 m). That may
  be the outer reef, or something at the edge of the trusted width. Look at it before a lineup
  is drawn.
- **The bed is smoother than its cells suggest.** Resampled from ~15 m to 3 m, the extra
  resolution adds nothing: no ledge exists in the data. Separately, on 3 m cells the break
  height is about 9% low against converged 1.5 m cells ([limitations.md](../limitations.md)).
- **The bed may not reach deep enough.** The Coxos bed is 40.7 m deep at its deepest, and the
  4.5 m, 18 s corner may want the maker deeper than that (5 m at 16 s needed 42 m at Pipeline).
  Either fetch further offshore (the 115 m DTM is fine for a wave-maker) or cap the table.
- **Wind is not modelled.** gogo's wind term stays. Offshore wind holding up the face, which
  pushes towards plunging, is out of scope.

## 4. Which spots have bathymetry

| Area | Source | Cells | What it covers | gogo spots |
|---|---|---|---|---|
| Oahu North Shore | NOAA CUDEM (`spots.toml`: `pipeline`) | 3 m | Measured topo-bathy lidar over the surf zone | none |
| Oahu | 2013 USACE NCMP lidar DEM | 1 m | No gaps in 1–10 m along the lines checked | none |
| Lisbon–Peniche | EMODnet HR `590_HR_Lidar_Centro` (2011 DGT/APA coastal LiDAR) | ~15 m (0.00013°) | 38.50–40.43°N, 9.53–8.82°W; along each spot's facing it reaches 0.5–1 km out and 5–12 m deep | all 16, in the surf zone |
| Lisbon–Peniche | EMODnet DTM 2024 | ~115 m | The shelf, out to where the wave-maker goes | all 16, offshore only |
| Ericeira, Peniche, Cascais–Oeiras | DGT 2 m MDT, coastal zones, 2011 (600 m at sea, 400 m on land) | 2 m | By request only; requested from DGT on 2026-11-03 for Ericeira, Peniche and Cascais–Oeiras, no reply yet | would be reef-scale where it reaches |

Hawaii has the best data and none of gogo's spots. gogo is Lisbon–Ericeira–Peniche only, by its
frozen decisions. Pipeline stays useful for developing and verifying the method, not as a
forecast. [bathymetry.md](bathymetry.md) predates the EMODnet HR find, and its "no reef-scale
open data for Portugal" still holds: 15 m is not reef-scale. But 15 m does resolve the 100 m
scale over which a breaker's slope is measured, which the 115 m DTM cannot. In this file the
LiDAR's interpolation flag is unset (fill value) everywhere, so measured and interpolated cells
cannot be told apart.

gogo's spots, by bottom type. The type column is my reading, not something in `coast.yml`, so
Max should check it:

| Spot | Bottom (to confirm) | Table worth building? |
|---|---|---|
| Coxos | reef point | **yes**, first; already run |
| Ribeira d'Ilhas | reef point | **yes**, second; 1.5 km south of Coxos, so the two can share a source tile and a pilot's lessons |
| São Lourenço, Pedra Branca, Lagide, São Pedro do Estoril | reef | yes, after the pilot (Lagide's coordinates sit 0.79 km off the coastline; fix them first, gogo S13b) |
| Furnas, Empa, Consolação | reef or mixed? | check the bottom first |
| São Sebastião, Foz do Lizandro, Guincho, Carcavelos, Caparica, Supertubos, Baleal | sand | no: bars move with every swell and the survey is from 2011. For these the rays already carry the shelf, and nothing can see the bars (gogo S13f) |

**The Coxos run, briefly.** A 2 m, 13 s swell from 300°, with the bed cut along 120°. Over the
200 trusted rows:

- It breaks in 5.1 m of water (median; middle half 4.4–5.6 m), or 4.3 m at −1.2 m tide.
- It breaks at 4.2 m crest to trough (middle half 3.9–4.5 m).
- ξ_b is 0.31 (median), and 54 rows plunge (42 at low tide).
- Unlike at Pipeline, the reef turns the swell: at the break it travels +10° from `+x`
  (median), and 109 rows are more than 10° off.
- It peels at 28° (median; middle half 15–52°).

Two things to carry forward. The break height is 1.4 times Komar & Gaughan's 3.0 m for that
swell, while gogo's rays give no shelf focusing (0.97). So either the last 500 m focuses it, or
the tallest-wave convention inflates it. (The inner surf zone is too tall, H/h near 1.0 where
saturated surf zones sit at 0.5 to 0.65, but that is shoreward of the break: on Ting & Kirby's
beach the heights up to the break are within 4% of the laboratory's.)
That is the first number the labels can check, through the `size` faults. And a spot locals know
for heavy, hollow waves comes out mostly spilling. On Pipeline's 3 m bed the cause was a reef
smoother than the real one, and a 15 m bed is smoother still.

**Checked on 2026-11-03, from the two runs' saved statistics and frames, with no new runs.**
Most of the three oddities come from how a run reads its own break, not from the 15 m bed:

- **The datum is right.** The LiDAR is heights above the lowest astronomical tide (its
  `elevation` is `SDN:P01::HGHTALAT`), and the bed is that minus 2.0 m, which is mean sea level at
  Cascais to within about 0.2 m. Its per-cell `value_count` and `stdev` layers are empty too, so
  the file cannot say what a 15 m cell hides.
- **The rocks reflect the swell.** Fitting incident and reflected first harmonics to the frames
  gives a reflection of 0.25 (median) over the 90 m seaward of the break, against 0.08–0.12 on
  Pipeline. The break point sits 63 m (median, 0.7 of a wavelength) in front of the shoreline,
  where Pipeline's is 135 m. The tallest-wave rule therefore lands on an antinode of incident plus
  reflected wave: the break height is 1.62 times linear shoaling of the incident 2.08 m, against
  1.29 on Pipeline. Dividing out 1 + 0.25 (an upper bound: it assumes the point sits exactly on
  an antinode) leaves about 3.4 m, 1.1 times Komar & Gaughan; averaging the height over half a
  local wavelength, which flattens the standing pattern, gives the same 3.4 m. Splitting incident
  from reflected cell by cell at the break does not work: the waves there are too steep for a
  first-harmonic fit, and it raised Pipeline's heights by a third.
- **The six deep rows are near-ties.** On each, a hump 400 m out in 10–12 m beats the real break
  in 3.4–4.3 m, which is 300–450 m further in, by 1–2% in height. Taking the shoreward-most cell
  within 3% of the tallest removes them here and the four on Pipeline's 3.5 m, 16 s run, moves the
  median break depth by 0.15–0.4 m on every run, and moves 10–20% of rows 30–50 m shoreward.
- **"Mostly spilling" is not a reading error.** wavesim takes the slope over the half wavelength
  seaward of the break point, the approach the wave climbs, which here is 0.04. From the break
  point to the shoreline the bed rises 0.079 (median), which would give ξ_b 0.62 and 123 plunging
  rows of 200. But that is the rock face the wave runs up, not a reef it breaks over (next point),
  and measuring shoreward instead breaks Pipeline: its reef flat lies shoreward of the break, and
  its plunging rows fall from 61 to 1. The seaward slope stays.
- **The model's waves don't break on a reef.** The breaking flag first reaches 0.2 in 0.7 m of
  water (median), where the waves are still 2.7 m tall, and no breaking at all is flagged deeper
  than 2 m. On Pipeline the flag also first comes on near the shore, but the waves have already
  lost height on the reef flat before it (3.1 m down to 1.1 m). In this bed, 15 m off the coast,
  Coxos is a ramp up to a steep rocky shore with no shelf in front, and the waves surge up the
  rock and reflect. Its breaker type in this bed is therefore unknown, not spilling: Battjes'
  number assumes the wave breaks where it is tallest. Whether the real reef has a shelf that 15 m
  cells miss is the one question these files cannot answer, and it is the one the DGT 2 m data
  would settle.

wavesim now reads its breaks this way (2026-11-04), and `wavesim breaks` re-read both Coxos runs
from what they saved. Mid tide, with low tide in brackets:
- break depth 4.8 m (4.2), height 4.1 m (4.0);
- no deep rows left;
- reflection 0.26 (0.23);
- 68 shore-break rows of 200 (48).

On Pipeline's runs reflection is 0.06–0.10, and there are no shore breaks except 14 rows of the
small 1.5 m swell, on the inner reef. Break depths there moved 0.15–0.6 m shallower and heights
1–2% lower.

## 5. How gogo would use it

### Where gogo is, and what that allows

From gogo's README (Status, 2026-10-27) and `gogo-notes.md`:

- **Stage 2, the harness, is done.** That is as-of features, the event-grouped dataset, five
  metrics against five baselines, and `gogo backtest`. So "no score improvements until the
  harness exists" is satisfied.
- **Stage 3's rule then applies:** a change lands only if the backtest improves, or is neutral
  for a written reason. Every candidate so far (`size_period:typical`, `dir_taper`, `shadow`,
  `rays`, `rays:size`) is built and waiting, because **the Stage 1 gate, about 100 real labels
  across several swell events, is not met.** Without real pairs, every Δ reads n/a.
- **On 2026-10-14 gogo decided "not doing: break-scale physics".** That covers break depth with
  tide and breaker type, because no public data had the seabed at the break ("EMODnet at ~100
  m"). The decision is to revisit only with labels that show a tide × size interaction the
  low/mid/high classes miss. The 15 m LiDAR weakens the premise. It does not meet the condition.

So:

- **Now:** build the table in wavesim. That is wavesim's own work and touches nothing in gogo.
- **When Max reopens the 2026-10-14 decision** (the trigger it names, or the label gate being
  met): add the table to gogo as candidates only, following `rays`. Run `candidates.movement`,
  which needs no labels, to show how big the bet is and which days a `checked` pair at two
  spots would settle.
- **Never without a number:** making it the default and bumping `SCORE_VERSION`. That needs a
  paired Δ whose interval is clear of zero under `best_known`, with the lead policies no worse
  (gogo S13a).

### How it plugs in

- **Data and reader.** `src/gogo/data/breaks.json` and `gogo/breaks.py`, read at score time
  from the hour's own fields, as `rays.py` is. No migration and no worker change. Q1
  (`best_known`) feeds it ERA5 swell and the archive's sea level (from late 2022). Q2 feeds it
  forecast snapshots at the as-of. The table is the same in both, and only its inputs differ.
- **Separate candidates for separate claims**, so the backtest can tell which part helps:
  - `breaks:size`: the size gate reads the table's break height instead of the offshore height.
    The spot ranges were written in offshore height, so re-anchor them the way
    `size_period:typical` did: a typical day scores exactly as it does now.
  - `breaks:tide`: replace `tides: [low, mid]` with what the table says the tide does to this
    swell, such as break depth and ξ_b. This is the tide × size interaction the 2026-10-14
    decision asks labels to show.
  - `breaks:peel`: a close-out penalty where the peel angle is near 0 across the lineup.
- **Reasons stay one sentence.** For example: "1.6 m at 14 s from 305° breaks at 3.4 m in 4.5 m
  of water at mid tide, plunging, peeling about 30°."
- **Per spot.** Only tabulated spots change, which fits `pinned:<version>`: change one spot,
  hold the rest, and ask whether the change helped. A table version (the digest of its
  `breaks.json` entry) plays the role `spec_version` plays for specs, and impressions would
  carry it if it ever ships.
- **Sample size.** The headline metric counts same-day pairs of spots, and ties drop about half
  of them (gogo S10). Only pairs involving a tabulated spot can move, so a Coxos–Ribeira table
  needs labels at those two spots specifically, including `checked` rows, across several swells
  and tides.

## 6. Validation: the first real-world check of wavesim

So far wavesim is verified against exact solutions and laboratory beaches. Its only real-world
comparison, Pipeline, is against secondary sources that disagree with each other by 250 m. gogo's
labels would be the first real test, and an indirect one: a label is a blind 1–5 rating, a
would-return, optional fault codes (`size:±1`, `tide:±1`, …) and a time interval. It is not a
measured wave. What the labels can test is the **ordering** wavesim implies (which days, which
tides, which swell directions are better at a spot), not its metres.

1. **The ranking test.** Is pairwise accuracy on same-day pairs better with a `breaks`
   candidate than with the incumbent? gogo's harness answers this as it stands.
2. **Faults against the physics.**
   - `size` faults at Coxos under the incumbent should line up with where the table's break
     height differs most from the offshore height, and should fall under `breaks:size`. A
     per-spot scale factor fitted later (S18) says how far off wavesim's height is. One that
     holds steady across swells is a bias that can be corrected. One that moves with period or
     direction is a physics error in wavesim or in the bed.
   - `tide` faults should cluster where the table says the tide shuts the spot, for that swell
     size. A cluster there is the evidence the 2026-10-14 decision asks for. A cluster elsewhere
     says the model's tide response is wrong.
3. **Ratings against ξ_b and peel.** At a reef rated for advanced surfers, ratings should rise
   with ξ_b and with a peel neither near 0 (close-out) nor near 90°. A flat relation means the
   table's breaker type carries no information there. Given how smooth the bed is (section 4),
   that is a live possibility.
4. **Write the expectations down before looking**, as both projects do with their test bounds.
   For example: the `breaks:size` paired Δ is positive on pairs involving Coxos or Ribeira;
   `size` faults at Coxos fall by at least a third; the plunging share at Coxos is higher at low
   tide in the labels' best sessions.
5. **Optional, and a gogo product decision.** For tabulated spots only, the card could ask two
   absolute, blind questions: where it broke (inside, main peak, outside) and whether it closed
   out. They are observations, not comparisons, so they do not anchor the rating. They would
   lengthen a card whose gate is 15 seconds, though, and `kind=cam` sessions could answer the
   first instead.

Plan on at least 20–30 real labels at tabulated spots, across five or more swell events and
across tides, before reading anything. Ties halve the usable pairs. The labels cannot test
absolute height, tube size, or anything finer than the bed, which is 15 m in Portugal.

## Next steps

Parked with the rest of this doc; the live plan is [spot-sheets.md](spot-sheets.md).

1. **Throughout, and the gate for everything on gogo's side:** keep logging real sessions at
   Coxos and Ribeira, including `checked` rows on the same morning.
2. Done 2026-11-04: the climatology count (section 2). Coxos needs about 600 runs, Ribeira
   about 960. Still open: which period field, and whether the pilot allows a coarser axis.
3. Make Coxos reproducible: a `[coxos]` table in `spots.toml` and the LiDAR + DTM merge as a
   tool (the datum is checked, section 4).
4. wavesim changes, each with a test. Done on 2026-11-04: how a run reads its break (the break
   point as the shoreward-most cell within 3% of the tallest, and `reflection` and `shore_break`
   on every break point, see [data-format.md](../data-format.md)). Still to do: wall time in
   `run.json`, `tools/direction.py` reading the first harmonic a run now saves so direction and
   peel need no frames, `--no-frames`, and the resumable `wavesim table` batch driver with its reducer.
5. Draw the Coxos lineup in the bed's frame.
6. The pilot, 40 runs at Coxos, about two nights on the efficiency cores. Before running it, set
   bounds for interpolating to the midpoints, for example break depth within 0.5 m, break
   height within 10%, ξ_b within 0.05. Then run the double-width wall check at the window's
   extreme directions.
7. Choose the venue for the full tables: laptop nights or a rented machine, after one
   calibration run there and a cross-platform comparison of two points.
8. The full, climatology-cut tables for Coxos and Ribeira, reduced to `breaks.json` with
   provenance.
9. In gogo, and only after Max reopens the 2026-10-14 decision: rays traced to the wave-maker's
   depth, with the local direction; `breaks.py`; the three candidates; and the movement report.
10. Validation: the backtest on real pairs, against expectations written down before looking
    (section 6), and only then any question of shipping.
