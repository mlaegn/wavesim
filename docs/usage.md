# Using wavesim

How to run wavesim's three jobs, a swell over a real coast, one wave broken side-on and one wave down a pool, and what each one does on the way. The [README](../README.md) has the short version and the [prerequisites](../README.md#quick-start). The viewer is in [viewer.md](viewer.md), the scheme and its tests in [numerics.md](numerics.md), and what the model cannot do in [limitations.md](limitations.md).

- [Use the library](#use-the-library)
- [Run a swell over a real bed](#run-a-swell-over-a-real-bed)
- [Break one wave side-on](#break-one-wave-side-on)
- [One wave down a pool](#one-wave-down-a-pool)

## Use the library

```rust
use wavecore::{Bathymetry, Grid, Solver, State};

let grid = Grid::new(64, 48, 3.0, 3.0);            // 64 x 48 cells, 3 m each
let bed = Bathymetry::plane_beach(&grid, 0.02, 8.0); // 2% slope, 8 m deep offshore
let mut state = State::lake_at_rest(&grid, &bed, 0.0);
let solver = Solver::new(grid, bed);

let dt = solver.stable_dt(&state);
solver.step(&mut state, dt);
```

## Run a swell over a real bed

Fetch the seabed once. This reads only the window it needs (under 1 MB) from NOAA's public bucket:

```bash
uv run --python 3.12 --with rasterio --with numpy --with scipy --with pyproj \
    tools/fetch_spot.py pipeline
```

```bash
cargo run --release -p wavesim -- info data/pipeline.json
```

Send a swell over it:

```bash
cargo run --release -p wavesim -- run data/pipeline.json --height 2.5 --period 14
```

That writes `out/pipeline/` (both `data/` and `out/` are git-ignored): the reef on the bed's own cells, and in `out/pipeline/coarse/` the coarse run that carried the swell across the shelf. Options: `--tide` (metres above mean sea level), `--duration`, `--frame-interval`, `--manning`, `--dispersive false` (plain shallow water, for comparison), `--breaking-viscosity` (experimental: broken waves lose height on the way to the shore as the laboratory's do, but at Coxos in 2D it starts breaking too early, see [docs/ocean/surf-zone.md](ocean/surf-zone.md); recorded in `run.json` as `breaking_viscosity`, and not with `--handoff-y`), `--shallow-inside <run>` (experimental: plain shallow water from the break line of an earlier run of the same bed, swell and tide to the shore, so broken waves dissipate as shocks; right on the laboratory beach, not on the reef lines; recorded as `shallow_inside_from`, see [docs/ocean/surf-zone.md](ocean/surf-zone.md)), `--single` (everything on the bed's own cells, on one grid), `--max-minutes`, `--priority`, `--threads`, `--out`.

**What the run plans for itself.**

- **Where the wave-maker goes.** It makes a sinusoid, and a real swell is only close to one in deep enough water: in shallow water a second harmonic is bound to it (sharper crests, flatter troughs), and a sinusoid sheds the harmonic it lacks as a separate wave that beats with the swell and moves where it breaks. So the maker goes in the shallowest water where that harmonic is at most 10% of the wave, along its whole line: about 23 m for a 2.5 m, 14 s swell at Pipeline, which puts it beyond the 10–14 m shelf the swell crosses for a kilometre before the reef. The bigger and longer the swell, the deeper it goes; a bed that does not reach deep enough is an error that says so.
- **How much bed it uses.** Everything further offshore than the maker and its sponge (one and a half wavelengths) need is cropped off, so one long bed serves every swell.
- **How long it runs.** By default, long enough for the swell to ramp up gently (over four periods, which stirs up less slow sloshing), reach the shore at its group speed, settle for four more periods, and then break four times while the run records them. The surf zone's setup and slow motions take that long to form: at Pipeline the waves 130 m out were still shrinking period by period five periods after the first full one arrived. If the waves recorded are still changing by more than 3% a period, the run says so.
- **How it breaks.** At each break point the run works out Battjes' (1974) surf-similarity number, the slope the breaking wave meets (the bed's rise over the half wavelength seaward of it) over the square root of its steepness at breaking, and names the breaker: spilling (mellow) below 0.4, plunging (heavy, hollow) to 2.0, surging above. It is the textbook rule of thumb from laboratory beaches, not a computed shape, and it is sharp at the edges: Ting & Kirby's plunging breaker comes out at 0.41. Two things beside it say when not to trust it. `reflection` is how much of the swell the shore sends back (0.26 against the rocks at Coxos, 0.06 to 0.10 at Pipeline); where it is large, the height at the break point includes the reflected wave. `shore_break` marks a row whose shoreline is less than half a wavelength beyond the break point: the wave breaks onto the shore, and Battjes' number, which assumes it breaks where it is tallest, says little there. `wavesim breaks out/pipeline` prints it stretch by stretch along the shore, from what a run saved, without simulating anything.
- **Where it breaks.** For every row along the shore, the run records the break point: where the wave is tallest, from its height measured wave by wave (crest to trough within each period, so a slow drift of the mean level does not inflate it). That is where Ting & Kirby's laboratory saw its waves break, within 0.4 m.
- **Two grids.** The swell crosses the shelf on cells twice as large as the bed's, where the fifth-order scheme keeps its height (6 m cells across the Pipeline shelf come within 1.5% of 3 m ones). The reef runs on the bed's own cells, from where the water is shallower than 2.5 wave heights or the swell shorter than 20 coarse cells, whichever is deeper (8 m at Pipeline). Along its offshore edge, a relaxation zone a wavelength wide pulls the fine run towards the coarse one: the swell comes in, and what the reef sends back goes out. The fine run starts two periods before the swell reaches it. On a test beach the two grids together give the same waves as one fine grid to within 2.3% (8.3% at worst), and the run warns if the coarse run breaks inside the zone, in the middle half of the width, where it would hand the fine grid a broken wave. A swell too short for the coarse cells is refused, and `--single` runs everything on one grid.
- **The sides are walls.** For a swell travelling along `+x` a wall is a mirror, so an alongshore-uniform bed gives an exactly uniform run. On a real bed refraction carries energy sideways, and the mirror image of the bed at a wall can focus it: over the Pipeline shelf, a 600 m wide domain gets wave heights in its middle wrong by 10% (median, up to 36%) against a 2 km wide one, and a 1.2 km wide one by 4% (up to 12%). So the bed is twice as wide as the part worth looking at, the runs record the outer quarter on each side as a margin, and the viewer trims it. Both grids have their walls in the same places; relaxing the fine grid's sides towards the coarse run instead imposed the coarse surf zone, which it cannot resolve, on the fine one (13–22% off near the break).

The swell travels along `+x` of the bed's frame, so its direction is chosen when the bed is fetched: `bearing` in `spots.toml`, or `--from 290` for a swell from 290° at the wave-maker, written as `data/<spot>_290.json`. Add your own spot by adding a table to `spots.toml`. Coxos is built in two steps, because its seabed is merged from two sources first:

```bash
uv run --python 3.12 --with rasterio --with numpy --with scipy tools/merge_bed.py coxos
```

```bash
uv run --python 3.12 --with rasterio --with numpy --with scipy --with pyproj \
    tools/fetch_spot.py coxos --from 300 --out data/coxos
```

Once a spot's runs are done, one per direction and tide, `tools/spot_sheet.py` boils them down to its spot sheet ([docs/ocean/spot-sheets.md](ocean/spot-sheets.md)): for each run, the breaking zone, the break points and the takeoffs, in latitude and longitude, written to `out/sheets/<spot>.json` with a preview map beside it (`out/sheets/<spot>.html`, on satellite imagery). The runs it reads are listed under `[<spot>.sheet]` in `spots.toml`.

```bash
uv run --python 3.12 --with numpy --with scipy --with pyproj --with contourpy tools/spot_sheet.py coxos
```

**Running it on a laptop.**

- A 2.5 m, 14 s swell at Pipeline crosses the shelf on 319 × 200 cells of 6 m and runs the reef on 179 × 400 cells of 3 m, for 328 simulated seconds (so that the surf zone settles before the four waves recorded): **11.7 minutes on three threads on the efficiency cores**, cool and quiet, about 9 on four, within the default limit of 12 minutes. With `--priority normal` it takes about a third as long, on the performance cores, and heats the laptop.
- The solver uses **4 threads** by default, not every core. Raise it with `--threads`, up to half the machine's cores (`--threads 0` asks for that half); `WAVESIM_ALL_CORES=1` lifts the ceiling. The results are byte-identical for any number.
- For a quick look, fetch a coarser bed with `tools/fetch_spot.py pipeline --cell 6` and run it with `--single`: 6 m cells get the refraction over the shelf right but are too coarse for the break itself.

## Break one wave side-on

```bash
cargo run --release -p wavesim -- slice reef      # or gentle, steep
```

This sends one wave, a solitary wave 2.4 m high in 8 m of water (a stand-in for one big wave of a set), onto a made-up seabed and follows its surface with the slice solver until the lip lands, writing frames to `out/slice-<seabed>/` (format in [docs/data-format.md](data-format.md#slice-wavesim-slice-version-1)). The same wave goes onto each seabed, so the differences come from the bed alone:

| Seabed | Slope parameter | Face vertical in | Crest then | Height / depth | Lip thrown | Tube, tall x wide | Vortex ratio | Computing |
|---|---|---|---|---|---|---|---|---|
| `gentle`: plane slope 1 in 22 | 0.13 | 2.00 m | 3.69 m | 1.85 | 12.3 m | 2.24 x 2.75 m | 2.31 | 27 min |
| `steep`: plane slope 1 in 15, then a shelf 0.4 m deep | 0.19 | 1.18 m | 3.27 m | 2.77 | 10.7 m | 1.61 x 3.14 m | 2.19 | 17 min |
| `reef`: 1 in 10 ramp onto a shelf 0.96 m deep | 0.28 | 0.96 m | 2.66 m | 2.77 | 9.1 m | 1.45 x 2.58 m | 2.31 | 8 min |

All three plunge, as Grilli et al.'s slope parameter says they should (plunging between 0.025 and 0.30). On the long gentle slope the wave grows for longer and breaks in deeper water, so its lip and tube are the biggest; on the steep beach and the reef it breaks sooner, onto water a third as deep as it is tall. A solitary wave would spill only on slopes gentler than about 1 in 150, far longer than this solver can afford. The height-to-depth ratios at breaking come within 2% of the empirical fit `0.841 exp(6.421 S0)` that later papers attribute to Grilli et al. (1997) for plane slopes (1.88 and 2.76); the original was not available to check it against, so it is reported, not tested.

**The tube's shape.** Besides the box around the tube, a slice records its equivalent ellipse, the one with the tube's centroid and second moments of area, and the ratio of that ellipse's long axis to its short one: Mead & Black's (2001) vortex ratio, a field measure of how heavy a barrel is. As quoted from them (the paper itself was not checked), 1.6 to 1.9 is extreme breaking intensity, 1.91 to 2.2 very high, 2.21 to 2.5 high, 2.51 to 2.8 medium to high and 2.81 to 3.1 medium. The box understates a leaning tube's shape, and every tube here leans: its long axis falls towards the shore at 15 to 45°. `wavesim tube out/slice-*` measures it again from each slice's last frame, so older slices get it without running again. It means little for a curl under about half a square metre: those give 2.4 to 3.6, and change with the node spacing.

The run is guarded like `wavesim run`: on the efficiency cores, it times its first five steps and refuses a run that would take longer than `--max-minutes` (30 by default: a slice uses one efficiency core, so it is slow but cool), and stops one that does, keeping what it has. It also stops a lip that is still in the air three times as long after it curled as a stone dropped from the crest takes to reach the seabed: every lip that landed did so within 2.3 times that, and the ones that went past it never landed but shortened their steps until they failed, one of them for 12 s of the wave's time (stopping it cut that run from 19.5 minutes to 9). `--finest` sets the closest node spacing (0.4 m by default): halving it makes a run about ten times longer.

**Handing over from the main model.** `--handoff-depth 4.8` lets the main model (Serre-Green-Naghdi, in a strip one line wide) carry the wave until its crest is over water 4.8 m deep, then hands its surface and velocity to the slice solver, which covers only the water from 60 m behind the crest to the shore. The surface's velocity comes from the main model's own profile in depth, and its breaking switch is off for the approach: it would turn dispersion off for a wave this tall while it is still only shoaling. On the steep beach, handing over at 4.8 m and at 3.2 m gives the same break as the slice solver all the way, within bounds set before the runs (face vertical within 2 m and 0.2 s, crest within 5%, lip throw within 15%, tube within 20%), in less than half the time:

| | Slice solver all the way | Hand-off at 4.8 m | Hand-off at 3.2 m |
|---|---|---|---|
| Face vertical | 15.97 s, 222.3 m along | 16.03 s, 222.7 m | 16.08 s, 223.0 m |
| Crest then | 3.27 m | 3.20 m | 3.16 m |
| Lip thrown | 10.72 m | 10.58 m | 10.37 m |
| Tube | 1.61 x 3.14 m | 1.56 x 3.03 m | 1.55 x 2.96 m |
| Computing | 17 min | 7.2 min | 5.6 min |

The earlier hand-off is the closer, as it should be: the main model is the more accurate the deeper the water. This is the way to real reefs: the main model brings a swell across the shelf, the slice solver breaks it. macOS reported no thermal warning, slowdown or power limit at any of 26 readings, 30 s apart, through both hand-off runs.

**What it finds on Pipeline, in short** (on the 2013 lidar, swells from 310° but for one from 290°; the details are in [docs/ocean/pipeline.md](ocean/pipeline.md)):

- **Where it breaks.** The bigger and longer the swell, the further out and the deeper: on y = 421.5 m a 1.5 m, 16 s swell stands up in 2.3 m of water, a 3.5 m one 118 m further out in 6.5 m, and a 5 m one breaks on the outer reef instead, another 450 to 570 m out, in 9 to 11 m. The slice and the 2D run agree on where within 20 m. From 290° instead of 310°, the 3.5 m swell is focused by the outer reef, half as tall again in 8 m of water, and breaks there.
- **How heavy.** Most waves plunge, but only just: the lip closes a tube about a metre across or less, for every swell from 1.5 to 5 m. Some of the smaller swells' lips never land at all, only curling at the top, which is how a spilling break starts. The one big barrel, 2.5 by 3.7 m on y = 511.5 m, comes from a single 1 m line of lidar and is gone once the bed is averaged across 20 m.
- **Why the tubes are small.** A hollow tube needs a surf similarity ξ₀ near 1 or more (on plane beaches, about 1 in 10 for a 2 m, 12 s swell). Pipeline's lines give 0.17 to 0.55: the reef rises 0.03 to 0.06 where the waves stand up, with no hidden ledge, and the waves meet it square, so cutting the slices at an angle would not change that.
- **What is still open.** What a slice leaves out: the waves peel along the shore, their crests at about 20° to the line they break along, and their height changes by up to 2 m over 60 m. A made-up 3D test of the peel alone, depth lines at 20° on a plane slope, made the tube about 9% smaller, not bigger ([docs/3d-box.md](3d-box.md)), so the peel does not explain it. The changing height is untested: that test's wave was as tall all along its crest. Or the real reef is steeper than this survey shows.

**On a real reef: one line across Pipeline.** The 2D run brings the real swell in over the real reef, and saves one line of the sea when a settled crest passes a chosen depth on it; the slice solver breaks that wave over the same line from the 1 m lidar, averaged across a strip 50 m wide:

```bash
uv run --python 3.12 --with rasterio --with numpy --with scipy --with pyproj \
    tools/fetch_line.py data/pipeline.json --y 511.5   # the 1 m lidar along y = 511.5 m, over 50 m
cargo run --release -p wavesim -- run data/pipeline.json --height 2.5 --period 14 \
    --threads 3 --max-minutes 15 --handoff-y 511.5 --handoff-depth 9 --out out/pipeline_handoff
cargo run --release -p wavesim -- slice --line data/pipeline_line_511.5_w50.json \
    --handoff-file out/pipeline_handoff/handoff_y511.5.json
```

The saved file records the run's tide and swell, so the slice puts the wave over the water it was saved in (the line, relative to mean sea level, is lowered by the tide) and takes the run's period; a `--period` that differs is an error.

The slice hands over only the followed wave, between the troughs either side of its crest, tapered to still water beyond: in a swell the wave ahead is breaking where this one will, and its foam cannot be followed this way. The water ahead is therefore still, not the previous wave's backwash, and the velocity across the line is dropped, a slice being two-dimensional. The slice's bed is the averaged line, simplified to the points that keep it within 10 cm, and it ends in a wall where the water is half a metre deep. The results below, up to the check that led to the averaging, were run on single 1 m lines (`--width 0`); the averaging changes the tube, and little else.

What that line, six more along the reef and other swells and seabeds give is in [docs/ocean/pipeline.md](ocean/pipeline.md): one line across Pipeline, seven along the reef, heavy and mellow swells, the surf-similarity rule on plane beaches, the swell's direction, and the check against the real place.

`--handoff-y` can be given several times: one 2D run then saves every line, each at its own first settled crest, so several lines along the reef cost one run. The hand-off point must lie at least about half a wavelength inside the fine grid, so that the trough behind the wave is in the saved line. The fine grid starts in water about 2.5 wave heights deep, so for a small swell it would start shoreward of a deep hand-off point; the 2D run then starts it further offshore, as far as each point needs. Only where the wave-maker leaves no room for that does it refuse, at once and saying why, rather than after minutes of running. A slice whose line still does not reach back far enough is refused too, and so is a wave saved with its crest past 0.30 of the total depth, where the 2D run's breaking switch has begun to act on it, or one saved shoreward of where the run's waves broke: a wave that has broken and re-formed is low again, so its crest does not show it. The run says so when it ends, and records where in the saved line (`broke_seaward_at`).

`--handoff-depth` without `--handoff-file` brings the swell in along the line alone instead. That overestimates waves wherever the reef spreads energy sideways, which a single line cannot: on this line its crest at 9 m was three times the 2D run's, and it broke 40 m further out.


To watch a slice, see the viewer's [side view of a break](viewer.md#side-view-of-a-break).

## One wave down a pool

```bash
cargo run --release -p wavesim -- pool pools/basin-a.json --check   # the design, and what to expect
cargo run --release -p wavesim -- pool pools/basin-a.json           # run it
cargo run --release -p wavesim -- export out/pool/basin-a --until 45  # a small copy, for a web page
```

A pool is a small file: the basin, the depth, the wave, the row of modules that makes it, the reef and the absorbing beach ([the format](data-format.md)). `--check` refuses a design the model could not be believed on, and says why. A run sends one wave down the pool, stops once the water is calm again, and prints where the wave broke, the rides it gave, the energy it took and the waves an hour the pool could make. It writes an ordinary run directory, `out/pool/<name>`. The guards are those of `wavesim run`: the efficiency cores, 4 threads, 12 minutes.

**In the browser.** The viewer shows a pool with the line where the wave breaks on the water, coloured by how fast it peels and thick where it can be ridden, a ring where each surfer takes off, a ball where the wave is breaking for them at that moment, and the numbers beside it. A run of half a symmetric pool is shown whole. `wavesim export` writes a copy a tenth of the size in `out/export/<name>`, on cells twice as wide, for a web page (see [View a run](viewer.md#view-a-run)).

**The tube, from a section.** A depth-averaged run breaks a wave as a bore, so it says where and how fast the wave breaks but not the shape of its lip. A slice along the wave's own path does:

```bash
cargo run --release -p wavesim -- slice --pool out/pool/basin-a --section 30
```

That cuts through the break point on the row 30 m across the pool. The path is traced back from it against the slope of the front's arrival times, which the run keeps: straight down the pool from the modules, then turning over the reef towards its depth lines as Snell's law says, and on from the break point across the shelf. The pool runs again from the start, exactly as before, until the crest is two depths short of the reef's foot on that path. Its surface and its velocity along the path start the slice, over the pool's own floor along the path. Handed over at the foot itself, the slice would start from a bump the depth-averaged model puts on the crest where a 1 in 6 floor turns up. Running the pool again costs about half a minute for basin A on 4 threads; the slice after it is one efficiency core, as for any slice. `--handoff-depth` hands over on the reef instead, and the hand-off is refused if the crest there is not the first run's, or if the surface ahead of it stands higher. A straightened path leaves out what the crest does sideways between the hand-off and the break, and the peel: [docs/pool/plan.md](pool/plan.md), step 10. Square on to a straight reef, the section is the made-up floor of [docs/pool/results.md](pool/results.md) under the pool's own wave.


**The tube in 3D.** When a pool run has slices, the viewer lays the tube along the break line, peeling as fast as the pool run's break: see [a pool's tube in 3D](viewer.md#a-pools-tube-in-3d).

**A bigger basin A.** Basin A's tube is 0.74 m tall, too low for a surfer to stand in. `pools/basin-a-big.json` keeps its reef's shape and point under a 2.2 m wave made in 6 m of water, over a shelf 0.92 m deep: as deep against the wave as basin A's 0.5 m is against its 1.2 m. A wave over about 0.37 of the depth where it is made is refused (close to breaking there, or a push too abrupt for the modules), so 2.2 m is near the most 6 m of water allows; a real pool that deep would be unusual. A bigger wave travels faster, and on a long straight reef the peel is its speed over the sine of the reef's angle, so on basin A's 55° reef it peeled at 10.5 to 10.7 m/s, past the 10 m/s the metrics count as ridable, and the pool reported no ride of 30 m. Turned to 66°, its reef slows the peel to 9 m/s; a reef turned that far reaches further down the pool, which the design check then wants 270 m long, with a beach 30 m wide. Both run on 2026-12-17 on 4 efficiency cores, with three slices each on one:

| | Basin A | Bigger, 55° | Bigger, 66° |
|---|---|---|---|
| Pool, one half | 170 × 60 m | 210 × 60 m | 270 × 60 m |
| Crest where it breaks | 1.05 to 1.39 m | 1.95 to 2.47 m | 1.81 to 2.95 m |
| Peel, along the arm | 8.2 to 8.6 m/s | 10.5 to 10.7 m/s | 8.5 to 9.3 m/s |
| Ride, each way | 96 m in 11.6 s | none of 30 m (too fast) | 132 m in 14.7 s |
| Tube, height by width (three slices) | 0.74 by 1.15 to 1.19 m | 1.33 by 2.18 to 2.32 m | 1.31 to 1.34 by 2.45 to 2.66 m |
| Vortex ratio | | 2.25 to 2.37 (high) | 2.44 to 2.73 (high to medium-high) |
| Compute | 4.9 min | 9.3 min, slices 5 min each | 10.8 min, slices 7 to 10 min each |

The tube grows with the wave, close to in proportion (1.8 times the wave, 1.8 times the tube), as it should in a model with no viscosity or surface tension, and turning the reef leaves its height alone and widens it a little. In 6 m of water a slice needs 45 m of path behind its crest, so the section at y = 20 m is refused; the slices are at 27, 35 and 50 m. The pool file holds the 66° design; the 55° one is in this file's history.

**A design, by optimiser.** A design file names a pool, which of its numbers may change, between what limits, and the wave wanted: a peel speed held along so many metres of the break, a height where it breaks, and how much the wave's energy counts. `wavesim pool design` runs one version after another, as `wavesim pool` does, and moves the numbers by Nelder and Mead's simplex method towards the wave wanted ([the format](data-format.md)):

```bash
cargo run --release -p wavesim -- pool design pools/basin-a-beginner.json --check   # where it starts, how long it could take
gh workflow run design.yml -f design=pools/basin-a-beginner.json --ref <branch>      # run it on GitHub
```

It starts where the formula for a long straight reef puts the reef's angle, or the modules' delay: so the runs go on what that formula does not know, the point, the ends and the height. Every version tried, and how it scored, goes to `out/design/<name>/design.json`, and the best to `best.json`, a pool file of its own. A design is tens of runs, an hour or two for basin A, so it is refused on the laptop unless `--max-minutes` allows it all, and the workflow runs it on GitHub's machines. Basin A's two designs, a beginner wave of 7 to 8 m/s and an advanced one of 9 to 10 m/s from the firing alone, both missed: over every delay tried the peel stayed between 8.3 and 8.8 m/s. On that reef the reef sets the peel, and the firing only trims it ([docs/pool/plan.md](pool/plan.md), step 11).

**Against other models.** `wavesim pool measure <run>` reads a run's frames for where each row breaks, how fast the break runs and how high the wave is there, and `--steep-deg` sets the front's slope that counts as breaking (30° by default, as in a pool run). The benchmark sends basin A's wave down wavesim, SWASH and FUNWAVE-TVD on GitHub's machines and measures all three this way, at 15°:

```bash
gh workflow run ci.yml -f bench=true --ref <branch>   # about 15 minutes; the table is in the run's summary
```

`pools/basin-a.json` is a pool of our own: a straight wave meets a V-shaped reef and peels both ways from its point. The model, what it can and cannot say about a pool, and what comes next are in [docs/pool/plan.md](pool/plan.md).
