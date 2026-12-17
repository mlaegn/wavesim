# wavesim

![wavesim](img/header-banner.png)

A nearshore wave solver in Rust, built to be verified before it is trusted.

`wavesim` solves the nonlinear shallow-water equations, with optional Serre–Green–Naghdi dispersion so that big swells shoal and break where they should, on a Cartesian grid to model how water moves over a sloping or uneven bed, including real 3 m bathymetry cropped from NOAA data. The numerical core, `wavecore`, is a pure library with no I/O, no graphics and no GDAL, and its kernels are pure functions of the cells they touch.

It is a depth-averaged model. It captures shoaling and breaking as a bore, not an overturning lip.

## Table of Contents

- [Overview](#overview)
- [Documentation Map](#documentation-map)
- [Architecture](#architecture)
- [Quick Start](#quick-start)
- [Run a swell over a real bed](#run-a-swell-over-a-real-bed)
- [View a run](#view-a-run)
- [Break one wave side-on](#break-one-wave-side-on)
- [One wave down a pool](#one-wave-down-a-pool)
- [Numerics](#numerics)
- [Verification](#verification)
- [Project Structure](#project-structure)
- [Development](#development)
- [Limitations](#limitations)
- [License](#license)

## Overview

| Component | Description |
|---|---|
| **Grid** | Uniform Cartesian grid in metres, with three ghost layers on every side |
| **Bathymetry** | Bed generators: flat, plane beach, rough bed |
| **State** | Depth `h` and momentum `hu`, `hv`; reflective walls; volume and momentum diagnostics |
| **Forcing** | Internal wave-maker (oblique incidence supported), a second one driven by a paddle's stroke, alone or as a row of modules fired in turn, for wave pools, absorbing sponge layers, Manning bottom friction, optional periodic boundaries in `y` |
| **Bed files** | A documented format for a real seabed; `tools/fetch_spot.py` crops one from a remote GeoTIFF, rotated so `+x` is the wave direction, and `tools/merge_bed.py` first lays a fine seabed over a coarse one where no single source reaches from the surf zone to the wave-maker (Coxos) |
| **Runs** | `wavesim run` sends a swell over a bed and writes frames (the surface and a breaking indicator) in a documented format a viewer can read. It carries the swell across the shelf on cells twice as large and runs the reef on the bed's own cells, and it refuses to start a run it estimates would take longer than its limit |
| **Viewer** | `viewer/`: a browser replay of a run in 3D (Three.js and TypeScript): terrain from the bed, the surface animated from the frames, foam where the model says the wave breaks, a side view of one line across the break, and maps of where waves break and how steep they get |
| **Solver** | Well-balanced finite-volume scheme: hydrostatic reconstruction, HLL flux, and first order, second order (MUSCL with an MC limiter), or fifth order (unlimited where the wave is smooth, blended back to the limiter near steep fronts), with SSP-RK2 |
| **Dispersion** | Serre–Green–Naghdi correction solved by preconditioned conjugate gradients, switched off where waves break; see [docs/dispersion.md](docs/dispersion.md) |
| **Slice** | `waveslice`: one line across a reef seen side-on, solved as fully nonlinear potential flow by a boundary element method, for the shape of the lip that a depth-averaged model cannot show. `wavesim slice` breaks one wave over a made-up seabed (a pool's floor among them, [docs/pool/results.md](docs/pool/results.md)), or one wave of a 2D run's swell over a real line of reef from the 1 m lidar, and the viewer's side view plays it in slow motion |
| **Pool** | `wavesim pool` sends one wave down a wave pool described in a file, and reports where it breaks, how fast it peels, the rides it gives and how long the water takes to calm down; see [One wave down a pool](#one-wave-down-a-pool) |

Design rules:

1. **Verification first.** Numerical behaviour is pinned by tests with known answers.
2. **Pure numerics.** `wavecore` takes arrays in and gives arrays out. It has no dependencies.
3. **Kernels as pure functions.** A face computation depends only on the two cells that share it, with no allocation or global state.

## Documentation Map

| Doc | What it covers |
|---|---|
| [docs/data-format.md](docs/data-format.md) | The bed and run file formats, the coordinate frame, and how to read a run from Python or JavaScript |
| [docs/dispersion.md](docs/dispersion.md) | The dispersive model, the breaking switch, what was tried and dropped, the verification numbers and the limits |
| [docs/ocean/bathymetry.md](docs/ocean/bathymetry.md) | Notes on real-world bed data: NOAA CUDEM for Hawaii, its provenance and caveats, and what was found for Portugal |
| [docs/ocean/pipeline.md](docs/ocean/pipeline.md) | What the 2D run and the slices find on Pipeline: lines across and along the reef, swells heavy and mellow, plane beaches, direction, and the check against the real place |
| [docs/pool/results.md](docs/pool/results.md) | Wave pools: a made-up floor of straight ramps (`wavesim slice pool --ramp 10:1.2 ...`), its tube against the Surf Ranch's measured overturn area and a pool's published vortex ratio, the steps to Basilisk and 3D, and basin A's tube along its break |
| [docs/pool/plan.md](docs/pool/plan.md) | A plan, steps 1 to 5, 7a and 7 to 12 built: from a coastal solver to wave pools and surf parks, in 14 PR-sized steps. Segmented, programmable source wave-makers, peel angle and speed, ride length, energy per wave and reset time defined in code, a pool of our own, Whalin's shoal and SWASH/FUNWAVE-TVD as benchmarks, and a hosted viewer export |
| [docs/v1-breaking-wave.md](docs/v1-breaking-wave.md) | One breaking wave in waveslice, OpenFOAM and Basilisk, scored against Surf Ranch lidar: the short write-up, with figures |
| [docs/3d-box.md](docs/3d-box.md) | A scope, parked after V1 and a first 3D strip: a 3D Basilisk box around the break, to see whether the peel makes a bigger tube. A made-up 20° peel says no: its tube is 9% smaller than straight |
| [docs/ocean/spot-sheets.md](docs/ocean/spot-sheets.md) | A plan, not built: per-spot sheets of how the wave changes with the swell's angle and the tide, shown on gogo's spot pages |
| [docs/ocean/forecast-tables.md](docs/ocean/forecast-tables.md) | A scope, parked: per-spot tables from offshore swell to the wave at the spot, for gogo's score |
| [docs/ocean/surf-zone.md](docs/ocean/surf-zone.md) | Broken waves stay too tall on their way to the shore. The eddy-viscosity fix, tried on reef lines (2026-11-23), leaves the break point alone; it brings the surf zone down on 2 m cells or finer but hardly on the 2D runs' 3 m. In 2D on 2 m cells (2026-11-24) it breaks Coxos early, 66 m further out, so it stays off. Shallow water shoreward of a known break line (2026-11-24) passes the laboratory beach but not the reef lines, where the tallest wave is often well seaward of the break. So the spot sheets cap their heights inside the break at a share of the depth falling to 0.60, the laboratory's (2026-11-25) |

## Architecture

```mermaid
graph TD
    G[Remote GeoTIFF<br/>NOAA CUDEM] --> T[tools/fetch_spot.py<br/>crop, rotate, resample]
    T --> F[Bed file<br/>JSON + f32]
    F --> IO[waveio]
    IO --> B
    B[Bathymetry<br/>from a bed file or a generator] --> S
    I[Initial state<br/>lake at rest / dam break / solitary wave] --> S
    subgraph wavecore
        S[Solver] --> P[Smoothness switch φ<br/>surface slope, η/h]
        P --> M[Reconstruction<br/>MC limiter / fifth order blended by φ]
        M --> F[Face flux<br/>hydrostatic reconstruction + HLL]
        F --> G[Dispersive correction<br/>SGN, conjugate gradients, scaled by φ]
        P --> G
        W[Wave-maker<br/>mass source line] --> U
        G --> U[Time step<br/>SSP-RK2, CFL-limited]
        U --> D[Sponge layers<br/>+ Manning friction]
    end
    D --> R[State<br/>h, hu, hv, time]
    R --> C[wavesim run<br/>waveio writes frames]
    C --> O[Run directory<br/>run.json + frames.f32]
    O --> V[viewer/<br/>Three.js replay in the browser]
```

## Quick Start

### Prerequisites

- Rust (stable), installed through [rustup](https://rustup.rs)
- [uv](https://docs.astral.sh/uv/) for the fetch tool (only needed to get real bathymetry)
- Node 20 or newer for the viewer (only needed to watch a run)

`wavecore`, the numerical crate, has no dependencies. `waveio` and `wavesim` use `serde`, `serde_json`, `thiserror` and `clap`.

### Run the tests

```bash
git clone <this-repo>
cd wavesim
cargo test
```

That takes about 15 seconds and skips the physics checks that run whole simulations. Run those too whenever the numerics change:

```bash
scripts/slow-tests.sh
```

It runs on the efficiency cores, one test at a time, so the laptop stays cool; it takes longer.

GitHub runs the fast tests, the tools' and the viewer's on every push to `main` and every pull request (`.github/workflows/ci.yml`), and the slow ones every Monday and on demand: Actions > CI > Run workflow with "slow" ticked, or `gh workflow run ci.yml -f slow=true --ref <branch>`. That keeps the long physics checks off the laptop.

### Test the tools

```bash
uv run --python 3.12 --with pytest --with rasterio --with numpy --with scipy --with pyproj --with contourpy pytest tools
```

### Test the viewer

```bash
cd viewer && npm install && npm test
```

### Lint and format

```bash
cargo fmt --check
cargo clippy --all-targets
```

### Use the library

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

That writes `out/pipeline/` (both `data/` and `out/` are git-ignored): the reef on the bed's own cells, and in `out/pipeline/coarse/` the coarse run that carried the swell across the shelf. Options: `--tide` (metres above mean sea level), `--duration`, `--frame-interval`, `--manning`, `--dispersive false` (plain shallow water, for comparison), `--breaking-viscosity` (experimental: broken waves lose height on the way to the shore as the laboratory's do, but at Coxos in 2D it starts breaking too early, see [docs/ocean/surf-zone.md](docs/ocean/surf-zone.md); recorded in `run.json` as `breaking_viscosity`, and not with `--handoff-y`), `--shallow-inside <run>` (experimental: plain shallow water from the break line of an earlier run of the same bed, swell and tide to the shore, so broken waves dissipate as shocks; right on the laboratory beach, not on the reef lines; recorded as `shallow_inside_from`, see [docs/ocean/surf-zone.md](docs/ocean/surf-zone.md)), `--single` (everything on the bed's own cells, on one grid), `--max-minutes`, `--priority`, `--threads`, `--out`.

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

Once a spot's runs are done, one per direction and tide, `tools/spot_sheet.py` boils them down to its spot sheet ([docs/ocean/spot-sheets.md](docs/ocean/spot-sheets.md)): for each run, the breaking zone, the break points and the takeoffs, in latitude and longitude, written to `out/sheets/<spot>.json` with a preview map beside it (`out/sheets/<spot>.html`, on satellite imagery). The runs it reads are listed under `[<spot>.sheet]` in `spots.toml`.

```bash
uv run --python 3.12 --with numpy --with scipy --with pyproj --with contourpy tools/spot_sheet.py coxos
```

**Running it on a laptop.**

- A 2.5 m, 14 s swell at Pipeline crosses the shelf on 319 × 200 cells of 6 m and runs the reef on 179 × 400 cells of 3 m, for 328 simulated seconds (so that the surf zone settles before the four waves recorded): **11.7 minutes on three threads on the efficiency cores**, cool and quiet, about 9 on four, within the default limit of 12 minutes. With `--priority normal` it takes about a third as long, on the performance cores, and heats the laptop.
- The solver uses **4 threads** by default, not every core. Raise it with `--threads`, up to half the machine's cores (`--threads 0` asks for that half); `WAVESIM_ALL_CORES=1` lifts the ceiling. The results are byte-identical for any number.
- For a quick look, fetch a coarser bed with `tools/fetch_spot.py pipeline --cell 6` and run it with `--single`: 6 m cells get the refraction over the shelf right but are too coarse for the break itself.

## View a run

```bash
cd viewer
npm install
npm run dev
```

Open the address it prints (http://localhost:5173). The dev server lists every run in `out/` (set `WAVESIM_RUNS` to use another folder), and `?run=pipeline` opens one directly. You can also drop `run.json`, `bed.f32` and `frames.f32` onto the page, or use **Open files…**.

The page draws the bed as terrain and the surface as a mesh displaced by the stored `eta`, re-uploaded every frame. Between stored frames it interpolates with a cubic, because a straight line between frames 2 s apart cuts the crest of a 14 s wave by 10%.

**What it shows.**

- **Only the sea.** The strip seaward of the wave-maker exists for the numerics (the source radiates both ways, and the sponge absorbs the seaward half), so the viewer hides it. **Sea only** switches that off, and **Model zones** marks the wave-maker line and the sponge.
- **Foam where the model says the wave breaks.** The solver writes a `breaking` field for each frame, and the foam follows it. Runs without that field fall back to a slope rule.
- **Side view.** A chart of one line across the break: the bed, the water, and the surface coloured by how close to breaking it is, with the steepest face marked and a readout. A yellow line in the 3D view shows where it is taken; the slider moves it along the shore. Besides the instantaneous values it reports, for that line over the whole run, where it gets steepest and where it breaks.
- **Where and how it breaks.** A line on the water marks the break point of every row along the shore, coloured by its surf-similarity number, which says how hard the bed forces the break: pale near 0.1 (the gentlest spilling), orange near 0.4 (where laboratory waves turn from spilling to plunging), deep red at 1 and above (the hollowest plunging). The scale is continuous: the names are only the laboratory's landmarks on it. The side view marks the break point on its line and says how deep the water is there, how tall the wave, how steeply the reef rises and the number.
- **Maps.** A colour overlay of what happened over the whole run: **wave height** (crest to trough, wave by wave, yellow for low to red for the tallest) or **how steep** (the steepest the surface ever got, clear below a slope of 0.06 and full red at 0.4). There is no map of the breaking switch any more: on cells of a few metres it reads late, while the wave is already losing height, and so showed only the shore break at Pipeline.
- **Cameras.** *Oblique* along the break, *Top*, and *Beach*, a surf-cam view from the waterline looking out along the lineup. A pool with slices has three more, of its tube (below). Each places the camera once; from there it is free. Drag to look round, scroll to zoom towards what the pointer is on, double-click the water or the wave to turn round that point from then on, and W A S D to move along the water (Q and E down and up), faster the further the camera is from what it looks at. **Lens** is wide (70°), normal (42°) or long (26°, a surf photographer's, which brings a far wave close without the distortion of standing near it).
- **Look.** *Studio* (the default for a pool; a coast opens in *Water*, until a look is chosen by hand), after the way CFD renders of surf show a wave: the surface alone on black, coloured by how fast the water moves, as a share of the offshore wave speed, from a dark navy where it is still through blue and cyan to near white at 1.3 times the wave speed, which only the thrown lip reaches; a colour bar gives the scale in m/s. In the tube the speed is the slices'; elsewhere it is estimated from the surface's height and the depth, as shallow-water theory gives it for a wave running one way (u = η√(g/h)), which the bar's note says. The wave is brighter where it turns away from the eye, so its outline shows; the inside of the tube is near black; the brightest parts glow a little; and a grid is laid on the wave a fifth of its height apart: lines across it, in the planes it runs in, which follow each profile round the tube, and lines along it, at fixed heights on the face and at fixed distances on the gentle slopes, faint on still water. Spray flies off the lip and the whitewater's crest, drawn, not computed: drops thrown forward with the wave and up, falling under gravity for 0.8 s. Away from the camera the surface fades into the dark, from two and a half times as far as what the camera looks at (at least 80 m); the bed is drawn dark, so it does not show under the opaque water but land on a coast does, and the pool's edge is a faint line. *Water* looks like water: see-through to the bed, the sky in it, ripples, and the face deep green from low down. The marks on the water fade out as the camera comes within 90 m of what it looks at, and are gone within 30 m, so they do not stand in front of the wave.
- **Controls.** Play and pause (space), scrub, step by a frame (arrow keys), speed from ¼× to 8×, and a **Height ×** slider (default 4) that stretches heights so small waves show. **Info** folds the facts panel away.

`npm run build` makes a static site in `viewer/dist`, which works from any folder of a web server. It contains no runs, which are large and git-ignored: put exported ones in `runs/<name>` beside its `index.html`, and name them in `runs/index.json`: `{ "runs": ["basin-a"], "slices": [] }`.

## Break one wave side-on

```bash
cargo run --release -p wavesim -- slice reef      # or gentle, steep
```

This sends one wave, a solitary wave 2.4 m high in 8 m of water (a stand-in for one big wave of a set), onto a made-up seabed and follows its surface with the slice solver until the lip lands, writing frames to `out/slice-<seabed>/` (format in [docs/data-format.md](docs/data-format.md#slice-wavesim-slice-version-1)). The same wave goes onto each seabed, so the differences come from the bed alone:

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

**What it finds on Pipeline, in short** (on the 2013 lidar, swells from 310° but for one from 290°; the details are in [docs/ocean/pipeline.md](docs/ocean/pipeline.md)):

- **Where it breaks.** The bigger and longer the swell, the further out and the deeper: on y = 421.5 m a 1.5 m, 16 s swell stands up in 2.3 m of water, a 3.5 m one 118 m further out in 6.5 m, and a 5 m one breaks on the outer reef instead, another 450 to 570 m out, in 9 to 11 m. The slice and the 2D run agree on where within 20 m. From 290° instead of 310°, the 3.5 m swell is focused by the outer reef, half as tall again in 8 m of water, and breaks there.
- **How heavy.** Most waves plunge, but only just: the lip closes a tube about a metre across or less, for every swell from 1.5 to 5 m. Some of the smaller swells' lips never land at all, only curling at the top, which is how a spilling break starts. The one big barrel, 2.5 by 3.7 m on y = 511.5 m, comes from a single 1 m line of lidar and is gone once the bed is averaged across 20 m.
- **Why the tubes are small.** A hollow tube needs a surf similarity ξ₀ near 1 or more (on plane beaches, about 1 in 10 for a 2 m, 12 s swell). Pipeline's lines give 0.17 to 0.55: the reef rises 0.03 to 0.06 where the waves stand up, with no hidden ledge, and the waves meet it square, so cutting the slices at an angle would not change that.
- **What is still open.** What a slice leaves out: the waves peel along the shore, their crests at about 20° to the line they break along, and their height changes by up to 2 m over 60 m. A made-up 3D test of the peel alone, depth lines at 20° on a plane slope, made the tube about 9% smaller, not bigger ([docs/3d-box.md](docs/3d-box.md)), so the peel does not explain it. The changing height is untested: that test's wave was as tall all along its crest. Or the real reef is steeper than this survey shows.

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

What that line, six more along the reef and other swells and seabeds give is in [docs/ocean/pipeline.md](docs/ocean/pipeline.md): one line across Pipeline, seven along the reef, heavy and mellow swells, the surf-similarity rule on plane beaches, the swell's direction, and the check against the real place.

`--handoff-y` can be given several times: one 2D run then saves every line, each at its own first settled crest, so several lines along the reef cost one run. The hand-off point must lie at least about half a wavelength inside the fine grid, so that the trough behind the wave is in the saved line. The fine grid starts in water about 2.5 wave heights deep, so for a small swell it would start shoreward of a deep hand-off point; the 2D run then starts it further offshore, as far as each point needs. Only where the wave-maker leaves no room for that does it refuse, at once and saying why, rather than after minutes of running. A slice whose line still does not reach back far enough is refused too, and so is a wave saved with its crest past 0.30 of the total depth, where the 2D run's breaking switch has begun to act on it, or one saved shoreward of where the run's waves broke: a wave that has broken and re-formed is low again, so its crest does not show it. The run says so when it ends, and records where in the saved line (`broke_seaward_at`).

`--handoff-depth` without `--handoff-file` brings the swell in along the line alone instead. That overestimates waves wherever the reef spreads energy sideways, which a single line cannot: on this line its crest at 9 m was three times the 2D run's, and it broke 40 m further out.

To watch it, start the viewer (see above) and open **Side view of a break**, or http://localhost:5173/slice.html. The page holds a still camera on the break at true proportions while the wave runs in (or shows the whole tank, height stretched), colours the surface by how fast the water moves against the wave's own speed (pale when still, white at 0.6, red where it outruns the wave, which is where the lip is thrown), and plays at down to a thirtieth of real time: the plunge itself lasts about a second. **Watch the break slowly** jumps there. Beside it are when and where the face stood vertical, where the lip landed and the size of the tube.

## One wave down a pool

```bash
cargo run --release -p wavesim -- pool pools/basin-a.json --check   # the design, and what to expect
cargo run --release -p wavesim -- pool pools/basin-a.json           # run it
cargo run --release -p wavesim -- export out/pool/basin-a --until 45  # a small copy, for a web page
```

A pool is a small file: the basin, the depth, the wave, the row of modules that makes it, the reef and the absorbing beach ([the format](docs/data-format.md)). `--check` refuses a design the model could not be believed on, and says why. A run sends one wave down the pool, stops once the water is calm again, and prints where the wave broke, the rides it gave, the energy it took and the waves an hour the pool could make. It writes an ordinary run directory, `out/pool/<name>`. The guards are those of `wavesim run`: the efficiency cores, 4 threads, 12 minutes.

**In the browser.** The viewer shows a pool with the line where the wave breaks on the water, coloured by how fast it peels and thick where it can be ridden, a ring where each surfer takes off, a ball where the wave is breaking for them at that moment, and the numbers beside it. A run of half a symmetric pool is shown whole. `wavesim export` writes a copy a tenth of the size in `out/export/<name>`, on cells twice as wide, for a web page (under "View a run").

**The tube, from a section.** A depth-averaged run breaks a wave as a bore, so it says where and how fast the wave breaks but not the shape of its lip. A slice along the wave's own path does:

```bash
cargo run --release -p wavesim -- slice --pool out/pool/basin-a --section 30
```

That cuts through the break point on the row 30 m across the pool. The path is traced back from it against the slope of the front's arrival times, which the run keeps: straight down the pool from the modules, then turning over the reef towards its depth lines as Snell's law says, and on from the break point across the shelf. The pool runs again from the start, exactly as before, until the crest is two depths short of the reef's foot on that path. Its surface and its velocity along the path start the slice, over the pool's own floor along the path. Handed over at the foot itself, the slice would start from a bump the depth-averaged model puts on the crest where a 1 in 6 floor turns up. Running the pool again costs about half a minute for basin A on 4 threads; the slice after it is one efficiency core, as for any slice. `--handoff-depth` hands over on the reef instead, and the hand-off is refused if the crest there is not the first run's, or if the surface ahead of it stands higher. A straightened path leaves out what the crest does sideways between the hand-off and the break, and the peel: [docs/pool/plan.md](docs/pool/plan.md), step 10. Square on to a straight reef, the section is the made-up floor of [docs/pool/results.md](docs/pool/results.md) under the pool's own wave.

**The tube in 3D.** When a pool run has slices (they are found by the pool's name among the slices the viewer lists), the viewer lays the tube along the break line: each row of it takes the slice nearest it, or a blend of the two either side, at the same moment of its own break, so the tube peels along the reef as fast as the pool run's break, and the pool run's surface under it is hidden. Ahead of its break each row shows the slice's wave coming in, in a window that follows its crest and reaches at least two metres past where the lip lands, so the face is as sharp as the slice's rather than a few cells of the pool run's. A row's points are spaced as the slice's own nodes are, dense where the surface bends, and once the lip is thrown its tip is the same point of every row, so neighbouring rows, whose lips are a few hundredths of a second apart, join tip to tip rather than leaving a row of teeth under the lip. Where the slice stops, once the lip has landed, the row goes on for 2.5 s as whitewater: the tube fills, a low roller of streaky foam runs shoreward at a bore's speed, thins, and sinks into the pool run's surface. White is drawn only on the lip's thrown edge, growing as the lip is thrown, and in the whitewater: the curling water behind the edge stays green, however fast it moves. Inside the tube the water is darker, with a soft edge from its mouth. Where the water stands steep it is drawn as a wall of deeper green, and seen from low down every crest, the pool run's too, is deeper green rather than lighter, since the eye looks through more water there; from above, crests stay lighter so the wave pattern reads. Each row eases into the pool run's surface at its ends and shares its colouring, and the band fades in from its edges across the rows too. The pool run's surface under it is hidden by how much the band covers each cell, read smoothly between cells and faded out as the band fades in, so the two together are as see-through as the water alone and the band's edge, at an angle to the cells, shows no staircase. Small ripples, drawn, not computed, run over the water and the face within about 100 m of the camera. **Tube** switches it off. Three shots look at it, paused at true scale while the middle slice's lip is in the air, at ¼ speed once played so the barrel takes a few seconds to peel past, with the facts and the side view folded away and the height stretch set to 1 (put back on leaving them): **Channel**, as a surf photographer would take it, from beside the break in front of the wave, 8 crests ahead and 5.6 out, at eye height with a long lens, so the barrel shows with the whitewater behind it; **Drone**, from 7 m up (for a 2.5 m crest, less for a smaller one) ahead of the curl, looking down into it; and **Shoulder**, on the water 9 m ahead and 2.5 m out with a wide lens. From each the camera is free, as with the other views, and does not follow the wave. Moved by hand it stays a little above the water under it; as the run plays, a wave may roll over it. Close to the water the clipping planes move in with the camera, so it can come within a metre of the wave. Between slices the shape is blended, not computed, each section is laid straight along the wave's heading at its break, and the whitewater is drawn, not computed; the page says so. The spray is not drawn. A pool's foam is softened over a few cells, so a break line at an angle to the grid does not show as a staircase.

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

**A design, by optimiser.** A design file names a pool, which of its numbers may change, between what limits, and the wave wanted: a peel speed held along so many metres of the break, a height where it breaks, and how much the wave's energy counts. `wavesim pool design` runs one version after another, as `wavesim pool` does, and moves the numbers by Nelder and Mead's simplex method towards the wave wanted ([the format](docs/data-format.md)):

```bash
cargo run --release -p wavesim -- pool design pools/basin-a-beginner.json --check   # where it starts, how long it could take
gh workflow run design.yml -f design=pools/basin-a-beginner.json --ref <branch>      # run it on GitHub
```

It starts where the formula for a long straight reef puts the reef's angle, or the modules' delay: so the runs go on what that formula does not know, the point, the ends and the height. Every version tried, and how it scored, goes to `out/design/<name>/design.json`, and the best to `best.json`, a pool file of its own. A design is tens of runs, an hour or two for basin A, so it is refused on the laptop unless `--max-minutes` allows it all, and the workflow runs it on GitHub's machines. Basin A's two designs, a beginner wave of 7 to 8 m/s and an advanced one of 9 to 10 m/s from the firing alone, both missed: over every delay tried the peel stayed between 8.3 and 8.8 m/s. On that reef the reef sets the peel, and the firing only trims it ([docs/pool/plan.md](docs/pool/plan.md), step 11).

**Against other models.** `wavesim pool measure <run>` reads a run's frames for where each row breaks, how fast the break runs and how high the wave is there, and `--steep-deg` sets the front's slope that counts as breaking (30° by default, as in a pool run). The benchmark sends basin A's wave down wavesim, SWASH and FUNWAVE-TVD on GitHub's machines and measures all three this way, at 15°:

```bash
gh workflow run ci.yml -f bench=true --ref <branch>   # about 15 minutes; the table is in the run's summary
```

`pools/basin-a.json` is a pool of our own: a straight wave meets a V-shaped reef and peels both ways from its point. The model, what it can and cannot say about a pool, and what comes next are in [docs/pool/plan.md](docs/pool/plan.md).

## Numerics

The solver integrates the conservative nonlinear shallow-water equations for water depth `h` and depth-integrated momentum `(hu, hv)` over a bed elevation `b`:

```text
∂h/∂t      + ∂(hu)/∂x + ∂(hv)/∂y = 0
∂(hu)/∂t   + ∂(hu² + g h²/2)/∂x + ∂(huv)/∂y = -g h ∂b/∂x
∂(hv)/∂t   + ∂(huv)/∂x + ∂(hv² + g h²/2)/∂y = -g h ∂b/∂y
```

| Aspect | Choice | Why |
|---|---|---|
| Grid | Uniform Cartesian, metres, three ghost layers | Matches raster bed data; fifth-order reconstruction of a face reads three cells on each side, and the dispersive terms take a divergence, then a gradient of it, then a gradient again, which also reaches three cells out |
| Discretisation | Cell-centred finite volume | Conserves mass and momentum exactly |
| Bed source term | Hydrostatic reconstruction (Audusse et al. 2004) | Still water stays still over any bed; depth stays non-negative at a shoreline |
| Reconstruction | The free surface `h + b` and the velocities; MC limiter (`Order::Second`) or unlimited fifth order blended to it by `φ` (`Order::Fifth`) | Reconstructing the surface, not the depth, keeps a flat surface exactly flat; the limiter clips every smooth crest, which damps waves on a coarse grid, and fifth order damps them far less than third: a 14 s swell on 6 m cells keeps its height over a kilometre, where third order lost 6% (and 14% across the Pipeline shelf) |
| Flux | HLL Riemann solver | Robust at shocks and wet/dry fronts |
| Breaking | Shocks captured by the Riemann solver, with the dispersive terms and the fifth-order reconstruction faded out by `φ` where the wave is steep or tall for its depth; a cell reads as breaking at a surface angle of 30°, the onset criterion of the hybrid models this follows | The shock dissipates the wave, so there is no separate breaking closure; checked against Ting & Kirby's laboratory beach (see Verification) |
| Dispersion | Serre–Green–Naghdi (flat-bed operator), `h w − ∇(c ∇·w) = r`, solved each stage by Jacobi-preconditioned conjugate gradients from the previous solution | Fully nonlinear; symmetric positive definite; 7 to 11 iterations per solve |
| Boundaries | Reflective walls; optionally periodic in `y` | Periodic gives an alongshore-uniform wave with no edge diffraction |
| Wave input | Internal mass source on a line (Wei et al. 1999), Gaussian-weighted, normalised over the discrete grid | Injects exactly the requested amplitude at any resolution; oblique waves via a phase shift along the line |
| Absorption | Sponge layer: depth relaxes to that of still water (none on land) and momentum to zero at the same rate, quadratic ramp | Lets waves leave without reflecting, and never speeds water up |
| Friction | Manning, semi-implicit | Exact for one-directional quadratic drag; never reverses the flow |
| Time step | Adaptive, CFL 0.4; SSP-RK2 (second and fifth order) or forward Euler (first order) | |

Cells shallower than `1e-8` m count as dry and carry no velocity. A cell drops to first order where it or a neighbour is shallower than 1 mm, or where reconstruction would leave a face without water, so wet/dry fronts stay positive and well-balanced.

Choose the order with `Solver::with_order`; the default is `Order::Second`. Add dispersion with `Solver::with_dispersion(Dispersion::default())`; `wavesim run` uses `Order::Fifth` with dispersion unless you pass `--dispersive false`.

**Wave-maker calibration.** A source of strength `Q` per unit length radiates amplitude `Q / (2 c_g cos θ)` on each side, with `c_g` the linear **group** speed at the source (`sqrt(g h)` in shallow water; the phase speed divided by `1 + (kh)²/3` with dispersion), and the strength is boosted to undo the roll-off `exp(−k_x²σ²/2)` of the source's Gaussian profile. A sponge behind the maker absorbs the half that travels away from the domain of interest. With `periodic_y`, an oblique maker's `k_y · Ly` must be a whole multiple of 2π; `Solver` panics if it is not.

## Verification

| Test | Checks |
|---|---|
| Lake at rest over a rough bed | Still water stays still (momentum below 1e-11) and volume is conserved over 500 steps |
| Lake at rest with dry bumps | The same, with wet/dry fronts beside steep bed steps |
| Dam break onto a dry bed | Volume conserved, depth non-negative, water advances into the dry region |
| Walls and a periodic seam | A hump 0.39 of the depth tall, where the breaking switch varies across the rows nearest the edge, keeps the volume of a closed basin to 1e-12 with the fifth-order scheme, with and without dispersion, at walls and across a periodic seam (it lost 1e-6 before the switch's ghost cells followed the boundaries) |
| Wet-bed dam break vs the Stoker solution | Second order at least 4× more accurate than first order; observed L1 convergence rate above 0.9 (measured 1.07) |
| Dry-bed dam break vs the Ritter solution | The same criteria (measured rate 1.03) |
| Exact-solution self-check | The Stoker middle state satisfies the Rankine–Hugoniot conditions |
| Wave-maker amplitude | Radiated amplitude within 2% of the request on both sides (measured 0.4% and 0.6% low, after correcting for the source's spectral roll-off; it was 1.4% and 1.6% before) |
| Green's law | Amplitude ratio over a sloping bed within 2% of `(h₁/h₂)^¼` (measured 0.14% off) |
| Snell's law and wave action | Oblique long waves on a beach: alongshore phase lag equals the imposed `k_y` (within 0.05 rad, measured 0.003), the wave turns from 29.3° to 26.8°, and amplitude follows `a² c cos θ = const` (measured 0.02% off) |
| Solitary-wave runup | Non-breaking runup within 10% of Synolakis' law (measured 1.5% high) |
| Friction | Attenuation over 100 m within 0.03 of the quadratic-drag prediction (measured 0.919 against 0.911) |
| Manning factor | Equals the exact solution of quadratic drag |
| Dispersion operator | Symmetric and positive definite to 1e-10, with walls and with periodic wrapping, so conjugate gradients is safe |
| Dispersion relation | A standing wave oscillates at 1.4261 rad/s (fifth order) against the SGN theory's 1.4247; shallow water would give 1.7629 (24% off) |
| Fifth-order reconstruction | Exact for quartics at both faces of a cell |
| A swell crossing a shelf on coarse cells | 14 s in 12 m on 6 m cells (24 to a wavelength): at least 97% of its height after 1 km, bound set before the first run (measured 100.7%; the third-order scheme keeps 94.2% and fails) |
| Exact SGN solitary wave | `a/h = 0.2` for 20 s: amplitude 0.2001, crest within 0.01 m of the exact position, shape error 0.2%; shallow water steepens and ends 57% off |
| Wave-maker with dispersion | Amplitude 0.0498 and 0.0499 against 0.05, wavelength within 0.1 rad of the SGN phase lag over 40 m (shallow water would be off by 0.25 rad) |
| Wave-maker driven by a paddle's stroke | A piston's waves are `kh` times its stroke high within 1% at `kh` 0.3 to 0.7 (measured 0.5% at worst; Biésel's full theory is within 0.5% too); the volume pushed into a closed basin is the stroke's to 1e-8; an 8 s push arrives 40 m away as linear theory says within 2% of its peak (measured 1.1%); a solitary wave 0.2 of the depth tall keeps its crest within 3% and trails a tail under 6% after 30 depths (measured 0.9% and 3.5%); a stroke too abrupt for the depth is refused ([docs/pool/plan.md](docs/pool/plan.md), step 1) |
| A row of wave-maker modules | Fired together they are one source to 1e-12; fired in turn for 30° they send the wave at 30.1° (bound 0.5°) and as high as theory says within 1%; modules wider than `L / (1 + sin θ)` send a second wave, at the angle theory says within 2° (measured 0.9°), and narrower ones do not; on a beach the wave turns as Snell's law says; a wave 0.29 of the total depth tall does not break where it is made ([docs/pool/plan.md](docs/pool/plan.md), step 2) |
| A wave's energy and arrival | The exact solitary wave's energy within 0.5%, kept within 0.5% over 20 s (measured 0.01%); a linear wave has `ρ g H² / 8` per square metre; arrival times give a solitary wave's speed within 1% ([docs/pool/plan.md](docs/pool/plan.md), step 3) |
| Where a pool's wave breaks and how it peels | On seven pool floors, two of them predicted before they were sliced, the break is 1.0 to 2.8 m and 0.3 to 0.6 s before the slice's (bound 3.5 m and 0.7 s, never late); on a made-up reef turned 20 to 55° the peel speed is `c / sin θ` within 1%, and a ride ends on the row where the wave closes out ([docs/pool/plan.md](docs/pool/plan.md), step 4) |
| A pool wave's peel | On the strips of two 3D Basilisk runs, walls included, the break line is within 2° and its speed within 10% (measured 1.5° and 6%); over the middle of a long reef turned 20° or 55° they are within 1.5° and 5% of the exact answer (at 55°, pool size: 0.2° and 1%) ([docs/pool/plan.md](docs/pool/plan.md), step 5) |
| A section along a pool wave's path | Square on to a straight reef the path is the row within 0.1° and the floor the made-up 1 in 6 floor to the centimetre, the water under the crest as fast as a solitary wave's within 5% (measured 0.3%), and its slice breaks as the made-up floor's: within 0.14 m and 0.07 s, crest +2.8%, lip −2.1%, tube −6.6% (bounds 2 m, 0.2 s, 5%, 15%, 20%); on a 48 m strip with its reef turned 20° the path turns to −6.30° against Snell's −6.60° (bound 2°) ([docs/pool/plan.md](docs/pool/plan.md), step 10) |
| A pool design by optimiser | Nelder–Mead finds Rosenbrock's minimum within 1e-6 in 250 evaluations (bound 500); on a stand-in that peels at `c / sin θ` it finds the reef's angle for 9 m/s within 0.01° in 22 runs, and of the waves high enough it keeps the lowest within 1%; on the pool run itself it ends where the run peels at 9.03 m/s, at 49.1°, where `c / sin θ` says 52.5°: the model peels about 6% slower than the formula (a slow test, bound 2% on the peel; the first bound, 2° on the formula's angle, failed for that reason) ([docs/pool/plan.md](docs/pool/plan.md), step 11) |
| Big swell in deep water | A 2.5 m, 14 s swell in 8 m keeps at least 90% of its energy over 400 m (measured 95%); shallow water keeps 14% |
| Shoaling and breaking on a 1:30 beach | Shoaling from 6 to 3.5 m of x1.15 matches Green's law (x1.14); the tallest wave has `H/h` 0.81 at 2.8 m depth (textbook 0.55 to 1.2; Goda about 0.9); the surf zone stays depth-limited, its height falling steadily with the depth (`H/h` up to 1.01 in 1 to 2.5 m, where saturated surf zones sit at 0.5 to 0.65: too tall, see the surf-zone row below) |
| Breaking against a laboratory beach | Ting & Kirby's (1994) spilling (0.125 m, 2 s) and plunging (0.128 m, 5 s) breakers on a 1:35 slope, made by a relaxation zone pulling towards a cnoidal wave tuned to the measured incident height: the wave is tallest within 0.5 m of where the laboratory saw it break, a bound set before the first run (measured 0.26 m late and 0.31 m early on 5 cm cells, depth at breaking within 1 cm; within 0.4 m on 10 and 2.5 cm cells too, when the incident wave was still tuned on the envelope). Where the switch first reads breaking moves with the cell size and is reported, not tested |
| A pool wave in two other models | Basin A in SWASH and FUNWAVE-TVD on the same grid and floor, all three measured at a front of 15°: the median peel speed within 10% of both (measured +0.6% and +1.0%) and the height at the break within 10% (−9.2% and −4.1%); every row's break point within 2 m fails, at 1.5 m (median) and 2.5 m (worst) from SWASH and 3.0 and 3.5 m from FUNWAVE-TVD, wavesim between the two, because the models steepen a shoaling front at different rates. On GitHub (`bench.yml`); see [docs/pool/plan.md](docs/pool/plan.md), step 12 |
| Focusing by a shaped floor, against a laboratory tank | Whalin's (1971) waves over a floor of half-circular depth lines. At 2 s the first harmonic's peak is within 10% of the measured one (measured 3% high); at 3 s it is 16% high, outside that bound, as another solver of the same equations has it, and is held to 20% of the tank and 5% of that solver (measured 3%); see [docs/pool/plan.md](docs/pool/plan.md), step 8 |
| Surf zone against a laboratory beach | Ting & Kirby's spilling breaker, measured height across the surf zone: inner surf zone (0.17 to 0.05 m deep) within 15% of the laboratory's by the median, no station off by more than 30%, bounds set before the first run. By default the model is 1.66 times as tall (`H/d` near 1.0 against 0.6); following breaking fronts (`Breaking::viscosity`, off by default because it breaks the plunging breaker 0.86 m early) gives 1.04, worst station 11%, and the test runs with it. See [docs/dispersion.md](docs/dispersion.md) |
| Cnoidal waves | Height, zero mean and period exact; wavelength within 2% of the reported 3.85 m (3.785 m); the long-wave limit for a small wave |
| Dispersive solves | Converge every time, in under 20 iterations on average |
| Thin film at a run-up | A white-box test: changing a 1 mm film's speed from 1 to 1000 m/s changes nothing about its neighbours, and the test fails if the masking is removed |
| Blow-ups | Water that is no longer a number stops a run at once, with the cell's place, depth and speed, instead of dropping out of the time step (an all-NaN sea used to read as "no water in the domain"); a step averaging a fifth of the still sea's over 1000 steps stops it too, as the thin-film runaway in [docs/dispersion.md](docs/dispersion.md) would have. Checked on made-up states, not on a real blow-up |
| Masked dispersive operator | Symmetric and positive definite with a patchy mask, masked cells exactly zero |
| Threads | The threaded and serial builds give byte-identical `frames.f32` on the real Pipeline bed (same SHA-256), so threading cannot change a result |
| Breaking field | Written for every frame; 0 in still water; a clear reading (above 0.8) occurs only in shallow water on a beach test |
| Steepness and break maps | Peak slope per cell over the run, ignoring shallow water; the fraction of frames each cell was breaking, cached per threshold |
| Still water with dispersion | Over a rough bed, with and without dry bumps, momentum stays below 1e-9 for both orders |
| Bed and run files | Round-trip exactly; wrong length, NaN values and unknown formats are rejected with a clear message |
| Full run on a synthetic beach | Frame count and times are right, the first frame is still water, and the wave in the frames has the requested amplitude (between 0.6 and 1.3 times the request) |
| Run planning | The wave-maker sits where a sinusoid lacks at most a 10% second harmonic and one cell shoreward it would lack more; the second harmonic has the Stokes deep- and shallow-water limits; a higher tide lets it sit further shoreward; the planned duration matches the analytic travel time up a plane beach within 5%; impossible setups are explained |
| Walls at the sides | On an alongshore-uniform beach every row of every frame is the same to 1e-6 m (fails with absorbing side strips) |
| Cropping | Keeps the values exactly and moves the frame's origin along `+x`, and along `+y` 90° counter-clockwise from it |
| Sponge over land | A sponge relaxes depth and momentum at the same rate, so water on land inside it keeps its velocity to 1e-6 (the old rule sped it up 14% in three steps; on Pipeline it left films microns deep at tens of metres per second, which cut the time step eightfold) |
| Relaxation zones | Relaxing towards still water keeps a lake at rest over a rough bed; towards a moving target, depth and momentum follow the exact exponential and the water never speeds up |
| Two grids against one | On a 1:50 beach a 0.5 m, 14 s swell crosses 250 m on 4 m cells and then the reef on 2 m cells: within 4% of one 2 m grid on average and 10% at any point, bounds set before the first run (measured 2.3% and 8.3%); on an alongshore-uniform beach the rows agree to a ten-thousandth of the wave height (measured 6e-6 m); a swell shorter than 20 coarse cells at the wave-maker is refused |
| Statistics at every step | Over the last four periods each grid records how long every cell spent breaking, the highest and lowest surface, and the height of each wave; every frame in that window lies within them, they see more of the break than frames do, and the height per wave lies within the window's range |
| Breaker type | Battjes' thresholds; Ting & Kirby's two breakers classified as the laboratory saw them (0.17 spilling, 0.41 plunging); on a plane beach a break point meets the beach's own slope; on the 1:45 test beach an 8 s, 2 m wave spills, 0.05 of it comes back, and it is not a shore break. Of two peaks within 3%, the shoreward one is the break; a known reflection is recovered from a synthetic first harmonic on flat and sloping beds |
| Break line | On a made-up height field each row breaks where it is tallest before the shore, never on land or in water under 0.3 m; on an alongshore-uniform beach every row breaks in the same place, at a height 0.70 of the depth (textbook 0.55 to 1.2) |
| A pool from a file | The reef of an earlier test, described in a file and with the wave made by modules, breaks within one cell of the same place on every row, 0.1 s and 5% of the height (measured one cell, 0.05 s and 1.4%); a pool with walls all round keeps its water to 1e-9; the wave's energy is within 5% of the exact solitary wave's (measured 4% over); a design that breaks a rule is refused with the reason |
| Budget | A run estimated to take longer than its budget is refused before it writes anything; one that runs over its limit anyway stops and keeps a valid shorter run |
| Coarsening | 2 x 2 blocks are averaged, the leftover edge cells dropped |
| Viewer data layer | 77 tests: header and file validation, frame offsets, cubic interpolation (follows a wave with under 2% error where a straight line errs by 10%; never puts water below the bed), runs that start after zero, the side margins, the breaker colour scale, slice files and their speed colours, a slice placed in its pool and laid along the break line (cut to a window that follows its crest to the break, eased into the pool run at its ends and as it starts, at each row's own moment, whitewater after it, a lip's tip pinned to the same point of every row and white only there, the shade inside the tube, blended between two slices, the break line smoothed where it steps by a cell, the water over the tube, where each camera shot stands for a big wave and a small one, the drawn spray), and reading the exact bytes the Rust writer produces |
| A small copy of a run | `wavesim export` averages 2 x 2 cells and stores whole millimetres: what comes back is within 0.5 mm of the average, and breaking within 1/255 of the most in each block; dry cells stay dry, and a value that does not fit is refused |
| Rust and viewer agree | `waveio`'s golden test writes a tiny run, in both versions of the format, and compares it byte for byte with the fixture the viewer's tests read; if the format drifts, one of them fails |
| Slice potential solve | Curved three-node elements: a uniform flow comes out exact (to 6e-13); a standing wave in a closed basin and a wavy surface over a bumpy bed converge at second order or better everywhere, including where the surface meets the walls (measured 1.0e-4 and 4.4e-4 of the largest surface flux on the finest edges). Straight elements were tried first and were only first order at those corners |
| Slice in time | The surface's nodes follow the water, four solves a step. A 1 mm standing wave has the period of linear theory within 0.05% (measured 0.0008%); a steep one (`ka` 0.25) keeps its energy and volume within 0.1% over four periods (measured 0.004% and 0.001%); a solitary wave 0.2 of the depth travels within 0.05% of Grimshaw's fully nonlinear speed (measured 0.037% fast, where the depth-averaged theory's speed is 0.064% further), its crest steady within 1% (0.93%). Bounds set before the first run. The solitary wave's margins are thin, and the first run failed both: started with the depth-averaged velocity on the surface it was still swinging; it now starts from the velocity profile of the depth-averaged theory |
| Slice breaking | Solitary waves on a 1:15 slope against Grilli, Svendsen & Subramanya's (1997) slope parameter, which sorts plunging from surging from not breaking. Their plunging case (0.3 of the depth, parameter 0.19) overturns, throws a lip over an open tube and lands, with energy within 0.5% until then (measured 0.37%); a wave 0.07 of the depth (0.38, beyond their 0.37 limit) does not overturn before 0.1 m of water (its face never passes 3°). The landing time agrees between node spacings of 0.04 and 0.05 m (5.985 and 5.986 s). Bounds set before the first run |
| Hand-off from a run | On a synthetic beach a run saves its line once the sea has settled, as a crest passes the asked-for depth (to within a cell), in the bed file's frame (its bed matches the beach shoreward of the wave-maker). On Pipeline's line at y = 511.5 m the saved crest, 0.64 m above still water at 9 m depth, is the run's own highest surface there (0.65 m), and the slice breaks it within 10 m of where the run's wave is tallest. A first slice there ended a wavelength past the hand-off and its lip landed 2 m from that wall: reported as shaped by the wall, and with the wall moved to the shallows the crest at breaking came out 1.73 m instead of 1.38 m. A crest counts only if it is at least 0.8 of the highest seen there since a period before the sea settled: a 3.5 m, 16 s swell first sent a 6 cm ripple past the point, which a bare rise and fall took for the wave |
| Line tool | The line lands on the bed frame exactly where the fetch tool lays it out, for four bearings; a plane is sampled exactly, and a gap in the DEM stays a gap |
| Slices | The steep slice at 8 m depth repeats the tested 1 m case scaled up eightfold: the same 1083 steps, the face vertical at 15.97 s (the test's 5.646 s times the square root of 8) under a crest 3.27 m up (0.409 times 8). In that case the lip lands a metre from the wall that ends the beach; ending the beach in a shelf 24 m long instead moved the landing by 2 cm and changed nothing else, so the wall had not shaped it. A lip that lands within two wave heights of the wall is reported as shaped by it, not as a break. The tube a landed lip closes off is measured within 5% on a drawn circle. Slice files round-trip exactly, and the viewer's reader rejects one whose parts do not fit together |
| Fetch tool | On a synthetic plane, `+x` follows the bearing and `+y` is 90° counter-clockwise from it, for four bearings; clipping is counted; a request outside the raster is an error |

The lake-at-rest and dam-break conservation tests run for both orders. L1 error at a shock converges at rate 1 at best, so a rate near 1 is the target, not 2.

**The dispersive tests fix their bounds before running.** Where there is an exact answer (the dispersion relation, the solitary wave) the test compares against it; for breaking there is none, so the bounds are the textbook range for the quantity. Two of them were revised after a first run, and each says why in its comment: the surf-zone check originally looked as shallow as 0.3 m, which is the swash, where a bore's height exceeds the still depth by definition; and the wave-maker test originally compared crest-to-trough height, which is not conserved for a wave in the Ursell regime (see [docs/dispersion.md](docs/dispersion.md)).

**Two shoaling tests run in the linear regime.** Green's law and the wave-action law are linear results. At 3 cm in about 2 m of water, nonlinear steepening of shallow-water waves already drains a few percent of the first harmonic over 160 m, so those two tests use 5 mm waves. The beaches are long enough that the measurement points sit well away from the sponge, whose small reflection otherwise ripples the amplitude by a few percent.

`cargo test` takes about 15 seconds and skips the tests marked slow, which run whole simulations; `scripts/slow-tests.sh` runs everything, on the efficiency cores. The test profile is optimised (`[profile.test] opt-level = 3`).

## Project Structure

```text
wavesim/
├── Cargo.toml                  # workspace
├── LICENSE
├── README.md
├── spots.toml                  # real-world spots the fetch tool can crop
├── .github/workflows/ci.yml    # checks on GitHub: fast ones per push and PR, slow ones weekly
├── docs/                       # the docs in the Documentation Map above
├── scripts/
│   └── slow-tests.sh           # every test, the slow physics checks too, on the efficiency cores
├── cases/                      # the same breaking wave in other codes, one core in Docker each
│   ├── v1-steep/               # OpenFOAM: case set-up, measurement, run.sh with a thermal watchdog
│   └── v1-basilisk/            # Basilisk: 2D, 3D strip and peel cases, figures, run.sh likewise
├── img/
│   ├── header-banner.png
│   └── peel/, pool/, v1/       # the docs' figures
├── viewer/                     # browser replay: Vite, TypeScript, Three.js
│   ├── index.html
│   ├── slice.html              # the side view of one breaking wave
│   ├── vite.config.ts          # also serves out/ as /runs/
│   ├── src/
│   │   ├── run.ts              # header checks, frames, interpolation (no DOM)
│   │   ├── pool.ts             # a pool's break line, rides and surfers (no DOM)
│   │   ├── load.ts             # fetch or file loading
│   │   ├── view.ts             # terrain, water shader, camera, overlays
│   │   ├── profile.ts          # the side view of one line across the break
│   │   ├── main.ts             # controls and playback
│   │   ├── slice.ts            # slice header checks, frames, interpolation (no DOM)
│   │   ├── sidewave.ts         # the side view page: drawing, slow motion
│   │   └── style.css, sidewave.css
│   └── tests/
│       ├── run.test.ts
│       ├── pool.test.ts
│       ├── slice.test.ts
│       └── fixtures/tiny/, tiny-packed/  # written by waveio's golden test
├── tools/
│   ├── fetch_spot.py           # crop, rotate and resample a remote GeoTIFF
│   ├── merge_bed.py            # lay a fine seabed over a coarse one, onto mean sea level
│   ├── fetch_line.py           # one cross-shore line of a bed's frame from a finer DEM
│   ├── direction.py            # which way a run's waves travel where they break, and their peel
│   ├── spot_sheet.py           # a spot's runs boiled down to its sheet: breaking zone, takeoffs, map
│   ├── module_row.py           # the picture of a row of wave-maker modules
│   ├── bench_pool.py           # basin A in SWASH and FUNWAVE-TVD: their inputs, their output as runs, the comparison
│   ├── sheet_preview.html      # the sheet's preview map (Leaflet on satellite imagery)
│   └── tests/test_{fetch_spot,merge_bed,fetch_line,direction,spot_sheet,bench_pool}.py
└── crates/
    ├── wavecore/               # pure numerics; its only dependency, rayon, is optional
    │   ├── src/
    │   │   ├── lib.rs
    │   │   ├── grid.rs         # padded Cartesian grid, metres, three ghost layers
    │   │   ├── bathymetry.rs   # flat, plane beach, rough bed, from raw values
    │   │   ├── dispersion.rs   # SGN correction: operator, conjugate gradients, smoothness switch
    │   │   ├── eddy.rs         # breaking fronts and their eddy viscosity (Kennedy et al.), opt-in
    │   │   ├── energy.rs       # the energy the water holds, as the equations count it
    │   │   ├── flux.rs         # wave-maker driven by a paddle's stroke, for pools
    │   │   ├── forcing.rs      # wave-maker, sponge layers, relaxation zones, Manning friction
    │   │   ├── par.rs          # row loops, threaded on big grids with the `parallel` feature
    │   │   ├── state.rs        # h, hu, hv, time, boundaries, diagnostics
    │   │   └── solver.rs       # reconstruction (MC / fifth order), hydrostatic reconstruction, HLL flux, SSP-RK2
    │   └── tests/
    │       ├── well_balanced.rs  # still water stays still; conservation
    │       ├── common/mod.rs     # harmonic analysis shared by the wave tests
    │       ├── stoker.rs         # dam breaks against exact solutions
    │       ├── energy.rs         # the energy of waves whose energy is known
    │       ├── flux_source.rs    # the paddle-driven wave-maker against theory
    │       ├── module_row.rs     # a row of them, fired together and in turn
    │       ├── waves.rs          # wave-maker, shoaling, refraction, friction, runup
    │       ├── dispersion.rs     # dispersion relation, solitary wave, deep swell, beach breaking
    │       ├── lab.rs            # breaking against Ting & Kirby's laboratory beach (data/)
    │       ├── whalin.rs         # waves focused by a shaped floor, against Whalin's tank (data/)
    │       └── time_step.rs      # the time step, and the cell that sets it when water goes wrong
    ├── waveio/                 # all file I/O: bed files, run and slice directories
    │   ├── src/{lib,bed,run,slice,error}.rs
    │   └── tests/{formats,golden}.rs
    ├── wavesim/                # the command line: `run`, `breaks`, `pool`, `slice` and `info`
    │   ├── src/
    │   │   ├── main.rs         # the commands
    │   │   ├── lib.rs          # the public names
    │   │   ├── run.rs          # shared: stepping one grid, its statistics, frames, time estimate
    │   │   ├── front.rs        # shared: when a wave's front arrives, and when it is steep, per cell
    │   │   ├── slice.rs        # shared: one wave breaking side-on, over any floor
    │   │   ├── approach.rs     # shared: the main model carries a wave up to where a slice starts
    │   │   ├── ocean/          # a swell over a real coast
    │   │   │   ├── plan.rs     # where the wave-maker goes, the two grids, how long to run
    │   │   │   ├── swell.rs    # `wavesim run`
    │   │   │   ├── breaks.rs   # where each row breaks, how, and what the shore sends back
    │   │   │   ├── handoff.rs  # saving a wave of the swell for a slice
    │   │   │   └── line.rs     # a slice along a real line of seabed
    │   │   └── pool/           # a wave pool
    │   │       ├── spec.rs     # a pool's file, its floor and modules, and the design checks
    │   │       ├── run.rs      # `wavesim pool`
    │   │       ├── design.rs   # `wavesim pool design`: Nelder-Mead over a pool's numbers
    │   │       ├── export.rs   # `wavesim export`: a small copy of a run
    │   │       ├── floor.rs    # floors of straight ramps, for a slice
    │   │       ├── handoff.rs  # a section along the wave's path, for a slice
    │   │       └── metrics.rs  # where the wave breaks, how it peels, the ride
    │   ├── examples/{module_row,surf_lines}.rs
    │   └── tests/{ocean,pool,design,fronts}.rs, layout.rs  # layout: ocean and pool never use each other
    └── waveslice/              # side-on slice, potential flow; no dependencies
        ├── src/{lib,bem,linalg}.rs
        ├── src/{tank,solitary}.rs  # the surface moving in time between walls; a starting wave
        └── tests/{laplace,tank,breaking}.rs  # against exact flows, exact waves, Grilli et al.
```

## Keeping the machine cool

Nothing here is meant to run a laptop hot, and the guard is built in, so it does not depend on remembering a flag or watching a run.

| What | Limit | Override |
|---|---|---|
| Where a run goes | **Background priority on macOS**, which keeps it on the efficiency cores: cool and quiet, about 3.5 times slower than the performance cores | `--priority normal` for full speed, and heat |
| How long a run may take | **12 minutes**, checked twice. Before it starts, the run estimates its own time for its threads and priority and **refuses** if that is over the limit, saying what to change; nothing is written. During it, the same limit is a hard stop: a run that takes longer anyway stops there and keeps what it has, a shorter run that is complete, viewable and marked `truncated` | `--max-minutes N` allows N; `0` lifts the limit |
| Threads | 4 by default, never more than half the machine's cores | `--threads`; `WAVESIM_ALL_CORES=1` lifts the ceiling |
| `cargo test` | The physics checks that run whole simulations are skipped unless asked for: about 15 seconds instead of a minute and a half | `scripts/slow-tests.sh` runs them on the efficiency cores, one at a time, with 2 solver threads |
| The viewer | Draws only when something changes (playing, a setting, the camera moving); paused and still, it is idle | |
| Compiling | 4 jobs (`.cargo/config.toml`) | `CARGO_BUILD_JOBS` |
| The viewer's tests | 2 workers (`viewer/vite.config.ts`) | |

The results do not depend on threads or priority: a run on 1 thread and on 4 give byte-identical files. The estimate is calibrated on one Apple M5 and errs on the long side: it counts the ghost layers every grid carries, which are most of a thin grid's cells, and runs a grid of fewer than 40,000 cells on one thread, as the solver does. It came out 4% to 80% above the measured time, longest for thin 1D grids; before it counted those it was up to four times too short. The hard stop is there for when it is wrong. There is no way to read a laptop's temperature without administrator rights, so the guarantee is by construction (the efficiency cores, a few threads, a time limit), not by measurement.

## Development

- **Pure core.** `wavecore` has no dependencies and stays free of file I/O, GDAL and graphics. Its only optional dependency is `rayon`, behind the `parallel` feature, and a threaded build gives byte-identical results.
- **No unsafe.** The workspace forbids `unsafe_code`.
- **Numerics changes come with a test that has a known answer.** A plausible-looking result is not evidence.

## Limitations

- Depth-averaged: no overturning lip, so no barrels. The slice solver (`waveslice`) is being built for that.
- The slice solver needs two numerical aids where the surface folds, both standard since Longuet-Higgins & Cokelet (1976): a light five-point smoothing every five steps, without which steep crests grow a zig-zag from node to node and the run blows up, and re-spacing nodes where they crowd at a lip's tip. It stops when the lip lands. It breaks one wave at a time between two walls: a solitary wave on a made-up seabed, or one wave of a run's swell on a real line, handed over alone with still water ahead of it; it is two-dimensional, one line across the reef, so the swell's velocity across the line is dropped; and its dense solve grows with the cube of the node count, so one break takes 8 to 27 minutes on one efficiency core and long gentle slopes are out of reach.
- First order at shorelines: cells at or beside a wet/dry front drop to first order to stay positive, so runup is more diffusive than the open water.
- Dispersion is the Serre–Green–Naghdi flat-bed operator: accurate in `kh` (wavenumber times depth) up to about 1 to 2, with the bed-slope terms of the dispersive operator omitted. Plain shallow water (`--dispersive false`) is accurate only up to `kh` of about 0.3 and steepens tall waves into shocks wherever they are.
- Breaking is a switch, not a model of the overturning lip: it shows where a wave breaks and how tall it gets, not its shape. How it breaks, spilling or plunging, is estimated from the wave and the slope of the reef before it (Battjes' surf similarity), not computed.
- **Read the break point as where the wave is tallest.** That matches Ting & Kirby's laboratory beach within 0.4 m and hardly moves with the cell size. Where the switch first reads breaking moves seaward as cells shrink, because it measures a slope over two cells, and on cells of a few metres it reads late: on the Pipeline reef the wave peaks at about 5 m in 7–8 m of water and loses height from there, while the switch reads breaking only in the last 60 m.
- Cells much finer than the water is deep admit ripples a few cells long, which these equations carry wrongly (their dispersion is right only for waves longer than about twice the depth) and which read as breaking: in Ting & Kirby's 0.4 m flume, 2.5 cm cells do and 5 cm cells do not. Keep cells no finer than about an eighth of the depth where waves break.
- **The breaker type is only as good as the reef shape, and the rule averages it.** On the Pipeline bed the reef rises at 1:30 to 1:40 over the half wavelength where the waves break, so most of the coast reads as spilling (surf similarity 0.2 to 0.4), against Pipeline's name for hollow plunging waves. The bed is not the problem at that scale: the 2013 USACE lidar of Oahu, published as a 1 m DEM (`USACE_Oahu_HI_LMSL_DEM_2013_9365` in the same NOAA bucket), has no gaps in 1 to 10 m of water along the lines checked and agrees with the 3 m bed within 0.25 m on average. What the 3 m bed softens are short steep steps, 1:3.5 over 10 m on one line where it reads 1:8.7, which can pitch a lip forward and which a slope averaged over 50 m does not see. The cross-section solver, on the 1 m data, is what can.
- On 3 m cells the height at breaking is about 9% low against 1.5 m cells, which are converged (on a Pipeline reef line; the break point itself moves under 4 m). See [docs/dispersion.md](docs/dispersion.md).
- **The inner surf zone is too tall by default.** It loses energy too slowly once a wave has broken: `H/h` stays near 1.0, where saturated surf zones sit at 0.5 to 0.65 (Ting & Kirby measured 0.58 to 0.61; Surfline's cameras at Oceanside 0.50 to 0.68, Mitchell-Wynne et al., EarthArXiv 15662). The 0.78 often quoted is for a single wave at the moment it breaks, not for the surf zone. On Ting & Kirby's beach the model is 1.66 times the measured height there, and on the Coxos runs the height rises 0.8 m per metre of tide in 1 to 3 m of water. Following breaking fronts (`Breaking::viscosity`) brings Ting & Kirby to 1.04, but it is off by default because it breaks their plunging breaker 0.86 m early, and at Coxos in 2D on 2 m cells it starts breaking 66 m too far out, in 6 m of water ([docs/ocean/surf-zone.md](docs/ocean/surf-zone.md) has the reef tries). Where the wave breaks and how tall it is there are not affected; heights shoreward of the break read high in the runs, and the spot sheets cap them (`tools/spot_sheet.py`, `surf_cap`).
- Dispersion costs about three times as much as shallow water per step (78 ms against 25 ms on 200,000 cells, single-threaded).
- The surf zone is where the scheme falls back to the MC limiter, so the break itself is resolved only as well as its cells allow; on a 1:30 beach, 3 m cells under-predict surf-zone heights against 1.5 m ones (see [docs/dispersion.md](docs/dispersion.md)).
- A sinusoidal wave in the cnoidal regime (Ursell number above about 25) changes shape as it travels, so its crest-to-trough height is not the requested height; its energy is.
- Oblique waves with dispersion are not covered by the tests.
- Wave input is monochromatic and calibrated for long waves; there is no irregular sea state or spectrum.
- Non-dispersive waves steepen as they travel, so a sinusoid loses first-harmonic amplitude to higher harmonics over long distances.
- The sponge reflects a little (a few percent at about one wavelength wide); measure well away from it.
- Real bathymetry exists at 3 m only where measured surveys exist (see [docs/ocean/bathymetry.md](docs/ocean/bathymetry.md)). For most coasts, including Portugal's, no open reef-scale data was found.
- `wavesim run` sends one monochromatic swell along `+x` of the bed's frame; the direction is fixed when the bed is fetched.
- The viewer loads a whole run into memory (120 MB for the Pipeline run) and needs WebGL2. Only pool runs can be exported small enough to host; the others are for local viewing.
- The wave-maker's amplitude is calibrated for the depth along the middle row; where the depth along its line varies (23.5 to 25.8 m at Pipeline), so does the amplitude, by about half as much in proportion.
- The sides are walls, which mirror the bed; see *What the run plans for itself*.

## License

MIT. See [LICENSE](LICENSE).
