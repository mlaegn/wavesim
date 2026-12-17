# Development

How to test wavesim, how its code is laid out, how it keeps a laptop cool, and the rules it keeps. Using it is in [usage.md](usage.md).

- [Tests](#tests)
- [Components](#components)
- [Project structure](#project-structure)
- [Keeping the machine cool](#keeping-the-machine-cool)
- [Rules](#rules)

## Tests

```bash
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

## Components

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
| **Dispersion** | Serre–Green–Naghdi correction solved by preconditioned conjugate gradients, switched off where waves break; see [docs/dispersion.md](dispersion.md) |
| **Slice** | `waveslice`: one line across a reef seen side-on, solved as fully nonlinear potential flow by a boundary element method, for the shape of the lip that a depth-averaged model cannot show. `wavesim slice` breaks one wave over a made-up seabed (a pool's floor among them, [docs/pool/results.md](pool/results.md)), or one wave of a 2D run's swell over a real line of reef from the 1 m lidar, and the viewer's side view plays it in slow motion |
| **Pool** | `wavesim pool` sends one wave down a wave pool described in a file, and reports where it breaks, how fast it peels, the rides it gives and how long the water takes to calm down; see [One wave down a pool](usage.md#one-wave-down-a-pool) |

Design rules:

1. **Verification first.** Numerical behaviour is pinned by tests with known answers.
2. **Pure numerics.** `wavecore` takes arrays in and gives arrays out. Its only dependency, `rayon`, is optional.
3. **Kernels as pure functions.** A face computation depends only on the two cells that share it, with no allocation or global state.

`wavecore`, the numerical crate, and `waveslice` have no dependencies, but for `wavecore`'s optional `rayon`. `waveio` and `wavesim` use `serde`, `serde_json`, `thiserror` and `clap`.

## Project structure

```text
wavesim/
├── Cargo.toml                  # workspace
├── LICENSE
├── README.md
├── spots.toml                  # real-world spots the fetch tool can crop
├── pools/                      # pool files (basin A, a bigger basin A) and pool design files
├── .github/workflows/
│   ├── ci.yml                  # checks on GitHub: fast ones per push and PR, slow ones weekly
│   ├── bench.yml               # basin A in wavesim, SWASH and FUNWAVE-TVD, on GitHub only
│   └── design.yml              # a pool design by optimiser, on GitHub's machines
├── docs/                       # the docs in the README's Documentation map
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
│   │   ├── tube.ts             # a pool's tube in 3D from its slices, and the camera shots (no DOM)
│   │   └── style.css, sidewave.css
│   └── tests/
│       ├── run.test.ts
│       ├── pool.test.ts
│       ├── slice.test.ts
│       ├── tube.test.ts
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
    │       ├── shallow_cells.rs  # cells held to plain shallow water, the surf-zone fallback
    │       └── time_step.rs      # the time step, and the cell that sets it when water goes wrong
    ├── waveio/                 # all file I/O: bed files, run and slice directories
    │   ├── src/{lib,bed,run,slice,error}.rs
    │   └── tests/{formats,golden}.rs
    ├── wavesim/                # the command line: `run`, `breaks`, `slice`, `tube`, `pool`, `export` and `info`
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
    │   │       ├── metrics.rs  # where the wave breaks, how it peels, the ride
    │   │       └── measure.rs  # `wavesim pool measure`: the same, from a run's frames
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

## Rules

- **Pure core.** `wavecore` has no dependencies and stays free of file I/O, GDAL and graphics. Its only optional dependency is `rayon`, behind the `parallel` feature, and a threaded build gives byte-identical results.
- **No unsafe.** The workspace forbids `unsafe_code`.
- **Numerics changes come with a test that has a known answer.** A plausible-looking result is not evidence.
