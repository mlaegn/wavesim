# wavesim

[![CI](https://github.com/mlaegn/wavesim/actions/workflows/ci.yml/badge.svg?branch=main&event=push)](https://github.com/mlaegn/wavesim/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

![wavesim](img/header-banner.png)

**wavesim simulates how ocean swell breaks.** Over a real reef it shows where each stretch of the shore breaks, how tall the wave is there and how hard it breaks. In a wave pool it shows how fast the break peels and the rides it gives. Seen side-on, it gives the shape of the lip a wave throws and the tube it closes.

Its numerics are pinned by tests with known answers: exact solutions, laboratory tanks and other wave models. It is written in Rust, with a browser viewer in TypeScript and Three.js.

## Table of Contents

- [What it does](#what-it-does)
- [How it is checked](#how-it-is-checked)
- [Quick start](#quick-start)
- [How it is built](#how-it-is-built)
- [Documentation](#documentation)
- [Limitations](#limitations)
- [License](#license)

## What it does

### A swell over a real coast

`wavesim run` sends one swell over a real seabed and records the sea as it moves: where each stretch of the shore breaks, how tall the wave is there, and whether it spills or plunges. It solves the depth-averaged Serre–Green–Naghdi equations, so big swells shoal, refract and break where they should, and it plans its own run: where the wave-maker goes, how much seabed it needs and how long to run.

Three spots are set up in [`spots.toml`](spots.toml): Pipeline on Oahu, on NOAA's 3 m survey, and Coxos and Ribeira d'Ilhas in Ericeira, on a 2011 coastal lidar at about 15 m merged with a coarser chart. A spot's runs boil down to a spot sheet: its breaking zone, break points and takeoffs on a map.

### One wave broken side-on

A depth-averaged model breaks a wave as a bore and cannot show its lip. `wavesim slice` follows one wave across one line of seabed with `waveslice`, a fully nonlinear potential-flow solver (a boundary element method), until the lip lands, and measures the tube it closes: its height, its width and Mead & Black's vortex ratio. The wave can be a made-up one on a made-up seabed, or one wave of a 2D run's swell handed over on a real line of reef from the 1 m lidar.

The same break run in OpenFOAM and Basilisk, and scored against lidar of real waves, is in [docs/v1-breaking-wave.md](docs/v1-breaking-wave.md).

### Wave pools

`wavesim pool` sends one wave down a pool described in a small file (the basin, the row of wave-maker modules that makes the wave, the reef and the beach) and reports where it breaks, how fast it peels, the rides it gives, the energy it takes and how many waves an hour the pool could make. A slice along the wave's path gives its tube, which the viewer lays along the break in 3D. `wavesim pool design` searches a pool's numbers for a wanted wave. Basin A, a pool of our own, is checked against SWASH and FUNWAVE-TVD.

### The viewer

`viewer/` replays runs and slices in the browser in 3D: the seabed, the moving surface, foam where the model says the wave breaks, the line where the waves break, a side view of one line across the break, maps of wave height and steepness, and camera shots of a pool's tube. See [docs/viewer.md](docs/viewer.md).

## How it is checked

Every change to the numerics comes with a test that has a known answer. The verification table lists 65 checks; a selection:

| Check | Against | Result |
|---|---|---|
| Still water over a rough bed | Water at rest must stay at rest | Momentum below 1e-11 over 500 steps; volume conserved |
| Dam breaks | Stoker's and Ritter's exact solutions | Converge at rate 1.07 and 1.03 (1 is the best a shock allows) |
| A solitary wave, 0.2 of the depth, for 20 s | The exact Serre–Green–Naghdi solitary wave | Amplitude 0.2001, shape error 0.2%; plain shallow water ends 57% off |
| Breaking on a laboratory beach | Ting & Kirby (1994), a spilling and a plunging breaker | The wave is tallest within 0.5 m of where the laboratory saw it break (0.26 m late and 0.31 m early), a bound set before the first run |
| Focusing by a shaped floor | Whalin's (1971) tank | The first harmonic's peak within 10% of the tank's at 2 s (3% high); 16% high at 3 s, as another solver of the same equations has it |
| A wave breaking side-on | Grilli, Svendsen & Subramanya (1997) | Their plunging case overturns, throws a lip over an open tube and lands, with its energy kept within 0.5% (0.37%) |
| A pool wave in other models | Basin A in SWASH and FUNWAVE-TVD | Peel speed +0.6% and +1.0%, height at the break −9.2% and −4.1%; each row's break point lies 1.5 to 3.5 m from theirs, by the median and at worst, which fails its 2 m bound |
| Threads | The serial build | Byte-identical output on the real Pipeline bed |

All 65, with the equations and the scheme, are in [docs/numerics.md](docs/numerics.md). Where the model misses a measurement, the check says so, as for the surf zone under [Limitations](#limitations).

## Quick start

### Prerequisites

- Rust (stable), installed through [rustup](https://rustup.rs)
- [uv](https://docs.astral.sh/uv/) for the fetch tool (only needed to get real bathymetry)
- Node 20 or newer for the viewer (only needed to watch a run)

### Build and test

```bash
git clone https://github.com/mlaegn/wavesim.git
cd wavesim
cargo test
```

That takes about 15 seconds and skips the slow physics checks. Those, and the tools' and the viewer's tests, are in [docs/development.md](docs/development.md#tests).

### Send a wave down a pool

Nothing to download: the pool is a file in the repo.

```bash
cargo run --release -p wavesim -- pool pools/basin-a.json --check   # the design, and what to expect
cargo run --release -p wavesim -- pool pools/basin-a.json           # run it
```

The run takes about 5 minutes on four efficiency cores of an Apple M5 and writes `out/pool/basin-a`. Watch it in the viewer:

```bash
cd viewer
npm install
npm run dev
```

Then open http://localhost:5173/?run=pool/basin-a.

### A swell over a real reef

Fetch Pipeline's seabed (under 1 MB, from NOAA's public bucket) and send a swell over it:

```bash
uv run --python 3.12 --with rasterio --with numpy --with scipy --with pyproj \
    tools/fetch_spot.py pipeline
```

```bash
cargo run --release -p wavesim -- run data/pipeline.json --height 2.5 --period 14
```

That takes about 9 minutes on four efficiency cores and writes `out/pipeline`, which the viewer opens at http://localhost:5173/?run=pipeline.

### One wave side-on

```bash
cargo run --release -p wavesim -- slice reef      # or gentle, steep
```

The reef takes about 8 minutes on one efficiency core. The viewer plays it in slow motion at http://localhost:5173/slice.html?slice=slice-reef.

Every run is guarded so that a laptop stays cool: on macOS it keeps to the efficiency cores, it uses 4 threads by default, and it refuses a run it estimates would take longer than its limit (12 minutes, 30 for a slice). See [Keeping the machine cool](docs/development.md#keeping-the-machine-cool). Every option, and what each run works out for itself, is in [docs/usage.md](docs/usage.md).

## How it is built

```mermaid
graph TD
    SURVEY["Seabed survey<br/>NOAA CUDEM, coastal lidar"] --> FETCH["tools/fetch_spot.py<br/>crop, rotate, resample"]
    FETCH --> BED["Bed file<br/>JSON + f32"]
    POOLFILE["Pool file<br/>pools/basin-a.json"]
    BED --> RUN["wavesim run<br/>a swell over a coast"]
    POOLFILE --> POOL["wavesim pool<br/>one wave down a pool"]
    RUN -- "one wave on one line" --> SLICE["wavesim slice<br/>one wave side-on"]
    POOL -- "a section along its path" --> SLICE
    RUN --> RUNDIR["Run directory<br/>run.json, frames.f32"]
    POOL --> RUNDIR
    SLICE --> SLICEDIR["Slice directory<br/>slice.json, frames.f32"]
    RUNDIR --> VIEWER["viewer/<br/>3D replay in the browser"]
    SLICEDIR --> VIEWER
    RUNDIR --> SHEET["tools/spot_sheet.py<br/>a spot's sheet and map"]
```

| Part | What it is |
|---|---|
| `crates/wavecore` | The main model: a depth-averaged shallow-water and Serre–Green–Naghdi solver. Pure numerics, arrays in and arrays out, with no file I/O; its only dependency, `rayon`, is optional |
| `crates/waveslice` | The slice solver: one wave side-on, as fully nonlinear potential flow by a boundary element method. No dependencies |
| `crates/waveio` | All file I/O: bed files, run and slice directories |
| `crates/wavesim` | The command line: `run`, `breaks`, `slice`, `tube`, `pool`, `export` and `info` |
| `viewer/` | The browser replay: Vite, TypeScript and Three.js |
| `tools/` | Python: fetching and merging seabeds, one line of the 1 m lidar, spot sheets, the pool benchmark and smaller analyses |

Three rules hold throughout: numerical behaviour is pinned by tests with known answers, `wavecore` stays pure numerics, and its kernels are pure functions of the cells they touch. The workspace forbids `unsafe` code. The full layout is in [docs/development.md](docs/development.md#project-structure).

## Documentation

**How to use it**

| Doc | What it covers |
|---|---|
| [docs/usage.md](docs/usage.md) | Running a swell over a real bed, breaking one wave side-on and sending one down a pool: every option, and what each run works out for itself |
| [docs/viewer.md](docs/viewer.md) | The viewer: what it shows, its cameras and looks, the side view of a break and a pool's tube in 3D |
| [docs/numerics.md](docs/numerics.md) | The equations, the scheme and why each choice, and all 65 verification checks |
| [docs/limitations.md](docs/limitations.md) | What the model cannot do, or does only roughly, and how far each limit reaches |
| [docs/development.md](docs/development.md) | The tests, the components, the project layout and how runs keep a laptop cool |
| [docs/data-format.md](docs/data-format.md) | The bed and run file formats, the coordinate frame, and how to read a run from Python or JavaScript |
| [docs/dispersion.md](docs/dispersion.md) | The dispersive model, the breaking switch, what was tried and dropped, the verification numbers and the limits |

**What it found, and what comes next**

| Doc | What it covers |
|---|---|
| [docs/ocean/pipeline.md](docs/ocean/pipeline.md) | What the 2D run and the slices find on Pipeline: lines across and along the reef, swells heavy and mellow, plane beaches, direction, and the check against the real place |
| [docs/ocean/bathymetry.md](docs/ocean/bathymetry.md) | Notes on real-world bed data: NOAA CUDEM for Hawaii, its provenance and caveats, and what was found for Portugal |
| [docs/ocean/spot-sheets.md](docs/ocean/spot-sheets.md) | Per-spot sheets of how the wave changes with the swell's angle and the tide, for gogo's spot pages: the plan, and the Coxos results |
| [docs/ocean/surf-zone.md](docs/ocean/surf-zone.md) | Why broken waves stay too tall on their way to the shore, the fixes tried on reef lines and in 2D and why they stay off, and the cap the spot sheets use instead |
| [docs/ocean/forecast-tables.md](docs/ocean/forecast-tables.md) | A scope, parked: per-spot tables from offshore swell to the wave at the spot, for gogo's score |
| [docs/pool/plan.md](docs/pool/plan.md) | A plan, steps 1 to 5, 7a and 7 to 12 built: from a coastal solver to wave pools and surf parks, in 14 PR-sized steps. Segmented, programmable source wave-makers, peel angle and speed, ride length, energy per wave and reset time defined in code, a pool of our own, Whalin's shoal and SWASH/FUNWAVE-TVD as benchmarks, and a hosted viewer export |
| [docs/pool/results.md](docs/pool/results.md) | Wave pools: a made-up floor of straight ramps (`wavesim slice pool --ramp 10:1.2 ...`), its tube against the Surf Ranch's measured overturn area and a pool's published vortex ratio, the steps to Basilisk and 3D, and basin A's tube along its break |
| [docs/v1-breaking-wave.md](docs/v1-breaking-wave.md) | One breaking wave in waveslice, OpenFOAM and Basilisk, scored against Surf Ranch lidar: the short write-up, with figures |
| [docs/3d-box.md](docs/3d-box.md) | A scope, parked after V1 and a first 3D strip: a 3D Basilisk box around the break, to see whether the peel makes a bigger tube. A made-up 20° peel says no: its tube is 9% smaller than straight |

## Limitations

The main ones; all of them are in [docs/limitations.md](docs/limitations.md).

- **The 2D model breaks a wave as a bore.** It is depth-averaged, so it shows where a wave breaks and how tall it is there, not its lip. The slice solver gives the lip and the tube, but one line across the reef and one wave at a time, in 2D, taking several minutes to half an hour a break on one efficiency core.
- **The inner surf zone is too tall by default.** Once a wave has broken it loses height too slowly: `H/h` stays near 1.0 where real surf zones sit at 0.5 to 0.65. Where the wave breaks and how tall it is there are not affected; the spot sheets cap the heights shoreward of the break.
- **Whether a wave spills or plunges is estimated, not computed,** from the wave and the slope of the reef before it (Battjes' surf similarity), so it is only as good as the seabed's shape.
- **One regular swell.** A run sends one monochromatic swell along one direction; there is no irregular sea state or spectrum.
- **Real seabeds at reef scale exist only where surveys do.** For most coasts, including Portugal's, no open reef-scale data was found.
- **Large runs are for local viewing.** The viewer loads a whole run into memory (120 MB for Pipeline) and needs WebGL2; only pool runs can be exported small enough to host.

## License

MIT. See [LICENSE](LICENSE).
