# From a coastal solver to wave pools and surf parks (plan)

December 2026. A plan, nothing built. It turns the broad roadmap (kept outside the repo, in
`~/Projects/personal/wavesim-pool-roadmap.md`) into PR-sized steps grounded in the code as it
is on `main` (5e4ad10). Each step names the files it touches, the test with a known answer
that proves it, a rough effort, the compute it needs under the laptop rules, and what it gives
Max to show. It also answers the roadmap's open questions with a recommendation each.

The work already done on pools is in [pool.md](pool.md): a floor of straight ramps in
`wavesim slice pool`, one solitary wave over it, and its tube against the Surf Ranch's measured
overturn area and a published vortex ratio. That covers one wave, side-on, from a made-up
start. This plan covers the rest: the wave-maker, the pool in plan view, the peel, and the
numbers a surf park cares about.

The goal is twofold: work Max can show when applying for simulation, tools or data roles at
wave-pool and surf-tech companies, and later, maybe, independent studies for surf-park
developers. Pool designs here are our own. None copies a company's layout, branding or names.

## In short

- **Wave-makers: segmented, time-programmable mass sources, not a moving boundary.** wavecore
  already has one source line (`forcing.rs`, Wei et al. 1999). Giving it a flux history and
  many segments fits the finite-volume scheme, keeps the kernels pure, and has exact answers to
  test against. A moving boundary would break the two-cell face kernels and the dispersive
  solve's mask. It would also add little: a paddle's stroke (1 to 3 m) is small against a pool
  wave's length (30 to 60 m), and the near field it would capture is beyond a depth-averaged
  model anyway. The true moving paddle goes into `waveslice` instead, where a boundary-element
  method takes it naturally. That gives the exact Biésel check and a fully nonlinear
  paddle-to-lip run in 2D.
- **No waveslice pass for every case.** The depth-averaged model is enough for the break line,
  the peel, the height along the break, ride length, energy and reset time. The lip, the tube
  and the vortex ratio need waveslice, run on three to five sections of a finished design, not
  inside a design loop.
- **The metrics are defined from per-step statistics.** The break point is where the crest is
  tallest (the laboratory definition, which wavesim already uses). The arrival time is when the
  crest passes. The peel speed comes from the break times along the break line. The peel angle
  is the angle between the crest and the break line. The definitions are below.
- **Benchmarks:** known-answer tests come first, inside every PR. One laboratory benchmark,
  Whalin's (1971) focusing shoal, comes before any public pool page. The SWASH and FUNWAVE-TVD
  comparison comes after the pool case, because it needs a pool case to compare on. It runs on
  GitHub's machines, not the laptop.
- **First PR that lands on its own:** step 1, a source line with a programmable flux history.
  It changes no existing result and comes with exact linear answers.
- **Size:** 14 steps, about 24 to 26 sessions, or 27 to 29 with the optional ones. Steps 1 to 5
  and 7 give a pool case with metrics and numbers (about 10 to 11 sessions). The rest are checks,
  the hosted page and the write-up.

## Where wavesim stands for pools

What each part of the code does today that matters here:

- **The wave-maker** (`crates/wavecore/src/forcing.rs`, `WaveMaker` and `Drive`). There is one
  Gaussian mass-source line at constant `x` sending a sinusoid. It ramps up over
  `ramp_periods`, and an oblique wave comes from a phase `k_y y` along the line. Its strength
  comes from linear theory: a source of `Q` per metre radiates `Q / (2 c_g cos θ)` each way,
  boosted by `exp(k_x² σ² / 2)` to undo the Gaussian's roll-off. `Solver` holds at most one
  (`wavemaker: Option<Drive>`, `solver.rs`). The calibration depth is read on the middle row
  only (`rebuild_drive`). `Drive::source(x, y, t)` is already a pure function of place and
  time, which is the right shape to generalise.
- **Relaxation zones** (`Relaxation`) pull the water towards any target `(η, u, v)` the caller
  gives at every step. That is already a second wave-maker: Ting & Kirby's laboratory waves are
  made by relaxing towards a cnoidal wave (`tests/lab.rs`), and nesting uses it. It needs the
  whole wave field in the zone, which a paddle does not give, so it is the tool for exact
  target waves (a solitary wave), not for modules.
- **Sponges** (`Sponge`) absorb at chosen edges. In a pool they stand in for the absorbing
  beaches and edges real pools use. Their reflection (a few per cent at a wavelength wide) is
  not a real absorber's.
- **Boundaries.** Walls are reflective, and `y` can be periodic (`State::fill_boundaries`).
  There is no inflow or outflow boundary, which a river wave needs (step 13).
- **The breaking switch** (`dispersion.rs`, `Breaking`). It fades the dispersive terms and the
  fifth-order reconstruction from `η/h` 0.30 to 0.55 or a slope of 0.40 to 0.65. A source must
  sit where the switch stays at 1. Otherwise the generation zone becomes plain shallow water
  and the wave steepens into a bore before it leaves.
- **Runs** (`crates/wavesim/src/lib.rs`). `wavesim run` is built around a monochromatic swell.
  It places the maker where the second harmonic is at most 10% (`plan`), waits for the sea to
  settle (`SETTLE_PERIODS`) and records statistics at every step over the last four periods
  (`Stats`: `eta_max`, `eta_min`, `wave_height`, `break_fraction`, the first harmonic). It
  finds the break point per row as the tallest wave (`break_line`). A pool sends one transient
  wave at a time, so a pool needs its own command. It can reuse `Stage`, the frame writer, the
  time-step watch and the guard (estimate, budget, background priority), but not the planning.
- **The slice** (`crates/waveslice`). `Tank` is water between two fixed walls, started from a
  solitary wave (`solitary.rs`). `wavesim slice pool --ramp` builds pool floors, with the
  results in [pool.md](pool.md). The hand-off from a 2D run (`handoff.rs`) waits for a settled
  swell and cuts along `x`, so pools need a transient, oblique variant (step 10).
- **Peel.** `tools/direction.py` reads the peel angle from a periodic run's first-harmonic
  phase (about 20° on Pipeline). A single pool wave has no phase to read, so the pool needs
  arrival times instead (step 3). The 3D Basilisk peel ([3d-box.md](3d-box.md)), a 2.4 m wave
  over 1 in 15 with the depth lines at 20°, broke along the strip at about 29 m/s, against
  27 m/s from `c / sin 20°`. That is a ready-made number to check a depth-averaged peel against
  (step 5).
- **The viewer** (`viewer/`) loads a whole run as `float32` (120 MB for Pipeline). There is no
  compact export, so nothing can be hosted yet.

Elsewhere, a Basilisk 3D run of a pool floor with turned depth lines is in progress on the
`pool-peel-cheap` branch. Its result will say how much the peel changes a pool tube, and so how
far a slice along the wave's path can be trusted (step 10).

## Answers to the open questions

### 1. Segmented sources or a moving boundary

**Recommendation: segmented sources in wavecore, a moving paddle in waveslice.**

What a paddle does to a depth-averaged model is set by one number: the volume it pushes per
second per metre of its width. A piston moving at `U(t)` in water `h` deep pushes `q = h U`. A
flap hinged at the bed, with its top moving at `U`, pushes `h U / 2`. A plunger or an air
chamber pushing water down moves volume at its plan area times its speed. All of them are mass
fluxes, and a mass source line is exactly that.

The linear theory gives the mapping, derived here for the SGN equations wavecore solves. A flux
pushed through a wall makes a wave of amplitude `q / c`, by continuity alone, with `c` the phase
speed. A two-sided source line of strength `Q` radiates `Q / (2 c_g)` each way. That second rule
is already in `forcing.rs` and tested to 0.6%, and it also follows from the residue of the SGN
dispersion relation at `k₀`. So one side of the source acts like a paddle pushing `q` when

```text
Q(ω) = 2 q(ω) · c_g(ω) / c(ω) · exp(k_x² σ² / 2)
```

frequency by frequency. In SGN `c_g / c = 1 / (1 + (kh)²/3)`, which is 0.97 at `kh = 0.3` and
0.86 at `kh = 0.7`. That is far from negligible for a transient pulse, so the history must be
filtered once, at setup: a discrete Fourier transform of the sampled history, written in
wavecore with no dependencies. A sponge behind the line absorbs the other half, which a real
paddle does not make. That half is left out of the energy per wave.

For a piston, `H / S = kh` in a depth-averaged model at any `kh`, with `S` the stroke. Biésel's
(1951) potential-flow transfer function, `H/S = 2 (cosh 2kh − 1) / (sinh 2kh + 2kh)`, tends to
the same limit. They agree to 0.1% at `kh = 0.5`, 0.5% at 0.7, 1.9% at 1.0 and 7.7% at 1.5. For
a flap the gap is larger: 1.9% at `kh = 0.5`, 5.3% at 1.0. Pool waves sit at `kh` 0.3 to 0.7 (a
6 to 12 s wave in 3 to 4 m of water). There the depth-averaged paddle is within half a per cent
of Biésel for a piston and 3.5% for a flap. Ursell, Dean & Yu's (1960) laboratory test of
piston theory found heights 3.4% below it at small steepness, so this is within what a real
flume shows.

Why not a moving boundary in wavecore:

- **It breaks the design rules.** The face kernel would need cut cells whose shape changes in
  time, so a face would no longer depend only on its two cells. The dispersive operator is
  symmetric and positive definite because of a fixed mask of wet cells (`dispersion.rs`), which
  a moving wall would change at every step. Orszaghova, Borthwick & Taylor (2012) built a piston
  into a Boussinesq model with a grid that moves with the paddle, but in 1D. In 2D with dozens
  of segments moving separately it is a research project.
- **It buys little here.** The paddle's own displacement is 1 to 3 m against a 30 to 60 m
  wavelength, so a fixed source misplaces the wave by half the stroke at most. What a moving
  boundary adds in potential flow is the evanescent near field (local modes decaying over about
  a depth). A depth-averaged model has no vertical structure to hold that anyway.

**How it interacts with the dispersion and the breaking switch:**

- **The source must stay in smooth water.** If the crest at the source passes `η/h` 0.30, the
  switch starts turning the dispersive terms off there, and the source then makes a
  shallow-water wave that steepens. The pool command should refuse a design whose linear crest
  at a source exceeds 0.25 of the depth, and a test should check that `φ = 1` at every source
  cell throughout. A real pool makes its wave in its deepest water for the same reason.
- **Segment edges must be smooth.** Neighbouring segments firing at different times make a
  surface that jumps along the line. That is short-crested energy with a large `k_y`, which the
  dispersive solve carries wrongly past `kh` of about 2. Each segment gets a raised-cosine
  window in `y` that overlaps its neighbours so that the windows add up to one. Fired together,
  N segments are then exactly the single line.
- **Segments must be narrower than the wave.** The stepped phase of a staggered row of modules
  has harmonics at `k_y + 2πn/b`. A free spurious wave appears when `2π/b` is within `k (1 + sin θ)`,
  that is when the module width `b > L / (1 + sin θ)` (derived here from the Fourier series of
  the stepped phase; it is the usual limit for segmented "snake" wave-makers). For a 48 m wave
  sent at 30°, modules must be narrower than 32 m, which is easy. A test checks both sides of
  the limit.
- **The source is linear.** It makes the wave without the harmonics bound to a finite wave.
  For a tall pool pulse that means a small tail that separates and trails. The tests measure
  that tail against the relaxation zone's exact SGN solitary wave, rather than assume it is
  small.
- **Moving sources come free.** A source whose centre travels along `y` is a pressure-free
  stand-in for a foil or plunger moving along a track. FUNWAVE-TVD's ship-wake module does the
  same with a moving pressure patch. The known answer is the Mach angle: in shallow water a
  disturbance faster than `√(g h)` makes a wedge with a half-angle of `arcsin(√(g h) / V)`
  (Havelock 1908). That is 43° at 8 m/s in 3 m of water. This is optional (step 2b).

### 2. Does every pool case need a waveslice pass?

**No. Run it on a few sections of a finished design.**

The depth-averaged model with the breaking switch says where and when each part of the crest
breaks and how tall it is there. That is what the break line, the peel and the ride length are
made of. It cannot say whether the lip throws or spills, how big the tube is, or its vortex
ratio. Those are what people judge a pool wave by on video, so a design is not finished without
them.

- **Cost.** A slice takes 6 to 25 minutes on one efficiency core (README, [pool.md](pool.md)).
  Three to five sections of one design is under two hours, a heavy job to put to Max, once per
  design. Inside an optimiser that evaluates 50 designs it would be 50 to 100 hours. So the loop
  (step 11) scores on depth-averaged metrics only, and slices check the best one or two.
- **Scaling helps.** A slice is frictionless, so it scales by Froude's rule ([pool.md](pool.md)).
  One set of slices covers the same design at every size.
- **Where to cut.** Along the wave's own path at the break point, not along `x`: the crest
  meets the reef at the peel angle. The arrival-time gradient (step 3) gives the path.
- **What a section cannot see.** The peel itself. On one made-up case a 3D peel made the tube
  9% smaller than straight ([3d-box.md](3d-box.md)). The pool run on `pool-peel-cheap` will add
  a second case.

Step 5 measures how far the depth-averaged break point is from the slice's on pool floors,
before any pool metric is trusted.

### 3. The metrics, and how to define them in code

Frames are too coarse for this: a swell run samples every 2 s and catches about 40% of the
cells that break. So everything below comes from statistics updated at every step, as `Stats`
in `crates/wavesim/src/lib.rs` already does, plus two new fields. The pool's frame has `+x`
across the pool towards the reef and the beach, and `y` along it, so each row `j` is a line the
wave crosses.

| Metric | Definition in code | Robust? |
|---|---|---|
| Arrival time `T(x, y)` | When the surface is highest in that cell during the wave's passage, refined by a parabola through the three steps around the maximum (new stat `t_eta_max`) | Yes: a property of the crest, not of a threshold |
| Wave direction, local speed | `∇T` points along the path, and `1 / ‖∇T‖` is the crest's speed `c` | Yes, smoothed over 2 to 3 cells |
| Break point per row | Where `eta_max` is highest along the row, from the edge of the generation zone to the shore, in water at least 0.3 m deep (as `break_line` does now, with `eta_max` in place of the per-wave height of a periodic sea) | Yes: within 0.4 m of the laboratory on Ting & Kirby's beach at three cell sizes ([dispersion.md](dispersion.md)) |
| Break time `t_b` | `T` at the break point | Yes |
| Break line | The break points of all rows, as a polyline with arc length `s` | Yes |
| Peel speed `V_p` | `ds / dt_b`, a least-squares slope over a window along the line (5 m by default) | Yes, if the window spans several cells |
| Peel angle `α` | The angle between the crest (perpendicular to `∇T`) and the break line's tangent. 0° breaks all at once (a closeout); 90° never peels | Yes |
| Walker's relation | `V_p = c_b / sin α` (Walker 1974, as quoted by Scarfe et al. 2009). It holds exactly when the break time is the crest's arrival there, so it is a check on the numerics, not a second measurement | Check |
| Height along the break | The crest above still water at the break point (`eta_max`), and crest to trough over the passage (`eta_max − eta_min`) | Yes. Shoreward of the break the heights are too tall ([surf-zone.md](surf-zone.md)); the metrics stop at the break line |
| Breaker type | Grilli et al.'s (1997) slope parameter for a single wave, `S₀ = 1.521 s / √(H₀/h₀)`, with the slope along the path over the half wavelength seaward of the break. A rough guide only: the slice is the real answer | Rough |
| Rideable stretch | A run of the break line where the height is at least `H_min` and the peel angle at least `α_min`. Both are parameters with defaults chosen here (0.6 m; 30°, 45° and 60° for advanced, intermediate and beginner). Hutt, Black & Mead (2001) classify breaks by peel angle and height, and their thresholds should be read from the paper before being quoted | Convention |
| Ride length, duration | The arc length of the longest rideable stretch, and `∫ ds / V_p` along it | Convention, on robust inputs |
| Riders per wave | Rideable stretches longer than `L_min` (30 m by default), on each side of the peak | Convention |
| Energy per wave | The wave's energy in the pool once the generator has stopped and before the first break: `∫ (½ h ‖u‖² + h³ (∇·u)² / 6 + ½ g η²) ρ dA`, the SGN energy for a flat bed. In joules, per metre of crest and in kWh. Hydraulic energy only: the machine's efficiency is outside the model | Yes |
| Reset time | From the break until the energy left in the pool is below 2% of the wave's and no cell of the lineup moves more than 0.1 m | Yes, but it depends on the absorbers, which sponges only stand in for. Reported with the sponge's strength halved and doubled |
| Waves per hour | `3600 / reset time`. A machine's own cycle time is not modelled | Convention |

For scale, a solitary wave 1.2 m high in 4 m of water carries
`(8 / 3√3) ρ g H^{3/2} h^{3/2}` = 159 kJ per metre of crest (Munk's formula for a solitary
wave). Along 100 m of crest that is 4.4 kWh per wave, or 530 kW of wave power at 120 waves an
hour, before any machine losses.

### 4. Do the benchmarks have to come first?

**Partly: the known-answer tests, yes; the code comparison, no.**

- Every wave-maker and metric step below comes with an exact answer: linear theory, Biésel,
  Snell's law, Munk's energy, the Mach angle, mass. Those come first because nothing is worth
  showing without them. That is the repo's first design rule anyway.
- One laboratory benchmark comes before a public pool page: **Whalin's (1971) semicircular
  shoal**. It focuses waves through a lens of shallower water, which is what a pool floor is
  shaped to do. At 2 s and 3 s in 0.457 m of water it sits at `kh` 0.74 and 0.47, inside SGN's
  range (SGN's `kh` is within 0.3% of full theory there). The usual alternatives are worse fits
  for SGN: Berkhoff, Booy & Radder's (1982) elliptic shoal sits at `kh` 1.9, where SGN's
  wavenumber is 13% off, and Vincent & Briggs' (1989) mound at 1.2, 7% off.
- The SWASH and FUNWAVE-TVD comparison comes after the pool case (step 12). It needs a pool to
  compare on, and it matters more to a consulting client than to a hiring manager, who will
  judge the tests, the V1 write-up and the pool metrics.

### 5. Sizes, and the first PR

In the steps below. A session is one working session plus Max's review, about half a day.
Step 1 lands on its own.

### 6. What a hosted viewer export looks like

**A cropped, quantised copy of a run, at most 10 MB, that the existing viewer reads.**

- **Budget.** A pool 200 × 100 m on 0.5 m cells is 80,000 cells: 320 KB per `float32` field per
  frame. A single wave needs about 40 s at 10 frames a second (the viewer's cubic interpolation
  fills in between). Raw, `eta` alone is then 128 MB.
- **The export** (`wavesim export <run>`): crop to the wet pool past the generation zone, and
  average 2 × 2 to 1 m cells for the 3D view (20,000 cells). Store `eta` as `int16`
  millimetres (±32 m) and `breaking` as `uint8`. Keep the break line, arrival times and metrics
  in the header as JSON. That is 40 KB plus 20 KB per frame, about 24 MB over 400 frames before
  compression, and 5 to 8 MB gzipped, since `breaking` is mostly zero and `eta` mostly still.
  Add the slices' side views (a few hundred nodes per frame, under 1 MB).
- **Format.** `wavesim-run` version 2 with an `encoding` field per field
  (`"f32-le"` or `"i16-mm"`), so version 1 runs still load. The golden test in
  `crates/waveio/tests/golden.rs` and `viewer/tests/fixtures/` grows a version 2 fixture, as it
  pins version 1 now.
- **Hosting.** Static files: GitHub Pages on the public repo, or an artifact page. That is Max's
  choice (see the end).

### 7. Public datasets

| For | Dataset | Use |
|---|---|---|
| Wave-maker transfer | Ursell, Dean & Yu (1960): piston-made waves in a flume against linear theory (3.4% low at small steepness, 10% low at `H/L` 0.045) | The realistic error bar around Biésel |
| Solitary-wave generation | Goring (1978) and Guizien & Barthélemy (2002): piston strokes that make clean solitary waves, with trailing tails measured for `a/h` 0.05 to 0.5 | The waveslice paddle (step 6) and the source's tail (step 1) |
| Focusing by a shaped floor | Whalin (1971), as tabulated in later Boussinesq papers (Madsen & Sørensen 1992 among them; the tabulated values still to be found) | Step 8 |
| Breaking on a slope | Ting & Kirby (1994), already in `crates/wavecore/tests/data` | Already passing |
| Peel on a shaped reef | Henriquez (2005), a TU Delft MSc thesis with laboratory peel angles over an artificial surf reef (whether the numbers are tabulated is still to check) | A check on the peel-angle metric, if usable |
| The overturn of a pool wave | Feddersen et al. (2023): lidar of 22 Surf Ranch waves | Already used in V1 and [pool.md](pool.md) |
| A whole commercial pool | None found. Pool companies do not publish their floors or wave-maker motions | |

## The steps

Compute rules for every step: the quiet `cargo test` is fine without asking. Any run of a pool,
a slice, the slow tests, Docker or a release build goes through the guarded paths and is put to
Max first, with the thermal state and power source. Tests that run whole simulations are
`#[ignore]`d locally and run on GitHub (`gh workflow run ci.yml -f slow=true`), as the slow
tests are now. Pool run times below are estimated from the README's 78 ms per step on 200,000
cells (single-threaded); each run's own estimator gives the real figure.

### Phase 1: programmable wave-makers

**Step 1. A source line with a flux history.** *Lands on its own; build this first.*

- **What changes.** `Drive` becomes a source line whose strength follows a history: the
  existing sinusoid with its ramp, or a sampled flux `q(t)` (what a paddle face pushes, m²/s)
  that is filtered once at setup by `2 c_g / c` and the Gaussian's roll-off, frequency by
  frequency, with a small DFT written in wavecore. `Solver` holds a list of drives
  (`Vec<Drive>` in place of `Option<Drive>`). `WaveMaker` keeps its fields and its behaviour.
  A paddle helper turns a stroke history `X(t)` into `q = h dX/dt` (piston) or `h dX/dt / 2`
  (flap).
- **Files.** `crates/wavecore/src/forcing.rs`, `solver.rs` (`rebuild_drive`, the source in
  `rhs`), `lib.rs`; `crates/wavecore/tests/waves.rs`, `dispersion.rs`; README (Verification).
- **Known answers.**
  1. Nothing moves: the existing tests pass unchanged, and a synthetic `wavesim run` gives the
     same `frames.f32`, byte for byte (SHA-256).
  2. Mass: in a closed basin without sponges, the volume added equals `∫ Q dt` along the line
     to 1e-12.
  3. A piston at `kh` 0.3, 0.5 and 0.7, with and without dispersion: `H/S = kh` within 1%,
     amplitude read from the first harmonic at a gauge as the existing tests do. Biésel's value
     reported beside it.
  4. A transient pulse (a stroke shaped as half a sine, 8 s long): the surface at a gauge 40 m
     away matches the linear SGN prediction within 2% of its peak.
  5. A solitary-wave stroke (the flux of the exact SGN solitary wave, `q = c η`, at `a/h` 0.1
     and 0.2): the crest within 3% of the target and a trailing tail under 5% of it, bounds set
     before the first run. The relaxation zone's exact solitary wave is the reference.
- **Effort.** 2 sessions.
- **Compute.** Quiet: 1D grids of a few hundred cells by 4. Anything over a few seconds is
  `#[ignore]`d and runs on GitHub.
- **To show.** A table in this doc: wave height per stroke against `kh`, model against Biésel
  and Ursell et al.'s flume, with the gap at pool `kh` under 1%.

**Step 2. Segments, stagger and curves.**

- **What changes.** A generator of many segments along a line or polyline. Each has its own
  history, delay and amplitude, and a raised-cosine window in `y` overlapping its neighbours,
  with the windows adding up to one. The calibration depth is read per segment, not on the
  middle row. The existing single-line `WaveMaker` keeps its middle-row calibration, so no
  swell run changes. A time stagger `Δt` between modules `d` apart sends the crest off at
  `sin θ = c Δt / d`.
- **Files.** `forcing.rs`, `solver.rs`, `crates/wavecore/tests/waves.rs`; README.
- **Known answers.**
  1. N segments fired together are the single line to 1e-12.
  2. A stagger sends the wave at the angle `sin θ = c Δt / d` within 0.5°, read from the
     alongshore phase as the Snell test already does. Then on a beach the wave turns as Snell's
     law says, and its amplitude follows wave action (both within the existing test's bounds).
  3. The module-width limit: modules narrower than `L / (1 + sin θ)` leave under 1% of the
     energy in spurious waves. Wider ones make a spurious wave at the angle the Fourier series
     predicts, within 2°.
  4. The switch stays at 1 at every source cell for a design at the refusal limit (crest 0.25
     of the depth).
- **Effort.** 2 sessions.
- **Compute.** Quiet unit tests. The 2D tests (about 200 × 100 cells) run on GitHub.
- **To show.** A crest leaving a row of 20 modules at 30°, as an image in this doc.
- **2b, optional: a moving source.** A segment whose centre travels along `y` at speed `V`.
  Known answer: the Mach wedge `arcsin(√(g h) / V)` within 1° in shallow water, with the
  dispersive pattern reported. 1 session.

**Step 6. A moving paddle in waveslice** (independent of steps 1 to 5: it can run in parallel).

- **What changes.** `Tank`'s left wall moves with a stroke `X(t)`. Its nodes move with it, and
  the boundary condition there becomes the wall's normal speed in place of zero. This is the
  standard boundary-element wave tank (Grilli, Skourup & Svendsen 1989, not checked).
- **Files.** `crates/waveslice/src/tank.rs`, `bem.rs` (a moving-wall side), `tests/tank.rs`;
  `crates/wavesim/src/slice.rs` (`--paddle` in place of the solitary start).
- **Known answers.**
  1. A small piston stroke at `kh` 0.5, 1.0 and 1.5: far-field `H/S` within 1% of Biésel (exact
     in potential flow). A flap the same.
  2. Guizien & Barthélemy's solitary-wave stroke at `a/h` 0.2: the crest within 2% of the
     target, the tail under 3%.
  3. Energy: the paddle's work equals the water's energy within 0.5%.
- **Effort.** 2 sessions.
- **Compute.** Short tanks, seconds to a few minutes on one efficiency core each. The longer
  ones run on GitHub.
- **To show.** A pool floor from [pool.md](pool.md) broken from a paddle stroke instead of a
  solitary wave, in `slice.html`: the first paddle-to-lip run, fully nonlinear, in 2D. Also how
  much the wave-maker changes the tube, which [pool.md](pool.md) lists as left out.

### Phase 2: a pool case and its metrics

**Step 3. Energy and arrival time.**

- **What changes.** A pure `energy(state, bed)` in wavecore with the SGN energy density. A new
  per-step statistic, `t_eta_max`, refined by a parabola, in `Stats`. Its window can start at
  zero for a transient run.
- **Files.** `crates/wavecore/src/state.rs` (or a new `energy.rs`), `crates/wavesim/src/lib.rs`
  (`Stats`), `crates/waveio/src/run.rs`, `docs/data-format.md`.
- **Known answers.** The exact SGN solitary wave's energy, from its exact profile by
  quadrature, within 0.5%, and Munk's formula within 3% at `a/h` 0.1. A non-breaking solitary
  wave keeps its energy within 0.5% over 20 s. A linear wave has `ρ g H² / 8` per square metre.
  A plane wave's arrival time has `|∇T| = 1/c` within 1%.
- **Effort.** 1 session. **Compute.** Quiet.
- **To show.** Nothing alone. It feeds steps 4 and 7.

**Step 4. The metrics module.**

- **What changes.** `crates/wavesim/src/metrics.rs`: pure functions from `eta_max`, `eta_min`,
  `t_eta_max`, the bed and the parameters to everything in the table above. `run.json` gets a
  `pool` block with the break line, the peel along it and the summary numbers.
- **Files.** `metrics.rs` (new), `lib.rs`, `docs/data-format.md`.
- **Known answers.**
  1. A plane beach whose depth lines lie at θ₀ to an incoming straight crest: the break line
     follows the depth lines, the peel angle equals the crest's angle at the breaking depth
     from Snell's law, and the peel speed equals the alongshore trace speed `c₀ / sin θ₀`,
     which Snell's law keeps constant all the way in. Within 2%, first on made-up fields, then
     on a model run.
  2. A crest parallel to the depth lines: peel angle 0, reported as a closeout.
  3. Walker's relation holds to the discretisation error (under 2%).
  4. Ride length on a made-up break line with a closeout section is exactly the stretch
     before it.
- **Effort.** 2 sessions. **Compute.** Quiet (made-up fields). The model run is the step-5 run.
- **To show.** Peel speed and angle on a plane beach against Snell's law, in this doc.

**Step 5. How far the depth-averaged break can be trusted on pool floors.**

- **What changes.** No new physics. Two checks against results the repo already has, as slow
  tests and a section here.
- **Known answers.**
  1. The three [pool.md](pool.md) floors (`10:0.48`, `6:0.48`, `6:0.36` under 4 m) in 1D, with
     the 1.2 m solitary wave from the exact SGN profile. Where the depth-averaged wave is
     tallest, and when, against where and when the slice's face goes vertical. Bounds set
     before the run: within 2 m and 0.3 s. The height at the break is reported.
  2. The V1 peel in 2D: 2.4 m in 8 m over 1 in 15 with the depth lines at 20°, on a strip with
     walls, on 0.5 m cells. The peel speed from step 4 against Basilisk's 29 m/s and
     `c / sin 20°` = 27 m/s. Bound: within 10% of 27 m/s.
- **Effort.** 1 session.
- **Compute.** The 1D runs take seconds. The strip (about 500 × 32 cells, 20 s of wave) takes
  about a minute on the efficiency cores: a guarded run, put to Max.
- **To show.** "On pool floors, the depth-averaged model breaks within X m of the
  fully nonlinear one, and peels at Y m/s against 27 in theory and 29 in a 3D air-and-water
  model." This is the sentence that makes the metrics believable.

**Step 7. The pool command and an original pool.**

- **What changes.** `wavesim pool <spec>` with a `wavesim-pool` spec file (JSON): the basin,
  the floor from simple shapes (ramps, a turned reef, a peak), the modules and their histories,
  sponges for the absorbers, the duration and the frame interval. It builds the bed, runs one
  wave with the guard `wavesim run` has, writes frames, statistics and the metrics, and runs
  until the reset criterion is met or a time limit is reached. Design checks refuse a source in
  water too shallow for its crest, modules wider than the spurious-wave limit, and a basin
  whose sponge is narrower than a wavelength.
- **The pool: "basin A"**, our own, from first principles. A rectangular basin 200 m along and
  100 m across, 4 m deep where 40 modules 5 m wide line one long side. Beyond 25 m of flat
  floor, a reef rises at 1 in 8 to a 0.6 m shelf, then a beach. The modules fire from the
  middle outwards, so the crest is a shallow V that meets the reef first at the middle and
  peels both ways: a left and a right from one wave. The parameters are the stagger, the
  stroke and its length, and the reef's angle and depth. Generic physics (a stagger, an angled
  reef) is shared by every pool. The layout, dimensions and name are ours and copy no published
  design.
- **Files.** `crates/wavesim/src/pool.rs` (new), `main.rs`, `lib.rs` (shared run machinery),
  `crates/waveio` (the spec), `crates/wavesim/tests/run.rs`, this doc.
- **Known answers.** A pool spec reproducing the step 4 plane beach gives the same metrics. A
  closed basin with sponges off keeps its volume plus the injected volume to 1e-10. A spec
  that breaks a design rule is refused with the reason.
- **Effort.** 2 to 3 sessions.
- **Compute.** About 80,000 cells on 0.5 m cells. About 60 s of wave is 2,500 steps, roughly 1.5
  to 3 minutes on four efficiency-core threads; on 1 m cells about 20 s. A guarded run, put to
  Max. `wavesim pool` should also be added to the heavy-compute hook's list of guarded
  commands, beside `wavesim run` and `wavesim slice` (the hook lives outside the repo).
- **To show.** The first pool numbers: peel angle and speed along the break, ride length and
  duration each way, height along the break, energy per wave in kWh, reset time and waves per
  hour. Locally in the viewer as an ordinary run.

**Step 9. Export and a pool mode in the viewer.**

- **What changes.** `wavesim export` as in question 6. The viewer reads version 2. A pool mode
  draws the break line coloured by peel angle, the rideable stretches, the takeoff points, and
  a panel with the summary numbers.
- **Files.** `crates/wavesim/src/main.rs`, `crates/waveio/src/run.rs`,
  `crates/waveio/tests/golden.rs`, `viewer/src/run.ts`, `view.ts`, `main.ts`,
  `viewer/tests/run.test.ts`, `docs/data-format.md`.
- **Known answers.** Round trip: export, then read in Rust and in the viewer, gives `eta`
  within 0.5 mm and `breaking` within 1/255. A golden version 2 fixture byte for byte in both.
  The export of basin A is under 10 MB.
- **Effort.** 2 sessions. **Compute.** Quiet (tests); `npm run build` is light.
- **To show.** A link: basin A, playable in a browser, with its numbers beside it.

**Step 10. Slices along the wave's path.**

- **What changes.** A transient hand-off: catch the first crest as it passes a depth on a line
  through a chosen break point, along the wave's own path, from the pool's analytic floor. The
  slice then breaks it. `--handoff-section s` takes a position along the break line.
- **Files.** `crates/wavesim/src/handoff.rs`, `slice.rs`, `pool.rs`.
- **Known answers.** On a pool whose depth lines are straight and whose crest is parallel to
  them, the section along `x` reproduces the plain `slice pool` run of the same floor within
  the existing hand-off bounds (face vertical within 2 m and 0.2 s, crest within 5%, lip throw
  within 15%, tube within 20%).
- **Effort.** 2 sessions.
- **Compute.** Each section is a slice: 6 to 25 minutes on one efficiency core. Three to five
  per design, put to Max.
- **To show.** Basin A's tube at three points along the break: area over height squared and
  vortex ratio, against the Surf Ranch range and the published 2.04, as [pool.md](pool.md) does
  for single floors. Added to the hosted page.

### Phase 3: wave sequence design

**Step 11. A small optimiser.**

- **What changes.** `crates/wavesim/src/design.rs`: Nelder–Mead over 3 to 6 parameters (the
  stagger, the stroke, its length, the amplitude taper, the reef's angle), pure, with no new
  dependency. An objective built from the metrics: for example a peel angle of 45° ± 5° along
  at least 60 m each way, height at least 1.0 m, the least energy per wave. Evaluated on 1 m
  cells; the best three confirmed on 0.5 m, then sliced (step 10).
- **Files.** `design.rs` (new), `main.rs` (`wavesim pool design`).
- **Known answers.** The optimiser finds the minimum of Rosenbrock's function within 1e-6 in
  under 500 evaluations. On a pool whose answer is known (the plane beach, a target peel angle
  that Snell's law gives for one stagger), it finds that stagger within 2%.
- **Effort.** 2 sessions.
- **Compute.** About 20 s per evaluation on 1 m cells, 40 evaluations: about 15 minutes. Heavy:
  put to Max with the thermal check. Bigger sweeps go to GitHub Actions on demand (a
  `workflow_dispatch` job; the repo is public, so its runners cost nothing). If even that is
  too small, a rented machine, never the gogo server.
- **To show.** "A beginner wave and an advanced wave from the same basin, by changing the
  firing pattern": two playable waves with their numbers side by side.

### Phase 4: benchmarks

**Step 8. Whalin's shoal.** *Before the hosted page goes public.*

- **What changes.** A slow test and a section here: a flume about 25 m by 6 m on 0.05 m cells,
  the semicircular shoal, 2 s and 3 s waves from the step-1 source, with the first three
  harmonics along the centreline against Whalin's measurements.
- **Files.** `crates/wavecore/tests/whalin.rs`, `crates/wavecore/tests/data/whalin*.csv`, this
  doc.
- **Known answer.** The measured amplification along the centreline. Bounds set before the
  first run, as for Ting & Kirby: the peak first-harmonic amplification within 10%, its place
  within half a wavelength.
- **Effort.** 1 to 2 sessions, including finding the data in a usable form.
- **Compute.** About 60,000 cells, a few minutes per wave: slow tests, on GitHub.
- **To show.** "Focusing over a shaped floor, against laboratory data": the one external check
  a pool engineer will ask about first.

**Step 12. SWASH and FUNWAVE-TVD.**

- **What changes.** A workflow that builds both from source on a GitHub Linux runner and runs
  basin A and Whalin's shoal on the same grids. FUNWAVE-TVD uses the same kind of source:
  its internal wave-maker (`WAVEMAKER = WK_REG`, `WK_IRR`, `WK_DATA2D`) follows Wei et al.
  (1999), and it can start from a solitary wave (`INI_SOL`, `LEF_SOL`). A transient stroke goes
  in as a sum of components over a long repeat period. SWASH makes waves at a weakly reflective
  boundary from a Fourier series, a time series or a spectrum, with sponge layers
  (Zijlema et al. 2011). Basin A's modules go in as a boundary time series per segment, if
  SWASH's boundary segments allow it (still to check in its manual).
- **Files.** `.github/workflows/bench.yml`, `cases/bench-swash/`, `cases/bench-funwave/`, a
  comparison script in `tools/`, a section here.
- **Known answer.** None exact: it is a comparison. The bounds, set before the runs, are on
  what pool metrics depend on: the break line within 2 m, the peel speed within 10%, the height
  at the break within 10%.
- **Effort.** 3 sessions.
- **Compute.** On GitHub's machines only. Docker on the laptop is heavy and not needed.
- **To show.** A short benchmark section with honest numbers: where the three agree, where
  they do not, and why.

### Phase 5, optional: a river standing wave

**Step 13. Inflow, outflow, and a hydraulic jump.**

- **What changes.** Two new boundary kinds in `State::fill_boundaries`: a set discharge at
  inflow and a set depth at outflow, each a pure ghost-cell fill. A weir or ramp from
  `Bathymetry`.
- **Files.** `crates/wavecore/src/state.rs`, `grid.rs`, a new test file; `wavesim river`.
- **Known answers.** A steady jump obeys Bélanger's relation,
  `h₂/h₁ = (√(1 + 8 Fr₁²) − 1) / 2`, within 1%. Steady flow over a weir has critical depth at
  the crest. Mass flux in equals mass flux out to 1e-10 at steady state.
- **Effort.** 2 sessions. **Compute.** Quiet (1D and narrow 2D).
- **To show.** A standing wave whose height and position follow from the discharge, the
  simplest case where shallow water is the right physics.

### Phase 6: write-up

**Step 14. A preprint and a public page.**

- **What changes.** A preprint (EarthArXiv): surf-quality metrics from a depth-averaged model
  and a boundary-element slice, checked against Surf Ranch lidar (V1), Whalin's shoal and the
  known answers, with basin A as the worked example. The public page: basin A playable, its
  numbers, the beginner and advanced waves, the slices, and the benchmark table.
- **Effort.** 2 to 3 sessions.
- **To show.** The link and the preprint, for direct outreach.

## Order and size

| # | Step | Phase | Sessions | Needs | Compute |
|---|---|---|---|---|---|
| 1 | Source line with a flux history | 1 | 2 | nothing | quiet |
| 2 | Segments, stagger, curves (2b: moving source) | 1 | 2 (+1) | 1 | quiet; 2D tests on GitHub |
| 3 | Energy and arrival time | 2 | 1 | nothing | quiet |
| 4 | Metrics module | 2 | 2 | 3 | quiet |
| 5 | Depth-averaged against slice and Basilisk on pool floors | 2 | 1 | 1, 3, 4 | one short guarded run |
| 6 | Moving paddle in waveslice | 1 | 2 | nothing | short; long tests on GitHub |
| 7 | `wavesim pool` and basin A | 2 | 2–3 | 2, 4, 5 | guarded runs of a few minutes |
| 8 | Whalin's shoal | 4 | 1–2 | 1 | slow tests on GitHub |
| 9 | Export and viewer pool mode | 2 | 2 | 7 | quiet |
| 10 | Slices along the wave's path | 2 | 2 | 7 | slices, about 1 hour per design |
| 11 | Optimiser | 3 | 2 | 7 | about 15 minutes per sweep, or GitHub |
| 12 | SWASH and FUNWAVE-TVD | 4 | 3 | 7, 8 | GitHub only |
| 13 | River standing wave | 5 | 2 | nothing | quiet |
| 14 | Preprint and public page | 6 | 2–3 | 8, 9, 10 | none |

In order: 1, 2, 3, 4, 5, 7, then 8 and 9, then 10, 11, 12 and 14. Step 6 can go any time, and
fits beside steps 1 to 5 in its own worktree, since it touches only `waveslice`. Step 13 waits
until there is a reason. Steps 1 to 5 and 7 are about 10 to 11 sessions and give a pool with
numbers. Everything is about 24 to 26 sessions, 27 to 29 with 2b and 13.

Points along the way where there is something to show:

- After step 1: wave-maker theory reproduced, a table. Good for interviews about wave-maker
  theory.
- After step 5: how far a depth-averaged model can be trusted on pool reefs, in one paragraph.
- After step 7: basin A's numbers, locally.
- After steps 8 and 9: a public link.
- After step 10: tubes along a pool's break, beside the Surf Ranch measurements.
- After step 11: the same basin making two different waves.

## Honest limits of the whole approach

- **A depth-averaged model breaks a wave as a bore.** The break line, the peel and the heights
  up to the break are its strength. The lip is the slice's job, one section at a time, in 2D.
- **The inner surf zone is too tall** ([surf-zone.md](surf-zone.md)). The pool metrics stop at
  the break line, and reset times read the whole pool, so the excess whitewater may make the
  reset time a little long. That project stays closed.
- **The dispersive operator is for a flat bed.** The bed-slope terms left out are of order
  `slope × (kh)²`: about 4% on a 1 in 6 reef at `kh` 0.5. Step 5 measures what that does to the
  break point.
- **Absorbers are sponges.** Real pools use beaches, porous edges and baffles. Reset time and
  waves per hour depend on them, so they come with a sensitivity, not as a single number.
- **Energy per wave is the water's.** Machine and electrical efficiency are outside the model,
  and any figure a park quotes includes them.
- **Peel-angle thresholds for skill levels are conventions.** They come from field
  classifications of natural breaks (Hutt et al. 2001), not from pool data.
- **No commercial pool can be reproduced.** Their floors and wave-maker motions are not public.
  Basin A shows the method, not anyone's product.

## Decisions only Max can make

1. **Which wave-makers come first.** Modules along a line (paddle, plunger or air chamber, all
   as volume fluxes, steps 1 and 2) is the recommendation. A source moving along a track
   (step 2b) is cheap to add after.
2. **Where the public page lives.** GitHub Pages on the public wavesim repo, or an artifact
   page, and whether it goes up before or after step 10's tubes.
3. **Compute for design sweeps.** About 15 minutes of guarded laptop runs per sweep, GitHub
   Actions on demand, or a rented machine for anything bigger.
4. **Adding `wavesim pool` to the heavy-compute hook**, which lives outside the repo
   (`~/.claude/hooks/heavy-compute-guard.py`).

## References

- Berkhoff, J. C. W., Booy, N. & Radder, A. C. (1982). Verification of numerical wave
  propagation models for simple harmonic linear water waves. *Coastal Engineering* 6, 255–279.
- Biésel, F. & Suquet, F. (1951). Les appareils générateurs de houle en laboratoire. *La Houille
  Blanche* 6 (transfer functions as given in Dean & Dalrymple 1991; the original not checked).
- Dalrymple, R. A. (1989). Directional wavemaker theory with sidewall reflection. *J. Hydraulic
  Research* 27(1), 23–34.
- Dean, R. G. & Dalrymple, R. A. (1991). *Water Wave Mechanics for Engineers and Scientists*.
  World Scientific (wave-maker theory, chapter 6).
- Goring, D. G. (1978). Tsunamis: the propagation of long waves onto a shelf. PhD thesis,
  Caltech (the solitary-wave stroke, as cited by Guizien & Barthélemy).
- Grilli, S. T., Skourup, J. & Svendsen, I. A. (1989). An efficient boundary element method for
  nonlinear water waves. *Engineering Analysis with Boundary Elements* 6(2), 97–107 (not
  checked).
- Grilli, S. T., Svendsen, I. A. & Subramanya, R. (1997). Breaking criterion and characteristics
  for solitary waves on slopes. *J. Waterway, Port, Coastal, Ocean Eng.* 123(3), 102–112.
- Guizien, K. & Barthélemy, E. (2002). Accuracy of solitary wave generation by a piston wave
  maker. *J. Hydraulic Research* 40(3), 321–331. doi:10.1080/00221680209499946
- Havelock, T. H. (1908). The propagation of groups of waves in dispersive media, with
  application to waves on water produced by a travelling disturbance. *Proc. R. Soc. A* 81,
  398–430.
- Henriquez, M. (2005). Artificial surf reefs. MSc thesis, TU Delft.
  [repository.tudelft.nl](https://repository.tudelft.nl/record/uuid:75b15cd7-08a1-48e5-8fc9-337f184ae318)
- Hutt, J. A., Black, K. P. & Mead, S. T. (2001). Classification of surf breaks in relation to
  surfing skill. *J. Coastal Research* SI 29, 66–81.
- Madsen, P. A. & Sørensen, O. R. (1992). A new form of the Boussinesq equations with improved
  linear dispersion characteristics. Part 2. A slowly-varying bathymetry. *Coastal Engineering*
  18, 183–204 (Whalin's data as used there; not checked).
- Munk, W. H. (1949). The solitary wave theory and its application to surf problems. *Annals of
  the New York Academy of Sciences* 51, 376–424.
- Orszaghova, J., Borthwick, A. G. L. & Taylor, P. H. (2012). From the paddle to the beach – A
  Boussinesq shallow water numerical wave tank based on Madsen and Sørensen's equations.
  *J. Computational Physics* 231(2), 328–344. doi:10.1016/j.jcp.2011.08.028
- Scarfe, B. E., Healy, T. R., Rennie, H. G. & Mead, S. T. (2009). Research-based surfing
  literature for coastal management and the science of surfing: a review. *J. Coastal
  Research* 25(3), 539–557. doi:10.2112/07-0958.1 (source here for Walker's peel rate)
- Shi, F., Kirby, J. T., Harris, J. C., Geiman, J. D. & Grilli, S. T. (2012). A high-order
  adaptive time-stepping TVD solver for Boussinesq modeling of breaking waves and coastal
  inundation. *Ocean Modelling* 43–44, 36–51. Wave-maker options from the FUNWAVE-TVD manual,
  [fengyanshi.github.io](https://fengyanshi.github.io/build/html/wavemaker_general.html), and
  its ship-wake module, [fengyanshi.github.io](https://fengyanshi.github.io/build/html/shipwakes.html).
- Ting, F. C. K. & Kirby, J. T. (1994). Observation of undertow and turbulence in a laboratory
  surf zone. *Coastal Engineering* 24, 51–80.
- Ursell, F., Dean, R. G. & Yu, Y. S. (1960). Forced small-amplitude water waves: a comparison
  of theory and experiment. *J. Fluid Mech.* 7(1), 33–52. doi:10.1017/S0022112060000037
- Vincent, C. L. & Briggs, M. J. (1989). Refraction-diffraction of irregular waves over a mound.
  *J. Waterway, Port, Coastal, Ocean Eng.* 115(2), 269–284.
- Walker, J. R. (1974). Recreational surf parameters. University of Hawaii, Look Laboratory
  technical report 30 (as quoted by Scarfe et al. 2009; not checked).
- Wei, G., Kirby, J. T. & Sinha, A. (1999). Generation of waves in Boussinesq models using a
  source function method. *Coastal Engineering* 36, 271–299.
- Whalin, R. W. (1971). The limit of applicability of linear wave refraction theory in a
  convergence zone. Research report H-71-3, US Army Engineer Waterways Experiment Station.
- Zijlema, M., Stelling, G. & Smit, P. (2011). SWASH: an operational public domain code for
  simulating wave fields and rapid variability in coastal waters. *Coastal Engineering* 58,
  992–1012. Boundary options from the SWASH user manual,
  [swash.sourceforge.io](https://swash.sourceforge.io/online_doc/swashuse/swashuse.html).
- Feddersen et al. (2023), Mead & Black (2001), Pick & Feddersen (2026): as in
  [pool.md](pool.md).
