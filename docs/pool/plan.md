# From a coastal solver to wave pools and surf parks (plan)

December 2026, reviewed 2026-12-14 against the 3D pool run and a set of small trial runs (below).
A plan; steps 1 to 5, 7a and 7 to 12 are built, the rest is not. It turns the broad roadmap (kept outside the repo, in
`~/Projects/personal/wavesim-pool-roadmap.md`) into PR-sized steps grounded in the code as it
is on `main` (2a0d077). Each step names the files it touches, the test with a known answer
that proves it, a rough effort, the compute it needs under the laptop rules, and what it gives
Max to show. It also answers the roadmap's open questions with a recommendation each.

The work already done on pools is in [results.md](results.md): a floor of straight ramps in `wavesim
slice pool`, one solitary wave over it, its tube against the Surf Ranch's measured overturn area
and a published vortex ratio, and one 3D run with the depth lines at 20°. That covers one wave
from a made-up start. This plan covers the rest: the wave-maker, the pool in plan view, the peel,
and the numbers a surf park cares about.

The goal is twofold: work Max can show when applying for simulation, tools or data roles at
wave-pool and surf-tech companies, and later, maybe, independent studies for surf-park
developers. Pool designs here are our own. None copies a company's layout, branding or names.

## In short

- **Wave-makers: segmented, time-programmable mass sources, not a moving boundary.** wavecore
  already has one source line (`forcing.rs`, Wei et al. 1999). Giving it a flux history and
  many segments fits the finite-volume scheme, keeps the kernels pure, and has exact answers to
  test against. A moving boundary would break the two-cell face kernels and the dispersive
  solve's mask. It would also add little: a paddle's stroke (1 to 3 m) is small against a pool
  wave's length (30 to 75 m), and the near field it would capture is beyond a depth-averaged
  model anyway. The true moving paddle goes into `waveslice` instead, where a boundary-element
  method takes it naturally. That gives the exact Biésel check and a fully nonlinear
  paddle-to-lip run in 2D.
- **No waveslice pass for every case.** The depth-averaged model is enough for the break line,
  the peel, the height along the break, ride length, energy and reset time. The lip, the tube
  and the vortex ratio need waveslice, run on three to five sections of a finished design, not
  inside a design loop.
- **The main metric is peel speed, in m/s.** On a long straight reef it is fixed by geometry:
  `V = c₀ / sin θ₀`, with `c₀` the wave's speed in the deep water and `θ₀` the angle between the
  crest and the depth lines. So it can never be slower than the wave. At 20° a 1.2 m wave in
  4 m of water peels at 21 m/s, far too fast to surf. At 55° it peels at 8.7 m/s.
- **"Where the crest is tallest" does not find the break on a pool floor.** It does on gentle
  beaches, and the first version of this plan used it. On steep ramps the crest is tallest at the
  foot of the ramp, 10 to 37 m before the wave breaks. The break point is taken from the front's
  steepness instead.
- **Benchmarks:** known-answer tests come first, inside every PR. One laboratory benchmark,
  Whalin's (1971) focusing shoal, comes before any public pool page. The SWASH and FUNWAVE-TVD
  comparison comes after the pool case, because it needs a pool case to compare on. It runs on
  GitHub's machines, not the laptop.
- **Built so far:** steps 1 to 5: a wave-maker driven by a paddle's stroke, a row of them along a
  wall, measures of a wave's energy, arrival and steepness, and from those where it breaks, how fast
  it peels and how long the ride is. They change no existing result. A piston's waves are within
  0.5% of full theory, and a row fired for 30° sends its wave at 30.1°. Step 7a then put the ocean code
  in its own folder, and step 7 added `wavesim pool`, which runs a whole pool from a file. Step 8
  checked waves focused by a shaped floor against a laboratory tank, and step 9 made a run small enough
  to put on a web page and gave the viewer a pool mode. Step 10 slices a pool wave along its own path for
  its tube, step 11 tunes a pool's numbers by optimiser (on basin A it found that the reef, not the firing,
  sets the peel), and step 12 ran basin A in SWASH and
  FUNWAVE-TVD: the peel speed and the height at the break agree within 1% and 10%, where it breaks
  within 4.5 m.
- **Pool and ocean code are kept apart.** One shared engine, with an `ocean/` and a `pool/` folder
  side by side on top of it, in one repo and one program. See "Where the code goes".
- **Size:** 14 steps and a tidy-up, about 26 to 28 sessions, or 29 to 31 with the optional ones.
  Steps 1 to 5 and 7 give a pool case with metrics and numbers (about 12 to 13
  sessions). The rest are checks, the hosted page and the write-up.

## What the trial runs found (2026-12-14)

Before building on this plan, its main assumptions were tried in wavecore as it is: throwaway
tests outside the repo, one thread on the efficiency cores, about 20 minutes in all, the thermal
state nominal. They are not part of the test suite. The steps below turn them into real tests.

**The 3D run's 11° is mostly its narrow strip.** The Basilisk run ([results.md](results.md), "The floor
in 3D: the peel") turned the depth lines 20°, and its break line came out at 11° to the incoming
crest, running at 40 m/s (28 m/s at the pool's size). On a long straight reef that cannot be: every
place along the reef sees the same wave a little later, so the break line must run along the depth
lines, at 20°, and at `c₀ / tan 20°` = 28 m/s across the strip. wavecore on the same floor and
wave, 0.5 m cells, with the strip made wider:

| | Strip | Break line, z = 1 to 15 m | Speed across the strip | Middle half of the strip |
|---|---|---|---|---|
| Basilisk, pool floor | 16 m | 10.8° | 40 m/s | |
| wavecore, pool floor | 16 m | 11.5° | 38 m/s | 13.3°, 33 m/s |
| wavecore, pool floor | 32 m | 16.8° | 28 m/s | 18.6°, 26 m/s |
| wavecore, pool floor | 64 m | 17.3° | 28 m/s | 20.1°, 27 m/s |
| Long straight reef, exact | | 20° | 28 m/s | 20°, 28 m/s |
| Basilisk, V1 slope | 32 m | 15.9° | 30 m/s | |
| wavecore, V1 slope | 32 m | 16.0° | 29 m/s | 18.4°, 25 m/s |

- **The depth-averaged model gets the peel right at 20°.** It matches Basilisk within 1° and 5% in
  both strips that were run in 3D. That is the best support this plan has.
- **The mirror walls cause most of the 11°.** A strip much narrower than the wave is long holds
  the crest nearly straight, so it breaks nearly at once. The wide strips were run in wavecore
  only, so this is strong evidence, not proof in 3D.
- **The 9 to 19% smaller tube comes from that same 16 m strip.** It may differ on a wide reef.

**Where the break is.** The five [results.md](results.md) floors under 4 m of water, in 1D, against where
and when the slice's face goes vertical. "30°" and "45°" are the first moment the front is that
steep. "Slope only" leaves out the switch's `η/h` criterion, which fires on the ramp, too early:

| Rule | Cells | Distance from the slice | Time from the slice |
|---|---|---|---|
| Crest tallest | 0.5, 0.25 m | 10 to 37 m early | 1.2 to 4.9 s early |
| Switch first reads 0.8 | 0.5, 0.25 m | 8 to 11 m early | 1.3 to 1.7 s early |
| 30° | 0.5, 0.25 m | 1.5 to 4.5 m early | 0.4 to 0.9 s early |
| **30°, slope only** | 0.5, 0.25 m | **1.0 to 2.8 m early** | **0.3 to 0.6 s early** |
| 45°, slope only | 0.25 m | 0.4 to 1.3 m early | 0.15 to 0.3 s early |

45° is closer, but 0.5 m cells did not reach it on two of the three floors tried: a front that
steep needs finer cells. (The strips above used 45°: their water is 8 m deep, so their 0.5 m
cells are the 0.25 m here.) So 30° with the slope-only switch is the rule to build. It reads
early, but by the same amount all along a straight reef, and a constant shift does not change a
peel speed. It was picked after seeing these five floors, so it had to be tested on floors it had
not seen. Step 4 did, and it held.

**The wave-maker.**

- The paddle-to-source rule below holds. A source against a wall and a two-sided one both give
  the paddle's wave within about 0.5% for `kh` 0.3 to 1.0. Without the `c_g / c` factor they
  would be 3% too tall at `kh` 0.3 and 16% at 0.7.
- The source must be wide. At two cells (1 m), today's default, a solitary wave of 0.2 of the depth
  came out with the breaking switch fully on at the source and a tail a quarter as tall as the
  wave. At half the depth or more the switch stays off. At three quarters of the depth the crest is
  within 1% and the tail is 5% (wave 0.2 of the depth) and 10% (0.3).

## Where wavesim stands for pools

What each part of the code does today that matters here:

- **The wave-maker** (`crates/wavecore/src/forcing.rs`, `WaveMaker` and `Drive`). There is one
  Gaussian mass-source line at constant `x` sending a sinusoid. It ramps up over
  `ramp_periods`, and an oblique wave comes from a phase `k_y y` along the line. Its strength
  comes from linear theory: a source of `Q` per metre radiates `Q / (2 c_g cos θ)` each way,
  boosted by `exp(k_x² σ² / 2)` to undo the Gaussian's roll-off. `Solver` holds at most one
  (`wavemaker: Option<Drive>`, `solver.rs`). The calibration depth is read on the middle row
  only (`rebuild_drive`). `Drive::source(x, y, t)` is already a pure function of place and
  time, which is the right shape to generalise. (Step 1 has since added a second kind, driven by a
  flux history.)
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
- **Runs** (`crates/wavesim/src/ocean/`). `wavesim run` is built around a monochromatic swell.
  It places the maker where the second harmonic is at most 10% (`plan`), waits for the sea to
  settle (`SETTLE_PERIODS`) and records statistics at every step over the last four periods
  (`Stats`: `eta_max`, `eta_min`, `wave_height`, `break_fraction`, the first harmonic). It
  finds the break point per row as the tallest wave (`break_line`). A pool sends one transient
  wave at a time, so a pool needs its own command. It can reuse what is in `run.rs` (`Stage`, the
  frame writer, the time-step watch, the time estimate), but not the planning.
- **The slice** (`crates/waveslice`). `Tank` is water between two fixed walls, started from a
  solitary wave (`solitary.rs`). `wavesim slice pool --ramp` builds pool floors, with the
  results in [results.md](results.md). The hand-off from a 2D run (`ocean/handoff.rs`) waits for a settled
  swell and cuts along `x`, so pools need a transient, oblique variant (step 10).
- **Peel.** `tools/direction.py` reads the peel angle from a periodic run's first-harmonic
  phase (about 20° on Pipeline). A single pool wave has no phase to read, so the pool needs
  arrival times instead (step 3). Two 3D Basilisk runs give numbers to check a depth-averaged peel
  against (step 5): the V1 slope on a 32 m strip ([3d-box.md](../3d-box.md)) and the 1 in 6 pool floor
  on a 16 m strip ([results.md](results.md)), both with the depth lines at 20°.
- **The viewer** (`viewer/`) loads a whole run as `float32` (120 MB for Pipeline). There is no
  compact export, so nothing can be hosted yet. (Step 9 added one.)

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
wavecore with no dependencies. A stroke also holds frequencies that SGN cannot carry at all
(`ω² h / g` of 3 and above has no wavenumber), so the filter cuts everything past `kh` 1.5, reports
how much it cut, and refuses a stroke that loses more than a few per cent.

**Put the source against the pool's wall.** There the wall reflects the half that would go
backwards, so the factor 2 drops out and all of it goes into the pool, as with a real paddle. It
needs no sponge behind it, which would add a wavelength of water to every run. And what the beach
sends back reflects off the modules, as it does in a pool; a sponge there would swallow it and make
the pool look calm too soon. A two-sided line with a sponge stays available for open water.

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
- **It buys little here.** The paddle's own displacement is 1 to 3 m against a 30 to 75 m
  wavelength, so a fixed source misplaces the wave by half the stroke at most. What a moving
  boundary adds in potential flow is the evanescent near field (local modes decaying over about
  a depth). A depth-averaged model has no vertical structure to hold that anyway.

**How it interacts with the dispersion and the breaking switch:**

- **The source must stay in smooth water.** The switch acts on the surface's slope as well as its
  height, and a narrow source trips the slope (trial runs above). So the source's width `σ` is
  half to three quarters of the depth, not two cells. The pool command refuses a design whose
  crest at the source passes 0.28 of the total depth there (a 1.2 m wave in 4 m reached 0.26 in
  the trial, and the switch starts at 0.30), and a test checks that `φ = 1` at every source cell
  throughout.
- **Segment edges must be smooth.** Neighbouring segments firing at different times make a
  surface that jumps along the line. That is short-crested energy with a large `k_y`, which the
  dispersive solve carries wrongly past `kh` of about 2. Each segment gets a smooth window in `y`
  that overlaps its neighbours so that the windows add up to one. Fired together,
  N segments are then exactly the single line.
- **Segments must be narrower than the wave.** The stepped phase of a staggered row of modules
  has harmonics at `k_y + 2πn/b`. A free spurious wave appears when `2π/b` is within `k (1 + sin
  θ)`, that is when the module width `b > L / (1 + sin θ)` (derived here from the Fourier series
  of the stepped phase; it is the usual limit for segmented "snake" wave-makers). For a 48 m wave
  sent at 30°, modules must be narrower than 32 m, which is easy. A test checks both sides of the
  limit.
- **The source is linear.** It makes the wave without the harmonics bound to a finite wave, so a
  tall pulse trails a tail: 5% of a wave 0.2 of the depth tall, 10% at 0.3 (trial runs). A better
  stroke may shrink it (step 1 measures it, step 11 can tune it).
- **A moving source is a small addition.** A foil travelling along the pool pushes water aside
  ahead of it and lets it close behind, with no net volume: a source and a sink moving together.
  FUNWAVE-TVD's ship-wake module does the same job with a moving pressure patch. The known answer
  is the Mach angle: in shallow water a disturbance faster than `√(g h)` makes a wedge with a
  half-angle of `arcsin(√(g h) / V)` (Havelock 1908), 43° at 8 m/s in 3 m of water. Optional
  (step 2b).

### 2. Does every pool case need a waveslice pass?

**No. Run it on a few sections of a finished design.**

The depth-averaged model with the breaking switch says where and when each part of the crest
breaks and how tall it is there. That is what the break line, the peel and the ride length are
made of. It cannot say whether the lip throws or spills, how big the tube is, or its vortex
ratio. Those are what people judge a pool wave by on video, so a design is not finished without
them.

- **Cost.** A slice takes 6 to 25 minutes on one efficiency core ([usage.md](../usage.md#break-one-wave-side-on), [results.md](results.md)).
  Three to five sections of one design is under two hours, a heavy job to put to Max, once per
  design. Inside an optimiser that evaluates 50 designs it would be 50 to 100 hours. So the loop
  (step 11) scores on depth-averaged metrics only, and slices check the best one or two.
- **Scaling helps.** A slice is frictionless, so it scales by Froude's rule ([results.md](results.md)).
  One set of slices covers the same design at every size.
- **Where to cut.** Along the wave's own path at the break point, not along `x`. The front's
  arrival times (step 3) give the path.
- **What a section cannot see.** The peel. Two 3D runs at 20° found the tube 9% smaller than
  straight on the V1 slope, and 9 to 19% smaller on the pool floor, with the same vortex ratio at
  landing. So a slice's tube area is an upper figure, by 10 to 20% on this evidence. Both strips
  were narrow, and a surfable reef is turned far more than 20°, which no run has tried.

Step 4 tests the depth-averaged break point against the slice's on pool floors, and step 5 the peel
against Basilisk's, before any pool metric is trusted.

### 3. The metrics, and how to define them in code

Frames are too coarse for this: a swell run samples every 2 s and catches about 40% of the
cells that break. So everything below comes from statistics updated at every step, as `Stats`
in `crates/wavesim/src/run.rs` already does, plus two new fields. The pool's frame has `+x`
across the pool towards the reef and the beach, and `y` along it, so each row `j` is a line the
wave crosses.

| Metric | Definition in code | Robust? |
|---|---|---|
| Arrival time `T(x, y)` | When the surface first rises through half the design crest in that cell (new stat `t_front`). Not the time of the highest surface: on a steep ramp the crest spreads out and lags while the front runs on, and reflections come back later and higher | Expected, not yet tried |
| Wave direction, local speed | `∇T` points along the path, and `1 / ‖∇T‖` is the front's speed | Smoothed over 2 to 3 cells |
| Break point and time `t_b` | The first cell, and moment, in each row where the front is steeper than 30°, with the switch on slope only (new stat `t_steep`) | 1.0 to 2.8 m and 0.3 to 0.6 s early on seven pool floors, two of them not seen before, always the same way |
| Break line | The break points of all rows, as a polyline with arc length `s` | Yes |
| **Peel speed `V_p`** | `ds / dt_b`, a least-squares slope over a window along the line (10 m by default) | **Yes: within 6% of Basilisk on both 3D strips, 1% of the exact answer on a long reef at 55° (step 5). The number to lead with** |
| Peel angle `α` | The angle between the front (perpendicular to `∇T`) and the break line. 0° breaks all at once (a closeout); 90° never peels | Less: it depends on which part of a spread-out crest is followed |
| Walker's relation | `V_p = c_b / sin α` (Walker 1974, as quoted by Scarfe et al. 2009), with `c_b` the front's speed there. A check on the two above, within 10% | Check |
| Height along the break | The highest surface above still water at the break point while the first wave passes | Up to 20% low on steep floors (step 4). Shoreward of the break the heights are too tall ([ocean/surf-zone.md](../ocean/surf-zone.md)); the metrics stop at the break line |
| Breaker type | Only from the slice. Grilli et al.'s (1997) slope parameter was tried in step 4 and called surging what the slice shows plunging | Dropped |
| Rideable stretch | A run of the break line where the height is at least `H_min` and the peel speed at most `V_max`. Both are parameters: 0.6 m and 10 m/s by default. One study of surfers' manoeuvres (PLOS ONE, PMC7173857, seen only as a search excerpt) has 9 to 11.5 m/s, so 10 m/s is already for good surfers. Hutt, Black & Mead (2001) rank breaks by peel angle and height on a ten-point scale; their limits are still to be read from the paper | Convention |
| Ride length, duration | The arc length of the longest rideable stretch, and `∫ ds / V_p` along it | Convention, on robust inputs |
| Riders per wave | Rideable stretches longer than `L_min` (30 m by default), on each side of the peak | Convention |
| Energy per wave | The same firing on a flat floor in a closed basin, where nothing breaks and energy is conserved: `∫ (½ h ‖u‖² + h³ (∇·u)² / 6 + ½ g η²) ρ dA` once the last module has stopped. On the real floor the first part of the wave can break before the last module fires, so there is no one moment to read it. In joules, per metre of crest and in kWh. The water's energy only: the machine's efficiency is outside the model | Yes |
| Reset time | From the break until the energy left in the pool is below 2% of the wave's and no cell of the lineup moves more than 0.1 m | It depends on the absorbers, which sponges only stand in for. Reported with the sponge's strength halved and doubled |
| Waves per hour | `3600 / reset time`. A machine's own cycle time is not modelled | Convention |

**What sets the peel speed.** On a long straight reef every place sees the same wave a little
later, whatever the physics of breaking. So the break line lies along the depth lines and runs at
`V = c₀ / sin θ₀`. For a 1.2 m wave in 4 m of water (`c₀` = 7.1 m/s):

| Crest to depth lines, `θ₀` | 20° | 30° | 45° | 55° | 60° | 75° |
|---|---|---|---|---|---|---|
| Peel speed | 21 m/s | 14 m/s | 10 m/s | 8.7 m/s | 8.2 m/s | 7.4 m/s |

The angle can come from turning the reef, from firing the modules in turn, or both. A slower peel
than `c₀` needs shallower water, or a reef that is not straight. Refraction on the way in turns the
crest towards the depth lines, so the peel angle at the break is smaller than `θ₀`, but it does not
change the speed. Within about half a wavelength of a wall, or of the reef's peak, none of this
holds (the strips above).

For scale, an SGN solitary wave 1.2 m high in 4 m of water carries 190 kJ per metre of crest (from
its exact profile; Munk's (1949) small-wave formula, `(8 / 3√3) ρ g H^{3/2} h^{3/2}`, gives 159).
Along 100 m of crest that is 5.3 kWh per wave, or about 630 kW at 120 waves an hour, before any
machine losses.

### 4. Do the benchmarks have to come first?

**Partly: the known-answer tests, yes; the code comparison, no.**

- Every wave-maker and metric step below comes with an exact answer: linear theory, Biésel, the
  peel speed of a straight reef, the solitary wave's energy, the Mach angle, mass. Those come
  first because nothing is worth showing without them. That is the repo's first design rule
  anyway.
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
Step 1 landed with this plan.

### 6. What a hosted viewer export looks like

**A cropped, quantised copy of a run, at most 10 MB, that the existing viewer reads.**

- **Budget.** Basin A, 120 × 170 m on 0.5 m cells, is about 80,000 cells: 320 KB per `float32`
  field per frame. A single wave needs about 40 s at 10 frames a second (the viewer's cubic
  interpolation fills in between). Raw, `eta` alone is then 128 MB.
- **The export** (`wavesim export <run>`): crop to the wet pool past the generation zone, and
  average 2 × 2 to 1 m cells for the 3D view (20,000 cells). Store `eta` as `int16` millimetres
  (±32 m) and `breaking` as `uint8`. Keep the break line, arrival times and metrics in the header
  as JSON. That is 40 KB plus 20 KB per frame, about 24 MB over 400 frames before compression,
  and perhaps 5 to 8 MB gzipped (a guess until tried), since `breaking` is mostly zero and `eta`
  mostly still. Add the slices' side views (a few hundred nodes per frame, under 1 MB).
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
| Focusing by a shaped floor | Whalin (1971), digitised by Wittenstein et al. (2026), checked against his 1972 paper; in `crates/wavecore/tests/data` | Used in step 8 |
| Breaking on a slope | Ting & Kirby (1994), already in `crates/wavecore/tests/data` | Already passing |
| Peel on a shaped reef | Henriquez (2005), a TU Delft MSc thesis with laboratory peel angles over an artificial surf reef (whether the numbers are tabulated is still to check) | A check on the peel-angle metric, if usable |
| The overturn of a pool wave | Feddersen et al. (2023): lidar of 22 Surf Ranch waves | Already used in V1 and [results.md](results.md) |
| A whole commercial pool | None found. Pool companies do not publish their floors or wave-maker motions | |

## Where the code goes

**One shared engine, with ocean and pool side by side on top.** Three of the four crates already
know nothing of either: `wavecore` (the physics), `waveslice` (the side-on wave) and `waveio` (the
files). `crates/wavesim` is where the two meet, and step 7a sorted it into folders. The docs are in
`docs/ocean/` and `docs/pool/`.

Where it is, with what later steps add to `pool/`:

```text
crates/wavecore, waveslice, waveio   shared engine, stays as it is
crates/wavesim/src/
  main.rs                            the commands: run (ocean), pool, slice
  lib.rs                             the public names, so `wavesim::run` keeps working
  run.rs, front.rs                   shared: stepping, statistics, frames, time estimate, fronts
  slice.rs, approach.rs              shared: one wave side-on, and the main model carrying it there
  ocean/                             swell planning and the two grids, break points of a swell,
                                     hand-off of a swell to a slice, reef lines for a slice
  pool/                              floors, the pool spec, metrics, the wave's hand-off, the search
crates/wavesim/tests/                ocean.rs, pool.rs, and layout.rs, which checks the rule below
docs/
  data-format, dispersion, v1-breaking-wave, 3d-box    shared, stay where they are
  ocean/                             pipeline, bathymetry, surf-zone, spot-sheets, forecast-tables
  pool/                              results.md (was pool.md), plan.md (this plan, was pools.md)
```

- **The rule.** `ocean/` and `pool/` may use the shared files and never each other. If both need
  something, it moves to the shared part. The shared part uses neither.
- **One repo and one program.** Two repos would mean two copies of the engine to keep in step.
- **Not split.** `tools/` and `spots.toml` are ocean only and stay. `cases/` compares the same wave
  in other codes and stays. The viewer plays both, and its pool mode gets its own file (step 9).
- **What goes where, step by step.** Steps 1, 2, 3 and 6 are engine work and go in the shared part.
  Pool-only code goes into `pool/` from its first line (step 4). The ocean code moved once, just
  before step 7 (step 7a), because `wavesim pool` is the first to need the shared running code.
- **The docs moved first** (2026-12-14), in the same PR as this plan. Moves and links only.

## The steps

Compute rules for every step: the quiet `cargo test` is fine without asking. Any run of a pool, a
slice, the slow tests, Docker or a release build goes through the guarded paths and is put to Max
first, with the thermal state and power source. Tests that run whole simulations are `#[ignore]`d
locally and run on GitHub (`gh workflow run ci.yml -f slow=true`), as the slow tests are now.
Pool run times below come from `estimate_seconds` in `crates/wavesim/src/ocean/plan.rs`, for four
threads on the efficiency cores. It errs long.

### Phase 1: programmable wave-makers

**Step 1. A source line with a flux history.** *Built 2026-12-14.*

A wave-maker can now be driven by what its paddle does. `FluxSource` (`crates/wavecore/src/flux.rs`)
takes a history of the water pushed per metre of width, `q(t)` in m²/s, which `FluxHistory` works
out from a piston's or a flap's stroke. It stands in the pool's wall (`at_wall`) or in open water
(`open`). `Solver::with_flux_source` adds one; call it again for more.

The history is corrected once, at setup, as in question 1, and waves fade out between `kh` 1.5 and
2. A history that jumps is refused: what can be made of it may stray at most 10% from what was
asked. The source is 0.75 of the depth wide unless told otherwise. Nothing uses it yet outside the
tests; `wavesim pool` will (step 7).

Wave height over piston stroke, 3 m of water, 60 cells to a wavelength:

| `kh` | Theory here, `H/S = kh` | wavecore, SGN | wavecore, shallow water | Biésel, full theory |
|---|---|---|---|---|
| 0.3 | 0.300 | 0.300 | 0.299 | 0.300 |
| 0.5 | 0.500 | 0.500 | 0.498 | 0.499 |
| 0.7 | 0.700 | 0.700 | 0.697 | 0.697 |

Against Biésel's full theory that is within 0.5% at a pool's `kh`. A real flume is further off:
Ursell, Dean & Yu (1960) measured heights 3.4% below theory at small steepness.

| Check | Bound | Measured |
|---|---|---|
| Swell runs unchanged: shallow, SGN and nested, before and after | same bytes | same SHA-256, every output file |
| Volume pushed into a closed basin, at a wall and in open water | 1e-8 | 7e-10 |
| Two sources add up to one (shallow water) | 1e-12 | passes |
| Piston, the table above | 1% | 0.5% at worst |
| The same wave from this and from the swell wave-maker | 0.5%, 0.02 rad | 0.004%, under 0.001 rad |
| Half-sine push, 8 s: the surface 40 m away against linear SGN theory | 2% of its peak | 1.1% |
| Solitary wave 0.1 of the depth tall, after 30 depths | crest 3%, tail 6% | 0.2%, 0.8% |
| The same at 0.2 | crest 3%, tail 6% | 0.9%, 3.5% |
| The same at 0.3 | crest 3%, tail reported | 1.7%, 6.3% |
| Breaking switch at the source, all three solitary waves | off | off |

- **Changed from the plan.** The new source is a type of its own beside the swell's `WaveMaker`, not
  one list of both, so the swell's code is untouched. The volume bound was planned at 1e-12 and is
  1e-8: the correction reaches slightly ahead in time, and the sliver that falls before time zero is
  never pushed in.

**Step 2. Segments and stagger.** *Built 2026-12-14.*

A pool's wall can now hold a row of modules. `FluxSource::row` cuts a source into modules of equal
width that push one after another, and `Solver::with_flux_sources` adds them. Each has its own
history, so each can also have its own timing and strength (`FluxHistory::delayed`, `scaled`), and
each reads the depth in front of it.

![The surface of a pool, its modules fired together and one after another](../../img/pool/module-row.png)

*Twenty modules of 5 m (the black bars) in a pool 100 m wide and 4 m deep, each asked for a 0.8 m
solitary wave; on the dashed line, where a straight crest at 30° would be. Seconds are from the
middle of the first module's push. From `crates/wavesim/examples/module_row.rs`.*

**What the picture says about a pool.** Fired together, the crest is 0.81 m high all along. Fired in
turn for 30°, it is not one height: after 14 s it is 0.39 m at the end that fired first, where it
spreads into still water, and 1.24 m at the other, where it runs along the side wall and piles up.
Only a stretch in the middle keeps the angle. So a stagger between straight side walls makes an
uneven wave. That backs basin A's choice (step 7): fire together, and turn the reef.

| Check | Bound | Measured |
|---|---|---|
| 8 modules fired together against one source, side walls and periodic (shallow water) | 1e-12 | 5e-15 |
| 20 modules of 5 m, 50 m wave, fired for 30°: angle | 0.5° | 30.1° |
| Its height against theory | 1% | under 1% |
| Energy in waves nobody asked for | 1% | under 0.001% |
| 40 m wave at 30° (limit 26.7 m): modules of 8 and 20 m | no second wave, 1% elsewhere | none, 0.2% |
| The same with modules of 32 m: a second wave at −48.6° in theory | 2°, 3% of its height | −47.7°, about 3% low |
| On a beach the wave turns as Snell says and keeps its wave action | 0.05 rad, 2% | 0.003 rad, 0.3% |
| A 1.2 m wave in 4 m of water at 30°: breaking where it is made | none | none, at 0.29 of the total depth |
| Swell runs unchanged, before and after | same bytes | same SHA-256, every output file |

- **The theory is simple.** A module `b` wide gives each wave `q / (c cos θ)` times
  `sin(k_y b / 2) / (k_y b / 2)`, for the wave asked for and the spurious ones alike. The factor is
  0.4% off for 5 m modules and 24% for the 32 m ones.
- **Changed from the plan.** A module's ends are blurred along the wall by the same Gaussian the
  source has across it, not by a raised cosine. Then one correction is right for every angle, where
  the planned one would have made oblique waves a per cent or two too tall. The side walls mirror
  the blur, so a row still adds up to one source right into the corners.
- **A trap in the tests.** In a domain that wraps around, modules started one after another leave a
  slow wave along the wall, because the start itself does not wrap. It made the first gauges of the
  beach test 5% uneven. There the modules keep their timing but grow together. A real pool has side
  walls and does not wrap.
- **Left for later.** A curved bank: on this grid a curved wall is a staircase. And the refusal of a
  design whose crest passes 0.28 of the total depth where it is made, which belongs to `wavesim
  pool` (step 7).
- **2b, optional: a moving source.** A source and sink of no net volume travelling along `y` at
  speed `V`.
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
- **To show.** A pool floor from [results.md](results.md) broken from a paddle stroke instead of a
  solitary wave, in `slice.html`: the first paddle-to-lip run, fully nonlinear, in 2D. Also how
  much the wave-maker changes the tube, which [results.md](results.md) lists as left out.

### Phase 2: a pool case and its metrics

**Step 3. Energy, arrival time and front steepness.** *Built 2026-12-14.*

Two measures, both for a wave that passes once:

- **Energy.** `Solver::energy` gives the joules the water holds over still water, in three parts: the
  surface's shape, the flow along the bed, and the water's rise and fall. The last is what the SGN
  equations add to shallow water, 1 to 2.4% of a solitary wave 0.1 to 0.3 of the depth tall. It is
  counted only as far as the equations carry it, so not where a wave breaks.
- **Fronts.** `wavesim::Fronts` looks at the water after every step and keeps, per cell, when the
  surface first rose by a given height (`arrival`, the `t_front` of the metrics table) and when the
  rising front first passed a given slope (`steep`, its `t_steep`). Both are placed between steps. On
  land the rise counts from the ground.

| Check | Bound | Measured |
|---|---|---|
| Energy of the exact solitary wave, 0.1 to 0.3 of the depth tall | 0.5% | within 0.1% |
| A linear wave: `ρ g H² / 8` per square metre, half of it the surface's | 0.5% | 0.01% |
| Still water on a beach, at three levels | 1e-6 J | passes |
| A solitary wave that does not break, after 20 s | 0.5% | 0.01% |
| The wave-maker against the solitary wave it is asked for | 3% | 1.9% more |
| A plane crest at 30°: `c` times the slope of its arrival times | 1% | passes |
| A solitary wave carried by the solver: speed from its arrivals | 1% | 6.862 m/s, theory 6.862 |
| A front that steepens steadily: when it passes 30° | 1e-9 s | passes |
| Swell runs unchanged, before and after | same bytes | same SHA-256, every output file |

- **Munk's formula is not the reference.** It is 6% below the exact wave at `a/h` 0.1 and 17% at 0.3,
  as expected.
- **Changed from the plan.** `Fronts` stands by itself instead of inside the swell run's `Stats`.
  That window opens once the swell has settled, and nothing there passes only once. So no run writes
  the two times to disk yet, and the file format has not changed: `wavesim pool` (step 7) will.
- **Not tested yet.** The steep time on a wave that really breaks. Step 4 does that, with the break
  rule.

**Step 4. The break rule and the metrics module.** *Built 2026-12-14.*

From one wave's arrival and steep times, `wavesim::pool::metrics` works out where it breaks on each
row, how fast the break runs along its line, at what angle, and which stretches can be ridden. A pool
run keeps that in the `pool` block of `run.json` ([data-format.md](../data-format.md)).

**The break rule.** A wave breaks on a row where its front is first steeper than 30°, with the
breaking switch on slope only (`wavesim::pool::breaking`). No swell run uses that setting. Against
where the slice's face goes vertical, bound 3.5 m and 0.7 s early, never late:

| Floor | 0.5 m cells | 0.25 m cells | Crest there, slice |
|---|---|---|---|
| `10:0.48` | 2.7 m, 0.54 s early | 2.8 m, 0.59 s | 1.33 and 1.38 m, 1.33 m |
| `6:0.48` | 1.4 m, 0.37 s | 2.3 m, 0.53 s | 1.12 and 1.15 m, 1.23 m |
| `6:0.36` | 1.3 m, 0.32 s | 1.9 m, 0.47 s | 1.07 and 1.05 m, 1.31 m |
| `15:1.6`, `6:0.5` | 1.9 m, 0.43 s | 2.3 m, 0.52 s | 1.22 and 1.18 m, 1.34 m |
| `4:0.48` | 1.0 m, 0.30 s | 2.1 m, 0.52 s | 1.08 and 1.13 m, 1.22 m |
| **`8:0.6`, not seen before** | 1.8 m, 0.44 s | 2.7 m, 0.58 s | 1.23 and 1.22 m, 1.28 m |
| **`5:0.4`, not seen before** | 1.1 m, 0.31 s | 1.8 m, 0.47 s | 1.09 and 1.13 m, 1.30 m |

- **The last two floors are the real test.** The rule was picked on the first five. What it says about
  these two was written down before either was sliced (4 and 9 minutes on one efficiency core).
- **The height at the break reads low on steep floors**, by up to 20%: the rule catches the wave
  before it has finished rising. So heights along the break are a lower figure.
- **On a gentle beach the setting still works.** Ting & Kirby's plunging breaker breaks 0.2 m early
  and the spilling one 0.46 m late, bound 0.5 m. The spilling one only just passes.

**The metrics**, on made-up waves with an exact answer:

| Check | Bound | Measured |
|---|---|---|
| A reef turned 20°, 45° and 55°: `V = c₀ / sin θ₀` and the angle, the line's middle value | 1% | 0.7% at worst |
| The same at every row, against Walker's relation | 10% | passes |
| A wave sent at 50° over a straight reef | 1e-9 | passes |
| A front along the reef | closes out | no speed, no ride |
| A closeout in the middle of a peeling wave | rides end on that row | exact |
| A peak | a left and a right | passes |
| Swell runs unchanged, before and after | same bytes | same SHA-256, every output file |

- **How a speed is read.** Break points sit on cells, so each speed is fitted over 10 m of line. Beside
  a corner the fit uses one side only, or a ride would seem to fade into a closeout instead of
  stopping at it. A closeout shorter than 10 m is averaged into its surroundings.
- **Dropped: the breaker type.** Grilli et al.'s slope parameter is for a plane slope. On three of the
  five floors, the steep single ramps, it says surging or not breaking at all (0.38 to 0.50), and
  the slice throws a tube on every one. What kind of wave it is, only the slice says.
- **New in step 3's `Fronts`:** the height of the first wave's crest in each cell. A taller wave the
  shore sends back later does not count.
- **Left for later.** The energy and reset time of a real run (step 7). Their place in the block is
  ready.

**Step 5. The peel against 3D and against the exact answer.** *Built 2026-12-14.*

Step 4's numbers, on waves that really peel. Tests only, no new physics
(`crates/wavesim/tests/pool.rs`).

**Against the two 3D runs**, on the same strips with their mirror walls, 8 m of water and 0.5 m cells.
The line is fitted to the sections the 3D runs were measured on, z = 1 to 15 m. Bound 2° and 10%:

| Strip | Break line, 3D | wavesim | Speed across it, 3D | wavesim |
|---|---|---|---|---|
| Pool floor, 16 m | 10.8° | 12.3° | 39 m/s | 37 m/s |
| V1 slope, 32 m | 15.9° | 15.7° | 29 m/s | 30 m/s |

**Against the exact answer**, on a 64 m strip, over its middle half. Bound 1.5° and 5%. In 8 m of water
but for the last row, which is at the pool's size:

| Reef turned | Break line | Speed along it | Exact |
|---|---|---|---|
| 20°, 1 m cells | 19.8° | 28.7 m/s | 29.5 m/s |
| 55°, 1 m cells | 54.7° | 12.0 m/s | 12.3 m/s |
| 55°, 4 m of water, 0.5 m cells | 55.2° | 8.65 m/s | 8.72 m/s |

- **A first ride.** The last row is one arm of basin A's V, 64 m of crest: a 1.2 m wave peels along it
  for 100 m, in 11.8 s, with the crest 1.05 m high on average.
- **How close to a wall.** At the pool's size the speed is within 10% of exact from about 7 m off
  either wall, and within 5% from about 10 m. The test asks for 10% beyond 8 m, two depths, a bound
  set after a first run. A 32 m strip in 8 m of water is all wall: at 55° its middle lies at 50°.
- **The point of a V peels slower**, about 20% below the rest for the first 4 m, and its crest is the
  tallest, 1.3 m. That wall is the line down the middle of basin A, so this is what its takeoff will
  be like. By the far wall the peel speeds up and the ride ends there.
- **The wave turns on the way in.** At 55° the front meets the break line at about 34° when it breaks,
  not 55°. The speed is the same either way, so the speed is the number to quote.
- **Coarse cells need a long line.** On 1 m cells the 16 m strip comes out at 13.0° and the V1 strip
  at 13.2°, past the 2° bound: the break sits on cells, and 14 m of line crosses only a few. Over 32 m
  of line the same cells are within 0.3°.
- **What it supports.** A depth-averaged run of a few minutes on one slow core gives an 11-hour 3D
  run's peel speed within 6%, its walls included. Both 3D runs are at 20°: at 55° there is only the
  exact answer to check against.

**Step 7a. Ocean code into its own folder.** *Built 2026-12-14. Moves, nothing new.*

`crates/wavesim/src/lib.rs` was 2,346 lines of swell planning, stepping and statistics. It is now 59
lines of public names, and the code sits where [the map above](#where-the-code-goes) says.

- **Where it was more than moving text.**
  - *Stepping and statistics.* A grid in `run.rs` records what any run needs: breaking time, highest
    and lowest water. The height of each wave and the swell's first harmonic are the ocean's, which
    wraps that grid and adds them to the same file.
  - *The slice.* `run_slice` takes water with a wave on it, whatever the floor. `main.rs` chooses:
    a made-up beach, a pool floor or a real line.
  - *The hand-off.* Carrying one wave up to a slice works on any floor, pools included, so that half
    of `handoff.rs` is shared (`approach.rs`). Only the swell's half is in `ocean/`.
- **The rule is tested.** `tests/layout.rs` fails if `ocean/` and `pool/` use each other, or if a
  shared file uses either.
- **Names.** Everything `lib.rs` exported keeps its name. In `slice`, `PoolBed` is now `pool::PoolBed`,
  `LINE_PERIOD` is `ocean::line::LINE_PERIOD`, and a slice starts from a `Start`. The `handoff` module
  is no longer public; only a slice used it.
- **Nothing it computes changed.** No test's expected value changed. Four small swell runs on a made-up
  beach (shallow water, dispersive, nested, and one that saves a wave for a slice) write the same 23
  files, byte for byte. So does a `wavesim slice pool` with a hand-off, run until its lip lands.

**Step 7. The pool command and an original pool.** *Built 2026-12-14.*

*What was built*

- **The command.** `wavesim pool pools/basin-a.json` reads a pool from a file, checks the design, runs
  one wave, and stops by itself once the pool has been calm for 10 s. It writes an ordinary run with
  the `pool` block in it. `--check` only checks the design and says what to expect: the peel speed on
  a long reef at that angle, the stroke, and how long a run could take.
- **Files.** `pool/spec.rs` (the file, the floor, the modules, the checks) and `pool/run.rs`. The file
  format is in [data-format.md](../data-format.md). It is read in `pool/`, not in `waveio`.
- **It refuses, with the reason:** a crest over 0.28 of the depth where it is made; modules too wide
  for the angle they are fired at; a push too abrupt for the depth; a reef too close to the modules; a
  beach narrower than the wave is long there, or one that starts over the reef's slope; and cells over
  1/2.4 of the wave's height. The last came out of testing: at 1 m cells a 1.2 m wave's front never
  got to 30 degrees, so the wave seemed never to break and the pool never to be calm.
- **What the tests found.**

| Check | Bound | Found |
|---|---|---|
| Step 5's reef, 20 degrees, from a file and with modules making the wave: each row's break point | one cell, 0.1 s, 5% of the height | 0.5 m, 0.05 s, 1.4% |
| Water in a pool with walls all round, 26 s to 39 s | 1e-9 of it | 3e-10 |
| Water the modules push in, against what they were asked for | 1% | 0.5% short |
| Energy of the wave, per metre of crest, against the exact 190 kJ | 5% | 197.5 kJ, 4% over |
| A pool with a beach calms down, and the run stops 10 s later | | 48 s after it broke |

- **Three bounds are not the ones planned.** The plan asked for step 5's peel angle to 1 degree; the
  first run was 1.8 degrees off. Moving the same reef along the pool moves the fitted angle by 2
  degrees (16.5, 18.9 and 18.3 with its foot at 30, 60 and 90 m), because 8 m of this line crosses
  only 6 cells. So the test compares the break points row by row. The plan also asked for the volume
  to 1e-10, the injected part included. Frames are in single precision, which shows 1e-9. And the
  modules push in 0.5% less than asked: correcting the push for the depth spreads it a little both
  ways in time, and what falls before the run starts is not made.
- **Basin A** is in `pools/basin-a.json`, as one half, 60 × 170 m, with 12 of the 24 modules. The
  check says 8.7 m/s along a long reef at 55 degrees, pistons that would move 5.8 m if they were as deep
  as the water, and at most about 5 minutes on 4 efficiency cores. That stroke is long for a paddle: a
  solitary wave holds a lot of water, and deeper water only makes it more. A real pool would use a
  shorter wave, or push the water in some other way. A slow test
  holds its arm to 8.7 m/s within 10%.
- **Basin A's numbers.** One half, 120 s of water, 4.9 minutes on 4 efficiency cores (2026-12-14).
  The other half is its mirror image.

| | |
|---|---|
| Peel speed, over 10 m from the point and the side wall | 8.2 to 8.6 m/s, mean 8.5; designed for 8.7 |
| Ride, each way | 96 m in 11.6 s |
| Crest where it breaks | 1.39 m at the point, 1.13 m half way, 1.05 m at the end |
| Where it breaks | just past the reef's edge, in 0.5 m of water |
| Energy in the wave, both halves | 6.6 kWh |
| Calm again | not within the 120 s, so no waves per hour: under about 35 |

- **What is left over is slosh.** After about a minute roughly 2% of the wave's energy is left
  (estimated from the surface alone). It runs slowly from side to side and over the shallow shelf, a
  few centimetres high, and over the reef that still moves the water faster than the 0.1 m/s that
  counts as calm. The walls send everything back and only the far end absorbs. A pool that wants more
  waves an hour needs absorbers elsewhere too, which is a design question for the sweep (step 11).
- **0.5 m over the reef is shallow** for a wave this size. It is a number in the file, to be varied.
- **Left out.** A reef with a peak in the middle of its slope, and giving the modules a piston's stroke
  in the file. The waves are solitary waves only.

*The plan, as it was written*

- **What changes.** `wavesim pool <spec>` with a `wavesim-pool` spec file (JSON): the basin,
  the floor from simple shapes (ramps, a turned reef, a peak), the modules and their histories,
  sponges for the absorbers, the duration and the frame interval. It builds the bed, runs one
  wave with the guard `wavesim run` has, writes frames, statistics and the metrics, and runs
  until the reset criterion is met or a time limit is reached. Design checks refuse a source in
  water too shallow for its crest, modules wider than the spurious-wave limit, and a basin
  whose sponge is narrower than a wavelength in the water it stands in.
- **The pool: "basin A"**, our own, from first principles. A basin about 120 m wide and 170 m
  long, 4 m deep where 24 modules 5 m wide stand along one end. After 25 m of flat floor a reef
  rises at 1 in 6 to a 0.5 m shelf, with an absorbing beach behind it. The reef's edge is a V
  pointing at the modules, each arm about 100 m long with its depth lines at 55° to the crest. All
  modules fire together, so the crest is straight, meets the point of the V first and peels both
  ways: a left and a right from one wave. A 1.2 m wave should peel at 8.7 m/s, a ride of about 11 s
  each way. The parameters are the reef's angle and slope, the stroke, and a stagger.
- **What the angle costs.** Turning the wave also spreads it: by Snell's law and wave action a
  crest sent at 55° loses about 19% of its height on the way in (12% at 45°, 24% at 60°), before
  shoaling adds some back. So a slower peel needs a bigger stroke. The run says how much.
- **Why not a stagger alone.** The first version of this plan had a straight reef and modules
  fired from the middle outwards at 30°. That would have peeled at 14 m/s, too fast. It also
  sends the two halves of the wave apart, which leaves a weak stretch in the middle, about 45 m
  wide after 40 m.
- **Ours, not a copy.** An angled reef and a stagger are physics every pool shares. The layout,
  dimensions and name are our own and copy no published design.
- **Half is enough.** Fired together, the pool is symmetric, so a run needs only one half with a
  wall down the middle. The strips say the first ten metres or so beside that wall, the point of
  the V, will not peel like the rest.
- **Files.** `crates/wavesim/src/pool/spec.rs` and `pool/run.rs` (new), `main.rs`, `run.rs`,
  `crates/waveio` (the spec), `crates/wavesim/tests/pool.rs`, this doc.
- **Known answers.** A pool spec of step 5's straight reef gives step 5's numbers. Basin A's
  arms peel at `c₀ / sin 55°` within 10%, away from the point and the walls. A
  closed basin with sponges off keeps its volume plus the injected volume to 1e-10. A spec
  that breaks a design rule is refused with the reason.
- **Effort.** 2 to 3 sessions.
- **Compute.** The whole basin for 60 s: about 4 minutes on 0.5 m cells and 35 minutes on 0.25 m,
  half of that for half the basin. 0.5 m is the working size; 0.25 m is over the 12-minute limit
  either way, so it is one confirming run put to Max, or GitHub. The heavy-compute hook, which lives
  outside the repo, guards `wavesim pool` beside `wavesim run` and `wavesim slice` (added 2026-12-14).
- **To show.** The first pool numbers: peel speed and angle along the break, ride length and
  duration each way, height along the break, energy per wave in kWh, reset time and waves per
  hour. Locally in the viewer as an ordinary run.

**Step 9. Export and a pool mode in the viewer.** *Built 2026-12-14.*

*What was built*

- **`wavesim export <run>`** writes a pool run again as `wavesim-run` version 2: cells averaged 2 × 2,
  the surface and the bed in whole millimetres, breaking in one byte. `--until` leaves out the end,
  where the pool only calms down. Basin A takes 31 KB a frame, so its first 45 s at 5 frames a second
  are 7.0 MB. That is under the 10 MB without compression, so there is none.
- **The viewer's pool mode** (`viewer/src/pool.ts`): the break line coloured by peel speed, thick where
  it can be ridden and grey where it is too fast, a ring where each surfer takes off, a ball where
  the wave is breaking for them now, and a panel with the numbers.
- **Half a pool is shown whole.** Basin A is run as one half of a symmetric pool. The viewer adds the
  mirror image, so there are a left and a right, two surfers and twice the energy.
- **It works as a static site** from any folder, and on a phone.

*Different from the plan*

- **No crop past the wave-maker.** It would save 5% of basin A and move every coordinate in the `pool`
  block. The viewer hides that strip already.
- **Only pool runs.** Ocean runs record widths in cells and one break point per row, which averaging
  would have to rewrite. That can wait until somebody wants to host one.
- **Frames every 0.2 s, not 0.5.** In half a second the steep front moves three cells of the export, and
  between two such frames it turned into steps. Basin A's file now asks for 0.2 s, in which the front
  moves about one.
- **Breaking is not averaged.** The front breaks over two or three cells, and an average over 2 × 2 of
  them lost the foam in a third to two thirds of the rows. The export keeps the most of each block. The
  viewer hands it from frame to frame instead of blending, for the same reason.
- **No side views of slices in the export.** There are none of basin A before step 10.

*The plan, as it was written*


- **What changes.** `wavesim export` as in question 6. The viewer reads version 2. A pool mode
  draws the break line coloured by peel speed, the rideable stretches, the takeoff points, and
  a panel with the summary numbers.
- **Files.** `crates/wavesim/src/main.rs`, `crates/waveio/src/run.rs`,
  `crates/waveio/tests/golden.rs`, `viewer/src/pool.ts` (new), `run.ts`, `view.ts`, `main.ts`,
  `viewer/tests/run.test.ts`, `docs/data-format.md`.
- **Known answers.** Round trip: export, then read in Rust and in the viewer, gives the
  averaged `eta` within 0.5 mm and `breaking` within 1/255. A golden version 2 fixture byte for
  byte in both.
  The export of basin A is under 10 MB.
- **Effort.** 2 sessions. **Compute.** Quiet (tests); `npm run build` is light.
- **To show.** A link: basin A, playable in a browser, with its numbers beside it.

**Step 10. Slices along the wave's path.** *Built 2026-12-15. Basin A cut at three rows: the
same tube all along its arm, A/H² 0.31, inside the Surf Ranch's measured range
([results.md](results.md#basin-a-along-its-break)).*

*What was built*

`wavesim slice --pool out/pool/basin-a --section 30` (`crates/wavesim/src/pool/handoff.rs`): a slice
through the break point on the row 30 m across the pool, along the wave's own path.

- **The path.** The run keeps when the front arrived in every cell, and a wave travels across its front, so
  the arrival times' slope is its heading. Followed back from the break point (a plane fitted over three
  cells either way, the break line's own reach), it runs straight down the pool from the modules, then
  turns over the reef towards its depth lines. Beyond the break point the slice goes straight on across the
  shelf, six depths further. On a strip 48 m wide with its reef turned 20° the path turned to −6.30° at the
  break, where Snell's law, with the front's speeds from the same run, says −6.60°.
- **The hand-off.** A run's frames keep only the surface, so the pool runs again from the start up to the
  hand-off: half a minute for basin A on 4 threads, against the slice's 6 to 25 minutes. Its crest must
  match the first run's within 3%. The surface, and the velocity along the path, start the slice as in
  `approach.rs`.
- **Not at the foot, as planned, but two depths short of it**, on the flat floor. At the foot of a 1 in 6
  ramp the depth-averaged model, whose dispersion is a flat floor's, raises the crest by 8% within a metre
  over water that hardly moves. Handed over there, the water under the slice's crest moved at 1.15 m/s,
  against 2.01 under a solitary wave as tall; two depths short of it, 1.912 against 1.917. A hand-off is
  refused where the surface ahead stands higher than the crest. `--handoff-depth` hands over on the reef
  instead. So a section needs 38 m of the path behind the foot (7.5 depths behind the crest and the
  modules' own bump), and its foot at least 47 m from the modules: basin A's arms can be cut from about
  15 m across the pool on.
- **`--section` is a row, `y` across the pool,** not a distance along the break line as planned: the
  break line is kept row by row, and its arc length starts again at every gap.
- **Checked** (`crates/wavesim/tests/pool.rs`). Square on to a straight reef the section is the made-up
  floor of [results.md](results.md) to the centimetre, under the pool's own wave, 1.21 m high on the flat.
  On the strip 16 m wide the path turns, but only to −4.2°: its walls are mirrors, so its reef is a
  zigzag, and its middle feels the points. The slow test, the section's slice against the made-up floor's
  (bounds below), runs on GitHub.
- **What a straightened path leaves out.** What the crest does sideways between the hand-off and the
  break, gathering or spreading, and the peel ([question 2](#2-does-every-pool-case-need-a-waveslice-pass)).

*The plan, as it was written*

- **What changes.** A transient hand-off: catch the first crest as it passes a depth on a line
  through a chosen break point, along the wave's own path, from the pool's analytic floor. The
  slice then breaks it. `--handoff-section s` takes a position along the break line. The existing
  hand-off refuses a crest past 0.30 of the total depth, which a 1.2 m wave reaches in about 2.8 m
  of water, so the hand-off is at the foot of the reef.
- **Files.** `crates/wavesim/src/pool/handoff.rs` (new), `slice.rs`. What it shares with the swell's
  hand-off is in `approach.rs` already.
- **Known answers.** On a pool whose depth lines are straight and whose crest is parallel to
  them, the section along `x` reproduces the plain `slice pool` run of the same floor within
  the existing hand-off bounds (face vertical within 2 m and 0.2 s, crest within 5%, lip throw
  within 15%, tube within 20%).
- **Effort.** 2 sessions.
- **Compute.** Each section is a slice: 6 to 25 minutes on one efficiency core. Three to five
  per design, put to Max.
- **To show.** Basin A's tube at three points along the break: its area over the height squared,
  against the Surf Ranch's measured range, with the 10 to 20% a 3D peel took off stated beside
  it. The vortex ratio is reported, not aimed at: [results.md](results.md) found it a weak measure.
  Added to the hosted page.

### Phase 3: wave sequence design

**Step 11. A small optimiser.** *Built 2026-12-15. Basin A's two designs ran on GitHub the same day:
neither reached its peel speed, because on this reef the firing barely moves the peel; why was found
on 2026-12-16.*

*What was built*

`wavesim pool design pools/basin-a-beginner.json` (`crates/wavesim/src/pool/design.rs`): a design file
names the pool, which of its numbers may change and between what limits, and the wave wanted. Nelder and
Mead's simplex method, written out in about 100 lines, runs one version after another as `wavesim pool`
does.

- **The numbers.** The reef's angle, its point down the pool, the last ramp's slope and the shelf's depth,
  the wave's height and the modules' delay: six, and since 2026-12-16 a seventh, the taper of the modules'
  pushes along the row (`modules.taper`, below). The stroke and its length are not numbers of their own
  here: the modules push a solitary wave, so both follow from the height.
- **The score.** How far the peel misses the speeds wanted, as a share of their middle, averaged over the
  break line; how far the crest falls short of the height wanted; how far the longest stretch meeting
  both falls short of the length wanted; and the wave's energy as a share of the first version's,
  weighted 0.1. Each miss counts in proportion, not squared. Squared, the first stand-in test kept a wave
  of 1.24 m where 1.33 m was the lowest high enough: near the aim a squared miss costs less than the
  energy it saves.
- **Where it starts.** At the reef's angle for which a long straight reef peels at the middle of the
  speeds wanted, `c / sin θ`, or, with the reef as it is, at the modules' delay that turns the wave to that
  angle. Each number is searched over its range taken as 0 to 1, and a version outside the limits, or one
  the pool's own checks refuse, scores more than any run without running.
- **Checked** (`crates/wavesim/tests/design.rs`, and the unit tests in `design.rs`). Rosenbrock's minimum
  within 1e-6 in 250 evaluations. On a stand-in for the pool run that peels exactly at `c / sin θ`: the
  reef's angle for 9 m/s from 35° in 22 runs, within 0.01°; and with the energy counted, the lowest wave
  high enough where it breaks, within 1%. The scores, the refusals and the files are checked too.
- **On the pool run itself** (a slow test, a straight reef on a strip 24 m wide, 25 runs in 9 minutes on
  GitHub): asked for a peel of 9 m/s from 35°, it ended at 49.1°, where the run's median peel is
  9.03 m/s. The bound set before the run, the formula's angle within 2°, failed: `c / sin θ` says 52.5°.
  The model peels about 6% slower than the formula, as basin A did in step 7 (8.2 to 8.6 m/s against
  8.7), and 2° is about 2% of the peel. That is the formula's error, and the reason the runs are worth
  making; the bound is now the optimiser's own, the median peel within 2% of the speed asked for. The
  same log showed the simplex coming back to versions it had run, three times to 50°: a version tried
  before is not run again now.
- **Two designs of basin A**, the reef as it is and only the firing changed: `pools/basin-a-beginner.json`
  (a peel of 7 to 8 m/s, starting from the modules 0.21 s apart) and `pools/basin-a-advanced.json` (9 to
  10 m/s, from −0.08 s). Each is up to 30 runs, an hour or two: a GitHub workflow, `design.yml`, runs one
  and returns its log and best pool. On 0.5 m cells the wave cannot be lower than 1.2 m (2.4 cells), so the
  beginner wave is a slower peel, not a smaller wave; a smaller one needs 0.25 m cells and eight times the
  time.
- **What they found** (GitHub runs 49626378131 and 49626395177, 30 pool runs each, 4.5 minutes a run,
  2 hours 14 and 2 hours 17 in all; the advanced design also tried 6 versions outside the limits and one
  it had run before, which were not run):

  | | Beginner | Advanced |
  |---|---|---|
  | Peel wanted | 7 to 8 m/s | 9 to 10 m/s, at least 1.1 m high |
  | Best modules' delay | 0.081 s | 0.156 s |
  | Best wave height | 1.217 m | 1.205 m |
  | Median peel of the best | 8.58 m/s | 8.73 m/s |
  | Mean height at the break | 1.17 m | 1.13 m |
  | Longest stretch meeting the aim (60 m wanted) | 18.9 m | 23.4 m |
  | Energy of the wave | 3.33 kWh | 3.17 kWh |

  Over every delay either design tried, −0.08 to 0.33 s, the median peel stayed between 8.3 and 8.8 m/s,
  around the 8.7 m/s basin A's reef was drawn for. So neither design met its speed, and the best of each
  is a compromise: the delay that puts the most neighbouring rows of the break line inside the speeds
  wanted, where the peel happens to dip below 8 m/s or rise above 9. The two best delays are 0.08 s
  apart, and their waves differ by 0.15 m/s of peel: not a beginner wave and an advanced wave. What the
  delay does change is the height: at 0.33 s the crest at the break fell to 0.98 m, from 1.17 m at
  0.08 s.
- **Why the firing does not steer the peel** (2026-12-16, three runs of basin A on the laptop, delays
  −0.15, 0 and +0.25 s, about 5 minutes each). Not refraction, as this page first guessed: over a reef
  with straight contours the speed a crest's trace runs along them is the same at every depth, and that
  is the speed `c / sin θ` gives. Two other things take the turn away, read from the time the wave
  arrives in every cell and from the break line:

  | Delay | Peel by the formula | Turn by the formula | Turn just off the modules | Speed along the reef's foot | Median peel |
  |---|---|---|---|---|---|
  | −0.15 s | 10.6 m/s | −12.4° | −7 to −10° | 9.8 near the point, 8.4 at the side wall | 8.1 m/s |
  | 0 | 8.7 m/s | 0° | 0° | 8.7 all along | 8.5 m/s |
  | +0.25 s | 7.4 m/s | +20.9° | +10 to +17° | 7.6 near the point, 8.9 at the side wall | 8.7 m/s |

  1. **The basin loses part of the turn before the reef.** A turned wave runs towards one wall of the
     half: away from the side wall or away from the centre line, and the wave fills the gap it leaves by
     spreading sideways, while at the other wall it reflects. So the turn is two thirds to four fifths of
     the formula's by 10 m from the modules, and by the reef's foot only the half nearest the point keeps
     most of it. The arm runs back 86 m, to 111 m from the modules, which is far for a turn to last in a
     basin 60 m wide.
  2. **The height undoes the rest.** The same turn makes the wave taller where it converges and lower where
     it spreads: with −0.15 s, 1.30 m at the break near the point and 0.88 m at the side wall; with
     +0.25 s the other way, 0.92 m and 1.15 m. Basin A's wave breaks on the shelf, 0.5 m deep, not on the
     ramp (every row, every delay), and a lower wave runs further over the shelf before its front is
     steep enough: from the foot to the break it takes 6.0 to 7.9 s, and 3 to 5 s longer for each metre
     lower (correlation −0.99 in both turned runs). Along the arm that time changes by 1.2 to 1.3 s, as
     much as the turn had gained at the foot (1.0 s with +0.25 s) or more (0.4 s with −0.15 s). A turn
     towards the centre line makes the far end low and late, and so slows the peel it was meant to speed
     up; a turn away from it does the opposite.
- **A deeper shelf** (2026-12-16, the same three delays with basin A's shelf at 1.2 m instead of 0.5 m,
  and its beach 30 m wide, as the pool's own check asks for that depth; about 5 to 7 minutes a run). The
  hope was a wave that breaks on the ramp, where the break would depend less on its height. It did not:
  at 1 in 6 the ramp is too steep, and the wave still breaks over the shelf, now about 13 m onto it
  instead of 2. There the height matters more, 5 to 11 s later from the foot to the break for each metre
  lower, and the firing now moves the peel a lot, but backwards:

  | Delay | Peel by the formula | Median peel, shelf 0.5 m | Median peel, shelf 1.2 m | Rows that break, shelf 1.2 m |
  |---|---|---|---|---|
  | −0.15 s | 10.6 m/s | 8.1 m/s | 6.9 m/s | 73 of 120 |
  | 0 | 8.7 m/s | 8.5 m/s | 7.9 m/s | 102 of 120 |
  | +0.25 s | 7.4 m/s | 8.7 m/s | 10.1 m/s | 120 of 120 |

  Neither turned wave is one to ride. With −0.15 s the low far end of the arm does not break at all
  before the beach (the last rows of that arm reach the beach's edge, so they are not to be trusted
  anyway); with +0.25 s the middle of the arm breaks almost at once (20 m/s over y 15 to 30), in two
  rides of 27 and 21 m.
- **A taper** (2026-12-16). `modules.taper` makes each module push a step harder than the one before it,
  the strongest `1 + |taper|` times the weakest, to give a turned wave one height along the reef. Two
  runs of basin A as it is, the taper set against the heights measured without it, at most 0.29, as the
  tallest wave must stay clear of breaking where it is made:

  | Delay, taper | Peel by the formula | Median peel, no taper | Median peel, taper | Height at the break, near the point and at the side wall, no taper | The same, taper |
  |---|---|---|---|---|---|
  | −0.15 s, +0.29 (stronger towards the side wall) | 10.6 m/s | 8.1 m/s | 8.5 m/s | 1.30 m, 0.88 m | 1.54 m, 0.98 m |
  | +0.25 s, −0.25 (stronger towards the centre line) | 7.4 m/s | 8.7 m/s | 9.0 m/s | 0.92 m, 1.15 m | 1.04 m, 1.42 m |

  It did not even the height out, and with +0.25 s it made it less even and the peel faster still. A
  turned wave carries what each module pushes sideways, by about the reef's distance times the tangent of
  the turn, so the harder push does not reach the reef where it was made. With +0.25 s the wave leaves
  the centre line, the water near the reef's point is filled in only by the wave spreading into the gap,
  and the modules nearest the centre line send their wave towards the side wall instead: the low height
  near the point is the gap's, and no module's strength reaches it. With −0.15 s the side wall's
  shadow does the same at the far end. So the height along the reef, which undoes the turn on the shelf,
  is set by the gap and the shadow, the first of the two things above, and a taper along a straight row
  cannot undo it. The taper stays in the format and the design's numbers, tested, but it does not make
  the firing steer here.
- **What it means.** On a reef that breaks the wave over a shelf, the wave's height along the reef, not
  its angle, sets the peel, and a turned wave's height is set by the gap and the shadow it leaves at the
  basin's walls. The firing can steer the peel only where those stay small against the reef: a reef whose
  arm is short against the basin's width, or a ramp gentle enough for the wave to break on it, where the
  height matters less (how gentle is not measured; with this reef any gentler ramp needs a basin longer
  than 170 m, as at 1 in 10 the ramp alone reaches 61 m further down the pool than its foot). On basin A,
  a half 60 m wide with an arm running 86 m back, the step's aim, two waves from the firing alone, is not
  met. Changing the reef's angle changes the peel by the formula, which the slow test above already
  showed the optimiser can find.

*The plan, as it was written*

- **What changes.** `crates/wavesim/src/pool/design.rs`: Nelder–Mead over 3 to 6 parameters (the
  reef's angle and slope, the stroke, its length, the stagger, the amplitude taper), pure, with
  no new dependency. An objective built from the metrics: for example a peel speed between 8 and
  10 m/s along at least 60 m each way, height at least 1.0 m, the least energy per wave. It
  starts from the angle `V = c₀ / sin θ₀` gives, so the runs are spent on what that formula does
  not know: the point, the ends, the height and the tail. Run on half the basin with 0.5 m cells,
  the best confirmed on 0.25 m, then sliced (step 10).
- **Files.** `pool/design.rs` (new), `main.rs` (`wavesim pool design`).
- **Known answers.** The optimiser finds the minimum of Rosenbrock's function within 1e-6 in
  under 500 evaluations. On a straight reef with a target peel speed, it finds the angle `c₀ /
  sin θ₀` gives within 2°.
- **Effort.** 2 sessions.
- **Compute.** About 2 minutes per evaluation, 15 to 40 evaluations: half an hour to an hour and
  a half. Heavy. GitHub Actions on demand is the better home for it (a `workflow_dispatch` job;
  the repo is public, so its runners cost nothing). If even that is too small, a rented machine,
  never the gogo server.
- **To show.** "A beginner wave and an advanced wave from the same basin, by changing the
  firing pattern": two playable waves with their numbers side by side.

### Phase 4: benchmarks

**Step 8. Whalin's shoal.** *Built 2026-12-14.*

*What was built*

A slow test, `crates/wavecore/tests/whalin.rs`: Whalin's tank, 6.1 m wide, with 0.457 m of water over a
floor that rises to 0.152 m along half circles. The floor bends the waves towards the middle, as a pool's
floor is meant to. The test compares the first three harmonics along the centreline with what he
measured, and with another solver of the same equations.

- **The data.** His 1971 report is not online as numbers. Wittenstein et al. (2026) digitised the
  points from a later paper and share them under the MIT licence. Whalin's own 1972 paper gives the
  floor's formula and where each gauge stood, and the points fit it to 0.3 m.

| On 5 cm cells | Measured | wavesim | The other solver |
|---|---|---|---|
| 2 s: first harmonic's peak | 11.7 mm | 12.0 mm (+3%) | 12.2 mm (+4%) |
| 2 s: second harmonic's peak | 5.9 mm | 6.9 mm (+17%) | 6.6 mm (+11%) |
| 3 s: first harmonic's peak | 9.1 mm | 10.6 mm (+16%) | 10.4 mm (+14%) |
| 3 s: second harmonic's peak | 5.7 mm | 4.7 mm (−19%) | 4.7 mm (−18%) |

Along the whole centreline wavesim is within 3% of the other solver, as a share of the first harmonic's
peak (root mean square). On 10 cm cells the peaks were within 5% of these.

- **At 2 s wavesim meets the plan's bounds.** The focused wave is within 10% of the measured one, and
  it is level from 16 to 22 m, as in the tank.
- **At 3 s it does not.** The first harmonic comes out too high and the two above it too low. The other
  solver misses in the same places by nearly the same amounts, and its authors say the same of other
  dispersive models. So the difference is in the equations, or in what is known of the experiment. The
  3 s test is held to 20% of the laboratory and to 5% of the other solver.
- **Two other bounds changed after the first run**, on 10 cm cells. Where the 2 s peak lies says nothing
  when the wave is level for 6 m, so the test asks that the model be at its own peak where the measured
  one is. And the 3 s wave is 6.13 m long in a tank 6.10 m wide, so waves straight across the tank are
  almost in tune, and after 100 s they were still changing a little. The test for a settled run now looks at the mean across
  the tank, which also shows the incident wave to be right within 2%.
- **What it means for pools.** Where a floor gathers waves, the model can be trusted for their height to a
  few per cent at `kh` 0.74, and was about 15% high at `kh` 0.47, where the waves pass more of their energy
  to harmonics. Pool waves are long, so the second is the one to keep in mind. It is not a number for
  basin A: that is a single wave, and it breaks.
- **Left out.** His 1 s waves (`kh` 1.9), which are too short for the wave-maker and for these equations,
  and the crushed-rock absorber at the end of his tank. Gauges over it are not compared.

*The plan, as it was written*


- **What changes.** A slow test and a section here: a flume about 25 m by 6 m on 0.05 m cells,
  the semicircular shoal, 2 s and 3 s waves from the step-1 source, with the first three
  harmonics along the centreline against Whalin's measurements.
- **Files.** `crates/wavecore/tests/whalin.rs`, `crates/wavecore/tests/data/whalin*.csv`, this
  doc.
- **Known answer.** The measured amplification along the centreline. Bounds set before the
  first run, as for Ting & Kirby: the peak first-harmonic amplification within 10%, its place
  within half a wavelength.
- **Effort.** 1 to 2 sessions, including finding the data in a usable form.
- **Compute.** About 60,000 cells, roughly 10 minutes per wave: slow tests, on GitHub.
- **To show.** "Focusing over a shaped floor, against laboratory data": the one external check
  a pool engineer will ask about first.

**Step 12. SWASH and FUNWAVE-TVD.** *Built 2026-12-15, basin A only. The peel speed and the height
at the break are within their bounds; where the wave breaks is not.*

*What was built*

`.github/workflows/bench.yml`, started from CI (`gh workflow run ci.yml -f bench=true --ref <branch>`),
builds SWASH 12.01 and FUNWAVE-TVD (commit `b4c322e`) from source on a GitHub Linux machine and sends
basin A's wave down all three models on the same grid and floor: 0.5 m cells, 170 by 60 m, the modules
firing together, 35 s. wavesim takes 3 minutes there, FUNWAVE-TVD 3 and SWASH 9.
`tools/bench_pool.py` writes each model's input from wavesim's run, turns its output back into a wavesim
run, and compares; `wavesim pool measure` then reads all three runs the same way, wavesim's own
included.

- **The same wave.** SWASH (two layers, its breaking switch on) takes the very discharge wavesim's
  modules push in, through its west boundary. FUNWAVE-TVD (fully nonlinear, breaking by eddy viscosity,
  its default) does not take a discharge: its own solitary wave starts whole 35 m from the wall
  (`INI_SOL`), with its clock set so its crest passes there when wavesim's does. Sending the wave in at
  the wall instead (`LEF_SOL`) sets only the surface there, not the water's speed, and made a wave of
  0.85 m for 1.2. On the flat floor, 50 m in, the crests are 1.233 m in wavesim, 1.164 m in FUNWAVE-TVD
  and 1.250 m in SWASH. The floors are the same to the millimetre.
- **Breaking at a front of 15°, in all three.** wavesim counts a row as breaking where its front first
  stands at 30°. On the reef's top its front stands at 40 to 44°, a bore one or two cells wide. SWASH's
  breaking spreads its front over several cells: it stays near 20° and never reaches 30°, and
  FUNWAVE-TVD's stands at 26 to 30°. So the benchmark measures all three at 15° (`pool measure
  --steep-deg 15`), decided before the run below and with the bounds unchanged; wavesim's own 30° point
  is reported beside it, 6 m further in. Pool runs keep 30°.

On the 80 rows of the reef's arm from 15 m past its point to 5 m from the wall:

| | wavesim | FUNWAVE-TVD | SWASH |
|---|---|---|---|
| Crest on the flat, 50 m in | 1.233 m | 1.164 m | 1.250 m |
| Peel speed (median) | 8.54 m/s | 8.62 m/s (+1.0%) | 8.59 m/s (+0.6%) |
| Height at the break (median) | 1.246 m | 1.195 m (−4.1%) | 1.132 m (−9.2%) |
| Where it breaks, against wavesim (median, every row) | | 3.0 m further out (2.5 to 3.5) | 1.5 m further in (0.5 to 2.5) |
| Depth at the break (median) | 0.73 m | 1.03 m | 0.59 m |
| When it breaks, against wavesim (median) | | 0.10 s sooner | 0.06 s later |

The bounds, set before the runs: every row's break point within 2 m, the median peel speed and height at
the break within 10%. Against both models the peel speed and the height pass, and the break point
fails: on every row against FUNWAVE-TVD, and on 4 rows of 80 against SWASH, each 2.5 m, one cell past
the bound.

- **Why the break points differ.** All three fronts are measured from frames 0.05 s apart, over the
  same two cells. On the flat floor FUNWAVE-TVD's and SWASH's fronts are at 6.0 and 6.1°, near the
  6.25° of an exact solitary wave of 1.2 m in 4 m; wavesim's is gentler, at 5.5°. Up the reef's slope
  FUNWAVE-TVD's and SWASH's stay together down to about 1.8 m of water; below that FUNWAVE-TVD's
  steepens faster, and at 1.0 m it is at 15.1° against SWASH's 13.6° and wavesim's 12.2°. There the
  front's slope rises by only 1 to 2° per metre, so a front 10% steeper reaches 15° metres sooner.
- **A 15° front is not breaking in every model.** FUNWAVE-TVD starts breaking a cell where the surface
  rises faster than 0.65 `√(g h)`. Read from its frames, that happens about 5 m past its 15° point, at
  0.53 to 0.57 m of water and a front of about 22°: within 1 m of SWASH's 15° points, and 1.5 to 2.5 m
  past wavesim's (three rows checked). SWASH's own breaking switches on near 1.0 m of water and holds
  its front back, from 13.6 to 12.0°, before it steepens again. So wavesim landing near SWASH at 15° is
  partly chance: its front is gentler all the way, and SWASH's breaking slows SWASH's.
- **What it means for pools.** How fast a wave peels along the reef and how high it is where it breaks
  agree across the three models to 1% and 10%. Where along a row it breaks they place within 4.5 m of
  one another, wavesim between the other two: a break line known to about ±3 m, not 2.
- **On the way.** FUNWAVE-TVD needs OpenMPI here: with MPICH each of its four processes ran the whole
  pool alone. Our input first said it broke by switching to shallow water where the surface stands 0.8
  of the depth (`SWE_ETA_DEP`); a run with that moved to 1.5 came out the same to 0.01 mm, which is how
  it showed that FUNWAVE-TVD's eddy-viscosity breaking, on unless the input turns it off, ignores that
  switch. The input now says `VISCOSITY_BREAKING = T` itself.
- **Left out.** Whalin's shoal in the two models, which the plan had here too; basin A's modules fired
  in turn (the tool refuses a delay, which SWASH's single west boundary cannot take); and the tube,
  which none of the three resolve.

*The plan, as it was written*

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

**Step 14. A preprint and a public page.** *Put off (2026-12-16) until there is more to show: first
the wave has to look like one.*

- **What changes.** A preprint (EarthArXiv): surf-quality metrics from a depth-averaged model
  and a boundary-element slice, checked against Surf Ranch lidar (V1), Whalin's shoal and the
  known answers, with basin A as the worked example. The public page: basin A playable, its
  numbers, the beginner and advanced waves, the slices, and the benchmark table.
- **Effort.** 2 to 3 sessions.
- **To show.** The link and the preprint, for direct outreach.

## Order and size

| # | Step | Phase | Sessions | Needs | Compute |
|---|---|---|---|---|---|
| 1 | Source line with a flux history: **built** | 1 | 2 | nothing | quiet |
| 2 | Segments, stagger: **built** (2b, moving source, is not) | 1 | 2 (+1) | 1 | quiet; 2D tests on GitHub |
| 3 | Energy, arrival time, front steepness: **built** | 2 | 1 | nothing | quiet |
| 4 | Break rule and metrics module: **built** | 2 | 3 | 3 | quiet; two slices |
| 5 | The peel against Basilisk and the exact answer: **built** | 2 | 1 | 3, 4 | slow tests on GitHub |
| 6 | Moving paddle in waveslice | 1 | 2 | nothing | short; long tests on GitHub |
| 7a | Ocean code into its own folder: **built** | 2 | 1 | nothing | quiet; three short runs |
| 7 | `wavesim pool` and basin A: **built** | 2 | 2–3 | 2, 4, 5, 7a | guarded runs of a few minutes |
| 8 | Whalin's shoal: **built** | 4 | 1–2 | 1 | slow tests on GitHub |
| 9 | Export and viewer pool mode: **built** | 2 | 2 | 7 | quiet |
| 10 | Slices along the wave's path: **built** | 2 | 2 | 7 | slices, about 1 hour per design |
| 11 | Optimiser: **built** (basin A's two designs ran; the firing alone does not make two waves) | 3 | 2 | 7 | 0.5 to 1.5 hours per sweep, on GitHub |
| 12 | SWASH and FUNWAVE-TVD: **built** (basin A; Whalin's shoal is not) | 4 | 3 | 7, 8 | GitHub only |
| 13 | River standing wave | 5 | 2 | nothing | quiet |
| 14 | Preprint and public page | 6 | 2–3 | 8, 9, 10 | none |

In order: 1, 2, 3, 4, 5, 7a, 7, then 8 and 9, then 10, 11, 12 and 14. Step 6
can go any time, and fits beside steps 1 to 5 in its own worktree, since it touches only `waveslice`. Step 13 waits
until there is a reason. Steps 1 to 5, 7a and 7 are about 12 to 13 sessions and give a pool
with numbers. Everything is about 26 to 28 sessions, 29 to 31 with 2b and 13. Steps 3 to 5 do not need
steps 1 and 2, so if the peel result matters more to show first, they can go first.

Points along the way where there is something to show:

- After step 1: wave-maker theory reproduced, a table. Good for interviews about wave-maker
  theory.
- After step 5: the same peel as an 11-hour 3D run, from a few minutes of wavesim.
- After step 7: basin A's numbers, locally.
- After steps 8 and 9: basin A playable in a browser (kept local for now, see decision 2 below).
- After step 10: tubes along a pool's break, beside the Surf Ranch measurements.
- After step 11: an optimiser that tunes a pool by running it; on basin A it showed that the reef, not
  the firing, sets the peel (the two waves wanted need the reef's angle to change too).
- After step 12: basin A in two published models, with the peel speed within 1% of both.
- After step 12, in the viewer: the slices' tube laid in 3D along basin A's break line, peeling as the
  pool run does, with the face ahead from the slices and drawn whitewater behind, and a camera low on
  the water ahead of it. Between the three slices the shape is blended, not computed. Basin A's wave
  is small for a barrel, though: a 1.2 m wave on a 0.5 m shelf gives a tube 0.74 m tall, too low for
  a surfer to stand in. A taller wave on a deeper reef (`pools/basin-a-big.json`, 2026-12-17: 2.2 m
  made in 6 m of water over a 0.92 m shelf) gives a tube 1.33 m tall and 2.2 m wide, tall enough for a
  crouched surfer, but on basin A's 55° reef peels at 10.5 to 10.7 m/s, past the 10 m/s counted as
  ridable. With the reef turned to 66° on a pool 270 m long it peels at 8.5 to 9.3 m/s, a ride of 132 m
  each way, with the same tube, 1.3 m tall and 2.5 to 2.7 m wide.
  Rendering polished the same day: white only on the lip's thrown edge, the lip's tip joined row to
  row, a smooth edge where the band meets the pool run, ripples, and a camera kept out of the water.
  The camera reworked after (2026-12-17): the one Tube shot stood on the face 10 m from the curl with
  a normal lens, so the unbroken wall filled the picture and orbiting swung through the wave. Three
  shots now (Channel, from beside the break with a long lens; Drone; Shoulder), placed by the wave's
  size, at ¼ speed, with zoom towards the pointer, double-click to pick what to turn round, W A S D
  to move, and a lens choice.
  Then a studio look, the default: the see-through water, the sun behind the wave and the sky's
  reflection had made the shape hard to read from most angles. After the CFD renders of surf
  (Alex Beloug's): the surface alone on black, glowing with height, the tube's inside dark, and a
  grid laid on it that follows each profile round the tube.
  Coloured by the water's speed (the slices' in the tube, estimated from height and depth
  elsewhere), with a glow on the brightest parts and drawn spray off the lip. What the viewer cannot
  give is a computed lip, spray and tube in 3D: for that, a 3D two-phase run of a stretch of the
  reef, too heavy for the laptop, on a rented machine. To talk over with Max.
  First, at no compute (2026-12-18): the 3D peel run of 2026-12-10 had kept its surface every
  0.2 s, and the viewer's **3D CFD** page now shows it ([viewer.md](../viewer.md)). A computed lip
  and tube, but at 20° on a 16 m strip the wave closes out; a run at basin A's angle would show
  a peeling barrel.
  The run at basin A big's angle is planned in [cfd-run.md](cfd-run.md) (2026-12-18): a case
  that can restart and run on many cores, a smoke test and a one-night preview on the laptop, then
  the full run on a rented machine if the preview is worth it. The smoke test and the preview ran
  the same day: the preview throws a barrel and peels.
- **A wave menu** (planned 2026-12-20, steps 1 to 5 done 2026-12-25, [wave-menu.md](wave-menu.md)): a mellow wave, a barrel, a
  heavy one and a wedge, each designed in basin A big's box with its own floor and wave height,
  mapped with slices over the wave's height, the last ramp's slope and the shelf's depth, then run
  as pools; the wedge tried first from the V's point and a firing that focuses the crest, and only
  then from a reef that bends.

## Honest limits of the whole approach

- **A depth-averaged model breaks a wave as a bore.** The break line, the peel and the heights
  up to the break are its strength. The lip is the slice's job, one section at a time, in 2D.
- **The inner surf zone is too tall** ([ocean/surf-zone.md](../ocean/surf-zone.md)). The pool metrics stop at
  the break line, and reset times read the whole pool, so the excess whitewater may make the
  reset time a little long. The slope-only switch of step 4 is a setting for where a pool wave
  first breaks, not a new try at the surf zone. That project stays closed.
- **The dispersive operator is for a flat bed.** The bed-slope terms left out are of order
  `slope × (kh)²`: about 4% on a 1 in 6 reef at `kh` 0.5. The trial's break points, up to 2.8 m
  early, include whatever that does.
- **Absorbers are sponges.** Real pools use beaches, porous edges and baffles. Reset time and
  waves per hour depend on them, so they come with a sensitivity, not as a single number.
- **Energy per wave is the water's.** Machine and electrical efficiency are outside the model,
  and any figure a park quotes includes them.
- **No 3D run has a surfable peel.** Both are at 20° on narrow strips between mirror walls. At the
  55° basin A uses, wavesim's peel rests on the exact straight-reef answer, which it meets (step 5), and
  the tube's loss to the peel is unknown.
- **Peel-angle thresholds for skill levels are conventions.** They come from field
  classifications of natural breaks (Hutt et al. 2001), not from pool data.
- **No commercial pool can be reproduced.** Their floors and wave-maker motions are not public.
  Basin A shows the method, not anyone's product.

## Decisions only Max can make

1. **Which wave-makers come first.** Modules along a line (paddle, plunger or air chamber, all
   as volume fluxes, steps 1 and 2) is the recommendation. A source moving along a track
   (step 2b) is cheap to add after.
2. **Where the public page lives.** GitHub Pages on the public wavesim repo, or an artifact
   page, and whether it goes up before or after step 10's tubes. *Decided 2026-12-15: basin A stays
   local for now (`wavesim export`, then the viewer from `npm run dev`). The page goes up once there
   is more to show, after step 10's tubes or step 11's two waves.*
3. **Compute for design sweeps.** GitHub Actions on demand is the recommendation (half an hour to
   an hour and a half per sweep). The laptop can do a short one, guarded; anything bigger is a
   rented machine.
4. **Adding `wavesim pool` to the heavy-compute hook**, which lives outside the repo
   (`~/.claude/hooks/heavy-compute-guard.py`).
5. **Whether to spend another 3D run**, and on what. [results.md](results.md) suggests a larger angle
   (about 11 hours for a 16 m strip). On the trial's evidence a 16 m strip would mislead again: it
   needs 32 m or more, about twice the time. Step 5 first, then decide.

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
  18, 183–204 (not used in the end).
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
- Whalin, R. W. (1972). Wave refraction theory in a convergence zone. *Proc. 12th Coastal Engineering
  Conference*, 451–470. doi:10.9753/icce.v12.139
- Wittenstein, C., Marks, V., Ricchiuto, M. & Ranocha, H. (2026). GPU-accelerated energy-conserving
  methods for the two-dimensional hyperbolized Serre–Green–Naghdi equations.
  [arXiv:2601.02540](https://arxiv.org/abs/2601.02540)
- Zijlema, M., Stelling, G. & Smit, P. (2011). SWASH: an operational public domain code for
  simulating wave fields and rapid variability in coastal waters. *Coastal Engineering* 58,
  992–1012. Boundary options from the SWASH user manual,
  [swash.sourceforge.io](https://swash.sourceforge.io/online_doc/swashuse/swashuse.html).
- Feddersen et al. (2023), Mead & Black (2001), Pick & Feddersen (2026): as in
  [results.md](results.md).
