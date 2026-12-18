# Numerics and verification

The equations wavesim's main model solves, the scheme it solves them with, and the tests that pin its behaviour to known answers. What the model cannot do, and the slice solver's numerical aids, are in [limitations.md](limitations.md).

- [The solver at a glance](#the-solver-at-a-glance)
- [Numerics](#numerics)
- [Verification](#verification)

## The solver at a glance

```mermaid
graph TD
    GT[Remote GeoTIFF<br/>NOAA CUDEM] --> T[tools/fetch_spot.py<br/>crop, rotate, resample]
    T --> BF[Bed file<br/>JSON + f32]
    BF --> IO[waveio]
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
| Breaking | Shocks captured by the Riemann solver, with the dispersive terms and the fifth-order reconstruction faded out by `φ` where the wave is steep or tall for its depth; a cell reads as breaking at a surface angle of 30°, the onset criterion of the hybrid models this follows | The shock dissipates the wave, so there is no separate breaking closure; checked against Ting & Kirby's laboratory beach (see [Verification](#verification)) |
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
| Wave-maker driven by a paddle's stroke | A piston's waves are `kh` times its stroke high within 1% at `kh` 0.3 to 0.7 (measured 0.5% at worst; Biésel's full theory is within 0.5% too); the volume pushed into a closed basin is the stroke's to 1e-8; an 8 s push arrives 40 m away as linear theory says within 2% of its peak (measured 1.1%); a solitary wave 0.2 of the depth tall keeps its crest within 3% and trails a tail under 6% after 30 depths (measured 0.9% and 3.5%); a stroke too abrupt for the depth is refused ([docs/pool/plan.md](pool/plan.md), step 1) |
| A row of wave-maker modules | Fired together they are one source to 1e-12; fired in turn for 30° they send the wave at 30.1° (bound 0.5°) and as high as theory says within 1%; modules wider than `L / (1 + sin θ)` send a second wave, at the angle theory says within 2° (measured 0.9°), and narrower ones do not; on a beach the wave turns as Snell's law says; a wave 0.29 of the total depth tall does not break where it is made ([docs/pool/plan.md](pool/plan.md), step 2) |
| A wave's energy and arrival | The exact solitary wave's energy within 0.5%, kept within 0.5% over 20 s (measured 0.01%); a linear wave has `ρ g H² / 8` per square metre; arrival times give a solitary wave's speed within 1% ([docs/pool/plan.md](pool/plan.md), step 3) |
| Where a pool's wave breaks and how it peels | On seven pool floors, two of them predicted before they were sliced, the break is 1.0 to 2.8 m and 0.3 to 0.6 s before the slice's (bound 3.5 m and 0.7 s, never late); on a made-up reef turned 20 to 55° the peel speed is `c / sin θ` within 1%, and a ride ends on the row where the wave closes out ([docs/pool/plan.md](pool/plan.md), step 4) |
| A pool wave's peel | On the strips of two 3D Basilisk runs, walls included, the break line is within 2° and its speed within 10% (measured 1.5° and 6%); over the middle of a long reef turned 20° or 55° they are within 1.5° and 5% of the exact answer (at 55°, pool size: 0.2° and 1%) ([docs/pool/plan.md](pool/plan.md), step 5) |
| A section along a pool wave's path | Square on to a straight reef the path is the row within 0.1° and the floor the made-up 1 in 6 floor to the centimetre, the water under the crest as fast as a solitary wave's within 5% (measured 0.3%), and its slice breaks as the made-up floor's: within 0.14 m and 0.07 s, crest +2.8%, lip −2.1%, tube −6.6% (bounds 2 m, 0.2 s, 5%, 15%, 20%); on a 48 m strip with its reef turned 20° the path turns to −6.30° against Snell's −6.60° (bound 2°) ([docs/pool/plan.md](pool/plan.md), step 10) |
| A pool design by optimiser | Nelder–Mead finds Rosenbrock's minimum within 1e-6 in 250 evaluations (bound 500); on a stand-in that peels at `c / sin θ` it finds the reef's angle for 9 m/s within 0.01° in 22 runs, and of the waves high enough it keeps the lowest within 1%; on the pool run itself it ends where the run peels at 9.03 m/s, at 49.1°, where `c / sin θ` says 52.5°: the model peels about 6% slower than the formula (a slow test, bound 2% on the peel; the first bound, 2° on the formula's angle, failed for that reason) ([docs/pool/plan.md](pool/plan.md), step 11) |
| Big swell in deep water | A 2.5 m, 14 s swell in 8 m keeps at least 90% of its energy over 400 m (measured 95%); shallow water keeps 14% |
| Shoaling and breaking on a 1:30 beach | Shoaling from 6 to 3.5 m of x1.15 matches Green's law (x1.14); the tallest wave has `H/h` 0.81 at 2.8 m depth (textbook 0.55 to 1.2; Goda about 0.9); the surf zone stays depth-limited, its height falling steadily with the depth (`H/h` up to 1.01 in 1 to 2.5 m, where saturated surf zones sit at 0.5 to 0.65: too tall, see the surf-zone row below) |
| Breaking against a laboratory beach | Ting & Kirby's (1994) spilling (0.125 m, 2 s) and plunging (0.128 m, 5 s) breakers on a 1:35 slope, made by a relaxation zone pulling towards a cnoidal wave tuned to the measured incident height: the wave is tallest within 0.5 m of where the laboratory saw it break, a bound set before the first run (measured 0.26 m late and 0.31 m early on 5 cm cells, depth at breaking within 1 cm; within 0.4 m on 10 and 2.5 cm cells too, when the incident wave was still tuned on the envelope). Where the switch first reads breaking moves with the cell size and is reported, not tested |
| A pool wave in two other models | Basin A in SWASH and FUNWAVE-TVD on the same grid and floor, all three measured at a front of 15°: the median peel speed within 10% of both (measured +0.6% and +1.0%) and the height at the break within 10% (−9.2% and −4.1%); every row's break point within 2 m fails, at 1.5 m (median) and 2.5 m (worst) from SWASH and 3.0 and 3.5 m from FUNWAVE-TVD, wavesim between the two, because the models steepen a shoaling front at different rates. On GitHub (`bench.yml`); see [docs/pool/plan.md](pool/plan.md), step 12 |
| Focusing by a shaped floor, against a laboratory tank | Whalin's (1971) waves over a floor of half-circular depth lines. At 2 s the first harmonic's peak is within 10% of the measured one (measured 3% high); at 3 s it is 16% high, outside that bound, as another solver of the same equations has it, and is held to 20% of the tank and 5% of that solver (measured 3%); see [docs/pool/plan.md](pool/plan.md), step 8 |
| Surf zone against a laboratory beach | Ting & Kirby's spilling breaker, measured height across the surf zone: inner surf zone (0.17 to 0.05 m deep) within 15% of the laboratory's by the median, no station off by more than 30%, bounds set before the first run. By default the model is 1.66 times as tall (`H/d` near 1.0 against 0.6); following breaking fronts (`Breaking::viscosity`, off by default because it breaks the plunging breaker 0.86 m early) gives 1.04, worst station 11%, and the test runs with it. See [docs/dispersion.md](dispersion.md) |
| Cnoidal waves | Height, zero mean and period exact; wavelength within 2% of the reported 3.85 m (3.785 m); the long-wave limit for a small wave |
| Dispersive solves | Converge every time, in under 20 iterations on average |
| Thin film at a run-up | A white-box test: changing a 1 mm film's speed from 1 to 1000 m/s changes nothing about its neighbours, and the test fails if the masking is removed |
| Blow-ups | Water that is no longer a number stops a run at once, with the cell's place, depth and speed, instead of dropping out of the time step (an all-NaN sea used to read as "no water in the domain"); a step averaging a fifth of the still sea's over 1000 steps stops it too, as the thin-film runaway in [docs/dispersion.md](dispersion.md) would have. Checked on made-up states, not on a real blow-up |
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
| Viewer data layer | 86 tests: header and file validation, frame offsets, cubic interpolation (follows a wave with under 2% error where a straight line errs by 10%; never puts water below the bed), runs that start after zero, the side margins, the breaker colour scale, slice files and their speed colours, a slice placed in its pool and laid along the break line (cut to a window that follows its crest to the break, eased into the pool run at its ends and as it starts, at each row's own moment, whitewater after it, a lip's tip pinned to the same point of every row and white only there, the shade inside the tube, blended between two slices, the break line smoothed where it steps by a cell, the water over the tube, where each camera shot stands for a big wave and a small one, the drawn spray), a 3D CFD run's surface (its description, frames of the wrong size or pointing past their corners, the water's speed at each corner, its floor turned to the depth lines and stopping where the run says, the mirror copies meeting at their walls), and reading the exact bytes the Rust writer produces |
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

**The dispersive tests fix their bounds before running.** Where there is an exact answer (the dispersion relation, the solitary wave) the test compares against it; for breaking there is none, so the bounds are the textbook range for the quantity. Two of them were revised after a first run, and each says why in its comment: the surf-zone check originally looked as shallow as 0.3 m, which is the swash, where a bore's height exceeds the still depth by definition; and the wave-maker test originally compared crest-to-trough height, which is not conserved for a wave in the Ursell regime (see [docs/dispersion.md](dispersion.md)).

**Two shoaling tests run in the linear regime.** Green's law and the wave-action law are linear results. At 3 cm in about 2 m of water, nonlinear steepening of shallow-water waves already drains a few percent of the first harmonic over 160 m, so those two tests use 5 mm waves. The beaches are long enough that the measurement points sit well away from the sponge, whose small reflection otherwise ripples the amplitude by a few percent.

`cargo test` takes about 15 seconds and skips the tests marked slow, which run whole simulations; `scripts/slow-tests.sh` runs everything, on the efficiency cores. The test profile is optimised (`[profile.test] opt-level = 3`).
