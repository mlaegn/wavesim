# Wave pools: a made-up floor, one wave, its tube

December 2026. A pool's floor is designed, not surveyed, so a slice over it has none of the
doubt a real reef's lidar brings: what comes out is what that floor does to that wave. This is
the start of a pool section in wavesim: a floor built from straight ramps in `wavesim slice`,
the tube measured as for every slice (its box, area, leaning ellipse and Mead & Black's vortex
ratio), and two published numbers from real pools to aim at.

## The floor

```bash
cargo run --release -p wavesim -- slice pool --depth 4 --height 1.2 \
    --ramp 15:1.6 --ramp 6:0.5 --out out/pool/r15-1.6-r6-0.5
```

From the flat water the wave starts on (15 depths of it, as for every made-up slice), each
`--ramp run:depth` rises at 1 in `run` to `depth` metres, in order from offshore inwards, and a
flat shelf (`--shelf`, six offshore depths by default) runs from the last ramp to the wall.
`--ramp 10:0.96` under 8 m of water is exactly the `reef` case. A floor that cannot be (a ramp
that goes deeper, reaches the surface or is steeper than 45°) is refused with the reason.

Each slice uses one efficiency core and is guarded as every slice is: it refuses a run its first
steps say would take longer than `--max-minutes` (30 by default).

**One run covers every size.** The slice solver has gravity and nothing else: no friction, no
viscosity, no surface tension. Its results scale exactly by Froude's rule: a floor and a wave
twice as large give the same shape twice as large, a wave √2 times slower. So a run under 4 m of
water stands for the same floor under 3 m or 5 m, with every length scaled, and the vortex ratio
and the tube's area over the height squared do not change at all.

## What to aim at

- **The tube's area against the height.** Feddersen et al. (2023) measured the overturn's area
  with lidar on 22 waves at the Surf Ranch and found it between 0.20 and 0.42 of the height
  squared, smaller with an onshore wind and larger with an offshore one. Models of that wave
  without wind give 0.35 (Basilisk, Feddersen et al. 2024) and 0.38 (potential flow, Pick &
  Feddersen 2026). Here the height is the crest's above still water when the face stands
  vertical, as in [v1-breaking-wave.md](v1-breaking-wave.md).
- **The vortex ratio.** A wave-pool engineer posted a section through one of his company's
  waves, from a 3D VOF simulation: wave height 2.10 m, vortex ratio 2.04 (0.729 by 0.357 m
  half-axes, leaning 34°), "very high" in Mead & Black's (2001) classes. Its floor is not
  published, so it is a target for the shape, not a case to reproduce.

## First floors: one 1.2 m wave over 4 m of water

A solitary wave 1.2 m high (0.3 of the depth) over 4 m of water, onto three floors, each on one
efficiency core in 6 to 9 minutes (2026-12-03; the thermal state stayed nominal throughout):

| Floor (`--ramp`) | Face vertical in | Crest then | Lip thrown | Tube, tall × wide | Air | A/H² | Ellipse, long × short | Lean | Vortex ratio |
|---|---|---|---|---|---|---|---|---|---|
| `10:0.48`: 1 in 10 to 0.48 m | 0.48 m | 1.33 m | 4.6 m | 0.73 × 1.29 m | 0.53 m² | 0.30 | 1.27 × 0.55 m | −25° | 2.31, high |
| `6:0.48`: 1 in 6 to 0.48 m | 0.48 m | 1.23 m | 4.2 m | 0.70 × 1.02 m | 0.41 m² | 0.27 | 1.06 × 0.51 m | −32° | 2.09, very high |
| `15:1.6`, `6:0.5`: 1 in 15 to 1.6 m, then 1 in 6 to 0.5 m | 0.50 m | 1.34 m | 4.6 m | 0.75 × 1.22 m | 0.55 m² | 0.31 | 1.24 × 0.57 m | −26° | 2.17, very high |

Output in `out/pool/` (`r10-0.48`, `r6-0.48`, `r15-1.6-r6-0.5`). A is the tube's area and H the
crest's height above still water when the face stands vertical.

- **The scaling holds.** `10:0.48` under 4 m is the `reef` case under 8 m at half the size, and
  it gives half the reef's tube to the centimetre (reef: 1.45 × 2.58 m, 2.14 m², vortex ratio
  2.31; a quarter of the area at half the length).
- **All three land inside the Surf Ranch's measured range.** A/H² of 0.27 to 0.31 against the
  0.20 to 0.42 lidar measured there, and a little under the 0.35 and 0.38 of the windless models
  of that wave. The floors are not the Surf Ranch's, so this says the slice makes a pool-sized
  tube of the right size, not that it reproduces that pool.
- **A steeper last ramp makes a rounder tube.** From 1 in 10 to 1 in 6 the vortex ratio falls
  from 2.31 to 2.09, from high to very high, near the post's 2.04, while the tube gets a little
  smaller (0.41 against 0.53 m²) and the lip is thrown less far. Putting the steep part only at
  the top (1 in 15, then 1 in 6) lands in between, 2.17, with the tall, wide tube of the gentler
  floor. On the plane beaches the ratio moved by up to 0.48 with the hand-off or the node
  spacing ([pipeline.md](pipeline.md)), so the two single-ramp floors were run again with
  nodes 0.14 m apart instead of 0.2 m (13.9 and 24.7 minutes, one efficiency core, the 1 in 10
  floor with `--max-minutes 45`):

  | Floor | Nodes | Tube, tall × wide | Air | Vortex ratio |
  |---|---|---|---|---|
  | `6:0.48` | 0.2 m | 0.70 × 1.02 m | 0.41 m² | 2.09 |
  | `6:0.48` | 0.14 m | 0.71 × 1.01 m | 0.41 m² | 2.09 |
  | `10:0.48` | 0.2 m | 0.73 × 1.29 m | 0.53 m² | 2.31 |
  | `10:0.48` | 0.14 m | 0.72 × 1.31 m | 0.54 m² | 2.38 |

  The 1 in 6 floor does not move at all; the 1 in 10 moves by 0.07, away from it. So the
  steeper ramp's rounder tube is real at this resolution: 2.09 against 2.38, very high against
  high.
- **Every tube leans the same way**, its long axis falling towards the shore at 25 to 32°, as in
  the post (34°).

## The 1 in 6 floor with air: Basilisk 2D

The slice is frictionless potential flow. Basilisk, which passed against it on V1
([v1-breaking-wave.md](v1-breaking-wave.md)), adds the air, viscosity and surface tension. It ran
the 1 in 6 floor at V1's size and on V1's grid: water 8 m deep, a 2.4 m wave, a ramp of 1 in 6
to 0.96 m (`6:0.48` under 4 m, twice the size), 0.063 m cells along the surface
(`cases/v1-basilisk/pool.c`, 2026-12-06, 6.5 minutes on one core, the thermal state nominal
throughout). The slice is the 0.14 m run above, scaled by Froude's rule to the same size:

| | waveslice, scaled ×2 | Basilisk, 0.063 m | Difference |
|---|---|---|---|
| Face vertical | 10.56 s, 173.3 m | 10.68 s, 174.3 m | +0.12 s, +1.0 m |
| Crest then | 2.46 m | 2.41 m | −2% |
| Lip lands | 11.45 s | 11.43 s | −0.02 s |
| Lip thrown | 8.2 m | 6.9 m | −16% |
| Tube, tall × wide | 1.43 × 2.01 m | 1.26 × 1.84 m | −12%, −9% |
| Air | 1.65 m² | 1.21 m² | −27% |
| A/H² | 0.27 | 0.21 | |
| Ellipse, long × short | 2.13 × 1.02 m | 1.86 × 0.85 m | |
| Lean | −32° | −33° | |
| **Vortex ratio** | **2.09, very high** | **2.19, very high** | +0.10 |

- **The shape holds.** With air, the tube is a little longer for its width, 2.19 against 2.09,
  still "very high" in Mead & Black's classes, though only just (the class ends at 2.2). It
  leans the same way to within a degree. The wave breaks at the same place and time, to a metre
  and a tenth of a second.
- **The tube is smaller, more so than on V1.** Basilisk's air pocket is 27% smaller than the
  slice's (19% on V1's plane slope), its lip thrown 16% shorter: the same thinner, shorter lip
  that V1 showed, and V1's test (tube within 20%) would not pass here. A/H² of 0.21 is at the
  bottom of the 0.20 to 0.42 measured at the Surf Ranch, where the slice's 0.27 sat inside.
- **Basilisk's tube is a little longer both times.** On V1's plane slope too: 2.25 against the
  slice's 2.19, measured the same way. So the air adds 0.06 to 0.10 to the slice's ratio,
  on two waves.
- **One pool floor only.** Whether the 1 in 10 floor's longer tube (2.38 in the slice) stays
  longer than the 1 in 6's with air is not run.

Output in `out/basilisk-pool-6to0.96-L12/` (`measure.json`, `compare.png`).

## What it leaves out

- **The wave-maker.** A pool sends one wave from a moving foil or pressure source. The slice
  starts from a solitary wave on flat water, the usual stand-in for a single wave. How the real
  wave-maker shapes the wave before it reaches the reef is not modelled.
- **The peel.** A slice is one line across the floor. A pool's wave peels along the reef because
  the depth lines lie at an angle to the crest. The 3D test in [3d-box.md](3d-box.md) (20° on a
  1 in 15 slope) found the peel makes the tube about 9% smaller, on one case.
- **Life after landing and wind.** The slice is frictionless potential flow and stops when the
  lip lands. Basilisk adds the air (above, for one floor) and can go past landing; neither has
  wind here.

## Next steps

1. The 1 in 10 floor in Basilisk 2D too (`run.sh 12 2700 --pool 9.5 13 10:0.96`, about
   7 minutes), to see whether the steeper ramp's rounder tube holds with air.
2. The 1 in 6 floor in 3D with the depth lines at an angle, from `cases/v1-basilisk/v1-peel.c`:
   coarse cells (0.25 m) take a few hours on one core, which is within the laptop's rules.
   Finer 3D (0.126 m, about 40 core-hours) is a rented machine's job, or the laptop's
   efficiency cores overnight only if Max allows more than one core.

## Reproducing it

```bash
cargo run --release -p wavesim -- slice pool --depth 4 --height 1.2 --ramp 6:0.48 \
    --finest 0.14 --out out/pool/r6-0.48-f0.14
cases/v1-basilisk/run.sh 12 2700 --pool 9.5 13 6:0.96     # Basilisk 2D (Docker, one core)
cd cases/v1-steep && uv run -q --python 3.12 --with numpy --with matplotlib --with contourpy \
    python measure.py ../../out/basilisk-pool-6to0.96-L12 \
    --slice ../../out/pool/r6-0.48-f0.14 --slice-scale 2
```

## References

- Feddersen, F., Fincham, A. M., Brodie, K. L., Young, A. P., Spydell, M. S., Grimes, D. J.,
  Pieszka, M. & Hanson, K. (2023). Cross-shore wind-induced changes to field-scale overturning
  wave shape. *J. Fluid Mech.* 958, A4.
- Feddersen, F., Hanson, K., Mostert, W. & Fincham, A. (2024). Modelling wind-induced changes to
  overturning wave shape. *J. Fluid Mech.* 1000, A48.
- Pick & Feddersen (2026). Scaling the shape of shoaling and overturning solitary waves.
  *J. Fluid Mech.* 1040, A8.
- Mead, S. & Black, K. (2001). Predicting the breaking intensity of surfing waves. *J. Coastal
  Research* SI 29, 51–65 (classes as quoted; the paper itself not checked).
