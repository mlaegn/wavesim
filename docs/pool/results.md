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
  vertical, as in [v1-breaking-wave.md](../v1-breaking-wave.md).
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
  spacing ([ocean/pipeline.md](../ocean/pipeline.md)), so the two single-ramp floors were run again with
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

## The two single-ramp floors with air: Basilisk 2D

The slice is frictionless potential flow. Basilisk, which passed against it on V1
([v1-breaking-wave.md](../v1-breaking-wave.md)), adds the air, viscosity and surface tension. It ran
the 1 in 6 and 1 in 10 floors at V1's size and on V1's grid: water 8 m deep, a 2.4 m wave, a
ramp to 0.96 m (`6:0.48` and `10:0.48` under 4 m, twice the size), 0.063 m cells along the
surface (`cases/v1-basilisk/pool.c`, 2026-12-06, 6.5 and 10.5 minutes on one core, the thermal
state nominal throughout). The slices are the 0.14 m runs above, scaled by Froude's rule to the
same size:

| | 1 in 6: waveslice ×2 | 1 in 6: Basilisk | 1 in 10: waveslice ×2 | 1 in 10: Basilisk |
|---|---|---|---|---|
| Face vertical | 10.56 s, 173.3 m | 10.68 s, 174.3 m | 13.05 s, 195.8 m | 13.15 s, 196.7 m |
| Crest then | 2.46 m | 2.41 m | 2.66 m | 2.65 m |
| Lip lands | 11.45 s | 11.43 s | 13.97 s | 13.95 s |
| Lip thrown | 8.2 m | 6.9 m | 9.1 m | 8.0 m |
| Tube, tall × wide | 1.43 × 2.01 m | 1.26 × 1.84 m | 1.44 × 2.62 m | 1.32 × 2.33 m |
| Air | 1.65 m² | 1.21 m² (−27%) | 2.16 m² | 1.67 m² (−23%) |
| A/H² | 0.27 | 0.21 | 0.31 | 0.24 |
| Ellipse, long × short | 2.13 × 1.02 m | 1.86 × 0.85 m | 2.60 × 1.09 m | 2.32 × 0.95 m |
| Lean | −32° | −33° | −24° | −26° |
| **Vortex ratio** | **2.09, very high** | **2.19, very high** | **2.38, high** | **2.45, high** |

- **The steeper ramp's rounder tube holds with air.** 2.19 against 2.45 in Basilisk, 2.09
  against 2.38 in the slice: a gap of 0.26 against 0.29, each floor in the same Mead & Black
  class in both models, the 1 in 6 only just (the "very high" class ends at 2.2, and at finer
  cells, below, it is 2.23: on the line). The tubes lean
  the same way to within 2°, and the waves break at the same place and time, to a metre and a
  tenth of a second.
- **Air makes the tube a little longer for its width.** By 0.10 on the 1 in 6 floor, 0.07 on the
  1 in 10 and 0.06 on V1's plane slope (2.25 against the slice's 2.19, measured the same way).
- **Air makes the tube smaller.** 27% and 23% less air than in the slice (19% on V1), the lip
  thrown 12 to 16% shorter: the thinner, shorter lip V1 showed. V1's test (tube within 20%) would
  not pass on either floor. A/H² of 0.21 and 0.24 sits in the lower part of the 0.20 to 0.42
  measured at the Surf Ranch, where the slice's 0.27 and 0.31 sat in the middle.

Output in `out/basilisk-pool-6to0.96-L12/` and `out/basilisk-pool-10to0.96-L12/`
(`measure.json`, `compare.png`).

### How fine the cells must be for the vortex ratio

The 1 in 6 floor again, at four cell sizes (2026-12-06, one core each, 1.5, 2.5, 6.5 and
38.5 minutes, the thermal state nominal throughout; `run.sh 10`, `11`, `12` and `13`):

| Cells along the surface | Face vertical | Crest then | Tube, tall × wide | Air | A/H² | Ellipse, long × short | Lean | Vortex ratio |
|---|---|---|---|---|---|---|---|---|
| 0.252 m | 10.90 s, 175.9 m | 2.33 m | 1.00 × 2.11 m | 0.99 m² | 0.18 | 2.05 × 0.65 m | −24° | 3.16 |
| 0.126 m | 10.72 s, 174.6 m | 2.38 m | 1.24 × 1.97 m | 1.15 m² | 0.20 | 2.01 × 0.77 m | −31° | 2.61 |
| 0.063 m | 10.68 s, 174.3 m | 2.41 m | 1.26 × 1.84 m | 1.21 m² | 0.21 | 1.86 × 0.85 m | −33° | 2.19 |
| 0.031 m | 10.68 s, 174.3 m | 2.40 m | 1.26 × 1.72 m | 1.22 m² | 0.21 | 1.88 × 0.84 m | −32° | 2.23 |
| waveslice, scaled ×2 | 10.56 s, 173.3 m | 2.46 m | 1.43 × 2.01 m | 1.65 m² | 0.27 | 2.13 × 1.02 m | −32° | 2.09 |

- **At 0.063 m the vortex ratio has converged.** Halving the cells again moves it by 0.04 and
  the air by 1%, and the ellipse's axes and lean by less than they move between floors. So the
  result above stands: with air, 2.2 against the slice's 2.1 on this floor.
- **Coarser cells get the ratio badly wrong while the area is nearly right.** At 0.126 m the
  area is 6% short but the ratio is 2.61; at 0.252 m, 3.16. The ellipse's short axis is the
  one that suffers: it needs about 13 cells across (0.85 m at 0.063 m), and at 0.252 m it has 3,
  so the tube comes out a flat sliver. V1's tube, twice this size, was measured at 0.252 m in
  3D; this one cannot be.
- **The 1 in 10 floor was run at 0.063 m only.** Its tube is a little larger, so it should be
  converged there too, but that is not checked.

Output in `out/basilisk-pool-6to0.96-L10/` to `-L13/`.

## Aiming at the post's 2.04

2026-12-09. The same 1.2 m wave over 4 m (2.4 m over 8 m in Basilisk, at 0.063 m cells unless
said), on floors steeper or shallower than the 1 in 6 to 0.48 m above, one at a time on one
core, the thermal state nominal throughout. Lengths at the slice's size (4 m of water); the
Basilisk runs halved to match.

| Floor (`--ramp`, under 4 m) | Slice | Basilisk, 0.063 m | 0.031 m | 0.016 m |
|---|---|---|---|---|
| `10:0.48`, 1 in 10 to 0.48 m (above) | 2.38 | 2.45 | — | — |
| `6:0.48`, 1 in 6 to 0.48 m (above) | 2.09 | 2.19 | 2.23 | — |
| `4:0.48`, 1 in 4 to 0.48 m | **2.04** | 2.28 | — | — |
| `3:0.48`, 1 in 3 to 0.48 m | stopped early (below) | — | — | — |
| `6:0.36`, 1 in 6 to 0.36 m | **2.00** | **2.06** | 2.16 | 2.14 |

The 1 in 6 floor to 0.36 m, the closest with air:

| | Slice | Basilisk, 0.063 m | 0.031 m | 0.016 m |
|---|---|---|---|---|
| Face vertical, crest then | 7.33 s, 1.31 m | 7.50 s, 1.27 m | 7.47 s, 1.27 m | 7.46 s, 1.28 m |
| Lip lands, thrown | 7.95 s, 3.75 m | 7.88 s, 2.39 m | 7.86 s, 2.42 m | 7.87 s, 2.51 m |
| Tube, tall × wide | 0.59 × 0.94 m | 0.54 × 0.79 m | 0.52 × 0.79 m | 0.51 × 0.77 m |
| Air, A/H² | 0.35 m², 0.20 | 0.24 m², 0.15 | 0.24 m², 0.15 | 0.24 m², 0.15 |
| Ellipse, long × short | 0.95 × 0.48 m | 0.81 × 0.39 m | 0.82 × 0.38 m | 0.81 × 0.38 m |
| Lean | −26° | −29° | −29° | −28° |
| Vortex ratio | 2.00 | 2.06 | 2.16 | 2.14 |

- **In the slice, 2.04 is easy to reach**, two ways: a steeper ramp (1 in 4, exactly 2.04) or
  a shallower shelf (1 in 6 to 0.36 m, 2.00).
- **With air, the steeper ramp does not help.** 1 in 4 gives 2.28 in Basilisk, longer than
  1 in 6's 2.19: air adds 0.24 to the slice's ratio there, against 0.10 on 1 in 6 and 0.07 on
  1 in 10. So the slice is not a reliable guide to air past about 1 in 6.
- **The shallower shelf is the closest with air, and settles at about 2.15, not 2.04.** 2.06
  at 0.063 m, 2.16 at 0.031 m, 2.14 at 0.016 m (2 h 16 min on one core), while the tube's area
  moved by less than 1% at each halving. This tube is 0.38 m across at the slice's size, 12 cells
  at 0.063 m, so the coarsest run is too coarse; from 0.031 m on the ratio moves by 0.02, the
  last halving's other numbers by a few per cent at most. Against the 1 in 6 to 0.48 m floor at
  0.031 m, 2.16 against 2.23: rounder, but by 0.07.
- **The shape is the post's.** Scaled to its 2.10 m wave, this floor's tube at 0.031 m is an
  ellipse 1.44 × 0.67 m leaning 29° (1.43 × 0.67 m leaning 28° at 0.016 m), the post's
  1.46 × 0.71 m leaning 34°. The ratio differs by 0.10, the size by a few per cent.
- **The 1 in 3 slice stopped early**, at a false landing: the underside of the jet touched the
  face for a moment and closed a sliver of 0.02 m², while the real tube, about 0.9 m wide, was
  still open. Its 3.02 is that sliver's.

So the floors tried here give 2.0 to 2.04 in the slice and about 2.15 to 2.2 with air at
converged cells. How much of the gap to the post's 2.04 is when and how the ratio is taken is
the next section. Mead & Black's classes put all of it within "very high" or on its edge.

Output in `out/pool/r4-0.48`, `r3-0.48`, `r6-0.36` and `out/basilisk-pool-4to0.96-L12`,
`basilisk-pool-6to0.72-L12`, `-L13` and `-L14`.

## When the ratio is taken

2026-12-09. Every ratio above is taken at landing, the first frame in which the lip has closed
off a pocket of air. That is this repo's choice, not a standard one. Longuet-Higgins (1982)
proposed the ratio, Mead & Black (2001) used it, and field studies since (Robertson et al.
2014) take it from a photo of the tube at whatever moment the photo caught. A curve goes
through four points of the outline: where the jet meets the water ahead, the turn-over point at
the top inside, and the two widest points. The length runs from the first to the second, and
the width is the widest span across. Mead & Black worked from published photos of real breaks.
The post gives half-axes, so it fitted an ellipse, but it says neither how nor when.

- **How it is measured does not matter here.** On the same outlines, the longest chord over
  the widest span across it, and a least-squares ellipse through the outline, give ratios
  within 0.03 of the second-moments ellipse on every Basilisk run (1 in 6 to 0.36 m at
  0.016 m: 2.14, 2.15 and 2.17). These tubes are close to ellipses.
- **When it is measured does.** `measure.py` now follows the tube for 0.3 s after landing
  (0.21 s at the slice's size). In 2D the air stays trapped, its area holding within 2%, and
  the pocket turns and rounds off. On every run the ratio rises by 0.1 to 0.2, then falls by
  0.35 to 0.65, and on the pool floors the lean grows by 12° to 21°. The 1 in 6 floor to
  0.36 m at 0.016 m, times at the slice's size:

  | After landing | 0 | 0.035 s | 0.071 s | 0.106 s | 0.124 s | 0.141 s | 0.212 s |
  |---|---|---|---|---|---|---|---|
  | Vortex ratio | 2.14 | 2.19 | 2.25 | 2.15 | 2.02 | 1.85 | 1.61 |
  | Lean | −28° | −28° | −31° | −35° | −37° | −38° | −40° |

- **Against the post, the moment explains the ratio, but not the ratio and lean together.**
  The post's 2.04 lies on this path, 0.12 s after landing, but by then this tube leans 37°.
  At the post's 34° it is 2.19 (2.15 to 2.24 across the three cell sizes). Unless the post
  measures its lean from a different line, this tube's ratio is still about 0.15 higher (a
  longer, narrower tube) at the same lean.
- **Floors compare fairly at the same moment.** Each at its finest cells, at landing the order is the 0.36 m shelf
  (2.14), 1 in 6 to 0.48 m (2.23), 1 in 4 (2.28), 1 in 10 (2.45). At 0.21 s after landing it
  is 1.61, 1.91, 2.02 and 2.02: the same order, with the last two tied.
- **A 3D tube is open at its end**, and the air can leave along it. What the trapped pocket
  does after landing here is only a guide to a peeling tube.
- **The ratio is a weak measure anyway.** Robertson et al. measured 187 tubes at three breaks
  and found the ratio could not be predicted from the wave and the slope, and do not recommend
  it as a measure of breaking intensity. They cite Blenkinsopp & Chaplin (2008), who saw 1.46
  to 2.28 on a single 1 in 10 slope.

So the 0.1 between this floor and the post is smaller than the ratio's own swing over a fifth
of a second. Taking ratio and lean together leaves about 0.15, which the 3D peel, the
wave-maker or how the post measures could each explain. A 3D run could not settle that without
knowing the post's method. It is worth running for what the peel does to the tube (next
steps), not to chase 2.04.

Output in `after_landing` of each run's `measure.json`.

## The floor in 3D: the peel

2026-12-10. The 1 in 6 floor to 0.48 m (6:0.96 at Basilisk's size) in 3D, with its depth lines
turned 20° to the crest: `pool-peel.c`, a 16.125 m strip between mirror walls, the bed at
`floor(x - z·tan 20°)`. Run on one core of the laptop, which a full 3D run at 0.063 m (about
200 core-hours) could not be. Two savings make it fit:

- **Coarse cells until the break.** 0.252 m cells everywhere until t = 10 s, then 0.063 m, but
  only for x from 165 to 195 m, where the face goes vertical and the lip lands. Outside that
  box the cells stay at 0.252 m (`coarse:10:10:165:195`, through `adapt-box.h`, a copy of
  Basilisk's `adapt_wavelet` with a finest level that depends on x).
- **A 2D control with the same history.** The switch is not free: in 2D, the same coarse
  history gives a ratio of 2.25 at landing against 2.19 for 0.063 m cells all the way. So the 3D
  run is compared with the 2D run switched the same way (`--pool 9.5 13 coarse:10:10:165:195
  6:0.96`), not with the uniform one.

It took 10 h 53 min on one core: 49 min to reach the switch, then 10 h for 2.4 s of wave. It
peaked at 3.9 million cells and 4.5 GB of memory. The water held to 0.001%, and the heat stayed
nominal throughout. Each section at z = 1, 8.06 and 15.12 m is written as a 2D frame and read
by `measure.py` as a slice. At Basilisk's size (8 m deep; for the pool, halve lengths and
divide times by √2):

| | 2D, same switch | 3D, z = 1 m | z = 8.06 m | z = 15.12 m |
|---|---|---|---|---|
| Face vertical (s) | 10.70 | 10.82 | 11.00 | 11.18 |
| Face vertical at x (m) | 174.43 | 175.96 | 177.30 | 178.66 |
| Lip lands (s) | 11.45 | 11.57 | 11.75 | 11.90 |
| Lip thrown (m) | 6.76 | 6.86 | 6.90 | 6.64 |
| Tube area at landing (m²) | 1.23 | 1.12 | 1.07 | 0.99 |
| Ellipse at landing (m) | 1.90 × 0.84 | 1.80 × 0.81 | 1.78 × 0.79 | 1.71 × 0.76 |
| Lean at landing | −32° | −32° | −32° | −34° |
| Vortex ratio at landing | 2.25 | 2.22 | 2.26 | 2.24 |

- **It peels, faster than the depth lines alone give.** The face goes vertical 0.36 s later
  across the 14.1 m between the outer sections, and the lip lands 0.33 s later: about 40 m/s
  along the strip, 28 to 30 m/s at the pool's size. The break line lies at about 11° to the
  crest (2.7 m further along x over 14.1 m of z), not at the depth lines' 20°. *Reading:* the
  crest bends toward the depth lines before it breaks, and that halves the angle. A smaller
  peel angle means a faster peel, towards a close-out. Hutt, Black & Mead (2001) rank breaks by
  surfing skill from their peel angle; their limits were not checked here. For a surfable
  pool, the depth lines would need to be turned much further than 20°.
- **The tube is smaller, with the same shape.** At landing the area is 9%, 13% and 19% below
  the 2D tube's, shrinking along the peel. The V1 peel on the 1 in 15 slope found about 9%
  ([3d-box.md](../3d-box.md)). The ratio at landing is 2.22 to 2.26 against 2.25, and the lean
  is 32° to 34° against 32°. **The peel does not move the ratio at landing toward the post's
  2.04.**
- **After landing, the air moves along the tube.** In 2D the trapped area holds to 1%. In 3D it
  does not: in the first 0.3 s it grows by 25% at z = 1 m, holds near 1.05 m² at 8 m, and falls
  by 26% at 15 m before recovering a little. The ratio swings further than in 2D, and lean grows
  faster:

  | After landing (s) | 0 | 0.1 | 0.2 | 0.3 |
  |---|---|---|---|---|
  | 2D: ratio, lean | 2.25, −32° | 2.41, −35° | 2.12, −42° | 1.99, −46° |
  | z = 1 m | 2.22, −32° | 2.41, −36° | 1.94, −43° | 1.69, −43° |
  | z = 8.06 m | 2.26, −32° | 2.49, −36° | 2.03, −45° | 1.83, −52° |
  | z = 15.12 m | 2.24, −34° | 2.60, −39° | 2.37, −52° | 2.11, −72° |

  (0.1 s here is 0.071 s at the slice's size.) The 15 m section is about 1 m from the mirror
  wall, so its late frames may say more about the wall than the peel.
- **Against the post, as in 2D.** The sections at 1 and 8.06 m pass 2.04 about 0.2 s after
  landing, leaning 43° to 45° by then; the one at 15 m is still at 2.11 after 0.3 s, leaning
  72°. At the post's 34° the ratio is 2.24 to 2.44. Ratio and lean together leave the 3D tube
  0.2 to 0.4 above the post's at the same lean (longer and narrower, not rounder), so the peel does not explain the gap.
  The wave-maker, or how the post measured, still could.

Limits: one angle, one floor, one cell size (0.063 m; in 2D, halving it moved this floor's ratio
by 0.04), and a 16 m strip with mirror walls, a peak and a valley rather than a
reef that peels one way for a long stretch.

Output in `out/basilisk-pool-peel20-c10at10-6to0.96-L12/sec-*/measure.json`. Its surface, every 0.2 s, can be watched in 3D in the viewer's **3D CFD** page ([viewer.md](../viewer.md), "A wave computed in 3D").

## Basin A, along its break

Basin A ([pools/basin-a.json](../../pools/basin-a.json)) cut at three rows across the pool with
`wavesim slice --pool out/pool/basin-a --section <y>`: the pool's own wave, made by its modules,
along its own path over the reef ([plan.md](plan.md), step 10). Each is about half a minute of the
pool again on 4 threads, then 3.5 to 4.4 minutes on one efficiency core (2026-12-15; the thermal
state stayed nominal throughout).

| Row across the pool | 20 m | 35 m | 50 m |
|---|---|---|---|
| Break point in the run | (94.2, 20.2) m, 19.66 s | (115.8, 35.2) m, 22.70 s | (136.8, 50.2) m, 25.75 s |
| Peel there (the run's) | 36°, 8.6 m/s | 35°, 8.6 m/s | 37°, 8.2 m/s |
| Heading at the break | −18.7° | −19.2° | −14.5° |
| The ramp along the path | 1 in 7.4 | 1 in 7.4 | 1 in 7.8 |
| Crest handed over, in 4 m | 1.21 m (the run's 1.21) | 1.20 m (1.20) | 1.19 m (1.19) |
| Face vertical in | 0.50 m | 0.50 m | 0.50 m |
| Crest then | 1.26 m | 1.25 m | 1.27 m |
| Lip thrown | 4.53 m | 4.50 m | 4.49 m |
| Tube, tall × wide | 0.74 × 1.17 m | 0.74 × 1.15 m | 0.74 × 1.19 m |
| Air | 0.49 m² | 0.49 m² | 0.50 m² |
| A/H² | 0.31 | 0.31 | 0.31 |
| Ellipse, long × short | 1.19 × 0.54 m | 1.18 × 0.54 m | 1.19 × 0.55 m |
| Lean | −28° | −29° | −28° |
| Vortex ratio | 2.20, high | 2.17, very high | 2.18, very high |

Output in `out/slice-basin-a-y20`, `-y35` and `-y50`.

- **The same tube all along the arm.** The arm is one straight reef, and the wave reaching it is
  the same wave further along, so this is what it should give: the three agree to 2% in every
  measure. The arm's tube does not change with the distance from the point, from 15 m out.
- **Inside the Surf Ranch's measured range.** A/H² of 0.31 against the 0.20 to 0.42 lidar
  measured there, in its middle, and a little under the windless models' 0.35 and 0.38.
- **Between the made-up floors, as the slope along the path says.** The reef is 1 in 6 square to
  its depth lines, but the wave crosses it at an angle, so along its path the ramp is about
  1 in 7.4. The tube lies between the made-up 1 in 6 floor's (0.41 m², 2.09) and the 1 in 10's
  (0.53 m², 2.31).
- **What 3D would take off.** In Basilisk, air made the tube 23 to 27% smaller on these floors,
  and in 3D the peel took a further 9 to 19%. That peel was at about 11° to the crest. Basin A's
  break peels at 35° to 37°, more slowly along its crest, which should take off less, but that was
  not checked. With air and the 3D run's peel the tube would be 0.18 to 0.22 of the height squared, and
  0.24 with air alone: still inside the measured range, in its lower part.

## What it leaves out

- **The wave-maker.** A pool sends one wave from a moving foil or pressure source. The slice
  starts from a solitary wave on flat water, the usual stand-in for a single wave. How the real
  wave-maker shapes the wave before it reaches the reef is not modelled.
- **The peel, in a slice.** A slice is one line across the floor. A pool's wave peels along the
  reef because the depth lines lie at an angle to the crest. One 3D run (above, 20°) found the
  tube 9% to 19% smaller with the same ratio, and the break line at about half the depth lines'
  angle.
- **Life after landing and wind.** The slice is frictionless potential flow and stops when the
  lip lands. Basilisk adds the air and follows the tube for 0.3 s past landing (above), but in
  2D, where the air cannot leave along the tube. Neither has wind here.

## Next steps

1. **A larger angle.** At 20° the break runs at about 40 m/s (28 to 30 m/s at the pool's size),
   with the break line at about 11° to the crest. Before more runs, check Hutt, Black & Mead's
   peel-angle limits and pick an angle a surfer could ride. The same run costs about 11 hours
   on one core.
2. **The straight control in 3D** (`--pool-peel 0 ...`), to separate what 3D does from what the
   peel does. The 2D run with the same switch stands in for it here.

## Reproducing it

```bash
cargo run --release -p wavesim -- slice pool --depth 4 --height 1.2 --ramp 6:0.48 \
    --finest 0.14 --out out/pool/r6-0.48-f0.14
cases/v1-basilisk/run.sh 12 2700 --pool 9.5 13 6:0.96     # Basilisk 2D (Docker, one core)
cases/v1-basilisk/run.sh 12 2700 --pool 11.5 15.5 10:0.96 # the 1 in 10 floor breaks later
cases/v1-basilisk/run.sh 13 3600 --pool 10 12 6:0.72      # the 0.36 m shelf, 0.031 m cells
cases/v1-basilisk/run.sh 14 10800 --pool 10 12 6:0.72     # and 0.016 m cells, about 2.3 hours
cases/v1-basilisk/run.sh 12 1800 --pool 9.5 13 coarse:10:10:165:195 6:0.96  # 2D, switched
cases/v1-basilisk/run.sh 12 43200 --pool-peel 20 10 12.4 coarse:10:10:165:195 6:0.96 # 3D, 11 h
cd cases/v1-steep && uv run -q --python 3.12 --with numpy --with matplotlib --with contourpy \
    python measure.py ../../out/basilisk-pool-6to0.96-L12 \
    --slice ../../out/pool/r6-0.48-f0.14 --slice-scale 2   # also prints 0.3 s after landing
# each 3D section the same way: ../../out/basilisk-pool-peel20-c10at10-6to0.96-L12/sec-8.06
```

## References

- Feddersen, F., Fincham, A. M., Brodie, K. L., Young, A. P., Spydell, M. S., Grimes, D. J.,
  Pieszka, M. & Hanson, K. (2023). Cross-shore wind-induced changes to field-scale overturning
  wave shape. *J. Fluid Mech.* 958, A4.
- Feddersen, F., Hanson, K., Mostert, W. & Fincham, A. (2024). Modelling wind-induced changes to
  overturning wave shape. *J. Fluid Mech.* 1000, A48.
- Pick & Feddersen (2026). Scaling the shape of shoaling and overturning solitary waves.
  *J. Fluid Mech.* 1040, A8.
- Longuet-Higgins, M. S. (1982). Parametric solutions for breaking waves. *J. Fluid Mech.* 121,
  403–424 (as cited by Robertson et al.; the vortex ratio's origin, not checked).
- Robertson, B., Nistor, I., Hall, K. & Buckham, B. (2014). Remote measurement and prediction
  of breaking wave parameters. *Coastal Engineering Proceedings* 34 (ICCE 2014).
- Mead, S. & Black, K. (2001). Predicting the breaking intensity of surfing waves. *J. Coastal
  Research* SI 29, 51–65 (classes as quoted; the paper itself not checked).
- Hutt, J. A., Black, K. P. & Mead, S. T. (2001). Classification of surf breaks in relation to
  surfing skill. *J. Coastal Research* SI 29, 66–81 (peel angle by skill; limits not checked).
