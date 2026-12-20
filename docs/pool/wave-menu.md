# A wave menu: mellow, barrel, heavy and wedge from one pool

December 2026. Planned with Max on 2026-12-20; nothing has run yet.

Basin A big makes one wave: a 2.2 m plunging barrel that peels at about 9 m/s
([results.md](results.md), [cfd-run.md](cfd-run.md)). A pool sells a menu: soft waves for
learners, a barrel, something heavier, and a peaky "wedge". This plan finds the floors that make
each, measures them the way every pool wave here is measured, and writes each as a pool file.

## What makes the difference

The wave-maker trims a wave; the reef makes it. Step 11 of [plan.md](plan.md) showed it on
basin A: over every firing delay the peel stayed within 8.3 to 8.8 m/s, and the reef's angle set
it. So the menu is a menu of reefs, under the same wave-maker:

| Lever | Softer | Harder |
|---|---|---|
| **The last ramp's slope** | gentle (1 in 20 or more): the crest steepens slowly and spills | steep (1 in 4 to 1 in 8): the lip throws and plunges; at 1 in 3 it lands on its own face, with no tube |
| **The shelf's depth against the wave** | deep (near the depth at which the wave just breaks, about 1.2 its height): a thin lip, or a crumbling crest | shallow (0.3 to 0.5 its height): a thick lip thrown far, a heavy wave |
| **The wave's height against the pool's depth** | smaller | bigger: more of everything |
| **The reef's angle** | wider: a slower peel, longer to catch | narrower: faster, towards a close-out past 10 m/s |
| **The reef's line in plan** | straight arms: the wave the same all along | a bend that focuses the crest: a taller, peakier section, the wedge |

The first four change the wave's cross-section and are what a slice measures. The last needs the
whole pool. A wedge in the ocean comes from two crests meeting: a wave and its reflection off a
jetty (The Wedge, Newport), or refraction round a shoal that focuses onto one point. The 3D
preview already showed a small one: at the V's point the two arms' crests meet, and the wave stood
3.5 m against 3.0 m along the arm.

## What is there already

Ten slices of one 1.2 m solitary wave over 4 m of water (Froude's rule makes them every size:
basin A big is this at 1.8 times), all on one efficiency core in 6 to 9 minutes each:

| Floor | Shelf / H | Tube area / H² | Vortex ratio | Lip thrown |
|---|---|---|---|---|
| 1 in 3 to 0.48 m | 0.40 | 0.01: lands on its own face | 3.02 | 4.0 m |
| 1 in 4 to 0.48 m | 0.40 | 0.25 | 2.04 | 4.2 m |
| 1 in 5 to 0.40 m | 0.31 | 0.21 | 2.01 | 4.0 m |
| 1 in 6 to 0.36 m | 0.28 | 0.20 | 2.00 | 3.8 m |
| 1 in 6 to 0.48 m | 0.39 | 0.27 | 2.09 | 4.2 m |
| 1 in 8 to 0.60 m | 0.47 | 0.30 | 2.18 | 4.7 m |
| 1 in 10 to 0.48 m | 0.36 | 0.30 | 2.31 | 4.6 m |
| 1 in 15 to 1.6 m, 1 in 6 to 0.5 m | 0.37 | 0.31 | 2.17 | 4.6 m |

(H is the crest above still water when the face stands vertical; out/pool/r*.) All but the 1 in 3
are barrels inside the Surf Ranch's measured 0.20 to 0.42. The map is filled only in its barrel
corner: nothing gentler than 1 in 15, no shelf deeper than half the wave, no other wave height,
and no reef that is not a straight V.

## How each wave is told apart

From the slice, as it already measures every break (no new code):

- **Whether it breaks**, and where against the shelf's edge (on the ramp, at the edge, or on the
  shelf, and how far on).
- **The tube**: its area against the height squared (A/H²), and its shape, the vortex ratio.
- **The lip**: how far it is thrown, and how thick it is where it leaves the crest (from the
  frames; a short addition to the slice's measures if the frames are not enough).
- **The face**: its steepest angle, and how long it stays steeper than 30° before the lip leaves,
  which is the time a surfer has on it.

From the pool run, as it already measures: the peel speed, the ride's length, the height along
the break line, and how long the pool takes to calm.

The menu, as numbers to aim at (pool scale, the 2.2 m wave):

| Wave | Breaks | A/H² | Lip | Peel | For |
|---|---|---|---|---|---|
| **Mellow** | on the shelf, softly; a lip under a fifth of the height thick, or none | under 0.1, or no tube | short | 5 to 7 m/s | learners, turns |
| **Barrel** | at the shelf's edge | 0.25 to 0.35 | 4 to 5 heights | 8 to 9.5 m/s | basin A big as it is |
| **Heavy** | at the shelf's edge, over a shallow shelf | 0.3 to 0.42, round (vortex ratio under 2) | thick, thrown far | 8 to 9.5 m/s | experts |
| **Wedge** | a section 20 to 40% taller than the rest of the arm, on a bend of the reef | as the barrel or more | | the peak in a few metres, then the arm's peel | a take-off peak |

These are a starting point for Max to change, not a pool designer's numbers.

## The steps

### 1. Check the slice against a published map (no new code, about 1 hour)

Grilli, Svendsen and Subramanya (1997) ran solitary waves up plane slopes with a fully nonlinear
potential-flow model, the physics waveslice solves, and gave which slopes and heights spill,
plunge or surge, by one slope parameter. Four of their cases rerun as slices (a plane slope to
the shore, no shelf) should land in the same classes. This is the check that the slice can tell
a spilling wave from a plunging one at all, before trusting it with the mellow end. (Their exact
parameter and its limits are to be read from the paper before running, not taken from memory.)

### 2. The cross-section map (slices, about 3 to 4 hours in batches)

A grid over the two main levers, under the same 1.2 m wave in 4 m as the ten slices above:

- the last ramp: 1 in 4, 6, 10, 15, 20, 30;
- the shelf: 0.3, 0.5, 0.75, 1.0 and 1.2 times the wave's height.

24 floors, of which 5 are run already, so about 19 slices, then the wave's height at 0.2 and 0.4
of the depth on the three floors nearest each menu wave (6 more). The gentle ramps are longer runs:
6 to 9 minutes at 1 in 6 to 1 in 15, probably 10 to 20 at 1 in 20 and 1 in 30 (the slice refuses
any its first steps say would pass 30 minutes). Each batch of about an hour starts only with
Max's go-ahead, at a nominal thermal state, one at a time as every slice runs.

Out of it: a chart of A/H², lip and break position over slope and shelf depth (in the repo's
chart style), the edges between spilling, plunging and landing on the face, and a first floor
for each menu wave.

### 3. The menu as pools (pool runs, about 3 hours in batches)

Each of the four floors at basin A big's size (2.2 m in 6 m) as a pool file, its reef's angle set
from its own wave speed over the shelf so the peel lands in the band wanted (the peel is the
crest's speed over the sine of the angle: within 1% on a long reef in step 5, about 6% slow
in basin A, so the angle is set for 6% more). A pool run each,
about 30 minutes at basin A big's size, and three slices along its break line through the
existing hand-off (`wavesim slice --pool`), 5 minutes each. Writes `pools/menu-mellow.json`,
`menu-barrel.json` (basin A big's), `menu-heavy.json`; then the numbers against the targets, and
a floor moved and run again where one misses.

### 4. The wedge (new code, then about 2 hours of runs)

The reef today is a straight foot, or two meeting in a point (`reef.point_m`, `angle_deg`). A
wedge needs a reef that focuses part of the crest: a **bulge** in the foot, a short stretch where
it steps out towards the wave-maker and back (its place along the arm, how far out, how long).
The crest slows first over the bulge, turns in round it, and its two sides meet behind its tip,
the same refraction that makes ocean peaks over a shoal. In code: an optional `reef.bulges` list
in `pools/*.json`, the floor's depth found from the distance to the bent foot, checks that the
bulge stays inside the pool, and tests on the floor it gives. The depth-averaged pool model
carries refraction and the meeting of crests, which is what makes the peak; the slice through it
gives the peak's shape. Two or three bulges (how far out and how long) against the plain arm,
then `pools/menu-wedge.json`.

The V's own point is a wedge already; a second, cheaper way is a sharper V near the point. Both
are tried before the bulge is built, in case either alone gives the peak wanted.

### 5. A 3D check of the one that matters most (laptop, one night)

The barrel has its 3D run. Of the others, the one Max picks runs as `basin-peel.c` runs (level 11,
one night, on power), to see its lip and splash computed with air. A bulge needs the case to
build the bent foot too, a small change.

### 6. In the viewer

Every menu pool opens in the viewer as any pool does, with its slices' tubes. A row of the four
side by side, or a switch between them on one page, is a later choice.

## Cost

| Step | What runs | Where | About |
|---|---|---|---|
| 1. Check against Grilli | 4 slices | laptop, one efficiency core | 1 h |
| 2. Cross-section map | about 25 slices | laptop, one efficiency core, batches of 1 h | 3 to 4 h |
| 3. The menu as pools | 3 pool runs and 9 slices | laptop, up to 4 efficiency cores | 3 h |
| 4. The wedge | code, then 3 to 4 pool runs and slices | laptop | a day's code, 2 h of runs |
| 5. 3D check | one Basilisk run | laptop, one core, overnight | 8 to 14 h |

Every run is heavy by the laptop's rules: each batch is asked for first, at nominal, one at a
time, through `wavesim slice` and `wavesim pool` with their defaults.

## What it cannot say

- **The slice stops when the lip lands.** It says how a wave breaks, not how the broken wave
  rolls on; a mellow wave's long crumbling white water is past its end. The pool run carries
  the broken wave, but only as a depth-averaged bore.
- **A spilling crest is small.** The slice resolves it only as finely as its nodes; step 1 says
  whether that is fine enough.
- **No wind, no current, no second wave.** One wave into still water, as every pool run here.
- **The menu's targets are first guesses.** What counts as mellow or heavy is a pool designer's
  call and a surfer's; the numbers above are there to be changed.

## Decisions for Max

1. **The targets.** Are the four waves and their numbers the menu wanted, or is it, say, two
   levels of barrel and a mellow one?
2. **One wave size, or the mellow one smaller.** Real pools make their learner waves smaller as
   well as softer. The plan keeps 2.2 m for all so the reef alone is compared; a smaller mellow
   wave is one more pool run.
3. **The wedge's code** (step 4): worth building, or the V's point and a sharper V only?
4. **One PR for steps 1 to 3**, and the wedge in a second, or all in one.

## References

- S. T. Grilli, I. A. Svendsen and R. Subramanya (1997), Breaking criterion and characteristics
  for solitary waves on slopes, *Journal of Waterway, Port, Coastal, and Ocean Engineering* 123(3),
  102–112.
- The tube measures and the Surf Ranch numbers: [results.md](results.md) ("What to aim at").
