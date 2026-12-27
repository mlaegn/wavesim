# A wave menu: mellow, barrel, heavy and wedge in one pool's box

December 2026. Planned with Max on 2026-12-20 and rewritten the same day after a review against
the slices already run, the literature and how real pools make their menus. Steps 1 to 6 were done by
2026-12-27: a pool each for the barrel, the heavy wave and the mellow one, whose lip still throws, and
the wedge found at the point of the barrel pool's V.

Basin A big makes one wave: a 2.2 m plunging barrel that peels at about 9 m/s
([results.md](results.md), [cfd-run.md](cfd-run.md)). A pool sells a menu: soft waves for
learners, a barrel, something heavier, and a peaky "wedge". This plan designs each of the four on
its own, measures it the way every pool wave here is measured, and writes it as a pool file.

**One box, a free floor.** Every wave is designed in basin A big's box: 270 m long, a half 60 m
wide, 6 m deep, the same 12 modules and the same beach 30 m wide. Inside it, the floor (the reef's
angle, its ramps, the shelf's depth) and the wave's height are free for each wave. This is the
design stage: how the four would share one floor, as a built pool's must, is a later question.

## What changes a wave's shape

Two sets of levers: the floor, and the wave-maker. Each row says what is known and where it comes
from: *measured* here, from the *literature*, or still a *guess*.

| Lever | What it does | Known from |
|---|---|---|
| **The shelf's depth against the wave's height** (shelf / H) | From 0.28 to 0.47, a deeper shelf gave a *bigger* tube and a *longer* throw: at 1 in 6, 0.28 H gave A/H² 0.20 and a throw of 2.9 H, 0.39 H gave 0.27 and 3.4 H. Every wave broke on the shelf, 3 to 8 m past its edge (slice scale). Below 0.28 and above 0.5: not run. Deeper should break later and further onto the shelf, more gently, until the wave reaches the beach unbroken | measured in 0.28 to 0.47; a guess outside |
| **The last ramp's slope** | From 1 in 10 to 1 in 4, a steeper ramp makes a rounder tube (vortex ratio 2.31 to 2.04) at about the same A/H²; at 1 in 3 the lip lands on its own face, with no tube. A gentle ramp does **not** make a spilling wave: see below | measured; literature |
| **The reef's angle** | Sets the peel: `c / sin θ` along a straight reef, the model about 6% slower. The peel is never slower than `c`, the wave's speed in the basin's depth (below). In the box it also sets how gentle a ramp fits (below) | measured, step 11 |
| **The reef's line in plan** | A bend that focuses the crest makes a taller, peakier section: the wedge. The 3D run shows one at the V's point, where the two arms' crests meet: 3.0 m, falling to 2.4 m by 10 to 12 m along (step 6). A bulge on the arm adds up to 17%, and no peak of its own | measured, 3D run and step 6 |
| **The wave's height** | Changes the size, and shelf / H with it: on one floor, a smaller wave meets a relatively deeper shelf. The dial a real pool turns most. Tried here only from 1.2 to 1.3 m (basin A, step 11), as 0.5 m cells allow nothing lower in a pool run at basin A's size; the slice has no such floor | literature; not measured here |
| **The firing pattern** | A steady delay turns the wave. On basin A's reef it barely moved the peel (8.3 to 8.8 m/s over every delay tried, step 11), but it changed the height along the reef: 1.30 m where the turned crest converged, 0.88 m where it spread. A pattern made to converge on one place is a way to make a wedge | measured, step 11 |
| **The wave's length** | Real wave-makers set it apart from the height (Wavegarden's makers say the number of modules sets the wave's length and power), and a longer wave plunges harder. Here the modules push a solitary wave, whose length follows from its height, so this lever is **not in the model** | literature |

How real pools make their menu: from one floor, by the wave-maker and by zones of the floor.
Wavegarden's Cove has more than 20 settings in six groups (bays, Waikiki, Malibu, turns,
barrels, airs), each in 3 or 4 sizes and 2 or 3 peel speeds, with an expert take-off at the point
and a whitewater "bay" for beginners. Surfloch, American Wave Machines and Endless Surf make their
wave types, A-frame and point-break modes among them, from the order and timing in which their
chambers fire. Surf Lakes sends its swells over four different breaks. So the wave's height and the
firing are levers to try here, not only the floor.

### What a spilling wave needs

Grilli, Svendsen and Subramanya (1997) sorted solitary waves on plane slopes by
`S₀ = 1.521 s / √(H₀/h₀)`, with `s` the slope and `H₀/h₀` the wave's height against the depth it
starts in: spilling below 0.025, plunging from 0.025 to 0.30, surging from 0.30 to 0.37, no
breaking above (thresholds as the papers citing it, and the slice's own tests, give them; the paper's
posted copy did not load, step 1). For the slices' wave, `H₀/h₀` = 0.3:

| Slope | 1 in 30 | 1 in 20 | 1 in 15 | 1 in 10 | 1 in 8 | 1 in 6 |
|---|---|---|---|---|---|---|
| `S₀` | 0.093 | 0.139 | 0.185 | 0.278 | 0.347 | 0.463 |
| On a plane slope | plunges | plunges | plunges | plunges | surges | does not break |

A solitary wave spills only on slopes gentler than about 1 in 100 (1 in 96 to 1 in 136 for
`H₀/h₀` from 0.4 to 0.2), far too long for a pool. Two readings: a mellow wave here has to come
from a deep shelf and a smaller wave, not from a gentle ramp; and on a reef the shelf, not the
ramp, decides the break (at 1 in 6 the plane slope would not break the wave at all, and every
slice at 1 in 6 broke on the shelf).

### What the box allows

**The slowest peel.** Along a straight reef the peel is `c / sin θ ≥ c`, with
`c = √(g (depth + H))` the wave's speed in the basin's 6 m. However the reef is turned, no wave in
the box peels slower than that:

| Wave | 0 (the limit) | 1.2 m | 1.6 m | 2.2 m |
|---|---|---|---|---|
| `c` | 7.7 m/s | 8.4 m/s | 8.6 m/s | 9.0 m/s |
| The model, about 6% slower | 7.2 m/s | 7.9 m/s | 8.1 m/s | 8.4 m/s |

So a mellow wave cannot be a slow green wave peeling at 5 to 7 m/s in this box. Learner waves in
real pools are slow because they are small and break in shallow water near the shore, where they
are mostly ridden straight ahead as whitewater. Its peel angle can be wide; its peel speed stays
near the limit above.

**The gentlest ramp.** The reef's foot runs back from its point (25 m from the modules) at the
reef's angle, so a wider angle leaves less of the pool for the ramp before the beach. The gentlest
last ramp that ends before the beach at the side wall, from 6 m (with no room left for the shelf
the wave breaks on, so the real limit is a little steeper):

| Reef angle | Peel by `c / sin θ`, 2.2 m | Shelf 0.6 m | Shelf 0.92 m | Shelf 1.5 m | Shelf 2.2 m |
|---|---|---|---|---|---|
| 50° | 11.7 m/s | 1 in 17 | 1 in 18 | 1 in 20 | 1 in 24 |
| 55° | 10.9 m/s | 1 in 14 | 1 in 15 | 1 in 16 | 1 in 19 |
| 60° | 10.4 m/s | 1 in 10 | 1 in 11 | 1 in 12 | 1 in 15 |
| 66° (basin A big) | 9.8 m/s | 1 in 6.0 | 1 in 6.4 | 1 in 7.3 | 1 in 8.6 |
| 70° | 9.5 m/s | 1 in 3.2 | 1 in 3.4 | 1 in 3.8 | 1 in 4.5 |

Basin A big's 1 in 6 at 66° nearly fills its box already. A gentler ramp needs a narrower angle
and so a faster peel, a reef point nearer the modules, or a longer box (a decision below). Slices
are not limited by this: they are a strip, as long as the ramp needs. The slopes in this table are
the reef's own, square on to it; the wave meets them at an angle and so gentler, 1 in 6 at 66° as
about 1 in 10 (step 4).

## What is there already

Ten slices of one 1.2 m solitary wave over 4 m of water, on eight floors (two run again with finer
nodes, which moved nothing that matters here). Froude's rule makes them every size. Basin A big,
scaled to 4 m of water, is 1 in 6 to a shelf of 0.61 m under a 1.47 m wave: near the 1 in 6 to
0.48 m floor, with a deeper shelf and a wave higher against the depth, so not one of them. All ran
on one efficiency core in 6 to 25 minutes each:

| Floor | Shelf / H | Breaks past the shelf's edge | Tube area / H² | Vortex ratio | Lip thrown | Lip over the roof | Lip's curtain |
|---|---|---|---|---|---|---|---|
| 1 in 3 to 0.48 m | 0.40 | 8.1 m | 0.01: lands on its own face | 3.02 | 3.3 H | none: no tube | none |
| 1 in 4 to 0.48 m | 0.40 | 7.2 m | 0.25 | 2.04 | 3.4 H | 0.23 H | 0.09 H |
| 1 in 5 to 0.40 m | 0.31 | 5.4 m | 0.20 | 2.01 | 3.0 H | 0.21 H | 0.10 H |
| 1 in 6 to 0.36 m | 0.28 | 4.2 m | 0.20 | 2.00 | 2.9 H | 0.24 H | 0.10 H |
| 1 in 6 to 0.48 m | 0.39 | 5.6 m | 0.27 | 2.09 | 3.4 H | 0.25 H | 0.10 H |
| 1 in 8 to 0.60 m | 0.47 | 5.4 m | 0.30 | 2.18 | 3.7 H | 0.24 H | 0.11 H |
| 1 in 10 to 0.48 m | 0.36 | 2.8 m | 0.30 | 2.31 | 3.4 H | 0.30 H | 0.15 H |
| 1 in 15 to 1.6 m, 1 in 6 to 0.5 m | 0.37 | 4.1 m | 0.31 | 2.17 | 3.5 H | 0.29 H | 0.13 H |

(H is the crest above still water when the face stands vertical, 1.20 to 1.34 m here; the break is
where the face stands vertical; out/pool/r*.) All but the 1 in 3 are barrels inside the Surf
Ranch's measured 0.20 to 0.42. The map is filled only in its barrel corner: shelves from 0.28 to
0.47 H, one wave height against the depth, and no reef that is not a straight V. The lip's two
thicknesses were measured from their saved last frames in step 2.

## How each wave is told apart

From the slice, as it already measures every break:

- **Whether it breaks**, and where: on the ramp, at the shelf's edge, or on the shelf and how far on.
- **The tube**: its area against the height squared (A/H²), and its shape, the vortex ratio
  ([results.md](results.md) found the ratio a weak measure; it is reported, not aimed at).
- **The lip**: how far it is thrown, and how thick it is over the tube's roof and down its
  front (step 2), in heights.
- **The face**: its steepest angle, and how long it stays steeper than 30° before the lip leaves,
  which is the time a surfer has on it.

From the pool run, as it already measures: the peel speed and the **peel angle**
(`peel_angle_deg`), the ride's length, the height along the break line, and how long the pool
takes to calm. Surf science ranks waves by skill from the peel angle and the height (Hutt, Black
and Mead 2001; their table is still to be read: summaries put beginners at 70° to 90° and good
surfers at 30° to 50°). The peel angle does not change with size, as the peel speed does, so the
menu's targets use it alongside the speed.

The menu, as numbers to aim at (pool scale):

| Wave | Height | Breaks | A/H² | Lip | Peel | For |
|---|---|---|---|---|---|---|
| **Mellow** | smaller: 1.2 to 1.6 m | late, well onto a deep shelf (about 0.8 to 1.2 H) | under 0.15, or no tube | thin (a guess: curtain under 0.07 H), thrown under 2.5 H | as slow as the box allows (about 8 to 9 m/s); a wide peel angle | learners, turns |
| **Barrel** | 2.2 m | on the shelf, a few metres past its edge | 0.25 to 0.35 | thrown 3 to 3.7 H; 0.2 to 0.3 H over the roof, a curtain of 0.1 to 0.18 H | 8 to 9.5 m/s | basin A big as it is |
| **Heavy** | 2.2 m or more | at the edge of a shallow shelf (0.2 to 0.3 H) behind a gentle ramp (1 in 10), step 4 | 0.25 or more | thicker than any barrel so far (a guess: over 0.35 H over the roof, a curtain over 0.2 H) | 8 to 9.5 m/s | experts |
| **Wedge** | 2.2 m | a section 20 to 40% taller than the rest of the arm | as the barrel or more | | the peak in a few metres, then the arm's peel | a take-off peak |

Two of these are uncertain on the evidence already in hand. **Heavy:** the slices say a shallower
shelf gives a *smaller* tube and a *shorter* throw, and step 2 found it leaves the lip as thick as
it was, so a shallow shelf alone does not make a heavier wave by any measure here. Step 2's hints
for what might (a gentler last ramp, a wave higher against the depth, a longer wave) are what step
3 and step 4 test. **Mellow:** its peel cannot be slow in this box (above), so it is gentle in how it
breaks and in its size, not in its speed. These targets are a starting point for Max to change,
not a pool designer's numbers.

## The steps

### 1. Check the slice against Grilli

*Done 2026-12-20, from checks the repo already had; no new runs.* This step was planned as four new
plane-slope slices. Before running them, it turned out the slice was checked against Grilli et al.
when it was built, and what is left could not be settled by more slices:

- **Plunging, three times.** `wavesim slice gentle`, `steep` and `reef` ([usage.md](../usage.md)):
  `S₀` of 0.13, 0.19 and 0.28, all plunging, as Grilli's classes say (0.025 to 0.30). Their height
  against the depth where they break, 1.85, 2.77 and 2.77, comes within 2% of the fit
  `0.841 exp(6.421 S₀)` that later papers give for Grilli et al. on plane slopes.
- **Not breaking.** `crates/waveslice/tests/breaking.rs`, a slow test: on 1 in 15, a wave 0.07 of
  the depth (`S₀` = 0.38, above 0.37) does not overturn before 0.1 m of water; its face never
  passes 3°. The same file checks Grilli's own plunging case (0.3 of the depth, `S₀` = 0.19): it
  overturns, throws a lip over an open tube and lands, with energy within 0.5%.
- **Spilling cannot be checked.** A solitary wave spills only on slopes gentler than about
  1 in 100 to 1 in 150. A 1 in 30 slope already takes hours at the slice's node spacing (the
  solve grows with the cube of the number of nodes, [slice.rs](../../crates/wavesim/src/slice.rs)),
  and 1 in 120 would be 480 m of slope from 4 m. So the slice is not checked on a spilling wave,
  and it stays an open question whether it can show one.
- **Surging cannot be checked well.** Surging waves break at the shoreline, and the slice ends
  in a fixed wall in shallow water, with no shoreline for the wave to run up. A slope of 1 in 8
  or 1 in 9 (`S₀` of 0.35 and 0.31) would break against that wall or the shelf in front of it, and
  the run would say more about the wall than about surging.

What this means for the menu: the slice is trusted for plunging waves, which covers the barrel,
the heavy wave and the wedge. For the mellow wave, the test is step 3 itself: as the shelf
deepens against the wave, does the break become a small jet at the crest with a thin lip and a
tube near nothing, or do the nodes fail first? The breaking thresholds are still from the papers
citing Grilli et al.: the paper's posted copy did not load on 2026-12-20 (server errors and
timeouts).

### 2. The lip's thickness

*Done 2026-12-20: new code, no new runs.* Every slice now records two thicknesses of the lip at
the moment it lands (`lip_roof` and `lip_curtain` in its `landing`, [data-format.md](../data-format.md)),
and `wavesim tube` measures them again from the last frame of a slice written before them:

- **Over the roof**: from the tube's highest point up to the wave's outer surface, where the lip
  leaves the crest.
- **The curtain**: across the falling lip halfway between where it lands and the tube's roof.

Each is the shortest distance from the lip's underside to its outer side
(`waveslice::Lip`, `crates/waveslice/src/tank.rs`). Tested on drawn lips: one of even thickness,
0.2 m at both places within 5 mm, one thicker over the roof than down the front, each within 5 mm
of the drawn value, and a loop whose highest point is one of its ends, which gives none. That
last case is real: on some swells at Pipeline the landing the slice finds is the lip's end folding
onto the lip, a sliver and not the tube, and on the 1 in 3 floor the lip lands on its own face. An
earlier version measured such a sliver as a lip; the rule now leaves it out.

From the ten pool slices (the table above), the two run again with nodes 0.14 m apart instead of
0.2 m within 0.02 m of their first runs (1 in 6: 0.31 and 0.30 m over the roof, 0.12 and 0.12 m
curtain; 1 in 10: 0.40 and 0.38 m, 0.20 and 0.21 m):

- **The shelf's depth does not change the lip.** At 1 in 6, a shelf 0.28 H deep and one 0.39 H deep
  give 0.24 and 0.25 H over the roof, and the same 0.10 H curtain.
- **A gentler last ramp thickens it.** 1 in 10 gives 0.30 H and 0.15 H, against 0.21 to 0.25 H and
  0.09 to 0.11 H from 1 in 4 to 1 in 8. So the two ways of calling a wave heavy disagree: the
  steeper ramp makes the rounder tube (vortex ratio 2.0 against 2.3) and the thinner lip.
- **A wave higher against the depth may thicken it.** Basin A big's three sections
  (`out/slice-basin-a-big-y*`, a 2.2 m wave in 6 m, 0.37 of the depth) have a curtain of 0.17 to
  0.18 H, basin A's (`out/slice-basin-a-y*`, 1.2 m in 4 m, 0.30) 0.12 to 0.13 H, with 0.25 to 0.29 H
  over the roof in both. Their floors differ too, so this is a hint for step 3, not a finding.
  (Step 3 tested it and did not bear it out.)
- **A longer wave may be what a heavy one needs.** The thickest lips measured are not pool waves:
  a 12 s swell on plane slopes (`out/slice-plane-s0.151-2m12s`, `-s0.208-`), breaking into the
  trough the wave before it left, gives 0.43 to 0.67 H over the roof and some of the roundest tubes
  run here (vortex ratio 1.9 to 2.4). Their curtain moved from 0.29 to 0.78 m with the hand-off,
  so only the roof is a hint. The pool's modules make one solitary wave with no trough ahead of
  it, so this is out of reach until they can make other waves ("What it cannot say").

### 3. Wave height on basin A big's floor

*Run 2026-12-20: five slices, one at a time on one efficiency core, 30 minutes in all (4.9 to 8.0
minutes each), the thermal state nominal throughout, on battery (74% to 70%).* Basin A big's floor
as it is, 1 in 6 to a shelf of 0.92 m in 6 m, under waves of 1.0, 1.4, 1.8, 2.2 and 2.6 m as
made, run at slice scale under 4 m (1 in 6 to 0.613 m, waves 0.667 to 1.733 m), as Froude's rule
allows. Output in `out/pool/abig-h*`; the numbers below are at pool scale, H the crest above still
water when the face stands vertical:

| Wave as made | H | Shelf / H | Face vertical, past the shelf's edge | How the run ended | Tube area / H² | Vortex ratio | Lip over the roof | Lip's curtain |
|---|---|---|---|---|---|---|---|---|
| 1.0 m | 1.40 m | 0.66 | 19.7 m | the lip's end pinched, 0.6 to 0.75 m (slice scale) above still water, at both node spacings | none: a tube forming, not closed | | about 0.11 to 0.14 H (when it stopped) | about 0.06 to 0.07 H (when it stopped) |
| 1.4 m | 1.62 m | 0.57 | 14.0 m | the lip's end pinched, 0.5 m up (0.4 m with finer nodes) | none | | about 0.17 to 0.18 H (when it stopped) | about 0.07 to 0.08 H (when it stopped) |
| 1.8 m | 1.83 m | 0.50 | 10.6 m | pinched 0.3 m up; landed with finer nodes | 0.31 (finer nodes) | 2.20 | 0.22 H | 0.09 H |
| 2.2 m | 2.16 m | 0.43 | 8.7 m | landed | 0.31 | 2.14 | 0.24 H | 0.11 H |
| 2.6 m | 2.58 m | 0.36 | 7.4 m | landed | 0.29 | 2.13 | 0.29 H | 0.12 H |

- **Every wave plunges.** From the shelf at 0.36 H to 0.66 H, each wave throws a lip forward over a
  tube; none spills. At 1.0 m the lip is smaller against the wave, and still high on the face when
  the run ends, but it is the same kind of break.
- **The three smaller waves were not followed to the end.** Their runs stopped when the end of the
  lip grew thinner than the spacing of the surface nodes (0.2 m at slice scale) and the slice took
  it for a landing on the lip itself: the sliver its rule from step 2 leaves without a lip. Their
  tubes and lips are not measured, so the slices' own "0.01 m² of air" is that sliver, not a
  tube. A thinner lip than the barrels' is itself the finding: at 1 in 6, the 1.2 m wave in 4 m
  landed over a shelf 0.39 H deep (step 2's table), and pinched over one 0.50 H deep here.
- **A smaller wave breaks further onto the shelf**: 7.4 m past its edge at 2.6 m, 19.7 m at 1.0 m.
  In the box that matters: near the side wall, basin A big's shelf ends a few metres after the ramp,
  before the beach (the gentlest-ramp table above).
- **The wave's height against the depth does not thicken the lip by itself.** The 2.2 m and 2.6 m
  waves (0.37 and 0.43 of the depth) give a curtain of 0.11 and 0.12 H, as the 1.2 m wave in 4 m
  does over the slices' floors. Basin A big's pool sections had 0.17 to 0.18 H (step 2), so that
  thicker curtain comes from the pool run (its floor along the wave's path, its hand-off), not from
  the height. Step 2's hint is not borne out.
- **Finer nodes** (2026-12-21: the three smaller waves again with nodes 0.14 m apart instead of
  0.2 m, `out/pool/abig-h*-f0.14`, 9.7 to 11.0 minutes each, one efficiency core, nominal
  throughout, on battery from 62% to 57%). The 1.8 m wave now lands, with a barrel like the bigger
  ones. The 1.0 m and 1.4 m lips get further down before they pinch, but still pinch: their ends are
  thinner than even these nodes resolve. Their lips are read instead from the frame where the run
  stopped, by the same rule as step 2's measure. That reading was checked on the two waves that
  land: on the 1.8 m and 2.2 m frames it gives the measure's own numbers to 0.01 m. The two node
  spacings give the same thickness within 0.03 H.
- **The lip thins as the wave gets smaller.** Against the wave's height, over the roof: 0.29 H at
  2.6 m, 0.24 H at 2.2 m, 0.22 H at 1.8 m, 0.17 H at 1.4 m, 0.11 to 0.14 H at 1.0 m; the curtain
  from 0.12 H down to 0.06 H. At pool scale the 1.0 m wave's curtain is about 8 cm, the 2.2 m
  barrel's about 24 cm. The tube keeps the same size against the height where it closes (0.29 to
  0.31 from 1.8 to 2.6 m).
- **What it means for the menu.** On one floor, the wave-maker's height alone gives a ladder: a
  barrel with a thick lip at 2.2 to 2.6 m, the same shape with a thinner lip at 1.8 m, and at 1.0
  to 1.4 m a small plunging wave with a lip half as thick against its height, breaking 14 to 20 m
  onto the shelf. The 1.0 m wave meets the mellow wave's guessed curtain (under 0.07 H), but it is
  still a plunger with a tube forming, not a spilling wave, and its pool-scale peel stays near
  8 m/s ("What the box allows"). It is the gentlest this floor gives. A softer one needs a deeper
  shelf, which step 4 maps; a wave smaller than 1.0 m goes below what the pool run can make on
  0.5 m cells.

### 4. The cross-section map (slices, about 3 hours in batches)

A grid over the floor's two levers, under the 1.2 m wave in 4 m:

- the last ramp: 1 in 3.5, 4, 6, 8, 10 (gentler ones plunge on a plane slope anyway, and from 1 in
  10 on fit the box square on only at reef angles of 60° or less, though the wave meets a turned reef
  gentler than that: batch 3);
- the shelf: 0.2, 0.3, 0.5, 0.75, 1.0 and 1.2 times the wave's height.

30 floors, of which about 6 are run already or by step 3, so about 24 slices, 6 to 15 minutes each.
Each batch of about an hour starts only with Max's go-ahead, at a nominal thermal state, one at a
time as every slice runs.

Out of it: a chart of A/H², the lip's throw and thickness and where it breaks, over slope and shelf
depth (in the repo's chart style); the edges between plunging, landing on the face, and not
breaking before the shelf's end; and a first floor and height for each menu wave.

**Batch 1, the deep shelves** (*run 2026-12-21: nine slices, one at a time on one efficiency core,
65 minutes in all (2.5 to 11.7 minutes each), the thermal state nominal throughout, on mains
power*). The 1.2 m wave in 4 m over shelves of 0.9, 1.2 and 1.44 m (0.75, 1.0 and 1.2 H) behind
ramps of 1 in 4, 6 and 10, the shelf 24 m long before the wall as in every slice. Output in
`out/pool/r{4,6,10}-{0.9,1.2,1.44}`. Slice scale; H is the crest above still water when the face
stands vertical, and pool scale is 1.5 times every length:

| Ramp | Shelf | H | Face vertical, past the shelf's edge | How the run ended | Lip's end when it stopped, above still water | Lip over the roof | Lip's curtain |
|---|---|---|---|---|---|---|---|
| 1 in 4 | 0.9 m (0.75 H) | 1.44 m | 13.0 m | the lip's end pinched | 0.51 m | 0.14 H | 0.06 H |
| 1 in 4 | 1.2 m (1.0 H) | 1.66 m | 18.1 m | pinched, 1 m from the wall | 0.84 m | 0.11 H | 0.05 H |
| 1 in 4 | 1.44 m (1.2 H) | | | reached the wall unbroken: the face never stood vertical | | | |
| 1 in 6 | 0.9 m | 1.46 m | 11.1 m | pinched | 0.43 m | 0.16 H | 0.07 H |
| 1 in 6 | 1.2 m | 1.67 m | 16.3 m | pinched | 0.92 m | 0.11 H | 0.05 H |
| 1 in 6 | 1.44 m | 1.82 m | 21.6 m | reached the wall just as the face stood vertical | | | |
| 1 in 10 | 0.9 m | 1.52 m | 7.7 m | pinched | 0.25 m | 0.16 H | 0.08 H |
| 1 in 10 | 1.2 m | 1.69 m | 12.6 m | pinched | 0.75 m | 0.12 H | 0.05 H |
| 1 in 10 | 1.44 m | 1.82 m | 17.9 m | pinched, 1 m from the wall | 1.18 m | 0.10 H | 0.04 H |

For comparison, the barrels on the shallower shelves: 1 in 6 to 0.36 m (0.3 H) stood vertical
4.2 m past the edge with H 1.31 m, landed 0.04 m above still water and closed a tube of 0.35 m²;
1 in 8 to 0.6 m (0.5 H), 5.4 m past, H 1.28 m, a tube of 0.50 m².

- **None of them closed a tube.** Every "landed" in the slices' own reports is the lip's end
  pinching on itself, as with step 3's smaller waves. The contact the slice finds sits 0.1 to 0.2 m
  *above* the lip's end, up the lip, not on the face below it, and the "0.01 m² of air" is that
  sliver. A real landing (the barrels above) touches below the lip's end. The lips are read instead
  from the frame where each run stopped, by step 3's rule. Their curtains, 7 to 12 cm, are under the
  node spacing of 0.2 m. Step 3 found the two spacings agree on such lips within 0.03 H, so they
  are a fair reading and not a fine one.
- **They are still plunging**, with a tube forming and the lip high on the face: a quarter to two
  thirds of the way up the wave (0.25 to 1.18 m of 1.44 to 1.82 m) when it pinched, against the
  barrels' lips, which reach the water in front. Nothing here spills, as Grilli says for these
  slopes.
- **The shelf's depth is the lever; the ramp barely matters.** From 0.75 H to 1.2 H of shelf the
  lip over the roof goes from 0.14 to 0.16 H down to 0.10 to 0.11 H, the curtain from 0.06 to
  0.08 H down to 0.04 to 0.05 H, and the lip's end is still higher on the face when it stops. At one
  shelf depth the three ramps differ by 0.02 H or less. The barrels' lips were 0.21 to 0.30 H over
  the roof, so a deep shelf halves the lip.
- **The deeper the shelf, the bigger the wave grows and the later it breaks**: H from 1.3 m on the
  barrels' shelves to 1.45 to 1.5 m at 0.75 H and 1.8 m at 1.2 H. At pool scale it stands
  vertical 12 to 20 m past the shelf's edge at 0.75 H, 19 to 27 m at 1.0 H, and 27 m or more at
  1.2 H, which on 1 in 4 and 1 in 6 is past the 36 m (pool scale) the slices give it. In basin A
  big's box the shelf is long only away from the side wall ("What the box allows"), so a wave this
  late needs the beach moved back or a shorter ramp, or it breaks on the beach.
- **What it means for the menu.** The mellow wave's guessed lip (a curtain under 0.07 H) is met by
  any shelf 0.75 H deep or deeper, with a plunging break and a thin lip landing high on the face: a
  wave that crumbles over rather than throws, at the price of breaking 12 to 30 m onto the shelf.
  A shelf of 0.75 H, 1 in 6 or 1 in 10, is the first floor to take to the mellow pool run. Batch
  2 below finds no sharp edge between the barrel and this break: the lip thins steadily as the
  shelf deepens.

**Batch 2, the rest of the deep shelves and the 0.5 H row** (*run 2026-12-21: ten slices, one at a
time on one efficiency core, 53 minutes in all (2.0 to 8.6 minutes each), nominal throughout, on
mains power*). The deep shelves (0.9, 1.2, 1.44 m) behind 1 in 3.5 and 1 in 8; the 0.6 m shelf
(0.5 H) behind 1 in 3.5, 4 and 10; and one added slice, 1 in 6 to 0.72 m (0.6 H), to look for the
edge batch 1 left open. Output in `out/pool/r{3.5,8}-{0.9,1.2,1.44}`, `out/pool/r{3.5,4,10}-0.6`
and `out/pool/r6-0.72`. With batch 1 and the slices already run, the map from 0.5 H down is whole.
Each cell gives the lip over the roof / its curtain, in H, and where the face stood vertical past
the shelf's edge (slice scale; 1.5 times at pool scale). "Lands" marks a real landing; every other
run ended in the pinch described under batch 1, and its lip is read from the frame where it
stopped:

| Shelf | 1 in 3.5 | 1 in 4 | 1 in 6 | 1 in 8 | 1 in 10 |
|---|---|---|---|---|---|
| 0.5 H | 0.21 / 0.09, 9.2 m | 0.23 / 0.10, 8.7 m | 0.22 / 0.09, 7.1 m, lands with finer nodes (step 3's 1.8 m wave, shelf 0.51 H) | 0.24 / 0.11, 5.4 m, lands | 0.25 / 0.12, 4.0 m, lands, A/H² 0.30 |
| 0.6 H | | | 0.20 / 0.08, 8.5 m | | |
| 0.75 H | 0.14 / 0.07, 13.4 m | 0.14 / 0.06, 13.0 m | 0.16 / 0.07, 11.1 m | 0.16 / 0.07, 9.3 m | 0.16 / 0.08, 7.7 m |
| 1.0 H | 0.11 / 0.05, 18.6 m, 1 m from the wall | 0.11 / 0.05, 18.1 m, 1 m from the wall | 0.11 / 0.05, 16.3 m | 0.11 / 0.05, 14.4 m | 0.12 / 0.05, 12.6 m |
| 1.2 H | unbroken at the wall | unbroken at the wall | vertical at the wall, 21.6 m | vertical at the wall, 19.7 m | 0.10 / 0.04, 17.9 m, 1 m from the wall |

- **The lip thins steadily with the shelf's depth; there is no edge.** Over the roof: about 0.22 H
  at 0.5 H, 0.20 H at 0.6 H, 0.15 H at 0.75 H, 0.11 H at 1.0 H, 0.10 H at 1.2 H; the curtain from
  about 0.10 H to 0.04 H. Batch 1's "no tube closed" against the barrels' tubes is not that edge:
  at 0.5 H the 1 in 3.5, 4 and 6 lips pinch at 0.2 m nodes while those of 1 in 8 and 10 land, with
  lips within 0.03 H of each other, and the 1 in 6 one lands with finer nodes. Whether a run ends
  in a landing or a pinch says how thin the lip's end is against the nodes, not what kind of wave
  it is.
- **A gentler ramp thickens the lip a little on a shallow shelf and not at all on a deep one.** At
  0.5 H, from 1 in 3.5 to 1 in 10, the lip over the roof goes from 0.21 to 0.25 H and the curtain
  from 0.09 to 0.12 H, as step 2 found. From 0.75 H deeper the five ramps agree within 0.02 H.
- **A gentler ramp breaks the wave sooner onto the shelf**, at every depth: at 0.5 H, 9.2 m past the
  edge behind 1 in 3.5 and 4.0 m behind 1 in 10. The steep ramp brings the wave onto the shelf
  before it has steepened, so it breaks later on the flat. For the box this cuts the other way from
  the ramp's own length: a gentle ramp needs more room before the shelf, a steep one more after it.
- **At 1.2 H the wave mostly does not break on 24 m of shelf** (36 m at pool scale): only 1 in 10,
  which steepens it most on the way in, gets it over in time. A shelf this deep is past the mellow
  wave's use in this box.
- **What it means for the menu.** One lever, the shelf's depth, slides the wave from the barrel
  (0.5 H and shallower: a lip over 0.2 H thick, landing in the water in front) to the mellow wave
  (0.75 to 1.0 H: a lip about half as thick, still high on the face when it pinches, breaking two
  to three times as far onto the shelf). The ramp then sets where on the shelf it breaks. The
  heavy wave is not on this side of the map; batch 3, the shallow shelves (0.2 and 0.3 H), is
  where it could be.

**Batch 3, the shallow shelves** (*run 2026-12-21: nine slices, one at a time on one efficiency
core, 44 minutes in all (2.5 to 8.3 minutes each), nominal throughout, on battery from 99% to
94%*). Shelves of 0.24 m (0.2 H) behind all five ramps and 0.36 m (0.3 H) behind 1 in 3.5, 4, 8
and 10; 1 in 6 to 0.36 m was run before. Output in `out/pool/r{3.5,4,6,8,10}-0.24` and
`out/pool/r{3.5,4,8,10}-0.36`. Every run landed for real (the contact below the lip's end) except
1 in 4 to 0.36 m, which pinched just above the water, and is read from its last frame. With step
2's slices at 0.4 H this completes the map. The lip over the roof / its curtain in H, the tube's
A/H², and where the face stood vertical past the shelf's edge (slice scale):

| Shelf | 1 in 3.5 | 1 in 4 | 1 in 6 | 1 in 8 | 1 in 10 |
|---|---|---|---|---|---|
| 0.2 H | 0.15 / 0.07, 0.09, 4.6 m | 0.15 / 0.08, 0.10, 4.2 m | 0.22 / 0.11, 0.14, 2.9 m | 0.29 / 0.17, 0.18, 1.7 m | **0.39 / 0.28**, 0.16, 0.7 m |
| 0.3 H | 0.18 / 0.08, 0.16, 6.1 m | 0.18 / 0.09, pinched, 5.8 m | 0.24 / 0.10, 0.20, 4.2 m | 0.30 / 0.14, 0.25, 2.8 m | **0.33 / 0.21**, 0.25, 1.7 m |
| 0.4 H (step 2) | | 0.23 / 0.09, 0.25 | 0.25 / 0.10, 0.27 | | 0.30 / 0.15, 0.30 |
| 0.5 H (batch 2) | 0.21 / 0.09, 9.2 m | 0.23 / 0.10, 8.7 m | 0.22 / 0.09, 0.31 with finer nodes, 7.1 m | 0.24 / 0.11, 0.30, 5.4 m | 0.25 / 0.12, 0.30, 4.0 m |
| 0.75 to 1.2 H (batches 1, 2) | lip 0.10 to 0.16 / 0.04 to 0.08 on every ramp, no tube closed, 8 to 22 m | | | | |

(The repo has no chart tooling or chart style, so the map stays a table here; a chart is left for
the viewer, step 8.)

- **The heavy wave is a gentle ramp onto a shallow shelf.** 1 in 10 to 0.2 H throws a lip 0.39 H
  thick over the roof with a curtain of 0.28 H, thicker than every slice so far and past the heavy
  wave's guessed target (over 0.35 and 0.2 H). 1 in 10 to 0.3 H meets the curtain's target (0.21 H)
  and nearly the roof's (0.33 H). 1 in 8 is short of both (0.29 to 0.30 / 0.14 to 0.17 H). Drawn
  at the landing, the 1 in 10 to 0.2 H lip is a round, blunt lobe where the others are a tapering
  tongue. It breaks at the shelf's edge, 0.7 m on.
- **On a shallow shelf the ramp is the lever, the other way round from the deep shelves.** At 0.2 H,
  from 1 in 3.5 to 1 in 10, the lip goes from 0.15 to 0.39 H over the roof and the curtain from 0.07
  to 0.28 H. A steep ramp onto a shallow shelf gives the thinnest lip and the smallest tube on the
  map (A/H² 0.09): the wave climbs onto the shelf before it has steepened and breaks 4 to 6 m on,
  in water a fifth of its height. Step 2's hint, a gentler ramp thickens the lip, holds and is
  strongest here.
- **The biggest tube is not the heaviest lip.** The tube is largest at 0.3 to 0.5 H behind a gentle
  ramp (A/H² 0.25 to 0.30) and smaller at 0.2 H (0.14 to 0.18), where the shelf flattens it: wide
  and low, 0.46 m tall at slice scale. The throw is shorter there too, 2.1 to 2.7 H against 2.8 to
  3.2 H at 0.3 H. So the heavy wave is a thick lip over a squat tube, not a bigger barrel.
- **The heavy wave fits basin A big's box at 66°** (corrected 2026-12-24: this first said it needed
  a reef angle of 60° or less). A slice's ramp is the one the wave meets along its own path, and the
  wave crosses a turned reef at an angle, so it meets a gentler slope than the reef's own. Along the
  paths of basin A big's three sections its 1 in 6 reef rises 1 in 9 to 11 over the last metre or so
  and 1 in 11 to 13 over the whole ramp; basin A's at 55°, 1 in 8 and 1 in 9. That
  accounts for most of the thick curtain step 3 could not explain in basin A big's sections: 0.17 to
  0.18 H, near the 0.15 H of the 1 in 10 slice at 0.4 H and far from the 0.10 H of the 1 in 6 one. So the heavy wave needs only a
  shallower shelf on the reef there is. At 0.2 to 0.3 of a 2.2 m wave that shelf is 0.45 to 0.65 m
  of water, against basin A big's 0.92 m.

**The map in one line each, as first floors for step 5** (pool scale, 1.5 times the slices):

| Wave | Floor | Lip over the roof / curtain | Tube A/H² | Breaks past the shelf's edge | In the box |
|---|---|---|---|---|---|
| **Mellow** | 1 in 6 to 0.75 H | 0.16 / 0.07 H, still high on the face | none closed | about 17 m | fits at 66° where the shelf is long enough |
| **Barrel** | 1 in 6 to 0.3 to 0.5 H (basin A big: 0.42 H, met as about 1 in 10) | 0.22 to 0.25 / 0.09 to 0.10 H | 0.20 to 0.31 | 6 to 11 m | basin A big as it is |
| **Heavy** | 1 in 10 to 0.2 to 0.3 H | 0.33 to 0.39 / 0.21 to 0.28 H | 0.16 to 0.25 | 1 to 2.5 m | a reef of about 1 in 6 at 66° is met as about 1 in 10 |
| **Wedge** | basin A big's V, at its point (step 6) | in 3D, a closed tube | not measured | | as it is |

### 5. The menu as pools (pool runs, about 3 hours in batches)

*Run 2026-12-24: two pools and six slices, 87 minutes in all, nominal throughout, on battery from
74% to 64%.* Each wave in basin A big's box, with its
reef's point and its 66°, so the three differ only in the wave and the floor:

| Pool | Wave | Reef | Shelf / wave | Beach |
|---|---|---|---|---|
| `pools/menu-mellow.json` | 1.6 m | 1 in 5 to 1.2 m | 0.75 | 38 m |
| Barrel: `pools/basin-a-big.json` | 2.2 m | 1 in 6 to 0.92 m | 0.42 | 30 m |
| `pools/menu-heavy.json` | 2.2 m | 1 in 5.9 to 0.5 m | 0.23 | 30 m |

- **The barrel is done:** basin A big ran on 2026-12-17 with slices at y = 27, 35 and 50 m.
- **The mellow reef is steeper** to leave more shelf before the beach, since this wave breaks well
  onto it; on a shelf this deep the ramp hardly changes the lip (step 4). Its beach is wider because
  the design check wants it as wide as the wave is long over the shelf, 37.7 m.
- **The heavy reef is 1 in 5.9** because 1 in 6 to 0.5 m ends 1 m into the beach at the side wall.
  There the shelf is only 0.5 m long, so the break in the last few metres is lost to the beach.

The pools took 11.8 and 12.0 minutes on 4 efficiency cores; the heavy one stopped at its time limit
after 117 of its 120 s, long after its ride ended. The slices took 6.7 to 11.7 minutes each on one
core, after 2 to 3 minutes of running the pool again. Output in `out/pool/menu-*` and
`out/slice-menu-*-y{27,35,50}`. Peel, angle and height are medians between y = 5 and 54 m, with the
middle 80% in brackets; the rest is the range over the three slices, H the crest when the face
stands vertical:

| | Mellow | Barrel (basin A big) | Heavy |
|---|---|---|---|
| Ride, each way | 132 m in 15.9 s | 132 m in 14.7 s | 134 m in 14.9 s |
| Peel | 8.4 m/s (8.1 to 8.6) | 9.1 m/s (8.6 to 9.3) | 9.1 m/s (8.5 to 9.3) |
| Peel angle | 44° (42 to 53) | 49° (47 to 53) | 48° (46 to 54) |
| Height along the break | 1.8 m (1.5 to 2.2) | 2.0 m (1.8 to 2.8) | 2.3 m (2.0 to 2.8) |
| H in the slices | 1.99 to 2.01 m | 2.51 to 2.65 m | 2.51 to 2.65 m |
| Ramp along the wave's path, whole | 1 in 9 to 11 | 1 in 11 to 13 | 1 in 10 to 12 |
| Face vertical, past the shelf's edge | 11 to 14 m | 3 to 5 m | 1 m before it to 2 m past |
| Lip over the roof | 0.16 to 0.18 H, when it stopped | 0.28 to 0.29 H | 0.36 to 0.38 H |
| Lip's curtain | 0.07 H (14 cm), when it stopped | 0.17 to 0.18 H (42 to 48 cm) | 0.27 to 0.28 H (69 to 72 cm) |
| Tube | not followed to its closing | 1.3 m tall, A/H² 0.26 to 0.29 | 0.9 m tall, A/H² 0.18 to 0.19 |

- **One box and one reef line give three different waves.** Only the wave's height, the shelf and
  the ramp (1 in 5 to 6) changed. The lips came out where step 4's map put them.
- **The heavy wave meets its lip target** (over 0.35 and 0.2 H), at all three rows: its curtain is
  1.6 times the barrel's. Its tube misses the target (0.25 or more) and is 0.9 m tall against 1.3 m:
  a thick lip over a squat tube, in 0.5 m of water. A surfer has less room in it than in the barrel.
- **The mellow wave is softer than the barrel, not a learner's wave.** Against the height, its
  curtain is 0.4 times the barrel's and its lip over the roof 0.6 times, and it peels 0.7 m/s slower. But it still plunges, from a crest 2 m up;
  its peel angle is *narrower* than the barrel's, where the target was a wide one; and its lip is
  thrown 3.0 to 3.1 H, against a target under 2.5 H.
- **Whether the mellow wave closes a tube is not known.** All three slices stopped at the pinch
  (step 4), the lip's end still 0.6 to 0.7 m up, with a tube forming under it. Their own "0.03 m² of
  air" is the sliver.
**A softer try at the mellow wave** (*run 2026-12-25: one pool and two slices, 22 minutes, nominal
throughout, on battery from 57% to 53%*). `pools/menu-mellow-small.json`: a 1.2 m wave, the smallest
0.5 m cells can make, over a 0.9 m shelf (0.75 of the wave, as before), with the reef turned to 70°
in the hope of a wider peel angle, and so as steep as 1 in 2.5 to fit the box. Medians over the rows
from y = 16 to 46 m, the long clean stretch of both:

| | First mellow | Softer mellow |
|---|---|---|
| Height along the break | 1.7 m | 1.2 m |
| Peel | 8.5 m/s | 8.0 m/s |
| Peel angle | 44° | 38° |
| Rides over 30 m | 132 m | 51 m, then 86 m, with a jump in the break line between |
| Breaks | on every row | not on the last 13 m before the side wall |
| Face vertical, past the shelf's edge | 11 to 14 m | 18 m |
| Lip over the roof / curtain, when it stopped | 0.16 to 0.18 / 0.07 H | 0.12 to 0.14 / 0.07 H |

- **Smaller, slower and thinner-lipped, but not easier.** It still plunges, and the peel angle came
  out narrower, not wider: turning the reef was the wrong lever.
- **Why the angle narrows.** Along a straight reef the peel's speed is set by the wave's speed in the
  6 m basin, whatever the reef's floor. The front slows over the shelf and swings round towards the
  break line, and the angle left between them is about `asin(front's speed on the shelf / peel's
  speed)`. A small wave on a shallow shelf has a slow front, so a narrow angle: by the formula 35°
  here and 38° for the first mellow wave, against 38° and 44° measured. Reef angle hardly enters.
- **The steep reef costs the ride.** The wave breaks 18 m onto the shelf, so near the side wall it
  meets the beach first. The slice at y = 50 m had no break to cut.
- **What could widen the angle** is a slower wave in the basin, which means shallower water in front
  of the modules: in 4 m the 1.2 m wave travels at 7.1 m/s, not 8.4.

**The mellow wave in 4 m of water** (*run 2026-12-25: one pool and three slices, 37 minutes, nominal
throughout, on battery from 52% to 49%*). `pools/menu-mellow-4m.json`: the same 270 by 60 m box with
its floor raised to 4 m, the 1.2 m wave and 0.9 m shelf of the softer try, and the first mellow
wave's reef, 1 in 5 at 66°. Speeds, angles and heights are medians over y = 16 to 46 m:

| | First mellow | Softer mellow | In 4 m of water |
|---|---|---|---|
| Height along the break | 1.7 m | 1.2 m | 1.3 m |
| Peel | 8.5 m/s | 8.0 m/s | 7.4 m/s |
| Peel angle | 44° | 38° | 44° |
| Longest ride | 132 m in 15.9 s | 86 m in 10.9 s | 146 m in 21.0 s |
| Face vertical, past the shelf's edge | 11 to 14 m | 18 m | 9 m |
| Lip over the roof / curtain, when it stopped | 0.16 to 0.18 / 0.07 H | 0.12 to 0.14 / 0.07 H | 0.15 to 0.18 / 0.07 H |
| Lip thrown | 3.0 to 3.1 H | 3.0 to 3.2 H | 3.0 to 3.4 H |
| The wave holds (one half) | 9.1 kWh | 5.6 kWh | 3.3 kWh |

- **This is the menu's mellow wave.** It is the slowest here, gives the longest ride in one piece, and
  takes about a third of the first one's energy to make. The peel came out as the formula said
  (7.3 m/s), and the angle 5° wider than the same wave's in 6 m.
- **It is still not a learner's wave.** The angle only regains the first mellow wave's 44°, short of
  the barrel's 49° and of the wide angle wanted, and the lip is thrown as far as before. All three
  slices stopped at the pinch with a tube forming, so whether one closes is still not known.
- **What sets the limit.** Every shelf tried makes the solitary wave plunge, and a slow peel and a
  wide angle pull against each other over a shallow shelf. A learner's wave in a real pool is mostly
  the broken wave rolling in, which the slice cannot follow ("What it cannot say").

### 6. The wedge

*Done 2026-12-27: one pool run and one slice, about 30 minutes with a build and two refused slices,
nominal throughout, on battery from 30% to 27%.* The plan was three ways, each against the plain arm:
a sharper point to the V, a firing that focuses the wave, and a bulge in the reef only if neither
worked. None of them is needed: **the wedge is already in the barrel pool, at the V's point**, where
the two arms' crests meet.

**The peak, in basin A big as it is.** Three measures of its height:

| From the centre line | 3D run: tallest crest before the lip is over | Pool run: tallest crest on the row | Pool run: crest where it first breaks |
|---|---|---|---|
| 0 to 2 m | 2.8 m | 3.0 m | 2.9 m |
| 4 to 6 m | 3.0 m | 3.1 m | 2.9 m |
| 6 to 8 m | 3.0 m | 3.1 m | 2.9 m |
| 10 to 12 m | 2.4 m | 3.2 m | 2.8 m |
| the arm, 30 to 48 m | not covered | 2.3 m | 1.9 m |

- **It is tall enough.** By the pool run the peak stands 39% (tallest crest) to 55% (where it first
  breaks) above the arm, past the 20 to 40% wanted.
- **The 3D run makes it sharp.** There the crest falls from 3.0 to 2.4 m within about 6 m, the "few
  metres" of the target; the pool model spreads the same fall over some 24 m. The 3D run
  ([cfd-run.md](cfd-run.md), level 11) covers only the first 12 m, so its arm is not known.
- **It breaks hollow.** In the 3D run the lip goes over and closes a tube 2 m from the centre line,
  and the break sets off along the arm from there at about 6.9 m/s, slower than the pool run's 9.
- **The slice cannot show it.** At y = 14 m, handed over in 5.5 m of water
  (`out/slice-basin-a-big-y14`), it gives the arm's barrel again: H 2.60 m, a tube 1.34 m tall, A/H²
  0.29, a lip of 0.29 / 0.17 H. A slice follows one path and leaves out the crests gathering from the
  side, which is what makes this peak. In 3 m of water the hand-off was refused, the wave being 0.45
  of the total depth there.

**The estimates** (linear waves, so no breaking and no steepening; a guide to which way works, not to
the height it gives). For the firing: the push of 12 modules over a flat 6 m floor, with dispersion.
For the reef: long waves over basin A big's floor. On the plain reef these put the V's peak at 1.8
times the arm where the pool run has 1.5, so they make too much of focusing rather than too little.

| Way | What the estimate says |
|---|---|
| Firing to a focus | 10% taller at best, 40 m from the modules; nothing at 130 m and beyond, and the arm breaks at 100 to 220 m. The wave is as long as the row is wide, so the row cannot focus it that far |
| A few modules pushing 30% harder | the same 7 to 8% everywhere: the wave has evened out by the reef |
| A sharper point (a bulge at y = 0, 6 or 11 m out) | no taller and hardly narrower |
| A bulge on the arm, 6 to 20 m out over 30 to 40 m | 5 to 17% taller just before its tip. Most of them only fill in the fall from the V's peak; the biggest, 20 m out over 40 m at y = 27 m, might make a peak of its own at about y = 15 m |

- **The focused firing is not written:** `modules.focus_m` would have been code for an effect that is
  not there at this size. Step 11's 1.30 against 0.88 m came from turning the whole wave.
- **The bulge is written:** `reef.bulges`, a list of `{at_m, reach_m, width_m}`
  ([data-format.md](../data-format.md)), with checks and tests. The whole slope steps out towards the
  modules, as a cosine squared.
- **The biggest bulge, run as a pool, is no wedge** (`pools/menu-wedge-bulge.json`, output in
  `out/pool/menu-wedge`). It lifts the crest where it breaks by up to 17%, at y = 23 m, as the
  estimate said, but there is no second peak: the tall stretch from the V's point only reaches
  further out, then drops from 2.6 to 2.2 m within 2 m. On its near side, y = 10 to 20 m, the break
  runs at 10 to 11 m/s, past the 10 that counts as ridable, and the longest ride falls from 132 to
  105 m. `reef.bulges` stays as a tool for other floors.

**What it means for the menu.** Barrel and wedge are one pool: an A-frame take-off at the centre, a
shoulder each way, then the arm's barrel. A surfer sees both in one ride. If the wedge must stand
alone on an arm, nothing tried here makes one in this box.

### 7. A 3D check of the one that matters most (laptop, one night)

The barrel has its 3D run. Of the others, the one Max picks runs as `basin-peel.c` runs (level 11,
one night, on power), to see its lip and splash computed with air. A bulge or a focused firing
needs the case to build it too, a small change.

### 8. In the viewer

Every menu pool opens in the viewer as any pool does, with its slices' tubes. A row of the four
side by side, or a switch between them on one page, is a later choice.

## Cost

| Step | What runs | Where | About |
|---|---|---|---|
| 1. Check against Grilli | done from the existing checks | | |
| 2. The lip's thickness | done: code and tests only | | |
| 3. Wave height on one floor | done: 5 slices and 3 finer reruns | laptop, one efficiency core | 1 h |
| 4. Cross-section map | done: 28 slices in three batches | laptop, one efficiency core | 2 h 42 min |
| 5. The menu as pools | done: 4 pool runs and 11 slices (the barrel was run) | laptop, up to 4 efficiency cores | 2 h 26 min |
| 6. The wedge | done: the bulge's code, 1 pool run and 1 slice | laptop, up to 4 efficiency cores | 30 min |
| 7. 3D check | one Basilisk run | laptop, one core, overnight | 8 to 14 h |

Every run is heavy by the laptop's rules: each batch is asked for first, at nominal, one at a
time, through `wavesim slice` and `wavesim pool` with their defaults.

## What it cannot say

- **The slice stops when the lip lands.** It says how a wave breaks, not how the broken wave
  rolls on; a mellow wave's long whitewater, which is what learners in real pools mostly ride, is
  past its end. The pool run carries the broken wave, but only as a depth-averaged bore.
- **A spilling crest is small, and unchecked.** The slice resolves it only as finely as its nodes,
  and no affordable slope lets it be checked against Grilli (step 1); step 3 shows whether a deep
  shelf gives a gentle break the slice can follow.
- **One kind of wave.** The modules push a solitary wave, so its length follows from its height. A
  real wave-maker sets the length too, and a longer wave breaks harder; that lever is out of reach
  until the modules can push other shapes.
- **No slow peel in this box.** Along a straight reef nothing peels slower than the wave's own
  speed in 6 m of water, about 8 m/s in the model.
- **No wind, no current, no second wave.** One wave into still water, as every pool run here.
- **The menu's targets are first guesses.** What counts as mellow or heavy is a pool designer's
  call and a surfer's; the numbers above are there to be changed.

## Decisions for Max

1. **The targets.** Are the four waves and their numbers the menu wanted?
2. **The mellow wave.** In 4 m of water it peels at 7.4 m/s over a 146 m ride but still throws a lip
   (step 5). Is that mellow enough? It also needs a basin 2 m shallower than the other two, which
   matters once the waves are to share one pool.
3. **The heavy wave.** It works (step 5), in about 0.5 m of water and with a lower tube than the
   barrel's. Is that the heavy wave wanted?
4. **The wedge** (step 6): is the peak at the V's point, shared by both arms, the wedge wanted? If it
   must stand on an arm, it needs another idea or another box.
5. **The PRs.** One PR for steps 1 to 5 and the wedge in a second, or all in one.

## References

- S. T. Grilli, I. A. Svendsen and R. Subramanya (1997), Breaking criterion and characteristics
  for solitary waves on slopes, *Journal of Waterway, Port, Coastal, and Ocean Engineering* 123(3),
  102–112. The thresholds above are as the papers citing it give them; its posted copy did not load
  on 2026-12-20.
- J. A. Hutt, K. P. Black and S. T. Mead (2001), Classification of surf breaks in relation to
  surfing skill, *Journal of Coastal Research* SI 29, 66–81 (peel angle by skill; table not yet read).
- The tube measures, the vortex ratio and the Surf Ranch numbers: [results.md](results.md) ("What
  to aim at").
- How real pools make their menus, from Wave Pool Magazine: [How the Wavegarden Cove
  works](https://wavepoolmag.com/how-the-wavegarden-cove-works/) (2025), [Wavegarden opens up about
  wave menu](https://wavepoolmag.com/?p=11974) (2022), [How do wave pools work? 20+ wave
  technology companies](https://wavepoolmag.com/how-wave-pools-work-20-wave-technology-companies/)
  (2025); and [Blooloop on Wavegarden's wave
  menu](https://blooloop.com/water-parks/news/wavegarden-wave-menu/) (2022).
