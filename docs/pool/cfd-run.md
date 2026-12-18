# A computed barrel: basin A big's reef in 3D

December 2026. Planned with Max on 2026-12-18; the smoke test ran the same day (step 1 below).

## Why

The viewer's tube is laid together from 2D slices; the lip, the spray and the whitewater are drawn.
The one 3D run so far ([results.md](results.md), "The floor in 3D: the peel"; watchable on the
viewer's **3D CFD** page) has a computed lip and tube, but its depth lines are at 20°, so its break
line lies at about 11° to the crest and its 16 m strip closes out within half a second: no barrel
peels. This run is basin A big's own wave on its own reef, peeling. It gives:

- **a barrel to look at**, computed rather than drawn, water and air together;
- **an answer the plan lacks** ([plan.md](plan.md), "No 3D run has a surfable peel"): how much a
  peel at a rideable angle takes off the tube that the slices give. At 20° it took 9 to 19%.

It does not give fine spray: drops need cells of about 1 cm. Spray stays drawn.

## The case

`cases/v1-basilisk/basin-peel.c`, run through `cases/v1-basilisk/run.sh --basin-peel`.

- **The wave and the floor are basin A big's** (`pools/basin-a-big.json`), at full size: a solitary
  wave 2.2 m high in 6 m of water, a 1 in 6 ramp onto a shelf 0.92 m deep, the depth lines at 66°
  to the crest. The wall at z = 0 is a mirror: the line down the middle of the basin, the point
  of its V, where the break starts.
- **The peel is known before the run.** On a straight reef the break runs along it at the
  incoming crest's speed divided by sin(angle): 8.97 / sin 66° = 9.8 m/s, or 4.0 m/s across the
  strip. Step 5 found wavesim within 1 to 5% of this on reefs turned 55°, so no wavesim runs are
  needed to set the angle. (basin-a-big's pool run peels at 8.5 to 9.3 m/s; its walls and
  modules slow it a little.)
- **No mask.** Basilisk cannot restart a masked domain, nor run one under MPI
  (`src/COMPATIBILITY`). The domain is the whole cube, 256 m on a side. The reef turns up to
  z = 40 m and runs straight beyond it, so its ramps stay inside the cube. The far end of the
  peel is therefore a soft wall near 40 m; the ride is watched and measured within 0 to about
  25 m. Beyond 48 m the cells are never smaller than 2 m.
- **Fine cells in a band along the reef, as the break reaches it.** At z = 0 the band turns fine
  at T0, a little before the face stands up, and at z a crest's travel later. Elsewhere the cells
  are two levels coarser.
- **Small drops and bubbles are removed** (fewer than 8 cells, every five steps once the band is
  fine). In the 20° run the splash after the lip landed pulled the time step down tenfold and
  took two thirds of its 11 hours. A peeling wave splashes all along its ride.
- **It saves its state every half second of wave** and starts from it with `RESUME=1`, so a stop
  by the heat watchdog costs at most that.
- **Output:** the surface every 0.05 s within the band, with the water's speed at each corner,
  for the viewer (`tools/cfd_surface.py`, then the **3D CFD** page); the water fraction on
  sections at z = 2, 6 and 10 m every 0.025 s, for `cases/v1-steep/measure.py`.

## Cost

Calibrated on the 20° run's log: about 7 to 8 µs per cell per step on one core.

| Run | Cells at the break | Cells | Memory | Where | Time |
|---|---|---|---|---|---|
| Smoke test, level 9 | 0.5 m | about 0.3 million | under 1 GB | laptop, one core | about 45 min |
| **Preview, level 11** | 0.125 m | 2 to 3 million | 3 to 5 GB | laptop, one core | **8 to 14 h** (to 18 h if the splash still drags the time step down) |
| Full, level 12 | 0.0625 m | about 30 million | about 35 GB | rented, 32 to 48 cores, MPI | 4 to 8 h, about 150 core-hours |

The full run does not fit the laptop: more memory than the Mac has (32 GB, of which OrbStack's VM
gets 16) and about six days on one core. A 48-core dedicated cloud machine costs roughly €1.2 to
€1.6 an hour (Hetzner CCX63, after its June 2026 prices), so the run and a check cost about €10
to €20. Max would create it in a project of its own, never on gogo, and delete it after.

## Steps

1. **Smoke test** (laptop, about 45 min, heavy: Max's go-ahead first). Level 9, the band wide and
   early (`band:85:150`, T0 5 s), to 13 s. Checks that the case compiles and runs, where and when
   the face stands up at z = 0 (which sets S0, S1 and T0 for the preview), that the break peels at
   about 4 m/s across, and that `RESUME=1` carries on from a stop: the first go is stopped by its
   time limit after 10 minutes, the second resumes.
   **Done 2026-12-18**, 53 minutes for 13 s of wave on one core, the Mac at nominal throughout:
   - **The restart works**, after one fix: a dump leaves out the bed's face fractions, so a
     restart first lost a third of the water. The case now makes them again from the bed, as
     Basilisk's `src/test/starting.c` does. The water then holds to 0.002% over the whole run
     (300,318 m³; 300,386 m³ by hand), across a stop and resume.
   - **It peels.** On the sections the wave runs onto the shelf as a steep front, goes past
     vertical and throws a small lip: at z = 2 m at about 10.2 s (landing by 10.6 s), at z = 6 m
     at about 12 s, and at z = 10 m the face is vertical at 13 s. Near the point of the V the
     crest peaks at 4.3 m/s across (expected 4.0).
   - **But at 0.5 m cells it breaks late.** The lip goes over about 25 m onto the shelf
     (s ≈ 130 to 137 m), where the water is under two cells deep, and the crest reaches 3 m above
     still water first. Farther along the arm the peel slows to about 2.7 m/s across, against
     4.0 expected. Both are what too-coarse cells do to a break, so neither is a result; the
     preview's 0.125 m cells are what can tell.
   - **Cost as calibrated:** 7.5 µs per cell per step; cells grew from 0.24 to 0.39 million,
     memory 0.4 GB; the time step stayed at 0.008 s (no splash at this size).

   **The preview's settings from it:** the crest reaches the top of the ramp (s = 105 m) at z = 0
   at about 7.5 s, and at 0.125 m it should break soon after, much earlier than here. So the band
   turns fine at **T0 = 7 s**, before the crest gets there, and covers **s = 95 to 145 m**, from
   the ramp to past the farthest landing seen here. It runs to **12.5 s**, about 3 s of peel after
   the first landing.

2. **Preview** (laptop, one night, heavy: Max's go-ahead first, on power). Level 11, about 1 s
   before the first landing and 3 s of peel: about 27 m of barrel along the reef. Then into the
   viewer, coloured by speed, with a channel shot looking back into the barrel:

   ```bash
   cases/v1-basilisk/run.sh 11 64800 --basin-peel 66 7 12.5 band:95:145 6:0.92
   ```

   If the heat watchdog or the time limit stops it, `RESUME=1` with the same line carries on from
   the last half second.
3. **Full run** (rented, if the preview is worth it). Level 12, built for MPI there; a 15-minute
   check that it splits across the cores, then the run. Only the surface and the sections are
   copied back. Then the tubes measured against the slices' and written up in
   [results.md](results.md).
