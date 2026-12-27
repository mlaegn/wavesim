# The viewer

`viewer/` replays wavesim's runs and slices in the browser, in Vite, TypeScript and Three.js. It needs Node 20 or newer and WebGL2. How to make the runs it shows is in [usage.md](usage.md).

- [View a run](#view-a-run)
- [The menu of waves](#the-menu-of-waves)
- [Side view of a break](#side-view-of-a-break)
- [A pool's tube in 3D](#a-pools-tube-in-3d)

## View a run

```bash
cd viewer
npm install
npm run dev
```

Open the address it prints (http://localhost:5173). The dev server lists every run in `out/` (set `WAVESIM_RUNS` to use another folder), and `?run=pipeline` opens one directly. You can also drop `run.json`, `bed.f32` and `frames.f32` onto the page, or use **Open files…**.

The page draws the bed as terrain and the surface as a mesh displaced by the stored `eta`, re-uploaded every frame. Between stored frames it interpolates with a cubic, because a straight line between frames 2 s apart cuts the crest of a 14 s wave by 10%.

**What it shows.**

- **Only the sea.** The strip seaward of the wave-maker exists for the numerics (the source radiates both ways, and the sponge absorbs the seaward half), so the viewer hides it. **Sea only** switches that off, and **Model zones** marks the wave-maker line and the sponge.
- **Foam where the model says the wave breaks.** The solver writes a `breaking` field for each frame, and the foam follows it. Runs without that field fall back to a slope rule.
- **Side view.** A chart of one line across the break: the bed, the water, and the surface coloured by how close to breaking it is, with the steepest face marked and a readout. A yellow line in the 3D view shows where it is taken; the slider moves it along the shore. Besides the instantaneous values it reports, for that line over the whole run, where it gets steepest and where it breaks.
- **Where and how it breaks.** A line on the water marks the break point of every row along the shore, coloured by its surf-similarity number, which says how hard the bed forces the break: pale near 0.1 (the gentlest spilling), orange near 0.4 (where laboratory waves turn from spilling to plunging), deep red at 1 and above (the hollowest plunging). The scale is continuous: the names are only the laboratory's landmarks on it. The side view marks the break point on its line and says how deep the water is there, how tall the wave, how steeply the reef rises and the number.
- **Maps.** A colour overlay of what happened over the whole run: **wave height** (crest to trough, wave by wave, yellow for low to red for the tallest) or **how steep** (the steepest the surface ever got, clear below a slope of 0.06 and full red at 0.4). There is no map of the breaking switch any more: on cells of a few metres it reads late, while the wave is already losing height, and so showed only the shore break at Pipeline.
- **Cameras.** *Oblique* along the break, *Top*, and *Beach*, a surf-cam view from the waterline looking out along the lineup. A pool with slices has three more, of its tube ([below](#a-pools-tube-in-3d)). Each places the camera once; from there it is free. Drag to look round, scroll to zoom towards what the pointer is on, double-click the water or the wave to turn round that point from then on, and W A S D to move along the water (Q and E down and up), faster the further the camera is from what it looks at. **Lens** is wide (70°), normal (42°) or long (26°, a surf photographer's, which brings a far wave close without the distortion of standing near it).
- **Look.** *Studio* (the default for a pool; a coast opens in *Water*, until a look is chosen by hand), after the way CFD renders of surf show a wave: the surface alone on black, coloured by how fast the water moves, as a share of the offshore wave speed, from a dark navy where it is still through blue and cyan to near white at 1.3 times the wave speed, which only the thrown lip reaches; a colour bar gives the scale in m/s. In the tube the speed is the slices'; elsewhere it is estimated from the surface's height and the depth, as shallow-water theory gives it for a wave running one way (u = η√(g/h)), which the bar's note says. The wave is brighter where it turns away from the eye, so its outline shows; the inside of the tube is near black; the brightest parts glow a little; and a grid is laid on the wave a fifth of its height apart: lines across it, in the planes it runs in, which follow each profile round the tube, and lines along it, at fixed heights on the face and at fixed distances on the gentle slopes, faint on still water. Spray flies off the lip and the whitewater's crest, drawn, not computed: drops thrown forward with the wave and up, falling under gravity for 0.8 s. Away from the camera the surface fades into the dark, from two and a half times as far as what the camera looks at (at least 80 m); the bed is drawn dark, so it does not show under the opaque water but land on a coast does, and the pool's edge is a faint line. *Water* looks like water: see-through to the bed, the sky in it, ripples, and the face deep green from low down. The marks on the water fade out as the camera comes within 90 m of what it looks at, and are gone within 30 m, so they do not stand in front of the wave.
- **Controls.** Play and pause (space), scrub, step by a frame (arrow keys), speed from ¼× to 8×, and a **Height ×** slider (default 4) that stretches heights so small waves show. **Info** folds the facts panel away.

`npm run build` makes a static site in `viewer/dist`, which works from any folder of a web server. It contains no runs, which are large and git-ignored: put exported ones in `runs/<name>` beside its `index.html`, and name them in `runs/index.json`: `{ "runs": ["basin-a"], "slices": [] }`.

## The menu of waves

**Mellow**, **Barrel** and **Heavy**, at the top of the page, switch between the pool's waves ([pool/wave-menu.md](pool/wave-menu.md)), in about half a second on the laptop. They show when at least two of the three runs are listed: `pool/menu-mellow-4m`, `pool/basin-a-big` and `pool/menu-heavy` (or exports of them). Which run stands for which wave is the list at the top of `viewer/src/menu.ts`. The wedge has no button: it is the barrel's peak in the middle of the pool.

A switch keeps how the wave is looked at, so the waves compare like for like:

- **The moment** is the same counted from when each wave first breaks, not from the start of the run.
- **The camera** stays where it is, moved by hand or not. In **Channel**, **Drone** and **Shoulder** it goes along to the next wave's tube, at the same distance, height and lens, and the moment is counted from that tube. So the mellow wave, 1.2 m against 2.2 m, looks as much smaller as it is. Pressing the shot's button again frames the wave by its own size, which makes them all look equally big.
- **The rest** too: playing or paused, the height stretch, the map, the side view's line and whether the facts are open.

The studio look's colours are a share of each wave's own speed, so the same blue is a slower water in the mellow pool; the colour bar gives its m/s. A run opened from the list starts afresh.

## Side view of a break

To watch a slice, start the viewer (see [View a run](#view-a-run)) and open **Side view of a break**, or http://localhost:5173/slice.html. The page holds a still camera on the break at true proportions while the wave runs in (or shows the whole tank, height stretched), colours the surface by how fast the water moves against the wave's own speed (pale when still, white at 0.6, red where it outruns the wave, which is where the lip is thrown), and plays at down to a thirtieth of real time: the plunge itself lasts about a second. **Watch the break slowly** jumps there. Beside it are when and where the face stood vertical, where the lip landed and the size of the tube.

## A pool's tube in 3D

When a pool run has slices (they are found by the pool's name among the slices the viewer lists), the viewer lays the tube along the break line: each row of it takes the slice nearest it, or a blend of the two either side, at the same moment of its own break, so the tube peels along the reef as fast as the pool run's break, and the pool run's surface under it is hidden.

Ahead of its break each row shows the slice's wave coming in, in a window that follows its crest and reaches at least two metres past where the lip lands, so the face is as sharp as the slice's rather than a few cells of the pool run's. A row's points are spaced as the slice's own nodes are, dense where the surface bends, and once the lip is thrown its tip is the same point of every row, so neighbouring rows, whose lips are a few hundredths of a second apart, join tip to tip rather than leaving a row of teeth under the lip.

Where the slice stops, once the lip has landed, the row goes on for 2.5 s as whitewater: the tube fills, a low roller of streaky foam runs shoreward at a bore's speed, thins, and sinks into the pool run's surface. White is drawn only on the lip's thrown edge, growing as the lip is thrown, and in the whitewater: the curling water behind the edge stays green, however fast it moves. Inside the tube the water is darker, with a soft edge from its mouth. Where the water stands steep it is drawn as a wall of deeper green, and seen from low down every crest, the pool run's too, is deeper green rather than lighter, since the eye looks through more water there; from above, crests stay lighter so the wave pattern reads.

Each row eases into the pool run's surface at its ends and shares its colouring, and the band fades in from its edges across the rows too. The pool run's surface under it is hidden by how much the band covers each cell, read smoothly between cells and faded out as the band fades in, so the two together are as see-through as the water alone and the band's edge, at an angle to the cells, shows no staircase. Small ripples, drawn, not computed, run over the water and the face within about 100 m of the camera. **Tube** switches it off.

Three shots look at it, paused at true scale while the middle slice's lip is in the air, at ¼ speed once played so the barrel takes a few seconds to peel past, with the facts and the side view folded away and the height stretch set to 1 (put back on leaving them): **Channel**, as a surf photographer would take it, from beside the break in front of the wave, 8 crests ahead and 5.6 out, at eye height with a long lens, so the barrel shows with the whitewater behind it; **Drone**, from 7 m up (for a 2.5 m crest, less for a smaller one) ahead of the curl, looking down into it; and **Shoulder**, on the water 9 m ahead and 2.5 m out with a wide lens. From each the camera is free, as with the other views, and does not follow the wave. Moved by hand it stays a little above the water under it; as the run plays, a wave may roll over it. Close to the water the clipping planes move in with the camera, so it can come within a metre of the wave.

Between slices the shape is blended, not computed, each section is laid straight along the wave's heading at its break, and the whitewater is drawn, not computed; the page says so. The spray off the lip and the whitewater is drawn, not computed, as under **Look** above. A pool's foam is softened over a few cells, so a break line at an angle to the grid does not show as a staircase.

## A wave computed in 3D

**3D CFD** (http://localhost:5173/cfd.html) shows the water surface of a 3D two-phase run, water and air, as Basilisk computed it: the lip, the tube and the splash where the lip lands are the run's own, not drawn. Two runs so far. The 3D peel of [pool/results.md](pool/results.md) ("The floor in 3D: the peel"): the 1 in 6 floor with its depth lines at 20° to the crest, on a strip 16 m wide between mirror walls, 8 m deep, the cells 6.3 cm around the break and 25 cm elsewhere; it wrote the surface every 0.2 s from 10 to 12.4 s, so it plays as 13 frames, not smoothly. And the level-11 preview of basin A big's reef at 66° ([pool/cfd-run.md](pool/cfd-run.md)), cells of 12.5 cm along the reef, the surface every 0.05 s from 6.5 to 12.5 s: a barrel that throws and peels away from the V's point.

It is drawn in the studio look, on black with a faint grid and a glow, with still water around it to the horizon. A run that saved only a band along its reef has its surface let down into that still water over the band's last 8 to 10 m, and its colour over 12 to 20 m, so its cut edges do not show. The run saved nothing beyond the band, so from high up the wave still ends there, softly. Drops of spray are drawn as soft round dots, as big as the drops the run computed. A run that saved the water's speed with its surface (`basin-peel.c`, [pool/cfd-run.md](pool/cfd-run.md)) is coloured by it, as a share of the wave's speed offshore, as the main viewer's studio look is; the 20° run saved none, so it is coloured by height above the still water. Since the walls are mirrors, the water beyond each is the strip's mirror image, and **Width** lays 2 or 4 mirrored copies side by side. At 20° the break line runs at only about 11° to the crest, so the strip closes out within half a second and there is no open barrel to look into from the shoulder: the page opens **End on**, at the frame part way in (11.4 s here) where the lip is in the air, looking along the strip at the last wall, which cuts the tube. **From the shore** and **Above** look at the whole strip. For a run on a reef that turns only part of the way across (`basin-peel.c`, one arm of a V), **Width** offers that arm or both arms (both, at first, so the V's point is water and not the run's edge), the first button is **Channel**, looking back into the barrel from ahead of the peel; each shot is placed from where the barrel is in the frame shown (the front of the fastest water), so pressing it again later in the run finds the barrel again, and the camera stays put while it plays; a narrow window widens a shot's lens so it keeps its width. The facts give the peel speed a straight reef has exactly, the wave's speed over sin(angle). The page states the run's size: for a pool, halve the lengths and divide times by √2.

Converting a run's surface for the page (about half a minute for 13 frames, 90 MB; two and a half minutes for the preview's 121):

```bash
uv run -q --python 3.12 --with numpy --with scipy python tools/cfd_surface.py \
    out/basilisk-pool-peel20-c10at10-6to0.96-L12 out/cfd/peel20-L12
```

`tools/cfd_surface.py` reads `case.json` and Basilisk's `facets-<t>.txt` (`output_facets`, one polygon per cut cell; `basin-peel.c` adds the water's speed to each line, and under MPI writes one file per process, `facets-<t>-<rank>.txt`) and writes `cfd.json` and one mesh per frame: the polygons cut into triangles, corners within a quarter of the finest cell joined (by distance, in chains) so the surface shades smoothly (their speeds averaged). Neighbouring cells' facets are cut separately and do not always meet, so corners on open edges within 0.7 of a cell are stitched together too, and small gaps left (up to 16 edges, under a metre round) are filled: through them the lip showed the black sky as dark specks. The water is turned to face out. Pieces under a metre across come out of the mesh: those facing out are drops, kept as balls (centre, radius, speed); those facing in are bubbles under the water, left out. The rest is smoothed (Taubin's filter, which does not shrink it), so the cells no longer show as steps; corners on an open edge stay put, since neighbouring cells' facets do not always meet and moving their edges opens cracks. The viewer lists every folder holding a `cfd.json`.

