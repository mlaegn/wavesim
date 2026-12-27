import { listRuns, loadRunFromFiles, loadRunFromUrl, RUNS } from "./load";
import { carried, firstBreak, menuRuns, sameBox, type Pose } from "./menu";
import { openPool, parsePool, SLOW_PEEL, type Pool, type PoolBreak } from "./pool";
import { drawProfile } from "./profile";
import type { Run } from "./run";
import { listSlices, parseSliceHeader, sliceFromBuffers } from "./slice";
import { sectionOf, type Section } from "./tube";
import { breakColour, NORMAL_LENS, peelColour, RunView, SHOTS, type Overlay, type Preset, type Shot } from "./view";

function el<T extends HTMLElement>(id: string): T {
  const node = document.getElementById(id);
  if (!node) throw new Error(`missing #${id}`);
  return node as T;
}

const canvas = el<HTMLCanvasElement>("view");
const overlay = el("overlay");
const message = el("message");
const progress = el<HTMLProgressElement>("progress");
const controls = el("controls");
const info = el("info");
const facts = el("facts");
const credit = el("credit");
const legend = el("peel-legend");
const meta = el("meta");
const runsSelect = el<HTMLSelectElement>("runs");
const waves = el("waves");
const playButton = el<HTMLButtonElement>("play");
const scrub = el<HTMLInputElement>("scrub");
const clock = el("clock");
const speedSelect = el<HTMLSelectElement>("speed");
const exag = el<HTMLInputElement>("exag");
const exagOut = el("exag-out");
const foam = el<HTMLInputElement>("foam");
const tube = el<HTMLInputElement>("tube");
const tubeLabel = el("tube-label");
const shots = el("shots");
const lens = el<HTMLSelectElement>("lens");
const look = el<HTMLSelectElement>("look");
const speedLegend = el("speed-legend");
const speedFull = el("speed-full");
/** The height stretch chosen before a shot set it to 1, while a shot is shown. */
let stretchBefore: string | null = null;
/** Whether the look was chosen by hand; until then it follows the run. */
let lookChosen = false;
const infoToggle = el<HTMLButtonElement>("info-toggle");
const tubeNote = el("tube-note");
const zones = el<HTMLInputElement>("zones");
const mapKind = el<HTMLSelectElement>("mapkind");
const crop = el<HTMLInputElement>("crop");
const side = el<HTMLInputElement>("side");
const profilePanel = el("profile-panel");
const profileCanvas = el<HTMLCanvasElement>("profile");
const transect = el<HTMLInputElement>("transect");
const transectAt = el("transect-at");
const profileReadout = el("profile-readout");

let view: RunView | null = null;
/** The view last chosen by its button. */
let preset: Preset = "oblique";
let time = 0;
let playing = true;

function say(text: string, kind: "info" | "error" = "info"): void {
  overlay.hidden = false;
  overlay.classList.toggle("error", kind === "error");
  message.textContent = text;
}

function hideOverlay(): void {
  overlay.hidden = true;
  progress.hidden = true;
}

const fmt = (v: unknown, unit = "", digits = 1): string | null =>
  typeof v === "number" ? `${Number.isInteger(v) ? v : v.toFixed(digits)}${unit}` : null;

/** What one wave gives its surfers, as rows for the facts. */
function poolFacts(run: Run, pool: Pool): [string, string | null][] {
  const spec = run.header.waves.pool_spec as Record<string, unknown> | undefined;
  const best = pool.rides[0];
  // An export may stop before the run did.
  const ended = run.header.waves.run_end_s;
  const end = typeof ended === "number" ? ended : run.duration;
  const { nx, ny, dx, dy } = run.header;
  return [
    ["Pool", `${(nx * dx).toFixed(0)} × ${(ny * dy).toFixed(0)} m, ${fmt(spec?.depth_m, " m") ?? "?"} deep`],
    ["Wave, where it is made", fmt(run.header.waves.wave_height_m, " m")],
    ["Surfers on one wave", String(pool.riders)],
    ["Longest ride", best ? `${best.length.toFixed(0)} m in ${best.duration.toFixed(1)} s` : "none"],
    ["It peels at", best ? `${(best.length / best.duration).toFixed(1)} m/s` : null],
    ["Crest along the ride", best ? `${best.height.toFixed(1)} m` : null],
    ["Energy in the wave", pool.energyJ === null ? null : `${(pool.energyJ / 3.6e6).toFixed(1)} kWh`],
    ["Calm again after", pool.resetS === null ? `not by ${end.toFixed(0)} s` : `${pool.resetS.toFixed(0)} s`],
    ["Waves an hour", pool.wavesPerHour === null ? null : pool.wavesPerHour.toFixed(0)],
  ];
}

/** Say what the colours of a pool's break line mean. */
function showLegend(pool: Pool): void {
  const stops = [0, 0.25, 0.5, 0.75, 1].map((t) => peelColour(SLOW_PEEL + t * (pool.maxSpeed - SLOW_PEEL), pool.maxSpeed));
  el("peel-ramp").style.background = `linear-gradient(to right, ${stops.join(", ")})`;
  el("peel-slow").textContent = `${SLOW_PEEL}`;
  el("peel-fast").textContent = `${pool.maxSpeed} m/s`;
  el("peel-none").style.background = peelColour(null, pool.maxSpeed);
}

function showFacts(run: Run, pool: Pool | null): void {
  const h = run.header;
  const w = h.waves;
  const rows: [string, string | null][] = pool ? poolFacts(run, pool) : [
    ["Wave height", fmt(w.wave_height_m, " m")],
    ["Period", fmt(w.wave_period_s, " s")],
    ["Tide", fmt(w.tide_m, " m")],
    ["Wave-maker depth", fmt(w.maker_depth_m, " m")],
    ["Friction (Manning)", typeof w.manning === "number" && w.manning > 0 ? String(w.manning) : null],
    ["Grid", `${h.nx} × ${h.ny} · ${h.dx} m`],
    ["Frames", `${h.frame_count} (every ${fmt(w.frame_interval_s, " s") ?? "?"})`],
    ["Heading", `${Math.round(h.frame.x_bearing_deg)}° (waves travel)`],
  ];
  facts.replaceChildren();
  for (const [name, value] of rows) {
    if (value === null) continue;
    const dt = document.createElement("dt");
    dt.textContent = name;
    const dd = document.createElement("dd");
    dd.textContent = value;
    facts.append(dt, dd);
  }
  const s = h.source;
  const parts: string[] = [];
  if (s && typeof s.name === "string" && s.name) parts.push(`Bathymetry: ${s.name}`);
  if (s && typeof s.attribution === "string" && s.attribution) parts.push(`Credit: ${s.attribution}`);
  if (s && typeof s.datum === "string" && s.datum) parts.push(`Datum: ${s.datum}`);
  parts.push(`Model: ${typeof w.model === "string" ? w.model : "shallow water"}`);
  credit.textContent = parts.join(" · ");
  legend.hidden = !pool;
  if (pool) showLegend(pool);
  showInfo(true);
  infoToggle.hidden = false;
}

/** Show the facts panel or fold it away, as the Info button does. */
function showInfo(on: boolean): void {
  info.hidden = !on;
  infoToggle.setAttribute("aria-pressed", String(on));
}

/** The place nearest to `y` where a pool's wave breaks, if it does within a cell of there. */
function poolBreakAt(run: Run, pool: Pool, y: number): PoolBreak | null {
  const away = (p: PoolBreak) => Math.abs(p.y - y);
  const near = pool.breakLine.reduce<PoolBreak | null>((a, b) => (a && away(a) <= away(b) ? a : b), null);
  return near && away(near) <= run.header.dy ? near : null;
}

/** Where, when and how fast a pool's wave breaks along one line. */
function poolBreakText(p: PoolBreak | null, pool: Pool): string {
  if (!p) return "It does not break along this line.";
  const crest = p.height === null ? "" : `, its crest ${p.height.toFixed(1)} m above still water`;
  const speed =
    p.speed === null
      ? "It breaks all at once here"
      : `The break runs along at ${Math.abs(p.speed).toFixed(1)} m/s${Math.abs(p.speed) > pool.maxSpeed ? ", too fast to ride" : ""}`;
  return `It breaks at x = ${p.x.toFixed(0)} m after ${p.t.toFixed(1)} s, in ${p.depth.toFixed(1)} m of water${crest}. ${speed}.`;
}

/** What happened along one line over the whole run: where it got steepest and where it breaks. */
function wholeRun(run: Run, row: number): string {
  const { nx, dx } = run.header;
  const box = run.viewBox;
  const first = Math.ceil(box.x0 / dx);
  const last = Math.min(nx - 1, Math.floor(box.x1 / dx));
  const steep = run.steepnessMap();
  let best = { s: 0, i: first };
  for (let i = first; i <= last; i++) {
    const s = steep[row * nx + i] as number;
    if (s > best.s) best = { s, i };
  }
  const out: string[] = [];
  if (best.s > 0) {
    const deg = (Math.atan(best.s) * 180) / Math.PI;
    out.push(`Over the whole run it gets steepest at x = ${((best.i + 0.5) * dx).toFixed(0)} m (slope ${best.s.toFixed(2)}, ${deg.toFixed(0)}°).`);
  }
  const point = run.breakLine[row];
  if (run.breakLine.length > 0) {
    out.push(
      point
        ? `It breaks at x = ${point.x.toFixed(0)} m, in ${point.depth.toFixed(1)} m of water, ${point.height.toFixed(1)} m tall (the line on the water: where the wave is tallest)${
            point.slope !== undefined && point.surfSimilarity !== undefined
              ? `. The reef rises 1:${(1 / Math.max(point.slope, 1e-6)).toFixed(0)} there and the surf similarity is ${point.surfSimilarity.toFixed(2)}: the higher, the harder the bed forces the break and the further the lip throws (pale about 0.1, orange about 0.4, deep red 1 and above). On laboratory beaches waves spill below about 0.4 and plunge above it`
              : ""
          }.`
        : "It does not break along this line.",
    );
  }
  return out.join(" ");
}

/** Redraw the side view for the current time and the chosen line along the shore. */
function updateProfile(): void {
  if (!view || profilePanel.hidden) return;
  const run = view.run;
  const row = Number(transect.value);
  const y = (row + 0.5) * run.header.dy;
  transectAt.textContent = `y = ${y.toFixed(0)} m`;
  view.setTransect(y);
  const box = run.viewBox;
  const pool = view.pool;
  const inPool = pool && poolBreakAt(run, pool, y);
  const onReef = run.breakLine[row];
  const mark = inPool
    ? { x: inPool.x, colour: peelColour(inPool.speed, (pool as Pool).maxSpeed) }
    : onReef
      ? { x: onReef.x, colour: breakColour(onReef.surfSimilarity) }
      : null;
  const readout = drawProfile(profileCanvas, run, view.eta, view.breaking, row, box.x0, Math.min(run.shoreline + 40, box.x1), mark);
  const parts: string[] = [];
  if (readout.steepest) {
    const { slope, x, depth } = readout.steepest;
    const degrees = (Math.atan(slope) * 180) / Math.PI;
    parts.push(`Steepest face: slope ${slope.toFixed(2)} (${degrees.toFixed(0)}°) at x = ${x.toFixed(0)} m, ${depth.toFixed(1)} m deep.`);
  }
  // Where the breaking switch reads breaking at this instant is not said: on cells of a few metres
  // it reads late, while the wave is already losing height. Where it breaks comes from the
  // whole run, below.
  parts.push(pool ? poolBreakText(inPool, pool) : wholeRun(run, row));
  profileReadout.textContent = parts.filter(Boolean).join(" ");
}

/**
 * The sections of this pool's slices, from the slices the dev server lists: those made from a run
 * of the pool of this name. Only their headers are read for the rest.
 */
async function poolSections(name: string): Promise<Section[]> {
  const sections: Section[] = [];
  for (const slice of await listSlices()) {
    const root = `${RUNS}/${slice.split("/").map(encodeURIComponent).join("/")}`;
    try {
      const response = await fetch(`${root}/slice.json`);
      if (!response.ok) continue;
      const raw: unknown = await response.json();
      const header = parseSliceHeader(raw);
      if (header.wave.pool !== name || typeof header.wave.section !== "object") continue;
      const frames = await fetch(`${root}/${header.frames}`);
      if (!frames.ok) continue;
      const section = sectionOf(sliceFromBuffers(raw, await frames.arrayBuffer()), name);
      if (section) sections.push(section);
    } catch {
      // A slice that cannot be read is left out; the pool run is shown without it.
    }
  }
  return sections;
}

/**
 * How a wave is being looked at, kept through a switch to another of the menu's waves. In a shot of
 * the tube, `shot` says when and where that wave's tube is, and the camera moves with it to the
 * next one's; in the other views it stays where it is.
 */
interface Kept {
  preset: Preset;
  pose: Pose;
  time: number;
  firstBreak: number | null;
  shot: { time: number; at: [number, number, number] } | null;
  playing: boolean;
  info: boolean;
  map: string;
  row: string;
  stretchBefore: string | null;
}

/** What a switch still has to put back once the tube of the wave shown is there. */
let waiting: { kept: Kept; shown: RunView } | null = null;

/** When the tube is in the air in the view shown, and where the shot chosen looks; `null` outside the shots. */
function shotNow(shown: RunView, chosen: Preset): Kept["shot"] {
  const shots = isShot(chosen) ? shown.tubeShots : null;
  return shots && isShot(chosen) ? { time: shots.time, at: shots.places[chosen].target } : null;
}

const isShot = (p: Preset): p is Shot => (SHOTS as string[]).includes(p);

function keepView(shown: RunView): Kept {
  // Switched again before the tube came: what the first switch kept still holds.
  if (waiting?.shown === shown) return waiting.kept;
  return {
    preset,
    pose: shown.pose,
    time,
    firstBreak: shown.pool && firstBreak(shown.pool),
    shot: shotNow(shown, preset),
    playing,
    info: !info.hidden,
    map: mapKind.value,
    row: transect.value,
    stretchBefore,
  };
}

/** Look at the wave now shown as the one before it was looked at, at the same moment of its break. */
function putBack(kept: Kept, shown: RunView): void {
  const begins = shown.pool && firstBreak(shown.pool);
  shown.pose = kept.pose;
  seek(kept.time + (begins !== null && kept.firstBreak !== null ? begins - kept.firstBreak : 0));
  setPlaying(kept.playing);
  showInfo(kept.info);
  stretchBefore = kept.stretchBefore;
  transect.value = kept.row;
  if (kept.map !== "height" || shown.run.waveHeight() !== null) {
    mapKind.value = kept.map;
    shown.setOverlay(kept.map as Overlay);
  }
  updateProfile();
  waiting = kept.shot ? { kept, shown } : null;
}

/** The rest of a switch made in a shot of the tube: beside this wave's tube, as it was beside the last one's. */
function putBackShot(shown: RunView): void {
  if (waiting?.shown !== shown) return;
  const { kept } = waiting;
  waiting = null;
  const shot = shotNow(shown, kept.preset);
  if (!shot || !kept.shot) return;
  preset = kept.preset;
  shown.setPreset(preset);
  shown.pose = carried(kept.pose, kept.shot.at, shot.at);
  seek(kept.time - kept.shot.time + shot.time);
}

/** Lay the tube from this pool's slices into the view, if there are any. */
async function addTube(loaded: Run, shown: RunView): Promise<void> {
  const half = parsePool(loaded);
  const spec = loaded.header.waves.pool_spec;
  const name = typeof spec === "object" && spec !== null && "name" in spec ? spec.name : null;
  if (!half || typeof name !== "string") return;
  const sections = await poolSections(name);
  if (view !== shown || sections.length === 0) return;
  shown.setTube({
    sections,
    line: half.breakLine,
    mirrorWidth: half.mirrored ? loaded.header.ny * loaded.header.dy : null,
  });
  shown.setTubeShown(tube.checked);
  putBackShot(shown);
  showLook();
  tubeLabel.hidden = false;
  shots.hidden = false;
  tubeNote.hidden = false;
  const ys = sections.map((s) => Math.round(s.breakY)).sort((a, b) => a - b);
  tubeNote.textContent =
    `Tube: from ${sections.length} side view${sections.length > 1 ? "s" : ""} of the break (${ys.join(", ")} m from the centre line), ` +
    "each placed along the break line at the moment the pool run breaks there; between them the shape is blended, not computed. " +
    "The whitewater after the lip lands is drawn, not computed.";
}

/** Show a run; `keep` to look at it as the run before it, if the two are pools of one size. */
function setRun(loaded: Run, label: string, keep = false): void {
  const { run, pool } = openPool(loaded);
  const kept = keep && view?.pool && pool && sameBox(view.run, run) ? keepView(view) : null;
  waiting = null;
  view?.dispose();
  view = new RunView(canvas, run, pool);
  time = run.start;
  scrub.min = String(run.start);
  scrub.max = String(run.duration);
  scrub.value = String(run.start);
  view.setExaggeration(Number(exag.value));
  // A pool opens in the studio look, a coast in the water look, unless a look was chosen by hand.
  if (!lookChosen) look.value = view.pool ? "studio" : "water";
  showLook();
  stretchBefore = null;
  preset = "oblique";
  view.setPreset(preset);
  view.setFoam(foam.checked);
  view.setZones(zones.checked);
  view.setCrop(crop.checked);
  mapKind.value = "none";
  view.setOverlay("none");
  (mapKind.options[1] as HTMLOptionElement).disabled = run.waveHeight() === null;
  const box = run.viewBox;
  transect.min = String(Math.ceil(box.y0 / run.header.dy));
  transect.max = String(Math.floor(box.y1 / run.header.dy) - 1);
  transect.value = String(Math.round((Number(transect.min) + Number(transect.max)) / 2));
  profilePanel.hidden = !side.checked;
  showFacts(run, pool);
  tubeLabel.hidden = true;
  shots.hidden = true;
  tubeNote.hidden = true;
  const made = pool && fmt(run.header.waves.wave_height_m, " m wave");
  meta.textContent = `${label} · ${made ? `${made} · ` : ""}${run.header.nx} × ${run.header.ny} cells`;
  markRun(label);
  controls.hidden = false;
  hideOverlay();
  setPlaying(true);
  if (kept) putBack(kept, view);
  void addTube(loaded, view);
}

/** Show which run is open, in the list and among the menu's waves. */
function markRun(name: string): void {
  if ([...runsSelect.options].some((o) => o.value === name)) runsSelect.value = name;
  for (const b of waves.querySelectorAll("button")) b.setAttribute("aria-pressed", String(b.dataset.run === name));
}

function onProgress(got: number, total: number, what: string): void {
  progress.hidden = false;
  progress.value = got / total;
  message.textContent = `Loading ${what}… ${(got / 1e6).toFixed(0)} of ${(total / 1e6).toFixed(0)} MB`;
}

/** Counts the loads, so that one overtaken by a later one is dropped when it ends. */
let loads = 0;

async function load(task: (progress: typeof onProgress) => Promise<Run>, label: string, keep = false): Promise<void> {
  const mine = ++loads;
  try {
    say("Loading run…");
    const run = await task((...now) => {
      if (mine === loads) onProgress(...now);
    });
    if (mine === loads) setRun(run, label, keep);
  } catch (e) {
    if (mine !== loads) return;
    progress.hidden = true;
    say(e instanceof Error ? e.message : String(e), "error");
  }
}

function openByName(name: string, keep = false): Promise<void> {
  const base = /^(https?:)?\/\//.test(name) || name.startsWith("/") ? name : `${RUNS}/${name.split("/").map(encodeURIComponent).join("/")}`;
  const url = new URL(location.href);
  url.searchParams.set("run", name);
  history.replaceState(null, "", url);
  return load((progress) => loadRunFromUrl(base, progress), name, keep);
}

// Playback ---------------------------------------------------------------------------

function seek(t: number): void {
  if (!view) return;
  time = Math.min(Math.max(t, view.run.start), view.run.duration);
  view.setTime(time);
  updateProfile();
  scrub.value = String(time);
  clock.textContent = `${time.toFixed(1)} / ${view.run.duration.toFixed(0)} s`;
}

function setPlaying(on: boolean): void {
  playing = on;
  playButton.textContent = on ? "Pause" : "Play";
}

let last = performance.now();
function frame(now: number): void {
  const dt = Math.min((now - last) / 1000, 0.1);
  last = now;
  if (view) {
    if (playing) {
      const { start, duration: end } = view.run;
      const next = time + dt * Number(speedSelect.value);
      seek(next >= end ? start + (next - end) : next);
    }
    view.fly(held, dt);
    view.render();
  }
  requestAnimationFrame(frame);
}

// Controls ---------------------------------------------------------------------------

playButton.addEventListener("click", () => setPlaying(!playing));
scrub.addEventListener("input", () => {
  setPlaying(false);
  seek(Number(scrub.value));
});
exag.addEventListener("input", () => {
  exagOut.textContent = exag.value;
  view?.setExaggeration(Number(exag.value));
});
foam.addEventListener("change", () => view?.setFoam(foam.checked));
tube.addEventListener("change", () => view?.setTubeShown(tube.checked));
zones.addEventListener("change", () => view?.setZones(zones.checked));
mapKind.addEventListener("change", () => view?.setOverlay(mapKind.value as Overlay));
crop.addEventListener("change", () => view?.setCrop(crop.checked));
side.addEventListener("change", () => {
  profilePanel.hidden = !side.checked || !view;
  updateProfile();
});
transect.addEventListener("input", updateProfile);
for (const b of document.querySelectorAll<HTMLButtonElement>("button[data-view]")) {
  b.addEventListener("click", () => {
    if (!view) return;
    preset = b.dataset.view as Preset;
    waiting = null;
    const shot = isShot(preset) ? view.tubeShots : null;
    if (shot) {
      // The tube is drawn true to size: stretched, it would stand twice as tall as it is wide. The
      // stretch chosen before is put back on leaving the shots.
      if (stretchBefore === null) stretchBefore = exag.value;
      exag.value = "1";
      exagOut.textContent = "1";
      view.setExaggeration(1);
      // At the moment the lip is in the air there, paused, and at a quarter speed once played, so
      // the barrel takes a few seconds to peel past rather than one. The facts and the side view
      // fold away, as they would stand over the wave.
      setPlaying(false);
      seek(shot.time);
      speedSelect.value = "0.25";
      showInfo(false);
      side.checked = false;
      profilePanel.hidden = true;
    } else {
      if (stretchBefore !== null) {
        exag.value = stretchBefore;
        exagOut.textContent = stretchBefore;
        view.setExaggeration(Number(stretchBefore));
        stretchBefore = null;
      }
      view.setLens(NORMAL_LENS);
      if (speedSelect.value === "0.25") speedSelect.value = "2";
      showInfo(true);
    }
    view.setPreset(preset);
    lens.value = String(Math.round(view.lens));
    if (![...lens.options].some((o) => o.value === lens.value)) lens.value = String(NORMAL_LENS);
  });
}
lens.addEventListener("change", () => view?.setLens(Number(lens.value)));
look.addEventListener("change", () => {
  lookChosen = true;
  showLook();
});

/** Apply the look chosen, and show the studio look's colour bar with it. */
function showLook(): void {
  const studio = look.value === "studio";
  view?.setStudio(studio);
  speedLegend.hidden = !studio || !view;
  if (view) speedFull.textContent = `${view.fullSpeed.toFixed(1)} m/s`;
}
infoToggle.addEventListener("click", () => showInfo(info.hidden !== false));

// W A S D move the camera along the water, Q E down and up, for as long as they are held.
const held = new Set<string>();
const flyKeys = new Set(["w", "a", "s", "d", "q", "e"]);
window.addEventListener("keydown", (e) => {
  if (e.metaKey || e.ctrlKey || e.altKey) return;
  if (e.target instanceof HTMLElement && /^(INPUT|SELECT|TEXTAREA)$/.test(e.target.tagName)) return;
  const k = e.key.toLowerCase();
  if (flyKeys.has(k)) held.add(k);
});
window.addEventListener("keyup", (e) => held.delete(e.key.toLowerCase()));
window.addEventListener("blur", () => held.clear());
runsSelect.addEventListener("change", () => void openByName(runsSelect.value));

window.addEventListener("keydown", (e) => {
  if (!view || (e.target instanceof HTMLElement && /^(INPUT|SELECT)$/.test(e.target.tagName) && e.key !== " ")) return;
  const step = view.run.header.times.length > 1 ? (view.run.header.times[1] as number) - (view.run.header.times[0] as number) : 1;
  if (e.key === " ") {
    e.preventDefault();
    setPlaying(!playing);
  } else if (e.key === "ArrowRight") {
    setPlaying(false);
    seek(time + step);
  } else if (e.key === "ArrowLeft") {
    setPlaying(false);
    seek(time - step);
  } else if (e.key === "Home") {
    seek(view.run.start);
  }
});

// The bar at the top wraps on a narrow window: the facts stay under it, whatever its height.
const topBar = document.querySelector<HTMLElement>(".bar.top");
if (topBar) {
  new ResizeObserver(() => document.documentElement.style.setProperty("--top-bar", `${topBar.offsetHeight}px`)).observe(topBar);
}

window.addEventListener("resize", () => {
  view?.resize();
  updateProfile();
});

// Files ------------------------------------------------------------------------------

el<HTMLInputElement>("files").addEventListener("change", (e) => {
  const files = Array.from((e.target as HTMLInputElement).files ?? []);
  if (files.length) void load(() => loadRunFromFiles(files), "local files");
});
window.addEventListener("dragover", (e) => {
  e.preventDefault();
  overlay.hidden = false;
  overlay.classList.add("drag");
});
window.addEventListener("dragleave", (e) => {
  if (e.relatedTarget === null) {
    overlay.classList.remove("drag");
    if (view) hideOverlay();
  }
});
window.addEventListener("drop", (e) => {
  e.preventDefault();
  overlay.classList.remove("drag");
  const files = Array.from(e.dataTransfer?.files ?? []);
  if (files.length) void load(() => loadRunFromFiles(files), "local files");
  else if (view) hideOverlay();
});

// Start ------------------------------------------------------------------------------

declare global {
  interface Window {
    /** For tests and screenshots. */
    wavesim: { seek: (t: number) => void; pause: () => void; view: () => RunView | null };
  }
}
window.wavesim = { seek, pause: () => setPlaying(false), view: () => view };

async function start(): Promise<void> {
  // On a phone the side view would cover the water.
  if (window.matchMedia("(max-width: 640px)").matches) side.checked = false;
  const names = await listRuns();
  runsSelect.replaceChildren(...names.map((n) => new Option(n, n)));
  runsSelect.hidden = names.length === 0;
  const menu = menuRuns(names);
  waves.hidden = menu.length < 2;
  waves.replaceChildren(
    ...menu.map(({ wave, run }) => {
      const b = document.createElement("button");
      b.type = "button";
      b.textContent = wave.label;
      b.title = wave.about;
      b.dataset.run = run;
      b.setAttribute("aria-pressed", "false");
      b.addEventListener("click", () => void openByName(run, true));
      return b;
    }),
  );
  const wanted = new URL(location.href).searchParams.get("run");
  const first = wanted ?? names[0];
  if (first) {
    if (names.includes(first)) runsSelect.value = first;
    await openByName(first);
  } else {
    say("No runs found. Run `wavesim run` first, or drop run.json, bed.f32 and frames.f32 here.");
  }
}

requestAnimationFrame(frame);
void start();
