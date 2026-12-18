/**
 * The 3D CFD page: a Basilisk run's water surface, frame by frame, in the studio look of the
 * main viewer (on black, lit from above, a bright rim, a grid, a glow on the brightest parts).
 * Coloured by the water's speed against the wave's, as the main viewer's studio look is, when
 * the run wrote speeds (basin-peel.c); by height above the still water when it did not
 * (pool-peel.c).
 */
import * as THREE from "three";
import { OrbitControls } from "three/examples/jsm/controls/OrbitControls.js";
import { EffectComposer } from "three/examples/jsm/postprocessing/EffectComposer.js";
import { OutputPass } from "three/examples/jsm/postprocessing/OutputPass.js";
import { RenderPass } from "three/examples/jsm/postprocessing/RenderPass.js";
import { UnrealBloomPass } from "three/examples/jsm/postprocessing/UnrealBloomPass.js";
import { type CfdRun, copyAcross, floorAt, meshFromBuffer, parseCfd, shiftAt } from "./cfd";
import { RUNS } from "./load";

function el<T extends HTMLElement>(id: string): T {
  const node = document.getElementById(id);
  if (!node) throw new Error(`missing #${id}`);
  return node as T;
}

const canvas = el<HTMLCanvasElement>("view");
const choose = el<HTMLSelectElement>("cfds");
const message = el("message");
const controlsBar = el("controls");
const playButton = el<HTMLButtonElement>("play");
const scrub = el<HTMLInputElement>("scrub");
const clock = el("clock");
const speedSelect = el<HTMLSelectElement>("speed");
const copiesSelect = el<HTMLSelectElement>("copies");
const facts = el("facts");
const now = el("now");
const legendTitle = el("legend-title");
const legendTop = el("top-height");

/** The height that gets the brightest colour: a little above the wave's crest. */
const TOP_M = 3;
/** The share of the wave's speed that gets the brightest colour, as in the main viewer. */
const FULL_SHARE = 1.3;

const VERTEX = /* glsl */ `
attribute float speed;
varying vec3 vWorld;
varying vec3 vNormal;
varying float vSpeed;
void main() {
  vSpeed = speed;
  vec4 world = modelMatrix * vec4(position, 1.0);
  vWorld = world.xyz;
  // A mirrored copy is a reflection, which is its own inverse transpose.
  vNormal = normalize(mat3(modelMatrix) * normal);
  gl_Position = projectionMatrix * viewMatrix * world;
}
`;

const FRAGMENT = /* glsl */ `
uniform vec3 uKey;
uniform float uTop;
uniform float uGrid;
uniform float uFade;
uniform float uBySpeed;   // 1: colour by speed; 0: by height
uniform float uFullSpeed; // the speed that gets the brightest colour, m/s
varying vec3 vWorld;
varying vec3 vNormal;
varying float vSpeed;
vec3 ramp(float t) {
  t = clamp(t, 0.0, 1.0);
  // The main viewer's stops, in linear light.
  vec3 c0 = vec3(0.002, 0.012, 0.032);
  vec3 c1 = vec3(0.008, 0.07, 0.19);
  vec3 c2 = vec3(0.03, 0.38, 0.66);
  vec3 c3 = vec3(0.62, 0.9, 1.0);
  return t < 0.35 ? mix(c0, c1, t / 0.35) : t < 0.7 ? mix(c1, c2, (t - 0.35) / 0.35) : mix(c2, c3, (t - 0.7) / 0.3);
}
float gridLine(float f) {
  float w = fwidth(f);
  float line = 1.0 - smoothstep(0.0, 1.2, abs(fract(f + 0.5) - 0.5) / max(w, 1e-4));
  return line * (1.0 - smoothstep(0.2, 0.45, w));
}
void main() {
  vec3 n = normalize(vNormal);
  // The water's own side, seen through a gap in the surface: dark.
  float inside = gl_FrontFacing ? 1.0 : 0.25;
  if (!gl_FrontFacing) n = -n;
  vec3 v = normalize(cameraPosition - vWorld);
  float h = vWorld.y;
  float t = smoothstep(0.05, 2.2, h);
  float key = max(dot(n, uKey), 0.0);
  float rim = pow(1.0 - clamp(dot(n, v), 0.0, 1.0), 3.0);
  float shade = uBySpeed > 0.5 ? vSpeed / uFullSpeed : h / uTop;
  vec3 col = ramp(shade) * (0.45 + 0.75 * key) + vec3(0.04, 0.35, 0.6) * rim * t;
  // Lines across the strip follow each profile round the tube; lines along it are at fixed
  // heights on the face and at fixed distances on the gentle slopes.
  float gentle = smoothstep(0.6, 0.85, n.y);
  float lines = max(gridLine(vWorld.z / uGrid), mix(gridLine(h / uGrid), gridLine(vWorld.x / uGrid), gentle));
  col += vec3(0.1, 0.55, 0.85) * lines * (0.035 + 0.6 * t);
  col *= inside * (1.0 - smoothstep(0.55 * uFade, uFade, length(cameraPosition - vWorld)));
  gl_FragColor = vec4(col, 1.0);
  #include <colorspace_fragment>
}
`;

const renderer = new THREE.WebGLRenderer({ canvas, antialias: true });
renderer.setPixelRatio(Math.min(window.devicePixelRatio, 2));
renderer.setClearColor(0x000000, 1);
const scene = new THREE.Scene();
const camera = new THREE.PerspectiveCamera(42, 1, 0.1, 2000);
const controls = new OrbitControls(camera, canvas);
controls.enableDamping = true;
controls.zoomToCursor = true;
controls.zoomSpeed = 1.6;

const composer = new EffectComposer(renderer, new THREE.WebGLRenderTarget(1, 1, { type: THREE.HalfFloatType, samples: 4 }));
composer.addPass(new RenderPass(scene, camera));
const bloom = new UnrealBloomPass(new THREE.Vector2(1, 1), 0.3, 0.15, 0.85);
composer.addPass(bloom);
composer.addPass(new OutputPass());

const uniforms = {
  uKey: { value: new THREE.Vector3(0.55, 0.7, 0.45).normalize() },
  uTop: { value: TOP_M },
  uGrid: { value: 0.5 },
  uFade: { value: 200 },
  uBySpeed: { value: 0 },
  uFullSpeed: { value: 10 },
};
const surfaceMaterial = new THREE.ShaderMaterial({
  vertexShader: VERTEX,
  fragmentShader: FRAGMENT,
  uniforms,
  side: THREE.DoubleSide,
});
const floorMaterial = new THREE.MeshLambertMaterial({ color: 0x14181c, side: THREE.DoubleSide });
scene.add(new THREE.HemisphereLight(0x8fb4cc, 0x101418, 1.2));
const sun = new THREE.DirectionalLight(0xffffff, 1.2);
sun.position.copy(uniforms.uKey.value).multiplyScalar(100);
scene.add(sun);

/** Everything drawn for one run, replaced when another is chosen. */
const world = new THREE.Group();
scene.add(world);

let run: CfdRun | null = null;
let geometries: (THREE.BufferGeometry | null)[] = [];
let surfaces: THREE.Mesh[] = [];
let frame = 0;
let playing = false;
let clockTime = 0;
let last = 0;
let token = 0;

function floorGeometry(r: CfdRun): THREE.BufferGeometry {
  const x1 = r.profile[r.profile.length - 1]![0];
  const nx = Math.ceil(x1);
  const width = r.turnedToM ?? r.widthM;
  const nz = Math.max(2, Math.ceil(width / 0.5));
  const geometry = new THREE.PlaneGeometry(1, 1, nx, nz);
  const p = geometry.attributes.position as THREE.BufferAttribute;
  for (let i = 0; i < p.count; i++) {
    const x = (p.getX(i) + 0.5) * x1;
    const z = (p.getY(i) + 0.5) * width;
    p.setXYZ(i, x, floorAt(r, x, z), z);
  }
  geometry.computeVertexNormals();
  return geometry;
}

/** The strip and its mirror copies across, centred on the peak at z = 0 when mirrored. */
function layCopies(): void {
  if (!run) return;
  for (const s of surfaces) world.remove(s);
  world.children
    .filter((c) => c.userData.copy)
    .forEach((c) => {
      world.remove(c);
      (c as THREE.Mesh).geometry.dispose();
    });
  surfaces = [];
  const n = Number(copiesSelect.value);
  const first = n === 1 ? 0 : -n / 2;
  const floor = floorGeometry(run);
  for (let k = first; k < first + n; k++) {
    const { offset, sign } = copyAcross(k, run.turnedToM ?? run.widthM);
    const surface = new THREE.Mesh(geometries[frame] ?? new THREE.BufferGeometry(), surfaceMaterial);
    surface.scale.z = sign;
    surface.position.z = offset;
    surface.frustumCulled = false;
    surfaces.push(surface);
    world.add(surface);
    const bed = new THREE.Mesh(floor, floorMaterial);
    bed.scale.z = sign;
    bed.position.z = offset;
    bed.userData.copy = true;
    world.add(bed);
  }
}

function showFrame(i: number): void {
  if (!run) return;
  frame = Math.max(0, Math.min(run.frames.length - 1, i));
  const g = geometries[frame];
  if (g) for (const s of surfaces) s.geometry = g;
  scrub.value = String(frame);
  const f = run.frames[frame]!;
  clock.textContent = `${f.t.toFixed(1)} s`;
  now.textContent = `frame ${frame + 1} of ${run.frames.length}${g ? "" : " (loading)"}`;
}

type Shot = "end" | "shore" | "above";
/** The copies' extent across: from the first wall to the last. */
function across(): [number, number] {
  const n = Number(copiesSelect.value);
  // A turned reef's run is as wide as its cube; only the turned part is drawn.
  const w = run?.turnedToM ?? run?.widthM ?? 1;
  return n === 1 ? [0, w] : [(-n / 2) * w, (n / 2) * w];
}
/** Whether the run peels along its strip (a band along a turned reef) or closes out on it. */
const peels = (r: CfdRun) => r.turnedToM != null && r.bandM != null;
function shot(which: Shot): void {
  if (!run) return;
  const [z0, z1] = across();
  let places: Record<Shot, [THREE.Vector3, THREE.Vector3, number]>;
  if (peels(run)) {
    // The break starts at the V's point, z = 0, and peels towards +z; the lip lands within the
    // band, shifted along the reef. "End on" is the surf photographer's channel shot: ahead of the
    // peel, in front of the wave, looking back into the barrel.
    const [s0, s1] = run.bandM!;
    const breakX = (z: number) => (s0 + s1) / 2 + shiftAt(run!, z);
    // In the level-11 run the lip goes over at s = 121 to 126 m, 2 to 10 m from the point, between
    // 9.2 and 12.2 s. The camera stands 9 m down the line from the middle of that, shoreward of the
    // break and above the crest, which passes under it at about 2.5 m.
    const zMid = 7;
    const zCam = zMid + 9;
    places = {
      end: [new THREE.Vector3(breakX(zCam) + 9, 3.2, zCam), new THREE.Vector3(breakX(zMid - 2) + 4, 1.2, zMid - 2), 45],
      shore: [new THREE.Vector3(breakX(zMid) + 22, 6, zMid + 4), new THREE.Vector3(breakX(zMid), 1, zMid), 42],
      above: [new THREE.Vector3(breakX(z1) - 30, 30, z1 + 10), new THREE.Vector3(breakX(zMid), 0, (z0 + z1) / 2), 42],
    };
  } else {
    // The break line runs at only about 11° to the crest in pool-peel.c's run, so the strip
    // closes out within half a second and there is no open barrel to look into from the
    // shoulder; the tube shows end on, where the last wall cuts it. Its lip lands around x =
    // 176-185 m.
    places = {
      end: [new THREE.Vector3(184, 1.5, z1 + 8), new THREE.Vector3(180.5, 1.2, z1 - 6), 45],
      shore: [new THREE.Vector3(196, 7, z1 + 8), new THREE.Vector3(178, 0.8, z1 - 18), 42],
      above: [new THREE.Vector3(150, 26, z1 + 22), new THREE.Vector3(180, 0, (z0 + z1) / 2), 42],
    };
  }
  const [pos, target, fov] = places[which];
  camera.position.copy(pos);
  camera.fov = fov;
  camera.updateProjectionMatrix();
  controls.target.copy(target);
  controls.update();
}

function writeFacts(r: CfdRun): void {
  const turned = r.turnedToM != null;
  const rows: [string, string][] = [
    ["Run", r.source || "—"],
    ["Code", `${r.code}, water and air`],
    ["Depth lines", `${r.angleDeg}° to the crest${turned ? `, for ${r.turnedToM} m across` : ""}`],
    turned
      ? ["Peel", `${r.waveSpeedMs != null ? (r.waveSpeedMs / Math.sin((r.angleDeg * Math.PI) / 180)).toFixed(1) : "?"} m/s along the reef, exact for a straight reef`]
      : ["Strip", `${r.widthM.toFixed(2)} m wide, mirror walls`],
    ["Finest cell", `${(r.finestM * 100).toFixed(1)} cm, around the break`],
    ["Frames", `${r.frames.length}, ${r.frames[0]!.t.toFixed(1)} to ${r.frames[r.frames.length - 1]!.t.toFixed(1)} s`],
  ];
  el("run-note").textContent = turned
    ? "One arm of a V-shaped reef at full size: the wall at its start is the line down the middle " +
      "of the basin, where the break starts, and it peels away from it. Beyond the turned part " +
      "the reef runs straight, so the far end of the peel is a soft wall. Channel looks back " +
      "into the barrel from ahead of the peel."
    : "At 20° the break line runs at about 11° to the crest, so the strip closes out within half " +
      "a second: the tube shows best end on, where the last wall cuts it. Lengths are at the " +
      "run's size, 8 m deep; for a pool, halve them and divide times by √2.";
  el("shot-end").textContent = peels(r) ? "Channel" : "End on";
  facts.replaceChildren(
    ...rows.flatMap(([k, v]) => {
      const dt = document.createElement("dt");
      dt.textContent = k;
      const dd = document.createElement("dd");
      dd.textContent = v;
      return [dt, dd];
    }),
  );
}

async function open(name: string): Promise<void> {
  const mine = ++token;
  playing = false;
  playButton.textContent = "Play";
  message.hidden = false;
  message.textContent = `Loading ${name}…`;
  for (const g of geometries) g?.dispose();
  geometries = [];
  const response = await fetch(`${RUNS}/${name}/cfd.json`);
  if (!response.ok) throw new Error(`${name}/cfd.json: HTTP ${response.status}`);
  const r = parseCfd(await response.json());
  if (mine !== token) return;
  run = r;
  geometries = r.frames.map(() => null);
  // Open part way in, where a breaking wave usually has its lip in the air.
  frame = Math.round(0.6 * (r.frames.length - 1));
  scrub.max = String(r.frames.length - 1);
  const bySpeed = r.speeds && r.waveSpeedMs != null;
  uniforms.uBySpeed.value = bySpeed ? 1 : 0;
  uniforms.uFullSpeed.value = FULL_SHARE * (r.waveSpeedMs ?? 1);
  legendTitle.textContent = bySpeed ? "Water speed" : "Height above still water";
  legendTop.textContent = bySpeed ? `${uniforms.uFullSpeed.value.toFixed(1)} m/s` : `${TOP_M} m`;
  // A reef that turns only part of the way across is one arm of a V: its own wall at z = 0 is
  // the V's point, so its mirror is the other arm, and further copies would mean nothing.
  for (const o of copiesSelect.options) o.hidden = r.turnedToM != null && o.value === "4";
  const two = copiesSelect.querySelector<HTMLOptionElement>('option[value="2"]')!;
  two.textContent = r.turnedToM != null ? "both arms of the V" : "2 strips, mirrored";
  if (r.turnedToM != null && copiesSelect.value === "4") copiesSelect.value = "1";
  writeFacts(r);
  layCopies();
  shot("end");
  controlsBar.hidden = false;
  for (let i = 0; i < r.frames.length; i++) {
    const f = r.frames[i]!;
    message.textContent = `Loading frame ${i + 1} of ${r.frames.length}…`;
    const bytes = await fetch(`${RUNS}/${name}/${f.file}`).then((res) => {
      if (!res.ok) throw new Error(`${f.file}: HTTP ${res.status}`);
      return res.arrayBuffer();
    });
    if (mine !== token) return;
    const mesh = meshFromBuffer(bytes, f, r.speeds);
    const g = new THREE.BufferGeometry();
    g.setAttribute("position", new THREE.BufferAttribute(mesh.positions, 3));
    g.setAttribute("normal", new THREE.BufferAttribute(mesh.normals, 3));
    g.setAttribute("speed", new THREE.BufferAttribute(mesh.speeds ?? new Float32Array(f.vertices), 1));
    g.setIndex(new THREE.BufferAttribute(mesh.indices, 1));
    geometries[i] = g;
    if (i === frame) showFrame(frame);
  }
  message.hidden = true;
  showFrame(frame);
}

function resize(): void {
  const w = canvas.clientWidth;
  const h = canvas.clientHeight;
  renderer.setSize(w, h, false);
  composer.setSize(w, h);
  bloom.resolution.set(w, h);
  camera.aspect = w / Math.max(h, 1);
  camera.updateProjectionMatrix();
}

function loop(at: number): void {
  const dt = Math.min((at - last) / 1000, 0.1);
  last = at;
  if (playing && run) {
    clockTime += dt * Number(speedSelect.value);
    const step = run.frames.length > 1 ? run.frames[1]!.t - run.frames[0]!.t : 0.2;
    if (clockTime >= step) {
      clockTime = 0;
      showFrame(frame + 1 >= run.frames.length ? 0 : frame + 1);
    }
  }
  controls.update();
  uniforms.uFade.value = Math.max(2.5 * camera.position.distanceTo(controls.target), 80);
  composer.render();
  requestAnimationFrame(loop);
}

playButton.addEventListener("click", () => {
  playing = !playing;
  playButton.textContent = playing ? "Pause" : "Play";
  clockTime = 0;
});
scrub.addEventListener("input", () => {
  playing = false;
  playButton.textContent = "Play";
  showFrame(Number(scrub.value));
});
copiesSelect.addEventListener("change", () => {
  layCopies();
  showFrame(frame);
  shot("end");
});
for (const b of document.querySelectorAll<HTMLButtonElement>("button[data-shot]")) {
  b.addEventListener("click", () => shot(b.dataset.shot as Shot));
}
choose.addEventListener("change", () => {
  history.replaceState(null, "", `?cfd=${encodeURIComponent(choose.value)}`);
  open(choose.value).catch(fail);
});
el("info-toggle").addEventListener("click", () => {
  const info = el("sideinfo");
  info.hidden = !info.hidden;
});
window.addEventListener("resize", resize);

function fail(e: unknown): void {
  message.hidden = false;
  message.textContent = e instanceof Error ? e.message : String(e);
}

async function start(): Promise<void> {
  resize();
  requestAnimationFrame(loop);
  const index = await fetch(`${RUNS}/index.json`).then((r) => (r.ok ? r.json() : { cfds: [] }));
  const names: string[] = Array.isArray(index.cfds) ? index.cfds : [];
  if (names.length === 0) {
    message.textContent = "No 3D runs here. Convert one with tools/cfd_surface.py (docs/viewer.md).";
    return;
  }
  choose.replaceChildren(
    ...names.map((n) => {
      const o = document.createElement("option");
      o.value = n;
      o.textContent = n;
      return o;
    }),
  );
  const wanted = new URLSearchParams(location.search).get("cfd");
  choose.value = wanted && names.includes(wanted) ? wanted : names[0]!;
  await open(choose.value);
}

start().catch(fail);
