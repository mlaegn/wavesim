/**
 * The 3D CFD page: a Basilisk run's water surface, frame by frame, in the studio look of the
 * main viewer (on black, lit from above, a bright rim, a grid, a glow on the brightest parts).
 * Coloured by the water's speed against the wave's, as the main viewer's studio look is, when
 * the run wrote speeds (basin-peel.c); by height above the still water when it did not
 * (pool-peel.c). Around it lies still water to the horizon; where a run saved only a band along
 * the reef, its surface is let down into that still water over the band's last 8 m, so it shows
 * no cut edge. Spray the converter split off is drawn as soft round drops.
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
uniform vec4 uCrop; // the band saved: s from, s to, z to, and 1 if there is one
uniform vec2 uReef; // tan(angle) and how far across the reef turns
varying vec3 vWorld;
varying vec3 vNormal;
varying float vSpeed;
void main() {
  vec3 p = position;
  vec3 n = normal;
  float sp = speed;
  if (uCrop.w > 0.5) {
    // s: across the reef, from its line. Flatten into the still water near the band's edges,
    // and fade the colour over a longer way still: the run saved nothing beyond the band, so
    // the wave stops there, and from far off a quick fade shows the band as a lit wedge.
    float s = p.x - clamp(p.z, 0.0, uReef.y) * uReef.x;
    float f = smoothstep(uCrop.x, uCrop.x + 10.0, s) * (1.0 - smoothstep(uCrop.y - 8.0, uCrop.y, s))
      * (1.0 - smoothstep(uCrop.z - 10.0, uCrop.z, p.z));
    float fc = smoothstep(uCrop.x, uCrop.x + 20.0, s) * (1.0 - smoothstep(uCrop.y - 12.0, uCrop.y, s))
      * (1.0 - smoothstep(uCrop.z - 18.0, uCrop.z, p.z));
    p.y *= f;
    n = normalize(mix(vec3(0.0, 1.0, 0.0), n, f));
    sp *= fc;
  }
  vSpeed = sp;
  vec4 world = modelMatrix * vec4(p, 1.0);
  vWorld = world.xyz;
  // A mirrored copy is a reflection, which is its own inverse transpose.
  vNormal = normalize(mat3(modelMatrix) * n);
  gl_Position = projectionMatrix * viewMatrix * world;
}
`;

/** Drops: round, soft-edged, sized by their radius, coloured as the surface is. */
const DROP_VERTEX = /* glsl */ `
attribute float radius;
attribute float speed;
uniform float uScale; // pixels per metre at one metre away
varying float vSpeed;
void main() {
  vSpeed = speed;
  vec4 mv = modelViewMatrix * vec4(position, 1.0);
  gl_Position = projectionMatrix * mv;
  gl_PointSize = clamp(2.4 * radius * uScale / max(-mv.z, 0.1), 1.5, 48.0);
}
`;
const DROP_FRAGMENT = /* glsl */ `
uniform float uBySpeed;
uniform float uFullSpeed;
varying float vSpeed;
void main() {
  vec2 d = gl_PointCoord * 2.0 - 1.0;
  float r2 = dot(d, d);
  if (r2 > 1.0) discard;
  float a = (1.0 - r2) * (1.0 - r2);
  float t = uBySpeed > 0.5 ? clamp(vSpeed / uFullSpeed, 0.0, 1.0) : 0.8;
  vec3 col = mix(vec3(0.03, 0.38, 0.66), vec3(0.62, 0.9, 1.0), smoothstep(0.3, 1.0, t));
  gl_FragColor = vec4(col, 0.7 * a);
  #include <colorspace_fragment>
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
  // The water's own side, seen through a gap in the surface: a little darker. Broken water is
  // full of such gaps, and much darker reads as holes.
  float inside = gl_FrontFacing ? 1.0 : 0.75;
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
  col += vec3(0.1, 0.55, 0.85) * lines * (0.02 + 0.28 * t);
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
  uCrop: { value: new THREE.Vector4(0, 0, 0, 0) },
  uReef: { value: new THREE.Vector2(0, 0) },
};
const surfaceMaterial = new THREE.ShaderMaterial({
  vertexShader: VERTEX,
  fragmentShader: FRAGMENT,
  uniforms,
  side: THREE.DoubleSide,
});
const dropMaterial = new THREE.ShaderMaterial({
  vertexShader: DROP_VERTEX,
  fragmentShader: DROP_FRAGMENT,
  uniforms: { uScale: { value: 500 }, uBySpeed: uniforms.uBySpeed, uFullSpeed: uniforms.uFullSpeed },
  transparent: true,
  depthWrite: false,
});
/** Still water to the horizon, just under the computed surface, shaded as it is. */
const stillWater = (() => {
  const g = new THREE.PlaneGeometry(1600, 1600, 1, 1);
  g.rotateX(-Math.PI / 2);
  g.translate(150, -0.04, 0);
  g.setAttribute("speed", new THREE.BufferAttribute(new Float32Array(4), 1));
  const m = new THREE.Mesh(g, surfaceMaterial);
  m.frustumCulled = false;
  return m;
})();
scene.add(stillWater);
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
let dropGeometries: (THREE.BufferGeometry | null)[] = [];
let surfaces: THREE.Mesh[] = [];
let sprays: THREE.Points[] = [];
let frame = 0;
let playing = false;
let clockTime = 0;
let last = 0;
let token = 0;
/** Whether the camera has been moved by hand since the run opened. */
let moved = false;
controls.addEventListener("start", () => {
  moved = true;
});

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
  for (const s of sprays) world.remove(s);
  sprays = [];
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
    const spray = new THREE.Points(dropGeometries[frame] ?? new THREE.BufferGeometry(), dropMaterial);
    spray.scale.z = sign;
    spray.position.z = offset;
    spray.frustumCulled = false;
    sprays.push(spray);
    world.add(spray);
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
  const d = dropGeometries[frame];
  if (d) for (const s of sprays) s.geometry = d;
  scrub.value = String(frame);
  const f = run.frames[frame]!;
  clock.textContent = `${f.t.toFixed(1)} s`;
  now.textContent = `frame ${frame + 1} of ${run.frames.length}${g ? "" : " (loading)"}`;
}

/**
 * Where the barrel is in the frame shown: the front of the fast water. Of the strip's corners
 * whose water moves at least 80% as fast as the fastest, the mean of those within 2 m of the
 * farthest along the peel (the 95th percentile of z, so a stray drop does not count): the lip at
 * the leading edge of the break, not the splash behind it. Null when the run saved no speeds or
 * the frame has not loaded.
 */
function breakingAt(): THREE.Vector3 | null {
  const g = geometries[frame];
  if (!g || !run?.speeds) return null;
  const speed = g.getAttribute("speed");
  const pos = g.getAttribute("position");
  let top = 0;
  for (let i = 0; i < speed.count; i++) top = Math.max(top, speed.getX(i));
  if (top <= 0) return null;
  const fast: number[] = [];
  for (let i = 0; i < speed.count; i++) if (speed.getX(i) >= 0.8 * top) fast.push(i);
  const zs = fast.map((i) => pos.getZ(i)).sort((p, q) => p - q);
  const lead = zs[Math.floor(0.95 * (zs.length - 1))]!;
  const sum = new THREE.Vector3();
  let n = 0;
  for (const i of fast) {
    const z = pos.getZ(i);
    if (z >= lead - 2 && z <= lead + 0.5) {
      sum.add(new THREE.Vector3(pos.getX(i), pos.getY(i), z));
      n++;
    }
  }
  return sum.divideScalar(Math.max(n, 1));
}

/**
 * A shot's lens is set for a window at least 1.2 times as wide as it is tall; a narrower window
 * widens it, so the shot keeps its width and does not crop the barrel.
 */
let shotFov = 42;
function fitFov(): void {
  const a = Math.max(camera.aspect, 0.01);
  camera.fov = a >= 1.2 ? shotFov : (2 * Math.atan((Math.tan((shotFov * Math.PI) / 360) * 1.2) / a) * 180) / Math.PI;
  camera.updateProjectionMatrix();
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
    // The break starts at the V's point, z = 0, and peels towards +z. Each shot is placed from
    // where the barrel is in the frame shown (the front of the fast water: the lip, once
    // thrown), and stays put as the run plays. "Channel" is the surf photographer's shot: ahead of the
    // peel, shoreward of the break and above the crest, which passes under it at about 2.5 m,
    // looking back into the barrel; it aims a few metres behind the lip, into the tube.
    const [s0, s1] = run.bandM!;
    const b = breakingAt() ?? new THREE.Vector3((s0 + s1) / 2 + shiftAt(run, 6) + 6, 1.5, 6);
    places = {
      end: [new THREE.Vector3(b.x + 15, 3, b.z + 8), new THREE.Vector3(b.x - 4, 1.2, b.z - 1), 45],
      shore: [new THREE.Vector3(b.x + 13, 5, b.z + 4), new THREE.Vector3(b.x - 3, 1, b.z), 42],
      above: [new THREE.Vector3(b.x - 22, 24, b.z + 16), new THREE.Vector3(b.x, 0, b.z - 2), 42],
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
  shotFov = fov;
  fitFov();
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
  for (const g of dropGeometries) g?.dispose();
  geometries = [];
  dropGeometries = [];
  const response = await fetch(`${RUNS}/${name}/cfd.json`);
  if (!response.ok) throw new Error(`${name}/cfd.json: HTTP ${response.status}`);
  const r = parseCfd(await response.json());
  if (mine !== token) return;
  run = r;
  geometries = r.frames.map(() => null);
  dropGeometries = r.frames.map(() => null);
  const band = r.bandM && r.turnedToM != null;
  // basin-peel.c saves the surface 5 m either side of the band (by whole cells: up to 6.6 m), and
  // only where the reef turns.
  uniforms.uCrop.value.set(band ? r.bandM![0] - 6.5 : 0, band ? r.bandM![1] + 6.5 : 0, r.turnedToM ?? 0, band ? 1 : 0);
  uniforms.uReef.value.set(Math.tan((r.angleDeg * Math.PI) / 180), r.turnedToM ?? 0);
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
  // Both arms by default, so that the V's point is water, not the edge of the run.
  copiesSelect.value = r.turnedToM != null ? "2" : "1";
  writeFacts(r);
  layCopies();
  shot("end");
  moved = false;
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
    const drops = new THREE.InterleavedBuffer(mesh.drops, 5);
    const dg = new THREE.BufferGeometry();
    dg.setAttribute("position", new THREE.InterleavedBufferAttribute(drops, 3, 0));
    dg.setAttribute("radius", new THREE.InterleavedBufferAttribute(drops, 1, 3));
    dg.setAttribute("speed", new THREE.InterleavedBufferAttribute(drops, 1, 4));
    dropGeometries[i] = dg;
    if (i === frame) {
      showFrame(frame);
      // The first shot was placed before this frame had loaded: aim it at the break now, unless
      // the camera has been moved meanwhile.
      if (!moved) shot("end");
    }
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
  fitFov();
}

const drawSize = new THREE.Vector2();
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
  dropMaterial.uniforms.uScale!.value =
    renderer.getDrawingBufferSize(drawSize).y / (2 * Math.tan((camera.fov * Math.PI) / 360));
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
