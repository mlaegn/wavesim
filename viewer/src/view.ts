import * as THREE from "three";
import { OrbitControls } from "three/examples/jsm/controls/OrbitControls.js";
import { LineMaterial } from "three/examples/jsm/lines/LineMaterial.js";
import { EffectComposer } from "three/examples/jsm/postprocessing/EffectComposer.js";
import { OutputPass } from "three/examples/jsm/postprocessing/OutputPass.js";
import { RenderPass } from "three/examples/jsm/postprocessing/RenderPass.js";
import { UnrealBloomPass } from "three/examples/jsm/postprocessing/UnrealBloomPass.js";
import { LineSegments2 } from "three/examples/jsm/lines/LineSegments2.js";
import { LineSegmentsGeometry } from "three/examples/jsm/lines/LineSegmentsGeometry.js";
import type { Pose } from "./menu";
import { peelShare, riderAt, type Pool, type PoolBreak } from "./pool";
import { breakingStrength, type Run } from "./run";
import { shadeOf, shotPlaces, SHOTS, smoothLine, sprayAt, tubeAt, WINDOW, type Emitter, type Section, type Shot, type ShotPlace } from "./tube";

export type Preset = "oblique" | "top" | "beach" | Shot;
export { SHOTS, type Shot };

export const NORMAL_LENS = 42;

/** The most spray drops drawn at once. */
const SPRAY_MAX = 30000;


/** A pool's tube from its slices (see `tube.ts`): the sections, the half's break line they are
 * laid along, and the half's width if the run shows a mirrored pool whole. */
export interface TubeSource {
  sections: Section[];
  line: PoolBreak[];
  mirrorWidth: number | null;
}
export type Overlay = "none" | "height" | "steep";

const WATER_VERTEX = /* glsl */ `
attribute vec2 cell;

uniform highp sampler2D uEta;
uniform highp sampler2D uBed;
uniform highp sampler2D uBreak;
uniform highp sampler2D uMap;
uniform vec2 uSize;
uniform vec2 uSpacing;
uniform float uExag;
uniform float uLevel;

varying vec3 vWorld;
varying float vDepth;
varying float vHeight;
varying float vBreak;
varying float vMap;
varying vec2 vSlope;
varying vec2 vXY;

// Surface elevation of a neighbour, or the centre's own value if the neighbour is dry,
// so the shoreline does not read as a steep slope.
float wetEta(ivec2 p, float fallback) {
  p = clamp(p, ivec2(0), ivec2(uSize) - 1);
  float e = texelFetch(uEta, p, 0).r;
  float b = texelFetch(uBed, p, 0).r;
  return (e - b > 0.02) ? e : fallback;
}

void main() {
  ivec2 c = ivec2(cell + 0.5);
  float eta = texelFetch(uEta, c, 0).r;
  float bed = texelFetch(uBed, c, 0).r;
  vDepth = eta - bed;
  vHeight = eta - uLevel;
  vBreak = texelFetch(uBreak, c, 0).r;
  vMap = texelFetch(uMap, c, 0).r;

  float eL = wetEta(c + ivec2(-1, 0), eta);
  float eR = wetEta(c + ivec2( 1, 0), eta);
  float eD = wetEta(c + ivec2(0, -1), eta);
  float eU = wetEta(c + ivec2(0,  1), eta);
  vSlope = vec2((eR - eL) / (2.0 * uSpacing.x), (eU - eD) / (2.0 * uSpacing.y));

  vec3 p = vec3(position.x, eta * uExag, position.z);
  vWorld = p;
  vXY = vec2(position.x, -position.z);
  gl_Position = projectionMatrix * viewMatrix * vec4(p, 1.0);
}
`;

const WATER_FRAGMENT = /* glsl */ `
uniform float uExag;
uniform vec3 uSunDir;
uniform vec3 uShallow;
uniform vec3 uDeep;
uniform vec3 uFoam;
uniform vec3 uSky;
uniform float uFoamOn;
uniform float uZonesOn;
uniform vec4 uZones;   // offshore zone width, side zone width, domain length, domain width (m)
uniform float uMakerX;
uniform float uLine;   // half-width of the wave-maker line (m)
uniform float uRange;  // surface height that gets the full tint (m)
uniform float uTint;
const vec3 THICK = vec3(0.02, 0.23, 0.25); // water seen through a crest, from low down
uniform float uHasBreak; // 1 if the run records where it is breaking
uniform float uMapOn;
uniform vec2 uMapRamp; // map values from yellow (x) to red (y)
uniform float uCropOn;
uniform vec4 uBox;     // the sea: x0, x1, y0, y1 in metres
uniform highp sampler2D uTube; // how much the tube from the slices covers each cell, 0 to 1
uniform vec2 uCell;    // the cells' size, m
uniform float uTubeOn;

varying vec3 vWorld;
varying float vDepth;
varying float vHeight;
varying float vBreak;
varying float vMap;
varying vec2 vSlope;
varying vec2 vXY;


// The studio look, after the way CFD renders of surf show a wave: the surface alone on black,
// coloured by how fast the water moves, as a share of the offshore wave speed: still water a dark
// navy, the moving water in the wave blue, then cyan, and the fastest, in the lip, near white. It
// is brighter where it turns away from the eye, so its outline shows, and a grid is laid on the
// wave: lines across it, in the planes it runs in, which follow each profile round the tube, and
// lines along it, at fixed heights on the face and at fixed distances on the gentle slopes. Away
// from the camera it fades into the dark, so the wave stands alone.
uniform float uStudio;
uniform vec3 uKey;
uniform vec2 uHeading; // the way the wave runs, a unit vector in the pool
uniform float uGrid;   // the grid's spacing, m
uniform float uFade;   // from the camera, m: past this the surface is dark
uniform float uFull;   // the share of the wave speed that gets the brightest colour
uniform float uWaveSpeed; // the long-wave speed offshore, m/s
vec3 speedColour(float share) {
  float t = clamp(share / uFull, 0.0, 1.0);
  // In linear light; the colour bar on the page shows the same stops as the screen does.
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
vec3 studioShade(vec3 n, vec3 v, float height, float range, vec3 world, float share) {
  // How much of a wave this is, by its height: the grid and the rim light only the wave.
  float t = smoothstep(0.05, 2.2, height / range);
  float key = max(dot(n, uKey), 0.0);
  float rim = pow(1.0 - clamp(dot(n, v), 0.0, 1.0), 3.0);
  vec3 col = speedColour(share) * (0.45 + 0.75 * key) + vec3(0.04, 0.35, 0.6) * rim * t;
  // Positions in the pool: across the wave (the planes it runs in) and along its heading.
  vec2 xy = vec2(world.x, -world.z);
  float across = dot(xy, vec2(-uHeading.y, uHeading.x));
  float along = dot(xy, uHeading);
  float gentle = smoothstep(0.6, 0.85, n.y);
  float lines = max(gridLine(across / uGrid), mix(gridLine(height / uGrid), gridLine(along / uGrid), gentle));
  col += vec3(0.1, 0.55, 0.85) * lines * (0.035 + 0.6 * t);
  return col * (1.0 - smoothstep(0.55 * uFade, uFade, length(cameraPosition - world)));
}

// Small ripples on the surface, drawn, not computed: the slope of a little value noise at two
// scales, which catches the sun and the sky. Faded out with distance, where it would only shimmer.
float rHash(vec2 p) { return fract(sin(dot(p, vec2(127.1, 311.7))) * 43758.5453); }
float rNoise(vec2 p) {
  vec2 i = floor(p);
  vec2 f = fract(p);
  vec2 u = f * f * (3.0 - 2.0 * f);
  return mix(mix(rHash(i), rHash(i + vec2(1.0, 0.0)), u.x), mix(rHash(i + vec2(0.0, 1.0)), rHash(i + vec2(1.0, 1.0)), u.x), u.y);
}
float rHeight(vec2 p) { return rNoise(p * 0.7) + 0.5 * rNoise(p * 2.3 + 7.1); }
vec3 ripple(vec3 n, vec2 p, float strength) {
  const float e = 0.05;
  float h = rHeight(p);
  vec2 g = vec2(rHeight(p + vec2(e, 0.0)) - h, rHeight(p + vec2(0.0, e)) - h) / e;
  return normalize(n + strength * vec3(-g.x, 0.0, -g.y));
}

void main() {
  if (vDepth < 0.01) discard;
  // How much the tube covers this point, smoothly between cells: under its middle the pool run's
  // surface is hidden, and where the tube fades out at its edges this fades in to match.
  float hidden = uTubeOn > 0.5 ? texture(uTube, vXY / (uCell * vec2(textureSize(uTube, 0)))).r : 0.0;
  if (hidden > 0.995) discard;
  if (uCropOn > 0.5 && (vXY.x < uBox.x || vXY.y < uBox.z || vXY.y > uBox.w)) discard;

  // Surface normal from the physical slope, with the vertical exaggeration applied.
  vec3 n = normalize(vec3(-uExag * vSlope.x, 1.0, uExag * vSlope.y));
  vec3 v = normalize(cameraPosition - vWorld);
  if (uStudio > 0.5) {
    // The water's speed, estimated from the surface's height and the depth as shallow-water
    // theory gives it for a wave running one way, u = eta sqrt(g/h), as a share of the wave speed.
    float shareC = abs(vHeight) * sqrt(9.81 / max(vDepth, 0.3)) / uWaveSpeed;
    vec3 c = studioShade(n, v, vHeight, uRange, vWorld, shareC);
    float steepC = length(vSlope);
    float frontC = uHasBreak > 0.5 ? smoothstep(0.55, 0.95, vBreak) : smoothstep(0.05, 0.13, steepC);
    float foamC = uFoamOn * max(frontC, 0.55 * smoothstep(0.35, 0.0, vDepth));
    float nearC = 1.0 - smoothstep(0.55 * uFade, uFade, length(cameraPosition - vWorld));
    c = mix(c, vec3(0.45, 0.62, 0.7) * (0.6 + 0.4 * max(dot(n, uKey), 0.0)) * nearC, foamC);
    if (uMapOn > 0.5) {
      float m = smoothstep(0.0, 0.2, vMap);
      vec3 heat = mix(vec3(1.0, 0.85, 0.2), vec3(0.9, 0.12, 0.1), smoothstep(uMapRamp.x, uMapRamp.y, vMap));
      c = mix(c, heat, 0.9 * m);
    }
    if (uZonesOn > 0.5) {
      bool inZone = vXY.x < uZones.x || vXY.y < uZones.y || vXY.y > uZones.w - uZones.y;
      if (inZone) c = mix(c, vec3(0.55, 0.6, 0.66), 0.5);
      if (abs(vXY.x - uMakerX) < uLine) c = vec3(1.0, 0.82, 0.25);
    }
    // Opaque, so nothing under the water shows through. Under the tube's edges, where the tube
    // fades in over it, it stays opaque too: the two together are, and no sky shows through.
    gl_FragColor = vec4(c, smoothstep(0.01, 0.15, vDepth));
    #include <colorspace_fragment>
    return;
  }
  n = ripple(n, vWorld.xz, 0.2 * smoothstep(120.0, 15.0, length(cameraPosition - vWorld)));
  float ndv = clamp(dot(n, v), 0.0, 1.0);
  float fresnel = 0.02 + 0.98 * pow(1.0 - ndv, 5.0);

  vec3 base = mix(uShallow, uDeep, smoothstep(0.0, 7.0, vDepth));
  float diffuse = clamp(dot(n, uSunDir), 0.0, 1.0);
  vec3 col = base * (0.5 + 0.6 * diffuse);
  vec3 h = normalize(uSunDir + v);
  float spec = pow(clamp(dot(n, h), 0.0, 1.0), 300.0);
  col = mix(col, uSky, fresnel * 0.4) + vec3(spec) * 0.25;

  // Seen from above, crests lighter and troughs darker, so the wave pattern reads. Seen from low
  // down, crests deeper green instead: the eye looks through more water there.
  float rise = clamp(vHeight / uRange, -1.0, 1.0);
  float above = smoothstep(0.3, 0.7, v.y);
  col *= 1.0 + uTint * rise * above;
  col = mix(col, uSky, 0.18 * max(rise, 0.0) * above);
  col = mix(col, THICK, 0.85 * max(rise, 0.0) * (1.0 - above));

  // Foam where the surface is steep (bore fronts) and in the swash right at the shore.
  float steep = length(vSlope);
  // Where the model itself says the wave is breaking, if the run recorded that; otherwise
  // wherever the surface is steep. Plus the swash right at the shore.
  float front = uHasBreak > 0.5 ? smoothstep(0.55, 0.95, vBreak) : smoothstep(0.05, 0.13, steep);
  float foam = uFoamOn * max(front, 0.55 * smoothstep(0.35, 0.0, vDepth));
  col = mix(col, uFoam, foam);

  if (uZonesOn > 0.5) {
    bool inZone = vXY.x < uZones.x || vXY.y < uZones.y || vXY.y > uZones.w - uZones.y;
    if (inZone) col = mix(col, vec3(0.55, 0.6, 0.66), 0.5);
    if (abs(vXY.x - uMakerX) < uLine) col = vec3(1.0, 0.82, 0.25);
  }

  float alpha = mix(0.6, 0.93, smoothstep(0.0, 4.0, vDepth));
  alpha = max(alpha, foam * 0.95);
  alpha *= smoothstep(0.01, 0.15, vDepth);
  // With the tube drawn over it at alpha * hidden, the two together are as opaque as this alone.
  alpha *= (1.0 - hidden) / max(1.0 - alpha * hidden, 1e-3);
  if (uMapOn > 0.5) {
    // A map over the whole run, 0 to 1: yellow for low, red for high.
    float m = smoothstep(0.0, 0.2, vMap);
    vec3 heat = mix(vec3(1.0, 0.85, 0.2), vec3(0.9, 0.12, 0.1), smoothstep(uMapRamp.x, uMapRamp.y, vMap));
    col = mix(col, heat, 0.9 * m);
    alpha = max(alpha, 0.97 * m);
  }
  gl_FragColor = vec4(col, alpha);
  #include <colorspace_fragment>
}
`;

const TUBE_VERTEX = /* glsl */ `
uniform float uExag;
uniform float uClock;
attribute float speed;
attribute float cover;
attribute float foam;
attribute float bed;
attribute float edge;
varying float vEdge;
varying vec3 vWorld;
varying vec3 vNormal;
varying float vSpeed;
varying float vCover;
varying float vFoam;
varying float vDepth;
varying float vZ;

float hash(vec2 p) { return fract(sin(dot(p, vec2(127.1, 311.7))) * 43758.5453); }
float noise(vec2 p) {
  vec2 i = floor(p);
  vec2 f = fract(p);
  vec2 u = f * f * (3.0 - 2.0 * f);
  return mix(mix(hash(i), hash(i + vec2(1.0, 0.0)), u.x), mix(hash(i + vec2(0.0, 1.0)), hash(i + vec2(1.0, 1.0)), u.x), u.y) - 0.5;
}

void main() {
  vec3 p = position;
  // Whitewater boils: a lumpy surface that churns as the run plays. Drawn, not computed.
  float boil = noise(p.xz * 1.7 + vec2(0.0, 2.3 * uClock)) + 0.5 * noise(p.xz * 4.1 - vec2(1.9 * uClock, 0.0));
  p.y += foam * (0.03 + 0.1 * max(boil, -0.2)) * uExag;
  vWorld = p;
  vNormal = normal;
  vSpeed = speed;
  vCover = cover;
  vFoam = foam;
  vEdge = edge;
  vZ = position.y / uExag;
  vDepth = vZ - bed;
  gl_Position = projectionMatrix * viewMatrix * vec4(p, 1.0);
}
`;

const TUBE_FRAGMENT = /* glsl */ `
uniform vec3 uSunDir;
uniform vec3 uShallow;
uniform vec3 uDeep;
uniform vec3 uFoam;
uniform vec3 uSky;
uniform float uFoamOn;
uniform float uLevel;
uniform float uRange;
uniform float uTint;
const vec3 THICK = vec3(0.02, 0.23, 0.25); // water seen through a crest, from low down

varying vec3 vWorld;
varying vec3 vNormal;
varying float vSpeed;
varying float vCover;
varying float vFoam;
varying float vDepth;
varying float vZ;
varying float vEdge;


// The studio look, after the way CFD renders of surf show a wave: the surface alone on black,
// coloured by how fast the water moves, as a share of the offshore wave speed: still water a dark
// navy, the moving water in the wave blue, then cyan, and the fastest, in the lip, near white. It
// is brighter where it turns away from the eye, so its outline shows, and a grid is laid on the
// wave: lines across it, in the planes it runs in, which follow each profile round the tube, and
// lines along it, at fixed heights on the face and at fixed distances on the gentle slopes. Away
// from the camera it fades into the dark, so the wave stands alone.
uniform float uStudio;
uniform vec3 uKey;
uniform vec2 uHeading; // the way the wave runs, a unit vector in the pool
uniform float uGrid;   // the grid's spacing, m
uniform float uFade;   // from the camera, m: past this the surface is dark
uniform float uFull;   // the share of the wave speed that gets the brightest colour
uniform float uWaveSpeed; // the long-wave speed offshore, m/s
vec3 speedColour(float share) {
  float t = clamp(share / uFull, 0.0, 1.0);
  // In linear light; the colour bar on the page shows the same stops as the screen does.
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
vec3 studioShade(vec3 n, vec3 v, float height, float range, vec3 world, float share) {
  // How much of a wave this is, by its height: the grid and the rim light only the wave.
  float t = smoothstep(0.05, 2.2, height / range);
  float key = max(dot(n, uKey), 0.0);
  float rim = pow(1.0 - clamp(dot(n, v), 0.0, 1.0), 3.0);
  vec3 col = speedColour(share) * (0.45 + 0.75 * key) + vec3(0.04, 0.35, 0.6) * rim * t;
  // Positions in the pool: across the wave (the planes it runs in) and along its heading.
  vec2 xy = vec2(world.x, -world.z);
  float across = dot(xy, vec2(-uHeading.y, uHeading.x));
  float along = dot(xy, uHeading);
  float gentle = smoothstep(0.6, 0.85, n.y);
  float lines = max(gridLine(across / uGrid), mix(gridLine(height / uGrid), gridLine(along / uGrid), gentle));
  col += vec3(0.1, 0.55, 0.85) * lines * (0.035 + 0.6 * t);
  return col * (1.0 - smoothstep(0.55 * uFade, uFade, length(cameraPosition - world)));
}

// Small ripples on the surface, drawn, not computed: the slope of a little value noise at two
// scales, which catches the sun and the sky. Faded out with distance, where it would only shimmer.
float rHash(vec2 p) { return fract(sin(dot(p, vec2(127.1, 311.7))) * 43758.5453); }
float rNoise(vec2 p) {
  vec2 i = floor(p);
  vec2 f = fract(p);
  vec2 u = f * f * (3.0 - 2.0 * f);
  return mix(mix(rHash(i), rHash(i + vec2(1.0, 0.0)), u.x), mix(rHash(i + vec2(0.0, 1.0)), rHash(i + vec2(1.0, 1.0)), u.x), u.y);
}
float rHeight(vec2 p) { return rNoise(p * 0.7) + 0.5 * rNoise(p * 2.3 + 7.1); }
vec3 ripple(vec3 n, vec2 p, float strength) {
  const float e = 0.05;
  float h = rHeight(p);
  vec2 g = vec2(rHeight(p + vec2(e, 0.0)) - h, rHeight(p + vec2(0.0, e)) - h) / e;
  return normalize(n + strength * vec3(-g.x, 0.0, -g.y));
}

float hash(vec2 p) { return fract(sin(dot(p, vec2(127.1, 311.7))) * 43758.5453); }
float noise(vec2 p) {
  vec2 i = floor(p);
  vec2 f = fract(p);
  vec2 u = f * f * (3.0 - 2.0 * f);
  return mix(mix(hash(i), hash(i + vec2(1.0, 0.0)), u.x), mix(hash(i + vec2(0.0, 1.0)), hash(i + vec2(1.0, 1.0)), u.x), u.y);
}

void main() {
  vec3 v = normalize(cameraPosition - vWorld);
  vec3 n = normalize(vNormal);
  if (!gl_FrontFacing) n = -n;
  if (uStudio > 0.5) {
    // Inside the tube, where the lip shuts out the light, darker.
    vec3 c = studioShade(n, v, vZ - uLevel, uRange, vWorld, vSpeed) * (1.0 - 0.92 * smoothstep(0.0, 0.6, vCover));
    float streaksC = noise(vec2(vWorld.x * 0.9, vWorld.z * 3.2)) * 0.55 + noise(vWorld.xz * 6.1) * 0.45;
    // Only real foam: a faint trace of it would lie as a pale haze along the band.
    float whiteC = uFoamOn * smoothstep(0.15, 0.6, vFoam) * mix(0.6, 1.0, smoothstep(0.4, 0.7, streaksC));
    float nearC = 1.0 - smoothstep(0.55 * uFade, uFade, length(cameraPosition - vWorld));
    c = mix(c, vec3(0.45, 0.62, 0.7) * (0.6 + 0.4 * max(dot(n, uKey), 0.0)) * nearC, whiteC);
    gl_FragColor = vec4(c, vEdge);
    #include <colorspace_fragment>
    return;
  }
  // Ripples run over the face as over flat water; up the face, along its height too.
  n = ripple(n, vWorld.xz + vec2(0.6, -0.6) * vWorld.y, 0.2 * smoothstep(120.0, 15.0, length(cameraPosition - vWorld)));
  float ndv = clamp(dot(n, v), 0.0, 1.0);
  float fresnel = 0.02 + 0.98 * pow(1.0 - ndv, 5.0);
  // The water's own colouring, as the pool run's surface has it, so the two meet without a seam.
  vec3 base = mix(uShallow, uDeep, smoothstep(0.0, 7.0, vDepth));
  float diffuse = clamp(dot(n, uSunDir), 0.0, 1.0);
  // Under the lip the sky is shut out: the inside of the tube is darker and greener.
  vec3 col = base * (0.5 + 0.6 * diffuse) * (1.0 - 0.6 * vCover);
  col = mix(col, vec3(0.04, 0.3, 0.3), 0.4 * vCover);
  // The face: where the water stands up, the eye looks through metres of it rather than down
  // through the shallows to the floor, so it is a wall of deep green, darkest at its foot and
  // lighter towards the crest, where it thins. Flat water is left as the pool run's.
  float wall = smoothstep(0.02, 0.22, 1.0 - abs(n.y));
  float up = smoothstep(-0.2 * uRange, 1.8 * uRange, vZ - uLevel);
  vec3 face = mix(vec3(0.02, 0.2, 0.22), vec3(0.14, 0.56, 0.52), up) * (0.8 + 0.4 * diffuse);
  col = mix(col, face, 0.85 * wall * (1.0 - vCover));
  // Light through the thin water near the top of the face and in the lip, seen against the sun.
  float upright = smoothstep(0.15, 0.6, 1.0 - abs(n.y));
  float high = smoothstep(0.4 * uRange, 1.6 * uRange, vZ - uLevel);
  float through = pow(clamp(dot(-v, uSunDir), 0.0, 1.0), 2.0) * (1.0 - ndv) * upright * high;
  col = mix(col, vec3(0.3, 0.78, 0.7), 0.4 * through);
  // And the lip glows a little from any side: it is thin enough there for daylight to come through.
  col = mix(col, vec3(0.2, 0.66, 0.6), 0.3 * upright * high * (1.0 - vCover));
  vec3 h = normalize(uSunDir + v);
  col = mix(col, uSky, fresnel * 0.4 * (1.0 - vCover)) + vec3(pow(clamp(dot(n, h), 0.0, 1.0), 300.0)) * 0.25;
  // As on the pool run's surface: from above crests lighter, from low down deeper green.
  float rise = clamp((vZ - uLevel) / uRange, -1.0, 1.0);
  float above = smoothstep(0.3, 0.7, v.y);
  col *= 1.0 + uTint * rise * above;
  col = mix(col, uSky, 0.18 * max(rise, 0.0) * above);
  col = mix(col, THICK, 0.85 * max(rise, 0.0) * (1.0 - above) * (1.0 - vCover));
  // White on the lip's thrown edge and in the whitewater after it lands, in streaks and patches
  // with water between them, more of it where the foam is thick; shaded a little so its lumps show.
  float streaks = noise(vec2(vWorld.x * 0.9, vWorld.z * 3.2)) * 0.55 + noise(vWorld.xz * 6.1) * 0.45;
  float patches = smoothstep(0.55 - 0.45 * vFoam, 0.8 - 0.3 * vFoam, streaks);
  float white = uFoamOn * vFoam * mix(0.15, 1.0, patches);
  col = mix(col, uFoam * (0.82 + 0.25 * diffuse), white);
  // As see-through as the pool run's water, and faded out at the row's ends, where that lies
  // under it.
  float alpha = max(max(mix(0.6, 0.93, smoothstep(0.0, 4.0, vDepth)), white * 0.95), 0.92 * wall);
  gl_FragColor = vec4(col, alpha * vEdge);
  #include <colorspace_fragment>
}
`;

/**
 * The colour of a break point: pale for a gentle break, through orange near Battjes' boundary
 * between spilling and plunging, to deep red for a hard one (see `breakingStrength`); white for
 * a run that did not record it.
 */
export function breakColour(surfSimilarity: number | undefined): string {
  if (surfSimilarity === undefined) return "#ffffff";
  const t = breakingStrength(surfSimilarity);
  const pale = new THREE.Color("#fff6d8");
  const orange = new THREE.Color("#ff9a1f");
  const red = new THREE.Color("#c4100a");
  const c = t < 0.6 ? pale.lerp(orange, t / 0.6) : orange.lerp(red, (t - 0.6) / 0.4);
  return `#${c.getHexString()}`;
}

/**
 * The colour of a pool's break: from pale where it peels slowly, through orange, to red where it is
 * as fast as can be ridden; grey where it is faster, or breaks all at once.
 */
export function peelColour(speed: number | null, maxSpeed: number): string {
  const t = peelShare(speed, maxSpeed);
  if (t === null) return "#8b98a3";
  const [pale, orange, red] = ["#fff6d8", "#ff9a1f", "#c4100a"].map((c) => new THREE.Color(c)) as [THREE.Color, THREE.Color, THREE.Color];
  const c = t < 0.5 ? pale.lerp(orange, 2 * t) : orange.lerp(red, 2 * t - 1);
  return `#${c.getHexString()}`;
}

/** Terrain colour for a bed elevation in metres above mean sea level. */
const PALETTE: [number, string][] = [
  [-15, "#0f2538"],
  [-8, "#1c4a69"],
  [-3, "#37798c"],
  [-0.6, "#86b5a6"],
  [0, "#dbd1a8"],
  [1.5, "#cdbd8a"],
  [3, "#92a05f"],
  [6, "#628047"],
  [10, "#4b6339"],
];

function terrainColour(z: number, out: THREE.Color): THREE.Color {
  const first = PALETTE[0] as [number, string];
  if (z <= first[0]) return out.set(first[1]);
  for (let s = 1; s < PALETTE.length; s++) {
    const [z1, c1] = PALETTE[s] as [number, string];
    if (z <= z1) {
      const [z0, c0] = PALETTE[s - 1] as [number, string];
      return out.set(c0).lerp(new THREE.Color(c1), (z - z0) / (z1 - z0));
    }
  }
  return out.set((PALETTE[PALETTE.length - 1] as [number, string])[1]);
}

/**
 * The grid the terrain and the water both sit on. The model's `(x, y, up)` becomes
 * three.js `(X, Y, Z) = (x, up, -y)`, which keeps the coordinate system right-handed.
 */
function gridGeometry(run: Run, bedHeights: boolean): THREE.BufferGeometry {
  const { nx, ny, dx, dy } = run.header;
  const position = new Float32Array(nx * ny * 3);
  const cell = new Float32Array(nx * ny * 2);
  for (let j = 0; j < ny; j++) {
    for (let i = 0; i < nx; i++) {
      const n = j * nx + i;
      position[3 * n] = (i + 0.5) * dx;
      position[3 * n + 1] = bedHeights ? (run.bed[n] as number) : 0;
      position[3 * n + 2] = -(j + 0.5) * dy;
      cell[2 * n] = i;
      cell[2 * n + 1] = j;
    }
  }
  // Two triangles per quad, counter-clockwise seen from above.
  const index = new Uint32Array(6 * (nx - 1) * (ny - 1));
  let q = 0;
  for (let j = 0; j < ny - 1; j++) {
    for (let i = 0; i < nx - 1; i++) {
      const a = j * nx + i;
      const b = a + 1;
      const c = a + nx;
      const d = c + 1;
      index.set([a, b, d, a, d, c], q);
      q += 6;
    }
  }
  const g = new THREE.BufferGeometry();
  g.setAttribute("position", new THREE.BufferAttribute(position, 3));
  g.setAttribute("cell", new THREE.BufferAttribute(cell, 2));
  g.setIndex(new THREE.BufferAttribute(index, 1));
  return g;
}

/** `passes` rounds of a [1, 2, 1] / 4 filter along x and then y, in place. */
function smoothCells(data: Float32Array, nx: number, ny: number, passes: number): void {
  const row = new Float32Array(Math.max(nx, ny));
  for (let pass = 0; pass < passes; pass++) {
    for (let j = 0; j < ny; j++) {
      for (let i = 0; i < nx; i++) row[i] = data[j * nx + i] as number;
      for (let i = 0; i < nx; i++) {
        const [a, b] = [row[Math.max(i - 1, 0)] as number, row[Math.min(i + 1, nx - 1)] as number];
        data[j * nx + i] = 0.25 * a + 0.5 * (row[i] as number) + 0.25 * b;
      }
    }
    for (let i = 0; i < nx; i++) {
      for (let j = 0; j < ny; j++) row[j] = data[j * nx + i] as number;
      for (let j = 0; j < ny; j++) {
        const [a, b] = [row[Math.max(j - 1, 0)] as number, row[Math.min(j + 1, ny - 1)] as number];
        data[j * nx + i] = 0.25 * a + 0.5 * (row[j] as number) + 0.25 * b;
      }
    }
  }
}

/** Coverage, 0 to 1 in bytes, read smoothly between cells. */
function coverTexture(data: Uint8Array, nx: number, ny: number): THREE.DataTexture {
  const t = new THREE.DataTexture(data, nx, ny, THREE.RedFormat, THREE.UnsignedByteType);
  t.minFilter = THREE.LinearFilter;
  t.magFilter = THREE.LinearFilter;
  t.generateMipmaps = false;
  t.needsUpdate = true;
  return t;
}

function floatTexture(data: Float32Array, nx: number, ny: number): THREE.DataTexture {
  const t = new THREE.DataTexture(data, nx, ny, THREE.RedFormat, THREE.FloatType);
  t.minFilter = THREE.NearestFilter;
  t.magFilter = THREE.NearestFilter;
  t.generateMipmaps = false;
  t.needsUpdate = true;
  return t;
}

export class RunView {
  private readonly renderer: THREE.WebGLRenderer;
  /** The studio look draws through this: the scene, then a glow round its brightest parts. */
  private readonly composer: EffectComposer;
  private readonly bloom: UnrealBloomPass;
  private readonly scene = new THREE.Scene();
  private readonly camera = new THREE.PerspectiveCamera(NORMAL_LENS, 1, 1, 30000);
  private readonly controls: OrbitControls;
  private readonly terrain: THREE.Mesh;
  private readonly water: THREE.Mesh;
  private readonly etaData: Float32Array;
  private readonly etaTexture: THREE.DataTexture;
  private readonly bedTexture: THREE.DataTexture;
  private readonly breakData: Float32Array;
  /** The breaking indicator as drawn: a pool's softened, see `setTime`. */
  private readonly foamData: Float32Array;
  private readonly breakTexture: THREE.DataTexture;
  private readonly mapData: Float32Array;
  private readonly mapTexture: THREE.DataTexture;
  private readonly cropPlanes: THREE.Plane[];
  private readonly transect: THREE.Line;
  /** Where the waves break, row by row, drawn on the water. */
  private readonly breakLine: THREE.LineSegments;
  /** A pool's break line and rides, and the surfer of each ride. */
  private readonly poolMarks = new THREE.Group();
  private readonly surfers: THREE.Mesh[] = [];
  private readonly uniforms: Record<string, THREE.IUniform>;
  private readonly lengthX: number;
  private readonly lengthY: number;
  /** The tube from the pool's slices, if it has any; its geometry is rebuilt at every time. */
  private tube: { source: TubeSource; mesh: THREE.Mesh; mask: Uint8Array; maskTexture: THREE.DataTexture } | null = null;
  /** The pool's edge, drawn in the studio look. */
  private outline: THREE.LineLoop | null = null;
  /** Spray off the tube's lip and whitewater, drawn, not computed. */
  private readonly spray = new THREE.Points(
    new THREE.BufferGeometry()
      .setAttribute("position", new THREE.BufferAttribute(new Float32Array(3 * SPRAY_MAX), 3))
      .setAttribute("color", new THREE.BufferAttribute(new Float32Array(3 * SPRAY_MAX), 3)),
    new THREE.PointsMaterial({
      size: 0.09,
      vertexColors: true,
      transparent: true,
      depthWrite: false,
      blending: THREE.AdditiveBlending,
    }),
  );
  private time = 0;
  /** Something changed since the last draw. Drawing only then keeps a paused view idle. */
  private dirty = true;

  constructor(
    private readonly canvas: HTMLCanvasElement,
    readonly run: Run,
    readonly pool: Pool | null = null,
  ) {
    const { nx, ny, dx, dy } = run.header;
    this.lengthX = nx * dx;
    this.lengthY = ny * dy;

    this.renderer = new THREE.WebGLRenderer({ canvas, antialias: true, alpha: true });
    this.renderer.setPixelRatio(Math.min(window.devicePixelRatio, 2));
    // Drawn into a target with 4 samples a pixel, so edges stay smooth as without it.
    this.composer = new EffectComposer(
      this.renderer,
      new THREE.WebGLRenderTarget(1, 1, { type: THREE.HalfFloatType, samples: 4 }),
    );
    this.composer.addPass(new RenderPass(this.scene, this.camera));
    // Only what is near white glows: the lip, the fastest water, the foam.
    this.bloom = new UnrealBloomPass(new THREE.Vector2(1, 1), 0.3, 0.15, 0.85);
    this.composer.addPass(this.bloom);
    this.composer.addPass(new OutputPass());
    this.renderer.setClearColor(0x000000, 0);
    this.renderer.localClippingEnabled = true;

    // Terrain.
    const terrainGeometry = gridGeometry(run, true);
    const colours = new Float32Array(nx * ny * 3);
    const tmp = new THREE.Color();
    for (let n = 0; n < nx * ny; n++) {
      terrainColour(run.bed[n] as number, tmp);
      colours.set([tmp.r, tmp.g, tmp.b], 3 * n);
    }
    terrainGeometry.setAttribute("color", new THREE.BufferAttribute(colours, 3));
    terrainGeometry.computeVertexNormals();
    // The terrain is cut to the sea box with clipping planes, so the strips that exist only
    // for the numerics do not show. (World X is x; world Z is minus y.)
    const box = run.viewBox;
    this.cropPlanes = [
      new THREE.Plane(new THREE.Vector3(1, 0, 0), -box.x0),
      new THREE.Plane(new THREE.Vector3(0, 0, -1), -box.y0),
      new THREE.Plane(new THREE.Vector3(0, 0, 1), box.y1),
    ];
    this.terrain = new THREE.Mesh(
      terrainGeometry,
      new THREE.MeshStandardMaterial({
        vertexColors: true,
        roughness: 0.95,
        metalness: 0,
        clippingPlanes: this.cropPlanes,
      }),
    );
    this.scene.add(this.terrain);

    const sun = new THREE.DirectionalLight(0xfff2dc, 2.6);
    sun.position.set(-0.45, 0.75, 0.5).multiplyScalar(this.lengthX);
    this.scene.add(sun, new THREE.HemisphereLight(0xcfe6ff, 0x6b5b45, 1.1));

    // Water: the surface is a texture, displaced in the vertex shader.
    this.etaData = new Float32Array(nx * ny);
    this.etaTexture = floatTexture(this.etaData, nx, ny);
    this.bedTexture = floatTexture(run.bed, nx, ny);
    this.breakData = new Float32Array(nx * ny);
    this.foamData = new Float32Array(nx * ny);
    this.breakTexture = floatTexture(this.foamData, nx, ny);
    this.mapData = new Float32Array(nx * ny);
    this.mapTexture = floatTexture(this.mapData, nx, ny);
    const waves = run.header.waves;
    const cellsToMetres = (key: string, spacing: number) => {
      const v = waves[key];
      return typeof v === "number" ? v * spacing : 0;
    };
    const makerX = typeof waves.maker_x_m === "number" ? waves.maker_x_m : -1;
    this.uniforms = {
      uEta: { value: this.etaTexture },
      uBed: { value: this.bedTexture },
      uBreak: { value: this.breakTexture },
      uMap: { value: this.mapTexture },
      uHasBreak: { value: run.hasField("breaking") ? 1 : 0 },
      uMapOn: { value: 0 },
      uMapRamp: { value: new THREE.Vector2(0.1, 0.6) },
      uCropOn: { value: 1 },
      uBox: { value: new THREE.Vector4(box.x0, box.x1, box.y0, box.y1) },
      uSize: { value: new THREE.Vector2(nx, ny) },
      uSpacing: { value: new THREE.Vector2(dx, dy) },
      uExag: { value: 2 },
      uLevel: { value: typeof waves.tide_m === "number" ? waves.tide_m : 0 },
      uRange: { value: typeof waves.wave_height_m === "number" ? Math.max(waves.wave_height_m / 2, 0.05) : 0.5 },
      uTint: { value: 0.55 },
      uSunDir: { value: sun.position.clone().normalize() },
      uStudio: { value: 1 },
      uHeading: { value: new THREE.Vector2(1, 0) },
      uGrid: { value: 0.5 },
      uFade: { value: 1000 },
      // The lip is thrown faster than the wave runs: only it gets the brightest colour.
      uFull: { value: 1.3 },
      uWaveSpeed: { value: 7 },
      // From the shore side and above, a little from the side: it lights the face, which a wave
      // turns towards the shore, and leaves the back and the inside of the tube in shade.
      uKey: { value: new THREE.Vector3(0.55, 0.7, 0.45).normalize() },
      uShallow: { value: new THREE.Color("#52c2b8") },
      uDeep: { value: new THREE.Color("#0a3a66") },
      uFoam: { value: new THREE.Color("#f2f8fa") },
      uSky: { value: new THREE.Color("#cfe4f2") },
      uFoamOn: { value: 1 },
      uZonesOn: { value: 0 },
      uZones: {
        value: new THREE.Vector4(
          cellsToMetres("sponge_offshore_cells", dx),
          run.sideMargin,
          this.lengthX,
          this.lengthY,
        ),
      },
      uMakerX: { value: makerX },
      uLine: { value: 1.5 * dx },
      uTube: { value: coverTexture(new Uint8Array(nx * ny), nx, ny) },
      uCell: { value: new THREE.Vector2(dx, dy) },
      uTubeOn: { value: 0 },
    };
    this.water = new THREE.Mesh(
      gridGeometry(run, false),
      new THREE.ShaderMaterial({
        vertexShader: WATER_VERTEX,
        fragmentShader: WATER_FRAGMENT,
        uniforms: this.uniforms,
        transparent: true,
      }),
    );
    this.water.frustumCulled = false; // the shader moves the vertices
    this.scene.add(this.water);

    // A line on the water marking where the side view is taken.
    this.transect = new THREE.Line(
      new THREE.BufferGeometry().setFromPoints([new THREE.Vector3(box.x0, 0, 0), new THREE.Vector3(box.x1, 0, 0)]),
      new THREE.LineBasicMaterial({ color: 0xffd23f, depthTest: false, transparent: true, opacity: 0.9 }),
    );
    this.transect.renderOrder = 10;
    this.transect.frustumCulled = false;
    this.scene.add(this.transect);

    // The break line: a segment between neighbouring rows that both break, inside the sea,
    // coloured by how strongly the bed forces the break (see `breakColour`).
    const points: THREE.Vector3[] = [];
    const lineColours: number[] = [];
    const line = run.breakLine;
    for (let j = 0; j + 1 < line.length; j++) {
      const [a, b] = [line[j], line[j + 1]];
      const [ya, yb] = [(j + 0.5) * dy, (j + 1.5) * dy];
      if (a && b && ya >= box.y0 && yb <= box.y1 && a.x >= box.x0 && b.x >= box.x0) {
        points.push(new THREE.Vector3(a.x, 0, -ya), new THREE.Vector3(b.x, 0, -yb));
        for (const p of [a, b]) {
          const c = new THREE.Color(breakColour(p.surfSimilarity));
          lineColours.push(c.r, c.g, c.b);
        }
      }
    }
    const lineGeometry = new THREE.BufferGeometry().setFromPoints(points);
    lineGeometry.setAttribute("color", new THREE.Float32BufferAttribute(lineColours, 3));
    this.breakLine = new THREE.LineSegments(
      lineGeometry,
      // Transparent, so it is drawn with the water and after it, on top.
      new THREE.LineBasicMaterial({ vertexColors: true, depthTest: false, transparent: true }),
    );
    this.breakLine.renderOrder = 11;
    this.breakLine.frustumCulled = false;
    this.scene.add(this.breakLine);

    if (pool) this.markPool(pool);
    this.scene.add(this.poolMarks);

    this.controls = new OrbitControls(this.camera, canvas);
    this.controls.enableDamping = true;
    this.controls.dampingFactor = 0.08;
    this.controls.maxPolarAngle = Math.PI * 0.495;
    // Zoom towards what the pointer is on, as a map does, and briskly: close in, scrolling towards a
    // fixed point inside the wave moved the camera a few centimetres a notch.
    this.controls.zoomToCursor = true;
    this.controls.zoomSpeed = 1.6;
    canvas.addEventListener("dblclick", (e) => {
      const rect = canvas.getBoundingClientRect();
      this.focusAt(e.clientX - rect.left, e.clientY - rect.top);
    });
    // The grid a fifth of the wave's height apart.
    this.uniform("uGrid").value = 0.4 * (this.uniform("uRange").value as number);
    // In the studio look the pool's edge is drawn faintly at the still water level, so its shape
    // shows on the black before the wave comes and from afar.
    {
      const { x0, x1, y0, y1 } = run.viewBox;
      const level = this.uniform("uLevel").value as number;
      const corners = [x0, level, -y0, x1, level, -y0, x1, level, -y1, x0, level, -y1];
      this.outline = new THREE.LineLoop(
        new THREE.BufferGeometry().setAttribute("position", new THREE.Float32BufferAttribute(corners, 3)),
        new THREE.LineBasicMaterial({ color: 0x2f6f9a, transparent: true, opacity: 0.8 }),
      );
      this.scene.add(this.outline);
    }
    // The long-wave speed where the pool is deepest, which the water's speed is a share of.
    let lowest = Infinity;
    for (const b of run.bed) lowest = Math.min(lowest, b);
    const level = this.uniform("uLevel").value as number;
    this.uniform("uWaveSpeed").value = Math.sqrt(9.81 * Math.max(level - lowest, 0.5));
    this.setStudio(true);
    this.setPreset("oblique");
    this.setTime(run.start);
    this.setExaggeration(2);
    this.resize();
  }

  /**
   * Draw a pool's break line coloured by how fast it peels, thick where it can be ridden, with a
   * ring where each surfer takes off and a ball where the wave is breaking for them now.
   */
  private markPool(pool: Pool): void {
    const thick = (line: PoolBreak[], pixels: number, order: number) => {
      const at: number[] = [];
      const colours: number[] = [];
      for (let n = 0; n + 1 < line.length; n++) {
        const [a, b] = [line[n] as PoolBreak, line[n + 1] as PoolBreak];
        // Rows between them do not break: no line there.
        if (Math.abs(b.y - a.y) > 4 * this.run.header.dy) continue;
        for (const p of [a, b]) {
          at.push(p.x, 0, -p.y);
          colours.push(...new THREE.Color(peelColour(p.speed, pool.maxSpeed)).toArray());
        }
      }
      if (at.length === 0) return;
      const geometry = new LineSegmentsGeometry().setPositions(at).setColors(colours);
      const material = new LineMaterial({ vertexColors: true, linewidth: pixels, depthTest: false, transparent: true });
      const mesh = new LineSegments2(geometry, material);
      mesh.renderOrder = order;
      mesh.frustumCulled = false;
      this.poolMarks.add(mesh);
    };
    thick(pool.breakLine, 2.5, 11);
    const flat = (geometry: THREE.BufferGeometry, colour: number, order: number) => {
      const mesh = new THREE.Mesh(geometry, new THREE.MeshBasicMaterial({ color: colour, depthTest: false, transparent: true }));
      mesh.renderOrder = order;
      this.poolMarks.add(mesh);
      return mesh;
    };
    for (const ride of pool.rides.filter((r) => r.length >= pool.minRide)) {
      thick(ride.line, 7, 12);
      const ring = flat(new THREE.RingGeometry(1.6, 2.4, 32).rotateX(-Math.PI / 2), 0xffffff, 13);
      ring.position.set(ride.from[0], 0, -ride.from[1]);
      const surfer = flat(new THREE.SphereGeometry(1.1, 20, 12), 0xffffff, 14);
      surfer.userData.ride = ride;
      this.surfers.push(surfer);
    }
  }

  private uniform(name: string): THREE.IUniform {
    const u = this.uniforms[name];
    if (!u) throw new Error(`no uniform ${name}`);
    return u;
  }

  /**
   * Show the tube from these sections of the pool's slices, laid along the break line where the
   * pool run's surface is hidden; `null` takes it away.
   */
  setTube(source: TubeSource | null): void {
    this.dirty = true;
    this.spray.visible = false;
    if (this.tube) {
      this.scene.remove(this.tube.mesh);
      this.tube.mesh.geometry.dispose();
      (this.tube.mesh.material as THREE.Material).dispose();
      this.tube.maskTexture.dispose();
      this.tube = null;
    }
    this.uniform("uTubeOn").value = 0;
    if (!source || source.sections.length === 0 || source.line.length === 0) return;
    const { nx, ny } = this.run.header;
    const rows = source.line.length * (source.mirrorWidth === null ? 1 : 2);
    const points = WINDOW.points;
    const geometry = new THREE.BufferGeometry();
    geometry.setAttribute("position", new THREE.BufferAttribute(new Float32Array(rows * points * 3), 3));
    geometry.setAttribute("normal", new THREE.BufferAttribute(new Float32Array(rows * points * 3), 3));
    geometry.setAttribute("speed", new THREE.BufferAttribute(new Float32Array(rows * points), 1));
    geometry.setAttribute("cover", new THREE.BufferAttribute(new Float32Array(rows * points), 1));
    geometry.setAttribute("foam", new THREE.BufferAttribute(new Float32Array(rows * points), 1));
    geometry.setAttribute("bed", new THREE.BufferAttribute(new Float32Array(rows * points), 1));
    geometry.setAttribute("edge", new THREE.BufferAttribute(new Float32Array(rows * points), 1));
    geometry.setIndex(new THREE.BufferAttribute(new Uint32Array(6 * rows * (points - 1)), 1));
    const material = new THREE.ShaderMaterial({
      vertexShader: TUBE_VERTEX,
      fragmentShader: TUBE_FRAGMENT,
      uniforms: {
        uSunDir: this.uniform("uSunDir"),
        uStudio: this.uniform("uStudio"),
        uKey: this.uniform("uKey"),
        uHeading: this.uniform("uHeading"),
        uGrid: this.uniform("uGrid"),
        uFade: this.uniform("uFade"),
        uFull: this.uniform("uFull"),
        uShallow: this.uniform("uShallow"),
        uDeep: this.uniform("uDeep"),
        uFoam: this.uniform("uFoam"),
        uSky: this.uniform("uSky"),
        uFoamOn: this.uniform("uFoamOn"),
        uLevel: this.uniform("uLevel"),
        uRange: this.uniform("uRange"),
        uTint: this.uniform("uTint"),
        uExag: this.uniform("uExag"),
        uClock: { value: 0 },
      },
      side: THREE.DoubleSide,
      transparent: true,
      // Where it lies on the pool run's surface, at its ends, it is drawn over it.
      polygonOffset: true,
      polygonOffsetFactor: -1,
      polygonOffsetUnits: -4,
    });
    const mesh = new THREE.Mesh(geometry, material);
    mesh.frustumCulled = false;
    // After the pool run's water: where the two lie together it is blended over it, rather than
    // shutting it out of the depth buffer and leaving the bed to show through.
    mesh.renderOrder = 5;
    this.scene.add(mesh);
    const mask = new Uint8Array(nx * ny);
    const maskTexture = coverTexture(mask, nx, ny);
    this.uniform("uTube").value = maskTexture;
    this.uniform("uTubeOn").value = 1;
    this.spray.frustumCulled = false;
    this.spray.renderOrder = 6;
    if (!this.spray.parent) this.scene.add(this.spray);
    this.spray.visible = (this.uniform("uFoamOn").value as number) > 0.5;
    // The studio grid's lines across the wave lie in the planes the middle slice's wave runs in.
    const middle = [...source.sections].sort((a, b) => a.breakY - b.breakY)[Math.floor(source.sections.length / 2)] as Section;
    (this.uniform("uHeading").value as THREE.Vector2).set(middle.dir[0], middle.dir[1]);
    // The slices' speeds are shares of their own offshore wave speed: the pool run's are taken on
    // the same scale, so the two agree where they meet.
    this.uniform("uWaveSpeed").value = middle.speed;
    this.tube = { source: { ...source, line: smoothLine(source.line) }, mesh, mask, maskTexture };
    this.updateTube();
  }

  /** Whether the view has a tube from slices to show. */
  get hasTube(): boolean {
    return this.tube !== null;
  }

  /**
   * Where the shots put the camera, once, and when: the moment the middle slice's lip is half way
   * to landing, paused, looking at the tube's middle a little past where the face stood vertical
   * (`shotPlaces` has where each stands). The camera is free from there, as for any preset; it does
   * not follow the wave.
   */
  get tubeShots(): { time: number; places: Record<Shot, ShotPlace> } | null {
    const source = this.tube?.source;
    if (!source) return null;
    const sorted = [...source.sections].sort((a, b) => a.breakY - b.breakY);
    const s = sorted[Math.floor(sorted.length / 2)] as Section;
    const line = source.line;
    const near = (y: number): PoolBreak =>
      line.reduce((a, b) => (Math.abs(b.y - y) < Math.abs(a.y - y) ? b : a), line[0] as PoolBreak);
    const [focus, ahead] = [near(s.breakY), near(s.breakY + 8)];
    const curl = s.slice.header.curl;
    const lip = curl?.time ?? s.breakT;
    const lands = s.slice.header.landing?.time ?? s.end;
    // The half shown above the centre line is the one the run holds.
    const y = (v: number) => (source.mirrorWidth === null ? v : source.mirrorWidth + v);
    const [ux, uy] = s.dir;
    // The tube's middle: a little past where the face stands vertical.
    const past = (curl ? curl.x - s.breakAt : 0) + 0.6;
    const tube = s.slice.header.landing?.tube_height ?? 0.8;
    const crest = curl?.crest ?? 1.5 * tube;
    // Along the break line, towards where it has yet to break.
    const [tx, ty] = [ahead.x - focus.x, ahead.y - focus.y];
    const along = Math.hypot(tx, ty) || 1;
    const places = shotPlaces({ x: focus.x + past * ux, y: focus.y + past * uy }, [tx / along, ty / along], [ux, uy], crest, tube);
    for (const place of Object.values(places)) {
      place.target[2] = y(place.target[2]);
      place.camera[2] = y(place.camera[2]);
    }
    return { time: focus.t + (0.5 * (lip + lands) - s.breakT), places };
  }

  /** Rebuild the tube for the time shown, and hide the pool run's surface under it. */
  private updateTube(): void {
    const tube = this.tube;
    if (!tube) return;
    const { source, mesh, mask } = tube;
    const { nx, ny, dx, dy } = this.run.header;
    const exag = this.uniform("uExag").value as number;
    const geometry = mesh.geometry;
    const position = geometry.getAttribute("position") as THREE.BufferAttribute;
    const speed = geometry.getAttribute("speed") as THREE.BufferAttribute;
    const coverAttribute = geometry.getAttribute("cover") as THREE.BufferAttribute;
    const cov = coverAttribute.array as Float32Array;
    const foamAttribute = geometry.getAttribute("foam") as THREE.BufferAttribute;
    const bedAttribute = geometry.getAttribute("bed") as THREE.BufferAttribute;
    const white = foamAttribute.array as Float32Array;
    const floor = bedAttribute.array as Float32Array;
    const edgeAttribute = geometry.getAttribute("edge") as THREE.BufferAttribute;
    const ends = edgeAttribute.array as Float32Array;
    (mesh.material as THREE.ShaderMaterial).uniforms.uClock!.value = this.time;
    // The pool run's surface and bed at a point, straight between the cells' centres.
    const sample = (field: Float32Array, x: number, y: number): number => {
      const fx = Math.min(Math.max(x / dx - 0.5, 0), nx - 1.001);
      const fy = Math.min(Math.max(y / dy - 0.5, 0), ny - 1.001);
      const [i, j] = [Math.floor(fx), Math.floor(fy)];
      const [u, w] = [fx - i, fy - j];
      const at = (a: number, b: number): number => field[(j + b) * nx + i + a] as number;
      return (at(0, 0) * (1 - u) + at(1, 0) * u) * (1 - w) + (at(0, 1) * (1 - u) + at(1, 1) * u) * w;
    };
    const eta = this.etaData;
    const bedField = this.run.bed;
    const index = geometry.getIndex() as THREE.BufferAttribute;
    const pos = position.array as Float32Array;
    const spd = speed.array as Float32Array;
    const idx = index.array as Uint32Array;
    const points = WINDOW.points;
    mask.fill(0);

    const rows = tubeAt(source.sections, source.line, this.time);
    // Each side of a mirrored pool, in the order its rows lie, so neighbours join up.
    const sides: { side: number; order: number[] }[] =
      source.mirrorWidth === null
        ? [{ side: 0, order: rows.map((_, n) => n) }]
        : [
            { side: -1, order: rows.map((_, n) => rows.length - 1 - n) },
            { side: 1, order: rows.map((_, n) => n) },
          ];
    let v = 0;
    let q = 0;
    let previous: { row: number; y: number } | null = null;
    // Each row laid: its vertices' first index, the run of joined rows it is in, and the cells under
    // it with how fully it covers each before its place in the run is known.
    type Laid = { v: number; run: number; cells: number[]; cover: number[]; mid: number[]; midCover: number[] };
    const laid: Laid[] = [];
    let run = -1;
    // How fully a row covers the water at distance d along it: fading in over the window's own
    // edge from each end, where its shape has eased into the pool run's surface.
    const fade = (d: number, first: number, last: number): number => {
      const t = Math.min(Math.max(Math.min(d - first, last - d) / WINDOW.edge, 0), 1);
      return t * t * (3 - 2 * t);
    };
    let placedRow: { x: number; y: number; ux: number; uy: number; first: number; last: number } | null = null;
    // Where spray is thrown from: the white points high on the wave, the lip's thrown edge and the
    // whitewater's crest.
    const emitters: Emitter[] = [];
    const level = this.uniform("uLevel").value as number;
    const high = level + 0.5 * (this.uniform("uRange").value as number);
    for (const { side, order } of sides) {
      previous = null;
      for (const n of order) {
        const row = rows[n];
        const p = source.line[n] as PoolBreak;
        if (!row) {
          previous = null;
          continue;
        }
        const y = side === 0 ? row.y : (source.mirrorWidth as number) + side * row.y;
        const [ux, uy] = side === 0 ? row.dir : [row.dir[0], side * row.dir[1]];
        const { xi, z, speed: s, keep, foam } = row.profile;
        cov.set(shadeOf(row.profile), v * points);
        white.set(foam, v * points);
        let [first, last] = [Infinity, -Infinity];
        for (let k = 0; k < points; k++) {
          const at = 3 * (v * points + k);
          const d = xi[k] as number;
          const [px, py] = [row.x + d * ux, y + d * uy];
          // Towards the pool run's surface where the row lets go of the slice's shape.
          const there = sample(eta, px, py);
          pos[at] = px;
          pos[at + 1] = (there + (keep[k] as number) * ((z[k] as number) - there)) * exag;
          pos[at + 2] = -py;
          spd[v * points + k] = s[k] as number;
          const w = foam[k] as number;
          const h = (pos[at + 1] as number) / exag;
          if (w > 0.55 && h > high && (keep[k] as number) > 0.5) emitters.push({ x: px, y: py, height: h, ux, uy, white: w });
          floor[v * points + k] = sample(bedField, px, py);
          first = Math.min(first, d);
          last = Math.max(last, d);
        }
        for (let k = 0; k < points; k++) ends[v * points + k] = fade(xi[k] as number, first, last);
        // The pool run's cells under it, each with how fully the row covers it there.
        const cover = (ox: number, oy: number, vx: number, vy: number, a: number, b: number, into: number[], how: number[]): void => {
          for (let d = a; d <= b; d += 0.25 * Math.min(dx, dy)) {
            const i = Math.floor((ox + d * vx) / dx);
            const j = Math.floor((oy + d * vy) / dy);
            if (i >= 0 && i < nx && j >= 0 && j < ny) {
              into.push(j * nx + i);
              how.push(fade(d, a, b));
            }
          }
        };
        const joined = previous !== null && Math.abs(previous.y - p.y) <= 2 * dy;
        if (!joined) run++;
        const here = { x: row.x, y, ux, uy, first, last };
        const placed: Laid = { v, run, cells: [], cover: [], mid: [], midCover: [] };
        cover(row.x, y, ux, uy, first, last, placed.cells, placed.cover);
        // And the cells half way to the row before, which a row's own line can pass between.
        if (joined && placedRow) {
          const m = placedRow;
          cover(
            0.5 * (m.x + here.x),
            0.5 * (m.y + here.y),
            0.5 * (m.ux + here.ux),
            0.5 * (m.uy + here.uy),
            Math.max(m.first, here.first),
            Math.min(m.last, here.last),
            placed.mid,
            placed.midCover,
          );
        }
        placedRow = here;
        laid.push(placed);
        if (previous && joined) {
          const a = previous.row * points;
          const b = v * points;
          for (let k = 0; k + 1 < points; k++) {
            idx.set([a + k, b + k, b + k + 1, a + k, b + k + 1, a + k + 1], q);
            q += 6;
          }
        }
        previous = { row: v, y: p.y };
        v++;
      }
    }
    // Across the band too the tube fades in from its outermost rows, over as far as along them, so
    // its sides leave neither a hole nor a seam. Then each cell is hidden as much as the tube covers it.
    const across = new Float32Array(laid.length);
    for (let a = 0; a < laid.length; ) {
      let b = a;
      while (b + 1 < laid.length && (laid[b + 1] as Laid).run === (laid[a] as Laid).run) b++;
      for (let k = a; k <= b; k++) {
        const t = Math.min(Math.min(k - a, b - k) * dy / WINDOW.edge, 1);
        across[k] = t * t * (3 - 2 * t);
      }
      a = b + 1;
    }
    laid.forEach((r, k) => {
      const w = across[k] as number;
      for (let i = 0; i < points; i++) ends[r.v * points + i] = (ends[r.v * points + i] as number) * w;
      const put = (cells: number[], how: number[], weight: number): void => {
        cells.forEach((c, i) => {
          mask[c] = Math.max(mask[c] as number, Math.round(255 * (how[i] as number) * weight));
        });
      };
      put(r.cells, r.cover, w);
      put(r.mid, r.midCover, Math.min(w, k > 0 ? (across[k - 1] as number) : 0));
    });
    geometry.setDrawRange(0, q);
    position.needsUpdate = true;
    speed.needsUpdate = true;
    coverAttribute.needsUpdate = true;
    foamAttribute.needsUpdate = true;
    bedAttribute.needsUpdate = true;
    edgeAttribute.needsUpdate = true;
    index.needsUpdate = true;
    geometry.computeVertexNormals();
    tube.maskTexture.needsUpdate = true;

    // The spray, thrown at the speed of the wave the slices made.
    const drops = sprayAt(emitters, this.time, this.uniform("uWaveSpeed").value as number, SPRAY_MAX);
    const sprayGeometry = this.spray.geometry;
    const where = sprayGeometry.getAttribute("position") as THREE.BufferAttribute;
    const tint = sprayGeometry.getAttribute("color") as THREE.BufferAttribute;
    const w = where.array as Float32Array;
    const c = tint.array as Float32Array;
    for (let n = 0; n < drops.count; n++) {
      w[3 * n] = drops.at[3 * n] as number;
      w[3 * n + 1] = (drops.at[3 * n + 1] as number) * exag;
      w[3 * n + 2] = -(drops.at[3 * n + 2] as number);
      const g = 0.8 * (drops.glow[n] as number);
      c.set([0.55 * g, 0.85 * g, g], 3 * n);
    }
    sprayGeometry.setDrawRange(0, drops.count);
    where.needsUpdate = true;
    tint.needsUpdate = true;
  }

  /** Show the tube or the pool run's own surface there. */
  setTubeShown(on: boolean): void {
    if (!this.tube) return;
    this.dirty = true;
    this.tube.mesh.visible = on;
    this.spray.visible = on && (this.uniform("uFoamOn").value as number) > 0.5;
    this.uniform("uTubeOn").value = on ? 1 : 0;
  }

  /** Show the surface at `t` seconds into the run. */
  setTime(t: number): void {
    this.dirty = true;
    this.time = t;
    this.run.sampleInto(t, this.etaData);
    this.etaTexture.needsUpdate = true;
    this.updateTube();
    if (this.run.hasField("breaking")) {
      if (this.pool) this.run.sampleBreakingInto(t, this.breakData);
      else this.run.sampleFieldInto("breaking", t, this.breakData);
      this.foamData.set(this.breakData);
      // A pool's break line runs across the grid at an angle, so its foam steps cell by cell;
      // softened over a few cells it reads as one band.
      if (this.pool) smoothCells(this.foamData, this.run.header.nx, this.run.header.ny, 2);
      this.breakTexture.needsUpdate = true;
    }
    for (const s of this.surfers) {
      const [x, y] = riderAt(s.userData.ride, t);
      s.position.set(x, 0, -y);
    }
  }

  /** The free-surface elevation being shown now. */
  get eta(): Float32Array {
    return this.etaData;
  }

  /** How close to breaking each cell is now, or `null` if the run did not record it. */
  get breaking(): Float32Array | null {
    return this.run.hasField("breaking") ? this.breakData : null;
  }

  /** Hide the strips that exist only for the numerics: the wave-maker's bump and the sides. */
  setCrop(on: boolean): void {
    this.dirty = true;
    this.uniform("uCropOn").value = on ? 1 : 0;
    const material = this.terrain.material as THREE.MeshStandardMaterial;
    material.clippingPlanes = on ? this.cropPlanes : [];
    material.needsUpdate = true;
  }

  /**
   * Colour the water by what happened there over the whole run: how much of it was spent
   * breaking, or how steep the surface ever got (0.06 and below is clear, 0.4 and above is
   * full red).
   */
  setOverlay(kind: Overlay): void {
    this.dirty = true;
    const height = kind === "height" ? this.run.waveHeight() : null;
    const tallest = height ? height.reduce((m, v) => Math.max(m, v), 0) || 1 : 1;
    const map = height
      ? height.map((v) => v / tallest)
      : kind === "steep"
        ? this.run.steepnessMap().map((s) => Math.min(Math.max((s - 0.06) / 0.34, 0), 1))
        : null;
    this.mapData.set(map ?? new Float32Array(this.mapData.length));
    this.mapTexture.needsUpdate = true;
    // Heights spread over the whole ramp, so 3 m and 5 m waves look different; steepness keeps
    // the ramp it had.
    (this.uniform("uMapRamp").value as THREE.Vector2).set(...(height ? [0.25, 1.0] : [0.1, 0.6]) as [number, number]);
    this.uniform("uMapOn").value = map ? 1 : 0;
  }

  /** Mark the line the side view is taken along, at `y` metres. */
  setTransect(y: number): void {
    this.dirty = true;
    this.transect.position.z = -y;
    this.transect.position.y = 2 * (this.uniform("uExag").value as number);
  }

  /** Stretch heights (bed and water together) to make small waves visible. */
  setExaggeration(factor: number): void {
    this.dirty = true;
    this.terrain.scale.y = factor;
    if (this.outline) this.outline.scale.y = factor;
    // A metre above still water, so the line shows over the troughs.
    this.breakLine.position.y = factor;
    this.poolMarks.position.y = factor;
    this.uniform("uExag").value = factor;
    this.transect.position.y = 2 * factor;
    this.updateTube();
  }

  setFoam(on: boolean): void {
    this.dirty = true;
    this.uniform("uFoamOn").value = on ? 1 : 0;
    this.spray.visible = on && this.tube !== null && this.tube.mesh.visible;
  }

  /**
   * The studio look (the surface on black, glowing, with a grid on it, and any land dark) or the
   * water look (see-through, the sky in it, the bed below).
   */
  setStudio(on: boolean): void {
    this.dirty = true;
    this.uniform("uStudio").value = on ? 1 : 0;
    // The bed stays, dark: under the opaque water it does not show, and on a coast the land does.
    (this.terrain.material as THREE.MeshStandardMaterial).color.setHex(on ? 0x2b2b2b : 0xffffff);
    if (this.outline) this.outline.visible = on;
    this.renderer.setClearColor(0x000000, on ? 1 : 0);
  }

  /** Mark the wave-maker line and the absorbing zones, which are numerical, not sea. */
  setZones(on: boolean): void {
    this.dirty = true;
    this.uniform("uZonesOn").value = on ? 1 : 0;
  }

  setPreset(preset: Preset): void {
    this.dirty = true;
    // Close in, the marks on the water would stand in front of the wave.
    const shot = (SHOTS as string[]).includes(preset);
    this.poolMarks.visible = !shot;
    this.breakLine.visible = !shot;
    this.transect.visible = !shot;
    this.glide = null;
    const { x0, x1, y0, y1 } = this.run.viewBox;
    const shore = Math.min(this.run.shoreline, x1);
    const sea = Math.max(shore - x0, 60); // how far the sea reaches from the wave-maker to the shore
    const width = y1 - y0;
    const midZ = -(y0 + y1) / 2;
    const e = this.uniform("uExag").value as number; // heights are stretched by this
    const target = new THREE.Vector3();
    const position = new THREE.Vector3();
    switch (preset) {
      case "oblique": // from the south-west corner, along the break
        target.set(x0 + 0.75 * sea, 0, -(y0 + 0.3 * width));
        position.set(x0 - 0.1 * sea, (0.28 * sea + 12) * Math.max(e / 3, 1), -y0 + 0.45 * sea);
        break;
      case "top": {
        // The shore runs up the screen, so the alongshore width is the vertical extent.
        const reach = Math.max(width, (sea + 80) / this.camera.aspect);
        const height = (0.55 * reach) / Math.tan(THREE.MathUtils.degToRad(this.camera.fov / 2));
        target.set(x0 + 0.5 * (sea + 80), 0, midZ);
        position.set(target.x, height, midZ + 1);
        break;
      }
      case "beach": // standing at the waterline, looking out along the lineup
        target.set(x0 + 0.3 * sea, 0, -(y0 + 0.62 * width));
        position.set(shore - 0.04 * sea, 5 * e, -(y0 + 0.18 * width));
        break;
      default: {
        const place = this.tubeShots?.places[preset];
        if (!place) return this.setPreset("oblique");
        target.set(place.target[0], place.target[1] * e, -place.target[2]);
        position.set(place.camera[0], place.camera[1] * e, -place.camera[2]);
        this.setLens(place.lens);
        break;
      }
    }
    // On an upright screen, step back so the width still fits.
    if (preset === "oblique") position.sub(target).multiplyScalar(Math.min(Math.max(1 / this.camera.aspect, 1), 2)).add(target);
    this.camera.position.copy(position);
    this.controls.target.copy(target);
    this.controls.update();
  }

  /** The lens, degrees from the top of the picture to the bottom: 70 wide, 42 normal, 26 long. */
  setLens(degrees: number): void {
    this.dirty = true;
    this.camera.fov = degrees;
    this.camera.updateProjectionMatrix();
  }

  /** Where the camera is now, to be put back in another view (heights as drawn, stretched). */
  get pose(): Pose {
    const at = (v: THREE.Vector3): [number, number, number] => [v.x, v.y, -v.z];
    return { camera: at(this.camera.position), target: at(this.controls.target), lens: this.lens };
  }

  set pose({ camera, target, lens }: Pose) {
    this.glide = null;
    this.setLens(lens);
    this.camera.position.set(camera[0], camera[1], -camera[2]);
    this.controls.target.set(target[0], target[1], -target[2]);
    this.controls.update();
  }

  /** The water speed, m/s, that the studio look's brightest colour stands for. */
  get fullSpeed(): number {
    return (this.uniform("uFull").value as number) * (this.uniform("uWaveSpeed").value as number);
  }

  get lens(): number {
    return this.camera.fov;
  }

  /**
   * Move the camera, and what it looks at with it, for `dt` seconds by the keys held: W and S
   * forward and back along the water, A and D sideways, Q and E down and up. As fast as a fifth of
   * the distance to what it looks at each second, at least 2 m/s, so it moves as briskly close in as
   * from afar.
   */
  fly(held: ReadonlySet<string>, dt: number): void {
    if (held.size === 0) return;
    const forward = new THREE.Vector3();
    this.camera.getWorldDirection(forward);
    forward.y = 0;
    if (forward.lengthSq() < 1e-9) forward.set(0, 0, -1);
    forward.normalize();
    const right = new THREE.Vector3(-forward.z, 0, forward.x);
    const step = new THREE.Vector3();
    const has = (k: string) => (held.has(k) ? 1 : 0);
    step.addScaledVector(forward, has("w") - has("s"));
    step.addScaledVector(right, has("d") - has("a"));
    step.y = has("e") - has("q");
    if (step.lengthSq() === 0) return;
    const speed = Math.max(0.2 * this.camera.position.distanceTo(this.controls.target), 2);
    step.normalize().multiplyScalar(speed * dt);
    this.camera.position.add(step);
    this.controls.target.add(step);
    this.dirty = true;
  }

  /**
   * Turn to look at what is under the screen point `(px, py)` (CSS pixels in the canvas) and orbit
   * round it from then on: the nearer of the tube, where it is drawn, and the water (or the ground
   * where it is dry), as shown at this time. Glides there over a third of a second, rather than
   * jumping. Nothing happens for a point on the sky or off the run.
   */
  focusAt(px: number, py: number): boolean {
    const rect = this.canvas.getBoundingClientRect();
    const pointer = new THREE.Vector2((px / rect.width) * 2 - 1, -(py / rect.height) * 2 + 1);
    const ray = new THREE.Raycaster();
    ray.setFromCamera(pointer, this.camera);
    let hit = this.marchSurface(ray.ray);
    if (this.tube && this.tube.mesh.visible) {
      const found = ray.intersectObject(this.tube.mesh, false)[0];
      if (found && (!hit || found.distance < hit.distanceTo(ray.ray.origin))) hit = found.point;
    }
    if (!hit) return false;
    this.glide = { from: this.controls.target.clone(), to: hit, start: performance.now() };
    this.dirty = true;
    return true;
  }

  /**
   * Where `ray` first meets the surface shown (the water, or the ground where it is dry), if within
   * the run: marched in steps of a hundredth of the way gone (at least 10 cm), then halved down.
   */
  private marchSurface(ray: THREE.Ray): THREE.Vector3 | null {
    const e = this.uniform("uExag").value as number;
    const { nx, ny, dx, dy } = this.run.header;
    const reach = 2 * Math.hypot(nx * dx, ny * dy) + ray.origin.length();
    const p = new THREE.Vector3();
    // Above the surface: positive; below it, or nothing under it: negative or NaN.
    const above = (t: number): number => {
      ray.at(t, p);
      const h = this.groundUnder(p.x, -p.z);
      return h === null ? Number.NaN : p.y - h * e;
    };
    let [t0, f0] = [0, above(0)];
    for (let t = 0.1; t < reach; t += Math.max(0.1, 0.01 * t)) {
      const f = above(t);
      if (f <= 0 && (f0 > 0 || Number.isNaN(f0))) {
        if (Number.isNaN(f0)) return ray.at(t, new THREE.Vector3()); // came in from off the run, under it
        let [a, b] = [t0, t];
        for (let k = 0; k < 24; k++) {
          const m = 0.5 * (a + b);
          if (above(m) > 0) a = m;
          else b = m;
        }
        return ray.at(b, new THREE.Vector3());
      }
      [t0, f0] = [t, f];
    }
    return null;
  }

  /** The surface shown at `(x, y)`, m: the water, or the ground where it is dry; null off the run. */
  private groundUnder(x: number, y: number): number | null {
    const { nx, ny, dx, dy } = this.run.header;
    const [i, j] = [Math.floor(x / dx), Math.floor(y / dy)];
    if (i < 0 || j < 0 || i >= nx || j >= ny) return null;
    const eta = this.etaData[j * nx + i] as number;
    const bed = this.run.bed[j * nx + i] as number;
    return eta - bed > 0.02 ? eta : bed;
  }

  private marksShown = 1;

  private glide: { from: THREE.Vector3; to: THREE.Vector3; start: number } | null = null;

  resize(): void {
    this.dirty = true;
    const w = this.canvas.clientWidth;
    const h = this.canvas.clientHeight;
    if (w === 0 || h === 0) return;
    this.renderer.setSize(w, h, false);
    this.composer.setPixelRatio(this.renderer.getPixelRatio());
    this.composer.setSize(w, h);
    this.camera.aspect = w / h;
    this.camera.updateProjectionMatrix();
  }

  /**
   * Draw if anything changed: the time, a setting, or the camera (which keeps gliding for a
   * moment after it is let go). A paused view with a still camera draws nothing, so it does not
   * keep the GPU busy at 60 frames a second.
   */
  render(): void {
    if (this.glide) {
      const u = Math.min((performance.now() - this.glide.start) / 330, 1);
      this.controls.target.lerpVectors(this.glide.from, this.glide.to, u * u * (3 - 2 * u));
      if (u >= 1) this.glide = null;
      this.dirty = true;
    }
    const moved = this.controls.update();
    if (!moved && !this.dirty) return;
    // Moved by hand, the camera stays out of the water: it is lifted to a little above the surface
    // under it. Not as the run plays: the camera does not follow the wave, and a wave may roll over it.
    if (moved) {
      const floor = (this.surfaceUnder(this.camera.position.x, -this.camera.position.z) + 0.3) * (this.uniform("uExag").value as number);
      if (this.camera.position.y < floor) this.camera.position.y = floor;
    }
    // The clipping planes follow how far the camera is from what it looks at, so it can come
    // within a metre of a wave without cutting into it, and still see a whole coast from afar.
    const distance = this.camera.position.distanceTo(this.controls.target);
    // Close in, the marks on the water (drawn over everything, and metres across) would stand in
    // front of the wave: they fade out as the camera comes within 90 m of what it looks at, and
    // are gone within 30 m.
    // In the studio look the surface fades into the dark from two and a half times as far as what
    // the camera looks at, and at least 80 m.
    this.uniform("uFade").value = Math.max(2.5 * distance, 80);
    const marks = THREE.MathUtils.smoothstep(distance, 30, 90);
    if (marks !== this.marksShown) {
      this.marksShown = marks;
      for (const group of [this.poolMarks, this.breakLine]) {
        group.traverse((o) => {
          const m = (o as THREE.Mesh).material as THREE.Material | undefined;
          if (m) m.opacity = (m.userData.opacity ??= m.opacity) * marks;
        });
      }
    }
    const near = Math.min(Math.max(distance * 0.005, 0.05), 1);
    const far = Math.min(Math.max(distance * 300, 2000), 30000);
    if (near !== this.camera.near || far !== this.camera.far) {
      this.camera.near = near;
      this.camera.far = far;
      this.camera.updateProjectionMatrix();
    }
    if ((this.uniform("uStudio").value as number) > 0.5) this.composer.render();
    else this.renderer.render(this.scene, this.camera);
    this.dirty = false;
  }

  /** The pool run's surface at the shown time at `(x, y)`, m; -Infinity outside the run or where it is dry. */
  private surfaceUnder(x: number, y: number): number {
    const { nx, ny, dx, dy } = this.run.header;
    const [i, j] = [Math.floor(x / dx), Math.floor(y / dy)];
    if (i < 0 || j < 0 || i >= nx || j >= ny) return -Infinity;
    const eta = this.etaData[j * nx + i] as number;
    return eta - (this.run.bed[j * nx + i] as number) > 0.02 ? eta : -Infinity;
  }

  dispose(): void {
    this.setTube(null);
    this.controls.dispose();
    this.terrain.geometry.dispose();
    this.water.geometry.dispose();
    (this.terrain.material as THREE.Material).dispose();
    (this.water.material as THREE.Material).dispose();
    this.etaTexture.dispose();
    this.bedTexture.dispose();
    this.breakTexture.dispose();
    this.mapTexture.dispose();
    this.transect.geometry.dispose();
    (this.transect.material as THREE.Material).dispose();
    this.breakLine.geometry.dispose();
    (this.breakLine.material as THREE.Material).dispose();
    for (const mark of this.poolMarks.children as THREE.Mesh[]) {
      mark.geometry.dispose();
      (mark.material as THREE.Material).dispose();
    }
    this.spray.geometry.dispose();
    (this.spray.material as THREE.Material).dispose();
    this.composer.dispose();
    this.renderer.dispose();
  }
}
