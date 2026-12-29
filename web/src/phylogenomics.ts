import * as THREE from 'three';
import { getTerrainCollarHeight, getTerrainSurfaceHeight } from './environment';
import {
  AltTopologySet,
  FractalTreeData,
  ReticulationKind,
  ViralKind,
} from './fractalData';
import { CurveSampleParams, sampleBranchCurve } from './crawlAdapter';

// ============================================================================
// 1. SPANISH MOSS (Tillandsia usneoides) 3D DRAPERY & DISCORDANCE BARK
// ============================================================================

export interface SpanishMossParams {
  /** 0..1 drape density (1 = heavy southern live-oak curtains, 0 = bare branch). */
  density: number;
  /** Relative hanging curtain length multiplier. */
  lengthScale: number;
  /** 0..1 warm amber-magenta discordance fissure glow on rapid-radiation bark. */
  discordance: number;
}

/**
 * Maps a gCF / bootstrap confidence percentage (0..100, or null) to 3D hanging
 * Spanish Moss drapery density & length (INVERTED: heavy moss = less confidence / tangled discordance):
 * - >= 92%: Clean bare oak bark (clear, unambiguous whole-genome consensus)
 * - 75-91%: Light sparse Spanish moss wisps
 * - 55-74%: Medium cascading moss beards (growing gene-tree conflict)
 * - < 55%: Heavy, dense curtains of hanging Spanish moss (rapid radiation / heavy ILS / low confidence!)
 */
export function confidenceToSpanishMossParams(conf: number | null): SpanishMossParams {
  if (conf === null) return { density: 0, lengthScale: 0, discordance: 0 };
  const pct = THREE.MathUtils.clamp(conf > 1 ? conf : conf * 100, 0, 100);

  // Inverted: 0 moss above ~93% consensus, building smoothly to heavy thick curtains below 55%
  const uncertaintyT = 1.0 - THREE.MathUtils.smoothstep(pct, 42, 93);
  const density = Math.pow(uncertaintyT, 0.85);
  const lengthScale = density > 0.01 ? THREE.MathUtils.lerp(0.48, 1.45, uncertaintyT) : 0;

  return { density, lengthScale, discordance: uncertaintyT };
}

/** Representative hex color for 2D tree view (bare oak wood = high consensus, silvery-sage moss = low confidence). */
export function confidenceToMossHex(conf: number | null): string {
  if (conf === null) return '#8b735a';
  const pct = conf > 1 ? conf : conf * 100;
  if (pct >= 90) return '#9c7856'; // clean bare oak wood (high consensus)
  if (pct >= 75) return '#b59a68'; // light sparse moss
  if (pct >= 55) return '#a4b592'; // medium silvery-sage moss
  return '#7fa676'; // heavy dense Spanish moss (low confidence / heavy ILS)
}

/**
 * Preserves the NATURAL dark oak PBR bark texture 100% untouched (no color paint or pink wash!),
 * letting the 3D hanging Spanish Moss drapery density & length tell the entire gCF concordance story.
 */
export function createSpanishMossBarkMaterial(
  baseBark: THREE.MeshStandardMaterial,
  _discordance: number,
  _timeUniform: { value: number },
  fogEnabled = true,
  dimScalar = 1.0,
): THREE.MeshStandardMaterial {
  if (fogEnabled && dimScalar >= 0.999) {
    return baseBark;
  }
  const mat = baseBark.clone();
  mat.fog = fogEnabled;
  if (dimScalar < 0.999) {
    mat.color = mat.color.clone().multiplyScalar(dimScalar);
  }
  return mat;
}

// Shared procedural Spanish Moss assets (created once and reused across engines)
let sharedSpanishMossTex: THREE.CanvasTexture | null = null;
let sharedSpanishMossGeo: THREE.BufferGeometry | null = null;

function seededRand(seed: number): () => number {
  let s = seed >>> 0;
  return () => {
    s = (s + 0x6d2b79f5) >>> 0;
    let t = Math.imul(s ^ (s >>> 15), s | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

/**
 * Generates a detailed alpha-cutout 256×512 procedural Spanish Moss (Tillandsia usneoides)
 * hanging curtain texture: tangled silvery-sage top crest breaking into cascading,
 * wavy, feathery bearded tendrils with alternating scaly curls.
 */
export function getSpanishMossTexture(): THREE.CanvasTexture {
  if (sharedSpanishMossTex) return sharedSpanishMossTex;

  const w = 256;
  const h = 512;
  const canvas = document.createElement('canvas');
  canvas.width = w;
  canvas.height = h;
  const ctx = canvas.getContext('2d')!;
  ctx.clearRect(0, 0, w, h);

  const rand = seededRand(84729);

  // Soft tangled silvery-sage top attachment tuft where moss drapes over the bark
  for (let i = 0; i < 38; i++) {
    const cx = w * 0.5 + (rand() - 0.5) * w * 0.58;
    const cy = 12 + rand() * 54;
    const rx = 10 + rand() * 24;
    const ry = 8 + rand() * 20;
    const shade = 0.72 + rand() * 0.35;
    const r = Math.round(146 * shade);
    const g = Math.round(166 * shade);
    const b = Math.round(134 * shade);
    ctx.fillStyle = `rgba(${r},${g},${b},${0.36 + rand() * 0.35})`;
    ctx.beginPath();
    ctx.ellipse(cx, cy, rx, ry, (rand() - 0.5) * 0.8, 0, Math.PI * 2);
    ctx.fill();
  }

  // Draw 46 cascading wavy, feathery Spanish moss strands of varied lengths
  const strandCount = 46;
  for (let s = 0; s < strandCount; s++) {
    const u = (s / (strandCount - 1)) * 2 - 1; // -1..1 across curtain width
    const centerBias = Math.max(0.08, 1 - u * u * 0.88);
    const startX = w * 0.5 + u * (w * 0.38) + (rand() - 0.5) * 14;
    const startY = 4 + rand() * 34;
    // Center strands cascade longest; edge wisps taper gracefully upward
    const strandLen = (150 + rand() * 345) * (0.42 + 0.58 * centerBias);
    const endY = Math.min(h - 10, startY + strandLen);
    const waveFreq = 0.032 + rand() * 0.035;
    const waveAmp = 5 + rand() * 11;
    const wavePhase = rand() * Math.PI * 2;
    const drift = -u * (10 + rand() * 18); // gentle natural taper inward toward tip

    const isHighlight = rand() > 0.55;
    const isShadow = !isHighlight && rand() > 0.55;
    const baseR = isHighlight ? 196 : isShadow ? 104 : 152;
    const baseG = isHighlight ? 210 : isShadow ? 124 : 172;
    const baseB = isHighlight ? 182 : isShadow ? 96 : 140;

    // Main sinuous stem
    ctx.beginPath();
    const steps = 28;
    const pts: Array<{ x: number; y: number }> = [];
    for (let k = 0; k <= steps; k++) {
      const t = k / steps;
      const y = startY + (endY - startY) * t;
      const x =
        startX +
        drift * t +
        Math.sin(y * waveFreq + wavePhase) * waveAmp * (0.45 + 0.55 * t) +
        Math.cos(y * waveFreq * 2.1 + wavePhase * 1.4) * (waveAmp * 0.28);
      pts.push({ x, y });
      if (k === 0) ctx.moveTo(x, y);
      else ctx.lineTo(x, y);
    }
    ctx.strokeStyle = `rgba(${baseR},${baseG},${baseB},${0.72 + rand() * 0.24})`;
    ctx.lineWidth = 1.6 + rand() * 2.0;
    ctx.lineCap = 'round';
    ctx.stroke();

    // Alternating tiny curved Tillandsia scaly leaves/curls along the strand!
    for (let k = 1; k < steps; k++) {
      const t = k / steps;
      const pt = pts[k];
      const side = k % 2 === 0 ? 1 : -1;
      const curlLen = (5.5 + rand() * 9.5) * (1.0 - t * 0.42);
      const angle = side * (0.55 + rand() * 0.75) + Math.PI * 0.5;
      const cx = pt.x + Math.cos(angle) * curlLen * 0.55 + side * 2.5;
      const cy = pt.y + Math.sin(angle) * curlLen * 0.4;
      const ex = pt.x + Math.cos(angle) * curlLen;
      const ey = pt.y + Math.sin(angle) * curlLen;

      ctx.beginPath();
      ctx.moveTo(pt.x, pt.y);
      ctx.quadraticCurveTo(cx, cy, ex, ey);
      const leafShade = 0.88 + rand() * 0.24;
      ctx.strokeStyle = `rgba(${Math.min(240, Math.round(baseR * leafShade))},${Math.min(245, Math.round(baseG * leafShade))},${Math.min(225, Math.round(baseB * leafShade))},${0.68 + rand() * 0.28})`;
      ctx.lineWidth = 1.3 + rand() * 1.6;
      ctx.stroke();

      // Occasional tiny fuzzy knot / beard clump along thicker upper strands
      if (t < 0.72 && rand() > 0.66) {
        ctx.fillStyle = `rgba(${baseR},${baseG},${baseB},0.52)`;
        ctx.beginPath();
        ctx.ellipse(
          pt.x + (rand() - 0.5) * 4,
          pt.y,
          2.6 + rand() * 3.5,
          4.0 + rand() * 5.0,
          (rand() - 0.5) * 0.6,
          0,
          Math.PI * 2,
        );
        ctx.fill();
      }
    }
  }

  const tex = new THREE.CanvasTexture(canvas);
  tex.colorSpace = THREE.SRGBColorSpace;
  tex.anisotropy = 4;
  tex.needsUpdate = true;
  sharedSpanishMossTex = tex;
  return tex;
}

/**
 * 3-plane crossed hanging curtain geometry with pivot at top center (y = 0)
 * hanging straight down to y = -1.0, gently subdivided vertically so the GPU
 * wind shader bends each hanging moss beard into a graceful swaying curve!
 */
export function getSpanishMossGeometry(): THREE.BufferGeometry {
  if (sharedSpanishMossGeo) return sharedSpanishMossGeo;

  const planes = 3;
  const ySegs = 5;
  const halfW = 0.34;
  const height = 1.0;

  const positions: number[] = [];
  const normals: number[] = [];
  const uvs: number[] = [];
  const indices: number[] = [];

  for (let p = 0; p < planes; p++) {
    const angle = (p / planes) * Math.PI + (p === 1 ? 0.14 : 0);
    const cosA = Math.cos(angle);
    const sinA = Math.sin(angle);
    const nx = -sinA;
    const nz = cosA;
    const baseVert = positions.length / 3;

    for (let iy = 0; iy <= ySegs; iy++) {
      const v = iy / ySegs; // 0 = top attachment, 1 = hanging tip
      const y = -v * height;
      // Subtle organic outward belly near upper third, tapering slightly at tip
      const widthMul = 0.88 + Math.sin(v * Math.PI) * 0.22;
      const bow = Math.sin(v * Math.PI) * 0.045;

      for (let ix = 0; ix <= 1; ix++) {
        const u = ix;
        const localX = (ix === 0 ? -halfW : halfW) * widthMul;
        const x = localX * cosA + bow * nx;
        const z = localX * sinA + bow * nz;
        positions.push(x, y, z);
        normals.push(nx, 0.25, nz);
        uvs.push(u, 1 - v); // UV top = 1, bottom = 0
      }
    }

    for (let iy = 0; iy < ySegs; iy++) {
      const r0 = baseVert + iy * 2;
      const r1 = baseVert + (iy + 1) * 2;
      indices.push(r0, r0 + 1, r1 + 1, r0, r1 + 1, r1);
    }
  }

  const geo = new THREE.BufferGeometry();
  geo.setAttribute('position', new THREE.Float32BufferAttribute(positions, 3));
  geo.setAttribute('normal', new THREE.Float32BufferAttribute(normals, 3));
  geo.setAttribute('uv', new THREE.Float32BufferAttribute(uvs, 2));
  geo.setIndex(indices);
  geo.computeVertexNormals();
  sharedSpanishMossGeo = geo;
  return geo;
}

/**
 * Injects gentle pendulum breeze sway into hanging Spanish Moss curtains.
 * Top (y = 0) remains firmly anchored to the branch bark while hanging tips
 * ripple organically with phase variation across the canopy.
 */
function attachSpanishMossWindShader(
  material: THREE.MeshStandardMaterial,
  timeUniform: { value: number },
): void {
  material.customProgramCacheKey = () => 'spanish-moss-wind-v1';

  material.onBeforeCompile = (shader) => {
    shader.uniforms.uMossWindTime = timeUniform;

    shader.vertexShader = shader.vertexShader
      .replace(
        '#include <common>',
        `#include <common>
uniform float uMossWindTime;
varying float vMossHang;`,
      )
      .replace(
        '#include <begin_vertex>',
        `#include <begin_vertex>
#ifdef USE_INSTANCING
  vec3 mOrigin = instanceMatrix[3].xyz;
#else
  vec3 mOrigin = modelMatrix[3].xyz;
#endif
float hang = clamp(-transformed.y, 0.0, 1.0);
vMossHang = hang;
float phase = dot(mOrigin, vec3(0.08, 0.05, 0.11));
float swayWeight = hang * hang;
transformed.x += sin(uMossWindTime * 1.15 + phase + hang * 1.8) * 0.11 * swayWeight;
transformed.z += cos(uMossWindTime * 0.88 + phase * 1.37 + hang * 1.5) * 0.085 * swayWeight;`,
      );

    shader.fragmentShader = shader.fragmentShader
      .replace(
        '#include <common>',
        `#include <common>
varying float vMossHang;`,
      )
      .replace(
        '#include <map_fragment>',
        `#include <map_fragment>
// Slightly deeper shaded sage near the bark attachment, silvery sunlit tips below
float lightGrad = mix(0.80, 1.14, smoothstep(0.05, 0.9, vMossHang));
diffuseColor.rgb *= lightGrad;`,
      );
  };
}

export interface SpanishMossBranchSpec {
  id: number;
  curveParams: CurveSampleParams;
  confidence: number | null;
  visible: boolean;
  growProgress: number;
  isLeaf: boolean;
}

/**
 * Single-draw-call GPU-instanced 3D hanging Spanish Moss curtain system.
 * Drapes realistic silvery-sage Tillandsia curtains from the undersides of branches
 * proportional to each branch's gCF / confidence score.
 */
export class SpanishMossSystem {
  public mesh: THREE.InstancedMesh;
  private readonly material: THREE.MeshStandardMaterial;
  private readonly dummyPos = new THREE.Vector3();
  private readonly dummyQuat = new THREE.Quaternion();
  private readonly dummyScale = new THREE.Vector3();
  private readonly dummyMat = new THREE.Matrix4();
  private readonly dummyColor = new THREE.Color();

  constructor(
    private readonly parentGroup: THREE.Group,
    timeUniform: { value: number },
  ) {
    this.material = new THREE.MeshStandardMaterial({
      map: getSpanishMossTexture(),
      alphaTest: 0.24,
      side: THREE.DoubleSide,
      roughness: 0.92,
      metalness: 0.0,
    });
    attachSpanishMossWindShader(this.material, timeUniform);

    this.mesh = this.createMesh(512);
    this.parentGroup.add(this.mesh);
  }

  private createMesh(capacity: number): THREE.InstancedMesh {
    const m = new THREE.InstancedMesh(getSpanishMossGeometry(), this.material, capacity);
    m.count = 0;
    m.visible = false;
    m.castShadow = false;
    m.receiveShadow = true;
    m.frustumCulled = false;
    m.userData = { isSpanishMoss: true };
    m.setColorAt(0, new THREE.Color(0xffffff));
    return m;
  }

  private ensureCapacity(needed: number): void {
    if (needed <= this.mesh.instanceMatrix.count) return;
    const newCap = Math.max(needed + 256, this.mesh.instanceMatrix.count * 2);
    this.parentGroup.remove(this.mesh);
    this.mesh.dispose();
    this.mesh = this.createMesh(newCap);
    this.parentGroup.add(this.mesh);
  }

  public rebuild(enabled: boolean, branches: Iterable<SpanishMossBranchSpec>, seed: number): void {
    if (!enabled) {
      this.mesh.count = 0;
      this.mesh.visible = false;
      return;
    }

    interface CurtainPlacement {
      pos: THREE.Vector3;
      yaw: number;
      widthScale: number;
      lenScale: number;
      color: THREE.Color;
    }

    const placements: CurtainPlacement[] = [];
    const up = new THREE.Vector3(0, 1, 0);

    for (const b of branches) {
      if (!b.visible || b.growProgress < 0.4) continue;
      const { density, lengthScale } = confidenceToSpanishMossParams(b.confidence);
      if (density <= 0.02) continue;

      const chordLen = b.curveParams.p0.distanceTo(b.curveParams.p2);
      if (chordLen < 0.08) continue;

      // More curtains on low-confidence / discordant boughs so rapid radiations stand out immediately
      const maxCurtains = b.isLeaf ? 3 : 7;
      const count = Math.max(1, Math.round(density * maxCurtains));

      for (let k = 0; k < count; k++) {
        const h1 = deterministicHash(b.id * 17 + k, seed + 13);
        const h2 = deterministicHash(b.id * 31 + k, seed + 29);
        const h3 = deterministicHash(b.id * 43 + k, seed + 59);
        const t = THREE.MathUtils.clamp((k + 0.3 + h1 * 0.45) / (count + 0.15), 0.16, 0.88);
        const s = sampleBranchCurve(b.curveParams, t);

        // Hang neatly from the side/underside of the branch bark!
        // Compute a lateral direction perpendicular to tangent & mostly horizontal
        const side = new THREE.Vector3().crossVectors(s.tangent, up);
        if (side.lengthSq() < 1e-4) side.copy(s.uAxis);
        else side.normalize();
        const sideSign = k % 2 === 0 ? 1 : -1;
        const lateralJitter = (h2 - 0.5) * 0.45;

        const attachPos = s.pos
          .clone()
          .addScaledVector(side, sideSign * s.radius * (0.45 + Math.abs(lateralJitter) * 0.5))
          .addScaledVector(up, -s.radius * 0.42);

        // Scale strictly proportional to local branch radius & segment length -> 100% fractal scale-invariant!
        const baseHangLen = Math.min(chordLen * 0.72, Math.max(s.radius * 3.8, chordLen * 0.34));
        const lenScale = baseHangLen * lengthScale * (0.72 + h3 * 0.58) * b.growProgress;
        const widthScale = Math.max(s.radius * 1.15, lenScale * 0.34) * (0.82 + h2 * 0.36);

        // Subtle natural silvery-sage color variation across curtains
        const sageTint = new THREE.Color(0xcbd6be).lerp(new THREE.Color(0x9cb391), h1);
        sageTint.multiplyScalar(0.88 + h3 * 0.24);

        placements.push({
          pos: attachPos,
          yaw: h2 * Math.PI * 2,
          widthScale,
          lenScale,
          color: sageTint,
        });
      }
    }

    if (placements.length === 0) {
      this.mesh.count = 0;
      this.mesh.visible = false;
      return;
    }

    this.ensureCapacity(placements.length);
    for (let i = 0; i < placements.length; i++) {
      const p = placements[i];
      this.dummyPos.copy(p.pos);
      this.dummyQuat.setFromAxisAngle(up, p.yaw);
      this.dummyScale.set(p.widthScale, p.lenScale, p.widthScale);
      this.dummyMat.compose(this.dummyPos, this.dummyQuat, this.dummyScale);
      this.mesh.setMatrixAt(i, this.dummyMat);
      this.dummyColor.copy(p.color);
      this.mesh.setColorAt(i, this.dummyColor);
    }

    this.mesh.count = placements.length;
    this.mesh.visible = true;
    this.mesh.instanceMatrix.needsUpdate = true;
    if (this.mesh.instanceColor) this.mesh.instanceColor.needsUpdate = true;
  }

  public dispose(): void {
    this.parentGroup.remove(this.mesh);
    this.mesh.dispose();
    this.material.dispose();
  }
}

// ============================================================================
// 2. ORGANIC BOTANICAL LIANA VINES, WGD RINGS & 3D GHOST GENE TREES
// ============================================================================

export type ReticulationFilter = 'all' | 'retrovirus' | 'endosymbiosis' | 'introgression';

export interface PhylogenomicLayerSettings {
  showReticulations: boolean;
  reticulationFilter: ReticulationFilter;
  showWgd: boolean;
  showGhostTrees: boolean;
}

export interface PhylogenomicAnchor {
  pos: THREE.Vector3;
  radius: number;
  tangent: THREE.Vector3;
  isActive: boolean;
  isExact: boolean;
}

export interface PhylogenomicSceneContext {
  rootOffset: THREE.Vector3;
  rootScale: number;
  treeBounds: THREE.Box3;
}

export interface ViralCladeInfo {
  index: number;
  name: string;
  path: string[];
  summary: string;
  viralIndices: number[];
}

export type PhylogenomicSelection =
  | { kind: 'reticulation'; index: number }
  | { kind: 'viral'; index: number }
  | { kind: 'viralClade'; index: number }
  | { kind: 'wgd'; index: number }
  | { kind: 'altTopology'; index: number; altSubIndex?: number };

export const RETICULATION_COLORS: Record<ReticulationKind, number> = {
  retrovirus: 0x6b5846, // natural dark walnut woody liana
  endosymbiosis: 0x5c634d, // natural mossy-olive banyan root
  introgression: 0x7c6449, // natural warm cedar woody vine
  hgt: 0x666158, // natural weathered ash-brown liana
  hybrid: 0x755942, // natural warm chestnut woody vine
};

export const RETICULATION_SAP_COLORS: Record<ReticulationKind, number> = {
  retrovirus: 0xe6d2a8, // soft warm pale-gold pollen mote
  endosymbiosis: 0xc9d9b8, // soft pale-sage dew mote
  introgression: 0xe5c88c, // soft warm honey mote
  hgt: 0xc8d2cc, // soft warm mist mote
  hybrid: 0xe0be8c, // soft warm amber-pollen mote
};

export const RETICULATION_HEX: Record<ReticulationKind, string> = {
  retrovirus: '#c084fc',
  endosymbiosis: '#2dd4bf',
  introgression: '#fbbf24',
  hgt: '#38bdf8',
  hybrid: '#fb923c',
};

const ALT_FILAMENT_COLORS = [0xf59e0b, 0x22d3ee, 0xc084fc];
const Z_AXIS = new THREE.Vector3(0, 0, 1);
const UP_AXIS = new THREE.Vector3(0, 1, 0);

// Shared procedural organic vine bark, curved briar thorn, botanical bud, and shelf fungus assets
let sharedVineBarkTex: THREE.CanvasTexture | null = null;
let sharedVineThornGeo: THREE.BufferGeometry | null = null;
let sharedViralBudGeo: THREE.BufferGeometry | null = null;
let sharedShelfFungusTex: THREE.CanvasTexture | null = null;

function getVineBarkTexture(): THREE.CanvasTexture {
  if (sharedVineBarkTex) return sharedVineBarkTex;
  const w = 128;
  const h = 256;
  const canvas = document.createElement('canvas');
  canvas.width = w;
  canvas.height = h;
  const ctx = canvas.getContext('2d')!;

  // Rich natural weathered liana bark base (neutral warm grey-brown so material tint looks organic)
  ctx.fillStyle = '#8a7a68';
  ctx.fillRect(0, 0, w, h);

  const rand = seededRand(51923);
  // Natural twisted woody bark fibers, dark furrows & mossy lichen flecks
  for (let i = 0; i < 82; i++) {
    const x0 = rand() * w;
    const isLightRidge = i % 5 === 0;
    const isMossyFleck = i % 9 === 0;
    if (isMossyFleck) {
      ctx.strokeStyle = `rgba(${104 + Math.round(rand() * 28)}, ${118 + Math.round(rand() * 26)}, ${86 + Math.round(rand() * 22)}, ${0.34 + rand() * 0.3})`;
    } else if (isLightRidge) {
      ctx.strokeStyle = `rgba(${168 + Math.round(rand() * 28)}, ${154 + Math.round(rand() * 24)}, ${134 + Math.round(rand() * 22)}, ${0.32 + rand() * 0.28})`;
    } else {
      ctx.strokeStyle = `rgba(${56 + Math.round(rand() * 36)}, ${46 + Math.round(rand() * 30)}, ${36 + Math.round(rand() * 26)}, ${0.42 + rand() * 0.42})`;
    }
    ctx.lineWidth = isLightRidge ? 1.5 + rand() * 2.0 : 2.0 + rand() * 4.2;
    ctx.beginPath();
    for (let y = 0; y <= h; y += 16) {
      const x = x0 + Math.sin((y / h) * Math.PI * 2 + i) * 7.5;
      if (y === 0) ctx.moveTo(x, y);
      else ctx.lineTo(x, y);
    }
    ctx.stroke();
  }

  // Subtle horizontal bark knots & lenticels along vine stem
  for (let i = 0; i < 58; i++) {
    ctx.fillStyle = `rgba(36, 28, 22, ${0.24 + rand() * 0.28})`;
    ctx.fillRect(rand() * w, rand() * h, 5 + rand() * 13, 1.4 + rand() * 2.0);
  }

  const tex = new THREE.CanvasTexture(canvas);
  tex.wrapS = THREE.RepeatWrapping;
  tex.wrapT = THREE.RepeatWrapping;
  tex.colorSpace = THREE.SRGBColorSpace;
  sharedVineBarkTex = tex;
  return tex;
}

/**
 * Sculpted curved woody briar thorn (rose/bramble prickle):
 * broad elliptical base anchored at y = 0, curving gracefully backward (+Z)
 * as it tapers to a sharp needle point at y = 1.0.
 */
function getVineThornGeometry(): THREE.BufferGeometry {
  if (sharedVineThornGeo) return sharedVineThornGeo;

  const rings = 6;
  const radialSegs = 8;
  const stride = radialSegs + 1;
  const positions: number[] = [];
  const uvs: number[] = [];
  const indices: number[] = [];

  for (let iy = 0; iy <= rings; iy++) {
    const t = iy / rings; // 0 = flared woody base, 1 = sharp tip
    // Graceful recurved briar hook along +Z and rising along +Y
    const y = t * 1.0;
    const zCurve = Math.pow(t, 1.85) * 0.34;
    // Broad flared base pinching smoothly into a sharp tapered spine
    const rMain = Math.pow(1 - t, 1.35) * 0.34;
    // Slightly laterally flattened along Z (like real rose/bramble prickles!)
    const rx = rMain * 0.78;
    const rz = rMain * (1.28 - t * 0.25);

    for (let ir = 0; ir <= radialSegs; ir++) {
      const u = ir / radialSegs;
      const theta = u * Math.PI * 2;
      const x = Math.cos(theta) * rx;
      const z = zCurve + Math.sin(theta) * rz;
      positions.push(x, y, z);
      uvs.push(u, t);
    }
  }

  for (let iy = 0; iy < rings; iy++) {
    const r0 = iy * stride;
    const r1 = (iy + 1) * stride;
    for (let ir = 0; ir < radialSegs; ir++) {
      // Outward-facing CCW winding: (+Y) x (+Z) = (+X) so front faces are solid & properly lit!
      indices.push(r0 + ir, r1 + ir + 1, r0 + ir + 1, r0 + ir, r1 + ir, r1 + ir + 1);
    }
  }

  const geo = new THREE.BufferGeometry();
  geo.setAttribute('position', new THREE.Float32BufferAttribute(positions, 3));
  geo.setAttribute('uv', new THREE.Float32BufferAttribute(uvs, 2));
  geo.setIndex(indices);
  geo.computeVertexNormals();
  sharedVineThornGeo = geo;
  return geo;
}

/**
 * Builds a gossamer, hair-thin 3D Spider-Web Silk bridge (`THREE.LineSegments` geometry)
 * connecting a viral bud on the miniature Retrovirus Tree to an infected cellular host limb:
 * - Main sagging bridge silk strand
 * - 2 wispy offset companion draglines with natural asymmetric cobweb sag
 * - Delicate orb-web cross-lacing / spiral silk rungs woven between draglines (denser near anchors)
 * - Tiny spun radial cobweb anchor webs gripping the viral bud and cellular host bark!
 */
function buildSpiderWebSilkGeometry(
  curve: THREE.CatmullRomCurve3,
  budPos: THREE.Vector3,
  budRadius: number,
  hostAnchor: PhylogenomicAnchor | null,
  seedIdx: number,
): THREE.BufferGeometry {
  const segPts: number[] = [];
  const pushSeg = (a: THREE.Vector3, b: THREE.Vector3) => {
    segPts.push(a.x, a.y, a.z, b.x, b.y, b.z);
  };

  const steps = 36;
  const dist = Math.max(1.0, curve.getLength());
  const mainPts: THREE.Vector3[] = [];
  const upperPts: THREE.Vector3[] = [];
  const lowerPts: THREE.Vector3[] = [];

  const chord = new THREE.Vector3().subVectors(curve.getPoint(1), curve.getPoint(0));
  const sideDir = new THREE.Vector3().crossVectors(chord, UP_AXIS);
  if (sideDir.lengthSq() < 1e-4) sideDir.set(1, 0, 0);
  sideDir.normalize();

  const phaseA = deterministicHash(seedIdx, 37) * Math.PI * 2;
  const phaseB = deterministicHash(seedIdx, 61) * Math.PI * 2;
  const webSpan = THREE.MathUtils.clamp(dist * 0.032, 1.4, 5.2);

  for (let k = 0; k <= steps; k++) {
    const t = k / steps;
    const p = curve.getPointAt(t);
    mainPts.push(p);

    // Companion silk draglines flare slightly into triangular cobweb guy-fans near the ends
    // and drape gently asymmetrically across the span (never parallel power lines!)
    const endPinch = Math.sin(Math.min(1, t * 7.0) * Math.PI * 0.5) * Math.sin(Math.min(1, (1 - t) * 7.0) * Math.PI * 0.5);
    const bell = 0.35 + 0.65 * Math.sin(t * Math.PI);
    const upOff = webSpan * (0.55 + 0.55 * Math.sin(t * Math.PI * 2.0 + phaseA)) * endPinch;
    const lowOff = webSpan * (0.75 + 0.65 * Math.cos(t * Math.PI * 1.7 + phaseB)) * bell * endPinch;
    const latA = Math.sin(t * Math.PI * 2.5 + phaseA) * webSpan * 0.45 * endPinch;
    const latB = -Math.cos(t * Math.PI * 2.1 + phaseB) * webSpan * 0.52 * endPinch;

    upperPts.push(
      p.clone().addScaledVector(UP_AXIS, upOff).addScaledVector(sideDir, latA),
    );
    lowerPts.push(
      p.clone().addScaledVector(UP_AXIS, -lowOff).addScaledVector(sideDir, latB),
    );
  }

  // 1. Main dragline + 2 delicate companion silk draglines
  for (let k = 0; k < steps; k++) {
    pushSeg(mainPts[k], mainPts[k + 1]);
    pushSeg(upperPts[k], upperPts[k + 1]);
    pushSeg(lowerPts[k], lowerPts[k + 1]);
  }

  // 2. Delicate orb-web cross-lacing rungs woven between the silk strands (denser near tree anchors!)
  for (let k = 1; k < steps; k++) {
    const t = k / steps;
    const nearEnd = t < 0.28 || t > 0.72;
    if (nearEnd || k % 2 === 0) {
      pushSeg(mainPts[k], upperPts[Math.min(steps, k + (k % 2 === 0 ? 1 : 0))]);
    }
    if (nearEnd || k % 2 === 1) {
      pushSeg(mainPts[k], lowerPts[Math.max(0, k - (k % 2 === 0 ? 0 : 1))]);
    }
    // Occasional delicate diagonal cobweb cross-thread spanning upper <-> lower
    if (k % 4 === 2) {
      pushSeg(upperPts[k], lowerPts[Math.min(steps, k + 1)]);
    }
  }

  // 3. Delicate near-side cobweb anchor fan resting strictly on the incoming bark surface
  //    (NEVER wrapping around the back side of wide branches!)
  if (hostAnchor && hostAnchor.isExact) {
    const hostTan = hostAnchor.tangent.clone().normalize();
    const hub = mainPts[Math.max(0, steps - 3)];
    const approach = new THREE.Vector3().subVectors(hub, hostAnchor.pos);
    const surfNormal = approach.clone().addScaledVector(hostTan, -approach.dot(hostTan));
    if (surfNormal.lengthSq() < 1e-4) surfNormal.crossVectors(hostTan, UP_AXIS);
    if (surfNormal.lengthSq() < 1e-4) surfNormal.set(-1, 0, 0);
    surfNormal.normalize();
    const latDir = new THREE.Vector3().crossVectors(hostTan, surfNormal).normalize();

    const spokes = 6;
    const axialSpread = THREE.MathUtils.clamp(hostAnchor.radius * 1.05, 1.8, 7.5);
    const barkAnchors: THREE.Vector3[] = [];
    const surfDir = new THREE.Vector3();

    for (let s = 0; s < spokes; s++) {
      const u = (s / (spokes - 1)) * 2 - 1; // -1..1 along the near-side bark face
      // Keep circumferential angle strictly on the front hemisphere (<= ~32 deg from surfNormal)
      const theta = ((s % 2 === 0 ? 1 : -1) * (0.22 + 0.28 * (1 - Math.abs(u)))) + (deterministicHash(seedIdx, s) - 0.5) * 0.14;
      const axial = u * axialSpread;
      surfDir
        .set(0, 0, 0)
        .addScaledVector(surfNormal, Math.cos(theta))
        .addScaledVector(latDir, Math.sin(theta))
        .normalize();
      const grip = hostAnchor.pos
        .clone()
        .addScaledVector(surfDir, hostAnchor.radius * 1.015)
        .addScaledVector(hostTan, axial);
      barkAnchors.push(grip);
      pushSeg(hub, grip);
    }

    // 2 delicate crescent cobweb cross-strands woven across the front-side guy-lines
    for (const frac of [0.42, 0.74]) {
      for (let s = 0; s < spokes - 1; s++) {
        const a = hub.clone().lerp(barkAnchors[s], frac);
        const b = hub.clone().lerp(barkAnchors[s + 1], frac);
        pushSeg(a, b);
      }
    }
  }

  // 4. Tiny gossamer guy-lines anchoring the silk around the viral bud
  const budAnchorR = Math.max(budRadius * 1.1, 1.4);
  const firstMid = mainPts[Math.min(3, steps)];
  for (let s = 0; s < 5; s++) {
    const a = (s / 5) * Math.PI * 2 + phaseA;
    const grip = budPos
      .clone()
      .addScaledVector(sideDir, Math.cos(a) * budAnchorR)
      .addScaledVector(UP_AXIS, Math.sin(a) * budAnchorR * 0.75);
    pushSeg(grip, firstMid);
  }

  const geo = new THREE.BufferGeometry();
  geo.setAttribute('position', new THREE.Float32BufferAttribute(segPts, 3));
  return geo;
}

/**
 * Sculpted 3D Unopened Botanical Bud (for the miniature oak-bark Retrovirus Tree — no leaves!):
 * plump ovoid oak/winter terminal bud with flared basal calyx cup, overlapping 5-fold imbricate
 * bud-scale ridges, and pointed apex along +Y.
 */
export function getViralBudGeometry(): THREE.BufferGeometry {
  if (sharedViralBudGeo) return sharedViralBudGeo;

  const rings = 14;
  const radialSegs = 15;
  const stride = radialSegs + 1;
  const positions: number[] = [];
  const uvs: number[] = [];
  const indices: number[] = [];

  for (let iy = 0; iy <= rings; iy++) {
    const t = iy / rings; // 0 = twig collar base, 1 = pointed bud tip
    const y = t * 1.85;
    // Plump teardrop silhouette: tight stem collar -> swollen lower-mid belly -> graceful pointed tip
    let rBase: number;
    if (iy === 0) {
      // Solid closed base cap so buds never look hollow when viewed from underneath
      rBase = 0.001;
    } else if (t < 0.14) {
      const u = t / 0.14;
      rBase = THREE.MathUtils.lerp(0.20, 0.42, u);
    } else {
      const u = (t - 0.14) / 0.86;
      rBase = Math.sin(Math.pow(u, 0.68) * Math.PI) * 0.68;
      if (t > 0.96) rBase = Math.max(0.015, rBase);
    }

    for (let ir = 0; ir <= radialSegs; ir++) {
      const u = ir / radialSegs;
      const theta = u * Math.PI * 2;
      // Subtle overlapping spiral bud-scale imbrication (5-fold phyllotaxis ridges)
      const scaleStep = Math.sin(theta * 5.0 + t * 5.2) * 0.08 + Math.cos(theta * 3.0 - t * 3.5) * 0.05;
      const calyxFlare = t > 0.08 && t < 0.24 ? Math.sin(((t - 0.08) / 0.16) * Math.PI) * 0.10 : 0;
      const r = Math.max(0.008, rBase * (1.0 + scaleStep) + calyxFlare);
      positions.push(Math.cos(theta) * r, y, Math.sin(theta) * r);
      uvs.push(u, t);
    }
  }

  for (let iy = 0; iy < rings; iy++) {
    const r0 = iy * stride;
    const r1 = (iy + 1) * stride;
    for (let ir = 0; ir < radialSegs; ir++) {
      // Outward-facing CCW winding: (+Y) x (+Z) = (+X) so front faces are solid & properly lit!
      indices.push(r0 + ir, r1 + ir + 1, r0 + ir + 1, r0 + ir, r1 + ir, r1 + ir + 1);
    }
  }

  const geo = new THREE.BufferGeometry();
  geo.setAttribute('position', new THREE.Float32BufferAttribute(positions, 3));
  geo.setAttribute('uv', new THREE.Float32BufferAttribute(uvs, 2));
  geo.setIndex(indices);
  geo.computeVertexNormals();
  sharedViralBudGeo = geo;
  return geo;
}

/**
 * Procedural concentric-banded Turkey-Tail / Oak Bracket Fungus texture (Trametes / Ganoderma):
 * v = 0 (bark hinge base) -> v = 1 (ruffled velvety cream outer margin).
 */
function getShelfFungusTexture(): THREE.CanvasTexture {
  if (sharedShelfFungusTex) return sharedShelfFungusTex;

  const w = 256;
  const h = 256;
  const canvas = document.createElement('canvas');
  canvas.width = w;
  canvas.height = h;
  const ctx = canvas.getContext('2d')!;

  // Concentric wood-fungus color zones from bark attachment (y=0) to pale outer lip (y=h)
  const grad = ctx.createLinearGradient(0, 0, 0, h);
  grad.addColorStop(0.0, '#442c1d'); // deep chestnut-umber bark hinge
  grad.addColorStop(0.24, '#7d4d2c'); // rich warm russet-mahogany band
  grad.addColorStop(0.46, '#b8844c'); // warm golden-tan shelf zone
  grad.addColorStop(0.62, '#5e3c24'); // crisp dark sepia polypore ring
  grad.addColorStop(0.76, '#cfa56d'); // pale ochre velvety ring
  grad.addColorStop(0.89, '#efe5cc'); // creamy white outer growth margin
  grad.addColorStop(1.0, '#f7f1e1'); // soft ivory rim
  ctx.fillStyle = grad;
  ctx.fillRect(0, 0, w, h);

  const rand = seededRand(73917);
  // Subtle concentric growth ridges
  for (let i = 0; i < 18; i++) {
    const y = (i / 18) * h + (rand() - 0.5) * 6;
    ctx.strokeStyle = i % 2 === 0 ? 'rgba(42, 24, 14, 0.22)' : 'rgba(248, 238, 214, 0.20)';
    ctx.lineWidth = 1.5 + rand() * 3.0;
    ctx.beginPath();
    for (let x = 0; x <= w; x += 16) {
      const yy = y + Math.sin((x / w) * Math.PI * 6 + i) * 3.5;
      if (x === 0) ctx.moveTo(x, yy);
      else ctx.lineTo(x, yy);
    }
    ctx.stroke();
  }

  // Fine radial velvety striations from hinge to outer margin
  for (let i = 0; i < 95; i++) {
    const x = rand() * w;
    ctx.strokeStyle =
      i % 3 === 0 ? 'rgba(255, 248, 230, 0.14)' : 'rgba(46, 28, 16, 0.16)';
    ctx.lineWidth = 1 + rand() * 1.5;
    ctx.beginPath();
    ctx.moveTo(x, 0);
    ctx.lineTo(x + (rand() - 0.5) * 14, h);
    ctx.stroke();
  }

  const tex = new THREE.CanvasTexture(canvas);
  tex.colorSpace = THREE.SRGBColorSpace;
  tex.wrapS = THREE.RepeatWrapping;
  tex.wrapT = THREE.ClampToEdgeWrapping;
  tex.needsUpdate = true;
  sharedShelfFungusTex = tex;
  return tex;
}

/**
 * Sculpts a realistic 3D cluster of 5 overlapping fan-shaped Shelf Mushrooms / Bracket Fungi
 * growing directly out of an oak branch's bark (used for Class II DNA Transposons like Transib & SPIN!).
 * Local frame: branch axis = Z, outward radial growth = +X, lateral tangent = Y.
 */
function buildShelfFungusClusterGeometry(
  branchRadius: number,
  seedIdx: number,
  isOnBurl = false,
): THREE.BufferGeometry {
  const positions: number[] = [];
  const uvs: number[] = [];
  const indices: number[] = [];

  // 5 staggered, overlapping fan-shaped shelf brackets of varied sizes like real oak polypores
  const specs = [
    { zOff: 0.0, azOff: 0.0, reach: 1.0, width: 1.05, thick: 0.28, tilt: 0.08 },
    { zOff: 0.58, azOff: 0.42, reach: 0.80, width: 0.86, thick: 0.23, tilt: 0.14 },
    { zOff: -0.56, azOff: -0.38, reach: 0.84, width: 0.90, thick: 0.24, tilt: -0.05 },
    { zOff: 0.96, azOff: -0.26, reach: 0.58, width: 0.66, thick: 0.18, tilt: 0.18 },
    { zOff: -0.94, azOff: 0.30, reach: 0.62, width: 0.70, thick: 0.19, tilt: -0.10 },
  ];

  // When growing out of a swollen WGD burl (~1.55x branchRadius), embed roots deep inside the
  // branch core (`0.78 * branchRadius`) and extend reach so caps emerge flush out of the burl bark
  // with zero floating gap (whether WGD burls are toggled on OR off!).
  const embedR = branchRadius * 0.78;
  const baseReach = isOnBurl
    ? Math.max(branchRadius * 2.25, 3.2)
    : Math.max(branchRadius * 1.42, 2.35);
  const zSpread = Math.max(branchRadius * (isOnBurl ? 0.55 : 0.65), 1.35);
  const arcSegs = 14;
  const radSegs = 6;
  const rStride = arcSegs + 1;

  for (let s = 0; s < specs.length; s++) {
    const sp = specs[s];
    const hVar = 0.88 + deterministicHash(seedIdx * 17 + s, 29) * 0.26;
    const reach = baseReach * sp.reach * hVar;
    const halfWidth = baseReach * sp.width * (isOnBurl ? 0.58 : 0.72) * hVar;
    const maxThick = reach * sp.thick * (isOnBurl ? 0.78 : 1.0);
    const zCenter = sp.zOff * zSpread;
    const azCenter = sp.azOff + (deterministicHash(seedIdx + s, 43) - 0.5) * 0.24;
    const cosAz = Math.cos(azCenter);
    const sinAz = Math.sin(azCenter);
    const wavePhase = deterministicHash(seedIdx * 11 + s, 71) * Math.PI * 2;

    // Build top & bottom surfaces of one fan-shaped shelf bracket, then stitch outer lip
    const topBase = positions.length / 3;
    const botBase = topBase + (radSegs + 1) * rStride;

    // Helper to transform local shelf coords (sx outward, sy sideways, sz along branch) onto branch surface
    const pushShelfVert = (sx: number, sy: number, sz: number, u: number, v: number) => {
      // Embed root inside the branch core so shelves grow solidly out of the wood/burl with zero gap!
      const rad = embedR + sx;
      const wx = rad * cosAz - sy * sinAz;
      const wy = rad * sinAz + sy * cosAz;
      const wz = zCenter + sz;
      positions.push(wx, wy, wz);
      uvs.push(u, v);
    };

    // 1. Top domed surface (concentric banded texture)
    for (let ir = 0; ir <= radSegs; ir++) {
      const v = ir / radSegs; // 0 = bark hinge, 1 = outer wavy rim
      for (let ia = 0; ia <= arcSegs; ia++) {
        const u = ia / arcSegs;
        const phi = (u - 0.5) * Math.PI * 0.92; // fan spread angle
        const ruffle = Math.sin(phi * 5.0 + wavePhase) * 0.08 * v * v;
        const rLocal = v * reach * (1.0 + ruffle);
        const sx = Math.cos(phi) * rLocal;
        const sy = Math.sin(phi) * Math.pow(v, 0.78) * halfWidth * (1.0 + ruffle * 0.5);
        // Gentle domed upper cap arching slightly upward (+Z) with organic wavy margin
        const dome = Math.sin(v * Math.PI * 0.85) * maxThick * 0.85 + (1.0 - v) * maxThick * 0.45;
        const edgeWave = Math.sin(phi * 4.0 + wavePhase) * maxThick * 0.28 * v * v;
        const sz = dome + edgeWave + v * reach * sp.tilt;
        pushShelfVert(sx, sy, sz, u, v);
      }
    }

    // 2. Underside pale porous surface
    for (let ir = 0; ir <= radSegs; ir++) {
      const v = ir / radSegs;
      for (let ia = 0; ia <= arcSegs; ia++) {
        const u = ia / arcSegs;
        const phi = (u - 0.5) * Math.PI * 0.92;
        const ruffle = Math.sin(phi * 5.0 + wavePhase) * 0.08 * v * v;
        const rLocal = v * reach * (1.0 + ruffle);
        const sx = Math.cos(phi) * rLocal;
        const sy = Math.sin(phi) * Math.pow(v, 0.78) * halfWidth * (1.0 + ruffle * 0.5);
        const underCurve = -(1.0 - v) * maxThick * 0.55;
        const edgeWave = Math.sin(phi * 4.0 + wavePhase) * maxThick * 0.28 * v * v;
        const sz = underCurve + edgeWave + v * reach * sp.tilt;
        // Sample creamy-ivory outer margin of texture for porous pale underside!
        pushShelfVert(sx, sy, sz, u, 0.92);
      }
    }

    // Triangulate top surface (+winding) & underside (-winding)
    for (let ir = 0; ir < radSegs; ir++) {
      for (let ia = 0; ia < arcSegs; ia++) {
        const t00 = topBase + ir * rStride + ia;
        const t01 = t00 + 1;
        const t10 = t00 + rStride;
        const t11 = t10 + 1;
        indices.push(t00, t10, t11, t00, t11, t01);

        const b00 = botBase + ir * rStride + ia;
        const b01 = b00 + 1;
        const b10 = b00 + rStride;
        const b11 = b10 + 1;
        indices.push(b00, b11, b10, b00, b01, b11);
      }
    }

    // Stitch creamy outer rim lip between top & bottom at ir = radSegs
    const tRim = topBase + radSegs * rStride;
    const bRim = botBase + radSegs * rStride;
    for (let ia = 0; ia < arcSegs; ia++) {
      indices.push(tRim + ia, bRim + ia, bRim + ia + 1, tRim + ia, bRim + ia + 1, tRim + ia + 1);
    }
  }

  const geo = new THREE.BufferGeometry();
  geo.setAttribute('position', new THREE.Float32BufferAttribute(positions, 3));
  geo.setAttribute('uv', new THREE.Float32BufferAttribute(uvs, 2));
  geo.setIndex(indices);
  geo.computeVertexNormals();
  return geo;
}

/**
 * Builds a crisp compact floating pill label sprite matching the main cellular tree's
 * dark glass clade pills (used on the miniature oak-bark Retrovirus Tree).
 */
function createViralCladeLabelSprite(
  title: string,
  subtitle?: string,
  accentStroke = 'rgba(217, 155, 67, 0.75)',
): { sprite: THREE.Sprite; texture: THREE.CanvasTexture; material: THREE.SpriteMaterial; aspect: number } {
  const canvas = document.createElement('canvas');
  const ctx = canvas.getContext('2d')!;
  const hasSub = Boolean(subtitle);
  const titleFont = `700 ${hasSub ? 32 : 30}px system-ui, -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif`;
  const subFont = `500 21px system-ui, -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif`;

  ctx.font = titleFont;
  const tw = Math.ceil(ctx.measureText(title).width);
  let sw = 0;
  if (subtitle) {
    ctx.font = subFont;
    sw = Math.ceil(ctx.measureText(subtitle).width);
  }
  const w = Math.max(180, Math.max(tw, sw) + 48);
  const h = hasSub ? 96 : 62;
  canvas.width = w;
  canvas.height = h;

  ctx.fillStyle = 'rgba(11, 18, 30, 0.88)';
  ctx.beginPath();
  ctx.roundRect(4, 4, w - 8, h - 8, hasSub ? 22 : 26);
  ctx.fill();

  ctx.strokeStyle = accentStroke;
  ctx.lineWidth = hasSub ? 3.5 : 2.5;
  ctx.stroke();

  ctx.textAlign = 'center';
  ctx.textBaseline = 'middle';
  ctx.fillStyle = hasSub ? '#fef3c7' : '#e2e8f0';
  ctx.font = titleFont;
  ctx.fillText(title, w * 0.5, hasSub ? 36 : h * 0.5 + 1);

  if (subtitle) {
    ctx.fillStyle = '#cbd5e1';
    ctx.font = subFont;
    ctx.fillText(subtitle, w * 0.5, 68);
  }

  const texture = new THREE.CanvasTexture(canvas);
  texture.colorSpace = THREE.SRGBColorSpace;
  texture.needsUpdate = true;
  const material = new THREE.SpriteMaterial({
    map: texture,
    transparent: true,
    depthTest: false,
    depthWrite: false,
  });
  const sprite = new THREE.Sprite(material);
  sprite.renderOrder = 12;
  return { sprite, texture, material, aspect: w / h };
}

const VIRAL_CLADE_SUMMARIES: Record<string, string> = {
  Revtraviricetes:
    'The real ICTV viral class uniting reverse-transcribing viruses and retroelements that share a homologous Reverse Transcriptase (RT) enzyme — responsible for ~8% of human DNA (ERVs) plus major brain and placental innovations.',
  Ortervirales:
    'Viral order uniting Long Terminal Repeat (LTR) retrotransposons (Metaviridae) and true enveloped retroviruses (Retroviridae), all sharing homologous Gag capsid, Pol reverse-transcriptase, and integrase architecture.',
  Retroviridae:
    'True enveloped RNA retroviruses that convert their genome into DNA and permanently splice it into host chromosomes — becoming Endogenous Retroviruses (ERVs) whenever they infect germline cells.',
  'Metaviridae (Ty3/Gypsy)':
    'Ancient LTR retrotransposons closely related to Retroviridae; domesticated into vertebrate Arc neuronal memory capsids (~375 Ma) and mammalian PEG10/RTL1 placental genes (~160 Ma).',
  'Class I (Gamma-like)':
    'Gammaretrovirus-like endogenous retroviruses — the most prolific source of domesticated Syncytin placental fusion genes across primates, rodents, carnivores, ruminants, rabbits, tenrecs, and skinks, plus MER41 innate-immunity switches.',
  'Class II (Beta-like)':
    'Betaretrovirus-like endogenous retroviruses including human-specific HERV-K (HML-2, active as an antiviral shield in 8-cell embryos) and sheep enJSRV (blocking modern infectious lung retroviruses).',
  'Class III (Spuma / MaLR)':
    'Spumaretrovirus-like / MaLR ancient retroelements including THE1B, which wired placental CRH hormone timing for human labor and birth (~45 Ma).',
  'Gammaretrovirus (Live)':
    'Actively circulating infectious Gammaretroviruses like Koala Retrovirus (KoRV), currently caught in the act of invading koala germline DNA in real time.',
  'Non-LTR (LINE/SINE)':
    'Non-LTR reverse-transcribing elements (LINE-1 and Alu SINEs) that make up over 30% of the human genome — including the single AluY insertion in TBXT that eliminated the tail in apes and humans (~25 Ma).',
  Lentivirus:
    'Complex exogenous retroviruses (HIV-1, SIV, FIV) capable of infecting non-dividing cells; circulate horizontally across primates and carnivores without typically entering germline DNA.',
  Deltaretrovirus:
    'Exogenous retroviruses including HTLV-1 (first human retrovirus discovered in 1980) and bovine leukemia virus.',
  Alpharetrovirus:
    'Avian retroviruses including Rous Sarcoma Virus (RSV, 1911) — the landmark cancer virus that led to the discovery of reverse transcriptase and cellular oncogenes (v-src).',
  Caulimoviridae:
    'Reverse-transcribing double-stranded DNA plant pararetroviruses (Order Ortervirales) including Cauliflower Mosaic Virus (CaMV), famous for its 35S promoter.',
  Blubervirales:
    'Sister order to Ortervirales within Class Revtraviricetes — compact circular DNA viruses (Hepadnaviridae) that replicate through an RNA intermediate via reverse transcription.',
  Hepadnaviridae:
    'Family of reverse-transcribing DNA viruses including Hepatitis B Virus (HBV) and its bird and reptile hepadnavirus relatives.',
  Virosphere:
    'Multi-realm non-cellular virosphere uniting reverse-transcribing viruses (Revtraviricetes), negative-strand RNA viruses (Riboviria: Bornaviruses & Ebola/Filoviruses), domesticated wasp Polydnaviruses (Naldaviricetes), and Giant DNA Viruses (Varidnaviria).',
  'Riboviria (RNA Viruses)':
    'RNA virus realm (RNA-dependent RNA polymerase). Although non-retroviral, ancient Bornaviruses and Filoviruses were accidentally reverse-transcribed by host LINE-1 enzymes into primate, bat, and rodent genomes!',
  Mononegavirales:
    'Order of negative-sense single-stranded RNA viruses including Bornaviridae (Borna disease) and Filoviridae (Ebola & Marburg) — both left permanent fossil genes (NIRVs) inside mammalian DNA.',
  Bornaviridae:
    'Negative-strand RNA viruses whose nucleoprotein genes (EBLNs) were repeatedly captured by LINE-1 reverse transcription in primates (~40 Ma) and squirrels, where some now act as antiviral shields (Horie et al. 2010 Nature).',
  Filoviridae:
    'Family containing Ebola and Marburg viruses; ancient filovirus-like fossils (NIRVs) integrated into bat and rodent genomes ~30 Ma ago (Taylor et al. 2010 BMC Evol Biol).',
  'Naldaviricetes (Polydnaviruses)':
    'Large nuclear arthropod DNA viruses (including Nudiviridae & Baculoviridae) domesticated ~100 Ma ago inside parasitoid wasp chromosomes to manufacture immune-suppressing biological syringes (Bézier et al. 2009 Science).',
  'Bracovirus (Nudiviridae)':
    'Domesticated nudivirus permanently integrated into Braconid wasp genomes ~100 Ma ago; wasp ovaries mass-produce viral particles to disarm caterpillar immune systems.',
  Ichnovirus:
    'Independently domesticated large DNA virus integrated into Ichneumonid parasitoid wasp genomes — remarkable convergent viral symbiosis alongside Bracoviruses.',
  'Varidnaviria (Giant Viruses)':
    'Realm of double-jelly-roll capsid dsDNA viruses including Nucleocytoviricota (Giant Viruses) and Virophages — giant amoeba-infecting viruses carrying hundreds to >2,500 genes and trading DNA with early eukaryotes (Schulz et al. 2020 Nature).',
  Nucleocytoviricota:
    'Nucleocytoplasmic Large DNA Viruses (NCLDVs / Giant Viruses) including Mimivirus, Pandoravirus, and Tupanvirus — rivals to small bacteria in physical size and genome complexity.',
  Mimiviridae:
    'Giant amoeba-infecting viruses (Mimivirus & Tupanvirus) equipped with translation machinery genes and parasitized by their own viruses (Sputnik Virophage).',
  Pandoraviridae:
    'Amphora-shaped giant viruses (Pandoravirus) with massive ~2.5 Mb genomes — larger than many parasitic bacteria — exchanging genes with Acanthamoeba hosts.',
};

/**
 * Builds a smooth, organic oak limb matching the main cellular tree's tapered bark tubes
 * with a closed hemispherical wooden fork-dome at the distal tip so branch junctions never
 * expose hollow flat ends!
 */
function buildOrganicOakLimbGeometry(
  curve: THREE.Curve<THREE.Vector3>,
  rStart: number,
  rEnd: number,
  segments: number,
  radialSegs: number,
  isTrunkBase = false,
  capTipDome = true,
): THREE.BufferGeometry {
  const positions: number[] = [];
  const normals: number[] = [];
  const uvs: number[] = [];
  const indices: number[] = [];

  const stride = radialSegs + 1;
  const len = Math.max(0.5, curve.getLength());
  const vRepeat = Math.max(1.2, len / Math.max(0.6, rStart * 5.2));
  const pt = new THREE.Vector3();
  const tan = new THREE.Vector3();
  const nDir = new THREE.Vector3();
  const vert = new THREE.Vector3();

  // Compute twist-free parallel-transport frames along the curve (prevents Frenet flip kinks at forks!)
  const tangents: THREE.Vector3[] = [];
  const frameN: THREE.Vector3[] = [];
  const frameB: THREE.Vector3[] = [];
  for (let i = 0; i <= segments; i++) {
    const t = i / segments;
    tangents.push(curve.getTangent(t).normalize());
  }
  const initT = tangents[0];
  let n0 = new THREE.Vector3(1, 0, 0);
  if (Math.abs(initT.dot(n0)) > 0.9) n0.set(0, 0, 1);
  n0.addScaledVector(initT, -initT.dot(n0)).normalize();
  const b0 = new THREE.Vector3().crossVectors(initT, n0).normalize();
  frameN.push(n0);
  frameB.push(b0);

  const qRot = new THREE.Quaternion();
  for (let i = 1; i <= segments; i++) {
    qRot.setFromUnitVectors(tangents[i - 1], tangents[i]);
    const ni = frameN[i - 1].clone().applyQuaternion(qRot);
    ni.addScaledVector(tangents[i], -ni.dot(tangents[i])).normalize();
    const bi = new THREE.Vector3().crossVectors(tangents[i], ni).normalize();
    frameN.push(ni);
    frameB.push(bi);
  }

  for (let i = 0; i <= segments; i++) {
    const t = i / segments;
    curve.getPoint(t, pt);
    const N = frameN[i];
    const B = frameB[i];
    const baseR = THREE.MathUtils.lerp(rStart, rEnd, Math.pow(t, 0.88));
    const rootFlare = isTrunkBase && t < 0.18 ? 1.0 + Math.pow((0.18 - t) / 0.18, 2.0) * 0.36 : 1.0;

    for (let j = 0; j <= radialSegs; j++) {
      const u = j / radialSegs;
      const theta = u * Math.PI * 2;
      const buttress =
        isTrunkBase && t < 0.16 ? 1.0 + Math.sin(theta * 5.0) * 0.08 * ((0.16 - t) / 0.16) : 1.0;
      const r = baseR * rootFlare * buttress;
      nDir
        .set(0, 0, 0)
        .addScaledVector(N, Math.cos(theta))
        .addScaledVector(B, Math.sin(theta))
        .normalize();
      vert.copy(pt).addScaledVector(nDir, r);
      positions.push(vert.x, vert.y, vert.z);
      normals.push(nDir.x, nDir.y, nDir.z);
      uvs.push(u * 2.0, t * vRepeat);
    }
  }

  const domeRings = capTipDome ? 3 : 0;
  if (capTipDome) {
    curve.getPoint(1.0, pt);
    tan.copy(tangents[segments]);
    const N = frameN[segments];
    const B = frameB[segments];
    for (let d = 1; d <= domeRings; d++) {
      const phi = (d / domeRings) * (Math.PI * 0.5);
      const r = Math.max(0.005, rEnd * Math.cos(phi));
      const axial = Math.sin(phi) * rEnd * 0.62;
      const center = pt.clone().addScaledVector(tan, axial);
      for (let j = 0; j <= radialSegs; j++) {
        const u = j / radialSegs;
        const theta = u * Math.PI * 2;
        nDir
          .set(0, 0, 0)
          .addScaledVector(N, Math.cos(theta) * Math.cos(phi))
          .addScaledVector(B, Math.sin(theta) * Math.cos(phi))
          .addScaledVector(tan, Math.sin(phi))
          .normalize();
        vert
          .copy(center)
          .addScaledVector(N, Math.cos(theta) * r)
          .addScaledVector(B, Math.sin(theta) * r);
        positions.push(vert.x, vert.y, vert.z);
        normals.push(nDir.x, nDir.y, nDir.z);
        uvs.push(u * 2.0, vRepeat + (d / domeRings) * 0.2);
      }
    }
  }

  const totalRings = segments + domeRings;
  for (let i = 0; i < totalRings; i++) {
    const r0 = i * stride;
    const r1 = (i + 1) * stride;
    for (let j = 0; j < radialSegs; j++) {
      indices.push(r0 + j, r0 + j + 1, r1 + j + 1, r0 + j, r1 + j + 1, r1 + j);
    }
  }

  const geo = new THREE.BufferGeometry();
  geo.setAttribute('position', new THREE.Float32BufferAttribute(positions, 3));
  geo.setAttribute('normal', new THREE.Float32BufferAttribute(normals, 3));
  geo.setAttribute('uv', new THREE.Float32BufferAttribute(uvs, 2));
  geo.setIndex(indices);
  return geo;
}

/**
 * Builds an organic gravity-draped 3D catenary liana curve between p0 -> p3.
 * Vines hang naturally downward under gravity (like real jungle lianas & banyan
 * aerial roots) with subtle multi-frequency botanical meander and gentle lateral
 * separation so neighboring vines drape cleanly without clipping into the ground.
 */
function buildOrganicVineCurve(
  p0: THREE.Vector3,
  p3: THREE.Vector3,
  index: number,
  isPortalStub: boolean,
): THREE.CatmullRomCurve3 {
  const chord = new THREE.Vector3().subVectors(p3, p0);
  const dist = Math.max(0.5, chord.length());
  const mid = new THREE.Vector3().addVectors(p0, p3).multiplyScalar(0.5);

  const sideDir = new THREE.Vector3().crossVectors(chord, UP_AXIS);
  if (sideDir.lengthSq() < 1e-4) sideDir.set(1, 0, 0);
  sideDir.normalize();

  const perpUp = new THREE.Vector3().crossVectors(sideDir, chord).normalize();
  if (perpUp.y < 0) perpUp.negate();

  const fanSign = (deterministicHash(index, 17) - 0.5) * 2.0;
  const outFromCenter = mid.clone();
  outFromCenter.y = 0;
  if (outFromCenter.lengthSq() > 1e-4) outFromCenter.normalize();
  else outFromCenter.set(0, 0, 1);

  // True gravity catenary sag: hangs DOWNWARD (-UP_AXIS), deeper on slack horizontal spans
  // and forming a natural drooping J-drape on steep climbing vines!
  const minEndY = Math.min(p0.y, p3.y);
  const rawSag = dist * (isPortalStub ? 0.22 : 0.20 + deterministicHash(index, 31) * 0.16);
  // Keep hanging belly gracefully above the meadow floor (never sinking underground!)
  const maxSafeSag = Math.max(dist * 0.08, (mid.y - Math.max(2.2, minEndY * 0.28)) * 1.15);
  const gravitySag = Math.min(rawSag, Math.max(1.5, maxSafeSag));

  const sideBow = dist * fanSign * (0.09 + deterministicHash(index, 47) * 0.11);
  const outBow = dist * (0.06 + deterministicHash(index, 61) * 0.07);

  // Asymmetric weight toward the lower end makes steep vines hang realistically under gravity
  const lowerStartBias = p0.y <= p3.y ? 1.12 : 0.88;
  const lowerEndBias = p3.y < p0.y ? 1.12 : 0.88;

  const c1 = p0
    .clone()
    .lerp(p3, 0.30)
    .addScaledVector(UP_AXIS, -gravitySag * lowerStartBias)
    .addScaledVector(sideDir, sideBow * 0.85)
    .addScaledVector(outFromCenter, outBow * 0.85);
  const c2 = p0
    .clone()
    .lerp(p3, 0.70)
    .addScaledVector(UP_AXIS, -gravitySag * lowerEndBias)
    .addScaledVector(sideDir, sideBow * 0.92)
    .addScaledVector(outFromCenter, outBow);

  const baseBezier = new THREE.CubicBezierCurve3(p0, c1, c2, p3);

  // Inject smooth multi-frequency organic botanical meander along the hanging vine
  const sampleCount = isPortalStub ? 12 : 20;
  const phaseA = deterministicHash(index, 71) * Math.PI * 2;
  const phaseB = deterministicHash(index, 83) * Math.PI * 2;
  const meanderAmp = dist * (isPortalStub ? 0.026 : 0.024);

  const pts: THREE.Vector3[] = [];
  for (let k = 0; k <= sampleCount; k++) {
    const t = k / sampleCount;
    const p = baseBezier.getPoint(t);
    const env = Math.sin(t * Math.PI);
    const wave1 = Math.sin(t * Math.PI * 3.0 + phaseA) * meanderAmp * env;
    const wave2 = Math.cos(t * Math.PI * 5.0 + phaseB) * (meanderAmp * 0.42) * env;
    p.addScaledVector(sideDir, wave1).addScaledVector(perpUp, wave2);
    // Keep hanging vine above the ground plane when at root level
    if (minEndY > 0.5 && p.y < 1.8) {
      p.y = 1.8 + (1.8 - p.y) * 0.05;
    }
    pts.push(p);
  }

  return new THREE.CatmullRomCurve3(pts, false, 'centripetal');
}

/**
 * Builds a single merged organic vine BufferGeometry consisting of:
 * 1. A gently fluted, tapering primary liana stem (flaring slightly at branch attachment roots)
 * 2. A slender secondary twining tendril spiraling helically around the primary stem!
 */
function buildBraidedVineGeometry(
  curve: THREE.CatmullRomCurve3,
  baseRadius: number,
  segments: number,
  seedIdx: number,
): THREE.BufferGeometry {
  const positions: number[] = [];
  const normals: number[] = [];
  const uvs: number[] = [];
  const indices: number[] = [];

  const frames = curve.computeFrenetFrames(segments, false);
  const radialSegs = 8;
  const stride = radialSegs + 1;
  const twistRate = 10.0 + deterministicHash(seedIdx, 97) * 6.0;
  const vRepeatLen = Math.max(2.5, curve.getLength() / Math.max(0.4, baseRadius * 9));

  const pt = new THREE.Vector3();
  const nDir = new THREE.Vector3();
  const vert = new THREE.Vector3();

  // 1. Primary fluted, subtly tapering woody liana stem
  for (let i = 0; i <= segments; i++) {
    const t = i / segments;
    curve.getPointAt(t, pt);
    const N = frames.normals[i];
    const B = frames.binormals[i];
    // Slightly thicker rooted grip at ends, graceful slimmer stem mid-span
    const endFlare = 1.0 + 0.34 * Math.pow(Math.abs(t * 2 - 1), 3.0);
    const knotWave = 1.0 + 0.08 * Math.sin(t * Math.PI * 9.0 + seedIdx);
    const segR = baseRadius * endFlare * knotWave;

    for (let j = 0; j <= radialSegs; j++) {
      const theta = (j / radialSegs) * Math.PI * 2;
      const flute = 1.0 + 0.13 * Math.sin(theta * 3.0 + t * twistRate);
      const r = segR * flute;
      const cosT = Math.cos(theta);
      const sinT = Math.sin(theta);

      nDir.set(0, 0, 0).addScaledVector(N, cosT).addScaledVector(B, sinT).normalize();
      vert.copy(pt).addScaledVector(nDir, r);

      positions.push(vert.x, vert.y, vert.z);
      normals.push(nDir.x, nDir.y, nDir.z);
      uvs.push(j / radialSegs, t * vRepeatLen);
    }
  }

  for (let i = 0; i < segments; i++) {
    const r0 = i * stride;
    const r1 = (i + 1) * stride;
    for (let j = 0; j < radialSegs; j++) {
      indices.push(r0 + j, r0 + j + 1, r1 + j + 1, r0 + j, r1 + j + 1, r1 + j);
    }
  }

  // 2. Secondary slender twining tendril wrapping helically around the main vine!
  const tendrilSegs = Math.max(24, Math.round(segments * 1.15));
  const tendrilRadSegs = 5;
  const tStride = tendrilRadSegs + 1;
  const tendrilBaseVert = positions.length / 3;
  const tendrilWraps = 4.5 + deterministicHash(seedIdx, 107) * 3.0;
  const tendrilStartPhase = deterministicHash(seedIdx, 113) * Math.PI * 2;
  const tFrames = curve.computeFrenetFrames(tendrilSegs, false);
  const center = new THREE.Vector3();

  for (let i = 0; i <= tendrilSegs; i++) {
    const t = i / tendrilSegs;
    curve.getPointAt(t, pt);
    const N = tFrames.normals[i];
    const B = tFrames.binormals[i];

    const spiralAngle = tendrilStartPhase + t * Math.PI * 2 * tendrilWraps;
    const orbitR = baseRadius * (1.28 + 0.22 * Math.sin(t * Math.PI * 3.0));
    center
      .copy(pt)
      .addScaledVector(N, Math.cos(spiralAngle) * orbitR)
      .addScaledVector(B, Math.sin(spiralAngle) * orbitR);

    const endFade = Math.sin(Math.min(1, t * 8) * Math.PI * 0.5) * Math.sin(Math.min(1, (1 - t) * 8) * Math.PI * 0.5);
    const tr = Math.max(0.02, baseRadius * 0.38 * (0.45 + 0.55 * endFade));

    for (let j = 0; j <= tendrilRadSegs; j++) {
      const theta = (j / tendrilRadSegs) * Math.PI * 2;
      nDir
        .set(0, 0, 0)
        .addScaledVector(N, Math.cos(theta))
        .addScaledVector(B, Math.sin(theta))
        .normalize();
      vert.copy(center).addScaledVector(nDir, tr);

      positions.push(vert.x, vert.y, vert.z);
      normals.push(nDir.x, nDir.y, nDir.z);
      uvs.push(j / tendrilRadSegs, t * vRepeatLen * 1.3);
    }
  }

  for (let i = 0; i < tendrilSegs; i++) {
    const r0 = tendrilBaseVert + i * tStride;
    const r1 = tendrilBaseVert + (i + 1) * tStride;
    for (let j = 0; j < tendrilRadSegs; j++) {
      indices.push(r0 + j, r0 + j + 1, r1 + j + 1, r0 + j, r1 + j + 1, r1 + j);
    }
  }

  const geo = new THREE.BufferGeometry();
  geo.setAttribute('position', new THREE.Float32BufferAttribute(positions, 3));
  geo.setAttribute('normal', new THREE.Float32BufferAttribute(normals, 3));
  geo.setAttribute('uv', new THREE.Float32BufferAttribute(uvs, 2));
  geo.setIndex(indices);
  return geo;
}

/**
 * Builds a coiled 2.25-turn helical vine wrap hugging a branch where a reticulation vine latches on.
 */
function buildHelicalClaspGeometry(
  branchRadius: number,
  tubeRadius: number,
): THREE.BufferGeometry {
  const turns = 2.25;
  const pts: THREE.Vector3[] = [];
  const steps = 28;
  const axialSpan = branchRadius * 1.45;
  for (let i = 0; i <= steps; i++) {
    const t = i / steps;
    const angle = t * Math.PI * 2 * turns;
    const r = branchRadius * (1.06 + 0.04 * Math.sin(t * Math.PI));
    const z = (t - 0.5) * axialSpan;
    pts.push(new THREE.Vector3(Math.cos(angle) * r, Math.sin(angle) * r, z));
  }
  const curve = new THREE.CatmullRomCurve3(pts);
  return new THREE.TubeGeometry(curve, 32, tubeRadius, 6, false);
}

/**
 * Sculpts an organic, gnarly wooden tree burl / polyploid bark knot wrapping seamlessly
 * around the local Z-axis (branch tangent). Features swirled burl UV grain, asymmetric
 * protruding wooden bosses/nodules, and smooth tapered collars that blend into the bark.
 */
function buildWgdBurlGeometry(
  branchRadius: number,
  seedIdx: number,
): THREE.BufferGeometry {
  const axialSegs = 18;
  const radialSegs = 24;
  const stride = radialSegs + 1;
  const halfLen = Math.max(branchRadius * 1.45, 0.72);

  // 4 deterministic asymmetric burl bosses/knobs around the circumference
  const knobs: Array<{ angle: number; zNorm: number; amp: number; width: number }> = [];
  for (let k = 0; k < 4; k++) {
    knobs.push({
      angle: (k / 4) * Math.PI * 2 + (deterministicHash(seedIdx * 13 + k, 7) - 0.5) * 0.9,
      zNorm: (deterministicHash(seedIdx * 19 + k, 23) - 0.5) * 0.75,
      amp: 0.24 + deterministicHash(seedIdx * 29 + k, 41) * 0.30,
      width: 0.55 + deterministicHash(seedIdx * 37 + k, 53) * 0.35,
    });
  }

  const phaseA = deterministicHash(seedIdx, 71) * Math.PI * 2;
  const phaseB = deterministicHash(seedIdx, 89) * Math.PI * 2;

  const positions: number[] = [];
  const uvs: number[] = [];
  const indices: number[] = [];

  for (let iz = 0; iz <= axialSegs; iz++) {
    const v = iz / axialSegs; // 0..1 along branch
    const zNorm = v * 2 - 1; // -1..1
    const z = zNorm * halfLen;
    // Smooth organic bell swell tapering flush into the branch bark at both ends
    const endTaper = Math.sin(v * Math.PI);
    const swell = Math.pow(endTaper, 0.72);

    for (let ir = 0; ir <= radialSegs; ir++) {
      const u = ir / radialSegs;
      const theta = u * Math.PI * 2;

      // Base swollen burl collar (tucks cleanly inside branch at ends, bulges ~1.58x in middle)
      let rMul = 0.90 + swell * 0.66;

      // Asymmetric wooden burl lobes & gnarled knobs
      for (const kb of knobs) {
        let dAng = theta - kb.angle;
        while (dAng > Math.PI) dAng -= Math.PI * 2;
        while (dAng < -Math.PI) dAng += Math.PI * 2;
        const dZ = zNorm - kb.zNorm;
        const distSq = (dAng * dAng) / (kb.width * kb.width) + (dZ * dZ) / 0.32;
        rMul += Math.exp(-distSq * 1.4) * kb.amp * swell;
      }

      // Fine organic gnarled ridges & burled wood whorls
      const ridge1 = Math.sin(theta * 5.0 + zNorm * 3.4 + phaseA) * 0.085 * swell;
      const ridge2 = Math.cos(theta * 9.0 - zNorm * 5.2 + phaseB) * 0.045 * swell;
      const r = Math.max(branchRadius * 0.85, branchRadius * (rMul + ridge1 + ridge2));

      positions.push(Math.cos(theta) * r, Math.sin(theta) * r, z);
      // Swirl UVs organically around the burl swell so the oak bark grain whorls like real burl wood!
      const swirlU = u * 2.4 + Math.sin(v * Math.PI) * 0.22 * Math.sin(theta * 2.0 + phaseA);
      const swirlV = v * 1.45 + Math.cos(theta * 3.0 + phaseB) * 0.08 * swell;
      uvs.push(swirlU, swirlV);
    }
  }

  for (let iz = 0; iz < axialSegs; iz++) {
    const r0 = iz * stride;
    const r1 = (iz + 1) * stride;
    for (let ir = 0; ir < radialSegs; ir++) {
      indices.push(r0 + ir, r0 + ir + 1, r1 + ir + 1, r0 + ir, r1 + ir + 1, r1 + ir);
    }
  }

  const geo = new THREE.BufferGeometry();
  geo.setAttribute('position', new THREE.Float32BufferAttribute(positions, 3));
  geo.setAttribute('uv', new THREE.Float32BufferAttribute(uvs, 2));
  geo.setIndex(indices);
  geo.computeVertexNormals();
  return geo;
}

type VisualOwner =
  | { kind: 'retic'; visualIdx: number }
  | { kind: 'viral'; visualIdx: number }
  | { kind: 'briar' };

interface PulseTrack {
  owner: { kind: 'retic'; visualIdx: number } | { kind: 'viral'; visualIdx: number };
  curve: THREE.CatmullRomCurve3;
  color: THREE.Color;
  beadRadius: number;
  beadCount: number;
  speed: number;
  phaseOffset: number;
  orbitRadius: number;
  dimmed: boolean;
}

interface VineThornPlacement {
  owner: VisualOwner;
  pos: THREE.Vector3;
  quat: THREE.Quaternion;
  scaleX: number;
  scaleY: number;
  scaleZ: number;
  color: THREE.Color;
}

interface ReticVisual {
  index: number;
  kind: ReticulationKind;
  mesh: THREE.Mesh;
  material: THREE.MeshStandardMaterial;
  anchors: THREE.Mesh[];
  midpoint: THREE.Vector3;
  ageMa: number | null;
}

interface ViralVisual {
  index: number;
  kind: ViralKind;
  targetNodeId: number | null;
  ageMa: number | null;
  webLines: THREE.LineSegments | null;
  webMaterial: THREE.LineBasicMaterial | null;
  hitMesh: THREE.Mesh | null;
  podMesh: THREE.Mesh;
  podMaterial: THREE.MeshStandardMaterial;
  podBasePos: THREE.Vector3;
  podRadius: number;
  podBaseColorHex: number;
  focusPos: THREE.Vector3;
  focusRadius: number;
}

interface ViralCladeVisual {
  info: ViralCladeInfo;
  mesh: THREE.Mesh;
  material: THREE.MeshStandardMaterial;
  focusPos: THREE.Vector3;
  focusRadius: number;
}

interface WgdVisual {
  index: number;
  nodeId: number;
  group: THREE.Group;
  burlMesh: THREE.Mesh;
  burlMat: THREE.MeshStandardMaterial;
  pos: THREE.Vector3;
  baseRadius: number;
  ageMa: number;
}

interface GhostVisual {
  altIndex: number;
  altSubIndex: number;
  nodeId: number;
  meshes: THREE.Mesh[];
  materials: THREE.MeshBasicMaterial[];
  baseOpacity: number;
  midpoint: THREE.Vector3;
}

function deterministicHash(a: number, b: number): number {
  let h = (a * 374761393 + b * 668265263) >>> 0;
  h = Math.imul(h ^ (h >>> 13), 1274126177) >>> 0;
  return ((h ^ (h >>> 16)) >>> 0) / 4294967296;
}

/**
 * Renders and animates all three 3D phylogenomic overlay layers:
 * 1. Organic Leafy Liana Reticulation Vines (braided woody stems, coiled branch clasps,
 *    wind-swaying botanical leaves & subtle directional bioluminescent sap motes)
 * 2. Whole-Genome Duplication (WGD) twin golden bark collar rings
 * 3. 3D Ghost Gene-Tree Filaments (translucent DensiTree ILS cloudogram strands)
 */
export class PhylogenomicsOverlay {
  public readonly group = new THREE.Group();
  public readonly pickables: THREE.Object3D[] = [];

  private settings: PhylogenomicLayerSettings = {
    showReticulations: true,
    reticulationFilter: 'all',
    showWgd: true,
    showGhostTrees: true,
  };

  private selectedEvent: PhylogenomicSelection | null = null;
  private hoveredEvent: PhylogenomicSelection | null = null;
  private selectedNodeId: number | null = null;
  private timeCutMa: number | null = null;

  private reticVisuals: ReticVisual[] = [];
  private viralVisuals: ViralVisual[] = [];
  private viralCladeVisuals: ViralCladeVisual[] = [];
  private viralLabelSprites: Array<{ sprite: THREE.Sprite; aspect: number; isTitle: boolean }> = [];
  private briarRootGroup: THREE.Group | null = null;
  private wgdVisuals: WgdVisual[] = [];
  private ghostVisuals: GhostVisual[] = [];
  private pulseTracks: PulseTrack[] = [];
  private vineThorns: VineThornPlacement[] = [];

  private ownedGeometries: THREE.BufferGeometry[] = [];
  private ownedMaterials: THREE.Material[] = [];
  private ownedTextures: THREE.Texture[] = [];

  private readonly pulseSphereGeo = new THREE.SphereGeometry(1, 8, 6);
  private readonly pulseMat = new THREE.MeshBasicMaterial({
    color: 0xffffff,
    transparent: true,
    opacity: 0.46,
    depthWrite: false,
    toneMapped: true,
  });
  private pulseInstancedMesh: THREE.InstancedMesh;

  private readonly vineThornMat = new THREE.MeshStandardMaterial({
    color: 0xffffff,
    roughness: 0.72,
    metalness: 0.04,
  });
  private vineThornInstancedMesh: THREE.InstancedMesh;
  private vineThornsDirty = true;

  private readonly tmpPos = new THREE.Vector3();
  private readonly tmpTan = new THREE.Vector3();
  private readonly tmpSide = new THREE.Vector3();
  private readonly tmpBino = new THREE.Vector3();
  private readonly tmpScale = new THREE.Vector3();
  private readonly tmpQuat = new THREE.Quaternion();
  private readonly tmpMat = new THREE.Matrix4();
  private readonly tmpColor = new THREE.Color();

  constructor(
    private readonly data: FractalTreeData,
    _windTimeUniform: { value: number },
    private readonly baseBarkMaterial: THREE.MeshStandardMaterial,
  ) {
    this.group.name = 'PhylogenomicsOverlay';

    this.pulseInstancedMesh = new THREE.InstancedMesh(this.pulseSphereGeo, this.pulseMat, 256);
    this.pulseInstancedMesh.count = 0;
    this.pulseInstancedMesh.frustumCulled = false;
    this.pulseInstancedMesh.setColorAt(0, new THREE.Color(0xffffff));
    this.group.add(this.pulseInstancedMesh);

    this.vineThornInstancedMesh = new THREE.InstancedMesh(getVineThornGeometry(), this.vineThornMat, 1024);
    this.vineThornInstancedMesh.count = 0;
    this.vineThornInstancedMesh.castShadow = false;
    this.vineThornInstancedMesh.receiveShadow = true;
    this.vineThornInstancedMesh.frustumCulled = false;
    this.vineThornInstancedMesh.setColorAt(0, new THREE.Color(0xffffff));
    this.group.add(this.vineThornInstancedMesh);
  }

  public getSettings(): PhylogenomicLayerSettings {
    return { ...this.settings };
  }

  public setSettings(partial: Partial<PhylogenomicLayerSettings>): void {
    Object.assign(this.settings, partial);
    this.applyVisibilityAndHighlights();
  }

  public setSelectedEvent(sel: PhylogenomicSelection | null): void {
    this.selectedEvent = sel;
    this.applyVisibilityAndHighlights();
  }

  public setHoveredEvent(hov: PhylogenomicSelection | null): void {
    const same =
      (this.hoveredEvent === null && hov === null) ||
      (this.hoveredEvent !== null &&
        hov !== null &&
        this.hoveredEvent.kind === hov.kind &&
        this.hoveredEvent.index === hov.index);
    if (same) return;
    this.hoveredEvent = hov;
    this.applyVisibilityAndHighlights();
  }

  public setSelectedNodeId(nodeId: number | null): void {
    if (this.selectedNodeId === nodeId) return;
    this.selectedNodeId = nodeId;
    this.applyVisibilityAndHighlights();
  }

  public setTimeCutMa(ma: number | null): void {
    this.timeCutMa = ma !== null && ma > 0.05 ? ma : null;
    this.applyVisibilityAndHighlights();
  }

  public getViralCladeInfo(index: number): ViralCladeInfo | null {
    return this.viralCladeVisuals[index]?.info ?? null;
  }

  public getEventWorldFocus(sel: PhylogenomicSelection): { pos: THREE.Vector3; radius: number } | null {
    if (sel.kind === 'reticulation') {
      const rv = this.reticVisuals.find((v) => v.index === sel.index);
      if (rv) return { pos: rv.midpoint.clone(), radius: 14 };
    } else if (sel.kind === 'viral') {
      const vv = this.viralVisuals.find((v) => v.index === sel.index);
      if (vv) return { pos: vv.focusPos.clone(), radius: vv.focusRadius };
    } else if (sel.kind === 'viralClade') {
      const vc = this.viralCladeVisuals[sel.index];
      if (vc) return { pos: vc.focusPos.clone(), radius: vc.focusRadius };
    } else if (sel.kind === 'wgd') {
      const wv = this.wgdVisuals.find((v) => v.index === sel.index);
      if (wv) return { pos: wv.pos.clone(), radius: Math.max(4, wv.baseRadius * 4) };
    } else if (sel.kind === 'altTopology') {
      const gv = this.ghostVisuals.find((v) => v.altIndex === sel.index);
      if (gv) return { pos: gv.midpoint.clone(), radius: 12 };
    }
    return null;
  }

  private clearVisuals(): void {
    for (let i = this.group.children.length - 1; i >= 0; i--) {
      const ch = this.group.children[i];
      if (ch === this.pulseInstancedMesh || ch === this.vineThornInstancedMesh) continue;
      this.group.remove(ch);
    }
    for (const g of this.ownedGeometries) g.dispose();
    for (const m of this.ownedMaterials) m.dispose();
    for (const t of this.ownedTextures) t.dispose();
    this.ownedGeometries.length = 0;
    this.ownedMaterials.length = 0;
    this.ownedTextures.length = 0;
    this.reticVisuals.length = 0;
    this.viralVisuals.length = 0;
    this.viralCladeVisuals.length = 0;
    this.viralLabelSprites.length = 0;
    this.briarRootGroup = null;
    this.wgdVisuals.length = 0;
    this.ghostVisuals.length = 0;
    this.pulseTracks.length = 0;
    this.vineThorns.length = 0;
    this.pickables.length = 0;
    this.pulseInstancedMesh.count = 0;
    this.vineThornInstancedMesh.count = 0;
  }

  private matchesFilter(kind: ReticulationKind): boolean {
    const f = this.settings.reticulationFilter;
    if (f === 'all') return true;
    if (f === 'introgression') {
      return kind === 'introgression' || kind === 'hgt' || kind === 'hybrid';
    }
    return kind === f;
  }

  private matchesViralFilter(): boolean {
    const f = this.settings.reticulationFilter;
    return f === 'all' || f === 'retrovirus';
  }

  private isTimeVisible(ageMa: number | null): boolean {
    if (this.timeCutMa === null || ageMa === null) return true;
    return ageMa >= this.timeCutMa;
  }

  public rebuild(
    resolveAnchor: (nodeId: number, preferTip?: boolean) => PhylogenomicAnchor | null,
    isNodeVisible: (nodeId: number) => boolean,
    sceneCtx?: PhylogenomicSceneContext,
  ): void {
    this.clearVisuals();
    if (!this.data.hasPhylogenomics()) return;

    this.buildReticulations(resolveAnchor, isNodeVisible);
    this.buildViralIntegrations(resolveAnchor, sceneCtx);
    this.buildWgdCollars(resolveAnchor, isNodeVisible);
    this.buildGhostGeneTrees(resolveAnchor, isNodeVisible);
    this.applyVisibilityAndHighlights();
  }

  private addThornsAlongCurve(
    owner: VisualOwner,
    curve: THREE.CatmullRomCurve3,
    baseTubeR: number,
    thornCount: number,
    woodyCol: THREE.Color,
    seedBase: number,
  ): void {
    const tan = new THREE.Vector3();
    const perp = new THREE.Vector3();
    const binorm = new THREE.Vector3();
    const radial = new THREE.Vector3();
    const basisMat = new THREE.Matrix4();
    const xAxis = new THREE.Vector3();
    const thornBaseCol = woodyCol.clone().multiplyScalar(0.76);

    for (let k = 0; k < thornCount; k++) {
      const kt = THREE.MathUtils.clamp(
        (k + 0.35 + deterministicHash(seedBase * 23 + k, 13) * 0.45) / thornCount,
        0.05,
        0.95,
      );
      const kp = curve.getPointAt(kt);
      curve.getTangentAt(kt, tan);
      perp.crossVectors(tan, UP_AXIS);
      if (perp.lengthSq() < 1e-4) perp.set(1, 0, 0);
      perp.normalize();
      binorm.crossVectors(tan, perp).normalize();

      const az = k * 2.39996 + deterministicHash(seedBase, k) * 0.9;
      radial
        .set(0, 0, 0)
        .addScaledVector(perp, Math.cos(az))
        .addScaledVector(binorm, Math.sin(az))
        .normalize();

      const thornPos = kp.clone().addScaledVector(radial, baseTubeR * 0.72);
      const hookDir = tan.clone().negate();
      xAxis.crossVectors(radial, hookDir).normalize();
      const alignedHook = new THREE.Vector3().crossVectors(xAxis, radial).normalize();
      basisMat.makeBasis(xAxis, radial, alignedHook);
      const q = new THREE.Quaternion().setFromRotationMatrix(basisMat);

      const sizeVar = 0.78 + deterministicHash(seedBase * 11 + k, 41) * 0.48;
      const len = Math.max(baseTubeR * 2.15, 0.22) * sizeVar;
      const girth = Math.max(baseTubeR * 1.15, 0.13) * sizeVar;
      const col = thornBaseCol.clone().multiplyScalar(0.86 + deterministicHash(k, seedBase + 19) * 0.28);

      this.vineThorns.push({
        owner,
        pos: thornPos,
        quat: q,
        scaleX: girth,
        scaleY: len,
        scaleZ: girth,
        color: col,
      });
    }
  }

  private buildReticulations(
    resolveAnchor: (nodeId: number, preferTip?: boolean) => PhylogenomicAnchor | null,
    _isNodeVisible: (nodeId: number) => boolean,
  ): void {
    const retics = this.data.reticulations;
    if (retics.length === 0) return;
    const vineBarkTex = getVineBarkTexture();

    for (let i = 0; i < retics.length; i++) {
      const ev = retics[i];
      const fromAnchor = resolveAnchor(ev.from, this.data.isLeaf(ev.from));
      const toAnchor = resolveAnchor(ev.to, this.data.isLeaf(ev.to));
      if (!fromAnchor && !toAnchor) continue;
      if (fromAnchor && !fromAnchor.isActive && toAnchor && !toAnchor.isActive) continue;

      let p0: THREE.Vector3;
      let p3: THREE.Vector3;
      let localRefR: number;
      let isPortalStub = false;

      if (fromAnchor && toAnchor) {
        p0 = fromAnchor.pos.clone();
        p3 = toAnchor.pos.clone();
        const dist = p0.distanceTo(p3);
        // On mega-scale fractal trees (60k+ species), skip species-level vines whose endpoints
        // are BOTH still collapsed inside the same unopened canopy bud until the user zooms in!
        if (!fromAnchor.isExact && !toAnchor.isExact && dist < 1.0) continue;
        if (dist < 0.05 || dist > 2600) {
          const activeAnchor = toAnchor.isActive ? toAnchor : fromAnchor;
          const otherPos = toAnchor.isActive ? p0 : p3;
          const dir = new THREE.Vector3().subVectors(otherPos, activeAnchor.pos);
          if (dir.lengthSq() < 1e-4) dir.set(0.6, 0.5, 0.6);
          dir.normalize();
          const stubLen = Math.max(activeAnchor.radius * 8.5, 16);
          if (toAnchor.isActive) {
            p3 = toAnchor.pos.clone();
            p0 = p3.clone().addScaledVector(dir, stubLen).addScaledVector(UP_AXIS, stubLen * 0.22);
          } else {
            p0 = fromAnchor.pos.clone();
            p3 = p0.clone().addScaledVector(dir, stubLen).addScaledVector(UP_AXIS, stubLen * 0.22);
          }
          localRefR = activeAnchor.radius;
          isPortalStub = true;
        } else {
          localRefR = Math.min(Math.max(fromAnchor.radius, toAnchor.radius), Math.max(0.4, dist * 0.032));
        }
      } else {
        const activeAnchor = (toAnchor ?? fromAnchor)!;
        if (!activeAnchor.isActive) continue;
        const stubLen = Math.max(activeAnchor.radius * 7.5, 14);
        const hAz = deterministicHash(i, ev.from) * Math.PI * 2;
        const dir = new THREE.Vector3(Math.cos(hAz) * 0.82, 0.52, Math.sin(hAz) * 0.82).normalize();
        if (toAnchor) {
          p3 = toAnchor.pos.clone();
          p0 = p3.clone().addScaledVector(dir, stubLen);
        } else {
          p0 = fromAnchor!.pos.clone();
          p3 = p0.clone().addScaledVector(dir, stubLen);
        }
        localRefR = activeAnchor.radius;
        isPortalStub = true;
      }

      const dist = Math.max(0.5, p0.distanceTo(p3));
      const curve = buildOrganicVineCurve(p0, p3, i, isPortalStub);

      // Weight vine thickness by genomic impact & event kind while keeping a graceful botanical liana gauge
      const pctFactor = ev.percent
        ? THREE.MathUtils.clamp(0.86 + Math.log10(ev.percent + 1) * 0.52, 0.86, 1.68)
        : 1.0;
      const kindBoost = ev.kind === 'endosymbiosis' ? 1.25 : ev.kind === 'hybrid' ? 1.15 : 1.0;
      const baseTubeR = THREE.MathUtils.clamp(
        Math.max(dist * 0.0034, localRefR * 0.13) * pctFactor * kindBoost,
        0.085,
        1.35,
      );

      const segs = isPortalStub ? 24 : 40;
      const vineGeo = buildBraidedVineGeometry(curve, baseTubeR, segs, i);
      this.ownedGeometries.push(vineGeo);

      const woodyCol = new THREE.Color(RETICULATION_COLORS[ev.kind] ?? 0x6b5846).lerp(
        new THREE.Color(0x635443),
        0.45,
      );
      const sapCol = RETICULATION_SAP_COLORS[ev.kind] ?? 0xe6d2a8;
      const mat = new THREE.MeshStandardMaterial({
        map: vineBarkTex,
        color: woodyCol,
        emissive: 0xd97706,
        emissiveIntensity: 0.0,
        roughness: 0.90,
        metalness: 0.01,
        transparent: true,
        opacity: 1.0,
      });
      this.ownedMaterials.push(mat);

      const mesh = new THREE.Mesh(vineGeo, mat);
      mesh.castShadow = false;
      mesh.receiveShadow = true;
      mesh.userData = {
        isPhylogenomic: true,
        phylogenomicKind: 'reticulation',
        reticulationIndex: i,
      };
      this.group.add(mesh);
      this.pickables.push(mesh);

      // Coiled helical vine wraps latching organically onto donor & recipient bark!
      const anchors: THREE.Mesh[] = [];
      const addCoiledClasp = (anchor: PhylogenomicAnchor | null) => {
        if (!anchor || !anchor.isExact) return;
        const wrapR = Math.max(anchor.radius * 1.02, baseTubeR * 1.35);
        const claspGeo = buildHelicalClaspGeometry(wrapR, Math.max(baseTubeR * 0.58, wrapR * 0.085));
        this.ownedGeometries.push(claspGeo);
        const clasp = new THREE.Mesh(claspGeo, mat);
        clasp.position.copy(anchor.pos);
        clasp.quaternion.setFromUnitVectors(Z_AXIS, anchor.tangent);
        clasp.userData = {
          isPhylogenomic: true,
          phylogenomicKind: 'reticulation',
          reticulationIndex: i,
        };
        this.group.add(clasp);
        anchors.push(clasp);
      };
      addCoiledClasp(fromAnchor);
      addCoiledClasp(toAnchor);

      const visualIdx = this.reticVisuals.length;
      const midpoint = curve.getPointAt(0.5);
      this.reticVisuals.push({
        index: i,
        kind: ev.kind,
        mesh,
        material: mat,
        anchors,
        midpoint,
        ageMa: ev.ageMa,
      });

      // Sprout curved woody briar thorns spiraling organically along the liana stem!
      const thornCount = isPortalStub
        ? 10
        : Math.min(34, Math.max(14, Math.round(dist / Math.max(6.5, baseTubeR * 9.5))));
      this.addThornsAlongCurve({ kind: 'retic', visualIdx }, curve, baseTubeR, thornCount, woodyCol, i);

      // Calm, slow, understated sap-pollen motes drifting gently from donor -> recipient
      this.pulseTracks.push({
        owner: { kind: 'retic', visualIdx },
        curve,
        color: new THREE.Color(sapCol),
        beadRadius: Math.max(baseTubeR * 0.58, 0.09),
        beadCount: ev.kind === 'endosymbiosis' ? 3 : 2,
        speed: 0.032 + deterministicHash(i, 91) * 0.018,
        phaseOffset: deterministicHash(i, 53),
        orbitRadius: baseTubeR * 1.18,
        dimmed: false,
      });
    }
    this.vineThornsDirty = true;
  }

  /**
   * Renders external Retrovirus & Mobile Element integrations OUTSIDE the cellular tree:
   * - Class II DNA Transposons (`kind === 'dnaTransposon'`, e.g. Transib RAG1/2, SPIN):
   *   Sculpted 3D Bracket Fungi / Shelf Mushrooms growing directly out of the host limb's oak bark.
   * - Reverse-Transcribing Viruses & Retroelements (`Revtraviricetes`):
   *   A true miniature oak-bark Retrovirus Tree (including iconic standalone viruses like HIV-1,
   *   RSV, HTLV-1, HBV, CaMV alongside endogenous ERVs), topped with unopened botanical buds
   *   (no leaves!) and spinning delicate gossamer spider-web silk strands across to infected host limbs.
   */
  private buildViralIntegrations(
    resolveAnchor: (nodeId: number, preferTip?: boolean) => PhylogenomicAnchor | null,
    sceneCtx?: PhylogenomicSceneContext,
  ): void {
    const virals = this.data.viralIntegrations;
    if (virals.length === 0) return;

    const retroIndices: number[] = [];
    const dnaTransposonIndices: number[] = [];
    for (let i = 0; i < virals.length; i++) {
      if (virals[i].kind === 'dnaTransposon') dnaTransposonIndices.push(i);
      else retroIndices.push(i);
    }

    // 1. Class II DNA Transposons -> Sculpted 3D Shelf Mushrooms / Bracket Fungi directly on host oak bark!
    if (dnaTransposonIndices.length > 0) {
      this.buildDnaTransposonShelfFungi(resolveAnchor, dnaTransposonIndices);
    }

    // 2. Revtraviricetes (Retroviruses & Retroelements) -> Miniature Oak Tree w/ Buds + Spider-Web Silk
    if (retroIndices.length > 0) {
      this.buildCompanionRetrovirusTree(resolveAnchor, sceneCtx, retroIndices);
    }
    this.vineThornsDirty = true;
  }

  private buildDnaTransposonShelfFungi(
    resolveAnchor: (nodeId: number, preferTip?: boolean) => PhylogenomicAnchor | null,
    indices: number[],
  ): void {
    const virals = this.data.viralIntegrations;
    const shelfTex = getShelfFungusTexture();

    for (const i of indices) {
      const v = virals[i];
      if (v.target === null) continue;
      // Always anchor Shelf Fungi on the woody MID-BRANCH (preferTip=false) and only when the
      // host limb itself is expanded (`isExact`), so deep transposons bloom cleanly as you zoom in!
      const anchor = resolveAnchor(v.target, false);
      if (!anchor || !anchor.isActive || !anchor.isExact) continue;

      const r = Math.max(anchor.radius, 0.55);
      const hasWgdAtNode = this.data.getWgdIndexForNode(v.target) !== null;
      const geo = buildShelfFungusClusterGeometry(r, i * 19 + v.target, hasWgdAtNode);
      this.ownedGeometries.push(geo);

      const mat = new THREE.MeshStandardMaterial({
        map: shelfTex,
        color: 0xffffff,
        emissive: 0xd97706,
        emissiveIntensity: 0.0,
        roughness: 0.78,
        metalness: 0.02,
        transparent: true,
        opacity: 1.0,
      });
      this.ownedMaterials.push(mat);

      const mesh = new THREE.Mesh(geo, mat);
      mesh.castShadow = true;
      mesh.receiveShadow = true;

      // Orient local Z along branch tangent, and local +X radially outward (horizontal / away from trunk)
      const zAxis = anchor.tangent.clone().normalize();
      const outDir = new THREE.Vector3(anchor.pos.x, 0, anchor.pos.z);
      if (outDir.lengthSq() < 1e-3) outDir.set(1, 0, 0.4);
      // Project outward direction perpendicular to branch tangent
      const xAxis = outDir.clone().addScaledVector(zAxis, -outDir.dot(zAxis));
      if (xAxis.lengthSq() < 1e-4) {
        xAxis.crossVectors(zAxis, UP_AXIS);
        if (xAxis.lengthSq() < 1e-4) xAxis.set(1, 0, 0);
      }
      xAxis.normalize();
      const yAxis = new THREE.Vector3().crossVectors(zAxis, xAxis).normalize();
      const basis = new THREE.Matrix4().makeBasis(xAxis, yAxis, zAxis);
      mesh.quaternion.setFromRotationMatrix(basis);

      // Anchor strictly on the branch axis (never offset into open air!) so every shelf bracket
      // emerges solidly out of the wood/burl flesh with zero floating gap!
      const mountPos = anchor.pos.clone();
      if (hasWgdAtNode) {
        mountPos.addScaledVector(zAxis, r * 0.14);
      }
      mesh.position.copy(mountPos);

      mesh.userData = {
        isPhylogenomic: true,
        phylogenomicKind: 'viral',
        viralIndex: i,
      };
      this.group.add(mesh);
      this.pickables.push(mesh);

      const focusPos = mountPos.clone().addScaledVector(xAxis, Math.max(r * 1.5, 2.4));
      this.viralVisuals.push({
        index: i,
        kind: v.kind,
        targetNodeId: v.target,
        ageMa: v.ageMa,
        webLines: null,
        webMaterial: null,
        hitMesh: null,
        podMesh: mesh,
        podMaterial: mat,
        podBasePos: mountPos.clone(),
        podRadius: Math.max(r * 1.5, 2.5),
        podBaseColorHex: 0xffffff,
        focusPos,
        focusRadius: Math.max(4.5, r * 4.5),
      });
    }
  }

  private buildCompanionRetrovirusTree(
    resolveAnchor: (nodeId: number, preferTip?: boolean) => PhylogenomicAnchor | null,
    sceneCtx: PhylogenomicSceneContext | undefined,
    retroIndices: number[],
  ): void {
    const virals = this.data.viralIntegrations;
    const rootOffset = sceneCtx ? sceneCtx.rootOffset : new THREE.Vector3(0, 0, 0);
    const rootScale = sceneCtx ? sceneCtx.rootScale : 1.0;

    // Collect ALL Revtraviricetes entries (both host-integrating ERVs with active cellular anchors
    // AND iconic standalone exogenous viruses with target === null!)
    const treeEntries: Array<{ idx: number; anchor: PhylogenomicAnchor | null }> = [];
    for (const i of retroIndices) {
      const v = virals[i];
      if (v.target === null) {
        treeEntries.push({ idx: i, anchor: null });
      } else {
        const anchor = resolveAnchor(v.target, this.data.isLeaf(v.target));
        if (!anchor || !anchor.isActive) continue;
        treeEntries.push({ idx: i, anchor });
      }
    }
    if (treeEntries.length === 0) return;

    const bounds = sceneCtx?.treeBounds;
    const treeLeftSpan =
      bounds && !bounds.isEmpty()
        ? Math.max(45 * rootScale, rootOffset.x - bounds.min.x)
        : 95 * rootScale;
    const treeMaxZ = bounds && !bounds.isEmpty() ? bounds.max.z - rootOffset.z : 75 * rootScale;
    const treeHeight =
      bounds && !bounds.isEmpty()
        ? Math.max(120 * rootScale, bounds.max.y - rootOffset.y)
        : 250 * rootScale;

    // Plant the miniature oak-bark Retrovirus Tree on the open LEFT meadow (-X) beside the big cellular oak!
    const treeBaseX = rootOffset.x - Math.max(96 * rootScale, treeLeftSpan * 0.90 + 44 * rootScale);
    const treeBaseY = rootOffset.y - 0.5 * rootScale;
    const treeBaseZ = rootOffset.z + Math.min(18 * rootScale, treeMaxZ * 0.14);
    const treeBase = new THREE.Vector3(treeBaseX, treeBaseY, treeBaseZ);

    let avgDist = 0;
    let hostCount = 0;
    for (const rt of treeEntries) {
      if (rt.anchor) {
        avgDist += treeBase.distanceTo(rt.anchor.pos);
        hostCount++;
      }
    }
    if (hostCount > 0) avgDist /= hostCount;
    const showFullTree = rootScale <= 3.2 && (hostCount === 0 || avgDist < 2200);

    const viralTipMap = new Map<number, { pos: THREE.Vector3; dir: THREE.Vector3; twigR: number }>();

    if (showFullTree) {
      const miniTreeGroup = new THREE.Group();
      miniTreeGroup.name = 'CompanionRetrovirusTree';
      this.briarRootGroup = miniTreeGroup;
      this.group.add(miniTreeGroup);

      // EXACT same warm Poly Haven PBR oak bark as the big cellular tree!
      const oakBarkMat = this.baseBarkMaterial.clone();
      oakBarkMat.color = new THREE.Color(0xffffff);
      this.ownedMaterials.push(oakBarkMat);

      const miniHeight = THREE.MathUtils.clamp(treeHeight * 0.50, 82 * rootScale, 195 * rootScale);
      const trunkR = THREE.MathUtils.clamp(5.4 * rootScale, 2.8, 9.6);
      const towardBigTree = new THREE.Vector3(rootOffset.x - treeBase.x, 0, rootOffset.z - treeBase.z);
      if (towardBigTree.lengthSq() < 1e-4) towardBigTree.set(1, 0, 0);
      towardBigTree.normalize();
      const perpDir = new THREE.Vector3().crossVectors(UP_AXIS, towardBigTree).normalize();

      // 1. Group viral entries by independent ICTV viral realm (polyphyletic: NO fake shared viral LUCA trunk!)
      //    Each viral realm grows as its own physically separate miniature oak tree on the left meadow!
      interface ViralTreeNode {
        name: string;
        children: ViralTreeNode[];
        viralItem?: { idx: number; anchor: PhylogenomicAnchor | null };
        leafCount: number;
        depth: number;
      }

      const REALM_SUBTITLES: Record<string, string> = {
        Revtraviricetes: 'Retrovirus & Retroelement Tree',
        'Riboviria (RNA Viruses)': 'Non-Retroviral RNA Virus Fossils',
        'Naldaviricetes (Polydnaviruses)': 'Domesticated Wasp Polydnaviruses',
        'Varidnaviria (Giant Viruses)': 'Giant DNA Viruses (Nucleocytoviricota)',
      };
      const REALM_SHORT_TITLES: Record<string, string> = {
        Revtraviricetes: 'Revtraviricetes',
        'Riboviria (RNA Viruses)': 'Riboviria',
        'Naldaviricetes (Polydnaviruses)': 'Naldaviricetes',
        'Varidnaviria (Giant Viruses)': 'Varidnaviria',
      };

      const entriesByRealm = new Map<string, Array<{ idx: number; anchor: PhylogenomicAnchor | null }>>();
      for (const rt of treeEntries) {
        const v = virals[rt.idx];
        const rawPath =
          v.cladePath && v.cladePath.length > 0
            ? v.cladePath
            : ['Revtraviricetes', v.group || 'Retroviridae'];
        const realmName = rawPath[0];
        const list = entriesByRealm.get(realmName);
        if (list) list.push(rt);
        else entriesByRealm.set(realmName, [rt]);
      }

      // Sort realms largest-first so Revtraviricetes anchors the scenic center of the viral grove
      const realmGroups = Array.from(entriesByRealm.entries()).sort((a, b) => b[1].length - a[1].length);
      const maxRealmEntries = Math.max(1, realmGroups[0]?.[1].length ?? 1);
      const realmCount = realmGroups.length;
      const groveSpacing = THREE.MathUtils.clamp(miniHeight * 0.76, 68 * rootScale, 136 * rootScale);

      // Interleave largest viral realm toward the center of the curved viral grove
      const realmSlots: number[] = [];
      let putPos = true;
      for (let i = 0; i < realmCount; i++) {
        if (i === 0) realmSlots.push(0);
        else if (putPos) {
          realmSlots.push(i);
          putPos = false;
        } else {
          realmSlots.unshift(i);
          putPos = true;
        }
      }

      let branchSeed = 1;

      for (let slot = 0; slot < realmCount; slot++) {
        const [realmName, realmEntries] = realmGroups[realmSlots[slot]];
        const realmFraction = realmEntries.length / maxRealmEntries;
        const realmScale =
          realmCount === 1
            ? 1.0
            : THREE.MathUtils.lerp(0.62, 0.96, Math.pow(realmFraction, 0.35));
        const rHeight = miniHeight * realmScale;
        const rTrunkR = THREE.MathUtils.clamp(trunkR * THREE.MathUtils.lerp(0.68, 1.0, realmScale), 2.1, 9.6);

        // Spread independent viral realm trees cleanly along a gentle curved grove beside the cellular oak,
        // seated accurately ON TOP of the local rolling meadow hillside!
        const slotCentered = realmCount === 1 ? 0 : slot - (realmCount - 1) * 0.5;
        const alongPerp = slotCentered * groveSpacing;
        const backCurve = -Math.abs(slotCentered) * groveSpacing * 0.28;
        const realmBase = treeBase
          .clone()
          .addScaledVector(perpDir, alongPerp)
          .addScaledVector(towardBigTree, backCurve);
        const realmMeadowX = (realmBase.x - rootOffset.x) / rootScale;
        const realmMeadowZ = (realmBase.z - rootOffset.z) / rootScale;
        const realmGroundY = getTerrainCollarHeight(realmMeadowX, realmMeadowZ, rTrunkR / rootScale);
        realmBase.y = rootOffset.y + (realmGroundY - 0.5) * rootScale;

        const rootNode: ViralTreeNode = {
          name: realmName,
          children: [],
          leafCount: 0,
          depth: 0,
        };

        for (const rt of realmEntries) {
          const v = virals[rt.idx];
          const rawPath =
            v.cladePath && v.cladePath.length > 0
              ? v.cladePath
              : ['Revtraviricetes', v.group || 'Retroviridae'];
          const subPath = rawPath[0] === realmName ? rawPath.slice(1) : rawPath;
          let cur = rootNode;
          for (const seg of subPath) {
            let next = cur.children.find((c) => !c.viralItem && c.name === seg);
            if (!next) {
              next = { name: seg, children: [], leafCount: 0, depth: cur.depth + 1 };
              cur.children.push(next);
            }
            cur = next;
          }
          cur.children.push({
            name: v.name,
            children: [],
            viralItem: rt,
            leafCount: 1,
            depth: cur.depth + 1,
          });
        }

        // Collapse single-child pass-through clades (except root) so each mini oak stays lush & well-proportioned
        const collapseSingleChild = (node: ViralTreeNode): ViralTreeNode => {
          node.children = node.children.map(collapseSingleChild);
          if (node !== rootNode && !node.viralItem && node.children.length === 1 && !node.children[0].viralItem) {
            return node.children[0];
          }
          return node;
        };
        collapseSingleChild(rootNode);

        const computeMetrics = (node: ViralTreeNode, depth: number): number => {
          node.depth = depth;
          if (node.viralItem) {
            node.leafCount = 1;
            return 1;
          }
          let sum = 0;
          for (const ch of node.children) sum += computeMetrics(ch, depth + 1);
          node.leafCount = Math.max(1, sum);
          node.children.sort((a, b) => b.leafCount - a.leafCount);
          return node.leafCount;
        };
        computeMetrics(rootNode, 0);

        // 4 natural oak root buttresses hugging the local meadow hillside under each independent viral oak
        for (let r = 0; r < 4; r++) {
          const ang = (r / 4) * Math.PI * 2 + 0.55 + slot * 0.4;
          const rDir = new THREE.Vector3(Math.cos(ang), 0, Math.sin(ang));
          const rLen = rTrunkR * (2.6 + deterministicHash(r + slot * 7, 23) * 1.1);
          const rp0 = realmBase.clone().addScaledVector(UP_AXIS, rTrunkR * 1.05);
          const midPt = realmBase.clone().addScaledVector(rDir, rLen * 0.5);
          const midGroundY =
            rootOffset.y +
            getTerrainSurfaceHeight((midPt.x - rootOffset.x) / rootScale, (midPt.z - rootOffset.z) / rootScale) *
              rootScale;
          const rp1 = new THREE.Vector3(midPt.x, Math.max(midGroundY + rTrunkR * 0.22, realmBase.y + rTrunkR * 0.42), midPt.z);
          const tipPt = realmBase.clone().addScaledVector(rDir, rLen);
          const tipGroundY =
            rootOffset.y +
            getTerrainSurfaceHeight((tipPt.x - rootOffset.x) / rootScale, (tipPt.z - rootOffset.z) / rootScale) *
              rootScale;
          const rp2 = new THREE.Vector3(tipPt.x, tipGroundY - rTrunkR * 0.35, tipPt.z);
          const rCurve = new THREE.CatmullRomCurve3([rp0, rp1, rp2]);
          const rGeo = buildOrganicOakLimbGeometry(rCurve, rTrunkR * 0.46, rTrunkR * 0.14, 9, 8, false);
          this.ownedGeometries.push(rGeo);
          const rMesh = new THREE.Mesh(rGeo, oakBarkMat);
          rMesh.receiveShadow = true;
          miniTreeGroup.add(rMesh);
        }

        let highestTipY = realmBase.y + rHeight * 0.4;
        const labeledClades = new Set<string>();

        const collectDescendantVirals = (n: ViralTreeNode, out: number[] = []): number[] => {
          if (n.viralItem) out.push(n.viralItem.idx);
          for (const ch of n.children) collectDescendantVirals(ch, out);
          return out;
        };

        const addMiniCladeLabel = (
          text: string,
          pos: THREE.Vector3,
          cladeIndex: number,
          subtitle?: string,
          isTitle = false,
        ) => {
          const lbl = createViralCladeLabelSprite(
            text,
            subtitle,
            isTitle ? 'rgba(217, 155, 67, 0.85)' : 'rgba(203, 213, 225, 0.45)',
          );
          this.ownedTextures.push(lbl.texture);
          this.ownedMaterials.push(lbl.material);
          const h = isTitle
            ? THREE.MathUtils.clamp(rHeight * 0.072, 6.2 * rootScale, 11.0 * rootScale)
            : THREE.MathUtils.clamp(rHeight * 0.044, 4.0 * rootScale, 7.2 * rootScale);
          lbl.sprite.scale.set(h * lbl.aspect, h, 1);
          lbl.sprite.position.copy(pos);
          lbl.sprite.userData = {
            isPhylogenomic: true,
            phylogenomicKind: 'viralClade',
            viralCladeIndex: cladeIndex,
          };
          miniTreeGroup.add(lbl.sprite);
          this.viralLabelSprites.push({ sprite: lbl.sprite, aspect: lbl.aspect, isTitle });
          this.pickables.push(lbl.sprite);
        };

        let rootCladeIdx = 0;

        const growNode = (
          node: ViralTreeNode,
          forkCenter: THREE.Vector3,
          incomingTan: THREE.Vector3,
          growDir: THREE.Vector3,
          startR: number,
          segLen: number,
          isTrunk: boolean,
          pathSoFar: string[],
        ) => {
          const mySeed = branchSeed++;
          const myPath = [...pathSoFar, node.name];
          const endR = node.viralItem
            ? Math.max(0.36 * rootScale, startR * 0.48)
            : Math.max(0.66 * rootScale, startR * (isTrunk ? 0.72 : 0.76));

          const inTanNorm = incomingTan.clone().normalize();
          const dirNorm = growDir.clone().normalize();
          const tuckDepth = isTrunk ? 0 : Math.max(startR * 0.92, 0.85 * rootScale);
          const p0 = forkCenter.clone().addScaledVector(inTanNorm, -tuckDepth);
          const endPos = forkCenter
            .clone()
            .addScaledVector(dirNorm, segLen)
            .addScaledVector(UP_AXIS, segLen * (isTrunk ? 0.02 : 0.04));

          const bendSide = (deterministicHash(mySeed, 31) - 0.5) * segLen * 0.16;
          const c1 = forkCenter.clone().addScaledVector(inTanNorm, segLen * (isTrunk ? 0.36 : 0.32));
          const c2 = endPos
            .clone()
            .addScaledVector(dirNorm, -segLen * 0.34)
            .addScaledVector(perpDir, bendSide);

          const curve = new THREE.CubicBezierCurve3(p0, c1, c2, endPos);
          const geo = buildOrganicOakLimbGeometry(
            curve,
            startR,
            endR,
            isTrunk ? 16 : node.viralItem ? 10 : 12,
            isTrunk ? 12 : node.viralItem ? 8 : 10,
            isTrunk,
            !node.viralItem,
          );
          this.ownedGeometries.push(geo);

          if (node.viralItem) {
            const mesh = new THREE.Mesh(geo, oakBarkMat);
            mesh.castShadow = true;
            mesh.receiveShadow = true;
            mesh.userData = {
              isPhylogenomic: true,
              phylogenomicKind: 'viral',
              viralIndex: node.viralItem.idx,
            };
            miniTreeGroup.add(mesh);
            this.pickables.push(mesh);

            if (endPos.y > highestTipY) highestTipY = endPos.y;
            const tipTangent = curve.getTangent(1.0).normalize();
            viralTipMap.set(node.viralItem.idx, {
              pos: endPos.clone(),
              dir: tipTangent,
              twigR: endR,
            });
            return;
          }

          const cladeMat = this.baseBarkMaterial.clone();
          cladeMat.color = new THREE.Color(0xffffff);
          cladeMat.emissive = new THREE.Color(0xd97706);
          cladeMat.emissiveIntensity = 0.0;
          this.ownedMaterials.push(cladeMat);

          const mesh = new THREE.Mesh(geo, cladeMat);
          mesh.castShadow = true;
          mesh.receiveShadow = true;
          const viralCladeIndex = this.viralCladeVisuals.length;
          if (isTrunk) rootCladeIdx = viralCladeIndex;

          const descVirals = collectDescendantVirals(node);
          const summary =
            VIRAL_CLADE_SUMMARIES[node.name] ??
            `${node.name}: evolutionary clade within an independent viral realm (${descVirals.length} viral lineage${descVirals.length === 1 ? '' : 's'} shown).`;

          this.viralCladeVisuals.push({
            info: {
              index: viralCladeIndex,
              name: node.name,
              path: myPath,
              summary,
              viralIndices: descVirals,
            },
            mesh,
            material: cladeMat,
            focusPos: curve.getPoint(0.55),
            focusRadius: Math.max(segLen * 0.58, startR * 4.2),
          });

          mesh.userData = {
            isPhylogenomic: true,
            phylogenomicKind: 'viralClade',
            viralCladeIndex,
          };
          miniTreeGroup.add(mesh);
          this.pickables.push(mesh);

          if (endPos.y > highestTipY) highestTipY = endPos.y;

          const isNotableIconicClade =
            node.name === 'Bornaviridae' ||
            node.name === 'Filoviridae' ||
            node.name === 'Bracovirus (Nudiviridae)' ||
            node.name === 'Ichnovirus' ||
            node.name === 'Mimiviridae' ||
            node.name === 'Pandoraviridae' ||
            node.name === 'Lentivirus' ||
            node.name === 'Alpharetrovirus' ||
            node.name === 'Deltaretrovirus' ||
            node.name === 'Hepadnaviridae' ||
            node.name === 'Caulimoviridae';
          if (!isTrunk && !labeledClades.has(node.name) && (node.children.length >= 2 || isNotableIconicClade)) {
            labeledClades.add(node.name);
            const lblPos = curve
              .getPoint(0.76)
              .clone()
              .addScaledVector(UP_AXIS, Math.max(2.0 * rootScale, endR * 1.1));
            addMiniCladeLabel(node.name, lblPos, viralCladeIndex);
          }

          const count = node.children.length;
          const parentTan = curve.getTangent(1.0).normalize();
          const basisRight = new THREE.Vector3().crossVectors(parentTan, UP_AXIS);
          if (basisRight.lengthSq() < 1e-4) basisRight.copy(perpDir);
          else basisRight.normalize();
          const basisFwd = new THREE.Vector3().crossVectors(basisRight, parentTan).normalize();

          const allLeaves = node.children.every((c) => Boolean(c.viralItem));

          for (let ci = 0; ci < count; ci++) {
            const child = node.children[ci];
            const u = count === 1 ? 0 : (ci / (count - 1)) * 2 - 1;
            let childDir: THREE.Vector3;

            if (allLeaves && count > 3) {
              const fanAngle = u * 1.15;
              const zSplay = (ci % 2 === 0 ? 1 : -1) * (0.42 + 0.36 * deterministicHash(mySeed + ci, 61));
              childDir = new THREE.Vector3()
                .addScaledVector(UP_AXIS, 0.56 + (1.0 - Math.abs(u)) * 0.34)
                .addScaledVector(towardBigTree, Math.sin(fanAngle) * 0.82 + 0.14)
                .addScaledVector(perpDir, zSplay * 0.62)
                .normalize();
            } else if (count <= 3) {
              const sideX = count === 1 ? 0.12 : u * 0.78;
              const depthZ = count === 1 ? 0 : (ci % 2 === 0 ? 1 : -1) * 0.28;
              childDir = parentTan
                .clone()
                .multiplyScalar(0.62)
                .addScaledVector(towardBigTree, sideX)
                .addScaledVector(perpDir, depthZ)
                .addScaledVector(UP_AXIS, 0.36)
                .normalize();
            } else {
              const az = (ci / count) * Math.PI * 2 + deterministicHash(mySeed, ci) * 0.4;
              const spreadAngle = 0.68;
              childDir = parentTan
                .clone()
                .multiplyScalar(Math.cos(spreadAngle))
                .addScaledVector(basisRight, Math.sin(spreadAngle) * Math.cos(az))
                .addScaledVector(basisFwd, Math.sin(spreadAngle) * Math.sin(az))
                .addScaledVector(UP_AXIS, 0.22)
                .normalize();
            }

            const weightRatio = child.leafCount / Math.max(1, node.leafCount);
            const childStartR = child.viralItem
              ? THREE.MathUtils.clamp(endR * (count > 3 ? 0.48 : 0.64), 0.44 * rootScale, endR * 0.88)
              : THREE.MathUtils.clamp(endR * Math.pow(weightRatio, 0.36), endR * 0.64, endR * 0.96);
            const childLen = child.viralItem
              ? rHeight * (0.18 + deterministicHash(child.viralItem.idx, 89) * 0.08)
              : segLen * THREE.MathUtils.clamp(0.76 + weightRatio * 0.18, 0.68, 0.94);

            growNode(child, endPos, parentTan, childDir, childStartR, childLen, false, myPath);
          }
        };

        const trunkDir = new THREE.Vector3(towardBigTree.x * 0.07, 1.0, towardBigTree.z * 0.04).normalize();
        growNode(rootNode, realmBase, trunkDir, trunkDir, rTrunkR, rHeight * 0.34, true, []);

        // Crisp title badge centered directly over THIS independent viral realm oak!
        const signPos = new THREE.Vector3(
          realmBase.x + towardBigTree.x * rHeight * 0.14,
          highestTipY + THREE.MathUtils.clamp(rHeight * 0.10, 7.8 * rootScale, 14.5 * rootScale),
          realmBase.z,
        );
        addMiniCladeLabel(
          REALM_SHORT_TITLES[realmName] ?? realmName,
          signPos,
          rootCladeIdx,
          REALM_SUBTITLES[realmName] ?? 'Independent Viral Realm',
          true,
        );
      }
    }

    // 2. Plant a sculpted Botanical Bud (NO leaves!) at every viral twig tip & spin delicate
    //    gossamer spider-web silk strands across to cellular host limbs (for ERVs / retroelements)!
    const hitTubeMat = new THREE.MeshBasicMaterial({
      transparent: true,
      opacity: 0.0,
      depthWrite: false,
      colorWrite: false,
    });
    this.ownedMaterials.push(hitTubeMat);

    for (const rt of treeEntries) {
      const i = rt.idx;
      const v = virals[i];
      const toAnchor = rt.anchor;
      const tipInfo = viralTipMap.get(i);
      const isExogenousStandalone = v.target === null || !toAnchor;

      // Skip standalone exogenous viruses when zoomed too far from the viral tree
      if (isExogenousStandalone && !tipInfo) continue;

      const isPortal = !tipInfo;
      let budDir: THREE.Vector3;
      let budBasePos: THREE.Vector3;
      const budScale = THREE.MathUtils.clamp(
        tipInfo
          ? Math.max(tipInfo.twigR * 2.55, 2.5 * rootScale)
          : Math.max((toAnchor?.radius ?? 1.0) * 0.65, 1.1),
        0.7,
        5.8,
      );
      let p0: THREE.Vector3;
      if (tipInfo) {
        budDir = tipInfo.dir.clone().normalize();
        // Tuck bud calyx slightly back over the twig tip so bud & twig fuse with zero gap!
        budBasePos = tipInfo.pos.clone().addScaledVector(budDir, -tipInfo.twigR * 0.95);
        p0 = tipInfo.pos.clone().addScaledVector(budDir, budScale * 0.52);
      } else {
        const hAz = deterministicHash(i, (v.target ?? 0) + 19) * Math.PI * 2;
        budDir = new THREE.Vector3(Math.cos(hAz) * 0.82, 0.48, Math.sin(hAz) * 0.82).normalize();
        const stubLen = Math.max(toAnchor!.radius * 7.5, 13);
        p0 = toAnchor!.pos.clone().addScaledVector(budDir, stubLen);
        budBasePos = p0.clone();
      }

      // Sculpted closed Botanical Bud crowning every oak twig tip (NO leaves!):
      // Living extant/active viruses wear fresh spring-green buds; ancient endogenous viral fossils wear warm amber-bronze!
      const budGeo = getViralBudGeometry();
      const isLivingActiveVirus =
        isExogenousStandalone ||
        /\b(korv|mimivirus|pandoravirus|tupanvirus)\b/i.test(`${v.id} ${v.name}`);
      const budBaseColorHex = isLivingActiveVirus
        ? 0x607853 // muted earthy olive-sage green bud for living active viruses
        : v.kind === 'retroelement'
          ? 0x745d47
          : 0x6c523e; // natural woody dormant brown bud for ancient endogenous viral fossils
      const budMat = new THREE.MeshStandardMaterial({
        color: budBaseColorHex,
        emissive: 0xd97706,
        emissiveIntensity: 0.0,
        roughness: 0.66,
        metalness: 0.08,
        transparent: true,
        opacity: 1.0,
      });
      this.ownedMaterials.push(budMat);

      const budMesh = new THREE.Mesh(budGeo, budMat);
      budMesh.position.copy(budBasePos);
      budMesh.quaternion.setFromUnitVectors(UP_AXIS, budDir);
      budMesh.scale.setScalar(budScale);
      budMesh.castShadow = true;
      budMesh.receiveShadow = true;
      budMesh.userData = {
        isPhylogenomic: true,
        phylogenomicKind: 'viral',
        viralIndex: i,
      };
      this.group.add(budMesh);
      this.pickables.push(budMesh);

      // Standalone exogenous viruses (HIV-1, SIV, FIV, HTLV-1, RSV, MLV, MMTV, SFV, CaMV, HBV)
      // live purely on the Revtraviricetes tree with NO spider web to the cellular oak!
      if (isExogenousStandalone) {
        this.viralVisuals.push({
          index: i,
          kind: v.kind,
          targetNodeId: null,
          ageMa: v.ageMa,
          webLines: null,
          webMaterial: null,
          hitMesh: null,
          podMesh: budMesh,
          podMaterial: budMat,
          podBasePos: budBasePos.clone(),
          podRadius: budScale,
          podBaseColorHex: budBaseColorHex,
          focusPos: budBasePos.clone(),
          focusRadius: Math.max(8, budScale * 4.5),
        });
        continue;
      }

      // Integrating ERV / Retroelement -> Gossamer Spider-Web Silk bridge landing cleanly on the near bark surface!
      const hostTan = toAnchor!.tangent.clone().normalize();
      const approach = new THREE.Vector3().subVectors(p0, toAnchor!.pos);
      const surfNormal = approach.clone().addScaledVector(hostTan, -approach.dot(hostTan));
      if (surfNormal.lengthSq() < 1e-4) surfNormal.crossVectors(hostTan, UP_AXIS);
      if (surfNormal.lengthSq() < 1e-4) surfNormal.set(-1, 0, 0);
      surfNormal.normalize();
      const p3 = toAnchor!.pos.clone().addScaledVector(surfNormal, toAnchor!.radius * 1.01);
      const dist = Math.max(0.5, p0.distanceTo(p3));
      const curve = buildOrganicVineCurve(p0, p3, 200 + i, isPortal);

      const webGeo = buildSpiderWebSilkGeometry(curve, p0, budScale, toAnchor, 200 + i);
      this.ownedGeometries.push(webGeo);

      const webMat = new THREE.LineBasicMaterial({
        color: 0xeaf1f8,
        transparent: true,
        opacity: 0.30,
        depthWrite: false,
      });
      this.ownedMaterials.push(webMat);

      const webLines = new THREE.LineSegments(webGeo, webMat);
      webLines.renderOrder = 3;
      this.group.add(webLines);

      // Invisible generous raycast hit-tube along the silk bridge so clicking/hovering the spider web is effortless!
      const hitTubeR = THREE.MathUtils.clamp(Math.max(dist * 0.0085, 0.95), 0.75, 2.8);
      const hitGeo = new THREE.TubeGeometry(curve, isPortal ? 14 : 22, hitTubeR, 5, false);
      this.ownedGeometries.push(hitGeo);
      const hitMesh = new THREE.Mesh(hitGeo, hitTubeMat);
      hitMesh.userData = {
        isPhylogenomic: true,
        phylogenomicKind: 'viral',
        viralIndex: i,
      };
      this.group.add(hitMesh);
      this.pickables.push(hitMesh);

      const visualIdx = this.viralVisuals.length;
      const focusPos = curve.getPointAt(0.5);
      this.viralVisuals.push({
        index: i,
        kind: v.kind,
        targetNodeId: v.target,
        ageMa: v.ageMa,
        webLines,
        webMaterial: webMat,
        hitMesh,
        podMesh: budMesh,
        podMaterial: budMat,
        podBasePos: budBasePos.clone(),
        podRadius: budScale,
        podBaseColorHex: budBaseColorHex,
        focusPos,
        focusRadius: Math.max(12, dist * 0.25),
      });

      // Tiny slow glistening morning-dew beads gliding gently from viral bud -> cellular host along the spider silk
      this.pulseTracks.push({
        owner: { kind: 'viral', visualIdx },
        curve,
        color: new THREE.Color(0xf1f5f9),
        beadRadius: THREE.MathUtils.clamp(dist * 0.0024, 0.09, 0.42),
        beadCount: 2,
        speed: 0.025 + deterministicHash(i, 193) * 0.014,
        phaseOffset: deterministicHash(i, 151),
        orbitRadius: THREE.MathUtils.clamp(dist * 0.002, 0.08, 0.35),
        dimmed: false,
      });
    }
  }

  private getOwnerThornState(owner: VisualOwner): { visible: boolean; lit: boolean } {
    if (owner.kind === 'retic') {
      const rv = this.reticVisuals[owner.visualIdx];
      if (!rv || !rv.mesh.visible || rv.material.opacity < 0.5) return { visible: false, lit: false };
      return { visible: true, lit: rv.material.emissiveIntensity > 0.1 };
    }
    return { visible: false, lit: false };
  }

  private isPulseOwnerVisible(owner: PulseTrack['owner']): boolean {
    if (owner.kind === 'retic') return Boolean(this.reticVisuals[owner.visualIdx]?.mesh.visible);
    return Boolean(this.viralVisuals[owner.visualIdx]?.webLines?.visible);
  }

  private rebuildVineThornInstances(): void {
    this.vineThornsDirty = false;
    let visibleCount = 0;
    for (let i = 0; i < this.vineThorns.length; i++) {
      if (this.getOwnerThornState(this.vineThorns[i].owner).visible) visibleCount++;
    }

    if (visibleCount === 0) {
      this.vineThornInstancedMesh.count = 0;
      this.vineThornInstancedMesh.visible = false;
      return;
    }

    if (visibleCount > this.vineThornInstancedMesh.instanceMatrix.count) {
      const newCap = Math.max(visibleCount + 256, this.vineThornInstancedMesh.instanceMatrix.count * 2);
      this.group.remove(this.vineThornInstancedMesh);
      this.vineThornInstancedMesh.dispose();
      this.vineThornInstancedMesh = new THREE.InstancedMesh(getVineThornGeometry(), this.vineThornMat, newCap);
      this.vineThornInstancedMesh.castShadow = false;
      this.vineThornInstancedMesh.receiveShadow = true;
      this.vineThornInstancedMesh.frustumCulled = false;
      this.vineThornInstancedMesh.setColorAt(0, new THREE.Color(0xffffff));
      this.group.add(this.vineThornInstancedMesh);
    }

    let idx = 0;
    for (let i = 0; i < this.vineThorns.length; i++) {
      const vt = this.vineThorns[i];
      const st = this.getOwnerThornState(vt.owner);
      if (!st.visible) continue;
      this.tmpScale.set(vt.scaleX, vt.scaleY, vt.scaleZ);
      this.tmpMat.compose(vt.pos, vt.quat, this.tmpScale);
      this.vineThornInstancedMesh.setMatrixAt(idx, this.tmpMat);
      this.tmpColor.copy(vt.color);
      if (st.lit) this.tmpColor.lerp(new THREE.Color(0xd99b43), 0.45);
      this.vineThornInstancedMesh.setColorAt(idx, this.tmpColor);
      idx++;
    }

    this.vineThornInstancedMesh.count = idx;
    this.vineThornInstancedMesh.visible = idx > 0;
    if (idx > 0) {
      this.vineThornInstancedMesh.instanceMatrix.needsUpdate = true;
      if (this.vineThornInstancedMesh.instanceColor) {
        this.vineThornInstancedMesh.instanceColor.needsUpdate = true;
      }
    }
  }

  private buildWgdCollars(
    resolveAnchor: (nodeId: number, preferTip?: boolean) => PhylogenomicAnchor | null,
    _isNodeVisible: (nodeId: number) => boolean,
  ): void {
    const wgds = this.data.wgdEvents;
    if (wgds.length === 0) return;

    for (let i = 0; i < wgds.length; i++) {
      const ev = wgds[i];
      const anchor = resolveAnchor(ev.node, false);
      if (!anchor || !anchor.isExact) continue;

      const r = Math.max(anchor.radius, 0.42);
      const wgdGroup = new THREE.Group();
      wgdGroup.position.copy(anchor.pos);
      wgdGroup.quaternion.setFromUnitVectors(Z_AXIS, anchor.tangent);

      const burlGeo = buildWgdBurlGeometry(r, i + ev.node * 7);
      this.ownedGeometries.push(burlGeo);

      // Use the tree's real PBR oak bark maps tinted slightly richer warm burled heartwood
      const burlMat = this.baseBarkMaterial.clone();
      burlMat.color = new THREE.Color(0xcfa778);
      burlMat.emissive = new THREE.Color(0xd97706);
      burlMat.emissiveIntensity = 0.0;
      burlMat.normalScale = new THREE.Vector2(1.85, 1.85);
      burlMat.roughness = 0.94;
      this.ownedMaterials.push(burlMat);

      const burlMesh = new THREE.Mesh(burlGeo, burlMat);
      burlMesh.castShadow = true;
      burlMesh.receiveShadow = true;
      burlMesh.userData = {
        isPhylogenomic: true,
        phylogenomicKind: 'wgd',
        wgdIndex: i,
      };

      wgdGroup.add(burlMesh);
      this.group.add(wgdGroup);
      this.pickables.push(burlMesh);

      this.wgdVisuals.push({
        index: i,
        nodeId: ev.node,
        group: wgdGroup,
        burlMesh,
        burlMat,
        pos: anchor.pos.clone(),
        baseRadius: r * 1.65,
        ageMa: ev.ageMa,
      });
    }
  }

  private buildGhostGeneTrees(
    resolveAnchor: (nodeId: number, preferTip?: boolean) => PhylogenomicAnchor | null,
    _isNodeVisible: (nodeId: number) => boolean,
  ): void {
    const alts = this.data.altTopologies;
    if (alts.length === 0) return;

    for (let i = 0; i < alts.length; i++) {
      const set = alts[i];
      const hubAnchor = resolveAnchor(set.node, false);

      for (let j = 0; j < set.alternatives.length; j++) {
        const alt = set.alternatives[j];
        const fromAnchor = resolveAnchor(alt.from, this.data.isLeaf(alt.from));
        const toAnchor = resolveAnchor(alt.to, this.data.isLeaf(alt.to));
        if (!fromAnchor || !toAnchor) continue;
        if (!fromAnchor.isActive && !toAnchor.isActive) continue;

        const p0 = fromAnchor.pos.clone();
        const p3 = toAnchor.pos.clone();
        const dist = p0.distanceTo(p3);
        if (!fromAnchor.isExact && !toAnchor.isExact && dist < 1.0) continue;
        if (dist < 0.04 || dist > 1800) continue;

        const hubPos = hubAnchor
          ? hubAnchor.pos.clone()
          : new THREE.Vector3().addVectors(p0, p3).multiplyScalar(0.5);
        const sideDir = new THREE.Vector3().subVectors(p3, p0).cross(UP_AXIS);
        if (sideDir.lengthSq() < 1e-4) sideDir.set(1, 0, 0);
        sideDir.normalize();

        const baseColor = ALT_FILAMENT_COLORS[j % ALT_FILAMENT_COLORS.length];
        const pctWeight = THREE.MathUtils.clamp(alt.pct / 35, 0.55, 1.35);
        const strandRadius = THREE.MathUtils.clamp(
          Math.max(dist * 0.0034, Math.min(fromAnchor.radius, toAnchor.radius) * 0.14) * pctWeight,
          0.045,
          0.72,
        );
        const baseOpacity = THREE.MathUtils.clamp(0.24 + (alt.pct / 100) * 0.52, 0.28, 0.62);

        const meshes: THREE.Mesh[] = [];
        const materials: THREE.MeshBasicMaterial[] = [];
        let primaryMid = hubPos.clone();

        for (let s = 0; s < 3; s++) {
          const spread = (s - 1) * dist * 0.095;
          const lift = dist * (0.14 + s * 0.055 + j * 0.04);
          const c1 = p0
            .clone()
            .lerp(hubPos, 0.55)
            .addScaledVector(UP_AXIS, lift)
            .addScaledVector(sideDir, spread);
          const c2 = p3
            .clone()
            .lerp(hubPos, 0.55)
            .addScaledVector(UP_AXIS, lift * 1.05)
            .addScaledVector(sideDir, -spread * 0.75);

          const curve = new THREE.CubicBezierCurve3(p0, c1, c2, p3);
          if (s === 1) primaryMid = curve.getPoint(0.5);

          const geo = new THREE.TubeGeometry(curve, 24, strandRadius * (s === 1 ? 1.15 : 0.72), 6, false);
          this.ownedGeometries.push(geo);

          const mat = new THREE.MeshBasicMaterial({
            color: baseColor,
            transparent: true,
            opacity: s === 1 ? baseOpacity : baseOpacity * 0.65,
            blending: THREE.AdditiveBlending,
            depthWrite: false,
            toneMapped: false,
          });
          this.ownedMaterials.push(mat);

          const mesh = new THREE.Mesh(geo, mat);
          mesh.userData = {
            isPhylogenomic: true,
            phylogenomicKind: 'altTopology',
            altIndex: i,
            altSubIndex: j,
          };
          this.group.add(mesh);
          if (s === 1) this.pickables.push(mesh);
          meshes.push(mesh);
          materials.push(mat);
        }

        this.ghostVisuals.push({
          altIndex: i,
          altSubIndex: j,
          nodeId: set.node,
          meshes,
          materials,
          baseOpacity,
          midpoint: primaryMid,
        });
      }
    }
  }

  private isNodeRelatedToAlt(altSet: AltTopologySet, nodeId: number | null): boolean {
    if (nodeId === null) return false;
    if (altSet.node === nodeId) return true;
    if (this.data.parents[nodeId] === altSet.node) return true;
    for (const a of altSet.alternatives) {
      if (a.from === nodeId || a.to === nodeId) return true;
    }
    return false;
  }

  private applyVisibilityAndHighlights(): void {
    const selectedCladeVirals =
      this.selectedEvent?.kind === 'viralClade'
        ? new Set(this.viralCladeVisuals[this.selectedEvent.index]?.info.viralIndices ?? [])
        : null;
    const hasSelectedVineLike =
      this.selectedEvent?.kind === 'reticulation' ||
      this.selectedEvent?.kind === 'viral' ||
      this.selectedEvent?.kind === 'viralClade';
    const selNodeRetics =
      this.selectedNodeId !== null
        ? new Set(this.data.getReticulationIndicesForNode(this.selectedNodeId))
        : null;
    const selNodeVirals =
      this.selectedNodeId !== null
        ? new Set(this.data.getViralIndicesForNode(this.selectedNodeId))
        : null;
    const hasNodeVineFocus = Boolean(
      (selNodeRetics && selNodeRetics.size > 0) || (selNodeVirals && selNodeVirals.size > 0),
    );

    const reticDimmed = new Array<boolean>(this.reticVisuals.length).fill(false);
    for (let i = 0; i < this.reticVisuals.length; i++) {
      const rv = this.reticVisuals[i];
      const visible =
        this.settings.showReticulations &&
        this.matchesFilter(rv.kind) &&
        this.isTimeVisible(rv.ageMa);

      rv.mesh.visible = visible;
      for (const a of rv.anchors) a.visible = visible;

      const isSelected =
        (this.selectedEvent?.kind === 'reticulation' && this.selectedEvent.index === rv.index) ||
        Boolean(selNodeRetics?.has(rv.index));
      const isHovered =
        this.hoveredEvent?.kind === 'reticulation' && this.hoveredEvent.index === rv.index;

      if (isSelected || isHovered) {
        rv.material.opacity = 1.0;
        rv.material.emissiveIntensity = isSelected ? 0.34 : 0.20;
        reticDimmed[i] = false;
      } else if (hasSelectedVineLike || hasNodeVineFocus) {
        rv.material.opacity = 0.28;
        rv.material.emissiveIntensity = 0.0;
        reticDimmed[i] = true;
      } else {
        rv.material.opacity = 1.0;
        rv.material.emissiveIntensity = 0.0;
        reticDimmed[i] = false;
      }
    }

    const viralDimmed = new Array<boolean>(this.viralVisuals.length).fill(false);
    let anyTreeViralVisible = false;
    for (let i = 0; i < this.viralVisuals.length; i++) {
      const vv = this.viralVisuals[i];
      const visible =
        this.settings.showReticulations &&
        this.matchesViralFilter() &&
        this.isTimeVisible(vv.ageMa);
      if (visible && vv.kind !== 'dnaTransposon') anyTreeViralVisible = true;

      if (vv.webLines) vv.webLines.visible = visible;
      if (vv.hitMesh) vv.hitMesh.visible = visible;
      vv.podMesh.visible = visible;

      const isSelected =
        (this.selectedEvent?.kind === 'viral' && this.selectedEvent.index === vv.index) ||
        Boolean(selectedCladeVirals?.has(vv.index)) ||
        Boolean(selNodeVirals?.has(vv.index));
      const isHovered =
        this.hoveredEvent?.kind === 'viral' && this.hoveredEvent.index === vv.index;

      if (isSelected || isHovered) {
        if (vv.webMaterial) {
          vv.webMaterial.opacity = isSelected ? 0.92 : 0.72;
          vv.webMaterial.color.setHex(isSelected ? 0xfef08a : 0xf8fafc);
        }
        vv.podMaterial.opacity = 1.0;
        vv.podMaterial.emissiveIntensity = isSelected ? 0.45 : 0.24;
        vv.podMaterial.color.setHex(
          vv.kind === 'dnaTransposon'
            ? 0xffffff
            : isSelected
              ? 0xd9a76a
              : vv.podBaseColorHex,
        );
        viralDimmed[i] = false;
      } else if (hasSelectedVineLike || hasNodeVineFocus) {
        if (vv.webMaterial) {
          vv.webMaterial.opacity = 0.08;
          vv.webMaterial.color.setHex(0xcbd5e1);
        }
        vv.podMaterial.opacity = vv.kind === 'dnaTransposon' ? 0.55 : 0.45;
        vv.podMaterial.emissiveIntensity = 0.0;
        vv.podMaterial.color.setHex(vv.podBaseColorHex);
        viralDimmed[i] = true;
      } else {
        if (vv.webMaterial) {
          vv.webMaterial.opacity = 0.30;
          vv.webMaterial.color.setHex(0xeaf1f8);
        }
        vv.podMaterial.opacity = 1.0;
        vv.podMaterial.emissiveIntensity = 0.0;
        vv.podMaterial.color.setHex(vv.podBaseColorHex);
        viralDimmed[i] = false;
      }
    }

    if (this.briarRootGroup) {
      this.briarRootGroup.visible =
        this.settings.showReticulations && this.matchesViralFilter() && anyTreeViralVisible;
    }

    // Highlight selected or hovered internal oak branches on the miniature Retrovirus Tree!
    for (let i = 0; i < this.viralCladeVisuals.length; i++) {
      const vc = this.viralCladeVisuals[i];
      const isSelected = this.selectedEvent?.kind === 'viralClade' && this.selectedEvent.index === i;
      const isHovered = this.hoveredEvent?.kind === 'viralClade' && this.hoveredEvent.index === i;
      vc.material.emissiveIntensity = isSelected ? 0.44 : isHovered ? 0.24 : 0.0;
      vc.material.color.setHex(isSelected ? 0xffe4b5 : isHovered ? 0xf5deb3 : 0xffffff);
    }

    for (let t = 0; t < this.pulseTracks.length; t++) {
      const tr = this.pulseTracks[t];
      tr.dimmed =
        tr.owner.kind === 'retic'
          ? Boolean(reticDimmed[tr.owner.visualIdx])
          : Boolean(viralDimmed[tr.owner.visualIdx]);
    }

    this.vineThornsDirty = true;
    this.rebuildVineThornInstances();

    for (const wv of this.wgdVisuals) {
      const visible = this.settings.showWgd && this.isTimeVisible(wv.ageMa);
      wv.group.visible = visible;

      const isSelected =
        (this.selectedEvent?.kind === 'wgd' && this.selectedEvent.index === wv.index) ||
        this.selectedNodeId === wv.nodeId;
      const isHovered = this.hoveredEvent?.kind === 'wgd' && this.hoveredEvent.index === wv.index;

      wv.burlMat.emissiveIntensity = isSelected ? 0.42 : isHovered ? 0.22 : 0.0;
      wv.burlMat.color.setHex(isSelected ? 0xf3cf98 : isHovered ? 0xe5be88 : 0xcfa778);
    }

    for (const gv of this.ghostVisuals) {
      const altSet = this.data.altTopologies[gv.altIndex];
      const nodeFocused = altSet ? this.isNodeRelatedToAlt(altSet, this.selectedNodeId) : false;
      const eventSelected =
        this.selectedEvent?.kind === 'altTopology' && this.selectedEvent.index === gv.altIndex;
      const eventHovered =
        this.hoveredEvent?.kind === 'altTopology' && this.hoveredEvent.index === gv.altIndex;

      const altAge = altSet ? this.data.getAgeMa(altSet.node) : null;
      const visible =
        (this.settings.showGhostTrees || nodeFocused || eventSelected) && this.isTimeVisible(altAge);

      const boost = eventSelected || nodeFocused ? 1.65 : eventHovered ? 1.4 : 1.0;
      for (let s = 0; s < gv.meshes.length; s++) {
        gv.meshes[s].visible = visible;
        const strandMul = s === 1 ? 1.0 : 0.65;
        gv.materials[s].opacity = Math.min(0.95, gv.baseOpacity * strandMul * boost);
      }
    }
  }

  public update(elapsed: number, cameraPos?: THREE.Vector3, showLabels = true): void {
    if (this.vineThornsDirty) {
      this.rebuildVineThornInstances();
    }

    // Keep miniature Retrovirus Tree clade labels at a crisp, consistent screen size at any zoom!
    if (cameraPos && this.viralLabelSprites.length > 0) {
      const groupVisible = Boolean(this.briarRootGroup?.visible) && showLabels;
      for (let i = 0; i < this.viralLabelSprites.length; i++) {
        const entry = this.viralLabelSprites[i];
        entry.sprite.visible = groupVisible;
        if (!groupVisible) continue;
        const camDist = cameraPos.distanceTo(entry.sprite.position);
        const h = THREE.MathUtils.clamp(
          camDist * (entry.isTitle ? 0.032 : 0.021),
          entry.isTitle ? 1.1 : 0.75,
          entry.isTitle ? 14.0 : 8.5,
        );
        entry.sprite.scale.set(h * entry.aspect, h, 1);
      }
    }

    // 1. Subtle bioluminescent sap-pollen motes spiraling along visible vines from donor -> recipient
    let totalBeads = 0;
    for (let i = 0; i < this.pulseTracks.length; i++) {
      if (this.isPulseOwnerVisible(this.pulseTracks[i].owner)) {
        totalBeads += this.pulseTracks[i].beadCount;
      }
    }

    if (totalBeads > this.pulseInstancedMesh.instanceMatrix.count) {
      const newCap = Math.max(totalBeads + 64, this.pulseInstancedMesh.instanceMatrix.count * 2);
      this.group.remove(this.pulseInstancedMesh);
      this.pulseInstancedMesh.dispose();
      this.pulseInstancedMesh = new THREE.InstancedMesh(this.pulseSphereGeo, this.pulseMat, newCap);
      this.pulseInstancedMesh.frustumCulled = false;
      this.pulseInstancedMesh.setColorAt(0, new THREE.Color(0xffffff));
      this.group.add(this.pulseInstancedMesh);
    }

    let pIdx = 0;
    for (let i = 0; i < this.pulseTracks.length; i++) {
      const track = this.pulseTracks[i];
      if (!this.isPulseOwnerVisible(track.owner)) continue;

      for (let b = 0; b < track.beadCount; b++) {
        const t = (elapsed * track.speed + track.phaseOffset + b / track.beadCount) % 1.0;
        track.curve.getPointAt(t, this.tmpPos);
        track.curve.getTangentAt(t, this.tmpTan);
        this.tmpSide.crossVectors(this.tmpTan, UP_AXIS);
        if (this.tmpSide.lengthSq() < 1e-4) this.tmpSide.set(1, 0, 0);
        this.tmpSide.normalize();
        this.tmpBino.crossVectors(this.tmpTan, this.tmpSide).normalize();

        // Calm, lazy spiral drift along the hanging vine surface
        const swirl = t * Math.PI * 6.0 + b * 2.1 + elapsed * 0.42;
        const env = Math.sin(t * Math.PI);
        const orb = track.orbitRadius * (0.7 + 0.4 * env);
        this.tmpPos
          .addScaledVector(this.tmpSide, Math.cos(swirl) * orb)
          .addScaledVector(this.tmpBino, Math.sin(swirl) * orb);

        const r = track.beadRadius * (0.45 + 0.6 * env) * (track.dimmed ? 0.45 : 1.0);
        this.tmpScale.setScalar(Math.max(0.01, r));
        this.tmpMat.compose(this.tmpPos, this.tmpQuat, this.tmpScale);
        this.pulseInstancedMesh.setMatrixAt(pIdx, this.tmpMat);
        this.tmpColor.copy(track.color);
        if (track.dimmed) this.tmpColor.multiplyScalar(0.32);
        this.pulseInstancedMesh.setColorAt(pIdx, this.tmpColor);
        pIdx++;
      }
    }
    this.pulseInstancedMesh.count = pIdx;
    this.pulseInstancedMesh.visible = pIdx > 0;
    if (pIdx > 0) {
      this.pulseInstancedMesh.instanceMatrix.needsUpdate = true;
      if (this.pulseInstancedMesh.instanceColor) {
        this.pulseInstancedMesh.instanceColor.needsUpdate = true;
      }
    }

    // 2. Subtle ethereal shimmer on 3D Ghost Gene-Tree filaments
    if (this.ghostVisuals.length > 0) {
      for (let i = 0; i < this.ghostVisuals.length; i++) {
        const gv = this.ghostVisuals[i];
        if (!gv.meshes[0]?.visible) continue;
        const wave = 0.86 + 0.14 * Math.sin(elapsed * 2.1 + i * 1.7);
        for (let s = 0; s < gv.meshes.length; s++) {
          const isBoosted = gv.materials[s].opacity > gv.baseOpacity * 1.1;
          if (!isBoosted) {
            gv.materials[s].opacity = gv.baseOpacity * (s === 1 ? 1.0 : 0.65) * wave;
          }
        }
      }
    }
  }

  public dispose(): void {
    this.clearVisuals();
    this.group.remove(this.pulseInstancedMesh);
    this.group.remove(this.vineThornInstancedMesh);
    this.pulseInstancedMesh.dispose();
    this.vineThornInstancedMesh.dispose();
    this.pulseSphereGeo.dispose();
    this.pulseMat.dispose();
    this.vineThornMat.dispose();
  }
}

export function formatReticulationKindLabel(kind: ReticulationKind): string {
  switch (kind) {
    case 'retrovirus':
      return 'Endogenous Retrovirus (ERV)';
    case 'endosymbiosis':
      return 'Endosymbiosis';
    case 'introgression':
      return 'Archaic Introgression';
    case 'hgt':
      return 'Horizontal Gene Transfer';
    case 'hybrid':
      return 'Hybrid Speciation';
  }
}
