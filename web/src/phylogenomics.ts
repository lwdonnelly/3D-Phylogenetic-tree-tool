import * as THREE from 'three';
import {
  AltTopologySet,
  FractalTreeData,
  ReticulationKind,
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

export type PhylogenomicSelection =
  | { kind: 'reticulation'; index: number }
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

// Shared procedural organic vine bark & curved briar thorn assets
let sharedVineBarkTex: THREE.CanvasTexture | null = null;
let sharedVineThornGeo: THREE.BufferGeometry | null = null;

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
      indices.push(r0 + ir, r0 + ir + 1, r1 + ir + 1, r0 + ir, r1 + ir + 1, r1 + ir);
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

interface PulseTrack {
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
  reticVisualIdx: number;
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
  private wgdVisuals: WgdVisual[] = [];
  private ghostVisuals: GhostVisual[] = [];
  private pulseTracks: PulseTrack[] = [];
  private vineThorns: VineThornPlacement[] = [];

  private ownedGeometries: THREE.BufferGeometry[] = [];
  private ownedMaterials: THREE.Material[] = [];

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

  public getEventWorldFocus(sel: PhylogenomicSelection): { pos: THREE.Vector3; radius: number } | null {
    if (sel.kind === 'reticulation') {
      const rv = this.reticVisuals.find((v) => v.index === sel.index);
      if (rv) return { pos: rv.midpoint.clone(), radius: 14 };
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
    this.ownedGeometries.length = 0;
    this.ownedMaterials.length = 0;
    this.reticVisuals.length = 0;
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

  private isTimeVisible(ageMa: number | null): boolean {
    if (this.timeCutMa === null || ageMa === null) return true;
    return ageMa >= this.timeCutMa;
  }

  public rebuild(
    resolveAnchor: (nodeId: number, preferTip?: boolean) => PhylogenomicAnchor | null,
    isNodeVisible: (nodeId: number) => boolean,
  ): void {
    this.clearVisuals();
    if (!this.data.hasPhylogenomics()) return;

    this.buildReticulations(resolveAnchor, isNodeVisible);
    this.buildWgdCollars(resolveAnchor, isNodeVisible);
    this.buildGhostGeneTrees(resolveAnchor, isNodeVisible);
    this.applyVisibilityAndHighlights();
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
      const tan = new THREE.Vector3();
      const perp = new THREE.Vector3();
      const binorm = new THREE.Vector3();
      const radial = new THREE.Vector3();
      const basisMat = new THREE.Matrix4();
      const xAxis = new THREE.Vector3();
      const thornBaseCol = woodyCol.clone().multiplyScalar(0.76);

      for (let k = 0; k < thornCount; k++) {
        const kt = THREE.MathUtils.clamp((k + 0.35 + deterministicHash(i * 23 + k, 13) * 0.45) / thornCount, 0.05, 0.95);
        const kp = curve.getPointAt(kt);
        curve.getTangentAt(kt, tan);
        perp.crossVectors(tan, UP_AXIS);
        if (perp.lengthSq() < 1e-4) perp.set(1, 0, 0);
        perp.normalize();
        binorm.crossVectors(tan, perp).normalize();

        const az = k * 2.39996 + deterministicHash(i, k) * 0.9;
        radial
          .set(0, 0, 0)
          .addScaledVector(perp, Math.cos(az))
          .addScaledVector(binorm, Math.sin(az))
          .normalize();

        // Anchor slightly inside vine surface so the flared thorn base fuses seamlessly into bark!
        const thornPos = kp.clone().addScaledVector(radial, baseTubeR * 0.72);
        // Orient thorn: local +Y points radially outward, local +Z (hook direction) points backward along -tan!
        const hookDir = tan.clone().negate();
        xAxis.crossVectors(radial, hookDir).normalize();
        const alignedHook = new THREE.Vector3().crossVectors(xAxis, radial).normalize();
        basisMat.makeBasis(xAxis, radial, alignedHook);
        const q = new THREE.Quaternion().setFromRotationMatrix(basisMat);

        const sizeVar = 0.78 + deterministicHash(i * 11 + k, 41) * 0.48;
        const len = Math.max(baseTubeR * 2.15, 0.24) * sizeVar;
        const girth = Math.max(baseTubeR * 1.15, 0.14) * sizeVar;
        const col = thornBaseCol.clone().multiplyScalar(0.86 + deterministicHash(k, i + 19) * 0.28);

        this.vineThorns.push({
          reticVisualIdx: visualIdx,
          pos: thornPos,
          quat: q,
          scaleX: girth,
          scaleY: len,
          scaleZ: girth,
          color: col,
        });
      }

      // Calm, slow, understated sap-pollen motes drifting gently from donor -> recipient
      this.pulseTracks.push({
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

  private rebuildVineThornInstances(): void {
    this.vineThornsDirty = false;
    let visibleCount = 0;
    for (let i = 0; i < this.vineThorns.length; i++) {
      const vt = this.vineThorns[i];
      if (this.reticVisuals[vt.reticVisualIdx]?.mesh.visible) visibleCount++;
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
      const rv = this.reticVisuals[vt.reticVisualIdx];
      if (!rv || !rv.mesh.visible) continue;
      // Hide thorns on heavily dimmed background vines when inspecting a single selected vine
      if (rv.material.opacity < 0.5) continue;
      const isLit = rv.material.emissiveIntensity > 0.1;
      this.tmpScale.set(vt.scaleX, vt.scaleY, vt.scaleZ);
      this.tmpMat.compose(vt.pos, vt.quat, this.tmpScale);
      this.vineThornInstancedMesh.setMatrixAt(idx, this.tmpMat);
      this.tmpColor.copy(vt.color);
      if (isLit) this.tmpColor.lerp(new THREE.Color(0xd99b43), 0.45);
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
    const hasSelectedRetic = this.selectedEvent?.kind === 'reticulation';
    const selNodeRetics =
      this.selectedNodeId !== null
        ? new Set(this.data.getReticulationIndicesForNode(this.selectedNodeId))
        : null;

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
        if (this.pulseTracks[i]) this.pulseTracks[i].dimmed = false;
      } else if (hasSelectedRetic || (selNodeRetics && selNodeRetics.size > 0)) {
        rv.material.opacity = 0.28;
        rv.material.emissiveIntensity = 0.0;
        if (this.pulseTracks[i]) this.pulseTracks[i].dimmed = true;
      } else {
        rv.material.opacity = 1.0;
        rv.material.emissiveIntensity = 0.0;
        if (this.pulseTracks[i]) this.pulseTracks[i].dimmed = false;
      }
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

  public update(elapsed: number): void {
    if (this.vineThornsDirty) {
      this.rebuildVineThornInstances();
    }

    // 1. Subtle bioluminescent sap-pollen motes spiraling along visible vines from donor -> recipient
    let totalBeads = 0;
    for (let i = 0; i < this.reticVisuals.length; i++) {
      if (this.reticVisuals[i].mesh.visible && this.pulseTracks[i]) {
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
    for (let i = 0; i < this.reticVisuals.length; i++) {
      const rv = this.reticVisuals[i];
      const track = this.pulseTracks[i];
      if (!rv.mesh.visible || !track) continue;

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
