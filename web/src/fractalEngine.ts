import * as THREE from 'three';
import { getTerrainCollarHeight } from './environment';
import { FractalMrcaResult, FractalTreeData } from './fractalData';
import { ColorMode, LabelMode, LengthMode, ScreenBox } from './treeBuilder';
import {
  attachLeafWindShader,
  getCanopyPuffGeometry,
  getFrontierTwigGeometry,
  getLeafClusterTexture,
  getLodCanopyPuffGeometry,
  getSpeciesSprayGeometry,
} from './foliage';
import {
  CrawlBranch,
  CrawlTreeAdapter,
  CurveSampleParams,
  estimateCurveLength,
  sampleBranchCurve,
} from './crawlAdapter';
import { ExportBranchSpec } from './treeExport';
import {
  confidenceToSpanishMossParams,
  createSpanishMossBarkMaterial,
  getViralBudGeometry,
  PhylogenomicAnchor,
  PhylogenomicLayerSettings,
  PhylogenomicsOverlay,
  PhylogenomicSelection,
  SpanishMossBranchSpec,
  SpanishMossSystem,
  ViralCladeInfo,
} from './phylogenomics';

interface BranchFrame {
  pos: THREE.Vector3;
  tangent: THREE.Vector3;
  uAxis: THREE.Vector3;
  vAxis: THREE.Vector3;
  radius: number;
  vCoord: number;
}

interface FractalLabelMeta {
  nodeId: number;
  text: string;
  subtext: string | null;
  accentHex: string;
  worldPos: THREE.Vector3;
  approxAspect: number;
  isLeaf: boolean;
  isBud: boolean;
}

interface ActiveBranch {
  id: number;
  parentId: number;
  mesh: THREE.Mesh;
  geometry: THREE.BufferGeometry;
  baseMaterial: THREE.MeshStandardMaterial;
  startFrame: BranchFrame;
  endFrame: BranchFrame;
  midPos: THREE.Vector3;
  curveParams: CurveSampleParams;
  /** True when its children are currently built in the 3D scene. */
  expanded: boolean;
  /** Bloom grow-in progress 0..1 for smooth sprouting animation. */
  growProgress: number;
  /** World-space transform & color for this branch's foliage tip (rendered via GPU InstancedMesh). */
  tipPos: THREE.Vector3;
  tipBaseQuat: THREE.Quaternion;
  tipBaseScale: number;
  tipColor: THREE.Color;
  /** Smooth cross-fade opacity (1 when unexpanded/leaf, smoothly fades to 0 as branches bloom). */
  tipOpacity: number;
  /** Temporary transparent mesh used ONLY during the brief ~0.4s bloom/collapse cross-fade. */
  fadingMesh: THREE.Mesh | null;
  fadingMaterial: THREE.MeshStandardMaterial | null;
  /** Lightweight metadata for lazy 3D label creation (canvas/texture allocated only when visible). */
  labelMeta: FractalLabelMeta | null;
  /** Materialized label sprite (null until first shown on screen). */
  label: FractalLabel | null;
}

interface FractalLabel {
  nodeId: number;
  sprite: THREE.Sprite;
  material: THREE.SpriteMaterial;
  texture: THREE.CanvasTexture;
  worldPos: THREE.Vector3;
  aspect: number;
  isLeaf: boolean;
  isBud: boolean;
}

interface RebaseRecord {
  parentId: number;
  parentFrame: BranchFrame;
  /** Child's startFrame.pos expressed in parent's coordinate system. */
  childStartInParent: THREE.Vector3;
  scaleFactor: number;
}

export interface FractalStatus {
  focusRootId: number;
  focusName: string;
  focusAgeMa: number | null;
  zoomScale: number;
  zoomDepth: number;
  activeBranchCount: number;
  breadcrumbs: Array<{ id: number; name: string }>;
}

export interface FractalEngineCallbacks {
  onStatusChange: (status: FractalStatus) => void;
  onCameraTransform: (offset: THREE.Vector3, scale: number) => void;
  onDiveArrive?: (nodeId: number) => void;
  onRequestStreamExpand?: (nodeId: number) => void;
}

export interface FractalHighlightMaterials {
  baseBark: THREE.MeshStandardMaterial;
  selected: THREE.MeshStandardMaterial;
  lineage: THREE.MeshStandardMaterial;
  subtree: THREE.MeshStandardMaterial;
  hover: THREE.MeshStandardMaterial;
  mrcaShared: THREE.MeshStandardMaterial;
  mrcaA: THREE.MeshStandardMaterial;
  mrcaB: THREE.MeshStandardMaterial;
}

const BASE_RADIUS = 13.0;
const RADIAL_SEGMENTS = 14;
const CURVE_STEPS = 8;
const U_REPEATS = 2;

const BASE_MAX_ACTIVE_BRANCHES = 560;
const MAX_3D_CHILDREN_PER_NODE = 36;
const GOLDEN_ANGLE = Math.PI * (3 - Math.sqrt(5)); // ~137.508° botanical phyllotaxis angle
const EXPAND_SCREEN_RATIO = 0.018;
const COLLAPSE_SCREEN_RATIO = 0.0045;
const LOD_TOGGLE_COOLDOWN_SEC = 2.2;
const DEFAULT_DISPLAY_DEPTH = 10;

/** Deterministic hash -> float in [0, 1) keyed by (seed, nodeId, salt). */
function hashFloat(seed: number, nodeId: number, salt: number): number {
  let h = (seed * 374761393 + nodeId * 668265263 + salt * 2147483647) >>> 0;
  h = Math.imul(h ^ (h >>> 13), 1274126177) >>> 0;
  h = (h ^ (h >>> 16)) >>> 0;
  return h / 4294967296;
}

function formatCompactCount(n: number): string {
  if (n >= 1000) return `${(n / 1000).toFixed(1)}k`;
  return String(n);
}

function createFractalLabel(
  nodeId: number,
  text: string,
  subtext: string | null,
  accentHex: string,
  position: THREE.Vector3,
  isLeaf: boolean,
  isBud: boolean,
): FractalLabel {
  const canvas = document.createElement('canvas');
  const ctx = canvas.getContext('2d')!;

  const mainFont = `${isLeaf ? 600 : 700} ${isLeaf ? 38 : 42}px system-ui, -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif`;
  const subFont = `600 28px system-ui, -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif`;

  ctx.font = mainFont;
  const mainW = Math.ceil(ctx.measureText(text).width);
  let subW = 0;
  if (subtext) {
    ctx.font = subFont;
    subW = Math.ceil(ctx.measureText(subtext).width) + 18;
  }

  const padX = 24;
  const h = isLeaf ? 64 : 72;
  const w = Math.max(96, mainW + subW + padX * 2);
  canvas.width = w;
  canvas.height = h;

  const r = h * 0.44;
  ctx.fillStyle = isBud ? 'rgba(11, 20, 34, 0.90)' : 'rgba(10, 16, 28, 0.84)';
  ctx.beginPath();
  ctx.roundRect(2, 2, w - 4, h - 4, r);
  ctx.fill();

  ctx.strokeStyle = isBud ? accentHex : 'rgba(203, 213, 225, 0.32)';
  ctx.lineWidth = isBud ? 4 : 2.5;
  ctx.stroke();

  ctx.textBaseline = 'middle';
  ctx.textAlign = 'left';
  ctx.font = mainFont;
  ctx.fillStyle = '#f8fafc';
  ctx.fillText(text, padX, h / 2 + 1);

  if (subtext) {
    ctx.font = subFont;
    ctx.fillStyle = accentHex;
    ctx.fillText(subtext, padX + mainW + 14, h / 2 + 1);
  }

  const texture = new THREE.CanvasTexture(canvas);
  texture.colorSpace = THREE.SRGBColorSpace;
  texture.minFilter = THREE.LinearFilter;
  texture.magFilter = THREE.LinearFilter;
  texture.generateMipmaps = false;

  const material = new THREE.SpriteMaterial({
    map: texture,
    transparent: true,
    depthTest: false,
    depthWrite: false,
    fog: false,
    toneMapped: false,
    opacity: 1,
  });

  const sprite = new THREE.Sprite(material);
  sprite.position.copy(position);
  sprite.userData = { fractalNodeId: nodeId, isFractalLabel: true };

  return {
    nodeId,
    sprite,
    material,
    texture,
    worldPos: position.clone(),
    aspect: w / h,
    isLeaf,
    isBud,
  };
}

const WORLD_UP = new THREE.Vector3(0, 1, 0);

/**
 * Shared quadratic Bezier mid-control point used by BOTH `buildCurvedTube` and
 * `computeBranchTransform` so mesh geometry, end frames, ancestor stubs, and
 * Ant Mode crawl paths match identically.
 * Blending slightly toward `targetDir` prevents tip-tangent overshoot while
 * keeping a smooth, natural outward-and-upward botanical arc.
 */
function computeMidControlPoint(
  startPos: THREE.Vector3,
  startTangent: THREE.Vector3,
  targetDir: THREE.Vector3,
  segLength: number,
  isLeafTwig: boolean,
  isSideAttached = false,
): THREE.Vector3 {
  // Side-attached branches (asymmetric minor branches & spiral shoots) turn IMMEDIATELY outward
  // through the parent's bark wall so they NEVER climb vertically up into the next child branch!
  const blend = isSideAttached ? (isLeafTwig ? 0.86 : 0.90) : isLeafTwig ? 0.24 : 0.30;
  const midDir = startTangent.clone().lerp(targetDir, blend).normalize();
  return startPos.clone().addScaledVector(midDir, segLength * (isSideAttached ? 0.42 : isLeafTwig ? 0.50 : 0.48));
}

function buildCurvedTube(
  startFrame: BranchFrame,
  targetDir: THREE.Vector3,
  segLength: number,
  bodyRadius: number,
  endRadius: number,
  isRootBase: boolean,
  isLeafTwig: boolean,
  insetAlongParent: number,
  radialSegments = RADIAL_SEGMENTS,
  curveSteps = CURVE_STEPS,
  domeRingsOverride?: number,
  isSideAttached = false,
): {
  geometry: THREE.BufferGeometry;
  endFrame: BranchFrame;
  midPos: THREE.Vector3;
  curveParams: CurveSampleParams;
} {
  // Tuck smaller side branches & leaf twigs slightly inside the parent's rounded bark knot
  const p0 = startFrame.pos.clone().addScaledVector(startFrame.tangent, -insetAlongParent);
  const p1 = computeMidControlPoint(
    startFrame.pos,
    startFrame.tangent,
    targetDir,
    segLength,
    isLeafTwig,
    isSideAttached,
  );
  const p2 = startFrame.pos.clone().addScaledVector(targetDir, segLength);

  const midPos = new THREE.Vector3()
    .addScaledVector(p0, 0.25)
    .addScaledVector(p1, 0.5)
    .addScaledVector(p2, 0.25);

  const stride = radialSegments + 1;
  const ringCount = curveSteps + 1;
  const positions: number[] = [];
  const normals: number[] = [];
  const uvs: number[] = [];
  const indices: number[] = [];

  const curTan = startFrame.tangent.clone();
  const curU = startFrame.uAxis.clone();
  const curV = startFrame.vAxis.clone();
  const prevPos = p0.clone();
  let curVCoord = startFrame.vCoord;

  const tmpPos = new THREE.Vector3();
  const tmpTan = new THREE.Vector3();
  const tmpQuat = new THREE.Quaternion();
  const tmpNorm = new THREE.Vector3();
  const tmpVert = new THREE.Vector3();
  const d0 = new THREE.Vector3().subVectors(p1, p0);
  const d1 = new THREE.Vector3().subVectors(p2, p1);

  for (let step = 0; step < ringCount; step++) {
    const t = step / curveSteps;
    const omt = 1 - t;

    tmpPos
      .set(0, 0, 0)
      .addScaledVector(p0, omt * omt)
      .addScaledVector(p1, 2 * omt * t)
      .addScaledVector(p2, t * t);

    tmpTan
      .set(0, 0, 0)
      .addScaledVector(d0, 2 * omt)
      .addScaledVector(d1, 2 * t);
    if (tmpTan.lengthSq() < 1e-8) {
      tmpTan.copy(curTan);
    } else {
      tmpTan.normalize();
    }

    // Smooth collar at base (t = 0..0.28) flowing into a graceful continuous taper to `endRadius`
    const collarBlend = THREE.MathUtils.smoothstep(t, 0, 0.28);
    const collared = THREE.MathUtils.lerp(startFrame.radius, bodyRadius, collarBlend);
    let r = THREE.MathUtils.lerp(collared, endRadius, t);

    if (isRootBase && t < 0.35) {
      const flare = 1 - t / 0.35;
      r *= 1 + 0.28 * flare * flare;
    }
    r = Math.max(0.015, r);

    if (step === 0 && isSideAttached) {
      // Align Ring 0 directly to the outward departure tangent `d0` so side-attached shoots
      // emerge as smooth, round cylinders instead of pinching flat against the parent bark!
      tmpQuat.setFromUnitVectors(curTan, tmpTan);
      curU.applyQuaternion(tmpQuat);
      curU.addScaledVector(tmpTan, -curU.dot(tmpTan)).normalize();
      curV.crossVectors(tmpTan, curU).normalize();
      curTan.copy(tmpTan);
    } else if (step > 0) {
      const arcStep = tmpPos.distanceTo(prevPos);
      curVCoord += arcStep / Math.max(0.001, r * 3.8);

      tmpQuat.setFromUnitVectors(curTan, tmpTan);
      curU.applyQuaternion(tmpQuat);
      curU.addScaledVector(tmpTan, -curU.dot(tmpTan)).normalize();
      curV.crossVectors(tmpTan, curU).normalize();
      curTan.copy(tmpTan);
    }
    prevPos.copy(tmpPos);

    for (let i = 0; i <= radialSegments; i++) {
      const theta = (i / radialSegments) * Math.PI * 2;
      tmpNorm
        .set(0, 0, 0)
        .addScaledVector(curU, Math.cos(theta))
        .addScaledVector(curV, Math.sin(theta))
        .normalize();

      tmpVert.copy(tmpPos).addScaledVector(tmpNorm, r);
      positions.push(tmpVert.x, tmpVert.y, tmpVert.z);
      normals.push(tmpNorm.x, tmpNorm.y, tmpNorm.z);
      uvs.push((i / radialSegments) * U_REPEATS, curVCoord);
    }
  }

  for (let step = 0; step < curveSteps; step++) {
    const row0 = step * stride;
    const row1 = (step + 1) * stride;
    for (let i = 0; i < radialSegments; i++) {
      const a = row0 + i;
      const b = row0 + i + 1;
      const c = row1 + i + 1;
      const d = row1 + i;
      indices.push(a, b, c, a, c, d);
    }
  }

  // Smooth rounded hemispherical bark dome at the end of EVERY branch (no hollow pipes or flat shelves!)
  const domeRings = domeRingsOverride ?? (isLeafTwig ? 1 : 2);
  let prevRow = curveSteps * stride;
  const tmpRadDir = new THREE.Vector3();
  const domeCenter = new THREE.Vector3();
  for (let dr = 1; dr <= domeRings; dr++) {
    const phi = (dr / domeRings) * (Math.PI * 0.5);
    const cosPhi = Math.cos(phi);
    const sinPhi = Math.sin(phi);
    const ringR = cosPhi * endRadius;
    const axial = sinPhi * endRadius * (isLeafTwig ? 1.15 : 0.78);
    domeCenter.copy(p2).addScaledVector(curTan, axial);
    const domeV = curVCoord + (axial / Math.max(0.001, endRadius * 3.8));
    const curRow = positions.length / 3;

    for (let i = 0; i <= radialSegments; i++) {
      const theta = (i / radialSegments) * Math.PI * 2;
      tmpRadDir
        .set(0, 0, 0)
        .addScaledVector(curU, Math.cos(theta))
        .addScaledVector(curV, Math.sin(theta));
      tmpNorm
        .copy(tmpRadDir)
        .multiplyScalar(cosPhi)
        .addScaledVector(curTan, sinPhi)
        .normalize();
      tmpVert.copy(domeCenter).addScaledVector(tmpRadDir, ringR);
      positions.push(tmpVert.x, tmpVert.y, tmpVert.z);
      normals.push(tmpNorm.x, tmpNorm.y, tmpNorm.z);
      uvs.push((i / radialSegments) * U_REPEATS, domeV);
    }

    for (let i = 0; i < radialSegments; i++) {
      const a = prevRow + i;
      const b = prevRow + i + 1;
      const c = curRow + i + 1;
      const d = curRow + i;
      indices.push(a, b, c, a, c, d);
    }
    prevRow = curRow;
  }

  const geometry = new THREE.BufferGeometry();
  geometry.setAttribute('position', new THREE.Float32BufferAttribute(positions, 3));
  geometry.setAttribute('normal', new THREE.Float32BufferAttribute(normals, 3));
  geometry.setAttribute('uv', new THREE.Float32BufferAttribute(uvs, 2));
  geometry.setIndex(indices);

  const curveParams: CurveSampleParams = {
    p0: p0.clone(),
    p1: p1.clone(),
    p2: p2.clone(),
    startTangent: startFrame.tangent.clone(),
    startU: startFrame.uAxis.clone(),
    startRadius: startFrame.radius,
    bodyRadius,
    endRadius,
    isRootBase,
  };

  return {
    geometry,
    midPos,
    curveParams,
    endFrame: {
      pos: p2.clone(),
      tangent: curTan.clone(),
      uAxis: curU.clone(),
      vAxis: curV.clone(),
      radius: endRadius,
      vCoord: curVCoord,
    },
  };
}

/**
 * Infinite 3D Fractal Zoom Tree Engine.
 * Dynamically blooms buds as the camera approaches and performs seamless
 * translate+scale floating-origin rebasing so you can zoom 20+ taxonomic
 * ranks deep with crisp geometry and zero floating-point jitter.
 */
export interface FractalPerformanceProfile {
  maxLodBranches: number;
  foliageCastShadow: boolean;
}

export class FractalTreeEngine {
  public readonly group = new THREE.Group();
  public readonly pickables: THREE.Object3D[] = [];

  private readonly active = new Map<number, ActiveBranch>();
  private readonly spiralLayoutCache = new Map<
    number,
    {
      isSpiral: boolean;
      ordered: number[];
      attachTById: Map<number, number>;
      azimuthById: Map<number, number>;
    }
  >();
  private readonly ancestorStubs = new THREE.Group();
  private readonly ancestorLodMeshes = new Map<
    number,
    {
      mesh: THREE.Mesh;
      baseMaterial: THREE.MeshStandardMaterial;
      ancestorDist: number;
      startPos: THREE.Vector3;
      midPos: THREE.Vector3;
      endPos: THREE.Vector3;
      radius: number;
      isSiblingLod: boolean;
    }
  >();
  private readonly tintedBarkPool = new Map<string, THREE.MeshStandardMaterial>();
  private readonly lodBarkMatPool = new Map<string, THREE.MeshStandardMaterial>();
  private readonly rebaseStack: RebaseRecord[] = [];
  private readonly phylogenomicsOverlay: PhylogenomicsOverlay;
  private readonly spanishMoss: SpanishMossSystem;

  // Shared GPU-instanced foliage & decorative frontier twig systems (3 draw calls total!)
  private readonly windTimeUniform = { value: 0 };
  private readonly puffInstancedMaterial: THREE.MeshStandardMaterial;
  private readonly sprayInstancedMaterial: THREE.MeshStandardMaterial;
  private readonly lodCanopyInstancedMaterial: THREE.MeshStandardMaterial;
  private puffInstancedMesh: THREE.InstancedMesh;
  private sprayInstancedMesh: THREE.InstancedMesh;
  private frontierTwigInstancedMesh: THREE.InstancedMesh;
  private lodCanopyInstancedMesh: THREE.InstancedMesh;
  private puffInstanceNodeIds: number[] = [];
  private sprayInstanceNodeIds: number[] = [];
  private foliageInstancesDirty = true;
  private maxLodBranches = 100;
  private foliageCastShadow = false;

  // Performance dirty flags & caches
  private shadowsDirty = true;
  private labelVersion = 1;
  private lastLabelCamPos = new THREE.Vector3(Infinity, Infinity, Infinity);
  private lastLabelCamQuat = new THREE.Quaternion(0, 0, 0, 0);
  private lastLabelFov = -1;
  private lastLabelViewW = -1;
  private lastLabelViewH = -1;
  private lastLabelMode: LabelMode | null = null;
  private lastLabelPriorityKey = '';
  private lastLabelVersion = -1;
  private lastLodScanTime = -1;
  private readonly lastLodCamPos = new THREE.Vector3(Infinity, Infinity, Infinity);
  private readonly instDummyScale = new THREE.Vector3();
  private readonly instDummyMat = new THREE.Matrix4();

  private focusRootId = 0;
  private focusRootFrame: BranchFrame;
  private zoomScale = 1.0;

  private seed: number;
  private lengthMode: LengthMode;
  private colorMode: ColorMode;
  private showFoliage: boolean;
  private highlightSubtree = true;
  private displayDepth = DEFAULT_DISPLAY_DEPTH;

  private selectedId: number | null = null;
  private hoveredId: number | null = null;
  private previewPathId: number | null = null;
  private activeMrca: FractalMrcaResult | null = null;
  /** Optional geological time slice in Ma (hides branches younger than timeCutMa). */
  private timeCutMa: number | null = null;
  /** Optional 3D Metazooa guess highlights (guessed branches + closest shared MRCA). */
  private guessHighlightIds: Set<number> = new Set();
  private guessClosestMrcaId: number | null = null;
  private guessInspectedId: number | null = null;

  // Cooldown & asymmetric directional hysteresis prevent rebase ping-ponging & branch LOD flickering
  private rebaseCooldown = 0;
  private noRebaseUpUntil = 0;
  private lastRebasedUpChildId: number | null = null;
  private noRebaseBackIntoChildUntil = 0;
  private readonly lastRebaseCheckCamPos = new THREE.Vector3(Infinity, Infinity, Infinity);
  private syncRebaseCamPos = true;
  private readonly lodCooldownUntil = new Map<number, number>();
  private lastElapsed = 0;
  /** Active branch the ant is currently crawling on (protected from LOD collapse & starvation). */
  private antActiveBranchId: number | null = null;

  // Animated dive-to-species state
  private diveQueue: number[] | null = null;
  private diveTargetId: number | null = null;
  private diveStepTimer = 0;

  // Animated Species Hunt victory zoom-out to full-tree low-detail overview
  private zoomOutActive = false;
  private zoomOutTargetId: number | null = null;
  private zoomOutStepTimer = 0;
  private zoomOutOnComplete: (() => void) | null = null;
  private victoryPathTargetId: number | null = null;

  // Reusable math temporaries
  private readonly tmpProj = new THREE.Vector3();
  private readonly tmpRayDelta = new THREE.Vector3();

  constructor(
    public readonly data: FractalTreeData,
    private readonly materials: FractalHighlightMaterials,
    seed: number,
    lengthMode: LengthMode,
    colorMode: ColorMode,
    showFoliage: boolean,
    private readonly callbacks: FractalEngineCallbacks,
    perfProfile?: Partial<FractalPerformanceProfile>,
  ) {
    this.seed = seed;
    this.lengthMode = lengthMode;
    this.colorMode = colorMode;
    this.showFoliage = showFoliage;
    if (perfProfile?.maxLodBranches !== undefined) {
      this.maxLodBranches = perfProfile.maxLodBranches;
    }
    if (perfProfile?.foliageCastShadow !== undefined) {
      this.foliageCastShadow = perfProfile.foliageCastShadow;
    }
    this.group.name = `FractalTree(${data.title})`;

    const isViralBudTree = this.data.unitLabel === 'viruses';

    if (isViralBudTree) {
      // Standalone Virosphere trees wear sculpted closed botanical winter buds (NO green oak leaves!)
      this.puffInstancedMaterial = new THREE.MeshStandardMaterial({
        color: 0xffffff,
        roughness: 0.66,
        metalness: 0.08,
      });
      this.sprayInstancedMaterial = new THREE.MeshStandardMaterial({
        color: 0xffffff,
        roughness: 0.66,
        metalness: 0.08,
      });
      this.lodCanopyInstancedMaterial = new THREE.MeshStandardMaterial({
        color: 0xffffff,
        fog: false,
        roughness: 0.76,
        metalness: 0.06,
      });
    } else {
      this.puffInstancedMaterial = new THREE.MeshStandardMaterial({
        map: getLeafClusterTexture(),
        alphaTest: 0.30,
        side: THREE.DoubleSide,
        roughness: 0.72,
        metalness: 0.0,
      });
      attachLeafWindShader(this.puffInstancedMaterial, this.windTimeUniform, 1.25, 0.06, {
        sunlitShading: true,
      });

      this.sprayInstancedMaterial = new THREE.MeshStandardMaterial({
        map: getLeafClusterTexture(),
        alphaTest: 0.34,
        side: THREE.DoubleSide,
        roughness: 0.68,
        metalness: 0.0,
      });
      attachLeafWindShader(this.sprayInstancedMaterial, this.windTimeUniform, 1.55, 0.08, {
        sunlitShading: true,
      });

      this.lodCanopyInstancedMaterial = new THREE.MeshStandardMaterial({
        map: getLeafClusterTexture(),
        fog: false,
        alphaTest: 0.28,
        side: THREE.DoubleSide,
        roughness: 0.82,
        metalness: 0.0,
      });
      attachLeafWindShader(this.lodCanopyInstancedMaterial, this.windTimeUniform, 0.9, 0.03, {
        sunlitShading: true,
      });
    }

    this.puffInstancedMesh = this.createInstancedMeshPool(
      isViralBudTree ? getViralBudGeometry() : getCanopyPuffGeometry(),
      this.puffInstancedMaterial,
      2048,
      { isBud: true, getInstanceNodeId: (idx: number) => this.puffInstanceNodeIds[idx] },
      this.foliageCastShadow,
      true,
    );
    this.sprayInstancedMesh = this.createInstancedMeshPool(
      isViralBudTree ? getViralBudGeometry() : getSpeciesSprayGeometry(),
      this.sprayInstancedMaterial,
      1024,
      { isSpeciesLeaf: true, getInstanceNodeId: (idx: number) => this.sprayInstanceNodeIds[idx] },
      this.foliageCastShadow,
      true,
    );
    this.frontierTwigInstancedMesh = this.createInstancedMeshPool(
      getFrontierTwigGeometry(),
      this.materials.baseBark,
      512,
      { isFrontierTwig: true },
      false,
      true,
    );
    this.lodCanopyInstancedMesh = this.createInstancedMeshPool(
      isViralBudTree ? getViralBudGeometry() : getLodCanopyPuffGeometry(),
      this.lodCanopyInstancedMaterial,
      512,
      { isLodCanopy: true },
      false,
      false,
    );

    this.phylogenomicsOverlay = new PhylogenomicsOverlay(data, this.windTimeUniform, this.materials.baseBark);
    this.spanishMoss = new SpanishMossSystem(this.group, this.windTimeUniform);
    this.ancestorStubs.add(this.lodCanopyInstancedMesh);
    this.group.add(this.ancestorStubs);
    this.group.add(this.frontierTwigInstancedMesh);
    this.group.add(this.puffInstancedMesh);
    this.group.add(this.sprayInstancedMesh);
    this.group.add(this.phylogenomicsOverlay.group);

    // For curated phylogenomic showcase trees (<=350 nodes), open the full tree immediately
    // so every retroviral vine, endosymbiosis arc, WGD collar, and ILS ghost filament is visible!
    if (this.data.hasPhylogenomics() && this.data.nodeCount <= 350) {
      this.displayDepth = Math.max(DEFAULT_DISPLAY_DEPTH, this.data.maxDepth + 1);
    }

    this.focusRootFrame = this.makeDefaultRootFrame();
    this.rebuildFromFocusRoot(new Set<number>(), this.displayDepth);
    this.emitStatus();
  }

  private createInstancedMeshPool(
    geometry: THREE.BufferGeometry,
    material: THREE.MeshStandardMaterial,
    capacity: number,
    userData: Record<string, unknown>,
    castShadow: boolean,
    receiveShadow: boolean,
  ): THREE.InstancedMesh {
    const mesh = new THREE.InstancedMesh(geometry, material, capacity);
    mesh.count = 0;
    mesh.castShadow = castShadow;
    mesh.receiveShadow = receiveShadow;
    mesh.userData = userData;
    // Pre-allocate instanceColor attribute so Three.js compiles USE_INSTANCING_COLOR once
    mesh.setColorAt(0, new THREE.Color(0xffffff));
    return mesh;
  }

  public setPerformanceProfile(profile: Partial<FractalPerformanceProfile>): void {
    let rebuildLod = false;
    if (profile.maxLodBranches !== undefined && profile.maxLodBranches !== this.maxLodBranches) {
      this.maxLodBranches = profile.maxLodBranches;
      rebuildLod = this.rebaseStack.length > 0;
    }
    if (
      profile.foliageCastShadow !== undefined &&
      profile.foliageCastShadow !== this.foliageCastShadow
    ) {
      this.foliageCastShadow = profile.foliageCastShadow;
      this.puffInstancedMesh.castShadow = this.foliageCastShadow;
      this.sprayInstancedMesh.castShadow = this.foliageCastShadow;
      this.shadowsDirty = true;
    }
    if (rebuildLod) {
      this.buildAncestorStubs();
      this.rebuildPickables();
      this.refreshHighlights();
      this.shadowsDirty = true;
    }
  }

  /** Returns true if shadow-casting geometry changed since last check, then clears the flag. */
  public consumeShadowsDirty(): boolean {
    if (!this.shadowsDirty) return false;
    this.shadowsDirty = false;
    return true;
  }

  private getInitialBranchBudget(): number {
    // Uncapped depth: scales smoothly with displayDepth so increasing depth opens full balanced shells
    return Math.round(Math.max(80, 75 + Math.pow(this.displayDepth, 1.55) * 6.2));
  }

  private getMaxActiveBranches(): number {
    return Math.max(BASE_MAX_ACTIVE_BRANCHES, this.getInitialBranchBudget() + 260);
  }

  public getDisplayDepth(): number {
    return this.displayDepth;
  }

  public setDisplayDepth(depth: number): void {
    const clamped = Math.max(2, Math.round(depth));
    if (this.displayDepth === clamped) return;
    this.displayDepth = clamped;
    this.rebuildFromFocusRoot(new Set<number>(), this.displayDepth);
    if (this.data.isStreaming) {
      const rootDepth = this.data.depths[this.focusRootId];
      let streamCount = 0;
      for (const rec of this.active.values()) {
        const relDepth = this.data.depths[rec.id] - rootDepth;
        if (!rec.expanded && relDepth < this.displayDepth && this.data.needsStreaming(rec.id)) {
          this.callbacks.onRequestStreamExpand?.(rec.id);
          streamCount++;
          if (streamCount >= 8) break;
        }
      }
    }
    this.emitStatus();
  }

  private forestRootFramesCache: Map<number, BranchFrame> | null = null;

  private isAtForestRoot(): boolean {
    return this.data.isForest && this.focusRootId === 0;
  }

  private isTrueTreeTrunk(nodeId: number): boolean {
    if (this.data.isForest) {
      return this.data.parents[nodeId] === 0;
    }
    return nodeId === 0;
  }

  /**
   * Computes deterministic, non-overlapping meadow ground positions & trunk radii
   * for every independent tree in a Forest / Grove dataset (children of virtual node 0).
   */
  private getForestChildFrames(): Map<number, BranchFrame> {
    if (this.forestRootFramesCache) return this.forestRootFramesCache;
    const out = new Map<number, BranchFrame>();
    const rawKids = this.data.getChildren(0);
    if (rawKids.length === 0) {
      this.forestRootFramesCache = out;
      return out;
    }

    // Sort richest independent families first so flagship oaks anchor the scenic center of the grove
    const ordered = [...rawKids].sort((a, b) => {
      const diff = this.data.leafCounts[b] - this.data.leafCounts[a];
      return diff !== 0 ? diff : a - b;
    });

    const maxLeaves = Math.max(1, this.data.leafCounts[ordered[0]]);
    const count = ordered.length;
    const isSmallGrove = count <= 6;

    interface GroveTreeSpec {
      id: number;
      radius: number;
      estCrownR: number;
      x: number;
      z: number;
    }

    const specs: GroveTreeSpec[] = ordered.map((id) => {
      const frac = Math.max(1, this.data.leafCounts[id]) / maxLeaves;
      const minR = isSmallGrove ? BASE_RADIUS * 0.62 : BASE_RADIUS * 0.44;
      const maxR = isSmallGrove ? BASE_RADIUS * 0.96 : BASE_RADIUS * 0.90;
      const radius = THREE.MathUtils.lerp(minR, maxR, Math.pow(frac, 0.24));
      // Approximate outer canopy footprint for lush, cozy non-overlapping meadow spacing
      const estCrownR = radius * (isSmallGrove ? 3.8 : 4.2);
      return { id, radius, estCrownR, x: 0, z: 0 };
    });

    if (isSmallGrove) {
      // Scenic shallow curved botanical-garden arc facing the camera (+Z)
      const gaps: number[] = [];
      let totalSpan = 0;
      for (let i = 0; i < count; i++) {
        if (i > 0) {
          const gap = (specs[i - 1].estCrownR + specs[i].estCrownR) * 1.14;
          gaps.push(gap);
          totalSpan += gap;
        }
      }
      // Interleave largest trees toward center of the arc for pleasing natural symmetry
      const arcOrder: number[] = [];
      let putRight = true;
      for (let i = 0; i < count; i++) {
        if (i === 0) arcOrder.push(0);
        else if (putRight) {
          arcOrder.push(i);
          putRight = false;
        } else {
          arcOrder.unshift(i);
          putRight = true;
        }
      }
      let cursorX = -totalSpan * 0.5;
      for (let slot = 0; slot < count; slot++) {
        const s = specs[arcOrder[slot]];
        if (slot > 0) {
          const prev = specs[arcOrder[slot - 1]];
          cursorX += (prev.estCrownR + s.estCrownR) * 1.14;
        }
        s.x = cursorX;
        // Gentle amphitheater bow back along -Z so peripheral trees frame forward toward the viewer
        s.z = -(s.x * s.x) / Math.max(260, totalSpan * 1.85);
      }
      // Re-center X cleanly around 0
      let sumX = 0;
      let sumZ = 0;
      for (const s of specs) {
        sumX += s.x;
        sumZ += s.z;
      }
      for (const s of specs) {
        s.x -= sumX / count;
        s.z -= sumZ / count;
      }
    } else {
      // Golden-angle phyllotaxis meadow forest + pairwise crown-clearance relaxation
      const baseStep = BASE_RADIUS * 5.6;
      for (let i = 0; i < count; i++) {
        const angle = i * GOLDEN_ANGLE + hashFloat(this.seed, specs[i].id, 41) * 0.18;
        const r = i === 0 ? 0 : baseStep * Math.sqrt(i + 0.55);
        specs[i].x = Math.cos(angle) * r;
        specs[i].z = Math.sin(angle) * r * 0.88;
      }
      for (let iter = 0; iter < 18; iter++) {
        let moved = false;
        for (let i = 0; i < count; i++) {
          for (let j = i + 1; j < count; j++) {
            const dx = specs[j].x - specs[i].x;
            const dz = specs[j].z - specs[i].z;
            const d = Math.hypot(dx, dz) || 0.01;
            const minDist = (specs[i].estCrownR + specs[j].estCrownR) * 1.12;
            if (d < minDist) {
              const push = (minDist - d) * 0.52;
              const nx = dx / d;
              const nz = dz / d;
              if (i === 0) {
                specs[j].x += nx * push * 1.9;
                specs[j].z += nz * push * 1.9;
              } else {
                specs[i].x -= nx * push;
                specs[i].z -= nz * push;
                specs[j].x += nx * push;
                specs[j].z += nz * push;
              }
              moved = true;
            }
          }
        }
        if (!moved) break;
      }
    }

    for (const s of specs) {
      const groundY = getTerrainCollarHeight(s.x, s.z, s.radius);
      out.set(s.id, {
        pos: new THREE.Vector3(s.x, groundY - 0.55, s.z),
        tangent: new THREE.Vector3(0, 1, 0),
        uAxis: new THREE.Vector3(1, 0, 0),
        vAxis: new THREE.Vector3(0, 0, -1),
        radius: s.radius,
        vCoord: 0,
      });
    }

    this.forestRootFramesCache = out;
    return out;
  }

  private makeDefaultRootFrame(): BranchFrame {
    return {
      pos: new THREE.Vector3(0, -0.5, 0),
      tangent: new THREE.Vector3(0, 1, 0),
      uAxis: new THREE.Vector3(1, 0, 0),
      vAxis: new THREE.Vector3(0, 0, -1),
      radius: BASE_RADIUS,
      vCoord: 0,
    };
  }

  public getFocusRootId(): number {
    return this.focusRootId;
  }

  public getZoomDepth(): number {
    return this.rebaseStack.length;
  }

  public getZoomScale(): number {
    return this.zoomScale;
  }

  /**
   * Returns the exact current world-space offset and scale of the true tree base (0, 0, 0)
   * after all active fractal rebases, so the meadow ground and root scenery stay locked
   * seamlessly underneath the trunk instead of popping out on shallow rebases.
   */
  public getRootWorldTransform(): { offset: THREE.Vector3; scale: number } {
    let cumScale = 1.0;
    const cumOffset = new THREE.Vector3(0, 0, 0);
    for (let i = this.rebaseStack.length - 1; i >= 0; i--) {
      const rec = this.rebaseStack[i];
      cumScale *= rec.scaleFactor;
      cumOffset.addScaledVector(rec.childStartInParent, -cumScale);
    }
    return { offset: cumOffset, scale: cumScale };
  }

  public isDiving(): boolean {
    return this.diveQueue !== null;
  }

  public cancelDive(): void {
    this.diveQueue = null;
    this.diveTargetId = null;
  }

  public isZoomingOut(): boolean {
    return this.zoomOutActive;
  }

  public cancelVictoryZoomOut(): void {
    this.zoomOutActive = false;
    this.zoomOutTargetId = null;
    this.zoomOutOnComplete = null;
  }

  /**
   * Smoothly zooms all the way back out through the fractal rebase stack to show
   * the entire tree shape in clean lower detail, keeping the winning root-to-species
   * lineage expanded and highlighted!
   */
  public startVictoryZoomOut(foundNodeId: number, onComplete?: () => void): void {
    this.cancelDive();
    this.zoomOutActive = true;
    this.zoomOutTargetId = foundNodeId;
    this.victoryPathTargetId = foundNodeId;
    this.zoomOutStepTimer = 0;
    this.zoomOutOnComplete = onComplete ?? null;
  }

  /**
   * Rebuilds the entire tree from root (1×) in a crisp lower-detail overview silhouette,
   * preserving the full lineage path from root to `highlightNodeId` so you can see
   * exactly where the found species sits within the whole tree!
   */
  public buildLowDetailOverview(highlightNodeId: number | null): void {
    this.cancelDive();
    this.rebaseStack.length = 0;
    this.focusRootId = 0;
    this.zoomScale = 1.0;
    this.focusRootFrame = this.makeDefaultRootFrame();

    const preserved = new Set<number>();
    if (highlightNodeId !== null) {
      for (const ancId of this.data.getAncestors(highlightNodeId)) {
        preserved.add(ancId);
      }
      this.victoryPathTargetId = highlightNodeId;
    }

    const lowDetailDepth = Math.min(this.displayDepth, 5);
    this.rebuildFromFocusRoot(preserved, lowDetailDepth, 110);
    if (highlightNodeId !== null) {
      this.selectedId = highlightNodeId;
      this.refreshHighlights();
    }
    this.emitStatus();
  }

  public setSeed(seed: number): void {
    this.seed = seed;
    this.spiralLayoutCache.clear();
    this.forestRootFramesCache = null;
    this.resetToRoot();
  }

  public setLengthMode(mode: LengthMode): void {
    if (this.lengthMode === mode) return;
    this.lengthMode = mode;
    if (this.rebaseStack.length > 0) {
      this.jumpFocusToNode(this.focusRootId);
    } else {
      const preserved = new Set<number>();
      for (const r of this.active.values()) {
        if (r.expanded) preserved.add(r.id);
      }
      this.rebuildFromFocusRoot(preserved, this.displayDepth);
      this.emitStatus();
    }
  }

  public setColorMode(mode: ColorMode): void {
    this.colorMode = mode;
    for (const b of this.active.values()) {
      b.baseMaterial = this.getBarkMaterialForNode(b.id);
      if (!this.data.isLeaf(b.id)) {
        b.tipColor.copy(this.computeCanopyPuffColor(b.id));
        if (b.fadingMaterial) {
          b.fadingMaterial.color.copy(b.tipColor);
        }
      }
    }
    this.foliageInstancesDirty = true;
    this.rebuildFoliageInstances();
    if (this.rebaseStack.length > 0) {
      this.buildAncestorStubs();
      this.rebuildPickables();
    }
    this.refreshHighlights();
  }

  public setShowFoliage(show: boolean): void {
    this.showFoliage = show;
    this.lodCanopyInstancedMesh.visible = show && this.lodCanopyInstancedMesh.count > 0;
    this.puffInstancedMesh.visible = show && this.puffInstancedMesh.count > 0;
    this.sprayInstancedMesh.visible = show && this.sprayInstancedMesh.count > 0;
    this.frontierTwigInstancedMesh.visible = show && this.frontierTwigInstancedMesh.count > 0;
    for (const b of this.active.values()) {
      if (b.fadingMesh) {
        b.fadingMesh.visible = show && b.tipOpacity > 0.02;
      }
    }
    this.rebuildPickables();
    this.shadowsDirty = true;
  }

  public setHighlightSubtree(enabled: boolean): void {
    this.highlightSubtree = enabled;
    this.refreshHighlights();
  }

  public setSelection(selectedId: number | null, mrca: FractalMrcaResult | null): void {
    this.selectedId = selectedId;
    this.activeMrca = mrca;
    this.phylogenomicsOverlay.setSelectedNodeId(selectedId);
    this.refreshHighlights();
  }

  public setPhylogenomicSettings(partial: Partial<PhylogenomicLayerSettings>): void {
    this.phylogenomicsOverlay.setSettings(partial);
  }

  public getPhylogenomicSettings(): PhylogenomicLayerSettings {
    return this.phylogenomicsOverlay.getSettings();
  }

  public setPhylogenomicSelection(sel: PhylogenomicSelection | null): void {
    this.phylogenomicsOverlay.setSelectedEvent(sel);
  }

  public setPhylogenomicHover(hov: PhylogenomicSelection | null): void {
    this.phylogenomicsOverlay.setHoveredEvent(hov);
  }

  public getPhylogenomicEventWorldFocus(
    sel: PhylogenomicSelection,
  ): { pos: THREE.Vector3; radius: number } | null {
    return this.phylogenomicsOverlay.getEventWorldFocus(sel);
  }

  public getViralCladeInfo(index: number): ViralCladeInfo | null {
    return this.phylogenomicsOverlay.getViralCladeInfo(index);
  }

  public setHover(hoveredId: number | null): void {
    if (this.hoveredId === hoveredId) return;
    this.hoveredId = hoveredId;
    this.refreshHighlights();
  }

  public setPreviewPath(previewPathId: number | null): void {
    if (this.previewPathId === previewPathId) return;
    this.previewPathId = previewPathId;
    this.refreshHighlights();
  }

  public setGuessHighlights(
    guessedIds: number[],
    closestMrcaId: number | null,
    inspectedGuessId: number | null = null,
  ): void {
    this.guessHighlightIds = new Set(guessedIds);
    this.guessClosestMrcaId = closestMrcaId;
    this.guessInspectedId = inspectedGuessId;
    this.refreshHighlights();
  }

  public getTimeCutMa(): number | null {
    return this.timeCutMa;
  }

  /**
   * Slices the 3D tree at a geological moment in time (`ma` million years ago).
   * Pass `null` or `<= 0` to restore the present-day full tree.
   */
  public setTimeCutMa(ma: number | null): { visibleBranches: number; totalBranches: number } {
    this.timeCutMa = ma !== null && ma > 0.05 ? ma : null;
    return this.applyTimeCut();
  }

  private applyTimeCut(): { visibleBranches: number; totalBranches: number } {
    const cut = this.timeCutMa;
    let visibleBranches = 0;
    const totalBranches = this.active.size;

    for (const rec of this.active.values()) {
      if (cut === null) {
        rec.mesh.visible = true;
        if (rec.growProgress >= 1) rec.mesh.scale.setScalar(1);
        if (rec.fadingMesh) {
          rec.fadingMesh.visible = this.showFoliage && rec.tipOpacity > 0.02;
        }
        visibleBranches++;
        continue;
      }

      const endAge = this.data.getAgeMa(rec.id) ?? 0;
      const pId = this.data.parents[rec.id];
      const startAge =
        pId >= 0 ? (this.data.getAgeMa(pId) ?? endAge + 12) : Math.max(endAge + 15, this.data.maxAgeMa);

      // Root trunk itself stays anchored when cut <= maxAgeMa
      if (rec.id !== 0 && startAge < cut) {
        rec.mesh.visible = false;
        if (rec.fadingMesh) rec.fadingMesh.visible = false;
        if (rec.label) rec.label.sprite.visible = false;
        continue;
      }

      rec.mesh.visible = true;
      visibleBranches++;
      if (endAge < cut && startAge > endAge + 0.01) {
        const frac = THREE.MathUtils.clamp((startAge - cut) / (startAge - endAge), 0.12, 1.0);
        rec.mesh.scale.setScalar(frac);
        if (rec.fadingMesh) rec.fadingMesh.visible = false;
      } else {
        rec.mesh.scale.setScalar(1);
        if (rec.fadingMesh) {
          rec.fadingMesh.visible = this.showFoliage && rec.tipOpacity > 0.02;
        }
      }
    }

    this.phylogenomicsOverlay.setTimeCutMa(this.timeCutMa);
    this.foliageInstancesDirty = true;
    this.rebuildFoliageInstances();
    this.labelVersion++;
    this.shadowsDirty = true;
    return { visibleBranches, totalBranches };
  }

  /**
   * Returns exact world surface pose `(pos, normal, tangent, radius)` on an active branch
   * (used by the Ghost Ant racer to replay a friend's recorded run).
   */
  public getBranchSurfacePoint(
    branchId: number,
    t: number,
    theta: number,
  ): { pos: THREE.Vector3; normal: THREE.Vector3; tangent: THREE.Vector3; radius: number } | null {
    const b = this.active.get(branchId);
    if (!b) return null;
    const s = sampleBranchCurve(b.curveParams, THREE.MathUtils.clamp(t, 0, 1));
    const normal = new THREE.Vector3()
      .addScaledVector(s.uAxis, Math.cos(theta))
      .addScaledVector(s.vAxis, Math.sin(theta))
      .normalize();
    const pos = s.pos.clone().addScaledVector(normal, s.radius + 0.05);
    return { pos, normal, tangent: s.tangent, radius: s.radius };
  }

  /**
   * Collects all currently visible foreground branches for 3D-printable STL / GLB export.
   */
  public getExportableBranches(): ExportBranchSpec[] {
    const out: ExportBranchSpec[] = [];
    for (const rec of this.active.values()) {
      if (!rec.mesh.visible) continue;
      const cp = rec.curveParams;
      out.push({
        p0: cp.p0.clone(),
        p1: cp.p1.clone(),
        p2: cp.p2.clone(),
        startTangent: cp.startTangent.clone(),
        startU: cp.startU.clone(),
        startRadius: cp.startRadius,
        bodyRadius: cp.bodyRadius,
        endRadius: cp.endRadius,
        isRootBase: cp.isRootBase,
        isLeaf: this.data.isLeaf(rec.id),
      });
    }
    return out;
  }

  public getBranchWorldCenter(nodeId: number): THREE.Vector3 | null {
    const b = this.active.get(nodeId);
    if (!b) return null;
    return b.midPos.clone();
  }

  /** Returns the visual midpoint parameter t along a branch (centered on the exposed limb outside parent bark). */
  private getVisibleMidT(nodeId: number): number {
    const parentId = this.data.parents[nodeId];
    if (parentId < 0) return 0.5;
    const layout = this.getSpiralChildLayout(parentId);
    const isSideAttached = (layout.attachTById.get(nodeId) ?? 1.0) < 0.995;
    return isSideAttached ? 0.66 : 0.5;
  }

  public getBranchWorldMid(nodeId: number): { pos: THREE.Vector3; radius: number; tangent: THREE.Vector3 } | null {
    const b = this.active.get(nodeId);
    if (b) {
      const s = sampleBranchCurve(b.curveParams, this.getVisibleMidT(nodeId));
      return {
        pos: s.pos,
        radius: s.radius,
        tangent: s.tangent,
      };
    }
    const lod = this.ancestorLodMeshes.get(nodeId);
    if (lod) {
      const tan = new THREE.Vector3().subVectors(lod.endPos, lod.startPos);
      if (tan.lengthSq() < 1e-6) tan.set(0, 1, 0);
      else tan.normalize();
      return {
        pos: lod.midPos.clone(),
        radius: lod.radius,
        tangent: tan,
      };
    }
    return null;
  }

  public getBranchWorldTip(nodeId: number): { pos: THREE.Vector3; radius: number; tangent: THREE.Vector3 } | null {
    const b = this.active.get(nodeId);
    if (b) {
      return {
        pos: b.endFrame.pos.clone(),
        radius: b.endFrame.radius,
        tangent: b.endFrame.tangent.clone(),
      };
    }
    const lod = this.ancestorLodMeshes.get(nodeId);
    if (lod) {
      const tan = new THREE.Vector3().subVectors(lod.endPos, lod.startPos);
      if (tan.lengthSq() < 1e-6) tan.set(0, 1, 0);
      else tan.normalize();
      return {
        pos: lod.endPos.clone(),
        radius: lod.radius,
        tangent: tan,
      };
    }
    return null;
  }

  public getActiveBranchCount(): number {
    return this.active.size;
  }

  public createCrawlAdapter(): CrawlTreeAdapter {
    return {
      getRootId: () => {
        if (this.isAtForestRoot()) {
          const first = this.getForestChildFrames().keys().next();
          if (!first.done) return first.value;
        }
        return this.focusRootId;
      },
      getBranch: (id: number): CrawlBranch | null => {
        const rec = this.active.get(id);
        if (!rec) return null;
        const parentId = this.data.parents[id];
        return {
          id,
          parentId: parentId >= 0 ? parentId : null,
          childIds: this.data.getChildren(id),
          name: this.data.getDisplayName(id),
          leafCount: this.data.leafCounts[id],
          isLeaf: this.data.isLeaf(id),
          arcLength: estimateCurveLength(
            rec.curveParams.p0,
            rec.curveParams.p1,
            rec.curveParams.p2,
          ),
          sampleAt: (t: number) => sampleBranchCurve(rec.curveParams, t),
        };
      },
      ensureExpanded: (id: number) => {
        this.antActiveBranchId = id;
        if (this.data.needsStreaming(id)) {
          this.callbacks.onRequestStreamExpand?.(id);
        }
        const rec = this.active.get(id);
        if (rec && !rec.expanded) {
          this.expandNode(id, true, true);
        }
      },
      ensureAntRebase: (branchId: number, antT: number) => {
        this.antActiveBranchId = branchId;
        const urgentBottomRebase =
          branchId === this.focusRootId && antT <= 0.05 && this.rebaseStack.length > 0;
        if (this.rebaseCooldown > 0 && !urgentBottomRebase) return;

        // If ant climbed down to the base of focusRoot and there's a parent, rebase up seamlessly!
        if (branchId === this.focusRootId && antT <= 0.24 && this.rebaseStack.length > 0) {
          this.rebaseUp();
          return;
        }

        // If ant has climbed into a child/grandchild of focusRoot, rebase down so scale stays crisp!
        if (branchId !== this.focusRootId && antT > 0.22) {
          let cur = branchId;
          let depthBelowFocus = 0;
          while (cur >= 0 && cur !== this.focusRootId) {
            const p = this.data.parents[cur];
            depthBelowFocus++;
            if (p === this.focusRootId) break;
            cur = p;
          }
          if (
            depthBelowFocus >= 2 &&
            cur >= 0 &&
            cur !== this.focusRootId &&
            !this.data.isLeaf(cur)
          ) {
            this.rebaseDown(cur);
          }
        }
      },
    };
  }

  public resetToRoot(): void {
    this.cancelDive();
    this.cancelVictoryZoomOut();
    this.victoryPathTargetId = null;
    this.rebaseStack.length = 0;
    this.focusRootId = 0;
    this.zoomScale = 1.0;
    this.focusRootFrame = this.makeDefaultRootFrame();
    this.rebuildFromFocusRoot(new Set<number>(), this.displayDepth);
    this.emitStatus();
  }

  /**
   * Immediately focuses a given clade as the active fractal root (used by
   * clicking the breadcrumb bar or jumping to distant ancestors).
   */
  public jumpFocusToNode(targetId: number): void {
    this.cancelDive();
    this.cancelVictoryZoomOut();
    this.victoryPathTargetId = null;
    const chain = this.data.getAncestors(targetId);

    // Replay rebase stack deterministically from root to targetId so `rebaseUp` stays seamless!
    this.rebaseStack.length = 0;
    this.focusRootId = 0;
    this.zoomScale = 1.0;
    this.focusRootFrame = this.makeDefaultRootFrame();

    for (let i = 0; i < chain.length - 1; i++) {
      const parentId = chain[i];
      const childId = chain[i + 1];
      let childStart: BranchFrame;
      if (this.data.isForest && parentId === 0) {
        const fFrame = this.getForestChildFrames().get(childId);
        childStart = fFrame ? this.cloneFrame(fFrame) : this.makeDefaultRootFrame();
      } else {
        const { endFrame, curveParams } = this.computeBranchTransform(
          parentId,
          this.focusRootFrame,
          this.isTrueTreeTrunk(parentId),
        );
        childStart = this.computeChildStartFrame(parentId, childId, endFrame, curveParams);
      }
      const scaleFactor = BASE_RADIUS / Math.max(0.001, childStart.radius);

      this.rebaseStack.push({
        parentId,
        parentFrame: this.cloneFrame(this.focusRootFrame),
        childStartInParent: childStart.pos.clone(),
        scaleFactor,
      });

      this.focusRootId = childId;
      this.zoomScale *= scaleFactor;
      this.focusRootFrame = {
        pos: new THREE.Vector3(0, 0, 0),
        tangent: childStart.tangent.clone(),
        uAxis: childStart.uAxis.clone(),
        vAxis: childStart.vAxis.clone(),
        radius: BASE_RADIUS,
        vCoord: childStart.vCoord,
      };
    }

    this.rebuildFromFocusRoot(new Set<number>(), this.displayDepth);
    this.emitStatus();
  }

  /**
   * Starts an animated fractal dive from the current focus root straight down
   * to any target species/clade in the 59,000+ species tree!
   */
  public startDiveToNode(targetId: number): void {
    this.cancelVictoryZoomOut();
    this.victoryPathTargetId = null;
    const targetAnc = this.data.getAncestors(targetId);
    const focusIdx = targetAnc.indexOf(this.focusRootId);

    if (focusIdx === -1) {
      // Target lies in another major branch: jump to their MRCA first, then dive down!
      const mrca = this.data.findMrca(this.focusRootId, targetId).mrca;
      this.jumpFocusToNode(mrca);
      const newAnc = this.data.getAncestors(targetId);
      const mrcaIdx = newAnc.indexOf(mrca);
      this.diveQueue = newAnc.slice(mrcaIdx + 1);
    } else {
      this.diveQueue = targetAnc.slice(focusIdx + 1);
    }

    this.diveTargetId = targetId;
    this.diveStepTimer = 0;

    // Ensure the first few steps along the dive path bloom immediately
    this.ensurePathExpanded(targetId, 5);
  }

  /**
   * Forces expansion along the ancestor path toward `targetId` (up to `maxSteps`
   * below focusRoot) so the dive tunnel blooms cleanly ahead of the camera.
   */
  public ensurePathExpanded(targetId: number, maxSteps = 5): void {
    const anc = this.data.getAncestors(targetId);
    const startIdx = anc.indexOf(this.focusRootId);
    if (startIdx < 0) return;

    const endIdx = Math.min(anc.length - 1, startIdx + maxSteps);
    let expandedAny = false;
    for (let i = startIdx; i < endIdx; i++) {
      const id = anc[i];
      const b = this.active.get(id);
      if (b && !b.expanded) {
        this.expandNode(id, true, true, true);
        expandedAny = true;
      }
      // If `b` is an already-expanded mega-polytomy (>36 children) and the searched child
      // was outside the initial top-36 render slice, sprout that child directly onto `b`!
      const nextId = anc[i + 1];
      if (b && b.expanded && nextId !== undefined && !this.active.has(nextId)) {
        const childStart = this.computeChildStartFrame(id, nextId, b.endFrame, b.curveParams);
        this.createActiveBranch(nextId, id, childStart, true);
        expandedAny = true;
      }
    }
    if (expandedAny) {
      this.finalizeTreeMutation();
    }
  }

  private cloneFrame(f: BranchFrame): BranchFrame {
    return {
      pos: f.pos.clone(),
      tangent: f.tangent.clone(),
      uAxis: f.uAxis.clone(),
      vAxis: f.vAxis.clone(),
      radius: f.radius,
      vCoord: f.vCoord,
    };
  }

  private getConfidenceHex(conf: number | null): string {
    if (conf === null) return '#8b7e74';
    if (conf >= 90) return '#22c55e';
    if (conf >= 75) return '#84cc16';
    if (conf >= 55) return '#f59e0b';
    return '#ef4444';
  }

  private getBarkMaterialForNode(nodeId: number): THREE.MeshStandardMaterial {
    if (this.colorMode === 'bark') return this.materials.baseBark;

    if (this.colorMode === 'moss') {
      const conf = this.data.getConfidence(nodeId);
      const { discordance } = confidenceToSpanishMossParams(conf);
      if (discordance <= 0.01) return this.materials.baseBark;
      const bucket = conf === null ? -1 : Math.round(conf / 5) * 5;
      const cacheKey = `moss:${bucket}`;
      let mat = this.tintedBarkPool.get(cacheKey);
      if (!mat) {
        mat = createSpanishMossBarkMaterial(
          this.materials.baseBark,
          discordance,
          this.windTimeUniform,
          true,
          1.0,
        );
        this.tintedBarkPool.set(cacheKey, mat);
      }
      return mat;
    }

    const hex =
      this.colorMode === 'confidence'
        ? this.getConfidenceHex(this.data.getConfidence(nodeId))
        : this.data.getColorHex(nodeId);
    const cacheKey = `${this.colorMode}:${hex}`;
    let mat = this.tintedBarkPool.get(cacheKey);
    if (!mat) {
      mat = this.materials.baseBark.clone();
      const tint = new THREE.Color(hex);
      const strength = this.colorMode === 'confidence' ? 0.82 : 0.72;
      mat.color = new THREE.Color(0xffffff).lerp(tint, strength);
      mat.emissive = tint.clone();
      mat.emissiveIntensity = this.colorMode === 'confidence' ? 0.14 : 0.08;
      this.tintedBarkPool.set(cacheKey, mat);
    }
    return mat;
  }

  private getAutumnColor(nodeId: number): THREE.Color {
    // Rich botanical autumn palette: deep maple crimson, burnt orange, harvest amber, golden ochre, warm russet brown
    const stops = [0xb82422, 0xd94814, 0xe8741c, 0xc7891e, 0x8f4920];
    const h = hashFloat(this.seed, nodeId, 83) * (stops.length - 1);
    const idx0 = Math.min(stops.length - 2, Math.floor(h));
    const frac = h - idx0;
    return new THREE.Color(stops[idx0]).lerp(new THREE.Color(stops[idx0 + 1]), frac);
  }

  private computeCanopyPuffColor(nodeId: number): THREE.Color {
    if (this.data.unitLabel === 'viruses') {
      const shade = 0.88 + hashFloat(this.seed, nodeId, 77) * 0.24;
      const extinctFrac = this.data.getExtinctFraction(nodeId);
      const livingGreen = new THREE.Color(0x5c7450).lerp(
        new THREE.Color(0x6c825a),
        hashFloat(this.seed, nodeId, 78),
      );
      const fossilBrown = new THREE.Color(0x6b503c).lerp(
        new THREE.Color(0x7c6048),
        hashFloat(this.seed, nodeId, 78),
      );
      const baseBud =
        extinctFrac > 0.001
          ? livingGreen.clone().lerp(fossilBrown, Math.pow(extinctFrac, 0.72))
          : livingGreen;
      const cladeCol = new THREE.Color(this.data.getColorHex(nodeId));
      const blend = this.colorMode === 'clade' ? 0.42 : 0.08;
      return baseBud.lerp(cladeCol, blend).multiplyScalar(shade);
    }
    const shade = 0.86 + hashFloat(this.seed, nodeId, 77) * 0.28;
    const baseForest = new THREE.Color(0x3b8a42).lerp(
      new THREE.Color(0x66ad48),
      hashFloat(this.seed, nodeId, 78),
    );
    const extinctFrac = this.data.getExtinctFraction(nodeId);
    const baseFoliage =
      extinctFrac > 0.001
        ? baseForest.clone().lerp(this.getAutumnColor(nodeId), Math.pow(extinctFrac, 0.72))
        : baseForest;

    if (this.colorMode === 'confidence') {
      const confCol = new THREE.Color(this.getConfidenceHex(this.data.getConfidence(nodeId)));
      return baseFoliage.lerp(confCol, 0.55).multiplyScalar(shade);
    }
    const cladeCol = new THREE.Color(this.data.getColorHex(nodeId));
    // Keep autumn crimson/orange/russet crisp in Natural Bark mode; blend more strongly in Clade Colors mode
    const blend = this.colorMode === 'clade' ? 0.55 : extinctFrac >= 0.5 ? 0.06 : 0.14;
    return baseFoliage.lerp(cladeCol, blend).multiplyScalar(shade);
  }

  private computeLeafSprayColor(nodeId: number): THREE.Color {
    if (this.data.unitLabel === 'viruses') {
      const shade = 0.90 + hashFloat(this.seed, nodeId, 89) * 0.22;
      const extinctFrac = this.data.getExtinctFraction(nodeId);
      const cladeCol = new THREE.Color(this.data.getColorHex(nodeId));
      if (extinctFrac >= 0.5) {
        // Eradicated / ancient endogenous viral fossils: natural muted dried-bud walnut brown (no bright reds!)
        const fossilBud = new THREE.Color(0x6a4f3b).lerp(
          new THREE.Color(0x7e624a),
          hashFloat(this.seed, nodeId, 90),
        );
        return fossilBud.lerp(cladeCol, this.colorMode === 'clade' ? 0.30 : 0.04).multiplyScalar(shade);
      }
      // Living extant viruses: muted earthy sage-olive botanical green bud!
      const livingBud = new THREE.Color(0x5a734f).lerp(
        new THREE.Color(0x6d845c),
        hashFloat(this.seed, nodeId, 90),
      );
      return livingBud.lerp(cladeCol, this.colorMode === 'clade' ? 0.35 : 0.05).multiplyScalar(shade);
    }
    const cladeCol = new THREE.Color(this.data.getColorHex(nodeId));
    const extinctFrac = this.data.getExtinctFraction(nodeId);
    if (extinctFrac >= 0.5) {
      const shade = 0.94 + hashFloat(this.seed, nodeId, 89) * 0.22;
      const autumn = this.getAutumnColor(nodeId).multiplyScalar(shade);
      const blend = this.colorMode === 'clade' ? 0.45 : 0.05;
      return autumn.lerp(cladeCol, blend);
    }
    return new THREE.Color(0x5ec048).lerp(cladeCol, this.colorMode === 'clade' ? 0.5 : 0.18);
  }

  /**
   * Ensures a temporary single-mesh transparent puff exists ONLY while an internal
   * branch is actively cross-fading during live blooming or collapsing (~0.4s).
   */
  private ensureFadingPuffMesh(rec: ActiveBranch): void {
    if (rec.fadingMesh) return;
    const mat = new THREE.MeshStandardMaterial({
      map: getLeafClusterTexture(),
      color: rec.tipColor.clone(),
      transparent: true,
      opacity: rec.tipOpacity,
      alphaTest: 0.2,
      depthWrite: rec.tipOpacity > 0.85,
      side: THREE.DoubleSide,
      roughness: 0.78,
      metalness: 0.0,
    });
    attachLeafWindShader(mat, this.windTimeUniform, 1.25, 0.06);
    const mesh = new THREE.Mesh(getCanopyPuffGeometry(), mat);
    mesh.position.copy(rec.tipPos);
    mesh.quaternion.copy(rec.tipBaseQuat);
    const partScale = 1.0 + (1.0 - rec.tipOpacity) * 0.38;
    mesh.scale.setScalar(rec.tipBaseScale * rec.growProgress * partScale);
    mesh.castShadow = false;
    mesh.receiveShadow = true;
    mesh.visible = this.showFoliage && rec.mesh.visible && rec.tipOpacity > 0.02;
    mesh.userData = { fractalNodeId: rec.id, isBud: true };
    rec.fadingMesh = mesh;
    rec.fadingMaterial = mat;
    this.group.add(mesh);
  }

  private disposeFadingPuffMesh(rec: ActiveBranch): void {
    if (rec.fadingMesh) {
      this.group.remove(rec.fadingMesh);
      rec.fadingMesh = null;
    }
    if (rec.fadingMaterial) {
      rec.fadingMaterial.dispose();
      rec.fadingMaterial = null;
    }
  }

  private ensureInstancedCapacity(
    kind: 'puff' | 'spray' | 'twig' | 'lod',
    needed: number,
  ): THREE.InstancedMesh {
    const current =
      kind === 'puff'
        ? this.puffInstancedMesh
        : kind === 'spray'
          ? this.sprayInstancedMesh
          : kind === 'twig'
            ? this.frontierTwigInstancedMesh
            : this.lodCanopyInstancedMesh;
    if (needed <= current.instanceMatrix.count) return current;

    const newCap = Math.max(needed + 256, current.instanceMatrix.count * 2);
    const parent = kind === 'lod' ? this.ancestorStubs : this.group;
    parent.remove(current);
    current.dispose();

    const replacement = this.createInstancedMeshPool(
      current.geometry,
      current.material as THREE.MeshStandardMaterial,
      newCap,
      current.userData,
      current.castShadow,
      current.receiveShadow,
    );
    parent.add(replacement);
    if (kind === 'puff') this.puffInstancedMesh = replacement;
    else if (kind === 'spray') this.sprayInstancedMesh = replacement;
    else if (kind === 'twig') this.frontierTwigInstancedMesh = replacement;
    else this.lodCanopyInstancedMesh = replacement;
    return replacement;
  }

  /**
   * Packs all steady-state foliage & decorative frontier twigs into 3 GPU InstancedMeshes:
   * 1. Multi-cloud billowing canopy crowns (4–7 overlapping natural-sized clouds per frontier clade)
   * 2. Terminal species leaf sprays
   * 3. Fine forked frontier twig lacework inside unexpanded crowns
   */
  private rebuildFoliageInstances(): void {
    this.foliageInstancesDirty = false;

    const isViralBudTree = this.data.unitLabel === 'viruses';
    const getLobeCount = (leafCount: number): number => {
      if (isViralBudTree) return 0;
      if (leafCount >= 1000) return 7;
      if (leafCount >= 60) return 6;
      if (leafCount >= 6) return 5;
      return 4;
    };

    let puffCount = 0;
    let sprayCount = 0;
    let twigCount = 0;

    for (const rec of this.active.values()) {
      if (!rec.mesh.visible) continue;
      if (this.timeCutMa !== null && rec.mesh.scale.x < 0.999) continue;
      if (this.data.isLeaf(rec.id)) {
        sprayCount++;
      } else if (!rec.fadingMesh && !rec.expanded && rec.tipOpacity >= 0.98) {
        puffCount += getLobeCount(this.data.leafCounts[rec.id]);
        twigCount++;
      }
    }

    const puffMesh = this.ensureInstancedCapacity('puff', Math.max(1, puffCount));
    const sprayMesh = this.ensureInstancedCapacity('spray', Math.max(1, sprayCount));
    const twigMesh = this.ensureInstancedCapacity('twig', Math.max(1, twigCount));

    this.puffInstanceNodeIds.length = puffCount;
    this.sprayInstanceNodeIds.length = sprayCount;

    const lobePos = new THREE.Vector3();
    const lobeQuat = new THREE.Quaternion();
    const tiltQuat = new THREE.Quaternion();
    const lobeColor = new THREE.Color();
    const radialVec = new THREE.Vector3();
    const localUp = new THREE.Vector3();
    const twigScale = new THREE.Vector3();

    let pIdx = 0;
    let sIdx = 0;
    let tIdx = 0;

    for (const rec of this.active.values()) {
      if (!rec.mesh.visible) continue;
      if (this.timeCutMa !== null && rec.mesh.scale.x < 0.999) continue;

      const isLeaf = this.data.isLeaf(rec.id);
      if (isLeaf) {
        const s = rec.tipBaseScale * rec.growProgress;
        this.instDummyScale.setScalar(s);
        this.instDummyMat.compose(rec.tipPos, rec.tipBaseQuat, this.instDummyScale);
        sprayMesh.setMatrixAt(sIdx, this.instDummyMat);
        sprayMesh.setColorAt(sIdx, rec.tipColor);
        this.sprayInstanceNodeIds[sIdx] = rec.id;
        sIdx++;
      } else if (!rec.fadingMesh && !rec.expanded && rec.tipOpacity >= 0.98) {
        if (isViralBudTree) {
          // Never place a giant bud on an unexpanded internal viral branch — show clean bare forked twigs instead!
          const ef = rec.endFrame;
          twigScale.setScalar(rec.tipBaseScale * rec.growProgress * 1.15);
          this.instDummyMat.compose(ef.pos, rec.tipBaseQuat, twigScale);
          twigMesh.setMatrixAt(tIdx, this.instDummyMat);
          twigMesh.setColorAt(tIdx, new THREE.Color(0xffffff));
          tIdx++;
          continue;
        }
        const crownS = rec.tipBaseScale * rec.growProgress * 1.55;
        const lobes = getLobeCount(this.data.leafCounts[rec.id]);
        const ef = rec.endFrame;
        const baseAz = hashFloat(this.seed, rec.id, 91) * Math.PI * 2;

        // 1. Fine forked frontier twig lacework reaching out into the billowing crown clouds
        twigScale.setScalar(crownS * 0.92);
        this.instDummyMat.compose(ef.pos, rec.tipBaseQuat, twigScale);
        twigMesh.setMatrixAt(tIdx, this.instDummyMat);
        twigMesh.setColorAt(tIdx, new THREE.Color(0xffffff));
        tIdx++;

        // 2. Multi-cloud billowing oak canopy crown (1 sunlit top dome + N-1 broad surrounding clouds)
        for (let l = 0; l < lobes; l++) {
          if (l === 0) {
            lobePos.copy(rec.tipPos).addScaledVector(ef.tangent, crownS * 0.34);
            lobeQuat.copy(rec.tipBaseQuat);
            this.instDummyScale.setScalar(crownS * 0.98);
            lobeColor.copy(rec.tipColor).multiplyScalar(1.16);
          } else {
            const ringIdx = l - 1;
            const ringTotal = Math.max(1, lobes - 1);
            const az = baseAz + (ringIdx / ringTotal) * Math.PI * 2 + (hashFloat(this.seed, rec.id, 100 + l) - 0.5) * 0.45;
            radialVec
              .set(0, 0, 0)
              .addScaledVector(ef.uAxis, Math.cos(az))
              .addScaledVector(ef.vAxis, Math.sin(az));
            const outDist = crownS * (0.58 + hashFloat(this.seed, rec.id, 110 + l) * 0.34);
            const alongDist = crownS * (-0.12 + hashFloat(this.seed, rec.id, 120 + l) * 0.44);
            lobePos
              .copy(rec.tipPos)
              .addScaledVector(radialVec, outDist)
              .addScaledVector(ef.tangent, alongDist);

            localUp
              .copy(ef.tangent)
              .addScaledVector(radialVec, 0.45)
              .addScaledVector(WORLD_UP, 0.28)
              .normalize();
            lobeQuat.setFromUnitVectors(WORLD_UP, localUp);
            tiltQuat.setFromAxisAngle(WORLD_UP, az * 1.7);
            lobeQuat.multiply(tiltQuat);

            const lScale = crownS * (0.76 + hashFloat(this.seed, rec.id, 130 + l) * 0.28);
            this.instDummyScale.setScalar(lScale);
            const shadeMul = 0.82 + hashFloat(this.seed, rec.id, 140 + l) * 0.30;
            lobeColor.copy(rec.tipColor).multiplyScalar(shadeMul);
          }

          this.instDummyMat.compose(lobePos, lobeQuat, this.instDummyScale);
          puffMesh.setMatrixAt(pIdx, this.instDummyMat);
          puffMesh.setColorAt(pIdx, lobeColor);
          this.puffInstanceNodeIds[pIdx] = rec.id;
          pIdx++;
        }
      }
    }

    puffMesh.count = pIdx;
    puffMesh.visible = this.showFoliage && pIdx > 0;
    if (pIdx > 0) {
      puffMesh.instanceMatrix.needsUpdate = true;
      if (puffMesh.instanceColor) puffMesh.instanceColor.needsUpdate = true;
      puffMesh.boundingBox = null;
      puffMesh.computeBoundingSphere();
    }

    sprayMesh.count = sIdx;
    sprayMesh.visible = this.showFoliage && sIdx > 0;
    if (sIdx > 0) {
      sprayMesh.instanceMatrix.needsUpdate = true;
      if (sprayMesh.instanceColor) sprayMesh.instanceColor.needsUpdate = true;
      sprayMesh.boundingBox = null;
      sprayMesh.computeBoundingSphere();
    }

    twigMesh.count = tIdx;
    twigMesh.visible = this.showFoliage && tIdx > 0;
    if (tIdx > 0) {
      twigMesh.instanceMatrix.needsUpdate = true;
      if (twigMesh.instanceColor) twigMesh.instanceColor.needsUpdate = true;
      twigMesh.boundingBox = null;
      twigMesh.computeBoundingSphere();
    }

    // Rebuild 3D hanging Spanish Moss curtains draped from branch undersides when in Spanish Moss mode
    if (this.colorMode === 'moss' && this.data.hasConfidences()) {
      const specs: SpanishMossBranchSpec[] = [];
      for (const rec of this.active.values()) {
        if (!rec.mesh.visible) continue;
        if (this.timeCutMa !== null && rec.mesh.scale.x < 0.999) continue;
        specs.push({
          id: rec.id,
          curveParams: rec.curveParams,
          confidence: this.data.getConfidence(rec.id),
          visible: rec.mesh.visible,
          growProgress: rec.growProgress,
          isLeaf: this.data.isLeaf(rec.id),
        });
      }
      this.spanishMoss.rebuild(true, specs, this.seed);
    } else {
      this.spanishMoss.rebuild(false, [], this.seed);
    }
  }

  /**
   * Computes organic oak-canopy 3D target directions for all siblings of `parentId`
   * (preserving the sweeping curved canopy around `startFrame.tangent` with gentle
   * phototropism) followed by a targeted 3D pairwise spherical repulsion pass so
   * no two siblings ever collapse into the same direction after upward clamping.
   */
  /**
   * Computes deterministic branch attachment parameters along a parent limb:
   * - Balanced 2–4 way forks attach cleanly at the tip (`attachT = 1.0`).
   * - Asymmetric 2–4 way forks (where one sibling is >=2.6× richer than another, e.g.
   *   Vertebrata -> Gnathostomata + Cyclostomata) anchor the smaller minor branch(es) cleanly
   *   on the parent's own upper bark shoulder (`attachT = 0.84, 0.74, 0.64`) strictly below the
   *   dominant continuation limb so the small branch is NEVER consumed by the big branch!
   * - Dense polytomies (>=5 direct children) use the Botanical Spiral Shoot: top 2 richest clades
   *   crown the tip and remaining siblings spiral down the upper bark at the 137.5° golden angle.
   */
  private getSpiralChildLayout(
    parentId: number,
  ): {
    isSpiral: boolean;
    ordered: number[];
    attachTById: Map<number, number>;
    azimuthById: Map<number, number>;
  } {
    const cached = this.spiralLayoutCache.get(parentId);
    if (cached) return cached;

    const rawSibs = this.data.getChildren(parentId);
    const count = rawSibs.length;
    const isSpiral = count >= 5;
    const ordered = isSpiral
      ? [...rawSibs].sort((a, b) => {
          const diff = this.data.leafCounts[b] - this.data.leafCounts[a];
          return diff !== 0 ? diff : a - b;
        })
      : rawSibs;

    const attachTById = new Map<number, number>();
    const azimuthById = new Map<number, number>();
    const depth = this.data.depths[parentId] + 1;
    const goldenTwist = depth * 2.3999632;
    const azOffset = hashFloat(this.seed, parentId, 20) * Math.PI * 2 + goldenTwist;
    const sector = count > 0 ? (Math.PI * 2) / count : Math.PI * 2;
    const renderCount = Math.min(count, MAX_3D_CHILDREN_PER_NODE);
    // Keep spiral side shoots in [0.36, 0.78] so the lower 36% of every spiral limb stays clean bare bough,
    // clearing its parent and neighboring sister limbs before fanning out!
    const span = isSpiral ? THREE.MathUtils.clamp(0.24 + (renderCount - 4) * 0.02, 0.28, 0.42) : 0;

    // Only keep child #2 at the shoot tip (attachT = 1.0) if it is genuinely co-dominant with child #1
    // AND neither tip sibling carries a dense spiral of side shoots (>=5 children) whose shoots would
    // intercept the sister branch across the V-fork!
    const top0Leaves = count > 0 ? Math.max(1, this.data.leafCounts[ordered[0]]) : 1;
    const top1Leaves = count > 1 ? Math.max(1, this.data.leafCounts[ordered[1]]) : 0;
    const top0Kids = count > 0 ? this.data.getChildCount(ordered[0]) : 0;
    const top1Kids = count > 1 ? this.data.getChildCount(ordered[1]) : 0;
    const heavyTipSpiralConflict = top0Kids >= 5 || top1Kids >= 5;
    const spiralCrownCount = isSpiral
      ? !heavyTipSpiralConflict && top1Leaves >= top0Leaves * 0.38
        ? 2
        : 1
      : 0;
    const spiralTotal = Math.max(1, renderCount - spiralCrownCount);

    // Detect strongly asymmetric 2–4 way splits AND 2–4 way forks where multiple tip siblings carry
    // dense spiral shoots (>=5 children) — stagger secondary heavy-spiral limbs onto the parent's
    // upper shoulder so their lower spiral shoots NEVER intercept the dominant continuation trunk!
    let maxLeaves = 1;
    let dominantId = ordered[0] ?? -1;
    let tipSpiralCount = 0;
    if (!isSpiral && count >= 2) {
      for (const sid of ordered) {
        const lc = Math.max(1, this.data.leafCounts[sid]);
        if (lc > maxLeaves || (lc === maxLeaves && sid < dominantId)) {
          maxLeaves = lc;
          dominantId = sid;
        }
      }
      for (const sid of ordered) {
        const lc = Math.max(1, this.data.leafCounts[sid]);
        if (lc >= maxLeaves * 0.38 && this.data.getChildCount(sid) >= 5) {
          tipSpiralCount++;
        }
      }
    }
    const staggerHeavyForkSpirals = !isSpiral && tipSpiralCount >= 2;
    let minorIdx = 0;

    for (let i = 0; i < count; i++) {
      const sid = ordered[i];
      if (isSpiral) {
        const jitter = (hashFloat(this.seed, sid, 23) - 0.5) * 0.2;
        azimuthById.set(sid, azOffset + i * GOLDEN_ANGLE + jitter);
        if (i < spiralCrownCount) {
          attachTById.set(sid, 1.0);
        } else {
          const spiralIdx = (i - spiralCrownCount) % spiralTotal;
          attachTById.set(sid, 0.78 - ((spiralIdx + 0.5) / spiralTotal) * span);
        }
      } else {
        const jitter = (hashFloat(this.seed, sid, 23) - 0.5) * sector * 0.18;
        azimuthById.set(sid, azOffset + i * sector + jitter);
        const myLeaves = Math.max(1, this.data.leafCounts[sid]);
        const isAsymmetricMinor = count >= 2 && myLeaves < maxLeaves * 0.38;
        const isStaggeredHeavySpiral =
          staggerHeavyForkSpirals && sid !== dominantId && this.data.getChildCount(sid) >= 5;
        if (isAsymmetricMinor || isStaggeredHeavySpiral) {
          // Anchor on the parent's own upper shoulder strictly below the dominant sibling's base
          attachTById.set(sid, Math.max(0.52, 0.74 - minorIdx * 0.12));
          minorIdx++;
        } else {
          attachTById.set(sid, 1.0);
        }
      }
    }

    const result = { isSpiral, ordered, attachTById, azimuthById };
    this.spiralLayoutCache.set(parentId, result);
    return result;
  }

  private computeSiblingTargetDirs(
    parentId: number,
    startFrame: BranchFrame,
  ): Map<number, THREE.Vector3> {
    const layout = this.getSpiralChildLayout(parentId);
    const siblings = layout.ordered;
    const out = new Map<number, THREE.Vector3>();
    const count = siblings.length;
    if (count === 0) return out;

    const parentDepth = this.data.depths[parentId];
    const depth = parentDepth + 1;
    const parentLeaves = Math.max(1, this.data.leafCounts[parentId]);

    if (count === 1) {
      const childId = siblings[0];
      const isLeaf = this.data.isLeaf(childId);
      const az = hashFloat(this.seed, childId, 21) * Math.PI * 2;
      const spreadAngle = THREE.MathUtils.degToRad(12 + hashFloat(this.seed, childId, 22) * 14);
      const radial = new THREE.Vector3()
        .addScaledVector(startFrame.uAxis, Math.cos(az))
        .addScaledVector(startFrame.vAxis, Math.sin(az));
      const spreadDir = new THREE.Vector3()
        .addScaledVector(startFrame.tangent, Math.cos(spreadAngle))
        .addScaledVector(radial, Math.sin(spreadAngle))
        .normalize();
      const liftFloor = isLeaf ? 0.10 : 0.34;
      const dir =
        spreadDir.y < liftFloor
          ? spreadDir
              .clone()
              .lerp(WORLD_UP, 0.16 + THREE.MathUtils.clamp((liftFloor - spreadDir.y) / 0.85, 0, 1) * 0.42)
              .normalize()
          : spreadDir.clone().lerp(WORLD_UP, 0.04).normalize();
      const hardMinY = isLeaf ? -0.02 : 0.24;
      if (dir.y < hardMinY) {
        const horizLen = Math.hypot(dir.x, dir.z);
        const targetHoriz = Math.sqrt(Math.max(0.0001, 1 - hardMinY * hardMinY));
        if (horizLen > 1e-4) {
          dir.x = (dir.x / horizLen) * targetHoriz;
          dir.z = (dir.z / horizLen) * targetHoriz;
        }
        dir.y = hardMinY;
        dir.normalize();
      }
      out.set(childId, dir);
      return out;
    }

    // Golden-angle depth twist ensures sequential splits fan organically in 3D
    const goldenTwist = depth * 2.3999632;
    const azOffset = hashFloat(this.seed, parentId, 20) * Math.PI * 2 + goldenTwist;

    const dirs: THREE.Vector3[] = new Array(count);
    const minYs: number[] = new Array(count);
    const attachTs: number[] = new Array(count);

    for (let i = 0; i < count; i++) {
      const sid = siblings[i];
      const isLeaf = this.data.isLeaf(sid);
      const myLeaves = Math.max(1, this.data.leafCounts[sid]);
      const share = myLeaves / parentLeaves;
      const isLowerTrunk = depth <= 2 && share > 0.78;
      attachTs[i] = layout.attachTById.get(sid) ?? 1.0;

      const azimuth = layout.azimuthById.get(sid) ?? azOffset;

      const isSideAttached = attachTs[i] < 0.995;
      let spreadAngle: number;
      if (layout.isSpiral) {
        if (!isSideAttached) {
          // Crown continuation limb(s) rise cleanly from the shoot tip
          const crownBase = isLeaf ? 34 : share > 0.72 ? 16 : 28;
          spreadAngle = THREE.MathUtils.degToRad(crownBase + hashFloat(this.seed, sid, 24) * 12);
        } else {
          // Spiral side shoots depart boldly outward (68° -> 84°) directly through the parent's own bark
          // so they stay 100% clear of the continuation trunk above!
          const frac = THREE.MathUtils.clamp((0.78 - attachTs[i]) / 0.52, 0, 1);
          const baseDeg = 68 + frac * 14 + hashFloat(this.seed, sid, 24) * 6;
          spreadAngle = THREE.MathUtils.degToRad(baseDeg);
        }
      } else if (isSideAttached) {
        // Asymmetric minor branch emerging from the parent's upper shoulder departs cleanly outward
        // (66°–78°) so it clears the parent bark well below the dominant trunk!
        const baseDeg = isLeaf ? 64 : 66;
        spreadAngle = THREE.MathUtils.degToRad(baseDeg + hashFloat(this.seed, sid, 24) * 12);
      } else {
        // Natural broad oak-tree crown spread around startFrame.tangent:
        const baseSpread = isLeaf
          ? 38
          : isLowerTrunk
            ? 7
            : share > 0.80
              ? 20
              : share > 0.20
                ? 44
                : 48;
        const spreadVar = isLowerTrunk ? 6 : 15;
        spreadAngle = THREE.MathUtils.degToRad(
          baseSpread + hashFloat(this.seed, sid, 24) * spreadVar,
        );
      }

      const radial = new THREE.Vector3()
        .addScaledVector(startFrame.uAxis, Math.cos(azimuth))
        .addScaledVector(startFrame.vAxis, Math.sin(azimuth));

      const spreadDir = new THREE.Vector3()
        .addScaledVector(startFrame.tangent, Math.cos(spreadAngle))
        .addScaledVector(radial, Math.sin(spreadAngle))
        .normalize();

      // Gentle phototropism lifting limbs into a rounded upward oak canopy
      // (keep side-attached shoots free to depart cleanly outward without getting pushed back up into the trunk above!)
      const liftFloor = isSideAttached ? 0.04 : isLeaf ? 0.10 : 0.34;
      const dir =
        spreadDir.y < liftFloor
          ? spreadDir
              .clone()
              .lerp(WORLD_UP, 0.16 + THREE.MathUtils.clamp((liftFloor - spreadDir.y) / 0.85, 0, 1) * 0.42)
              .normalize()
          : isSideAttached
            ? spreadDir.clone()
            : spreadDir.clone().lerp(WORLD_UP, 0.04).normalize();

      const hardMinY = isSideAttached ? -0.10 : isLeaf ? -0.02 : 0.24;
      minYs[i] = hardMinY;
      if (dir.y < hardMinY) {
        const horizLen = Math.hypot(dir.x, dir.z);
        const targetHoriz = Math.sqrt(Math.max(0.0001, 1 - hardMinY * hardMinY));
        if (horizLen > 1e-4) {
          dir.x = (dir.x / horizLen) * targetHoriz;
          dir.z = (dir.z / horizLen) * targetHoriz;
        }
        dir.y = hardMinY;
        dir.normalize();
      }
      if (isSideAttached) {
        // Prevent upward phototropism / hardMinY clamping from pushing underside side shoots
        // back parallel into a tilted thick parent trunk (e.g., Saurischia)!
        // Always enforce >= 64° departure from startFrame.tangent so shoots clear the bark cleanly.
        const maxTanDot = Math.cos(THREE.MathUtils.degToRad(64));
        const tanDot = dir.dot(startFrame.tangent);
        if (tanDot > maxTanDot) {
          const perp = dir.clone().addScaledVector(startFrame.tangent, -tanDot);
          if (perp.lengthSq() < 1e-5) {
            perp
              .copy(startFrame.uAxis)
              .multiplyScalar(Math.cos(azimuth))
              .addScaledVector(startFrame.vAxis, Math.sin(azimuth));
          }
          perp.normalize();
          const targetSin = Math.sqrt(1 - maxTanDot * maxTanDot);
          dir
            .copy(startFrame.tangent)
            .multiplyScalar(maxTanDot)
            .addScaledVector(perp, targetSin)
            .normalize();
        }
      }
      dirs[i] = dir;
    }

    // Targeted 3D pairwise spherical repulsion:
    // - On 2–4 way forks, prevents phototropism/clamping from pushing siblings together.
    // - On Botanical Spiral Shoots, only repels siblings at similar attachment heights!
    const allLeaves = siblings.every((id) => this.data.isLeaf(id));
    const minAngleDeg = allLeaves
      ? count === 2
        ? 34
        : 26
      : count === 2
        ? 44
        : count === 3
          ? 36
          : 30;
    const minAngleRad = THREE.MathUtils.degToRad(minAngleDeg);
    const maxCos = Math.cos(minAngleRad);

    const diff = new THREE.Vector3();
    const pushI = new THREE.Vector3();
    const pushJ = new THREE.Vector3();

    const repulseIters = layout.isSpiral && count > 24 ? 0 : 8;
    for (let iter = 0; iter < repulseIters; iter++) {
      let anyTooClose = false;
      for (let i = 0; i < count; i++) {
        for (let j = i + 1; j < count; j++) {
          if (Math.abs(attachTs[i] - attachTs[j]) > 0.14) continue;
          const di = dirs[i];
          const dj = dirs[j];
          const dot = THREE.MathUtils.clamp(di.dot(dj), -1, 1);
          if (dot <= maxCos) continue;
          anyTooClose = true;

          const curAngle = Math.acos(dot);
          const halfDeficit = (minAngleRad - curAngle) * 0.55;

          diff.subVectors(di, dj);
          if (diff.lengthSq() < 1e-6) {
            const fallbackAz = azOffset + (i * 1.7 + j * 2.9);
            diff
              .copy(startFrame.uAxis)
              .multiplyScalar(Math.cos(fallbackAz))
              .addScaledVector(startFrame.vAxis, Math.sin(fallbackAz));
          }

          pushI.copy(diff).addScaledVector(di, -diff.dot(di));
          if (pushI.lengthSq() > 1e-8) {
            pushI.normalize();
            di.addScaledVector(pushI, Math.sin(halfDeficit)).normalize();
          }

          pushJ.copy(diff).negate().addScaledVector(dj, diff.dot(dj));
          if (pushJ.lengthSq() > 1e-8) {
            pushJ.normalize();
            dj.addScaledVector(pushJ, Math.sin(halfDeficit)).normalize();
          }

          for (const idx of [i, j]) {
            const d = dirs[idx];
            const hMin = minYs[idx];
            if (d.y < hMin) {
              const horizLen = Math.hypot(d.x, d.z);
              const targetHoriz = Math.sqrt(Math.max(0.0001, 1 - hMin * hMin));
              if (horizLen > 1e-4) {
                d.x = (d.x / horizLen) * targetHoriz;
                d.z = (d.z / horizLen) * targetHoriz;
              }
              d.y = hMin;
              d.normalize();
            }
          }
        }
      }
      if (!anyTooClose) break;
    }

    for (let i = 0; i < count; i++) {
      out.set(siblings[i], dirs[i]);
    }
    return out;
  }

  /**
   * Computes deterministic local curve target direction, length, and end radius
   * strictly linear in `startFrame.radius` — guaranteeing exact fractal scale
   * invariance across translate+scale rebasing!
   */
  private computeBranchTransform(
    nodeId: number,
    startFrame: BranchFrame,
    isTrueRoot: boolean,
  ): {
    targetDir: THREE.Vector3;
    segLength: number;
    bodyRadius: number;
    endRadius: number;
    insetAlongParent: number;
    endFrame: BranchFrame;
    curveParams: CurveSampleParams;
    isSideAttached: boolean;
  } {
    const isLeaf = this.data.isLeaf(nodeId);
    const parentId = this.data.parents[nodeId];
    const parentLayout = !isTrueRoot && parentId >= 0 ? this.getSpiralChildLayout(parentId) : null;
    const isSideAttached = (parentLayout?.attachTById.get(nodeId) ?? 1.0) < 0.995;

    // If this branch is narrower than its parent (side branch or slender species twig),
    // tuck its collared base smoothly inside the parent's bark.
    // Side-attached branches already have their base ring seated inside the parent cylinder at attachT,
    // so keep insetAlongParent = 0 to prevent dragging the base ring outside curved parent bark.
    let insetAlongParent = 0;
    if (!isSideAttached && !isTrueRoot && parentId >= 0) {
      const parentLeaves = Math.max(1, this.data.leafCounts[parentId]);
      const myLeaves = Math.max(1, this.data.leafCounts[nodeId]);
      const share = myLeaves / parentLeaves;
      if (isLeaf || share < 0.72) {
        insetAlongParent = startFrame.radius * (isLeaf ? 0.45 : 0.22);
      }
    }

    // Progressive botanical taper: sturdy lower trunk tapering gracefully through
    // sweeping primary boughs into slender pre-leaf limbs so the crown never looks like a fat log!
    const myLeaves = Math.max(1, this.data.leafCounts[nodeId]);
    const isSmallPhylogenomic = this.data.isPhylogenomic && this.data.nodeCount <= 350;
    let internalTaper = isSmallPhylogenomic ? 0.90 : 0.80;
    if (!isLeaf) {
      const children = this.data.getChildren(nodeId);
      const allChildrenAreLeaves = children.length > 0 && children.every((c) => this.data.isLeaf(c));
      if (allChildrenAreLeaves) {
        internalTaper = isSmallPhylogenomic ? 0.72 : 0.54;
      } else if (myLeaves <= 10) {
        internalTaper = isSmallPhylogenomic ? 0.82 : 0.62;
      } else if (myLeaves <= 40) {
        internalTaper = isSmallPhylogenomic ? 0.87 : 0.70;
      } else if (myLeaves <= 200) {
        internalTaper = isSmallPhylogenomic ? 0.89 : 0.76;
      }
    }

    const bodyRadius = isLeaf
      ? startFrame.radius * (isSideAttached ? 0.82 : 0.72)
      : startFrame.radius * THREE.MathUtils.lerp(0.94, 0.82, 1 - (internalTaper - 0.54) / 0.26);

    const depth = this.data.depths[nodeId];
    const parentLeaves = parentId >= 0 ? Math.max(1, this.data.leafCounts[parentId]) : myLeaves;
    const share = myLeaves / parentLeaves;
    const isLowerTrunk = !isTrueRoot && depth <= 2 && share > 0.78;

    // Realistic oak-tree slenderness ratios (strictly intrinsic to nodeId -> 100% fractal scale-invariant!):
    // - Base & lower trunk: sturdy and compact (2.3–2.7× radius) so the canopy starts ~1/3 up the tree
    // - Spreading crown boughs: long and graceful (4.4–5.8× radius) fanning wide across a broad dome
    // - Terminal species twigs: slender delicate shoots (6.0–7.6× radius)
    let lenRatio = isTrueRoot
      ? 2.7
      : isLeaf
        ? 6.0 + hashFloat(this.seed, nodeId, 11) * 1.6
        : isLowerTrunk
          ? 2.3 + hashFloat(this.seed, nodeId, 11) * 0.45
          : 4.4 + hashFloat(this.seed, nodeId, 11) * 1.35;

    // Evolutionary Branch Length mode: stretch/compress branches by real geological time (Ma)
    // while keeping segLength strictly linear in startFrame.radius for exact fractal scale invariance!
    if (this.lengthMode === 'branchLength' && !isTrueRoot) {
      const branchMa = this.data.getBranchMa(nodeId);
      if (branchMa !== null && branchMa > 0) {
        const rel = THREE.MathUtils.clamp(branchMa / this.data.medianBranchMa, 0.45, 4.0);
        lenRatio *= Math.pow(rel, 0.22);
      }
    }

    // Gentle, scale-invariant shoot elongation on dense polytomies (>=6 children)
    // so spiral side-shoots have crisp vertical breathing room along the upper bark
    const childCount = this.data.getChildCount(nodeId);
    if (!isLeaf && !isTrueRoot && childCount >= 6) {
      lenRatio *= 1 + Math.min(0.7, Math.log2(childCount / 4) * 0.26);
    }

    let targetDir: THREE.Vector3;
    if (isTrueRoot) {
      // Proud, sturdy upright oak trunk with a subtle natural lean
      const lean = THREE.MathUtils.degToRad(1.0 + hashFloat(this.seed, nodeId, 12) * 2.8);
      const az = hashFloat(this.seed, nodeId, 13) * Math.PI * 2;
      targetDir = new THREE.Vector3(
        Math.sin(lean) * Math.cos(az),
        Math.cos(lean),
        Math.sin(lean) * Math.sin(az),
      ).normalize();
    } else if (parentId >= 0) {
      const siblingDirs = this.computeSiblingTargetDirs(parentId, startFrame);
      targetDir = siblingDirs.get(nodeId) ?? startFrame.tangent.clone();
    } else {
      targetDir = startFrame.tangent.clone();
    }

    // Side-attached branches root dead-center on the parent's spine (`s.pos`) for a 100% watertight
    // weld from every angle. Add the exact radial distance needed to exit the parent's bark wall
    // (scaled by true parent radius / child radius, NOT just child radius!) so slender shoots off
    // thick trunks (like Saurischia) expose a full, clear wooden branch outside the bark!
    if (isSideAttached && parentId >= 0) {
      const attachRatio = this.getSideAttachRadiusRatio(parentId, nodeId);
      const parentOverChild = 1.0 / Math.max(0.2, attachRatio);
      const cosDepart = THREE.MathUtils.clamp(targetDir.dot(startFrame.tangent), -0.95, 0.95);
      const sinDepart = Math.max(0.65, Math.sqrt(Math.max(0, 1 - cosDepart * cosDepart)));
      lenRatio += (parentOverChild / sinDepart) * 1.2;
    }

    const segLength = startFrame.radius * lenRatio;

    // Terminal species twigs taper gracefully down to delicate slender shoots
    const endRadius = isLeaf
      ? startFrame.radius * 0.18
      : startFrame.radius * internalTaper;

    const p0 = startFrame.pos.clone().addScaledVector(startFrame.tangent, -insetAlongParent);
    const p1 = computeMidControlPoint(
      startFrame.pos,
      startFrame.tangent,
      targetDir,
      segLength,
      isLeaf,
      isSideAttached,
    );
    const p2 = startFrame.pos.clone().addScaledVector(targetDir, segLength);
    const endTan = new THREE.Vector3().subVectors(p2, p1);
    if (endTan.lengthSq() < 1e-8) endTan.copy(startFrame.tangent);
    else endTan.normalize();

    const q = new THREE.Quaternion().setFromUnitVectors(startFrame.tangent, endTan);
    const endU = startFrame.uAxis.clone().applyQuaternion(q);
    endU.addScaledVector(endTan, -endU.dot(endTan)).normalize();
    const endV = new THREE.Vector3().crossVectors(endTan, endU).normalize();

    const endFrame: BranchFrame = {
      pos: p2,
      tangent: endTan,
      uAxis: endU,
      vAxis: endV,
      radius: endRadius,
      vCoord: startFrame.vCoord + p0.distanceTo(p2) / Math.max(0.001, bodyRadius * 3.6),
    };

    const curveParams: CurveSampleParams = {
      p0: p0.clone(),
      p1: p1.clone(),
      p2: p2.clone(),
      startTangent: startFrame.tangent.clone(),
      startU: startFrame.uAxis.clone(),
      startRadius: startFrame.radius,
      bodyRadius,
      endRadius,
      isRootBase: isTrueRoot,
    };

    return { targetDir, segLength, bodyRadius, endRadius, insetAlongParent, endFrame, curveParams, isSideAttached };
  }

  /**
   * Computes child starting frame:
   * - Balanced 2–4 way splits attach cleanly at `parentEndFrame.pos`.
   * - Asymmetric minor branches & Botanical Spiral Shoots (`attachT < 0.995`) attach cleanly
   *   onto `parentCurveParams` at `attachT` and offset outward toward the parent's bark shoulder
   *   so smaller sister clades NEVER get consumed by a much larger sibling trunk!
   *   (100% linear in parent radius -> exact fractal scale invariance across rebases!)
   */
  private getSideAttachRadiusRatio(parentId: number, childId: number): number {
    const isLeaf = this.data.isLeaf(childId);
    const parentLeaves = Math.max(1, this.data.leafCounts[parentId]);
    const childLeaves = Math.max(1, this.data.leafCounts[childId]);
    const sibCount = Math.max(1, this.data.getChildCount(parentId));
    const share = childLeaves / parentLeaves;
    const isSpiral = sibCount >= 5;

    if (isSpiral) {
      const crowdCap = share >= 0.28 ? 0.74 : Math.sqrt(1.8 / sibCount);
      return isLeaf
        ? THREE.MathUtils.clamp(Math.pow(1 / parentLeaves, 0.2) * Math.min(1, crowdCap), 0.34, 0.64)
        : THREE.MathUtils.clamp(Math.min(Math.pow(share, 0.24), crowdCap), 0.36, 0.74);
    }
    return isLeaf
      ? THREE.MathUtils.clamp(Math.pow(1 / parentLeaves, 0.2), 0.38, 0.68)
      : THREE.MathUtils.clamp(Math.pow(share, 0.24), 0.44, 0.76);
  }

  private computeChildStartFrame(
    parentId: number,
    childId: number,
    parentEndFrame: BranchFrame,
    parentCurveParams?: CurveSampleParams,
  ): BranchFrame {
    const isLeaf = this.data.isLeaf(childId);
    const parentLeaves = Math.max(1, this.data.leafCounts[parentId]);
    const childLeaves = Math.max(1, this.data.leafCounts[childId]);
    const sibCount = Math.max(1, this.data.getChildCount(parentId));
    const share = childLeaves / parentLeaves;

    const layout = sibCount >= 2 ? this.getSpiralChildLayout(parentId) : null;
    const attachT = layout?.attachTById.get(childId) ?? 1.0;

    if (layout && attachT < 0.995 && parentCurveParams) {
      const s = sampleBranchCurve(parentCurveParams, attachT);
      const ratio = this.getSideAttachRadiusRatio(parentId, childId);
      const childRadius = s.radius * ratio;

      // Root side-attached shoots directly on the parent's centerline `s.pos` (collarOut = 0).
      // Because childRadius <= 0.68 * s.radius, Ring 0 is 100% mathematically guaranteed to sit
      // inside the parent trunk from EVERY angle (zero floating gaps or cut-off base edges ever!).
      // Strictly linear in s.radius -> 100% fractal scale invariant across rebases.
      return {
        pos: s.pos.clone(),
        tangent: s.tangent.clone(),
        uAxis: s.uAxis.clone(),
        vAxis: s.vAxis.clone(),
        radius: childRadius,
        vCoord: parentEndFrame.vCoord * attachT,
      };
    }

    // Smooth step-down ratio (no abrupt cliff), with gentle crowd slimming only on 4+ way polytomies
    const isSmallPhylogenomic = this.data.isPhylogenomic && this.data.nodeCount <= 350;
    let ratio: number;
    if (isLeaf) {
      const crowdScale = sibCount >= 4 ? Math.min(1, Math.sqrt(3.0 / sibCount)) : 1.0;
      ratio = THREE.MathUtils.clamp(
        Math.pow(1 / parentLeaves, 0.20) * crowdScale,
        isSmallPhylogenomic ? 0.58 : 0.44,
        0.86,
      );
    } else if (sibCount >= 4 && share < 0.65) {
      const crowdCap = Math.sqrt(1.65 / sibCount);
      ratio = THREE.MathUtils.clamp(
        Math.min(Math.pow(share, 0.24), crowdCap),
        isSmallPhylogenomic ? 0.62 : 0.46,
        0.96,
      );
    } else {
      ratio = THREE.MathUtils.clamp(
        Math.pow(share, isSmallPhylogenomic ? 0.16 : 0.24),
        isSmallPhylogenomic ? 0.72 : 0.56,
        1.0,
      );
    }

    return {
      pos: parentEndFrame.pos.clone(),
      tangent: parentEndFrame.tangent.clone(),
      uAxis: parentEndFrame.uAxis.clone(),
      vAxis: parentEndFrame.vAxis.clone(),
      radius: parentEndFrame.radius * ratio,
      vCoord: parentEndFrame.vCoord,
    };
  }

  private createActiveBranch(
    nodeId: number,
    parentId: number,
    startFrame: BranchFrame,
    animateGrow: boolean,
  ): ActiveBranch {
    const isTrueRoot =
      this.data.isForest
        ? this.data.parents[nodeId] === 0 && this.rebaseStack.length <= 1
        : nodeId === 0 && this.rebaseStack.length === 0;
    const isLeaf = this.data.isLeaf(nodeId);
    const { targetDir, segLength, bodyRadius, endRadius, insetAlongParent, isSideAttached } =
      this.computeBranchTransform(nodeId, startFrame, this.isTrueTreeTrunk(nodeId));

    // Adaptive tessellation: full roundness on primary trunks, lighter rings on slender outer twigs
    const radSegs =
      isTrueRoot || startFrame.radius >= 5.0 ? 12 : !isLeaf && startFrame.radius >= 1.8 ? 9 : 7;
    const curveSteps =
      isTrueRoot || startFrame.radius >= 5.0 ? 7 : !isLeaf && startFrame.radius >= 1.8 ? 5 : 4;
    const domeRings = !isLeaf && startFrame.radius >= 1.8 ? 2 : 1;

    const { geometry, endFrame, midPos, curveParams } = buildCurvedTube(
      startFrame,
      targetDir,
      segLength,
      bodyRadius,
      endRadius,
      isTrueRoot,
      isLeaf,
      insetAlongParent,
      radSegs,
      curveSteps,
      domeRings,
      isSideAttached,
    );

    // Shift geometry origin to startFrame.pos so grow animation scales cleanly from the joint!
    geometry.translate(-startFrame.pos.x, -startFrame.pos.y, -startFrame.pos.z);

    const baseMaterial = this.getBarkMaterialForNode(nodeId);
    const mesh = new THREE.Mesh(geometry, baseMaterial);
    mesh.position.copy(startFrame.pos);
    mesh.castShadow = true;
    mesh.receiveShadow = true;
    mesh.userData = { fractalNodeId: nodeId, isBranch: true };

    const growProgress = animateGrow ? 0.05 : 1.0;
    mesh.scale.setScalar(growProgress);
    this.group.add(mesh);

    // Precompute deterministic orientation & color for GPU-instanced foliage tips.
    // Strictly proportional to branch radii & segLength (100% scale-invariant across rebases!)
    // while capping unexpanded frontier clades so thick cut-off boughs never get oversized leaf blimps!
    const isViralBudTree = this.data.unitLabel === 'viruses';
    const richnessBoost = Math.min(1.36, 1.0 + Math.log10(Math.max(1, this.data.leafCounts[nodeId])) * 0.075);
    const tipBaseScale = isViralBudTree
      ? isLeaf
        ? Math.max(startFrame.radius * 0.82, endFrame.radius * 3.9, 0.9)
        : Math.max(startFrame.radius * 0.95, endFrame.radius * 1.9, 1.4)
      : isLeaf
        ? Math.max(startFrame.radius * 2.0, endFrame.radius * 7.5, 1e-4)
        : Math.max(
            Math.min(endFrame.radius * 3.15 * richnessBoost, segLength * 0.68, startFrame.radius * 3.6),
            startFrame.radius * 1.65,
            1e-4,
          );

    const tipPos = isViralBudTree
      ? endFrame.pos.clone().addScaledVector(endFrame.tangent, -endFrame.radius * 1.65)
      : endFrame.pos
          .clone()
          .addScaledVector(endFrame.tangent, -tipBaseScale * (isLeaf ? 0.12 : 0.14));
    const tipBaseQuat = new THREE.Quaternion().setFromUnitVectors(WORLD_UP, endFrame.tangent);
    const twistAngle = hashFloat(this.seed, nodeId, 88) * Math.PI * 2;
    const twistQuat = new THREE.Quaternion().setFromAxisAngle(WORLD_UP, twistAngle);
    tipBaseQuat.multiply(twistQuat);

    const tipColor = isLeaf
      ? this.computeLeafSprayColor(nodeId)
      : this.computeCanopyPuffColor(nodeId);

    const labelMeta = this.buildLabelMetaForNode(nodeId, endFrame, midPos, curveParams, isLeaf, !isLeaf);

    const rec: ActiveBranch = {
      id: nodeId,
      parentId,
      mesh,
      geometry,
      baseMaterial,
      startFrame: this.cloneFrame(startFrame),
      endFrame,
      midPos,
      curveParams,
      expanded: false,
      growProgress,
      tipPos,
      tipBaseQuat,
      tipBaseScale,
      tipColor,
      tipOpacity: 1.0,
      fadingMesh: null,
      fadingMaterial: null,
      labelMeta,
      label: null,
    };

    this.active.set(nodeId, rec);
    return rec;
  }

  private buildLabelMetaForNode(
    nodeId: number,
    endFrame: BranchFrame,
    midPos: THREE.Vector3,
    curveParams: CurveSampleParams,
    isLeaf: boolean,
    isBud: boolean,
  ): FractalLabelMeta | null {
    const rawName = this.data.names[nodeId];
    const displayName = rawName || (isBud ? this.data.getDisplayName(nodeId) : '');
    if (!displayName) return null;

    const count = this.data.leafCounts[nodeId];
    const subtext = !isLeaf && count > 1 ? formatCompactCount(count) : null;

    let labelPos: THREE.Vector3;
    if (!isLeaf && !isBud) {
      // Expanded internal branch: anchor directly on THIS segment's visible midpoint (never past the fork onto a child!)
      const midSample = sampleBranchCurve(curveParams, this.getVisibleMidT(nodeId));
      labelPos = midSample.pos
        .clone()
        .add(new THREE.Vector3(0, Math.max(0.35, midSample.radius * 1.15), 0));
    } else if (isBud) {
      // Unexpanded frontier bud: sit cleanly on top of its leafy crown tip
      const budOffset = endFrame.radius * 1.25 + 0.5;
      labelPos = endFrame.pos
        .clone()
        .addScaledVector(endFrame.tangent, budOffset)
        .add(new THREE.Vector3(0, endFrame.radius * 0.55, 0));
    } else {
      // Terminal species/genus leaf: sit just past the leaf spray tip (clamped so it never drifts onto neighbors)
      const segApprox = midPos.distanceTo(endFrame.pos) * 2;
      const leafOffset = Math.min(
        Math.max(segApprox * 0.48, 1.4),
        Math.max(endFrame.radius * 7.5, 2.2),
      );
      labelPos = endFrame.pos
        .clone()
        .addScaledVector(endFrame.tangent, leafOffset)
        .add(new THREE.Vector3(0, endFrame.radius * 0.5, 0));
    }

    // Fast aspect-ratio estimate for overlap decluttering before allocating a CanvasTexture
    const approxChars = displayName.length + (subtext ? subtext.length * 0.72 + 0.8 : 0);
    const approxAspect = THREE.MathUtils.clamp(approxChars * 0.33 + 0.9, 1.5, 14.0);

    return {
      nodeId,
      text: displayName,
      subtext,
      accentHex: this.data.getColorHex(nodeId),
      worldPos: labelPos,
      approxAspect,
      isLeaf,
      isBud,
    };
  }

  private disposeBranchLabel(rec: ActiveBranch): void {
    if (rec.label) {
      this.group.remove(rec.label.sprite);
      rec.label.texture.dispose();
      rec.label.material.dispose();
      rec.label = null;
    }
  }

  private resolvePhylogenomicAnchor(nodeId: number, preferTip = false): PhylogenomicAnchor | null {
    const activeRec = this.active.get(nodeId);
    if (activeRec) {
      if (preferTip) {
        return {
          pos: activeRec.endFrame.pos.clone(),
          radius: Math.max(activeRec.endFrame.radius, activeRec.startFrame.radius * 0.45),
          tangent: activeRec.endFrame.tangent.clone(),
          isActive: true,
          isExact: true,
        };
      }
      const s = sampleBranchCurve(activeRec.curveParams, this.getVisibleMidT(nodeId));
      return {
        pos: s.pos,
        radius: s.radius,
        tangent: s.tangent,
        isActive: true,
        isExact: true,
      };
    }

    const lod = this.ancestorLodMeshes.get(nodeId);
    if (lod) {
      const tan = new THREE.Vector3().subVectors(lod.endPos, lod.startPos);
      if (tan.lengthSq() < 1e-6) tan.set(0, 1, 0);
      else tan.normalize();
      return {
        pos: (preferTip ? lod.endPos : lod.midPos).clone(),
        radius: lod.radius,
        tangent: tan,
        isActive: false,
        isExact: true,
      };
    }

    // If this node is currently collapsed inside an unexpanded frontier bud, anchor to its nearest active ancestor tip
    let cur = this.data.parents[nodeId];
    while (cur >= 0) {
      const anc = this.active.get(cur);
      if (anc) {
        return {
          pos: anc.endFrame.pos.clone(),
          radius: anc.endFrame.radius,
          tangent: anc.endFrame.tangent.clone(),
          isActive: true,
          isExact: false,
        };
      }
      cur = this.data.parents[cur];
    }
    return null;
  }

  private rebuildPhylogenomicsOverlay(): void {
    if (!this.data.hasPhylogenomics()) return;
    const rootTf = this.getRootWorldTransform();
    const treeBounds = new THREE.Box3();
    for (const b of this.active.values()) {
      treeBounds.expandByPoint(b.startFrame.pos);
      treeBounds.expandByPoint(b.endFrame.pos);
    }
    this.phylogenomicsOverlay.rebuild(
      (nodeId, preferTip) => this.resolvePhylogenomicAnchor(nodeId, preferTip),
      (nodeId) => this.active.get(nodeId)?.mesh.visible ?? true,
      {
        rootOffset: rootTf.offset,
        rootScale: rootTf.scale,
        treeBounds,
      },
    );
  }

  private finalizeTreeMutation(): void {
    this.foliageInstancesDirty = true;
    this.rebuildFoliageInstances();
    this.rebuildPhylogenomicsOverlay();
    this.rebuildPickables();
    this.refreshHighlights();
    if (this.timeCutMa !== null) {
      this.applyTimeCut();
    }
    this.labelVersion++;
    this.shadowsDirty = true;
  }

  /**
   * Collapses the farthest non-protected expanded branches to free room under
   * `MAX_ACTIVE_BRANCHES`, so high-priority branches (like where the ant is
   * standing or where the user is zooming/diving) are never starved by siblings.
   */
  private evictDistantBranches(
    needed: number,
    protectedIds: Set<number>,
    refPos: THREE.Vector3,
  ): void {
    let guard = 0;
    const maxBranches = this.getMaxActiveBranches();
    while (this.active.size + needed > maxBranches && guard < 40) {
      guard++;
      let victimId: number | null = null;
      let victimScore = -1;

      for (const rec of this.active.values()) {
        if (!rec.expanded || rec.id === this.focusRootId || protectedIds.has(rec.id)) continue;
        // Prefer collapsing expanded subtrees that are farthest from the priority focus
        const dist = rec.endFrame.pos.distanceTo(refPos);
        const depthBonus = this.data.depths[rec.id] * 6;
        const score = dist + depthBonus;
        if (score > victimScore) {
          victimScore = score;
          victimId = rec.id;
        }
      }

      if (victimId === null) break;
      this.collapseNode(victimId);
    }
  }

  /**
   * Called after new children have been streamed into `this.data` for `nodeId`.
   * Smoothly sprouts the newly arrived child branches (both for unexpanded buds
   * and for partially stitched search ancestors).
   */
  public notifyNodeStreamed(nodeId: number): void {
    this.spiralLayoutCache.delete(nodeId);
    const rec = this.active.get(nodeId);
    if (!rec) return;
    const children = this.data.getChildren(nodeId);
    if (children.length === 0) return;

    if (!rec.expanded) {
      this.expandNode(nodeId, true, true);
      return;
    }

    // Node was already partially expanded (e.g. from search stitching); add any missing siblings
    // (capped gracefully for mega-polytomies while keeping richest clades first)
    const maxBranches = this.getMaxActiveBranches();
    const orderedKids = this.getSpiralChildLayout(nodeId).ordered;
    const renderKids = orderedKids.slice(0, MAX_3D_CHILDREN_PER_NODE);
    let added = false;
    for (const childId of renderKids) {
      if (this.active.has(childId)) continue;
      if (this.active.size >= maxBranches) break;
      const childStart = this.computeChildStartFrame(nodeId, childId, rec.endFrame, rec.curveParams);
      this.createActiveBranch(childId, nodeId, childStart, true);
      added = true;
    }
    if (added) {
      this.finalizeTreeMutation();
    }
  }

  private expandNode(
    nodeId: number,
    animateGrow: boolean,
    force = false,
    deferFinalize = false,
  ): void {
    const rec = this.active.get(nodeId);
    if (!rec || rec.expanded) return;

    if (this.data.needsStreaming(nodeId)) {
      this.callbacks.onRequestStreamExpand?.(nodeId);
    }

    const allChildren = this.data.getChildren(nodeId);
    if (allChildren.length === 0) return;

    // On mega-polytomies (>36 unresolved direct children), render the 36 richest direct clades
    // plus any child on an active dive/ant/victory lineage so 3D geometry & budget stay crisp
    let children = allChildren;
    if (allChildren.length > MAX_3D_CHILDREN_PER_NODE) {
      const ordered = this.getSpiralChildLayout(nodeId).ordered;
      const picked = ordered.slice(0, MAX_3D_CHILDREN_PER_NODE);
      const pickedSet = new Set<number>(picked);
      const mustInclude: number[] = [];
      for (const special of [this.diveTargetId, this.victoryPathTargetId, this.antActiveBranchId, this.selectedId]) {
        if (special === null) continue;
        for (const anc of this.data.getAncestors(special)) {
          if (this.data.parents[anc] === nodeId && !pickedSet.has(anc)) {
            pickedSet.add(anc);
            mustInclude.push(anc);
          }
        }
      }
      children = [...picked, ...mustInclude];
    }

    if (this.active.size + children.length > this.getMaxActiveBranches()) {
      if (!force) return;
      const protectedIds = new Set<number>(this.data.getAncestors(nodeId));
      protectedIds.add(this.focusRootId);
      if (this.antActiveBranchId !== null) {
        for (const a of this.data.getAncestors(this.antActiveBranchId)) protectedIds.add(a);
      }
      this.evictDistantBranches(children.length, protectedIds, rec.endFrame.pos);
    }

    rec.expanded = true;
    // When expanding without animation (initial build / rebase), hide puff immediately;
    // when blooming live, create a temporary cross-fade mesh so it dissolves smoothly!
    if (!animateGrow) {
      rec.tipOpacity = 0.0;
      this.disposeFadingPuffMesh(rec);
    } else if (this.showFoliage && rec.tipOpacity > 0.02) {
      this.ensureFadingPuffMesh(rec);
    }

    // Refresh label metadata to non-bud style (anchored on this branch's midpoint, not past the fork)
    this.disposeBranchLabel(rec);
    rec.labelMeta = this.data.names[nodeId]
      ? this.buildLabelMetaForNode(nodeId, rec.endFrame, rec.midPos, rec.curveParams, false, false)
      : null;

    for (const childId of children) {
      const childStart = this.computeChildStartFrame(nodeId, childId, rec.endFrame, rec.curveParams);
      this.createActiveBranch(childId, nodeId, childStart, animateGrow);
    }

    if (animateGrow) {
      this.lodCooldownUntil.set(nodeId, this.lastElapsed + LOD_TOGGLE_COOLDOWN_SEC);
    }
    if (!deferFinalize) {
      this.finalizeTreeMutation();
    }
  }

  private collapseNode(nodeId: number): void {
    const rec = this.active.get(nodeId);
    if (!rec || !rec.expanded) return;

    const children = this.data.getChildren(nodeId);
    for (const childId of children) {
      this.removeSubtree(childId);
    }
    rec.expanded = false;
    this.lodCooldownUntil.set(nodeId, this.lastElapsed + LOD_TOGGLE_COOLDOWN_SEC);
    if (this.showFoliage && rec.tipOpacity < 0.98) {
      this.ensureFadingPuffMesh(rec);
    }

    // Restore bud label metadata (sprite materialized lazily if visible)
    this.disposeBranchLabel(rec);
    rec.labelMeta = this.buildLabelMetaForNode(nodeId, rec.endFrame, rec.midPos, rec.curveParams, false, true);

    this.finalizeTreeMutation();
  }

  private removeSubtree(nodeId: number): void {
    const rec = this.active.get(nodeId);
    if (!rec) return;

    if (rec.expanded) {
      for (const ch of this.data.getChildren(nodeId)) {
        this.removeSubtree(ch);
      }
    }

    this.group.remove(rec.mesh);
    rec.geometry.dispose();
    this.disposeFadingPuffMesh(rec);
    this.disposeBranchLabel(rec);
    this.active.delete(nodeId);
  }

  private clearAllActive(): void {
    for (const rec of this.active.values()) {
      this.group.remove(rec.mesh);
      rec.geometry.dispose();
      this.disposeFadingPuffMesh(rec);
      this.disposeBranchLabel(rec);
    }
    this.active.clear();
    this.lodCooldownUntil.clear();
    this.puffInstancedMesh.count = 0;
    this.puffInstancedMesh.visible = false;
    this.sprayInstancedMesh.count = 0;
    this.sprayInstancedMesh.visible = false;
    this.frontierTwigInstancedMesh.count = 0;
    this.frontierTwigInstancedMesh.visible = false;
    this.puffInstanceNodeIds.length = 0;
    this.sprayInstanceNodeIds.length = 0;
    this.clearAncestorStubs();
    this.labelVersion++;
    this.shadowsDirty = true;
  }

  private getLodBarkMaterialForNode(
    nodeId: number,
    depthFade: number,
  ): THREE.MeshStandardMaterial {
    // Bucket fade into 3 subtle depth tiers (0 = near, 1 = mid, 2 = far) so distant LOD
    // branches keep natural bark tones without washing out to bright white horizon fog!
    const tier = depthFade < 0.35 ? 0 : depthFade < 0.7 ? 1 : 2;
    const dim = tier === 0 ? 0.96 : tier === 1 ? 0.84 : 0.72;

    if (this.colorMode === 'moss') {
      const conf = this.data.getConfidence(nodeId);
      const { discordance } = confidenceToSpanishMossParams(conf);
      const bucket = discordance <= 0.01 ? -1 : Math.round((conf ?? 0) / 5) * 5;
      const key = `moss_${bucket}_${tier}`;
      let mat = this.lodBarkMatPool.get(key);
      if (!mat) {
        mat = createSpanishMossBarkMaterial(
          this.materials.baseBark,
          discordance,
          this.windTimeUniform,
          false,
          dim,
        );
        mat.roughness = 0.96;
        this.lodBarkMatPool.set(key, mat);
      }
      return mat;
    }

    const srcMat = this.getBarkMaterialForNode(nodeId);
    const key = `${srcMat.color.getHexString()}_${tier}`;
    let mat = this.lodBarkMatPool.get(key);
    if (!mat) {
      mat = srcMat.clone();
      mat.fog = false;
      mat.color.multiplyScalar(dim);
      mat.roughness = 0.96;
      this.lodBarkMatPool.set(key, mat);
    }
    return mat;
  }

  private clearAncestorStubs(): void {
    this.ancestorLodMeshes.clear();
    this.lodCanopyInstancedMesh.count = 0;
    this.lodCanopyInstancedMesh.visible = false;
    for (let i = this.ancestorStubs.children.length - 1; i >= 0; i--) {
      const obj = this.ancestorStubs.children[i];
      if (obj === this.lodCanopyInstancedMesh) continue;
      this.ancestorStubs.remove(obj);
      if (obj instanceof THREE.Mesh && obj.userData.ownsGeometry) {
        obj.geometry.dispose();
      }
    }
  }

  /**
   * Builds a lightweight Low-Detail (LOD) representation of the rest of the tree
   * around and behind `focusRoot` whenever zoomed/dived deep into the fractal:
   * - Full ancestor trunk chain extending back toward the base (seamless at the immediate parent)
   * - Low-poly sibling & cousin boughs branching off those ancestors (richness-prioritized)
   * - Lightweight GPU-instanced canopy foliage clouds at unexpanded LOD tips
   * Everything uses exact cumulative rebase transforms so joints align seamlessly while staying
   * well within the camera far plane and a tight polygon budget!
   */
  private buildAncestorStubs(): void {
    this.clearAncestorStubs();
    if (this.rebaseStack.length === 0) return;

    const isViralBudTree = this.data.unitLabel === 'viruses';
    const MAX_ANCESTOR_LEVELS = 14;
    const MAX_LOD_BRANCHES = isViralBudTree ? Math.max(this.maxLodBranches, 190) : this.maxLodBranches;
    const MAX_LOD_DISTANCE = 4800;
    const MAX_LOD_RADIUS = 1200;

    const lodCanopySpecs: Array<{
      pos: THREE.Vector3;
      quat: THREE.Quaternion;
      scale: number;
      color: THREE.Color;
    }> = [];

    interface LodTask {
      nodeId: number;
      parentId: number;
      startFrame: BranchFrame;
      subDepth: number;
      maxSubDepth: number;
      ancestorDist: number;
      leaves: number;
    }

    const lodQueue: LodTask[] = [];
    let builtCount = 0;

    // 1. Walk backward up `rebaseStack` from immediate parent toward tree base,
    //    accumulating exact affine map P_cur = P_i * cumScale + cumOffset.
    let cumScale = 1.0;
    const cumOffset = new THREE.Vector3(0, 0, 0);
    const stackLen = this.rebaseStack.length;

    for (let i = stackLen - 1; i >= 0 && stackLen - 1 - i < MAX_ANCESTOR_LEVELS; i--) {
      const rec = this.rebaseStack[i];
      const ancestorDist = stackLen - 1 - i; // 0 = immediate parent, 1 = grandparent, ...
      cumScale *= rec.scaleFactor;
      cumOffset.addScaledVector(rec.childStartInParent, -cumScale);

      // In Forest/Grove mode, virtual node 0 is NOT a physical ancestor trunk!
      // Instead, enqueue neighboring independent trees standing across the meadow as LOD background oaks.
      if (this.data.isForest && rec.parentId === 0) {
        const activeChildOnPath =
          i === stackLen - 1 ? this.focusRootId : this.rebaseStack[i + 1].parentId;
        const maxSubDepth = isViralBudTree ? (ancestorDist === 0 ? 4 : 3) : ancestorDist === 0 ? 2 : 1;
        for (const [sibId, fFrame] of this.getForestChildFrames()) {
          if (sibId === activeChildOnPath) continue;
          const sibPos = fFrame.pos.clone().multiplyScalar(cumScale).add(cumOffset);
          const sibRadius = fFrame.radius * cumScale;
          if (sibPos.length() > MAX_LOD_DISTANCE || sibRadius > MAX_LOD_RADIUS) continue;
          lodQueue.push({
            nodeId: sibId,
            parentId: 0,
            startFrame: {
              pos: sibPos,
              tangent: fFrame.tangent.clone(),
              uAxis: fFrame.uAxis.clone(),
              vAxis: fFrame.vAxis.clone(),
              radius: sibRadius,
              vCoord: 0,
            },
            subDepth: 0,
            maxSubDepth,
            ancestorDist,
            leaves: this.data.leafCounts[sibId],
          });
        }
        continue;
      }

      const ancRadius = rec.parentFrame.radius * cumScale;
      const ancPos = rec.parentFrame.pos.clone().multiplyScalar(cumScale).add(cumOffset);
      if (ancestorDist > 0 && (ancRadius > MAX_LOD_RADIUS || ancPos.length() > MAX_LOD_DISTANCE)) {
        break;
      }

      const ancStartFrame: BranchFrame = {
        pos: ancPos,
        tangent: rec.parentFrame.tangent.clone(),
        uAxis: rec.parentFrame.uAxis.clone(),
        vAxis: rec.parentFrame.vAxis.clone(),
        radius: ancRadius,
        vCoord: rec.parentFrame.vCoord,
      };

      const isTrueRoot = this.isTrueTreeTrunk(rec.parentId);
      const { targetDir, segLength, bodyRadius, endRadius, insetAlongParent, isSideAttached } =
        this.computeBranchTransform(rec.parentId, ancStartFrame, isTrueRoot);

      // Immediate parent uses slightly higher tessellation so the seam behind focusRoot is seamless;
      // deeper ancestors use coarse low-poly LOD tubes!
      const radSegs = ancestorDist === 0 ? 10 : 7;
      const steps = ancestorDist === 0 ? 6 : 4;
      const { geometry, endFrame, midPos, curveParams } = buildCurvedTube(
        ancStartFrame,
        targetDir,
        segLength,
        bodyRadius,
        endRadius,
        isTrueRoot,
        false,
        insetAlongParent,
        radSegs,
        steps,
        ancestorDist === 0 ? 2 : 1,
        isSideAttached,
      );

      const depthFade = Math.min(1, ancPos.length() / (MAX_LOD_DISTANCE * 0.75));
      const baseMat =
        ancestorDist === 0
          ? this.getBarkMaterialForNode(rec.parentId)
          : this.getLodBarkMaterialForNode(rec.parentId, depthFade);
      const mesh = new THREE.Mesh(geometry, baseMat);
      mesh.receiveShadow = ancestorDist === 0;
      mesh.userData = { fractalNodeId: rec.parentId, isBranch: true, ownsGeometry: true };
      this.ancestorStubs.add(mesh);
      this.ancestorLodMeshes.set(rec.parentId, {
        mesh,
        baseMaterial: baseMat,
        ancestorDist,
        startPos: ancStartFrame.pos.clone(),
        midPos,
        endPos: endFrame.pos.clone(),
        radius: ancRadius,
        isSiblingLod: false,
      });
      builtCount++;

      // Enqueue all sibling limbs branching off this ancestor (excluding the path we're diving along!)
      const activeChildOnPath =
        i === stackLen - 1 ? this.focusRootId : this.rebaseStack[i + 1].parentId;
      const maxSubDepth = ancestorDist === 0 ? 3 : ancestorDist <= 2 ? 2 : 1;

      const ancSibs = this.getSpiralChildLayout(rec.parentId).ordered.slice(0, MAX_3D_CHILDREN_PER_NODE);
      for (const sibId of ancSibs) {
        if (sibId === activeChildOnPath) continue;
        const sibStart = this.computeChildStartFrame(rec.parentId, sibId, endFrame, curveParams);
        if (sibStart.pos.length() > MAX_LOD_DISTANCE || sibStart.radius > MAX_LOD_RADIUS) continue;
        lodQueue.push({
          nodeId: sibId,
          parentId: rec.parentId,
          startFrame: sibStart,
          subDepth: 0,
          maxSubDepth,
          ancestorDist,
          leaves: this.data.leafCounts[sibId],
        });
      }
    }

    // 2. Expand nearby sibling & cousin boughs in low detail, prioritized by proximity & species richness
    while (lodQueue.length > 0 && builtCount < MAX_LOD_BRANCHES) {
      lodQueue.sort((a, b) => {
        if (a.ancestorDist !== b.ancestorDist) return a.ancestorDist - b.ancestorDist;
        if (a.subDepth !== b.subDepth) return a.subDepth - b.subDepth;
        return b.leaves - a.leaves;
      });

      const task = lodQueue.shift()!;
      if (task.startFrame.pos.length() > MAX_LOD_DISTANCE) continue;

      const isLeaf = this.data.isLeaf(task.nodeId);
      const isTaskRootTrunk = this.isTrueTreeTrunk(task.nodeId);
      const { targetDir, segLength, bodyRadius, endRadius, insetAlongParent, isSideAttached } =
        this.computeBranchTransform(task.nodeId, task.startFrame, isTaskRootTrunk);

      const { geometry, endFrame, midPos, curveParams } = buildCurvedTube(
        task.startFrame,
        targetDir,
        segLength,
        bodyRadius,
        endRadius,
        isTaskRootTrunk,
        isLeaf,
        insetAlongParent,
        6,
        3,
        1,
        isSideAttached,
      );

      const depthFade = Math.min(1, task.startFrame.pos.length() / (MAX_LOD_DISTANCE * 0.75));
      const baseMat = this.getLodBarkMaterialForNode(task.nodeId, depthFade);
      const mesh = new THREE.Mesh(geometry, baseMat);
      mesh.userData = { fractalNodeId: task.nodeId, isBranch: true, ownsGeometry: true };
      this.ancestorStubs.add(mesh);
      this.ancestorLodMeshes.set(task.nodeId, {
        mesh,
        baseMaterial: baseMat,
        ancestorDist: task.ancestorDist + 1,
        startPos: task.startFrame.pos.clone(),
        midPos,
        endPos: endFrame.pos.clone(),
        radius: task.startFrame.radius,
        isSiblingLod: true,
      });
      builtCount++;

      const children = this.getSpiralChildLayout(task.nodeId).ordered.slice(0, MAX_3D_CHILDREN_PER_NODE);
      const canExpandMore =
        !isLeaf &&
        children.length > 0 &&
        task.subDepth + 1 < task.maxSubDepth &&
        builtCount + children.length <= MAX_LOD_BRANCHES &&
        endFrame.pos.length() < MAX_LOD_DISTANCE * 0.88;

      if (canExpandMore) {
        for (const chId of children) {
          const chStart = this.computeChildStartFrame(task.nodeId, chId, endFrame, curveParams);
          lodQueue.push({
            nodeId: chId,
            parentId: task.nodeId,
            startFrame: chStart,
            subDepth: task.subDepth + 1,
            maxSubDepth: task.maxSubDepth,
            ancestorDist: task.ancestorDist,
            leaves: this.data.leafCounts[chId],
          });
        }
      } else if (endFrame.pos.length() < MAX_LOD_DISTANCE * 0.92 && endFrame.radius < 280) {
        if (isViralBudTree) {
          // On viral trees, NEVER place giant buds on internal LOD limbs — only place small buds on real terminal virus twigs!
          if (isLeaf) {
            const budScale = Math.max(task.startFrame.radius * 0.82, endFrame.radius * 3.9, 0.9);
            const basePos = endFrame.pos.clone().addScaledVector(endFrame.tangent, -endFrame.radius * 1.65);
            const quat = new THREE.Quaternion().setFromUnitVectors(WORLD_UP, endFrame.tangent);
            const az = hashFloat(this.seed, task.nodeId, 82) * Math.PI * 2;
            quat.multiply(new THREE.Quaternion().setFromAxisAngle(WORLD_UP, az));
            const col = this.computeLeafSprayColor(task.nodeId);
            lodCanopySpecs.push({
              pos: basePos,
              quat,
              scale: budScale,
              color: col.clone().multiplyScalar(0.95),
            });
          }
          continue;
        }
        // Cap terminal or unexpanded LOD boughs with a lush 2-cloud scale-invariant low-detail canopy
        const puffScale = isLeaf
          ? Math.max(task.startFrame.radius * 2.2, endFrame.radius * 8.0, 1e-4)
          : Math.max(Math.min(endFrame.radius * 3.8, segLength * 0.78), task.startFrame.radius * 1.9, 1e-4);
        const basePos = endFrame.pos.clone().addScaledVector(endFrame.tangent, -puffScale * 0.08);
        const quat = new THREE.Quaternion().setFromUnitVectors(WORLD_UP, endFrame.tangent);
        const az = hashFloat(this.seed, task.nodeId, 82) * Math.PI * 2;
        const twist = new THREE.Quaternion().setFromAxisAngle(WORLD_UP, az);
        quat.multiply(twist);
        const col = this.computeCanopyPuffColor(task.nodeId);
        lodCanopySpecs.push({
          pos: basePos,
          quat,
          scale: puffScale,
          color: col.clone().multiplyScalar(0.95),
        });
        if (!isLeaf) {
          const offsetDir = new THREE.Vector3()
            .addScaledVector(endFrame.uAxis, Math.cos(az))
            .addScaledVector(endFrame.vAxis, Math.sin(az));
          lodCanopySpecs.push({
            pos: basePos.clone().addScaledVector(offsetDir, puffScale * 0.42).addScaledVector(endFrame.tangent, puffScale * 0.16),
            quat: quat.clone(),
            scale: puffScale * 0.78,
            color: col.clone().multiplyScalar(0.84),
          });
        }
      }
    }

    if (lodCanopySpecs.length > 0) {
      const lodMesh = this.ensureInstancedCapacity('lod', lodCanopySpecs.length);
      for (let i = 0; i < lodCanopySpecs.length; i++) {
        const sp = lodCanopySpecs[i];
        this.instDummyScale.setScalar(sp.scale);
        this.instDummyMat.compose(sp.pos, sp.quat, this.instDummyScale);
        lodMesh.setMatrixAt(i, this.instDummyMat);
        lodMesh.setColorAt(i, sp.color);
      }
      lodMesh.count = lodCanopySpecs.length;
      lodMesh.visible = this.showFoliage;
      lodMesh.instanceMatrix.needsUpdate = true;
      if (lodMesh.instanceColor) lodMesh.instanceColor.needsUpdate = true;
      lodMesh.boundingBox = null;
      lodMesh.computeBoundingSphere();
    }
  }

  private rebuildFromFocusRoot(
    preservedExpanded: Set<number>,
    autoExpandDepth: number,
    budgetOverride?: number,
  ): void {
    this.clearAllActive();
    this.buildAncestorStubs();

    // Always ensure the ant's current lineage stays expanded across rebases
    const antAncestors =
      this.antActiveBranchId !== null
        ? new Set<number>(this.data.getAncestors(this.antActiveBranchId))
        : null;

    // Breadth-first (depth-balanced) expansion with richness tie-breaking so ALL lower
    // and side boughs bloom evenly alongside the main trunk instead of letting one
    // species-rich central spine monopolize the entire branch budget!
    const queue: Array<{ id: number; depth: number; leaves: number }> = [];
    let forestTreeCount = 0;

    if (this.isAtForestRoot()) {
      // Forest / Grove mode: plant every independent family as its own separate grounded tree on the meadow!
      const forestFrames = this.getForestChildFrames();
      forestTreeCount = forestFrames.size;
      for (const [treeId, frame] of forestFrames) {
        this.createActiveBranch(treeId, 0, frame, false);
        queue.push({ id: treeId, depth: 0, leaves: this.data.leafCounts[treeId] });
      }
    } else {
      const rootRec = this.createActiveBranch(
        this.focusRootId,
        this.data.parents[this.focusRootId],
        this.focusRootFrame,
        false,
      );
      queue.push({ id: rootRec.id, depth: 0, leaves: this.data.leafCounts[rootRec.id] });
    }

    const maxBranches = Math.max(this.getMaxActiveBranches(), forestTreeCount * 6 + 180);
    const initialBudget =
      budgetOverride ?? Math.max(this.getInitialBranchBudget(), forestTreeCount * 4 + 90);
    const autoBudget =
      budgetOverride !== undefined
        ? budgetOverride
        : preservedExpanded.size > 0
          ? Math.min(Math.max(260, initialBudget), maxBranches - 120)
          : initialBudget;

    while (queue.length > 0) {
      // Expand ant's lineage first, then preserved nodes, then shallowest levels evenly (richest first per level)
      queue.sort((a, b) => {
        const aa = antAncestors?.has(a.id) ? 1 : 0;
        const ab = antAncestors?.has(b.id) ? 1 : 0;
        if (aa !== ab) return ab - aa;
        const pa = preservedExpanded.has(a.id) ? 1 : 0;
        const pb = preservedExpanded.has(b.id) ? 1 : 0;
        if (pa !== pb) return pb - pa;
        if (a.depth !== b.depth) return a.depth - b.depth;
        return b.leaves - a.leaves;
      });

      const cur = queue.shift()!;
      const isAntLineage = antAncestors?.has(cur.id) ?? false;
      const isPreserved = preservedExpanded.has(cur.id);
      if (!isAntLineage && !isPreserved && cur.depth >= autoExpandDepth) continue;

      const children = this.data.getChildren(cur.id);
      if (children.length === 0) continue;
      const neededHere = Math.min(children.length, MAX_3D_CHILDREN_PER_NODE);
      const limit = isAntLineage || isPreserved ? maxBranches : autoBudget;
      if (!isAntLineage && this.active.size + neededHere > limit) continue;

      this.expandNode(cur.id, false, isAntLineage, true);
      for (const ch of children) {
        if (this.active.has(ch)) {
          queue.push({ id: ch, depth: cur.depth + 1, leaves: this.data.leafCounts[ch] });
        }
      }
    }

    this.finalizeTreeMutation();
  }

  private rebuildPickables(): void {
    this.pickables.length = 0;
    for (const p of this.phylogenomicsOverlay.pickables) {
      this.pickables.push(p);
    }
    for (const rec of this.ancestorLodMeshes.values()) {
      this.pickables.push(rec.mesh);
    }
    if (this.showFoliage) {
      if (this.puffInstancedMesh.count > 0) this.pickables.push(this.puffInstancedMesh);
      if (this.sprayInstancedMesh.count > 0) this.pickables.push(this.sprayInstancedMesh);
    }
    for (const rec of this.active.values()) {
      this.pickables.push(rec.mesh);
      if (rec.fadingMesh && rec.fadingMesh.visible) {
        this.pickables.push(rec.fadingMesh);
      }
      if (rec.label) this.pickables.push(rec.label.sprite);
    }
  }

  private refreshHighlights(): void {
    for (const rec of this.active.values()) {
      rec.mesh.material = rec.baseMaterial;
    }
    for (const rec of this.ancestorLodMeshes.values()) {
      rec.mesh.material = rec.baseMaterial;
    }

    if (this.activeMrca) {
      for (const id of this.activeMrca.sharedPath) {
        const b = this.active.get(id) ?? this.ancestorLodMeshes.get(id);
        if (b) b.mesh.material = this.materials.mrcaShared;
      }
      for (const id of this.activeMrca.pathToA) {
        const b = this.active.get(id) ?? this.ancestorLodMeshes.get(id);
        if (b) b.mesh.material = this.materials.mrcaA;
      }
      for (const id of this.activeMrca.pathToB) {
        const b = this.active.get(id) ?? this.ancestorLodMeshes.get(id);
        if (b) b.mesh.material = this.materials.mrcaB;
      }
      const mrcaB = this.active.get(this.activeMrca.mrca) ?? this.ancestorLodMeshes.get(this.activeMrca.mrca);
      if (mrcaB) mrcaB.mesh.material = this.materials.selected;
    } else if (this.selectedId !== null) {
      if (this.highlightSubtree) {
        // Highlight active descendants of selectedId
        const stack = [this.selectedId];
        while (stack.length > 0) {
          const cur = stack.pop()!;
          const b = this.active.get(cur);
          if (!b) continue;
          b.mesh.material = this.materials.subtree;
          if (b.expanded) {
            for (const ch of this.data.getChildren(cur)) stack.push(ch);
          }
        }
      }
      for (const ancId of this.data.getAncestors(this.selectedId)) {
        const activeB = this.active.get(ancId);
        if (activeB) {
          activeB.mesh.material = this.materials.lineage;
        } else {
          // Only apply lineage glow to the immediate parent stub; keep distant LOD ancestors natural bark
          const lodB = this.ancestorLodMeshes.get(ancId);
          if (lodB && lodB.ancestorDist === 0) {
            lodB.mesh.material = this.materials.lineage;
          }
        }
      }
      const selB = this.active.get(this.selectedId) ?? this.ancestorLodMeshes.get(this.selectedId);
      if (selB) selB.mesh.material = this.materials.selected;
    }

    if (this.previewPathId !== null && this.previewPathId !== this.selectedId) {
      const stack = [this.previewPathId];
      while (stack.length > 0) {
        const cur = stack.pop()!;
        const b = this.active.get(cur);
        if (!b) continue;
        b.mesh.material =
          cur === this.previewPathId ? this.materials.mrcaA : this.materials.hover;
        if (b.expanded) {
          for (const ch of this.data.getChildren(cur)) stack.push(ch);
        }
      }
    }

    if (this.guessHighlightIds.size > 0 || this.guessClosestMrcaId !== null) {
      for (const gid of this.guessHighlightIds) {
        const gb = this.active.get(gid) ?? this.ancestorLodMeshes.get(gid);
        if (gb) gb.mesh.material = this.materials.mrcaB;
      }
      if (this.guessInspectedId !== null) {
        // Illuminate the full branch path leading to the inspected guess in magenta/coral
        for (const gAncId of this.data.getAncestors(this.guessInspectedId)) {
          const gb = this.active.get(gAncId);
          if (gb) gb.mesh.material = this.materials.mrcaB;
        }
      }
      if (this.guessClosestMrcaId !== null) {
        // Glow the shared ancestral path from root up to the active MRCA in emerald, and the MRCA itself in gold!
        for (const ancId of this.data.getAncestors(this.guessClosestMrcaId)) {
          const ab = this.active.get(ancId);
          if (ab) ab.mesh.material = this.materials.mrcaShared;
        }
        const mb = this.active.get(this.guessClosestMrcaId) ?? this.ancestorLodMeshes.get(this.guessClosestMrcaId);
        if (mb) mb.mesh.material = this.materials.selected;
      }
    }

    if (this.hoveredId !== null && this.hoveredId !== this.selectedId) {
      const hb = this.active.get(this.hoveredId) ?? this.ancestorLodMeshes.get(this.hoveredId);
      if (hb) hb.mesh.material = this.materials.hover;
    }
  }

  /**
   * Seamless Zoom-In Rebase: promotes `childId` (direct child of focusRoot)
   * to the new focusRoot at (0,0,0) with radius BASE_RADIUS, scaling & translating
   * the camera identically so not a single pixel jumps on screen!
   */
  private rebaseDown(childId: number, cooldownSec = 0.45, expandAheadTargetId: number | null = null): void {
    const childRec = this.active.get(childId);
    if (!childRec || this.data.isLeaf(childId)) return;

    const childStartPos = childRec.startFrame.pos.clone();
    const scaleFactor = BASE_RADIUS / Math.max(0.001, childRec.startFrame.radius);

    // Record currently expanded descendants of childId so they stay smoothly open
    const preserved = new Set<number>();
    const collectExpanded = (id: number) => {
      const r = this.active.get(id);
      if (!r || !r.expanded) return;
      preserved.add(id);
      for (const ch of this.data.getChildren(id)) collectExpanded(ch);
    };
    collectExpanded(childId);

    this.rebaseStack.push({
      parentId: this.focusRootId,
      parentFrame: this.cloneFrame(this.focusRootFrame),
      childStartInParent: childStartPos.clone(),
      scaleFactor,
    });

    this.focusRootId = childId;
    this.zoomScale *= scaleFactor;
    this.focusRootFrame = {
      pos: new THREE.Vector3(0, 0, 0),
      tangent: childRec.startFrame.tangent.clone(),
      uAxis: childRec.startFrame.uAxis.clone(),
      vAxis: childRec.startFrame.vAxis.clone(),
      radius: BASE_RADIUS,
      vCoord: childRec.startFrame.vCoord,
    };

    // Transform camera & orbit target identically: P_new = (P_old - childStartPos) * scaleFactor
    this.callbacks.onCameraTransform(childStartPos.clone().negate(), scaleFactor);

    this.rebuildFromFocusRoot(preserved, 3);
    if (expandAheadTargetId !== null) {
      this.ensurePathExpanded(expandAheadTargetId, 4);
      if (!this.data.isLeaf(expandAheadTargetId)) {
        this.expandNode(expandAheadTargetId, true, true);
      }
    }
    this.rebaseCooldown = cooldownSec;
    this.noRebaseUpUntil = this.lastElapsed + 0.85;
    this.syncRebaseCamPos = true;
    this.emitStatus();
  }

  /**
   * Seamless Zoom-Out Rebase: restores previous focusRoot from `rebaseStack`.
   * When `dropOldSubtree` is true (e.g. flying away to a new part of the tree in Dragonfly mode),
   * sheds the old deep subtree immediately so the branch budget floods into the new area ahead!
   */
  private rebaseUp(dropOldSubtree = false, cooldownSec = 0.45): void {
    const top = this.rebaseStack.pop();
    if (!top) return;

    const exitedChildId = this.focusRootId;
    const preserved = new Set<number>([top.parentId]);
    if (!dropOldSubtree) {
      for (const r of this.active.values()) {
        if (r.expanded) preserved.add(r.id);
      }
    }

    const invScale = 1 / top.scaleFactor;
    // Transform camera inversely: P_old = P_new / k + childStartInParent
    // Using onCameraTransform(offset, scale) where P' = (P + offset) * scale:
    // P_old = (P_new + childStartInParent * k) * (1/k)
    this.callbacks.onCameraTransform(
      top.childStartInParent.clone().multiplyScalar(top.scaleFactor),
      invScale,
    );

    this.focusRootId = top.parentId;
    this.focusRootFrame = top.parentFrame;
    this.zoomScale = Math.max(1.0, this.zoomScale * invScale);

    this.rebuildFromFocusRoot(preserved, dropOldSubtree ? 4 : 3);
    this.rebaseCooldown = cooldownSec;
    this.lastRebasedUpChildId = exitedChildId;
    this.noRebaseBackIntoChildUntil = this.lastElapsed + 1.25;
    this.syncRebaseCamPos = true;
    this.emitStatus();
  }

  private emitStatus(): void {
    this.callbacks.onStatusChange({
      focusRootId: this.focusRootId,
      focusName: this.data.getDisplayName(this.focusRootId),
      focusAgeMa: this.data.getAgeMa(this.focusRootId),
      zoomScale: this.zoomScale,
      zoomDepth: this.rebaseStack.length,
      activeBranchCount: this.active.size,
      breadcrumbs: this.data.getNamedLineage(this.focusRootId),
    });
  }

  /**
   * Main per-frame update:
   * 1. Animates smoothly sprouting child branches & breathing canopy buds
   * 2. Blooms close buds & folds distant deep twigs (screen-space LOD)
   * 3. Seamlessly rebases down/up as the user zooms deep into the fractal
   * 4. Advances animated Search-to-Dive tunnel if active
   * 5. Runs screen-space overlap decluttering for 3D labels
   */
  public update(
    dt: number,
    elapsed: number,
    camera: THREE.PerspectiveCamera,
    orbitTarget: THREE.Vector3,
    viewW: number,
    viewH: number,
    labelMode: LabelMode,
    priorityIds: Set<number>,
    occupiedBoxes: ScreenBox[],
    skipAutoRebase = false,
    isFlyMode = false,
  ): void {
    this.lastElapsed = elapsed;
    this.windTimeUniform.value = elapsed;
    this.phylogenomicsOverlay.update(elapsed, camera.position, labelMode !== 'off');
    if (this.rebaseCooldown > 0) this.rebaseCooldown = Math.max(0, this.rebaseCooldown - dt);

    // 1. Animate sprouting branches & temporary parting cross-fade on actively blooming/collapsing puffs
    // (Steady-state canopy puffs & species sprays sway purely in GPU vertex shaders!)
    let anyGrowing = false;
    let pickablesNeedSync = false;
    for (const rec of this.active.values()) {
      if (!rec.mesh.visible) continue;
      if (this.timeCutMa === null && rec.growProgress < 1.0) {
        rec.growProgress = Math.min(1.0, rec.growProgress + dt * 3.0);
        const eased = 1 - Math.pow(1 - rec.growProgress, 3);
        rec.mesh.scale.setScalar(eased);
        anyGrowing = true;
      }

      if (rec.fadingMesh && rec.fadingMaterial) {
        const targetOpacity = rec.expanded || !this.showFoliage ? 0.0 : 1.0;
        if (Math.abs(rec.tipOpacity - targetOpacity) > 0.005) {
          const fadeSpeed = targetOpacity === 0 ? 2.8 : 3.2;
          rec.tipOpacity = THREE.MathUtils.lerp(
            rec.tipOpacity,
            targetOpacity,
            Math.min(1, dt * fadeSpeed * 2.2),
          );
          if (Math.abs(rec.tipOpacity - targetOpacity) < 0.02) {
            rec.tipOpacity = targetOpacity;
          }
          rec.fadingMaterial.opacity = rec.tipOpacity;
          rec.fadingMaterial.alphaTest = THREE.MathUtils.lerp(0.05, 0.25, rec.tipOpacity);
          rec.fadingMaterial.depthWrite = rec.tipOpacity > 0.85;
          rec.fadingMesh.visible = rec.tipOpacity > 0.02 && this.showFoliage;
          const partScale = 1.0 + (1.0 - rec.tipOpacity) * 0.38;
          rec.fadingMesh.scale.setScalar(rec.tipBaseScale * rec.growProgress * partScale);
        }

        if (Math.abs(rec.tipOpacity - targetOpacity) <= 0.005) {
          this.disposeFadingPuffMesh(rec);
          this.foliageInstancesDirty = true;
          pickablesNeedSync = true;
        }
      }
    }

    if (anyGrowing) {
      this.foliageInstancesDirty = true;
      this.shadowsDirty = true;
    }
    if (this.foliageInstancesDirty) {
      this.rebuildFoliageInstances();
    }
    if (pickablesNeedSync) {
      this.rebuildPickables();
    }

    // 2. Advance animated Dive-to-Species tunnel or Victory Zoom-Out if active
    if (this.zoomOutActive) {
      this.updateVictoryZoomOut(dt, camera, orbitTarget);
    } else if (this.diveQueue !== null && this.diveTargetId !== null) {
      this.updateDive(dt, camera, orbitTarget);
    }

    // 3. Screen-space bud blooming & distant twig folding (throttled when camera is stationary)
    if (!skipAutoRebase) {
      this.antActiveBranchId = null;
    }

    const camPos = camera.position;
    const camFwd = new THREE.Vector3();
    camera.getWorldDirection(camFwd);

    const camMovedForLod = camPos.distanceToSquared(this.lastLodCamPos) > 0.04;
    const scanInterval = isFlyMode ? 0.11 : 0.18;
    if (!this.zoomOutActive && (camMovedForLod || elapsed - this.lastLodScanTime >= scanInterval)) {
      this.lastLodScanTime = elapsed;
      this.lastLodCamPos.copy(camPos);

      const protectedForLod = new Set<number>([this.focusRootId]);
      if (this.diveTargetId !== null) {
        for (const a of this.data.getAncestors(this.diveTargetId)) protectedForLod.add(a);
      }
      if (this.victoryPathTargetId !== null) {
        for (const a of this.data.getAncestors(this.victoryPathTargetId)) protectedForLod.add(a);
      }
      if (this.antActiveBranchId !== null) {
        for (const a of this.data.getAncestors(this.antActiveBranchId)) protectedForLod.add(a);
      }

      const expandCands: Array<{ id: number; score: number }> = [];
      const collapseCands: Array<{ id: number; score: number }> = [];
      const evictCands: Array<{ id: number; score: number }> = [];
      const toNode = new THREE.Vector3();

      // Wide hysteresis band between expand and collapse prevents visible LOD popping/flickering during flight
      const expandThresh = isFlyMode ? EXPAND_SCREEN_RATIO * 0.85 : EXPAND_SCREEN_RATIO;
      const collapseThresh = isFlyMode ? COLLAPSE_SCREEN_RATIO * 1.45 : COLLAPSE_SCREEN_RATIO;

      for (const rec of this.active.values()) {
        if (this.data.isLeaf(rec.id)) continue;
        const cooldownUntil = this.lodCooldownUntil.get(rec.id) ?? 0;
        const effectiveCooldownUntil = isFlyMode
          ? cooldownUntil - (LOD_TOGGLE_COOLDOWN_SEC - 1.8)
          : cooldownUntil;
        if (effectiveCooldownUntil > elapsed) continue;

        toNode.subVectors(rec.endFrame.pos, camPos);
        const dist = Math.max(0.5, toNode.length());
        const baseRatio = (rec.endFrame.radius * 2.0) / dist;

        // In Dragonfly mode, prioritize blooming buds ahead of your nose and unloading branches
        // strictly behind your tail — never flickering peripheral branches in front of you!
        let dirWeight = 1.0;
        let facing = 0;
        if (isFlyMode) {
          facing = toNode.dot(camFwd) / dist;
          const t = THREE.MathUtils.clamp((facing + 0.35) / 0.9, 0, 1);
          dirWeight = THREE.MathUtils.lerp(0.22, 1.65, t);
        }
        const score = baseRatio * dirWeight;

        if (!rec.expanded) {
          if (score > expandThresh) {
            expandCands.push({ id: rec.id, score });
          }
        } else if (!protectedForLod.has(rec.id)) {
          evictCands.push({ id: rec.id, score });
          const keepFullPhylogenomicOverview =
            (this.data.isPhylogenomic && this.data.nodeCount <= 350 && this.rebaseStack.length === 0) ||
            (this.data.unitLabel === 'viruses' && this.data.nodeCount <= 350);
          const strictlyBehindAndFar =
            isFlyMode && facing < -0.35 && dist > Math.max(65, rec.startFrame.radius * 9.5);
          if (!keepFullPhylogenomicOverview && (score < collapseThresh || strictlyBehindAndFar)) {
            collapseCands.push({ id: rec.id, score });
          }
        }
      }

      collapseCands.sort((a, b) => a.score - b.score);
      expandCands.sort((a, b) => b.score - a.score);
      evictCands.sort((a, b) => a.score - b.score);

      const maxOps = isFlyMode ? 3 : 1;
      for (let i = 0; i < Math.min(maxOps, collapseCands.length); i++) {
        this.collapseNode(collapseCands[i].id);
      }

      let evictIdx = 0;
      // Require strong priority advantage (2.4x in fly mode) before evicting an expanded branch so budget never thrashes
      const evictFactor = isFlyMode ? 0.42 : 0.30;
      for (let i = 0; i < Math.min(maxOps, expandCands.length); i++) {
        const cand = expandCands[i];
        if (!this.active.has(cand.id) || this.active.get(cand.id)?.expanded) continue;
        if (this.data.needsStreaming(cand.id)) {
          this.callbacks.onRequestStreamExpand?.(cand.id);
        }
        const needed = Math.min(this.data.getChildren(cand.id).length, MAX_3D_CHILDREN_PER_NODE);
        const maxBranches = this.getMaxActiveBranches();
        if (needed <= 0) continue;

        if (this.active.size + needed <= maxBranches) {
          this.expandNode(cand.id, true);
        } else {
          // Evict distant / behind-the-dragonfly expanded branches so new areas ahead bloom smoothly!
          while (
            this.active.size + needed > maxBranches &&
            evictIdx < evictCands.length &&
            evictCands[evictIdx].score < cand.score * evictFactor
          ) {
            const victimId = evictCands[evictIdx++].id;
            if (victimId !== cand.id && this.active.get(victimId)?.expanded) {
              this.collapseNode(victimId);
            }
          }
          if (this.active.size + needed <= maxBranches) {
            this.expandNode(cand.id, true);
          }
        }
      }
    }

    // 4. Seamless floating-origin scale rebasing (automatic on manual zoom/fly; Ant mode & victory zoom-out drive their own)
    if (!skipAutoRebase && this.rebaseCooldown <= 0 && this.diveQueue === null && !this.zoomOutActive) {
      this.checkAutoRebase(camPos, orbitTarget, camFwd, isFlyMode);
    }

    // 5. Screen-space decluttered 3D labels (cached when camera & state are stationary)
    this.updateLabels(camera, viewW, viewH, labelMode, priorityIds, occupiedBoxes);
  }

  private updateDive(
    dt: number,
    camera: THREE.PerspectiveCamera,
    orbitTarget: THREE.Vector3,
  ): void {
    if (!this.diveQueue || this.diveTargetId === null) return;

    // Make sure path ahead is bloomed
    this.ensurePathExpanded(this.diveTargetId, 4);

    if (this.diveQueue.length === 0) {
      const finalRec = this.active.get(this.diveTargetId);
      if (finalRec) {
        const destLook = finalRec.midPos.clone().lerp(finalRec.endFrame.pos, 0.55);
        // Frame cleanly in open air away from both the slender twig and its thicker parent trunk
        const parentRec = this.active.get(finalRec.parentId);
        const minClear = parentRec ? parentRec.endFrame.radius * 4.2 : 34;
        const standoff = Math.max(minClear, finalRec.startFrame.radius * 12.5, 48);
        const viewDir = new THREE.Vector3().subVectors(finalRec.endFrame.pos, finalRec.startFrame.pos);
        if (viewDir.lengthSq() < 1) viewDir.set(0.4, 0.3, 1);
        // View from a clean three-quarter angle perpendicular to the twig so the whole slender curve + leaf spray is visible
        viewDir.normalize().cross(new THREE.Vector3(0, 1, 0));
        if (viewDir.lengthSq() < 0.05) viewDir.set(1, 0, 0);
        viewDir.normalize().add(new THREE.Vector3(0, 0.32, 0.35)).normalize();
        const destCam = destLook.clone().addScaledVector(viewDir, standoff);
        camera.position.lerp(destCam, Math.min(1, dt * 6));
        orbitTarget.lerp(destLook, Math.min(1, dt * 6));
        camera.lookAt(orbitTarget);

        if (camera.position.distanceTo(destCam) < 1.2) {
          const arrivedId = this.diveTargetId;
          this.lastRebaseCheckCamPos.copy(camera.position);
          this.rebaseCooldown = 0.8;
          this.cancelDive();
          this.callbacks.onDiveArrive?.(arrivedId);
        }
      } else {
        this.cancelDive();
      }
      return;
    }

    const nextChildId = this.diveQueue[0];
    const nextRec = this.active.get(nextChildId);
    if (!nextRec) {
      this.expandNode(this.focusRootId, false);
      return;
    }

    // Smoothly glide camera toward the next fork along the fractal tunnel
    const lookPos = nextRec.endFrame.pos.clone();
    const desiredDist = Math.max(nextRec.startFrame.radius * 4.5, 22);
    const dir = new THREE.Vector3().subVectors(camera.position, lookPos);
    if (dir.lengthSq() < 1) dir.set(0.3, 0.25, 1);
    dir.normalize();
    const desiredCam = lookPos.clone().addScaledVector(dir, desiredDist);

    camera.position.lerp(desiredCam, Math.min(1, dt * 4.8));
    orbitTarget.lerp(lookPos, Math.min(1, dt * 5.2));
    camera.lookAt(orbitTarget);

    this.diveStepTimer += dt;
    const closeEnough = camera.position.distanceTo(lookPos) < nextRec.startFrame.radius * 7.2;

    if (closeEnough || this.diveStepTimer > 0.55) {
      this.diveStepTimer = 0;
      const isNextLeaf = this.data.isLeaf(nextChildId);
      this.diveQueue.shift();

      if (!isNextLeaf && this.diveQueue.length > 0) {
        this.rebaseDown(nextChildId);
        this.ensurePathExpanded(this.diveTargetId, 4);
      }
    }
  }

  private updateVictoryZoomOut(
    dt: number,
    camera: THREE.PerspectiveCamera,
    orbitTarget: THREE.Vector3,
  ): void {
    const focusRec = this.active.get(this.focusRootId);
    const focusCenter = focusRec ? focusRec.midPos : new THREE.Vector3(0, 30, 0);

    // Pull the camera smoothly backward away from the twig while lifting toward the whole-tree silhouette
    const offset = new THREE.Vector3().subVectors(camera.position, orbitTarget);
    if (offset.lengthSq() < 1) offset.set(0.3, 0.25, 1).multiplyScalar(40);
    const pullFactor = Math.exp(Math.min(0.1, dt) * 2.4);
    offset.multiplyScalar(pullFactor);
    orbitTarget.lerp(focusCenter, Math.min(1, dt * 3.0));
    camera.position.copy(orbitTarget).add(offset);
    camera.lookAt(orbitTarget);

    this.zoomOutStepTimer += dt;

    if (this.rebaseStack.length > 0) {
      const farEnough = camera.position.distanceTo(focusCenter) > 165;
      if (farEnough || this.zoomOutStepTimer > 0.22) {
        this.zoomOutStepTimer = 0;
        this.rebaseUp();
      }
      return;
    }

    // Reached the full tree root (Zoom 1.0×): build the clean lower-detail whole-tree overview
    // with the winning evolutionary path highlighted from root to found species!
    const foundId = this.zoomOutTargetId;
    const cb = this.zoomOutOnComplete;
    this.zoomOutActive = false;
    this.zoomOutTargetId = null;
    this.zoomOutOnComplete = null;
    this.buildLowDetailOverview(foundId);
    cb?.();
  }

  /**
   * Returns distance from `pos` to the nearest active branch tip (used to scale
   * Free-Fly speed smoothly as you dive into deep twigs).
   */
  public getNearestDistance(pos: THREE.Vector3): number {
    let best = Infinity;
    for (const rec of this.active.values()) {
      const d = pos.distanceTo(rec.endFrame.pos);
      if (d < best) best = d;
    }
    return Number.isFinite(best) ? best : 80;
  }

  /**
   * Finds the closest visible bud or branch point near a screen ray (gives
   * forgiving magnetic zoom-toward-cursor even if the mouse is slightly beside a twig).
   */
  public findClosestPointToRay(ray: THREE.Ray): { nodeId: number; point: THREE.Vector3 } | null {
    let bestId: number | null = null;
    let bestPoint: THREE.Vector3 | null = null;
    let bestScore = Infinity;
    const closestOnRay = new THREE.Vector3();

    for (const rec of this.active.values()) {
      const pt = rec.endFrame.pos;
      const distAlong = ray.direction.dot(this.tmpRayDelta.subVectors(pt, ray.origin));
      if (distAlong <= 1) continue;

      ray.closestPointToPoint(pt, closestOnRay);
      const perpDist = closestOnRay.distanceTo(pt);
      // Angular distance from cursor ray (radians)
      const angular = perpDist / distAlong;
      if (angular < 0.14 && angular < bestScore) {
        bestScore = angular;
        bestId = rec.id;
        bestPoint = pt.clone();
      }
    }

    return bestId !== null && bestPoint ? { nodeId: bestId, point: bestPoint } : null;
  }

  private checkAutoRebase(
    camPos: THREE.Vector3,
    orbitTarget: THREE.Vector3,
    camFwd: THREE.Vector3,
    isFlyMode: boolean,
  ): void {
    // Sync baseline after any rebase so transforming camera coordinates never self-triggers another rebase
    if (this.syncRebaseCamPos) {
      this.lastRebaseCheckCamPos.copy(camPos);
      this.syncRebaseCamPos = false;
      return;
    }

    // Only auto-rebase when the user is actively moving/zooming the camera
    if (camPos.distanceToSquared(this.lastRebaseCheckCamPos) < 0.04) return;
    this.lastRebaseCheckCamPos.copy(camPos);

    const atForestRoot = this.isAtForestRoot();
    const focusRec = this.active.get(this.focusRootId);
    if (!focusRec && !atForestRoot) return;

    // In Dragonfly mode, focus around a live point right in front of the dragonfly (NOT stale orbitTarget!)
    const lookAhead = isFlyMode
      ? camPos.clone().addScaledVector(camFwd, 22)
      : orbitTarget;

    const segVec = new THREE.Vector3();
    const relPt = new THREE.Vector3();
    const closestPt = new THREE.Vector3();
    const distToSegSurface = (
      pt: THREE.Vector3,
      a: THREE.Vector3,
      b: THREE.Vector3,
      r: number,
    ): number => {
      segVec.subVectors(b, a);
      const lenSq = segVec.lengthSq();
      const t = lenSq > 1e-6 ? THREE.MathUtils.clamp(relPt.subVectors(pt, a).dot(segVec) / lenSq, 0, 1) : 0;
      closestPt.copy(a).addScaledVector(segVec, t);
      return Math.max(0, pt.distanceTo(closestPt) - r);
    };

    // Measure true surface proximity to ANY active branch segment in the current loaded subtree
    // (including focusRoot's base so sibling LODs sharing the joint at (0,0,0) can NEVER beat it!)
    let minActiveSurfDist = Infinity;
    let minActiveDist = Infinity;
    for (const rec of this.active.values()) {
      const d = Math.min(camPos.distanceTo(rec.midPos), camPos.distanceTo(rec.endFrame.pos));
      if (d < minActiveDist) minActiveDist = d;
      if (isFlyMode) {
        const surfD = distToSegSurface(
          camPos,
          rec.startFrame.pos,
          rec.endFrame.pos,
          rec.startFrame.radius,
        );
        if (surfD < minActiveSurfDist) minActiveSurfDist = surfD;
      }
    }

    // 1. Zoom-Out / Area-Switch Rebase (disjoint from rebaseDown thresholds + asymmetric hysteresis):
    //    - Never rebaseUp immediately after a rebaseDown (0.85s guard eliminates down<->up ping-pong!).
    //    - Measure sibling LOD distance strictly on their OUTER HALF (midPos -> endPos), NEVER their
    //      shared fork joint startPos at (0,0,0), and require you to be genuinely leaving the active subtree!
    const distFromOrigin = focusRec ? camPos.distanceTo(focusRec.midPos) : camPos.length();
    if (this.rebaseStack.length > 0 && this.lastElapsed >= this.noRebaseUpUntil) {
      if (isFlyMode) {
        let flewToNeighborLod = false;
        if (minActiveSurfDist > 42) {
          for (const lod of this.ancestorLodMeshes.values()) {
            if (!lod.isSiblingLod) continue;
            // Measure only outer half (midPos -> endPos) so sibling branches sharing focusRoot's base never false-trigger!
            const dCamLod = distToSegSurface(camPos, lod.midPos, lod.endPos, lod.radius * 0.85);
            const dLookLod = distToSegSurface(lookAhead, lod.midPos, lod.endPos, lod.radius * 0.85);
            const headingIntoLod = dLookLod < dCamLod - 2.5;
            if (
              headingIntoLod &&
              dCamLod < Math.max(125, lod.radius * 4.5) &&
              dCamLod < minActiveSurfDist * 0.72
            ) {
              flewToNeighborLod = true;
              break;
            }
          }
        }

        const alongRoot = camPos.dot(this.focusRootFrame.tangent);
        const flewBackDownParent =
          alongRoot < -26 &&
          minActiveSurfDist > 24 &&
          camFwd.dot(this.focusRootFrame.tangent) < -0.25;
        // Strictly greater than rebaseDown's postRebaseToTarget cap (82) so down<->up regions never overlap!
        const flewAwayFromSubtree = distFromOrigin > 155 && minActiveSurfDist > 92;

        if (flewToNeighborLod || flewBackDownParent || flewAwayFromSubtree) {
          this.rebaseUp(true, 0.18);
          return;
        }
      } else if (distFromOrigin > 245 && minActiveDist > 90) {
        this.rebaseUp(false, 0.45);
        return;
      }
    }

    // 2. Endless "Bowser Stairs" Zoom-In Rebase:
    //    Whenever the player flies or zooms close to ANY deeper active branch, seamlessly
    //    promote the direct child of focusRoot leading toward it — scaling the tree up
    //    around the dragonfly infinitely all the way down to individual species leaves!
    const directChildren = this.data.getChildren(this.focusRootId);
    if (directChildren.length === 0) return;

    let bestTargetNode: ActiveBranch | null = null;
    let bestScore = Infinity;
    const toRec = new THREE.Vector3();

    for (const rec of this.active.values()) {
      if (rec.id === this.focusRootId) continue;
      const isDirectChild = rec.parentId === this.focusRootId;
      if (isDirectChild && ((!isFlyMode && !atForestRoot) || this.data.isLeaf(rec.id))) continue;

      const dCam = camPos.distanceTo(rec.endFrame.pos);
      const dMid = camPos.distanceTo(rec.midPos);
      const dNear = isDirectChild ? dCam : Math.min(dCam, dMid);
      if (isFlyMode) {
        // Favor branches ahead of the dragonfly's nose
        toRec.subVectors(rec.endFrame.pos, camPos);
        const len = Math.max(0.001, toRec.length());
        const facing = toRec.dot(camFwd) / len;
        if (isDirectChild) {
          // Only promote a direct child when flying straight toward its outer end (not lingering near its base)
          const segLen = rec.startFrame.pos.distanceTo(rec.endFrame.pos);
          const directLimit = Math.min(Math.max(40, rec.startFrame.radius * 7.5), segLen * 0.85 + 16);
          if (facing < 0.30 || dCam > directLimit) continue;
        } else if (facing < -0.15 && dNear > 20) {
          continue;
        }
        const dLook = lookAhead.distanceTo(rec.endFrame.pos);
        const score = Math.min(dNear, dLook * 0.92) * (facing > 0.25 ? 0.78 : 1.0);
        if (score < bestScore) {
          bestScore = score;
          bestTargetNode = rec;
        }
      } else {
        const dTarget = orbitTarget.distanceTo(rec.endFrame.pos);
        const score = Math.min(dCam, dTarget * 1.1);
        if (score < bestScore) {
          bestScore = score;
          bestTargetNode = rec;
        }
      }
    }

    if (!bestTargetNode) return;

    const isDirectTarget = bestTargetNode.parentId === this.focusRootId;
    const camToNode = isDirectTarget
      ? camPos.distanceTo(bestTargetNode.endFrame.pos)
      : Math.min(
          camPos.distanceTo(bestTargetNode.endFrame.pos),
          camPos.distanceTo(bestTargetNode.midPos),
        );
    const zoomedClose = isFlyMode
      ? camToNode < Math.max(46, bestTargetNode.startFrame.radius * 14)
      : camPos.distanceTo(orbitTarget) < 52 ||
        camToNode < Math.max(34, bestTargetNode.startFrame.radius * 11.5);

    if (!zoomedClose) return;

    // Walk up from bestTargetNode to find which direct child of focusRoot owns it
    let cur = bestTargetNode.id;
    while (cur >= 0 && this.data.parents[cur] !== this.focusRootId) {
      cur = this.data.parents[cur];
    }
    if (cur >= 0 && cur !== this.focusRootId && !this.data.isLeaf(cur)) {
      // Do not immediately bounce back into the exact child we just rebased UP out of!
      if (
        isFlyMode &&
        cur === this.lastRebasedUpChildId &&
        this.lastElapsed < this.noRebaseBackIntoChildUntil
      ) {
        return;
      }
      const childRec = this.active.get(cur);
      if (!childRec) return;
      const scaleFactor = BASE_RADIUS / Math.max(0.001, childRec.startFrame.radius);
      // Measure post-rebase distance to the TARGET branch (NOT the old child midpoint we already flew past!),
      // capped strictly below rebaseUp's minActiveSurfDist threshold (92) so down<->up can NEVER oscillate!
      const postRebaseToTarget = camToNode * scaleFactor;
      const postRebaseToChild = camPos.distanceTo(childRec.midPos) * scaleFactor;
      if (isFlyMode) {
        if (postRebaseToTarget >= 82 && postRebaseToChild >= 75) return;
        this.rebaseDown(cur, 0.18, bestTargetNode.id);
      } else {
        if (postRebaseToTarget >= 155 && postRebaseToChild >= 155) return;
        this.rebaseDown(cur, 0.45, null);
      }
    }
  }

  private updateLabels(
    camera: THREE.PerspectiveCamera,
    viewW: number,
    viewH: number,
    mode: LabelMode,
    priorityIds: Set<number>,
    occupiedBoxes: ScreenBox[],
  ): void {
    let priorityKey = '';
    for (const id of priorityIds) priorityKey += `${id},`;

    const camPos = camera.position;
    const camQuat = camera.quaternion;
    const posUnchanged = camPos.distanceToSquared(this.lastLabelCamPos) < 1e-6;
    const quatUnchanged =
      Math.abs(camQuat.x - this.lastLabelCamQuat.x) < 1e-5 &&
      Math.abs(camQuat.y - this.lastLabelCamQuat.y) < 1e-5 &&
      Math.abs(camQuat.z - this.lastLabelCamQuat.z) < 1e-5 &&
      Math.abs(camQuat.w - this.lastLabelCamQuat.w) < 1e-5;

    if (
      posUnchanged &&
      quatUnchanged &&
      camera.fov === this.lastLabelFov &&
      viewW === this.lastLabelViewW &&
      viewH === this.lastLabelViewH &&
      mode === this.lastLabelMode &&
      priorityKey === this.lastLabelPriorityKey &&
      this.labelVersion === this.lastLabelVersion
    ) {
      return;
    }

    this.lastLabelCamPos.copy(camPos);
    this.lastLabelCamQuat.copy(camQuat);
    this.lastLabelFov = camera.fov;
    this.lastLabelViewW = viewW;
    this.lastLabelViewH = viewH;
    this.lastLabelMode = mode;
    this.lastLabelPriorityKey = priorityKey;
    this.lastLabelVersion = this.labelVersion;

    if (mode === 'off') {
      for (const rec of this.active.values()) {
        if (rec.label) rec.label.sprite.visible = false;
      }
      return;
    }

    const halfFovTan = Math.tan(THREE.MathUtils.degToRad(camera.fov * 0.5));
    interface Cand {
      rec: ActiveBranch;
      meta: FractalLabelMeta;
      dist: number;
      priority: number;
      sx: number;
      sy: number;
      targetPx: number;
      alpha: number;
    }
    const candidates: Cand[] = [];

    for (const rec of this.active.values()) {
      const meta = rec.labelMeta;
      if (!meta) {
        if (rec.label) rec.label.sprite.visible = false;
        continue;
      }
      if (!rec.mesh.visible) {
        if (rec.label) rec.label.sprite.visible = false;
        continue;
      }

      const dist = camPos.distanceTo(meta.worldPos);
      this.tmpProj.copy(meta.worldPos).project(camera);

      if (
        this.tmpProj.z < -1 ||
        this.tmpProj.z > 1 ||
        Math.abs(this.tmpProj.x) > 1.05 ||
        Math.abs(this.tmpProj.y) > 1.05
      ) {
        if (rec.label) rec.label.sprite.visible = false;
        continue;
      }

      const isPriority = priorityIds.has(meta.nodeId);
      const isForestTreeRoot = this.isAtForestRoot() && this.data.parents[meta.nodeId] === 0;
      let alpha = 1.0;
      if (mode === 'lod' && !isPriority) {
        alpha = isForestTreeRoot
          ? 1 - THREE.MathUtils.smoothstep(dist, 950, 1650)
          : 1 - THREE.MathUtils.smoothstep(dist, 340, 720);
        if (alpha < 0.08) {
          if (rec.label) rec.label.sprite.visible = false;
          continue;
        }
      }

      const distT = THREE.MathUtils.clamp((dist - 20) / 240, 0, 1);
      const targetPx = isForestTreeRoot
        ? THREE.MathUtils.lerp(27, 21, distT)
        : meta.isLeaf
          ? THREE.MathUtils.lerp(22, 16, distT)
          : THREE.MathUtils.lerp(25, 18, distT);

      const sx = (this.tmpProj.x * 0.5 + 0.5) * viewW;
      const sy = (-this.tmpProj.y * 0.5 + 0.5) * viewH;
      const priority = isPriority ? 0 : isForestTreeRoot ? 0.5 : meta.isBud ? 1 : 2;
      candidates.push({ rec, meta, dist, priority, sx, sy, targetPx, alpha });
    }

    // Prioritize selected/MRCA -> independent Forest tree titles -> richest canopy buds -> nearest labels
    candidates.sort((a, b) => {
      if (a.priority !== b.priority) return a.priority - b.priority;
      if (a.priority <= 1) {
        const diff = this.data.leafCounts[b.meta.nodeId] - this.data.leafCounts[a.meta.nodeId];
        if (diff !== 0) return diff;
      }
      return a.dist - b.dist;
    });

    const padX = 8;
    const padY = 6;

    for (const c of candidates) {
      const rec = c.rec;
      const meta = c.meta;
      const aspect = rec.label ? rec.label.aspect : meta.approxAspect;
      const hw = c.targetPx * aspect * 0.5 + padX;
      const hh = c.targetPx * 0.5 + padY;
      const box: ScreenBox = {
        minX: c.sx - hw,
        maxX: c.sx + hw,
        minY: c.sy - hh,
        maxY: c.sy + hh,
      };

      if (mode === 'lod' && c.priority > 0) {
        let overlaps = false;
        for (let j = 0; j < occupiedBoxes.length; j++) {
          const o = occupiedBoxes[j];
          if (
            box.minX < o.maxX &&
            box.maxX > o.minX &&
            box.minY < o.maxY &&
            box.maxY > o.minY
          ) {
            overlaps = true;
            break;
          }
        }
        if (overlaps) {
          if (rec.label) rec.label.sprite.visible = false;
          continue;
        }
      }

      // Lazily materialize CanvasTexture & Sprite ONLY when this label actually appears on screen!
      let l = rec.label;
      if (!l) {
        l = createFractalLabel(
          meta.nodeId,
          meta.text,
          meta.subtext,
          meta.accentHex,
          meta.worldPos,
          meta.isLeaf,
          meta.isBud,
        );
        rec.label = l;
        this.group.add(l.sprite);
        this.pickables.push(l.sprite);
      }

      const finalHw = c.targetPx * l.aspect * 0.5 + padX;
      box.minX = c.sx - finalHw;
      box.maxX = c.sx + finalHw;
      occupiedBoxes.push(box);

      const visibleWorldH = 2 * c.dist * halfFovTan;
      const worldH = (c.targetPx / Math.max(1, viewH)) * visibleWorldH;
      l.sprite.scale.set(worldH * l.aspect, worldH, 1);
      l.material.opacity = c.alpha;
      l.sprite.renderOrder = c.priority === 0 ? 1500 : 1000 - Math.min(900, Math.round(c.dist));
      l.sprite.visible = true;
    }
  }

  public dispose(): void {
    this.clearAllActive();
    this.spanishMoss.dispose();
    this.phylogenomicsOverlay.dispose();
    this.group.remove(this.phylogenomicsOverlay.group);
    this.group.remove(this.puffInstancedMesh);
    this.group.remove(this.sprayInstancedMesh);
    this.group.remove(this.frontierTwigInstancedMesh);
    this.ancestorStubs.remove(this.lodCanopyInstancedMesh);
    this.puffInstancedMesh.dispose();
    this.sprayInstancedMesh.dispose();
    this.frontierTwigInstancedMesh.dispose();
    this.lodCanopyInstancedMesh.dispose();
    this.puffInstancedMaterial.dispose();
    this.sprayInstancedMaterial.dispose();
    this.lodCanopyInstancedMaterial.dispose();
    for (const m of this.tintedBarkPool.values()) m.dispose();
    for (const m of this.lodBarkMatPool.values()) m.dispose();
    this.tintedBarkPool.clear();
    this.lodBarkMatPool.clear();
  }
}
