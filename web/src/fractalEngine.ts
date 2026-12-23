import * as THREE from 'three';
import { FractalMrcaResult, FractalTreeData } from './fractalData';
import { ColorMode, LabelMode, LengthMode, ScreenBox } from './treeBuilder';
import { getClusterGeometry, getLeafClusterTexture } from './foliage';
import {
  CrawlBranch,
  CrawlTreeAdapter,
  CurveSampleParams,
  estimateCurveLength,
  sampleBranchCurve,
} from './crawlAdapter';
import { ExportBranchSpec } from './treeExport';

interface BranchFrame {
  pos: THREE.Vector3;
  tangent: THREE.Vector3;
  uAxis: THREE.Vector3;
  vAxis: THREE.Vector3;
  radius: number;
  vCoord: number;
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
  /** Canopy leaf puff (unexpanded internal clade) OR delicate botanical leaf spray (terminal species). */
  tipObject: THREE.Object3D | null;
  tipMaterial: THREE.MeshStandardMaterial | null;
  tipBaseScale: number;
  tipBaseQuat: THREE.Quaternion;
  /** Smooth cross-fade opacity (1 when unexpanded/leaf, smoothly fades to 0 as branches bloom). */
  tipOpacity: number;
  /** Label sprite (rebuilt on demand and decluttered in screen space). */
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
): THREE.Vector3 {
  // Decisive early separation right out of the fork joint so sibling limbs never fuse visually,
  // while still sweeping along a smooth organic botanical arc.
  const blend = isLeafTwig ? 0.48 : 0.54;
  const midDir = startTangent.clone().lerp(targetDir, blend).normalize();
  return startPos.clone().addScaledVector(midDir, segLength * (isLeafTwig ? 0.46 : 0.44));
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
): {
  geometry: THREE.BufferGeometry;
  endFrame: BranchFrame;
  midPos: THREE.Vector3;
  curveParams: CurveSampleParams;
} {
  // Tuck smaller side branches & leaf twigs slightly inside the parent's rounded bark knot
  const p0 = startFrame.pos.clone().addScaledVector(startFrame.tangent, -insetAlongParent);
  const p1 = computeMidControlPoint(startFrame.pos, startFrame.tangent, targetDir, segLength, isLeafTwig);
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

    if (step > 0) {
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
  const domeRings = domeRingsOverride ?? (isLeafTwig ? 2 : 3);
  let prevRow = curveSteps * stride;
  for (let dr = 1; dr <= domeRings; dr++) {
    const phi = (dr / domeRings) * (Math.PI * 0.5);
    const ringR = Math.cos(phi) * endRadius;
    const axial = Math.sin(phi) * endRadius * (isLeafTwig ? 1.15 : 0.78);
    const domeCenter = p2.clone().addScaledVector(curTan, axial);
    const domeV = curVCoord + (axial / Math.max(0.001, endRadius * 3.8));
    const curRow = positions.length / 3;

    for (let i = 0; i <= radialSegments; i++) {
      const theta = (i / radialSegments) * Math.PI * 2;
      const radDir = new THREE.Vector3()
        .addScaledVector(curU, Math.cos(theta))
        .addScaledVector(curV, Math.sin(theta));
      tmpNorm
        .copy(radDir)
        .multiplyScalar(Math.cos(phi))
        .addScaledVector(curTan, Math.sin(phi))
        .normalize();
      tmpVert.copy(domeCenter).addScaledVector(radDir, ringR);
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
export class FractalTreeEngine {
  public readonly group = new THREE.Group();
  public readonly pickables: THREE.Object3D[] = [];

  private readonly active = new Map<number, ActiveBranch>();
  private readonly ancestorStubs = new THREE.Group();
  private readonly lodCanopyGroup = new THREE.Group();
  private readonly ancestorLodMeshes = new Map<
    number,
    { mesh: THREE.Mesh; baseMaterial: THREE.MeshStandardMaterial; ancestorDist: number }
  >();
  private readonly tintedBarkPool = new Map<string, THREE.MeshStandardMaterial>();
  private readonly lodBarkMatPool = new Map<string, THREE.MeshStandardMaterial>();
  private readonly leafMatPool = new Map<string, THREE.MeshStandardMaterial>();
  private readonly lodCanopyMatPool = new Map<string, THREE.MeshStandardMaterial>();
  private readonly rebaseStack: RebaseRecord[] = [];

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

  // Cooldown prevents rapid rebase ping-ponging & branch LOD popping
  private rebaseCooldown = 0;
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

  constructor(
    public readonly data: FractalTreeData,
    private readonly materials: FractalHighlightMaterials,
    seed: number,
    lengthMode: LengthMode,
    colorMode: ColorMode,
    showFoliage: boolean,
    private readonly callbacks: FractalEngineCallbacks,
  ) {
    this.seed = seed;
    this.lengthMode = lengthMode;
    this.colorMode = colorMode;
    this.showFoliage = showFoliage;
    this.group.name = `FractalTree(${data.title})`;
    this.ancestorStubs.add(this.lodCanopyGroup);
    this.group.add(this.ancestorStubs);

    this.focusRootFrame = this.makeDefaultRootFrame();
    this.rebuildFromFocusRoot(new Set<number>(), this.displayDepth);
    this.emitStatus();
  }

  private getInitialBranchBudget(): number {
    // Uncapped depth: scales smoothly with displayDepth so increasing depth opens deeper limbs
    return Math.round(Math.max(50, 30 + Math.pow(this.displayDepth, 1.55) * 4.2));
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
      if (b.tipMaterial && !this.data.isLeaf(b.id)) {
        b.tipMaterial.color.copy(this.computeCanopyPuffColor(b.id));
      }
    }
    if (this.rebaseStack.length > 0) {
      this.buildAncestorStubs();
      this.rebuildPickables();
    }
    this.refreshHighlights();
  }

  public setShowFoliage(show: boolean): void {
    this.showFoliage = show;
    this.lodCanopyGroup.visible = show;
    for (const b of this.active.values()) {
      if (b.tipObject) {
        b.tipObject.visible = show && (this.data.isLeaf(b.id) || b.tipOpacity > 0.02);
      }
    }
  }

  public setHighlightSubtree(enabled: boolean): void {
    this.highlightSubtree = enabled;
    this.refreshHighlights();
  }

  public setSelection(selectedId: number | null, mrca: FractalMrcaResult | null): void {
    this.selectedId = selectedId;
    this.activeMrca = mrca;
    this.refreshHighlights();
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
        if (rec.tipObject) {
          rec.tipObject.visible =
            this.showFoliage && (this.data.isLeaf(rec.id) || (!rec.expanded && rec.tipOpacity > 0.02));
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
        if (rec.tipObject) rec.tipObject.visible = false;
        if (rec.label) rec.label.sprite.visible = false;
        continue;
      }

      rec.mesh.visible = true;
      visibleBranches++;
      if (endAge < cut && startAge > endAge + 0.01) {
        const frac = THREE.MathUtils.clamp((startAge - cut) / (startAge - endAge), 0.12, 1.0);
        rec.mesh.scale.setScalar(frac);
        if (rec.tipObject) rec.tipObject.visible = false;
      } else {
        rec.mesh.scale.setScalar(1);
        if (rec.tipObject) {
          rec.tipObject.visible =
            this.showFoliage && (this.data.isLeaf(rec.id) || (!rec.expanded && rec.tipOpacity > 0.02));
        }
      }
    }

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

  public getBranchWorldMid(nodeId: number): { pos: THREE.Vector3; radius: number; tangent: THREE.Vector3 } | null {
    const b = this.active.get(nodeId);
    if (!b) return null;
    const s = sampleBranchCurve(b.curveParams, 0.5);
    return {
      pos: s.pos,
      radius: s.radius,
      tangent: s.tangent,
    };
  }

  public getBranchWorldTip(nodeId: number): { pos: THREE.Vector3; radius: number; tangent: THREE.Vector3 } | null {
    const b = this.active.get(nodeId);
    if (!b) return null;
    return {
      pos: b.endFrame.pos.clone(),
      radius: b.endFrame.radius,
      tangent: b.endFrame.tangent.clone(),
    };
  }

  public getActiveBranchCount(): number {
    return this.active.size;
  }

  public createCrawlAdapter(): CrawlTreeAdapter {
    return {
      getRootId: () => this.focusRootId,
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
      const { endFrame } = this.computeBranchTransform(parentId, this.focusRootFrame, parentId === 0);
      const childStart = this.computeChildStartFrame(parentId, childId, endFrame);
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
    for (let i = startIdx; i < endIdx; i++) {
      const id = anc[i];
      const b = this.active.get(id);
      if (b && !b.expanded) {
        this.expandNode(id, true, true);
      }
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

  private computeCanopyPuffColor(nodeId: number): THREE.Color {
    const shade = 0.86 + hashFloat(this.seed, nodeId, 77) * 0.28;
    const baseForest = new THREE.Color(0x3f8f46).lerp(
      new THREE.Color(0x6ab04c),
      hashFloat(this.seed, nodeId, 78),
    );
    if (this.colorMode === 'confidence') {
      const confCol = new THREE.Color(this.getConfidenceHex(this.data.getConfidence(nodeId)));
      return baseForest.lerp(confCol, 0.55).multiplyScalar(shade);
    }
    const cladeCol = new THREE.Color(this.data.getColorHex(nodeId));
    // Subtle organic hint of clade hue in Natural Bark mode, stronger in Clade Colors mode
    const blend = this.colorMode === 'clade' ? 0.58 : 0.14;
    return baseForest.lerp(cladeCol, blend).multiplyScalar(shade);
  }

  private getLeafMaterialForNode(nodeId: number): THREE.MeshStandardMaterial {
    const hex = this.data.getColorHex(nodeId);
    let mat = this.leafMatPool.get(hex);
    if (!mat) {
      const cladeCol = new THREE.Color(hex);
      const sunlitLeaf = new THREE.Color(0x6fc452);
      const mixed = sunlitLeaf.clone().lerp(cladeCol, 0.22);
      mat = new THREE.MeshStandardMaterial({
        map: getLeafClusterTexture(),
        color: mixed,
        alphaTest: 0.35,
        side: THREE.DoubleSide,
        roughness: 0.72,
        metalness: 0.0,
      });
      this.leafMatPool.set(hex, mat);
    }
    return mat;
  }

  /**
   * Builds a lush, airy botanical leaf canopy puff for unexpanded internal clades.
   * Uses its own lightweight material so it can cross-fade smoothly out as child
   * branches sprout from inside it.
   */
  private createCanopyLeafPuff(
    nodeId: number,
    endFrame: BranchFrame,
    puffScale: number,
  ): { group: THREE.Group; material: THREE.MeshStandardMaterial; baseQuat: THREE.Quaternion } {
    const puff = new THREE.Group();
    const leafGeo = getClusterGeometry();
    const material = new THREE.MeshStandardMaterial({
      map: getLeafClusterTexture(),
      color: this.computeCanopyPuffColor(nodeId),
      transparent: true,
      opacity: 1.0,
      alphaTest: 0.25,
      side: THREE.DoubleSide,
      roughness: 0.78,
      metalness: 0.0,
    });

    const up = new THREE.Vector3(0, 1, 0);
    const baseQuat = new THREE.Quaternion().setFromUnitVectors(up, endFrame.tangent);
    puff.position.copy(endFrame.pos).addScaledVector(endFrame.tangent, -puffScale * 0.14);
    puff.quaternion.copy(baseQuat);

    // 7 layered, outward-fanned botanical leaf clusters forming a full, billowing natural tree crown
    const ringCount = 6;
    for (let i = 0; i < ringCount; i++) {
      const az = (i / ringCount) * Math.PI * 2 + hashFloat(this.seed, nodeId, 80 + i) * 0.45;
      const tilt = 0.58 + hashFloat(this.seed, nodeId, 90 + i) * 0.34;
      const tuft = new THREE.Mesh(leafGeo, material);
      tuft.rotation.set(Math.cos(az) * tilt, az, Math.sin(az) * tilt);
      const s = 0.92 + hashFloat(this.seed, nodeId, 100 + i) * 0.38;
      tuft.scale.setScalar(s);
      tuft.position.set(Math.cos(az) * 0.28, 0.08, Math.sin(az) * 0.28);
      tuft.castShadow = true;
      tuft.receiveShadow = true;
      tuft.userData = { fractalNodeId: nodeId, isBud: true };
      puff.add(tuft);
    }

    // Crown top tuft completing the rounded leafy canopy silhouette
    const crownTuft = new THREE.Mesh(leafGeo, material);
    crownTuft.rotation.set(
      (hashFloat(this.seed, nodeId, 110) - 0.5) * 0.25,
      hashFloat(this.seed, nodeId, 111) * Math.PI * 2,
      (hashFloat(this.seed, nodeId, 112) - 0.5) * 0.25,
    );
    crownTuft.scale.setScalar(1.18);
    crownTuft.position.set(0, 0.26, 0);
    crownTuft.castShadow = true;
    crownTuft.receiveShadow = true;
    crownTuft.userData = { fractalNodeId: nodeId, isBud: true };
    puff.add(crownTuft);

    puff.userData = { fractalNodeId: nodeId, isBud: true };
    return { group: puff, material, baseQuat };
  }

  /**
   * Builds a multi-tuft 3D botanical leaf spray for terminal species tips,
   * visually distinct from glowing unexpanded clade buds.
   */
  private createSpeciesLeafSpray(
    nodeId: number,
    endFrame: BranchFrame,
    leafRadius: number,
  ): { group: THREE.Group; baseQuat: THREE.Quaternion } {
    const spray = new THREE.Group();
    const leafGeo = getClusterGeometry();
    const leafMat = this.getLeafMaterialForNode(nodeId);

    const up = new THREE.Vector3(0, 1, 0);
    const baseQuat = new THREE.Quaternion().setFromUnitVectors(up, endFrame.tangent);
    spray.position.copy(endFrame.pos).addScaledVector(endFrame.tangent, -leafRadius * 0.12);
    spray.quaternion.copy(baseQuat);

    // 4 fanned botanical leaf clusters radiating organically around the twig tip
    const angles = [0, 1.57, 3.14, 4.71];
    angles.forEach((az, i) => {
      const tuft = new THREE.Mesh(leafGeo, leafMat);
      const tilt = i === 0 ? 0.15 : 0.48 + hashFloat(this.seed, nodeId, 40 + i) * 0.28;
      tuft.rotation.set(
        Math.cos(az) * tilt,
        az + hashFloat(this.seed, nodeId, 50 + i) * 0.6,
        Math.sin(az) * tilt,
      );
      const s = 0.85 + hashFloat(this.seed, nodeId, 60 + i) * 0.35;
      tuft.scale.setScalar(s);
      tuft.position.set(Math.cos(az) * 0.12, i === 0 ? 0.18 : 0.04, Math.sin(az) * 0.12);
      tuft.castShadow = true;
      tuft.receiveShadow = true;
      tuft.userData = { fractalNodeId: nodeId, isSpeciesLeaf: true };
      spray.add(tuft);
    });

    spray.userData = { fractalNodeId: nodeId, isSpeciesLeaf: true };
    return { group: spray, baseQuat };
  }

  /**
   * Computes guaranteed non-overlapping 3D target directions for ALL siblings of `parentId`
   * simultaneously:
   * 1. Tilts the parent's *fork axis* gently upward once (instead of crushing individual
   *    children toward WORLD_UP after fanning, which previously collapsed lower-side siblings
   *    right into upper-side siblings!).
   * 2. Places a dominant continuation limb (if any, share > 0.72 on 3+ forks) near the
   *    fork axis while fanning the remaining side limbs across the full 360° outer cone.
   * 3. Runs iterative 3D spherical repulsion across all sibling pairs so NO two siblings can
   *    ever point in nearly the same direction or visually fuse into one branch!
   *
   * Strictly intrinsic to (seed, parentId, startFrame orientation) -> 100% fractal scale-invariant!
   */
  private computeSiblingTargetDirs(
    parentId: number,
    startFrame: BranchFrame,
  ): Map<number, THREE.Vector3> {
    const siblings = this.data.getChildren(parentId);
    const out = new Map<number, THREE.Vector3>();
    const count = siblings.length;
    if (count === 0) return out;

    const parentDepth = this.data.depths[parentId];
    const depth = parentDepth + 1;
    const parentLeaves = Math.max(1, this.data.leafCounts[parentId]);
    const grandparentId = this.data.parents[parentId];
    const parentSibCount = grandparentId >= 0 ? Math.max(1, this.data.getChildCount(grandparentId)) : 1;
    // Inside crowded multi-way clusters (3+ neighboring clades), tighten descendant cones slightly
    // so subtrees grow cleanly forward inside their own 3D slice instead of stabbing into cousins!
    const coneContainment =
      depth >= 3 && parentSibCount >= 4
        ? 0.78
        : depth >= 3 && parentSibCount === 3
          ? 0.86
          : 1.0;

    // Single child continuation
    if (count === 1) {
      const childId = siblings[0];
      const isLeaf = this.data.isLeaf(childId);
      const az = hashFloat(this.seed, childId, 21) * Math.PI * 2;
      const spreadAngle = THREE.MathUtils.degToRad(10 + hashFloat(this.seed, childId, 22) * 12);
      const radial = new THREE.Vector3()
        .addScaledVector(startFrame.uAxis, Math.cos(az))
        .addScaledVector(startFrame.vAxis, Math.sin(az));
      const dir = new THREE.Vector3()
        .addScaledVector(startFrame.tangent, Math.cos(spreadAngle))
        .addScaledVector(radial, Math.sin(spreadAngle))
        .normalize();
      const hardMinY = isLeaf ? 0.0 : 0.24;
      if (dir.y < hardMinY) {
        dir.lerp(WORLD_UP, 0.35).normalize();
      }
      out.set(childId, dir);
      return out;
    }

    // 1. Lift the shared fork axis gently upward ONCE before fanning children around it
    const forkAxis = startFrame.tangent.clone().normalize();
    if (forkAxis.y < 0.56) {
      const liftAmt = THREE.MathUtils.clamp((0.56 - forkAxis.y) * 0.65, 0.08, 0.42);
      forkAxis.lerp(WORLD_UP, liftAmt).normalize();
    } else {
      forkAxis.lerp(WORLD_UP, 0.04).normalize();
    }

    // Parallel-transport startFrame.uAxis onto forkAxis for a smooth, deterministic local frame
    const qAxis = new THREE.Quaternion().setFromUnitVectors(startFrame.tangent, forkAxis);
    const axisU = startFrame.uAxis.clone().applyQuaternion(qAxis);
    axisU.addScaledVector(forkAxis, -axisU.dot(forkAxis));
    if (axisU.lengthSq() < 1e-6) {
      axisU.set(1, 0, 0).addScaledVector(forkAxis, -forkAxis.x);
    }
    axisU.normalize();
    const axisV = new THREE.Vector3().crossVectors(forkAxis, axisU).normalize();

    // Check if there is a strongly dominant continuation trunk on a 3+ way fork
    let dominantIdx = -1;
    if (count >= 3) {
      let bestShare = 0;
      for (let i = 0; i < count; i++) {
        const sid = siblings[i];
        if (this.data.isLeaf(sid)) continue;
        const sh = Math.max(1, this.data.leafCounts[sid]) / parentLeaves;
        if (sh > 0.72 && sh > bestShare) {
          bestShare = sh;
          dominantIdx = i;
        }
      }
    }

    const goldenTwist = depth * 2.3999632;
    const baseAz = hashFloat(this.seed, parentId, 20) * Math.PI * 2 + goldenTwist;
    const ringCount = dominantIdx >= 0 ? count - 1 : count;
    const sector = (Math.PI * 2) / Math.max(1, ringCount);

    const dirs: THREE.Vector3[] = new Array(count);
    const minYs: number[] = new Array(count);
    let ringSlot = 0;

    for (let i = 0; i < count; i++) {
      const sid = siblings[i];
      const isLeaf = this.data.isLeaf(sid);
      const myLeaves = Math.max(1, this.data.leafCounts[sid]);
      const share = myLeaves / parentLeaves;
      const isLowerTrunk = depth <= 2 && share > 0.78;
      minYs[i] = isLeaf ? 0.0 : 0.22;

      let azimuth: number;
      let spreadDeg: number;

      if (i === dominantIdx) {
        // Dominant leader continues cleanly near the center of the fork while side limbs fan all 360° around it
        azimuth = baseAz + hashFloat(this.seed, sid, 23) * Math.PI * 2;
        spreadDeg = isLowerTrunk
          ? 7 + hashFloat(this.seed, sid, 24) * 5
          : 15 + hashFloat(this.seed, sid, 24) * 9;
      } else {
        // Tight jitter (±10% of sector) guarantees even 360° spacing without adjacent siblings colliding
        const jitter = (hashFloat(this.seed, sid, 23) - 0.5) * sector * 0.20;
        azimuth = baseAz + ringSlot * sector + jitter;

        if (count === 2) {
          if (isLowerTrunk) {
            spreadDeg = 12 + hashFloat(this.seed, sid, 24) * 7;
          } else if (share > 0.78) {
            spreadDeg = 22 + hashFloat(this.seed, sid, 24) * 8;
          } else if (share < 0.22) {
            spreadDeg = 52 + hashFloat(this.seed, sid, 24) * 12;
          } else {
            spreadDeg = 38 + hashFloat(this.seed, sid, 24) * 12;
          }
        } else if (dominantIdx >= 0) {
          // Outer ring around a central leader: bold outward sweep
          spreadDeg = (isLeaf ? 48 : 54) + hashFloat(this.seed, sid, 24) * 12;
        } else {
          // Balanced 3–5 way fork: wide canopy fan + subtle alternating elevation tiering on 4+ forks
          const tierOffset = count >= 4 ? (ringSlot % 2 === 0 ? -7 : 8) : 0;
          const baseSpread = isLeaf ? 42 : count === 3 ? 45 : 51;
          spreadDeg = baseSpread + tierOffset + hashFloat(this.seed, sid, 24) * 10;
        }
        ringSlot++;
      }

      const spreadRad = THREE.MathUtils.degToRad(spreadDeg * coneContainment);
      const radial = new THREE.Vector3()
        .addScaledVector(axisU, Math.cos(azimuth))
        .addScaledVector(axisV, Math.sin(azimuth));

      const dir = new THREE.Vector3()
        .addScaledVector(forkAxis, Math.cos(spreadRad))
        .addScaledVector(radial, Math.sin(spreadRad))
        .normalize();

      // Apply soft upward floor before pairwise repulsion
      const hardMinY = minYs[i];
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
      dirs[i] = dir;
    }

    // 2. Guaranteed 3D Pairwise Spherical Repulsion Pass:
    //    Ensures NO two siblings can ever end up pointing the same way after upward clamping!
    const allLeaves = siblings.every((id) => this.data.isLeaf(id));
    const minAngleDeg = allLeaves
      ? count === 2
        ? 40
        : count === 3
          ? 34
          : 28
      : count === 2
        ? 52
        : count === 3
          ? 44
          : count === 4
            ? 38
            : 34;
    const minAngleRad = THREE.MathUtils.degToRad(minAngleDeg);
    const maxCos = Math.cos(minAngleRad);

    const diff = new THREE.Vector3();
    const pushI = new THREE.Vector3();
    const pushJ = new THREE.Vector3();

    for (let iter = 0; iter < 8; iter++) {
      let anyTooClose = false;
      for (let i = 0; i < count; i++) {
        for (let j = i + 1; j < count; j++) {
          const di = dirs[i];
          const dj = dirs[j];
          const dot = THREE.MathUtils.clamp(di.dot(dj), -1, 1);
          if (dot <= maxCos) continue;
          anyTooClose = true;

          const curAngle = Math.acos(dot);
          const halfDeficit = (minAngleRad - curAngle) * 0.55;

          // Great-circle separation vector between di and dj
          diff.subVectors(di, dj);
          if (diff.lengthSq() < 1e-6) {
            // Deterministic fallback axis perpendicular to di if ever collinear
            const fallbackAz = baseAz + (i * 1.7 + j * 2.9);
            diff
              .copy(axisU)
              .multiplyScalar(Math.cos(fallbackAz))
              .addScaledVector(axisV, Math.sin(fallbackAz));
          }

          // Project push tangent to each unit vector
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

          // Preserve upward growth guard softly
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
  } {
    const isLeaf = this.data.isLeaf(nodeId);
    const parentId = this.data.parents[nodeId];

    // If this branch is narrower than its parent (side branch or slender species twig),
    // tuck its collared base smoothly inside the parent's rounded bark dome.
    let insetAlongParent = 0;
    if (!isTrueRoot && parentId >= 0) {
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
    let internalTaper = 0.80;
    if (!isLeaf) {
      const children = this.data.getChildren(nodeId);
      const allChildrenAreLeaves = children.length > 0 && children.every((c) => this.data.isLeaf(c));
      if (allChildrenAreLeaves) {
        internalTaper = 0.54;
      } else if (myLeaves <= 10) {
        internalTaper = 0.62;
      } else if (myLeaves <= 40) {
        internalTaper = 0.70;
      } else if (myLeaves <= 200) {
        internalTaper = 0.76;
      }
    }

    const bodyRadius = isLeaf
      ? startFrame.radius * 0.72
      : startFrame.radius * THREE.MathUtils.lerp(0.94, 0.82, 1 - (internalTaper - 0.54) / 0.26);

    const depth = this.data.depths[nodeId];
    const parentLeaves = parentId >= 0 ? Math.max(1, this.data.leafCounts[parentId]) : myLeaves;
    const share = myLeaves / parentLeaves;
    const isLowerTrunk = !isTrueRoot && ((depth === 1 && share > 0.35) || (depth === 2 && share > 0.65));

    // Realistic oak-tree slenderness ratios (strictly intrinsic to nodeId -> 100% fractal scale-invariant!):
    // - Base, primary domains (e.g. Eukaryota) & lower trunk: sturdy and compact (2.4–3.2× radius)
    // - Spreading crown boughs: balanced oak proportions (4.2–5.4× radius), with only a gentle
    //   1.12–1.18× reach boost on slender crowded side-limbs (depth >= 3, 4+ siblings, share < 0.35)
    // - Terminal species twigs: slender delicate shoots (5.8–7.4× radius)
    const sibCount = parentId >= 0 ? Math.max(1, this.data.getChildCount(parentId)) : 1;
    const crowdStretch =
      !isTrueRoot && !isLowerTrunk && depth >= 3 && sibCount >= 4 && share < 0.35
        ? 1 + Math.min(0.18, (sibCount - 3) * 0.09)
        : 1.0;

    let lenRatio = isTrueRoot
      ? 2.7
      : isLeaf
        ? 5.8 + hashFloat(this.seed, nodeId, 11) * 1.6
        : isLowerTrunk
          ? 2.5 + hashFloat(this.seed, nodeId, 11) * 0.6
          : depth === 1
            ? 3.4 + hashFloat(this.seed, nodeId, 11) * 0.7
            : (4.2 + hashFloat(this.seed, nodeId, 11) * 1.2) * crowdStretch;

    // Evolutionary Branch Length mode: stretch/compress branches by real geological time (Ma)
    // while keeping segLength strictly linear in startFrame.radius for exact fractal scale invariance!
    if (this.lengthMode === 'branchLength' && !isTrueRoot) {
      const branchMa = this.data.getBranchMa(nodeId);
      if (branchMa !== null && branchMa > 0) {
        const rel = THREE.MathUtils.clamp(branchMa / this.data.medianBranchMa, 0.45, 4.0);
        lenRatio *= Math.pow(rel, 0.22);
      }
    }

    const segLength = startFrame.radius * lenRatio;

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

    // Terminal species twigs taper gracefully down to delicate slender shoots
    const endRadius = isLeaf
      ? startFrame.radius * 0.18
      : startFrame.radius * internalTaper;

    const p0 = startFrame.pos.clone().addScaledVector(startFrame.tangent, -insetAlongParent);
    const p1 = computeMidControlPoint(startFrame.pos, startFrame.tangent, targetDir, segLength, isLeaf);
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

    return { targetDir, segLength, bodyRadius, endRadius, insetAlongParent, endFrame };
  }

  /**
   * Computes child starting frame:
   * - Dominant continuation limbs stay flush (up to 1.0x parent endRadius)
   * - Side limbs scale cleanly by species richness (embedded inside parent's rounded dome)
   * - Terminal species twigs start slender (0.30x parent endRadius) so leaves sit on delicate shoots
   */
  private computeChildStartFrame(
    parentId: number,
    childId: number,
    parentEndFrame: BranchFrame,
  ): BranchFrame {
    const isLeaf = this.data.isLeaf(childId);
    const parentLeaves = Math.max(1, this.data.leafCounts[parentId]);
    const childLeaves = Math.max(1, this.data.leafCounts[childId]);
    const sibCount = Math.max(1, this.data.getChildCount(parentId));
    const share = childLeaves / parentLeaves;

    // Da Vinci area-preserving & crowd-aware scaling:
    // On dense 3–6+ way forks, child subtrees scale down proportionally (~1/sqrt(k)) so
    // cousin limbs fit cleanly inside their own dedicated 3D cone without overlapping neighbors!
    let ratio: number;
    if (isLeaf) {
      const crowdScale = sibCount >= 3 ? Math.min(1, Math.sqrt(2.2 / sibCount)) : 1.0;
      ratio = THREE.MathUtils.clamp(Math.pow(1 / parentLeaves, 0.22) * crowdScale, 0.36, 0.80);
    } else if (share > 0.72) {
      ratio = THREE.MathUtils.clamp(Math.pow(share, 0.24), 0.78, 0.96);
    } else {
      const daVinciCap = sibCount >= 3 ? Math.sqrt(1.22 / sibCount) : 0.92;
      const richRatio = Math.pow(share, 0.30);
      ratio = THREE.MathUtils.clamp(Math.min(richRatio, daVinciCap * 1.05), 0.38, 0.94);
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
    const isTrueRoot = nodeId === 0 && this.rebaseStack.length === 0;
    const isLeaf = this.data.isLeaf(nodeId);
    const { targetDir, segLength, bodyRadius, endRadius, insetAlongParent } =
      this.computeBranchTransform(nodeId, startFrame, isTrueRoot);

    const { geometry, endFrame, midPos, curveParams } = buildCurvedTube(
      startFrame,
      targetDir,
      segLength,
      bodyRadius,
      endRadius,
      isTrueRoot,
      isLeaf,
      insetAlongParent,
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

    // Terminal species get delicate botanical leaf sprays; unexpanded clades get lush cross-fading canopy leaf puffs
    let tipObject: THREE.Object3D;
    let tipMaterial: THREE.MeshStandardMaterial | null = null;
    let tipBaseScale: number;
    let tipBaseQuat = new THREE.Quaternion();

    if (isLeaf) {
      // Strictly linear in branch radii -> 100% fractal scale-invariant across rebases (no size jumps!)
      tipBaseScale = Math.max(startFrame.radius * 2.2, endFrame.radius * 8.5, 1e-4);
      const { group: spray, baseQuat } = this.createSpeciesLeafSpray(
        nodeId,
        endFrame,
        tipBaseScale,
      );
      tipObject = spray;
      tipBaseQuat = baseQuat;
    } else {
      const richnessBoost = Math.min(1.9, 1.1 + Math.log10(Math.max(1, this.data.leafCounts[nodeId])) * 0.20);
      tipBaseScale = Math.max(endFrame.radius * 6.4 * richnessBoost, startFrame.radius * 2.4, 1e-4);
      const { group: puff, material, baseQuat } = this.createCanopyLeafPuff(
        nodeId,
        endFrame,
        tipBaseScale,
      );
      tipObject = puff;
      tipMaterial = material;
      tipBaseQuat = baseQuat;
    }

    tipObject.scale.setScalar(tipBaseScale * growProgress);
    tipObject.visible = this.showFoliage;
    this.group.add(tipObject);

    const label = this.buildLabelForNode(nodeId, endFrame, isLeaf, !isLeaf);
    if (label) {
      this.group.add(label.sprite);
    }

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
      tipObject,
      tipMaterial,
      tipBaseScale,
      tipBaseQuat,
      tipOpacity: 1.0,
      label,
    };

    this.active.set(nodeId, rec);
    return rec;
  }

  private buildLabelForNode(
    nodeId: number,
    endFrame: BranchFrame,
    isLeaf: boolean,
    isBud: boolean,
  ): FractalLabel | null {
    const rawName = this.data.names[nodeId];
    const displayName = rawName || (isBud ? this.data.getDisplayName(nodeId) : '');
    if (!displayName) return null;

    const count = this.data.leafCounts[nodeId];
    const subtext = !isLeaf && count > 1 ? formatCompactCount(count) : null;
    const offsetDist = isLeaf
      ? Math.max(endFrame.radius * 16, 4.5)
      : endFrame.radius * 3.2 + 0.8;
    const labelPos = endFrame.pos
      .clone()
      .addScaledVector(endFrame.tangent, offsetDist)
      .add(new THREE.Vector3(0, endFrame.radius * 0.7, 0));

    return createFractalLabel(
      nodeId,
      displayName,
      subtext,
      this.data.getColorHex(nodeId),
      labelPos,
      isLeaf,
      isBud,
    );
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
    const rec = this.active.get(nodeId);
    if (!rec) return;
    const children = this.data.getChildren(nodeId);
    if (children.length === 0) return;

    if (!rec.expanded) {
      this.expandNode(nodeId, true, true);
      return;
    }

    // Node was already partially expanded (e.g. from search stitching); add any missing siblings
    const maxBranches = this.getMaxActiveBranches();
    let added = false;
    for (const childId of children) {
      if (this.active.has(childId)) continue;
      if (this.active.size >= maxBranches) break;
      const childStart = this.computeChildStartFrame(nodeId, childId, rec.endFrame);
      this.createActiveBranch(childId, nodeId, childStart, true);
      added = true;
    }
    if (added) {
      this.rebuildPickables();
      this.refreshHighlights();
    }
  }

  private expandNode(nodeId: number, animateGrow: boolean, force = false): void {
    const rec = this.active.get(nodeId);
    if (!rec || rec.expanded) return;

    if (this.data.needsStreaming(nodeId)) {
      this.callbacks.onRequestStreamExpand?.(nodeId);
    }

    const children = this.data.getChildren(nodeId);
    if (children.length === 0) return;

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
    // when blooming live, let the puff cross-fade & part smoothly in update()!
    if (!animateGrow) {
      rec.tipOpacity = 0.0;
      if (rec.tipObject) rec.tipObject.visible = false;
    }

    // Refresh label to non-bud style (keep only real named internal clade signposts once expanded)
    if (rec.label) {
      this.group.remove(rec.label.sprite);
      rec.label.texture.dispose();
      rec.label.material.dispose();
      rec.label = null;
    }
    if (this.data.names[nodeId]) {
      rec.label = this.buildLabelForNode(nodeId, rec.endFrame, false, false);
      if (rec.label) this.group.add(rec.label.sprite);
    }

    for (const childId of children) {
      const childStart = this.computeChildStartFrame(nodeId, childId, rec.endFrame);
      this.createActiveBranch(childId, nodeId, childStart, animateGrow);
    }

    if (animateGrow) {
      this.lodCooldownUntil.set(nodeId, this.lastElapsed + LOD_TOGGLE_COOLDOWN_SEC);
    }
    this.rebuildPickables();
    this.refreshHighlights();
    if (this.timeCutMa !== null) {
      this.applyTimeCut();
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
    if (rec.tipObject && this.showFoliage) {
      rec.tipObject.visible = true;
      if (rec.tipMaterial) {
        rec.tipMaterial.opacity = rec.tipOpacity;
      }
    }

    // Restore bud label
    if (rec.label) {
      this.group.remove(rec.label.sprite);
      rec.label.texture.dispose();
      rec.label.material.dispose();
      rec.label = null;
    }
    rec.label = this.buildLabelForNode(nodeId, rec.endFrame, false, true);
    if (rec.label) this.group.add(rec.label.sprite);

    this.rebuildPickables();
    this.refreshHighlights();
    if (this.timeCutMa !== null) {
      this.applyTimeCut();
    }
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
    if (rec.tipObject) {
      this.group.remove(rec.tipObject);
    }
    if (rec.tipMaterial) {
      rec.tipMaterial.dispose();
    }
    if (rec.label) {
      this.group.remove(rec.label.sprite);
      rec.label.texture.dispose();
      rec.label.material.dispose();
    }
    this.active.delete(nodeId);
  }

  private clearAllActive(): void {
    for (const rec of this.active.values()) {
      this.group.remove(rec.mesh);
      rec.geometry.dispose();
      if (rec.tipObject) this.group.remove(rec.tipObject);
      if (rec.tipMaterial) rec.tipMaterial.dispose();
      if (rec.label) {
        this.group.remove(rec.label.sprite);
        rec.label.texture.dispose();
        rec.label.material.dispose();
      }
    }
    this.active.clear();
    this.lodCooldownUntil.clear();
    this.clearAncestorStubs();
  }

  private getLodBarkMaterialForNode(
    nodeId: number,
    depthFade: number,
  ): THREE.MeshStandardMaterial {
    const srcMat = this.getBarkMaterialForNode(nodeId);
    // Bucket fade into 3 subtle depth tiers (0 = near, 1 = mid, 2 = far) so distant LOD
    // branches keep natural bark tones without washing out to bright white horizon fog!
    const tier = depthFade < 0.35 ? 0 : depthFade < 0.7 ? 1 : 2;
    const key = `${srcMat.color.getHexString()}_${tier}`;
    let mat = this.lodBarkMatPool.get(key);
    if (!mat) {
      mat = srcMat.clone();
      mat.fog = false;
      const dim = tier === 0 ? 0.96 : tier === 1 ? 0.84 : 0.72;
      mat.color.multiplyScalar(dim);
      mat.roughness = 0.96;
      this.lodBarkMatPool.set(key, mat);
    }
    return mat;
  }

  private getLodCanopyMaterial(nodeId: number): THREE.MeshStandardMaterial {
    const color = this.computeCanopyPuffColor(nodeId).multiplyScalar(0.86);
    const key = color.getHexString();
    let mat = this.lodCanopyMatPool.get(key);
    if (!mat) {
      mat = new THREE.MeshStandardMaterial({
        map: getLeafClusterTexture(),
        color,
        fog: false,
        transparent: false,
        alphaTest: 0.28,
        side: THREE.DoubleSide,
        roughness: 0.88,
        metalness: 0.0,
      });
      this.lodCanopyMatPool.set(key, mat);
    }
    return mat;
  }

  private addLodCanopyPuff(nodeId: number, endFrame: BranchFrame, puffScale: number): void {
    const puff = new THREE.Group();
    const leafGeo = getClusterGeometry();
    const mat = this.getLodCanopyMaterial(nodeId);

    const up = new THREE.Vector3(0, 1, 0);
    puff.position.copy(endFrame.pos).addScaledVector(endFrame.tangent, -puffScale * 0.10);
    puff.quaternion.setFromUnitVectors(up, endFrame.tangent);
    puff.scale.setScalar(puffScale);

    // Lightweight 3-tuft low-detail canopy silhouette (no shadow casting)
    for (let i = 0; i < 3; i++) {
      const az = (i / 3) * Math.PI * 2 + hashFloat(this.seed, nodeId, 80 + i) * 0.6;
      const tuft = new THREE.Mesh(leafGeo, mat);
      tuft.rotation.set(Math.cos(az) * 0.68, az, Math.sin(az) * 0.68);
      tuft.scale.setScalar(1.12);
      tuft.position.set(Math.cos(az) * 0.24, 0.10, Math.sin(az) * 0.24);
      puff.add(tuft);
    }
    this.lodCanopyGroup.add(puff);
  }

  private clearAncestorStubs(): void {
    this.ancestorLodMeshes.clear();
    while (this.lodCanopyGroup.children.length > 0) {
      this.lodCanopyGroup.remove(this.lodCanopyGroup.children[0]);
    }
    for (let i = this.ancestorStubs.children.length - 1; i >= 0; i--) {
      const obj = this.ancestorStubs.children[i];
      if (obj === this.lodCanopyGroup) continue;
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
   * - Lightweight canopy foliage clouds at unexpanded LOD tips
   * Everything uses exact cumulative rebase transforms so joints align seamlessly while staying
   * well within the camera far plane and a tight polygon budget!
   */
  private buildAncestorStubs(): void {
    this.clearAncestorStubs();
    this.lodCanopyGroup.visible = this.showFoliage;
    if (this.rebaseStack.length === 0) return;

    const MAX_ANCESTOR_LEVELS = 14;
    const MAX_LOD_BRANCHES = 120;
    const MAX_LOD_DISTANCE = 4800;
    const MAX_LOD_RADIUS = 1200;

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

      const isTrueRoot = rec.parentId === 0;
      const { targetDir, segLength, bodyRadius, endRadius, insetAlongParent } =
        this.computeBranchTransform(rec.parentId, ancStartFrame, isTrueRoot);

      // Immediate parent uses slightly higher tessellation so the seam behind focusRoot is seamless;
      // deeper ancestors use coarse low-poly LOD tubes!
      const radSegs = ancestorDist === 0 ? 10 : 7;
      const steps = ancestorDist === 0 ? 6 : 4;
      const { geometry, endFrame } = buildCurvedTube(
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
      this.ancestorLodMeshes.set(rec.parentId, { mesh, baseMaterial: baseMat, ancestorDist });
      builtCount++;

      // Enqueue all sibling limbs branching off this ancestor (excluding the path we're diving along!)
      const activeChildOnPath =
        i === stackLen - 1 ? this.focusRootId : this.rebaseStack[i + 1].parentId;
      const maxSubDepth = ancestorDist === 0 ? 3 : ancestorDist <= 2 ? 2 : 1;

      for (const sibId of this.data.getChildren(rec.parentId)) {
        if (sibId === activeChildOnPath) continue;
        const sibStart = this.computeChildStartFrame(rec.parentId, sibId, endFrame);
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
      const { targetDir, segLength, bodyRadius, endRadius, insetAlongParent } =
        this.computeBranchTransform(task.nodeId, task.startFrame, false);

      const { geometry, endFrame } = buildCurvedTube(
        task.startFrame,
        targetDir,
        segLength,
        bodyRadius,
        endRadius,
        false,
        isLeaf,
        insetAlongParent,
        6,
        3,
        1,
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
      });
      builtCount++;

      const children = this.data.getChildren(task.nodeId);
      const canExpandMore =
        !isLeaf &&
        children.length > 0 &&
        task.subDepth + 1 < task.maxSubDepth &&
        builtCount + children.length <= MAX_LOD_BRANCHES &&
        endFrame.pos.length() < MAX_LOD_DISTANCE * 0.88;

      if (canExpandMore) {
        for (const chId of children) {
          const chStart = this.computeChildStartFrame(task.nodeId, chId, endFrame);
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
        // Cap terminal or unexpanded LOD boughs with a scale-invariant low-detail foliage puff
        const puffScale = isLeaf
          ? Math.max(task.startFrame.radius * 2.2, endFrame.radius * 8.5, 1e-4)
          : Math.max(endFrame.radius * 3.8, task.startFrame.radius * 1.8, 1e-4);
        this.addLodCanopyPuff(task.nodeId, endFrame, puffScale);
      }
    }
  }

  private rebuildFromFocusRoot(
    preservedExpanded: Set<number>,
    autoExpandDepth: number,
    budgetOverride?: number,
  ): void {
    this.clearAllActive();
    this.buildAncestorStubs();

    const rootRec = this.createActiveBranch(
      this.focusRootId,
      this.data.parents[this.focusRootId],
      this.focusRootFrame,
      false,
    );

    // Always ensure the ant's current lineage stays expanded across rebases
    const antAncestors =
      this.antActiveBranchId !== null
        ? new Set<number>(this.data.getAncestors(this.antActiveBranchId))
        : null;

    // Richness-prioritized expansion so major clades form a lush visible crown,
    // while leaving budget headroom below MAX_ACTIVE_BRANCHES for newly approached forks.
    const queue: Array<{ id: number; depth: number; leaves: number }> = [
      { id: rootRec.id, depth: 0, leaves: this.data.leafCounts[rootRec.id] },
    ];
    const maxBranches = this.getMaxActiveBranches();
    const initialBudget = budgetOverride ?? this.getInitialBranchBudget();
    const autoBudget =
      budgetOverride !== undefined
        ? budgetOverride
        : preservedExpanded.size > 0
          ? Math.min(Math.max(260, initialBudget), maxBranches - 120)
          : initialBudget;

    while (queue.length > 0) {
      // Expand ant's lineage first, then preserved nodes, then richest clades
      queue.sort((a, b) => {
        const aa = antAncestors?.has(a.id) ? 1 : 0;
        const ab = antAncestors?.has(b.id) ? 1 : 0;
        if (aa !== ab) return ab - aa;
        const pa = preservedExpanded.has(a.id) ? 1 : 0;
        const pb = preservedExpanded.has(b.id) ? 1 : 0;
        if (pa !== pb) return pb - pa;
        return b.leaves - a.leaves;
      });

      const cur = queue.shift()!;
      const isAntLineage = antAncestors?.has(cur.id) ?? false;
      const isPreserved = preservedExpanded.has(cur.id);
      if (!isAntLineage && !isPreserved && cur.depth >= autoExpandDepth) continue;

      const children = this.data.getChildren(cur.id);
      if (children.length === 0) continue;
      const limit = isAntLineage || isPreserved ? maxBranches : autoBudget;
      if (!isAntLineage && this.active.size + children.length > limit) continue;

      this.expandNode(cur.id, false, isAntLineage);
      for (const ch of children) {
        queue.push({ id: ch, depth: cur.depth + 1, leaves: this.data.leafCounts[ch] });
      }
    }

    this.rebuildPickables();
    this.refreshHighlights();
    if (this.timeCutMa !== null) {
      this.applyTimeCut();
    }
  }

  private rebuildPickables(): void {
    this.pickables.length = 0;
    for (const rec of this.ancestorLodMeshes.values()) {
      this.pickables.push(rec.mesh);
    }
    for (const rec of this.active.values()) {
      this.pickables.push(rec.mesh);
      if (rec.tipObject && rec.tipObject.visible) {
        if (rec.tipObject instanceof THREE.Group) {
          for (const ch of rec.tipObject.children) this.pickables.push(ch);
        } else {
          this.pickables.push(rec.tipObject);
        }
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
  private rebaseDown(childId: number): void {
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
    this.rebaseCooldown = 0.45;
    this.syncRebaseCamPos = true;
    this.emitStatus();
  }

  /**
   * Seamless Zoom-Out Rebase: restores previous focusRoot from `rebaseStack`.
   */
  private rebaseUp(): void {
    const top = this.rebaseStack.pop();
    if (!top) return;

    const preserved = new Set<number>([top.parentId]);
    for (const r of this.active.values()) {
      if (r.expanded) preserved.add(r.id);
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

    this.rebuildFromFocusRoot(preserved, 3);
    this.rebaseCooldown = 0.45;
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
  ): void {
    this.lastElapsed = elapsed;
    if (this.rebaseCooldown > 0) this.rebaseCooldown = Math.max(0, this.rebaseCooldown - dt);

    // 1. Animate sprouting branches, wind-swaying foliage, and smooth parting cross-fade on canopy puffs
    const swayAxis = new THREE.Vector3(1, 0, 0.5).normalize();
    const swayQuat = new THREE.Quaternion();
    for (const rec of this.active.values()) {
      if (!rec.mesh.visible) continue;
      if (this.timeCutMa === null && rec.growProgress < 1.0) {
        rec.growProgress = Math.min(1.0, rec.growProgress + dt * 3.0);
        const eased = 1 - Math.pow(1 - rec.growProgress, 3);
        rec.mesh.scale.setScalar(eased);
      }

      if (rec.tipObject) {
        const isLeaf = this.data.isLeaf(rec.id);
        if (isLeaf) {
          if (rec.tipObject.visible) {
            const angle = Math.sin(elapsed * 1.55 + rec.id * 0.9) * 0.08;
            swayQuat.setFromAxisAngle(swayAxis, angle);
            rec.tipObject.quaternion.copy(rec.tipBaseQuat).multiply(swayQuat);
            rec.tipObject.scale.setScalar(rec.tipBaseScale * rec.growProgress);
          }
        } else if (rec.tipMaterial) {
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
            rec.tipMaterial.opacity = rec.tipOpacity;
            rec.tipMaterial.alphaTest = THREE.MathUtils.lerp(0.05, 0.25, rec.tipOpacity);
            rec.tipMaterial.depthWrite = rec.tipOpacity > 0.85;
            rec.tipObject.visible = rec.tipOpacity > 0.02 && this.showFoliage;
          }

          if (rec.tipObject.visible) {
            const angle = Math.sin(elapsed * 1.25 + rec.id * 0.7) * 0.06;
            swayQuat.setFromAxisAngle(swayAxis, angle);
            rec.tipObject.quaternion.copy(rec.tipBaseQuat).multiply(swayQuat);
            // Gently expands outward like parting foliage as it dissolves away
            const partScale = 1.0 + (1.0 - rec.tipOpacity) * 0.38;
            rec.tipObject.scale.setScalar(rec.tipBaseScale * rec.growProgress * partScale);
          }
        }
      }
    }

    // 2. Advance animated Dive-to-Species tunnel or Victory Zoom-Out if active
    if (this.zoomOutActive) {
      this.updateVictoryZoomOut(dt, camera, orbitTarget);
    } else if (this.diveQueue !== null && this.diveTargetId !== null) {
      this.updateDive(dt, camera, orbitTarget);
    }

    // 3. Screen-space bud blooming & distant twig folding
    if (!skipAutoRebase) {
      this.antActiveBranchId = null;
    }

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

    const camPos = camera.position;
    let expandCandidate: { id: number; score: number } | null = null;
    let collapseCandidate: { id: number; score: number } | null = null;
    let lowestExpanded: { id: number; score: number } | null = null;

    for (const rec of this.active.values()) {
      if (this.data.isLeaf(rec.id)) continue;
      const inCooldown = (this.lodCooldownUntil.get(rec.id) ?? 0) > elapsed;
      if (inCooldown) continue;

      const dist = Math.max(0.5, camPos.distanceTo(rec.endFrame.pos));
      const screenRatio = (rec.endFrame.radius * 2.0) / dist;

      if (!rec.expanded) {
        if (screenRatio > EXPAND_SCREEN_RATIO) {
          if (!expandCandidate || screenRatio > expandCandidate.score) {
            expandCandidate = { id: rec.id, score: screenRatio };
          }
        }
      } else if (!protectedForLod.has(rec.id)) {
        if (!lowestExpanded || screenRatio < lowestExpanded.score) {
          lowestExpanded = { id: rec.id, score: screenRatio };
        }
        if (screenRatio < COLLAPSE_SCREEN_RATIO) {
          if (!collapseCandidate || screenRatio < collapseCandidate.score) {
            collapseCandidate = { id: rec.id, score: screenRatio };
          }
        }
      }
    }

    // Skip screen-space blooming while actively zooming out
    if (!this.zoomOutActive) {
      if (collapseCandidate) {
        this.collapseNode(collapseCandidate.id);
      }
      if (expandCandidate) {
        if (this.data.needsStreaming(expandCandidate.id)) {
          this.callbacks.onRequestStreamExpand?.(expandCandidate.id);
        }
        const needed = this.data.getChildren(expandCandidate.id).length;
        const maxBranches = this.getMaxActiveBranches();
        if (needed > 0) {
          if (this.active.size + needed <= maxBranches) {
            this.expandNode(expandCandidate.id, true);
          } else if (
            lowestExpanded &&
            lowestExpanded.score < expandCandidate.score * 0.30
          ) {
            // Evict only a dramatically smaller/farther sibling (3.3x hysteresis prevents pop thrashing!)
            this.collapseNode(lowestExpanded.id);
            if (this.active.size + needed <= maxBranches) {
              this.expandNode(expandCandidate.id, true);
            }
          }
        }
      }
    }

    // 4. Seamless floating-origin scale rebasing (automatic on manual zoom/fly; Ant mode & victory zoom-out drive their own)
    if (!skipAutoRebase && this.rebaseCooldown <= 0 && this.diveQueue === null && !this.zoomOutActive) {
      this.checkAutoRebase(camPos, orbitTarget);
    }

    // 5. Screen-space decluttered 3D labels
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
      const distAlong = ray.direction.dot(
        new THREE.Vector3().subVectors(pt, ray.origin),
      );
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

  private checkAutoRebase(camPos: THREE.Vector3, orbitTarget: THREE.Vector3): void {
    // Sync baseline after any rebase so transforming camera coordinates never self-triggers another rebase
    if (this.syncRebaseCamPos) {
      this.lastRebaseCheckCamPos.copy(camPos);
      this.syncRebaseCamPos = false;
      return;
    }

    // Only auto-rebase when the user is actively moving/zooming the camera
    if (camPos.distanceToSquared(this.lastRebaseCheckCamPos) < 0.04) return;
    this.lastRebaseCheckCamPos.copy(camPos);

    const focusRec = this.active.get(this.focusRootId);
    if (!focusRec) return;

    // 1. Zoom-Out Rebase: user pulled back far from current focusRoot
    const distFromOrigin = camPos.distanceTo(focusRec.midPos);
    if (this.rebaseStack.length > 0 && distFromOrigin > 245) {
      this.rebaseUp();
      return;
    }

    // 2. Zoom-In Rebase: whenever user zooms close to ANY deeper active branch
    //    (whether via scroll-wheel toward a bud or flying forward), promote the
    //    direct child of focusRoot leading toward that branch!
    const directChildren = this.data.getChildren(this.focusRootId);
    if (directChildren.length === 0) return;

    let bestTargetNode: ActiveBranch | null = null;
    let bestScore = Infinity;

    for (const rec of this.active.values()) {
      if (rec.id === this.focusRootId || rec.parentId === this.focusRootId) continue;
      const dCam = camPos.distanceTo(rec.endFrame.pos);
      const dTarget = orbitTarget.distanceTo(rec.endFrame.pos);
      const score = Math.min(dCam, dTarget * 1.1);
      if (score < bestScore) {
        bestScore = score;
        bestTargetNode = rec;
      }
    }

    if (!bestTargetNode) return;

    const camToTarget = camPos.distanceTo(orbitTarget);
    const camToNode = camPos.distanceTo(bestTargetNode.endFrame.pos);
    const zoomedClose =
      camToTarget < 52 ||
      camToNode < Math.max(34, bestTargetNode.startFrame.radius * 11.5);

    if (!zoomedClose) return;

    // Walk up from bestTargetNode to find which direct child of focusRoot owns it
    let cur = bestTargetNode.id;
    while (cur >= 0 && this.data.parents[cur] !== this.focusRootId) {
      cur = this.data.parents[cur];
    }
    if (cur >= 0 && cur !== this.focusRootId && !this.data.isLeaf(cur)) {
      const childRec = this.active.get(cur);
      if (!childRec) return;
      // Hysteresis check: only rebase down if the post-rebase distance from the new
      // focusRoot stays comfortably inside 155 (well below the 245 zoom-out threshold),
      // making rebaseDown <-> rebaseUp ping-pong oscillation impossible!
      const scaleFactor = BASE_RADIUS / Math.max(0.001, childRec.startFrame.radius);
      const postRebaseDist = camPos.distanceTo(childRec.midPos) * scaleFactor;
      if (postRebaseDist >= 155) return;
      this.rebaseDown(cur);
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
    if (mode === 'off') {
      for (const rec of this.active.values()) {
        if (rec.label) rec.label.sprite.visible = false;
      }
      return;
    }

    const halfFovTan = Math.tan(THREE.MathUtils.degToRad(camera.fov * 0.5));
    interface Cand {
      label: FractalLabel;
      dist: number;
      priority: number;
      sx: number;
      sy: number;
      targetPx: number;
      alpha: number;
    }
    const candidates: Cand[] = [];

    for (const rec of this.active.values()) {
      const l = rec.label;
      if (!l) continue;
      if (!rec.mesh.visible) {
        l.sprite.visible = false;
        continue;
      }

      const dist = camera.position.distanceTo(l.worldPos);
      this.tmpProj.copy(l.worldPos).project(camera);

      if (
        this.tmpProj.z < -1 ||
        this.tmpProj.z > 1 ||
        Math.abs(this.tmpProj.x) > 1.05 ||
        Math.abs(this.tmpProj.y) > 1.05
      ) {
        l.sprite.visible = false;
        continue;
      }

      const isPriority = priorityIds.has(l.nodeId);
      let alpha = 1.0;
      if (mode === 'lod' && !isPriority) {
        alpha = 1 - THREE.MathUtils.smoothstep(dist, 340, 720);
        if (alpha < 0.08) {
          l.sprite.visible = false;
          continue;
        }
      }

      const distT = THREE.MathUtils.clamp((dist - 20) / 240, 0, 1);
      const targetPx = l.isLeaf
        ? THREE.MathUtils.lerp(22, 16, distT)
        : THREE.MathUtils.lerp(25, 18, distT);

      const sx = (this.tmpProj.x * 0.5 + 0.5) * viewW;
      const sy = (-this.tmpProj.y * 0.5 + 0.5) * viewH;
      const priority = isPriority ? 0 : l.isBud ? 1 : 2;
      candidates.push({ label: l, dist, priority, sx, sy, targetPx, alpha });
    }

    // Prioritize selected/MRCA -> richest canopy buds -> nearest labels
    candidates.sort((a, b) => {
      if (a.priority !== b.priority) return a.priority - b.priority;
      if (a.priority === 1) {
        const diff = this.data.leafCounts[b.label.nodeId] - this.data.leafCounts[a.label.nodeId];
        if (diff !== 0) return diff;
      }
      return a.dist - b.dist;
    });

    const padX = 8;
    const padY = 6;

    for (const c of candidates) {
      const l = c.label;
      const hw = c.targetPx * l.aspect * 0.5 + padX;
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
          l.sprite.visible = false;
          continue;
        }
      }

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
    for (const m of this.tintedBarkPool.values()) m.dispose();
    for (const m of this.lodBarkMatPool.values()) m.dispose();
    for (const m of this.leafMatPool.values()) m.dispose();
    for (const m of this.lodCanopyMatPool.values()) m.dispose();
    this.tintedBarkPool.clear();
    this.lodBarkMatPool.clear();
    this.leafMatPool.clear();
    this.lodCanopyMatPool.clear();
  }
}
