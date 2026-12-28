import * as THREE from 'three';
import { Clade, collectClades, getAncestors, getMaxDepth } from './phylo';
import { SeededRng } from './rng';
import { createFoliageSystem, FoliageSystem, FoliageTip } from './foliage';
import {
  CrawlBranch,
  CrawlTreeAdapter,
  CurveSampleParams,
  estimateCurveLength,
  sampleBranchCurve,
} from './crawlAdapter';
import {
  confidenceToSpanishMossParams,
  createSpanishMossBarkMaterial,
  SpanishMossBranchSpec,
  SpanishMossSystem,
} from './phylogenomics';

/**
 * Right-handed orthonormal frame along a branch:
 *   uAxis × vAxis === tangent
 */
interface BranchFrame {
  pos: THREE.Vector3;
  tangent: THREE.Vector3;
  uAxis: THREE.Vector3;
  vAxis: THREE.Vector3;
  radius: number;
  vCoord: number;
}

export type LengthMode = 'organic' | 'branchLength';
export type ThicknessMode = 'depth' | 'richness';
export type ColorMode = 'bark' | 'clade' | 'confidence' | 'moss';
export type LabelMode = 'lod' | 'all' | 'off';

export interface TreeBuildOptions {
  seed: number;
  lengthMode: LengthMode;
  thicknessMode: ThicknessMode;
  colorMode: ColorMode;
  showFoliage: boolean;
}

export interface BranchRecord {
  clade: Clade;
  mesh: THREE.Mesh;
  baseMaterial: THREE.MeshStandardMaterial;
  startPos: THREE.Vector3;
  midPos: THREE.Vector3;
  endPos: THREE.Vector3;
  endTangent: THREE.Vector3;
  endRadius: number;
  curveParams: CurveSampleParams;
}

export interface ScreenBox {
  minX: number;
  maxX: number;
  minY: number;
  maxY: number;
}

export interface LabelEntry {
  cladeId: number;
  clade: Clade;
  text: string;
  sprite: THREE.Sprite | null;
  material: THREE.SpriteMaterial | null;
  kind: 'leaf' | 'clade';
  worldPos: THREE.Vector3;
  aspect: number;
}

export interface LineageWaypoint {
  clade: Clade;
  pos: THREE.Vector3;
  tangent: THREE.Vector3;
  radius: number;
}

export interface BuiltTree {
  group: THREE.Group;
  rootClade: Clade;
  pickables: THREE.Object3D[];
  branches: Map<number, BranchRecord>;
  labels: LabelEntry[];
  foliage: FoliageSystem;
  primitiveCount: number;
  getLineageWaypoints: (clade: Clade) => LineageWaypoint[];
  createCrawlAdapter: () => CrawlTreeAdapter;
  updateLabelLod: (
    camera: THREE.PerspectiveCamera,
    viewW: number,
    viewH: number,
    mode: LabelMode,
    priorityIds: Set<number>,
    occupiedBoxes: ScreenBox[],
  ) => void;
  dispose: () => void;
}

const RADIAL_SEGMENTS = 12;
const CURVE_STEPS = 5;
const U_REPEATS = 2;

function confidenceToHex(confidence: number | null): string {
  if (confidence === null) return '#8b7e74';
  const norm = confidence > 1 ? confidence / 100 : confidence;
  if (norm >= 0.9) return '#22c55e'; // strong emerald
  if (norm >= 0.75) return '#84cc16'; // solid lime
  if (norm >= 0.55) return '#f59e0b'; // moderate amber
  return '#ef4444'; // weak support red
}

function materializeLabelSprite(
  entry: LabelEntry,
  texturesToDispose: THREE.Texture[],
  materialsToDispose: THREE.Material[],
): THREE.Sprite {
  if (entry.sprite) return entry.sprite;
  const { text, clade, kind, worldPos } = entry;
  const canvas = document.createElement('canvas');
  const ctx = canvas.getContext('2d')!;

  // High-DPI canvas typography for razor-sharp rendering at compact screen sizes
  const fontSize = kind === 'clade' ? 46 : 40;
  const paddingX = kind === 'clade' ? 28 : 22;
  const paddingY = kind === 'clade' ? 16 : 12;
  const font = `${kind === 'clade' ? 700 : 600} ${fontSize}px system-ui, -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif`;

  ctx.font = font;
  const textWidth = Math.ceil(ctx.measureText(text).width);
  canvas.width = Math.max(80, textWidth + paddingX * 2);
  canvas.height = fontSize + paddingY * 2;

  ctx.font = font;
  ctx.textAlign = 'center';
  ctx.textBaseline = 'middle';

  const w = canvas.width;
  const h = canvas.height;
  const radius = h * 0.42;

  if (kind === 'clade') {
    ctx.fillStyle = 'rgba(10, 16, 28, 0.90)';
    ctx.beginPath();
    ctx.roundRect(2, 2, w - 4, h - 4, radius);
    ctx.fill();
    ctx.strokeStyle = clade.groupColor;
    ctx.lineWidth = 4;
    ctx.stroke();
    ctx.fillStyle = '#f8fafc';
  } else {
    ctx.fillStyle = 'rgba(10, 16, 28, 0.84)';
    ctx.beginPath();
    ctx.roundRect(1.5, 1.5, w - 3, h - 3, radius);
    ctx.fill();
    ctx.strokeStyle = 'rgba(203, 213, 225, 0.28)';
    ctx.lineWidth = 2.5;
    ctx.stroke();
    ctx.fillStyle = '#f8fafc';
  }

  ctx.fillText(text, w / 2, h / 2 + 1);

  const texture = new THREE.CanvasTexture(canvas);
  texture.colorSpace = THREE.SRGBColorSpace;
  texture.minFilter = THREE.LinearFilter;
  texture.magFilter = THREE.LinearFilter;
  texture.generateMipmaps = false;
  texturesToDispose.push(texture);

  const material = new THREE.SpriteMaterial({
    map: texture,
    transparent: true,
    depthTest: false,
    depthWrite: false,
    fog: false,
    toneMapped: false,
    opacity: 1,
  });
  materialsToDispose.push(material);

  const sprite = new THREE.Sprite(material);
  sprite.position.copy(worldPos);
  const aspect = canvas.width / canvas.height;
  sprite.scale.set(2.0 * aspect, 2.0, 1);
  sprite.userData = { clade, isLeafLabel: kind === 'leaf', isCladeLabel: kind === 'clade' };

  entry.sprite = sprite;
  entry.material = material;
  entry.aspect = aspect;
  return sprite;
}

function createLazyLabelEntry(
  text: string,
  position: THREE.Vector3,
  clade: Clade,
  kind: 'leaf' | 'clade',
): LabelEntry {
  const approxAspect = THREE.MathUtils.clamp(text.length * 0.34 + 0.85, 1.4, 14.0);
  return {
    cladeId: clade.id,
    clade,
    text,
    sprite: null,
    material: null,
    kind,
    worldPos: position.clone(),
    aspect: approxAspect,
  };
}

function pickSiblingDirections(
  parentFrame: BranchFrame,
  siblingCount: number,
  azimuthOffset: number,
  rng: SeededRng,
): THREE.Vector3[] {
  const dirs: THREE.Vector3[] = [];
  if (siblingCount <= 0) return dirs;

  if (siblingCount === 1) {
    const az = rng.range(0, Math.PI * 2);
    const spreadAngle = THREE.MathUtils.degToRad(rng.range(10, 22));
    const radial = new THREE.Vector3()
      .addScaledVector(parentFrame.uAxis, Math.cos(az))
      .addScaledVector(parentFrame.vAxis, Math.sin(az));
    const dir = new THREE.Vector3()
      .addScaledVector(parentFrame.tangent, Math.cos(spreadAngle))
      .addScaledVector(radial, Math.sin(spreadAngle))
      .normalize();
    dirs.push(dir);
    return dirs;
  }

  // Lift fork axis gently before fanning so lower children don't fold back into upper children
  const forkAxis = parentFrame.tangent.clone().normalize();
  if (forkAxis.y < 0.45) {
    forkAxis.lerp(new THREE.Vector3(0, 1, 0), 0.25).normalize();
  }
  const qAxis = new THREE.Quaternion().setFromUnitVectors(parentFrame.tangent, forkAxis);
  const axisU = parentFrame.uAxis.clone().applyQuaternion(qAxis);
  axisU.addScaledVector(forkAxis, -axisU.dot(forkAxis));
  if (axisU.lengthSq() < 1e-6) axisU.set(1, 0, 0).addScaledVector(forkAxis, -forkAxis.x);
  axisU.normalize();
  const axisV = new THREE.Vector3().crossVectors(forkAxis, axisU).normalize();

  const sector = (Math.PI * 2) / siblingCount;
  const minY = parentFrame.pos.y < 22 ? 0.14 : -0.18;

  for (let i = 0; i < siblingCount; i++) {
    const jitter = rng.range(-0.5, 0.5) * sector * 0.22;
    const azimuth = azimuthOffset + i * sector + jitter;
    const spreadAngle = THREE.MathUtils.degToRad(rng.range(34, 52));
    const radial = new THREE.Vector3()
      .addScaledVector(axisU, Math.cos(azimuth))
      .addScaledVector(axisV, Math.sin(azimuth));
    const dir = new THREE.Vector3()
      .addScaledVector(forkAxis, Math.cos(spreadAngle))
      .addScaledVector(radial, Math.sin(spreadAngle))
      .normalize();
    if (dir.y < minY) {
      dir.y = minY;
      dir.normalize();
    }
    dirs.push(dir);
  }

  // Guaranteed minimum pairwise angular separation between sibling limbs
  const minAngleRad = THREE.MathUtils.degToRad(
    siblingCount === 2 ? 48 : siblingCount === 3 ? 40 : 32,
  );
  const maxCos = Math.cos(minAngleRad);
  const diff = new THREE.Vector3();
  const push = new THREE.Vector3();

  for (let iter = 0; iter < 6; iter++) {
    let any = false;
    for (let i = 0; i < siblingCount; i++) {
      for (let j = i + 1; j < siblingCount; j++) {
        const dot = THREE.MathUtils.clamp(dirs[i].dot(dirs[j]), -1, 1);
        if (dot <= maxCos) continue;
        any = true;
        const halfDeficit = (minAngleRad - Math.acos(dot)) * 0.55;
        diff.subVectors(dirs[i], dirs[j]);
        if (diff.lengthSq() < 1e-6) diff.copy(axisU);

        push.copy(diff).addScaledVector(dirs[i], -diff.dot(dirs[i]));
        if (push.lengthSq() > 1e-8) {
          dirs[i].addScaledVector(push.normalize(), Math.sin(halfDeficit)).normalize();
        }
        push.copy(diff).negate().addScaledVector(dirs[j], diff.dot(dirs[j]));
        if (push.lengthSq() > 1e-8) {
          dirs[j].addScaledVector(push.normalize(), Math.sin(halfDeficit)).normalize();
        }
      }
    }
    if (!any) break;
  }

  return dirs;
}

function buildCurvedBranchGeometry(
  startFrame: BranchFrame,
  targetDir: THREE.Vector3,
  segLength: number,
  bodyRadius: number,
  endRadius: number,
  isRootTrunk: boolean,
  isLeaf: boolean,
): {
  geometry: THREE.BufferGeometry;
  endFrame: BranchFrame;
  midPos: THREE.Vector3;
  curveParams: CurveSampleParams;
  triangleCount: number;
} {
  // Tuck every non-root child smoothly inside its parent's rounded bark knot so joints are 100% seamless!
  const insetAlongParent = isRootTrunk
    ? 0
    : Math.min(segLength * 0.22, Math.max(startFrame.radius * 0.55, 0.25));
  const p0 = startFrame.pos.clone().addScaledVector(startFrame.tangent, -insetAlongParent);
  const p1 = startFrame.pos.clone().addScaledVector(startFrame.tangent, segLength * 0.45);
  const p2 = startFrame.pos.clone().addScaledVector(targetDir, segLength);
  if (p2.y < 2.5) {
    p2.y = 2.5;
  }

  // Midpoint on quadratic Bézier at t = 0.5
  const midPos = new THREE.Vector3()
    .addScaledVector(p0, 0.25)
    .addScaledVector(p1, 0.5)
    .addScaledVector(p2, 0.25);

  const stride = RADIAL_SEGMENTS + 1;
  const ringCount = CURVE_STEPS + 1;

  const positions: number[] = [];
  const normals: number[] = [];
  const uvs: number[] = [];
  const indices: number[] = [];

  const curTangent = startFrame.tangent.clone();
  const curU = startFrame.uAxis.clone();
  const curV = startFrame.vAxis.clone();
  const prevPos = p0.clone();
  let curVCoord = startFrame.vCoord;

  const tmpPos = new THREE.Vector3();
  const tmpTan = new THREE.Vector3();
  const tmpQuat = new THREE.Quaternion();
  const tmpNormal = new THREE.Vector3();
  const tmpVert = new THREE.Vector3();
  const d0 = new THREE.Vector3().subVectors(p1, p0);
  const d1 = new THREE.Vector3().subVectors(p2, p1);

  for (let step = 0; step < ringCount; step++) {
    const t = step / CURVE_STEPS;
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
      tmpTan.copy(curTangent);
    } else {
      tmpTan.normalize();
    }

    if (step > 0) {
      const arcStep = tmpPos.distanceTo(prevPos);
      const localRadius = THREE.MathUtils.lerp(startFrame.radius, endRadius, t);
      const tileScale = Math.max(4.5, localRadius * 3.8);
      curVCoord += arcStep / tileScale;

      tmpQuat.setFromUnitVectors(curTangent, tmpTan);
      curU.applyQuaternion(tmpQuat);
      curU.addScaledVector(tmpTan, -curU.dot(tmpTan)).normalize();
      curV.crossVectors(tmpTan, curU).normalize();
      curTangent.copy(tmpTan);
    }

    prevPos.copy(tmpPos);

    // Smooth collar at base (t = 0..0.28) flowing seamlessly from parent girth into continuous taper
    const collarBlend = THREE.MathUtils.smoothstep(t, 0, 0.28);
    const collared = THREE.MathUtils.lerp(startFrame.radius, bodyRadius, collarBlend);
    let ringRadius = THREE.MathUtils.lerp(collared, endRadius, t);
    if (isRootTrunk && t < 0.35) {
      const flareT = 1 - t / 0.35;
      ringRadius *= 1 + 0.32 * flareT * flareT;
    }
    ringRadius = Math.max(0.18, ringRadius);

    for (let i = 0; i <= RADIAL_SEGMENTS; i++) {
      const theta = (i / RADIAL_SEGMENTS) * Math.PI * 2;
      const cosT = Math.cos(theta);
      const sinT = Math.sin(theta);

      tmpNormal
        .set(0, 0, 0)
        .addScaledVector(curU, cosT)
        .addScaledVector(curV, sinT)
        .normalize();

      tmpVert.copy(tmpPos).addScaledVector(tmpNormal, ringRadius);

      positions.push(tmpVert.x, tmpVert.y, tmpVert.z);
      normals.push(tmpNormal.x, tmpNormal.y, tmpNormal.z);
      uvs.push((i / RADIAL_SEGMENTS) * U_REPEATS, curVCoord);
    }
  }

  for (let step = 0; step < CURVE_STEPS; step++) {
    const row0 = step * stride;
    const row1 = (step + 1) * stride;
    for (let i = 0; i < RADIAL_SEGMENTS; i++) {
      const a = row0 + i;
      const b = row0 + i + 1;
      const c = row1 + i + 1;
      const d = row1 + i;
      indices.push(a, b, c, a, c, d);
    }
  }

  let triangleCount = CURVE_STEPS * RADIAL_SEGMENTS * 2;

  // Smooth rounded hemispherical bark dome at the end of EVERY branch (no open hollow pipes or fork gaps!)
  const domeRings = isLeaf ? 1 : 2;
  let prevRow = CURVE_STEPS * stride;
  const clampedEndR = Math.max(0.18, endRadius);
  const tmpRadDir = new THREE.Vector3();
  const domeCenter = new THREE.Vector3();
  for (let dr = 1; dr <= domeRings; dr++) {
    const phi = (dr / domeRings) * (Math.PI * 0.5);
    const cosPhi = Math.cos(phi);
    const sinPhi = Math.sin(phi);
    const ringR = cosPhi * clampedEndR;
    const axial = sinPhi * clampedEndR * (isLeaf ? 1.1 : 0.78);
    domeCenter.copy(p2).addScaledVector(curTangent, axial);
    const domeV = curVCoord + axial / Math.max(4.5, clampedEndR * 3.8);
    const curRow = positions.length / 3;

    for (let i = 0; i <= RADIAL_SEGMENTS; i++) {
      const theta = (i / RADIAL_SEGMENTS) * Math.PI * 2;
      tmpRadDir
        .set(0, 0, 0)
        .addScaledVector(curU, Math.cos(theta))
        .addScaledVector(curV, Math.sin(theta));
      tmpNormal
        .copy(tmpRadDir)
        .multiplyScalar(cosPhi)
        .addScaledVector(curTangent, sinPhi)
        .normalize();
      tmpVert.copy(domeCenter).addScaledVector(tmpRadDir, ringR);
      positions.push(tmpVert.x, tmpVert.y, tmpVert.z);
      normals.push(tmpNormal.x, tmpNormal.y, tmpNormal.z);
      uvs.push((i / RADIAL_SEGMENTS) * U_REPEATS, domeV);
    }

    for (let i = 0; i < RADIAL_SEGMENTS; i++) {
      const a = prevRow + i;
      const b = prevRow + i + 1;
      const c = curRow + i + 1;
      const d = curRow + i;
      indices.push(a, b, c, a, c, d);
    }
    triangleCount += RADIAL_SEGMENTS * 2;
    prevRow = curRow;
  }

  const geometry = new THREE.BufferGeometry();
  geometry.setAttribute('position', new THREE.Float32BufferAttribute(positions, 3));
  geometry.setAttribute('normal', new THREE.Float32BufferAttribute(normals, 3));
  geometry.setAttribute('uv', new THREE.Float32BufferAttribute(uvs, 2));
  geometry.setIndex(indices);

  const endFrame: BranchFrame = {
    pos: p2.clone(),
    tangent: curTangent.clone(),
    uAxis: curU.clone(),
    vAxis: curV.clone(),
    radius: clampedEndR,
    vCoord: curVCoord,
  };

  const curveParams: CurveSampleParams = {
    p0: p0.clone(),
    p1: p1.clone(),
    p2: p2.clone(),
    startTangent: startFrame.tangent.clone(),
    startU: startFrame.uAxis.clone(),
    startRadius: startFrame.radius,
    bodyRadius,
    endRadius: clampedEndR,
    isRootBase: isRootTrunk,
  };

  return { geometry, endFrame, midPos, curveParams, triangleCount };
}

export function buildFractalTree(
  rootClade: Clade,
  baseBarkMaterial: THREE.MeshStandardMaterial,
  options: TreeBuildOptions,
  origin: THREE.Vector3 = new THREE.Vector3(0, 0, 0),
): BuiltTree {
  const rng = new SeededRng(options.seed);
  const group = new THREE.Group();
  group.name = `Tree(${rootClade.name || 'Root'})`;
  group.position.copy(origin);

  const pickables: THREE.Object3D[] = [];
  const branches = new Map<number, BranchRecord>();
  const labels: LabelEntry[] = [];
  const foliageTips: FoliageTip[] = [];
  const geometriesToDispose: THREE.BufferGeometry[] = [];
  const texturesToDispose: THREE.Texture[] = [];
  const materialsToDispose: THREE.Material[] = [];

  // Pool tinted materials by hex color (or moss bucket) so we only create ~12 materials max
  const tintedMatPool = new Map<string, THREE.MeshStandardMaterial>();
  const mossTimeUniform = { value: 0 };
  function getBranchMaterial(clade: Clade): THREE.MeshStandardMaterial {
    if (options.colorMode === 'bark') return baseBarkMaterial;

    if (options.colorMode === 'moss') {
      const conf = clade.confidence;
      const { discordance } = confidenceToSpanishMossParams(conf);
      if (discordance <= 0.01) return baseBarkMaterial;
      const pct = conf === null ? -1 : Math.round((conf > 1 ? conf : conf * 100) / 5) * 5;
      const key = `moss:${pct}`;
      let mat = tintedMatPool.get(key);
      if (!mat) {
        mat = createSpanishMossBarkMaterial(baseBarkMaterial, discordance, mossTimeUniform);
        tintedMatPool.set(key, mat);
        materialsToDispose.push(mat);
      }
      return mat;
    }

    const hex =
      options.colorMode === 'clade'
        ? clade.groupColor
        : confidenceToHex(clade.confidence);

    let mat = tintedMatPool.get(hex);
    if (!mat) {
      mat = baseBarkMaterial.clone();
      const tint = new THREE.Color(hex);
      // Blend bark color with data color so wood grain stays legible
      mat.color = new THREE.Color(0xffffff).lerp(tint, 0.72);
      mat.emissive = tint.clone();
      mat.emissiveIntensity = options.colorMode === 'confidence' ? 0.14 : 0.08;
      tintedMatPool.set(hex, mat);
      materialsToDispose.push(mat);
    }
    return mat;
  }

  const depth = Math.max(2, getMaxDepth(rootClade));
  const totalLeaves = Math.max(1, rootClade.leafCount);
  const baseTrunkRadius = THREE.MathUtils.clamp(3.6 + Math.sqrt(totalLeaves) * 0.55, 4.4, 11.5);
  // Gentle botanical taper per level so outer branches stay sturdy rather than collapsing into wires
  const depthTaper = Math.pow(0.24, 1 / Math.max(3, depth));

  // Compute median positive branch_length for evolutionary length normalization
  const allBranchLengths = collectClades(rootClade)
    .map((c) => c.branchLength)
    .filter((v): v is number => v !== null && v > 0)
    .sort((a, b) => a - b);
  const medianBranchLen =
    allBranchLengths.length > 0
      ? allBranchLengths[Math.floor(allBranchLengths.length / 2)]
      : 1;

  // Decide which major internal clades earn a mid-range canopy signpost label
  const majorCladeThreshold = Math.max(4, Math.floor(totalLeaves * 0.08));
  const labeledInternalNames = new Set<string>();

  let primitiveCount = 0;

  function computeRichnessRadius(clade: Clade): number {
    // Da Vinci pipe-model scaling: cross-section scales gracefully with descendant species count
    const ratio = Math.pow(clade.leafCount / totalLeaves, 0.44);
    return Math.max(0.42, baseTrunkRadius * ratio);
  }

  function recurse(
    clade: Clade,
    startFrame: BranchFrame,
    targetDir: THREE.Vector3,
    level: number,
    isRootTrunk: boolean,
  ): void {
    const isLeaf = clade.children.length === 0;

    // Proportional baseline limb length coupled to current branch thickness (prevents wispy 80:1 wires!)
    const radiusBaselineLen = isRootTrunk
      ? Math.max(18, baseTrunkRadius * 4.2)
      : THREE.MathUtils.clamp(startFrame.radius * 4.6, 5.5, 34);

    // Segment length: organic vs data-driven branch_length
    let segLength: number;
    if (
      options.lengthMode === 'branchLength' &&
      clade.branchLength !== null &&
      clade.branchLength > 0
    ) {
      const normalized = clade.branchLength / Math.max(1e-5, medianBranchLen);
      // Preserve evolutionary proportions while staying scaled to limb thickness
      const scaled = Math.pow(THREE.MathUtils.clamp(normalized, 0.22, 6.0), 0.52);
      segLength = THREE.MathUtils.clamp(radiusBaselineLen * scaled, 4.5, radiusBaselineLen * 2.1);
    } else {
      segLength = radiusBaselineLen * (isRootTrunk ? 1.0 : rng.range(0.86, 1.14));
    }

    // End radius: sturdy botanical taper vs Da Vinci species richness
    let endRadius: number;
    if (options.thicknessMode === 'richness') {
      if (isLeaf) {
        endRadius = Math.max(0.24, startFrame.radius * 0.58);
      } else {
        const maxChildRadius = clade.children.reduce(
          (acc, ch) => Math.max(acc, computeRichnessRadius(ch)),
          0.42,
        );
        endRadius = THREE.MathUtils.clamp(
          maxChildRadius * 1.06,
          0.38,
          startFrame.radius * 0.92,
        );
      }
    } else {
      const targetNext = Math.max(0.36, baseTrunkRadius * Math.pow(depthTaper, level + 1));
      endRadius = isLeaf
        ? Math.max(0.24, startFrame.radius * 0.56)
        : Math.min(startFrame.radius * 0.9, Math.max(0.36, targetNext));
    }

    const bodyRadius = isLeaf
      ? Math.max(0.24, startFrame.radius * 0.78)
      : Math.max(0.32, startFrame.radius * 0.92);

    const { geometry, endFrame, midPos, curveParams, triangleCount } = buildCurvedBranchGeometry(
      startFrame,
      targetDir,
      segLength,
      bodyRadius,
      endRadius,
      isRootTrunk,
      isLeaf,
    );

    geometriesToDispose.push(geometry);
    const mat = getBranchMaterial(clade);
    const mesh = new THREE.Mesh(geometry, mat);
    mesh.castShadow = true;
    mesh.receiveShadow = true;
    mesh.userData = { clade, isBranch: true };

    group.add(mesh);
    pickables.push(mesh);
    branches.set(clade.id, {
      clade,
      mesh,
      baseMaterial: mat,
      startPos: startFrame.pos.clone(),
      midPos: midPos.clone(),
      endPos: endFrame.pos.clone(),
      endTangent: endFrame.tangent.clone(),
      endRadius: endFrame.radius,
      curveParams: { ...curveParams, worldOffset: origin.clone() },
    });
    primitiveCount += triangleCount;

    if (!isLeaf) {
      // Optional canopy signpost label for notable named internal clades
      if (
        !isRootTrunk &&
        clade.name &&
        clade.leafCount >= majorCladeThreshold &&
        clade.children.length >= 2 &&
        !labeledInternalNames.has(clade.name)
      ) {
        labeledInternalNames.add(clade.name);
        // Anchor internal clade signpost directly over THIS branch's midpoint (never past the fork onto a child!)
        const midRadius = (startFrame.radius + endFrame.radius) * 0.5;
        const labelPos = midPos
          .clone()
          .add(new THREE.Vector3(0, midRadius * 1.1 + 1.4, 0));
        const entry = createLazyLabelEntry(clade.name, labelPos, clade, 'clade');
        labels.push(entry);
      }

      const azimuthOffset = rng.range(0, Math.PI * 2);
      const count = clade.children.length;
      const childDirs = pickSiblingDirections(endFrame, count, azimuthOffset, rng);
      for (let i = 0; i < count; i++) {
        const child = clade.children[i];
        const childDir = childDirs[i];
        const childStartFrame: BranchFrame =
          options.thicknessMode === 'richness'
            ? {
                ...endFrame,
                radius: Math.min(endFrame.radius, Math.max(0.36, computeRichnessRadius(child))),
              }
            : {
                ...endFrame,
                // Start flush with parent's endRadius so the collar blends smoothly with zero lip/seam!
                radius: endFrame.radius,
              };
        recurse(child, childStartFrame, childDir, level + 1, false);
      }
    } else {
      // Generous canopy puff scale proportional to terminal twig length so crowns merge into a lush tree
      const foliageScale = THREE.MathUtils.clamp(segLength * 0.24, 1.4, 3.6);
      foliageTips.push({
        pos: endFrame.pos.clone(),
        tangent: endFrame.tangent.clone(),
        groupColor: clade.groupColor,
        scale: foliageScale,
      });

      if (clade.name) {
        // Float species label cleanly just beyond the foliage crown
        const labelPos = endFrame.pos
          .clone()
          .addScaledVector(endFrame.tangent, foliageScale * 2.4 + 2.0)
          .add(new THREE.Vector3(0, 1.6, 0));
        const entry = createLazyLabelEntry(clade.name, labelPos, clade, 'leaf');
        labels.push(entry);
      }
    }
  }

  const startRadius =
    options.thicknessMode === 'richness' ? computeRichnessRadius(rootClade) : baseTrunkRadius;

  const initialFrame: BranchFrame = {
    pos: new THREE.Vector3(0, -0.5, 0),
    tangent: new THREE.Vector3(0, 1, 0),
    uAxis: new THREE.Vector3(1, 0, 0),
    vAxis: new THREE.Vector3(0, 0, -1),
    radius: startRadius,
    vCoord: 0,
  };

  const leanAngle = THREE.MathUtils.degToRad(rng.range(0, 8));
  const leanAzimuth = rng.range(0, Math.PI * 2);
  const trunkDir = new THREE.Vector3(
    Math.sin(leanAngle) * Math.cos(leanAzimuth),
    Math.cos(leanAngle),
    Math.sin(leanAngle) * Math.sin(leanAzimuth),
  ).normalize();

  recurse(rootClade, initialFrame, trunkDir, 0, true);

  const foliage = createFoliageSystem(foliageTips, rng, options.colorMode === 'clade');
  foliage.setVisible(options.showFoliage);
  group.add(foliage.mesh);

  const spanishMoss = new SpanishMossSystem(group, mossTimeUniform);
  if (options.colorMode === 'moss') {
    const specs: SpanishMossBranchSpec[] = [];
    for (const rec of branches.values()) {
      specs.push({
        id: rec.clade.id,
        curveParams: {
          ...rec.curveParams,
          worldOffset: undefined,
        },
        confidence: rec.clade.confidence,
        visible: true,
        growProgress: 1.0,
        isLeaf: rec.clade.children.length === 0,
      });
    }
    spanishMoss.rebuild(true, specs, options.seed);
  }

  const tmpWorld = new THREE.Vector3();
  const tmpProjected = new THREE.Vector3();

  interface CandidateLabel {
    entry: LabelEntry;
    dist: number;
    priority: number;
    sx: number;
    sy: number;
    targetPx: number;
    alpha: number;
  }

  return {
    group,
    rootClade,
    pickables,
    branches,
    labels,
    foliage,
    primitiveCount,
    getLineageWaypoints: (clade: Clade): LineageWaypoint[] => {
      const ancestors = getAncestors(clade);
      const waypoints: LineageWaypoint[] = [];
      for (const anc of ancestors) {
        const rec = branches.get(anc.id);
        if (!rec) continue;
        waypoints.push({
          clade: anc,
          pos: rec.endPos.clone().add(group.position),
          tangent: rec.endTangent.clone(),
          radius: rec.endRadius,
        });
      }
      return waypoints;
    },
    createCrawlAdapter: (): CrawlTreeAdapter => ({
      getRootId: () => rootClade.id,
      getBranch: (id: number): CrawlBranch | null => {
        const rec = branches.get(id);
        if (!rec) return null;
        return {
          id: rec.clade.id,
          parentId: rec.clade.parent?.id ?? null,
          childIds: rec.clade.children.map((c) => c.id),
          name: rec.clade.name || (rec.clade.parent === null ? 'Root' : 'Unnamed clade'),
          leafCount: rec.clade.leafCount,
          isLeaf: rec.clade.children.length === 0,
          arcLength: estimateCurveLength(
            rec.curveParams.p0,
            rec.curveParams.p1,
            rec.curveParams.p2,
          ),
          sampleAt: (t: number) => sampleBranchCurve(rec.curveParams, t),
        };
      },
    }),
    updateLabelLod: (
      camera: THREE.PerspectiveCamera,
      viewW: number,
      viewH: number,
      mode: LabelMode,
      priorityIds: Set<number>,
      occupiedBoxes: ScreenBox[],
    ) => {
      if (mode === 'off') {
        for (const l of labels) {
          if (l.sprite) l.sprite.visible = false;
        }
        return;
      }

      const halfFovTan = Math.tan(THREE.MathUtils.degToRad(camera.fov * 0.5));
      const candidates: CandidateLabel[] = [];

      for (const l of labels) {
        tmpWorld.copy(l.worldPos).add(group.position);
        const dist = camera.position.distanceTo(tmpWorld);
        tmpProjected.copy(tmpWorld).project(camera);

        // Skip labels behind camera or outside viewport bounds
        if (
          tmpProjected.z < -1 ||
          tmpProjected.z > 1 ||
          Math.abs(tmpProjected.x) > 1.08 ||
          Math.abs(tmpProjected.y) > 1.08
        ) {
          if (l.sprite) l.sprite.visible = false;
          continue;
        }

        const isPriority = priorityIds.has(l.cladeId);
        let alpha = 1.0;

        if (mode === 'lod' && !isPriority) {
          if (l.kind === 'leaf') {
            alpha = 1 - THREE.MathUtils.smoothstep(dist, 190, 380);
          } else {
            const nearFade = THREE.MathUtils.smoothstep(dist, 22, 55);
            const farFade = 1 - THREE.MathUtils.smoothstep(dist, 550, 1100);
            alpha = nearFade * farFade;
          }
          if (alpha < 0.08) {
            if (l.sprite) l.sprite.visible = false;
            continue;
          }
        }

        // Compact, legible pixel height with gentle perspective falloff
        const distT = THREE.MathUtils.clamp((dist - 25) / 260, 0, 1);
        const targetPx =
          l.kind === 'clade'
            ? THREE.MathUtils.lerp(24, 19, distT)
            : THREE.MathUtils.lerp(21, 16, distT);

        const sx = (tmpProjected.x * 0.5 + 0.5) * viewW;
        const sy = (-tmpProjected.y * 0.5 + 0.5) * viewH;

        const priority = isPriority ? 0 : l.kind === 'clade' ? 1 : 2;
        candidates.push({ entry: l, dist, priority, sx, sy, targetPx, alpha });
      }

      // Sort: priority (selected/MRCA) -> major clade signposts -> nearest species first
      candidates.sort((a, b) => a.priority - b.priority || a.dist - b.dist);

      const padX = 7;
      const padY = 5;

      for (let i = 0; i < candidates.length; i++) {
        const c = candidates[i];
        const l = c.entry;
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
            if (l.sprite) l.sprite.visible = false;
            continue;
          }
        }

        // Lazily materialize CanvasTexture & Sprite only when actually shown on screen
        if (!l.sprite) {
          const sp = materializeLabelSprite(l, texturesToDispose, materialsToDispose);
          group.add(sp);
          pickables.push(sp);
        }

        const finalHw = c.targetPx * l.aspect * 0.5 + padX;
        box.minX = c.sx - finalHw;
        box.maxX = c.sx + finalHw;
        occupiedBoxes.push(box);

        // Convert exact screen pixel height to world sprite scale at `dist`
        const visibleWorldH = 2 * c.dist * halfFovTan;
        const worldH = (c.targetPx / Math.max(1, viewH)) * visibleWorldH;
        l.sprite!.scale.set(worldH * l.aspect, worldH, 1);
        l.material!.opacity = c.alpha;
        l.sprite!.renderOrder = c.priority === 0 ? 1500 : 1000 - Math.min(900, Math.round(c.dist));
        l.sprite!.visible = true;
      }
    },
    dispose: () => {
      foliage.dispose();
      spanishMoss.dispose();
      for (const g of geometriesToDispose) g.dispose();
      for (const t of texturesToDispose) t.dispose();
      for (const m of materialsToDispose) m.dispose();
    },
  };
}
