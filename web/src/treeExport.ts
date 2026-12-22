import * as THREE from 'three';
import { STLExporter } from 'three/examples/jsm/exporters/STLExporter.js';
import { GLTFExporter } from 'three/examples/jsm/exporters/GLTFExporter.js';

export interface ExportBranchSpec {
  p0: THREE.Vector3;
  p1: THREE.Vector3;
  p2: THREE.Vector3;
  startTangent: THREE.Vector3;
  startU: THREE.Vector3;
  startRadius: number;
  bodyRadius: number;
  endRadius: number;
  isRootBase: boolean;
  isLeaf: boolean;
}

export interface TreeExportOptions {
  format: 'stl' | 'glb';
  filenameBase: string;
  /** Target printed sculpture height in millimeters (default 120mm = 12cm). */
  targetHeightMm?: number;
  /** Minimum printable branch radius in millimeters (default 1.1mm = 2.2mm diameter). */
  minBranchRadiusMm?: number;
  /** Add a solid beveled circular pedestal fused to the trunk base. */
  includeBase?: boolean;
  /** Add solid printable low-poly buds at terminal tips. */
  includeCanopyBuds?: boolean;
}

/**
 * Builds a closed, watertight curved branch tube (capped at both ends) with a
 * print-safe minimum radius so thin terminal twigs don't snap during 3D printing.
 */
function buildPrintableBranchGeometry(
  spec: ExportBranchSpec,
  minRadiusWorld: number,
): THREE.BufferGeometry {
  const radialSegs = 12;
  const curveSteps = 8;
  const stride = radialSegs + 1;

  const positions: number[] = [];
  const normals: number[] = [];
  const indices: number[] = [];

  const curTan = spec.startTangent.clone().normalize();
  const curU = spec.startU.clone().normalize();
  const curV = new THREE.Vector3().crossVectors(curTan, curU).normalize();

  const tmpPos = new THREE.Vector3();
  const tmpTan = new THREE.Vector3();
  const tmpQuat = new THREE.Quaternion();
  const tmpNorm = new THREE.Vector3();
  const tmpVert = new THREE.Vector3();
  const d0 = new THREE.Vector3().subVectors(spec.p1, spec.p0);
  const d1 = new THREE.Vector3().subVectors(spec.p2, spec.p1);

  const startR = Math.max(minRadiusWorld, spec.startRadius);
  const bodyR = Math.max(minRadiusWorld, spec.bodyRadius);
  const endR = Math.max(minRadiusWorld, spec.endRadius);

  // Bottom cap center vertex (index 0) for watertight manifold
  const baseCenterIdx = 0;
  positions.push(spec.p0.x, spec.p0.y, spec.p0.z);
  normals.push(-curTan.x, -curTan.y, -curTan.z);

  const firstRingStart = 1;

  for (let step = 0; step <= curveSteps; step++) {
    const t = step / curveSteps;
    const omt = 1 - t;

    tmpPos
      .set(0, 0, 0)
      .addScaledVector(spec.p0, omt * omt)
      .addScaledVector(spec.p1, 2 * omt * t)
      .addScaledVector(spec.p2, t * t);

    tmpTan
      .set(0, 0, 0)
      .addScaledVector(d0, 2 * omt)
      .addScaledVector(d1, 2 * t);
    if (tmpTan.lengthSq() < 1e-8) {
      tmpTan.copy(curTan);
    } else {
      tmpTan.normalize();
    }

    const collarBlend = THREE.MathUtils.smoothstep(t, 0, 0.28);
    const collared = THREE.MathUtils.lerp(startR, bodyR, collarBlend);
    let r = THREE.MathUtils.lerp(collared, endR, t);
    if (spec.isRootBase && t < 0.35) {
      const flare = 1 - t / 0.35;
      r *= 1 + 0.28 * flare * flare;
    }
    r = Math.max(minRadiusWorld, r);

    if (step > 0) {
      tmpQuat.setFromUnitVectors(curTan, tmpTan);
      curU.applyQuaternion(tmpQuat);
      curU.addScaledVector(tmpTan, -curU.dot(tmpTan)).normalize();
      curV.crossVectors(tmpTan, curU).normalize();
      curTan.copy(tmpTan);
    }

    for (let i = 0; i <= radialSegs; i++) {
      const theta = (i / radialSegs) * Math.PI * 2;
      tmpNorm
        .set(0, 0, 0)
        .addScaledVector(curU, Math.cos(theta))
        .addScaledVector(curV, Math.sin(theta))
        .normalize();
      tmpVert.copy(tmpPos).addScaledVector(tmpNorm, r);
      positions.push(tmpVert.x, tmpVert.y, tmpVert.z);
      normals.push(tmpNorm.x, tmpNorm.y, tmpNorm.z);
    }
  }

  // Close bottom cap (outward normal pointing -startTangent)
  for (let i = 0; i < radialSegs; i++) {
    indices.push(baseCenterIdx, firstRingStart + i + 1, firstRingStart + i);
  }

  // Tube body quads
  for (let step = 0; step < curveSteps; step++) {
    const row0 = firstRingStart + step * stride;
    const row1 = firstRingStart + (step + 1) * stride;
    for (let i = 0; i < radialSegs; i++) {
      const a = row0 + i;
      const b = row0 + i + 1;
      const c = row1 + i + 1;
      const d = row1 + i;
      indices.push(a, b, c, a, c, d);
    }
  }

  // Rounded hemispherical dome cap at branch tip
  const domeRings = 3;
  let prevRow = firstRingStart + curveSteps * stride;
  for (let dr = 1; dr <= domeRings; dr++) {
    const phi = (dr / domeRings) * (Math.PI * 0.5);
    const ringR = Math.cos(phi) * endR;
    const axial = Math.sin(phi) * endR * 0.85;
    const domeCenter = spec.p2.clone().addScaledVector(curTan, axial);
    const curRow = positions.length / 3;

    for (let i = 0; i <= radialSegs; i++) {
      const theta = (i / radialSegs) * Math.PI * 2;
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
    }

    for (let i = 0; i < radialSegs; i++) {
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
  geometry.setIndex(indices);
  return geometry;
}

function triggerDownload(blob: Blob, filename: string): void {
  const url = URL.createObjectURL(blob);
  const a = document.createElement('a');
  a.href = url;
  a.download = filename;
  document.body.appendChild(a);
  a.click();
  document.body.removeChild(a);
  window.setTimeout(() => URL.revokeObjectURL(url), 1500);
}

/**
 * Exports a clean, scaled, 3D-printable STL (Z-up, mm units) or GLB sculpture
 * from a list of branch curves!
 */
export async function exportTreeModel(
  branches: ExportBranchSpec[],
  options: TreeExportOptions,
): Promise<{ branchCount: number; heightMm: number }> {
  if (branches.length === 0) {
    throw new Error('No visible branches to export.');
  }

  const targetHeightMm = options.targetHeightMm ?? 120;
  const minBranchRadiusMm = options.minBranchRadiusMm ?? 1.1;
  const includeBase = options.includeBase ?? true;
  const includeCanopyBuds = options.includeCanopyBuds ?? false;

  // 1. Measure raw world bounding box to compute exact mm scale factor
  const rawBox = new THREE.Box3();
  for (const b of branches) {
    rawBox.expandByPoint(b.p0);
    rawBox.expandByPoint(b.p1);
    rawBox.expandByPoint(b.p2);
  }
  const rawSize = new THREE.Vector3();
  const rawCenter = new THREE.Vector3();
  rawBox.getSize(rawSize);
  rawBox.getCenter(rawCenter);
  const rawHeight = Math.max(1e-3, rawSize.y);
  const scaleToMm = targetHeightMm / rawHeight;
  const minRadiusWorld = minBranchRadiusMm / scaleToMm;

  // 2. Build printable group in Y-up space, grounded cleanly at y = 0
  const exportRoot = new THREE.Group();
  const treeGroup = new THREE.Group();
  const barkMat = new THREE.MeshStandardMaterial({
    color: 0x7c5338,
    roughness: 0.85,
    metalness: 0.05,
  });
  const budMat = new THREE.MeshStandardMaterial({
    color: 0x4d8c40,
    roughness: 0.78,
    metalness: 0.02,
  });
  const baseMat = new THREE.MeshStandardMaterial({
    color: 0x334155,
    roughness: 0.6,
    metalness: 0.15,
  });

  const disposableGeos: THREE.BufferGeometry[] = [];
  const budGeo = includeCanopyBuds ? new THREE.IcosahedronGeometry(1, 1) : null;
  if (budGeo) disposableGeos.push(budGeo);

  // Find root trunk base for pedestal placement
  const rootSpec = branches.find((b) => b.isRootBase) ?? branches[0];
  const groundY = rawBox.min.y;

  for (const b of branches) {
    const geo = buildPrintableBranchGeometry(b, minRadiusWorld);
    disposableGeos.push(geo);
    const mesh = new THREE.Mesh(geo, barkMat);
    treeGroup.add(mesh);

    if (includeCanopyBuds && budGeo && b.isLeaf) {
      const budR = Math.max(minRadiusWorld * 2.1, b.endRadius * 2.8);
      const bud = new THREE.Mesh(budGeo, budMat);
      bud.position.copy(b.p2);
      bud.scale.set(budR * 1.15, budR * 0.85, budR * 1.15);
      treeGroup.add(bud);
    }
  }

  // Offset tree so base rests at y = 0 and X/Z centered around root trunk
  treeGroup.position.set(-rootSpec.p0.x, -groundY, -rootSpec.p0.z);

  const scaledContainer = new THREE.Group();
  scaledContainer.add(treeGroup);
  scaledContainer.scale.setScalar(scaleToMm);

  // Add sturdy beveled circular display pedestal fused to root base (6mm tall)
  if (includeBase) {
    const baseHeightMm = 5.5;
    const baseRadiusMm = THREE.MathUtils.clamp(
      Math.max(rawSize.x, rawSize.z) * scaleToMm * 0.34,
      24,
      targetHeightMm * 0.42,
    );
    const pedestalGeo = new THREE.CylinderGeometry(
      baseRadiusMm * 0.94,
      baseRadiusMm,
      baseHeightMm,
      48,
    );
    disposableGeos.push(pedestalGeo);
    const pedestal = new THREE.Mesh(pedestalGeo, baseMat);
    pedestal.position.set(0, baseHeightMm * 0.5, 0);
    exportRoot.add(pedestal);

    // Sink tree 2.5mm into pedestal so it fuses solidly with zero floating gap!
    scaledContainer.position.y = baseHeightMm - 2.5;
  }

  exportRoot.add(scaledContainer);

  // STL slicers expect Z-up; glTF/GLB uses standard Y-up
  if (options.format === 'stl') {
    exportRoot.rotation.x = Math.PI / 2;
  }
  exportRoot.updateMatrixWorld(true);

  const safeSlug = options.filenameBase
    .toLowerCase()
    .replace(/[^a-z0-9]+/g, '-')
    .replace(/^-|-$/g, '') || 'phylotree';

  try {
    if (options.format === 'stl') {
      const exporter = new STLExporter();
      const buffer = exporter.parse(exportRoot, { binary: true });
      const bytes = new Uint8Array(buffer.buffer as ArrayBuffer, buffer.byteOffset, buffer.byteLength);
      const blob = new Blob([bytes], { type: 'application/octet-stream' });
      triggerDownload(blob, `${safeSlug}-${Math.round(targetHeightMm)}mm.stl`);
    } else {
      const exporter = new GLTFExporter();
      const glb = await new Promise<ArrayBuffer>((resolve, reject) => {
        exporter.parse(
          exportRoot,
          (res) => {
            if (res instanceof ArrayBuffer) resolve(res);
            else reject(new Error('Expected binary GLB output'));
          },
          (err) => reject(err),
          { binary: true },
        );
      });
      const blob = new Blob([glb], { type: 'model/gltf-binary' });
      triggerDownload(blob, `${safeSlug}.glb`);
    }
  } finally {
    for (const g of disposableGeos) g.dispose();
    barkMat.dispose();
    budMat.dispose();
    baseMat.dispose();
  }

  return {
    branchCount: branches.length,
    heightMm: Math.round(targetHeightMm),
  };
}
