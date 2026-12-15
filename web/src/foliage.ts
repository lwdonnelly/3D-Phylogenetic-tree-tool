import * as THREE from 'three';
import { SeededRng } from './rng';

export interface FoliageTip {
  pos: THREE.Vector3;
  tangent: THREE.Vector3;
  groupColor: string;
  scale: number;
}

export interface FoliageSystem {
  mesh: THREE.InstancedMesh;
  updateWind: (elapsed: number) => void;
  setColorByClade: (useCladeColor: boolean) => void;
  setVisible: (visible: boolean) => void;
  dispose: () => void;
}

let sharedLeafTexture: THREE.CanvasTexture | null = null;
let sharedClusterGeometry: THREE.BufferGeometry | null = null;

export function getLeafClusterTexture(): THREE.CanvasTexture {
  if (sharedLeafTexture) return sharedLeafTexture;

  const size = 256;
  const canvas = document.createElement('canvas');
  canvas.width = size;
  canvas.height = size;
  const ctx = canvas.getContext('2d')!;
  ctx.clearRect(0, 0, size, size);

  function drawSingleLeaf(
    cx: number,
    cy: number,
    length: number,
    width: number,
    angle: number,
    shade: number,
  ): void {
    ctx.save();
    ctx.translate(cx, cy);
    ctx.rotate(angle);

    const grad = ctx.createLinearGradient(0, 0, 0, -length);
    const l0 = Math.round(145 * shade);
    const l1 = Math.round(235 * shade);
    grad.addColorStop(0, `rgb(${Math.round(l0 * 0.72)}, ${l0}, ${Math.round(l0 * 0.65)})`);
    grad.addColorStop(1, `rgb(${Math.round(l1 * 0.85)}, ${l1}, ${Math.round(l1 * 0.78)})`);

    ctx.fillStyle = grad;
    ctx.beginPath();
    ctx.moveTo(0, 0);
    ctx.bezierCurveTo(-width, -length * 0.3, -width * 0.7, -length * 0.78, 0, -length);
    ctx.bezierCurveTo(width * 0.7, -length * 0.78, width, -length * 0.3, 0, 0);
    ctx.closePath();
    ctx.fill();

    // Crisp central leaf vein
    ctx.strokeStyle = `rgba(245, 255, 235, ${0.35 * shade})`;
    ctx.lineWidth = 2;
    ctx.beginPath();
    ctx.moveTo(0, -4);
    ctx.lineTo(0, -length * 0.88);
    ctx.stroke();

    ctx.restore();
  }

  // Draw a natural spray of 7 overlapping leaves radiating from the stem
  const cx = size * 0.5;
  const cy = size * 0.82;
  drawSingleLeaf(cx, cy, 118, 36, -0.78, 0.82);
  drawSingleLeaf(cx, cy, 122, 38, 0.78, 0.84);
  drawSingleLeaf(cx, cy - 12, 138, 40, -0.44, 0.92);
  drawSingleLeaf(cx, cy - 12, 140, 40, 0.44, 0.95);
  drawSingleLeaf(cx, cy - 22, 152, 42, -0.18, 0.98);
  drawSingleLeaf(cx, cy - 22, 150, 42, 0.18, 1.0);
  drawSingleLeaf(cx, cy - 28, 160, 44, 0.0, 1.05);

  const tex = new THREE.CanvasTexture(canvas);
  tex.colorSpace = THREE.SRGBColorSpace;
  tex.anisotropy = 4;
  sharedLeafTexture = tex;
  return tex;
}

/**
 * Two intersecting angled quads forming a fuller 3D leaf tuft per instance.
 */
export function getClusterGeometry(): THREE.BufferGeometry {
  if (sharedClusterGeometry) return sharedClusterGeometry;

  const positions: number[] = [];
  const normals: number[] = [];
  const uvs: number[] = [];
  const indices: number[] = [];

  const angles = [0, Math.PI / 3, (2 * Math.PI) / 3];
  let vertOffset = 0;

  for (const a of angles) {
    const c = Math.cos(a) * 0.5;
    const s = Math.sin(a) * 0.5;
    const nx = -Math.sin(a);
    const nz = Math.cos(a);

    positions.push(
      -c, 0, -s,
      c, 0, s,
      c, 1, s,
      -c, 1, -s,
    );
    for (let i = 0; i < 4; i++) {
      normals.push(nx * 0.4, 0.9, nz * 0.4);
    }
    uvs.push(0, 0, 1, 0, 1, 1, 0, 1);
    indices.push(
      vertOffset, vertOffset + 1, vertOffset + 2,
      vertOffset, vertOffset + 2, vertOffset + 3,
    );
    vertOffset += 4;
  }

  const geo = new THREE.BufferGeometry();
  geo.setAttribute('position', new THREE.Float32BufferAttribute(positions, 3));
  geo.setAttribute('normal', new THREE.Float32BufferAttribute(normals, 3));
  geo.setAttribute('uv', new THREE.Float32BufferAttribute(uvs, 2));
  geo.setIndex(indices);
  sharedClusterGeometry = geo;
  return geo;
}

interface LeafInstanceData {
  pos: THREE.Vector3;
  baseQuat: THREE.Quaternion;
  scale: number;
  phase: number;
  naturalColor: THREE.Color;
  cladeColor: THREE.Color;
}

export function createFoliageSystem(
  tips: FoliageTip[],
  rng: SeededRng,
  initialColorByClade: boolean,
): FoliageSystem {
  const tuftsPerTip = 8;
  const totalInstances = Math.max(1, tips.length * tuftsPerTip);

  const material = new THREE.MeshStandardMaterial({
    map: getLeafClusterTexture(),
    alphaTest: 0.35,
    side: THREE.DoubleSide,
    roughness: 0.78,
    metalness: 0.0,
  });

  const mesh = new THREE.InstancedMesh(getClusterGeometry(), material, totalInstances);
  mesh.castShadow = true;
  mesh.receiveShadow = true;

  const instances: LeafInstanceData[] = [];
  const dummy = new THREE.Object3D();
  const up = new THREE.Vector3(0, 1, 0);
  const baseGreenA = new THREE.Color(0x3f8f46);
  const baseGreenB = new THREE.Color(0x6fb352);

  let idx = 0;
  for (const tip of tips) {
    const rawCladeCol = new THREE.Color(tip.groupColor);
    const tintedCladeCol = baseGreenB.clone().lerp(rawCladeCol, 0.72);

    for (let k = 0; k < tuftsPerTip; k++) {
      const offset = new THREE.Vector3(
        rng.range(-1, 1),
        rng.range(-0.6, 1.0),
        rng.range(-1, 1),
      );
      if (offset.lengthSq() > 0.001) {
        offset.normalize().multiplyScalar(rng.range(0.3, 3.4) * tip.scale);
      }

      const pos = tip.pos.clone().add(offset);

      const dir = tip.tangent
        .clone()
        .add(new THREE.Vector3(rng.range(-0.9, 0.9), rng.range(-0.4, 0.8), rng.range(-0.9, 0.9)))
        .normalize();
      const baseQuat = new THREE.Quaternion().setFromUnitVectors(up, dir);
      const twist = new THREE.Quaternion().setFromAxisAngle(dir, rng.range(0, Math.PI * 2));
      baseQuat.premultiply(twist);

      const scale = tip.scale * rng.range(4.8, 7.6);
      const naturalColor = baseGreenA
        .clone()
        .lerp(baseGreenB, rng.next())
        .multiplyScalar(rng.range(0.86, 1.14));

      const cladeColor = tintedCladeCol.clone().multiplyScalar(rng.range(0.86, 1.14));

      instances.push({
        pos,
        baseQuat,
        scale,
        phase: rng.range(0, Math.PI * 2),
        naturalColor,
        cladeColor,
      });

      dummy.position.copy(pos);
      dummy.quaternion.copy(baseQuat);
      dummy.scale.setScalar(scale);
      dummy.updateMatrix();
      mesh.setMatrixAt(idx, dummy.matrix);
      mesh.setColorAt(idx, initialColorByClade ? cladeColor : naturalColor);
      idx++;
    }
  }

  mesh.count = idx;
  mesh.instanceMatrix.needsUpdate = true;
  if (mesh.instanceColor) mesh.instanceColor.needsUpdate = true;

  const swayQuat = new THREE.Quaternion();
  const swayAxis = new THREE.Vector3(1, 0, 0.5).normalize();

  return {
    mesh,
    updateWind: (elapsed: number) => {
      if (!mesh.visible) return;
      for (let i = 0; i < instances.length; i++) {
        const inst = instances[i];
        const angle = Math.sin(elapsed * 1.45 + inst.phase + inst.pos.x * 0.04) * 0.09;
        swayQuat.setFromAxisAngle(swayAxis, angle);

        dummy.position.copy(inst.pos);
        dummy.quaternion.copy(inst.baseQuat).multiply(swayQuat);
        dummy.scale.setScalar(inst.scale);
        dummy.updateMatrix();
        mesh.setMatrixAt(i, dummy.matrix);
      }
      mesh.instanceMatrix.needsUpdate = true;
    },
    setColorByClade: (useCladeColor: boolean) => {
      for (let i = 0; i < instances.length; i++) {
        mesh.setColorAt(i, useCladeColor ? instances[i].cladeColor : instances[i].naturalColor);
      }
      if (mesh.instanceColor) mesh.instanceColor.needsUpdate = true;
    },
    setVisible: (visible: boolean) => {
      mesh.visible = visible;
    },
    dispose: () => {
      material.dispose();
    },
  };
}
