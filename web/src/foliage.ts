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
  setCastShadow: (enabled: boolean) => void;
  dispose: () => void;
}

let sharedLeafTexture: THREE.CanvasTexture | null = null;
let sharedClusterGeometry: THREE.BufferGeometry | null = null;
let sharedCanopyPuffGeometry: THREE.BufferGeometry | null = null;
let sharedSpeciesSprayGeometry: THREE.BufferGeometry | null = null;
let sharedLodCanopyPuffGeometry: THREE.BufferGeometry | null = null;

/**
 * Injects lightweight GPU vertex-shader wind sway into a leaf material so
 * foliage sways smoothly in the breeze with zero per-frame CPU matrix work
 * or GPU buffer uploads.
 */
export function attachLeafWindShader(
  material: THREE.MeshStandardMaterial,
  timeUniform: { value: number },
  speed = 1.45,
  amplitude = 0.09,
): void {
  material.customProgramCacheKey = () => `leaf-wind-v1-${speed.toFixed(2)}-${amplitude.toFixed(3)}`;
  material.onBeforeCompile = (shader) => {
    shader.uniforms.uWindTime = timeUniform;
    shader.uniforms.uWindSpeed = { value: speed };
    shader.uniforms.uWindAmp = { value: amplitude };
    shader.vertexShader = shader.vertexShader
      .replace(
        '#include <common>',
        `#include <common>
uniform float uWindTime;
uniform float uWindSpeed;
uniform float uWindAmp;`,
      )
      .replace(
        '#include <begin_vertex>',
        `#include <begin_vertex>
#ifdef USE_INSTANCING
  vec3 windOrigin = instanceMatrix[3].xyz;
#else
  vec3 windOrigin = modelMatrix[3].xyz;
#endif
float windPhase = dot(windOrigin, vec3(0.07, 0.05, 0.09));
float tipW = max(0.0, transformed.y + 0.15);
transformed.x += sin(uWindTime * uWindSpeed + windPhase) * uWindAmp * tipW;
transformed.z += cos(uWindTime * (uWindSpeed * 0.77) + windPhase * 1.31) * (uWindAmp * 0.65) * tipW;`,
      );
  };
}

interface SubTuftTransform {
  pos: [number, number, number];
  rot: [number, number, number];
  scale: number;
}

function mergeClusterTransforms(transforms: SubTuftTransform[]): THREE.BufferGeometry {
  const base = getClusterGeometry();
  const basePos = base.attributes.position as THREE.BufferAttribute;
  const baseNorm = base.attributes.normal as THREE.BufferAttribute;
  const baseUv = base.attributes.uv as THREE.BufferAttribute;
  const baseIndex = base.index!;

  const vertCount = basePos.count;
  const totalVerts = vertCount * transforms.length;
  const positions = new Float32Array(totalVerts * 3);
  const normals = new Float32Array(totalVerts * 3);
  const uvs = new Float32Array(totalVerts * 2);
  const indices: number[] = [];

  const mat = new THREE.Matrix4();
  const normalMat = new THREE.Matrix3();
  const euler = new THREE.Euler();
  const quat = new THREE.Quaternion();
  const posVec = new THREE.Vector3();
  const scaleVec = new THREE.Vector3();
  const v = new THREE.Vector3();
  const n = new THREE.Vector3();

  let vOffset = 0;
  for (const t of transforms) {
    euler.set(t.rot[0], t.rot[1], t.rot[2]);
    quat.setFromEuler(euler);
    posVec.set(t.pos[0], t.pos[1], t.pos[2]);
    scaleVec.setScalar(t.scale);
    mat.compose(posVec, quat, scaleVec);
    normalMat.getNormalMatrix(mat);

    for (let i = 0; i < vertCount; i++) {
      v.fromBufferAttribute(basePos, i).applyMatrix4(mat);
      n.fromBufferAttribute(baseNorm, i).applyMatrix3(normalMat).normalize();
      const dst3 = (vOffset + i) * 3;
      positions[dst3] = v.x;
      positions[dst3 + 1] = v.y;
      positions[dst3 + 2] = v.z;
      normals[dst3] = n.x;
      normals[dst3 + 1] = n.y;
      normals[dst3 + 2] = n.z;

      const dst2 = (vOffset + i) * 2;
      uvs[dst2] = baseUv.getX(i);
      uvs[dst2 + 1] = baseUv.getY(i);
    }

    for (let i = 0; i < baseIndex.count; i++) {
      indices.push(baseIndex.getX(i) + vOffset);
    }
    vOffset += vertCount;
  }

  const geo = new THREE.BufferGeometry();
  geo.setAttribute('position', new THREE.BufferAttribute(positions, 3));
  geo.setAttribute('normal', new THREE.BufferAttribute(normals, 3));
  geo.setAttribute('uv', new THREE.BufferAttribute(uvs, 2));
  geo.setIndex(indices);
  geo.computeBoundingSphere();
  return geo;
}

/**
 * Baked 7-tuft botanical canopy puff geometry (6 fanned ring tufts + 1 crown tuft)
 * merged into a single BufferGeometry so an entire canopy puff renders in 1 draw call
 * (or all puffs together in 1 InstancedMesh draw call).
 */
export function getCanopyPuffGeometry(): THREE.BufferGeometry {
  if (sharedCanopyPuffGeometry) return sharedCanopyPuffGeometry;

  const transforms: SubTuftTransform[] = [];
  const ringCount = 6;
  const ringTilts = [0.64, 0.80, 0.68, 0.84, 0.62, 0.76];
  const ringScales = [1.05, 1.18, 0.98, 1.22, 1.02, 1.14];
  const ringAzJitter = [0.12, -0.15, 0.20, -0.10, 0.18, -0.14];

  for (let i = 0; i < ringCount; i++) {
    const az = (i / ringCount) * Math.PI * 2 + ringAzJitter[i];
    const tilt = ringTilts[i];
    transforms.push({
      pos: [Math.cos(az) * 0.28, 0.08, Math.sin(az) * 0.28],
      rot: [Math.cos(az) * tilt, az, Math.sin(az) * tilt],
      scale: ringScales[i],
    });
  }
  transforms.push({
    pos: [0, 0.26, 0],
    rot: [0.06, 0.85, -0.05],
    scale: 1.18,
  });

  sharedCanopyPuffGeometry = mergeClusterTransforms(transforms);
  return sharedCanopyPuffGeometry;
}

/**
 * Baked 4-tuft terminal species leaf spray geometry merged into 1 BufferGeometry.
 */
export function getSpeciesSprayGeometry(): THREE.BufferGeometry {
  if (sharedSpeciesSprayGeometry) return sharedSpeciesSprayGeometry;

  const angles = [0, 1.57, 3.14, 4.71];
  const tilts = [0.15, 0.58, 0.68, 0.54];
  const scales = [1.02, 0.94, 1.12, 0.98];
  const azJitter = [0.22, 0.41, 0.17, 0.35];

  const transforms: SubTuftTransform[] = angles.map((az, i) => ({
    pos: [Math.cos(az) * 0.12, i === 0 ? 0.18 : 0.04, Math.sin(az) * 0.12],
    rot: [Math.cos(az) * tilts[i], az + azJitter[i], Math.sin(az) * tilts[i]],
    scale: scales[i],
  }));

  sharedSpeciesSprayGeometry = mergeClusterTransforms(transforms);
  return sharedSpeciesSprayGeometry;
}

/**
 * Baked 3-tuft low-detail distant canopy silhouette geometry merged into 1 BufferGeometry.
 */
export function getLodCanopyPuffGeometry(): THREE.BufferGeometry {
  if (sharedLodCanopyPuffGeometry) return sharedLodCanopyPuffGeometry;

  const transforms: SubTuftTransform[] = [0, 1, 2].map((i) => {
    const az = (i / 3) * Math.PI * 2 + 0.25 * i;
    return {
      pos: [Math.cos(az) * 0.24, 0.10, Math.sin(az) * 0.24],
      rot: [Math.cos(az) * 0.68, az, Math.sin(az) * 0.68],
      scale: 1.12,
    };
  });

  sharedLodCanopyPuffGeometry = mergeClusterTransforms(transforms);
  return sharedLodCanopyPuffGeometry;
}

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

interface LeafColorPair {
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

  const windTimeUniform = { value: 0 };
  const material = new THREE.MeshStandardMaterial({
    map: getLeafClusterTexture(),
    alphaTest: 0.35,
    side: THREE.DoubleSide,
    roughness: 0.78,
    metalness: 0.0,
  });
  attachLeafWindShader(material, windTimeUniform, 1.45, 0.085);

  const mesh = new THREE.InstancedMesh(getClusterGeometry(), material, totalInstances);
  mesh.castShadow = false;
  mesh.receiveShadow = true;

  const colors: LeafColorPair[] = [];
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
      // Keep RNG consumption identical to preserve deterministic layout seeds
      rng.range(0, Math.PI * 2);

      colors.push({ naturalColor, cladeColor });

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
  mesh.computeBoundingSphere();

  return {
    mesh,
    updateWind: (elapsed: number) => {
      if (!mesh.visible) return;
      windTimeUniform.value = elapsed;
    },
    setColorByClade: (useCladeColor: boolean) => {
      for (let i = 0; i < colors.length; i++) {
        mesh.setColorAt(i, useCladeColor ? colors[i].cladeColor : colors[i].naturalColor);
      }
      if (mesh.instanceColor) mesh.instanceColor.needsUpdate = true;
    },
    setVisible: (visible: boolean) => {
      mesh.visible = visible;
    },
    setCastShadow: (enabled: boolean) => {
      mesh.castShadow = enabled;
    },
    dispose: () => {
      material.dispose();
    },
  };
}
