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
let sharedFrontierTwigGeometry: THREE.BufferGeometry | null = null;

export interface LeafShaderOptions {
  /** Adds warm sunlit top-crown shading and deeper shaded forest undersides (default true). */
  sunlitShading?: boolean;
  /** Optional live camera position uniform to smoothly melt decorative mid-bough leaves up close. */
  camPosUniform?: { value: THREE.Vector3 };
  fadeNear?: number;
  fadeFar?: number;
}

/**
 * Injects lightweight GPU vertex-shader wind sway + sunlit volumetric canopy shading
 * (and optional smooth close-up camera fade for decorative mid-bough tufts) into a leaf
 * material with zero per-frame CPU matrix work or GPU buffer uploads.
 */
export function attachLeafWindShader(
  material: THREE.MeshStandardMaterial,
  timeUniform: { value: number },
  speed = 1.45,
  amplitude = 0.09,
  options: LeafShaderOptions = {},
): void {
  const sunlit = options.sunlitShading !== false;
  const hasCloseFade = Boolean(options.camPosUniform);
  const fadeNear = options.fadeNear ?? 24.0;
  const fadeFar = options.fadeFar ?? 56.0;

  material.customProgramCacheKey = () =>
    `leaf-wind-v2-${speed.toFixed(2)}-${amplitude.toFixed(3)}-${sunlit ? 's1' : 's0'}-${hasCloseFade ? 'f1' : 'f0'}`;

  material.onBeforeCompile = (shader) => {
    shader.uniforms.uWindTime = timeUniform;
    shader.uniforms.uWindSpeed = { value: speed };
    shader.uniforms.uWindAmp = { value: amplitude };
    if (options.camPosUniform) {
      shader.uniforms.uLeafCamPos = options.camPosUniform;
      shader.uniforms.uLeafFadeNear = { value: fadeNear };
      shader.uniforms.uLeafFadeFar = { value: fadeFar };
    }

    shader.vertexShader = shader.vertexShader
      .replace(
        '#include <common>',
        `#include <common>
uniform float uWindTime;
uniform float uWindSpeed;
uniform float uWindAmp;
varying float vCanopySun;
${hasCloseFade ? 'varying float vLeafCamDist;\nuniform vec3 uLeafCamPos;' : ''}`,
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
transformed.z += cos(uWindTime * (uWindSpeed * 0.77) + windPhase * 1.31) * (uWindAmp * 0.65) * tipW;
#ifdef USE_INSTANCING
  vec3 leafWorldPos = (modelMatrix * instanceMatrix * vec4(transformed, 1.0)).xyz;
  vec3 instCenter = (modelMatrix * instanceMatrix * vec4(0.0, 0.25, 0.0, 1.0)).xyz;
#else
  vec3 leafWorldPos = (modelMatrix * vec4(transformed, 1.0)).xyz;
  vec3 instCenter = (modelMatrix * vec4(0.0, 0.25, 0.0, 1.0)).xyz;
#endif
vec3 relUp = normalize(leafWorldPos - instCenter + vec3(0.0, 0.001, 0.0));
vCanopySun = clamp(relUp.y * 0.55 + clamp(transformed.y, 0.0, 1.2) * 0.35 + 0.32, 0.0, 1.0);
${hasCloseFade ? 'vLeafCamDist = distance(leafWorldPos, uLeafCamPos);' : ''}`,
      );

    shader.fragmentShader = shader.fragmentShader
      .replace(
        '#include <common>',
        `#include <common>
varying float vCanopySun;
${hasCloseFade ? 'varying float vLeafCamDist;\nuniform float uLeafFadeNear;\nuniform float uLeafFadeFar;' : ''}`,
      )
      .replace(
        '#include <map_fragment>',
        `#include <map_fragment>
${
  sunlit
    ? `vec3 shadeTint = mix(vec3(0.58, 0.56, 0.58), vec3(1.18, 1.14, 0.98), vCanopySun);
diffuseColor.rgb *= shadeTint;`
    : ''
}
${
  hasCloseFade
    ? `float closeFade = smoothstep(uLeafFadeNear, uLeafFadeFar, vLeafCamDist);
diffuseColor.a *= closeFade;`
    : ''
}`,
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
 * Baked 10-tuft billowing botanical canopy puff geometry (6 wide outer ring tufts +
 * 3 mid-dome tufts + 1 sunlit crown tuft) merged into a single BufferGeometry so
 * every canopy cloud has lush, rounded oak volume in 1 InstancedMesh draw call.
 */
export function getCanopyPuffGeometry(): THREE.BufferGeometry {
  if (sharedCanopyPuffGeometry) return sharedCanopyPuffGeometry;

  const transforms: SubTuftTransform[] = [];
  const ringCount = 6;
  const ringTilts = [0.68, 0.84, 0.72, 0.88, 0.66, 0.8];
  const ringScales = [1.14, 1.26, 1.08, 1.28, 1.12, 1.22];
  const ringAzJitter = [0.12, -0.15, 0.2, -0.1, 0.18, -0.14];

  for (let i = 0; i < ringCount; i++) {
    const az = (i / ringCount) * Math.PI * 2 + ringAzJitter[i];
    const tilt = ringTilts[i];
    transforms.push({
      pos: [Math.cos(az) * 0.36, 0.04, Math.sin(az) * 0.36],
      rot: [Math.cos(az) * tilt, az, Math.sin(az) * tilt],
      scale: ringScales[i],
    });
  }
  for (let i = 0; i < 3; i++) {
    const az = (i / 3) * Math.PI * 2 + 0.52;
    transforms.push({
      pos: [Math.cos(az) * 0.2, 0.24, Math.sin(az) * 0.2],
      rot: [Math.cos(az) * 0.42, az, Math.sin(az) * 0.42],
      scale: 1.18,
    });
  }
  transforms.push({
    pos: [0, 0.36, 0],
    rot: [0.06, 0.85, -0.05],
    scale: 1.26,
  });

  sharedCanopyPuffGeometry = mergeClusterTransforms(transforms);
  return sharedCanopyPuffGeometry;
}

/**
 * Baked 3-way forked fine twiglet lacework (9 tapered cylinders merged into 1
 * BufferGeometry) instanced inside unexpanded frontier clade crowns so thick branches
 * taper delicately into billowing leaf clouds instead of ending bluntly.
 */
export function getFrontierTwigGeometry(): THREE.BufferGeometry {
  if (sharedFrontierTwigGeometry) return sharedFrontierTwigGeometry;

  interface TwigSpec {
    start: [number, number, number];
    end: [number, number, number];
    r0: number;
    r1: number;
  }

  const specs: TwigSpec[] = [];
  const primaryCount = 3;
  for (let i = 0; i < primaryCount; i++) {
    const az = (i / primaryCount) * Math.PI * 2 + 0.35;
    const mid: [number, number, number] = [Math.cos(az) * 0.46, 0.42 + (i % 2) * 0.08, Math.sin(az) * 0.46];
    specs.push({ start: [0, -0.08, 0], end: mid, r0: 0.14, r1: 0.055 });

    // Two delicate sub-forks fanning from each primary twiglet into the outer leaf clouds
    for (const s of [-1, 1] as const) {
      const subAz = az + s * 0.55;
      const tip: [number, number, number] = [
        mid[0] + Math.cos(subAz) * 0.44,
        mid[1] + 0.34 + (s > 0 ? 0.08 : -0.02),
        mid[2] + Math.sin(subAz) * 0.44,
      ];
      specs.push({ start: mid, end: tip, r0: 0.055, r1: 0.018 });
    }
  }

  const segs = 5;
  const positions: number[] = [];
  const normals: number[] = [];
  const uvs: number[] = [];
  const indices: number[] = [];
  const up = new THREE.Vector3(0, 1, 0);
  const vA = new THREE.Vector3();
  const vB = new THREE.Vector3();
  const dir = new THREE.Vector3();
  const quat = new THREE.Quaternion();
  const mat = new THREE.Matrix4();
  const nMat = new THREE.Matrix3();
  const p = new THREE.Vector3();
  const n = new THREE.Vector3();

  let vOffset = 0;
  for (const sp of specs) {
    vA.set(sp.start[0], sp.start[1], sp.start[2]);
    vB.set(sp.end[0], sp.end[1], sp.end[2]);
    dir.subVectors(vB, vA);
    const len = dir.length();
    if (len < 1e-4) continue;
    dir.divideScalar(len);

    const cyl = new THREE.CylinderGeometry(sp.r1, sp.r0, len, segs, 1, false);
    cyl.translate(0, len * 0.5, 0);
    quat.setFromUnitVectors(up, dir);
    mat.compose(vA, quat, new THREE.Vector3(1, 1, 1));
    nMat.getNormalMatrix(mat);

    const posAttr = cyl.attributes.position as THREE.BufferAttribute;
    const normAttr = cyl.attributes.normal as THREE.BufferAttribute;
    const uvAttr = cyl.attributes.uv as THREE.BufferAttribute;
    const idxAttr = cyl.index!;

    for (let i = 0; i < posAttr.count; i++) {
      p.fromBufferAttribute(posAttr, i).applyMatrix4(mat);
      n.fromBufferAttribute(normAttr, i).applyMatrix3(nMat).normalize();
      positions.push(p.x, p.y, p.z);
      normals.push(n.x, n.y, n.z);
      uvs.push(uvAttr.getX(i), uvAttr.getY(i));
    }
    for (let i = 0; i < idxAttr.count; i++) {
      indices.push(idxAttr.getX(i) + vOffset);
    }
    vOffset += posAttr.count;
    cyl.dispose();
  }

  const geo = new THREE.BufferGeometry();
  geo.setAttribute('position', new THREE.Float32BufferAttribute(positions, 3));
  geo.setAttribute('normal', new THREE.Float32BufferAttribute(normals, 3));
  geo.setAttribute('uv', new THREE.Float32BufferAttribute(uvs, 2));
  geo.setIndex(indices);
  geo.computeBoundingSphere();
  sharedFrontierTwigGeometry = geo;
  return geo;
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
    const l0 = Math.round(155 * shade);
    const l1 = Math.round(245 * shade);
    // Neutral luminance leaf shading so instanceColor cleanly tints BOTH lush green and autumn red/orange/russet
    grad.addColorStop(0, `rgb(${Math.round(l0 * 0.96)}, ${l0}, ${Math.round(l0 * 0.95)})`);
    grad.addColorStop(1, `rgb(${Math.round(l1 * 0.99)}, ${l1}, ${Math.round(l1 * 0.97)})`);

    ctx.fillStyle = grad;
    ctx.beginPath();
    ctx.moveTo(0, 0);
    ctx.bezierCurveTo(-width, -length * 0.3, -width * 0.7, -length * 0.78, 0, -length);
    ctx.bezierCurveTo(width * 0.7, -length * 0.78, width, -length * 0.3, 0, 0);
    ctx.closePath();
    ctx.fill();

    // Crisp central leaf vein
    ctx.strokeStyle = `rgba(255, 255, 248, ${0.38 * shade})`;
    ctx.lineWidth = 2;
    ctx.beginPath();
    ctx.moveTo(0, -4);
    ctx.lineTo(0, -length * 0.88);
    ctx.stroke();

    ctx.restore();
  }

  // Draw a lush, dense 18-leaf overlapping broadleaf oak spray (deep shaded inner leaves -> bright sunlit outer crown)
  const cx = size * 0.5;
  const cy = size * 0.86;
  // Back shaded fuller layer
  drawSingleLeaf(cx - 8, cy - 6, 126, 46, -1.02, 0.68);
  drawSingleLeaf(cx + 8, cy - 6, 128, 46, 1.02, 0.70);
  drawSingleLeaf(cx - 12, cy - 16, 144, 50, -0.74, 0.74);
  drawSingleLeaf(cx + 12, cy - 16, 146, 50, 0.74, 0.76);
  drawSingleLeaf(cx - 6, cy - 28, 158, 52, -0.46, 0.80);
  drawSingleLeaf(cx + 6, cy - 28, 158, 52, 0.46, 0.82);
  // Mid overlapping botanical cluster
  drawSingleLeaf(cx - 22, cy - 42, 118, 44, -0.88, 0.86);
  drawSingleLeaf(cx + 22, cy - 42, 118, 44, 0.88, 0.88);
  drawSingleLeaf(cx - 16, cy - 48, 134, 46, -0.54, 0.90);
  drawSingleLeaf(cx + 16, cy - 48, 134, 46, 0.54, 0.92);
  drawSingleLeaf(cx - 8, cy - 52, 142, 48, -0.24, 0.95);
  drawSingleLeaf(cx + 8, cy - 52, 142, 48, 0.24, 0.96);
  // Bright sunlit top/front crown leaves
  drawSingleLeaf(cx - 32, cy - 72, 102, 40, -0.66, 0.98);
  drawSingleLeaf(cx + 32, cy - 72, 102, 40, 0.66, 1.00);
  drawSingleLeaf(cx - 14, cy - 78, 112, 42, -0.32, 1.04);
  drawSingleLeaf(cx + 14, cy - 78, 112, 42, 0.32, 1.05);
  drawSingleLeaf(cx, cy - 58, 148, 50, -0.05, 1.06);
  drawSingleLeaf(cx, cy - 74, 126, 46, 0.06, 1.10);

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
  // 3 overlapping 10-tuft billowing oak canopy puffs per tip (= 30 dense broadleaf tufts per tip!)
  const puffsPerTip = 3;
  const totalInstances = Math.max(1, tips.length * puffsPerTip);

  const windTimeUniform = { value: 0 };
  const material = new THREE.MeshStandardMaterial({
    map: getLeafClusterTexture(),
    alphaTest: 0.32,
    side: THREE.DoubleSide,
    roughness: 0.74,
    metalness: 0.0,
  });
  attachLeafWindShader(material, windTimeUniform, 1.35, 0.06, { sunlitShading: true });

  const mesh = new THREE.InstancedMesh(getCanopyPuffGeometry(), material, totalInstances);
  mesh.castShadow = false;
  mesh.receiveShadow = true;

  const colors: LeafColorPair[] = [];
  const dummy = new THREE.Object3D();
  const up = new THREE.Vector3(0, 1, 0);
  const baseGreenA = new THREE.Color(0x3a8240);
  const baseGreenB = new THREE.Color(0x6db34e);

  let idx = 0;
  for (const tip of tips) {
    const rawCladeCol = new THREE.Color(tip.groupColor);
    const tintedCladeCol = baseGreenB.clone().lerp(rawCladeCol, 0.72);

    for (let k = 0; k < puffsPerTip; k++) {
      const offset =
        k === 0
          ? tip.tangent.clone().multiplyScalar(tip.scale * 0.45)
          : new THREE.Vector3(
              rng.range(-1, 1),
              rng.range(-0.35, 0.85),
              rng.range(-1, 1),
            )
              .normalize()
              .multiplyScalar(rng.range(0.7, 1.65) * tip.scale);

      const pos = tip.pos.clone().add(offset);

      const dir = tip.tangent
        .clone()
        .lerp(up, 0.45)
        .add(new THREE.Vector3(rng.range(-0.35, 0.35), rng.range(-0.1, 0.3), rng.range(-0.35, 0.35)))
        .normalize();
      const baseQuat = new THREE.Quaternion().setFromUnitVectors(up, dir);
      const twist = new THREE.Quaternion().setFromAxisAngle(dir, rng.range(0, Math.PI * 2));
      baseQuat.premultiply(twist);

      const scale = tip.scale * (k === 0 ? rng.range(2.6, 3.2) : rng.range(2.0, 2.7));
      const naturalColor = baseGreenA
        .clone()
        .lerp(baseGreenB, rng.next())
        .multiplyScalar(rng.range(0.86, 1.14));

      const cladeColor = tintedCladeCol.clone().multiplyScalar(rng.range(0.86, 1.14));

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
