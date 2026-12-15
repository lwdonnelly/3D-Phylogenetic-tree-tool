import * as THREE from 'three';

export interface CrawlSample {
  pos: THREE.Vector3;
  tangent: THREE.Vector3;
  uAxis: THREE.Vector3;
  vAxis: THREE.Vector3;
  radius: number;
}

export interface CrawlBranch {
  id: number;
  parentId: number | null;
  childIds: number[];
  name: string;
  leafCount: number;
  isLeaf: boolean;
  arcLength: number;
  sampleAt: (t: number) => CrawlSample;
}

export interface CrawlTreeAdapter {
  getRootId: () => number;
  getBranch: (id: number) => CrawlBranch | null;
  ensureExpanded?: (id: number) => void;
  /** Called periodically while ant climbs in Fractal mode to trigger smooth scale rebasing. */
  ensureAntRebase?: (branchId: number, antT: number) => void;
}

export interface CurveSampleParams {
  p0: THREE.Vector3;
  p1: THREE.Vector3;
  p2: THREE.Vector3;
  startTangent: THREE.Vector3;
  startU: THREE.Vector3;
  startRadius: number;
  bodyRadius: number;
  endRadius: number;
  isRootBase: boolean;
  worldOffset?: THREE.Vector3;
}

/**
 * Evaluates exact position, parallel-transported orthonormal frame, and surface
 * radius along a curved quadratic Bézier branch so the ant clings flush to bark.
 */
export function sampleBranchCurve(params: CurveSampleParams, rawT: number): CrawlSample {
  const t = THREE.MathUtils.clamp(rawT, 0, 1);
  const omt = 1 - t;

  const pos = new THREE.Vector3()
    .addScaledVector(params.p0, omt * omt)
    .addScaledVector(params.p1, 2 * omt * t)
    .addScaledVector(params.p2, t * t);
  if (params.worldOffset) pos.add(params.worldOffset);

  const d0 = new THREE.Vector3().subVectors(params.p1, params.p0);
  const d1 = new THREE.Vector3().subVectors(params.p2, params.p1);
  const tangent = new THREE.Vector3()
    .addScaledVector(d0, 2 * omt)
    .addScaledVector(d1, 2 * t);
  if (tangent.lengthSq() < 1e-8) {
    tangent.copy(params.startTangent);
  } else {
    tangent.normalize();
  }

  const q = new THREE.Quaternion().setFromUnitVectors(params.startTangent, tangent);
  const uAxis = params.startU.clone().applyQuaternion(q);
  uAxis.addScaledVector(tangent, -uAxis.dot(tangent)).normalize();
  const vAxis = new THREE.Vector3().crossVectors(tangent, uAxis).normalize();

  const collarBlend = THREE.MathUtils.smoothstep(t, 0, 0.28);
  const collared = THREE.MathUtils.lerp(params.startRadius, params.bodyRadius, collarBlend);
  let radius = THREE.MathUtils.lerp(collared, params.endRadius, t);
  if (params.isRootBase && t < 0.35) {
    const flare = 1 - t / 0.35;
    radius *= 1 + 0.28 * flare * flare;
  }
  radius = Math.max(0.02, radius);

  return { pos, tangent, uAxis, vAxis, radius };
}

export function estimateCurveLength(p0: THREE.Vector3, p1: THREE.Vector3, p2: THREE.Vector3): number {
  const chord = p0.distanceTo(p2);
  const poly = p0.distanceTo(p1) + p1.distanceTo(p2);
  return Math.max(0.5, 0.5 * (chord + poly));
}
