import * as THREE from 'three';
import { CrawlBranch, CrawlSample, CrawlTreeAdapter } from './crawlAdapter';

export interface ForkOption {
  id: number;
  name: string;
  leafCount: number;
  isLeaf: boolean;
  isAimed: boolean;
  isHighlighted: boolean;
}

export interface AntCallbacks {
  onEnterBranch: (branch: CrawlBranch) => void;
  onReachLeaf: (branch: CrawlBranch) => void;
  onForkOptionsChange: (options: ForkOption[] | null) => void;
  onHighlightForkBranch?: (branchId: number | null) => void;
}

interface LegRig {
  pivot: THREE.Group;
  baseRotY: number;
  baseRotZ: number;
  tripod: 0 | 1;
  side: -1 | 1;
}

interface AntVisual {
  root: THREE.Group;
  bodyGroup: THREE.Group;
  legs: LegRig[];
  antennaL: THREE.Group;
  antennaR: THREE.Group;
  dispose: () => void;
}

interface BoundaryBlend {
  fromPos: THREE.Vector3;
  fromNormal: THREE.Vector3;
  fromScale: number;
  progress: number;
  duration: number;
}

function closestSampleOnBranch(
  branch: CrawlBranch,
  point: THREE.Vector3,
): { t: number; sample: CrawlSample; distSq: number } {
  let bestT = 0.5;
  let bestSample = branch.sampleAt(0.5);
  let bestDistSq = Infinity;

  const steps = 8;
  for (let i = 0; i <= steps; i++) {
    const t = i / steps;
    const s = branch.sampleAt(t);
    const d2 = s.pos.distanceToSquared(point);
    if (d2 < bestDistSq) {
      bestDistSq = d2;
      bestT = t;
      bestSample = s;
    }
  }

  let span = 1 / steps;
  for (let iter = 0; iter < 3; iter++) {
    span *= 0.5;
    for (const candT of [bestT - span, bestT + span]) {
      if (candT < 0 || candT > 1) continue;
      const s = branch.sampleAt(candT);
      const d2 = s.pos.distanceToSquared(point);
      if (d2 < bestDistSq) {
        bestDistSq = d2;
        bestT = candT;
        bestSample = s;
      }
    }
  }

  return { t: bestT, sample: bestSample, distSq: bestDistSq };
}

function createAntVisual(): AntVisual {
  const root = new THREE.Group();
  root.name = 'PlayerAnt';

  const bodyGroup = new THREE.Group();
  root.add(bodyGroup);

  const geometries: THREE.BufferGeometry[] = [];
  const materials: THREE.Material[] = [];

  const trackGeo = <T extends THREE.BufferGeometry>(g: T): T => {
    geometries.push(g);
    return g;
  };
  const trackMat = <T extends THREE.Material>(m: T): T => {
    materials.push(m);
    return m;
  };

  const chitinDark = trackMat(
    new THREE.MeshStandardMaterial({
      color: 0x5c1f14,
      emissive: 0x260904,
      emissiveIntensity: 0.25,
      roughness: 0.28,
      metalness: 0.18,
    }),
  );
  const chitinWarm = trackMat(
    new THREE.MeshStandardMaterial({
      color: 0x8c331e,
      emissive: 0x330d05,
      emissiveIntensity: 0.22,
      roughness: 0.26,
      metalness: 0.16,
    }),
  );
  const eyeMat = trackMat(
    new THREE.MeshStandardMaterial({
      color: 0x090b10,
      roughness: 0.08,
      metalness: 0.5,
    }),
  );

  // Gaster (abdomen)
  const gasterGeo = trackGeo(new THREE.SphereGeometry(0.32, 16, 12));
  gasterGeo.scale(0.86, 0.8, 1.38);
  const gaster = new THREE.Mesh(gasterGeo, chitinDark);
  gaster.position.set(0, 0.36, -0.62);
  gaster.rotation.x = 0.14;
  gaster.castShadow = true;
  bodyGroup.add(gaster);

  const bandGeo = trackGeo(new THREE.TorusGeometry(0.245, 0.035, 8, 18));
  const band = new THREE.Mesh(bandGeo, chitinWarm);
  band.position.set(0, 0.37, -0.58);
  band.rotation.x = 0.14;
  bodyGroup.add(band);

  // Petiole
  const petioleGeo = trackGeo(new THREE.SphereGeometry(0.11, 10, 8));
  const petiole = new THREE.Mesh(petioleGeo, chitinWarm);
  petiole.position.set(0, 0.29, -0.22);
  bodyGroup.add(petiole);

  // Thorax
  const thoraxGeo = trackGeo(new THREE.SphereGeometry(0.22, 14, 10));
  thoraxGeo.scale(0.82, 0.85, 1.45);
  const thorax = new THREE.Mesh(thoraxGeo, chitinWarm);
  thorax.position.set(0, 0.34, 0.1);
  thorax.castShadow = true;
  bodyGroup.add(thorax);

  // Head
  const headGeo = trackGeo(new THREE.SphereGeometry(0.21, 14, 12));
  headGeo.scale(1.02, 0.88, 1.08);
  const head = new THREE.Mesh(headGeo, chitinDark);
  head.position.set(0, 0.37, 0.52);
  head.rotation.x = 0.24;
  head.castShadow = true;
  bodyGroup.add(head);

  const eyeGeo = trackGeo(new THREE.SphereGeometry(0.065, 10, 8));
  for (const side of [-1, 1] as const) {
    const eye = new THREE.Mesh(eyeGeo, eyeMat);
    eye.position.set(side * 0.16, 0.42, 0.57);
    bodyGroup.add(eye);
  }

  const mandibleGeo = trackGeo(new THREE.ConeGeometry(0.045, 0.18, 6));
  for (const side of [-1, 1] as const) {
    const m = new THREE.Mesh(mandibleGeo, chitinWarm);
    m.position.set(side * 0.08, 0.26, 0.72);
    m.rotation.set(Math.PI * 0.58, 0, side * 0.38);
    bodyGroup.add(m);
  }

  const scapeGeo = trackGeo(new THREE.CylinderGeometry(0.018, 0.022, 0.28, 6));
  scapeGeo.translate(0, 0.14, 0);
  const flagGeo = trackGeo(new THREE.CylinderGeometry(0.012, 0.018, 0.32, 6));
  flagGeo.translate(0, 0.16, 0);

  function makeAntenna(side: -1 | 1): THREE.Group {
    const pivot = new THREE.Group();
    pivot.position.set(side * 0.09, 0.43, 0.65);

    const scape = new THREE.Mesh(scapeGeo, chitinWarm);
    scape.rotation.set(0.75, 0, -side * 0.55);
    pivot.add(scape);

    const elbow = new THREE.Group();
    elbow.position.set(side * 0.12, 0.18, 0.18);
    const flag = new THREE.Mesh(flagGeo, chitinDark);
    flag.rotation.set(1.25, 0, -side * 0.18);
    elbow.add(flag);
    pivot.add(elbow);

    bodyGroup.add(pivot);
    return pivot;
  }

  const antennaL = makeAntenna(-1);
  const antennaR = makeAntenna(1);

  const femurGeo = trackGeo(new THREE.CylinderGeometry(0.022, 0.028, 0.34, 6));
  femurGeo.translate(0, 0.17, 0);
  const tibiaGeo = trackGeo(new THREE.CylinderGeometry(0.014, 0.022, 0.46, 6));
  tibiaGeo.translate(0, -0.23, 0);

  const legs: LegRig[] = [];
  const legSpecs: Array<{ z: number; yaw: number; tripod: 0 | 1 }> = [
    { z: 0.26, yaw: 0.48, tripod: 0 },
    { z: 0.08, yaw: 0.0, tripod: 1 },
    { z: -0.10, yaw: -0.52, tripod: 0 },
  ];

  for (const side of [-1, 1] as const) {
    legSpecs.forEach((spec, idx) => {
      const pivot = new THREE.Group();
      pivot.position.set(side * 0.14, 0.30, spec.z);

      const femur = new THREE.Mesh(femurGeo, chitinDark);
      femur.rotation.z = -side * 0.92;
      femur.castShadow = true;
      pivot.add(femur);

      const knee = new THREE.Group();
      knee.position.set(side * 0.27, 0.21, 0);
      const tibia = new THREE.Mesh(tibiaGeo, chitinWarm);
      tibia.rotation.z = side * 0.28;
      tibia.castShadow = true;
      knee.add(tibia);
      pivot.add(knee);

      const baseRotY = side * spec.yaw;
      const baseRotZ = 0;
      pivot.rotation.y = baseRotY;
      bodyGroup.add(pivot);

      const tripod: 0 | 1 = ((idx + (side === 1 ? 1 : 0)) % 2) as 0 | 1;
      legs.push({ pivot, baseRotY, baseRotZ, tripod, side });
    });
  }

  return {
    root,
    bodyGroup,
    legs,
    antennaL,
    antennaR,
    dispose: () => {
      for (const g of geometries) g.dispose();
      for (const m of materials) m.dispose();
    },
  };
}

export class AntController {
  public readonly group = new THREE.Group();

  private readonly visual: AntVisual;
  private adapter: CrawlTreeAdapter | null = null;
  private active = false;

  // Ant surface coordinates on current branch
  private branchId = 0;
  private t = 0.07;
  private minBranchT = 0.04;
  private theta = -Math.PI * 0.5;
  /** Free steering heading on local (tangent, circum) bark plane: 0 = straight up branch. */
  private heading = 0;
  private gaitPhase = 0;
  private notifiedLeafId: number | null = null;
  private lastForkSignature = '';
  private highlightedForkChildId: number | null = null;
  private lastExitedBranchId: number | null = null;
  private boundaryCooldown = 0;
  private boundaryBlend: BoundaryBlend | null = null;

  // Chase camera rig state
  private camDist = 25;
  private camYawOffset = 0;
  private camPitchOffset = 0.56;
  private isDraggingCam = false;
  private lastPointerX = 0;
  private lastPointerY = 0;
  private readonly smoothCamPos = new THREE.Vector3();
  private readonly smoothLookAt = new THREE.Vector3();
  private camInitialized = false;

  // Original free-steering controls: W/S crawl forward/back, A/D steer heading left/right
  private readonly keys = {
    forward: false,
    back: false,
    left: false,
    right: false,
    sprint: false,
  };

  // Reusable world vectors
  private readonly antWorldPos = new THREE.Vector3();
  private readonly antWorldNormal = new THREE.Vector3(0, 0, 1);
  private readonly antWorldForward = new THREE.Vector3(0, 1, 0);
  private readonly antWorldRight = new THREE.Vector3(1, 0, 0);
  private currentAntScale = 1.0;

  private readonly antPointers = new Map<number, { x: number; y: number }>();
  private lastAntPinchDist: number | null = null;

  constructor(
    private readonly camera: THREE.PerspectiveCamera,
    canvas: HTMLCanvasElement,
    private readonly callbacks: AntCallbacks,
  ) {
    this.visual = createAntVisual();
    this.group.add(this.visual.root);
    this.group.visible = false;

    window.addEventListener('keydown', this.handleKeyDown);
    window.addEventListener('keyup', this.handleKeyUp);

    canvas.addEventListener('pointerdown', (e) => {
      if (!this.active) return;
      if (e.pointerType === 'touch') {
        this.antPointers.set(e.pointerId, { x: e.clientX, y: e.clientY });
        if (this.antPointers.size === 2) {
          const pts = Array.from(this.antPointers.values());
          this.lastAntPinchDist = Math.hypot(pts[0].x - pts[1].x, pts[0].y - pts[1].y);
          this.isDraggingCam = false;
          return;
        }
      }
      if (e.button !== 0) return;
      this.isDraggingCam = true;
      this.lastPointerX = e.clientX;
      this.lastPointerY = e.clientY;
    });
    window.addEventListener('pointermove', (e) => {
      if (!this.active) return;
      if (e.pointerType === 'touch' && this.antPointers.has(e.pointerId)) {
        this.antPointers.set(e.pointerId, { x: e.clientX, y: e.clientY });
        if (this.antPointers.size === 2) {
          const pts = Array.from(this.antPointers.values());
          const dist = Math.hypot(pts[0].x - pts[1].x, pts[0].y - pts[1].y);
          if (this.lastAntPinchDist && dist > 1) {
            const ratio = this.lastAntPinchDist / dist;
            this.camDist = THREE.MathUtils.clamp(this.camDist * ratio, 9, 95);
          }
          this.lastAntPinchDist = dist;
          return;
        }
      }
      if (!this.isDraggingCam) return;
      const dx = e.clientX - this.lastPointerX;
      const dy = e.clientY - this.lastPointerY;
      this.lastPointerX = e.clientX;
      this.lastPointerY = e.clientY;
      this.camYawOffset -= dx * 0.006;
      this.camPitchOffset = THREE.MathUtils.clamp(this.camPitchOffset + dy * 0.005, 0.18, 1.15);
    });
    const endPointer = (e: PointerEvent) => {
      this.antPointers.delete(e.pointerId);
      if (this.antPointers.size < 2) {
        this.lastAntPinchDist = null;
      }
      if (this.antPointers.size === 0) {
        this.isDraggingCam = false;
      }
    };
    window.addEventListener('pointerup', endPointer);
    window.addEventListener('pointercancel', endPointer);
    canvas.addEventListener(
      'wheel',
      (e) => {
        if (!this.active) return;
        const factor = e.deltaY > 0 ? 1.12 : 1 / 1.12;
        this.camDist = THREE.MathUtils.clamp(this.camDist * factor, 9, 95);
      },
      { passive: true },
    );
  }

  /** Virtual touch controls for mobile on-screen Ant D-Pad & Sprint button. */
  public setVirtualKey(
    key: 'forward' | 'back' | 'left' | 'right' | 'sprint',
    pressed: boolean,
  ): void {
    this.keys[key] = pressed;
  }

  public clearVirtualKeys(): void {
    this.keys.forward = false;
    this.keys.back = false;
    this.keys.left = false;
    this.keys.right = false;
    this.keys.sprint = false;
  }

  public isActive(): boolean {
    return this.active;
  }

  public getCurrentBranchId(): number {
    return this.branchId;
  }

  public getCurrentPoseState(): { branchId: number; t: number; theta: number } {
    return {
      branchId: this.branchId,
      t: this.t,
      theta: this.theta,
    };
  }

  public setAdapter(adapter: CrawlTreeAdapter | null): void {
    this.adapter = adapter;
    if (this.active && adapter) {
      this.spawnAtTreeBase();
    }
  }

  public setActive(enabled: boolean): void {
    if (this.active === enabled) return;
    this.active = enabled;
    this.group.visible = enabled;
    this.clearKeys();

    if (enabled && this.adapter) {
      this.spawnAtTreeBase();
    } else {
      this.boundaryBlend = null;
      this.lastForkSignature = '';
      this.setHighlightedForkBranch(null);
      this.callbacks.onForkOptionsChange(null);
    }
  }

  public spawnAtTreeBase(): void {
    if (!this.adapter) return;
    this.branchId = this.adapter.getRootId();
    this.minBranchT = 0.04;
    this.t = 0.07;
    this.theta = -Math.PI * 0.5;
    this.heading = 0;
    this.setHighlightedForkBranch(null);
    this.lastExitedBranchId = null;
    this.notifiedLeafId = null;
    this.boundaryBlend = null;
    this.boundaryCooldown = 0;
    this.camYawOffset = 0;
    this.camPitchOffset = 0.56;
    this.camDist = 25;
    this.camInitialized = false;

    const branch = this.adapter.getBranch(this.branchId);
    if (branch) {
      const s = branch.sampleAt(this.t);
      this.updateAntPose(s);
      this.snapCameraBehindAnt(s);
      this.callbacks.onEnterBranch(branch);
      this.updateForkHud(branch);
    }
  }

  public applyFloatingOriginTransform(offset: THREE.Vector3, scale: number): void {
    if (!this.active) return;
    this.antWorldPos.add(offset).multiplyScalar(scale);
    this.currentAntScale *= scale;
    this.smoothCamPos.add(offset).multiplyScalar(scale);
    this.smoothLookAt.add(offset).multiplyScalar(scale);
    if (this.boundaryBlend) {
      this.boundaryBlend.fromPos.add(offset).multiplyScalar(scale);
      this.boundaryBlend.fromScale *= scale;
    }
  }

  /**
   * Toggles a 3D preview highlight on a fork path ahead (`1`–`5` or clicking a Fork HUD chip)
   * without forcing a fork choice or moving the ant — so you can see where each path goes
   * and steer onto it naturally.
   */
  public toggleHighlightForkBranch(childId: number): void {
    if (!this.active || !this.adapter) return;
    const branch = this.adapter.getBranch(this.branchId);
    if (!branch || !branch.childIds.includes(childId)) return;

    const nextHighlight = this.highlightedForkChildId === childId ? null : childId;
    this.setHighlightedForkBranch(nextHighlight);
    this.updateForkHud(branch);
  }

  public clearHighlightForkBranch(): void {
    if (this.highlightedForkChildId === null) return;
    this.setHighlightedForkBranch(null);
    const branch = this.adapter?.getBranch(this.branchId);
    if (branch) this.updateForkHud(branch);
  }

  private setHighlightedForkBranch(branchId: number | null): void {
    if (this.highlightedForkChildId === branchId) return;
    this.highlightedForkChildId = branchId;
    this.callbacks.onHighlightForkBranch?.(branchId);
  }

  private clearHighlightUnlessSibling(nextBranch: CrawlBranch): void {
    if (this.highlightedForkChildId === null) return;
    if (this.highlightedForkChildId === nextBranch.id) {
      this.setHighlightedForkBranch(null);
      return;
    }
    const hlBranch = this.adapter?.getBranch(this.highlightedForkChildId);
    const isSiblingOfNext =
      hlBranch !== null &&
      hlBranch !== undefined &&
      nextBranch.parentId !== null &&
      hlBranch.parentId === nextBranch.parentId;
    if (!isSiblingOfNext) {
      this.setHighlightedForkBranch(null);
    }
  }

  /**
   * Tests whether `point` lies inside `branch`'s actual 3D bark mesh (curved tube for t < 1,
   * plus the rounded `0.78 * r` hemispherical dome at t = 1 — never an oversized full sphere past t = 1!).
   */
  private sampleBranchPenetration(
    branch: CrawlBranch,
    point: THREE.Vector3,
  ): {
    inside: boolean;
    onEndDome: boolean;
    t: number;
    radialDist: number;
    sample: CrawlSample;
    outNormal: THREE.Vector3;
    surfacePos: THREE.Vector3;
  } {
    const { t, sample } = closestSampleOnBranch(branch, point);
    const toPt = new THREE.Vector3().subVectors(point, sample.pos);
    const axial = toPt.dot(sample.tangent);
    const radialVec = toPt.clone().addScaledVector(sample.tangent, -axial);
    const radialDist = radialVec.length();
    const r = Math.max(0.05, sample.radius);

    // Behind/below the start of `branch` (t = 0): never treat it as an infinite backward cylinder!
    if (t <= 0.005 && axial < -0.05) {
      const outNormal =
        radialDist > 1e-5
          ? radialVec.clone().divideScalar(radialDist)
          : this.antWorldNormal.clone();
      return {
        inside: false,
        onEndDome: false,
        t,
        radialDist,
        sample,
        outNormal,
        surfacePos: point.clone(),
      };
    }

    // Past the tip of `branch`: test against its true flattened dome (height = 0.78 * r)
    if (t >= 0.995 && axial > 0) {
      const domeH = r * 0.78;
      const nx = radialDist / r;
      const ny = axial / domeH;
      const ellipSq = nx * nx + ny * ny;
      const outNormal = new THREE.Vector3();
      if (radialDist > 1e-5) {
        outNormal.copy(radialVec).multiplyScalar(1 / (r * r));
      }
      outNormal.addScaledVector(sample.tangent, axial / (domeH * domeH));
      if (outNormal.lengthSq() < 1e-8) outNormal.copy(sample.tangent);
      else outNormal.normalize();

      const scale = ellipSq > 1e-8 ? 1 / Math.sqrt(ellipSq) : 1;
      const surfacePos = sample.pos
        .clone()
        .addScaledVector(radialVec, scale)
        .addScaledVector(sample.tangent, axial * scale)
        .addScaledVector(outNormal, 0.05);

      return {
        inside: ellipSq < 1.0,
        onEndDome: true,
        t,
        radialDist,
        sample,
        outNormal,
        surfacePos,
      };
    }

    // Along the branch body cylinder (0 <= t < 0.995)
    const outNormal =
      radialDist > 1e-5
        ? radialVec.clone().divideScalar(radialDist)
        : this.antWorldNormal.clone();
    const minSurfaceDist = r + 0.05;
    const surfacePos = sample.pos.clone().addScaledVector(outNormal, minSurfaceDist);

    return {
      inside: radialDist < minSurfaceDist,
      onEndDome: false,
      t,
      radialDist,
      sample,
      outNormal,
      surfacePos,
    };
  }

  /**
   * Finds the smallest `t` on `childBranch` right where its visible bark surface
   * emerges outside `parentBranch`'s tube+dome AND any thicker sibling trunk
   * (so choosing a side branch lands directly on its visible bark, never buried
   * inside the thicker main trunk beside it!).
   */
  private computeEmergenceT(
    parentBranch: CrawlBranch | null,
    childBranch: CrawlBranch,
    approachNormal?: THREE.Vector3,
  ): number {
    if (!parentBranch) return 0.01;
    const parentEnd = parentBranch.sampleAt(1.0);
    const childStart = childBranch.sampleAt(0.0);
    if (childStart.radius >= parentEnd.radius * 0.85) return 0.01;

    // Gather thicker siblings at this fork so side branches emerge cleanly past the main trunk
    const thickerSiblings: CrawlBranch[] = [];
    if (this.adapter) {
      for (const sibId of parentBranch.childIds) {
        if (sibId === childBranch.id) continue;
        const sib = this.adapter.getBranch(sibId);
        if (sib && sib.sampleAt(0.0).radius > childStart.radius * 1.08) {
          thickerSiblings.push(sib);
        }
      }
    }

    const trueNormal = new THREE.Vector3();
    const surfacePt = new THREE.Vector3();
    for (let probe = 0.04; probe <= 0.46; probe += 0.02) {
      const s = childBranch.sampleAt(probe);
      if (approachNormal) {
        // Project approachNormal onto childBranch's actual cross-section (matching updateAntPose!)
        const nU = approachNormal.dot(s.uAxis);
        const nV = approachNormal.dot(s.vAxis);
        if (nU * nU + nV * nV > 1e-5) {
          const theta = Math.atan2(nV, nU);
          trueNormal
            .set(0, 0, 0)
            .addScaledVector(s.uAxis, Math.cos(theta))
            .addScaledVector(s.vAxis, Math.sin(theta))
            .normalize();
        } else {
          trueNormal.copy(s.uAxis);
        }
        surfacePt.copy(s.pos).addScaledVector(trueNormal, s.radius + 0.05);
      } else {
        surfacePt.copy(s.pos).addScaledVector(s.tangent, s.radius * 0.5);
      }
      if (this.sampleBranchPenetration(parentBranch, surfacePt).inside) continue;
      let blockedBySibling = false;
      for (const sib of thickerSiblings) {
        if (this.sampleBranchPenetration(sib, surfacePt).inside) {
          blockedBySibling = true;
          break;
        }
      }
      if (!blockedBySibling) {
        return probe;
      }
    }
    return 0.24;
  }

  public update(dt: number, elapsed: number): void {
    if (!this.active || !this.adapter) return;

    if (this.boundaryCooldown > 0) {
      this.boundaryCooldown = Math.max(0, this.boundaryCooldown - dt);
    }

    let branch = this.adapter.getBranch(this.branchId);
    if (!branch) {
      this.spawnAtTreeBase();
      branch = this.adapter.getBranch(this.branchId);
      if (!branch) return;
    }

    if (this.t > 0.12 && this.adapter.ensureExpanded) {
      this.adapter.ensureExpanded(branch.id);
    }

    const sample = branch.sampleAt(this.t);

    // Original free-steering controls: A/D turn heading on the bark, W/S crawl forward/back
    const turnSpeed = 2.6;
    if (this.keys.left) {
      this.heading -= turnSpeed * dt;
    }
    if (this.keys.right) {
      this.heading += turnSpeed * dt;
    }

    while (this.heading > Math.PI) this.heading -= Math.PI * 2;
    while (this.heading < -Math.PI) this.heading += Math.PI * 2;

    const baseSpeed = Math.max(4.8, sample.radius * 3.4);
    const speed = baseSpeed * (this.keys.sprint ? 2.1 : 1.0);
    let moveDir = 0;
    if (this.keys.forward) moveDir += 1;
    if (this.keys.back) moveDir -= 1;

    const travelDist = moveDir * speed * dt;
    let dArc = 0;
    let dCirc = 0;
    if (Math.abs(travelDist) > 1e-5) {
      dArc = Math.cos(this.heading) * travelDist;
      dCirc = Math.sin(this.heading) * travelDist;

      this.t += dArc / Math.max(0.5, branch.arcLength);
      this.theta += dCirc / Math.max(0.15, sample.radius);
      this.gaitPhase += Math.abs(travelDist) * (4.2 / Math.max(0.42, this.currentAntScale));

      if (!this.isDraggingCam) {
        this.camYawOffset = THREE.MathUtils.lerp(this.camYawOffset, 0, Math.min(1, dt * 2.5));
      }
    }

    // Require genuine downward travel (not merely walking horizontally around the trunk!)
    // to cross a downward boundary onto the parent branch.
    const movingDownward = dArc < -1e-4 && Math.abs(dArc) >= Math.abs(dCirc) * 0.45;

    // Handle branch boundaries smoothly: no invisible walls on main trunks, minimal seam gap
    if (this.t >= 0.992 && dArc > 0 && this.boundaryCooldown <= 0) {
      if (branch.isLeaf || branch.childIds.length === 0) {
        this.t = 0.992;
        if (this.notifiedLeafId !== branch.id) {
          this.notifiedLeafId = branch.id;
          this.callbacks.onReachLeaf(branch);
        }
      } else {
        this.adapter.ensureExpanded?.(branch.id);
        let chosenId = this.resolveAlignedForkChild(branch, sample);
        let nextBranch = chosenId !== null ? this.adapter.getBranch(chosenId) : null;
        if (nextBranch) {
          let emergeT = this.computeEmergenceT(branch, nextBranch, this.antWorldNormal);

          // If `nextBranch` is a narrower side branch that hasn't even emerged out of its
          // thicker sibling trunk at this seam (landing spot is buried inside the trunk OR
          // requires jumping across the trunk to reach it!), flow smoothly onto that thicker
          // sibling trunk right under our feet instead of teleporting! Once the ant walks up
          // the trunk and physically reaches the side branch's emerging collar,
          // `resolveNeighborBarkCollision` will step smoothly onto it there.
          {
            const landSample = nextBranch.sampleAt(emergeT);
            const nU = this.antWorldNormal.dot(landSample.uAxis);
            const nV = this.antWorldNormal.dot(landSample.vAxis);
            const landNormal = new THREE.Vector3();
            if (nU * nU + nV * nV > 1e-5) {
              const theta = Math.atan2(nV, nU);
              landNormal
                .addScaledVector(landSample.uAxis, Math.cos(theta))
                .addScaledVector(landSample.vAxis, Math.sin(theta))
                .normalize();
            } else {
              landNormal.copy(landSample.uAxis);
            }
            const landPt = landSample.pos
              .clone()
              .addScaledVector(landNormal, landSample.radius + 0.05);
            const seamDist = landPt.distanceTo(this.antWorldPos);
            const nextStartR = nextBranch.sampleAt(0.0).radius;

            let bestThickerSib: CrawlBranch | null = null;
            let bestSibR = nextStartR * 1.04;
            for (const sibId of branch.childIds) {
              if (sibId === nextBranch.id) continue;
              const sib = this.adapter.getBranch(sibId);
              if (!sib) continue;
              const sibR = sib.sampleAt(0.0).radius;
              if (sibR <= bestSibR) continue;
              const notTouchingHere = !this.sampleBranchPenetration(nextBranch, this.antWorldPos).inside;
              const farLeap = seamDist > Math.max(2.2, sample.radius * 0.36);
              if (
                this.sampleBranchPenetration(sib, landPt).inside ||
                (notTouchingHere && farLeap)
              ) {
                bestThickerSib = sib;
                bestSibR = sibR;
              }
            }
            if (bestThickerSib) {
              nextBranch = bestThickerSib;
              emergeT = this.computeEmergenceT(branch, nextBranch, this.antWorldNormal);
            }
          }

          this.transitionToBranch(nextBranch, emergeT, emergeT, true);
          branch = nextBranch;
        } else {
          // Only pauses when dead-center between two symmetric Y-fork limbs — nudge A/D slightly to pick!
          this.t = 0.988;
        }
      }
    } else if (this.t <= this.minBranchT + 0.008 && movingDownward && this.boundaryCooldown <= 0) {
      if (branch.parentId !== null) {
        let parentBranch = this.adapter.getBranch(branch.parentId);
        if (!parentBranch && this.adapter.ensureAntRebase) {
          this.adapter.ensureAntRebase(branch.id, 0.0);
          parentBranch = this.adapter.getBranch(branch.parentId);
        }
        if (parentBranch) {
          // Only check sibling-trunk collar return when this branch actually emerged partway up
          // a thicker continuation trunk (`minBranchT >= 0.14`, e.g. Cyclostomata off Gnathostomata).
          let bestAttachSib: { sib: CrawlBranch; t: number; outNormal: THREE.Vector3; dist: number } | null = null;
          if (this.minBranchT >= 0.14 && !branch.isLeaf) {
            const parentTipDist = parentBranch.sampleAt(0.985).pos.distanceTo(this.antWorldPos);
            const parentEndR = parentBranch.sampleAt(1.0).radius;
            const myBaseR = branch.sampleAt(0.0).radius;
            for (const sibId of parentBranch.childIds) {
              if (sibId === branch.id) continue;
              const sib = this.adapter.getBranch(sibId);
              if (!sib || sib.isLeaf) continue;
              const sibBaseR = sib.sampleAt(0.0).radius;
              if (sibBaseR <= myBaseR * 1.15 || sibBaseR < parentEndR * 0.80) continue;
              const pen = this.sampleBranchPenetration(sib, this.antWorldPos);
              const dist = pen.surfacePos.distanceTo(this.antWorldPos);
              if (
                pen.t > 0.04 &&
                pen.t < 0.92 &&
                dist < parentTipDist * 0.65 &&
                (pen.inside || dist < Math.max(1.6, pen.sample.radius * 0.35))
              ) {
                if (!bestAttachSib || dist < bestAttachSib.dist) {
                  bestAttachSib = { sib, t: pen.t, outNormal: pen.outNormal, dist };
                }
              }
            }
          }

          if (bestAttachSib) {
            const sibMinT = this.computeEmergenceT(parentBranch, bestAttachSib.sib, bestAttachSib.outNormal);
            const safeT = THREE.MathUtils.clamp(bestAttachSib.t, sibMinT, 0.95);
            this.adoptBranchInPlace(bestAttachSib.sib, safeT, sibMinT, bestAttachSib.outNormal);
            branch = bestAttachSib.sib;
          } else {
            const grandParent =
              parentBranch.parentId !== null ? this.adapter.getBranch(parentBranch.parentId) : null;
            const parentMinT = this.computeEmergenceT(grandParent, parentBranch);
            this.transitionToBranch(parentBranch, 0.985, parentMinT, false);
            branch = parentBranch;
          }
        } else {
          this.t = this.minBranchT;
        }
      } else {
        this.t = 0.01;
      }
    } else {
      this.t = THREE.MathUtils.clamp(this.t, this.minBranchT, 0.992);
    }

    if (this.adapter.ensureAntRebase && !this.boundaryBlend) {
      this.adapter.ensureAntRebase(this.branchId, this.t);
      const refreshed = this.adapter.getBranch(this.branchId);
      if (refreshed) branch = refreshed;
    }

    if (this.boundaryBlend) {
      this.boundaryBlend.progress = Math.min(
        1,
        this.boundaryBlend.progress + dt / this.boundaryBlend.duration,
      );
      if (this.boundaryBlend.progress >= 1) {
        this.boundaryBlend = null;
      }
    }

    const finalSample = branch.sampleAt(this.t);
    this.updateAntPose(finalSample);

    // Prevent the ant from ever falling inside a thicker parent trunk or sibling limb at a fork crotch!
    const steppedToNeighbor = this.resolveNeighborBarkCollision(
      branch,
      Math.abs(travelDist) > 1e-4,
      travelDist,
      dArc,
      movingDownward,
    );
    if (steppedToNeighbor) {
      branch = steppedToNeighbor;
    }

    const activeSample = branch.sampleAt(this.t);
    this.animateAntLimbs(elapsed, Math.abs(travelDist) > 1e-4 || this.boundaryBlend !== null);
    this.updateChaseCamera(dt, activeSample, branch);
    this.updateForkHud(branch);
  }

  /**
   * Checks the ant's world position against its parent trunk and sibling branches.
   * If crawling along the underside/inner crotch of a side branch touches a thicker
   * neighbor's bark, either steps smoothly onto that neighbor's outer bark or pushes
   * the ant cleanly outside its surface so it can NEVER fall inside wood.
   */
  private resolveNeighborBarkCollision(
    currentBranch: CrawlBranch,
    isMoving: boolean,
    travelDist: number,
    dArc: number,
    movingDownward: boolean,
  ): CrawlBranch | null {
    if (!this.adapter || currentBranch.parentId === null) return null;

    const parentBranch = this.adapter.getBranch(currentBranch.parentId);
    const neighbors: CrawlBranch[] = [];
    if (parentBranch) {
      neighbors.push(parentBranch);
      for (const sibId of parentBranch.childIds) {
        if (sibId === currentBranch.id) continue;
        const sib = this.adapter.getBranch(sibId);
        if (sib) neighbors.push(sib);
      }
    }

    const curSample = currentBranch.sampleAt(this.t);
    const curBaseR = currentBranch.sampleAt(0.0).radius;

    for (const other of neighbors) {
      const pen = this.sampleBranchPenetration(other, this.antWorldPos);
      if (!pen.inside) continue;

      const isParent = other.id === currentBranch.parentId;
      const justExitedOther = other.id === this.lastExitedBranchId && this.boundaryCooldown > 0;

      // Case 1a: Walking from a narrower side branch onto a genuinely thicker sibling trunk's bark
      // (compare BOTH base radii AND local radii so two equal-sized tapered leaves/Y-forks NEVER ping-pong!)
      const otherIsThicker =
        !other.isLeaf &&
        other.sampleAt(0.0).radius > curBaseR * 1.08 &&
        pen.sample.radius > curSample.radius * 1.06;
      const shouldAdoptThickerSibling =
        !isParent &&
        otherIsThicker &&
        !pen.onEndDome &&
        pen.t < 0.96 &&
        !justExitedOther &&
        !this.boundaryBlend;

      // Case 1b: Entering a thinner side branch emerging out of the trunk — either by walking
      // straight UP into its collar OR by steering horizontally/diagonally into its SIDE wall!
      // Walking horizontally *below* its underside rim (`outNormal` pointing down, `walkingIntoCore` low)
      // still stays cleanly on the trunk with zero flicker!
      const moveSign = travelDist >= 0 ? 1 : -1;
      const moveDirWorld = this.antWorldForward.clone().multiplyScalar(moveSign);
      const walkingIntoCore = -moveDirWorld.dot(pen.outNormal);
      const forwardIntoOther = moveDirWorld.dot(pen.sample.tangent);
      const onUndersideRim = pen.outNormal.dot(curSample.tangent) < -0.52;
      const sideWallEntry =
        !onUndersideRim &&
        walkingIntoCore > 0.42 &&
        pen.radialDist < pen.sample.radius * 0.96;
      const upwardCoreEntry =
        dArc > 0.001 &&
        forwardIntoOther > 0.30 &&
        pen.radialDist < pen.sample.radius * 0.72;
      const shouldStepOntoEmergingSide =
        !isParent &&
        !currentBranch.isLeaf &&
        !otherIsThicker &&
        !pen.onEndDome &&
        pen.t >= 0.06 &&
        pen.t < 0.92 &&
        isMoving &&
        (sideWallEntry || upwardCoreEntry) &&
        this.boundaryCooldown <= 0 &&
        !justExitedOther &&
        !this.boundaryBlend;

      // Case 2: Backing down onto the parent trunk's cylindrical body (only when genuinely moving downward!)
      const nearContact = pen.surfacePos.distanceTo(this.antWorldPos) < Math.max(1.8, pen.sample.radius * 0.45);
      const shouldAdoptParent =
        isParent &&
        !pen.onEndDome &&
        pen.t < 0.97 &&
        nearContact &&
        !justExitedOther &&
        !this.boundaryBlend &&
        isMoving &&
        this.boundaryCooldown <= 0 &&
        movingDownward;

      if (shouldStepOntoEmergingSide) {
        // Place the ant cleanly right on the outer emerging bark of the side branch (zero jump!)
        const grandParent =
          other.parentId !== null ? this.adapter.getBranch(other.parentId) : null;
        const emergeOutNormal = pen.outNormal.clone();
        const otherMinT = this.computeEmergenceT(grandParent, other, emergeOutNormal);
        const safeT = THREE.MathUtils.clamp(Math.max(pen.t, otherMinT), otherMinT, 0.92);
        const destSample = other.sampleAt(safeT);
        const destPos = destSample.pos.clone().addScaledVector(emergeOutNormal, destSample.radius + 0.05);
        if (destPos.distanceTo(this.antWorldPos) < Math.max(2.6, destSample.radius * 0.72)) {
          this.adoptBranchInPlace(other, safeT, otherMinT, emergeOutNormal, 0.42);
          return other;
        }
      }

      if (shouldAdoptThickerSibling || shouldAdoptParent) {
        const grandParent =
          other.parentId !== null ? this.adapter.getBranch(other.parentId) : null;
        const otherMinT = this.computeEmergenceT(grandParent, other, pen.outNormal);
        const safeT = THREE.MathUtils.clamp(pen.t, otherMinT, 0.96);
        const destSample = other.sampleAt(safeT);
        const destPos = destSample.pos.clone().addScaledVector(pen.outNormal, destSample.radius + 0.05);
        // Only adopt if the surface contact is truly local (prevents any teleport!)
        const maxSnap = Math.max(1.8, Math.min(3.5, destSample.radius * 0.42));
        if (destPos.distanceTo(this.antWorldPos) < maxSnap) {
          this.adoptBranchInPlace(other, safeT, otherMinT, pen.outNormal);
          return other;
        }
      }

      // Otherwise smoothly keep the ant strictly on the outside of `other`'s bark/dome with ZERO teleport!
      // Important: when walking horizontally below a thinner side branch (`!isParent && !otherIsThicker`),
      // strip any downward push along `-curSample.tangent` so grazing the underside of a side branch
      // near a seam NEVER shoves the ant down past the boundary!
      const pushVec = new THREE.Vector3().subVectors(pen.surfacePos, this.antWorldPos);
      if (!isParent && !otherIsThicker) {
        const downProj = pushVec.dot(curSample.tangent);
        if (downProj < 0) {
          pushVec.addScaledVector(curSample.tangent, -downProj);
        }
      }
      this.antWorldPos.add(pushVec);
      this.antWorldNormal.lerp(pen.outNormal, !isParent && !otherIsThicker ? 0.30 : 0.72).normalize();

      // Re-align visual root cleanly on the outer pushed position
      this.antWorldRight
        .crossVectors(this.antWorldNormal, this.antWorldForward)
        .normalize();
      this.antWorldForward
        .crossVectors(this.antWorldRight, this.antWorldNormal)
        .normalize();
      const basisMat = new THREE.Matrix4().makeBasis(
        this.antWorldRight,
        this.antWorldNormal,
        this.antWorldForward,
      );
      this.visual.root.position.copy(this.antWorldPos);
      this.visual.root.quaternion.setFromRotationMatrix(basisMat);
    }

    return null;
  }

  /**
   * Parallel-transports the ant's forward direction around the 3D surface crease from
   * `prevNormal` onto `targetNormal` (exact shortest-arc rotation with a singularity-free
   * V-crotch hinge axis when `prevNormal ≈ -targetNormal`).
   * - Walking down the TOP of a tight side branch into the V-crotch bends smoothly UPWARD onto the trunk!
   * - Walking down the UNDERSIDE of a side branch flows smoothly DOWNWARD onto the trunk!
   */
  private parallelTransportForward(
    prevNormal: THREE.Vector3,
    targetNormal: THREE.Vector3,
    prevFwd: THREE.Vector3,
    targetTangent: THREE.Vector3,
  ): THREE.Vector3 {
    const dot = THREE.MathUtils.clamp(prevNormal.dot(targetNormal), -1, 1);
    if (dot > 0.9999) {
      return prevFwd.clone();
    }
    const q = new THREE.Quaternion();
    if (dot < -0.96) {
      const axis = new THREE.Vector3().crossVectors(prevNormal, targetNormal);
      if (axis.lengthSq() < 1e-6) {
        axis.crossVectors(targetTangent, targetNormal);
      }
      if (axis.lengthSq() > 1e-6) {
        axis.normalize();
        q.setFromAxisAngle(axis, Math.acos(dot));
      }
    } else {
      q.setFromUnitVectors(prevNormal, targetNormal);
    }
    return prevFwd.clone().applyQuaternion(q);
  }

  /**
   * Seamlessly switches active branch ownership to `other` right at the ant's current
   * bark contact point with ZERO jump or blend hop, keeping highlight & Info panel
   * 100% synced to the actual bark surface under the ant's feet.
   */
  private adoptBranchInPlace(
    other: CrawlBranch,
    otherT: number,
    otherMinT: number,
    outNormal: THREE.Vector3,
    cooldown = 0.25,
  ): void {
    const prevPos = this.antWorldPos.clone();
    const prevNormal = this.antWorldNormal.clone();
    const prevScale = this.currentAntScale;
    const prevFwd = this.antWorldForward.clone();
    this.lastExitedBranchId = this.branchId;
    this.branchId = other.id;
    this.minBranchT = otherMinT;
    this.t = otherT;
    this.clearHighlightUnlessSibling(other);
    this.notifiedLeafId = null;
    this.boundaryCooldown = cooldown;

    const s = other.sampleAt(otherT);
    const nU = outNormal.dot(s.uAxis);
    const nV = outNormal.dot(s.vAxis);
    if (nU * nU + nV * nV > 1e-5) {
      this.theta = Math.atan2(nV, nU);
    }

    const targetNormal = new THREE.Vector3()
      .addScaledVector(s.uAxis, Math.cos(this.theta))
      .addScaledVector(s.vAxis, Math.sin(this.theta))
      .normalize();

    const transportedFwd = this.parallelTransportForward(
      prevNormal,
      targetNormal,
      prevFwd,
      s.tangent,
    );

    const circum = new THREE.Vector3()
      .addScaledVector(s.uAxis, -Math.sin(this.theta))
      .addScaledVector(s.vAxis, Math.cos(this.theta))
      .normalize();
    const fwdT = transportedFwd.dot(s.tangent);
    const fwdC = transportedFwd.dot(circum);
    if (fwdT * fwdT + fwdC * fwdC > 1e-5) {
      this.heading = Math.atan2(fwdC, fwdT);
    }

    const targetPos = s.pos.clone().addScaledVector(targetNormal, s.radius + 0.04);
    const stepDist = targetPos.distanceTo(prevPos);
    if (stepDist > 0.35) {
      this.boundaryBlend = {
        fromPos: prevPos,
        fromNormal: prevNormal,
        fromScale: prevScale,
        progress: 0,
        duration: Math.min(0.14, 0.05 + stepDist * 0.03),
      };
    } else {
      this.boundaryBlend = null;
    }

    this.updateAntPose(s);
    this.adapter?.ensureExpanded?.(other.id);
    this.callbacks.onEnterBranch(other);
  }

  /**
   * Resolves which child branch the ant is physically walking onto:
   * - Explicit user pick (`1`–`5` / Fork HUD chip) always wins.
   * - Single-child continuation always flows smoothly through.
   * - On a trunk with a side branch: if the ant steered onto the side branch's side,
   *   enters that side branch; otherwise flows straight up the main continuation trunk (never a wall!).
   * - On a symmetric Y-fork: enters whichever limb the ant is angled toward, only pausing
   *   if dead-center between two limbs (a tiny A/D nudge picks left or right).
   */
  private resolveAlignedForkChild(branch: CrawlBranch, sample: CrawlSample): number | null {
    if (branch.childIds.length === 0) return null;
    if (branch.childIds.length === 1) return branch.childIds[0];

    const radialOut = new THREE.Vector3()
      .addScaledVector(sample.uAxis, Math.cos(this.theta))
      .addScaledVector(sample.vAxis, Math.sin(this.theta))
      .normalize();

    let flushContinuationId: number | null = null;
    let bestSideId: number | null = null;
    let bestSideScore = -Infinity;

    let bestOverallId: number | null = null;
    let bestOverallScore = -Infinity;
    let secondOverallScore = -Infinity;

    for (const cid of branch.childIds) {
      const ch = this.adapter?.getBranch(cid);
      if (!ch) continue;
      const s0 = ch.sampleAt(0.0);
      const sNear = ch.sampleAt(0.35);
      const chDir = new THREE.Vector3().subVectors(sNear.pos, s0.pos).normalize();

      const lateral = chDir
        .clone()
        .addScaledVector(sample.tangent, -chDir.dot(sample.tangent));
      const sideAlign =
        lateral.lengthSq() > 1e-5
          ? lateral.normalize().dot(radialOut)
          : chDir.dot(radialOut);
      const fwdAlign = chDir.dot(this.antWorldForward);
      const combinedScore = sideAlign * 0.72 + fwdAlign * 0.28;

      const isFlushContinuation =
        s0.radius >= sample.radius * 0.84 && chDir.dot(sample.tangent) > 0.75;
      if (isFlushContinuation && flushContinuationId === null) {
        flushContinuationId = cid;
      } else if (sideAlign > bestSideScore) {
        bestSideScore = sideAlign;
        bestSideId = cid;
      }

      if (combinedScore > bestOverallScore) {
        secondOverallScore = bestOverallScore;
        bestOverallScore = combinedScore;
        bestOverallId = cid;
      } else if (combinedScore > secondOverallScore) {
        secondOverallScore = combinedScore;
      }
    }

    // Only peel off onto a side branch when genuinely steered onto its side of the trunk
    if (bestSideId !== null && bestSideScore >= 0.58) {
      return bestSideId;
    }

    // Otherwise, if there's a flush main continuation trunk right ahead, keep climbing it seamlessly!
    if (flushContinuationId !== null) {
      return flushContinuationId;
    }

    // Symmetric Y-fork: enter whichever limb you're leaning toward unless dead-tied in the exact center
    if (bestOverallId !== null && (bestOverallScore - secondOverallScore >= 0.08 || bestOverallScore >= 0.25)) {
      return bestOverallId;
    }

    return null;
  }

  private transitionToBranch(
    nextBranch: CrawlBranch,
    nextT: number,
    nextMinT: number,
    movingUpward: boolean,
  ): void {
    const prevPos = this.antWorldPos.clone();
    const prevNormal = this.antWorldNormal.clone();
    const prevFwd = this.antWorldForward.clone();
    const prevScale = this.currentAntScale;

    this.lastExitedBranchId = this.branchId;
    this.branchId = nextBranch.id;
    this.minBranchT = nextMinT;
    this.t = nextT;
    this.clearHighlightUnlessSibling(nextBranch);
    this.notifiedLeafId = null;
    this.boundaryCooldown = 0.30;

    const s = nextBranch.sampleAt(nextT);
    // When descending onto a parent/trunk, anchor theta to the side of `nextBranch` where the
    // ant's feet actually are (never flipping to the opposite side when coming off the top of a tight branch!).
    const contactNormal = prevNormal.clone();
    if (!movingUpward) {
      const radialFromCenter = new THREE.Vector3().subVectors(prevPos, s.pos);
      radialFromCenter.addScaledVector(s.tangent, -radialFromCenter.dot(s.tangent));
      if (radialFromCenter.length() > s.radius * 0.22) {
        contactNormal.copy(radialFromCenter).normalize();
      }
    }
    const nU = contactNormal.dot(s.uAxis);
    const nV = contactNormal.dot(s.vAxis);
    if (nU * nU + nV * nV > 1e-5) {
      this.theta = Math.atan2(nV, nU);
    }

    const targetNormal = new THREE.Vector3()
      .addScaledVector(s.uAxis, Math.cos(this.theta))
      .addScaledVector(s.vAxis, Math.sin(this.theta))
      .normalize();
    const transportedFwd = this.parallelTransportForward(
      prevNormal,
      targetNormal,
      prevFwd,
      s.tangent,
    );

    // Project parallel-transported forward smoothly onto the new branch
    const circum = new THREE.Vector3()
      .addScaledVector(s.uAxis, -Math.sin(this.theta))
      .addScaledVector(s.vAxis, Math.cos(this.theta))
      .normalize();
    const fwdT = transportedFwd.dot(s.tangent);
    const fwdC = transportedFwd.dot(circum);
    if (fwdT * fwdT + fwdC * fwdC > 1e-5) {
      let nextH = Math.atan2(fwdC, fwdT);
      if (movingUpward) {
        nextH = THREE.MathUtils.clamp(nextH * 0.65, -Math.PI * 0.32, Math.PI * 0.32);
      }
      this.heading = nextH;
    }

    this.boundaryBlend = {
      fromPos: prevPos,
      fromNormal: prevNormal,
      fromScale: prevScale,
      progress: 0,
      duration: 0.16,
    };

    // Proactively sprout the new branch's children immediately so forks ahead are always loaded
    this.adapter?.ensureExpanded?.(nextBranch.id);
    this.callbacks.onEnterBranch(nextBranch);
  }

  private updateAntPose(sample: CrawlSample): void {
    const cosT = Math.cos(this.theta);
    const sinT = Math.sin(this.theta);

    const targetNormal = new THREE.Vector3()
      .addScaledVector(sample.uAxis, cosT)
      .addScaledVector(sample.vAxis, sinT)
      .normalize();

    const targetPos = sample.pos
      .clone()
      .addScaledVector(targetNormal, sample.radius + 0.04);

    const targetScale = THREE.MathUtils.clamp(sample.radius * 0.28, 0.38, 3.6);

    if (this.boundaryBlend) {
      // Glide smoothly across the bark collar with zero vertical hop so dense forks feel rock-solid
      const k = THREE.MathUtils.smoothstep(this.boundaryBlend.progress, 0, 1);

      this.antWorldNormal
        .copy(this.boundaryBlend.fromNormal)
        .lerp(targetNormal, k)
        .normalize();
      this.antWorldPos
        .copy(this.boundaryBlend.fromPos)
        .lerp(targetPos, k);
      this.currentAntScale = THREE.MathUtils.lerp(this.boundaryBlend.fromScale, targetScale, k);
    } else {
      this.antWorldNormal.copy(targetNormal);
      this.antWorldPos.copy(targetPos);
      this.currentAntScale = targetScale;
    }

    const circum = new THREE.Vector3()
      .crossVectors(sample.tangent, this.antWorldNormal)
      .normalize();
    const branchTanOnPlane = new THREE.Vector3()
      .crossVectors(this.antWorldNormal, circum)
      .normalize();

    const cosH = Math.cos(this.heading);
    const sinH = Math.sin(this.heading);
    this.antWorldForward
      .set(0, 0, 0)
      .addScaledVector(branchTanOnPlane, cosH)
      .addScaledVector(circum, sinH)
      .normalize();

    this.antWorldRight
      .crossVectors(this.antWorldNormal, this.antWorldForward)
      .normalize();
    this.antWorldForward
      .crossVectors(this.antWorldRight, this.antWorldNormal)
      .normalize();

    const basisMat = new THREE.Matrix4().makeBasis(
      this.antWorldRight,
      this.antWorldNormal,
      this.antWorldForward,
    );

    this.visual.root.position.copy(this.antWorldPos);
    this.visual.root.quaternion.setFromRotationMatrix(basisMat);
    this.visual.root.scale.setScalar(this.currentAntScale);
  }

  private animateAntLimbs(elapsed: number, isMoving: boolean): void {
    const amp = isMoving ? 0.34 : 0.0;
    const lift = isMoving ? 0.18 : 0.0;

    for (const leg of this.visual.legs) {
      const phase = this.gaitPhase + (leg.tripod === 1 ? Math.PI : 0);
      const swing = Math.sin(phase) * amp;
      const stepLift = Math.max(0, Math.cos(phase)) * lift;
      leg.pivot.rotation.y = leg.baseRotY + swing * leg.side;
      leg.pivot.rotation.z = leg.baseRotZ + stepLift * leg.side;
    }

    this.visual.bodyGroup.position.y = isMoving ? Math.abs(Math.sin(this.gaitPhase)) * 0.035 : 0;
    const sniff = Math.sin(elapsed * 5.2) * 0.14;
    const sniff2 = Math.cos(elapsed * 3.7) * 0.12;
    this.visual.antennaL.rotation.set(sniff, sniff2 * 0.7, 0);
    this.visual.antennaR.rotation.set(-sniff * 0.8, -sniff2, 0);
  }

  private computeDesiredCamera(
    sample: CrawlSample,
    branch?: CrawlBranch,
  ): { pos: THREE.Vector3; look: THREE.Vector3 } {
    const scaleFactor = Math.max(0.35, this.currentAntScale * 0.5);
    const dist = Math.max(this.camDist * scaleFactor, sample.radius * 2.35);

    const behind = this.antWorldForward
      .clone()
      .negate()
      .applyAxisAngle(this.antWorldNormal, this.camYawOffset)
      .normalize();

    const normalLift =
      dist * Math.sin(this.camPitchOffset) + Math.max(sample.radius * 1.0, this.currentAntScale * 2.6);

    const pos = this.antWorldPos
      .clone()
      .addScaledVector(behind, dist * Math.cos(this.camPitchOffset))
      .addScaledVector(this.antWorldNormal, normalLift);

    // Guarantee camera stays well outside BOTH the current branch and its parent trunk
    const fromAxis = new THREE.Vector3().subVectors(pos, sample.pos);
    const minClear = sample.radius + Math.max(3.5, this.currentAntScale * 2.2);
    if (fromAxis.length() < minClear) {
      fromAxis.normalize().multiplyScalar(minClear);
      pos.copy(sample.pos).add(fromAxis);
    }

    if (branch && branch.parentId !== null && this.adapter) {
      const parentBranch = this.adapter.getBranch(branch.parentId);
      if (parentBranch) {
        const { sample: pSample } = closestSampleOnBranch(parentBranch, pos);
        const fromParent = new THREE.Vector3().subVectors(pos, pSample.pos);
        const parentClear = pSample.radius + Math.max(3.5, this.currentAntScale * 2.2);
        if (fromParent.length() < parentClear) {
          fromParent.normalize().multiplyScalar(parentClear);
          pos.copy(pSample.pos).add(fromParent);
        }
      }
    }

    const look = this.antWorldPos
      .clone()
      .addScaledVector(this.antWorldForward, this.currentAntScale * 3.8)
      .addScaledVector(this.antWorldNormal, this.currentAntScale * 0.85);

    return { pos, look };
  }

  private snapCameraBehindAnt(sample: CrawlSample): void {
    const { pos, look } = this.computeDesiredCamera(sample);
    this.smoothCamPos.copy(pos);
    this.smoothLookAt.copy(look);
    this.camera.position.copy(pos);
    this.camera.lookAt(look);
    this.camInitialized = true;
  }

  private updateChaseCamera(dt: number, sample: CrawlSample, branch: CrawlBranch): void {
    const { pos, look } = this.computeDesiredCamera(sample, branch);
    if (!this.camInitialized) {
      this.smoothCamPos.copy(pos);
      this.smoothLookAt.copy(look);
      this.camInitialized = true;
    } else {
      const alpha = Math.min(1, dt * 6.5);
      this.smoothCamPos.lerp(pos, alpha);
      this.smoothLookAt.lerp(look, Math.min(1, dt * 8.0));
    }

    this.camera.position.copy(this.smoothCamPos);
    this.camera.lookAt(this.smoothLookAt);
  }

  private updateForkHud(branch: CrawlBranch): void {
    if (branch.childIds.length < 2 || this.t < 0.25) {
      if (this.lastForkSignature !== '') {
        this.lastForkSignature = '';
        this.callbacks.onForkOptionsChange(null);
      }
      return;
    }

    const sample = branch.sampleAt(this.t);
    const alignedId = this.resolveAlignedForkChild(branch, sample);
    const options: ForkOption[] = [];

    for (const cid of branch.childIds) {
      const ch = this.adapter?.getBranch(cid);
      if (!ch) continue;
      options.push({
        id: ch.id,
        name: ch.name,
        leafCount: ch.leafCount,
        isLeaf: ch.isLeaf,
        isAimed: ch.id === alignedId,
        isHighlighted: ch.id === this.highlightedForkChildId,
      });
    }

    const sig = options.map((o) => `${o.id}:${o.isAimed ? 1 : 0}:${o.isHighlighted ? 1 : 0}`).join('|');
    if (sig !== this.lastForkSignature) {
      this.lastForkSignature = sig;
      this.callbacks.onForkOptionsChange(options.length > 0 ? options : null);
    }
  }

  private clearKeys(): void {
    this.keys.forward = false;
    this.keys.back = false;
    this.keys.left = false;
    this.keys.right = false;
    this.keys.sprint = false;
  }

  private isTypingInInput(target: EventTarget | null): boolean {
    if (!(target instanceof HTMLElement)) return false;
    const tag = target.tagName;
    return tag === 'INPUT' || tag === 'TEXTAREA' || tag === 'SELECT' || target.isContentEditable;
  }

  private readonly handleKeyDown = (e: KeyboardEvent): void => {
    if (!this.active || this.isTypingInInput(e.target)) return;

    switch (e.code) {
      case 'KeyW':
      case 'ArrowUp':
        this.keys.forward = true;
        break;
      case 'KeyS':
      case 'ArrowDown':
        this.keys.back = true;
        break;
      case 'KeyA':
      case 'ArrowLeft':
        this.keys.left = true;
        break;
      case 'KeyD':
      case 'ArrowRight':
        this.keys.right = true;
        break;
      case 'ShiftLeft':
      case 'ShiftRight':
        this.keys.sprint = true;
        break;
      case 'KeyR':
        if (!e.repeat) this.spawnAtTreeBase();
        break;
      case 'Escape':
        if (this.highlightedForkChildId !== null) {
          this.setHighlightedForkBranch(null);
          const curBranch = this.adapter?.getBranch(this.branchId);
          if (curBranch) this.updateForkHud(curBranch);
        }
        break;
      case 'Digit1':
      case 'Digit2':
      case 'Digit3':
      case 'Digit4':
      case 'Digit5': {
        const idx = Number.parseInt(e.code.slice(5), 10) - 1;
        const branch = this.adapter?.getBranch(this.branchId);
        if (branch && idx >= 0 && idx < branch.childIds.length) {
          this.toggleHighlightForkBranch(branch.childIds[idx]);
        }
        break;
      }
    }
  };

  private readonly handleKeyUp = (e: KeyboardEvent): void => {
    switch (e.code) {
      case 'KeyW':
      case 'ArrowUp':
        this.keys.forward = false;
        break;
      case 'KeyS':
      case 'ArrowDown':
        this.keys.back = false;
        break;
      case 'KeyA':
      case 'ArrowLeft':
        this.keys.left = false;
        break;
      case 'KeyD':
      case 'ArrowRight':
        this.keys.right = false;
        break;
      case 'ShiftLeft':
      case 'ShiftRight':
        this.keys.sprint = false;
        break;
    }
  };

  public dispose(): void {
    this.visual.dispose();
  }
}

/**
 * Translucent cyan holographic Ghost Ant that replays a friend's recorded Species Hunt
 * run live alongside your ant!
 */
export class GhostAntRunner {
  public readonly group = new THREE.Group();
  private readonly meshGroup = new THREE.Group();
  private readonly auraRing: THREE.Mesh;
  private readonly geometries: THREE.BufferGeometry[] = [];
  private readonly materials: THREE.Material[] = [];

  private frames: Array<[number, number, number, number]> = [];
  private active = false;
  private startMs = 0;

  constructor() {
    this.group.visible = false;

    const ghostMat = new THREE.MeshStandardMaterial({
      color: 0x38bdf8,
      emissive: 0x0ea5e9,
      emissiveIntensity: 1.05,
      transparent: true,
      opacity: 0.78,
      roughness: 0.2,
      metalness: 0.1,
      depthWrite: false,
    });
    const ringMat = new THREE.MeshBasicMaterial({
      color: 0x7dd3fc,
      transparent: true,
      opacity: 0.72,
      side: THREE.DoubleSide,
      depthWrite: false,
    });
    this.materials.push(ghostMat, ringMat);

    // Compact stylized holographic ant silhouette (gaster + thorax + head + floating beacon)
    const gasterGeo = new THREE.SphereGeometry(0.46, 12, 10);
    gasterGeo.scale(0.86, 0.8, 1.35);
    const thoraxGeo = new THREE.SphereGeometry(0.32, 10, 8);
    thoraxGeo.scale(0.78, 0.8, 1.35);
    const headGeo = new THREE.SphereGeometry(0.3, 10, 8);
    headGeo.scale(0.95, 0.85, 1.05);
    const ringGeo = new THREE.RingGeometry(0.88, 1.18, 28);
    const spireGeo = new THREE.OctahedronGeometry(0.28, 0);
    this.geometries.push(gasterGeo, thoraxGeo, headGeo, ringGeo, spireGeo);

    const gaster = new THREE.Mesh(gasterGeo, ghostMat);
    gaster.position.set(0, 0.44, -0.82);
    const thorax = new THREE.Mesh(thoraxGeo, ghostMat);
    thorax.position.set(0, 0.38, -0.02);
    const head = new THREE.Mesh(headGeo, ghostMat);
    head.position.set(0, 0.41, 0.62);

    this.auraRing = new THREE.Mesh(ringGeo, ringMat);
    this.auraRing.rotation.x = -Math.PI / 2;
    this.auraRing.position.set(0, 0.08, -0.05);

    const spire = new THREE.Mesh(spireGeo, ringMat);
    spire.position.set(0, 1.55, 0);

    this.meshGroup.add(gaster, thorax, head, this.auraRing, spire);
    this.group.add(this.meshGroup);
  }

  public start(frames: Array<[number, number, number, number]>): void {
    this.frames = frames;
    this.active = frames.length > 0;
    this.startMs = performance.now();
    this.group.visible = false;
  }

  public stop(): void {
    this.active = false;
    this.frames = [];
    this.group.visible = false;
  }

  public isActive(): boolean {
    return this.active;
  }

  public update(
    elapsedSec: number,
    lookupSurface: (
      branchId: number,
      t: number,
      theta: number,
    ) => { pos: THREE.Vector3; normal: THREE.Vector3; tangent: THREE.Vector3; radius: number } | null,
  ): { branchId: number; progressRatio: number; finished: boolean } | null {
    if (!this.active || this.frames.length === 0) {
      this.group.visible = false;
      return null;
    }

    const nowMs = Math.max(0, performance.now() - this.startMs);
    const totalMs = Math.max(1, this.frames[this.frames.length - 1][3]);
    const finished = nowMs >= totalMs;

    // Locate surrounding keyframes
    let idx = 0;
    while (idx + 1 < this.frames.length && this.frames[idx + 1][3] <= nowMs) {
      idx++;
    }

    const f0 = this.frames[idx];
    const f1 = this.frames[Math.min(this.frames.length - 1, idx + 1)];
    let branchId = f0[0];
    let t = f0[1] / 1000;
    let theta = f0[2] / 100;

    if (f1[0] === f0[0] && f1[3] > f0[3]) {
      const k = THREE.MathUtils.clamp((nowMs - f0[3]) / (f1[3] - f0[3]), 0, 1);
      t = THREE.MathUtils.lerp(f0[1] / 1000, f1[1] / 1000, k);
      let dTh = f1[2] / 100 - f0[2] / 100;
      while (dTh > Math.PI) dTh -= Math.PI * 2;
      while (dTh < -Math.PI) dTh += Math.PI * 2;
      theta = f0[2] / 100 + dTh * k;
    } else if (finished) {
      branchId = f1[0];
      t = f1[1] / 1000;
      theta = f1[2] / 100;
    }

    const surf = lookupSurface(branchId, t, theta);
    if (!surf) {
      this.group.visible = false;
      return { branchId, progressRatio: Math.min(1, nowMs / totalMs), finished };
    }

    this.group.visible = true;
    const scale = THREE.MathUtils.clamp(surf.radius * 0.42, 0.55, 4.5);
    const right = new THREE.Vector3().crossVectors(surf.normal, surf.tangent).normalize();
    const fwd = new THREE.Vector3().crossVectors(right, surf.normal).normalize();
    const mat = new THREE.Matrix4().makeBasis(right, surf.normal, fwd);

    this.group.position.copy(surf.pos);
    this.group.quaternion.setFromRotationMatrix(mat);
    this.group.scale.setScalar(scale);

    const pulse = 1 + Math.sin(elapsedSec * 5.2) * 0.14;
    this.auraRing.scale.setScalar(pulse);

    return { branchId, progressRatio: Math.min(1, nowMs / totalMs), finished };
  }

  public dispose(): void {
    for (const g of this.geometries) g.dispose();
    for (const m of this.materials) m.dispose();
  }
}
