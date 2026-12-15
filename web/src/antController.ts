import * as THREE from 'three';
import { CrawlBranch, CrawlSample, CrawlTreeAdapter } from './crawlAdapter';

export interface ForkOption {
  id: number;
  name: string;
  leafCount: number;
  isLeaf: boolean;
  isAimed: boolean;
}

export interface AntCallbacks {
  onEnterBranch: (branch: CrawlBranch) => void;
  onReachLeaf: (branch: CrawlBranch) => void;
  onForkOptionsChange: (options: ForkOption[] | null) => void;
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
  private queuedForkChildId: number | null = null;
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
      if (!this.active || e.button !== 0) return;
      this.isDraggingCam = true;
      this.lastPointerX = e.clientX;
      this.lastPointerY = e.clientY;
    });
    window.addEventListener('pointermove', (e) => {
      if (!this.active || !this.isDraggingCam) return;
      const dx = e.clientX - this.lastPointerX;
      const dy = e.clientY - this.lastPointerY;
      this.lastPointerX = e.clientX;
      this.lastPointerY = e.clientY;
      this.camYawOffset -= dx * 0.006;
      this.camPitchOffset = THREE.MathUtils.clamp(this.camPitchOffset + dy * 0.005, 0.18, 1.15);
    });
    window.addEventListener('pointerup', () => {
      this.isDraggingCam = false;
    });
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

  public isActive(): boolean {
    return this.active;
  }

  public getCurrentBranchId(): number {
    return this.branchId;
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
    this.queuedForkChildId = null;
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
    this.smoothCamPos.add(offset).multiplyScalar(scale);
    this.smoothLookAt.add(offset).multiplyScalar(scale);
    if (this.boundaryBlend) {
      this.boundaryBlend.fromPos.add(offset).multiplyScalar(scale);
      this.boundaryBlend.fromScale *= scale;
    }
  }

  /**
   * Explicitly chooses a branch at the upcoming fork (via 1–5 or clicking a Fork HUD chip).
   * If the ant is already waiting at the fork rim, smoothly crosses right onto it!
   */
  public chooseForkBranch(childId: number): void {
    if (!this.active || !this.adapter) return;
    const branch = this.adapter.getBranch(this.branchId);
    if (!branch || !branch.childIds.includes(childId)) return;

    this.queuedForkChildId = childId;
    if (Math.cos(this.heading) < 0.25) {
      this.heading = 0;
    }

    // If the ant is already parked at the fork waiting for a choice, enter immediately!
    if (this.t >= 0.94) {
      this.adapter.ensureExpanded?.(branch.id);
      const nextBranch = this.adapter.getBranch(childId);
      if (nextBranch) {
        const emergeT = this.computeEmergenceT(branch, nextBranch);
        this.transitionToBranch(nextBranch, emergeT, emergeT, true);
        return;
      }
    }

    this.updateForkHud(branch);
  }

  /**
   * Finds the smallest `t` on `childBranch` where its outer bark clears `parentBranch`'s
   * rounded fork dome so the ant never walks inside wood.
   */
  private computeEmergenceT(parentBranch: CrawlBranch | null, childBranch: CrawlBranch): number {
    if (!parentBranch) return 0.04;
    const parentEnd = parentBranch.sampleAt(1.0);
    const childStart = childBranch.sampleAt(0.0);
    if (childStart.radius >= parentEnd.radius * 0.85) return 0.04;

    const clearanceDist = parentEnd.radius * 0.88;
    for (let probe = 0.06; probe <= 0.42; probe += 0.03) {
      const s = childBranch.sampleAt(probe);
      if (s.pos.distanceTo(parentEnd.pos) + s.radius * 0.45 >= clearanceDist) {
        return probe;
      }
    }
    return 0.22;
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
      this.queuedForkChildId = null;
    }
    if (this.keys.right) {
      this.heading += turnSpeed * dt;
      this.queuedForkChildId = null;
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
    if (Math.abs(travelDist) > 1e-5) {
      dArc = Math.cos(this.heading) * travelDist;
      const dCirc = Math.sin(this.heading) * travelDist;

      this.t += dArc / Math.max(0.5, branch.arcLength);
      this.theta += dCirc / Math.max(0.15, sample.radius);
      this.gaitPhase += Math.abs(travelDist) * (4.2 / Math.max(0.42, this.currentAntScale));

      if (!this.isDraggingCam) {
        this.camYawOffset = THREE.MathUtils.lerp(this.camYawOffset, 0, Math.min(1, dt * 2.5));
      }
    }

    // Handle branch boundaries smoothly: no invisible walls on main trunks, no teleporting to unchosen forks
    if (this.t >= 0.98 && dArc > 0 && this.boundaryCooldown <= 0) {
      if (branch.isLeaf || branch.childIds.length === 0) {
        this.t = 0.985;
        if (this.notifiedLeafId !== branch.id) {
          this.notifiedLeafId = branch.id;
          this.callbacks.onReachLeaf(branch);
        }
      } else {
        this.adapter.ensureExpanded?.(branch.id);
        const chosenId = this.resolveAlignedForkChild(branch, sample);
        const nextBranch = chosenId !== null ? this.adapter.getBranch(chosenId) : null;
        if (nextBranch) {
          const emergeT = this.computeEmergenceT(branch, nextBranch);
          this.transitionToBranch(nextBranch, emergeT, emergeT, true);
          branch = nextBranch;
        } else {
          // Only pauses when dead-center between two symmetric Y-fork limbs — nudge A/D slightly to pick!
          this.t = 0.975;
        }
      }
    } else if (this.t <= this.minBranchT + 0.01 && dArc < 0 && this.boundaryCooldown <= 0) {
      if (branch.parentId !== null) {
        let parentBranch = this.adapter.getBranch(branch.parentId);
        if (!parentBranch && this.adapter.ensureAntRebase) {
          this.adapter.ensureAntRebase(branch.id, 0.0);
          parentBranch = this.adapter.getBranch(branch.parentId);
        }
        if (parentBranch) {
          const grandParent =
            parentBranch.parentId !== null ? this.adapter.getBranch(parentBranch.parentId) : null;
          const parentMinT = this.computeEmergenceT(grandParent, parentBranch);
          this.transitionToBranch(parentBranch, 0.93, parentMinT, false);
          branch = parentBranch;
        } else {
          this.t = this.minBranchT;
        }
      } else {
        this.t = 0.04;
      }
    } else {
      this.t = THREE.MathUtils.clamp(this.t, this.minBranchT, 0.985);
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
    const steppedToNeighbor = this.resolveNeighborBarkCollision(branch, Math.abs(travelDist) > 1e-4, dArc);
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
    dArc: number,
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

    for (const other of neighbors) {
      const { t: otherT, sample: sOther } = closestSampleOnBranch(other, this.antWorldPos);
      const toAnt = new THREE.Vector3().subVectors(this.antWorldPos, sOther.pos);
      const dist = toAnt.length();
      const minSurfaceDist = sOther.radius + 0.06;

      if (dist < minSurfaceDist) {
        const outNormal =
          dist > 1e-5
            ? toAnt.divideScalar(dist)
            : this.antWorldNormal.clone();

        const isParent = other.id === currentBranch.parentId;
        const walkingIntoOther = this.antWorldForward.dot(outNormal) < -0.15;

        // If actively walking downward/inward into the parent trunk or sibling limb, step right onto it!
        if (
          isMoving &&
          this.boundaryCooldown <= 0 &&
          !this.boundaryBlend &&
          ((isParent && (dArc < 0 || walkingIntoOther)) || walkingIntoOther)
        ) {
          const grandParent =
            other.parentId !== null ? this.adapter.getBranch(other.parentId) : null;
          const otherMinT = this.computeEmergenceT(grandParent, other);
          const safeT = THREE.MathUtils.clamp(otherT, otherMinT, 0.96);

          // Place ant right on `other`'s outer bark at the contact point before transitioning
          this.antWorldPos.copy(sOther.pos).addScaledVector(outNormal, minSurfaceDist);
          this.antWorldNormal.copy(outNormal);
          this.transitionToBranch(other, safeT, otherMinT, !isParent);
          this.updateAntPose(other.sampleAt(this.t));
          return other;
        }

        // Otherwise clamp strictly outside `other`'s bark surface so the ant never sinks inside!
        this.antWorldPos.copy(sOther.pos).addScaledVector(outNormal, minSurfaceDist);
        this.antWorldNormal.lerp(outNormal, 0.75).normalize();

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
    }

    return null;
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
    if (this.queuedForkChildId !== null && branch.childIds.includes(this.queuedForkChildId)) {
      return this.queuedForkChildId;
    }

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

    // If the ant steered onto a side branch's side of the trunk, smoothly enter that side branch
    if (bestSideId !== null && bestSideScore >= 0.32) {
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

    this.branchId = nextBranch.id;
    this.minBranchT = nextMinT;
    this.t = nextT;
    this.queuedForkChildId = null;
    this.notifiedLeafId = null;
    this.boundaryCooldown = 0.24;

    const s = nextBranch.sampleAt(nextT);
    const nU = prevNormal.dot(s.uAxis);
    const nV = prevNormal.dot(s.vAxis);
    if (nU * nU + nV * nV > 1e-5) {
      this.theta = Math.atan2(nV, nU);
    }

    // Project previous forward smoothly onto the new branch, ensuring crossing up never flips you backward
    const circum = new THREE.Vector3()
      .addScaledVector(s.uAxis, -Math.sin(this.theta))
      .addScaledVector(s.vAxis, Math.cos(this.theta))
      .normalize();
    const fwdT = prevFwd.dot(s.tangent);
    const fwdC = prevFwd.dot(circum);
    if (fwdT * fwdT + fwdC * fwdC > 1e-5) {
      let nextH = Math.atan2(fwdC, fwdT);
      if (movingUpward && Math.abs(nextH) > Math.PI * 0.42) {
        nextH = Math.sign(nextH) * Math.PI * 0.35;
      }
      this.heading = nextH;
    }

    this.boundaryBlend = {
      fromPos: prevPos,
      fromNormal: prevNormal,
      fromScale: prevScale,
      progress: 0,
      duration: 0.22,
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
      const k = THREE.MathUtils.smoothstep(this.boundaryBlend.progress, 0, 1);
      const archLift = Math.sin(k * Math.PI) * Math.max(0.35, sample.radius * 0.28);

      this.antWorldNormal
        .copy(this.boundaryBlend.fromNormal)
        .lerp(targetNormal, k)
        .normalize();
      this.antWorldPos
        .copy(this.boundaryBlend.fromPos)
        .lerp(targetPos, k)
        .addScaledVector(this.antWorldNormal, archLift);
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
      });
    }

    const sig = options.map((o) => `${o.id}:${o.isAimed ? 1 : 0}`).join('|');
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
      case 'Digit1':
      case 'Digit2':
      case 'Digit3':
      case 'Digit4':
      case 'Digit5': {
        const idx = Number.parseInt(e.code.slice(5), 10) - 1;
        const branch = this.adapter?.getBranch(this.branchId);
        if (branch && idx >= 0 && idx < branch.childIds.length) {
          this.chooseForkBranch(branch.childIds[idx]);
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
