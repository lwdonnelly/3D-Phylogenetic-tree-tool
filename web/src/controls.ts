import * as THREE from 'three';
import { OrbitControls } from 'three/examples/jsm/controls/OrbitControls.js';
import { PointerLockControls } from 'three/examples/jsm/controls/PointerLockControls.js';
import { Clade } from './phylo';
import { LineageWaypoint } from './treeBuilder';

export type CameraMode = 'orbit' | 'fly' | 'ant';

export interface CameraRigActions {
  onModeChange: (mode: CameraMode) => void;
  onPointerLockChange: (locked: boolean) => void;
  onPickAtNdc: (ndc: THREE.Vector2) => void;
  onDoubleClickAtNdc?: (ndc: THREE.Vector2) => void;
  onHoverAtNdc: (ndc: THREE.Vector2 | null, clientX: number, clientY: number) => void;
  onZoomTargetAtNdc?: (ndc: THREE.Vector2) => THREE.Vector3 | null;
  getFlySpeedScale?: () => number;
  getMinGroundY?: (x: number, z: number) => number | null;
  onManualInput?: () => void;
  onRegenerate: () => void;
  onPlantSubtree: () => void;
  onJumpToSelected: () => void;
}

interface FlyTarget {
  destPos: THREE.Vector3;
  lookAt: THREE.Vector3;
}

interface LineageTour {
  waypoints: LineageWaypoint[];
  camCurve: THREE.CatmullRomCurve3;
  lookCurve: THREE.CatmullRomCurve3;
  progress: number; // 0..1
  duration: number; // seconds
  paused: boolean;
  lastReportedIdx: number;
  onProgress: (clade: Clade, index: number, total: number) => void;
  onEnd: (completed: boolean) => void;
}

export class CameraRig {
  public readonly orbit: OrbitControls;
  public readonly pointerLock: PointerLockControls;
  public moveSpeed = 120;

  private mode: CameraMode = 'orbit';
  private flyTarget: FlyTarget | null = null;
  private softOrbitTarget: THREE.Vector3 | null = null;
  private tour: LineageTour | null = null;

  private pointerDownPos: { x: number; y: number; pointerId: number } | null = null;
  private flyLookPointer: { pointerId: number; lastX: number; lastY: number; startX: number; startY: number; moved: boolean } | null = null;
  private readonly flyEuler = new THREE.Euler(0, 0, 0, 'YXZ');
  private readonly activeTouchPointers = new Set<number>();
  private wasMultiTouch = false;
  private readonly ndc = new THREE.Vector2();
  private readonly centerNdc = new THREE.Vector2(0, 0);
  private readonly forwardVec = new THREE.Vector3();
  private readonly rightVec = new THREE.Vector3();
  private cachedRect: DOMRect | null = null;
  private pendingHover: { clientX: number; clientY: number } | null = null;
  private hoverClearedForDrag = false;
  private hoverThrottleAccum = 0;
  private flyHoverThrottleAccum = 0;

  private readonly keys = {
    forward: false,
    back: false,
    left: false,
    right: false,
    up: false,
    down: false,
  };

  constructor(
    private readonly camera: THREE.PerspectiveCamera,
    private readonly canvas: HTMLCanvasElement,
    private readonly actions: CameraRigActions,
  ) {
    this.orbit = new OrbitControls(camera, canvas);
    this.orbit.enableDamping = true;
    this.orbit.dampingFactor = 0.08;
    this.orbit.zoomSpeed = 1.25;
    this.orbit.maxDistance = 1600;
    this.orbit.minDistance = 2;
    this.orbit.maxPolarAngle = Math.PI * 0.495;
    this.orbit.target.set(0, 65, 0);
    this.orbit.touches = {
      ONE: THREE.TOUCH.ROTATE,
      TWO: THREE.TOUCH.DOLLY_PAN,
    };

    this.pointerLock = new PointerLockControls(camera, canvas);

    this.pointerLock.addEventListener('lock', () => {
      this.cancelFlyAndTour(false);
      this.actions.onPointerLockChange(true);
    });
    this.pointerLock.addEventListener('unlock', () => {
      this.clearKeys();
      this.actions.onPointerLockChange(false);
    });

    this.orbit.addEventListener('start', () => {
      this.flyTarget = null;
      this.softOrbitTarget = null;
      if (this.tour) this.stopLineageTour();
      this.actions.onManualInput?.();
    });

    canvas.addEventListener('dblclick', (e) => {
      if (this.mode !== 'orbit') return;
      this.setNdcFromEvent(e);
      this.actions.onDoubleClickAtNdc?.(this.ndc);
    });

    canvas.addEventListener('pointerdown', (e) => {
      if (e.pointerType === 'touch') {
        this.activeTouchPointers.add(e.pointerId);
        if (this.activeTouchPointers.size > 1) {
          this.wasMultiTouch = true;
          this.pointerDownPos = null;
          return;
        }
      }
      if (e.button !== 0 || this.mode === 'ant') return;
      if (this.mode === 'fly') {
        if (e.pointerType === 'touch') {
          this.flyLookPointer = {
            pointerId: e.pointerId,
            lastX: e.clientX,
            lastY: e.clientY,
            startX: e.clientX,
            startY: e.clientY,
            moved: false,
          };
          this.actions.onManualInput?.();
        } else if (this.pointerLock.isLocked) {
          this.actions.onPickAtNdc(this.centerNdc);
        } else {
          this.pointerLock.lock();
        }
      } else {
        this.wasMultiTouch = false;
        this.pointerDownPos = { x: e.clientX, y: e.clientY, pointerId: e.pointerId };
      }
    });

    canvas.addEventListener('pointerup', (e) => {
      if (e.pointerType === 'touch') {
        this.activeTouchPointers.delete(e.pointerId);
      }
      if (this.mode === 'fly' && this.flyLookPointer && e.pointerId === this.flyLookPointer.pointerId) {
        const wasTap = !this.flyLookPointer.moved && !this.wasMultiTouch;
        this.flyLookPointer = null;
        if (this.activeTouchPointers.size === 0) this.wasMultiTouch = false;
        if (wasTap) {
          this.setNdcFromEvent(e);
          this.actions.onPickAtNdc(this.ndc);
        }
        return;
      }
      if (this.mode !== 'orbit' || e.button !== 0 || !this.pointerDownPos) return;
      if (e.pointerId !== this.pointerDownPos.pointerId || this.wasMultiTouch) {
        if (this.activeTouchPointers.size === 0) this.wasMultiTouch = false;
        this.pointerDownPos = null;
        return;
      }
      const dist = Math.hypot(e.clientX - this.pointerDownPos.x, e.clientY - this.pointerDownPos.y);
      this.pointerDownPos = null;
      const tapThreshold = e.pointerType === 'touch' ? 12 : 6;
      if (dist < tapThreshold) {
        this.setNdcFromEvent(e);
        this.actions.onPickAtNdc(this.ndc);
      }
    });

    canvas.addEventListener('pointercancel', (e) => {
      this.activeTouchPointers.delete(e.pointerId);
      this.pointerDownPos = null;
      if (this.flyLookPointer && e.pointerId === this.flyLookPointer.pointerId) {
        this.flyLookPointer = null;
      }
      if (this.activeTouchPointers.size === 0) this.wasMultiTouch = false;
    });

    canvas.addEventListener('pointermove', (e) => {
      if (this.mode === 'fly' && this.flyLookPointer && e.pointerId === this.flyLookPointer.pointerId) {
        const dx = e.clientX - this.flyLookPointer.lastX;
        const dy = e.clientY - this.flyLookPointer.lastY;
        this.flyLookPointer.lastX = e.clientX;
        this.flyLookPointer.lastY = e.clientY;
        if (
          Math.hypot(e.clientX - this.flyLookPointer.startX, e.clientY - this.flyLookPointer.startY) >
          10
        ) {
          this.flyLookPointer.moved = true;
        }
        this.flyEuler.setFromQuaternion(this.camera.quaternion, 'YXZ');
        this.flyEuler.y -= dx * 0.0052;
        this.flyEuler.x = THREE.MathUtils.clamp(
          this.flyEuler.x - dy * 0.0046,
          -Math.PI * 0.45,
          Math.PI * 0.45,
        );
        this.camera.quaternion.setFromEuler(this.flyEuler);
        return;
      }
      if (this.mode !== 'orbit' || e.pointerType === 'touch') return;
      if (e.buttons !== 0) {
        this.pendingHover = null;
        if (!this.hoverClearedForDrag) {
          this.hoverClearedForDrag = true;
          this.actions.onHoverAtNdc(null, 0, 0);
        }
        return;
      }
      this.hoverClearedForDrag = false;
      this.pendingHover = { clientX: e.clientX, clientY: e.clientY };
    });

    canvas.addEventListener('pointerleave', () => {
      this.pendingHover = null;
      this.hoverClearedForDrag = false;
      if (this.mode === 'ant') {
        return;
      }

      if (this.mode === 'orbit') {
        this.actions.onHoverAtNdc(null, 0, 0);
      }
    });

    window.addEventListener('resize', () => {
      this.cachedRect = null;
    });

    canvas.addEventListener(
      'wheel',
      (e) => {
        if (this.mode === 'orbit' && e.deltaY < 0 && this.actions.onZoomTargetAtNdc) {
          this.setNdcFromEvent(e);
          const zoomPt = this.actions.onZoomTargetAtNdc(this.ndc);
          if (zoomPt) {
            // Pull orbit target smoothly toward the branch/bud under the cursor (OneZoom / Google Earth feel)
            this.orbit.target.lerp(zoomPt, 0.34);
          }
        }
      },
      { passive: true },
    );

    window.addEventListener('wheel', (e) => {
      if (this.mode === 'fly' && this.pointerLock.isLocked) {
        const factor = e.deltaY < 0 ? 1.15 : 1 / 1.15;
        this.moveSpeed = THREE.MathUtils.clamp(this.moveSpeed * factor, 15, 600);
      }
    });

    window.addEventListener('keydown', this.handleKeyDown);
    window.addEventListener('keyup', this.handleKeyUp);
  }

  public getMode(): CameraMode {
    return this.mode;
  }

  public getFlyInputState(): {
    forward: number;
    strafe: number;
    vertical: number;
    flying: boolean;
  } {
    const active = this.mode === 'fly' && (this.pointerLock.isLocked || this.hasActiveFlyKeys());
    return {
      forward: active ? (this.keys.forward ? 1 : 0) - (this.keys.back ? 1 : 0) : 0,
      strafe: active ? (this.keys.right ? 1 : 0) - (this.keys.left ? 1 : 0) : 0,
      vertical: active ? (this.keys.up ? 1 : 0) - (this.keys.down ? 1 : 0) : 0,
      flying: active,
    };
  }

  /** Virtual touch controls for mobile on-screen Dragonfly flight pad. */
  public setVirtualFlyKey(
    key: 'forward' | 'back' | 'left' | 'right' | 'up' | 'down',
    pressed: boolean,
  ): void {
    this.keys[key] = pressed;
    if (pressed) {
      if (this.tour) this.stopLineageTour();
      this.actions.onManualInput?.();
    }
  }

  public clearVirtualFlyKeys(): void {
    this.clearKeys();
    this.flyLookPointer = null;
  }

  private hasActiveFlyKeys(): boolean {
    return (
      this.keys.forward ||
      this.keys.back ||
      this.keys.left ||
      this.keys.right ||
      this.keys.up ||
      this.keys.down
    );
  }

  public get isPointerLocked(): boolean {
    return this.pointerLock.isLocked;
  }

  public get isTourActive(): boolean {
    return this.tour !== null;
  }

  public get isTourPaused(): boolean {
    return this.tour?.paused ?? false;
  }

  public setMode(nextMode: CameraMode, autoLock = false): void {
    if (this.mode === nextMode) {
      if (nextMode === 'fly' && autoLock && !this.pointerLock.isLocked) {
        this.pointerLock.lock();
      }
      return;
    }

    this.mode = nextMode;
    this.clearKeys();
    this.flyTarget = null;

    if (nextMode === 'fly') {
      this.orbit.enabled = false;
      this.actions.onHoverAtNdc(null, 0, 0);
      if (autoLock) {
        this.pointerLock.lock();
      }
    } else if (nextMode === 'ant') {
      if (this.pointerLock.isLocked) {
        this.pointerLock.unlock();
      }
      this.orbit.enabled = false;
      this.actions.onHoverAtNdc(null, 0, 0);
    } else {
      if (this.pointerLock.isLocked) {
        this.pointerLock.unlock();
      }
      // Place orbit target nicely in front of camera so transition feels seamless
      this.camera.getWorldDirection(this.forwardVec);
      this.orbit.target.copy(this.camera.position).addScaledVector(this.forwardVec, 90);
      if (this.orbit.target.y < 10) this.orbit.target.y = 35;
      this.orbit.enabled = true;
      this.orbit.update();
    }

    this.actions.onModeChange(this.mode);
  }

  public frameTree(depth: number): void {
    this.cancelFlyAndTour(false);
    const d = Math.max(4, depth);
    const center = new THREE.Vector3(0, d * 4.2, 0);
    const pos = new THREE.Vector3(d * 3.5, d * 5.0, d * 11.5);
    this.camera.position.copy(pos);
    this.orbit.target.copy(center);
    this.camera.lookAt(center);
    if (this.mode === 'ant') {
      return;
    }

    if (this.mode === 'orbit') {
      this.orbit.update();
    }
  }

  /**
   * Seamlessly applies a floating-origin translate+scale transform:
   *   P' = (P + offset) * scale
   * to camera, orbit target, and any active fly target in a single frame.
   */
  public applyFloatingOriginTransform(offset: THREE.Vector3, scale: number): void {
    this.camera.position.add(offset).multiplyScalar(scale);
    this.orbit.target.add(offset).multiplyScalar(scale);
    if (this.flyTarget) {
      this.flyTarget.destPos.add(offset).multiplyScalar(scale);
      this.flyTarget.lookAt.add(offset).multiplyScalar(scale);
    }
    if (this.softOrbitTarget) {
      this.softOrbitTarget.add(offset).multiplyScalar(scale);
    }
    if (this.mode === 'ant') {
      return;
    }

    if (this.mode === 'orbit') {
      this.orbit.update();
    }
  }

  /**
   * Gently shifts orbit focus toward a clicked branch/bud without jolting camera position.
   */
  public focusOrbitTarget(point: THREE.Vector3): void {
    if (this.mode !== 'orbit') return;
    this.softOrbitTarget = point.clone();
  }

  public setFreeOrbitPolar(allowUnderneath: boolean): void {
    this.orbit.maxPolarAngle = allowUnderneath ? Math.PI * 0.92 : Math.PI * 0.495;
  }

  public flyTo(destPos: THREE.Vector3, lookAt: THREE.Vector3): void {
    if (this.tour) this.stopLineageTour();
    this.flyTarget = {
      destPos: destPos.clone(),
      lookAt: lookAt.clone(),
    };
  }

  public startLineageTour(
    waypoints: LineageWaypoint[],
    onProgress: (clade: Clade, index: number, total: number) => void,
    onEnd: (completed: boolean) => void,
  ): void {
    if (waypoints.length < 2) {
      if (waypoints.length === 1) {
        const w = waypoints[0];
        this.flyTo(w.pos.clone().add(new THREE.Vector3(0, 12, 32)), w.pos);
      }
      return;
    }

    this.cancelFlyAndTour(false);
    if (this.pointerLock.isLocked) {
      this.pointerLock.unlock();
    }

    const camPoints: THREE.Vector3[] = [];
    const lookPoints: THREE.Vector3[] = [];

    // Choose a consistent lateral viewing side based on current camera azimuth
    const sideDir = new THREE.Vector3(this.camera.position.x, 0, this.camera.position.z);
    if (sideDir.lengthSq() < 1) sideDir.set(0.4, 0, 1);
    sideDir.normalize();

    waypoints.forEach((wp, i) => {
      const standoff = Math.max(18, wp.radius * 3.6 + 14);
      // Gently swing around the tree slightly as we ascend
      const yaw = (i / Math.max(1, waypoints.length - 1)) * 0.55;
      const offsetDir = sideDir.clone().applyAxisAngle(new THREE.Vector3(0, 1, 0), yaw);

      const camPt = wp.pos
        .clone()
        .addScaledVector(offsetDir, standoff)
        .add(new THREE.Vector3(0, Math.max(4, wp.radius * 0.8), 0));
      camPt.y = Math.max(5, camPt.y);

      camPoints.push(camPt);
      lookPoints.push(wp.pos.clone());
    });

    const camCurve = new THREE.CatmullRomCurve3(camPoints, false, 'catmullrom', 0.4);
    const lookCurve = new THREE.CatmullRomCurve3(lookPoints, false, 'catmullrom', 0.4);
    const duration = THREE.MathUtils.clamp(waypoints.length * 1.15, 5.5, 22);

    this.tour = {
      waypoints,
      camCurve,
      lookCurve,
      progress: 0,
      duration,
      paused: false,
      lastReportedIdx: -1,
      onProgress,
      onEnd,
    };

    onProgress(waypoints[0].clade, 0, waypoints.length);
    this.tour.lastReportedIdx = 0;
  }

  public toggleTourPause(): boolean {
    if (!this.tour) return false;
    this.tour.paused = !this.tour.paused;
    return this.tour.paused;
  }

  public stopLineageTour(): void {
    this.cancelFlyAndTour(false);
  }

  private cancelFlyAndTour(completed: boolean): void {
    this.flyTarget = null;
    if (this.tour) {
      const cb = this.tour.onEnd;
      this.tour = null;
      cb(completed);
    }
  }

  public update(dt: number): void {
    if (this.tour) {
      if (!this.tour.paused) {
        this.tour.progress = Math.min(1, this.tour.progress + dt / this.tour.duration);
        const t = this.tour.progress;
        // Smooth ease-in-out
        const eased = t < 0.5 ? 2 * t * t : 1 - Math.pow(-2 * t + 2, 2) / 2;

        const camPos = this.tour.camCurve.getPoint(eased);
        const lookAt = this.tour.lookCurve.getPoint(Math.min(1, eased + 0.04));

        this.camera.position.copy(camPos);
        this.camera.lookAt(lookAt);
        this.orbit.target.copy(lookAt);

        const idx = Math.min(
          this.tour.waypoints.length - 1,
          Math.floor(eased * this.tour.waypoints.length),
        );
        if (idx !== this.tour.lastReportedIdx) {
          this.tour.lastReportedIdx = idx;
          this.tour.onProgress(this.tour.waypoints[idx].clade, idx, this.tour.waypoints.length);
        }

        if (this.tour.progress >= 1) {
          const finalLook = this.tour.waypoints[this.tour.waypoints.length - 1].pos;
          this.orbit.target.copy(finalLook);
          this.cancelFlyAndTour(true);
        }
      }
      return;
    }

    if (this.flyTarget) {
      const alpha = Math.min(1, dt * 5.5);
      this.camera.position.lerp(this.flyTarget.destPos, alpha);
      this.orbit.target.lerp(this.flyTarget.lookAt, alpha);
      this.camera.lookAt(this.orbit.target);
      if (
        this.camera.position.distanceTo(this.flyTarget.destPos) < 0.6 &&
        this.orbit.target.distanceTo(this.flyTarget.lookAt) < 0.6
      ) {
        this.camera.position.copy(this.flyTarget.destPos);
        this.orbit.target.copy(this.flyTarget.lookAt);
        this.flyTarget = null;
      }
      return;
    }

    if (this.mode === 'ant') {
      return;
    }

    if (this.mode === 'orbit') {
      if (this.softOrbitTarget) {
        this.orbit.target.lerp(this.softOrbitTarget, Math.min(1, dt * 6.5));
        if (this.orbit.target.distanceTo(this.softOrbitTarget) < 0.4) {
          this.orbit.target.copy(this.softOrbitTarget);
          this.softOrbitTarget = null;
        }
      }
      this.orbit.update();

      // Coalesced hover picking at ~25 Hz (avoids raycasting on 125-1000 Hz pointermove events)
      this.hoverThrottleAccum += dt;
      if (this.pendingHover && this.hoverThrottleAccum >= 0.04) {
        const { clientX, clientY } = this.pendingHover;
        this.pendingHover = null;
        this.hoverThrottleAccum = 0;
        this.setNdcFromClient(clientX, clientY);
        this.actions.onHoverAtNdc(this.ndc, clientX, clientY);
      }
      return;
    }

    // Free-Fly Dragonfly mode (pointer-lock on desktop OR touch D-pad + drag-look on mobile!)
    if (this.pointerLock.isLocked || this.hasActiveFlyKeys()) {
      const speedScale = this.actions.getFlySpeedScale ? this.actions.getFlySpeedScale() : 1.0;
      const step = this.moveSpeed * speedScale * dt;
      this.camera.getWorldDirection(this.forwardVec);
      this.rightVec.crossVectors(this.forwardVec, this.camera.up).normalize();

      if (this.keys.forward) this.camera.position.addScaledVector(this.forwardVec, step);
      if (this.keys.back) this.camera.position.addScaledVector(this.forwardVec, -step);
      if (this.keys.right) this.camera.position.addScaledVector(this.rightVec, step);
      if (this.keys.left) this.camera.position.addScaledVector(this.rightVec, -step);
      if (this.keys.up) this.camera.position.y += step;
      if (this.keys.down) this.camera.position.y -= step;

      // Keep dragonfly & camera cleanly above the actual undulating meadow terrain surface
      const floorY = this.actions.getMinGroundY
        ? this.actions.getMinGroundY(this.camera.position.x, this.camera.position.z)
        : 2;
      if (floorY !== null && this.camera.position.y < floorY) {
        this.camera.position.y = floorY;
      }

      // Live crosshair hover picking when pointer-locked (throttled to ~20 Hz)
      if (this.pointerLock.isLocked) {
        this.flyHoverThrottleAccum += dt;
        if (this.flyHoverThrottleAccum >= 0.05) {
          this.flyHoverThrottleAccum = 0;
          this.actions.onHoverAtNdc(this.centerNdc, window.innerWidth / 2, window.innerHeight / 2);
        }
      }
    }
  }

  private getCanvasRect(): DOMRect {
    if (!this.cachedRect || this.cachedRect.width === 0) {
      this.cachedRect = this.canvas.getBoundingClientRect();
    }
    return this.cachedRect;
  }

  private setNdcFromClient(clientX: number, clientY: number): void {
    const rect = this.getCanvasRect();
    this.ndc.set(
      ((clientX - rect.left) / rect.width) * 2 - 1,
      -((clientY - rect.top) / rect.height) * 2 + 1,
    );
  }

  private setNdcFromEvent(e: MouseEvent): void {
    this.setNdcFromClient(e.clientX, e.clientY);
  }

  private clearKeys(): void {
    this.keys.forward = false;
    this.keys.back = false;
    this.keys.left = false;
    this.keys.right = false;
    this.keys.up = false;
    this.keys.down = false;
  }

  private isTypingInInput(target: EventTarget | null): boolean {
    if (!(target instanceof HTMLElement)) return false;
    const tag = target.tagName;
    return tag === 'INPUT' || tag === 'TEXTAREA' || tag === 'SELECT' || target.isContentEditable;
  }

  private readonly handleKeyDown = (e: KeyboardEvent): void => {
    if (this.isTypingInInput(e.target)) return;

    switch (e.code) {
      case 'KeyW':
        this.keys.forward = true;
        if (this.tour) this.stopLineageTour();
        this.actions.onManualInput?.();
        break;
      case 'KeyS':
        this.keys.back = true;
        if (this.tour) this.stopLineageTour();
        this.actions.onManualInput?.();
        break;
      case 'KeyA':
        this.keys.left = true;
        if (this.tour) this.stopLineageTour();
        this.actions.onManualInput?.();
        break;
      case 'KeyD':
        this.keys.right = true;
        if (this.tour) this.stopLineageTour();
        this.actions.onManualInput?.();
        break;
      case 'Space':
        if (this.mode === 'fly') {
          e.preventDefault();
          this.keys.up = true;
        }
        break;
      case 'ShiftLeft':
      case 'ShiftRight':
        this.keys.down = true;
        break;
      case 'KeyV':
        if (!e.repeat) {
          const next: CameraMode =
            this.mode === 'orbit' ? 'fly' : this.mode === 'fly' ? 'ant' : 'orbit';
          this.setMode(next, next === 'fly');
        }
        break;
      case 'KeyQ':
        if (!e.repeat) this.actions.onRegenerate();
        break;
      case 'KeyT':
        if (!e.repeat) this.actions.onPlantSubtree();
        break;
      case 'Slash':
        if (!e.repeat) {
          e.preventDefault();
          this.actions.onJumpToSelected();
        }
        break;
    }
  };

  private readonly handleKeyUp = (e: KeyboardEvent): void => {
    switch (e.code) {
      case 'KeyW':
        this.keys.forward = false;
        break;
      case 'KeyS':
        this.keys.back = false;
        break;
      case 'KeyA':
        this.keys.left = false;
        break;
      case 'KeyD':
        this.keys.right = false;
        break;
      case 'Space':
        this.keys.up = false;
        break;
      case 'ShiftLeft':
      case 'ShiftRight':
        this.keys.down = false;
        break;
    }
  };
}
