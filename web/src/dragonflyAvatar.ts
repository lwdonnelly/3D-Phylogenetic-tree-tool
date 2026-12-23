import * as THREE from 'three';

export interface DragonflyFlightInput {
  /** -1 (back) .. +1 (forward) */
  forward: number;
  /** -1 (left) .. +1 (right) */
  strafe: number;
  /** -1 (down) .. +1 (up) */
  vertical: number;
  /** True when pointer-locked & actively flying */
  flying: boolean;
}

/**
 * Procedural iridescent 3D Dragonfly avatar that flies smoothly in front of the
 * camera in Free-Fly ("Dragonfly") mode.
 *
 * Features:
 * - Sculpted metallic emerald thorax, wrap-around glossy compound eyes, tucked legs
 * - 8-segment tapered sapphire-cyan abdomen with subtle tail flex & forked cerci
 * - 4 translucent veined gossamer wings beating in counter-phase dragonfly rhythm
 * - Aerodynamic banking (roll on strafe & yaw turns), pitch flare, hover bob,
 *   and speed-adaptive wingbeat frequency
 * - Positioned in camera-relative space every frame so it stays rock-steady
 *   across floating-origin fractal rebases even at 1,000,000x zoom!
 */
export class DragonflyAvatar {
  public readonly group = new THREE.Group();

  private readonly bodyPivot = new THREE.Group();
  private readonly abdomenPivot = new THREE.Group();
  private readonly foreWingL = new THREE.Group();
  private readonly foreWingR = new THREE.Group();
  private readonly hindWingL = new THREE.Group();
  private readonly hindWingR = new THREE.Group();

  private readonly geometries: THREE.BufferGeometry[] = [];
  private readonly materials: THREE.Material[] = [];

  private active = false;
  private wingPhase = 0;

  // Smooth aerodynamic state
  private smoothRoll = 0;
  private smoothPitch = 0;
  private smoothYawDrift = 0;
  private smoothLatOffset = 0;
  private smoothFwdOffset = 0;
  private smoothVertOffset = 0;
  private prevCamForward = new THREE.Vector3(0, 0, -1);
  private hasPrevDir = false;

  // Reusable math temporaries
  private readonly tmpFwd = new THREE.Vector3();
  private readonly tmpRight = new THREE.Vector3();
  private readonly tmpUp = new THREE.Vector3();
  private readonly tmpCross = new THREE.Vector3();
  private readonly tmpEuler = new THREE.Euler(0, 0, 0, 'YXZ');
  private readonly tmpQuat = new THREE.Quaternion();

  constructor() {
    this.group.name = 'DragonflyAvatar';
    this.group.visible = false;
    this.group.add(this.bodyPivot);

    // Rich iridescent metallic dragonfly materials
    const thoraxMat = new THREE.MeshStandardMaterial({
      color: 0x10b981,
      emissive: 0x064e3b,
      emissiveIntensity: 0.32,
      metalness: 0.58,
      roughness: 0.24,
    });
    const accentStripeMat = new THREE.MeshStandardMaterial({
      color: 0x0f172a,
      metalness: 0.35,
      roughness: 0.42,
    });
    const abdomenMat = new THREE.MeshStandardMaterial({
      color: 0x0ea5e9,
      emissive: 0x075985,
      emissiveIntensity: 0.35,
      metalness: 0.62,
      roughness: 0.22,
    });
    const abdomenTipMat = new THREE.MeshStandardMaterial({
      color: 0x22d3ee,
      emissive: 0x0e7490,
      emissiveIntensity: 0.38,
      metalness: 0.65,
      roughness: 0.20,
    });
    const eyeMat = new THREE.MeshStandardMaterial({
      color: 0x34d399,
      emissive: 0x10b981,
      emissiveIntensity: 0.45,
      metalness: 0.72,
      roughness: 0.12,
    });
    const legMat = new THREE.MeshStandardMaterial({
      color: 0x1e293b,
      roughness: 0.6,
      metalness: 0.2,
    });
    const wingMat = new THREE.MeshPhysicalMaterial({
      color: 0xdbeafe,
      emissive: 0x38bdf8,
      emissiveIntensity: 0.18,
      transparent: true,
      opacity: 0.42,
      roughness: 0.12,
      metalness: 0.15,
      side: THREE.DoubleSide,
      depthWrite: false,
    });
    const wingVeinMat = new THREE.MeshStandardMaterial({
      color: 0x334155,
      transparent: true,
      opacity: 0.68,
      roughness: 0.35,
      metalness: 0.3,
    });
    const stigmaMat = new THREE.MeshBasicMaterial({
      color: 0x0f172a,
      transparent: true,
      opacity: 0.78,
      side: THREE.DoubleSide,
    });

    this.materials.push(
      thoraxMat,
      accentStripeMat,
      abdomenMat,
      abdomenTipMat,
      eyeMat,
      legMat,
      wingMat,
      wingVeinMat,
      stigmaMat,
    );

    // Coordinate convention inside bodyPivot:
    //   -Z = forward (nose of dragonfly, aligned with camera look direction!)
    //   +Z = backward (long slender abdomen pointing toward camera!)
    //   +Y = up, +X = right

    // --- Thorax ---
    const thoraxGeo = new THREE.SphereGeometry(0.24, 16, 14);
    thoraxGeo.scale(0.86, 0.96, 1.38);
    this.geometries.push(thoraxGeo);
    const thorax = new THREE.Mesh(thoraxGeo, thoraxMat);
    thorax.position.set(0, 0.02, -0.1);
    this.bodyPivot.add(thorax);

    // Dorsal metallic ridge / saddle
    const saddleGeo = new THREE.SphereGeometry(0.18, 12, 10);
    saddleGeo.scale(0.75, 0.62, 1.25);
    this.geometries.push(saddleGeo);
    const saddle = new THREE.Mesh(saddleGeo, abdomenMat);
    saddle.position.set(0, 0.14, -0.06);
    this.bodyPivot.add(saddle);

    // Subtle dark thoracic shoulder bands
    const bandGeo = new THREE.TorusGeometry(0.19, 0.022, 8, 20);
    this.geometries.push(bandGeo);
    const band1 = new THREE.Mesh(bandGeo, accentStripeMat);
    band1.position.set(0, 0.03, 0.02);
    band1.rotation.x = 0.25;
    this.bodyPivot.add(band1);

    // --- Head & Large Wrap-Around Compound Eyes ---
    const headGeo = new THREE.SphereGeometry(0.15, 14, 12);
    headGeo.scale(1.15, 0.96, 0.88);
    this.geometries.push(headGeo);
    const head = new THREE.Mesh(headGeo, thoraxMat);
    head.position.set(0, 0.06, -0.46);
    this.bodyPivot.add(head);

    const eyeGeo = new THREE.SphereGeometry(0.135, 14, 12);
    eyeGeo.scale(0.86, 1.06, 1.04);
    this.geometries.push(eyeGeo);
    const eyeL = new THREE.Mesh(eyeGeo, eyeMat);
    eyeL.position.set(-0.115, 0.085, -0.50);
    const eyeR = new THREE.Mesh(eyeGeo, eyeMat);
    eyeR.position.set(0.115, 0.085, -0.50);
    this.bodyPivot.add(eyeL, eyeR);

    // --- 6 Tucked Flight Legs Underneath Thorax ---
    const legGeo = new THREE.CylinderGeometry(0.011, 0.007, 0.24, 6);
    this.geometries.push(legGeo);
    for (let i = 0; i < 3; i++) {
      for (const side of [-1, 1]) {
        const leg = new THREE.Mesh(legGeo, legMat);
        leg.position.set(side * (0.11 + i * 0.015), -0.17, -0.26 + i * 0.13);
        leg.rotation.z = side * 0.42;
        leg.rotation.x = -0.35 + i * 0.18;
        this.bodyPivot.add(leg);
      }
    }

    // --- 8-Segment Slender Tapered Abdomen (trailing along +Z) ---
    this.abdomenPivot.position.set(0, 0.01, 0.20);
    this.bodyPivot.add(this.abdomenPivot);

    const segLengths = [0.19, 0.22, 0.23, 0.23, 0.22, 0.20, 0.17, 0.14];
    const segRadii = [0.095, 0.072, 0.064, 0.060, 0.056, 0.052, 0.048, 0.042];
    const ringGeo = new THREE.TorusGeometry(1.0, 0.14, 6, 14);
    this.geometries.push(ringGeo);

    let curZ = 0;
    for (let i = 0; i < segLengths.length; i++) {
      const len = segLengths[i];
      const r0 = segRadii[i];
      const r1 = segRadii[Math.min(segRadii.length - 1, i + 1)] * 0.94;
      const segGeo = new THREE.CylinderGeometry(r0, r1, len, 10);
      segGeo.rotateX(Math.PI / 2);
      this.geometries.push(segGeo);

      const mat = i >= 5 ? abdomenTipMat : abdomenMat;
      const seg = new THREE.Mesh(segGeo, mat);
      seg.position.set(0, -i * 0.008, curZ + len * 0.5);
      this.abdomenPivot.add(seg);

      // Crisp dark inter-segment ring
      if (i > 0) {
        const ring = new THREE.Mesh(ringGeo, accentStripeMat);
        ring.scale.setScalar(r0 * 1.02);
        ring.position.set(0, -i * 0.008, curZ);
        this.abdomenPivot.add(ring);
      }
      curZ += len * 0.96;
    }

    // Forked tail claspers (cerci)
    const cercusGeo = new THREE.ConeGeometry(0.016, 0.16, 6);
    cercusGeo.rotateX(Math.PI / 2);
    this.geometries.push(cercusGeo);
    for (const side of [-1, 1]) {
      const c = new THREE.Mesh(cercusGeo, accentStripeMat);
      c.position.set(side * 0.028, -0.065, curZ + 0.06);
      c.rotation.y = side * 0.22;
      this.abdomenPivot.add(c);
    }

    // --- 4 Elongated Translucent Gossamer Wings ---
    const buildWing = (length: number, maxWidth: number, isRight: boolean, sweepZ: number) => {
      const s = isRight ? 1 : -1;
      const shape = new THREE.Shape();
      // Root at (0,0), extends along +X (right) or -X (left); XY plane rotated to XZ
      shape.moveTo(0, 0.02);
      shape.bezierCurveTo(
        s * length * 0.25,
        maxWidth * 0.42,
        s * length * 0.72,
        maxWidth * 0.46,
        s * length,
        maxWidth * 0.08,
      );
      shape.bezierCurveTo(
        s * length * 1.02,
        -maxWidth * 0.22,
        s * length * 0.72,
        -maxWidth * 0.56,
        s * length * 0.32,
        -maxWidth * 0.48,
      );
      shape.bezierCurveTo(
        s * length * 0.14,
        -maxWidth * 0.42,
        s * length * 0.04,
        -maxWidth * 0.18,
        0,
        -0.02,
      );
      shape.closePath();

      const wingGeo = new THREE.ShapeGeometry(shape, 14);
      wingGeo.rotateX(-Math.PI / 2);
      this.geometries.push(wingGeo);

      const wingGroup = new THREE.Group();
      const membrane = new THREE.Mesh(wingGeo, wingMat);
      wingGroup.add(membrane);

      // Leading-edge costal vein for realistic crispness
      const veinGeo = new THREE.CylinderGeometry(0.008, 0.004, length * 0.97, 5);
      veinGeo.rotateZ(Math.PI / 2);
      this.geometries.push(veinGeo);
      const vein = new THREE.Mesh(veinGeo, wingVeinMat);
      vein.position.set(s * length * 0.49, 0.004, -maxWidth * 0.28);
      wingGroup.add(vein);

      // Characteristic dark dragonfly pterostigma patch near wingtip leading edge
      const stigmaGeo = new THREE.PlaneGeometry(length * 0.14, maxWidth * 0.18);
      stigmaGeo.rotateX(-Math.PI / 2);
      this.geometries.push(stigmaGeo);
      const stigma = new THREE.Mesh(stigmaGeo, stigmaMat);
      stigma.position.set(s * length * 0.79, 0.006, -maxWidth * 0.22);
      wingGroup.add(stigma);

      wingGroup.rotation.y = s * sweepZ;
      return wingGroup;
    };

    // Forewings (longer, sleeker, slightly swept forward)
    this.foreWingL.position.set(-0.14, 0.16, -0.14);
    this.foreWingR.position.set(0.14, 0.16, -0.14);
    this.foreWingL.add(buildWing(1.52, 0.34, false, -0.08));
    this.foreWingR.add(buildWing(1.52, 0.34, true, -0.08));

    // Hindwings (slightly broader near base, swept slightly back)
    this.hindWingL.position.set(-0.14, 0.14, 0.05);
    this.hindWingR.position.set(0.14, 0.14, 0.05);
    this.hindWingL.add(buildWing(1.42, 0.42, false, 0.16));
    this.hindWingR.add(buildWing(1.42, 0.42, true, 0.16));

    this.bodyPivot.add(this.foreWingL, this.foreWingR, this.hindWingL, this.hindWingR);
  }

  public setActive(enabled: boolean): void {
    this.active = enabled;
    this.group.visible = enabled;
    if (!enabled) {
      this.hasPrevDir = false;
    }
  }

  public isActive(): boolean {
    return this.active;
  }

  public update(
    dt: number,
    elapsed: number,
    camera: THREE.PerspectiveCamera,
    input: DragonflyFlightInput,
  ): void {
    if (!this.active) return;

    camera.getWorldDirection(this.tmpFwd);
    this.tmpUp.set(0, 1, 0).applyQuaternion(camera.quaternion).normalize();
    this.tmpRight.crossVectors(this.tmpFwd, this.tmpUp).normalize();

    // Measure angular yaw turning rate from camera look delta so turning makes the dragonfly bank!
    let turnRate = 0;
    if (this.hasPrevDir && dt > 0.0005) {
      this.tmpCross.crossVectors(this.prevCamForward, this.tmpFwd);
      const yawStep = this.tmpCross.dot(this.tmpUp);
      turnRate = THREE.MathUtils.clamp(yawStep / dt, -4.5, 4.5);
    }
    this.prevCamForward.copy(this.tmpFwd);
    this.hasPrevDir = true;

    const moveMag = Math.min(1, Math.hypot(input.forward, input.strafe, input.vertical));
    const lerpK = Math.min(1, dt * 8.5);

    // Aerodynamic banking, pitch flare, and subtle viewport drift
    const targetRoll = THREE.MathUtils.clamp(-input.strafe * 0.48 + turnRate * 0.22, -0.62, 0.62);
    const targetPitch = THREE.MathUtils.clamp(
      -input.forward * 0.22 + input.vertical * 0.28,
      -0.42,
      0.42,
    );
    const targetYawDrift = THREE.MathUtils.clamp(turnRate * 0.08 - input.strafe * 0.12, -0.25, 0.25);

    this.smoothRoll = THREE.MathUtils.lerp(this.smoothRoll, targetRoll, lerpK);
    this.smoothPitch = THREE.MathUtils.lerp(this.smoothPitch, targetPitch, lerpK);
    this.smoothYawDrift = THREE.MathUtils.lerp(this.smoothYawDrift, targetYawDrift, lerpK);

    this.smoothLatOffset = THREE.MathUtils.lerp(
      this.smoothLatOffset,
      input.strafe * 0.34 - turnRate * 0.08,
      lerpK,
    );
    this.smoothFwdOffset = THREE.MathUtils.lerp(this.smoothFwdOffset, input.forward * 0.38, lerpK);
    this.smoothVertOffset = THREE.MathUtils.lerp(this.smoothVertOffset, -input.vertical * 0.22, lerpK);

    // Gentle organic dragonfly hover bob (calms slightly during fast darting)
    const hoverScale = 1 - moveMag * 0.55;
    const bobY = Math.sin(elapsed * 4.4) * 0.075 * hoverScale;
    const bobX = Math.sin(elapsed * 2.2) * 0.045 * hoverScale;

    // Place dragonfly in clean third-person chase view just below center crosshair
    const forwardDist = 5.4 + this.smoothFwdOffset;
    const downOffset = 1.48 - bobY - this.smoothVertOffset;
    const rightOffset = this.smoothLatOffset + bobX;

    this.group.position
      .copy(camera.position)
      .addScaledVector(this.tmpFwd, forwardDist)
      .addScaledVector(this.tmpUp, -downOffset)
      .addScaledVector(this.tmpRight, rightOffset);

    this.group.quaternion.copy(camera.quaternion);
    this.group.scale.setScalar(0.68);

    // Apply aerodynamic pitch / yaw / roll to bodyPivot
    this.tmpEuler.set(this.smoothPitch, this.smoothYawDrift, this.smoothRoll, 'YXZ');
    this.tmpQuat.setFromEuler(this.tmpEuler);
    this.bodyPivot.quaternion.copy(this.tmpQuat);

    // Subtle flexible abdomen wave (trails gracefully when pitching/hovering)
    this.abdomenPivot.rotation.x =
      -0.06 - this.smoothPitch * 0.35 + Math.sin(elapsed * 6.5) * 0.035;
    this.abdomenPivot.rotation.y = -this.smoothRoll * 0.22;

    // Rapid counter-phase dragonfly wingbeat (24 Hz hover -> 40 Hz active flight!)
    const wingHz = 24 + moveMag * 16;
    this.wingPhase += dt * wingHz * Math.PI * 2;
    const amp = 0.46 + moveMag * 0.24;

    const foreFlap = Math.sin(this.wingPhase) * amp + 0.14;
    const hindFlap = Math.sin(this.wingPhase - Math.PI * 0.52) * amp + 0.10;

    this.foreWingL.rotation.z = -foreFlap;
    this.foreWingR.rotation.z = foreFlap;
    this.hindWingL.rotation.z = -hindFlap;
    this.hindWingR.rotation.z = hindFlap;

    // Subtle wing pitch feathering on downstroke vs upstroke
    const foreFeather = Math.cos(this.wingPhase) * 0.16;
    const hindFeather = Math.cos(this.wingPhase - Math.PI * 0.52) * 0.16;
    this.foreWingL.rotation.x = foreFeather;
    this.foreWingR.rotation.x = foreFeather;
    this.hindWingL.rotation.x = hindFeather;
    this.hindWingR.rotation.x = hindFeather;
  }

  public dispose(): void {
    for (const g of this.geometries) g.dispose();
    for (const m of this.materials) m.dispose();
  }
}
