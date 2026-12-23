import * as THREE from 'three';

const SKY_VERTEX_SHADER = /* glsl */ `
  varying vec3 vWorldDirection;
  void main() {
    vec4 worldPos = modelMatrix * vec4(position, 1.0);
    vWorldDirection = normalize(position);
    gl_Position = projectionMatrix * viewMatrix * worldPos;
  }
`;

const SKY_FRAGMENT_SHADER = /* glsl */ `
  uniform vec3 uTopColor;
  uniform vec3 uHorizonColor;
  uniform vec3 uBottomColor;
  uniform vec3 uSunDir;
  uniform vec3 uSunColor;
  uniform float uSunIntensity;
  varying vec3 vWorldDirection;

  void main() {
    vec3 dir = normalize(vWorldDirection);
    float h = dir.y;

    vec3 col;
    if (h >= 0.0) {
      float t = pow(clamp(h, 0.0, 1.0), 0.55);
      col = mix(uHorizonColor, uTopColor, t);
    } else {
      float t = pow(clamp(-h, 0.0, 1.0), 0.45);
      col = mix(uHorizonColor, uBottomColor, t);
    }

    float sunDot = max(dot(dir, normalize(uSunDir)), 0.0);
    float sunHalo = pow(sunDot, 10.0) * 0.35 * uSunIntensity;
    float sunDisc = smoothstep(0.9985, 0.9996, sunDot) * 1.4 * uSunIntensity;
    col += uSunColor * (sunHalo + sunDisc);

    gl_FragColor = vec4(col, 1.0);
  }
`;

export function getTerrainHeight(x: number, z: number): number {
  const dist = Math.hypot(x, z);
  // Keep a flat clearing around origin so the primary tree sits cleanly at y=0
  const mask = THREE.MathUtils.smoothstep(dist, 55, 280);
  if (mask <= 0) return 0;

  const h1 = Math.sin(x * 0.0045) * Math.cos(z * 0.0045) * 26;
  const h2 = Math.sin(x * 0.011 + 1.4) * Math.sin(z * 0.009 - 0.7) * 11;
  const h3 = Math.cos((x + z) * 0.0028) * 18;
  return (h1 + h2 + h3 + 8) * mask;
}

function createSoftParticleTexture(): THREE.CanvasTexture {
  const size = 64;
  const canvas = document.createElement('canvas');
  canvas.width = size;
  canvas.height = size;
  const ctx = canvas.getContext('2d')!;
  const grad = ctx.createRadialGradient(size / 2, size / 2, 0, size / 2, size / 2, size / 2);
  grad.addColorStop(0, 'rgba(255, 255, 255, 1)');
  grad.addColorStop(0.35, 'rgba(255, 250, 220, 0.7)');
  grad.addColorStop(1, 'rgba(255, 250, 220, 0)');
  ctx.fillStyle = grad;
  ctx.fillRect(0, 0, size, size);

  const tex = new THREE.CanvasTexture(canvas);
  tex.colorSpace = THREE.SRGBColorSpace;
  return tex;
}

interface SkyKey {
  hour: number;
  top: number;
  horizon: number;
  bottom: number;
  sun: number;
  hemiSky: number;
  hemiGround: number;
  sunPower: number;
  hemiPower: number;
  fogDensity: number;
}

const SKY_KEYS: SkyKey[] = [
  {
    hour: 5.5, // Pre-dawn twilight
    top: 0x0b132b,
    horizon: 0x3b2c59,
    bottom: 0x101820,
    sun: 0xff8a65,
    hemiSky: 0x5c6bc0,
    hemiGround: 0x1b2b20,
    sunPower: 0.45,
    hemiPower: 0.5,
    fogDensity: 0.00075,
  },
  {
    hour: 7.5, // Sunrise / early morning
    top: 0x2563eb,
    horizon: 0xfdba74,
    bottom: 0x233d2c,
    sun: 0xffd194,
    hemiSky: 0xfde68a,
    hemiGround: 0x243b2a,
    sunPower: 1.55,
    hemiPower: 0.85,
    fogDensity: 0.00058,
  },
  {
    hour: 12.5, // Clear midday
    top: 0x1d4ed8,
    horizon: 0xbae6fd,
    bottom: 0x2d4f38,
    sun: 0xfffbeb,
    hemiSky: 0xe0f2fe,
    hemiGround: 0x2e4d34,
    sunPower: 2.0,
    hemiPower: 1.05,
    fogDensity: 0.00042,
  },
  {
    hour: 16.5, // Warm late afternoon
    top: 0x1e40af,
    horizon: 0xfde68a,
    bottom: 0x27402e,
    sun: 0xffcf87,
    hemiSky: 0xffe4b5,
    hemiGround: 0x253c29,
    sunPower: 1.85,
    hemiPower: 0.9,
    fogDensity: 0.00052,
  },
  {
    hour: 18.5, // Golden hour / sunset
    top: 0x1e1b4b,
    horizon: 0xfb7185,
    bottom: 0x1a2621,
    sun: 0xff7b54,
    hemiSky: 0xfca5a5,
    hemiGround: 0x1e2c22,
    sunPower: 1.25,
    hemiPower: 0.65,
    fogDensity: 0.00065,
  },
  {
    hour: 20.5, // Night / starlit dusk
    top: 0x050914,
    horizon: 0x13203b,
    bottom: 0x091214,
    sun: 0x93c5fd,
    hemiSky: 0x475569,
    hemiGround: 0x0f1c16,
    sunPower: 0.35,
    hemiPower: 0.42,
    fogDensity: 0.0008,
  },
];

export class EnvironmentController {
  public readonly sunLight: THREE.DirectionalLight;
  public readonly hemiLight: THREE.HemisphereLight;
  public readonly fog: THREE.FogExp2;
  public readonly terrain: THREE.Mesh;

  private readonly skyUniforms: {
    uTopColor: { value: THREE.Color };
    uHorizonColor: { value: THREE.Color };
    uBottomColor: { value: THREE.Color };
    uSunDir: { value: THREE.Vector3 };
    uSunColor: { value: THREE.Color };
    uSunIntensity: { value: number };
  };

  private readonly particles: THREE.Points;
  private readonly particleTimeUniform = { value: 0 };
  private readonly particleMaterial: THREE.PointsMaterial;
  private readonly totalParticles = 420;

  private timeOfDay = 14.5;

  constructor(private readonly scene: THREE.Scene) {
    this.fog = new THREE.FogExp2(0x93c5fd, 0.00048);
    scene.fog = this.fog;

    // Procedural Sky Dome
    this.skyUniforms = {
      uTopColor: { value: new THREE.Color(0x1d4ed8) },
      uHorizonColor: { value: new THREE.Color(0xbae6fd) },
      uBottomColor: { value: new THREE.Color(0x2d4f38) },
      uSunDir: { value: new THREE.Vector3(0.4, 0.7, 0.5).normalize() },
      uSunColor: { value: new THREE.Color(0xfffbeb) },
      uSunIntensity: { value: 1.0 },
    };

    const skyGeo = new THREE.SphereGeometry(4200, 32, 20);
    const skyMat = new THREE.ShaderMaterial({
      vertexShader: SKY_VERTEX_SHADER,
      fragmentShader: SKY_FRAGMENT_SHADER,
      uniforms: this.skyUniforms,
      side: THREE.BackSide,
      depthWrite: false,
      fog: false,
    });
    const skyMesh = new THREE.Mesh(skyGeo, skyMat);
    skyMesh.frustumCulled = false;
    scene.add(skyMesh);

    // Lighting
    this.hemiLight = new THREE.HemisphereLight(0xe0f2fe, 0x2e4d34, 0.95);
    scene.add(this.hemiLight);

    this.sunLight = new THREE.DirectionalLight(0xfff7ed, 1.9);
    this.sunLight.castShadow = true;
    this.sunLight.shadow.mapSize.set(2048, 2048);
    this.sunLight.shadow.camera.near = 20;
    this.sunLight.shadow.camera.far = 1800;
    this.sunLight.shadow.bias = -0.0004;
    const extent = 420;
    this.sunLight.shadow.camera.left = -extent;
    this.sunLight.shadow.camera.right = extent;
    this.sunLight.shadow.camera.top = extent;
    this.sunLight.shadow.camera.bottom = -extent;
    scene.add(this.sunLight);

    // Undulating terrain (64x64 is visually identical for smooth hills with 4x fewer vertices)
    const terrainGeo = new THREE.PlaneGeometry(5200, 5200, 64, 64);
    terrainGeo.rotateX(-Math.PI / 2);

    const posAttr = terrainGeo.attributes.position as THREE.BufferAttribute;
    const colors = new Float32Array(posAttr.count * 3);
    const lowCol = new THREE.Color(0x23472e);
    const midCol = new THREE.Color(0x31603c);
    const highCol = new THREE.Color(0x4c7c4a);
    const tmpCol = new THREE.Color();

    for (let i = 0; i < posAttr.count; i++) {
      const x = posAttr.getX(i);
      const z = posAttr.getZ(i);
      const y = getTerrainHeight(x, z);
      posAttr.setY(i, y);

      const hNorm = THREE.MathUtils.clamp((y + 20) / 70, 0, 1);
      if (hNorm < 0.5) {
        tmpCol.copy(lowCol).lerp(midCol, hNorm * 2);
      } else {
        tmpCol.copy(midCol).lerp(highCol, (hNorm - 0.5) * 2);
      }
      // Subtle organic patch variation
      const patch = 0.92 + 0.16 * (0.5 + 0.5 * Math.sin(x * 0.02) * Math.cos(z * 0.02));
      colors[i * 3] = tmpCol.r * patch;
      colors[i * 3 + 1] = tmpCol.g * patch;
      colors[i * 3 + 2] = tmpCol.b * patch;
    }

    terrainGeo.setAttribute('color', new THREE.BufferAttribute(colors, 3));
    terrainGeo.computeVertexNormals();

    const terrainMat = new THREE.MeshStandardMaterial({
      vertexColors: true,
      roughness: 0.96,
      metalness: 0.0,
    });
    this.terrain = new THREE.Mesh(terrainGeo, terrainMat);
    this.terrain.receiveShadow = true;
    scene.add(this.terrain);

    // Drifting pollen / firefly particles (animated purely in GPU vertex shader: 0 CPU work/frame!)
    const count = this.totalParticles;
    const pPositions = new Float32Array(count * 3);
    const pPhases = new Float32Array(count);

    for (let i = 0; i < count; i++) {
      const r = 20 + Math.sqrt(Math.random()) * 360;
      const theta = Math.random() * Math.PI * 2;
      const x = Math.cos(theta) * r;
      const z = Math.sin(theta) * r;
      const y = getTerrainHeight(x, z) + 8 + Math.random() * 240;

      pPositions[i * 3] = x;
      pPositions[i * 3 + 1] = y;
      pPositions[i * 3 + 2] = z;
      pPhases[i] = Math.random() * Math.PI * 2;
    }

    const pGeo = new THREE.BufferGeometry();
    pGeo.setAttribute('position', new THREE.BufferAttribute(pPositions, 3));
    pGeo.setAttribute('aPhase', new THREE.BufferAttribute(pPhases, 1));

    this.particleMaterial = new THREE.PointsMaterial({
      map: createSoftParticleTexture(),
      size: 3.2,
      transparent: true,
      opacity: 0.55,
      depthWrite: false,
      blending: THREE.AdditiveBlending,
      color: 0xfff6cc,
    });
    this.particleMaterial.customProgramCacheKey = () => 'pollen-drift-v1';
    this.particleMaterial.onBeforeCompile = (shader) => {
      shader.uniforms.uDriftTime = this.particleTimeUniform;
      shader.vertexShader = shader.vertexShader
        .replace(
          '#include <common>',
          `#include <common>
attribute float aPhase;
uniform float uDriftTime;`,
        )
        .replace(
          '#include <begin_vertex>',
          `#include <begin_vertex>
transformed.x += sin(uDriftTime * 0.35 + aPhase) * 6.5;
transformed.y += sin(uDriftTime * 0.50 + aPhase * 1.7) * 4.0;
transformed.z += cos(uDriftTime * 0.30 + aPhase * 1.3) * 6.5;`,
        );
    };

    this.particles = new THREE.Points(pGeo, this.particleMaterial);
    scene.add(this.particles);

    this.setTimeOfDay(this.timeOfDay);
  }

  public getTimeOfDay(): number {
    return this.timeOfDay;
  }

  public setTimeOfDay(hours: number): void {
    this.timeOfDay = THREE.MathUtils.clamp(hours, 5.5, 20.5);

    // Find bracketing keyframes
    let k0 = SKY_KEYS[0];
    let k1 = SKY_KEYS[SKY_KEYS.length - 1];
    for (let i = 0; i < SKY_KEYS.length - 1; i++) {
      if (this.timeOfDay >= SKY_KEYS[i].hour && this.timeOfDay <= SKY_KEYS[i + 1].hour) {
        k0 = SKY_KEYS[i];
        k1 = SKY_KEYS[i + 1];
        break;
      }
    }
    const span = Math.max(0.001, k1.hour - k0.hour);
    const t = THREE.MathUtils.clamp((this.timeOfDay - k0.hour) / span, 0, 1);

    const lerpColor = (c0: number, c1: number) =>
      new THREE.Color(c0).lerp(new THREE.Color(c1), t);

    const topCol = lerpColor(k0.top, k1.top);
    const horizonCol = lerpColor(k0.horizon, k1.horizon);
    const bottomCol = lerpColor(k0.bottom, k1.bottom);
    const sunCol = lerpColor(k0.sun, k1.sun);

    this.skyUniforms.uTopColor.value.copy(topCol);
    this.skyUniforms.uHorizonColor.value.copy(horizonCol);
    this.skyUniforms.uBottomColor.value.copy(bottomCol);
    this.skyUniforms.uSunColor.value.copy(sunCol);

    // Sun arc from east (6:00) over south (12:30) to west (19:00)
    const dayPhase = ((this.timeOfDay - 6.0) / 13.0) * Math.PI;
    const elevation = Math.sin(dayPhase);
    const azimuth = THREE.MathUtils.lerp(-Math.PI * 0.42, Math.PI * 0.42, (this.timeOfDay - 6.0) / 13.0);

    const sunDir = new THREE.Vector3(
      Math.sin(azimuth) * Math.max(0.15, Math.cos(Math.max(0, elevation) * 0.85)),
      Math.max(0.06, elevation * 0.92),
      Math.cos(azimuth) * 0.75,
    ).normalize();

    this.skyUniforms.uSunDir.value.copy(sunDir);
    const isNightish = this.timeOfDay < 6.4 || this.timeOfDay > 19.2;
    this.skyUniforms.uSunIntensity.value = isNightish ? 0.25 : 1.0;

    this.sunLight.position.copy(sunDir).multiplyScalar(420);
    this.sunLight.color.copy(sunCol);
    this.sunLight.intensity = THREE.MathUtils.lerp(k0.sunPower, k1.sunPower, t);

    this.hemiLight.color.copy(lerpColor(k0.hemiSky, k1.hemiSky));
    this.hemiLight.groundColor.copy(lerpColor(k0.hemiGround, k1.hemiGround));
    this.hemiLight.intensity = THREE.MathUtils.lerp(k0.hemiPower, k1.hemiPower, t);

    this.fog.color.copy(horizonCol);
    this.fog.density = THREE.MathUtils.lerp(k0.fogDensity, k1.fogDensity, t);
    this.scene.background = horizonCol;

    // Warm sunlit pollen by day, glowing golden fireflies at dusk/night
    if (this.timeOfDay > 18.2 || this.timeOfDay < 6.5) {
      this.particleMaterial.color.setHex(0xfef08a);
      this.particleMaterial.size = 4.6;
      this.particleMaterial.opacity = 0.85;
    } else {
      this.particleMaterial.color.setHex(0xfffbeb);
      this.particleMaterial.size = 3.0;
      this.particleMaterial.opacity = 0.48;
    }
  }

  public setQuality(opts: {
    castShadow: boolean;
    shadowMapSize: number;
    particleRatio: number;
  }): void {
    this.sunLight.castShadow = opts.castShadow;
    this.terrain.receiveShadow = opts.castShadow;
    if (
      opts.castShadow &&
      (this.sunLight.shadow.mapSize.width !== opts.shadowMapSize ||
        this.sunLight.shadow.mapSize.height !== opts.shadowMapSize)
    ) {
      this.sunLight.shadow.mapSize.set(opts.shadowMapSize, opts.shadowMapSize);
      if (this.sunLight.shadow.map) {
        this.sunLight.shadow.map.dispose();
        this.sunLight.shadow.map = null;
      }
    }
    const drawCount = Math.max(0, Math.round(this.totalParticles * opts.particleRatio));
    this.particles.geometry.setDrawRange(0, drawCount);
    this.particles.visible = drawCount > 0;
  }

  public update(elapsed: number): void {
    if (!this.particles.visible) return;
    this.particleTimeUniform.value = elapsed;
  }
}
