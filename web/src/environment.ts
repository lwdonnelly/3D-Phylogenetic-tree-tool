import * as THREE from 'three';
import { RGBELoader } from 'three/examples/jsm/loaders/RGBELoader.js';
import { getClusterGeometry, getLeafClusterTexture } from './foliage';
import { SeededRng } from './rng';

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

const TERRAIN_SIZE = 5200;
const TERRAIN_SEGS = 64;
const TERRAIN_HALF = TERRAIN_SIZE * 0.5;
const TERRAIN_STEP = TERRAIN_SIZE / TERRAIN_SEGS;

/**
 * Exact triangle-interpolated Y elevation of the rendered 64×64 meadow terrain mesh at (x, z),
 * matching `PlaneGeometry(5200, 5200, 64, 64)` rotated `-PI/2` around X.
 */
export function getTerrainSurfaceHeight(x: number, z: number): number {
  const gx = THREE.MathUtils.clamp((x + TERRAIN_HALF) / TERRAIN_STEP, 0, TERRAIN_SEGS - 1e-4);
  const gz = THREE.MathUtils.clamp((z + TERRAIN_HALF) / TERRAIN_STEP, 0, TERRAIN_SEGS - 1e-4);
  const ix = Math.floor(gx);
  const iz = Math.floor(gz);
  const fx = gx - ix;
  const fz = gz - iz;

  const x0 = -TERRAIN_HALF + ix * TERRAIN_STEP;
  const x1 = x0 + TERRAIN_STEP;
  const z0 = -TERRAIN_HALF + iz * TERRAIN_STEP;
  const z1 = z0 + TERRAIN_STEP;

  const h00 = getTerrainHeight(x0, z0);
  const h10 = getTerrainHeight(x1, z0);
  const h01 = getTerrainHeight(x0, z1);
  const h11 = getTerrainHeight(x1, z1);

  if (fx + fz <= 1) {
    return h00 + fx * (h10 - h00) + fz * (h01 - h00);
  }
  return h11 + (1 - fx) * (h01 - h11) + (1 - fz) * (h10 - h11);
}

/**
 * Returns the ground seating Y for a tree trunk of radius `collarRadius` at (x, z):
 * samples the center and 4 cardinal collar edges so a tree on a hillside stands proudly
 * ON TOP of the hill while its flared downhill roots still grip solidly into the soil!
 */
export function getTerrainCollarHeight(x: number, z: number, collarRadius = 8): number {
  const r = Math.max(2, collarRadius * 1.15);
  return Math.min(
    getTerrainSurfaceHeight(x, z),
    getTerrainSurfaceHeight(x + r, z),
    getTerrainSurfaceHeight(x - r, z),
    getTerrainSurfaceHeight(x, z + r),
    getTerrainSurfaceHeight(x, z - r),
  );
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
  private readonly groundGroup = new THREE.Group();
  private readonly meadowPropsGroup = new THREE.Group();
  private readonly meadowWindUniform = { value: 0 };
  private readonly groundOffset = new THREE.Vector3(0, 0, 0);
  private groundScale = 1.0;
  private hasHdriEnvironment = false;
  private meadowPropsVisible = true;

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

  constructor(
    private readonly scene: THREE.Scene,
    renderer?: THREE.WebGLRenderer,
  ) {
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
    // Lightened organic elevation tint that modulates the Poly Haven 1K meadow grass PBR texture
    const lowCol = new THREE.Color(0x90ad82);
    const midCol = new THREE.Color(0xb2cb9a);
    const highCol = new THREE.Color(0xcfdfba);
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
      // Broad organic meadow variation masks repeating tiles across the hills
      const patch =
        0.88 +
        0.16 * (0.5 + 0.5 * Math.sin(x * 0.017) * Math.cos(z * 0.019)) +
        0.08 * (0.5 + 0.5 * Math.cos((x - z) * 0.008));
      colors[i * 3] = tmpCol.r * patch;
      colors[i * 3 + 1] = tmpCol.g * patch;
      colors[i * 3 + 2] = tmpCol.b * patch;
    }

    terrainGeo.setAttribute('color', new THREE.BufferAttribute(colors, 3));
    terrainGeo.computeVertexNormals();

    const texLoader = new THREE.TextureLoader();
    const maxAniso = renderer ? Math.min(8, renderer.capabilities.getMaxAnisotropy()) : 4;
    const loadPbrTex = (url: string, isColor: boolean, repeat: number): THREE.Texture => {
      const t = texLoader.load(url);
      t.wrapS = THREE.RepeatWrapping;
      t.wrapT = THREE.RepeatWrapping;
      t.repeat.set(repeat, repeat);
      t.anisotropy = maxAniso;
      if (isColor) t.colorSpace = THREE.SRGBColorSpace;
      return t;
    };

    const groundAlbedo = loadPbrTex('/textures/ground_albedo.jpg', true, 1);
    const groundNormal = loadPbrTex('/textures/ground_normal.jpg', false, 1);
    const groundRoughness = loadPbrTex('/textures/ground_roughness.jpg', false, 1);

    const terrainMat = new THREE.MeshStandardMaterial({
      map: groundAlbedo,
      normalMap: groundNormal,
      normalScale: new THREE.Vector2(0.55, 0.55),
      roughnessMap: groundRoughness,
      vertexColors: true,
      roughness: 0.96,
      metalness: 0.0,
      envMapIntensity: 0.38,
    });
    terrainMat.customProgramCacheKey = () => 'anti-tile-meadow-v2';
    terrainMat.onBeforeCompile = (shader) => {
      shader.vertexShader = shader.vertexShader
        .replace(
          '#include <common>',
          `#include <common>
varying vec3 vTerrainLocalPos;`,
        )
        .replace(
          '#include <begin_vertex>',
          `#include <begin_vertex>
vTerrainLocalPos = transformed;`,
        );

      shader.fragmentShader = shader.fragmentShader
        .replace(
          '#include <common>',
          `#include <common>
varying vec3 vTerrainLocalPos;
float tHash21(vec2 p) {
  p = fract(p * vec2(123.34, 456.21));
  p += dot(p, p + 45.32);
  return fract(p.x * p.y);
}
float terrainNoise(vec2 p) {
  vec2 i = floor(p);
  vec2 f = fract(p);
  f = f * f * (3.0 - 2.0 * f);
  float a = tHash21(i);
  float b = tHash21(i + vec2(1.0, 0.0));
  float c = tHash21(i + vec2(0.0, 1.0));
  float d = tHash21(i + vec2(1.0, 1.0));
  return mix(mix(a, b, f.x), mix(c, d, f.x), f.y);
}`,
        )
        .replace(
          '#include <map_fragment>',
          `vec2 tWPos = vTerrainLocalPos.xz;
vec2 tUvA = tWPos * 0.0115;
vec2 tUvB = mat2(0.809, -0.588, 0.588, 0.809) * tWPos * 0.0047 + vec2(7.13, 3.41);
vec2 tUvC = mat2(-0.422, -0.906, 0.906, -0.422) * tWPos * 0.0021 + vec2(1.91, 9.27);
float tN1 = terrainNoise(tWPos * 0.011);
float tN2 = terrainNoise(tWPos * 0.0042 + vec2(17.3, 5.1));
float tMacro = 0.85 + 0.30 * terrainNoise(tWPos * 0.0024 + vec2(3.1, 11.7));
float tDistFade = smoothstep(140.0, 760.0, length(vViewPosition));
#ifdef USE_MAP
  vec3 tColA = texture2D(map, tUvA).rgb;
  vec3 tColB = texture2D(map, tUvB).rgb;
  vec3 tColC = texture2D(map, tUvC).rgb;
  vec3 tNear = mix(tColA, tColB, smoothstep(0.20, 0.80, tN1));
  vec3 tBlend = mix(tNear, tColC, smoothstep(0.24, 0.82, tN2) * 0.55);
  vec3 tAvg = texture2D(map, tUvC, 6.0).rgb;
  diffuseColor.rgb *= mix(tBlend, tAvg, tDistFade * 0.85) * tMacro;
#endif`,
        )
        .replace(
          '#include <normal_fragment_maps>',
          `#ifdef USE_NORMALMAP_TANGENTSPACE
  vec3 tNormA = texture2D(normalMap, tUvA).xyz;
  vec3 tNormB = texture2D(normalMap, tUvB).xyz;
  vec3 mapN = mix(tNormA, tNormB, smoothstep(0.20, 0.80, tN1)) * 2.0 - 1.0;
  mapN.xy *= normalScale * (1.0 - tDistFade * 0.90);
  normal = normalize(tbn * mapN);
#endif`,
        );
    };
    this.terrain = new THREE.Mesh(terrainGeo, terrainMat);
    this.terrain.receiveShadow = true;
    this.terrain.frustumCulled = false;
    this.groundGroup.add(this.terrain);

    // Lightweight instanced Poly Haven rock boulders + meadow grass/fern tufts around the clearing
    this.buildMeadowProps(loadPbrTex);
    this.groundGroup.add(this.meadowPropsGroup);
    scene.add(this.groundGroup);

    // Non-blocking 1K Poly Haven HDRI (Lilienstein meadow) for soft ambient sky + grass bounce IBL
    if (renderer) {
      this.loadHdriEnvironment(renderer);
    }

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
    if (this.hasHdriEnvironment) {
      const dayFactor = THREE.MathUtils.clamp(elevation * 1.15, 0, 1);
      this.scene.environmentIntensity = THREE.MathUtils.lerp(0.14, 0.56, dayFactor);
    }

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

  public setMeadowPropsVisible(visible: boolean): void {
    if (this.meadowPropsVisible === visible) return;
    this.meadowPropsVisible = visible;
    this.meadowPropsGroup.visible = visible;
  }

  public setGroundTransform(offset: THREE.Vector3, scale: number, visible: boolean): void {
    this.groundGroup.visible = visible;
    this.terrain.visible = visible;
    if (!visible) return;
    this.groundOffset.copy(offset);
    this.groundScale = scale;
    this.groundGroup.position.copy(offset);
    this.groundGroup.scale.setScalar(scale);
  }

  public resetGroundTransform(): void {
    this.groundOffset.set(0, 0, 0);
    this.groundScale = 1.0;
    this.groundGroup.position.set(0, 0, 0);
    this.groundGroup.scale.setScalar(1.0);
    this.groundGroup.visible = true;
    this.terrain.visible = true;
    this.setMeadowPropsVisible(true);
  }

  public getWorldGroundHeight(worldX: number, worldZ: number): number | null {
    if (!this.groundGroup.visible || !this.terrain.visible) return null;
    const invScale = 1.0 / Math.max(0.0001, this.groundScale);
    const lx = (worldX - this.groundOffset.x) * invScale;
    const lz = (worldZ - this.groundOffset.z) * invScale;
    return this.groundOffset.y + getTerrainHeight(lx, lz) * this.groundScale;
  }

  private buildMeadowProps(
    loadPbrTex: (url: string, isColor: boolean, repeat: number) => THREE.Texture,
  ): void {
    const rng = new SeededRng(42071);

    // 1. Sculpted low-poly mossy boulders (1 InstancedMesh draw call, Poly Haven 1K rock PBR)
    const rockGeo = new THREE.IcosahedronGeometry(1, 2);
    const rPos = rockGeo.attributes.position as THREE.BufferAttribute;
    const v = new THREE.Vector3();
    for (let i = 0; i < rPos.count; i++) {
      v.fromBufferAttribute(rPos, i);
      const n1 = Math.sin(v.x * 3.1 + v.z * 2.3) * 0.14;
      const n2 = Math.cos(v.y * 4.2 - v.x * 2.7) * 0.11;
      const n3 = Math.sin(v.z * 5.3 + v.y * 1.9) * 0.07;
      const scale = 1.0 + n1 + n2 + n3;
      v.multiplyScalar(scale);
      // Flatten underside so boulders sit naturally embedded in the meadow soil
      if (v.y < -0.15) v.y = -0.15 + (v.y + 0.15) * 0.45;
      rPos.setXYZ(i, v.x, v.y, v.z);
    }
    rockGeo.computeVertexNormals();

    const rockMat = new THREE.MeshStandardMaterial({
      map: loadPbrTex('/textures/rock_albedo.jpg', true, 2),
      normalMap: loadPbrTex('/textures/rock_normal.jpg', false, 2),
      normalScale: new THREE.Vector2(1.05, 1.05),
      roughnessMap: loadPbrTex('/textures/rock_roughness.jpg', false, 2),
      roughness: 0.92,
      metalness: 0.02,
      envMapIntensity: 0.55,
    });

    const rockCount = 28;
    const rockMesh = new THREE.InstancedMesh(rockGeo, rockMat, rockCount);
    rockMesh.castShadow = false;
    rockMesh.receiveShadow = true;

    const dummy = new THREE.Object3D();
    const rockColor = new THREE.Color();
    const rockAnchors: Array<{ x: number; z: number; r: number }> = [];

    for (let i = 0; i < rockCount; i++) {
      // Distribute in natural rings outside the main tree trunk root flare
      const angle = (i / rockCount) * Math.PI * 2 + rng.range(-0.22, 0.22);
      const dist = i < 10 ? rng.range(24, 62) : rng.range(64, 195);
      const x = Math.cos(angle) * dist;
      const z = Math.sin(angle) * dist;
      const y = getTerrainHeight(x, z);
      const sx = rng.range(2.2, 6.4);
      const sy = sx * rng.range(0.45, 0.78);
      const sz = sx * rng.range(0.75, 1.25);

      dummy.position.set(x, y + sy * 0.18, z);
      dummy.rotation.set(rng.range(-0.18, 0.18), rng.range(0, Math.PI * 2), rng.range(-0.18, 0.18));
      dummy.scale.set(sx, sy, sz);
      dummy.updateMatrix();
      rockMesh.setMatrixAt(i, dummy.matrix);

      // Subtle weathered grey-tan / mossy variation
      rockColor.setHex(i % 3 === 0 ? 0x9aa88c : 0xb8b2a6).multiplyScalar(rng.range(0.84, 1.06));
      rockMesh.setColorAt(i, rockColor);
      rockAnchors.push({ x, z, r: Math.max(sx, sz) });
    }
    rockMesh.instanceMatrix.needsUpdate = true;
    if (rockMesh.instanceColor) rockMesh.instanceColor.needsUpdate = true;
    rockMesh.computeBoundingSphere();
    this.meadowPropsGroup.add(rockMesh);

    // 2. Instanced meadow fern & grass tufts nestled around rocks & root clearing (1 draw call)
    // Clone cluster geometry with upward meadow-aligned normals + subtle double-sided ambient lighting
    // so tufts blend smoothly into the meadow from every camera angle with zero black back-faces!
    const tuftGeo = getClusterGeometry().clone();
    const tNorm = tuftGeo.attributes.normal as THREE.BufferAttribute;
    for (let i = 0; i < tNorm.count; i++) {
      tNorm.setXYZ(i, 0, 1, 0);
    }
    tNorm.needsUpdate = true;

    const tuftMat = new THREE.MeshStandardMaterial({
      map: getLeafClusterTexture(),
      alphaTest: 0.34,
      side: THREE.DoubleSide,
      roughness: 0.88,
      metalness: 0.0,
      envMapIntensity: 0.55,
    });
    // Keep upward normals consistent on both front & back faces of crossed grass blades
    tuftMat.onBeforeCompile = (shader) => {
      shader.uniforms.uWindTime = this.meadowWindUniform;
      shader.vertexShader = shader.vertexShader
        .replace(
          '#include <common>',
          `#include <common>
uniform float uWindTime;`,
        )
        .replace(
          '#include <begin_vertex>',
          `#include <begin_vertex>
#ifdef USE_INSTANCING
  vec3 wOrig = instanceMatrix[3].xyz;
#else
  vec3 wOrig = modelMatrix[3].xyz;
#endif
float wPhase = dot(wOrig, vec3(0.08, 0.05, 0.09));
float tipW = max(0.0, transformed.y);
transformed.x += sin(uWindTime * 1.25 + wPhase) * 0.14 * tipW;
transformed.z += cos(uWindTime * 0.95 + wPhase * 1.3) * 0.10 * tipW;`,
        );
      shader.fragmentShader = shader.fragmentShader.replace(
        '#include <normal_fragment_begin>',
        `#include <normal_fragment_begin>
normal = normalize( vNormal );`,
      );
    };
    tuftMat.customProgramCacheKey = () => 'meadow-grass-tuft-v1';

    const tuftCount = 110;
    const tuftMesh = new THREE.InstancedMesh(tuftGeo, tuftMat, tuftCount);
    tuftMesh.castShadow = false;
    tuftMesh.receiveShadow = true;

    const grassA = new THREE.Color(0x5a7d3d);
    const grassB = new THREE.Color(0x7e9e4c);
    const tuftColor = new THREE.Color();

    for (let i = 0; i < tuftCount; i++) {
      let x: number;
      let z: number;
      if (i < 56) {
        // Cluster tufts organically around boulders
        const anchor = rockAnchors[i % rockAnchors.length];
        const a = rng.range(0, Math.PI * 2);
        const d = anchor.r * rng.range(0.85, 1.8);
        x = anchor.x + Math.cos(a) * d;
        z = anchor.z + Math.sin(a) * d;
      } else {
        // Scatter across the sunlit meadow clearing
        const a = rng.range(0, Math.PI * 2);
        const d = rng.range(18, 175);
        x = Math.cos(a) * d;
        z = Math.sin(a) * d;
      }
      const y = getTerrainHeight(x, z);
      const s = rng.range(2.2, 4.6);
      dummy.position.set(x, y - 0.18, z);
      dummy.rotation.set(rng.range(-0.1, 0.1), rng.range(0, Math.PI * 2), rng.range(-0.1, 0.1));
      dummy.scale.set(s * rng.range(1.0, 1.45), s * rng.range(0.6, 0.95), s * rng.range(1.0, 1.45));
      dummy.updateMatrix();
      tuftMesh.setMatrixAt(i, dummy.matrix);

      tuftColor.copy(grassA).lerp(grassB, rng.next()).multiplyScalar(rng.range(0.86, 1.08));
      tuftMesh.setColorAt(i, tuftColor);
    }
    tuftMesh.instanceMatrix.needsUpdate = true;
    if (tuftMesh.instanceColor) tuftMesh.instanceColor.needsUpdate = true;
    tuftMesh.computeBoundingSphere();
    this.meadowPropsGroup.add(tuftMesh);
  }

  private loadHdriEnvironment(renderer: THREE.WebGLRenderer): void {
    const loader = new RGBELoader();
    loader.load(
      '/textures/meadow_1k.hdr',
      (hdrTex) => {
        const pmrem = new THREE.PMREMGenerator(renderer);
        pmrem.compileEquirectangularShader();
        const envRT = pmrem.fromEquirectangular(hdrTex);
        hdrTex.dispose();
        pmrem.dispose();

        this.scene.environment = envRT.texture;
        this.hasHdriEnvironment = true;
        // Apply time-of-day modulated IBL intensity right away
        this.setTimeOfDay(this.timeOfDay);
      },
      undefined,
      () => {
        // Silently fall back to hemisphere + directional lighting if HDRI is unavailable
      },
    );
  }

  public update(elapsed: number): void {
    if (this.meadowPropsVisible) {
      this.meadowWindUniform.value = elapsed;
    }
    if (!this.particles.visible) return;
    this.particleTimeUniform.value = elapsed;
  }
}
