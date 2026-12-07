import * as THREE from 'three';
import './style.css';
import {
  Clade,
  collectClades,
  countLeaves,
  findMrca,
  getAncestors,
  getDescendants,
  getLineage,
  getMaxDepth,
  hasBranchLengths,
  hasConfidences,
  MrcaResult,
  parseTreeText,
} from './phylo';
import {
  BuiltTree,
  buildFractalTree,
  ColorMode,
  LabelMode,
  LengthMode,
  ScreenBox,
  ThicknessMode,
} from './treeBuilder';
import { CameraMode, CameraRig } from './controls';
import { EnvironmentController, getTerrainHeight } from './environment';
import { randomSeed, readUrlState, writeUrlState } from './rng';
import { fetchWikiSummary, WikiSummary } from './wiki';
import { CladeExplorer } from './explorer';

// DOM Elements
const canvas = document.getElementById('scene') as HTMLCanvasElement;
const crosshairEl = document.getElementById('crosshair') as HTMLDivElement;
const hoverTooltipEl = document.getElementById('hover-tooltip') as HTMLDivElement;
const dropOverlayEl = document.getElementById('drop-overlay') as HTMLDivElement;
const toastEl = document.getElementById('toast') as HTMLDivElement;
const flyHintEl = document.getElementById('fly-hint') as HTMLDivElement;
const statsBadge = document.getElementById('stats-badge') as HTMLSpanElement;

const datasetSelect = document.getElementById('dataset-select') as HTMLSelectElement;
const treeUploadInput = document.getElementById('tree-upload') as HTMLInputElement;
const modeOrbitBtn = document.getElementById('mode-orbit-btn') as HTMLButtonElement;
const modeFlyBtn = document.getElementById('mode-fly-btn') as HTMLButtonElement;
const regenBtn = document.getElementById('regen-btn') as HTMLButtonElement;
const shareBtn = document.getElementById('share-btn') as HTMLButtonElement;

const searchInput = document.getElementById('clade-search') as HTMLInputElement;
const searchResultsEl = document.getElementById('search-results') as HTMLUListElement;

const toggleExplorerBtn = document.getElementById('toggle-explorer-btn') as HTMLButtonElement;
const closeExplorerBtn = document.getElementById('close-explorer-btn') as HTMLButtonElement;
const explorerDrawer = document.getElementById('explorer-drawer') as HTMLElement;
const explorerFilter = document.getElementById('explorer-filter') as HTMLInputElement;
const explorerTreeEl = document.getElementById('explorer-tree') as HTMLDivElement;

const toggleDrawerBtn = document.getElementById('toggle-drawer-btn') as HTMLButtonElement;
const closeRightBtn = document.getElementById('close-right-btn') as HTMLButtonElement;
const rightDrawer = document.getElementById('right-drawer') as HTMLElement;
const tabInfoBtn = document.getElementById('tab-info-btn') as HTMLButtonElement;
const tabControlsBtn = document.getElementById('tab-controls-btn') as HTMLButtonElement;
const tabInfoEl = document.getElementById('tab-info') as HTMLDivElement;
const tabControlsEl = document.getElementById('tab-controls') as HTMLDivElement;

const wikiCardEl = document.getElementById('wiki-card') as HTMLDivElement;
const mrcaALabel = document.getElementById('mrca-a-label') as HTMLSpanElement;
const mrcaBLabel = document.getElementById('mrca-b-label') as HTMLSpanElement;
const mrcaClearBtn = document.getElementById('mrca-clear-btn') as HTMLButtonElement;
const mrcaResultBox = document.getElementById('mrca-result-box') as HTMLDivElement;
const mrcaAncestorName = document.getElementById('mrca-ancestor-name') as HTMLElement;
const mrcaResultMeta = document.getElementById('mrca-result-meta') as HTMLDivElement;
const mrcaFlyBtn = document.getElementById('mrca-fly-btn') as HTMLButtonElement;

const todSlider = document.getElementById('tod-slider') as HTMLInputElement;
const todReadout = document.getElementById('tod-readout') as HTMLSpanElement;
const lengthModeSelect = document.getElementById('length-mode') as HTMLSelectElement;
const thicknessModeSelect = document.getElementById('thickness-mode') as HTMLSelectElement;
const colorModeSelect = document.getElementById('color-mode') as HTMLSelectElement;
const confidenceLegend = document.getElementById('confidence-legend') as HTMLDivElement;
const labelModeSelect = document.getElementById('label-mode') as HTMLSelectElement;
const foliageToggle = document.getElementById('foliage-toggle') as HTMLInputElement;
const subtreeGlowToggle = document.getElementById('subtree-glow-toggle') as HTMLInputElement;
const seedInput = document.getElementById('seed-input') as HTMLInputElement;
const applySeedBtn = document.getElementById('apply-seed-btn') as HTMLButtonElement;
const plantBtn = document.getElementById('plant-btn') as HTMLButtonElement;

const tourBanner = document.getElementById('tour-banner') as HTMLDivElement;
const tourStepEl = document.getElementById('tour-step') as HTMLSpanElement;
const tourCladeNameEl = document.getElementById('tour-clade-name') as HTMLElement;
const tourPauseBtn = document.getElementById('tour-pause-btn') as HTMLButtonElement;
const tourStopBtn = document.getElementById('tour-stop-btn') as HTMLButtonElement;

const cladeNameEl = document.getElementById('clade-name') as HTMLDivElement;
const cladeMetaEl = document.getElementById('clade-meta') as HTMLDivElement;
const cladeLineageEl = document.getElementById('clade-lineage') as HTMLDivElement;
const selectionActionsEl = document.getElementById('selection-actions') as HTMLDivElement;
const walkLineageBtn = document.getElementById('walk-lineage-btn') as HTMLButtonElement;
const jumpBtn = document.getElementById('jump-btn') as HTMLButtonElement;
const setABtn = document.getElementById('set-a-btn') as HTMLButtonElement;
const setBBtn = document.getElementById('set-b-btn') as HTMLButtonElement;

// Scene & Renderer
const scene = new THREE.Scene();
const camera = new THREE.PerspectiveCamera(62, window.innerWidth / window.innerHeight, 0.2, 8500);
const renderer = new THREE.WebGLRenderer({ canvas, antialias: true });
renderer.setPixelRatio(Math.min(window.devicePixelRatio, 2));
renderer.setSize(window.innerWidth, window.innerHeight);
renderer.shadowMap.enabled = true;
renderer.shadowMap.type = THREE.PCFSoftShadowMap;
renderer.toneMapping = THREE.ACESFilmicToneMapping;
renderer.toneMappingExposure = 1.08;

// Environment (Sky dome, rolling terrain, lighting, drifting particles)
const environment = new EnvironmentController(scene);

// Seamless PBR Bark & Highlight Materials
const textureLoader = new THREE.TextureLoader();
const maxAniso = Math.min(8, renderer.capabilities.getMaxAnisotropy());

function loadTiledTexture(url: string, isColor: boolean): THREE.Texture {
  const tex = textureLoader.load(url);
  tex.wrapS = THREE.RepeatWrapping;
  tex.wrapT = THREE.RepeatWrapping;
  tex.anisotropy = maxAniso;
  if (isColor) tex.colorSpace = THREE.SRGBColorSpace;
  return tex;
}

const barkAlbedo = loadTiledTexture('/textures/bark_albedo.jpg', true);
const barkNormal = loadTiledTexture('/textures/bark_normal.png', false);
const barkRoughness = loadTiledTexture('/textures/bark_roughness.jpg', false);

function makeBarkHighlightMaterial(
  colorHex: number,
  emissiveHex: number,
  emissiveIntensity: number,
): THREE.MeshStandardMaterial {
  return new THREE.MeshStandardMaterial({
    map: barkAlbedo,
    normalMap: barkNormal,
    normalScale: new THREE.Vector2(1.4, 1.4),
    roughnessMap: barkRoughness,
    roughness: 0.85,
    metalness: 0.04,
    color: colorHex,
    emissive: emissiveHex,
    emissiveIntensity,
  });
}

const barkMaterial = new THREE.MeshStandardMaterial({
  map: barkAlbedo,
  normalMap: barkNormal,
  normalScale: new THREE.Vector2(1.4, 1.4),
  roughnessMap: barkRoughness,
  roughness: 1.0,
  metalness: 0.02,
});

const selectedMat = makeBarkHighlightMaterial(0xffe082, 0xf59e0b, 0.42);
const lineageMat = makeBarkHighlightMaterial(0xfde68a, 0xd97706, 0.24);
const subtreeMat = makeBarkHighlightMaterial(0xa7f3d0, 0x10b981, 0.18);
const hoverMat = makeBarkHighlightMaterial(0xe0f2fe, 0x38bdf8, 0.22);
const mrcaSharedMat = makeBarkHighlightMaterial(0x86efac, 0x10b981, 0.34);
const mrcaAMat = makeBarkHighlightMaterial(0x7dd3fc, 0x0ea5e9, 0.42);
const mrcaBMat = makeBarkHighlightMaterial(0xf9a8d4, 0xec4899, 0.42);

// Pulsing 3D MRCA Beacon
const mrcaBeaconGroup = new THREE.Group();
mrcaBeaconGroup.visible = false;
const beaconCore = new THREE.Mesh(
  new THREE.SphereGeometry(1, 20, 16),
  new THREE.MeshBasicMaterial({ color: 0xfef08a, transparent: true, opacity: 0.9 }),
);
const beaconRing = new THREE.Mesh(
  new THREE.TorusGeometry(1.85, 0.16, 12, 36),
  new THREE.MeshBasicMaterial({ color: 0x34d399, transparent: true, opacity: 0.85 }),
);
beaconRing.rotation.x = Math.PI / 2;
mrcaBeaconGroup.add(beaconCore, beaconRing);
scene.add(mrcaBeaconGroup);

// App State (initialized from URL query parameters if present)
const initialUrlState = readUrlState();
let currentDatasetUrl = initialUrlState.dataset ?? datasetSelect.value;
let currentSeed = initialUrlState.seed ?? 42;
let lengthMode: LengthMode = initialUrlState.lengthMode ?? 'organic';
let thicknessMode: ThicknessMode = initialUrlState.thicknessMode ?? 'depth';
let colorMode: ColorMode = initialUrlState.colorMode ?? 'bark';
let labelMode: LabelMode = initialUrlState.labels ?? 'lod';
let showFoliage = initialUrlState.foliage ?? true;
let highlightSubtree = true;
let pendingInitialCladeName = initialUrlState.clade ?? null;

// Apply initial control states to DOM
if ([...datasetSelect.options].some((o) => o.value === currentDatasetUrl)) {
  datasetSelect.value = currentDatasetUrl;
} else {
  currentDatasetUrl = datasetSelect.value;
}
seedInput.value = String(currentSeed);
lengthModeSelect.value = lengthMode;
thicknessModeSelect.value = thicknessMode;
colorModeSelect.value = colorMode;
labelModeSelect.value = labelMode;
foliageToggle.checked = showFoliage;
subtreeGlowToggle.checked = highlightSubtree;
confidenceLegend.classList.toggle('hidden', colorMode !== 'confidence');
if (initialUrlState.tod !== undefined) {
  environment.setTimeOfDay(initialUrlState.tod);
  todSlider.value = String(initialUrlState.tod);
}

function formatTimeOfDay(hours: number): string {
  const wholeH = Math.floor(hours);
  const mins = Math.round((hours - wholeH) * 60);
  const h12 = wholeH % 12 === 0 ? 12 : wholeH % 12;
  const suffix = wholeH >= 12 ? 'PM' : 'AM';
  return `${h12}:${String(mins).padStart(2, '0')} ${suffix}`;
}
todReadout.textContent = formatTimeOfDay(environment.getTimeOfDay());

// Tree & selection state
let currentRootClade: Clade | null = null;
let allNamedClades: Clade[] = [];
let trees: BuiltTree[] = [];
let selectedClade: Clade | null = null;
let hoveredClade: Clade | null = null;
let mrcaA: Clade | null = null;
let mrcaB: Clade | null = null;
let activeMrca: MrcaResult | null = null;
let wikiAbort: AbortController | null = null;
let toastTimer: number | null = null;

function showToast(message: string): void {
  toastEl.textContent = message;
  toastEl.classList.remove('hidden');
  if (toastTimer !== null) window.clearTimeout(toastTimer);
  toastTimer = window.setTimeout(() => toastEl.classList.add('hidden'), 2400);
}

function syncUrl(): string {
  return writeUrlState({
    dataset: currentDatasetUrl.startsWith('/') ? currentDatasetUrl : undefined,
    seed: currentSeed,
    clade: selectedClade?.name || undefined,
    lengthMode,
    thicknessMode,
    colorMode,
    tod: environment.getTimeOfDay(),
    foliage: showFoliage,
    labels: labelMode,
  });
}

// Synced 2D Clade Explorer
const explorer = new CladeExplorer(explorerTreeEl, explorerFilter, {
  onSelectClade: (clade, fly) => {
    selectClade(clade);
    if (fly) jumpToClade(clade);
  },
  onSetMrcaA: (clade) => setMrcaClade('A', clade),
  onSetMrcaB: (clade) => setMrcaClade('B', clade),
});

// Raycasting
const raycaster = new THREE.Raycaster();

function raycastClade(ndc: THREE.Vector2): Clade | null {
  const allPickables = trees.flatMap((t) => t.pickables);
  if (allPickables.length === 0) return null;
  raycaster.setFromCamera(ndc, camera);
  const hits = raycaster.intersectObjects(allPickables, false);
  for (const hit of hits) {
    if (!hit.object.visible) continue;
    const clade = hit.object.userData.clade as Clade | undefined;
    if (clade) return clade;
  }
  return null;
}

// Unified Orbit + Free-Fly Camera Rig
const cameraRig = new CameraRig(camera, canvas, {
  onModeChange: (mode: CameraMode) => {
    modeOrbitBtn.classList.toggle('active', mode === 'orbit');
    modeFlyBtn.classList.toggle('active', mode === 'fly');
    flyHintEl.classList.toggle('hidden', mode !== 'fly' || cameraRig.isPointerLocked);
    crosshairEl.classList.toggle('visible', mode === 'fly' && cameraRig.isPointerLocked);
    hoverTooltipEl.classList.toggle('crosshair-mode', mode === 'fly');
  },
  onPointerLockChange: (locked) => {
    crosshairEl.classList.toggle('visible', locked);
    flyHintEl.classList.toggle('hidden', locked || cameraRig.getMode() !== 'fly');
    if (locked) {
      searchResultsEl.classList.add('hidden');
      searchInput.blur();
    } else {
      setHoveredClade(null, 0, 0);
    }
  },
  onPickAtNdc: (ndc) => {
    const clade = raycastClade(ndc);
    if (clade) {
      selectClade(clade);
    }
  },
  onHoverAtNdc: (ndc, clientX, clientY) => {
    if (!ndc) {
      setHoveredClade(null, 0, 0);
      return;
    }
    const clade = raycastClade(ndc);
    setHoveredClade(clade, clientX, clientY);
  },
  onRegenerate: () => {
    currentSeed = randomSeed();
    seedInput.value = String(currentSeed);
    rebuildPrimaryTree();
    syncUrl();
  },
  onPlantSubtree: plantSubtree,
  onJumpToSelected: () => jumpToClade(selectedClade),
});

// Branch Material & Glow State Engine
function refreshHighlights(): void {
  // 1. Reset every branch to its mode-appropriate base material
  for (const t of trees) {
    for (const rec of t.branches.values()) {
      rec.mesh.material = rec.baseMaterial;
    }
  }

  const primaryTree = trees[0];
  if (!primaryTree) return;

  // 2. Apply MRCA dual-lineage glow OR standard selection lineage/subtree glow
  if (activeMrca) {
    for (const c of activeMrca.sharedPath) {
      const rec = primaryTree.branches.get(c.id);
      if (rec) rec.mesh.material = mrcaSharedMat;
    }
    for (const c of activeMrca.pathToA) {
      const rec = primaryTree.branches.get(c.id);
      if (rec) rec.mesh.material = mrcaAMat;
    }
    for (const c of activeMrca.pathToB) {
      const rec = primaryTree.branches.get(c.id);
      if (rec) rec.mesh.material = mrcaBMat;
    }
    const mrcaRec = primaryTree.branches.get(activeMrca.mrca.id);
    if (mrcaRec) {
      mrcaRec.mesh.material = selectedMat;
      mrcaBeaconGroup.position.copy(mrcaRec.endPos).add(primaryTree.group.position);
      const beaconScale = Math.max(1.8, mrcaRec.endRadius * 1.45);
      mrcaBeaconGroup.scale.setScalar(beaconScale);
      mrcaBeaconGroup.visible = true;
    } else {
      mrcaBeaconGroup.visible = false;
    }
  } else {
    mrcaBeaconGroup.visible = false;
    if (selectedClade) {
      if (highlightSubtree) {
        for (const desc of getDescendants(selectedClade)) {
          const rec = primaryTree.branches.get(desc.id);
          if (rec) rec.mesh.material = subtreeMat;
        }
      }
      for (const anc of getAncestors(selectedClade)) {
        const rec = primaryTree.branches.get(anc.id);
        if (rec) rec.mesh.material = lineageMat;
      }
      const selRec = primaryTree.branches.get(selectedClade.id);
      if (selRec) selRec.mesh.material = selectedMat;
    }
  }

  // 3. Apply subtle hover highlight if hovering a different clade
  if (hoveredClade && hoveredClade.id !== selectedClade?.id) {
    for (const t of trees) {
      const rec = t.branches.get(hoveredClade.id);
      if (rec) rec.mesh.material = hoverMat;
    }
  }
}

function setHoveredClade(clade: Clade | null, clientX: number, clientY: number): void {
  if (clade !== hoveredClade) {
    hoveredClade = clade;
    refreshHighlights();
  }

  if (clade) {
    const title = clade.name || 'Unnamed clade';
    const sub = clade.children.length === 0 ? 'species' : `${clade.leafCount} species`;
    hoverTooltipEl.textContent = `${title} · ${sub}`;
    hoverTooltipEl.style.left = `${clientX}px`;
    hoverTooltipEl.style.top = `${clientY}px`;
    hoverTooltipEl.classList.remove('hidden');
    canvas.style.cursor = cameraRig.getMode() === 'orbit' ? 'pointer' : 'default';
  } else {
    hoverTooltipEl.classList.add('hidden');
    canvas.style.cursor = cameraRig.getMode() === 'orbit' ? 'grab' : 'default';
  }
}

// Wikipedia Info Drawer
function renderWikiState(state: 'empty' | 'loading' | 'none' | WikiSummary, cladeName?: string): void {
  wikiCardEl.innerHTML = '';

  if (state === 'empty') {
    wikiCardEl.innerHTML =
      '<div class="wiki-empty">Select any branch or species to view its Wikipedia summary and photo.</div>';
    return;
  }
  if (state === 'loading') {
    wikiCardEl.innerHTML = `<div class="wiki-empty">Fetching Wikipedia summary for <strong>${escapeHtml(cladeName ?? '')}</strong>…</div>`;
    return;
  }
  if (state === 'none') {
    wikiCardEl.innerHTML = `<div class="wiki-empty">No Wikipedia article found for <strong>${escapeHtml(cladeName || 'this clade')}</strong>.</div>`;
    return;
  }

  if (state.thumbnailUrl) {
    const img = document.createElement('img');
    img.src = state.thumbnailUrl;
    img.alt = state.title;
    img.className = 'wiki-thumb';
    wikiCardEl.appendChild(img);
  }

  const titleEl = document.createElement('div');
  titleEl.className = 'wiki-title';
  titleEl.textContent = state.title;
  wikiCardEl.appendChild(titleEl);

  if (state.description) {
    const descEl = document.createElement('div');
    descEl.className = 'wiki-desc';
    descEl.textContent = state.description;
    wikiCardEl.appendChild(descEl);
  }

  const extractEl = document.createElement('p');
  extractEl.className = 'wiki-extract';
  extractEl.textContent = state.extract;
  wikiCardEl.appendChild(extractEl);

  const linkEl = document.createElement('a');
  linkEl.href = state.pageUrl;
  linkEl.target = '_blank';
  linkEl.rel = 'noopener noreferrer';
  linkEl.className = 'wiki-link';
  linkEl.textContent = 'Read full article on Wikipedia ↗';
  wikiCardEl.appendChild(linkEl);
}

function escapeHtml(text: string): string {
  return text.replace(/[&<>"']/g, (ch) => {
    const map: Record<string, string> = {
      '&': '&amp;',
      '<': '&lt;',
      '>': '&gt;',
      '"': '&quot;',
      "'": '&#39;',
    };
    return map[ch] ?? ch;
  });
}

function loadWikiForClade(clade: Clade | null): void {
  if (wikiAbort) {
    wikiAbort.abort();
    wikiAbort = null;
  }
  if (!clade || !clade.name) {
    renderWikiState(clade ? 'none' : 'empty', clade?.name);
    return;
  }

  const controller = new AbortController();
  wikiAbort = controller;
  renderWikiState('loading', clade.name);

  void fetchWikiSummary(clade.name, controller.signal)
    .then((summary) => {
      if (controller.signal.aborted) return;
      renderWikiState(summary ?? 'none', clade.name);
    })
    .catch(() => {
      // Aborted or offline
    });
}

// Selection & MRCA Logic
function selectClade(clade: Clade | null): void {
  selectedClade = clade;
  explorer.setSelected(clade);
  refreshHighlights();
  loadWikiForClade(clade);
  syncUrl();

  if (!clade) {
    cladeNameEl.textContent = 'Click on a branch or species to inspect';
    cladeMetaEl.textContent = '';
    cladeLineageEl.textContent = '';
    selectionActionsEl.classList.add('hidden');
    return;
  }

  selectionActionsEl.classList.remove('hidden');
  cladeNameEl.textContent = clade.name || 'Unnamed Clade';

  const parts: string[] = [];
  if (clade.children.length === 0) {
    parts.push('Leaf species');
  } else {
    parts.push(`${countLeaves(clade)} species`);
    parts.push(`${clade.children.length} direct branches`);
  }
  if (clade.branchLength !== null) {
    parts.push(`length ${clade.branchLength.toFixed(3)}`);
  }
  if (clade.confidence !== null) {
    parts.push(`bootstrap ${clade.confidence}%`);
  }
  cladeMetaEl.textContent = parts.join(' · ');

  const lineage = getLineage(clade);
  cladeLineageEl.textContent = lineage.length > 0 ? lineage.join(' › ') : '';
}

function setMrcaClade(slot: 'A' | 'B', clade: Clade): void {
  if (slot === 'A') mrcaA = clade;
  else mrcaB = clade;

  mrcaALabel.textContent = mrcaA ? mrcaA.name || `Clade #${mrcaA.id}` : 'Not set';
  mrcaBLabel.textContent = mrcaB ? mrcaB.name || `Clade #${mrcaB.id}` : 'Not set';
  mrcaClearBtn.classList.toggle('hidden', !mrcaA && !mrcaB);
  explorer.setMrcaPins(mrcaA, mrcaB);

  // Open Info & MRCA tab so user sees the comparison immediately
  openRightTab('info');

  if (mrcaA && mrcaB) {
    activeMrca = findMrca(mrcaA, mrcaB);
    mrcaAncestorName.textContent = activeMrca.mrca.name || `Root / Clade #${activeMrca.mrca.id}`;
    const metaParts = [
      `${activeMrca.pathToA.length} steps to A`,
      `${activeMrca.pathToB.length} steps to B`,
    ];
    if (activeMrca.branchDistance !== null) {
      metaParts.push(`branch distance ${activeMrca.branchDistance.toFixed(3)}`);
    }
    mrcaResultMeta.textContent = metaParts.join(' · ');
    mrcaResultBox.classList.remove('hidden');
    refreshHighlights();
    frameMrca();
  } else {
    activeMrca = null;
    mrcaResultBox.classList.add('hidden');
    refreshHighlights();
    showToast(`Pinned Clade ${slot}: ${clade.name || 'Unnamed'}`);
  }
}

function clearMrca(): void {
  mrcaA = null;
  mrcaB = null;
  activeMrca = null;
  mrcaALabel.textContent = 'Not set';
  mrcaBLabel.textContent = 'Not set';
  mrcaClearBtn.classList.add('hidden');
  mrcaResultBox.classList.add('hidden');
  explorer.setMrcaPins(null, null);
  refreshHighlights();
}

function frameMrca(): void {
  if (!activeMrca || !trees[0]) return;
  const primary = trees[0];
  const box = new THREE.Box3();
  const focusClades = [activeMrca.mrca, ...activeMrca.pathToA, ...activeMrca.pathToB];
  for (const c of focusClades) {
    const rec = primary.branches.get(c.id);
    if (rec) box.expandByObject(rec.mesh);
  }
  if (box.isEmpty()) return;

  const center = new THREE.Vector3();
  const size = new THREE.Vector3();
  box.getCenter(center);
  box.getSize(size);
  const dist = Math.max(45, size.length() * 1.15);

  const dir = new THREE.Vector3().subVectors(camera.position, center);
  if (dir.lengthSq() < 1) dir.set(0.3, 0.25, 1);
  dir.normalize();
  const dest = center.clone().addScaledVector(dir, dist);
  dest.y = Math.max(12, dest.y);
  cameraRig.flyTo(dest, center);
}

// Tree Building & Forest Management
function clearTrees(): void {
  for (const t of trees) {
    scene.remove(t.group);
    t.dispose();
  }
  trees = [];
  mrcaBeaconGroup.visible = false;
}

function rebuildPrimaryTree(): void {
  if (!currentRootClade) return;
  cameraRig.stopLineageTour();
  clearTrees();

  const tree = buildFractalTree(
    currentRootClade,
    barkMaterial,
    {
      seed: currentSeed,
      lengthMode,
      thicknessMode,
      colorMode,
      showFoliage,
    },
    new THREE.Vector3(0, 0, 0),
  );
  scene.add(tree.group);
  trees.push(tree);
  refreshHighlights();
  updateStats();
}

function plantSubtree(): void {
  if (!currentRootClade) return;
  const root =
    selectedClade && selectedClade.children.length > 0 ? selectedClade : currentRootClade;
  const angle = Math.random() * Math.PI * 2;
  const radius = 180 + Math.random() * 520;
  const x = Math.cos(angle) * radius;
  const z = Math.sin(angle) * radius;
  const y = getTerrainHeight(x, z);

  const tree = buildFractalTree(
    root,
    barkMaterial,
    {
      seed: randomSeed(),
      lengthMode,
      thicknessMode,
      colorMode,
      showFoliage,
    },
    new THREE.Vector3(x, y, z),
  );
  scene.add(tree.group);
  trees.push(tree);
  showToast(`Planted ${root.name || 'subtree'} in the meadow`);
}

function jumpToClade(clade: Clade | null): void {
  if (!clade || !trees[0]) return;
  const rec = trees[0].branches.get(clade.id);
  if (!rec) return;

  const box = new THREE.Box3().setFromObject(rec.mesh);
  const center = new THREE.Vector3();
  const size = new THREE.Vector3();
  box.getCenter(center);
  box.getSize(size);

  const offsetDist = Math.max(20, size.length() * 1.9);
  const viewDir = new THREE.Vector3().subVectors(camera.position, center);
  if (viewDir.lengthSq() < 1e-4) viewDir.set(0.2, 0.25, 1);
  viewDir.normalize();

  const dest = center.clone().addScaledVector(viewDir, offsetDist);
  dest.y = Math.max(4, dest.y);
  cameraRig.flyTo(dest, center);
}

function startWalkLineage(): void {
  if (!selectedClade || !trees[0]) return;
  const waypoints = trees[0].getLineageWaypoints(selectedClade);
  if (waypoints.length === 0) return;

  tourBanner.classList.remove('hidden');
  tourPauseBtn.textContent = 'Pause';

  cameraRig.startLineageTour(
    waypoints,
    (clade, idx, total) => {
      tourStepEl.textContent = `Step ${idx + 1} / ${total}`;
      tourCladeNameEl.textContent = clade.name || `Fork #${idx + 1}`;
      explorer.setSelected(clade);
    },
    (completed) => {
      tourBanner.classList.add('hidden');
      if (selectedClade) explorer.setSelected(selectedClade);
      if (completed) {
        showToast(`Arrived at ${selectedClade?.name || 'target clade'}`);
      }
    },
  );
}

function updateStats(): void {
  if (!currentRootClade) return;
  const leaves = countLeaves(currentRootClade);
  const depth = getMaxDepth(currentRootClade);
  statsBadge.textContent = `${leaves} species · depth ${depth}`;
}

function loadTreeFromText(content: string, filename = ''): void {
  currentRootClade = parseTreeText(content, filename);
  allNamedClades = collectClades(currentRootClade).filter((c) => c.name.length > 0);
  searchInput.value = '';
  searchResultsEl.classList.add('hidden');

  // Warn gently if dataset lacks branch lengths / confidences when those modes are active
  if (lengthMode === 'branchLength' && !hasBranchLengths(currentRootClade)) {
    showToast('This dataset has no branch lengths — using organic spacing');
  }
  if (colorMode === 'confidence' && !hasConfidences(currentRootClade)) {
    showToast('This dataset has no bootstrap confidence values');
  }

  clearMrca();
  explorer.setTree(currentRootClade);
  selectClade(null);
  rebuildPrimaryTree();

  const depth = Math.max(4, getMaxDepth(currentRootClade));
  cameraRig.frameTree(depth);

  // Restore shared clade from URL if present on initial load
  if (pendingInitialCladeName) {
    const match = allNamedClades.find(
      (c) => c.name.toLowerCase() === pendingInitialCladeName!.toLowerCase(),
    );
    pendingInitialCladeName = null;
    if (match) {
      selectClade(match);
      jumpToClade(match);
    }
  }
}

async function loadDatasetUrl(url: string): Promise<void> {
  currentDatasetUrl = url;
  statsBadge.textContent = 'Loading…';
  try {
    const res = await fetch(url);
    if (!res.ok) throw new Error(`HTTP ${res.status}`);
    const text = await res.text();
    loadTreeFromText(text, url);
    syncUrl();
  } catch (err) {
    console.error(err);
    statsBadge.textContent = 'Load failed';
    cladeNameEl.textContent = `Could not load ${url}`;
  }
}

// Drawer helpers
function openRightTab(tab: 'info' | 'controls'): void {
  rightDrawer.classList.remove('collapsed');
  toggleDrawerBtn.classList.add('active');
  const isInfo = tab === 'info';
  tabInfoBtn.classList.toggle('active', isInfo);
  tabControlsBtn.classList.toggle('active', !isInfo);
  tabInfoEl.classList.toggle('hidden', !isInfo);
  tabControlsEl.classList.toggle('hidden', isInfo);
}

// HUD Event Listeners
toggleExplorerBtn.addEventListener('click', () => {
  const collapsed = explorerDrawer.classList.toggle('collapsed');
  toggleExplorerBtn.classList.toggle('active', !collapsed);
});
closeExplorerBtn.addEventListener('click', () => {
  explorerDrawer.classList.add('collapsed');
  toggleExplorerBtn.classList.remove('active');
});

toggleDrawerBtn.addEventListener('click', () => {
  const collapsed = rightDrawer.classList.toggle('collapsed');
  toggleDrawerBtn.classList.toggle('active', !collapsed);
});
closeRightBtn.addEventListener('click', () => {
  rightDrawer.classList.add('collapsed');
  toggleDrawerBtn.classList.remove('active');
});
tabInfoBtn.addEventListener('click', () => openRightTab('info'));
tabControlsBtn.addEventListener('click', () => openRightTab('controls'));

modeOrbitBtn.addEventListener('click', () => cameraRig.setMode('orbit'));
modeFlyBtn.addEventListener('click', () => cameraRig.setMode('fly', true));

datasetSelect.addEventListener('change', () => {
  void loadDatasetUrl(datasetSelect.value);
});

async function handleUploadedFile(file: File): Promise<void> {
  try {
    const text = await file.text();
    currentDatasetUrl = file.name;
    loadTreeFromText(text, file.name);
    showToast(`Loaded ${file.name}`);
  } catch (err) {
    const msg = err instanceof Error ? err.message : 'Invalid tree file';
    cladeNameEl.textContent = msg;
    showToast(msg);
  }
}

treeUploadInput.addEventListener('change', () => {
  const file = treeUploadInput.files?.[0];
  if (file) void handleUploadedFile(file);
  treeUploadInput.value = '';
});

// Drag-and-drop support across the entire viewport
let dragDepth = 0;
window.addEventListener('dragenter', (e) => {
  if (!e.dataTransfer?.types.includes('Files')) return;
  e.preventDefault();
  dragDepth++;
  dropOverlayEl.classList.remove('hidden');
});
window.addEventListener('dragover', (e) => {
  if (!e.dataTransfer?.types.includes('Files')) return;
  e.preventDefault();
});
window.addEventListener('dragleave', () => {
  dragDepth = Math.max(0, dragDepth - 1);
  if (dragDepth === 0) dropOverlayEl.classList.add('hidden');
});
window.addEventListener('drop', (e) => {
  e.preventDefault();
  dragDepth = 0;
  dropOverlayEl.classList.add('hidden');
  const file = e.dataTransfer?.files?.[0];
  if (file) void handleUploadedFile(file);
});

regenBtn.addEventListener('click', () => {
  currentSeed = randomSeed();
  seedInput.value = String(currentSeed);
  rebuildPrimaryTree();
  syncUrl();
});

applySeedBtn.addEventListener('click', () => {
  const parsed = Number.parseInt(seedInput.value, 10);
  if (Number.isFinite(parsed) && parsed > 0) {
    currentSeed = parsed;
    rebuildPrimaryTree();
    syncUrl();
    showToast(`Applied seed #${currentSeed}`);
  }
});

shareBtn.addEventListener('click', () => {
  const shareUrl = syncUrl();
  if (navigator.clipboard?.writeText) {
    void navigator.clipboard
      .writeText(shareUrl)
      .then(() => showToast('Shareable link copied to clipboard!'))
      .catch(() => showToast('URL updated in address bar'));
  } else {
    showToast('URL updated in address bar');
  }
});

plantBtn.addEventListener('click', plantSubtree);

todSlider.addEventListener('input', () => {
  const h = Number.parseFloat(todSlider.value);
  environment.setTimeOfDay(h);
  todReadout.textContent = formatTimeOfDay(h);
  syncUrl();
});

lengthModeSelect.addEventListener('change', () => {
  lengthMode = lengthModeSelect.value as LengthMode;
  if (currentRootClade && lengthMode === 'branchLength' && !hasBranchLengths(currentRootClade)) {
    showToast('This dataset has no branch lengths — try Tree of Life or Primates');
  }
  rebuildPrimaryTree();
  syncUrl();
});

thicknessModeSelect.addEventListener('change', () => {
  thicknessMode = thicknessModeSelect.value as ThicknessMode;
  rebuildPrimaryTree();
  syncUrl();
});

colorModeSelect.addEventListener('change', () => {
  colorMode = colorModeSelect.value as ColorMode;
  confidenceLegend.classList.toggle('hidden', colorMode !== 'confidence');
  if (currentRootClade && colorMode === 'confidence' && !hasConfidences(currentRootClade)) {
    showToast('This dataset has no bootstrap values — try Tree of Life');
  }
  rebuildPrimaryTree();
  syncUrl();
});

labelModeSelect.addEventListener('change', () => {
  labelMode = labelModeSelect.value as LabelMode;
  syncUrl();
});

foliageToggle.addEventListener('change', () => {
  showFoliage = foliageToggle.checked;
  for (const t of trees) t.foliage.setVisible(showFoliage);
  syncUrl();
});

subtreeGlowToggle.addEventListener('change', () => {
  highlightSubtree = subtreeGlowToggle.checked;
  refreshHighlights();
});

walkLineageBtn.addEventListener('click', startWalkLineage);
jumpBtn.addEventListener('click', () => jumpToClade(selectedClade));
setABtn.addEventListener('click', () => {
  if (selectedClade) setMrcaClade('A', selectedClade);
});
setBBtn.addEventListener('click', () => {
  if (selectedClade) setMrcaClade('B', selectedClade);
});
mrcaClearBtn.addEventListener('click', clearMrca);
mrcaFlyBtn.addEventListener('click', frameMrca);

tourPauseBtn.addEventListener('click', () => {
  const paused = cameraRig.toggleTourPause();
  tourPauseBtn.textContent = paused ? 'Resume' : 'Pause';
});
tourStopBtn.addEventListener('click', () => cameraRig.stopLineageTour());

// Top-bar quick search
function renderSearchResults(query: string): void {
  const q = query.trim().toLowerCase();
  searchResultsEl.innerHTML = '';
  if (!q) {
    searchResultsEl.classList.add('hidden');
    return;
  }

  const matches = allNamedClades
    .filter((c) => c.name.toLowerCase().includes(q))
    .slice(0, 25);

  if (matches.length === 0) {
    searchResultsEl.classList.add('hidden');
    return;
  }

  for (const clade of matches) {
    const li = document.createElement('li');
    const nameSpan = document.createElement('span');
    nameSpan.textContent = clade.name;
    li.appendChild(nameSpan);

    if (clade.children.length === 0) {
      const tag = document.createElement('span');
      tag.className = 'leaf-tag';
      tag.textContent = 'species';
      li.appendChild(tag);
    }

    li.addEventListener('click', () => {
      selectClade(clade);
      jumpToClade(clade);
      searchResultsEl.classList.add('hidden');
    });
    searchResultsEl.appendChild(li);
  }

  searchResultsEl.classList.remove('hidden');
}

searchInput.addEventListener('input', () => renderSearchResults(searchInput.value));
searchInput.addEventListener('focus', () => renderSearchResults(searchInput.value));
document.addEventListener('click', (e) => {
  if (e.target instanceof Node && !searchInput.parentElement?.contains(e.target)) {
    searchResultsEl.classList.add('hidden');
  }
});

window.addEventListener('resize', () => {
  camera.aspect = window.innerWidth / window.innerHeight;
  camera.updateProjectionMatrix();
  renderer.setSize(window.innerWidth, window.innerHeight);
});

const topBarEl = document.querySelector('.top-bar');
if (topBarEl && typeof ResizeObserver !== 'undefined') {
  const updateTopBarHeight = () => {
    const h = Math.ceil(topBarEl.getBoundingClientRect().height);
    document.documentElement.style.setProperty('--top-bar-height', `${h}px`);
  };
  updateTopBarHeight();
  new ResizeObserver(updateTopBarHeight).observe(topBarEl);
}

// Animation Loop
const clock = new THREE.Clock();

function animate(): void {
  requestAnimationFrame(animate);
  const dt = Math.min(clock.getDelta(), 0.1);
  const elapsed = clock.elapsedTime;

  cameraRig.update(dt);
  environment.update(elapsed);

  const priorityIds = new Set<number>();
  if (selectedClade) priorityIds.add(selectedClade.id);
  if (hoveredClade) priorityIds.add(hoveredClade.id);
  if (mrcaA) priorityIds.add(mrcaA.id);
  if (mrcaB) priorityIds.add(mrcaB.id);
  if (activeMrca) priorityIds.add(activeMrca.mrca.id);

  const occupiedLabelBoxes: ScreenBox[] = [];
  const viewW = window.innerWidth;
  const viewH = window.innerHeight;

  for (const t of trees) {
    t.foliage.updateWind(elapsed);
    t.updateLabelLod(camera, viewW, viewH, labelMode, priorityIds, occupiedLabelBoxes);
  }

  if (mrcaBeaconGroup.visible) {
    const pulse = 1 + Math.sin(elapsed * 4.0) * 0.16;
    beaconCore.scale.setScalar(pulse);
    beaconRing.rotation.z = elapsed * 1.4;
    beaconRing.rotation.x = Math.PI / 2 + Math.sin(elapsed * 2.0) * 0.35;
  }

  renderer.render(scene, camera);
}

void loadDatasetUrl(currentDatasetUrl);
animate();
