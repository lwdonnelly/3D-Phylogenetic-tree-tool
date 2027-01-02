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
  normalizeTreeUrl,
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
import {
  cladeToFractalData,
  FractalMrcaResult,
  FractalTreeData,
  RawFractalDataset,
} from './fractalData';
import { FractalStatus, FractalTreeEngine } from './fractalEngine';
import {
  formatReticulationKindLabel,
  PhylogenomicSelection,
  ReticulationFilter,
} from './phylogenomics';
import { getDatasetSources, getEventReadingLinks } from './sources';
import { formatMa, getGeologicalPeriod } from './geology';
import { estimateFractalCousinship } from './cousinship';
import { Tree2DView } from './tree2d';
import {
  ICONIC_ALL_LIFE_SPECIES,
  OpenTreeSearchMatch,
  OpenTreeStreamingClient,
} from './openTreeApi';
import { AntController, ForkOption, GhostAntRunner } from './antController';
import { DragonflyAvatar } from './dragonflyAvatar';
import { getCommonNameForScientific, matchCommonNameQuery } from './commonNames';
import {
  AntQuestGame,
  clampDailyDateKey,
  DAILY_EPOCH_DATE_KEY,
  decodeGhostRun,
  encodeGhostRun,
  fetchGhostRunRemote,
  fetchGlobalLeaderboard,
  formatTimer,
  getDailyDateKey,
  getDailyPuzzleNumber,
  getDailyStreak,
  getSavedPlayerName,
  GhostRunPayload,
  isDailyCompleted,
  LeaderboardEntry,
  loadLeaderboard,
  QuestDifficulty,
  QuestPlayMode,
  QuestProgress,
  recordDailyCompletion,
  saveGhostRunRemote,
  setSavedPlayerName,
  shiftDailyDateKey,
  submitGlobalLeaderboardEntry,
} from './antGame';
import { MetazooaGuessGame } from './metazooaGame';
import {
  buildPrunedFractalDataset,
  PRUNED_PRESETS_BIO,
  PRUNED_PRESETS_ETYM,
} from './prunedTree';
import { ExportBranchSpec, exportTreeModel } from './treeExport';
import { CameraMode, CameraRig } from './controls';
import { EnvironmentController, getTerrainCollarHeight } from './environment';
import { randomSeed, readUrlState, writeUrlState } from './rng';
import { fetchWikiSummary, WikiContext, WikiSummary } from './wiki';
import { CladeExplorer } from './explorer';

// DOM Elements
const canvas = document.getElementById('scene') as HTMLCanvasElement;
const canvas2d = document.getElementById('scene-2d') as HTMLCanvasElement;
const crosshairEl = document.getElementById('crosshair') as HTMLDivElement;
const hoverTooltipEl = document.getElementById('hover-tooltip') as HTMLDivElement;
const dropOverlayEl = document.getElementById('drop-overlay') as HTMLDivElement;
const toastEl = document.getElementById('toast') as HTMLDivElement;
const flyHintEl = document.getElementById('fly-hint') as HTMLDivElement;
const antHintEl = document.getElementById('ant-hint') as HTMLDivElement;
const antAvatarBadgeEl = document.getElementById('ant-avatar-badge') as HTMLDivElement;
const antAvatarEmojiEl = document.getElementById('ant-avatar-emoji') as HTMLSpanElement;
const antAvatarTextEl = document.getElementById('ant-avatar-text') as HTMLSpanElement;
let antAvatarPulseTimer: number | null = null;
const antForkBarEl = document.getElementById('ant-fork-bar') as HTMLDivElement;
const antForkOptionsEl = document.getElementById('ant-fork-options') as HTMLDivElement;
const statsBadge = document.getElementById('stats-badge') as HTMLSpanElement;
const streamBadgeEl = document.getElementById('stream-badge') as HTMLSpanElement;

const fractalBarEl = document.getElementById('fractal-bar') as HTMLDivElement;
const fractalZoomBadge = document.getElementById('fractal-zoom-badge') as HTMLSpanElement;
const geoEraBadge = document.getElementById('geo-era-badge') as HTMLSpanElement;
const geoEraDot = document.getElementById('geo-era-dot') as HTMLElement;
const geoEraText = document.getElementById('geo-era-text') as HTMLSpanElement;
const fractalLiveBadge = document.getElementById('fractal-live-badge') as HTMLSpanElement;
const depth3dDecBtn = document.getElementById('depth3d-dec-btn') as HTMLButtonElement;
const depth3dValEl = document.getElementById('depth3d-val') as HTMLSpanElement;
const depth3dIncBtn = document.getElementById('depth3d-inc-btn') as HTMLButtonElement;
const fractalBreadcrumbsEl = document.getElementById('fractal-breadcrumbs') as HTMLElement;
const fractalResetBtn = document.getElementById('fractal-reset-btn') as HTMLButtonElement;

const view3dBtn = document.getElementById('view-3d-btn') as HTMLButtonElement;
const view2dBtn = document.getElementById('view-2d-btn') as HTMLButtonElement;
const view2dBarEl = document.getElementById('view2d-bar') as HTMLDivElement;
const layoutPhyloBtn = document.getElementById('layout-phylo-btn') as HTMLButtonElement;
const layoutRadialBtn = document.getElementById('layout-radial-btn') as HTMLButtonElement;
const depth2dGroupEl = document.getElementById('depth2d-group') as HTMLDivElement;
const depth2dDecBtn = document.getElementById('depth2d-dec-btn') as HTMLButtonElement;
const depth2dValEl = document.getElementById('depth2d-val') as HTMLSpanElement;
const depth2dIncBtn = document.getElementById('depth2d-inc-btn') as HTMLButtonElement;
const view2dFitBtn = document.getElementById('view2d-fit-btn') as HTMLButtonElement;
const view2dBreadcrumbsEl = document.getElementById('view2d-breadcrumbs') as HTMLElement;
const view2dRootBtn = document.getElementById('view2d-root-btn') as HTMLButtonElement;

const datasetSelect = document.getElementById('dataset-select') as HTMLSelectElement;
const openImportBtn = document.getElementById('open-import-btn') as HTMLButtonElement;
const treeUploadInput = document.getElementById('tree-upload') as HTMLInputElement;
const modeOrbitBtn = document.getElementById('mode-orbit-btn') as HTMLButtonElement;
const modeFlyBtn = document.getElementById('mode-fly-btn') as HTMLButtonElement;
const modeAntBtn = document.getElementById('mode-ant-btn') as HTMLButtonElement;
const startQuestBtn = document.getElementById('start-quest-btn') as HTMLButtonElement;
const openPrunerBtn = document.getElementById('open-pruner-btn') as HTMLButtonElement;
const restoreFullTreeBtn = document.getElementById('restore-full-tree-btn') as HTMLButtonElement;
const openExportBtn = document.getElementById('open-export-btn') as HTMLButtonElement;

const timeTravelToggleBtn = document.getElementById('time-travel-toggle-btn') as HTMLButtonElement;
const timeTravelBarEl = document.getElementById('time-travel-bar') as HTMLDivElement;
const timePlayBtn = document.getElementById('time-play-btn') as HTMLButtonElement;
const timeSliderEl = document.getElementById('time-slider') as HTMLInputElement;
const timeEraLabelEl = document.getElementById('time-era-label') as HTMLElement;
const timeVisibleCountEl = document.getElementById('time-visible-count') as HTMLSpanElement;
const timeCloseBtn = document.getElementById('time-close-btn') as HTMLButtonElement;

const questCardEl = document.getElementById('quest-card') as HTMLElement;
const questKickerEl = document.getElementById('quest-kicker') as HTMLSpanElement;
const questStreakEl = document.getElementById('quest-streak') as HTMLSpanElement;
const questDiffSelect = document.getElementById('quest-difficulty') as HTMLSelectElement;
const questCloseBtn = document.getElementById('quest-close-btn') as HTMLButtonElement;
const questModeAntBtn = document.getElementById('quest-mode-ant') as HTMLButtonElement;
const questModeGuessBtn = document.getElementById('quest-mode-guess') as HTMLButtonElement;
const questDailyNavEl = document.getElementById('quest-daily-nav') as HTMLDivElement;
const dailyPrevBtn = document.getElementById('daily-prev-btn') as HTMLButtonElement;
const dailyDateInput = document.getElementById('daily-date-input') as HTMLInputElement;
const dailyNextBtn = document.getElementById('daily-next-btn') as HTMLButtonElement;
const dailyStatusPillEl = document.getElementById('daily-status-pill') as HTMLSpanElement;
const dailyTodayBtn = document.getElementById('daily-today-btn') as HTMLButtonElement;
let selectedDailyDateKey = getDailyDateKey();
const questGhostBannerEl = document.getElementById('quest-ghost-banner') as HTMLDivElement;
const questGhostNameEl = document.getElementById('quest-ghost-name') as HTMLElement;
const questGhostTimeEl = document.getElementById('quest-ghost-time') as HTMLSpanElement;
const questTargetRowEl = document.getElementById('quest-target-row') as HTMLDivElement;
const questThumbEl = document.getElementById('quest-thumb') as HTMLImageElement;
const questCommonNameEl = document.getElementById('quest-common-name') as HTMLDivElement;
const questSciNameEl = document.getElementById('quest-sci-name') as HTMLDivElement;
const questDescEl = document.getElementById('quest-desc') as HTMLDivElement;
const questAntSectionEl = document.getElementById('quest-ant-section') as HTMLDivElement;
const questTrailToggle = document.getElementById('quest-trail-toggle') as HTMLInputElement;
const questTrailPill = document.getElementById('quest-trail-pill') as HTMLDivElement;
const questGuessSectionEl = document.getElementById('quest-guess-section') as HTMLDivElement;
const guessBestPillEl = document.getElementById('guess-best-pill') as HTMLDivElement;
const guessFlyBtn = document.getElementById('guess-fly-btn') as HTMLButtonElement;
const guessFocusMrcaBtn = document.getElementById('guess-focus-mrca-btn') as HTMLButtonElement;
const guessSelectedBtn = document.getElementById('guess-selected-btn') as HTMLButtonElement;
const guessInputEl = document.getElementById('guess-input') as HTMLInputElement;
const guessResultsEl = document.getElementById('guess-results') as HTMLUListElement;
const guessHistoryEl = document.getElementById('guess-history') as HTMLDivElement;
const questEmojiStripEl = document.getElementById('quest-emoji-strip') as HTMLDivElement;
const questTimerEl = document.getElementById('quest-timer') as HTMLElement;
const questWrongLabelEl = document.getElementById('quest-wrong-label') as HTMLSpanElement;
const questWrongEl = document.getElementById('quest-wrong') as HTMLElement;
const questHintsEl = document.getElementById('quest-hints') as HTMLElement;
const questHintBtn = document.getElementById('quest-hint-btn') as HTMLButtonElement;
const questNewBtn = document.getElementById('quest-new-btn') as HTMLButtonElement;
const questBaseBtn = document.getElementById('quest-base-btn') as HTMLButtonElement;

const questVictoryEl = document.getElementById('quest-victory') as HTMLDivElement;
const victoryKickerEl = document.getElementById('victory-kicker') as HTMLDivElement;
const victoryThumbEl = document.getElementById('victory-thumb') as HTMLImageElement;
const victoryTitleEl = document.getElementById('victory-title') as HTMLHeadingElement;
const victorySciEl = document.getElementById('victory-sci') as HTMLDivElement;
const victoryEmojiGridEl = document.getElementById('victory-emoji-grid') as HTMLDivElement;
const victoryGhostCompareEl = document.getElementById('victory-ghost-compare') as HTMLDivElement;
const victoryStatsEl = document.getElementById('victory-stats') as HTMLDivElement;
const victoryShareBtn = document.getElementById('victory-share-btn') as HTMLButtonElement;
const victoryGhostBtn = document.getElementById('victory-ghost-btn') as HTMLButtonElement;
const victoryLbTitleEl = document.getElementById('victory-lb-title') as HTMLSpanElement;
const victoryLbGlobalBtn = document.getElementById('victory-lb-global') as HTMLButtonElement;
const victoryLbLocalBtn = document.getElementById('victory-lb-local') as HTMLButtonElement;
const victoryPlayerInput = document.getElementById('victory-player-input') as HTMLInputElement;
const victorySaveScoreBtn = document.getElementById('victory-save-score-btn') as HTMLButtonElement;
const victoryLeaderboardEl = document.getElementById('victory-leaderboard') as HTMLDivElement;
const victoryPrevDayBtn = document.getElementById('victory-prev-day-btn') as HTMLButtonElement;
const victoryNextBtn = document.getElementById('victory-next-btn') as HTMLButtonElement;
const victoryKeepBtn = document.getElementById('victory-keep-btn') as HTMLButtonElement;

const prunerModalEl = document.getElementById('pruner-modal') as HTMLDivElement;
const prunerCloseBtn = document.getElementById('pruner-close-btn') as HTMLButtonElement;
const prunerPresetsEl = document.getElementById('pruner-presets') as HTMLDivElement;
const prunerSearchEl = document.getElementById('pruner-search') as HTMLInputElement;
const prunerResultsEl = document.getElementById('pruner-results') as HTMLUListElement;
const prunerChipsEl = document.getElementById('pruner-chips') as HTMLDivElement;
const prunerClearBtn = document.getElementById('pruner-clear-btn') as HTMLButtonElement;
const prunerBuildBtn = document.getElementById('pruner-build-btn') as HTMLButtonElement;

const exportModalEl = document.getElementById('export-modal') as HTMLDivElement;
const exportCloseBtn = document.getElementById('export-close-btn') as HTMLButtonElement;
const exportHeightSlider = document.getElementById('export-height-slider') as HTMLInputElement;
const exportHeightValEl = document.getElementById('export-height-val') as HTMLSpanElement;
const exportMinDiamSlider = document.getElementById('export-min-diam-slider') as HTMLInputElement;
const exportMinDiamValEl = document.getElementById('export-min-diam-val') as HTMLSpanElement;
const exportBaseToggle = document.getElementById('export-base-toggle') as HTMLInputElement;
const exportBudsToggle = document.getElementById('export-buds-toggle') as HTMLInputElement;
const exportStlBtn = document.getElementById('export-stl-btn') as HTMLButtonElement;
const exportGlbBtn = document.getElementById('export-glb-btn') as HTMLButtonElement;
const importModalEl = document.getElementById('import-modal') as HTMLDivElement;
const importCloseBtn = document.getElementById('import-close-btn') as HTMLButtonElement;
const importUrlInput = document.getElementById('import-url-input') as HTMLInputElement;
const importTitleInput = document.getElementById('import-title-input') as HTMLInputElement;
const importUrlBtn = document.getElementById('import-url-btn') as HTMLButtonElement;
const importSamplePrimatesBtn = document.getElementById('import-sample-primates') as HTMLButtonElement;
const importSampleIqtreeBtn = document.getElementById('import-sample-iqtree') as HTMLButtonElement;
const importTextInput = document.getElementById('import-text-input') as HTMLTextAreaElement;
const importFileBtn = document.getElementById('import-file-btn') as HTMLButtonElement;
const importTextBtn = document.getElementById('import-text-btn') as HTMLButtonElement;
const importStatusEl = document.getElementById('import-status') as HTMLDivElement;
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
const tabSourcesBtn = document.getElementById('tab-sources-btn') as HTMLButtonElement;
const tabInfoEl = document.getElementById('tab-info') as HTMLDivElement;
const tabControlsEl = document.getElementById('tab-controls') as HTMLDivElement;
const tabSourcesEl = document.getElementById('tab-sources') as HTMLDivElement;
const guideModeBadgeEl = document.getElementById('guide-mode-badge') as HTMLSpanElement;
const guidePhylogenomicBlockEl = document.getElementById('guide-phylogenomic-block') as HTMLDivElement;
const sourcesCountBadgeEl = document.getElementById('sources-count-badge') as HTMLSpanElement;
const sourcesDatasetTitleEl = document.getElementById('sources-dataset-title') as HTMLDivElement;
const sourcesOverviewEl = document.getElementById('sources-overview') as HTMLParagraphElement;
const sourcesListEl = document.getElementById('sources-list') as HTMLDivElement;
const phyloOpenSourcesBtn = document.getElementById('phylo-open-sources-btn') as HTMLButtonElement;

// Mobile sheets, compact controls & Ant Touch Gamepad
const mobileSheetBackdropEl = document.getElementById('mobile-sheet-backdrop') as HTMLDivElement;
const mobileToolsBtn = document.getElementById('mobile-tools-btn') as HTMLButtonElement;
const mobilePanelBtn = document.getElementById('mobile-panel-btn') as HTMLButtonElement;
const mobileToolsSheetEl = document.getElementById('mobile-tools-sheet') as HTMLElement;
const closeMobileToolsBtn = document.getElementById('close-mobile-tools-btn') as HTMLButtonElement;
const mobileToolsStatsEl = document.getElementById('mobile-tools-stats') as HTMLDivElement;
const mView3dBtn = document.getElementById('m-view-3d-btn') as HTMLButtonElement;
const mView2dBtn = document.getElementById('m-view-2d-btn') as HTMLButtonElement;
const mModeOrbitBtn = document.getElementById('m-mode-orbit-btn') as HTMLButtonElement;
const mModeFlyBtn = document.getElementById('m-mode-fly-btn') as HTMLButtonElement;
const mModeAntBtn = document.getElementById('m-mode-ant-btn') as HTMLButtonElement;
const mTimeTravelBtn = document.getElementById('m-time-travel-btn') as HTMLButtonElement;
const mPrunerBtn = document.getElementById('m-pruner-btn') as HTMLButtonElement;
const mExportBtn = document.getElementById('m-export-btn') as HTMLButtonElement;
const mImportBtn = document.getElementById('m-import-btn') as HTMLButtonElement;
const mRegenBtn = document.getElementById('m-regen-btn') as HTMLButtonElement;
const mShareBtn = document.getElementById('m-share-btn') as HTMLButtonElement;
const questCollapseBtn = document.getElementById('quest-collapse-btn') as HTMLButtonElement;
const mobileInfoBtn = document.getElementById('mobile-info-btn') as HTMLButtonElement;
const mobileFlyControlsEl = document.getElementById('mobile-fly-controls') as HTMLDivElement;
const flyPadUpBtn = document.getElementById('fly-pad-up') as HTMLButtonElement;
const flyPadDownBtn = document.getElementById('fly-pad-down') as HTMLButtonElement;
const flyPadLeftBtn = document.getElementById('fly-pad-left') as HTMLButtonElement;
const flyPadRightBtn = document.getElementById('fly-pad-right') as HTMLButtonElement;
const flyPadAscendBtn = document.getElementById('fly-pad-ascend') as HTMLButtonElement;
const flyPadDescendBtn = document.getElementById('fly-pad-descend') as HTMLButtonElement;
const mobileAntControlsEl = document.getElementById('mobile-ant-controls') as HTMLDivElement;
const antPadUpBtn = document.getElementById('ant-pad-up') as HTMLButtonElement;
const antPadDownBtn = document.getElementById('ant-pad-down') as HTMLButtonElement;
const antPadLeftBtn = document.getElementById('ant-pad-left') as HTMLButtonElement;
const antPadRightBtn = document.getElementById('ant-pad-right') as HTMLButtonElement;
const antPadSprintBtn = document.getElementById('ant-pad-sprint') as HTMLButtonElement;
const antPadBaseBtn = document.getElementById('ant-pad-base') as HTMLButtonElement;

function isMobileViewport(): boolean {
  return window.innerWidth <= 820;
}

function isTouchDevice(): boolean {
  return window.matchMedia('(pointer: coarse)').matches || navigator.maxTouchPoints > 0;
}

function syncMobileBackdrop(): void {
  if (!isMobileViewport()) {
    mobileSheetBackdropEl.classList.add('hidden');
    return;
  }
  const anyOpen =
    !explorerDrawer.classList.contains('collapsed') ||
    !rightDrawer.classList.contains('collapsed') ||
    !mobileToolsSheetEl.classList.contains('collapsed');
  mobileSheetBackdropEl.classList.toggle('hidden', !anyOpen);
}

function closeAllMobileSheets(except?: 'explorer' | 'right' | 'tools'): void {
  if (except !== 'explorer') {
    explorerDrawer.classList.add('collapsed');
    toggleExplorerBtn.classList.remove('active');
  }
  if (except !== 'right') {
    rightDrawer.classList.add('collapsed');
    toggleDrawerBtn.classList.remove('active');
    mobilePanelBtn.classList.remove('active');
  }
  if (except !== 'tools') {
    mobileToolsSheetEl.classList.add('collapsed');
    mobileToolsBtn.classList.remove('active');
  }
  syncMobileBackdrop();
}

// Start with Info/Settings drawer collapsed on narrow mobile screens so the 3D tree is unobstructed!
if (isMobileViewport()) {
  rightDrawer.classList.add('collapsed');
  toggleDrawerBtn.classList.remove('active');
}

const wikiCardEl = document.getElementById('wiki-card') as HTMLDivElement;
const wikiSourcePillEl = document.getElementById('wiki-source-pill') as HTMLDivElement;
const wikiSourceTextEl = document.getElementById('wiki-source-text') as HTMLSpanElement;
const wikiSourceBackBtn = document.getElementById('wiki-source-back-btn') as HTMLButtonElement;
const dinoHypothesisSectionEl = document.getElementById('dino-hypothesis-section') as HTMLElement;
const dinoHypBadgeEl = document.getElementById('dino-hyp-badge') as HTMLSpanElement;
const dinoHypClassicBtn = document.getElementById('dino-hyp-classic-btn') as HTMLButtonElement;
const dinoHypOrnithBtn = document.getElementById('dino-hyp-ornith-btn') as HTMLButtonElement;
const dinoCardClassicEl = document.getElementById('dino-card-classic') as HTMLDivElement;
const dinoCardOrnithEl = document.getElementById('dino-card-ornith') as HTMLDivElement;
const dinoHypActiveSummaryEl = document.getElementById('dino-hyp-active-summary') as HTMLParagraphElement;

const phylogenomicsSectionEl = document.getElementById('phylogenomics-section') as HTMLElement;
const phyloGenomicsBadgeEl = document.getElementById('phylo-genomics-badge') as HTMLSpanElement;
const phyloToggleMossBtn = document.getElementById('phylo-toggle-moss') as HTMLButtonElement;
const phyloToggleReticsBtn = document.getElementById('phylo-toggle-retics') as HTMLButtonElement;
const phyloToggleWgdBtn = document.getElementById('phylo-toggle-wgd') as HTMLButtonElement;
const phyloToggleGhostsBtn = document.getElementById('phylo-toggle-ghosts') as HTMLButtonElement;
const phyloFilterBtns = Array.from(
  document.querySelectorAll<HTMLButtonElement>('.phylo-filter-seg [data-retic-filter]'),
);
const phyloEventSpotlightEl = document.getElementById('phylo-event-spotlight') as HTMLDivElement;
const phyloStoryChipsEl = document.getElementById('phylo-story-chips') as HTMLDivElement;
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
const mossLegend = document.getElementById('moss-legend') as HTMLDivElement;
const labelModeSelect = document.getElementById('label-mode') as HTMLSelectElement;
const qualityModeSelect = document.getElementById('quality-mode') as HTMLSelectElement;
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
const diveBtn = document.getElementById('dive-btn') as HTMLButtonElement;
const walkLineageBtn = document.getElementById('walk-lineage-btn') as HTMLButtonElement;
const jumpBtn = document.getElementById('jump-btn') as HTMLButtonElement;
const setABtn = document.getElementById('set-a-btn') as HTMLButtonElement;
const setBBtn = document.getElementById('set-b-btn') as HTMLButtonElement;

// Scene & Renderer
const scene = new THREE.Scene();
const camera = new THREE.PerspectiveCamera(62, window.innerWidth / window.innerHeight, 0.2, 8500);
const renderer = new THREE.WebGLRenderer({
  canvas,
  antialias: true,
  stencil: false,
  powerPreference: 'high-performance',
});
renderer.setSize(window.innerWidth, window.innerHeight);
renderer.shadowMap.enabled = true;
renderer.shadowMap.autoUpdate = false;
renderer.shadowMap.type = THREE.PCFSoftShadowMap;
renderer.toneMapping = THREE.ACESFilmicToneMapping;
renderer.toneMappingExposure = 1.08;

let shadowMapDirty = true;
function markShadowsDirty(): void {
  shadowMapDirty = true;
}

// Environment (Sky dome, Poly Haven 1K PBR meadow terrain & boulders, HDRI IBL, drifting particles)
const environment = new EnvironmentController(scene, renderer);

// Seamless PBR Bark & Highlight Materials
const textureLoader = new THREE.TextureLoader();
const hwMaxAniso = Math.min(8, renderer.capabilities.getMaxAnisotropy());

function loadTiledTexture(url: string, isColor: boolean): THREE.Texture {
  const tex = textureLoader.load(url);
  tex.wrapS = THREE.RepeatWrapping;
  tex.wrapT = THREE.RepeatWrapping;
  tex.anisotropy = hwMaxAniso;
  if (isColor) tex.colorSpace = THREE.SRGBColorSpace;
  return tex;
}

const barkAlbedo = loadTiledTexture('/textures/bark_albedo.jpg', true);
const barkNormal = loadTiledTexture('/textures/bark_normal.jpg', false);
const barkRoughness = loadTiledTexture('/textures/bark_roughness.jpg', false);

type QualitySetting = 'auto' | 'high' | 'balanced' | 'performance';
type ResolvedQuality = 'high' | 'balanced' | 'performance';

const QUALITY_STORAGE_KEY = 'phylotree-quality-mode';

function detectInitialQuality(): ResolvedQuality {
  try {
    const gl = renderer.getContext();
    const dbg = gl.getExtension('WEBGL_debug_renderer_info');
    const rendererStr = dbg
      ? String(gl.getParameter(dbg.UNMASKED_RENDERER_WEBGL) ?? '')
      : String(gl.getParameter(gl.RENDERER) ?? '');

    // Software renderers & older integrated GPUs (e.g., Intel HD 4000/530/630, UHD 620/630)
    if (
      /llvmpipe|swiftshader|software|microsoft basic|gma|mesa dri intel|intel.*hd graphics|intel.*uhd graphics 6\d\d/i.test(
        rendererStr,
      )
    ) {
      return 'performance';
    }
    // Modern integrated GPUs & mobile GPUs
    if (/intel|iris|radeon\(tm\) graphics|vega|mali|adreno|apple gpu/i.test(rendererStr)) {
      return 'balanced';
    }
  } catch {
    // Ignore WebGL debug info restrictions
  }

  const cores = navigator.hardwareConcurrency ?? 4;
  if (cores <= 4) return 'balanced';
  return 'high';
}

function loadSavedQualitySetting(): QualitySetting {
  try {
    const raw = window.localStorage.getItem(QUALITY_STORAGE_KEY);
    if (raw === 'auto' || raw === 'high' || raw === 'balanced' || raw === 'performance') {
      return raw;
    }
  } catch {
    // Ignore storage errors
  }
  return 'auto';
}

let qualitySetting: QualitySetting = loadSavedQualitySetting();
let resolvedQuality: ResolvedQuality =
  qualitySetting === 'auto' ? detectInitialQuality() : qualitySetting;

function computeSmartPixelRatio(tier: ResolvedQuality): number {
  const dpr = window.devicePixelRatio || 1;
  const cssPixels = Math.max(1, window.innerWidth * window.innerHeight);
  const maxDpr = tier === 'high' ? 2 : tier === 'balanced' ? 1.25 : 1.0;
  const maxBackingPixels =
    tier === 'high' ? 3_000_000 : tier === 'balanced' ? 2_100_000 : 1_450_000;
  const pixelBudgetDpr = Math.sqrt(maxBackingPixels / cssPixels);
  return Math.max(0.65, Math.min(dpr, maxDpr, pixelBudgetDpr));
}

function getFractalPerfProfile(tier: ResolvedQuality): {
  maxLodBranches: number;
  foliageCastShadow: boolean;
} {
  return {
    maxLodBranches: tier === 'performance' ? 55 : tier === 'balanced' ? 85 : 120,
    foliageCastShadow: false,
  };
}

function applyResolvedQuality(tier: ResolvedQuality): void {
  resolvedQuality = tier;

  // 1. Resolution scaling (protects 4K living-room TVs & high-DPI iGPUs from fillrate bottlenecks)
  renderer.setPixelRatio(computeSmartPixelRatio(tier));
  renderer.setSize(window.innerWidth, window.innerHeight);

  // 2. Shadow map tier & shader recompilation only when toggling shadow usage
  const wantShadows = tier !== 'performance';
  const shadowSize = tier === 'high' ? 2048 : 1024;
  const prevShadows = renderer.shadowMap.enabled;
  renderer.shadowMap.enabled = wantShadows;
  renderer.shadowMap.type = tier === 'high' ? THREE.PCFSoftShadowMap : THREE.PCFShadowMap;

  environment.setQuality({
    castShadow: wantShadows,
    shadowMapSize: shadowSize,
    particleRatio: tier === 'high' ? 1.0 : tier === 'balanced' ? 0.6 : 0.35,
  });

  // 3. Texture anisotropy
  const targetAniso = tier === 'high' ? hwMaxAniso : tier === 'balanced' ? Math.min(4, hwMaxAniso) : 1;
  for (const tex of [barkAlbedo, barkNormal, barkRoughness]) {
    if (tex.anisotropy !== targetAniso) {
      tex.anisotropy = targetAniso;
      tex.needsUpdate = true;
    }
  }

  // 4. Lighter CSS HUD compositor (removes expensive backdrop-filter blur over WebGL on iGPUs)
  document.body.classList.toggle('perf-low', tier === 'performance');
  document.body.classList.toggle('perf-balanced', tier === 'balanced');

  // 5. Fractal engine LOD profile
  fractalEngine?.setPerformanceProfile(getFractalPerfProfile(tier));

  if (prevShadows !== wantShadows) {
    scene.traverse((obj) => {
      if (obj instanceof THREE.Mesh) {
        const mats = Array.isArray(obj.material) ? obj.material : [obj.material];
        for (const m of mats) m.needsUpdate = true;
      }
    });
  }

  if (wantShadows) {
    markShadowsDirty();
  }
}

function makeBarkHighlightMaterial(
  colorHex: number,
  emissiveHex: number,
  emissiveIntensity: number,
): THREE.MeshStandardMaterial {
  return new THREE.MeshStandardMaterial({
    map: barkAlbedo,
    normalMap: barkNormal,
    normalScale: new THREE.Vector2(1.25, 1.25),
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
  envMapIntensity: 0.45,
});

const selectedMat = makeBarkHighlightMaterial(0xffe082, 0xf59e0b, 0.50);
const lineageMat = makeBarkHighlightMaterial(0xfde68a, 0xb45309, 0.13);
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

// Pulsing Golden 3D Quest Finish-Line Beacon (appears when ant approaches target species)
const questBeaconGroup = new THREE.Group();
questBeaconGroup.visible = false;
const questBeaconCore = new THREE.Mesh(
  new THREE.OctahedronGeometry(1.15, 0),
  new THREE.MeshBasicMaterial({ color: 0xfde047, transparent: true, opacity: 0.92 }),
);
const questBeaconRing = new THREE.Mesh(
  new THREE.TorusGeometry(2.1, 0.18, 12, 36),
  new THREE.MeshBasicMaterial({ color: 0x34d399, transparent: true, opacity: 0.88 }),
);
questBeaconRing.rotation.x = Math.PI / 2;
questBeaconGroup.add(questBeaconCore, questBeaconRing);
scene.add(questBeaconGroup);

// Refined, unobtrusive 3D Best-MRCA Marker + Compact Floating Tag (for PhyloGuessr)
const bestMrcaBeaconGroup = new THREE.Group();
bestMrcaBeaconGroup.visible = false;
const bestMrcaCore = new THREE.Mesh(
  new THREE.SphereGeometry(0.42, 16, 12),
  new THREE.MeshBasicMaterial({ color: 0xfef08a, transparent: true, opacity: 0.85 }),
);
const bestMrcaRingInner = new THREE.Mesh(
  new THREE.TorusGeometry(1.18, 0.075, 10, 40),
  new THREE.MeshBasicMaterial({ color: 0x34d399, transparent: true, opacity: 0.8 }),
);
bestMrcaBeaconGroup.add(bestMrcaCore, bestMrcaRingInner);
scene.add(bestMrcaBeaconGroup);

let bestMrcaLabelSprite: THREE.Sprite | null = null;
let bestMrcaLabelText = '';
let bestMrcaLabelAspect = 4.0;

function updateBestMrcaLabelTexture(text: string): void {
  if (text === bestMrcaLabelText && bestMrcaLabelSprite) return;
  bestMrcaLabelText = text;
  if (bestMrcaLabelSprite) {
    scene.remove(bestMrcaLabelSprite);
    const mat = bestMrcaLabelSprite.material as THREE.SpriteMaterial;
    mat.map?.dispose();
    mat.dispose();
    bestMrcaLabelSprite = null;
  }
  if (!text) return;

  const c = document.createElement('canvas');
  const ctx = c.getContext('2d')!;
  const label = `🎯 Best MRCA · ${text}`;
  const font = '600 26px system-ui, -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif';
  ctx.font = font;
  const textW = Math.ceil(ctx.measureText(label).width);
  const padX = 20;
  const pillH = 44;
  const arrowH = 9;
  c.width = Math.max(170, textW + padX * 2);
  c.height = pillH + arrowH + 4;

  ctx.font = font;
  ctx.textAlign = 'center';
  ctx.textBaseline = 'middle';

  const w = c.width;
  const r = 14;
  ctx.fillStyle = 'rgba(10, 18, 28, 0.88)';
  ctx.beginPath();
  ctx.roundRect(2, 2, w - 4, pillH - 4, r);
  ctx.fill();
  ctx.strokeStyle = 'rgba(52, 211, 153, 0.78)';
  ctx.lineWidth = 2.5;
  ctx.stroke();

  // Subtle downward pointer
  ctx.fillStyle = 'rgba(52, 211, 153, 0.78)';
  ctx.beginPath();
  ctx.moveTo(w / 2 - 7, pillH - 2);
  ctx.lineTo(w / 2 + 7, pillH - 2);
  ctx.lineTo(w / 2, pillH + arrowH - 1);
  ctx.closePath();
  ctx.fill();

  ctx.fillStyle = '#e2f7ec';
  ctx.fillText(label, w / 2, pillH / 2 + 0.5);

  const tex = new THREE.CanvasTexture(c);
  tex.colorSpace = THREE.SRGBColorSpace;
  tex.minFilter = THREE.LinearFilter;
  tex.magFilter = THREE.LinearFilter;
  tex.generateMipmaps = false;

  const mat = new THREE.SpriteMaterial({
    map: tex,
    transparent: true,
    depthTest: false,
    depthWrite: false,
    fog: false,
    toneMapped: false,
  });
  bestMrcaLabelSprite = new THREE.Sprite(mat);
  // Anchor bottom-center (the downward arrow tip) directly on the branch midpoint so it NEVER drifts onto the next segment!
  bestMrcaLabelSprite.center.set(0.5, 0);
  bestMrcaLabelSprite.renderOrder = 999;
  bestMrcaLabelAspect = c.width / c.height;
  scene.add(bestMrcaLabelSprite);
}

function updateBestMrcaBeacon(elapsed: number): void {
  const show =
    questGame.active &&
    questGame.playMode === 'guess' &&
    metazooaGame.bestMrcaId !== null &&
    fractalEngine !== null &&
    fractalData !== null;

  if (!show || metazooaGame.bestMrcaId === null || !fractalEngine || !fractalData) {
    bestMrcaBeaconGroup.visible = false;
    if (bestMrcaLabelSprite) bestMrcaLabelSprite.visible = false;
    return;
  }

  const mrcaId = metazooaGame.bestMrcaId;
  const mid = fractalEngine.getBranchWorldMid(mrcaId);
  if (!mid) {
    bestMrcaBeaconGroup.visible = false;
    if (bestMrcaLabelSprite) bestMrcaLabelSprite.visible = false;
    return;
  }

  const distToCam = camera.position.distanceTo(mid.pos);
  // Wrap sleek emerald collar ring around the branch midpoint, matching the selection ring!
  const baseScale = Math.max(mid.radius * 1.16, THREE.MathUtils.clamp(distToCam * 0.007, 0.65, 2.6));
  bestMrcaBeaconGroup.position.copy(mid.pos);
  bestMrcaBeaconGroup.quaternion.setFromUnitVectors(RING_Z_AXIS, mid.tangent);
  bestMrcaBeaconGroup.scale.setScalar(baseScale);
  bestMrcaBeaconGroup.visible = true;

  const pulse = 1 + Math.sin(elapsed * 2.4) * 0.08;
  bestMrcaCore.scale.setScalar(pulse);
  bestMrcaRingInner.scale.setScalar(1 + Math.sin(elapsed * 2.4 - 0.6) * 0.05);
  bestMrcaRingInner.rotation.z = elapsed * 0.45;

  const name = fractalData.getFriendlyName(mrcaId);
  updateBestMrcaLabelTexture(name);
  if (bestMrcaLabelSprite) {
    bestMrcaLabelSprite.visible = true;
    const labelHeightWorld = THREE.MathUtils.clamp(distToCam * 0.028, 1.3, 8.0);
    // Pointer tip sits right on the emerald midpoint ring (no vertical drift onto the next child branch!)
    bestMrcaLabelSprite.position.set(
      mid.pos.x,
      mid.pos.y + Math.min(mid.radius * 0.55, 1.0),
      mid.pos.z,
    );
    bestMrcaLabelSprite.scale.set(labelHeightWorld * bestMrcaLabelAspect, labelHeightWorld, 1);
  }
}

// Sleek Pulsing Golden Collar Ring marking the midpoint of the branch shown in the Info panel
const selectionRingGroup = new THREE.Group();
selectionRingGroup.visible = false;
const selectionRingInner = new THREE.Mesh(
  new THREE.TorusGeometry(1.04, 0.022, 10, 48),
  new THREE.MeshBasicMaterial({ color: 0xfbbf24, transparent: true, opacity: 0.84 }),
);
const selectionRingOuter = new THREE.Mesh(
  new THREE.TorusGeometry(1.11, 0.011, 8, 48),
  new THREE.MeshBasicMaterial({ color: 0xfef08a, transparent: true, opacity: 0.42 }),
);
selectionRingGroup.add(selectionRingInner, selectionRingOuter);
scene.add(selectionRingGroup);
const RING_Z_AXIS = new THREE.Vector3(0, 0, 1);

// App State (initialized from URL query parameters if present)
const initialUrlState = readUrlState();
let currentDatasetUrl = initialUrlState.dataset ?? datasetSelect.value;
let currentExternalTreeUrl: string | null = initialUrlState.treeUrl ?? null;
let currentExternalTreeTitle: string | null = initialUrlState.treeTitle ?? null;
let currentSeed = initialUrlState.seed ?? 42;
let lengthMode: LengthMode = initialUrlState.lengthMode ?? 'branchLength';
let thicknessMode: ThicknessMode = initialUrlState.thicknessMode ?? 'depth';
let colorMode: ColorMode = initialUrlState.colorMode ?? 'bark';
let labelMode: LabelMode = initialUrlState.labels ?? 'lod';
let showFoliage = initialUrlState.foliage ?? true;
let highlightSubtree = true;
let pendingInitialCladeName = initialUrlState.clade ?? null;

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
qualityModeSelect.value = qualitySetting;
foliageToggle.checked = showFoliage;
subtreeGlowToggle.checked = highlightSubtree;
confidenceLegend.classList.toggle('hidden', colorMode !== 'confidence');
mossLegend.classList.toggle('hidden', colorMode !== 'moss');
const hasExplicitInitialColorMode = initialUrlState.colorMode !== undefined;
let selectedPhylogenomicEvent: PhylogenomicSelection | null = null;
let hoveredPhylogenomicEvent: PhylogenomicSelection | null = null;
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

function formatZoomScale(scale: number): string {
  if (scale >= 1_000_000) return `${(scale / 1_000_000).toFixed(1)}M×`;
  if (scale >= 1_000) return `${(scale / 1_000).toFixed(1)}k×`;
  if (scale >= 100) return `${Math.round(scale)}×`;
  return `${scale.toFixed(1)}×`;
}

// Classic tree state
let currentRootClade: Clade | null = null;
let allNamedClades: Clade[] = [];
let trees: BuiltTree[] = [];
let selectedClade: Clade | null = null;
let hoveredClade: Clade | null = null;
let mrcaA: Clade | null = null;
let mrcaB: Clade | null = null;
let activeMrca: MrcaResult | null = null;

// Fractal Zoom mode state
let fractalData: FractalTreeData | null = null;
let fractalEngine: FractalTreeEngine | null = null;
let selectedFractalId: number | null = null;
let hoveredFractalId: number | null = null;
let antPreviewBranchId: number | null = null;
let fractalMrcaA: number | null = null;
let fractalMrcaB: number | null = null;
let activeFractalMrca: FractalMrcaResult | null = null;

applyResolvedQuality(resolvedQuality);

let wikiAbort: AbortController | null = null;
let toastTimer: number | null = null;

function isFractalMode(): boolean {
  return fractalEngine !== null && fractalData !== null;
}

function showToast(message: string): void {
  toastEl.textContent = message;
  toastEl.classList.remove('hidden');
  if (toastTimer !== null) window.clearTimeout(toastTimer);
  toastTimer = window.setTimeout(() => toastEl.classList.add('hidden'), 2600);
}

function syncUrl(): string {
  const activeCladeName = isFractalMode()
    ? selectedFractalId !== null && fractalData
      ? fractalData.names[selectedFractalId] || undefined
      : undefined
    : selectedClade?.name || undefined;

  return writeUrlState({
    dataset:
      !currentExternalTreeUrl &&
      (currentDatasetUrl.startsWith('/') || currentDatasetUrl.startsWith('api:'))
        ? currentDatasetUrl
        : undefined,
    treeUrl: currentExternalTreeUrl ?? undefined,
    treeTitle: currentExternalTreeUrl && currentExternalTreeTitle ? currentExternalTreeTitle : undefined,
    seed: currentSeed,
    clade: activeCladeName,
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
    if (fly) {
      if (isMobileViewport()) closeAllMobileSheets();
      if (tree2d.isActive()) tree2d.centerOnNode(clade.id);
      else jumpToClade(clade);
    }
  },
  onSetMrcaA: (clade) => setMrcaClade('A', clade),
  onSetMrcaB: (clade) => setMrcaClade('B', clade),
  onSelectFractalNode: (nodeId, dive) => {
    selectFractalNode(nodeId);
    if (dive) {
      if (isMobileViewport()) closeAllMobileSheets();
      if (tree2d.isActive()) tree2d.revealFractalNode(nodeId, true);
      else fractalEngine?.startDiveToNode(nodeId);
    }
  },
  onSetFractalMrcaA: (nodeId) => setFractalMrca('A', nodeId),
  onSetFractalMrcaB: (nodeId) => setFractalMrca('B', nodeId),
});

// Interactive 2D Tree Canvas View (Phylogram + Radial Fan)
function render2dBreadcrumbs(breadcrumbs: Array<{ id: number; name: string }>): void {
  view2dBreadcrumbsEl.innerHTML = '';
  const crumbs = breadcrumbs.slice(-5);
  view2dRootBtn.classList.toggle('hidden', crumbs.length <= 1);
  if (breadcrumbs.length > 5) {
    const dots = document.createElement('span');
    dots.className = 'crumb-sep';
    dots.textContent = '… ›';
    view2dBreadcrumbsEl.appendChild(dots);
  }
  crumbs.forEach((c, idx) => {
    if (idx > 0) {
      const sep = document.createElement('span');
      sep.className = 'crumb-sep';
      sep.textContent = '›';
      view2dBreadcrumbsEl.appendChild(sep);
    }
    const btn = document.createElement('button');
    btn.type = 'button';
    btn.className = `crumb-btn ${idx === crumbs.length - 1 ? 'current' : ''}`;
    btn.textContent = c.name;
    btn.title = `Focus 2D tree on ${c.name}`;
    btn.addEventListener('click', () => {
      tree2d.focusFractalNode(c.id);
      selectFractalNode(c.id);
    });
    view2dBreadcrumbsEl.appendChild(btn);
  });
}

// Live Open Tree of Life v3 Streaming Client (2.38M+ species on demand)
const openTreeClient = new OpenTreeStreamingClient((busy) => {
  streamBadgeEl.classList.toggle('hidden', !busy);
});

function handleStreamExpand(nodeId: number): void {
  const data = fractalData;
  if (!data || !data.isStreaming || !data.needsStreaming(nodeId)) return;
  void openTreeClient.expandNode(data, nodeId, 3).then((added) => {
    if (!added || fractalData !== data) return;
    fractalEngine?.notifyNodeStreamed(nodeId);
    tree2d.notifyStreamUpdate();
  });
}

const tree2d = new Tree2DView(canvas2d, {
  onSelectFractal: (nodeId) => selectFractalNode(nodeId),
  onSelectClassic: (clade) => selectClade(clade),
  onFocusChange: (_focusId, breadcrumbs) => render2dBreadcrumbs(breadcrumbs),
  onHover: (info) => {
    if (info) {
      showHoverTooltip(info.text, info.clientX, info.clientY);
    } else {
      hoverTooltipEl.classList.add('hidden');
    }
  },
  onRequestStreamExpand: handleStreamExpand,
});
tree2d.setLengthMode(lengthMode);
tree2d.setColorMode(colorMode);
tree2d.setHighlightSubtree(highlightSubtree);

function setViewDimension(dim: '3d' | '2d'): void {
  const to2d = dim === '2d';
  view3dBtn.classList.toggle('active', !to2d);
  view2dBtn.classList.toggle('active', to2d);
  mView3dBtn.classList.toggle('active', !to2d);
  mView2dBtn.classList.toggle('active', to2d);

  if (to2d) {
    cameraRig.stopLineageTour();
    if (questGame.active) stopSpeciesHunt();
    if (cameraRig.getMode() === 'ant' || cameraRig.getMode() === 'fly') {
      cameraRig.setMode('orbit');
    }
    fractalBarEl.classList.add('hidden');
    view2dBarEl.classList.remove('hidden');
    depth2dGroupEl.classList.toggle('hidden', !isFractalMode());
    depth2dValEl.textContent = String(tree2d.getAutoDepth());
    if (fractalData) {
      render2dBreadcrumbs(fractalData.getNamedLineage(tree2d.getFractalFocusId()));
    } else {
      view2dBreadcrumbsEl.innerHTML = '';
      view2dRootBtn.classList.add('hidden');
    }
    tree2d.setActive(true);
    if (isFractalMode()) {
      tree2d.setFractalSelection(selectedFractalId, activeFractalMrca);
    } else {
      tree2d.setClassicSelection(selectedClade, activeMrca);
    }
  } else {
    tree2d.setActive(false);
    view2dBarEl.classList.add('hidden');
    if (isFractalMode()) {
      fractalBarEl.classList.remove('hidden');
    }
  }
}

// Raycasting (supports both Classic and Fractal modes, including GPU-instanced foliage)
const raycaster = new THREE.Raycaster();
let cachedClassicPickables: THREE.Object3D[] | null = null;
let cachedClassicPickableCount = -1;

function invalidateClassicPickables(): void {
  cachedClassicPickables = null;
  cachedClassicPickableCount = -1;
}

function raycastClassic(ndc: THREE.Vector2): Clade | null {
  if (trees.length === 0) return null;
  let targets: THREE.Object3D[];
  if (trees.length === 1) {
    targets = trees[0].pickables;
  } else {
    let totalLen = 0;
    for (const t of trees) totalLen += t.pickables.length;
    if (!cachedClassicPickables || cachedClassicPickableCount !== totalLen) {
      cachedClassicPickables = [];
      for (const t of trees) {
        for (const p of t.pickables) cachedClassicPickables.push(p);
      }
      cachedClassicPickableCount = totalLen;
    }
    targets = cachedClassicPickables;
  }
  if (targets.length === 0) return null;
  raycaster.setFromCamera(ndc, camera);
  const hits = raycaster.intersectObjects(targets, false);
  for (const hit of hits) {
    if (!hit.object.visible) continue;
    const clade = hit.object.userData.clade as Clade | undefined;
    if (clade) return clade;
  }
  return null;
}

type FractalSceneHit =
  | { kind: 'node'; id: number; point: THREE.Vector3 }
  | { kind: 'phylogenomic'; event: PhylogenomicSelection; point: THREE.Vector3 };

function raycastFractalSceneHit(ndc: THREE.Vector2): FractalSceneHit | null {
  if (!fractalEngine || fractalEngine.pickables.length === 0) return null;
  raycaster.setFromCamera(ndc, camera);
  const hits = raycaster.intersectObjects(fractalEngine.pickables, false);
  for (const hit of hits) {
    if (!hit.object.visible) continue;
    if (hit.object.userData.isPhylogenomic) {
      const pKind = hit.object.userData.phylogenomicKind as string | undefined;
      if (pKind === 'reticulation' && typeof hit.object.userData.reticulationIndex === 'number') {
        return {
          kind: 'phylogenomic',
          event: { kind: 'reticulation', index: hit.object.userData.reticulationIndex },
          point: hit.point.clone(),
        };
      }
      if (pKind === 'viral' && typeof hit.object.userData.viralIndex === 'number') {
        return {
          kind: 'phylogenomic',
          event: { kind: 'viral', index: hit.object.userData.viralIndex },
          point: hit.point.clone(),
        };
      }
      if (pKind === 'viralClade' && typeof hit.object.userData.viralCladeIndex === 'number') {
        return {
          kind: 'phylogenomic',
          event: { kind: 'viralClade', index: hit.object.userData.viralCladeIndex },
          point: hit.point.clone(),
        };
      }
      if (pKind === 'wgd' && typeof hit.object.userData.wgdIndex === 'number') {
        return {
          kind: 'phylogenomic',
          event: { kind: 'wgd', index: hit.object.userData.wgdIndex },
          point: hit.point.clone(),
        };
      }
      if (pKind === 'altTopology' && typeof hit.object.userData.altIndex === 'number') {
        return {
          kind: 'phylogenomic',
          event: {
            kind: 'altTopology',
            index: hit.object.userData.altIndex,
            altSubIndex:
              typeof hit.object.userData.altSubIndex === 'number'
                ? hit.object.userData.altSubIndex
                : undefined,
          },
          point: hit.point.clone(),
        };
      }
    }
    const directId = hit.object.userData.fractalNodeId as number | undefined;
    if (typeof directId === 'number') {
      return { kind: 'node', id: directId, point: hit.point.clone() };
    }
    const getInstId = hit.object.userData.getInstanceNodeId as
      | ((instanceId: number) => number | undefined)
      | undefined;
    if (getInstId && typeof hit.instanceId === 'number') {
      const instNodeId = getInstId(hit.instanceId);
      if (typeof instNodeId === 'number') {
        return { kind: 'node', id: instNodeId, point: hit.point.clone() };
      }
    }
  }
  return null;
}

// Species Hunt Game State
const questGame = new AntQuestGame();
let showQuestTrailHint = false;
let questTargetWiki: WikiSummary | null = null;
let questWikiAbort: AbortController | null = null;
let lastForkOptions: ForkOption[] | null = null;

function getCurrentQuestProgress(branchId: number): QuestProgress | null {
  if (!questGame.active) return null;
  if (isFractalMode() && fractalData) {
    return questGame.evaluateFractalProgress(fractalData, branchId);
  }
  if (currentRootClade && trees[0]) {
    const rec = trees[0].branches.get(branchId);
    if (rec) return questGame.evaluateClassicProgress(currentRootClade, rec.clade);
  }
  return null;
}

function updateQuestBeacon(): void {
  // Never reveal the hidden mystery target with a beacon during PhyloGuessr until the player wins!
  if (
    !questGame.active ||
    !questGame.target ||
    (questGame.playMode === 'guess' && !questGame.won)
  ) {
    questBeaconGroup.visible = false;
    return;
  }
  const targetId = questGame.target.id;
  if (isFractalMode() && fractalEngine) {
    const tip = fractalEngine.getBranchWorldTip(targetId);
    if (tip) {
      questBeaconGroup.position.copy(tip.pos);
      questBeaconGroup.scale.setScalar(Math.max(1.4, tip.radius * 5.0));
      questBeaconGroup.visible = true;
      return;
    }
  } else if (trees[0]) {
    const rec = trees[0].branches.get(targetId);
    if (rec) {
      questBeaconGroup.position.copy(rec.endPos).add(trees[0].group.position);
      questBeaconGroup.scale.setScalar(Math.max(1.8, rec.endRadius * 3.5));
      questBeaconGroup.visible = true;
      return;
    }
  }
  questBeaconGroup.visible = false;
}

function updateQuestProgressUi(branchId: number): void {
  if (!questGame.active || !questGame.target) return;

  const progress = getCurrentQuestProgress(branchId);
  const justWon = questGame.recordBranchVisit(branchId, progress);

  questWrongEl.textContent = String(questGame.wrongTurns);
  questHintsEl.textContent = String(questGame.hintsUsed);
  questStreakEl.textContent = questGame.target.isDaily
    ? `Daily 🔥${getDailyStreak()}`
    : `Streak ${questGame.streak}`;
  if (questGame.stepEmojis.length > 0) {
    questEmojiStripEl.textContent = `🌿${questGame.stepEmojis.slice(-18).join('')}`;
    questEmojiStripEl.classList.remove('hidden');
  } else {
    questEmojiStripEl.classList.add('hidden');
  }

  if (justWon) {
    questTrailPill.className = 'quest-trail on-track';
    questTrailPill.textContent = 'Target reached!';
    showQuestVictory();
    return;
  }

  if (progress) {
    const hiddenCls = showQuestTrailHint ? '' : ' hidden';
    if (progress.onTrack) {
      questTrailPill.className = `quest-trail on-track${hiddenCls}`;
      if (progress.stepsRemaining === 1) {
        questTrailPill.textContent = 'Almost there! 1 branch away!';
      } else {
        questTrailPill.textContent = `On the right trail · ${progress.stepsRemaining} branches to go`;
      }
    } else {
      questTrailPill.className = `quest-trail off-track${hiddenCls}`;
      const plural = progress.backtrackSteps === 1 ? 'branch' : 'branches';
      questTrailPill.textContent = `Off track · Backtrack ${progress.backtrackSteps} ${plural} to ${progress.divergenceName}`;
    }
  }

  updateQuestBeacon();
}

const metazooaGame = new MetazooaGuessGame();
const ghostAnt = new GhostAntRunner();
scene.add(ghostAnt.group);
const dragonflyAvatar = new DragonflyAvatar();
scene.add(dragonflyAvatar.group);
let activeGhostPayload: GhostRunPayload | null = null;
let pendingGhostFromUrl: GhostRunPayload | null = null;
let lastGhostExpandedBranch = -1;

async function copyTextReliable(text: string): Promise<boolean> {
  if (navigator.clipboard && window.isSecureContext) {
    try {
      await navigator.clipboard.writeText(text);
      return true;
    } catch {
      // fall through to textarea copy
    }
  }
  try {
    const ta = document.createElement('textarea');
    ta.value = text;
    ta.style.position = 'fixed';
    ta.style.left = '-9999px';
    ta.style.top = '0';
    ta.setAttribute('readonly', '');
    document.body.appendChild(ta);
    ta.focus();
    ta.select();
    const ok = document.execCommand('copy');
    document.body.removeChild(ta);
    if (ok) return true;
  } catch {
    // fall through
  }
  return false;
}

let fullSourceFractalData: FractalTreeData | null = null;
let prunerSelectedIds: number[] = [];
let timeTravelPlaying = false;
let timeTravelCurrentMa = 0;
let victoryScoreSavedForRound = false;
let victoryLbScope: 'global' | 'local' = 'global';
let victoryGlobalRows: LeaderboardEntry[] | null = null;
let victoryGlobalAvailable = true;
let victorySavedRowId: number | null = null;
let victorySavedTimestamp: number | null = null;
let victoryLbFetchToken = 0;

function renderLeaderboardRows(rows: LeaderboardEntry[], emptyMsg: string): void {
  if (rows.length === 0) {
    victoryLeaderboardEl.innerHTML = `<div class="lb-row"><span>${escapeHtml(emptyMsg)}</span></div>`;
    return;
  }
  victoryLeaderboardEl.innerHTML = rows
    .slice(0, 10)
    .map((r, i) => {
      const isMe =
        (victorySavedRowId !== null && r.id === victorySavedRowId) ||
        (victorySavedRowId === null &&
          victorySavedTimestamp !== null &&
          r.timestamp === victorySavedTimestamp);
      return `<div class="lb-row${isMe ? ' lb-row-me' : ''}"><span>#${i + 1} ${escapeHtml(r.player)} · ${r.mode === 'guess' ? '🎯' : '🐜'} ${formatTimer(r.elapsedSeconds)}</span><strong>${r.score.toLocaleString()}</strong></div>`;
    })
    .join('');
}

function renderVictoryLeaderboard(forceRefetch = false): void {
  const isDaily = Boolean(questGame.target?.isDaily);
  const dateKey = questGame.target?.dailyDateKey ?? selectedDailyDateKey;
  const modeLabel = questGame.playMode === 'guess' ? 'PhyloGuessr' : 'Ant';
  const baseTitle = isDaily
    ? `Daily ${modeLabel} #${questGame.target?.dailyNumber ?? getDailyPuzzleNumber(dateKey)}`
    : `${modeLabel} High Scores`;

  victoryLbGlobalBtn.classList.toggle('active', victoryLbScope === 'global');
  victoryLbLocalBtn.classList.toggle('active', victoryLbScope === 'local');

  if (victoryLbScope === 'local') {
    victoryLbTitleEl.textContent = `${baseTitle} · Local`;
    const localRows = loadLeaderboard(
      currentDatasetUrl,
      isDaily ? dateKey : undefined,
      questGame.playMode,
    );
    renderLeaderboardRows(localRows, 'No local scores yet — save yours!');
    return;
  }

  victoryLbTitleEl.textContent = `${baseTitle} · Global`;

  if (!forceRefetch && victoryGlobalRows !== null) {
    if (victoryGlobalAvailable) {
      renderLeaderboardRows(victoryGlobalRows, 'Be the first on the global board today!');
    } else {
      victoryLbTitleEl.textContent = `${baseTitle} · Local`;
      const localRows = loadLeaderboard(
        currentDatasetUrl,
        isDaily ? dateKey : undefined,
        questGame.playMode,
      );
      renderLeaderboardRows(localRows, 'No saved scores yet — save yours!');
    }
    return;
  }

  const token = ++victoryLbFetchToken;
  victoryLeaderboardEl.innerHTML = `<div class="lb-row"><span>Loading global leaderboard…</span></div>`;
  void fetchGlobalLeaderboard(
    currentDatasetUrl,
    questGame.playMode,
    isDaily ? dateKey : undefined,
    15,
  ).then((res) => {
    if (token !== victoryLbFetchToken) return;
    victoryGlobalAvailable = res.available;
    victoryGlobalRows = res.entries;
    if (victoryLbScope !== 'global') return;
    if (res.available) {
      victoryLbTitleEl.textContent = `${baseTitle} · Global`;
      renderLeaderboardRows(res.entries, 'Be the first on the global board today!');
    } else {
      victoryLbTitleEl.textContent = `${baseTitle} · Local`;
      const localRows = loadLeaderboard(
        currentDatasetUrl,
        isDaily ? dateKey : undefined,
        questGame.playMode,
      );
      renderLeaderboardRows(localRows, 'No saved scores yet — save yours!');
    }
  });
}

function showQuestVictory(): void {
  if (!questGame.target) return;
  if (questGame.playMode === 'ant' && antController.isActive()) {
    const pose = antController.getCurrentPoseState();
    questGame.sampleGhostFrame(pose.branchId, pose.t, pose.theta, true);
  }
  ghostAnt.stop();
  fractalEngine?.setGuessHighlights([], null);

  if (questGame.target.isDaily && questGame.target.dailyDateKey) {
    recordDailyCompletion(questGame.target.dailyDateKey, `${currentDatasetUrl}|${questGame.playMode}`);
  }

  const stats = questGame.getStats();
  questStreakEl.textContent = questGame.target.isDaily
    ? `Daily 🔥${stats.dailyStreak}`
    : `Streak ${stats.streak}`;

  const displayTitle = questTargetWiki?.title ?? questGame.target.scientificName;
  const modeTitle = questGame.playMode === 'guess' ? 'PHYLOGUESSR' : 'ANT';
  const matchedGhost =
    questGame.playMode === 'ant' &&
    activeGhostPayload &&
    activeGhostPayload.t.toLowerCase() === questGame.target.scientificName.toLowerCase()
      ? activeGhostPayload
      : null;

  const formatRaceTime = (secs: number): string => {
    const s = Math.max(0, secs);
    const m = Math.floor(s / 60);
    const rem = s - m * 60;
    return `${m}:${rem < 10 ? '0' : ''}${rem.toFixed(1)}`;
  };

  if (matchedGhost) {
    const yourTime = Math.round(stats.elapsedSeconds * 10) / 10;
    const ghostTime = Math.round(matchedGhost.e * 10) / 10;
    const timeDiff = Math.round((yourTime - ghostTime) * 10) / 10;
    const scoreDiff = stats.score - matchedGhost.s;

    const verdictClass = timeDiff < -0.05 ? 'win' : timeDiff > 0.05 ? 'loss' : 'tie';
    const verdictText =
      verdictClass === 'win'
        ? `🏆 You beat ${matchedGhost.p} by ${Math.abs(timeDiff).toFixed(1)}s!`
        : verdictClass === 'loss'
          ? `👻 ${matchedGhost.p} beat you by ${Math.abs(timeDiff).toFixed(1)}s`
          : `⚡ Photo finish with ${matchedGhost.p}!`;

    const timeDeltaText =
      Math.abs(timeDiff) < 0.05
        ? '0.0s'
        : `${timeDiff < 0 ? '-' : '+'}${Math.abs(timeDiff).toFixed(1)}s`;
    const timeDeltaClass = timeDiff <= 0 ? 'delta-good' : 'delta-bad';

    const scoreDeltaText =
      scoreDiff === 0 ? '±0' : `${scoreDiff > 0 ? '+' : ''}${scoreDiff.toLocaleString()}`;
    const scoreDeltaClass = scoreDiff >= 0 ? 'delta-good' : 'delta-bad';

    victoryKickerEl.textContent =
      verdictClass === 'win' ? 'GHOST RACE WON!' : 'GHOST RACE COMPLETE!';

    victoryGhostCompareEl.className = `victory-ghost-compare ${verdictClass}`;
    victoryGhostCompareEl.innerHTML = `
      <div class="ghost-compare-verdict">${escapeHtml(verdictText)}</div>
      <div class="ghost-compare-grid">
        <div class="gc-head"></div>
        <div class="gc-head">You</div>
        <div class="gc-head">👻 ${escapeHtml(matchedGhost.p)}</div>
        <div class="gc-head">Diff</div>

        <div class="gc-label">Time</div>
        <div class="gc-val">${formatRaceTime(yourTime)}</div>
        <div class="gc-val">${formatRaceTime(ghostTime)}</div>
        <div class="gc-delta ${timeDeltaClass}">${timeDeltaText}</div>

        <div class="gc-label">Score</div>
        <div class="gc-val">${stats.score.toLocaleString()}</div>
        <div class="gc-val">${matchedGhost.s.toLocaleString()}</div>
        <div class="gc-delta ${scoreDeltaClass}">${scoreDeltaText}</div>
      </div>
      <button id="victory-ghost-rematch-btn" class="btn btn-compact ghost-rematch-btn" type="button">
        🔁 Rematch ${escapeHtml(matchedGhost.p)}
      </button>
    `;
    victoryGhostCompareEl.classList.remove('hidden');

    const rematchBtn = document.getElementById('victory-ghost-rematch-btn');
    rematchBtn?.addEventListener('click', () => {
      if (!activeGhostPayload) return;
      questGame.playMode = 'ant';
      startSpeciesHunt(activeGhostPayload.t);
    });
  } else {
    victoryGhostCompareEl.classList.add('hidden');
    victoryGhostCompareEl.innerHTML = '';
    victoryKickerEl.textContent = questGame.target.isDaily
      ? `DAILY ${modeTitle} #${questGame.target.dailyNumber} SOLVED!`
      : questGame.playMode === 'guess'
        ? 'PHYLOGUESSR SOLVED!'
        : 'TARGET FOUND!';
  }
  victoryTitleEl.textContent = displayTitle;
  victorySciEl.textContent =
    displayTitle !== questGame.target.scientificName ? questGame.target.scientificName : '';

  if (questTargetWiki?.thumbnailUrl) {
    victoryThumbEl.src = questTargetWiki.thumbnailUrl;
    victoryThumbEl.classList.remove('hidden');
  } else {
    victoryThumbEl.classList.add('hidden');
  }

  const emojiTrail =
    questGame.playMode === 'guess'
      ? `${stats.stepEmojis.slice(0, 20).join('')}✅`
      : `🌿${stats.stepEmojis.slice(0, 20).join('')}✅`;
  victoryEmojiGridEl.textContent = emojiTrail;

  const wrongTitle = questGame.playMode === 'guess' ? 'Guesses' : 'Wrong Turns';
  const wrongVal = questGame.playMode === 'guess' ? stats.moves : stats.wrongTurns;
  victoryStatsEl.innerHTML = `
    <div class="victory-stat-box">Score<strong>${stats.score.toLocaleString()}</strong></div>
    <div class="victory-stat-box">Time<strong>${formatTimer(stats.elapsedSeconds)}</strong></div>
    <div class="victory-stat-box">${wrongTitle}<strong>${wrongVal}</strong></div>
    <div class="victory-stat-box">Daily Streak<strong>🔥 ${stats.dailyStreak}</strong></div>
  `;

  victoryGhostBtn.classList.toggle(
    'hidden',
    questGame.playMode !== 'ant' || questGame.recordedGhostFrames.length < 2 || !isFractalMode(),
  );
  victoryPlayerInput.value = getSavedPlayerName();
  victoryScoreSavedForRound = false;
  victorySavedRowId = null;
  victorySavedTimestamp = null;
  victoryGlobalRows = null;
  victorySaveScoreBtn.disabled = false;
  victorySaveScoreBtn.textContent = 'Save';
  const canPlayPrevDay =
    Boolean(questGame.target.isDaily) &&
    (questGame.target.dailyDateKey ?? selectedDailyDateKey) > DAILY_EPOCH_DATE_KEY;
  victoryPrevDayBtn.classList.toggle('hidden', !canPlayPrevDay);
  renderVictoryLeaderboard(true);

  questCardEl.classList.add('hidden');
  questVictoryEl.classList.remove('hidden');
  showToast(`Found ${displayTitle}! Score: ${stats.score}`);

  // Smoothly zoom all the way back out to show the whole tree shape in lower detail
  // with the winning evolutionary path from root to the found species highlighted!
  const foundId = questGame.target.id;
  if (cameraRig.getMode() !== 'orbit') {
    cameraRig.setMode('orbit');
  }
  if (isFractalMode() && fractalEngine) {
    fractalEngine.startVictoryZoomOut(foundId, () => {
      flyToFractalOverview();
      selectFractalNode(foundId);
      updateSelectionIndicator();
      updateQuestBeacon();
    });
  } else if (trees[0]) {
    const box = new THREE.Box3().setFromObject(trees[0].group);
    if (!box.isEmpty()) {
      const center = new THREE.Vector3();
      const size = new THREE.Vector3();
      box.getCenter(center);
      box.getSize(size);
      const dist = Math.max(90, size.length() * 1.05);
      const dest = new THREE.Vector3(center.x + dist * 0.28, center.y + size.y * 0.14, center.z + dist * 0.96);
      cameraRig.flyTo(dest, center);
    }
  }
}

let recentLiveQuestNames: string[] = [];
let startingLiveQuest = false;

function syncDailyArchiveBar(): void {
  const todayKey = getDailyDateKey();
  selectedDailyDateKey = clampDailyDateKey(selectedDailyDateKey, todayKey);
  const isDailyMode = questGame.difficulty === 'daily';
  questDailyNavEl.classList.toggle('hidden', !isDailyMode);
  if (!isDailyMode) return;

  dailyDateInput.min = DAILY_EPOCH_DATE_KEY;
  dailyDateInput.max = todayKey;
  dailyDateInput.value = selectedDailyDateKey;

  const isToday = selectedDailyDateKey === todayKey;
  dailyPrevBtn.disabled = selectedDailyDateKey <= DAILY_EPOCH_DATE_KEY;
  dailyNextBtn.disabled = isToday;
  dailyTodayBtn.classList.toggle('hidden', isToday);

  const solved = isDailyCompleted(selectedDailyDateKey, `${currentDatasetUrl}|${questGame.playMode}`);
  if (solved) {
    dailyStatusPillEl.textContent = '✓ Solved';
    dailyStatusPillEl.classList.remove('hidden');
  } else {
    dailyStatusPillEl.classList.add('hidden');
  }
}

function startSpeciesHunt(overrideTargetName?: string): void {
  // PhyloGuessr requires a fractal dataset; gracefully switch to Ant Crawl on classic XML/Newick trees
  if (!isFractalMode() && questGame.playMode === 'guess') {
    applyQuestPlayModeUi('ant');
  }
  syncDailyArchiveBar();
  if (fractalData?.isStreaming) {
    if (startingLiveQuest) return;
    const data = fractalData;
    let chosenName = overrideTargetName ?? '';
    let dailyMeta: { isDaily: boolean; dailyNumber: number; dailyDateKey: string } | undefined;

    if (!chosenName && questGame.difficulty === 'daily') {
      const dateKey = selectedDailyDateKey;
      const n = ICONIC_ALL_LIFE_SPECIES.length;
      const dayNum = getDailyPuzzleNumber(dateKey);
      const antIdx = ((dayNum * 2654435761) >>> 0) % n;
      let idx = antIdx;
      if (questGame.playMode === 'guess' && n > 1) {
        idx = (((dayNum + 7919) * 2246822519) >>> 0) % n;
        if (idx === antIdx) idx = (idx + 1) % n;
      }
      chosenName = ICONIC_ALL_LIFE_SPECIES[idx];
      dailyMeta = { isDaily: true, dailyNumber: dayNum, dailyDateKey: dateKey };
    } else if (!chosenName) {
      const candidates = ICONIC_ALL_LIFE_SPECIES.filter((n) => !recentLiveQuestNames.includes(n));
      const pool = candidates.length > 0 ? candidates : ICONIC_ALL_LIFE_SPECIES;
      chosenName = pool[Math.floor(Math.random() * pool.length)];
      recentLiveQuestNames.push(chosenName);
      if (recentLiveQuestNames.length > 15) recentLiveQuestNames.shift();
    }

    startingLiveQuest = true;
    showToast('Selecting a target from 2.38M species on Earth…');
    void openTreeClient
      .resolveNameAndStitch(data, chosenName)
      .then((localId) => {
        startingLiveQuest = false;
        if (localId === null || fractalData !== data) {
          showToast('Could not fetch target from Open Tree — try again!');
          return;
        }
        const liveTarget = questGame.buildTargetFromFractalId(data, localId, dailyMeta);
        launchSpeciesHuntRound(liveTarget);
      })
      .catch(() => {
        startingLiveQuest = false;
        showToast('Could not reach Open Tree API — try again!');
      });
    return;
  }

  let target = null;
  if (overrideTargetName && isFractalMode() && fractalData) {
    const exactId = fractalData.findExactByName(overrideTargetName);
    if (exactId !== null) {
      target = questGame.buildTargetFromFractalId(fractalData, exactId);
    }
  }
  if (!target) {
    if (questGame.difficulty === 'daily') {
      target =
        isFractalMode() && fractalData
          ? questGame.pickDailyTargetFromFractal(
              fractalData,
              currentDatasetUrl,
              questGame.playMode,
              selectedDailyDateKey,
            )
          : currentRootClade
            ? questGame.pickDailyTargetFromClassic(
                currentRootClade,
                currentDatasetUrl,
                questGame.playMode,
                selectedDailyDateKey,
              )
            : null;
    } else {
      target =
        isFractalMode() && fractalData
          ? questGame.pickRandomTargetFromFractal(fractalData)
          : currentRootClade
            ? questGame.pickRandomTargetFromClassic(currentRootClade)
            : null;
    }
  }

  if (!target) {
    showToast('No target species available in this dataset');
    return;
  }

  launchSpeciesHuntRound(target);
}

function applyQuestPlayModeUi(mode: QuestPlayMode): void {
  questGame.playMode = mode;
  document.body.classList.toggle('quest-mode-guess', mode === 'guess');
  questModeAntBtn.classList.toggle('active', mode === 'ant');
  questModeGuessBtn.classList.toggle('active', mode === 'guess');
  questAntSectionEl.classList.toggle('hidden', mode !== 'ant');
  questGuessSectionEl.classList.toggle('hidden', mode !== 'guess');
  questTargetRowEl.classList.toggle('hidden', mode === 'guess');
  questBaseBtn.classList.toggle('hidden', mode === 'guess');
  questWrongLabelEl.textContent = mode === 'guess' ? 'Guesses' : 'Wrong';
}

let inspectedGuessId: number | null = null;

function inspectGuessRecord(guessId: number, focusCamera: boolean): void {
  const rec = metazooaGame.guesses.find((g) => g.guessId === guessId);
  if (!rec || !fractalData || !fractalEngine) return;
  inspectedGuessId = rec.guessId;

  fractalEngine.ensurePathExpanded(rec.mrcaId, 5);
  fractalEngine.setGuessHighlights(metazooaGame.getGuessedIds(), rec.mrcaId, rec.guessId);
  selectFractalNode(rec.mrcaId);

  if (focusCamera) {
    fractalEngine.startDiveToNode(rec.mrcaId);
  }
  renderGuessHistory();
}

function renderGuessHistory(): void {
  const hasBestMrca = metazooaGame.bestMrcaId !== null;
  guessFocusMrcaBtn.classList.toggle('hidden', !hasBestMrca);

  if (metazooaGame.guesses.length === 0 && !hasBestMrca) {
    guessHistoryEl.innerHTML = '';
    guessBestPillEl.textContent =
      'Type any species or word — your deepest shared ancestor (Best MRCA) lights up with a 3D beacon!';
    guessBestPillEl.classList.remove('clickable');
    return;
  }
  const bestMrcaName =
    metazooaGame.bestMrcaId !== null && fractalData
      ? fractalData.getFriendlyName(metazooaGame.bestMrcaId)
      : 'Root';
  const distSuffix =
    Number.isFinite(metazooaGame.bestDistance) && metazooaGame.bestDistance < 9999
      ? ` (${metazooaGame.bestDistance} steps away)`
      : '';
  guessBestPillEl.textContent = `🎯 Best MRCA: ${bestMrcaName}${distSuffix}`;
  guessBestPillEl.classList.add('clickable');
  guessBestPillEl.title = 'Click to fly to your Best MRCA beacon on the 3D tree';

  guessHistoryEl.innerHTML = '';
  for (const g of metazooaGame.guesses) {
    const isSelected = inspectedGuessId === g.guessId;
    const maStr = g.divergenceMa !== null && g.divergenceMa > 0 ? `~${formatMa(g.divergenceMa)}` : '';
    const periodStr =
      g.divergenceMa !== null && g.divergenceMa > 0 ? getGeologicalPeriod(g.divergenceMa).period : '';

    const row = document.createElement('button');
    row.type = 'button';
    row.className = `guess-row ${g.warmthClass}${isSelected ? ' selected-guess' : ''}`;
    row.title = 'Click to read full details and focus this MRCA on the 3D tree';

    const topHtml = `<div class="guess-row-top">
      <div class="guess-row-main">
        <div class="guess-row-name">${g.warmthEmoji} ${escapeHtml(g.guessName)}</div>
        <div class="guess-row-mrca">MRCA: ${escapeHtml(g.mrcaName)}${maStr ? ` · ${escapeHtml(maStr)}` : ''}</div>
      </div>
      <span class="guess-row-dist">${g.isExact ? 'HIT!' : `${g.distanceSteps} steps`}</span>
    </div>`;

    let detailsHtml = '';
    if (isSelected) {
      const divLine = maStr
        ? `${maStr}${periodStr ? ` (${periodStr})` : ''}`
        : `${g.distanceSteps} tree steps from target`;
      detailsHtml = `<div class="guess-row-details">
        <div><strong>Shared ancestor:</strong> ${escapeHtml(g.mrcaName)}</div>
        <div><strong>Divergence:</strong> ${escapeHtml(divLine)}</div>
        ${g.cousinLabel ? `<div><strong>Relation:</strong> ${escapeHtml(g.cousinLabel)}</div>` : ''}
        <div class="guess-row-focus-note">★ Highlighted on the 3D tree</div>
      </div>`;
    }

    row.innerHTML = topHtml + detailsHtml;
    row.addEventListener('click', () => inspectGuessRecord(g.guessId, true));
    guessHistoryEl.appendChild(row);
  }
}

function focusBestGuessMrca(): void {
  if (metazooaGame.bestMrcaId === null || !fractalEngine) return;
  const bestMrcaId = metazooaGame.bestMrcaId;
  fractalEngine.ensurePathExpanded(bestMrcaId, 5);
  fractalEngine.setGuessHighlights(
    metazooaGame.getGuessedIds(),
    bestMrcaId,
    inspectedGuessId,
  );
  selectFractalNode(bestMrcaId);
  if (cameraRig.getMode() === 'fly') {
    // In Dragonfly mode, reposition cleanly near the Best MRCA looking right at its child branches!
    const tip = fractalEngine.getBranchWorldTip(bestMrcaId);
    if (tip) {
      const dist = Math.max(24, tip.radius * 18);
      cameraRig.flyTo(
        new THREE.Vector3(tip.pos.x + dist * 0.45, tip.pos.y + dist * 0.35, tip.pos.z + dist * 0.85),
        tip.pos,
      );
    } else {
      fractalEngine.startDiveToNode(bestMrcaId);
    }
  } else {
    fractalEngine.startDiveToNode(bestMrcaId);
  }
}

guessBestPillEl.addEventListener('click', focusBestGuessMrca);
guessFocusMrcaBtn.addEventListener('click', focusBestGuessMrca);

guessFlyBtn.addEventListener('click', () => {
  if (tree2d.isActive()) setViewDimension('3d');
  if (cameraRig.getMode() === 'fly') {
    cameraRig.setMode('orbit');
  } else {
    // Release focus from guess input so WASD immediately flies!
    guessInputEl.blur();
    if (isMobileViewport()) {
      questCardEl.classList.add('quest-compact');
      questCollapseBtn.textContent = '▴';
    }
    cameraRig.setMode('fly', false);
    showToast('🦋 Free-Fly active — click scene to lock mouse, WASD + Space/Shift to fly around the 🎯 Best MRCA beacon!');
  }
});

guessSelectedBtn.addEventListener('click', () => {
  if (!questGame.active || questGame.won || questGame.playMode !== 'guess') return;
  if (selectedFractalId === null || !fractalData) return;
  if (!fractalData.isLeaf(selectedFractalId)) {
    showToast('Pick a terminal species/leaf branch to submit as a guess!');
    return;
  }
  submitMetazooaGuess(selectedFractalId);
});

function submitMetazooaGuess(guessId: number): void {
  if (!questGame.active || questGame.won || !questGame.target || !fractalData || !fractalEngine) return;
  const { record, duplicate } = metazooaGame.submitFractalGuess(
    fractalData,
    guessId,
    questGame.target.id,
  );
  if (duplicate) {
    inspectGuessRecord(record.guessId, true);
    showToast(`Already guessed ${record.guessName} — focusing its MRCA!`);
    return;
  }

  guessInputEl.value = '';
  guessResultsEl.classList.add('hidden');
  questWrongEl.textContent = String(metazooaGame.guesses.length);
  inspectedGuessId = record.guessId;

  // Always keep the deepest Best MRCA expanded and prominently illuminated on the 3D tree!
  const bestMrcaId = metazooaGame.bestMrcaId ?? record.mrcaId;
  fractalEngine.ensurePathExpanded(bestMrcaId, 5);
  if (record.mrcaId !== bestMrcaId) {
    fractalEngine.ensurePathExpanded(record.mrcaId, 4);
  }
  fractalEngine.setGuessHighlights(
    metazooaGame.getGuessedIds(),
    bestMrcaId,
    record.guessId,
  );
  const emojis = metazooaGame.getChronologicalEmojis();
  questEmojiStripEl.textContent = emojis.join('');
  questEmojiStripEl.classList.toggle('hidden', emojis.length === 0);
  renderGuessHistory();

  if (record.isExact) {
    questGame.finishGuessModeVictory(emojis, metazooaGame.guesses.length - 1);
    showQuestVictory();
    return;
  }

  selectFractalNode(bestMrcaId);
  // If the Best MRCA is currently out of the active zoom window (e.g. player was zoomed deep into another branch),
  // smoothly frame back to it so the glowing 🎯 Best MRCA beacon is immediately visible!
  if (!fractalEngine.getBranchWorldTip(bestMrcaId)) {
    fractalEngine.startDiveToNode(bestMrcaId);
  }
  const improved = bestMrcaId === record.mrcaId;
  showToast(
    improved
      ? `${record.warmthEmoji} New Best MRCA: ${record.mrcaName} (${record.distanceSteps} steps away) — marked with 🎯 beacon!`
      : `${record.warmthEmoji} Shared ancestor: ${record.mrcaName} (${record.distanceSteps} steps) · Best stays ${fractalData.getFriendlyName(bestMrcaId)}`,
  );
}

function launchSpeciesHuntRound(target: ReturnType<AntQuestGame['buildTargetFromFractalId']>): void {
  // Reset tree, MRCA highlights, time-travel, tours, and search cleanly before starting the hunt
  if (tree2d.isActive()) setViewDimension('3d');
  closeTimeTravelBar();
  cameraRig.stopLineageTour();
  clearMrca();
  clearHover();
  searchInput.value = '';
  searchResultsEl.classList.add('hidden');
  metazooaGame.reset();
  inspectedGuessId = null;
  fractalEngine?.setGuessHighlights([], null, null);

  questGame.startRound(target);
  document.body.classList.add('quest-active');
  questCardEl.classList.remove('quest-compact');
  questCollapseBtn.textContent = '▾';
  if (isMobileViewport()) {
    closeAllMobileSheets();
  }
  questVictoryEl.classList.add('hidden');
  questCardEl.classList.remove('hidden');
  startQuestBtn.classList.add('active');
  const isArchiveDay = Boolean(target.isDaily && target.dailyDateKey && target.dailyDateKey < getDailyDateKey());
  questKickerEl.textContent = target.isDaily
    ? `${isArchiveDay ? 'ARCHIVE' : 'DAILY'} ${questGame.playMode === 'guess' ? 'PHYLOGUESSR' : 'ANT'} #${target.dailyNumber}`
    : questGame.playMode === 'guess'
      ? 'PHYLOGUESSR'
      : 'ANT CRAWL';

  applyQuestPlayModeUi(questGame.playMode);
  syncDailyArchiveBar();
  questEmojiStripEl.textContent = '';
  questEmojiStripEl.classList.add('hidden');
  guessInputEl.value = '';
  guessResultsEl.classList.add('hidden');
  renderGuessHistory();

  // Collapse left explorer drawer so Quest Card sits cleanly unobstructed
  explorerDrawer.classList.add('collapsed');
  toggleExplorerBtn.classList.remove('active');

  // Populate initial scientific name while Wikipedia photo/common name loads
  questTargetWiki = null;
  questThumbEl.classList.add('hidden');
  questCommonNameEl.textContent = target.scientificName;
  questSciNameEl.textContent = '';
  questDescEl.textContent = 'Loading clue & photo…';
  questTimerEl.textContent = '0:00';
  questWrongEl.textContent = '0';
  questHintsEl.textContent = '0';
  questStreakEl.textContent = target.isDaily
    ? `Daily 🔥${getDailyStreak()}`
    : `Streak ${questGame.streak}`;

  if (questWikiAbort) questWikiAbort.abort();
  const ctrl = new AbortController();
  questWikiAbort = ctrl;
  void fetchWikiSummary(target.scientificName, ctrl.signal, getWikiContextForDataset())
    .then((summary) => {
      if (ctrl.signal.aborted || !questGame.active) return;
      questTargetWiki = summary;
      if (summary) {
        questCommonNameEl.textContent = summary.title;
        questSciNameEl.textContent =
          summary.title.toLowerCase() !== target.scientificName.toLowerCase()
            ? target.scientificName
            : '';
        questDescEl.textContent = summary.description || '';
        if (summary.thumbnailUrl) {
          questThumbEl.src = summary.thumbnailUrl;
          questThumbEl.classList.remove('hidden');
        }
      } else {
        questDescEl.textContent = 'Climb up the tree to find this target!';
      }
    })
    .catch(() => {
      if (!ctrl.signal.aborted) questDescEl.textContent = 'Climb up the tree to find this target!';
    });

  // Always reset to a fresh root tree at 1x
  if (fractalEngine) {
    fractalEngine.resetToRoot();
  }

  if (questGame.playMode === 'guess') {
    ghostAnt.stop();
    questGhostBannerEl.classList.add('hidden');
    if (cameraRig.getMode() !== 'orbit') {
      cameraRig.setMode('orbit');
    }
    frameFractalFocus();
  } else {
    if (cameraRig.getMode() !== 'ant') {
      cameraRig.setMode('ant');
    } else {
      syncAntAdapter();
      antController.spawnAtTreeBase();
    }
    if (activeGhostPayload && activeGhostPayload.t.toLowerCase() === target.scientificName.toLowerCase()) {
      lastGhostExpandedBranch = -1;
      ghostAnt.start(activeGhostPayload.f);
      questGhostNameEl.textContent = activeGhostPayload.p;
      questGhostTimeEl.textContent = formatTimer(activeGhostPayload.e);
      questGhostBannerEl.classList.remove('hidden');
      showToast(`👻 Ghost Race vs ${activeGhostPayload.p} (${formatTimer(activeGhostPayload.e)}) — GO!`);
    } else {
      ghostAnt.stop();
      questGhostBannerEl.classList.add('hidden');
    }
    updateQuestProgressUi(antController.getCurrentBranchId());
  }
  updateSelectionIndicator();
}

function stopSpeciesHunt(): void {
  fractalEngine?.cancelVictoryZoomOut();
  fractalEngine?.setGuessHighlights([], null);
  ghostAnt.stop();
  activeGhostPayload = null;
  questGhostBannerEl.classList.add('hidden');
  metazooaGame.reset();
  questGame.stop();
  document.body.classList.remove('quest-active', 'quest-mode-guess');
  questCardEl.classList.remove('quest-compact');
  questCollapseBtn.textContent = '▾';
  questCardEl.classList.add('hidden');
  questVictoryEl.classList.add('hidden');
  startQuestBtn.classList.remove('active');
  questBeaconGroup.visible = false;
  bestMrcaBeaconGroup.visible = false;
  if (bestMrcaLabelSprite) bestMrcaLabelSprite.visible = false;
  guessSelectedBtn.classList.add('hidden');
  if (questWikiAbort) {
    questWikiAbort.abort();
    questWikiAbort = null;
  }
  renderForkOptions(lastForkOptions);
}

function triggerQuestHint(): void {
  if (!questGame.active || questGame.won || !questGame.target) return;

  if (questGame.playMode === 'guess') {
    if (!fractalData) return;
    questGame.hintsUsed++;
    questHintsEl.textContent = String(questGame.hintsUsed);
    const lineage = questGame.target.lineageIds;
    const curIdx =
      metazooaGame.bestMrcaId !== null ? lineage.indexOf(metazooaGame.bestMrcaId) : 0;
    let nextIdx = Math.min(lineage.length - 2, Math.max(1, curIdx + 1));
    // Skip unnamed internal wrapper nodes so every hint lands on a real named clade
    while (nextIdx < lineage.length - 2 && !fractalData.names[lineage[nextIdx]]) {
      nextIdx++;
    }
    const clueId = lineage[nextIdx];
    const clueName = fractalData.getFriendlyName(clueId);
    metazooaGame.bestMrcaId = clueId;
    metazooaGame.bestMrcaDepth = fractalData.depths[clueId] ?? nextIdx;
    metazooaGame.bestDistance = Math.max(1, lineage.length - 1 - nextIdx);
    fractalEngine?.ensurePathExpanded(clueId, 4);
    fractalEngine?.setGuessHighlights(metazooaGame.getGuessedIds(), clueId);
    selectFractalNode(clueId);
    if (fractalEngine && !fractalEngine.getBranchWorldMid(clueId)) {
      fractalEngine.startDiveToNode(clueId);
    }
    renderGuessHistory();
    showToast(`Hint: The mystery target belongs to ${clueName}!`);
    return;
  }

  const branchId = antController.getCurrentBranchId();
  const progress = getCurrentQuestProgress(branchId);
  if (!progress) return;

  const hintedId = questGame.useHint(progress);
  questHintsEl.textContent = String(questGame.hintsUsed);

  if (hintedId !== null) {
    const nextName =
      isFractalMode() && fractalData
        ? fractalData.getDisplayName(hintedId)
        : trees[0]?.branches.get(hintedId)?.clade.name || 'Next branch';
    showToast(`Hint: Head toward ${nextName}!`);
    renderForkOptions(lastForkOptions);
  } else {
    showToast(`Hint: Climb back down ${progress.backtrackSteps} fork(s) to ${progress.divergenceName}`);
  }
}

// Geological Time-Travel Scrubber Helpers
function updateTimeTravelReadout(ma: number): void {
  const res = fractalEngine?.setTimeCutMa(ma > 0.5 ? ma : null);
  if (ma <= 0.5) {
    timeEraLabelEl.textContent = 'Present · 0 Ma';
    timeVisibleCountEl.textContent = res ? `All ${res.totalBranches} branches` : 'All branches';
  } else {
    const p = getGeologicalPeriod(ma);
    timeEraLabelEl.textContent = `${p.period} · ${formatMa(ma)}`;
    timeVisibleCountEl.textContent = res
      ? `${res.visibleBranches} / ${res.totalBranches} branches emerged`
      : '';
  }
}

function closeTimeTravelBar(): void {
  timeTravelPlaying = false;
  timePlayBtn.textContent = '▶ Play';
  timeTravelBarEl.classList.add('hidden');
  timeTravelToggleBtn.classList.remove('active');
  timeTravelCurrentMa = 0;
  timeSliderEl.value = '0';
  fractalEngine?.setTimeCutMa(null);
}

function syncDinoHypothesisCard(): void {
  const isClassic = currentDatasetUrl.endsWith('/data/dinosaurs.fractal.json');
  const isOrnith = currentDatasetUrl.endsWith('/data/dinosaurs-ornithoscelida.fractal.json');
  const show = isClassic || isOrnith;
  dinoHypothesisSectionEl.classList.toggle('hidden', !show);
  if (!show) return;

  dinoHypBadgeEl.textContent = isOrnith ? 'Ornithoscelida 2017' : 'Classic 1887';
  dinoHypClassicBtn.classList.toggle('active', isClassic);
  dinoHypOrnithBtn.classList.toggle('active', isOrnith);
  dinoCardClassicEl.classList.toggle('active', isClassic);
  dinoCardOrnithEl.classList.toggle('active', isOrnith);
  dinoHypActiveSummaryEl.textContent = isOrnith
    ? 'Viewing Baron, Norman & Barrett (2017): Theropoda and Ornithischia share a branch (Ornithoscelida), while Sauropodomorpha splits separately with early Triassic Herrerasauridae.'
    : 'Viewing the classic Seeley (1887) hip-bone split: Theropoda and Sauropodomorpha share the lizard-hipped Saurischia branch, opposite bird-hipped Ornithischia.';
}

function applyColorMode(nextMode: ColorMode, notifyMissing = true): void {
  colorMode = nextMode;
  colorModeSelect.value = nextMode;
  tree2d.setColorMode(nextMode);
  confidenceLegend.classList.toggle('hidden', nextMode !== 'confidence');
  mossLegend.classList.toggle('hidden', nextMode !== 'moss');
  phyloToggleMossBtn.classList.toggle('active', nextMode === 'moss');
  if (fractalEngine) {
    if (
      notifyMissing &&
      (nextMode === 'confidence' || nextMode === 'moss') &&
      fractalData &&
      !fractalData.hasConfidences()
    ) {
      showToast('No concordance/confidence scores in this dataset — try Phylogenomic Tree or All Mammals');
    }
    fractalEngine.setColorMode(nextMode);
  } else {
    if (
      notifyMissing &&
      currentRootClade &&
      (nextMode === 'confidence' || nextMode === 'moss') &&
      !hasConfidences(currentRootClade)
    ) {
      showToast('This dataset has no confidence values — try Phylogenomic Tree or Tree of Life');
    }
    rebuildPrimaryTree();
  }
}

function formatEventAge(ageMa: number | null): string {
  if (ageMa === null) return '';
  if (ageMa >= 1000) return `~${(ageMa / 1000).toFixed(1)} Ga`;
  if (ageMa < 0.1) return `~${Math.round(ageMa * 1000)} ka`;
  return `~${formatMa(ageMa)}`;
}

function renderReadingLinksHtml(label: string, summary: string, kindTerm: string): string {
  const links = getEventReadingLinks(label, summary, kindTerm);
  if (links.length === 0) return '';
  return (
    `<div class="phylo-ev-links">` +
    links
      .map(
        (l) =>
          `<a class="phylo-read-link ${l.kind}" href="${escapeHtml(l.url)}" target="_blank" rel="noopener noreferrer">${escapeHtml(l.label)} &nearr;</a>`,
      )
      .join('') +
    `</div>`
  );
}

function renderReticulationBlockHtml(idx: number): string {
  if (!fractalData) return '';
  const ev = fractalData.reticulations[idx];
  if (!ev) return '';
  const fromName = fractalData.getDisplayName(ev.from);
  const toName = fractalData.getDisplayName(ev.to);
  const ageStr = formatEventAge(ev.ageMa);
  const pctStr = ev.percent !== null ? ` · ~${ev.percent}% genome` : '';
  const kindQueryTerm =
    ev.kind === 'retrovirus'
      ? 'endogenous retrovirus evolution'
      : ev.kind === 'endosymbiosis'
        ? 'endosymbiosis'
        : ev.kind === 'hybrid'
          ? 'hybrid speciation genomics'
          : ev.kind === 'hgt'
            ? 'horizontal gene transfer'
            : 'introgression genomics';
  return (
    `<div class="phylo-ev-header">` +
    `<span class="phylo-ev-tag ${ev.kind}">${escapeHtml(formatReticulationKindLabel(ev.kind))}</span>` +
    (ageStr || pctStr ? `<span class="fractal-meta">${escapeHtml(ageStr + pctStr)}</span>` : '') +
    `</div>` +
    `<div class="phylo-ev-title">${escapeHtml(ev.label)}</div>` +
    `<div class="phylo-ev-route">` +
    `<button class="phylo-node-jump" data-jump-node="${ev.from}" type="button" title="Jump to donor branch">${escapeHtml(fromName)}</button>` +
    `<span>&rarr;</span>` +
    `<button class="phylo-node-jump" data-jump-node="${ev.to}" type="button" title="Jump to recipient branch">${escapeHtml(toName)}</button>` +
    `</div>` +
    `<div class="phylo-ev-summary">${escapeHtml(ev.summary)}</div>` +
    renderReadingLinksHtml(ev.label, ev.summary, kindQueryTerm)
  );
}

function renderViralBlockHtml(idx: number): string {
  if (!fractalData) return '';
  const ev = fractalData.viralIntegrations[idx];
  if (!ev) return '';
  const isExogenous = ev.target === null;
  const targetName = ev.target !== null ? fractalData.getDisplayName(ev.target) : null;
  const ageStr = formatEventAge(ev.ageMa);
  const pctStr = ev.percent !== null ? ` · ~${ev.percent}% genome` : '';
  const isDna = ev.kind === 'dnaTransposon';
  const isRetroElem = ev.kind === 'retroelement' || ev.kind === 'transposon';
  const tagClass = isDna
    ? 'dna-transposon'
    : isExogenous
      ? 'exogenous'
      : isRetroElem
        ? 'transposon'
        : 'retrovirus';
  const tagText = isDna
    ? '🍄 DNA Transposon (Shelf Fungus)'
    : isExogenous
      ? '🦠 Exogenous Virus (Revtraviricetes)'
      : isRetroElem
        ? '🕸️ Retroelement (Revtraviricetes)'
        : '🕸️ Endogenous Retrovirus (ERV)';
  const kindQueryTerm = isDna
    ? 'DNA transposon horizontal transfer evolution'
    : isExogenous
      ? 'retrovirus virology evolution'
      : isRetroElem
        ? 'retrotransposon evolution genomics'
        : 'endogenous retrovirus evolution';
  const lineageHtml =
    ev.cladePath && ev.cladePath.length > 0
      ? `<div class="phylo-ev-lineage">${escapeHtml(ev.cladePath.join(' › '))}</div>`
      : isDna
        ? `<div class="phylo-ev-lineage">Class II Cut-and-Paste DNA Transposon (non-viral)</div>`
        : '';
  const routeHtml =
    ev.target !== null && targetName
      ? `<div class="phylo-ev-route">` +
        `<span class="phylo-ev-donor-pill" title="${escapeHtml(ev.group)}">${escapeHtml(ev.name)}</span>` +
        `<span>&rarr;</span>` +
        `<button class="phylo-node-jump" data-jump-node="${ev.target}" type="button" title="Jump to host cellular branch">${escapeHtml(targetName)}</button>` +
        `</div>`
      : `<div class="phylo-ev-route">` +
        `<span class="phylo-ev-donor-pill" title="${escapeHtml(ev.group)}">${escapeHtml(ev.name)}</span>` +
        `<span class="fractal-meta">Exogenous (no germline integration)</span>` +
        `</div>`;
  return (
    `<div class="phylo-ev-header">` +
    `<span class="phylo-ev-tag ${tagClass}">${escapeHtml(tagText)}</span>` +
    (ageStr || pctStr ? `<span class="fractal-meta">${escapeHtml(ageStr + pctStr)}</span>` : '') +
    `</div>` +
    `<div class="phylo-ev-title">${escapeHtml(ev.label)}</div>` +
    lineageHtml +
    routeHtml +
    `<div class="phylo-ev-summary">${escapeHtml(ev.summary)}</div>` +
    renderReadingLinksHtml(`${ev.name} ${ev.label}`, ev.summary, kindQueryTerm)
  );
}

function renderViralCladeBlockHtml(idx: number): string {
  if (!fractalData || !fractalEngine) return '';
  const info = fractalEngine.getViralCladeInfo(idx);
  if (!info) return '';
  const lineageHtml =
    info.path.length > 0
      ? `<div class="phylo-ev-lineage">${escapeHtml(info.path.join(' › '))}</div>`
      : '';
  const memberButtons = info.viralIndices
    .slice(0, 8)
    .map((vIdx) => {
      const v = fractalData!.viralIntegrations[vIdx];
      if (!v) return '';
      return `<button class="phylo-node-jump" data-select-viral="${vIdx}" type="button" title="Inspect ${escapeHtml(v.label)}">${escapeHtml(v.name)}</button>`;
    })
    .filter(Boolean)
    .join('');
  return (
    `<div class="phylo-ev-header">` +
    `<span class="phylo-ev-tag retrovirus">🌳 Viral Clade (Revtraviricetes)</span>` +
    `<span class="fractal-meta">${info.viralIndices.length} integration${info.viralIndices.length === 1 ? '' : 's'}</span>` +
    `</div>` +
    `<div class="phylo-ev-title">${escapeHtml(info.name)}</div>` +
    lineageHtml +
    `<div class="phylo-ev-summary">${escapeHtml(info.summary)}</div>` +
    (memberButtons ? `<div class="phylo-ev-route">${memberButtons}</div>` : '') +
    renderReadingLinksHtml(info.name, info.summary, 'retrovirus evolution ICTV')
  );
}

function renderWgdBlockHtml(idx: number): string {
  if (!fractalData) return '';
  const ev = fractalData.wgdEvents[idx];
  if (!ev) return '';
  const nodeName = fractalData.getDisplayName(ev.node);
  return (
    `<div class="phylo-ev-header">` +
    `<span class="phylo-ev-tag wgd">🪵 Whole-Genome Duplication</span>` +
    `<span class="fractal-meta">${escapeHtml(formatEventAge(ev.ageMa))}</span>` +
    `</div>` +
    `<div class="phylo-ev-title">${escapeHtml(ev.label)}</div>` +
    `<div class="phylo-ev-route">` +
    `<button class="phylo-node-jump" data-jump-node="${ev.node}" type="button">Inspect ${escapeHtml(nodeName)}</button>` +
    `</div>` +
    `<div class="phylo-ev-summary">${escapeHtml(ev.summary)}</div>` +
    renderReadingLinksHtml(ev.label, ev.summary, 'whole genome duplication polyploidy')
  );
}

function renderAltTopologyBlockHtml(idx: number): string {
  if (!fractalData) return '';
  const set = fractalData.altTopologies[idx];
  if (!set) return '';
  const nodeName = fractalData.getDisplayName(set.node);
  const altColors = ['#f59e0b', '#22d3ee', '#c084fc'];
  const segs: string[] = [
    `<div class="phylo-ils-seg" style="width:${set.primaryPct}%;background:#3f7d28" title="Species tree: ${set.primaryPct}%"></div>`,
  ];
  const rows: string[] = [
    `<div class="phylo-ils-row"><i class="phylo-ils-dot" style="background:#4ade80"></i><span><strong>${set.primaryPct}%</strong> loci: Primary species tree (${escapeHtml(nodeName)})</span></div>`,
  ];
  set.alternatives.forEach((alt, j) => {
    const col = altColors[j % altColors.length];
    segs.push(
      `<div class="phylo-ils-seg" style="width:${alt.pct}%;background:${col}" title="${escapeHtml(alt.label)}"></div>`,
    );
    rows.push(
      `<div class="phylo-ils-row"><i class="phylo-ils-dot" style="background:${col}"></i><span>${escapeHtml(alt.label)}</span></div>`,
    );
  });
  return (
    `<div class="phylo-ev-header">` +
    `<span class="phylo-ev-tag ils">👻 Gene-Tree Discordance (ILS)</span>` +
    `<span class="fractal-meta">gCF ${set.primaryPct}%</span>` +
    `</div>` +
    `<div class="phylo-ev-title">${escapeHtml(nodeName)} · 3D Cloudogram</div>` +
    `<div class="phylo-ils-bar">${segs.join('')}</div>` +
    `<div class="phylo-ils-legend">${rows.join('')}</div>` +
    `<div class="phylo-ev-summary">${escapeHtml(set.summary)}</div>` +
    renderReadingLinksHtml(nodeName, set.summary, 'incomplete lineage sorting phylogenomics')
  );
}

function wireSpotlightJumpButtons(): void {
  const btns = phyloEventSpotlightEl.querySelectorAll<HTMLButtonElement>('[data-jump-node]');
  for (const btn of btns) {
    btn.addEventListener('click', () => {
      const id = Number(btn.dataset.jumpNode);
      if (!Number.isFinite(id) || !fractalData || !fractalEngine) return;
      selectFractalNode(id);
      if (tree2d.isActive()) {
        tree2d.focusFractalNode(id);
      } else {
        const mid = fractalEngine.getBranchWorldMid(id);
        if (mid) {
          cameraRig.focusOrbitTarget(mid.pos);
        } else {
          fractalEngine.startDiveToNode(id);
        }
      }
    });
  }
  const viralBtns = phyloEventSpotlightEl.querySelectorAll<HTMLButtonElement>('[data-select-viral]');
  for (const btn of viralBtns) {
    btn.addEventListener('click', () => {
      const vIdx = Number(btn.dataset.selectViral);
      if (!Number.isFinite(vIdx) || !fractalData) return;
      const ev = fractalData.viralIntegrations[vIdx];
      if (!ev) return;
      if (ev.target !== null) selectFractalNode(ev.target, true);
      selectPhylogenomicEvent({ kind: 'viral', index: vIdx }, true, ev.target ?? undefined);
    });
  }
}

function renderPhylogenomicSpotlight(): void {
  if (!fractalData || !fractalData.hasPhylogenomics()) return;

  if (selectedPhylogenomicEvent) {
    let html = '';
    if (selectedPhylogenomicEvent.kind === 'reticulation') {
      html = renderReticulationBlockHtml(selectedPhylogenomicEvent.index);
    } else if (selectedPhylogenomicEvent.kind === 'viral') {
      html = renderViralBlockHtml(selectedPhylogenomicEvent.index);
    } else if (selectedPhylogenomicEvent.kind === 'viralClade') {
      html = renderViralCladeBlockHtml(selectedPhylogenomicEvent.index);
    } else if (selectedPhylogenomicEvent.kind === 'wgd') {
      html = renderWgdBlockHtml(selectedPhylogenomicEvent.index);
    } else if (selectedPhylogenomicEvent.kind === 'altTopology') {
      html = renderAltTopologyBlockHtml(selectedPhylogenomicEvent.index);
    }
    if (html) {
      phyloEventSpotlightEl.innerHTML = html;
      wireSpotlightJumpButtons();
      return;
    }
  }

  if (selectedFractalId !== null) {
    const blocks: string[] = [];
    const wgdIdx = fractalData.getWgdIndexForNode(selectedFractalId);
    if (wgdIdx !== null) blocks.push(renderWgdBlockHtml(wgdIdx));
    const altIdx = fractalData.getAltTopologyIndexForNode(selectedFractalId);
    if (altIdx !== null) blocks.push(renderAltTopologyBlockHtml(altIdx));
    const viralIdxs = fractalData.getViralIndicesForNode(selectedFractalId);
    for (const vIdx of viralIdxs.slice(0, 3)) {
      blocks.push(renderViralBlockHtml(vIdx));
    }
    const reticIdxs = fractalData.getReticulationIndicesForNode(selectedFractalId);
    for (const rIdx of reticIdxs.slice(0, 3)) {
      blocks.push(renderReticulationBlockHtml(rIdx));
    }
    if (blocks.length > 0) {
      phyloEventSpotlightEl.innerHTML = blocks.join(
        '<hr style="border:none;border-top:1px solid rgba(148,163,184,0.18);margin:2px 0;" />',
      );
      wireSpotlightJumpButtons();
      return;
    }
  }

  phyloEventSpotlightEl.innerHTML =
    `<div class="phylo-spotlight-hint">` +
    `Click any <strong>thorny vine</strong>, <strong>spider-web silk strand</strong>, <strong>viral oak branch/bud</strong>, <strong>shelf fungus</strong>, <strong>wooden WGD burl</strong>, or <strong>ghost ILS filament</strong> to inspect whole-genome events. ` +
    `<strong>Clean bare wood</strong> = high gene concordance (gCF &ge;90%); <strong>heavy Spanish moss</strong> = lower confidence / rapid-radiation discordance.` +
    `</div>`;
}

function selectPhylogenomicEvent(
  ev: PhylogenomicSelection | null,
  focusCamera = true,
  focusNodeFallback?: number,
): void {
  selectedPhylogenomicEvent = ev;
  fractalEngine?.setPhylogenomicSelection(ev);
  renderPhylogenomicSpotlight();

  if (ev && !isMobileViewport()) {
    openRightTab('info');
  }

  if (ev && focusCamera && fractalEngine && !tree2d.isActive()) {
    // On mega fractal trees (59,000+ species), if the target host clade is currently collapsed inside
    // an unopened canopy bud, dive directly down to it so its vines/webs/burls/shelf fungi bloom live!
    if (focusNodeFallback !== undefined && !fractalEngine.getBranchWorldMid(focusNodeFallback)) {
      fractalEngine.startDiveToNode(focusNodeFallback);
    } else {
      const worldFocus = fractalEngine.getPhylogenomicEventWorldFocus(ev);
      if (worldFocus) {
        cameraRig.focusOrbitTarget(worldFocus.pos);
      } else if (focusNodeFallback !== undefined) {
        fractalEngine.startDiveToNode(focusNodeFallback);
      }
    }
  }
}

function renderPhylogenomicStoryChips(): void {
  phyloStoryChipsEl.innerHTML = '';
  if (!fractalData || !fractalData.hasPhylogenomics()) return;

  interface StoryHighlight {
    label: string;
    select: () => void;
  }

  const stories: StoryHighlight[] = [];
  const findRetic = (substr: string) =>
    fractalData!.reticulations.findIndex((r) => r.label.toLowerCase().includes(substr.toLowerCase()));
  const findViral = (substr: string) => {
    const q = substr.toLowerCase();
    return fractalData!.viralIntegrations.findIndex(
      (v) => v.label.toLowerCase().includes(q) || v.name.toLowerCase().includes(q),
    );
  };
  const findWgd = (substr: string) =>
    fractalData!.wgdEvents.findIndex((w) => w.label.toLowerCase().includes(substr.toLowerCase()));
  const findAlt = (nodeSubstr: string) =>
    fractalData!.altTopologies.findIndex((a) =>
      fractalData!.getDisplayName(a.node).toLowerCase().includes(nodeSubstr.toLowerCase()),
    );

  const addViralStory = (chipLabel: string, match: string) => {
    const idx = findViral(match);
    if (idx >= 0) {
      const ev = fractalData!.viralIntegrations[idx];
      stories.push({
        label: chipLabel,
        select: () => {
          fractalEngine?.setPhylogenomicSettings({
            showReticulations: true,
            reticulationFilter: 'all',
          });
          syncPhylogenomicToggleUI();
          if (ev.target !== null) selectFractalNode(ev.target, true);
          selectPhylogenomicEvent({ kind: 'viral', index: idx }, true, ev.target ?? undefined);
        },
      });
    }
  };

  const addReticStory = (chipLabel: string, match: string) => {
    const idx = findRetic(match);
    if (idx >= 0) {
      const ev = fractalData!.reticulations[idx];
      stories.push({
        label: chipLabel,
        select: () => {
          fractalEngine?.setPhylogenomicSettings({
            showReticulations: true,
            reticulationFilter: 'all',
          });
          syncPhylogenomicToggleUI();
          selectFractalNode(ev.to, true);
          selectPhylogenomicEvent({ kind: 'reticulation', index: idx }, true, ev.to);
        },
      });
    }
  };

  const addWgdStory = (chipLabel: string, match: string) => {
    const idx = findWgd(match);
    if (idx >= 0) {
      const ev = fractalData!.wgdEvents[idx];
      stories.push({
        label: chipLabel,
        select: () => {
          fractalEngine?.setPhylogenomicSettings({ showWgd: true });
          syncPhylogenomicToggleUI();
          selectFractalNode(ev.node, true);
          selectPhylogenomicEvent({ kind: 'wgd', index: idx }, true, ev.node);
        },
      });
    }
  };

  const addAltStory = (chipLabel: string, nodeSubstr: string) => {
    const idx = findAlt(nodeSubstr);
    if (idx >= 0) {
      const set = fractalData!.altTopologies[idx];
      stories.push({
        label: chipLabel,
        select: () => {
          fractalEngine?.setPhylogenomicSettings({ showGhostTrees: true });
          syncPhylogenomicToggleUI();
          selectFractalNode(set.node, true);
          selectPhylogenomicEvent({ kind: 'altTopology', index: idx }, true, set.node);
        },
      });
    }
  };

  // Curated highlights across all Phylogenomic datasets (only matches present in active dataset render!)
  addViralStory('⚡ RetroMyelin (2024)', 'retromyelin');
  addViralStory('🐝 Wasp Polydnavirus', 'bracovirus');
  addViralStory('🧬 Ancient Bornavirus', 'bornavirus');
  addViralStory('🦇 Ebola/Filovirus Fossil', 'filovirus');
  addViralStory('🦠 Giant Mimivirus', 'mimivirus');
  addViralStory('🍄 Polinton Giant TE', 'polinton');
  addViralStory('🧠 Arc Memory Virus', 'arc memory');
  addViralStory('🤰 Syncytin-1 Placenta', 'syncytin-1');
  addViralStory('🧬 Alu Tail Loss', 'tail loss');
  addViralStory('🧪 HERV-K Embryo Shield', 'herv-k');
  addViralStory('⏰ THE1B Birth Clock', 'birth-clock');
  addViralStory('🐨 Live Koala ERV', 'korv');
  addViralStory('🛡️ RAG1/2 Immunity', 'rag1/rag2');
  addViralStory('🦎 Lizard Syncytin-Mab1', 'syncytin-mab1');
  addViralStory('🛸 Space Invaders SPIN', 'space invaders');
  addReticStory('🪲 Whitefly Plant Gene', 'btpmat1');
  addReticStory('🐞 Aphid Fungal Pigment', 'carotenoid');
  addReticStory('🌿 Fern Neochrome', 'neochrome');
  addReticStory('🐟 Herring→Smelt Antifreeze', 'antifreeze');
  addReticStory('🔬 Rotifer 10% HGT', 'rotifer');
  addReticStory('🍠 Transgenic Sweet Potato', 'sweet potato');
  addReticStory('🌱 Dodder Host HGT', 'dodder');
  addReticStory('🦟 98% Autosome Swap', '98%');
  addReticStory('🦟 2La Inversion Flow', '2la');
  addReticStory('🐋 Blue × Fin Whale', 'blue × fin');
  addReticStory('🐋 Humpback × Gray', 'humpback');
  addReticStory('🦄 Narluga Hybrid', 'narluga');
  addReticStory('🐒 Baboon Introgression', 'baboon');
  addReticStory('🐵 Macaque Hybrid', 'macaque');
  addReticStory('🐠 Tanganyika Swarm', 'tanganyika');
  addReticStory('🐠 Malawi Hybridization', 'malawi');
  addReticStory('🍓 Strawberry 8n', 'octoploid strawberry');
  addReticStory('⚡ Mitochondria', 'mitochondria');
  addReticStory('🌿 Chloroplasts', 'chloroplast');
  addReticStory('🦴 Neanderthal 2%', 'neanderthal introgression');
  addReticStory('🏔️ Tibetan EPAS1', 'epas1');
  addReticStory('👻 African Ghost DNA', 'african ghost');
  addReticStory('👧 Denny F1 Hybrid', 'denny');
  addReticStory('🐄 BovB Snake→Cow', 'bovb');
  addReticStory('🐦 Darwin Finch Beak', 'beak gene');
  addReticStory('🍊 Sweet Orange Hybrid', 'pomelo → sweet orange');
  addReticStory('🍋 Lemon Hybrid', 'citron × bitter orange');
  addReticStory('🌾 Bread Wheat 6n', 'd-genome goatgrass');
  addReticStory('☕ Arabica Coffee 4n', 'arabica coffee');
  addReticStory('🍺 Lager Yeast Hybrid', 'lager yeast');
  addReticStory('🦋 Heliconius Mimicry', 'optix');
  addReticStory('🐟 Victoria Cichlid Swarm', '500 lake victoria');
  addReticStory('🦁 Lion → Jaguar DNA', 'lion → jaguar');
  addReticStory('🐺 Black Wolf Coat', 'black coat');
  addReticStory('🐻‍❄️ Polar → Brown Bear', 'polar → brown bear');
  addReticStory('🐕 Boxer → Bull Terrier', 'bull terrier');
  addReticStory('🐕 Wolf → Arctic Sled', 'arctic sled');
  addReticStory('🗣️ Norman French → English', 'norman french');
  addReticStory('⚔️ Old Norse → English', 'old norse');
  addReticStory('🤒 2009 Flu Reassortment', 'triple-reassortant');
  addReticStory('🦠 SARS-CoV-2 Spike Recomb', 'sars-cov-2');
  addReticStory('🛰️ Sputnik Virophage', 'sputnik');
  addReticStory('🛡️ Mavirus Defense', 'mavirus');
  addReticStory('🧬 Polinton ↔ Virophage', 'polinton');
  addReticStory('🐵 SIVcpz → HIV-1', 'sivcpz');
  addReticStory('🐝 Baculovirus ↔ Bracovirus', 'pif');

  addWgdStory('🪵 2R Vertebrate WGD', '2r');
  addWgdStory('🪵 γ Core Eudicot 3×', 'core eudicot');
  addWgdStory('🪵 K-Pg Plant Burst', 'k-pg');
  addWgdStory('🪵 Strawberry 8n WGD', 'strawberry');
  addWgdStory('🪵 Bread Wheat 6n WGD', 'bread wheat');
  addWgdStory('🪵 Xenopus 4n WGD', 'xenopus');
  addWgdStory('🪵 4R Salmon WGD', '4r salmonid');

  addAltStory('🦟 Anopheles X-vs-Auto (12%)', 'gambiae complex');
  addAltStory('🌸 Mesangiosperm Root (41%)', 'mesangiospermae');
  addAltStory('🐋 Baleen Whale ILS (42%)', 'mysticeti');
  addAltStory('🐠 Tanganyika Burst (38%)', 'tanganyika');
  addAltStory('🐒 Baboon/Macaque ILS (46%)', 'cercopithecini');
  addAltStory('🦍 Ape ILS (70/15/15%)', 'homininae');
  addAltStory('🐦 K-Pg Bird Burst (36%)', 'neoaves');
  addAltStory('🐘 Placental Root (44%)', 'placentalia');
  addAltStory('🦁 Big-Cat ILS (48%)', 'panthera');
  addAltStory('🦋 Heliconius ILS (50%)', 'heliconius');
  addAltStory('🤒 Flu Reassortment (34%)', 'orthomyxoviridae');
  addAltStory('🦠 Sarbecovirus Mosaic (42%)', 'coronaviridae');
  addAltStory('🧬 Giant Virus Chimera (48%)', 'nucleocytoviricota');

  for (const s of stories.slice(0, 12)) {
    const btn = document.createElement('button');
    btn.type = 'button';
    btn.className = 'phylo-story-chip';
    btn.textContent = s.label;
    btn.addEventListener('click', () => {
      for (const sibling of phyloStoryChipsEl.children) {
        sibling.classList.remove('active');
      }
      btn.classList.add('active');
      s.select();
    });
    phyloStoryChipsEl.appendChild(btn);
  }
}

function syncPhylogenomicToggleUI(): void {
  const settings = fractalEngine?.getPhylogenomicSettings();
  phyloToggleMossBtn.classList.toggle('active', colorMode === 'moss');
  if (!settings) return;
  phyloToggleReticsBtn.classList.toggle('active', settings.showReticulations);
  phyloToggleWgdBtn.classList.toggle('active', settings.showWgd);
  phyloToggleGhostsBtn.classList.toggle('active', settings.showGhostTrees);
  for (const btn of phyloFilterBtns) {
    btn.classList.toggle('active', btn.dataset.reticFilter === settings.reticulationFilter);
  }
}

function syncPhylogenomicsCard(): void {
  const show = Boolean(fractalData && fractalData.hasPhylogenomics());
  phylogenomicsSectionEl.classList.toggle('hidden', !show);
  selectedPhylogenomicEvent = null;
  hoveredPhylogenomicEvent = null;
  if (!show || !fractalData) return;

  const badgeParts: string[] = [];
  if (fractalData.reticulations.length > 0) badgeParts.push(`${fractalData.reticulations.length} vines`);
  if (fractalData.viralIntegrations.length > 0) badgeParts.push(`${fractalData.viralIntegrations.length} viral`);
  if (fractalData.wgdEvents.length > 0) badgeParts.push(`${fractalData.wgdEvents.length} WGDs`);
  if (fractalData.altTopologies.length > 0) badgeParts.push(`${fractalData.altTopologies.length} ILS`);
  phyloGenomicsBadgeEl.textContent = badgeParts.join(' · ');
  syncPhylogenomicToggleUI();
  renderPhylogenomicStoryChips();
  renderPhylogenomicSpotlight();
}

function renderSourcesTab(): void {
  const isPhylo = Boolean(fractalData && fractalData.hasPhylogenomics());
  guidePhylogenomicBlockEl.classList.toggle('hidden', !isPhylo);
  guideModeBadgeEl.textContent = isPhylo ? 'Whole-Genome Phylogenomics' : '3D Phylogeny';

  const fallbackTitle = fractalData?.title ?? currentRootClade?.name ?? 'Loaded Tree';
  const fallbackSource = fractalData?.source ?? '';
  const bundle = getDatasetSources(currentDatasetUrl, fallbackTitle, fallbackSource);

  sourcesDatasetTitleEl.textContent = fallbackTitle;
  sourcesOverviewEl.textContent = bundle.overview;
  sourcesCountBadgeEl.textContent = `${bundle.citations.length} ${bundle.citations.length === 1 ? 'ref' : 'refs'}`;

  sourcesListEl.innerHTML = bundle.citations
    .map((c) => {
      const linkHtml = c.url
        ? `<a class="source-link" href="${escapeHtml(c.url)}" target="_blank" rel="noopener noreferrer">Read paper / source &nearr;</a>`
        : '';
      const noteHtml = c.note ? `<div class="source-note">${escapeHtml(c.note)}</div>` : '';
      return (
        `<article class="source-item">` +
        `<div class="source-authors">${escapeHtml(c.authors)} (${escapeHtml(c.year)})</div>` +
        `<div class="source-title">${escapeHtml(c.title)}</div>` +
        noteHtml +
        `<div class="source-meta"><span>${escapeHtml(c.venue)}</span>${linkHtml}</div>` +
        `</article>`
      );
    })
    .join('');
}

function configureTimeTravelForData(data: FractalTreeData | null): void {
  closeTimeTravelBar();
  const supportsTime =
    data !== null &&
    data.ageMa !== null &&
    data.maxAgeMa > 5 &&
    (data.hasRealDates || data.distanceUnit === 'ma');
  timeTravelToggleBtn.classList.toggle('hidden', !supportsTime);
  if (supportsTime && data) {
    const maxMa = Math.ceil(data.maxAgeMa);
    timeSliderEl.max = String(maxMa);
    timeSliderEl.step = maxMa <= 25 ? '0.1' : '1';
    timeSliderEl.value = '0';
  }
}

// Ant Mode Controller
function renderForkOptions(options: ForkOption[] | null): void {
  lastForkOptions = options;
  if (!options || options.length === 0) {
    antForkBarEl.classList.add('hidden');
    antForkOptionsEl.innerHTML = '';
    return;
  }

  antForkOptionsEl.innerHTML = '';
  options.forEach((opt, idx) => {
    const isHinted = questGame.active && questGame.hintedBranchId === opt.id;
    const btn = document.createElement('button');
    btn.type = 'button';
    btn.className = `fork-chip ${opt.isAimed ? 'aimed' : ''} ${opt.isHighlighted ? 'previewed' : ''} ${isHinted ? 'hinted' : ''}`;
    btn.title = opt.isHighlighted
      ? `Click or press ${idx + 1} to clear highlight`
      : `Click or press ${idx + 1} to highlight ${opt.name} on the tree`;

    const keySpan = document.createElement('span');
    keySpan.className = 'chip-key';
    keySpan.textContent = isHinted ? '★' : String(idx + 1);
    btn.appendChild(keySpan);

    const nameSpan = document.createElement('span');
    nameSpan.textContent = opt.name;
    btn.appendChild(nameSpan);

    if (!opt.isLeaf && opt.leafCount > 1) {
      const countSpan = document.createElement('span');
      countSpan.className = 'chip-count';
      countSpan.textContent =
        opt.leafCount >= 1000 ? `${(opt.leafCount / 1000).toFixed(1)}k` : String(opt.leafCount);
      btn.appendChild(countSpan);
    }

    btn.addEventListener('click', () => antController.toggleHighlightForkBranch(opt.id));
    antForkOptionsEl.appendChild(btn);
  });

  antForkBarEl.classList.remove('hidden');
}

function getWikiContextForDataset(): WikiContext {
  if (fractalData) {
    const lowerTitle = fractalData.title.toLowerCase();
    if (fractalData.unitLabel === 'genera') {
      if (lowerTitle.includes('pterosaur')) return 'pterosaur';
      if (lowerTitle.includes('trilobite')) return 'trilobite';
      return 'dinosaur';
    }
    if (fractalData.unitLabel === 'breeds') return 'dog';
    if (fractalData.unitLabel === 'strains') return 'yeast';
    if (fractalData.unitLabel === 'cultivars') return 'citrus';
    if (fractalData.unitLabel === 'scripts') return 'script';
    if (fractalData.unitLabel === 'languages') return 'language';
    if (fractalData.unitLabel === 'words') return 'word';
    return 'biology';
  }
  return 'biology';
}

function isBiologicalDataset(): boolean {
  if (fractalData) {
    return !['words', 'languages', 'scripts'].includes(fractalData.unitLabel);
  }
  return !/etymology|language|writing-system/i.test(currentDatasetUrl);
}

function getLineageNamesForBranch(branchId: number): string[] {
  const names: string[] = [];
  if (isFractalMode() && fractalData) {
    const ancIds = fractalData.getAncestors(branchId);
    for (let i = ancIds.length - 1; i >= 0; i--) {
      const id = ancIds[i];
      const sci = fractalData.names[id];
      if (sci) names.push(sci);
      const common = fractalData.getCommonName(id);
      if (common) names.push(common);
    }
  } else if (trees[0]) {
    let cur = trees[0].branches.get(branchId)?.clade ?? null;
    while (cur) {
      if (cur.name) names.push(cur.name);
      cur = cur.parent;
    }
  }
  return names;
}

function syncAntAncestorAvatar(branchId: number): void {
  const lineage = getLineageNamesForBranch(branchId);
  const { info, changed } = antController.setAncestorAvatar(lineage, isBiologicalDataset());
  antAvatarEmojiEl.textContent = info.emoji;
  if (info.matchedClade) {
    antAvatarTextEl.innerHTML = `<strong>${escapeHtml(info.label)}</strong> · ${escapeHtml(info.matchedClade)} ancestor`;
  } else {
    antAvatarTextEl.textContent = info.label;
  }
  if (changed) {
    antAvatarBadgeEl.classList.remove('evolved');
    void antAvatarBadgeEl.offsetWidth;
    antAvatarBadgeEl.classList.add('evolved');
    if (antAvatarPulseTimer !== null) window.clearTimeout(antAvatarPulseTimer);
    antAvatarPulseTimer = window.setTimeout(() => {
      antAvatarBadgeEl.classList.remove('evolved');
      antAvatarPulseTimer = null;
    }, 650);
  }
}

const antController = new AntController(camera, canvas, {
  onEnterBranch: (branch) => {
    syncAntAncestorAvatar(branch.id);
    if (isFractalMode()) {
      if (fractalData?.isStreaming) {
        // Proactively stream full sibling sets for current branch and its children so forks are genuine!
        handleStreamExpand(branch.id);
        for (const cid of fractalData.getChildren(branch.id).slice(0, 6)) {
          if (fractalData.needsStreaming(cid)) {
            handleStreamExpand(cid);
          }
        }
      }
      selectFractalNode(branch.id);
    } else if (trees[0]) {
      const rec = trees[0].branches.get(branch.id);
      if (rec) selectClade(rec.clade);
    }
    if (questGame.active) {
      updateQuestProgressUi(branch.id);
    }
  },
  onReachLeaf: (branch) => {
    if (questGame.active && questGame.target && branch.id === questGame.target.id) {
      updateQuestProgressUi(branch.id);
    } else {
      showToast(`Ant reached ${branch.name}!`);
    }
  },
  onForkOptionsChange: renderForkOptions,
  onHighlightForkBranch: (branchId) => {
    antPreviewBranchId = branchId;
    if (isFractalMode()) {
      fractalEngine?.setPreviewPath(branchId);
      if (!antController.isActive()) return;
      if (branchId !== null) {
        selectFractalNode(branchId);
      } else {
        const antBranchId = antController.getCurrentBranchId();
        if (selectedFractalId !== antBranchId) {
          selectFractalNode(antBranchId);
        }
      }
    } else {
      refreshClassicHighlights();
      if (!antController.isActive() || !trees[0]) return;
      if (branchId !== null) {
        const rec = trees[0].branches.get(branchId);
        if (rec) selectClade(rec.clade);
      } else {
        const antBranchId = antController.getCurrentBranchId();
        if (selectedClade?.id !== antBranchId) {
          const rec = trees[0].branches.get(antBranchId);
          if (rec) selectClade(rec.clade);
        }
      }
    }
  },
});
scene.add(antController.group);

function syncAntAdapter(): void {
  if (fractalEngine) {
    antController.setAdapter(fractalEngine.createCrawlAdapter());
  } else if (trees[0]) {
    antController.setAdapter(trees[0].createCrawlAdapter());
  } else {
    antController.setAdapter(null);
  }
}

// Unified Orbit + Free-Fly + Ant Camera Rig
const cameraRig = new CameraRig(camera, canvas, {
  onModeChange: (mode: CameraMode) => {
    modeOrbitBtn.classList.toggle('active', mode === 'orbit');
    modeFlyBtn.classList.toggle('active', mode === 'fly');
    modeAntBtn.classList.toggle('active', mode === 'ant');
    guessFlyBtn.classList.toggle('active', mode === 'fly');
    guessFlyBtn.textContent = mode === 'fly' ? '🔄 Orbit View' : '🦋 Free Fly';
    mModeOrbitBtn.classList.toggle('active', mode === 'orbit');
    mModeFlyBtn.classList.toggle('active', mode === 'fly');
    mModeAntBtn.classList.toggle('active', mode === 'ant');
    document.body.classList.toggle('ant-active', mode === 'ant');
    document.body.classList.toggle('fly-active', mode === 'fly');
    mobileAntControlsEl.classList.toggle('hidden', mode !== 'ant');
    mobileFlyControlsEl.classList.toggle('hidden', mode !== 'fly');
    flyHintEl.classList.toggle('hidden', mode !== 'fly' || cameraRig.isPointerLocked || isTouchDevice());
    antHintEl.classList.toggle('hidden', mode !== 'ant' || isTouchDevice());
    antAvatarBadgeEl.classList.toggle('hidden', mode !== 'ant');
    crosshairEl.classList.toggle('visible', mode === 'fly' && cameraRig.isPointerLocked);
    hoverTooltipEl.classList.toggle('crosshair-mode', mode === 'fly');
    dragonflyAvatar.setActive(mode === 'fly');
    if (mode === 'fly' && (isTouchDevice() || isMobileViewport())) {
      showToast('Dragonfly Mode — Use D-Pad & Up/Down to fly, drag screen to steer');
    } else if (mode !== 'fly') {
      cameraRig.clearVirtualFlyKeys();
    }

    if (mode === 'ant') {
      clearHover();
      fractalEngine?.cancelDive();
      if (fractalEngine) {
        fractalEngine.resetToRoot();
      }
      syncAntAdapter();
      antController.setActive(true);
      syncAntAncestorAvatar(antController.getCurrentBranchId());
      showToast(
        isTouchDevice() || isMobileViewport()
          ? 'Ant Mode — Use D-Pad to crawl, drag screen to look, pinch to zoom'
          : 'Ant Mode — W/S crawl, A/D steer, 1–5 highlight path',
      );
    } else {
      antController.clearVirtualKeys();
      antController.setActive(false);
      if (questGame.active && !questGame.won && questGame.playMode === 'ant') stopSpeciesHunt();
    }
    updateSelectionIndicator();
  },
  onPointerLockChange: (locked) => {
    crosshairEl.classList.toggle('visible', locked);
    flyHintEl.classList.toggle('hidden', locked || cameraRig.getMode() !== 'fly');
    if (locked) {
      searchResultsEl.classList.add('hidden');
      searchInput.blur();
    } else {
      clearHover();
    }
  },
  onManualInput: () => {
    fractalEngine?.cancelDive();
    fractalEngine?.cancelVictoryZoomOut();
  },
  onPickAtNdc: (ndc) => {
    if (isFractalMode()) {
      const hit = raycastFractalSceneHit(ndc);
      if (hit !== null) {
        if (hit.kind === 'phylogenomic') {
          selectPhylogenomicEvent(hit.event, false);
          cameraRig.focusOrbitTarget(hit.point);
        } else {
          selectFractalNode(hit.id);
          const tip = fractalEngine?.getBranchWorldTip(hit.id);
          if (tip) cameraRig.focusOrbitTarget(tip.pos);
        }
      }
    } else {
      const clade = raycastClassic(ndc);
      if (clade) selectClade(clade);
    }
  },
  onDoubleClickAtNdc: (ndc) => {
    if (!isFractalMode() || !fractalEngine) return;
    const hit = raycastFractalSceneHit(ndc);
    if (!hit) return;
    if (hit.kind === 'phylogenomic') {
      selectPhylogenomicEvent(hit.event, false);
      const focus = fractalEngine.getPhylogenomicEventWorldFocus(hit.event) ?? {
        pos: hit.point.clone(),
        radius: 14,
      };
      const viewDir = new THREE.Vector3().subVectors(camera.position, focus.pos);
      if (viewDir.lengthSq() < 1e-3) viewDir.set(0.3, 0.25, 1.0);
      viewDir.normalize();
      const dist = THREE.MathUtils.clamp(focus.radius * 2.4, 22, 110);
      const dest = focus.pos.clone().addScaledVector(viewDir, dist);
      dest.y = Math.max(dest.y, 4.5);
      cameraRig.flyTo(dest, focus.pos);
    } else {
      selectFractalNode(hit.id);
      fractalEngine.startDiveToNode(hit.id);
    }
  },
  onZoomTargetAtNdc: (ndc) => {
    if (isFractalMode() && fractalEngine) {
      const hit = raycastFractalSceneHit(ndc);
      if (hit) {
        if (hit.kind === 'phylogenomic') return hit.point;
        const tip = fractalEngine.getBranchWorldTip(hit.id);
        return tip ? tip.pos : hit.point;
      }
      // Forgiving magnetic lock onto the closest bud/branch near the cursor ray
      raycaster.setFromCamera(ndc, camera);
      const near = fractalEngine.findClosestPointToRay(raycaster.ray);
      return near ? near.point : null;
    }
    return null;
  },
  getFlySpeedScale: () => {
    if (!isFractalMode() || !fractalEngine) return 1.0;
    const nearest = fractalEngine.getNearestDistance(camera.position);
    return THREE.MathUtils.clamp(nearest / 70, 0.30, 1.55);
  },
  getMinGroundY: (x, z) => {
    const gy = environment.getWorldGroundHeight(x, z);
    return gy !== null ? gy + 3.4 : null;
  },
  onHoverAtNdc: (ndc, clientX, clientY) => {
    if (!ndc) {
      clearHover();
      return;
    }
    if (isFractalMode()) {
      const hit = raycastFractalSceneHit(ndc);
      if (hit && hit.kind === 'phylogenomic') {
        setHoveredFractal(null, clientX, clientY);
        setHoveredPhylogenomic(hit.event, clientX, clientY);
      } else {
        if (hoveredPhylogenomicEvent !== null) {
          hoveredPhylogenomicEvent = null;
          fractalEngine?.setPhylogenomicHover(null);
        }
        setHoveredFractal(hit ? hit.id : null, clientX, clientY);
      }
    } else {
      const clade = raycastClassic(ndc);
      setHoveredClassic(clade, clientX, clientY);
    }
  },
  onRegenerate: () => {
    currentSeed = randomSeed();
    seedInput.value = String(currentSeed);
    if (fractalEngine) {
      fractalEngine.setSeed(currentSeed);
      frameFractalFocus();
    } else {
      rebuildPrimaryTree();
    }
    syncUrl();
  },
  onPlantSubtree: () => {
    if (isFractalMode()) {
      showToast('Plant Subtree is for single-tree datasets — double-click any bud to dive in!');
      return;
    }
    plantSubtree();
  },
  onJumpToSelected: () => {
    if (isFractalMode()) {
      if (selectedFractalId !== null && fractalEngine) {
        fractalEngine.startDiveToNode(selectedFractalId);
      }
    } else {
      jumpToClade(selectedClade);
    }
  },
});

function clearHover(): void {
  if (hoveredClade !== null) {
    hoveredClade = null;
    refreshClassicHighlights();
  }
  if (hoveredFractalId !== null) {
    hoveredFractalId = null;
    fractalEngine?.setHover(null);
  }
  if (hoveredPhylogenomicEvent !== null) {
    hoveredPhylogenomicEvent = null;
    fractalEngine?.setPhylogenomicHover(null);
  }
  hoverTooltipEl.classList.add('hidden');
  canvas.style.cursor = cameraRig.getMode() === 'orbit' ? 'grab' : 'default';
}

function setHoveredPhylogenomic(
  ev: PhylogenomicSelection,
  clientX: number,
  clientY: number,
): void {
  hoveredPhylogenomicEvent = ev;
  fractalEngine?.setPhylogenomicHover(ev);
  if (!fractalData) return;

  let text = '';
  if (ev.kind === 'reticulation') {
    const r = fractalData.reticulations[ev.index];
    if (r) {
      text = `🧬 ${r.label} · ${fractalData.getDisplayName(r.from)} → ${fractalData.getDisplayName(r.to)} · click to inspect`;
    }
  } else if (ev.kind === 'viral') {
    const v = fractalData.viralIntegrations[ev.index];
    if (v) {
      if (v.target === null) {
        text = `🦠 ${v.label} · ${v.name} (Exogenous) · click to inspect`;
      } else {
        const icon =
          v.kind === 'dnaTransposon' ? '🍄' : v.kind === 'retroelement' || v.kind === 'transposon' ? '🕸️' : '🕸️';
        const suffix = v.kind === 'dnaTransposon' ? ' (Shelf Fungus)' : '';
        text = `${icon} ${v.label} · ${v.name}${suffix} → ${fractalData.getDisplayName(v.target)} · click to inspect`;
      }
    }
  } else if (ev.kind === 'viralClade') {
    const info = fractalEngine?.getViralCladeInfo(ev.index);
    if (info) {
      text = `🌳 ${info.name} · ${info.viralIndices.length} viral integration${info.viralIndices.length === 1 ? '' : 's'} · click to focus & inspect`;
    }
  } else if (ev.kind === 'wgd') {
    const w = fractalData.wgdEvents[ev.index];
    if (w) {
      text = `🪵 ${w.label} · ${fractalData.getDisplayName(w.node)} · click to inspect`;
    }
  } else if (ev.kind === 'altTopology') {
    const a = fractalData.altTopologies[ev.index];
    if (a) {
      const sub = ev.altSubIndex !== undefined ? a.alternatives[ev.altSubIndex] : a.alternatives[0];
      text = `👻 ${sub ? sub.label : `${fractalData.getDisplayName(a.node)} ILS (gCF ${a.primaryPct}%)`} · click to inspect`;
    }
  }
  if (text) showHoverTooltip(text, clientX, clientY);
}

function setHoveredClassic(clade: Clade | null, clientX: number, clientY: number): void {
  if (clade !== hoveredClade) {
    hoveredClade = clade;
    refreshClassicHighlights();
  }
  if (clade) {
    const title = clade.name || 'Unnamed clade';
    const sub = clade.children.length === 0 ? 'species' : `${clade.leafCount} species`;
    showHoverTooltip(`${title} · ${sub}`, clientX, clientY);
  } else {
    hoverTooltipEl.classList.add('hidden');
    canvas.style.cursor = cameraRig.getMode() === 'orbit' ? 'grab' : 'default';
  }
}

function setHoveredFractal(id: number | null, clientX: number, clientY: number): void {
  if (id !== hoveredFractalId) {
    hoveredFractalId = id;
    fractalEngine?.setHover(id);
  }
  if (id !== null && fractalData) {
    const title = fractalData.getDisplayName(id);
    const leaves = fractalData.leafCounts[id];
    const ageMa = fractalData.getAgeMa(id);
    const ageTag = ageMa !== null && ageMa > 0.05 ? ` · ~${formatMa(ageMa)}` : '';
    const sub = fractalData.isLeaf(id)
      ? `${fractalData.unitSingular}${ageTag}`
      : `${leaves.toLocaleString()} ${fractalData.unitLabel}${ageTag} · double-click to dive`;
    showHoverTooltip(`${title} · ${sub}`, clientX, clientY);
  } else {
    hoverTooltipEl.classList.add('hidden');
    canvas.style.cursor = cameraRig.getMode() === 'orbit' ? 'grab' : 'default';
  }
}

function showHoverTooltip(text: string, clientX: number, clientY: number): void {
  hoverTooltipEl.textContent = text;
  hoverTooltipEl.style.left = `${clientX}px`;
  hoverTooltipEl.style.top = `${clientY}px`;
  hoverTooltipEl.classList.remove('hidden');
  canvas.style.cursor = cameraRig.getMode() === 'orbit' ? 'pointer' : 'default';
}

// Geological Era & Time-Altitude Badge
function updateGeoEraBadge(ageMa: number | null): void {
  if (ageMa === null) {
    geoEraBadge.classList.add('hidden');
    return;
  }
  const p = getGeologicalPeriod(ageMa);
  geoEraDot.style.background = p.color;
  geoEraDot.style.color = p.color;
  geoEraBadge.style.borderColor = `${p.color}88`;
  geoEraText.textContent = `${p.period} · ${formatMa(ageMa)}`;
  geoEraBadge.title = `${p.era} Era — ${p.period} (${p.tagline})`;
  geoEraBadge.classList.remove('hidden');
}

// Fractal Status & Breadcrumb HUD
function updateFractalHud(status: FractalStatus): void {
  fractalZoomBadge.textContent = `Zoom ${formatZoomScale(status.zoomScale)}`;
  fractalLiveBadge.textContent = `${status.activeBranchCount} live branches`;
  if (selectedFractalId === null && !antController.isActive()) {
    updateGeoEraBadge(status.focusAgeMa);
  }

  // Keep the meadow ground & root scenery locked to the true tree base through shallow rebases;
  // only hide once zoomed far up into the deep fractal canopy where the ground is miles below.
  const atRoot = status.zoomDepth === 0;
  if (fractalEngine) {
    const rootTf = fractalEngine.getRootWorldTransform();
    const showGround = rootTf.scale <= 14 && rootTf.offset.length() <= 4000;
    environment.setGroundTransform(rootTf.offset, rootTf.scale, showGround);
    environment.setMeadowPropsVisible(showGround);
  } else {
    environment.resetGroundTransform();
  }
  cameraRig.setFreeOrbitPolar(!atRoot);

  // Render clickable ancestor breadcrumbs
  fractalBreadcrumbsEl.innerHTML = '';
  const crumbs = status.breadcrumbs.slice(-6); // keep bar tidy on deep dives
  if (status.breadcrumbs.length > 6) {
    const dots = document.createElement('span');
    dots.className = 'crumb-sep';
    dots.textContent = '… ›';
    fractalBreadcrumbsEl.appendChild(dots);
  }

  crumbs.forEach((c, idx) => {
    if (idx > 0) {
      const sep = document.createElement('span');
      sep.className = 'crumb-sep';
      sep.textContent = '›';
      fractalBreadcrumbsEl.appendChild(sep);
    }
    const btn = document.createElement('button');
    btn.type = 'button';
    btn.className = `crumb-btn ${idx === crumbs.length - 1 ? 'current' : ''}`;
    btn.textContent = c.name;
    btn.title = `Focus ${c.name}`;
    btn.addEventListener('click', () => {
      if (!fractalEngine) return;
      fractalEngine.jumpFocusToNode(c.id);
      selectFractalNode(c.id);
      frameFractalFocus();
    });
    fractalBreadcrumbsEl.appendChild(btn);
  });
}

function computeFractalOverviewCamera(): { pos: THREE.Vector3; target: THREE.Vector3 } {
  if (fractalEngine) {
    fractalEngine.group.updateWorldMatrix(true, true);
    const box = new THREE.Box3();
    for (const child of fractalEngine.group.children) {
      // Frame tightly around branch meshes (exclude sprites & foliage puffs from inflating distance)
      if (child instanceof THREE.Mesh && child.userData.isBranch) {
        box.expandByObject(child);
      }
    }
    if (!box.isEmpty()) {
      const center = new THREE.Vector3();
      const size = new THREE.Vector3();
      box.getCenter(center);
      box.getSize(size);

      // Leave modest headroom for top HUD bar while keeping the tree large, bold, and crisp
      const target = new THREE.Vector3(center.x, center.y + size.y * 0.05, center.z);
      const vFovRad = THREE.MathUtils.degToRad(camera.fov);
      const hFovRad = 2 * Math.atan(Math.tan(vFovRad * 0.5) * camera.aspect);
      const horizSpan = Math.max(size.x, size.z);
      const isForestOverview = Boolean(fractalData?.isForest && fractalEngine.getFocusRootId() === 0);
      const distV = (size.y * (isForestOverview ? 0.68 : 0.62)) / Math.tan(vFovRad * 0.5);
      const distH = (horizSpan * (isForestOverview ? 0.56 : 0.74)) / Math.tan(hFovRad * 0.5);
      const maxDist = isForestOverview ? 860 : 540;
      const dist = THREE.MathUtils.clamp(Math.max(distV, distH, 165), 180, maxDist);
      const pos = isForestOverview
        ? new THREE.Vector3(
            target.x + dist * 0.14,
            target.y + Math.max(size.y * 0.24, dist * 0.24),
            target.z + dist * 0.96,
          )
        : new THREE.Vector3(
            target.x + dist * 0.28,
            target.y + size.y * 0.10,
            target.z + dist * 0.96,
          );
      return { pos, target };
    }
  }
  return {
    pos: new THREE.Vector3(85, 138, 310),
    target: new THREE.Vector3(0, 108, 0),
  };
}

function frameFractalFocus(): void {
  const { pos, target } = computeFractalOverviewCamera();
  cameraRig.orbit.target.copy(target);
  camera.position.copy(pos);
  camera.lookAt(cameraRig.orbit.target);
  if (cameraRig.getMode() === 'orbit') cameraRig.orbit.update();
}

function flyToFractalOverview(): void {
  const { pos, target } = computeFractalOverviewCamera();
  cameraRig.flyTo(pos, target);
}

// Classic Branch Highlight Engine
function refreshClassicHighlights(): void {
  for (const t of trees) {
    for (const rec of t.branches.values()) {
      rec.mesh.material = rec.baseMaterial;
    }
  }
  const primaryTree = trees[0];
  if (!primaryTree) return;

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
      mrcaBeaconGroup.position.copy(mrcaRec.midPos).add(primaryTree.group.position);
      mrcaBeaconGroup.scale.setScalar(Math.max(1.4, mrcaRec.endRadius * 1.15));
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

  if (antPreviewBranchId !== null && antPreviewBranchId !== selectedClade?.id) {
    const previewRec = primaryTree.branches.get(antPreviewBranchId);
    if (previewRec) {
      for (const desc of getDescendants(previewRec.clade)) {
        const dRec = primaryTree.branches.get(desc.id);
        if (dRec) dRec.mesh.material = hoverMat;
      }
      previewRec.mesh.material = mrcaAMat;
    }
  }

  if (hoveredClade && hoveredClade.id !== selectedClade?.id) {
    for (const t of trees) {
      const rec = t.branches.get(hoveredClade.id);
      if (rec) rec.mesh.material = hoverMat;
    }
  }
}

// Wikipedia Info Drawer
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

let currentNodeGloss: string | null = null;

function renderWikiState(state: 'empty' | 'loading' | 'none' | WikiSummary, cladeName?: string): void {
  wikiCardEl.innerHTML = '';

  if (currentNodeGloss) {
    const glossEl = document.createElement('div');
    glossEl.className = 'wiki-gloss-callout';
    glossEl.textContent = currentNodeGloss;
    wikiCardEl.appendChild(glossEl);
  }

  if (state === 'empty') {
    if (!currentNodeGloss) {
      wikiCardEl.innerHTML =
        '<div class="wiki-empty">Select any branch or leaf to view its summary and photo.</div>';
    }
    return;
  }
  if (state === 'loading') {
    const el = document.createElement('div');
    el.className = 'wiki-empty';
    el.innerHTML = `Fetching Wikipedia summary for <strong>${escapeHtml(cladeName ?? '')}</strong>…`;
    wikiCardEl.appendChild(el);
    return;
  }
  if (state === 'none') {
    const el = document.createElement('div');
    el.className = 'wiki-empty';
    el.innerHTML = `No Wikipedia article found for <strong>${escapeHtml(cladeName || 'this item')}</strong>.`;
    wikiCardEl.appendChild(el);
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

function loadWikiByName(name: string | null, gloss: string | null = null): void {
  currentNodeGloss = gloss;
  if (wikiAbort) {
    wikiAbort.abort();
    wikiAbort = null;
  }
  if (!name) {
    renderWikiState('empty');
    return;
  }

  const controller = new AbortController();
  wikiAbort = controller;
  renderWikiState('loading', name);

  void fetchWikiSummary(name, controller.signal, getWikiContextForDataset())
    .then((summary) => {
      if (controller.signal.aborted) return;
      renderWikiState(summary ?? 'none', name);
    })
    .catch(() => {
      // Aborted or offline
    });
}

// Live indicator linking the Info panel to its exact highlighted 3D branch & halo ring
function updateSelectionIndicator(): void {
  const inAnt = antController.isActive();
  const antBranchId = antController.getCurrentBranchId();

  if (isFractalMode() && fractalData && fractalEngine) {
    if (selectedFractalId === null) {
      wikiSourcePillEl.classList.add('hidden');
      selectionRingGroup.visible = false;
      return;
    }

    const displayName = fractalData.getDisplayName(selectedFractalId);
    const directName = fractalData.names[selectedFractalId];
    const fallbackName = !directName
      ? fractalData.names[fractalData.getNearestNamedAncestor(selectedFractalId)]
      : null;
    const labelWithWiki =
      fallbackName && fallbackName !== displayName
        ? `${displayName} (info: ${fallbackName})`
        : displayName;

    const isOnAntBranch = inAnt && selectedFractalId === antBranchId;
    if (inAnt) {
      wikiSourceTextEl.textContent = isOnAntBranch
        ? `On branch: ${labelWithWiki}`
        : `Viewing: ${labelWithWiki}`;
      wikiSourceBackBtn.classList.toggle('hidden', isOnAntBranch);
    } else {
      wikiSourceTextEl.textContent = `Gold highlight: ${labelWithWiki}`;
      wikiSourceBackBtn.classList.add('hidden');
    }
    wikiSourcePillEl.title = `Highlighted in gold with glowing collar ring on the 3D tree: ${labelWithWiki}`;
    wikiSourcePillEl.classList.remove('hidden');

    const mid = fractalEngine.getBranchWorldMid(selectedFractalId);
    if (mid && !activeFractalMrca) {
      selectionRingGroup.position.copy(mid.pos);
      selectionRingGroup.quaternion.setFromUnitVectors(RING_Z_AXIS, mid.tangent);
      selectionRingGroup.scale.setScalar(Math.max(0.35, mid.radius));
      selectionRingGroup.visible = true;
    } else {
      selectionRingGroup.visible = false;
    }
    return;
  }

  if (selectedClade && trees[0]) {
    const name = selectedClade.name || `Clade #${selectedClade.id}`;
    const isOnAntBranch = inAnt && selectedClade.id === antBranchId;
    if (inAnt) {
      wikiSourceTextEl.textContent = isOnAntBranch ? `On branch: ${name}` : `Viewing: ${name}`;
      wikiSourceBackBtn.classList.toggle('hidden', isOnAntBranch);
    } else {
      wikiSourceTextEl.textContent = `Gold highlight: ${name}`;
      wikiSourceBackBtn.classList.add('hidden');
    }
    wikiSourcePillEl.title = `Highlighted in gold with glowing collar ring on the 3D tree: ${name}`;
    wikiSourcePillEl.classList.remove('hidden');

    const rec = trees[0].branches.get(selectedClade.id);
    if (rec && !activeMrca) {
      selectionRingGroup.position.copy(rec.midPos).add(trees[0].group.position);
      const tan = new THREE.Vector3().subVectors(rec.endPos, rec.midPos);
      if (tan.lengthSq() > 1e-6) {
        selectionRingGroup.quaternion.setFromUnitVectors(RING_Z_AXIS, tan.normalize());
      }
      const midR = (rec.curveParams.bodyRadius + rec.endRadius) * 0.5;
      selectionRingGroup.scale.setScalar(Math.max(0.4, midR));
      selectionRingGroup.visible = true;
    } else {
      selectionRingGroup.visible = false;
    }
    return;
  }

  wikiSourcePillEl.classList.add('hidden');
  selectionRingGroup.visible = false;
}

// Classic Selection & MRCA
function selectClade(clade: Clade | null): void {
  selectedClade = clade;
  explorer.setSelected(clade);
  refreshClassicHighlights();
  tree2d.setClassicSelection(clade, activeMrca);
  loadWikiByName(clade?.name || null);
  updateSelectionIndicator();
  syncUrl();

  diveBtn.classList.add('hidden');
  walkLineageBtn.classList.remove('hidden');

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
  if (clade.branchLength !== null) parts.push(`length ${clade.branchLength.toFixed(3)}`);
  if (clade.confidence !== null) parts.push(`bootstrap ${clade.confidence}%`);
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
  explorer.setMrcaPins(mrcaA?.id ?? null, mrcaB?.id ?? null);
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
    refreshClassicHighlights();
    tree2d.setClassicSelection(selectedClade, activeMrca);
    frameMrca();
  } else {
    activeMrca = null;
    mrcaResultBox.classList.add('hidden');
    refreshClassicHighlights();
    tree2d.setClassicSelection(selectedClade, null);
    showToast(`Pinned Clade ${slot}: ${clade.name || 'Unnamed'}`);
  }
}

// Fractal Selection & MRCA
function selectFractalNode(nodeId: number | null, preservePhylogenomicEvent = false): void {
  selectedFractalId = nodeId;
  if (!preservePhylogenomicEvent && selectedPhylogenomicEvent !== null) {
    selectedPhylogenomicEvent = null;
    fractalEngine?.setPhylogenomicSelection(null);
  }
  explorer.setSelectedFractal(nodeId);
  fractalEngine?.setSelection(nodeId, activeFractalMrca);
  tree2d.setFractalSelection(nodeId, activeFractalMrca);
  syncUrl();

  walkLineageBtn.classList.add('hidden');

  if (nodeId === null || !fractalData) {
    const countStr = fractalData ? fractalData.speciesCount.toLocaleString() : '';
    cladeNameEl.textContent = fractalData
      ? `Zoom into any leafy canopy, or search ${countStr} ${fractalData.unitLabel}`
      : 'Click on a branch to inspect';
    cladeMetaEl.textContent = '';
    cladeLineageEl.textContent = '';
    selectionActionsEl.classList.add('hidden');
    diveBtn.classList.add('hidden');
    guessSelectedBtn.classList.add('hidden');
    loadWikiByName(null, null);
    updateSelectionIndicator();
    renderPhylogenomicSpotlight();
    if (fractalData && fractalEngine) {
      updateGeoEraBadge(fractalData.getAgeMa(fractalEngine.getFocusRootId()));
    }
    return;
  }

  selectionActionsEl.classList.remove('hidden');
  diveBtn.classList.remove('hidden');
  const canGuessSelected =
    questGame.active &&
    !questGame.won &&
    questGame.playMode === 'guess' &&
    fractalData.isLeaf(nodeId);
  guessSelectedBtn.classList.toggle('hidden', !canGuessSelected);
  const singularCap =
    fractalData.unitSingular.charAt(0).toUpperCase() + fractalData.unitSingular.slice(1);
  diveBtn.textContent = fractalData.isLeaf(nodeId) ? `Dive to ${singularCap}` : 'Dive In';

  cladeNameEl.textContent = fractalData.getFriendlyName(nodeId);

  const rank = fractalData.ranks[nodeId];
  const leaves = fractalData.leafCounts[nodeId];
  const ageMa = fractalData.getAgeMa(nodeId);
  const branchLen = fractalData.getBranchMa(nodeId);
  const conf = fractalData.getConfidence(nodeId);
  const gloss = fractalData.getGloss(nodeId);

  updateGeoEraBadge(ageMa);

  const metaParts: string[] = [];
  if (rank && rank !== 'group') metaParts.push(rank);
  metaParts.push(
    fractalData.isLeaf(nodeId)
      ? singularCap
      : `${leaves.toLocaleString()} ${fractalData.unitLabel}`,
  );
  const extinctFrac = fractalData.getExtinctFraction(nodeId);
  if (extinctFrac >= 0.999) {
    metaParts.push('🍂 Extinct');
  } else if (extinctFrac > 0.01) {
    metaParts.push(`🍂 ${Math.round(extinctFrac * 100)}% extinct`);
  }
  if (ageMa !== null) {
    const period = getGeologicalPeriod(ageMa);
    metaParts.push(
      ageMa <= 0.001
        ? 'Present (0 Ma)'
        : ageMa < 0.1
          ? `~${Math.round(ageMa * 1000)} ka (${period.period})`
          : `~${formatMa(ageMa)} (${period.period})`,
    );
  }
  if (branchLen !== null && branchLen > 0) {
    if (fractalData.distanceUnit === 'compression') {
      metaParts.push(`zlib edge ${branchLen.toFixed(3)}`);
    } else if (branchLen > 0.05) {
      metaParts.push(`branch +${formatMa(branchLen)}`);
    }
  }
  if (conf !== null) {
    metaParts.push(fractalData.isPhylogenomic ? `gCF ${conf}%` : `support ${conf}%`);
  }
  if (gloss) {
    metaParts.push(gloss);
  }
  cladeMetaEl.textContent = metaParts.join(' · ');

  const lineage = fractalData.getNamedLineage(nodeId).map((x) => x.name);
  cladeLineageEl.textContent = lineage.join(' › ');

  // For languages/words, clean up Wiki lookup (e.g. append " language" for pure language leaves if needed, or strip parenthetical)
  let wikiLookupName =
    fractalData.names[nodeId] ||
    fractalData.names[fractalData.getNearestNamedAncestor(nodeId)] ||
    null;
  if (wikiLookupName && fractalData.unitLabel === 'languages' && fractalData.isLeaf(nodeId)) {
    wikiLookupName = `${wikiLookupName} language`;
  } else if (wikiLookupName && wikiLookupName.startsWith('*')) {
    // Reconstructed PIE root like "*bʰer- ('to carry')": gloss card already has the full etymology!
    wikiLookupName = 'Proto-Indo-European root';
  }
  loadWikiByName(wikiLookupName, gloss);
  updateSelectionIndicator();
  renderPhylogenomicSpotlight();
}

function setFractalMrca(slot: 'A' | 'B', nodeId: number): void {
  if (!fractalData || !fractalEngine) return;
  if (slot === 'A') fractalMrcaA = nodeId;
  else fractalMrcaB = nodeId;

  mrcaALabel.textContent = fractalMrcaA !== null ? fractalData.getDisplayName(fractalMrcaA) : 'Not set';
  mrcaBLabel.textContent = fractalMrcaB !== null ? fractalData.getDisplayName(fractalMrcaB) : 'Not set';
  mrcaClearBtn.classList.toggle('hidden', fractalMrcaA === null && fractalMrcaB === null);
  explorer.setMrcaPins(fractalMrcaA, fractalMrcaB);
  openRightTab('info');

  if (fractalMrcaA !== null && fractalMrcaB !== null) {
    activeFractalMrca = fractalData.findMrca(fractalMrcaA, fractalMrcaB);
    const mrcaId = activeFractalMrca.mrca;
    mrcaAncestorName.textContent = activeFractalMrca.independentOrigins
      ? 'No Shared Ancestor'
      : fractalData.getDisplayName(mrcaId);

    const stepSummary = `${activeFractalMrca.pathToA.length} steps to A · ${activeFractalMrca.pathToB.length} steps to B`;
    if (activeFractalMrca.independentOrigins && activeFractalMrca.originRoots) {
      const originA = fractalData.getDisplayName(activeFractalMrca.originRoots[0]);
      const originB = fractalData.getDisplayName(activeFractalMrca.originRoots[1]);
      mrcaResultMeta.innerHTML =
        `<span class="mrca-time-highlight">Independent origins (${escapeHtml(originA)} vs. ${escapeHtml(originB)})</span>` +
        `These two lineages stand on separate trees with no documented common ancestor.`;
    } else if (activeFractalMrca.divergenceMa !== null) {
      const divMa = activeFractalMrca.divergenceMa;
      const period = getGeologicalPeriod(divMa);
      const totalDist = activeFractalMrca.evolutionaryDistanceMa ?? divMa * 2;
      const dateSource = fractalData.hasRealDates ? 'Molecular divergence' : 'Calibrated divergence';
      const cousin = estimateFractalCousinship(
        fractalData,
        activeFractalMrca,
        fractalMrcaA,
        fractalMrcaB,
      );
      let cousinHtml = '';
      if (cousin) {
        const fmtYr = (y: number) => (y < 2 ? y.toFixed(1) : y < 10 ? y.toFixed(1).replace(/\.0$/, '') : String(Math.round(y)));
        const fasterIsB = cousin.generationsB >= cousin.generationsA;
        const fasterName = fasterIsB ? cousin.nameB : cousin.nameA;
        const slowerName = fasterIsB ? cousin.nameA : cousin.nameB;
        const removedExplainer =
          !cousin.isDirectAncestor && cousin.timesRemoved >= 100
            ? `<div><strong>Why removed?</strong> ${escapeHtml(fasterName)} had ~${escapeHtml(cousin.timesRemovedLabel)} more generations than ${escapeHtml(slowerName)} since ${escapeHtml(cousin.mrcaName)} due to shorter average generation times.</div>`
            : '';

        cousinHtml =
          `<div class="mrca-cousin-row">` +
          `<span class="mrca-cousin-line">Est. ${escapeHtml(cousin.headline)}</span>` +
          `<button id="mrca-cousin-info-btn" class="mrca-info-btn" type="button" aria-expanded="false" aria-controls="mrca-cousin-details" title="How is cousinship calculated?">i</button>` +
          `</div>` +
          `<div id="mrca-cousin-details" class="mrca-cousin-details hidden">` +
          `<div class="calc-formula">Cousin = min(gen A, gen B) &minus; 1<br/>Removed = |gen A &minus; gen B|</div>` +
          `<div class="calc-lineages">` +
          `<div><strong>A (${escapeHtml(cousin.nameA)}):</strong> ~${escapeHtml(cousin.generationsALabel)} gens (avg ~${fmtYr(cousin.avgGenYrA)} yr/gen; ~${fmtYr(cousin.mrcaGenYr)} &rarr; ${fmtYr(cousin.endGenYrA)} yr)</div>` +
          `<div><strong>B (${escapeHtml(cousin.nameB)}):</strong> ~${escapeHtml(cousin.generationsBLabel)} gens (avg ~${fmtYr(cousin.avgGenYrB)} yr/gen; ~${fmtYr(cousin.mrcaGenYr)} &rarr; ${fmtYr(cousin.endGenYrB)} yr)</div>` +
          `</div>` +
          removedExplainer +
          `<div class="calc-section">` +
          `<div class="calc-heading">How yr/gen is estimated</div>` +
          `<ul class="calc-list">` +
          `<li><strong>Clade table:</strong> Matches each node's nearest named species, genus, or clade to typical parent-age generation lengths (Pacifici et al. 2013, Bird et al. 2020, IUCN)&mdash;e.g. ~1.5 yr for early placental mammals vs. ~25 yr for modern <em>Homo sapiens</em>.</li>` +
          `<li><strong>Branch-by-branch integration:</strong> Instead of dividing total time by modern generation length, each branch integrates <code>&Delta;t &middot; ln(G<sub>2</sub>/G<sub>1</sub>) / (G<sub>2</sub> &minus; G<sub>1</sub>)</code> as generation length shifts linearly from parent (G<sub>1</sub>) to child (G<sub>2</sub>).</li>` +
          `<li><strong>Why the average looks low:</strong> Generations add up as <code>1/G</code>, so millions of years spent as small, fast-breeding ancestors contribute far more generations than recent long-lived lineages.</li>` +
          `</ul>` +
          `<div class="calc-note">Order-of-magnitude estimate: unnamed internal nodes inherit their nearest named clade's value, and deep fossil stems are estimated from body size rather than direct measurements.</div>` +
          `</div>` +
          `</div>`;
      }
      mrcaResultMeta.innerHTML =
        `<span class="mrca-time-highlight">${dateSource}: ~${escapeHtml(formatMa(divMa))} (${escapeHtml(period.period)})</span>` +
        cousinHtml +
        `Total evolutionary distance: ~${escapeHtml(formatMa(totalDist))} · ${escapeHtml(stepSummary)}`;

      const infoBtn = document.getElementById('mrca-cousin-info-btn');
      const detailsEl = document.getElementById('mrca-cousin-details');
      if (infoBtn && detailsEl) {
        infoBtn.addEventListener('click', () => {
          const isOpen = !detailsEl.classList.toggle('hidden');
          infoBtn.setAttribute('aria-expanded', String(isOpen));
        });
      }
      updateGeoEraBadge(divMa);
    } else if (
      fractalData.distanceUnit === 'compression' &&
      activeFractalMrca.evolutionaryDistanceMa !== null
    ) {
      mrcaResultMeta.innerHTML =
        `<span class="mrca-time-highlight">Compression distance (zlib): ${activeFractalMrca.evolutionaryDistanceMa.toFixed(3)}</span>` +
        `Benedetto et al. (2002) relative-entropy NJ · ${escapeHtml(stepSummary)}`;
    } else {
      const mrcaGloss = fractalData.getGloss(mrcaId);
      mrcaResultMeta.innerHTML =
        (mrcaGloss ? `<span class="mrca-time-highlight">${escapeHtml(mrcaGloss)}</span>` : '') +
        escapeHtml(stepSummary);
    }
    mrcaResultBox.classList.remove('hidden');

    fractalEngine.jumpFocusToNode(mrcaId);
    fractalEngine.ensurePathExpanded(fractalMrcaA, 4);
    fractalEngine.ensurePathExpanded(fractalMrcaB, 4);
    fractalEngine.setSelection(mrcaId, activeFractalMrca);
    if (tree2d.isActive()) {
      tree2d.focusFractalNode(mrcaId);
      tree2d.revealFractalNode(fractalMrcaA, false);
      tree2d.revealFractalNode(fractalMrcaB, false);
      tree2d.setFractalSelection(mrcaId, activeFractalMrca);
      tree2d.fitToView();
    } else {
      frameFractalFocus();
    }
    updateFractalMrcaBeacon();
    updateSelectionIndicator();
  } else {
    activeFractalMrca = null;
    mrcaResultBox.classList.add('hidden');
    mrcaBeaconGroup.visible = false;
    fractalEngine.setSelection(selectedFractalId, null);
    tree2d.setFractalSelection(selectedFractalId, null);
    showToast(`Pinned Clade ${slot}: ${fractalData.getDisplayName(nodeId)}`);
  }
}

function updateFractalMrcaBeacon(): void {
  if (!activeFractalMrca || !fractalEngine) {
    mrcaBeaconGroup.visible = false;
    return;
  }
  const mid = fractalEngine.getBranchWorldMid(activeFractalMrca.mrca);
  if (mid) {
    mrcaBeaconGroup.position.copy(mid.pos);
    mrcaBeaconGroup.scale.setScalar(Math.max(1.4, mid.radius * 1.15));
    mrcaBeaconGroup.visible = true;
  } else {
    mrcaBeaconGroup.visible = false;
  }
}

function clearMrca(): void {
  mrcaA = null;
  mrcaB = null;
  activeMrca = null;
  fractalMrcaA = null;
  fractalMrcaB = null;
  activeFractalMrca = null;
  mrcaALabel.textContent = 'Not set';
  mrcaBLabel.textContent = 'Not set';
  mrcaClearBtn.classList.add('hidden');
  mrcaResultBox.classList.add('hidden');
  mrcaBeaconGroup.visible = false;
  explorer.setMrcaPins(null, null);
  refreshClassicHighlights();
  fractalEngine?.setSelection(selectedFractalId, null);
  if (isFractalMode()) tree2d.setFractalSelection(selectedFractalId, null);
  else tree2d.setClassicSelection(selectedClade, null);
  updateSelectionIndicator();
}

function frameMrca(): void {
  if (isFractalMode()) {
    if (activeFractalMrca && fractalEngine) {
      if (tree2d.isActive()) {
        tree2d.focusFractalNode(activeFractalMrca.mrca);
        if (fractalMrcaA !== null) tree2d.revealFractalNode(fractalMrcaA, false);
        if (fractalMrcaB !== null) tree2d.revealFractalNode(fractalMrcaB, false);
        tree2d.fitToView();
        return;
      }
      fractalEngine.jumpFocusToNode(activeFractalMrca.mrca);
      if (fractalMrcaA !== null) fractalEngine.ensurePathExpanded(fractalMrcaA, 4);
      if (fractalMrcaB !== null) fractalEngine.ensurePathExpanded(fractalMrcaB, 4);
      frameFractalFocus();
      updateFractalMrcaBeacon();
    }
    return;
  }

  if (tree2d.isActive() && activeMrca) {
    tree2d.centerOnNode(activeMrca.mrca.id);
    return;
  }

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

// Scene Teardown Helpers
function clearClassicTrees(): void {
  for (const t of trees) {
    scene.remove(t.group);
    t.dispose();
  }
  trees = [];
  invalidateClassicPickables();
  markShadowsDirty();
  mrcaBeaconGroup.visible = false;
  selectionRingGroup.visible = false;
}

function clearFractalEngine(): void {
  if (fractalEngine) {
    scene.remove(fractalEngine.group);
    fractalEngine.dispose();
    fractalEngine = null;
  }
  fractalData = null;
  selectedFractalId = null;
  hoveredFractalId = null;
  fractalBarEl.classList.add('hidden');
  environment.resetGroundTransform();
  cameraRig.setFreeOrbitPolar(false);
}

function rebuildPrimaryTree(): void {
  if (!currentRootClade) return;
  cameraRig.stopLineageTour();
  clearClassicTrees();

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
  invalidateClassicPickables();
  markShadowsDirty();
  refreshClassicHighlights();
  updateClassicStats();
  syncAntAdapter();
}

function plantSubtree(): void {
  if (!currentRootClade) return;
  const root =
    selectedClade && selectedClade.children.length > 0 ? selectedClade : currentRootClade;
  const angle = Math.random() * Math.PI * 2;
  const radius = 180 + Math.random() * 520;
  const x = Math.cos(angle) * radius;
  const z = Math.sin(angle) * radius;
  const y = getTerrainCollarHeight(x, z, 6) - 0.5;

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
  invalidateClassicPickables();
  markShadowsDirty();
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
      if (completed) showToast(`Arrived at ${selectedClade?.name || 'target clade'}`);
    },
  );
}

function updateClassicStats(): void {
  if (!currentRootClade) return;
  const leaves = countLeaves(currentRootClade);
  const depth = getMaxDepth(currentRootClade);
  statsBadge.textContent = `${leaves} species · depth ${depth}`;
  mobileToolsStatsEl.textContent = statsBadge.textContent;
}

// Dataset Loaders (Fractal JSON, Live Open Tree API & Classic PhyloXML/Newick)
function loadFractalDataset(raw: RawFractalDataset): void {
  loadFractalDatasetData(new FractalTreeData(raw));
}

function loadFractalDatasetData(data: FractalTreeData): void {
  cameraRig.stopLineageTour();
  clearClassicTrees();
  clearFractalEngine();
  currentRootClade = null;
  allNamedClades = [];
  selectedClade = null;

  fractalData = data;
  searchInput.value = '';
  searchResultsEl.classList.add('hidden');
  clearMrca();

  // Auto-enable Mossy Bark (gCF) on Phylogenomic datasets (unless user forced a URL color mode),
  // and gracefully return to Natural Bark if switching to a dataset without confidence values!
  if (fractalData.hasPhylogenomics() && colorMode === 'bark' && !hasExplicitInitialColorMode) {
    colorMode = 'moss';
    colorModeSelect.value = 'moss';
    tree2d.setColorMode('moss');
    confidenceLegend.classList.add('hidden');
    mossLegend.classList.remove('hidden');
  } else if (colorMode === 'moss' && !fractalData.hasConfidences()) {
    colorMode = 'bark';
    colorModeSelect.value = 'bark';
    tree2d.setColorMode('bark');
    mossLegend.classList.add('hidden');
  }

  fractalEngine = new FractalTreeEngine(
    fractalData,
    {
      baseBark: barkMaterial,
      selected: selectedMat,
      lineage: lineageMat,
      subtree: subtreeMat,
      hover: hoverMat,
      mrcaShared: mrcaSharedMat,
      mrcaA: mrcaAMat,
      mrcaB: mrcaBMat,
    },
    currentSeed,
    lengthMode,
    colorMode,
    showFoliage,
    {
      onStatusChange: (status) => {
        updateFractalHud(status);
        updateFractalMrcaBeacon();
        updateQuestBeacon();
        updateSelectionIndicator();
      },
      onCameraTransform: (offset, scale) => {
        cameraRig.applyFloatingOriginTransform(offset, scale);
        antController.applyFloatingOriginTransform(offset, scale);
      },
      onDiveArrive: (nodeId) => {
        if (fractalData) {
          showToast(`Arrived at ${fractalData.getDisplayName(nodeId)}`);
        }
      },
      onRequestStreamExpand: handleStreamExpand,
    },
    getFractalPerfProfile(resolvedQuality),
  );
  fractalEngine.setHighlightSubtree(highlightSubtree);
  markShadowsDirty();
  depth3dValEl.textContent = String(fractalEngine.getDisplayDepth());

  if ((colorMode === 'confidence' || colorMode === 'moss') && !fractalData.hasConfidences()) {
    showToast('No confidence values in this dataset — try Phylogenomic Tree or All Mammals');
  }

  scene.add(fractalEngine.group);
  fractalBarEl.classList.toggle('hidden', tree2d.isActive());
  const lowerTitle = fractalData.title.toLowerCase();
  const dateTag = fractalData.isStreaming
    ? 'Live API'
    : fractalData.distanceUnit === 'compression'
      ? fractalData.isPhylogenomic
        ? 'Zipping + Contact'
        : 'Zipping (zlib)'
      : fractalData.unitLabel === 'breeds'
        ? fractalData.isPhylogenomic
          ? 'Breed Admixture'
          : 'Genomic Clades'
        : fractalData.isPhylogenomic
          ? 'Whole-Genome Ma'
      : fractalData.unitLabel === 'words'
        ? lowerTitle.includes('world')
          ? 'World Roots'
          : 'PIE Cognates'
        : fractalData.unitLabel === 'languages'
          ? 'Glottolog'
          : fractalData.unitLabel === 'genera'
            ? 'PBDB Fossil Ma'
            : fractalData.unitLabel === 'scripts'
              ? 'Script Genealogy'
              : fractalData.unitLabel === 'breeds'
                ? 'Genomic Clades'
                : fractalData.unitLabel === 'strains'
                  ? 'Genomic Clades'
                  : fractalData.unitLabel === 'cultivars'
                    ? 'Genomic Ma'
                    : fractalData.hasRealDates
                      ? lowerTitle.includes('hominin') || lowerTitle.includes('megafauna')
                        ? 'Fossil Ma'
                        : 'Molecular Ma'
                      : 'Time-Calibrated';
  const forestCount = fractalData.isForest ? fractalData.getChildCount(0) : 0;
  statsBadge.textContent = fractalData.isForest
    ? `${fractalData.speciesCount.toLocaleString()} ${fractalData.unitLabel} · ${forestCount} Independent Trees`
    : `${fractalData.speciesCount.toLocaleString()} ${fractalData.unitLabel} · ${dateTag}`;
  mobileToolsStatsEl.textContent = statsBadge.textContent;
  configureTimeTravelForData(fractalData);
  syncDinoHypothesisCard();
  syncPhylogenomicsCard();
  renderSourcesTab();
  if (fractalData.isForest) {
    showToast(`Grove Mode: ${forestCount} independent origin trees standing side-by-side (no single common ancestor)`);
  } else if (fractalData.hasPhylogenomics()) {
    showToast('Phylogenomics Mode: 3D Spanish Moss (gCF), Organic Liana Vines, WGD Bark Burls & Ghost Trees');
  }

  tree2d.setUnitLabel(fractalData.unitLabel);
  tree2d.setFractalData(fractalData, 0);
  depth2dGroupEl.classList.toggle('hidden', !tree2d.isActive());
  depth2dValEl.textContent = String(tree2d.getAutoDepth());
  render2dBreadcrumbs(fractalData.getNamedLineage(0));

  explorer.setFractalTree(fractalData);
  selectFractalNode(null);
  syncAntAdapter();

  if (pendingGhostFromUrl) {
    activeGhostPayload = pendingGhostFromUrl;
    pendingGhostFromUrl = null;
    questGame.playMode = 'ant';
    startSpeciesHunt(activeGhostPayload.t);
  } else if (questGame.active) {
    startSpeciesHunt();
  } else if (!antController.isActive()) {
    frameFractalFocus();
  }

  if (pendingInitialCladeName) {
    const found = fractalData.findExactByName(pendingInitialCladeName);
    pendingInitialCladeName = null;
    if (found !== null) {
      selectFractalNode(found);
      fractalEngine.startDiveToNode(found);
    }
  }
}

function inferTitleFromUrlOrFile(raw: string): string {
  const cleaned = raw.split('?')[0].split('#')[0];
  const seg = cleaned.split('/').filter(Boolean).pop() ?? cleaned;
  const stripped = seg
    .replace(/\.(fractal\.json|cf\.tree|treefile|phyloxml|newick|nexus|nwk|nex|tre|tree|xml|json|txt)$/i, '')
    .replace(/[_-]+/g, ' ')
    .trim();
  if (!stripped) return 'Imported Phylogenetic Tree';
  return stripped.replace(/\b\w/g, (m) => m.toUpperCase());
}

function loadTreeFromText(
  content: string,
  filename = '',
  customTitle?: string,
  sourceLabel?: string,
): { speciesCount: number; hasConcordance: boolean; title: string } {
  fullSourceFractalData = null;
  restoreFullTreeBtn.classList.add('hidden');
  const parsed = parseTreeText(content, filename);
  const title = (customTitle && customTitle.trim()) || inferTitleFromUrlOrFile(filename || 'Imported Tree');
  const source = sourceLabel || (filename ? `Imported from ${filename}` : 'Imported Newick / NEXUS Tree');

  if (parsed.leafCount >= 2) {
    const fractal = cladeToFractalData(parsed, title, source);
    loadFractalDatasetData(fractal);
    return {
      speciesCount: fractal.speciesCount,
      hasConcordance: fractal.isPhylogenomic,
      title: fractal.title,
    };
  }

  configureTimeTravelForData(null);
  syncDinoHypothesisCard();
  syncPhylogenomicsCard();
  renderSourcesTab();
  clearFractalEngine();
  currentRootClade = parsed;
  allNamedClades = collectClades(currentRootClade).filter((c) => c.name.length > 0);
  searchInput.value = '';
  searchResultsEl.classList.add('hidden');

  if (lengthMode === 'branchLength' && !hasBranchLengths(currentRootClade)) {
    showToast('This dataset has no branch lengths — using organic spacing');
  }
  if (colorMode === 'confidence' && !hasConfidences(currentRootClade)) {
    showToast('This dataset has no bootstrap confidence values');
  }

  clearMrca();
  tree2d.setUnitLabel('species');
  tree2d.setClassicData(currentRootClade);
  depth2dGroupEl.classList.add('hidden');
  view2dBreadcrumbsEl.innerHTML = '';
  view2dRootBtn.classList.add('hidden');
  explorer.setTree(currentRootClade);
  selectClade(null);
  rebuildPrimaryTree();

  const depth = Math.max(4, getMaxDepth(currentRootClade));
  if (questGame.active) {
    startSpeciesHunt();
  } else {
    cameraRig.frameTree(depth);
  }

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
  return {
    speciesCount: Math.max(1, parsed.leafCount),
    hasConcordance: false,
    title,
  };
}

function setImportStatus(kind: 'hidden' | 'info' | 'error', html: string): void {
  if (kind === 'hidden') {
    importStatusEl.classList.add('hidden');
    importStatusEl.classList.remove('is-info', 'is-error');
    importStatusEl.innerHTML = '';
    return;
  }
  importStatusEl.classList.remove('hidden', 'is-info', 'is-error');
  importStatusEl.classList.add(kind === 'error' ? 'is-error' : 'is-info');
  importStatusEl.innerHTML = html;
}

function escapeHtmlAttr(str: string): string {
  return str
    .replace(/&/g, '&amp;')
    .replace(/</g, '&lt;')
    .replace(/>/g, '&gt;')
    .replace(/"/g, '&quot;');
}

async function loadTreeFromExternalUrl(rawUrl: string, customTitle?: string): Promise<boolean> {
  const trimmed = rawUrl.trim();
  if (!trimmed) {
    setImportStatus('error', 'Please enter a URL to a Newick, NEXUS, PhyloXML, or Fractal JSON file.');
    return false;
  }
  const normalized = normalizeTreeUrl(trimmed);
  const titleHint = customTitle?.trim() || undefined;
  statsBadge.textContent = 'Fetching tree URL…';
  setImportStatus('info', `Fetching <code>${escapeHtmlAttr(normalized)}</code>…`);
  importUrlBtn.disabled = true;

  try {
    const res = await fetch(normalized);
    if (!res.ok) {
      throw new Error(`HTTP ${res.status} ${res.statusText || ''}`.trim());
    }
    const text = await res.text();
    const trimmedText = text.trim();
    if (!trimmedText) {
      throw new Error('The URL returned an empty file.');
    }
    if (trimmedText.startsWith('<!DOCTYPE') || trimmedText.startsWith('<html')) {
      throw new Error(
        'That URL returned an HTML webpage instead of a raw tree file. Try linking directly to the raw .nwk / .tre / .nex download URL.',
      );
    }

    currentExternalTreeUrl = normalized;
    currentExternalTreeTitle = titleHint ?? null;
    currentDatasetUrl = normalized;

    let summaryToast = '';
    if (normalized.toLowerCase().split('?')[0].endsWith('.json') || trimmedText.startsWith('{')) {
      const json = JSON.parse(trimmedText) as RawFractalDataset;
      if (titleHint) json.title = titleHint;
      loadFractalDataset(json);
      summaryToast = `Loaded "${json.title}" (${(fractalData?.speciesCount ?? 0).toLocaleString()} ${fractalData?.unitLabel ?? 'taxa'}) from URL!`;
    } else {
      const info = loadTreeFromText(trimmedText, normalized, titleHint, `URL: ${normalized}`);
      summaryToast = info.hasConcordance
        ? `Generated "${info.title}" (${info.speciesCount.toLocaleString()} taxa) — IQ-TREE gCF Spanish Moss active!`
        : `Generated "${info.title}" (${info.speciesCount.toLocaleString()} taxa) from URL!`;
    }

    syncUrl();
    setImportStatus('hidden', '');
    importModalEl.classList.add('hidden');
    showToast(summaryToast);
    return true;
  } catch (err) {
    console.error('External tree URL load failed:', err);
    statsBadge.textContent = 'URL load failed';
    const rawMsg = err instanceof Error ? err.message : 'Network error';
    const isLikelyCors =
      err instanceof TypeError || /failed to fetch|networkerror|load failed/i.test(rawMsg);
    const cliCmd = `python3 scripts/import_newick_study.py --url "${trimmed}" --register`;
    if (isLikelyCors) {
      setImportStatus(
        'error',
        `<strong>Blocked by browser CORS or unreachable host</strong> (${escapeHtmlAttr(rawMsg)}). ` +
          `Many journal &amp; Dryad servers block direct browser fetches — either download the file and use <strong>Upload Local File…</strong>, or import it with no CORS limits via the CLI:` +
          `<div class="import-cli-box">${escapeHtmlAttr(cliCmd)}</div>`,
      );
    } else {
      setImportStatus(
        'error',
        `<strong>Could not load tree:</strong> ${escapeHtmlAttr(rawMsg)}` +
          `<div class="import-cli-box">${escapeHtmlAttr(cliCmd)}</div>`,
      );
    }
    return false;
  } finally {
    importUrlBtn.disabled = false;
  }
}

async function loadDatasetUrl(url: string): Promise<void> {
  currentDatasetUrl = url;
  statsBadge.textContent = url === 'api:opentree' ? 'Connecting to Open Tree…' : 'Loading…';
  try {
    if (url === 'api:opentree') {
      const liveData = await openTreeClient.createInitialData();
      loadFractalDatasetData(liveData);
      showToast(`Connected to Open Tree of Life (${liveData.speciesCount.toLocaleString()} species live!)`);
    } else {
      const res = await fetch(url);
      if (!res.ok) throw new Error(`HTTP ${res.status}`);
      if (url.endsWith('.json')) {
        const json = (await res.json()) as RawFractalDataset;
        loadFractalDataset(json);
      } else {
        const text = await res.text();
        loadTreeFromText(text, url);
      }
    }
    syncUrl();
  } catch (err) {
    console.error(err);
    statsBadge.textContent = 'Load failed';
    cladeNameEl.textContent = `Could not load ${url}`;
  }
}

// Drawer helpers
function openRightTab(tab: 'info' | 'controls' | 'sources'): void {
  if (isMobileViewport()) {
    closeAllMobileSheets('right');
  }
  rightDrawer.classList.remove('collapsed');
  toggleDrawerBtn.classList.add('active');
  mobilePanelBtn.classList.add('active');
  const isInfo = tab === 'info';
  const isControls = tab === 'controls';
  const isSources = tab === 'sources';
  tabInfoBtn.classList.toggle('active', isInfo);
  tabControlsBtn.classList.toggle('active', isControls);
  tabSourcesBtn.classList.toggle('active', isSources);
  tabInfoEl.classList.toggle('hidden', !isInfo);
  tabControlsEl.classList.toggle('hidden', !isControls);
  tabSourcesEl.classList.toggle('hidden', !isSources);
  syncMobileBackdrop();
}

// HUD Event Listeners
toggleExplorerBtn.addEventListener('click', () => {
  const willOpen = explorerDrawer.classList.contains('collapsed');
  if (willOpen && isMobileViewport()) closeAllMobileSheets('explorer');
  const collapsed = explorerDrawer.classList.toggle('collapsed');
  toggleExplorerBtn.classList.toggle('active', !collapsed);
  syncMobileBackdrop();
});
closeExplorerBtn.addEventListener('click', () => {
  explorerDrawer.classList.add('collapsed');
  toggleExplorerBtn.classList.remove('active');
  syncMobileBackdrop();
});

function toggleRightPanel(): void {
  const willOpen = rightDrawer.classList.contains('collapsed');
  if (willOpen && isMobileViewport()) closeAllMobileSheets('right');
  const collapsed = rightDrawer.classList.toggle('collapsed');
  toggleDrawerBtn.classList.toggle('active', !collapsed);
  mobilePanelBtn.classList.toggle('active', !collapsed);
  syncMobileBackdrop();
}

toggleDrawerBtn.addEventListener('click', toggleRightPanel);
mobilePanelBtn.addEventListener('click', toggleRightPanel);
closeRightBtn.addEventListener('click', () => {
  rightDrawer.classList.add('collapsed');
  toggleDrawerBtn.classList.remove('active');
  mobilePanelBtn.classList.remove('active');
  syncMobileBackdrop();
});
tabInfoBtn.addEventListener('click', () => openRightTab('info'));
tabControlsBtn.addEventListener('click', () => openRightTab('controls'));
tabSourcesBtn.addEventListener('click', () => openRightTab('sources'));
phyloOpenSourcesBtn.addEventListener('click', () => openRightTab('sources'));
mobileInfoBtn.addEventListener('click', () => openRightTab('info'));

// Mobile Tools Sheet & Backdrop
mobileToolsBtn.addEventListener('click', () => {
  const willOpen = mobileToolsSheetEl.classList.contains('collapsed');
  if (willOpen) closeAllMobileSheets('tools');
  const collapsed = mobileToolsSheetEl.classList.toggle('collapsed');
  mobileToolsBtn.classList.toggle('active', !collapsed);
  syncMobileBackdrop();
});
closeMobileToolsBtn.addEventListener('click', () => {
  mobileToolsSheetEl.classList.add('collapsed');
  mobileToolsBtn.classList.remove('active');
  syncMobileBackdrop();
});
mobileSheetBackdropEl.addEventListener('click', () => closeAllMobileSheets());

mView3dBtn.addEventListener('click', () => {
  setViewDimension('3d');
  closeAllMobileSheets();
});
mView2dBtn.addEventListener('click', () => {
  setViewDimension('2d');
  closeAllMobileSheets();
});
mModeOrbitBtn.addEventListener('click', () => {
  if (tree2d.isActive()) setViewDimension('3d');
  cameraRig.setMode('orbit');
  closeAllMobileSheets();
});
mModeFlyBtn.addEventListener('click', () => {
  if (tree2d.isActive()) setViewDimension('3d');
  if (questGame.active && questGame.playMode === 'ant') stopSpeciesHunt();
  cameraRig.setMode('fly', false);
  closeAllMobileSheets();
});
mModeAntBtn.addEventListener('click', () => {
  if (tree2d.isActive()) setViewDimension('3d');
  cameraRig.setMode('ant');
  closeAllMobileSheets();
});
mTimeTravelBtn.addEventListener('click', () => {
  closeAllMobileSheets();
  timeTravelToggleBtn.click();
});
mPrunerBtn.addEventListener('click', () => {
  closeAllMobileSheets();
  openPrunerBtn.click();
});
mExportBtn.addEventListener('click', () => {
  closeAllMobileSheets();
  openExportBtn.click();
});
mImportBtn.addEventListener('click', () => {
  closeAllMobileSheets();
  openImportBtn.click();
});
mRegenBtn.addEventListener('click', () => {
  closeAllMobileSheets();
  regenBtn.click();
});
mShareBtn.addEventListener('click', () => {
  closeAllMobileSheets();
  shareBtn.click();
});

// Collapsible Quest Card on mobile so players can inspect the full 3D tree anytime
questCollapseBtn.addEventListener('click', () => {
  const compact = questCardEl.classList.toggle('quest-compact');
  questCollapseBtn.textContent = compact ? '▴' : '▾';
});

// Mobile On-Screen Ant Touch Controls
function bindAntHoldPad(
  btn: HTMLButtonElement,
  key: 'forward' | 'back' | 'left' | 'right' | 'sprint',
): void {
  const press = (e: PointerEvent) => {
    e.preventDefault();
    try {
      btn.setPointerCapture(e.pointerId);
    } catch {
      // ignore if unsupported
    }
    btn.classList.add('pressed');
    antController.setVirtualKey(key, true);
  };
  const release = () => {
    btn.classList.remove('pressed');
    antController.setVirtualKey(key, false);
  };
  btn.addEventListener('pointerdown', press);
  btn.addEventListener('pointerup', release);
  btn.addEventListener('pointercancel', release);
  btn.addEventListener('lostpointercapture', release);
}

bindAntHoldPad(antPadUpBtn, 'forward');
bindAntHoldPad(antPadDownBtn, 'back');
bindAntHoldPad(antPadLeftBtn, 'left');
bindAntHoldPad(antPadRightBtn, 'right');
bindAntHoldPad(antPadSprintBtn, 'sprint');
antPadBaseBtn.addEventListener('click', () => {
  if (!antController.isActive()) return;
  if (fractalEngine && fractalEngine.getZoomDepth() > 0) {
    fractalEngine.resetToRoot();
  }
  antController.spawnAtTreeBase();
});

// Mobile On-Screen Dragonfly Touch Flight Controls
function bindFlyHoldPad(
  btn: HTMLButtonElement,
  key: 'forward' | 'back' | 'left' | 'right' | 'up' | 'down',
): void {
  const press = (e: PointerEvent) => {
    e.preventDefault();
    try {
      btn.setPointerCapture(e.pointerId);
    } catch {
      // ignore if unsupported
    }
    btn.classList.add('pressed');
    cameraRig.setVirtualFlyKey(key, true);
  };
  const release = () => {
    btn.classList.remove('pressed');
    cameraRig.setVirtualFlyKey(key, false);
  };
  btn.addEventListener('pointerdown', press);
  btn.addEventListener('pointerup', release);
  btn.addEventListener('pointercancel', release);
  btn.addEventListener('lostpointercapture', release);
}

bindFlyHoldPad(flyPadUpBtn, 'forward');
bindFlyHoldPad(flyPadDownBtn, 'back');
bindFlyHoldPad(flyPadLeftBtn, 'left');
bindFlyHoldPad(flyPadRightBtn, 'right');
bindFlyHoldPad(flyPadAscendBtn, 'up');
bindFlyHoldPad(flyPadDescendBtn, 'down');

view3dBtn.addEventListener('click', () => setViewDimension('3d'));
view2dBtn.addEventListener('click', () => setViewDimension('2d'));

layoutPhyloBtn.addEventListener('click', () => {
  layoutPhyloBtn.classList.add('active');
  layoutRadialBtn.classList.remove('active');
  tree2d.setLayout('phylogram');
});
layoutRadialBtn.addEventListener('click', () => {
  layoutRadialBtn.classList.add('active');
  layoutPhyloBtn.classList.remove('active');
  tree2d.setLayout('radial');
});
depth2dDecBtn.addEventListener('click', () => {
  tree2d.setAutoDepth(tree2d.getAutoDepth() - 1);
  depth2dValEl.textContent = String(tree2d.getAutoDepth());
});
depth2dIncBtn.addEventListener('click', () => {
  tree2d.setAutoDepth(tree2d.getAutoDepth() + 1);
  depth2dValEl.textContent = String(tree2d.getAutoDepth());
});
view2dFitBtn.addEventListener('click', () => tree2d.fitToView());
view2dRootBtn.addEventListener('click', () => {
  if (fractalData) {
    tree2d.focusFractalNode(0);
    selectFractalNode(null);
  }
});

modeOrbitBtn.addEventListener('click', () => {
  if (tree2d.isActive()) setViewDimension('3d');
  if (questGame.active && questGame.playMode === 'ant') stopSpeciesHunt();
  cameraRig.setMode('orbit');
});
modeFlyBtn.addEventListener('click', () => {
  if (tree2d.isActive()) setViewDimension('3d');
  if (questGame.active && questGame.playMode === 'ant') stopSpeciesHunt();
  cameraRig.setMode('fly', true);
});
modeAntBtn.addEventListener('click', () => {
  if (tree2d.isActive()) setViewDimension('3d');
  cameraRig.setMode('ant');
});

startQuestBtn.addEventListener('click', () => {
  if (questGame.active) {
    stopSpeciesHunt();
  } else {
    startSpeciesHunt();
  }
});

questCloseBtn.addEventListener('click', stopSpeciesHunt);
questTrailToggle.addEventListener('change', () => {
  showQuestTrailHint = questTrailToggle.checked;
  questTrailPill.classList.toggle('hidden', !showQuestTrailHint && !questGame.won);
});
questHintBtn.addEventListener('click', triggerQuestHint);
questNewBtn.addEventListener('click', () => {
  activeGhostPayload = null;
  if (questGame.difficulty === 'daily') {
    questGame.difficulty = 'iconic';
    questDiffSelect.value = 'iconic';
  }
  startSpeciesHunt();
});
questBaseBtn.addEventListener('click', () => {
  if (fractalEngine && fractalEngine.getZoomDepth() > 0) {
    fractalEngine.resetToRoot();
  }
  antController.spawnAtTreeBase();
});
questDiffSelect.addEventListener('change', () => {
  questGame.difficulty = questDiffSelect.value as QuestDifficulty;
  activeGhostPayload = null;
  syncDailyArchiveBar();
  if (questGame.active) startSpeciesHunt();
});

dailyPrevBtn.addEventListener('click', () => {
  const prev = clampDailyDateKey(shiftDailyDateKey(selectedDailyDateKey, -1));
  if (prev === selectedDailyDateKey) return;
  selectedDailyDateKey = prev;
  activeGhostPayload = null;
  syncDailyArchiveBar();
  if (questGame.active) startSpeciesHunt();
});
dailyNextBtn.addEventListener('click', () => {
  const next = clampDailyDateKey(shiftDailyDateKey(selectedDailyDateKey, 1));
  if (next === selectedDailyDateKey) return;
  selectedDailyDateKey = next;
  activeGhostPayload = null;
  syncDailyArchiveBar();
  if (questGame.active) startSpeciesHunt();
});
dailyDateInput.addEventListener('change', () => {
  const picked = clampDailyDateKey(dailyDateInput.value);
  dailyDateInput.value = picked;
  if (picked === selectedDailyDateKey) return;
  selectedDailyDateKey = picked;
  activeGhostPayload = null;
  syncDailyArchiveBar();
  if (questGame.active) startSpeciesHunt();
});
dailyTodayBtn.addEventListener('click', () => {
  const today = getDailyDateKey();
  if (selectedDailyDateKey === today) return;
  selectedDailyDateKey = today;
  activeGhostPayload = null;
  syncDailyArchiveBar();
  if (questGame.active) startSpeciesHunt();
});

questModeAntBtn.addEventListener('click', () => {
  if (questGame.playMode === 'ant') return;
  applyQuestPlayModeUi('ant');
  if (questGame.active) {
    startSpeciesHunt();
  }
});
questModeGuessBtn.addEventListener('click', () => {
  if (!isFractalMode()) {
    showToast('PhyloGuessr is available on Fractal trees (Vertebrates, Mammals, Etymology, Languages, All Life)');
    return;
  }
  if (questGame.playMode === 'guess') return;
  applyQuestPlayModeUi('guess');
  if (questGame.active) {
    startSpeciesHunt();
  }
});

function createSearchLabelSpan(displayName: string, commonName: string | null): HTMLSpanElement {
  const span = document.createElement('span');
  if (commonName && commonName.toLowerCase() !== displayName.toLowerCase()) {
    span.innerHTML = `${escapeHtml(commonName)} <em class="search-sci-sub">${escapeHtml(displayName)}</em>`;
  } else {
    span.textContent = displayName;
  }
  return span;
}

// 3D Metazooa Guess Autocomplete (with keyboard navigation & live Open Tree fallback)
let guessActiveIdx = -1;
let guessLiveTimer: number | null = null;
let guessLiveAbort: AbortController | null = null;

function setGuessActiveItem(idx: number): void {
  const items = Array.from(guessResultsEl.querySelectorAll('li:not(.search-empty)'));
  if (items.length === 0) {
    guessActiveIdx = -1;
    return;
  }
  guessActiveIdx = ((idx % items.length) + items.length) % items.length;
  items.forEach((el, i) => {
    el.classList.toggle('active', i === guessActiveIdx);
  });
  items[guessActiveIdx]?.scrollIntoView({ block: 'nearest' });
}

function renderGuessAutocomplete(query: string): void {
  const q = query.trim();
  guessResultsEl.innerHTML = '';
  guessActiveIdx = -1;
  if (guessLiveTimer !== null) {
    window.clearTimeout(guessLiveTimer);
    guessLiveTimer = null;
  }
  if (guessLiveAbort) {
    guessLiveAbort.abort();
    guessLiveAbort = null;
  }
  if (!q || !fractalData) {
    guessResultsEl.classList.add('hidden');
    return;
  }
  const data = fractalData;
  const hits = data.search(q, 25);
  const shownSciLower = new Set<string>();

  for (const id of hits) {
    const displayName = data.getDisplayName(id);
    shownSciLower.add(displayName.toLowerCase());
    const li = document.createElement('li');
    li.appendChild(createSearchLabelSpan(displayName, data.getCommonName(id)));
    const tag = document.createElement('span');
    tag.className = 'result-tag';
    tag.textContent = data.isLeaf(id)
      ? data.unitSingular
      : `${data.leafCounts[id].toLocaleString()}`;
    li.appendChild(tag);
    li.addEventListener('click', () => submitMetazooaGuess(id));
    guessResultsEl.appendChild(li);
  }

  // On live-streaming All Life (2.38M species), also offer common-name animals + live TNRS lookup!
  if (data.isStreaming && data.unitLabel === 'species') {
    const commonMatches = matchCommonNameQuery(q);
    let added = 0;
    for (const cm of commonMatches) {
      if (added >= 10) break;
      if (cm.scientificCandidates.some((c) => shownSciLower.has(c))) continue;
      shownSciLower.add(cm.scientificPrimary.toLowerCase());
      added++;
      const li = document.createElement('li');
      li.appendChild(createSearchLabelSpan(cm.scientificPrimary, cm.label));
      const tag = document.createElement('span');
      tag.className = 'result-tag';
      tag.textContent = 'Open Tree';
      li.appendChild(tag);
      li.addEventListener('click', () => {
        guessResultsEl.classList.add('hidden');
        showToast(`Locating ${cm.label} (${cm.scientificPrimary})…`);
        void openTreeClient.resolveNameAndStitch(data, cm.scientificPrimary).then((localId) => {
          if (localId === null || fractalData !== data) {
            showToast(`Could not locate ${cm.label} in Open Tree`);
            return;
          }
          submitMetazooaGuess(localId);
        });
      });
      guessResultsEl.appendChild(li);
    }

    if (q.length >= 2) {
      guessLiveTimer = window.setTimeout(() => {
        const ctrl = new AbortController();
        guessLiveAbort = ctrl;
        void openTreeClient
          .autocomplete(q, ctrl.signal)
          .then((liveMatches) => {
            if (ctrl.signal.aborted || fractalData !== data) return;
            for (const emptyEl of guessResultsEl.querySelectorAll('.search-empty')) emptyEl.remove();
            for (const m of liveMatches) {
              if (shownSciLower.has(m.name.toLowerCase())) continue;
              shownSciLower.add(m.name.toLowerCase());
              const li = document.createElement('li');
              li.appendChild(createSearchLabelSpan(m.name, getCommonNameForScientific(m.name)));
              const tag = document.createElement('span');
              tag.className = 'result-tag';
              tag.textContent = 'Open Tree';
              li.appendChild(tag);
              li.addEventListener('click', () => {
                guessResultsEl.classList.add('hidden');
                showToast(`Locating ${m.name}…`);
                void openTreeClient.resolveAndStitchTaxon(data, m.ottId).then((localId) => {
                  if (localId === null || fractalData !== data) {
                    showToast(`Could not locate ${m.name} in Open Tree`);
                    return;
                  }
                  submitMetazooaGuess(localId);
                });
              });
              guessResultsEl.appendChild(li);
            }
            if (guessResultsEl.children.length > 0) {
              guessResultsEl.classList.remove('hidden');
            }
          })
          .catch(() => {});
      }, 220);
    }
  }

  if (guessResultsEl.children.length === 0) {
    const emptyLi = document.createElement('li');
    emptyLi.className = 'search-empty';
    emptyLi.textContent = data.isStreaming
      ? `Searching 2.38M species for "${q}"…`
      : `No match for "${q}" — try a broader animal or clade name`;
    guessResultsEl.appendChild(emptyLi);
    guessResultsEl.classList.remove('hidden');
    return;
  }

  setGuessActiveItem(0);
  guessResultsEl.classList.remove('hidden');
}

guessInputEl.addEventListener('input', () => renderGuessAutocomplete(guessInputEl.value));
guessInputEl.addEventListener('focus', () => {
  if (guessInputEl.value.trim()) renderGuessAutocomplete(guessInputEl.value);
});
guessInputEl.addEventListener('keydown', (e) => {
  if (!fractalData) return;
  if (e.key === 'ArrowDown') {
    e.preventDefault();
    setGuessActiveItem(guessActiveIdx + 1);
  } else if (e.key === 'ArrowUp') {
    e.preventDefault();
    setGuessActiveItem(guessActiveIdx - 1);
  } else if (e.key === 'Escape') {
    guessResultsEl.classList.add('hidden');
  } else if (e.key === 'Enter') {
    const items = Array.from(guessResultsEl.querySelectorAll('li:not(.search-empty)'));
    const chosen = (guessActiveIdx >= 0 ? items[guessActiveIdx] : items[0]) as HTMLElement | undefined;
    if (chosen) {
      e.preventDefault();
      chosen.click();
      return;
    }
    const hits = fractalData.search(guessInputEl.value.trim(), 1);
    if (hits.length > 0) {
      e.preventDefault();
      submitMetazooaGuess(hits[0]);
    }
  }
});
document.addEventListener('click', (e) => {
  if (e.target instanceof Node && !guessInputEl.parentElement?.contains(e.target)) {
    guessResultsEl.classList.add('hidden');
  }
});

// Victory Share, Ghost Race Link & Local Leaderboard
victoryShareBtn.addEventListener('click', () => {
  const title = fractalData?.title ?? datasetSelect.selectedOptions[0]?.textContent ?? 'PhyloTree 3D';
  let text = questGame.buildShareText(title);
  if (
    questGame.playMode === 'ant' &&
    activeGhostPayload &&
    questGame.target &&
    activeGhostPayload.t.toLowerCase() === questGame.target.scientificName.toLowerCase()
  ) {
    const stats = questGame.getStats();
    const diff = Math.round((stats.elapsedSeconds - activeGhostPayload.e) * 10) / 10;
    const raceLine =
      diff < -0.05
        ? `🏆 Beat ${activeGhostPayload.p}'s ghost by ${Math.abs(diff).toFixed(1)}s!`
        : diff > 0.05
          ? `👻 ${activeGhostPayload.p}'s ghost won by ${Math.abs(diff).toFixed(1)}s`
          : `⚡ Tied ${activeGhostPayload.p}'s ghost!`;
    text += `\n${raceLine}`;
  }
  void copyTextReliable(text).then((ok) => {
    showToast(ok ? 'Copied emoji result to clipboard!' : 'Could not copy to clipboard');
  });
});

victoryGhostBtn.addEventListener('click', () => {
  if (!questGame.target || questGame.recordedGhostFrames.length < 2) return;
  const player = setSavedPlayerName(victoryPlayerInput.value || getSavedPlayerName());
  const stats = questGame.getStats();
  const fullPayload: GhostRunPayload = {
    v: 1,
    d: currentDatasetUrl,
    t: questGame.target.scientificName,
    p: player,
    s: stats.score,
    e: Math.round(stats.elapsedSeconds * 10) / 10,
    f: questGame.recordedGhostFrames,
    seed: currentSeed,
    len: lengthMode,
  };

  victoryGhostBtn.disabled = true;
  victoryGhostBtn.textContent = '👻 Creating…';

  void (async () => {
    try {
      const baseUrl = new URL(window.location.pathname, window.location.origin);
      const shortId = await saveGhostRunRemote(fullPayload);
      if (shortId) {
        baseUrl.searchParams.set('ghostId', shortId);
      } else {
        const compactPayload: GhostRunPayload = {
          ...fullPayload,
          f: questGame.getCompactGhostFrames(70),
        };
        baseUrl.searchParams.set('ghost', encodeGhostRun(compactPayload));
      }

      const shareUrl = baseUrl.toString();
      const copied = await copyTextReliable(shareUrl);
      if (copied) {
        showToast(
          shortId
            ? 'Copied short Ghost Ant Race link! Send to a friend to race your crawl!'
            : 'Copied Ghost Ant Race link! Send to a friend to race your crawl!',
        );
      } else {
        window.prompt('Copy your Ghost Ant Race link:', shareUrl);
      }
    } finally {
      victoryGhostBtn.disabled = false;
      victoryGhostBtn.textContent = '👻 Race Link';
    }
  })();
});

victoryLbGlobalBtn.addEventListener('click', () => {
  if (victoryLbScope === 'global') return;
  victoryLbScope = 'global';
  renderVictoryLeaderboard(victoryGlobalRows === null);
});
victoryLbLocalBtn.addEventListener('click', () => {
  if (victoryLbScope === 'local') return;
  victoryLbScope = 'local';
  renderVictoryLeaderboard();
});

victorySaveScoreBtn.addEventListener('click', () => {
  if (!questGame.target || victoryScoreSavedForRound) return;
  const player = setSavedPlayerName(victoryPlayerInput.value || 'ANT');
  const stats = questGame.getStats();
  const timestamp = Date.now();
  const entry: LeaderboardEntry = {
    player,
    score: stats.score,
    elapsedSeconds: stats.elapsedSeconds,
    wrongTurns: questGame.playMode === 'guess' ? stats.moves : stats.wrongTurns,
    hintsUsed: stats.hintsUsed,
    mode: questGame.playMode,
    datasetKey: currentDatasetUrl,
    dateKey: questGame.target.dailyDateKey ?? getDailyDateKey(),
    isDaily: Boolean(questGame.target.isDaily),
    targetName: questGame.target.scientificName,
    timestamp,
  };

  victoryScoreSavedForRound = true;
  victorySavedTimestamp = timestamp;
  victorySaveScoreBtn.disabled = true;
  victorySaveScoreBtn.textContent = 'Saving…';

  void submitGlobalLeaderboardEntry(entry).then((res) => {
    victorySaveScoreBtn.textContent = res.savedGlobally ? 'Saved 🌐' : 'Saved ✓';
    if (res.savedGlobally) {
      victoryGlobalAvailable = true;
      victoryGlobalRows = res.entries;
      victorySavedRowId = res.id;
      victoryLbScope = 'global';
      renderVictoryLeaderboard(false);
      const rankNote = res.rank !== null ? ` — #${res.rank} Global!` : ' globally!';
      showToast(`Saved ${player}'s score (${stats.score.toLocaleString()})${rankNote}`);
    } else {
      victoryGlobalAvailable = false;
      renderVictoryLeaderboard(false);
      showToast(`Saved ${player}'s score locally (${stats.score.toLocaleString()})!`);
    }
  });
});

victoryPrevDayBtn.addEventListener('click', () => {
  activeGhostPayload = null;
  questGame.difficulty = 'daily';
  questDiffSelect.value = 'daily';
  const curKey = questGame.target?.dailyDateKey ?? selectedDailyDateKey;
  selectedDailyDateKey = clampDailyDateKey(shiftDailyDateKey(curKey, -1));
  syncDailyArchiveBar();
  startSpeciesHunt();
});
victoryNextBtn.addEventListener('click', () => {
  activeGhostPayload = null;
  if (questGame.difficulty === 'daily') {
    questGame.difficulty = 'iconic';
    questDiffSelect.value = 'iconic';
  }
  startSpeciesHunt();
});
victoryKeepBtn.addEventListener('click', () => {
  questVictoryEl.classList.add('hidden');
  stopSpeciesHunt();
});

// Geological Time-Travel Scrubber Listeners
timeTravelToggleBtn.addEventListener('click', () => {
  if (!fractalEngine || !fractalData) return;
  const opening = timeTravelBarEl.classList.contains('hidden');
  if (opening) {
    if (fractalEngine.getZoomDepth() > 0) {
      fractalEngine.resetToRoot();
      frameFractalFocus();
    }
    timeTravelBarEl.classList.remove('hidden');
    timeTravelToggleBtn.classList.add('active');
    updateTimeTravelReadout(Number(timeSliderEl.value));
  } else {
    closeTimeTravelBar();
  }
});

timeCloseBtn.addEventListener('click', closeTimeTravelBar);

timeSliderEl.addEventListener('input', () => {
  timeTravelPlaying = false;
  timePlayBtn.textContent = '▶ Play';
  timeTravelCurrentMa = Number(timeSliderEl.value);
  updateTimeTravelReadout(timeTravelCurrentMa);
});

timePlayBtn.addEventListener('click', () => {
  if (!fractalData) return;
  if (timeTravelPlaying) {
    timeTravelPlaying = false;
    timePlayBtn.textContent = '▶ Play';
    return;
  }
  const maxMa = Math.ceil(fractalData.maxAgeMa);
  if (timeTravelCurrentMa <= 1) {
    timeTravelCurrentMa = maxMa;
    timeSliderEl.value = String(maxMa);
    updateTimeTravelReadout(timeTravelCurrentMa);
  }
  timeTravelPlaying = true;
  timePlayBtn.textContent = '⏸ Pause';
});

document.querySelectorAll<HTMLButtonElement>('.time-preset-btn').forEach((btn) => {
  btn.addEventListener('click', () => {
    const rawMa = Number(btn.dataset.ma ?? '0');
    const maxMa = Number(timeSliderEl.max) || 535;
    const clamped = Math.min(maxMa, Math.max(0, rawMa));
    timeTravelPlaying = false;
    timePlayBtn.textContent = '▶ Play';
    timeTravelCurrentMa = clamped;
    timeSliderEl.value = String(clamped);
    updateTimeTravelReadout(clamped);
  });
});

// Custom Pruned Tree Builder Listeners
function getPrunerSourceData(): FractalTreeData | null {
  return fullSourceFractalData ?? fractalData;
}

function renderPrunerChips(): void {
  const src = getPrunerSourceData();
  prunerChipsEl.innerHTML = '';
  if (!src || prunerSelectedIds.length === 0) {
    prunerChipsEl.innerHTML = `<span class="fractal-meta">Add 2–30 species or words above (or click a preset)</span>`;
    prunerBuildBtn.disabled = true;
    return;
  }
  prunerBuildBtn.disabled = prunerSelectedIds.length < 2;
  for (const id of prunerSelectedIds) {
    const chip = document.createElement('span');
    chip.className = 'pruner-chip';
    chip.textContent = src.getDisplayName(id);
    const xBtn = document.createElement('button');
    xBtn.type = 'button';
    xBtn.textContent = '×';
    xBtn.title = 'Remove';
    xBtn.addEventListener('click', () => {
      prunerSelectedIds = prunerSelectedIds.filter((x) => x !== id);
      renderPrunerChips();
    });
    chip.appendChild(xBtn);
    prunerChipsEl.appendChild(chip);
  }
}

function renderPrunerPresets(): void {
  const src = getPrunerSourceData();
  prunerPresetsEl.innerHTML = '';
  if (!src) return;
  const dinoPresets = [
    {
      label: 'Iconic Dinosaurs',
      names: [
        'Tyrannosaurus',
        'Velociraptor',
        'Archaeopteryx',
        'Spinosaurus',
        'Diplodocus',
        'Brachiosaurus',
        'Triceratops',
        'Stegosaurus',
        'Ankylosaurus',
        'Parasaurolophus',
      ],
    },
    {
      label: 'Apex Theropods',
      names: [
        'Tyrannosaurus',
        'Giganotosaurus',
        'Spinosaurus',
        'Allosaurus',
        'Carnotaurus',
        'Velociraptor',
        'Deinonychus',
        'Dilophosaurus',
      ],
    },
  ];
  const candidatePresets =
    src.unitLabel === 'words'
      ? PRUNED_PRESETS_ETYM
      : src.unitLabel === 'genera' && src.title.toLowerCase().includes('dinosaur')
        ? dinoPresets
        : PRUNED_PRESETS_BIO;
  for (const preset of candidatePresets) {
    const matchedIds: number[] = [];
    for (const name of preset.names) {
      const found = src.findExactByName(name);
      if (found !== null && !matchedIds.includes(found)) matchedIds.push(found);
    }
    if (matchedIds.length < 2) continue;
    const btn = document.createElement('button');
    btn.type = 'button';
    btn.className = 'btn btn-compact';
    btn.textContent = `✨ ${preset.label}`;
    btn.addEventListener('click', () => {
      prunerSelectedIds = [...matchedIds];
      renderPrunerChips();
      showToast(`Loaded ${matchedIds.length} picks from "${preset.label}"`);
    });
    prunerPresetsEl.appendChild(btn);
  }
}

function renderPrunerSearch(query: string): void {
  const src = getPrunerSourceData();
  const q = query.trim();
  prunerResultsEl.innerHTML = '';
  if (!q || !src) {
    prunerResultsEl.classList.add('hidden');
    return;
  }
  const hits = src.search(q, 14);
  if (hits.length === 0) {
    prunerResultsEl.classList.add('hidden');
    return;
  }
  for (const id of hits) {
    const li = document.createElement('li');
    li.appendChild(createSearchLabelSpan(src.getDisplayName(id), src.getCommonName(id)));
    const tag = document.createElement('span');
    tag.className = 'result-tag';
    tag.textContent = prunerSelectedIds.includes(id)
      ? 'added'
      : src.isLeaf(id)
        ? src.unitSingular
        : `${src.leafCounts[id].toLocaleString()}`;
    li.appendChild(tag);
    li.addEventListener('click', () => {
      if (!prunerSelectedIds.includes(id)) {
        if (prunerSelectedIds.length >= 30) {
          showToast('Maximum 30 picks for a clean custom tree');
          return;
        }
        prunerSelectedIds.push(id);
        renderPrunerChips();
      }
      prunerSearchEl.value = '';
      prunerResultsEl.classList.add('hidden');
    });
    prunerResultsEl.appendChild(li);
  }
  prunerResultsEl.classList.remove('hidden');
}

openPrunerBtn.addEventListener('click', () => {
  if (!isFractalMode() || !fractalData) {
    showToast('Custom Pruned Tree works on any fractal dataset (Vertebrates, Mammals, Etymology, Languages)');
    return;
  }
  renderPrunerPresets();
  renderPrunerChips();
  prunerSearchEl.value = '';
  prunerResultsEl.classList.add('hidden');
  prunerModalEl.classList.remove('hidden');
  prunerSearchEl.focus();
});
prunerCloseBtn.addEventListener('click', () => prunerModalEl.classList.add('hidden'));
prunerSearchEl.addEventListener('input', () => renderPrunerSearch(prunerSearchEl.value));
prunerClearBtn.addEventListener('click', () => {
  prunerSelectedIds = [];
  renderPrunerChips();
});
prunerBuildBtn.addEventListener('click', () => {
  const src = getPrunerSourceData();
  if (!src || prunerSelectedIds.length < 2) return;
  const pruned = buildPrunedFractalDataset(src, prunerSelectedIds);
  if (!pruned) {
    showToast('Need at least 2 valid picks to build a pruned tree');
    return;
  }
  if (!fullSourceFractalData) {
    fullSourceFractalData = src;
  }
  prunerModalEl.classList.add('hidden');
  if (questGame.active) stopSpeciesHunt();
  loadFractalDatasetData(pruned);
  restoreFullTreeBtn.classList.remove('hidden');
  showToast(`Built Custom Pruned Tree (${pruned.speciesCount} ${pruned.unitLabel}) — ready to explore or Export 3D!`);
});

restoreFullTreeBtn.addEventListener('click', () => {
  if (!fullSourceFractalData) return;
  const restored = fullSourceFractalData;
  fullSourceFractalData = null;
  restoreFullTreeBtn.classList.add('hidden');
  loadFractalDatasetData(restored);
  showToast(`Restored full ${restored.title}`);
});

// 3D-Printable STL / GLB Export Listeners
openExportBtn.addEventListener('click', () => {
  exportModalEl.classList.remove('hidden');
});
exportCloseBtn.addEventListener('click', () => {
  exportModalEl.classList.add('hidden');
});
exportHeightSlider.addEventListener('input', () => {
  exportHeightValEl.textContent = `${exportHeightSlider.value} mm`;
});
exportMinDiamSlider.addEventListener('input', () => {
  exportMinDiamValEl.textContent = `${Number(exportMinDiamSlider.value).toFixed(1)} mm`;
});

async function handleExport3D(format: 'stl' | 'glb'): Promise<void> {
  let branches: ExportBranchSpec[] = [];
  let filenameBase = 'phylotree';

  if (fractalEngine && fractalData) {
    branches = fractalEngine.getExportableBranches();
    filenameBase = fractalData.title;
  } else if (trees[0]) {
    filenameBase = datasetSelect.selectedOptions[0]?.textContent || 'phylotree';
    for (const rec of trees[0].branches.values()) {
      const cp = rec.curveParams;
      branches.push({
        p0: cp.p0.clone(),
        p1: cp.p1.clone(),
        p2: cp.p2.clone(),
        startTangent: cp.startTangent.clone(),
        startU: cp.startU.clone(),
        startRadius: cp.startRadius,
        bodyRadius: cp.bodyRadius,
        endRadius: cp.endRadius,
        isRootBase: cp.isRootBase,
        isLeaf: rec.clade.children.length === 0,
      });
    }
  }

  if (branches.length === 0) {
    showToast('No visible 3D branches to export');
    return;
  }

  const heightMm = Number(exportHeightSlider.value) || 120;
  const minBranchRadiusMm = (Number(exportMinDiamSlider.value) || 2.2) * 0.5;
  const includeBase = exportBaseToggle.checked;
  const includeCanopyBuds = exportBudsToggle.checked;

  showToast(`Generating ${format.toUpperCase()} (${branches.length} branches)…`);
  try {
    const res = await exportTreeModel(branches, {
      format,
      filenameBase,
      targetHeightMm: heightMm,
      minBranchRadiusMm,
      includeBase,
      includeCanopyBuds,
    });
    exportModalEl.classList.add('hidden');
    showToast(`Exported ${format.toUpperCase()} (${res.branchCount} branches, ${res.heightMm}mm tall)!`);
  } catch (err) {
    console.error('3D export failed:', err);
    showToast('3D export failed — check console for details');
  }
}

exportStlBtn.addEventListener('click', () => void handleExport3D('stl'));
exportGlbBtn.addEventListener('click', () => void handleExport3D('glb'));

window.addEventListener('keydown', (e) => {
  if (!questGame.active || questGame.won || e.repeat) return;
  if (e.target instanceof HTMLElement) {
    const tag = e.target.tagName;
    if (tag === 'INPUT' || tag === 'TEXTAREA' || tag === 'SELECT') return;
  }
  if (e.code === 'KeyH') {
    triggerQuestHint();
  }
});

fractalResetBtn.addEventListener('click', () => {
  if (!fractalEngine) return;
  fractalEngine.resetToRoot();
  if (antController.isActive()) {
    antController.spawnAtTreeBase();
  } else {
    selectFractalNode(null);
    frameFractalFocus();
  }
});

depth3dDecBtn.addEventListener('click', () => {
  if (!fractalEngine) return;
  fractalEngine.setDisplayDepth(fractalEngine.getDisplayDepth() - 1);
  depth3dValEl.textContent = String(fractalEngine.getDisplayDepth());
});

depth3dIncBtn.addEventListener('click', () => {
  if (!fractalEngine) return;
  fractalEngine.setDisplayDepth(fractalEngine.getDisplayDepth() + 1);
  depth3dValEl.textContent = String(fractalEngine.getDisplayDepth());
});

datasetSelect.addEventListener('change', () => {
  currentExternalTreeUrl = null;
  currentExternalTreeTitle = null;
  fullSourceFractalData = null;
  prunerSelectedIds = [];
  restoreFullTreeBtn.classList.add('hidden');
  void loadDatasetUrl(datasetSelect.value);
});

function switchDinosaurHypothesis(url: string): void {
  if (currentDatasetUrl === url) return;
  currentExternalTreeUrl = null;
  currentExternalTreeTitle = null;
  fullSourceFractalData = null;
  prunerSelectedIds = [];
  restoreFullTreeBtn.classList.add('hidden');
  datasetSelect.value = url;
  void loadDatasetUrl(url);
}

dinoHypClassicBtn.addEventListener('click', () =>
  switchDinosaurHypothesis('/data/dinosaurs.fractal.json'),
);
dinoHypOrnithBtn.addEventListener('click', () =>
  switchDinosaurHypothesis('/data/dinosaurs-ornithoscelida.fractal.json'),
);
dinoCardClassicEl.addEventListener('click', () =>
  switchDinosaurHypothesis('/data/dinosaurs.fractal.json'),
);
dinoCardOrnithEl.addEventListener('click', () =>
  switchDinosaurHypothesis('/data/dinosaurs-ornithoscelida.fractal.json'),
);

const SAMPLE_IQTREE_GCF_NEWICK =
  '((((((((Homo_sapiens:6.5,(Pan_troglodytes:2.1,Pan_paniscus:2.1)100/94/92:4.4)100/70/68:2.4,Gorilla_gorilla:8.9)100/86/84:6.6,(Pongo_abelii:3.4,Pongo_pygmaeus:3.4)100/97/95:12.1)100/96/93:4.5,(Hylobates_lar:8.0,Symphalangus_syndactylus:8.0)100/91/88:12.0)100/98/96:9.0,(((Macaca_mulatta:9.5,Papio_anubis:9.5)100/82/79:4.5,Chlorocebus_sabaeus:14.0)100/76/74:4.5,(Colobus_guereza:11.0,Nasalis_larvatus:11.0)100/88/85:7.5)100/95/92:10.5)100/92/89:14.0,(((Callithrix_jacchus:15.0,Saimiri_boliviensis:15.0)100/54/58:5.0,(Ateles_geoffroyi:13.0,Alouatta_palliata:13.0)100/61/63:7.0)100/78/76:5.0,Aotus_nancymaae:25.0)100/90/88:18.0)100/88/85:19.0,(Carlito_syrichta:36.0,Tarsius_wallacei:36.0)100/99/97:26.0)100/58/61:6.0,((Lemur_catta:24.0,Propithecus_coquereli:24.0)100/66/69:18.0,(Otolemur_garnettii:29.0,Nycticebus_bengalensis:29.0)100/84/81:13.0)100/94/91:26.0);';

function openImportModal(): void {
  setImportStatus('hidden', '');
  if (currentExternalTreeUrl && !importUrlInput.value) {
    importUrlInput.value = currentExternalTreeUrl;
  }
  importModalEl.classList.remove('hidden');
  window.setTimeout(() => importUrlInput.focus(), 40);
}

openImportBtn.addEventListener('click', openImportModal);
importCloseBtn.addEventListener('click', () => {
  importModalEl.classList.add('hidden');
});
importModalEl.addEventListener('click', (e) => {
  if (e.target === importModalEl) importModalEl.classList.add('hidden');
});

importUrlBtn.addEventListener('click', () => {
  void loadTreeFromExternalUrl(importUrlInput.value, importTitleInput.value);
});
importUrlInput.addEventListener('keydown', (e) => {
  if (e.key === 'Enter') {
    e.preventDefault();
    void loadTreeFromExternalUrl(importUrlInput.value, importTitleInput.value);
  }
});

importSamplePrimatesBtn.addEventListener('click', () => {
  const sampleUrl = `${window.location.origin}/data/primates.nwk`;
  importUrlInput.value = sampleUrl;
  importTitleInput.value = 'Primates Phylogeny (Newick URL)';
  void loadTreeFromExternalUrl(sampleUrl, importTitleInput.value);
});

importSampleIqtreeBtn.addEventListener('click', () => {
  importTextInput.value = SAMPLE_IQTREE_GCF_NEWICK;
  importTitleInput.value = 'Primates IQ-TREE Concordance (.cf.tree Demo)';
  try {
    currentExternalTreeUrl = null;
    currentExternalTreeTitle = null;
    currentDatasetUrl = 'iqtree-demo.cf.tree';
    const info = loadTreeFromText(
      SAMPLE_IQTREE_GCF_NEWICK,
      'primates.cf.tree',
      importTitleInput.value,
      'IQ-TREE UFBoot/gCF/sCF Demo',
    );
    syncUrl();
    importModalEl.classList.add('hidden');
    showToast(
      `Generated "${info.title}" (${info.speciesCount} species) — 3D Spanish Moss driven by real gCF!`,
    );
  } catch (err) {
    setImportStatus('error', err instanceof Error ? err.message : 'Could not parse demo tree.');
  }
});

importFileBtn.addEventListener('click', () => {
  treeUploadInput.click();
});

importTextBtn.addEventListener('click', () => {
  const raw = importTextInput.value.trim();
  if (!raw) {
    setImportStatus('error', 'Paste a Newick, NEXUS, or PhyloXML string first.');
    return;
  }
  try {
    currentExternalTreeUrl = null;
    currentExternalTreeTitle = null;
    currentDatasetUrl = 'pasted-tree.nwk';
    const info = loadTreeFromText(
      raw,
      'pasted-tree.nwk',
      importTitleInput.value.trim() || 'Custom Pasted Tree',
      'Pasted Newick / NEXUS text',
    );
    syncUrl();
    setImportStatus('hidden', '');
    importModalEl.classList.add('hidden');
    showToast(
      info.hasConcordance
        ? `Generated "${info.title}" (${info.speciesCount.toLocaleString()} taxa) — IQ-TREE gCF Spanish Moss active!`
        : `Generated "${info.title}" (${info.speciesCount.toLocaleString()} taxa)!`,
    );
  } catch (err) {
    setImportStatus('error', err instanceof Error ? err.message : 'Invalid Newick / NEXUS text.');
  }
});

async function handleUploadedFile(file: File): Promise<void> {
  try {
    const text = await file.text();
    currentExternalTreeUrl = null;
    currentExternalTreeTitle = null;
    currentDatasetUrl = file.name;
    const customTitle = importTitleInput.value.trim() || undefined;
    if (file.name.toLowerCase().endsWith('.json')) {
      const json = JSON.parse(text) as RawFractalDataset;
      if (customTitle) json.title = customTitle;
      loadFractalDataset(json);
      showToast(`Loaded ${file.name}`);
    } else {
      const info = loadTreeFromText(text, file.name, customTitle, `Local file: ${file.name}`);
      showToast(
        info.hasConcordance
          ? `Loaded ${file.name} (${info.speciesCount.toLocaleString()} taxa) — IQ-TREE gCF Spanish Moss active!`
          : `Loaded ${file.name} (${info.speciesCount.toLocaleString()} taxa)`,
      );
    }
    importModalEl.classList.add('hidden');
    setImportStatus('hidden', '');
    syncUrl();
  } catch (err) {
    const msg = err instanceof Error ? err.message : 'Invalid tree file';
    cladeNameEl.textContent = msg;
    setImportStatus('error', escapeHtmlAttr(msg));
    showToast(msg);
  }
}

treeUploadInput.addEventListener('change', () => {
  const file = treeUploadInput.files?.[0];
  if (file) void handleUploadedFile(file);
  treeUploadInput.value = '';
});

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
  if (fractalEngine) {
    fractalEngine.setSeed(currentSeed);
    if (antController.isActive()) {
      antController.spawnAtTreeBase();
    } else {
      frameFractalFocus();
    }
  } else {
    rebuildPrimaryTree();
  }
  syncUrl();
});

applySeedBtn.addEventListener('click', () => {
  const parsed = Number.parseInt(seedInput.value, 10);
  if (Number.isFinite(parsed) && parsed > 0) {
    currentSeed = parsed;
    if (fractalEngine) {
      fractalEngine.setSeed(currentSeed);
      frameFractalFocus();
    } else {
      rebuildPrimaryTree();
    }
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

plantBtn.addEventListener('click', () => {
  if (isFractalMode()) {
    showToast('Plant Subtree applies to single-tree datasets');
  } else {
    plantSubtree();
  }
});

todSlider.addEventListener('input', () => {
  const h = Number.parseFloat(todSlider.value);
  environment.setTimeOfDay(h);
  todReadout.textContent = formatTimeOfDay(h);
  markShadowsDirty();
  syncUrl();
});

lengthModeSelect.addEventListener('change', () => {
  lengthMode = lengthModeSelect.value as LengthMode;
  tree2d.setLengthMode(lengthMode);
  if (fractalEngine && fractalData) {
    fractalEngine.setLengthMode(lengthMode);
    if (antController.isActive()) {
      syncAntAdapter();
      antController.spawnAtTreeBase();
    }
    if (lengthMode === 'branchLength') {
      showToast(
        fractalData.distanceUnit === 'compression'
          ? 'Branch lengths scaled by zlib compression distance'
          : fractalData.hasDates()
            ? 'Branch lengths scaled by evolutionary time (Ma)'
            : 'This dataset has uniform branch lengths',
      );
    }
  } else {
    if (currentRootClade && lengthMode === 'branchLength' && !hasBranchLengths(currentRootClade)) {
      showToast('This dataset has no branch lengths — try Tree of Life or Primates');
    }
    rebuildPrimaryTree();
  }
  syncUrl();
});

thicknessModeSelect.addEventListener('change', () => {
  thicknessMode = thicknessModeSelect.value as ThicknessMode;
  if (!isFractalMode()) rebuildPrimaryTree();
  syncUrl();
});

colorModeSelect.addEventListener('change', () => {
  applyColorMode(colorModeSelect.value as ColorMode, true);
  syncUrl();
});

phyloToggleMossBtn.addEventListener('click', () => {
  const next: ColorMode = colorMode === 'moss' ? 'bark' : 'moss';
  applyColorMode(next, true);
  syncPhylogenomicToggleUI();
  syncUrl();
});

phyloToggleReticsBtn.addEventListener('click', () => {
  if (!fractalEngine) return;
  const cur = fractalEngine.getPhylogenomicSettings();
  fractalEngine.setPhylogenomicSettings({ showReticulations: !cur.showReticulations });
  syncPhylogenomicToggleUI();
});

phyloToggleWgdBtn.addEventListener('click', () => {
  if (!fractalEngine) return;
  const cur = fractalEngine.getPhylogenomicSettings();
  fractalEngine.setPhylogenomicSettings({ showWgd: !cur.showWgd });
  syncPhylogenomicToggleUI();
});

phyloToggleGhostsBtn.addEventListener('click', () => {
  if (!fractalEngine) return;
  const cur = fractalEngine.getPhylogenomicSettings();
  fractalEngine.setPhylogenomicSettings({ showGhostTrees: !cur.showGhostTrees });
  syncPhylogenomicToggleUI();
});

for (const btn of phyloFilterBtns) {
  btn.addEventListener('click', () => {
    if (!fractalEngine) return;
    const filter = (btn.dataset.reticFilter ?? 'all') as ReticulationFilter;
    fractalEngine.setPhylogenomicSettings({
      showReticulations: true,
      reticulationFilter: filter,
    });
    syncPhylogenomicToggleUI();
  });
}

labelModeSelect.addEventListener('change', () => {
  labelMode = labelModeSelect.value as LabelMode;
  syncUrl();
});

qualityModeSelect.addEventListener('change', () => {
  const next = qualityModeSelect.value as QualitySetting;
  qualitySetting = next;
  try {
    window.localStorage.setItem(QUALITY_STORAGE_KEY, next);
  } catch {
    // Ignore storage errors
  }
  const targetTier: ResolvedQuality = next === 'auto' ? detectInitialQuality() : next;
  applyResolvedQuality(targetTier);
  const label =
    next === 'auto'
      ? `Auto (${targetTier})`
      : next === 'performance'
        ? 'Performance (iGPU / TV)'
        : next === 'balanced'
          ? 'Balanced'
          : 'High';
  showToast(`Graphics Quality: ${label}`);
});

foliageToggle.addEventListener('change', () => {
  showFoliage = foliageToggle.checked;
  for (const t of trees) t.foliage.setVisible(showFoliage);
  fractalEngine?.setShowFoliage(showFoliage);
  markShadowsDirty();
  syncUrl();
});

subtreeGlowToggle.addEventListener('change', () => {
  highlightSubtree = subtreeGlowToggle.checked;
  tree2d.setHighlightSubtree(highlightSubtree);
  refreshClassicHighlights();
  fractalEngine?.setHighlightSubtree(highlightSubtree);
});

diveBtn.addEventListener('click', () => {
  searchInput.blur();
  diveBtn.blur();
  if (selectedFractalId !== null) {
    if (tree2d.isActive()) {
      tree2d.focusFractalNode(selectedFractalId);
    } else if (fractalEngine) {
      fractalEngine.startDiveToNode(selectedFractalId);
    }
  }
});

walkLineageBtn.addEventListener('click', () => {
  if (tree2d.isActive()) setViewDimension('3d');
  startWalkLineage();
});
jumpBtn.addEventListener('click', () => {
  if (isFractalMode()) {
    if (selectedFractalId !== null) {
      if (tree2d.isActive()) tree2d.revealFractalNode(selectedFractalId, true);
      else fractalEngine?.startDiveToNode(selectedFractalId);
    }
  } else if (selectedClade) {
    if (tree2d.isActive()) tree2d.centerOnNode(selectedClade.id);
    else jumpToClade(selectedClade);
  }
});

setABtn.addEventListener('click', () => {
  if (isFractalMode()) {
    if (selectedFractalId !== null) setFractalMrca('A', selectedFractalId);
  } else if (selectedClade) {
    setMrcaClade('A', selectedClade);
  }
});

setBBtn.addEventListener('click', () => {
  if (isFractalMode()) {
    if (selectedFractalId !== null) setFractalMrca('B', selectedFractalId);
  } else if (selectedClade) {
    setMrcaClade('B', selectedClade);
  }
});

mrcaClearBtn.addEventListener('click', clearMrca);
mrcaFlyBtn.addEventListener('click', frameMrca);
wikiSourceBackBtn.addEventListener('click', () => {
  if (!antController.isActive()) return;
  antController.clearHighlightForkBranch();
  const antBranchId = antController.getCurrentBranchId();
  if (isFractalMode()) {
    selectFractalNode(antBranchId);
  } else if (trees[0]) {
    const rec = trees[0].branches.get(antBranchId);
    if (rec) selectClade(rec.clade);
  }
});

tourPauseBtn.addEventListener('click', () => {
  const paused = cameraRig.toggleTourPause();
  tourPauseBtn.textContent = paused ? 'Resume' : 'Pause';
});
tourStopBtn.addEventListener('click', () => cameraRig.stopLineageTour());

// Top-bar quick search (instant local search + live Open Tree TNRS autocomplete across 2.38M species)
let liveSearchTimer: number | null = null;
let liveSearchAbort: AbortController | null = null;

function appendLiveSearchItems(matches: OpenTreeSearchMatch[], data: FractalTreeData): void {
  const existingNames = new Set<string>();
  for (const li of searchResultsEl.querySelectorAll('li')) {
    const t = li.firstChild?.textContent?.trim().toLowerCase();
    if (t) existingNames.add(t);
  }

  for (const m of matches) {
    if (existingNames.has(m.name.toLowerCase())) continue;
    existingNames.add(m.name.toLowerCase());

    const li = document.createElement('li');
    const nameSpan = document.createElement('span');
    nameSpan.textContent = m.name;
    li.appendChild(nameSpan);

    const tag = document.createElement('span');
    tag.className = 'leaf-tag';
    tag.textContent = m.isHigher ? 'Open Tree clade' : 'Open Tree species';
    li.appendChild(tag);

    li.addEventListener('click', () => {
      searchResultsEl.classList.add('hidden');
      showToast(`Fetching lineage for ${m.name}…`);
      void openTreeClient.resolveAndStitchTaxon(data, m.ottId).then((localId) => {
        if (localId === null || fractalData !== data) {
          showToast(`Could not locate ${m.name} in synthetic tree`);
          return;
        }
        selectFractalNode(localId);
        if (tree2d.isActive()) {
          tree2d.revealFractalNode(localId, true);
        } else {
          fractalEngine?.startDiveToNode(localId);
        }
      });
    });
    searchResultsEl.appendChild(li);
  }
  if (searchResultsEl.children.length > 0) {
    searchResultsEl.classList.remove('hidden');
  }
}

function renderSearchResults(query: string): void {
  const q = query.trim().toLowerCase();
  searchResultsEl.innerHTML = '';
  if (liveSearchTimer !== null) {
    window.clearTimeout(liveSearchTimer);
    liveSearchTimer = null;
  }
  if (liveSearchAbort) {
    liveSearchAbort.abort();
    liveSearchAbort = null;
  }
  if (!q) {
    searchResultsEl.classList.add('hidden');
    return;
  }

  if (isFractalMode() && fractalData && fractalEngine) {
    const data = fractalData;
    const matches = data.search(q, 15);
    const shownSciLower = new Set<string>();
    for (const id of matches) {
      const displayName = data.names[id];
      shownSciLower.add(displayName.toLowerCase());
      const li = document.createElement('li');
      li.appendChild(createSearchLabelSpan(displayName, data.getCommonName(id)));

      const tag = document.createElement('span');
      tag.className = 'leaf-tag';
      tag.textContent = data.isLeaf(id)
        ? data.unitSingular
        : `${data.leafCounts[id].toLocaleString()}`;
      li.appendChild(tag);

      li.addEventListener('click', () => {
        selectFractalNode(id);
        if (tree2d.isActive()) {
          tree2d.revealFractalNode(id, true);
        } else if (antController.isActive() && !(questGame.active && questGame.playMode === 'ant')) {
          fractalEngine?.jumpFocusToNode(id);
          fractalEngine?.ensurePathExpanded(id, 3);
          antController.spawnOnBranch(id);
        } else {
          fractalEngine?.startDiveToNode(id);
        }
        searchResultsEl.classList.add('hidden');
      });
      searchResultsEl.appendChild(li);
    }

    // For Live Open Tree (2.38M species), also surface matching common animals immediately!
    if (data.isStreaming && data.unitLabel === 'species') {
      const commonMatches = matchCommonNameQuery(q);
      let added = 0;
      for (const cm of commonMatches) {
        if (added >= 6) break;
        if (cm.scientificCandidates.some((c) => shownSciLower.has(c))) continue;
        shownSciLower.add(cm.scientificPrimary.toLowerCase());
        added++;
        const li = document.createElement('li');
        li.appendChild(createSearchLabelSpan(cm.scientificPrimary, cm.label));
        const tag = document.createElement('span');
        tag.className = 'leaf-tag';
        tag.textContent = 'Open Tree';
        li.appendChild(tag);
        li.addEventListener('click', () => {
          searchResultsEl.classList.add('hidden');
          showToast(`Fetching lineage for ${cm.label} (${cm.scientificPrimary})…`);
          void openTreeClient.resolveNameAndStitch(data, cm.scientificPrimary).then((localId) => {
            if (localId === null || fractalData !== data) {
              showToast(`Could not locate ${cm.label} in synthetic tree`);
              return;
            }
            selectFractalNode(localId);
            if (tree2d.isActive()) {
              tree2d.revealFractalNode(localId, true);
            } else {
              fractalEngine?.startDiveToNode(localId);
            }
          });
        });
        searchResultsEl.appendChild(li);
      }
    }

    if (searchResultsEl.children.length > 0) {
      searchResultsEl.classList.remove('hidden');
    } else if (!data.isStreaming) {
      searchResultsEl.classList.add('hidden');
    }

    // For Live Open Tree of Life (2.38M species), also query TNRS autocomplete live!
    if (data.isStreaming && q.length >= 2) {
      if (matches.length === 0) {
        const loadingLi = document.createElement('li');
        loadingLi.textContent = `Searching 2.38M species for "${query.trim()}"…`;
        loadingLi.style.opacity = '0.7';
        loadingLi.dataset.loadingItem = '1';
        searchResultsEl.appendChild(loadingLi);
        searchResultsEl.classList.remove('hidden');
      }

      liveSearchTimer = window.setTimeout(() => {
        const ctrl = new AbortController();
        liveSearchAbort = ctrl;
        void openTreeClient
          .autocomplete(query.trim(), ctrl.signal)
          .then((liveMatches) => {
            if (ctrl.signal.aborted || fractalData !== data) return;
            for (const el of searchResultsEl.querySelectorAll('[data-loading-item="1"]')) {
              el.remove();
            }
            appendLiveSearchItems(liveMatches, data);
            if (searchResultsEl.children.length === 0) {
              searchResultsEl.classList.add('hidden');
            }
          })
          .catch(() => {
            // Aborted or network hiccup
          });
      }, 200);
    }
    return;
  }

  const commonHitSet = new Set(
    matchCommonNameQuery(q).flatMap((m) => m.scientificCandidates),
  );
  const matches = allNamedClades
    .filter((c) => {
      const low = c.name.toLowerCase();
      return low.includes(q) || commonHitSet.has(low);
    })
    .slice(0, 25);

  if (matches.length === 0) {
    searchResultsEl.classList.add('hidden');
    return;
  }

  for (const clade of matches) {
    const li = document.createElement('li');
    li.appendChild(createSearchLabelSpan(clade.name, getCommonNameForScientific(clade.name)));

    if (clade.children.length === 0) {
      const tag = document.createElement('span');
      tag.className = 'leaf-tag';
      tag.textContent = 'species';
      li.appendChild(tag);
    }

    li.addEventListener('click', () => {
      selectClade(clade);
      if (tree2d.isActive()) {
        tree2d.centerOnNode(clade.id);
      } else {
        jumpToClade(clade);
      }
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
  renderer.setPixelRatio(computeSmartPixelRatio(resolvedQuality));
  renderer.setSize(window.innerWidth, window.innerHeight);
  tree2d.resize();
  syncMobileBackdrop();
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
let lastLiveBranchCount = -1;
let lastQuestTimerText = '';
let lastGhostStatusText = '';
let antShadowThrottle = 0;

// Adaptive quality monitor (only active when qualitySetting === 'auto')
let perfWindowFrames = 0;
let perfWindowMs = 0;
let slowWindowStreak = 0;
let lastFramePerfNow = performance.now();

// Stationary-camera cache for classic tree label decluttering
const classicLabelCamPos = new THREE.Vector3(Infinity, Infinity, Infinity);
const classicLabelCamQuat = new THREE.Quaternion(0, 0, 0, 0);
let classicLabelFov = -1;
let classicLabelViewW = -1;
let classicLabelViewH = -1;
let classicLabelMode: LabelMode | null = null;
let classicLabelPriorityKey = '';
let classicLabelTreeCount = -1;

function animate(): void {
  requestAnimationFrame(animate);

  // Skip rendering & simulation work while browser tab is hidden
  if (document.hidden) {
    lastFramePerfNow = performance.now();
    return;
  }

  const nowMs = performance.now();
  const rawFrameMs = nowMs - lastFramePerfNow;
  lastFramePerfNow = nowMs;

  const dt = Math.min(clock.getDelta(), 0.1);
  const elapsed = clock.elapsedTime;

  if (tree2d.isActive()) {
    tree2d.renderIfNeeded();
    return;
  }

  // Adaptive step-down in Auto mode if sustained frame times stay below ~28 FPS
  if (qualitySetting === 'auto' && resolvedQuality !== 'performance' && rawFrameMs > 2 && rawFrameMs < 250) {
    perfWindowFrames++;
    perfWindowMs += rawFrameMs;
    if (perfWindowFrames >= 45) {
      const avgMs = perfWindowMs / perfWindowFrames;
      perfWindowFrames = 0;
      perfWindowMs = 0;
      if (avgMs > 36) {
        slowWindowStreak++;
        if (slowWindowStreak >= 2) {
          slowWindowStreak = 0;
          const nextTier: ResolvedQuality =
            resolvedQuality === 'high' ? 'balanced' : 'performance';
          applyResolvedQuality(nextTier);
        }
      } else {
        slowWindowStreak = 0;
      }
    }
  }

  cameraRig.update(dt);
  antController.update(dt, elapsed);
  environment.update(elapsed);

  const occupiedLabelBoxes: ScreenBox[] = [];
  const viewW = window.innerWidth;
  const viewH = window.innerHeight;

  if (fractalEngine) {
    const priorityIds = new Set<number>();
    if (selectedFractalId !== null) priorityIds.add(selectedFractalId);
    if (hoveredFractalId !== null) priorityIds.add(hoveredFractalId);
    if (antPreviewBranchId !== null) priorityIds.add(antPreviewBranchId);
    if (fractalMrcaA !== null) priorityIds.add(fractalMrcaA);
    if (fractalMrcaB !== null) priorityIds.add(fractalMrcaB);
    if (activeFractalMrca) priorityIds.add(activeFractalMrca.mrca);
    if (metazooaGame.bestMrcaId !== null) priorityIds.add(metazooaGame.bestMrcaId);
    if (inspectedGuessId !== null) {
      const g = metazooaGame.guesses.find((x) => x.guessId === inspectedGuessId);
      if (g) {
        priorityIds.add(g.mrcaId);
        priorityIds.add(g.guessId);
      }
    }

    fractalEngine.update(
      dt,
      elapsed,
      camera,
      cameraRig.orbit.target,
      viewW,
      viewH,
      labelMode,
      priorityIds,
      occupiedLabelBoxes,
      antController.isActive(),
      cameraRig.getMode() === 'fly',
    );
    const liveCount = fractalEngine.getActiveBranchCount();
    if (liveCount !== lastLiveBranchCount) {
      lastLiveBranchCount = liveCount;
      fractalLiveBadge.textContent = `${liveCount} live branches`;
    }
  } else {
    environment.resetGroundTransform();
    const priorityIds = new Set<number>();
    if (selectedClade) priorityIds.add(selectedClade.id);
    if (hoveredClade) priorityIds.add(hoveredClade.id);
    if (antPreviewBranchId !== null) priorityIds.add(antPreviewBranchId);
    if (mrcaA) priorityIds.add(mrcaA.id);
    if (mrcaB) priorityIds.add(mrcaB.id);
    if (activeMrca) priorityIds.add(activeMrca.mrca.id);

    for (const t of trees) {
      t.foliage.updateWind(elapsed);
    }

    let priorityKey = '';
    for (const id of priorityIds) priorityKey += `${id},`;
    const camPos = camera.position;
    const camQuat = camera.quaternion;
    const classicLabelsDirty =
      camPos.distanceToSquared(classicLabelCamPos) >= 1e-6 ||
      Math.abs(camQuat.x - classicLabelCamQuat.x) >= 1e-5 ||
      Math.abs(camQuat.y - classicLabelCamQuat.y) >= 1e-5 ||
      Math.abs(camQuat.z - classicLabelCamQuat.z) >= 1e-5 ||
      Math.abs(camQuat.w - classicLabelCamQuat.w) >= 1e-5 ||
      camera.fov !== classicLabelFov ||
      viewW !== classicLabelViewW ||
      viewH !== classicLabelViewH ||
      labelMode !== classicLabelMode ||
      priorityKey !== classicLabelPriorityKey ||
      trees.length !== classicLabelTreeCount;

    if (classicLabelsDirty) {
      classicLabelCamPos.copy(camPos);
      classicLabelCamQuat.copy(camQuat);
      classicLabelFov = camera.fov;
      classicLabelViewW = viewW;
      classicLabelViewH = viewH;
      classicLabelMode = labelMode;
      classicLabelPriorityKey = priorityKey;
      classicLabelTreeCount = trees.length;
      for (const t of trees) {
        t.updateLabelLod(camera, viewW, viewH, labelMode, priorityIds, occupiedLabelBoxes);
      }
    }
  }

  if (selectionRingGroup.visible) {
    const pulse = 1 + Math.sin(elapsed * 3.6) * 0.03;
    selectionRingInner.scale.setScalar(pulse);
    selectionRingOuter.scale.setScalar(1 + Math.sin(elapsed * 3.6 - 0.8) * 0.05);
  }

  if (mrcaBeaconGroup.visible) {
    const pulse = 1 + Math.sin(elapsed * 4.0) * 0.16;
    beaconCore.scale.setScalar(pulse);
    beaconRing.rotation.z = elapsed * 1.4;
    beaconRing.rotation.x = Math.PI / 2 + Math.sin(elapsed * 2.0) * 0.35;
  }

  if (questGame.active) {
    if (!questGame.won) {
      const nextTimerText = formatTimer(questGame.getElapsedSeconds());
      if (nextTimerText !== lastQuestTimerText) {
        lastQuestTimerText = nextTimerText;
        questTimerEl.textContent = nextTimerText;
      }
      if (questGame.playMode === 'ant' && antController.isActive()) {
        const pose = antController.getCurrentPoseState();
        questGame.sampleGhostFrame(pose.branchId, pose.t, pose.theta);
      }
    }
    if (ghostAnt.isActive() && fractalEngine) {
      const ghostState = ghostAnt.update(elapsed, (bid, t, theta) =>
        fractalEngine!.getBranchSurfacePoint(bid, t, theta),
      );
      if (ghostState && activeGhostPayload) {
        // Keep ghost branch expanded when nearby so the cyan ghost ant stays visible on the tree
        if (
          !ghostAnt.group.visible &&
          ghostState.branchId !== lastGhostExpandedBranch &&
          fractalData &&
          ghostState.branchId >= 0 &&
          ghostState.branchId < fractalData.nodeCount
        ) {
          lastGhostExpandedBranch = ghostState.branchId;
          fractalEngine.ensurePathExpanded(ghostState.branchId, 2);
        }
        let nextGhostText = '';
        if (ghostState.finished && !questGame.won) {
          nextGhostText = `${formatTimer(activeGhostPayload.e)} (finished!)`;
        } else if (!questGame.won && fractalData) {
          const ghostClade = fractalData.getCommonName(ghostState.branchId) ?? fractalData.getDisplayName(ghostState.branchId);
          nextGhostText = `${formatTimer(activeGhostPayload.e)} · on ${ghostClade}`;
        }
        if (nextGhostText && nextGhostText !== lastGhostStatusText) {
          lastGhostStatusText = nextGhostText;
          questGhostTimeEl.textContent = nextGhostText;
        }
      }
    }
    updateQuestBeacon();
    updateBestMrcaBeacon(elapsed);
    if (questBeaconGroup.visible) {
      const pulse = 1 + Math.sin(elapsed * 5.0) * 0.18;
      questBeaconCore.scale.setScalar(pulse);
      questBeaconCore.rotation.y = elapsed * 2.2;
      questBeaconRing.rotation.z = -elapsed * 1.8;
    }
  } else {
    bestMrcaBeaconGroup.visible = false;
    if (bestMrcaLabelSprite) bestMrcaLabelSprite.visible = false;
  }

  if (timeTravelPlaying && fractalData) {
    const maxMa = Math.ceil(fractalData.maxAgeMa);
    const speedMaPerSec = Math.max(0.8, maxMa / 12);
    timeTravelCurrentMa = Math.max(0, timeTravelCurrentMa - dt * speedMaPerSec);
    timeSliderEl.value =
      maxMa <= 25 ? timeTravelCurrentMa.toFixed(1) : String(Math.round(timeTravelCurrentMa));
    updateTimeTravelReadout(timeTravelCurrentMa);
    if (timeTravelCurrentMa <= 0.1) {
      timeTravelPlaying = false;
      timePlayBtn.textContent = '▶ Play';
      updateTimeTravelReadout(0);
    }
  }

  // On-demand shadow map refresh: 0 shadow passes per frame when orbiting or idle!
  if (renderer.shadowMap.enabled) {
    const fractalChanged = fractalEngine?.consumeShadowsDirty() ?? false;
    let antShadowDue = false;
    if (antController.isActive()) {
      antShadowThrottle += dt;
      if (antShadowThrottle >= 0.06) {
        antShadowThrottle = 0;
        antShadowDue = true;
      }
    }
    if (shadowMapDirty || fractalChanged || antShadowDue) {
      shadowMapDirty = false;
      renderer.shadowMap.needsUpdate = true;
    }
  } else {
    shadowMapDirty = false;
    fractalEngine?.consumeShadowsDirty();
  }

  if (dragonflyAvatar.isActive()) {
    dragonflyAvatar.update(dt, elapsed, camera, cameraRig.getFlyInputState());
  }

  renderer.render(scene, camera);
}

async function bootApp(): Promise<void> {
  const params = new URLSearchParams(window.location.search);
  const ghostIdParam = params.get('ghostId');
  const ghostRawParam = params.get('ghost');

  if (ghostIdParam) {
    const remote = await fetchGhostRunRemote(ghostIdParam);
    if (remote) {
      pendingGhostFromUrl = remote;
    } else {
      showToast('Ghost Race link not found or expired');
    }
  } else if (ghostRawParam) {
    const decoded = decodeGhostRun(ghostRawParam);
    if (decoded) {
      pendingGhostFromUrl = decoded;
    } else {
      showToast('Ghost Race link was invalid or truncated');
    }
  }

  if (pendingGhostFromUrl) {
    if (pendingGhostFromUrl.d) {
      currentDatasetUrl = pendingGhostFromUrl.d;
      if ([...datasetSelect.options].some((o) => o.value === currentDatasetUrl)) {
        datasetSelect.value = currentDatasetUrl;
      }
    }
    if (typeof pendingGhostFromUrl.seed === 'number' && Number.isFinite(pendingGhostFromUrl.seed)) {
      currentSeed = pendingGhostFromUrl.seed;
      seedInput.value = String(currentSeed);
    }
    if (pendingGhostFromUrl.len === 'organic' || pendingGhostFromUrl.len === 'branchLength') {
      lengthMode = pendingGhostFromUrl.len;
      lengthModeSelect.value = lengthMode;
    }
  }

  if (currentExternalTreeUrl) {
    const ok = await loadTreeFromExternalUrl(
      currentExternalTreeUrl,
      currentExternalTreeTitle ?? undefined,
    );
    if (!ok) {
      importUrlInput.value = currentExternalTreeUrl;
      if (currentExternalTreeTitle) importTitleInput.value = currentExternalTreeTitle;
      importModalEl.classList.remove('hidden');
      await loadDatasetUrl(datasetSelect.value);
    }
    return;
  }

  await loadDatasetUrl(currentDatasetUrl);
}

void bootApp();
animate();
