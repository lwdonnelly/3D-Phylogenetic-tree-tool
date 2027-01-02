/**
 * Deterministic Mulberry32 PRNG so tree layouts are reproducible from a numeric seed.
 */
export class SeededRng {
  private state: number;

  constructor(public readonly seed: number) {
    this.state = seed >>> 0;
  }

  /** Returns a float in [0, 1). */
  public next(): number {
    let t = (this.state += 0x6d2b79f5);
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  }

  /** Returns a float in [min, max). */
  public range(min: number, max: number): number {
    return min + this.next() * (max - min);
  }
}

export function randomSeed(): number {
  return Math.floor(Math.random() * 999999) + 1;
}

export interface UrlAppState {
  dataset?: string;
  treeUrl?: string;
  treeTitle?: string;
  seed?: number;
  clade?: string;
  lengthMode?: 'organic' | 'branchLength';
  thicknessMode?: 'depth' | 'richness';
  colorMode?: 'bark' | 'clade' | 'confidence' | 'moss';
  tod?: number;
  foliage?: boolean;
  labels?: 'lod' | 'all' | 'off';
}

export function readUrlState(): UrlAppState {
  const params = new URLSearchParams(window.location.search);
  const state: UrlAppState = {};

  const dataset = params.get('dataset');
  if (dataset) state.dataset = dataset;

  const treeUrl = params.get('treeUrl');
  if (treeUrl) state.treeUrl = treeUrl;

  const treeTitle = params.get('treeTitle');
  if (treeTitle) state.treeTitle = treeTitle;

  const seedRaw = params.get('seed');
  if (seedRaw !== null) {
    const parsed = Number.parseInt(seedRaw, 10);
    if (Number.isFinite(parsed) && parsed > 0) state.seed = parsed;
  }

  const clade = params.get('clade');
  if (clade) state.clade = clade;

  const lengthMode = params.get('length');
  if (lengthMode === 'organic' || lengthMode === 'branchLength') {
    state.lengthMode = lengthMode;
  }

  const thicknessMode = params.get('thickness');
  if (thicknessMode === 'depth' || thicknessMode === 'richness') {
    state.thicknessMode = thicknessMode;
  }

  const colorMode = params.get('color');
  if (
    colorMode === 'bark' ||
    colorMode === 'clade' ||
    colorMode === 'confidence' ||
    colorMode === 'moss'
  ) {
    state.colorMode = colorMode;
  }

  const todRaw = params.get('tod');
  if (todRaw !== null) {
    const tod = Number.parseFloat(todRaw);
    if (Number.isFinite(tod) && tod >= 5 && tod <= 21) state.tod = tod;
  }

  const foliageRaw = params.get('foliage');
  if (foliageRaw === '0' || foliageRaw === 'false') state.foliage = false;
  if (foliageRaw === '1' || foliageRaw === 'true') state.foliage = true;

  const labels = params.get('labels');
  if (labels === 'lod' || labels === 'all' || labels === 'off') {
    state.labels = labels;
  }

  return state;
}

export function writeUrlState(state: UrlAppState): string {
  const params = new URLSearchParams();
  if (state.treeUrl) {
    params.set('treeUrl', state.treeUrl);
    if (state.treeTitle) params.set('treeTitle', state.treeTitle);
  } else if (state.dataset) {
    params.set('dataset', state.dataset);
  }
  if (state.seed !== undefined) params.set('seed', String(state.seed));
  if (state.clade) params.set('clade', state.clade);
  if (state.lengthMode && state.lengthMode !== 'branchLength') params.set('length', state.lengthMode);
  if (state.thicknessMode && state.thicknessMode !== 'depth') params.set('thickness', state.thicknessMode);
  if (state.colorMode && state.colorMode !== 'bark') params.set('color', state.colorMode);
  if (state.tod !== undefined && Math.abs(state.tod - 14.5) > 0.15) {
    params.set('tod', state.tod.toFixed(1));
  }
  if (state.foliage === false) params.set('foliage', '0');
  if (state.labels && state.labels !== 'lod') params.set('labels', state.labels);

  const query = params.toString();
  const nextUrl = `${window.location.pathname}${query ? `?${query}` : ''}`;
  window.history.replaceState(null, '', nextUrl);
  return window.location.href;
}
