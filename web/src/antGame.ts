import { Clade, collectClades, findMrca, getAncestors } from './phylo';
import { FractalTreeData } from './fractalData';

export type QuestDifficulty = 'iconic' | 'all' | 'daily';
export type QuestPlayMode = 'ant' | 'guess';

export interface QuestTarget {
  id: number;
  scientificName: string;
  /** Ordered ancestor IDs from root -> target (inclusive). */
  lineageIds: number[];
  /** Human-readable named ancestor chain. */
  lineageNames: string[];
  isDaily?: boolean;
  dailyNumber?: number;
  dailyDateKey?: string;
}

export interface QuestProgress {
  onTrack: boolean;
  /** Number of forks/steps remaining down the right lineage (or total tree distance if off-track). */
  stepsRemaining: number;
  /** If off-track, how many steps up to backtrack to the divergence ancestor. */
  backtrackSteps: number;
  /** Name of the divergence ancestor to backtrack to when off-track. */
  divergenceName: string;
  /** If on-track, the next child branch ID along the path to the target. */
  nextCorrectChildId: number | null;
}

export interface QuestStats {
  elapsedSeconds: number;
  moves: number;
  wrongTurns: number;
  hintsUsed: number;
  score: number;
  streak: number;
  dailyStreak: number;
  stepEmojis: string[];
}

export interface LeaderboardEntry {
  id?: number;
  player: string;
  score: number;
  elapsedSeconds: number;
  wrongTurns: number;
  hintsUsed: number;
  mode: QuestPlayMode;
  datasetKey: string;
  dateKey: string;
  isDaily: boolean;
  targetName: string;
  timestamp: number;
}

export interface GlobalLeaderboardFetchResult {
  available: boolean;
  entries: LeaderboardEntry[];
}

export interface GlobalLeaderboardSubmitResult {
  savedGlobally: boolean;
  id: number | null;
  rank: number | null;
  entries: LeaderboardEntry[];
}

/** Quantized ghost frame: [branchId, t*1000, theta*100, elapsedMs] */
export type GhostFrame = [number, number, number, number];

export interface GhostRunPayload {
  v: 1;
  d: string; // dataset url
  t: string; // target scientific name
  p: string; // player name / initials
  s: number; // score
  e: number; // elapsedSeconds (rounded 0.1s)
  f: GhostFrame[];
  seed?: number; // tree layout seed
  len?: 'organic' | 'branchLength';
}

const LEADERBOARD_STORAGE_KEY = 'phylotree_leaderboard_v1';
const DAILY_STREAK_STORAGE_KEY = 'phylotree_daily_streak_v1';
const PLAYER_NAME_STORAGE_KEY = 'phylotree_player_name_v1';

/**
 * Curated recognizable species present in NCBI Vertebrata so "Iconic" & "Daily" modes
 * give players fun, memorable animals with great Wikipedia photos & intuition.
 */
const ICONIC_VERTEBRATES = [
  'Homo sapiens',
  'Pan troglodytes',
  'Gorilla gorilla',
  'Orcinus orca',
  'Tursiops truncatus',
  'Balaenoptera musculus',
  'Megaptera novaeangliae',
  'Elephas maximus',
  'Loxodonta africana',
  'Mammuthus primigenius',
  'Panthera leo',
  'Panthera tigris',
  'Acinonyx jubatus',
  'Canis lupus',
  'Vulpes vulpes',
  'Ursus maritimus',
  'Ailuropoda melanoleuca',
  'Giraffa camelopardalis',
  'Hippopotamus amphibius',
  'Equus caballus',
  'Ornithorhynchus anatinus',
  'Phascolarctos cinereus',
  'Macropus giganteus',
  'Pongo pygmaeus',
  'Bradypus tridactylus',
  'Dasypus novemcinctus',
  'Falco peregrinus',
  'Aquila chrysaetos',
  'Haliaeetus leucocephalus',
  'Aptenodytes patagonicus',
  'Aptenodytes forsteri',
  'Struthio camelus',
  'Pavo cristatus',
  'Phoenicopterus roseus',
  'Bubo bubo',
  'Tyto alba',
  'Corvus corax',
  'Gallus gallus',
  'Anas platyrhynchos',
  'Varanus komodoensis',
  'Iguana iguana',
  'Anolis carolinensis',
  'Gekko gecko',
  'Chamaeleo calyptratus',
  'Python bivittatus',
  'Boa constrictor',
  'Ophiophagus hannah',
  'Crotalus adamanteus',
  'Alligator mississippiensis',
  'Crocodylus niloticus',
  'Gavialis gangeticus',
  'Chelonia mydas',
  'Dermochelys coriacea',
  'Chelydra serpentina',
  'Sphenodon punctatus',
  'Ambystoma mexicanum',
  'Dendrobates tinctorius',
  'Xenopus laevis',
  'Lithobates catesbeianus',
  'Salamandra salamandra',
  'Carcharodon carcharias',
  'Rhincodon typus',
  'Sphyrna mokarran',
  'Manta birostris',
  'Latimeria chalumnae',
  'Salmo salar',
  'Danio rerio',
  'Thunnus thynnus',
  'Amphiprion ocellaris',
  'Electrophorus electricus',
  'Acipenser oxyrinchus',
  'Petromyzon marinus',
];

const ICONIC_ETYMOLOGY_WORDS = [
  'water',
  'whiskey',
  'star',
  'disaster',
  'heart',
  'courage',
  'algebra',
  'coffee',
  'chocolate',
  'tomato',
  'kangaroo',
  'koala',
  'tsunami',
  'shampoo',
  'sugar',
  'zero',
  'cipher',
  'democracy',
  'banana',
  'safari',
  'zombie',
  'taboo',
  'tattoo',
  'kayak',
  'igloo',
  'hurricane',
  'avocado',
  'jaguar',
  'pyjama',
  'jungle',
  'karma',
  'robot',
  'typhoon',
  'ketchup',
  'tea',
  'silk',
  'paper',
  'anchor',
  'music',
  'galaxy',
  'planet',
  'cosmos',
  'atlas',
  'volcano',
  'phoenix',
  'dragon',
  'emerald',
  'saffron',
  'lemon',
  'orange',
];

const ICONIC_DINOSAURS = [
  'Tyrannosaurus',
  'Triceratops',
  'Velociraptor',
  'Stegosaurus',
  'Diplodocus',
  'Brachiosaurus',
  'Spinosaurus',
  'Ankylosaurus',
  'Allosaurus',
  'Parasaurolophus',
  'Archaeopteryx',
  'Carnotaurus',
  'Iguanodon',
  'Pachycephalosaurus',
  'Gallimimus',
  'Therizinosaurus',
  'Oviraptor',
  'Argentinosaurus',
  'Styracosaurus',
  'Deinonychus',
  'Apatosaurus',
  'Brontosaurus',
  'Giganotosaurus',
  'Carcharodontosaurus',
  'Ceratosaurus',
  'Compsognathus',
  'Coelophysis',
  'Dilophosaurus',
  'Baryonyx',
  'Utahraptor',
  'Microraptor',
  'Troodon',
  'Edmontosaurus',
  'Corythosaurus',
  'Maiasaura',
  'Protoceratops',
  'Psittacosaurus',
  'Pachyrhinosaurus',
  'Kentrosaurus',
  'Euoplocephalus',
  'Plateosaurus',
  'Camarasaurus',
  'Patagotitan',
  'Dreadnoughtus',
  'Herrerasaurus',
];

const ICONIC_PTEROSAURS = [
  'Pteranodon',
  'Quetzalcoatlus',
  'Pterodactylus',
  'Rhamphorhynchus',
  'Dimorphodon',
  'Hatzegopteryx',
  'Tapejara',
  'Anhanguera',
  'Nyctosaurus',
  'Dsungaripterus',
  'Tupandactylus',
  'Pterodaustro',
  'Anurognathus',
  'Ornithocheirus',
  'Sordes',
];

const ICONIC_TRILOBITES = [
  'Phacops',
  'Elrathia',
  'Isotelus',
  'Olenellus',
  'Calymene',
  'Paradoxides',
  'Walliserops',
  'Triarthrus',
  'Dalmanites',
  'Flexicalymene',
  'Asaphus',
  'Eldredgeops',
  'Redlichia',
  'Agnostus',
  'Ceraurus',
];

export function formatTimer(seconds: number): string {
  const s = Math.max(0, Math.floor(seconds));
  const mins = Math.floor(s / 60);
  const rem = s % 60;
  return `${mins}:${String(rem).padStart(2, '0')}`;
}

export const DAILY_EPOCH_DATE_KEY = '2026-01-01';

export function getDailyDateKey(now = new Date()): string {
  const y = now.getFullYear();
  const m = String(now.getMonth() + 1).padStart(2, '0');
  const d = String(now.getDate()).padStart(2, '0');
  return `${y}-${m}-${d}`;
}

export function shiftDailyDateKey(dateKey: string, deltaDays: number): string {
  const [y, m, d] = dateKey.split('-').map((x) => Number.parseInt(x, 10));
  const shifted = new Date(Date.UTC(y || 2026, (m || 1) - 1, d || 1) + deltaDays * 86_400_000);
  const sy = shifted.getUTCFullYear();
  const sm = String(shifted.getUTCMonth() + 1).padStart(2, '0');
  const sd = String(shifted.getUTCDate()).padStart(2, '0');
  return `${sy}-${sm}-${sd}`;
}

export function clampDailyDateKey(dateKey: string, todayKey = getDailyDateKey()): string {
  if (!/^\d{4}-\d{2}-\d{2}$/.test(dateKey)) return todayKey;
  if (dateKey < DAILY_EPOCH_DATE_KEY) return DAILY_EPOCH_DATE_KEY;
  if (dateKey > todayKey) return todayKey;
  return dateKey;
}

export function getDailyPuzzleNumber(dateKey = getDailyDateKey()): number {
  const epochMs = Date.UTC(2026, 0, 1);
  const [y, m, d] = dateKey.split('-').map((x) => Number.parseInt(x, 10));
  const curMs = Date.UTC(y, (m || 1) - 1, d || 1);
  return Math.max(1, Math.floor((curMs - epochMs) / 86_400_000) + 1);
}

function hashString32(str: string): number {
  let h = 2166136261 >>> 0;
  for (let i = 0; i < str.length; i++) {
    h ^= str.charCodeAt(i);
    h = Math.imul(h, 16777619) >>> 0;
  }
  return h >>> 0;
}

export function getSavedPlayerName(): string {
  try {
    return localStorage.getItem(PLAYER_NAME_STORAGE_KEY) || 'ANT';
  } catch {
    return 'ANT';
  }
}

export function setSavedPlayerName(name: string): string {
  const clean = name.trim().slice(0, 14) || 'ANT';
  try {
    localStorage.setItem(PLAYER_NAME_STORAGE_KEY, clean);
  } catch {
    // ignore storage errors
  }
  return clean;
}

interface DailyStreakStore {
  streak: number;
  lastDate: string;
  completedKeys: string[];
}

function readDailyStreakStore(): DailyStreakStore {
  try {
    const raw = localStorage.getItem(DAILY_STREAK_STORAGE_KEY);
    if (raw) {
      const parsed = JSON.parse(raw) as DailyStreakStore;
      if (typeof parsed.streak === 'number') {
        return {
          streak: parsed.streak,
          lastDate: parsed.lastDate || '',
          completedKeys: Array.isArray(parsed.completedKeys) ? parsed.completedKeys : [],
        };
      }
    }
  } catch {
    // ignore
  }
  return { streak: 0, lastDate: '', completedKeys: [] };
}

export function getDailyStreak(): number {
  return readDailyStreakStore().streak;
}

export function isDailyCompleted(dateKey: string, datasetKey: string): boolean {
  const store = readDailyStreakStore();
  return store.completedKeys.includes(`${dateKey}|${datasetKey}`);
}

export function recordDailyCompletion(dateKey: string, datasetKey: string): number {
  const store = readDailyStreakStore();
  const comboKey = `${dateKey}|${datasetKey}`;
  if (store.completedKeys.includes(comboKey)) {
    return store.streak;
  }

  // Only advance or reset the active streak when completing today or a newer date;
  // solving an older archive day records completion without disturbing your current streak!
  const todayKey = getDailyDateKey();
  if (dateKey === todayKey && store.lastDate !== dateKey) {
    const prevKey = shiftDailyDateKey(dateKey, -1);
    store.streak = store.lastDate === prevKey ? store.streak + 1 : 1;
    store.lastDate = dateKey;
  } else if (!store.lastDate && dateKey <= todayKey) {
    store.streak = 1;
    store.lastDate = dateKey;
  }
  store.completedKeys.push(comboKey);
  if (store.completedKeys.length > 90) store.completedKeys.shift();

  try {
    localStorage.setItem(DAILY_STREAK_STORAGE_KEY, JSON.stringify(store));
  } catch {
    // ignore
  }
  return store.streak;
}

export function loadLeaderboard(
  datasetKey: string,
  dailyOnlyDateKey?: string,
  mode?: QuestPlayMode,
): LeaderboardEntry[] {
  try {
    const raw = localStorage.getItem(LEADERBOARD_STORAGE_KEY);
    if (!raw) return [];
    const all = JSON.parse(raw) as LeaderboardEntry[];
    if (!Array.isArray(all)) return [];
    return all
      .filter(
        (e) =>
          e.datasetKey === datasetKey &&
          (!mode || e.mode === mode) &&
          (!dailyOnlyDateKey || (e.isDaily && e.dateKey === dailyOnlyDateKey)),
      )
      .sort((a, b) => b.score - a.score || a.elapsedSeconds - b.elapsedSeconds)
      .slice(0, 15);
  } catch {
    return [];
  }
}

export function saveLeaderboardEntry(entry: LeaderboardEntry): LeaderboardEntry[] {
  try {
    const raw = localStorage.getItem(LEADERBOARD_STORAGE_KEY);
    const all: LeaderboardEntry[] = raw ? (JSON.parse(raw) as LeaderboardEntry[]) : [];
    all.push(entry);
    // Keep up to 150 total entries across datasets
    all.sort((a, b) => b.timestamp - a.timestamp);
    const trimmed = all.slice(0, 150);
    localStorage.setItem(LEADERBOARD_STORAGE_KEY, JSON.stringify(trimmed));
  } catch {
    // ignore
  }
  return loadLeaderboard(entry.datasetKey, entry.isDaily ? entry.dateKey : undefined, entry.mode);
}

/**
 * Fetches global top scores from the Cloudflare Pages D1 Function (`/api/leaderboard`).
 * Gracefully returns `{ available: false, entries: [] }` when running locally or offline.
 */
export async function fetchGlobalLeaderboard(
  datasetKey: string,
  mode: QuestPlayMode,
  dailyOnlyDateKey?: string,
  limit = 15,
): Promise<GlobalLeaderboardFetchResult> {
  const params = new URLSearchParams({
    dataset: datasetKey,
    mode,
    daily: dailyOnlyDateKey ? '1' : '0',
    limit: String(limit),
  });
  if (dailyOnlyDateKey) params.set('date', dailyOnlyDateKey);

  const ctrl = new AbortController();
  const timer = window.setTimeout(() => ctrl.abort(), 4500);
  try {
    const resp = await fetch(`/api/leaderboard?${params.toString()}`, {
      method: 'GET',
      headers: { accept: 'application/json' },
      signal: ctrl.signal,
    });
    if (!resp.ok) {
      return { available: false, entries: [] };
    }
    const contentType = resp.headers.get('content-type') || '';
    if (!contentType.includes('application/json')) {
      return { available: false, entries: [] };
    }
    const json = (await resp.json()) as { configured?: boolean; entries?: LeaderboardEntry[] };
    if (!json.configured || !Array.isArray(json.entries)) {
      return { available: false, entries: [] };
    }
    return { available: true, entries: json.entries };
  } catch {
    return { available: false, entries: [] };
  } finally {
    window.clearTimeout(timer);
  }
}

/**
 * Always saves locally to `localStorage`, and attempts to submit globally to `/api/leaderboard`.
 */
export async function submitGlobalLeaderboardEntry(
  entry: LeaderboardEntry,
): Promise<GlobalLeaderboardSubmitResult> {
  const localEntries = saveLeaderboardEntry(entry);

  const ctrl = new AbortController();
  const timer = window.setTimeout(() => ctrl.abort(), 5000);
  try {
    const resp = await fetch('/api/leaderboard', {
      method: 'POST',
      headers: { 'content-type': 'application/json', accept: 'application/json' },
      body: JSON.stringify(entry),
      signal: ctrl.signal,
    });
    if (!resp.ok) {
      return { savedGlobally: false, id: null, rank: null, entries: localEntries };
    }
    const contentType = resp.headers.get('content-type') || '';
    if (!contentType.includes('application/json')) {
      return { savedGlobally: false, id: null, rank: null, entries: localEntries };
    }
    const json = (await resp.json()) as {
      ok?: boolean;
      id?: number | null;
      rank?: number | null;
      entries?: LeaderboardEntry[];
    };
    if (!json.ok || !Array.isArray(json.entries)) {
      return { savedGlobally: false, id: null, rank: null, entries: localEntries };
    }
    return {
      savedGlobally: true,
      id: typeof json.id === 'number' ? json.id : null,
      rank: typeof json.rank === 'number' ? json.rank : null,
      entries: json.entries,
    };
  } catch {
    return { savedGlobally: false, id: null, rank: null, entries: localEntries };
  } finally {
    window.clearTimeout(timer);
  }
}

export function encodeGhostRun(payload: GhostRunPayload): string {
  const json = JSON.stringify(payload);
  const bytes = new TextEncoder().encode(json);
  let bin = '';
  for (let i = 0; i < bytes.length; i++) {
    bin += String.fromCharCode(bytes[i]);
  }
  return btoa(bin).replace(/\+/g, '-').replace(/\//g, '_').replace(/=+$/, '');
}

export function decodeGhostRun(encoded: string): GhostRunPayload | null {
  try {
    let b64 = encoded.trim().replace(/ /g, '+').replace(/-/g, '+').replace(/_/g, '/');
    while (b64.length % 4 !== 0) b64 += '=';
    const bin = atob(b64);
    const bytes = new Uint8Array(bin.length);
    for (let i = 0; i < bin.length; i++) bytes[i] = bin.charCodeAt(i);
    const json = new TextDecoder().decode(bytes);
    const parsed = JSON.parse(json) as GhostRunPayload;
    if (parsed.v !== 1 || !Array.isArray(parsed.f) || parsed.f.length === 0) return null;
    return parsed;
  } catch {
    return null;
  }
}

export async function saveGhostRunRemote(payload: GhostRunPayload): Promise<string | null> {
  const ctrl = new AbortController();
  const timer = window.setTimeout(() => ctrl.abort(), 4500);
  try {
    const resp = await fetch('/api/ghost', {
      method: 'POST',
      headers: { 'content-type': 'application/json', accept: 'application/json' },
      body: JSON.stringify(payload),
      signal: ctrl.signal,
    });
    if (!resp.ok) return null;
    const ct = resp.headers.get('content-type') || '';
    if (!ct.includes('application/json')) return null;
    const json = (await resp.json()) as { ok?: boolean; id?: string };
    return json.ok && typeof json.id === 'string' ? json.id : null;
  } catch {
    return null;
  } finally {
    window.clearTimeout(timer);
  }
}

export async function fetchGhostRunRemote(id: string): Promise<GhostRunPayload | null> {
  const ctrl = new AbortController();
  const timer = window.setTimeout(() => ctrl.abort(), 4500);
  try {
    const resp = await fetch(`/api/ghost?id=${encodeURIComponent(id)}`, {
      method: 'GET',
      headers: { accept: 'application/json' },
      signal: ctrl.signal,
    });
    if (!resp.ok) return null;
    const ct = resp.headers.get('content-type') || '';
    if (!ct.includes('application/json')) return null;
    const json = (await resp.json()) as { ok?: boolean; payload?: GhostRunPayload };
    if (!json.ok || !json.payload || json.payload.v !== 1 || !Array.isArray(json.payload.f)) {
      return null;
    }
    return json.payload;
  } catch {
    return null;
  } finally {
    window.clearTimeout(timer);
  }
}

export class AntQuestGame {
  public active = false;
  public won = false;
  public difficulty: QuestDifficulty = 'daily';
  public playMode: QuestPlayMode = 'guess';
  public target: QuestTarget | null = null;

  public startTimeMs = 0;
  public finishElapsedSeconds = 0;
  public moves = 0;
  public wrongTurns = 0;
  public hintsUsed = 0;
  public streak = 0;
  public stepEmojis: string[] = [];

  /** Currently hinted child branch ID at the ant's current fork (cleared when moving). */
  public hintedBranchId: number | null = null;

  /** Recorded ghost keyframes for shareable "Race a Friend" links. */
  public recordedGhostFrames: GhostFrame[] = [];
  private lastGhostSampleMs = -1000;
  private lastGhostBranchId = -1;

  private lastBranchId: number | null = null;
  private lastDepthOnTrack = 0;
  private recentTargetIds: number[] = [];

  public buildTargetFromFractalId(
    data: FractalTreeData,
    chosenId: number,
    dailyMeta?: { isDaily: boolean; dailyNumber: number; dailyDateKey: string },
  ): QuestTarget {
    this.rememberTarget(chosenId);
    return {
      id: chosenId,
      scientificName: data.names[chosenId] || data.getDisplayName(chosenId),
      lineageIds: data.getAncestors(chosenId),
      lineageNames: data.getNamedLineage(chosenId).map((x) => x.name),
      ...(dailyMeta ?? {}),
    };
  }

  private getCuratedPoolForFractal(data: FractalTreeData): number[] {
    let curatedNames: string[];
    if (data.unitLabel === 'words') {
      curatedNames = ICONIC_ETYMOLOGY_WORDS;
    } else if (data.unitLabel === 'genera') {
      const lowerTitle = data.title.toLowerCase();
      if (lowerTitle.includes('pterosaur')) {
        curatedNames = ICONIC_PTEROSAURS;
      } else if (lowerTitle.includes('trilobite')) {
        curatedNames = ICONIC_TRILOBITES;
      } else {
        curatedNames = ICONIC_DINOSAURS;
      }
    } else if (data.unitLabel === 'species') {
      curatedNames = ICONIC_VERTEBRATES;
    } else {
      return [];
    }
    const pool: number[] = [];
    for (const name of curatedNames) {
      const id = data.findExactByName(name);
      if (id !== null && data.isLeaf(id)) {
        pool.push(id);
      }
    }
    return pool;
  }

  public pickDailyTargetFromFractal(
    data: FractalTreeData,
    datasetKey: string,
    playMode: QuestPlayMode = this.playMode,
    dateKey = getDailyDateKey(),
  ): QuestTarget | null {
    let pool = this.getCuratedPoolForFractal(data);
    if (pool.length === 0) {
      for (let i = 0; i < data.nodeCount; i++) {
        if (data.isLeaf(i) && data.names[i].length > 0) {
          pool.push(i);
        }
      }
    }
    if (pool.length === 0) return null;

    const antIdx = hashString32(`phylo-daily|${dateKey}|${datasetKey}|ant`) % pool.length;
    let chosenIdx = antIdx;
    if (playMode === 'guess' && pool.length > 1) {
      chosenIdx = hashString32(`phylo-daily|${dateKey}|${datasetKey}|guess`) % pool.length;
      if (chosenIdx === antIdx) {
        chosenIdx = (chosenIdx + 1) % pool.length;
      }
    }
    const chosenId = pool[chosenIdx];
    return this.buildTargetFromFractalId(data, chosenId, {
      isDaily: true,
      dailyNumber: getDailyPuzzleNumber(dateKey),
      dailyDateKey: dateKey,
    });
  }

  public pickDailyTargetFromClassic(
    root: Clade,
    datasetKey: string,
    playMode: QuestPlayMode = this.playMode,
    dateKey = getDailyDateKey(),
  ): QuestTarget | null {
    const leaves = collectClades(root).filter(
      (c) => c.children.length === 0 && c.name.length > 0,
    );
    if (leaves.length === 0) return null;
    const antIdx = hashString32(`phylo-daily|${dateKey}|${datasetKey}|ant`) % leaves.length;
    let chosenIdx = antIdx;
    if (playMode === 'guess' && leaves.length > 1) {
      chosenIdx = hashString32(`phylo-daily|${dateKey}|${datasetKey}|guess`) % leaves.length;
      if (chosenIdx === antIdx) {
        chosenIdx = (chosenIdx + 1) % leaves.length;
      }
    }
    const chosen = leaves[chosenIdx];
    const ancestors = getAncestors(chosen);
    return {
      id: chosen.id,
      scientificName: chosen.name,
      lineageIds: ancestors.map((a) => a.id),
      lineageNames: ancestors.map((a) => a.name).filter((n) => n.length > 0),
      isDaily: true,
      dailyNumber: getDailyPuzzleNumber(dateKey),
      dailyDateKey: dateKey,
    };
  }

  public pickRandomTargetFromFractal(data: FractalTreeData): QuestTarget | null {
    let pool: number[] = [];

    if (this.difficulty === 'iconic') {
      pool = this.getCuratedPoolForFractal(data);
    }

    if (pool.length === 0) {
      for (let i = 0; i < data.nodeCount; i++) {
        if (data.isLeaf(i) && data.names[i].length > 0) {
          pool.push(i);
        }
      }
    }

    if (pool.length === 0) return null;

    const filtered = pool.filter((id) => !this.recentTargetIds.includes(id));
    const choices = filtered.length > 0 ? filtered : pool;
    const chosenId = choices[Math.floor(Math.random() * choices.length)];
    return this.buildTargetFromFractalId(data, chosenId);
  }

  public pickRandomTargetFromClassic(root: Clade): QuestTarget | null {
    const leaves = collectClades(root).filter(
      (c) => c.children.length === 0 && c.name.length > 0,
    );
    if (leaves.length === 0) return null;

    const filtered = leaves.filter((c) => !this.recentTargetIds.includes(c.id));
    const choices = filtered.length > 0 ? filtered : leaves;
    const chosen = choices[Math.floor(Math.random() * choices.length)];
    this.rememberTarget(chosen.id);

    const ancestors = getAncestors(chosen);
    return {
      id: chosen.id,
      scientificName: chosen.name,
      lineageIds: ancestors.map((a) => a.id),
      lineageNames: ancestors.map((a) => a.name).filter((n) => n.length > 0),
    };
  }

  private rememberTarget(id: number): void {
    this.recentTargetIds.push(id);
    if (this.recentTargetIds.length > 15) this.recentTargetIds.shift();
  }

  public startRound(target: QuestTarget): void {
    this.active = true;
    this.won = false;
    this.target = target;
    this.startTimeMs = performance.now();
    this.finishElapsedSeconds = 0;
    this.moves = 0;
    this.wrongTurns = 0;
    this.hintsUsed = 0;
    this.hintedBranchId = null;
    this.lastBranchId = null;
    this.lastDepthOnTrack = 0;
    this.stepEmojis = [];
    this.recordedGhostFrames = [];
    this.lastGhostSampleMs = -1000;
    this.lastGhostBranchId = -1;
  }

  public stop(): void {
    this.active = false;
    this.won = false;
    this.target = null;
    this.hintedBranchId = null;
    this.lastBranchId = null;
    this.stepEmojis = [];
    this.recordedGhostFrames = [];
  }

  public sampleGhostFrame(branchId: number, t: number, theta: number, force = false): void {
    if (!this.active || (this.won && !force) || this.playMode !== 'ant') return;
    const elapsedMs = Math.max(0, Math.round(performance.now() - this.startTimeMs));
    const branchChanged = branchId !== this.lastGhostBranchId;
    if (!force && !branchChanged && elapsedMs - this.lastGhostSampleMs < 280) return;

    this.lastGhostSampleMs = elapsedMs;
    this.lastGhostBranchId = branchId;
    this.recordedGhostFrames.push([
      branchId,
      Math.round(t * 1000),
      Math.round(theta * 100),
      elapsedMs,
    ]);

    // Never stop recording long runs — if buffer grows large, thin only intermediate same-branch samples
    if (this.recordedGhostFrames.length > 260) {
      const thinned: GhostFrame[] = [];
      let prevBranch = -1;
      for (let i = 0; i < this.recordedGhostFrames.length; i++) {
        const f = this.recordedGhostFrames[i];
        const isFirst = i === 0;
        const isLast = i === this.recordedGhostFrames.length - 1;
        const isTransition = f[0] !== prevBranch;
        if (isFirst || isLast || isTransition || i % 2 === 0) {
          thinned.push(f);
        }
        prevBranch = f[0];
      }
      this.recordedGhostFrames = thinned;
    }
  }

  /**
   * Returns a compact keyframe slice (preserving 100% of branch transitions + first/final frames)
   * so inline `?ghost=` fallback URLs stay compact even for long runs.
   */
  public getCompactGhostFrames(maxFrames = 75): GhostFrame[] {
    const src = this.recordedGhostFrames;
    if (src.length <= maxFrames) return [...src];

    // Always keep first, last, and every branch-change boundary
    const mustKeep = new Set<number>([0, src.length - 1]);
    for (let i = 1; i < src.length; i++) {
      if (src[i][0] !== src[i - 1][0]) {
        mustKeep.add(i - 1);
        mustKeep.add(i);
      }
    }

    const budget = Math.max(0, maxFrames - mustKeep.size);
    if (budget > 0) {
      const step = src.length / budget;
      for (let k = 0; k < budget; k++) {
        mustKeep.add(Math.min(src.length - 1, Math.floor(k * step)));
      }
    }

    const indices = Array.from(mustKeep).sort((a, b) => a - b);
    // If transitions alone exceeded maxFrames, uniformly sample them while keeping start & finish
    if (indices.length > maxFrames) {
      const out: GhostFrame[] = [src[0]];
      const innerCount = maxFrames - 2;
      for (let k = 1; k <= innerCount; k++) {
        const idx = indices[Math.floor((k * (indices.length - 1)) / (innerCount + 1))];
        out.push(src[idx]);
      }
      out.push(src[src.length - 1]);
      return out;
    }
    return indices.map((i) => src[i]);
  }

  public getElapsedSeconds(): number {
    if (!this.active) return 0;
    if (this.won) return this.finishElapsedSeconds;
    return Math.max(0, (performance.now() - this.startTimeMs) / 1000);
  }

  public evaluateFractalProgress(
    data: FractalTreeData,
    currentBranchId: number,
  ): QuestProgress | null {
    if (!this.active || !this.target) return null;

    const targetIdxInPath = this.target.lineageIds.indexOf(currentBranchId);
    if (targetIdxInPath !== -1) {
      const stepsRemaining = this.target.lineageIds.length - 1 - targetIdxInPath;
      const nextCorrectChildId =
        stepsRemaining > 0 ? this.target.lineageIds[targetIdxInPath + 1] : null;
      return {
        onTrack: true,
        stepsRemaining,
        backtrackSteps: 0,
        divergenceName: data.getDisplayName(currentBranchId),
        nextCorrectChildId,
      };
    }

    const mrcaRes = data.findMrca(currentBranchId, this.target.id);
    return {
      onTrack: false,
      stepsRemaining: mrcaRes.pathToA.length + mrcaRes.pathToB.length,
      backtrackSteps: mrcaRes.pathToA.length,
      divergenceName: data.getDisplayName(mrcaRes.mrca),
      nextCorrectChildId: null,
    };
  }

  public evaluateClassicProgress(
    root: Clade,
    currentClade: Clade,
  ): QuestProgress | null {
    if (!this.active || !this.target) return null;

    const targetIdxInPath = this.target.lineageIds.indexOf(currentClade.id);
    if (targetIdxInPath !== -1) {
      const stepsRemaining = this.target.lineageIds.length - 1 - targetIdxInPath;
      const nextCorrectChildId =
        stepsRemaining > 0 ? this.target.lineageIds[targetIdxInPath + 1] : null;
      return {
        onTrack: true,
        stepsRemaining,
        backtrackSteps: 0,
        divergenceName: currentClade.name || 'Root',
        nextCorrectChildId,
      };
    }

    const targetClade = collectClades(root).find((c) => c.id === this.target!.id);
    if (!targetClade) return null;
    const mrcaRes = findMrca(currentClade, targetClade);
    return {
      onTrack: false,
      stepsRemaining: mrcaRes.pathToA.length + mrcaRes.pathToB.length,
      backtrackSteps: mrcaRes.pathToA.length,
      divergenceName: mrcaRes.mrca.name || 'Root',
      nextCorrectChildId: null,
    };
  }

  /**
   * Records a branch transition, counts wrong turns, updates Wordle emoji trail, and checks victory!
   * Returns `true` if this move won the round.
   */
  public recordBranchVisit(branchId: number, progress: QuestProgress | null): boolean {
    if (!this.active || this.won || !this.target) return false;
    if (branchId === this.lastBranchId) return false;

    const wasFirst = this.lastBranchId === null;
    const prevWasOnTrack =
      this.lastBranchId !== null && this.target.lineageIds.includes(this.lastBranchId);
    this.lastBranchId = branchId;
    this.hintedBranchId = null;

    if (!wasFirst) {
      this.moves++;
      if (progress) {
        if (progress.onTrack) {
          const depthNow = this.target.lineageIds.indexOf(branchId);
          if (depthNow > this.lastDepthOnTrack) {
            this.stepEmojis.push('🟩');
            this.lastDepthOnTrack = depthNow;
          } else {
            this.stepEmojis.push('🟨');
          }
        } else if (prevWasOnTrack) {
          this.wrongTurns++;
          this.stepEmojis.push('🟥');
        } else {
          this.stepEmojis.push('🟧');
        }
      }
    }

    if (branchId === this.target.id) {
      this.won = true;
      this.finishElapsedSeconds = (performance.now() - this.startTimeMs) / 1000;
      this.streak++;
      return true;
    }

    return false;
  }

  /** Used by 3D Metazooa Guessing mode to mark victory and record emoji history. */
  public finishGuessModeVictory(emojis: string[], wrongGuesses: number): void {
    if (!this.active || this.won) return;
    this.won = true;
    this.finishElapsedSeconds = (performance.now() - this.startTimeMs) / 1000;
    this.wrongTurns = wrongGuesses;
    this.moves = emojis.length;
    this.stepEmojis = [...emojis];
    this.streak++;
  }

  public useHint(progress: QuestProgress | null): number | null {
    if (!this.active || this.won || !progress) return null;
    this.hintsUsed++;
    this.stepEmojis.push('💡');
    if (progress.onTrack && progress.nextCorrectChildId !== null) {
      this.hintedBranchId = progress.nextCorrectChildId;
      return progress.nextCorrectChildId;
    }
    return null;
  }

  public computeScore(): number {
    const secs = this.getElapsedSeconds();
    if (this.playMode === 'guess') {
      const raw = 1000 - this.wrongTurns * 65 - Math.round(secs * 1.2) - this.hintsUsed * 120;
      return Math.max(100, raw);
    }
    const raw =
      1000 -
      Math.round(secs * 3.5) -
      this.wrongTurns * 75 -
      this.hintsUsed * 120;
    return Math.max(100, raw);
  }

  public getStats(): QuestStats {
    return {
      elapsedSeconds: this.getElapsedSeconds(),
      moves: this.moves,
      wrongTurns: this.wrongTurns,
      hintsUsed: this.hintsUsed,
      score: this.computeScore(),
      streak: this.streak,
      dailyStreak: getDailyStreak(),
      stepEmojis: [...this.stepEmojis],
    };
  }

  /**
   * Builds a spoiler-free Wordle-style emoji grid for sharing with friends!
   */
  public buildShareText(datasetTitle: string): string {
    const stats = this.getStats();
    const mins = Math.floor(stats.elapsedSeconds / 60);
    const secs = Math.floor(stats.elapsedSeconds % 60);
    const timeStr = `${mins}:${String(secs).padStart(2, '0')}`;
    const modeIcon = this.playMode === 'guess' ? '🎯' : '🐜';
    const modeName = this.playMode === 'guess' ? 'PhyloGuessr' : 'Ant Crawl';
    const header = this.target?.isDaily
      ? `${modeIcon} ${modeName} Daily #${this.target.dailyNumber} (${this.target.dailyDateKey})`
      : `${modeIcon} ${modeName} — ${datasetTitle}`;

    // Condense very long trails cleanly to <= 20 squares so shares look crisp
    const emojis = stats.stepEmojis.slice(0, 20).join('');
    const trail = this.playMode === 'guess' ? `${emojis}✅` : `🌿${emojis}✅`;
    const turnLabel = this.playMode === 'guess' ? 'Guesses' : 'Wrong';
    const turnCount = this.playMode === 'guess' ? stats.moves : stats.wrongTurns;

    return [
      header,
      trail,
      `Score: ${stats.score.toLocaleString()} · Time: ${timeStr} · ${turnLabel}: ${turnCount}` +
        (stats.hintsUsed > 0 ? ` · Hints: ${stats.hintsUsed}` : ''),
    ].join('\n');
  }
}
