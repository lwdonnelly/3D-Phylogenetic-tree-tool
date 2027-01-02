import { getCommonNameForScientific, matchCommonNameQuery } from './commonNames';
import type { Clade } from './phylo';

const NON_BIOLOGICAL_UNITS = new Set([
  'words',
  'languages',
  'scripts',
  'breeds',
  'strains',
  'cultivars',
]);

/**
 * Curated set of well-known extinct species & exclusively extinct genera so
 * extant-heavy trees (Vertebrates, Mammals, Open Tree) still render iconic
 * extinct species (Woolly Mammoth, Dodo, Thylacine, Passenger Pigeon, etc.)
 * with autumn foliage even when their tip age is 0.0 Ma.
 */
const KNOWN_EXTINCT_SPECIES = new Set([
  'mammuthus primigenius',
  'mammuthus columbi',
  'mammuthus exilis',
  'homo neanderthalensis',
  'homo erectus',
  'homo habilis',
  'homo heidelbergensis',
  'homo floresiensis',
  'homo naledi',
  'homo antecessor',
  'homo ergaster',
  'homo rudolfensis',
  'homo luzonensis',
  'homo denisova',
  'raphus cucullatus',
  'pezophaps solitaria',
  'thylacinus cynocephalus',
  'hydrodamalis gigas',
  'ectopistes migratorius',
  'pinguinus impennis',
  'conuropsis carolinensis',
  'camptorhynchus labradorius',
  'campephilus principalis',
  'equus quagga',
  'bos primigenius',
  'canis dirus',
  'aenocyon dirus',
  'panthera atrox',
  'panthera spelaea',
  'ursus spelaeus',
  'smilodon fatalis',
  'smilodon populator',
  'homotherium serum',
  'dinornis robustus',
  'dinornis novaezealandiae',
  'aepyornis maximus',
  'hieraaetus moorei',
  'harpagornis moorei',
  'megaloceros giganteus',
  'coelodonta antiquitatis',
  'elasmotherium sibiricum',
  'megatherium americanum',
  'glyptodon clavipes',
  'doedicurus clavicaudatus',
  'diprotodon optatum',
  'thylacoleo carnifex',
  'procoptodon goliah',
  'paraceratherium transouralicum',
  'mammut americanum',
  'palaeoloxodon namadicus',
  'palaeoloxodon antiquus',
  'stegodon ganesa',
  'stephanorhinus kirchbergensis',
  'stephanorhinus hemitoechus',
  'toxodon platensis',
  'macrauchenia patachonica',
  'arctodus simus',
  'arctotherium angustidens',
  'castoroides ohioensis',
  'neomonachus tropicalis',
  'monachus tropicalis',
  'zalophus japonicus',
  'dusicyon australis',
  'hippotragus leucophaeus',
  'alcelaphus buselaphus buselaphus',
  'gazella bilkis',
  'bubalus cebuensis',
  'myotragus balearicus',
  'nesophontes edithae',
  'solenodon marcanoi',
  'xerces blue',
  'glaucopsyche xerces',
  'incilius periglenes',
  'bufo periglenes',
  'rheobatrachus silus',
  'atelopus zeteki',
  'cheilinus undulatus',
  'chelonoidis abingdonii',
  'chelonoidis niger',
  'meiolania platyceps',
  'varanus priscus',
  'megalania prisca',
  'titanoboa cerrejonensis',
  'otodus megalodon',
  'carcharocles megalodon',
  'lipotes vexillifer',
]);

const KNOWN_EXTINCT_GENERA = new Set([
  'mammuthus',
  'mammut',
  'smilodon',
  'homotherium',
  'thylacinus',
  'thylacoleo',
  'raphus',
  'pezophaps',
  'hydrodamalis',
  'ectopistes',
  'pinguinus',
  'dinornis',
  'aepyornis',
  'megaloceros',
  'coelodonta',
  'elasmotherium',
  'megatherium',
  'mylodon',
  'glyptodon',
  'doedicurus',
  'diprotodon',
  'procoptodon',
  'paraceratherium',
  'palaeoloxodon',
  'deinotherium',
  'gomphotherium',
  'australopithecus',
  'paranthropus',
  'ardipithecus',
  'sahelanthropus',
  'orrorin',
  'kenyanthropus',
  'proconsul',
  'sivapithecus',
  'gigantopithecus',
  'archaeopteryx',
  'tyrannosaurus',
  'triceratops',
  'velociraptor',
  'stegosaurus',
  'brachiosaurus',
  'diplodocus',
  'allosaurus',
  'spinosaurus',
  'ankylosaurus',
  'pteranodon',
  'quetzalcoatlus',
  'dimorphodon',
  'basilosaurus',
  'dorudon',
  'pakicetus',
  'ambulocetus',
  'andrewsarchus',
  'entelodon',
  'daeodon',
  'hyaenodon',
  'indricotherium',
  'chalicotherium',
  'toxodon',
  'macrauchenia',
  'phorusrhacos',
  'kelenken',
  'titanis',
  'gastornis',
  'dromornis',
  'geniornis',
  'sylviornis',
  'arctodus',
  'arctotherium',
  'castoroides',
  'titanoboa',
  'meiolania',
  'archelon',
  'mosasaurus',
  'plesiosaurus',
  'ichthyosaurus',
  'dunkleosteus',
  'tiktaalik',
  'anomalocaris',
  'hallucigenia',
  'trilobita',
]);

function isExtinctTaxonMetadata(
  name: string,
  gloss: string | null,
  ageMa: number | null,
  isBiological: boolean,
  unitLabel: string,
  hasRealDates: boolean,
  distanceUnit: DistanceUnit,
): boolean {
  if (!isBiological) return false;
  if (unitLabel === 'genera') return true;
  if (unitLabel === 'viruses') {
    const combined = `${name} ${gloss ?? ''}`.toLowerCase();
    // Eradicated pathogens (Smallpox, SARS-1, 1918 Flu) & ancient endogenous viral fossils (ERVs/NIRVs/EBLNs)
    return /\b(eradicated|extinct|fossil|nirv|endogenous|herv-|mer41|the1b|syncytin-|retromyelin|arc capsid|sushi-ichi|ehbv|ebln|1918 h1n1|sars-cov-1)\b/i.test(
      combined,
    );
  }
  if (hasRealDates && distanceUnit === 'ma' && ageMa !== null && ageMa > 0.005) {
    return true;
  }
  if (gloss && /\bextinct\b/i.test(gloss)) return true;
  if (name.length > 0) {
    const low = name.trim().toLowerCase();
    if (low.includes('†')) return true;
    if (KNOWN_EXTINCT_SPECIES.has(low)) return true;
    const spaceIdx = low.indexOf(' ');
    const genus = spaceIdx > 0 ? low.slice(0, spaceIdx) : low;
    if (KNOWN_EXTINCT_GENERA.has(genus)) return true;
  }
  return false;
}

export type DistanceUnit = 'ma' | 'compression' | 'none';
export type ReticulationKind = 'retrovirus' | 'endosymbiosis' | 'introgression' | 'hgt' | 'hybrid';
export type ViralKind = 'retrovirus' | 'retroelement' | 'dnaTransposon' | 'transposon';

export interface ViralIntegration {
  id: string;
  name: string;
  commonName: string;
  group: string;
  cladePath?: string[];
  kind: ViralKind;
  target: number | null;
  label: string;
  percent: number | null;
  ageMa: number | null;
  summary: string;
}

export interface ReticulationEvent {
  from: number;
  to: number;
  kind: ReticulationKind;
  label: string;
  percent: number | null;
  ageMa: number | null;
  summary: string;
}

export interface WgdEvent {
  node: number;
  label: string;
  ageMa: number;
  summary: string;
}

export interface AltTopologyBranch {
  from: number;
  to: number;
  pct: number;
  label: string;
}

export interface AltTopologySet {
  node: number;
  primaryPct: number;
  summary: string;
  alternatives: AltTopologyBranch[];
}

export interface RawFractalDataset {
  title: string;
  source: string;
  isStreaming?: boolean;
  isPhylogenomic?: boolean;
  /** True when top-level children of virtual node 0 represent independent origins (rendered as separate trees in a 3D meadow forest/grove). */
  isForest?: boolean;
  unitLabel?: string;
  distanceUnit?: DistanceUnit;
  hasRealDates?: boolean;
  speciesCount: number;
  nodeCount: number;
  palette: string[];
  names: string[];
  ranks: string[];
  parents: number[];
  leafCounts: number[];
  colors: number[];
  ageMa?: number[];
  branchMa?: number[];
  confidences?: number[];
  glosses?: string[];
  commonNames?: string[];
  ottNodeIds?: string[];
  loadedFlags?: boolean[];
  reticulations?: ReticulationEvent[];
  viralIntegrations?: ViralIntegration[];
  wgdEvents?: WgdEvent[];
  altTopologies?: AltTopologySet[];
}

export interface StreamingNodeSpec {
  parentId: number;
  name: string;
  rank: string;
  leafCount: number;
  colorIdx: number;
  ageMa: number;
  branchMa: number;
  gloss: string;
  ottNodeId: string;
  loaded: boolean;
}

export interface FractalMrcaResult {
  mrca: number;
  sharedPath: number[];
  pathToA: number[];
  pathToB: number[];
  /** Age of the most recent common ancestor in millions of years ago (Ma), if dated. */
  divergenceMa: number | null;
  /** Total summed evolutionary branch distance between A and B in Ma, if dated. */
  evolutionaryDistanceMa: number | null;
  /** True in Forest/Grove mode when A and B belong to completely separate independent origin trees (no shared ancestor). */
  independentOrigins?: boolean;
  /** The two independent origin tree root IDs when `independentOrigins` is true. */
  originRoots?: [number, number];
}

/**
 * Memory-efficient, O(1)-indexed tree structure backed by typed arrays and
 * CSR (compressed sparse row) child lists. Handles 60,000+ species with
 * instant search, lineage traversal, and MRCA computation.
 */
export class FractalTreeData {
  public readonly title: string;
  public readonly source: string;
  public readonly isStreaming: boolean;
  public readonly isPhylogenomic: boolean;
  public readonly isForest: boolean;
  public readonly unitLabel: string;
  public readonly unitSingular: string;
  public readonly distanceUnit: DistanceUnit;
  public readonly hasRealDates: boolean;
  public readonly speciesCount: number;
  public nodeCount: number;
  public readonly palette: string[];
  public readonly reticulations: ReticulationEvent[];
  public readonly viralIntegrations: ViralIntegration[];
  public readonly wgdEvents: WgdEvent[];
  public readonly altTopologies: AltTopologySet[];

  public readonly names: string[];
  public readonly ranks: string[];
  public readonly parents: Int32Array | number[];
  public readonly leafCounts: Int32Array | number[];
  public readonly colors: Uint8Array | number[];
  public readonly ageMa: Float32Array | number[] | null;
  public readonly branchMa: Float32Array | number[] | null;
  public readonly confidences: Int8Array | null;
  public readonly glosses: string[] | null;
  public readonly commonNames: string[] | null;
  public readonly medianBranchMa: number;
  public readonly depths: Uint16Array | number[];
  public readonly extinctFractions: Float32Array | number[];
  public readonly isBiological: boolean;
  public maxDepth: number;

  // CSR children index (used for static datasets)
  private readonly childStart: Int32Array | null;
  private readonly childIds: Int32Array | null;

  // Dynamic adjacency & OTT lookup (used for live-streaming datasets)
  private readonly dynChildren: number[][] | null;
  private readonly ottNodeIds: string[];
  private readonly loadedFlags: boolean[];
  private readonly ottIdToLocal = new Map<string, number>();

  // Pre-lowercased names for fast search across 80k+ nodes
  private readonly lowerNames: string[];
  private readonly namedIndices: number[];
  private readonly lowerNameMap = new Map<string, number>();
  private readonly primaryCommonNames: string[] | null;
  private readonly lowerCommonAliases: string[][] | null;
  private readonly commonNamedIndices: number[];

  // Fast phylogenomic event lookups by node ID
  private readonly reticByNode = new Map<number, number[]>();
  private readonly viralByTarget = new Map<number, number[]>();
  private readonly wgdByNode = new Map<number, number>();
  private readonly altByNode = new Map<number, number>();

  constructor(raw: RawFractalDataset) {
    this.title = raw.title;
    this.source = raw.source;
    this.isStreaming = Boolean(raw.isStreaming);
    this.isPhylogenomic = Boolean(raw.isPhylogenomic);
    this.isForest = Boolean(raw.isForest);
    this.reticulations = raw.reticulations ? [...raw.reticulations] : [];
    this.viralIntegrations = raw.viralIntegrations ? [...raw.viralIntegrations] : [];
    this.wgdEvents = raw.wgdEvents ? [...raw.wgdEvents] : [];
    this.altTopologies = raw.altTopologies ? [...raw.altTopologies] : [];

    for (let i = 0; i < this.reticulations.length; i++) {
      const r = this.reticulations[i];
      const fromList = this.reticByNode.get(r.from);
      if (fromList) fromList.push(i);
      else this.reticByNode.set(r.from, [i]);
      if (r.to !== r.from) {
        const toList = this.reticByNode.get(r.to);
        if (toList) toList.push(i);
        else this.reticByNode.set(r.to, [i]);
      }
    }
    for (let i = 0; i < this.viralIntegrations.length; i++) {
      const v = this.viralIntegrations[i];
      if (v.target === null) continue;
      const list = this.viralByTarget.get(v.target);
      if (list) list.push(i);
      else this.viralByTarget.set(v.target, [i]);
    }
    for (let i = 0; i < this.wgdEvents.length; i++) {
      this.wgdByNode.set(this.wgdEvents[i].node, i);
    }
    for (let i = 0; i < this.altTopologies.length; i++) {
      this.altByNode.set(this.altTopologies[i].node, i);
    }
    this.unitLabel = raw.unitLabel ?? 'species';
    const singularMap: Record<string, string> = {
      languages: 'language',
      words: 'word',
      genera: 'genus',
      breeds: 'breed',
      scripts: 'script',
      strains: 'strain',
      cultivars: 'cultivar',
      viruses: 'virus',
    };
    this.unitSingular = singularMap[this.unitLabel] ?? 'species';
    this.distanceUnit = raw.distanceUnit ?? (raw.ageMa ? 'ma' : 'none');
    this.hasRealDates = Boolean(raw.hasRealDates);
    this.isBiological = !NON_BIOLOGICAL_UNITS.has(this.unitLabel);
    this.speciesCount = raw.speciesCount;
    this.nodeCount = raw.nodeCount;
    this.palette = raw.palette;

    this.names = [...raw.names];
    this.ranks = [...raw.ranks];
    this.confidences = raw.confidences ? Int8Array.from(raw.confidences) : null;
    this.glosses = raw.glosses ? [...raw.glosses] : null;
    this.commonNames = raw.commonNames ? [...raw.commonNames] : null;
    this.ottNodeIds = raw.ottNodeIds ? [...raw.ottNodeIds] : [];
    this.loadedFlags = raw.loadedFlags ? [...raw.loadedFlags] : [];

    const n = this.nodeCount;

    if (this.isStreaming) {
      this.parents = [...raw.parents];
      this.leafCounts = [...raw.leafCounts];
      this.colors = [...raw.colors];
      this.ageMa = raw.ageMa ? [...raw.ageMa] : null;
      this.branchMa = raw.branchMa ? [...raw.branchMa] : null;
      this.depths = new Array<number>(n).fill(0);
      this.childStart = null;
      this.childIds = null;
      this.dynChildren = Array.from({ length: n }, () => []);
      for (let i = 1; i < n; i++) {
        const p = this.parents[i];
        if (p >= 0 && p < n) {
          this.dynChildren[p].push(i);
          this.depths[i] = this.depths[p] + 1;
        }
      }
      for (let i = 0; i < this.ottNodeIds.length; i++) {
        if (this.ottNodeIds[i]) this.ottIdToLocal.set(this.ottNodeIds[i], i);
      }
      let maxD = 0;
      for (let i = 0; i < n; i++) if (this.depths[i] > maxD) maxD = this.depths[i];
      this.maxDepth = maxD;
    } else {
      this.parents = Int32Array.from(raw.parents);
      this.leafCounts = Int32Array.from(raw.leafCounts);
      this.colors = Uint8Array.from(raw.colors);
      this.ageMa = raw.ageMa ? Float32Array.from(raw.ageMa) : null;
      this.branchMa = raw.branchMa ? Float32Array.from(raw.branchMa) : null;
      this.dynChildren = null;

      const childCounts = new Int32Array(n);
      for (let i = 1; i < n; i++) {
        const p = this.parents[i];
        if (p >= 0) childCounts[p]++;
      }

      this.childStart = new Int32Array(n + 1);
      for (let i = 0; i < n; i++) {
        this.childStart[i + 1] = this.childStart[i] + childCounts[i];
      }

      this.childIds = new Int32Array(this.childStart[n]);
      const writeCursor = new Int32Array(this.childStart.subarray(0, n));
      for (let i = 1; i < n; i++) {
        const p = this.parents[i];
        if (p >= 0) {
          this.childIds[writeCursor[p]++] = i;
        }
      }

      this.depths = new Uint16Array(n);
      let maxD = 0;
      for (let i = 1; i < n; i++) {
        const p = this.parents[i];
        const d = p >= 0 ? this.depths[p] + 1 : 0;
        this.depths[i] = d;
        if (d > maxD) maxD = d;
      }
      this.maxDepth = maxD;
    }

    if (this.branchMa) {
      const positives: number[] = [];
      for (let i = 0; i < this.branchMa.length; i++) {
        if (this.branchMa[i] > 0) positives.push(this.branchMa[i]);
      }
      positives.sort((a, b) => a - b);
      this.medianBranchMa =
        positives.length > 0 ? positives[Math.floor(positives.length / 2)] : 5.0;
    } else {
      this.medianBranchMa = 5.0;
    }

    this.lowerNames = new Array<string>(n);
    const namedList: number[] = [];
    for (let i = 0; i < n; i++) {
      const nm = this.names[i];
      if (nm.length > 0) {
        const low = nm.toLowerCase();
        this.lowerNames[i] = low;
        namedList.push(i);
        if (!this.lowerNameMap.has(low)) {
          this.lowerNameMap.set(low, i);
        }
      } else {
        this.lowerNames[i] = '';
      }
    }
    this.namedIndices = namedList;

    if (this.commonNames) {
      this.primaryCommonNames = new Array<string>(n);
      this.lowerCommonAliases = new Array<string[]>(n);
      const commonList: number[] = [];
      for (let i = 0; i < n; i++) {
        const rawCommon = this.commonNames[i];
        if (rawCommon && rawCommon.length > 0) {
          const parts = rawCommon.split('|');
          this.primaryCommonNames[i] = parts[0];
          this.lowerCommonAliases[i] = parts.map((p) => p.toLowerCase());
          commonList.push(i);
        } else {
          this.primaryCommonNames[i] = '';
          this.lowerCommonAliases[i] = [];
        }
      }
      this.commonNamedIndices = commonList;
    } else {
      this.primaryCommonNames = null;
      this.lowerCommonAliases = null;
      this.commonNamedIndices = [];
    }

    // Compute per-node fraction of extinct descendant leaves (0 = living green, 1 = extinct autumn)
    if (this.isStreaming) {
      const fracs = new Array<number>(n).fill(0);
      if (this.isBiological) {
        const extCount = new Float64Array(n);
        const totCount = new Float64Array(n);
        const order = new Array<number>(n);
        for (let i = 0; i < n; i++) order[i] = i;
        order.sort((a, b) => this.depths[b] - this.depths[a]);
        for (let k = 0; k < n; k++) {
          const i = order[k];
          const cLen = this.dynChildren![i].length;
          if (cLen === 0) {
            const ext = isExtinctTaxonMetadata(
              this.names[i],
              this.glosses ? this.glosses[i] : null,
              this.ageMa ? this.ageMa[i] : null,
              this.isBiological,
              this.unitLabel,
              this.hasRealDates,
              this.distanceUnit,
            );
            extCount[i] = ext ? 1 : 0;
            totCount[i] = 1;
            fracs[i] = ext ? 1 : 0;
          } else {
            let eSum = 0;
            let tSum = 0;
            const ch = this.dynChildren![i];
            for (let c = 0; c < cLen; c++) {
              eSum += extCount[ch[c]];
              tSum += totCount[ch[c]];
            }
            extCount[i] = eSum;
            totCount[i] = tSum;
            fracs[i] = tSum > 0 ? eSum / tSum : 0;
          }
        }
      }
      this.extinctFractions = fracs;
    } else {
      const fracs = new Float32Array(n);
      if (this.isBiological) {
        if (this.unitLabel === 'genera') {
          fracs.fill(1);
        } else {
          // O(N) depth-bucket bottom-up accumulation (safe for 80,000+ nodes without recursion)
          const bucketCounts = new Int32Array(this.maxDepth + 1);
          for (let i = 0; i < n; i++) bucketCounts[this.depths[i]]++;
          const bucketStart = new Int32Array(this.maxDepth + 2);
          for (let d = 0; d <= this.maxDepth; d++) {
            bucketStart[d + 1] = bucketStart[d] + bucketCounts[d];
          }
          const byDepth = new Int32Array(n);
          const cursor = new Int32Array(bucketStart.subarray(0, this.maxDepth + 1));
          for (let i = 0; i < n; i++) {
            byDepth[cursor[this.depths[i]]++] = i;
          }

          const extCount = new Int32Array(n);
          const totCount = new Int32Array(n);
          for (let d = this.maxDepth; d >= 0; d--) {
            const bStart = bucketStart[d];
            const bEnd = bucketStart[d + 1];
            for (let k = bStart; k < bEnd; k++) {
              const i = byDepth[k];
              const cStart = this.childStart![i];
              const cEnd = this.childStart![i + 1];
              if (cStart === cEnd) {
                const ext = isExtinctTaxonMetadata(
                  this.names[i],
                  this.glosses ? this.glosses[i] : null,
                  this.ageMa ? this.ageMa[i] : null,
                  this.isBiological,
                  this.unitLabel,
                  this.hasRealDates,
                  this.distanceUnit,
                );
                extCount[i] = ext ? 1 : 0;
                totCount[i] = 1;
                fracs[i] = ext ? 1 : 0;
              } else {
                let eSum = 0;
                let tSum = 0;
                for (let c = cStart; c < cEnd; c++) {
                  const cid = this.childIds![c];
                  eSum += extCount[cid];
                  tSum += totCount[cid];
                }
                extCount[i] = eSum;
                totCount[i] = tSum;
                fracs[i] = tSum > 0 ? eSum / tSum : 0;
              }
            }
          }
        }
      }
      this.extinctFractions = fracs;
    }
  }

  public getChildCount(id: number): number {
    if (this.dynChildren) return this.dynChildren[id]?.length ?? 0;
    return this.childStart![id + 1] - this.childStart![id];
  }

  public isNodeLoaded(id: number): boolean {
    if (!this.isStreaming) return true;
    return Boolean(this.loadedFlags[id]);
  }

  public needsStreaming(id: number): boolean {
    if (!this.isStreaming) return false;
    return !this.loadedFlags[id] && this.leafCounts[id] > 1 && Boolean(this.ottNodeIds[id]);
  }

  public getOttNodeId(id: number): string | null {
    return this.ottNodeIds[id] || null;
  }

  public getLocalIdByOtt(ottNodeId: string): number | null {
    return this.ottIdToLocal.get(ottNodeId) ?? null;
  }

  public markNodeLoaded(id: number): void {
    if (!this.isStreaming) return;
    this.loadedFlags[id] = true;
  }

  /**
   * Appends a newly streamed node dynamically under `spec.parentId`.
   * Only valid when `this.isStreaming === true`.
   */
  public addStreamingNode(spec: StreamingNodeSpec): number {
    if (!this.isStreaming || !this.dynChildren) {
      throw new Error('addStreamingNode called on non-streaming FractalTreeData');
    }
    if (spec.ottNodeId) {
      const existing = this.ottIdToLocal.get(spec.ottNodeId);
      if (existing !== undefined) return existing;
    }

    const id = this.nodeCount;
    this.nodeCount++;
    this.names.push(spec.name);
    this.ranks.push(spec.rank);
    (this.parents as number[]).push(spec.parentId);
    (this.leafCounts as number[]).push(Math.max(1, spec.leafCount));
    (this.colors as number[]).push(spec.colorIdx);
    if (this.ageMa) (this.ageMa as number[]).push(spec.ageMa);
    if (this.branchMa) (this.branchMa as number[]).push(spec.branchMa);
    if (this.glosses) this.glosses.push(spec.gloss);
    if (this.commonNames) this.commonNames.push('');
    if (this.primaryCommonNames) this.primaryCommonNames.push('');
    if (this.lowerCommonAliases) this.lowerCommonAliases.push([]);
    this.ottNodeIds.push(spec.ottNodeId);
    this.loadedFlags.push(spec.loaded);
    this.dynChildren.push([]);

    const depth = spec.parentId >= 0 ? this.depths[spec.parentId] + 1 : 0;
    (this.depths as number[]).push(depth);
    if (depth > this.maxDepth) this.maxDepth = depth;
    const isExt = isExtinctTaxonMetadata(
      spec.name,
      spec.gloss || null,
      spec.ageMa,
      this.isBiological,
      this.unitLabel,
      this.hasRealDates,
      this.distanceUnit,
    );
    (this.extinctFractions as number[]).push(isExt ? 1 : 0);

    if (spec.parentId >= 0 && this.dynChildren[spec.parentId]) {
      this.dynChildren[spec.parentId].push(id);
    }

    if (spec.ottNodeId) {
      this.ottIdToLocal.set(spec.ottNodeId, id);
    }

    if (spec.name.length > 0) {
      const low = spec.name.toLowerCase();
      this.lowerNames.push(low);
      this.namedIndices.push(id);
      if (!this.lowerNameMap.has(low)) {
        this.lowerNameMap.set(low, id);
      }
    } else {
      this.lowerNames.push('');
    }
    return id;
  }

  public isLeaf(id: number): boolean {
    if (this.isStreaming) {
      if (this.getChildCount(id) > 0) return false;
      return this.leafCounts[id] <= 1 || this.loadedFlags[id];
    }
    return this.childStart![id + 1] === this.childStart![id];
  }

  public getChildren(id: number): number[] {
    if (this.dynChildren) {
      return [...(this.dynChildren[id] ?? [])];
    }
    const start = this.childStart![id];
    const end = this.childStart![id + 1];
    const out: number[] = [];
    for (let k = start; k < end; k++) {
      out.push(this.childIds![k]);
    }
    return out;
  }

  public getColorHex(id: number): string {
    return this.palette[this.colors[id]] ?? '#4ade80';
  }

  public getExtinctFraction(id: number): number {
    if (id < 0 || id >= this.extinctFractions.length) return 0;
    return this.extinctFractions[id] ?? 0;
  }

  public isExtinctNode(id: number): boolean {
    return this.getExtinctFraction(id) >= 0.999;
  }

  public getNearestNamedAncestor(id: number): number {
    let cur = id;
    while (cur >= 0) {
      if (this.names[cur].length > 0) return cur;
      cur = this.parents[cur];
    }
    return 0;
  }

  /**
   * Returns a human-readable label for any node (for virtual subdivision limbs,
   * summarizes its top named descendant or parent clade).
   */
  public getDisplayName(id: number): string {
    const own = this.names[id];
    if (own.length > 0) return own;
    const parentNamed = this.getNearestNamedAncestor(id);
    const parentName = this.names[parentNamed] || 'Clade';
    // Peek at the richest child to hint which sub-branch this leads to
    const children = this.getChildren(id);
    for (let k = 0; k < children.length; k++) {
      const chName = this.names[children[k]];
      if (chName) return `${parentName} › ${chName}…`;
    }
    return `${parentName} subgroup`;
  }

  public getAncestors(id: number): number[] {
    const path: number[] = [];
    let cur = id;
    while (cur >= 0) {
      path.push(cur);
      cur = this.parents[cur];
    }
    path.reverse();
    return path;
  }

  public getNamedLineage(id: number): Array<{ id: number; name: string }> {
    const anc = this.getAncestors(id);
    const result: Array<{ id: number; name: string }> = [];
    for (const a of anc) {
      const name = this.names[a];
      if (name.length > 0) result.push({ id: a, name });
    }
    return result;
  }

  public get maxAgeMa(): number {
    if (!this.ageMa || this.ageMa.length === 0) return 0;
    const rootAge = this.ageMa[0];
    if (rootAge > 0) return rootAge;
    let m = 0;
    for (let i = 0; i < this.ageMa.length; i++) {
      if (this.ageMa[i] > m) m = this.ageMa[i];
    }
    return m;
  }

  public getAgeMa(id: number): number | null {
    return this.ageMa ? this.ageMa[id] : null;
  }

  public getBranchMa(id: number): number | null {
    return this.branchMa ? this.branchMa[id] : null;
  }

  public getConfidence(id: number): number | null {
    if (!this.confidences) return null;
    const v = this.confidences[id];
    return v >= 0 ? v : null;
  }

  public getGloss(id: number): string | null {
    if (!this.glosses) return null;
    const g = this.glosses[id];
    return g && g.length > 0 ? g : null;
  }

  public hasDates(): boolean {
    return this.ageMa !== null;
  }

  public hasBranchLengths(): boolean {
    return this.branchMa !== null;
  }

  public hasConfidences(): boolean {
    return this.confidences !== null;
  }

  public hasPhylogenomics(): boolean {
    return (
      this.isPhylogenomic ||
      this.reticulations.length > 0 ||
      this.viralIntegrations.length > 0 ||
      this.wgdEvents.length > 0 ||
      this.altTopologies.length > 0
    );
  }

  public getReticulationIndicesForNode(id: number): number[] {
    return this.reticByNode.get(id) ?? [];
  }

  public getViralIndicesForNode(id: number): number[] {
    return this.viralByTarget.get(id) ?? [];
  }

  public getWgdIndexForNode(id: number): number | null {
    const idx = this.wgdByNode.get(id);
    return idx !== undefined ? idx : null;
  }

  public getAltTopologyIndexForNode(id: number): number | null {
    const idx = this.altByNode.get(id);
    return idx !== undefined ? idx : null;
  }

  public findMrca(a: number, b: number): FractalMrcaResult {
    const ancA = this.getAncestors(a);
    const ancB = this.getAncestors(b);
    let i = 0;
    while (i < ancA.length && i < ancB.length && ancA[i] === ancB[i]) {
      i++;
    }
    const mrcaIdx = Math.max(0, i - 1);
    const mrca = ancA[mrcaIdx];
    const sharedPath = ancA.slice(0, mrcaIdx + 1);
    const pathToA = ancA.slice(mrcaIdx + 1);
    const pathToB = ancB.slice(mrcaIdx + 1);
    const independentOrigins =
      this.isForest && mrca === 0 && ancA.length > 1 && ancB.length > 1 && ancA[1] !== ancB[1];
    const originRoots: [number, number] | undefined = independentOrigins
      ? [ancA[1], ancB[1]]
      : undefined;

    let divergenceMa: number | null = null;
    let evolutionaryDistanceMa: number | null = null;
    if (!independentOrigins) {
      if (this.ageMa) {
        divergenceMa = this.ageMa[mrca];
        const ageA = this.ageMa[a];
        const ageB = this.ageMa[b];
        evolutionaryDistanceMa = Math.max(0, (divergenceMa - ageA) + (divergenceMa - ageB));
      } else if (this.branchMa) {
        let sum = 0;
        for (const id of pathToA) sum += this.branchMa[id];
        for (const id of pathToB) sum += this.branchMa[id];
        evolutionaryDistanceMa = sum;
      }
    }

    return {
      mrca,
      sharedPath: independentOrigins ? [] : sharedPath,
      pathToA,
      pathToB,
      divergenceMa,
      evolutionaryDistanceMa,
      independentOrigins,
      originRoots,
    };
  }

  public getCommonName(id: number): string | null {
    if (this.unitLabel !== 'species') return null;
    const nm = this.names[id];
    if (nm) {
      const curated = getCommonNameForScientific(nm);
      if (curated) return curated;
    }
    const dsCommon = this.primaryCommonNames?.[id];
    return dsCommon && dsCommon.length > 0 ? dsCommon : null;
  }

  public getFriendlyName(id: number): string {
    const display = this.getDisplayName(id);
    const common = this.getCommonName(id);
    return common ? `${common} (${display})` : display;
  }

  public findExactByName(name: string): number | null {
    const q = name.trim().toLowerCase();
    if (!q) return null;
    return this.lowerNameMap.get(q) ?? null;
  }

  /**
   * Fast substring + 26k+ common-animal-name + multi-word token search prioritizing:
   * exact (curated/dataset common or scientific) > curated prefix > dataset common prefix
   * > curated word match > dataset common word / multi-token match > scientific prefix > contains.
   */
  public search(query: string, limit = 30): number[] {
    const q = query.trim().toLowerCase();
    if (!q) return [];
    const tokens = q.split(/[\s\-/]+/).filter((t) => t.length > 0);
    const isMultiWord = tokens.length > 1;
    // Also allow matching collapsed compounds like "tree frog" <-> "treefrog"
    const collapsedQ = isMultiWord ? tokens.join('') : '';

    const exact: number[] = [];
    const curatedStrong: number[] = [];
    const dsCommonPrefix: number[] = [];
    const curatedMid: number[] = [];
    const dsCommonWord: number[] = [];
    const sciPrefix: number[] = [];
    const dsCommonContains: number[] = [];
    const sciContains: number[] = [];
    const seen = new Set<number>();

    if (this.unitLabel === 'species') {
      // 1. Curated everyday common names (guarantees "dog", "cat", "lion", "shark", "eagle", etc. at top)
      const commonHits = matchCommonNameQuery(q);
      for (const hit of commonHits) {
        let matchedId: number | undefined;
        for (const cand of hit.scientificCandidates) {
          const id = this.lowerNameMap.get(cand);
          if (id !== undefined) {
            matchedId = id;
            break;
          }
        }
        if (matchedId === undefined || seen.has(matchedId)) continue;
        seen.add(matchedId);
        if (hit.score >= 100) {
          exact.push(matchedId);
        } else if (hit.score >= 85) {
          curatedStrong.push(matchedId);
        } else {
          curatedMid.push(matchedId);
        }
      }

      // 2. Full dataset NCBI common names & aliases (26,699+ Vertebrates, 4,091+ Mammals)
      if (this.lowerCommonAliases && this.commonNamedIndices.length > 0) {
        for (let k = 0; k < this.commonNamedIndices.length; k++) {
          const id = this.commonNamedIndices[k];
          if (seen.has(id)) continue;
          const aliases = this.lowerCommonAliases[id];
          let bestTier = 0; // 4=exact, 3=prefix, 2=word/multi-token, 1=contains
          for (let a = 0; a < aliases.length; a++) {
            const term = aliases[a];
            const idx = term.indexOf(q);
            if (idx !== -1) {
              if (term === q) {
                bestTier = 4;
                break;
              } else if (idx === 0) {
                if (bestTier < 3) bestTier = 3;
              } else if (
                term[idx - 1] === ' ' ||
                term[idx - 1] === '-' ||
                term[idx - 1] === '/' ||
                term[idx - 1] === ','
              ) {
                if (bestTier < 2) bestTier = 2;
              } else if (bestTier < 1) {
                bestTier = 1;
              }
            } else if (isMultiWord) {
              // Match all space/hyphen-separated tokens (e.g. "river otter" or "spotted owl")
              // or collapsed compound (e.g. "tree frog" -> "treefrog")
              if (collapsedQ && term.includes(collapsedQ)) {
                if (bestTier < 2) bestTier = 2;
              } else {
                let allMatch = true;
                for (let t = 0; t < tokens.length; t++) {
                  if (!term.includes(tokens[t])) {
                    allMatch = false;
                    break;
                  }
                }
                if (allMatch && bestTier < 2) bestTier = 2;
              }
            }
          }

          if (bestTier === 0) continue;
          seen.add(id);
          if (bestTier === 4) {
            exact.push(id);
          } else if (bestTier === 3) {
            dsCommonPrefix.push(id);
          } else if (bestTier === 2) {
            if (dsCommonWord.length < limit * 4) dsCommonWord.push(id);
          } else if (dsCommonContains.length < limit * 3) {
            dsCommonContains.push(id);
          }
        }
      }
    }

    // 3. Scientific / clade / word names
    for (let k = 0; k < this.namedIndices.length; k++) {
      const id = this.namedIndices[k];
      if (seen.has(id)) continue;
      const lower = this.lowerNames[id];
      const idx = lower.indexOf(q);
      if (idx !== -1) {
        if (lower === q) {
          exact.push(id);
          seen.add(id);
        } else if (idx === 0) {
          sciPrefix.push(id);
          seen.add(id);
        } else if (sciContains.length < limit * 3) {
          sciContains.push(id);
          seen.add(id);
        }
      } else if (isMultiWord && sciContains.length < limit * 3) {
        // Allow combined token match across common name + scientific name
        const combined =
          this.primaryCommonNames && this.primaryCommonNames[id]
            ? `${this.primaryCommonNames[id].toLowerCase()} ${lower}`
            : lower;
        let allMatch = true;
        for (let t = 0; t < tokens.length; t++) {
          if (!combined.includes(tokens[t])) {
            allMatch = false;
            break;
          }
        }
        if (allMatch) {
          sciContains.push(id);
          seen.add(id);
        }
      }
    }

    // Sort dataset common-name hits: prefer higher clades & shorter/cleaner names
    const sortCommonHits = (arr: number[]) => {
      arr.sort((a, b) => {
        const lcDiff = this.leafCounts[b] - this.leafCounts[a];
        if (Math.abs(lcDiff) > 5) return lcDiff;
        const lenA = this.primaryCommonNames?.[a]?.length ?? 99;
        const lenB = this.primaryCommonNames?.[b]?.length ?? 99;
        return lenA - lenB;
      });
    };
    sortCommonHits(dsCommonPrefix);
    sortCommonHits(dsCommonWord);
    sortCommonHits(dsCommonContains);
    sciPrefix.sort((a, b) => this.leafCounts[b] - this.leafCounts[a]);
    sciContains.sort((a, b) => this.leafCounts[b] - this.leafCounts[a]);

    return [
      ...exact,
      ...curatedStrong,
      ...dsCommonPrefix,
      ...curatedMid,
      ...dsCommonWord,
      ...sciPrefix,
      ...dsCommonContains,
      ...sciContains,
    ].slice(0, limit);
  }
}

/**
 * Converts a parsed Newick / NEXUS / PhyloXML `Clade` tree into a full `FractalTreeData`
 * so arbitrarily large published paper trees (e.g., 363 birds, 9,500 plant genera, IQ-TREE `.cf.tree`)
 * unlock infinite fractal zoom, 3D Spanish Moss (when gCF/support is present), 2D view, MRCA, and 3D export!
 */
export function cladeToFractalData(
  root: Clade,
  title: string,
  source: string,
): FractalTreeData {
  const palette: string[] = [];
  const colorToIdx = new Map<string, number>();
  const getColorIdx = (hex: string): number => {
    const key = (hex || '#4ade80').toLowerCase();
    let idx = colorToIdx.get(key);
    if (idx === undefined) {
      idx = palette.length;
      palette.push(hex || '#4ade80');
      colorToIdx.set(key, idx);
    }
    return idx;
  };

  const names: string[] = [];
  const ranks: string[] = [];
  const parents: number[] = [];
  const leafCounts: number[] = [];
  const colors: number[] = [];
  const rawBranchLens: Array<number | null> = [];
  const rawConfs: Array<number | null> = [];
  const rawGlosses: string[] = [];

  let anyBranchLen = false;
  let anyConf = false;
  let anyConcordance = false;
  let anyGloss = false;

  // Iterative BFS preserves parent-before-child ordering cleanly even for huge deep trees!
  const queue: Array<{ clade: Clade; parentIdx: number }> = [{ clade: root, parentIdx: -1 }];
  let head = 0;
  while (head < queue.length) {
    const { clade, parentIdx } = queue[head++];
    const myIdx = names.length;
    const isLeaf = clade.children.length === 0;
    names.push(clade.name || (myIdx === 0 ? title : ''));
    ranks.push(isLeaf ? 'species' : myIdx === 0 ? 'root' : 'clade');
    parents.push(parentIdx);
    leafCounts.push(Math.max(1, clade.leafCount));
    colors.push(getColorIdx(clade.groupColor));

    const bl = clade.branchLength !== null && Number.isFinite(clade.branchLength) && clade.branchLength > 0
      ? clade.branchLength
      : null;
    if (bl !== null) anyBranchLen = true;
    rawBranchLens.push(bl);

    const conf = clade.confidence !== null && Number.isFinite(clade.confidence)
      ? Math.round(Math.max(0, Math.min(100, clade.confidence <= 1 ? clade.confidence * 100 : clade.confidence)))
      : null;
    if (conf !== null) anyConf = true;
    if (clade.hasConcordance) anyConcordance = true;
    rawConfs.push(conf);

    const gl = clade.gloss ?? '';
    if (gl) anyGloss = true;
    rawGlosses.push(gl);

    for (const ch of clade.children) {
      queue.push({ clade: ch, parentIdx: myIdx });
    }
  }

  const n = names.length;

  // Compute root-to-tip distances to detect whether branch lengths are ultrametric Ma time-calibrated
  let branchMa: number[] | undefined;
  let ageMa: number[] | undefined;
  let hasRealDates = false;
  let distanceUnit: DistanceUnit = 'none';

  if (anyBranchLen) {
    const posVals = rawBranchLens.filter((v): v is number => v !== null && v > 0);
    posVals.sort((a, b) => a - b);
    const medianBl = posVals.length > 0 ? posVals[Math.floor(posVals.length / 2)] : 1.0;
    branchMa = rawBranchLens.map((v, idx) => (idx === 0 ? 0 : v !== null ? v : medianBl));

    const distFromRoot = new Float64Array(n);
    let maxDist = 0;
    let minLeafDist = Infinity;
    let maxLeafDist = 0;
    for (let i = 1; i < n; i++) {
      distFromRoot[i] = distFromRoot[parents[i]] + branchMa[i];
      if (distFromRoot[i] > maxDist) maxDist = distFromRoot[i];
      if (leafCounts[i] === 1) {
        if (distFromRoot[i] < minLeafDist) minLeafDist = distFromRoot[i];
        if (distFromRoot[i] > maxLeafDist) maxLeafDist = distFromRoot[i];
      }
    }

    // Ultrametric tree with root depth >= 2.0 is almost certainly time-calibrated in Ma!
    const isUltrametric = maxLeafDist > 0 && (maxLeafDist - minLeafDist) / maxLeafDist < 0.08;
    if (isUltrametric && maxDist >= 2.0 && maxDist <= 4600) {
      hasRealDates = true;
      distanceUnit = 'ma';
      ageMa = new Array<number>(n);
      for (let i = 0; i < n; i++) {
        ageMa[i] = Math.max(0, Math.round((maxDist - distFromRoot[i]) * 1000) / 1000);
      }
    }
  }

  const raw: RawFractalDataset = {
    title,
    source,
    isPhylogenomic: anyConcordance,
    unitLabel: 'species',
    distanceUnit,
    hasRealDates,
    speciesCount: leafCounts[0],
    nodeCount: n,
    palette: palette.length > 0 ? palette : ['#4ade80'],
    names,
    ranks,
    parents,
    leafCounts,
    colors,
    branchMa,
    ageMa,
    confidences: anyConf ? rawConfs.map((c) => (c === null ? -1 : c)) : undefined,
    glosses: anyGloss ? rawGlosses : undefined,
  };

  return new FractalTreeData(raw);
}
