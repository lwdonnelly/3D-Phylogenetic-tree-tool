export type DistanceUnit = 'ma' | 'compression' | 'none';

export interface RawFractalDataset {
  title: string;
  source: string;
  isStreaming?: boolean;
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
  ottNodeIds?: string[];
  loadedFlags?: boolean[];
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
  public readonly unitLabel: string;
  public readonly unitSingular: string;
  public readonly distanceUnit: DistanceUnit;
  public readonly hasRealDates: boolean;
  public readonly speciesCount: number;
  public nodeCount: number;
  public readonly palette: string[];

  public readonly names: string[];
  public readonly ranks: string[];
  public readonly parents: Int32Array | number[];
  public readonly leafCounts: Int32Array | number[];
  public readonly colors: Uint8Array | number[];
  public readonly ageMa: Float32Array | number[] | null;
  public readonly branchMa: Float32Array | number[] | null;
  public readonly confidences: Int8Array | null;
  public readonly glosses: string[] | null;
  public readonly medianBranchMa: number;
  public readonly depths: Uint16Array | number[];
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

  constructor(raw: RawFractalDataset) {
    this.title = raw.title;
    this.source = raw.source;
    this.isStreaming = Boolean(raw.isStreaming);
    this.unitLabel = raw.unitLabel ?? 'species';
    this.unitSingular =
      this.unitLabel === 'languages'
        ? 'language'
        : this.unitLabel === 'words'
          ? 'word'
          : 'species';
    this.distanceUnit = raw.distanceUnit ?? (raw.ageMa ? 'ma' : 'none');
    this.hasRealDates = Boolean(raw.hasRealDates);
    this.speciesCount = raw.speciesCount;
    this.nodeCount = raw.nodeCount;
    this.palette = raw.palette;

    this.names = [...raw.names];
    this.ranks = [...raw.ranks];
    this.confidences = raw.confidences ? Int8Array.from(raw.confidences) : null;
    this.glosses = raw.glosses ? [...raw.glosses] : null;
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
        this.lowerNames[i] = nm.toLowerCase();
        namedList.push(i);
      } else {
        this.lowerNames[i] = '';
      }
    }
    this.namedIndices = namedList;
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
    this.ottNodeIds.push(spec.ottNodeId);
    this.loadedFlags.push(spec.loaded);
    this.dynChildren.push([]);

    const depth = spec.parentId >= 0 ? this.depths[spec.parentId] + 1 : 0;
    (this.depths as number[]).push(depth);
    if (depth > this.maxDepth) this.maxDepth = depth;

    if (spec.parentId >= 0 && this.dynChildren[spec.parentId]) {
      this.dynChildren[spec.parentId].push(id);
    }

    if (spec.ottNodeId) {
      this.ottIdToLocal.set(spec.ottNodeId, id);
    }

    if (spec.name.length > 0) {
      this.lowerNames.push(spec.name.toLowerCase());
      this.namedIndices.push(id);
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

    let divergenceMa: number | null = null;
    let evolutionaryDistanceMa: number | null = null;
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

    return {
      mrca,
      sharedPath,
      pathToA,
      pathToB,
      divergenceMa,
      evolutionaryDistanceMa,
    };
  }

  public findExactByName(name: string): number | null {
    const q = name.trim().toLowerCase();
    if (!q) return null;
    for (let k = 0; k < this.namedIndices.length; k++) {
      const id = this.namedIndices[k];
      if (this.lowerNames[id] === q) return id;
    }
    return null;
  }

  /**
   * Fast substring search prioritizing exact > prefix > larger clades > contains.
   */
  public search(query: string, limit = 30): number[] {
    const q = query.trim().toLowerCase();
    if (!q) return [];

    const exact: number[] = [];
    const prefix: number[] = [];
    const contains: number[] = [];

    for (let k = 0; k < this.namedIndices.length; k++) {
      const id = this.namedIndices[k];
      const lower = this.lowerNames[id];
      const idx = lower.indexOf(q);
      if (idx === -1) continue;
      if (lower === q) {
        exact.push(id);
      } else if (idx === 0) {
        prefix.push(id);
      } else if (contains.length < limit * 3) {
        contains.push(id);
      }
    }

    prefix.sort((a, b) => this.leafCounts[b] - this.leafCounts[a]);
    contains.sort((a, b) => this.leafCounts[b] - this.leafCounts[a]);

    return [...exact, ...prefix, ...contains].slice(0, limit);
  }
}
