export type DistanceUnit = 'ma' | 'compression' | 'none';

export interface RawFractalDataset {
  title: string;
  source: string;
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
  public readonly unitLabel: string;
  public readonly unitSingular: string;
  public readonly distanceUnit: DistanceUnit;
  public readonly hasRealDates: boolean;
  public readonly speciesCount: number;
  public readonly nodeCount: number;
  public readonly palette: string[];

  public readonly names: string[];
  public readonly ranks: string[];
  public readonly parents: Int32Array;
  public readonly leafCounts: Int32Array;
  public readonly colors: Uint8Array;
  public readonly ageMa: Float32Array | null;
  public readonly branchMa: Float32Array | null;
  public readonly confidences: Int8Array | null;
  public readonly glosses: string[] | null;
  public readonly medianBranchMa: number;
  public readonly depths: Uint16Array;
  public readonly maxDepth: number;

  // CSR children index: children of `i` are childIds[childStart[i] .. childStart[i+1]]
  private readonly childStart: Int32Array;
  private readonly childIds: Int32Array;

  // Pre-lowercased names for fast search across 80k+ nodes
  private readonly lowerNames: string[];
  private readonly namedIndices: Int32Array;

  constructor(raw: RawFractalDataset) {
    this.title = raw.title;
    this.source = raw.source;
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

    this.names = raw.names;
    this.ranks = raw.ranks;
    this.parents = Int32Array.from(raw.parents);
    this.leafCounts = Int32Array.from(raw.leafCounts);
    this.colors = Uint8Array.from(raw.colors);
    this.ageMa = raw.ageMa ? Float32Array.from(raw.ageMa) : null;
    this.branchMa = raw.branchMa ? Float32Array.from(raw.branchMa) : null;
    this.confidences = raw.confidences ? Int8Array.from(raw.confidences) : null;
    this.glosses = raw.glosses ?? null;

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

    const n = this.nodeCount;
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
    this.namedIndices = Int32Array.from(namedList);
  }

  public getChildCount(id: number): number {
    return this.childStart[id + 1] - this.childStart[id];
  }

  public isLeaf(id: number): boolean {
    return this.childStart[id + 1] === this.childStart[id];
  }

  public getChildren(id: number): number[] {
    const start = this.childStart[id];
    const end = this.childStart[id + 1];
    const out: number[] = [];
    for (let k = start; k < end; k++) {
      out.push(this.childIds[k]);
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
    const start = this.childStart[id];
    const end = this.childStart[id + 1];
    for (let k = start; k < end; k++) {
      const chName = this.names[this.childIds[k]];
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
