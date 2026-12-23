import { FractalTreeData, RawFractalDataset } from './fractalData';

const API_BASE = 'https://api.opentreeoflife.org/v3';

export interface OpenTreeSearchMatch {
  ottId: number;
  name: string;
  isHigher: boolean;
}

/**
 * Curated iconic species across ALL domains & kingdoms of life (Plants, Fungi,
 * Insects, Marine Invertebrates, Bacteria, Archaea, and Vertebrates) so
 * Species Hunt works seamlessly on the 2.38M-species live Open Tree of Life!
 */
export const ICONIC_ALL_LIFE_SPECIES: string[] = [
  // Plants & Trees
  'Sequoia sempervirens',
  'Quercus alba',
  'Dionaea muscipula',
  'Helianthus annuus',
  'Ginkgo biloba',
  'Coffea arabica',
  'Oryza sativa',
  'Carnegiea gigantea',
  'Rosa canina',
  // Fungi
  'Amanita muscaria',
  'Saccharomyces cerevisiae',
  'Agaricus bisporus',
  'Cantharellus cibarius',
  // Insects & Arthropods
  'Apis mellifera',
  'Danaus plexippus',
  'Drosophila melanogaster',
  'Coccinella septempunctata',
  'Mantis religiosa',
  'Homarus americanus',
  'Latrodectus mactans',
  // Marine Invertebrates
  'Octopus vulgaris',
  'Aurelia aurita',
  'Nautilus pompilius',
  'Asterias rubens',
  'Lumbricus terrestris',
  // Bacteria & Archaea
  'Escherichia coli',
  'Bacillus subtilis',
  'Staphylococcus aureus',
  'Lactobacillus acidophilus',
  'Halobacterium salinarum',
  // Vertebrates
  'Homo sapiens',
  'Orcinus orca',
  'Panthera leo',
  'Carcharodon carcharias',
  'Aptenodytes forsteri',
  'Varanus komodoensis',
  'Ambystoma mexicanum',
  'Ornithorhynchus anatinus',
];

interface ArgusonTaxon {
  name?: string;
  rank?: string;
  ott_id?: number;
  unique_name?: string;
}

interface ArgusonNode {
  node_id: string;
  num_tips?: number;
  taxon?: ArgusonTaxon | null;
  children?: ArgusonNode[];
}

interface NodeInfoResponse {
  node_id: string;
  num_tips?: number;
  taxon?: ArgusonTaxon | null;
  lineage?: ArgusonNode[];
}

export const OPEN_TREE_PALETTE = [
  '#f8fafc', // 0 Cellular Organisms root (white/silver)
  '#14b8a6', // 1 Bacteria (teal)
  '#f59e0b', // 2 Archaea (amber)
  '#22c55e', // 3 Viridiplantae / Plants & Green Algae (emerald)
  '#a855f7', // 4 Fungi (violet)
  '#38bdf8', // 5 Metazoa / Animals (sky)
  '#fb7185', // 6 Arthropoda / Insects & Arachnids (coral)
  '#fbbf24', // 7 Chordata / Vertebrata (gold)
  '#22d3ee', // 8 Mollusca / Marine Invertebrates (cyan)
  '#ec4899', // 9 SAR / Alveolata / Stramenopiles / Protists (pink)
  '#818cf8', // 10 Eukaryota / Other Eukaryotes (indigo)
];

const CLADE_COLORS: Record<string, number> = {
  Bacteria: 1,
  Archaea: 2,
  Archaeplastida: 3,
  Chloroplastida: 3,
  Viridiplantae: 3,
  Streptophyta: 3,
  Embryophyta: 3,
  Tracheophyta: 3,
  Fungi: 4,
  Metazoa: 5,
  Eumetazoa: 5,
  Bilateria: 5,
  Arthropoda: 6,
  Hexapoda: 6,
  Insecta: 6,
  Arachnida: 6,
  Chordata: 7,
  Craniata: 7,
  Vertebrata: 7,
  Mammalia: 7,
  Aves: 7,
  Mollusca: 8,
  Annelida: 8,
  Cnidaria: 8,
  Echinodermata: 8,
  SAR: 9,
  Stramenopiles: 9,
  Alveolata: 9,
  Rhizaria: 9,
  Amoebozoa: 9,
  Eukaryota: 10,
};

/**
 * TimeTree 5 deep-life crown age anchors (millions of years ago, Ma) spanning
 * the 3.9-billion-year Tree of Life from LUCA / Cellular Organisms to Present.
 */
const DEEP_LIFE_AGES_MA: Record<string, number> = {
  'cellular organisms': 3900,
  Bacteria: 3800,
  Archaea: 3500,
  Eukaryota: 1850,
  Opisthokonta: 1105,
  Holozoa: 950,
  Metazoa: 780,
  Eumetazoa: 720,
  Bilateria: 635,
  Protostomia: 610,
  Deuterostomia: 580,
  Ecdysozoa: 590,
  Arthropoda: 550,
  Pancrustacea: 520,
  Hexapoda: 470,
  Insecta: 412,
  Holometabola: 345,
  Coleoptera: 300,
  Hymenoptera: 280,
  Diptera: 250,
  Lepidoptera: 230,
  Mollusca: 540,
  Chordata: 540,
  Vertebrata: 535,
  Gnathostomata: 465,
  Tetrapoda: 352,
  Amniota: 319,
  Mammalia: 180,
  Aves: 110,
  Squamata: 205,
  Fungi: 1000,
  Dikarya: 660,
  Ascomycota: 560,
  Basidiomycota: 530,
  Agaricomycetes: 300,
  Archaeplastida: 1600,
  Chloroplastida: 1150,
  Viridiplantae: 1100,
  Streptophyta: 950,
  Embryophyta: 470,
  Tracheophyta: 425,
  Spermatophyta: 315,
  Magnoliopsida: 140,
  Mesangiospermae: 135,
  SAR: 1550,
  Stramenopiles: 1200,
  Alveolata: 1250,
  Amoebozoa: 1450,
};

function pickColor(name: string, parentColorIdx: number): number {
  if (name && name in CLADE_COLORS) return CLADE_COLORS[name];
  return parentColorIdx;
}

function estimateAgeMa(name: string, numTips: number, parentAgeMa: number): number {
  if (numTips <= 1) return 0;
  if (name && name in DEEP_LIFE_AGES_MA) {
    return Math.min(parentAgeMa * 0.98, DEEP_LIFE_AGES_MA[name]);
  }
  return Math.max(0.5, Number((parentAgeMa * 0.84).toFixed(1)));
}

function formatName(taxon?: ArgusonTaxon | null): string {
  if (!taxon) return '';
  return (taxon.name || taxon.unique_name || '').trim();
}

function formatRank(taxon?: ArgusonTaxon | null): string {
  const r = taxon?.rank?.trim() ?? '';
  return r === 'no rank' ? '' : r;
}

async function postJson<T>(endpoint: string, body: unknown, signal?: AbortSignal): Promise<T> {
  const res = await fetch(`${API_BASE}/${endpoint}`, {
    method: 'POST',
    headers: { 'Content-Type': 'application/json' },
    body: JSON.stringify(body),
    signal,
  });
  if (!res.ok) {
    throw new Error(`Open Tree API ${endpoint} failed (HTTP ${res.status})`);
  }
  return (await res.json()) as T;
}

/**
 * Live streaming client for the Open Tree of Life v3 API (~2.38 million species).
 * Dynamically fetches subtrees on demand as you zoom, click, search, or crawl as an ant,
 * while auto-balancing huge polytomies into smooth 2-6 branch botanical forks.
 */
export class OpenTreeStreamingClient {
  public synthId = 'opentree';
  private readonly inFlight = new Map<number, Promise<boolean>>();
  private activeRequests = 0;

  constructor(private readonly onActivityChange?: (busy: boolean) => void) {}

  private beginReq(): void {
    this.activeRequests++;
    if (this.activeRequests === 1) this.onActivityChange?.(true);
  }

  private endReq(): void {
    this.activeRequests = Math.max(0, this.activeRequests - 1);
    if (this.activeRequests === 0) this.onActivityChange?.(false);
  }

  /**
   * Fetches the Open Tree of Life synthetic root (~2.38M species) plus its top
   * Eukaryota/Bacteria/Archaea backbone and returns a live-streaming FractalTreeData.
   */
  public async createInitialData(): Promise<FractalTreeData> {
    this.beginReq();
    try {
      const about = await postJson<{
        synth_id: string;
        num_source_studies?: number;
        root: ArgusonNode;
      }>('tree_of_life/about', {});

      this.synthId = about.synth_id || 'opentree';
      const rootNodeId = about.root.node_id || 'ott93302';
      const totalTips = about.root.num_tips ?? 2_385_875;
      const rootName = formatName(about.root.taxon) || 'Cellular Organisms';
      const studiesStr = about.num_source_studies
        ? ` · synthesized from ${about.num_source_studies.toLocaleString()} phylogenetic studies`
        : '';

      const raw: RawFractalDataset = {
        title: 'All Life on Earth (Open Tree of Life)',
        source: `Open Tree of Life ${this.synthId} Live API${studiesStr}`,
        isStreaming: true,
        unitLabel: 'species',
        distanceUnit: 'ma',
        hasRealDates: false,
        speciesCount: totalTips,
        nodeCount: 1,
        palette: OPEN_TREE_PALETTE,
        names: [rootName],
        ranks: ['domain'],
        parents: [-1],
        leafCounts: [totalTips],
        colors: [0],
        ageMa: [3900],
        branchMa: [0],
        glosses: [
          `Open Tree of Life (${this.synthId}): ${totalTips.toLocaleString()} living species streamed live on demand`,
        ],
        ottNodeIds: [rootNodeId],
        loadedFlags: [false],
      };

      const data = new FractalTreeData(raw);

      // Fetch the first 3 levels from Cellular Organisms (Eukaryota, Bacteria, Archaea + their top limbs)
      await this.expandNode(data, 0, 3);

      // Pre-expand top limbs across ALL domains (Eukaryota, Bacteria, Archaea) in parallel
      // so the lower & side domains bloom evenly alongside Eukaryota at 1x!
      const domainRootIds = [
        data.getLocalIdByOtt('ott304358'), // Eukaryota
        data.getLocalIdByOtt('ott844192'), // Bacteria
        data.getLocalIdByOtt('ott996421'), // Archaea
      ].filter((id): id is number => id !== null);

      const preExpandTargets: number[] = [];
      for (const domId of domainRootIds) {
        if (data.needsStreaming(domId)) {
          preExpandTargets.push(domId);
        } else {
          for (const cid of data.getChildren(domId).slice(0, 2)) {
            if (data.needsStreaming(cid)) preExpandTargets.push(cid);
          }
        }
      }
      if (preExpandTargets.length > 0) {
        await Promise.allSettled(
          preExpandTargets.map((cid) => this.expandNode(data, cid, 3)),
        );
      }

      return data;
    } finally {
      this.endReq();
    }
  }

  /**
   * Streams children for `localId` from Open Tree of Life v3 API (deduplicated).
   * Returns `true` if new children were appended to `data`.
   */
  public expandNode(
    data: FractalTreeData,
    localId: number,
    heightLimit = 3,
  ): Promise<boolean> {
    if (!data.needsStreaming(localId)) return Promise.resolve(false);
    const existing = this.inFlight.get(localId);
    if (existing) return existing;

    const ottId = data.getOttNodeId(localId);
    if (!ottId) {
      data.markNodeLoaded(localId);
      return Promise.resolve(false);
    }

    const promise = (async () => {
      this.beginReq();
      try {
        const resp = await postJson<{ arguson: ArgusonNode }>('tree_of_life/subtree', {
          node_id: ottId,
          format: 'arguson',
          height_limit: heightLimit,
        });
        const arg = resp.arguson;
        const added = this.ingestArgusonChildren(data, localId, arg);
        data.markNodeLoaded(localId);
        return added > 0;
      } catch (err) {
        console.warn(`OpenTree expandNode(${ottId}) failed:`, err);
        return false;
      } finally {
        this.inFlight.delete(localId);
        this.endReq();
      }
    })();

    this.inFlight.set(localId, promise);
    return promise;
  }

  /**
   * Inserts `arg.children` under `parentLocalId`, automatically balancing huge
   * polytomies (>6 children) into clean nested virtual groups sorted by richness.
   */
  private ingestArgusonChildren(
    data: FractalTreeData,
    parentLocalId: number,
    arg: ArgusonNode,
  ): number {
    const rawKids = (arg.children ?? []).filter((c) => Boolean(c.node_id));
    if (rawKids.length === 0) return 0;

    // Sort richest clades first so major kingdoms/phyla always get prime limbs
    const sorted = [...rawKids].sort((a, b) => (b.num_tips ?? 1) - (a.num_tips ?? 1));
    let addedCount = 0;

    const addOne = (parId: number, item: ArgusonNode): number => {
      const existing = data.getLocalIdByOtt(item.node_id);
      if (existing !== null) {
        // Already stitched (e.g. from search); ingest its children too if present
        if (item.children && item.children.length > 0 && !data.isNodeLoaded(existing)) {
          addedCount += this.ingestArgusonChildren(data, existing, item);
          data.markNodeLoaded(existing);
        }
        return existing;
      }

      const name = formatName(item.taxon);
      const rank = formatRank(item.taxon);
      const tips = Math.max(1, item.num_tips ?? 1);
      const parColor = data.colors[parId];
      const colorIdx = pickColor(name, parColor);
      const parAge = data.getAgeMa(parId) ?? 100;
      const ageMa = estimateAgeMa(name, tips, parAge);
      const branchMa = Math.max(0.2, Number((parAge - ageMa).toFixed(1)));
      const hasInlineChildren = Boolean(item.children && item.children.length > 0);
      const isTerminal = tips <= 1 && !hasInlineChildren;

      const glossParts: string[] = [];
      if (rank) glossParts.push(rank);
      glossParts.push(tips > 1 ? `${tips.toLocaleString()} species in Open Tree` : 'Species in Open Tree of Life');
      if (item.taxon?.ott_id) glossParts.push(`OTT ${item.taxon.ott_id}`);

      const newId = data.addStreamingNode({
        parentId: parId,
        name,
        rank: rank || (isTerminal ? 'species' : 'clade'),
        leafCount: tips,
        colorIdx,
        ageMa,
        branchMa,
        gloss: glossParts.join(' · '),
        ottNodeId: item.node_id,
        loaded: isTerminal || hasInlineChildren,
      });
      addedCount++;

      if (hasInlineChildren) {
        addedCount += this.ingestArgusonChildren(data, newId, item);
      }
      return newId;
    };

    const MAX_DIRECT = 5;
    if (sorted.length <= MAX_DIRECT) {
      for (const ch of sorted) addOne(parentLocalId, ch);
      return addedCount;
    }

    // Balance large polytomies cleanly so NO joint ever exceeds MAX_DIRECT (5) direct limbs!
    // Previously `4 direct + up to 6 buckets = 10` crowded branches onto one joint (e.g. Isopoda).
    const direct = sorted.slice(0, 2);
    const rest = sorted.slice(2);
    for (const ch of direct) addOne(parentLocalId, ch);

    const subdivide = (parId: number, items: ArgusonNode[], maxHere: number): void => {
      if (items.length <= maxHere) {
        for (const it of items) addOne(parId, it);
        return;
      }
      const k = Math.min(maxHere, Math.max(2, Math.ceil(Math.sqrt(items.length))));
      const buckets: ArgusonNode[][] = Array.from({ length: k }, () => []);
      const loads = new Array<number>(k).fill(0);
      for (const it of items) {
        let best = 0;
        for (let i = 1; i < k; i++) {
          if (loads[i] < loads[best]) best = i;
        }
        buckets[best].push(it);
        loads[best] += Math.max(1, it.num_tips ?? 1);
      }

      const parAge = data.getAgeMa(parId) ?? 50;
      const parColor = data.colors[parId];

      for (const b of buckets) {
        if (b.length === 0) continue;
        if (b.length === 1) {
          addOne(parId, b[0]);
          continue;
        }
        const sumTips = b.reduce((acc, x) => acc + Math.max(1, x.num_tips ?? 1), 0);
        const topName = formatName(b[0].taxon);
        const grpColor = pickColor(topName, parColor);
        const grpAge = Math.max(0.5, Number((parAge * 0.92).toFixed(1)));
        const grpId = data.addStreamingNode({
          parentId: parId,
          name: '',
          rank: 'group',
          leafCount: sumTips,
          colorIdx: grpColor,
          ageMa: grpAge,
          branchMa: Math.max(0.2, Number((parAge - grpAge).toFixed(1))),
          gloss: `Balanced subgroup (${sumTips.toLocaleString()} species across ${b.length} branches)`,
          ottNodeId: '',
          loaded: true,
        });
        addedCount++;
        subdivide(grpId, b, 4);
      }
    };

    subdivide(parentLocalId, rest, MAX_DIRECT - direct.length);
    return addedCount;
  }

  /**
   * Live taxonomic autocomplete across all ~2.38 million species in the Open Tree of Life.
   */
  public async autocomplete(
    query: string,
    signal?: AbortSignal,
  ): Promise<OpenTreeSearchMatch[]> {
    const q = query.trim();
    if (q.length < 2) return [];
    const results = await postJson<
      Array<{ ott_id: number; unique_name: string; is_higher?: boolean; is_suppressed?: boolean }>
    >('tnrs/autocomplete_name', { name: q, include_suppressed: false }, signal);

    return results
      .filter((r) => !r.is_suppressed && r.ott_id && r.unique_name)
      .slice(0, 15)
      .map((r) => ({
        ottId: r.ott_id,
        name: r.unique_name,
        isHigher: Boolean(r.is_higher),
      }));
  }

  /**
   * Resolves a scientific name via TNRS `match_names` and stitches its full
   * Open Tree lineage from `cellular organisms` down to the species leaf.
   * Used by Species Hunt on the 2.38M-species live Open Tree of Life!
   */
  public async resolveNameAndStitch(
    data: FractalTreeData,
    scientificName: string,
  ): Promise<number | null> {
    const existing = data.findExactByName(scientificName);
    if (existing !== null) return existing;

    this.beginReq();
    try {
      const resp = await postJson<{
        results?: Array<{
          matches?: Array<{ taxon?: { ott_id?: number; unique_name?: string } }>;
        }>;
      }>('tnrs/match_names', { names: [scientificName], do_approximate_matching: false });

      const ottId = resp.results?.[0]?.matches?.[0]?.taxon?.ott_id;
      if (!ottId) return null;
      return await this.resolveAndStitchTaxon(data, ottId);
    } catch (err) {
      console.warn(`OpenTree resolveNameAndStitch(${scientificName}) failed:`, err);
      return null;
    } finally {
      this.endReq();
    }
  }

  /**
   * Resolves ANY species or clade by `ottId` via `tree_of_life/node_info`,
   * stitches its full ancestor path from `ott93302` (Cellular Organisms) down
   * into `data`, and returns its local node ID ready for 3D Dive, 2D Reveal, or MRCA!
   */
  public async resolveAndStitchTaxon(
    data: FractalTreeData,
    ottId: number,
  ): Promise<number | null> {
    this.beginReq();
    try {
      const info = await postJson<NodeInfoResponse>('tree_of_life/node_info', {
        ott_id: ottId,
        include_lineage: true,
      });
      if (!info.node_id) return null;

      // Lineage is returned nearest-parent -> root; reverse to walk root -> target
      const chain: ArgusonNode[] = [...(info.lineage ?? [])].reverse();
      chain.push({
        node_id: info.node_id,
        num_tips: info.num_tips ?? 1,
        taxon: info.taxon,
      });

      let curLocalId = 0;
      for (const step of chain) {
        const existing = data.getLocalIdByOtt(step.node_id);
        if (existing !== null) {
          curLocalId = existing;
          continue;
        }

        const name = formatName(step.taxon);
        const rank = formatRank(step.taxon);
        const tips = Math.max(1, step.num_tips ?? 1);
        const parColor = data.colors[curLocalId];
        const colorIdx = pickColor(name, parColor);
        const parAge = data.getAgeMa(curLocalId) ?? 100;
        const ageMa = estimateAgeMa(name, tips, parAge);
        const branchMa = Math.max(0.2, Number((parAge - ageMa).toFixed(1)));
        const isTargetLeaf = step.node_id === info.node_id && tips <= 1;

        const glossParts: string[] = [];
        if (rank) glossParts.push(rank);
        glossParts.push(
          tips > 1 ? `${tips.toLocaleString()} species in Open Tree` : 'Species in Open Tree of Life',
        );
        if (step.taxon?.ott_id) glossParts.push(`OTT ${step.taxon.ott_id}`);

        curLocalId = data.addStreamingNode({
          parentId: curLocalId,
          name,
          rank: rank || (isTargetLeaf ? 'species' : 'clade'),
          leafCount: tips,
          colorIdx,
          ageMa,
          branchMa,
          gloss: glossParts.join(' · '),
          ottNodeId: step.node_id,
          loaded: isTargetLeaf,
        });
      }

      // Also stream the target's direct parent's siblings (1 level) so its neighborhood looks lush!
      const parentId = data.parents[curLocalId];
      if (parentId >= 0 && data.needsStreaming(parentId)) {
        await this.expandNode(data, parentId, 1);
      }

      return curLocalId;
    } catch (err) {
      console.warn(`OpenTree resolveAndStitchTaxon(${ottId}) failed:`, err);
      return null;
    } finally {
      this.endReq();
    }
  }
}
