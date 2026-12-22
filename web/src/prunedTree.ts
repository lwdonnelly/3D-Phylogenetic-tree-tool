import { FractalTreeData, RawFractalDataset } from './fractalData';

export interface PrunedTreePreset {
  label: string;
  names: string[];
}

export const PRUNED_PRESETS_BIO: PrunedTreePreset[] = [
  {
    label: 'Humans, Pets & Dinosaurs',
    names: [
      'Homo sapiens',
      'Pan troglodytes',
      'Canis lupus',
      'Felis catus',
      'Equus caballus',
      'Orcinus orca',
      'Gallus gallus',
      'Alligator mississippiensis',
      'Chelonia mydas',
      'Ambystoma mexicanum',
      'Carcharodon carcharias',
      'Danio rerio',
    ],
  },
  {
    label: 'Ocean Giants',
    names: [
      'Balaenoptera musculus',
      'Orcinus orca',
      'Tursiops truncatus',
      'Manta birostris',
      'Carcharodon carcharias',
      'Rhincodon typus',
      'Dermochelys coriacea',
      'Aptenodytes forsteri',
      'Latimeria chalumnae',
      'Thunnus thynnus',
    ],
  },
  {
    label: 'Apex Predators',
    names: [
      'Panthera leo',
      'Panthera tigris',
      'Canis lupus',
      'Ursus maritimus',
      'Orcinus orca',
      'Aquila chrysaetos',
      'Falco peregrinus',
      'Crocodylus niloticus',
      'Varanus komodoensis',
      'Ophiophagus hannah',
      'Carcharodon carcharias',
    ],
  },
];

export const PRUNED_PRESETS_ETYM: PrunedTreePreset[] = [
  {
    label: 'Surprise Cognates & Global Loans',
    names: [
      'water',
      'whiskey',
      'hydra',
      'star',
      'disaster',
      'heart',
      'courage',
      'coffee',
      'algebra',
      'chocolate',
      'tomato',
      'kangaroo',
      'tsunami',
    ],
  },
];

/**
 * Prunes any `FractalTreeData` down to the exact minimal induced phylogenetic tree
 * connecting `selectedIds` (2..30+ species, clades, or words).
 *
 * Unbranched degree-1 intermediate chains are collapsed while summing `branchMa`
 * so real divergence ages (`ageMa`), branch lengths, and cousinship calculations
 * stay 100% accurate!
 */
export function buildPrunedFractalDataset(
  source: FractalTreeData,
  selectedIds: number[],
  customTitle?: string,
): FractalTreeData | null {
  const uniqueSelected = Array.from(new Set(selectedIds)).filter(
    (id) => id >= 0 && id < source.nodeCount,
  );
  if (uniqueSelected.length < 2) return null;

  // 1. Remove any selected node that is strictly an ancestor of another selected node?
  //    Actually, keep it marked as an explicit kept node so it stays visible in the tree!
  const explicitSet = new Set<number>(uniqueSelected);

  // 2. Find common MRCA of all selected nodes to serve as the induced tree's root
  let prunedRoot = uniqueSelected[0];
  for (let i = 1; i < uniqueSelected.length; i++) {
    prunedRoot = source.findMrca(prunedRoot, uniqueSelected[i]).mrca;
  }

  // 3. Collect all edges from prunedRoot down to every selected node
  const keptChildren = new Map<number, Set<number>>();
  const ensureSet = (id: number) => {
    let s = keptChildren.get(id);
    if (!s) {
      s = new Set<number>();
      keptChildren.set(id, s);
    }
    return s;
  };
  ensureSet(prunedRoot);

  for (const id of uniqueSelected) {
    let cur = id;
    ensureSet(cur);
    while (cur !== prunedRoot && cur >= 0) {
      const p = source.parents[cur];
      if (p < 0) break;
      ensureSet(p).add(cur);
      cur = p;
    }
  }

  // 4. Recursively collapse degree-1 intermediate nodes (unless explicitly chosen or root)
  //    while accumulating exact `branchMa` across collapsed edges!
  interface PrunedNode {
    origId: number;
    branchMa: number;
    children: PrunedNode[];
    leafCount: number;
  }

  const buildNode = (origId: number, accumBranchMa: number): PrunedNode => {
    const chIds = Array.from(keptChildren.get(origId) ?? []);
    // Collapse unbranched pass-through node (not root, not explicitly selected, exactly 1 child)
    if (origId !== prunedRoot && !explicitSet.has(origId) && chIds.length === 1) {
      const nextId = chIds[0];
      const nextMa = source.getBranchMa(nextId) ?? 0;
      return buildNode(nextId, accumBranchMa + nextMa);
    }

    const children: PrunedNode[] = [];
    for (const cid of chIds) {
      const cMa = source.getBranchMa(cid) ?? 0;
      children.push(buildNode(cid, cMa));
    }
    children.sort((a, b) => b.leafCount - a.leafCount);
    const leafCount =
      children.length === 0 ? 1 : children.reduce((acc, c) => acc + c.leafCount, 0);
    return {
      origId,
      branchMa: accumBranchMa,
      children,
      leafCount,
    };
  };

  const rootNode = buildNode(prunedRoot, 0);

  // 5. Flatten into dense RawFractalDataset arrays
  const names: string[] = [];
  const ranks: string[] = [];
  const parents: number[] = [];
  const leafCounts: number[] = [];
  const colors: number[] = [];
  const ageMa: number[] = [];
  const branchMa: number[] = [];
  const glosses: string[] = [];
  const commonNames: string[] = [];
  const confidences: number[] = [];

  const hasAge = source.ageMa !== null;
  const hasBranch = source.branchMa !== null;
  const hasGloss = source.glosses !== null;
  const hasCommon = source.commonNames !== null;
  const hasConf = source.confidences !== null;

  const walk = (n: PrunedNode, parentIdx: number): void => {
    const idx = names.length;
    const rawName = source.names[n.origId] || source.getDisplayName(n.origId);
    names.push(rawName);
    ranks.push(n.children.length === 0 ? (source.ranks[n.origId] || source.unitSingular) : (source.ranks[n.origId] || 'clade'));
    parents.push(parentIdx);
    leafCounts.push(n.leafCount);
    colors.push(source.colors[n.origId] ?? 0);

    if (hasAge) {
      ageMa.push(source.getAgeMa(n.origId) ?? 0);
    }
    if (hasBranch) {
      branchMa.push(parentIdx === -1 ? 0 : Number(n.branchMa.toFixed(3)));
    }
    if (hasGloss) {
      glosses.push(source.getGloss(n.origId) ?? '');
    }
    if (hasCommon) {
      commonNames.push(source.commonNames?.[n.origId] ?? '');
    }
    if (hasConf) {
      confidences.push(source.getConfidence(n.origId) ?? -1);
    }

    for (const ch of n.children) {
      walk(ch, idx);
    }
  };

  walk(rootNode, -1);

  const raw: RawFractalDataset = {
    title: customTitle || `Custom Pruned Tree (${rootNode.leafCount} ${source.unitLabel})`,
    source: `Pruned from ${source.title}`,
    unitLabel: source.unitLabel,
    distanceUnit: source.distanceUnit,
    hasRealDates: source.hasRealDates,
    speciesCount: rootNode.leafCount,
    nodeCount: names.length,
    palette: [...source.palette],
    names,
    ranks,
    parents,
    leafCounts,
    colors,
    ...(hasAge ? { ageMa } : {}),
    ...(hasBranch ? { branchMa } : {}),
    ...(hasGloss ? { glosses } : {}),
    ...(hasCommon ? { commonNames } : {}),
    ...(hasConf ? { confidences } : {}),
  };

  return new FractalTreeData(raw);
}
