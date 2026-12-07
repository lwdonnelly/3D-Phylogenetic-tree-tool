export interface Clade {
  id: number;
  name: string;
  branchLength: number | null;
  confidence: number | null;
  children: Clade[];
  parent: Clade | null;
  /** Number of terminal leaves under this clade (1 for a leaf). */
  leafCount: number;
  /** Depth from root (0 for root). */
  depthFromRoot: number;
  /** Assigned major taxonomic group color (CSS hex string). */
  groupColor: string;
}

const CLADE_PALETTE = [
  '#4ade80', // emerald
  '#38bdf8', // sky
  '#fbbf24', // amber
  '#f472b6', // pink
  '#a78bfa', // violet
  '#fb923c', // orange
  '#2dd4bf', // teal
  '#a3e635', // lime
  '#f87171', // coral
  '#60a5fa', // blue
];

function getDirectChildText(el: Element, localName: string): string | null {
  for (const child of el.children) {
    if (child.localName === localName) {
      return child.textContent?.trim() ?? null;
    }
  }
  return null;
}

function getDirectChildElements(el: Element, localName: string): Element[] {
  const result: Element[] = [];
  for (const child of el.children) {
    if (child.localName === localName) {
      result.push(child);
    }
  }
  return result;
}

function finalizeTree(root: Clade): Clade {
  ladderize(root);
  computeMetrics(root, 0);
  assignGroupColors(root);
  return root;
}

function computeMetrics(clade: Clade, depthFromRoot: number): number {
  clade.depthFromRoot = depthFromRoot;
  if (clade.children.length === 0) {
    clade.leafCount = 1;
    return 1;
  }
  let sum = 0;
  for (const child of clade.children) {
    sum += computeMetrics(child, depthFromRoot + 1);
  }
  clade.leafCount = sum;
  return sum;
}

/**
 * Assigns distinct visual colors to major sub-clades so foliage and
 * Clade Color mode highlight major evolutionary groups clearly.
 */
function assignGroupColors(root: Clade): void {
  const totalLeaves = Math.max(1, root.leafCount);
  const groupRoots: Clade[] = [];

  // Walk down single-child chains and split until we have ~4–10 meaningful major groups
  function collectMajorGroups(node: Clade, level: number): void {
    if (node.children.length === 0) {
      groupRoots.push(node);
      return;
    }
    if (level >= 3 || (node !== root && node.leafCount <= totalLeaves * 0.28 && groupRoots.length >= 2)) {
      groupRoots.push(node);
      return;
    }
    if (node.children.length === 1) {
      collectMajorGroups(node.children[0], level);
      return;
    }
    for (const child of node.children) {
      if (child.leafCount > totalLeaves * 0.35 && level < 4) {
        collectMajorGroups(child, level + 1);
      } else {
        groupRoots.push(child);
      }
    }
  }

  collectMajorGroups(root, 0);

  function paintSubtree(node: Clade, color: string): void {
    node.groupColor = color;
    for (const child of node.children) {
      paintSubtree(child, color);
    }
  }

  root.groupColor = '#86efac';
  paintSubtree(root, '#86efac');

  groupRoots.forEach((gr, idx) => {
    const color = CLADE_PALETTE[idx % CLADE_PALETTE.length];
    paintSubtree(gr, color);
  });
}

export function parsePhyloXml(xmlText: string): Clade {
  const parser = new DOMParser();
  const doc = parser.parseFromString(xmlText, 'application/xml');

  const parseError = doc.querySelector('parsererror');
  if (parseError) {
    throw new Error(`Invalid PhyloXML: ${parseError.textContent?.trim() ?? 'parse error'}`);
  }

  const phylogeny =
    doc.getElementsByTagNameNS('*', 'phylogeny')[0] ??
    doc.getElementsByTagName('phylogeny')[0];
  if (!phylogeny) {
    throw new Error('No <phylogeny> element found in XML file.');
  }

  const rootCladeEl = getDirectChildElements(phylogeny, 'clade')[0];
  if (!rootCladeEl) {
    throw new Error('No root <clade> element found inside <phylogeny>.');
  }

  let nextId = 1;

  function buildClade(el: Element, parent: Clade | null): Clade {
    const name = getDirectChildText(el, 'name') ?? '';
    const rawBranchLength = getDirectChildText(el, 'branch_length');
    const rawConfidence = getDirectChildText(el, 'confidence');

    const branchLength = rawBranchLength !== null ? Number.parseFloat(rawBranchLength) : null;
    const confidence = rawConfidence !== null ? Number.parseFloat(rawConfidence) : null;

    const clade: Clade = {
      id: nextId++,
      name,
      branchLength: branchLength !== null && Number.isFinite(branchLength) ? branchLength : null,
      confidence: confidence !== null && Number.isFinite(confidence) ? confidence : null,
      children: [],
      parent,
      leafCount: 1,
      depthFromRoot: 0,
      groupColor: '#4ade80',
    };

    for (const childEl of getDirectChildElements(el, 'clade')) {
      clade.children.push(buildClade(childEl, clade));
    }

    return clade;
  }

  return finalizeTree(buildClade(rootCladeEl, null));
}

/**
 * Recursive-descent Newick (.nwk / .tre) parser supporting quoted labels,
 * underscores-as-spaces, branch lengths (:0.123), numeric bootstrap confidences
 * on internal nodes, and square-bracket comments ([...]).
 */
export function parseNewick(rawText: string): Clade {
  // Strip square-bracket comments [...]
  const text = rawText.replace(/\[[^\]]*\]/g, '').trim();
  if (!text) {
    throw new Error('Empty Newick tree file.');
  }

  let idx = 0;
  let nextId = 1;

  function skipWs(): void {
    while (idx < text.length && /\s/.test(text[idx])) idx++;
  }

  function readLabel(): string {
    skipWs();
    if (idx >= text.length) return '';

    const quote = text[idx];
    if (quote === "'" || quote === '"') {
      idx++;
      let out = '';
      while (idx < text.length) {
        if (text[idx] === quote) {
          if (text[idx + 1] === quote) {
            out += quote;
            idx += 2;
          } else {
            idx++;
            break;
          }
        } else {
          out += text[idx++];
        }
      }
      return out.trim();
    }

    const start = idx;
    while (idx < text.length && !/[,():;]/.test(text[idx])) {
      idx++;
    }
    return text.slice(start, idx).trim().replace(/_/g, ' ');
  }

  function readLength(): number | null {
    skipWs();
    if (text[idx] !== ':') return null;
    idx++;
    skipWs();
    const start = idx;
    while (idx < text.length && !/[,():;\s]/.test(text[idx])) {
      idx++;
    }
    const val = Number.parseFloat(text.slice(start, idx));
    return Number.isFinite(val) ? val : null;
  }

  function parseSubtree(parent: Clade | null): Clade {
    skipWs();
    const clade: Clade = {
      id: nextId++,
      name: '',
      branchLength: null,
      confidence: null,
      children: [],
      parent,
      leafCount: 1,
      depthFromRoot: 0,
      groupColor: '#4ade80',
    };

    if (text[idx] === '(') {
      idx++;
      while (true) {
        clade.children.push(parseSubtree(clade));
        skipWs();
        if (text[idx] === ',') {
          idx++;
        } else if (text[idx] === ')') {
          idx++;
          break;
        } else {
          throw new Error(`Unexpected character '${text[idx] ?? 'EOF'}' at position ${idx} in Newick string.`);
        }
      }
    }

    const label = readLabel();
    if (label) {
      // Pure numeric internal labels in Newick commonly represent bootstrap support (0..100 or 0..1)
      if (clade.children.length > 0 && /^\d+(\.\d+)?$/.test(label)) {
        const num = Number.parseFloat(label);
        clade.confidence = num <= 1 ? Math.round(num * 100) : num;
      } else {
        clade.name = label;
      }
    }

    clade.branchLength = readLength();
    return clade;
  }

  const root = parseSubtree(null);
  skipWs();
  if (text[idx] === ';') idx++;
  skipWs();
  if (idx < text.length) {
    throw new Error(`Unexpected trailing Newick content near position ${idx}: "${text.slice(idx, idx + 24)}"`);
  }
  if (root.children.length === 0 && !root.name) {
    throw new Error('Could not parse any clades from Newick input.');
  }

  return finalizeTree(root);
}

/**
 * Auto-detects PhyloXML vs Newick format by content and/or filename.
 */
export function parseTreeText(content: string, filename = ''): Clade {
  const trimmed = content.trim();
  const lower = filename.toLowerCase();
  if (
    trimmed.startsWith('<') ||
    lower.endsWith('.xml') ||
    lower.endsWith('.phyloxml')
  ) {
    return parsePhyloXml(trimmed);
  }
  return parseNewick(trimmed);
}

export function ladderize(clade: Clade): number {
  if (clade.children.length === 0) {
    return 1;
  }
  const counts = new Map<Clade, number>();
  let total = 0;
  for (const child of clade.children) {
    const c = ladderize(child);
    counts.set(child, c);
    total += c;
  }
  clade.children.sort((a, b) => (counts.get(a) ?? 0) - (counts.get(b) ?? 0));
  return total;
}

export function getMaxDepth(clade: Clade): number {
  if (clade.children.length === 0) {
    return 0;
  }
  let maxChild = 0;
  for (const child of clade.children) {
    const d = getMaxDepth(child) + 1;
    if (d > maxChild) maxChild = d;
  }
  return maxChild;
}

export function countLeaves(clade: Clade): number {
  return clade.leafCount;
}

export function getAncestors(clade: Clade): Clade[] {
  const chain: Clade[] = [];
  let cur: Clade | null = clade;
  while (cur) {
    chain.push(cur);
    cur = cur.parent;
  }
  return chain.reverse();
}

export function getDescendants(clade: Clade): Clade[] {
  const result: Clade[] = [];
  function walk(node: Clade): void {
    result.push(node);
    for (const child of node.children) {
      walk(child);
    }
  }
  walk(clade);
  return result;
}

export function getLineage(clade: Clade): string[] {
  return getAncestors(clade)
    .map((c) => c.name)
    .filter((name) => name.length > 0);
}

export function collectClades(root: Clade): Clade[] {
  return getDescendants(root);
}

export function hasBranchLengths(root: Clade): boolean {
  for (const c of collectClades(root)) {
    if (c.branchLength !== null && c.branchLength > 0) return true;
  }
  return false;
}

export function hasConfidences(root: Clade): boolean {
  for (const c of collectClades(root)) {
    if (c.confidence !== null) return true;
  }
  return false;
}

export interface MrcaResult {
  mrca: Clade;
  /** Clades from root to MRCA (inclusive). */
  sharedPath: Clade[];
  /** Clades strictly below MRCA down to A (inclusive). */
  pathToA: Clade[];
  /** Clades strictly below MRCA down to B (inclusive). */
  pathToB: Clade[];
  /** Evolutionary branch distance if both paths have branch lengths. */
  branchDistance: number | null;
}

export function findMrca(a: Clade, b: Clade): MrcaResult {
  const ancA = getAncestors(a);
  const ancB = getAncestors(b);

  let commonIdx = 0;
  while (
    commonIdx < ancA.length &&
    commonIdx < ancB.length &&
    ancA[commonIdx].id === ancB[commonIdx].id
  ) {
    commonIdx++;
  }
  const mrcaIdx = Math.max(0, commonIdx - 1);
  const mrca = ancA[mrcaIdx];
  const sharedPath = ancA.slice(0, mrcaIdx + 1);
  const pathToA = ancA.slice(mrcaIdx + 1);
  const pathToB = ancB.slice(mrcaIdx + 1);

  const legClades = [...pathToA, ...pathToB];
  const allHaveLengths = legClades.length > 0 && legClades.every((c) => c.branchLength !== null);
  const branchDistance = allHaveLengths
    ? legClades.reduce((acc, c) => acc + (c.branchLength ?? 0), 0)
    : null;

  return { mrca, sharedPath, pathToA, pathToB, branchDistance };
}
