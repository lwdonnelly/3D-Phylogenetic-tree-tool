export interface Clade {
  id: number;
  name: string;
  branchLength: number | null;
  confidence: number | null;
  /** Optional metadata note (e.g., IQ-TREE UFBoot / gCF / sCF breakdown). */
  gloss?: string;
  /** True when `confidence` came from gene concordance factors (gCF) rather than plain bootstrap. */
  hasConcordance?: boolean;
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
 * Parses IQ-TREE / RAxML / MrBayes / BEAST internal node support labels and bracket annotations:
 * - `100/42.5/51.2` (UFBoot/gCF/sCF) -> confidence = 43 (gCF!), hasConcordance = true
 * - `100/98/42.5/51.2` (SH-aLRT/UFBoot/gCF/sCF) -> confidence = 43 (gCF!), hasConcordance = true
 * - `95/42.5` (Support/gCF or SH-aLRT/UFBoot) -> parses both cleanly
 * - `95` or `0.95` -> confidence = 95
 */
function parseSupportLabel(label: string): {
  confidence: number;
  gloss?: string;
  hasConcordance?: boolean;
} | null {
  const clean = label.trim();
  if (!clean) return null;

  // Slash-separated support vector (e.g., IQ-TREE `100/42.5/51.2` or `100/99/42.5/51.2`)
  if (/^\d+(?:\.\d+)?(?:\/\d+(?:\.\d+)?){1,3}$/.test(clean)) {
    const nums = clean.split('/').map((s) => Number.parseFloat(s));
    const norm = (v: number) => Math.round(Math.max(0, Math.min(100, v <= 1 ? v * 100 : v)));
    if (nums.length === 4) {
      // SH-aLRT / UFBoot / gCF / sCF
      const [sh, boot, gcf, scf] = nums;
      return {
        confidence: norm(gcf),
        gloss: `IQ-TREE: gCF ${gcf.toFixed(1)}% · sCF ${scf.toFixed(1)}% · UFBoot ${boot.toFixed(0)}% · SH-aLRT ${sh.toFixed(0)}%`,
        hasConcordance: true,
      };
    }
    if (nums.length === 3) {
      // UFBoot / gCF / sCF (standard IQ-TREE .cf.tree format!)
      const [boot, gcf, scf] = nums;
      return {
        confidence: norm(gcf),
        gloss: `IQ-TREE: gCF ${gcf.toFixed(1)}% · sCF ${scf.toFixed(1)}% · UFBoot ${boot.toFixed(0)}%`,
        hasConcordance: true,
      };
    }
    if (nums.length === 2) {
      const [a, b] = nums;
      return {
        confidence: norm(b),
        gloss: `Support: ${a.toFixed(1)} / ${b.toFixed(1)}`,
        hasConcordance: false,
      };
    }
  }

  // Plain numeric bootstrap / posterior probability (0..1 or 0..100)
  if (/^\d+(?:\.\d+)?$/.test(clean)) {
    const num = Number.parseFloat(clean);
    if (!Number.isFinite(num)) return null;
    const pct = num <= 1 ? Math.round(num * 100) : Math.round(Math.min(100, num));
    return { confidence: pct };
  }

  return null;
}

/** Extracts `[&gCF=42.5,sCF=51.2,posterior=0.98]` or `[&&NHX:B=88]` comment annotations. */
function parseBracketCommentMeta(comment: string): {
  confidence: number | null;
  gloss?: string;
  hasConcordance?: boolean;
} {
  const gcfMatch = comment.match(/\bgcf\s*=\s*([0-9.]+)/i);
  const scfMatch = comment.match(/\bscf\s*=\s*([0-9.]+)/i);
  const bootMatch = comment.match(/\b(?:ufboot|bootstrap|boot|support|b)\s*=\s*([0-9.]+)/i);
  const postMatch = comment.match(/\b(?:posterior|prob|pp)\s*=\s*([0-9.]+)/i);

  const norm = (v: number) => Math.round(Math.max(0, Math.min(100, v <= 1 ? v * 100 : v)));
  if (gcfMatch) {
    const gcf = Number.parseFloat(gcfMatch[1]);
    const parts = [`gCF ${gcf.toFixed(1)}%`];
    if (scfMatch) parts.push(`sCF ${Number.parseFloat(scfMatch[1]).toFixed(1)}%`);
    if (bootMatch) parts.push(`Boot ${Number.parseFloat(bootMatch[1]).toFixed(0)}%`);
    return { confidence: norm(gcf), gloss: parts.join(' · '), hasConcordance: true };
  }
  if (postMatch) {
    const p = Number.parseFloat(postMatch[1]);
    return { confidence: norm(p), gloss: `Posterior ${p <= 1 ? (p * 100).toFixed(1) : p.toFixed(1)}%` };
  }
  if (bootMatch) {
    const b = Number.parseFloat(bootMatch[1]);
    return { confidence: norm(b) };
  }
  return { confidence: null };
}

/**
 * Normalizes user-pasted tree URLs (converting GitHub `/blob/` links to raw files and
 * Zenodo file links to `?download=1`) so pasting directly from a browser bar works.
 */
export function normalizeTreeUrl(rawUrl: string): string {
  const trimmed = rawUrl.trim();
  if (!trimmed) return '';
  // GitHub file page -> raw.githubusercontent.com
  const ghBlob = trimmed.match(/^https?:\/\/github\.com\/([^/]+)\/([^/]+)\/blob\/(.+)$/i);
  if (ghBlob) {
    return `https://raw.githubusercontent.com/${ghBlob[1]}/${ghBlob[2]}/${ghBlob[3]}`;
  }
  // GitHub Gist page -> raw gist
  const gist = trimmed.match(/^https?:\/\/gist\.github\.com\/([^/]+)\/([a-f0-9]+)\/?$/i);
  if (gist) {
    return `https://gist.githubusercontent.com/${gist[1]}/${gist[2]}/raw`;
  }
  // Zenodo file URL -> append ?download=1 if needed
  if (/^https?:\/\/zenodo\.org\/records?\/\d+\/files\//i.test(trimmed) && !trimmed.includes('download=')) {
    return trimmed + (trimmed.includes('?') ? '&download=1' : '?download=1');
  }
  return trimmed;
}

/**
 * Recursive-descent Newick (.nwk / .tre / .treefile / .cf.tree) parser supporting quoted labels,
 * underscores-as-spaces, branch lengths (:0.123), IQ-TREE gCF/sCF/UFBoot support vectors,
 * numeric bootstrap confidences, and BEAST/NHX square-bracket metadata comments (`[&...]`).
 */
export function parseNewick(rawText: string, translateMap?: Map<string, string>): Clade {
  const text = rawText.trim();
  if (!text) {
    throw new Error('Empty Newick tree file.');
  }

  let idx = 0;
  let nextId = 1;

  function skipWsAndComments(collectComments?: string[]): void {
    while (idx < text.length) {
      if (/\s/.test(text[idx])) {
        idx++;
      } else if (text[idx] === '[') {
        const start = idx + 1;
        idx++;
        let depth = 1;
        while (idx < text.length && depth > 0) {
          if (text[idx] === '[') depth++;
          else if (text[idx] === ']') depth--;
          idx++;
        }
        if (collectComments) {
          collectComments.push(text.slice(start, Math.max(start, idx - 1)));
        }
      } else {
        break;
      }
    }
  }

  function readLabel(): string {
    skipWsAndComments();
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
      return out.trim().replace(/_/g, ' ');
    }

    const start = idx;
    while (idx < text.length && !/[,():;\[\]]/.test(text[idx])) {
      idx++;
    }
    return text.slice(start, idx).trim().replace(/_/g, ' ');
  }

  function readLength(comments: string[]): number | null {
    skipWsAndComments(comments);
    if (text[idx] !== ':') return null;
    idx++;
    skipWsAndComments(comments);
    const start = idx;
    while (idx < text.length && !/[,():;\[\]\s]/.test(text[idx])) {
      idx++;
    }
    const val = Number.parseFloat(text.slice(start, idx));
    skipWsAndComments(comments);
    return Number.isFinite(val) ? val : null;
  }

  function parseSubtree(parent: Clade | null): Clade {
    skipWsAndComments();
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
        skipWsAndComments();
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

    const comments: string[] = [];
    const rawLabel = readLabel();
    skipWsAndComments(comments);
    clade.branchLength = readLength(comments);

    if (rawLabel) {
      if (clade.children.length === 0 && translateMap) {
        const mapped = translateMap.get(rawLabel) ?? translateMap.get(rawLabel.replace(/ /g, '_'));
        clade.name = mapped ? mapped.replace(/_/g, ' ') : rawLabel;
      } else if (clade.children.length > 0) {
        const sup = parseSupportLabel(rawLabel);
        if (sup) {
          clade.confidence = sup.confidence;
          if (sup.gloss) clade.gloss = sup.gloss;
          if (sup.hasConcordance) clade.hasConcordance = true;
        } else {
          clade.name = rawLabel;
        }
      } else {
        clade.name = rawLabel;
      }
    }

    for (const c of comments) {
      const meta = parseBracketCommentMeta(c);
      if (meta.confidence !== null && (clade.confidence === null || meta.hasConcordance)) {
        clade.confidence = meta.confidence;
        if (meta.gloss) clade.gloss = meta.gloss;
        if (meta.hasConcordance) clade.hasConcordance = true;
      }
    }

    return clade;
  }

  const root = parseSubtree(null);
  skipWsAndComments();
  if (text[idx] === ';') idx++;
  skipWsAndComments();
  if (idx < text.length && text[idx] !== '(') {
    // Tolerate multi-tree files (use the first tree cleanly), but reject malformed trailing tokens
    if (!/\b(?:end|tree)\b/i.test(text.slice(idx, idx + 32))) {
      throw new Error(`Unexpected trailing Newick content near position ${idx}: "${text.slice(idx, idx + 24)}"`);
    }
  }
  if (root.children.length === 0 && !root.name) {
    throw new Error('Could not parse any clades from Newick input.');
  }

  return finalizeTree(root);
}

/**
 * Parses NEXUS (`.nex` / `.nexus` / `.trees`) files commonly published on Dryad/Zenodo/BEAST:
 * extracts optional `TRANSLATE` taxon table and parses the first `TREE ... = (...);` block.
 */
export function parseNexus(rawText: string): Clade {
  const treesBlockMatch = rawText.match(/BEGIN\s+TREES\s*;([\s\S]*?)END\s*;/i);
  const section = treesBlockMatch ? treesBlockMatch[1] : rawText;

  const translateMap = new Map<string, string>();
  const transMatch = section.match(/TRANSLATE\s+([\s\S]*?);/i);
  if (transMatch) {
    const entries = transMatch[1].split(',');
    for (const entry of entries) {
      const cleaned = entry.replace(/\[[^\]]*\]/g, '').trim();
      if (!cleaned) continue;
      const m = cleaned.match(/^([^\s]+)\s+(.+)$/);
      if (m) {
        const key = m[1].trim();
        const val = m[2].trim().replace(/^['"]|['"]$/g, '').replace(/_/g, ' ');
        translateMap.set(key, val);
      }
    }
  }

  const treeMatch = section.match(/\bU?TREE\s+[^=]*=\s*(?:\[[^\]]*\]\s*)*(\([\s\S]*?;)/i);
  if (!treeMatch) {
    throw new Error('No TREE definition found inside NEXUS file.');
  }
  return parseNewick(treeMatch[1], translateMap.size > 0 ? translateMap : undefined);
}

/**
 * Auto-detects PhyloXML vs NEXUS vs Newick format by content and/or filename.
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
  if (
    /^#nexus\b/i.test(trimmed) ||
    lower.endsWith('.nex') ||
    lower.endsWith('.nexus')
  ) {
    return parseNexus(trimmed);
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
