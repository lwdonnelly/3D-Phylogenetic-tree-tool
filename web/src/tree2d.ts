import { FractalMrcaResult, FractalTreeData } from './fractalData';
import { Clade, countLeaves, MrcaResult } from './phylo';
import { ColorMode, LengthMode } from './treeBuilder';
import { formatMa, GEOLOGICAL_PERIODS, getGeologicalPeriod } from './geology';
import { confidenceToMossHex, RETICULATION_HEX } from './phylogenomics';

export type Tree2DLayout = 'phylogram' | 'radial';

export interface Tree2DCallbacks {
  onSelectFractal: (nodeId: number) => void;
  onSelectClassic: (clade: Clade) => void;
  onFocusChange?: (focusId: number, breadcrumbs: Array<{ id: number; name: string }>) => void;
  onHover?: (info: { text: string; clientX: number; clientY: number } | null) => void;
  onRequestStreamExpand?: (nodeId: number) => void;
}

interface LayoutNode {
  id: number;
  parentId: number | null;
  children: LayoutNode[];
  name: string;
  rank: string;
  leafCount: number;
  isLeaf: boolean;
  /** True if this node has hidden descendants not currently shown in the 2D view. */
  isCollapsedClade: boolean;
  depth: number;
  /** X-distance from layout root (in layout units, either depth or real evolutionary/Ma length). */
  distFromRoot: number;
  /** Age in Ma (if biological dated dataset). */
  ageMa: number | null;
  /** Branch length in dataset units (Ma or raw length). */
  branchLen: number | null;
  confidence: number | null;
  colorHex: string;
  /** Layout coordinates (world 2D space before pan/zoom). */
  x: number;
  y: number;
  /** Angle in radians for radial layout. */
  angle: number;
  /** Radius for radial layout. */
  radius: number;
  /** Reference to classic Clade when in classic mode. */
  classicClade?: Clade;
}

interface HitTarget {
  node: LayoutNode;
  sx: number;
  sy: number;
  hitRadius: number;
  isCollapseBadge: boolean;
}

function getConfidenceColor(conf: number | null): string {
  if (conf === null) return '#8b7e74';
  if (conf >= 90) return '#22c55e';
  if (conf >= 75) return '#84cc16';
  if (conf >= 55) return '#f59e0b';
  return '#ef4444';
}

function formatCompact(n: number): string {
  if (n >= 1000) return `${(n / 1000).toFixed(1)}k`;
  return String(n);
}

/**
 * High-DPI interactive 2D Tree Canvas supporting both Phylogram (horizontal with
 * geological era time bands & proportional branch lengths) and Radial Fan layouts.
 * Works seamlessly on both 59,000+ node FractalTreeData and Classic Clade trees.
 */
export class Tree2DView {
  private readonly ctx: CanvasRenderingContext2D;
  private active = false;
  private layout: Tree2DLayout = 'phylogram';
  private lengthMode: LengthMode = 'branchLength';
  private colorMode: ColorMode = 'bark';

  // Data source (exactly one is active)
  private fractalData: FractalTreeData | null = null;
  private classicRoot: Clade | null = null;
  private unitLabel = 'species';

  // Fractal 2D focus & expansion state
  private fractalFocusId = 0;
  private autoDepth = 5;
  private readonly manuallyExpanded = new Set<number>();
  private readonly manuallyCollapsed = new Set<number>();

  // Built 2D layout tree
  private layoutRoot: LayoutNode | null = null;
  private readonly layoutNodes = new Map<number, LayoutNode>();
  private maxDist = 1;
  private rootAgeMa: number | null = null;
  private useMaAxis = false;

  // Selection & MRCA highlights
  private selectedId: number | null = null;
  private hoveredId: number | null = null;
  private mrcaShared = new Set<number>();
  private mrcaA = new Set<number>();
  private mrcaB = new Set<number>();
  private mrcaRootId: number | null = null;
  private selectedAncestors = new Set<number>();
  private selectedDescendants = new Set<number>();
  private highlightSubtree = true;

  // Viewport pan & zoom transform (world -> screen: sx = x * zoom + panX)
  private panX = 0;
  private panY = 0;
  private zoom = 1;
  private isDragging = false;
  private dragMoved = false;
  private dragStartX = 0;
  private dragStartY = 0;
  private panStartX = 0;
  private panStartY = 0;

  private hitTargets: HitTarget[] = [];
  private needsRender = true;

  constructor(
    private readonly canvas: HTMLCanvasElement,
    private readonly callbacks: Tree2DCallbacks,
  ) {
    const ctx = canvas.getContext('2d');
    if (!ctx) throw new Error('Could not acquire 2D canvas context');
    this.ctx = ctx;

    this.bindEvents();
    this.resize();
  }

  public isActive(): boolean {
    return this.active;
  }

  public setActive(enabled: boolean): void {
    if (this.active === enabled) return;
    this.active = enabled;
    this.canvas.classList.toggle('hidden', !enabled);
    if (enabled) {
      this.resize();
      this.rebuildLayout();
      this.fitToView();
      this.render();
    } else {
      this.hoveredId = null;
      this.callbacks.onHover?.(null);
    }
  }

  public setLayout(layout: Tree2DLayout): void {
    if (this.layout === layout) return;
    this.layout = layout;
    this.computeCoordinates();
    this.fitToView();
    this.requestRender();
  }

  public getLayout(): Tree2DLayout {
    return this.layout;
  }

  public setLengthMode(mode: LengthMode): void {
    if (this.lengthMode === mode) return;
    this.lengthMode = mode;
    this.computeCoordinates();
    this.fitToView();
    this.requestRender();
  }

  public setColorMode(mode: ColorMode): void {
    if (this.colorMode === mode) return;
    this.colorMode = mode;
    this.requestRender();
  }

  public setHighlightSubtree(enabled: boolean): void {
    this.highlightSubtree = enabled;
    this.requestRender();
  }

  public setAutoDepth(depth: number): void {
    const clamped = Math.max(2, Math.round(depth));
    if (this.autoDepth === clamped) return;
    this.autoDepth = clamped;
    this.manuallyExpanded.clear();
    this.manuallyCollapsed.clear();
    this.rebuildLayout();
    this.fitToView();
    this.requestRender();
  }

  public getAutoDepth(): number {
    return this.autoDepth;
  }

  public setUnitLabel(label: string): void {
    this.unitLabel = label;
    this.requestRender();
  }

  public setFractalData(data: FractalTreeData | null, focusId = 0): void {
    this.fractalData = data;
    this.classicRoot = null;
    this.fractalFocusId = focusId;
    this.manuallyExpanded.clear();
    this.manuallyCollapsed.clear();
    this.autoDepth =
      data && data.hasPhylogenomics() && data.nodeCount <= 350
        ? Math.min(30, data.maxDepth + 1)
        : data && data.speciesCount <= 200
          ? 12
          : 5;
    this.rebuildLayout();
    if (this.active) {
      this.fitToView();
      this.requestRender();
    }
  }

  public setClassicData(root: Clade | null): void {
    this.classicRoot = root;
    this.fractalData = null;
    this.fractalFocusId = 0;
    this.manuallyExpanded.clear();
    this.manuallyCollapsed.clear();
    this.rebuildLayout();
    if (this.active) {
      this.fitToView();
      this.requestRender();
    }
  }

  public focusFractalNode(nodeId: number): void {
    if (!this.fractalData) return;
    if (this.fractalData.isLeaf(nodeId)) {
      const p = this.fractalData.parents[nodeId];
      if (p >= 0) nodeId = p;
    }
    this.fractalFocusId = nodeId;
    this.manuallyExpanded.clear();
    this.manuallyCollapsed.clear();
    this.rebuildLayout();
    this.fitToView();
    this.requestRender();
    this.callbacks.onFocusChange?.(nodeId, this.fractalData.getNamedLineage(nodeId));
  }

  public getFractalFocusId(): number {
    return this.fractalFocusId;
  }

  /**
   * Ensures a target node (e.g. from search or MRCA) is visible inside the 2D layout
   * by expanding all its ancestors from the current focus (or rebasing focus if needed).
   */
  public revealFractalNode(nodeId: number, centerCamera = true): void {
    if (!this.fractalData) return;
    const anc = this.fractalData.getAncestors(nodeId);
    if (!anc.includes(this.fractalFocusId)) {
      // Node lies outside current subtree focus: jump focus to their common ancestor
      const mrca = this.fractalData.findMrca(this.fractalFocusId, nodeId).mrca;
      this.fractalFocusId = mrca;
      this.callbacks.onFocusChange?.(mrca, this.fractalData.getNamedLineage(mrca));
    }
    for (const a of anc) {
      this.manuallyCollapsed.delete(a);
      this.manuallyExpanded.add(a);
    }
    this.rebuildLayout();
    if (centerCamera) {
      this.centerOnNode(nodeId);
    }
    this.requestRender();
  }

  public setFractalSelection(selectedId: number | null, mrca: FractalMrcaResult | null): void {
    this.selectedId = selectedId;
    this.mrcaShared.clear();
    this.mrcaA.clear();
    this.mrcaB.clear();
    this.mrcaRootId = null;
    this.selectedAncestors.clear();
    this.selectedDescendants.clear();

    if (mrca) {
      this.mrcaRootId = mrca.mrca;
      for (const id of mrca.sharedPath) this.mrcaShared.add(id);
      for (const id of mrca.pathToA) this.mrcaA.add(id);
      for (const id of mrca.pathToB) this.mrcaB.add(id);
    } else if (selectedId !== null && this.fractalData) {
      for (const a of this.fractalData.getAncestors(selectedId)) {
        this.selectedAncestors.add(a);
      }
      const layoutNode = this.layoutNodes.get(selectedId);
      if (layoutNode) {
        const walk = (n: LayoutNode) => {
          this.selectedDescendants.add(n.id);
          for (const ch of n.children) walk(ch);
        };
        walk(layoutNode);
      }
    }
    this.requestRender();
  }

  public setClassicSelection(clade: Clade | null, mrca: MrcaResult | null): void {
    this.selectedId = clade ? clade.id : null;
    this.mrcaShared.clear();
    this.mrcaA.clear();
    this.mrcaB.clear();
    this.mrcaRootId = null;
    this.selectedAncestors.clear();
    this.selectedDescendants.clear();

    if (mrca) {
      this.mrcaRootId = mrca.mrca.id;
      for (const c of mrca.sharedPath) this.mrcaShared.add(c.id);
      for (const c of mrca.pathToA) this.mrcaA.add(c.id);
      for (const c of mrca.pathToB) this.mrcaB.add(c.id);
    } else if (clade) {
      let cur: Clade | null = clade;
      while (cur) {
        this.selectedAncestors.add(cur.id);
        cur = cur.parent;
      }
      const layoutNode = this.layoutNodes.get(clade.id);
      if (layoutNode) {
        const walk = (n: LayoutNode) => {
          this.selectedDescendants.add(n.id);
          for (const ch of n.children) walk(ch);
        };
        walk(layoutNode);
      }
    }
    this.requestRender();
  }

  public resize(): void {
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    const w = window.innerWidth;
    const h = window.innerHeight;
    this.canvas.width = Math.max(1, Math.floor(w * dpr));
    this.canvas.height = Math.max(1, Math.floor(h * dpr));
    this.canvas.style.width = `${w}px`;
    this.canvas.style.height = `${h}px`;
    this.ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    this.requestRender();
  }

  public fitToView(): void {
    if (!this.layoutRoot) return;
    const vw = window.innerWidth;
    const vh = window.innerHeight;

    let minX = Infinity;
    let maxX = -Infinity;
    let minY = Infinity;
    let maxY = -Infinity;

    for (const n of this.layoutNodes.values()) {
      if (n.x < minX) minX = n.x;
      if (n.x > maxX) maxX = n.x;
      if (n.y < minY) minY = n.y;
      if (n.y > maxY) maxY = n.y;
    }
    if (!Number.isFinite(minX)) return;

    // Leave generous room for top bar, bottom bar, right drawer, and outer tip labels
    const padLeft = this.layout === 'radial' ? 148 : 128;
    const padRight = this.layout === 'radial' ? 430 : 480;
    const padTop = 186;
    const padBottom = 136;

    const availW = Math.max(220, vw - padLeft - padRight);
    const availH = Math.max(220, vh - padTop - padBottom);
    const worldW = Math.max(10, maxX - minX);
    const worldH = Math.max(10, maxY - minY);

    this.zoom = Math.min(availW / worldW, availH / worldH);
    this.zoom = Math.max(0.08, Math.min(3.5, this.zoom));

    const centerX = (minX + maxX) * 0.5;
    const centerY = (minY + maxY) * 0.5;
    const screenCenterX = padLeft + availW * 0.5;
    const screenCenterY = padTop + availH * 0.5;

    this.panX = screenCenterX - centerX * this.zoom;
    this.panY = screenCenterY - centerY * this.zoom;
    this.requestRender();
  }

  public centerOnNode(nodeId: number): void {
    const n = this.layoutNodes.get(nodeId);
    if (!n) return;
    const vw = window.innerWidth;
    const vh = window.innerHeight;
    const targetScreenX = vw * 0.44;
    const targetScreenY = vh * 0.5;
    this.zoom = Math.max(this.zoom, 0.85);
    this.panX = targetScreenX - n.x * this.zoom;
    this.panY = targetScreenY - n.y * this.zoom;
    this.requestRender();
  }

  public notifyStreamUpdate(): void {
    this.rebuildLayout();
    this.requestRender();
  }

  public requestRender(): void {
    this.needsRender = true;
  }

  public renderIfNeeded(): void {
    if (!this.active || !this.needsRender) return;
    this.needsRender = false;
    this.render();
  }

  private rebuildLayout(): void {
    this.layoutNodes.clear();
    this.layoutRoot = null;
    this.rootAgeMa = null;
    this.useMaAxis = false;

    if (this.fractalData) {
      const data = this.fractalData;
      const focusId = this.fractalFocusId;
      this.rootAgeMa = data.getAgeMa(focusId);
      // Use geological Ma axis when dataset carries real/calibrated geological dates (rootAge > 1 Ma)
      this.useMaAxis = data.hasDates() && this.rootAgeMa !== null && this.rootAgeMa > 1.0;

      const MAX_VISIBLE_NODES = Math.max(650, Math.round(Math.pow(this.autoDepth, 2.2) * 28));
      let count = 0;

      const buildFractal = (
        id: number,
        parentId: number | null,
        relDepth: number,
      ): LayoutNode => {
        count++;
        const isLeaf = data.isLeaf(id);
        const childIds = data.getChildren(id);
        const ageMa = data.getAgeMa(id);
        const branchLen = data.getBranchMa(id);
        const node: LayoutNode = {
          id,
          parentId,
          children: [],
          name: data.names[id] || data.getDisplayName(id),
          rank: data.ranks[id] || '',
          leafCount: data.leafCounts[id],
          isLeaf,
          isCollapsedClade: false,
          depth: relDepth,
          distFromRoot: 0,
          ageMa,
          branchLen,
          confidence: data.getConfidence(id),
          colorHex: data.getColorHex(id),
          x: 0,
          y: 0,
          angle: 0,
          radius: 0,
        };
        this.layoutNodes.set(id, node);

        const forceExpand = this.manuallyExpanded.has(id);
        const forceCollapse = this.manuallyCollapsed.has(id);
        const shouldExpand =
          !isLeaf &&
          childIds.length > 0 &&
          !forceCollapse &&
          (forceExpand || (relDepth < this.autoDepth && count + childIds.length <= MAX_VISIBLE_NODES));

        if (shouldExpand) {
          for (const cid of childIds) {
            node.children.push(buildFractal(cid, id, relDepth + 1));
          }
        } else if (!isLeaf && (childIds.length > 0 || data.needsStreaming(id))) {
          node.isCollapsedClade = true;
        }

        return node;
      };

      this.layoutRoot = buildFractal(focusId, null, 0);
    } else if (this.classicRoot) {
      const buildClassic = (clade: Clade, parentId: number | null, depth: number): LayoutNode => {
        const isLeaf = clade.children.length === 0;
        const node: LayoutNode = {
          id: clade.id,
          parentId,
          children: [],
          name: clade.name || (isLeaf ? `Species #${clade.id}` : ''),
          rank: '',
          leafCount: countLeaves(clade),
          isLeaf,
          isCollapsedClade: false,
          depth,
          distFromRoot: 0,
          ageMa: null,
          branchLen: clade.branchLength,
          confidence: clade.confidence,
          colorHex: clade.groupColor,
          x: 0,
          y: 0,
          angle: 0,
          radius: 0,
          classicClade: clade,
        };
        this.layoutNodes.set(clade.id, node);
        if (!this.manuallyCollapsed.has(clade.id)) {
          for (const ch of clade.children) {
            node.children.push(buildClassic(ch, clade.id, depth + 1));
          }
        } else if (!isLeaf) {
          node.isCollapsedClade = true;
        }
        return node;
      };
      this.layoutRoot = buildClassic(this.classicRoot, null, 0);
    }

    this.computeCoordinates();
  }

  private computeCoordinates(): void {
    if (!this.layoutRoot) return;

    // 1. Compute horizontal/radial distance from root (`distFromRoot`)
    let maxDist = 0.001;
    const useBranchLengths = this.lengthMode === 'branchLength';
    const rootAge = this.rootAgeMa ?? 0;

    const assignDist = (node: LayoutNode, parentDist: number, parentAge: number | null) => {
      if (node.parentId === null) {
        node.distFromRoot = 0;
      } else if (useBranchLengths && this.useMaAxis && node.ageMa !== null) {
        node.distFromRoot = Math.max(parentDist + 0.02, rootAge - node.ageMa);
      } else if (useBranchLengths && node.branchLen !== null && node.branchLen > 0) {
        node.distFromRoot = parentDist + node.branchLen;
      } else if (useBranchLengths && parentAge !== null && node.ageMa !== null) {
        node.distFromRoot = parentDist + Math.max(0.05, parentAge - node.ageMa);
      } else {
        node.distFromRoot = parentDist + 1;
      }
      if (node.distFromRoot > maxDist) maxDist = node.distFromRoot;

      for (const ch of node.children) {
        assignDist(ch, node.distFromRoot, node.ageMa);
      }
    };
    assignDist(this.layoutRoot, 0, this.layoutRoot.ageMa);
    this.maxDist = maxDist;

    // 2. Collect visible tips (leaves or collapsed clades) in post-order
    const tips: LayoutNode[] = [];
    const collectTips = (n: LayoutNode) => {
      if (n.children.length === 0) {
        tips.push(n);
      } else {
        for (const ch of n.children) collectTips(ch);
      }
    };
    collectTips(this.layoutRoot);
    const tipCount = Math.max(1, tips.length);

    if (this.layout === 'phylogram') {
      const rowHeight = Math.max(22, Math.min(34, 900 / Math.max(12, tipCount)));
      const totalWidth = Math.max(640, Math.min(1150, 560 + tipCount * 4.5));
      const xScale = totalWidth / Math.max(0.001, maxDist);

      const tipY = new Map<number, number>();
      tips.forEach((tip, i) => {
        tipY.set(tip.id, i * rowHeight);
      });

      const placePhylogram = (n: LayoutNode): number => {
        n.x = n.distFromRoot * xScale;
        if (n.children.length === 0) {
          n.y = tipY.get(n.id) ?? 0;
          return n.y;
        }
        let minY = Infinity;
        let maxY = -Infinity;
        for (const ch of n.children) {
          const cy = placePhylogram(ch);
          if (cy < minY) minY = cy;
          if (cy > maxY) maxY = cy;
        }
        n.y = (minY + maxY) * 0.5;
        return n.y;
      };
      placePhylogram(this.layoutRoot);
    } else {
      // Radial Fan layout (360° circular phylogram/cladogram)
      const maxRadius = Math.max(280, Math.min(540, 220 + tipCount * 3.0));
      const rScale = maxRadius / Math.max(0.001, maxDist);
      const tipAngle = new Map<number, number>();
      tips.forEach((tip, i) => {
        tipAngle.set(tip.id, (i / tipCount) * Math.PI * 2 - Math.PI * 0.5);
      });

      const placeRadial = (n: LayoutNode): number => {
        n.radius = n.distFromRoot * rScale;
        if (n.children.length === 0) {
          n.angle = tipAngle.get(n.id) ?? 0;
        } else {
          let sum = 0;
          for (const ch of n.children) sum += placeRadial(ch);
          n.angle = sum / n.children.length;
        }
        n.x = Math.cos(n.angle) * n.radius;
        n.y = Math.sin(n.angle) * n.radius;
        return n.angle;
      };
      placeRadial(this.layoutRoot);
    }
  }

  private worldToScreen(wx: number, wy: number): { sx: number; sy: number } {
    return {
      sx: wx * this.zoom + this.panX,
      sy: wy * this.zoom + this.panY,
    };
  }

  private getEdgeStyle(node: LayoutNode): { stroke: string; width: number } {
    if (this.mrcaRootId !== null) {
      if (node.id === this.mrcaRootId) return { stroke: '#fbbf24', width: 4.0 };
      if (this.mrcaA.has(node.id)) return { stroke: '#38bdf8', width: 3.4 };
      if (this.mrcaB.has(node.id)) return { stroke: '#f472b6', width: 3.4 };
      if (this.mrcaShared.has(node.id)) return { stroke: '#34d399', width: 3.2 };
    } else if (this.selectedId !== null) {
      if (node.id === this.selectedId) return { stroke: '#fbbf24', width: 3.8 };
      if (this.selectedAncestors.has(node.id)) return { stroke: '#f59e0b', width: 2.8 };
      if (this.highlightSubtree && this.selectedDescendants.has(node.id)) {
        return { stroke: '#34d399', width: 2.3 };
      }
    }

    if (node.id === this.hoveredId) {
      return { stroke: '#7dd3fc', width: 3.0 };
    }

    if (this.colorMode === 'confidence') {
      return { stroke: getConfidenceColor(node.confidence), width: 2.1 };
    }
    if (this.colorMode === 'moss') {
      return { stroke: confidenceToMossHex(node.confidence), width: 2.3 };
    }
    if (this.colorMode === 'clade') {
      return { stroke: node.colorHex, width: 2.0 };
    }
    // Natural bark warm bronze/amber strokes
    return { stroke: 'rgba(180, 145, 108, 0.72)', width: 1.85 };
  }

  private render(): void {
    const ctx = this.ctx;
    const vw = window.innerWidth;
    const vh = window.innerHeight;

    // Deep slate night-sky backdrop
    const bgGrad = ctx.createLinearGradient(0, 0, 0, vh);
    bgGrad.addColorStop(0, '#0a1220');
    bgGrad.addColorStop(1, '#111c2e');
    ctx.fillStyle = bgGrad;
    ctx.fillRect(0, 0, vw, vh);

    if (!this.layoutRoot) return;

    this.hitTargets = [];

    // 1. Geological Era vertical time bands in Phylogram + dated Evolutionary mode
    if (this.layout === 'phylogram' && this.useMaAxis && this.lengthMode === 'branchLength' && this.rootAgeMa !== null) {
      this.drawGeologicalBands(ctx, vw, vh);
    } else if (this.layout === 'radial' && this.useMaAxis && this.lengthMode === 'branchLength' && this.rootAgeMa !== null) {
      this.drawRadialTimeRings(ctx);
    }

    // 2. Draw edges (branches)
    ctx.lineCap = 'round';
    ctx.lineJoin = 'round';

    const drawEdges = (parent: LayoutNode) => {
      const pScreen = this.worldToScreen(parent.x, parent.y);
      const isVirtualForestRoot = Boolean(this.fractalData?.isForest && parent.id === 0);
      for (const child of parent.children) {
        const cScreen = this.worldToScreen(child.x, child.y);
        if (!isVirtualForestRoot) {
          const style = this.getEdgeStyle(child);

          ctx.strokeStyle = style.stroke;
          ctx.lineWidth = style.width;
          ctx.beginPath();

          if (this.layout === 'phylogram') {
            // Clean phylogenetic elbow with subtle rounded corner
            ctx.moveTo(pScreen.sx, pScreen.sy);
            ctx.lineTo(pScreen.sx, cScreen.sy);
            ctx.lineTo(cScreen.sx, cScreen.sy);
          } else {
            // Concentric arc at parent radius -> radial spoke out to child
            const origin = this.worldToScreen(0, 0);
            const parentR = parent.radius * this.zoom;
            if (parentR > 1.5) {
              let delta = child.angle - parent.angle;
              while (delta > Math.PI) delta -= Math.PI * 2;
              while (delta < -Math.PI) delta += Math.PI * 2;
              ctx.arc(origin.sx, origin.sy, parentR, parent.angle, parent.angle + delta, delta < 0);
            } else {
              ctx.moveTo(pScreen.sx, pScreen.sy);
            }
            ctx.lineTo(cScreen.sx, cScreen.sy);
          }
          ctx.stroke();
        }

        drawEdges(child);
      }
    };
    drawEdges(this.layoutRoot);

    // 2b. Draw 2D Phylogenomic Reticulation Arcs (ERVs, Endosymbiosis, Introgression & HGT)
    if (this.fractalData && this.fractalData.reticulations.length > 0) {
      ctx.save();
      ctx.setLineDash([5, 4]);
      for (const r of this.fractalData.reticulations) {
        const fromNode = this.layoutNodes.get(r.from);
        const toNode = this.layoutNodes.get(r.to);
        if (!fromNode || !toNode) continue;
        const a = this.worldToScreen(fromNode.x, fromNode.y);
        const b = this.worldToScreen(toNode.x, toNode.y);
        const midX = (a.sx + b.sx) * 0.5;
        const midY = (a.sy + b.sy) * 0.5;
        const dx = b.sx - a.sx;
        const dy = b.sy - a.sy;
        const dist = Math.hypot(dx, dy);
        if (dist < 4) continue;
        const nx = -dy / dist;
        const ny = dx / dist;
        const bow = Math.min(95, dist * 0.24);
        const isSel =
          this.selectedId !== null && (r.from === this.selectedId || r.to === this.selectedId);
        ctx.strokeStyle = RETICULATION_HEX[r.kind] ?? '#e879f9';
        ctx.globalAlpha = isSel ? 0.92 : 0.44;
        ctx.lineWidth = isSel ? 2.6 : 1.5;
        ctx.beginPath();
        ctx.moveTo(a.sx, a.sy);
        ctx.quadraticCurveTo(midX + nx * bow, midY + ny * bow, b.sx, b.sy);
        ctx.stroke();
      }
      ctx.restore();
    }

    // 2c. Draw subtle external viral/transposon integration markers beside host cellular nodes
    if (this.fractalData && this.fractalData.viralIntegrations.length > 0) {
      ctx.save();
      const countsByTarget = new Map<number, number>();
      for (const v of this.fractalData.viralIntegrations) {
        if (v.target === null) continue;
        countsByTarget.set(v.target, (countsByTarget.get(v.target) ?? 0) + 1);
      }
      for (const [targetId, count] of countsByTarget.entries()) {
        const host = this.layoutNodes.get(targetId);
        if (!host) continue;
        const p = this.worldToScreen(host.x, host.y);
        if (p.sx < -40 || p.sx > vw + 40 || p.sy < -40 || p.sy > vh + 40) continue;
        const isSel = this.selectedId === targetId;
        ctx.strokeStyle = isSel ? '#fbbf24' : '#d99b43';
        ctx.lineWidth = isSel ? 2.2 : 1.4;
        ctx.globalAlpha = isSel ? 0.95 : 0.72;
        ctx.beginPath();
        ctx.arc(p.sx, p.sy, isSel ? 11 : 8.5, 0, Math.PI * 2);
        ctx.stroke();
        if (count > 1) {
          ctx.fillStyle = '#fde68a';
          ctx.font = '700 9px system-ui, sans-serif';
          ctx.textAlign = 'center';
          ctx.textBaseline = 'middle';
          ctx.fillText(`+${count}`, p.sx + 10, p.sy - 9);
        }
      }
      ctx.restore();
    }

    // 3. Draw nodes, collapsed clade badges, and decluttered labels
    interface LabelCand {
      node: LayoutNode;
      sx: number;
      sy: number;
      priority: number;
      isTip: boolean;
      text: string;
      subtext: string | null;
    }
    const labelCands: LabelCand[] = [];

    for (const node of this.layoutNodes.values()) {
      const { sx, sy } = this.worldToScreen(node.x, node.y);
      const isOffscreen = sx < -120 || sx > vw + 120 || sy < -60 || sy > vh + 60;
      const isSelected = node.id === this.selectedId;
      const isHovered = node.id === this.hoveredId;
      const isMrca = node.id === this.mrcaRootId;
      const isTip = node.children.length === 0;

      if (!isOffscreen) {
        if (node.isCollapsedClade) {
          // Collapsed clade triangle / canopy pill showing hidden descendant count
          const r = isSelected || isHovered ? 7.5 : 6;
          ctx.fillStyle = node.colorHex;
          ctx.strokeStyle = isSelected ? '#fef08a' : 'rgba(248, 250, 252, 0.85)';
          ctx.lineWidth = isSelected ? 2.5 : 1.4;
          ctx.beginPath();
          ctx.arc(sx, sy, r, 0, Math.PI * 2);
          ctx.fill();
          ctx.stroke();

          this.hitTargets.push({ node, sx, sy, hitRadius: 14, isCollapseBadge: true });
        } else {
          const r = isMrca
            ? 7.5
            : isSelected
              ? 6.5
              : isHovered
                ? 5.5
                : node.isLeaf
                  ? 3.8
                  : 3.0;
          ctx.fillStyle = isMrca
            ? '#fef08a'
            : isSelected
              ? '#fbbf24'
              : node.isLeaf
                ? '#4ade80'
                : this.colorMode === 'confidence'
                  ? getConfidenceColor(node.confidence)
                  : this.colorMode === 'moss'
                    ? confidenceToMossHex(node.confidence)
                    : node.colorHex;
          ctx.beginPath();
          ctx.arc(sx, sy, r, 0, Math.PI * 2);
          ctx.fill();

          if (isSelected || isMrca) {
            ctx.strokeStyle = isMrca ? '#34d399' : '#fef08a';
            ctx.lineWidth = 2.2;
            ctx.beginPath();
            ctx.arc(sx, sy, r + 4.5, 0, Math.PI * 2);
            ctx.stroke();
          } else if (this.fractalData && this.fractalData.getWgdIndexForNode(node.id) !== null) {
            ctx.strokeStyle = '#fbbf24';
            ctx.lineWidth = 2.1;
            ctx.beginPath();
            ctx.arc(sx, sy, r + 4.0, 0, Math.PI * 2);
            ctx.stroke();
          }

          this.hitTargets.push({ node, sx, sy, hitRadius: 11, isCollapseBadge: false });
        }

        if (node.name) {
          const priority = isSelected || isMrca || isHovered ? 0 : isTip ? 1 : 2;
          const subtext = node.isCollapsedClade
            ? `+${formatCompact(node.leafCount)}`
            : !node.isLeaf && node.leafCount > 1 && this.layout === 'phylogram'
              ? formatCompact(node.leafCount)
              : null;
          labelCands.push({
            node,
            sx,
            sy,
            priority,
            isTip,
            text: node.name,
            subtext,
          });
        }
      }
    }

    // Declutter and draw crisp labels
    labelCands.sort((a, b) => {
      if (a.priority !== b.priority) return a.priority - b.priority;
      return b.node.leafCount - a.node.leafCount;
    });

    const occupied: Array<{ minX: number; maxX: number; minY: number; maxY: number }> = [];
    ctx.textBaseline = 'middle';

    for (const c of labelCands) {
      const isPriority = c.priority === 0;
      const fontSize = c.isTip ? 12 : 11;
      ctx.font = `${c.node.isLeaf ? 'italic ' : ''}${isPriority ? '700' : '600'} ${fontSize}px system-ui, -apple-system, sans-serif`;

      const displayText = c.subtext ? `${c.text} (${c.subtext})` : c.text;
      const textW = ctx.measureText(displayText).width;
      const boxH = fontSize + 6;

      let tx = c.sx + 10;
      let ty = c.sy;
      let align: CanvasTextAlign = 'left';

      if (this.layout === 'radial') {
        const cosA = Math.cos(c.node.angle);
        const sinA = Math.sin(c.node.angle);
        tx = c.sx + cosA * 12;
        ty = c.sy + sinA * 12;
        if (cosA < -0.15) {
          align = 'right';
        }
      } else if (!c.isTip) {
        // Place root label above-right so it never clips off x=0; other internal clades above-left
        if (c.node.parentId === null) {
          tx = c.sx + 8;
          ty = c.sy - 14;
          align = 'left';
        } else {
          tx = c.sx - 8;
          ty = c.sy - 11;
          align = 'right';
        }
      }

      const minX = align === 'left' ? tx - 4 : tx - textW - 4;
      const maxX = align === 'left' ? tx + textW + 4 : tx + 4;
      const minY = ty - boxH * 0.5;
      const maxY = ty + boxH * 0.5;

      if (!isPriority) {
        let overlaps = false;
        for (let i = 0; i < occupied.length; i++) {
          const o = occupied[i];
          if (minX < o.maxX && maxX > o.minX && minY < o.maxY && maxY > o.minY) {
            overlaps = true;
            break;
          }
        }
        if (overlaps) continue;
      }

      occupied.push({ minX, maxX, minY, maxY });

      // Pill backdrop for selected/collapsed/internal labels
      if (isPriority || c.node.isCollapsedClade) {
        ctx.fillStyle = isPriority ? 'rgba(15, 23, 42, 0.94)' : 'rgba(15, 23, 42, 0.80)';
        ctx.strokeStyle =
          c.node.id === this.selectedId || c.node.id === this.mrcaRootId
            ? '#fbbf24'
            : c.node.isCollapsedClade
              ? `${c.node.colorHex}aa`
              : 'rgba(148, 163, 184, 0.35)';
        ctx.lineWidth = isPriority ? 1.5 : 1.0;
        ctx.beginPath();
        ctx.roundRect(minX, minY, maxX - minX, maxY - minY, 5);
        ctx.fill();
        ctx.stroke();
      }

      ctx.textAlign = align;
      ctx.fillStyle =
        c.node.id === this.selectedId || c.node.id === this.mrcaRootId
          ? '#fef08a'
          : c.node.isCollapsedClade
            ? '#e2e8f0'
            : c.node.isLeaf
              ? '#f1f5f9'
              : '#cbd5e1';
      ctx.fillText(displayText, tx, ty);
    }
  }

  private drawGeologicalBands(ctx: CanvasRenderingContext2D, vw: number, vh: number): void {
    if (this.rootAgeMa === null || !this.layoutRoot) return;
    const rootAge = this.rootAgeMa;

    // Determine world xScale from layoutRoot to any furthest tip
    let maxWorldX = 0;
    for (const n of this.layoutNodes.values()) {
      if (n.x > maxWorldX) maxWorldX = n.x;
    }
    if (maxWorldX <= 0 || this.maxDist <= 0) return;
    const xPerMa = maxWorldX / this.maxDist;

    const axisY = vh - 102;
    ctx.save();

    for (const p of GEOLOGICAL_PERIODS) {
      if (p.minMa >= rootAge) continue;
      const startAge = Math.min(rootAge, p.maxMa);
      const endAge = Math.max(0, p.minMa);
      const wx0 = (rootAge - startAge) * xPerMa;
      const wx1 = (rootAge - endAge) * xPerMa;
      const sx0 = wx0 * this.zoom + this.panX;
      const sx1 = wx1 * this.zoom + this.panX;
      if (sx1 < 0 || sx0 > vw) continue;

      const x0 = Math.max(0, sx0);
      const x1 = Math.min(vw, sx1);
      const bandW = x1 - x0;
      if (bandW < 1) continue;

      // Subtle translucent period column
      ctx.fillStyle = `${p.color}11`;
      ctx.fillRect(x0, 0, bandW, vh);

      // Divider line
      ctx.strokeStyle = `${p.color}33`;
      ctx.lineWidth = 1;
      ctx.setLineDash([4, 6]);
      ctx.beginPath();
      ctx.moveTo(sx0, 96);
      ctx.lineTo(sx0, axisY);
      ctx.stroke();
      ctx.setLineDash([]);

      // Period label bar along the bottom time axis
      if (bandW >= 42) {
        ctx.fillStyle = `${p.color}28`;
        ctx.fillRect(x0, axisY, bandW, 20);
        ctx.fillStyle = p.color;
        ctx.font = '700 10px system-ui, sans-serif';
        ctx.textAlign = 'center';
        ctx.textBaseline = 'middle';
        ctx.fillText(bandW >= 78 ? p.period : p.period.slice(0, 4), x0 + bandW * 0.5, axisY + 10);
      }

      // Tick age at boundary
      if (sx0 > 24 && sx0 < vw - 24 && bandW >= 34) {
        ctx.fillStyle = 'rgba(203, 213, 225, 0.72)';
        ctx.font = '600 10px system-ui, sans-serif';
        ctx.textAlign = 'center';
        ctx.fillText(formatMa(startAge), sx0, axisY - 8);
      }
    }

    ctx.restore();
  }

  private drawRadialTimeRings(ctx: CanvasRenderingContext2D): void {
    if (this.rootAgeMa === null) return;
    let maxR = 0;
    for (const n of this.layoutNodes.values()) {
      if (n.radius > maxR) maxR = n.radius;
    }
    if (maxR <= 0 || this.maxDist <= 0) return;
    const rPerMa = maxR / this.maxDist;
    const origin = this.worldToScreen(0, 0);
    const rootAge = this.rootAgeMa;

    ctx.save();
    for (const p of GEOLOGICAL_PERIODS) {
      if (p.maxMa >= rootAge || p.maxMa <= 0) continue;
      const ringR = (rootAge - p.maxMa) * rPerMa * this.zoom;
      if (ringR < 16) continue;
      ctx.strokeStyle = `${p.color}36`;
      ctx.lineWidth = 1;
      ctx.setLineDash([4, 6]);
      ctx.beginPath();
      ctx.arc(origin.sx, origin.sy, ringR, 0, Math.PI * 2);
      ctx.stroke();
      ctx.setLineDash([]);

      ctx.fillStyle = `${p.color}bb`;
      ctx.font = '600 10px system-ui, sans-serif';
      ctx.textAlign = 'center';
      ctx.fillText(`${p.period} (${formatMa(p.maxMa)})`, origin.sx, origin.sy - ringR - 6);
    }
    ctx.restore();
  }

  private pickTarget(clientX: number, clientY: number): HitTarget | null {
    let best: HitTarget | null = null;
    let bestDistSq = Infinity;
    for (const t of this.hitTargets) {
      const dx = clientX - t.sx;
      const dy = clientY - t.sy;
      const d2 = dx * dx + dy * dy;
      if (d2 <= t.hitRadius * t.hitRadius && d2 < bestDistSq) {
        bestDistSq = d2;
        best = t;
      }
    }
    return best;
  }

  private toggleNodeExpand(node: LayoutNode): void {
    if (node.isLeaf) return;
    if (this.fractalData?.needsStreaming(node.id)) {
      this.manuallyCollapsed.delete(node.id);
      this.manuallyExpanded.add(node.id);
      this.callbacks.onRequestStreamExpand?.(node.id);
      return;
    }
    if (node.isCollapsedClade) {
      this.manuallyCollapsed.delete(node.id);
      this.manuallyExpanded.add(node.id);
    } else if (node.parentId !== null) {
      this.manuallyExpanded.delete(node.id);
      this.manuallyCollapsed.add(node.id);
    }
    this.rebuildLayout();
    this.requestRender();
  }

  private bindEvents(): void {
    const activePointers = new Map<number, { x: number; y: number }>();
    let lastPinchDist: number | null = null;
    let lastPinchMidX = 0;
    let lastPinchMidY = 0;
    let wasPinching = false;

    this.canvas.addEventListener('pointerdown', (e) => {
      if (!this.active) return;
      if (e.pointerType === 'touch') {
        activePointers.set(e.pointerId, { x: e.clientX, y: e.clientY });
        if (activePointers.size === 2) {
          const pts = Array.from(activePointers.values());
          lastPinchDist = Math.hypot(pts[0].x - pts[1].x, pts[0].y - pts[1].y);
          lastPinchMidX = (pts[0].x + pts[1].x) * 0.5;
          lastPinchMidY = (pts[0].y + pts[1].y) * 0.5;
          wasPinching = true;
          this.dragMoved = true;
          this.isDragging = false;
          return;
        }
      }
      if (e.button !== 0) return;
      this.isDragging = true;
      this.dragMoved = false;
      this.dragStartX = e.clientX;
      this.dragStartY = e.clientY;
      this.panStartX = this.panX;
      this.panStartY = this.panY;
      this.canvas.style.cursor = 'grabbing';
    });

    window.addEventListener('pointermove', (e) => {
      if (!this.active) return;
      if (e.pointerType === 'touch' && activePointers.has(e.pointerId)) {
        activePointers.set(e.pointerId, { x: e.clientX, y: e.clientY });
        if (activePointers.size === 2) {
          const pts = Array.from(activePointers.values());
          const dist = Math.hypot(pts[0].x - pts[1].x, pts[0].y - pts[1].y);
          const midX = (pts[0].x + pts[1].x) * 0.5;
          const midY = (pts[0].y + pts[1].y) * 0.5;
          if (lastPinchDist && lastPinchDist > 1 && dist > 1) {
            const factor = dist / lastPinchDist;
            const nextZoom = Math.max(0.06, Math.min(8.0, this.zoom * factor));
            const ratio = nextZoom / this.zoom;
            this.panX = midX - (lastPinchMidX - this.panX) * ratio;
            this.panY = midY - (lastPinchMidY - this.panY) * ratio;
            this.zoom = nextZoom;
            this.requestRender();
          }
          lastPinchDist = dist;
          lastPinchMidX = midX;
          lastPinchMidY = midY;
          return;
        }
      }
      if (this.isDragging) {
        const dx = e.clientX - this.dragStartX;
        const dy = e.clientY - this.dragStartY;
        const threshold = e.pointerType === 'touch' ? 10 : 4;
        if (Math.hypot(dx, dy) > threshold) this.dragMoved = true;
        this.panX = this.panStartX + dx;
        this.panY = this.panStartY + dy;
        this.requestRender();
        return;
      }

      if (e.pointerType === 'touch') return;

      const hit = this.pickTarget(e.clientX, e.clientY);
      const nextId = hit ? hit.node.id : null;
      if (nextId !== this.hoveredId) {
        this.hoveredId = nextId;
        this.requestRender();
      }

      if (hit) {
        this.canvas.style.cursor = 'pointer';
        const n = hit.node;
        const ageStr =
          this.useMaAxis && n.ageMa !== null && n.ageMa > 0.05
            ? ` · ~${formatMa(n.ageMa)} (${getGeologicalPeriod(n.ageMa).period})`
            : '';
        const countStr = n.isLeaf
          ? this.unitLabel.replace(/s$/, '')
          : `${n.leafCount.toLocaleString()} ${this.unitLabel}`;
        const actionStr = n.isCollapsedClade
          ? ' · click to expand'
          : !n.isLeaf
            ? ' · double-click to focus'
            : '';
        this.callbacks.onHover?.({
          text: `${n.name || 'Unnamed clade'} · ${countStr}${ageStr}${actionStr}`,
          clientX: e.clientX,
          clientY: e.clientY,
        });
      } else {
        this.canvas.style.cursor = 'grab';
        this.callbacks.onHover?.(null);
      }
    });

    const handleEnd = (e: PointerEvent, isCancel: boolean) => {
      if (e.pointerType === 'touch') {
        activePointers.delete(e.pointerId);
        if (activePointers.size < 2) {
          lastPinchDist = null;
        }
      }
      if (!this.active || !this.isDragging) {
        if (activePointers.size === 0) wasPinching = false;
        return;
      }
      this.isDragging = false;
      this.canvas.style.cursor = 'grab';
      if (isCancel || this.dragMoved || wasPinching) {
        if (activePointers.size === 0) wasPinching = false;
        return;
      }

      const hit = this.pickTarget(e.clientX, e.clientY);
      if (!hit) return;

      if (hit.isCollapseBadge) {
        this.toggleNodeExpand(hit.node);
      }
      if (this.fractalData) {
        this.callbacks.onSelectFractal(hit.node.id);
      } else if (hit.node.classicClade) {
        this.callbacks.onSelectClassic(hit.node.classicClade);
      }
    };

    window.addEventListener('pointerup', (e) => handleEnd(e, false));
    window.addEventListener('pointercancel', (e) => handleEnd(e, true));

    this.canvas.addEventListener('dblclick', (e) => {
      if (!this.active) return;
      const hit = this.pickTarget(e.clientX, e.clientY);
      if (!hit) return;

      if (this.fractalData) {
        if (hit.node.isLeaf) {
          this.callbacks.onSelectFractal(hit.node.id);
          this.centerOnNode(hit.node.id);
        } else {
          if (this.fractalData.needsStreaming(hit.node.id)) {
            this.callbacks.onRequestStreamExpand?.(hit.node.id);
          }
          this.focusFractalNode(hit.node.id);
          this.callbacks.onSelectFractal(hit.node.id);
        }
      } else {
        this.toggleNodeExpand(hit.node);
      }
    });

    this.canvas.addEventListener(
      'wheel',
      (e) => {
        if (!this.active) return;
        e.preventDefault();
        const factor = e.deltaY < 0 ? 1.14 : 1 / 1.14;
        const nextZoom = Math.max(0.06, Math.min(8.0, this.zoom * factor));
        const ratio = nextZoom / this.zoom;
        this.panX = e.clientX - (e.clientX - this.panX) * ratio;
        this.panY = e.clientY - (e.clientY - this.panY) * ratio;
        this.zoom = nextZoom;
        this.requestRender();
      },
      { passive: false },
    );
  }
}
