import { Clade, getAncestors } from './phylo';
import { FractalTreeData } from './fractalData';

export interface ExplorerCallbacks {
  onSelectClade: (clade: Clade, flyTo: boolean) => void;
  onSetMrcaA: (clade: Clade) => void;
  onSetMrcaB: (clade: Clade) => void;
  onSelectFractalNode: (nodeId: number, dive: boolean) => void;
  onSetFractalMrcaA: (nodeId: number) => void;
  onSetFractalMrcaB: (nodeId: number) => void;
}

export class CladeExplorer {
  private readonly rowById = new Map<number, HTMLElement>();
  private readonly detailsById = new Map<number, HTMLDetailsElement>();
  private activeId: number | null = null;
  private mrcaAId: number | null = null;
  private mrcaBId: number | null = null;

  private rootClade: Clade | null = null;
  private fractalData: FractalTreeData | null = null;
  private filterResultsWrap: HTMLDivElement | null = null;
  private fractalRootWrap: HTMLDivElement | null = null;

  constructor(
    private readonly container: HTMLElement,
    private readonly filterInput: HTMLInputElement,
    private readonly callbacks: ExplorerCallbacks,
  ) {
    this.filterInput.addEventListener('input', () => {
      this.applyFilter(this.filterInput.value);
    });
  }

  public setTree(root: Clade): void {
    this.fractalData = null;
    this.rootClade = root;
    this.resetDom();
    this.container.appendChild(this.renderClassicNode(root, 0));
  }

  /**
   * Lazy-loading explorer for huge 50,000+ species fractal trees:
   * children are only mounted when a branch is expanded, keeping DOM light.
   */
  public setFractalTree(data: FractalTreeData): void {
    this.rootClade = null;
    this.fractalData = data;
    this.resetDom();

    this.filterResultsWrap = document.createElement('div');
    this.filterResultsWrap.className = 'fractal-filter-results hidden';
    this.container.appendChild(this.filterResultsWrap);

    this.fractalRootWrap = document.createElement('div');
    this.fractalRootWrap.appendChild(this.renderFractalNode(0, 0));
    this.container.appendChild(this.fractalRootWrap);
  }

  private resetDom(): void {
    this.rowById.clear();
    this.detailsById.clear();
    this.activeId = null;
    this.mrcaAId = null;
    this.mrcaBId = null;
    this.filterResultsWrap = null;
    this.fractalRootWrap = null;
    this.filterInput.value = '';
    this.container.innerHTML = '';
  }

  public setSelected(clade: Clade | null): void {
    if (this.fractalData) return;
    if (this.activeId !== null) {
      this.rowById.get(this.activeId)?.classList.remove('active');
    }
    this.activeId = clade?.id ?? null;
    if (!clade) return;

    for (const anc of getAncestors(clade)) {
      const det = this.detailsById.get(anc.id);
      if (det) det.open = true;
    }

    const row = this.rowById.get(clade.id);
    if (row) {
      row.classList.add('active');
      row.scrollIntoView({ block: 'nearest', behavior: 'smooth' });
    }
  }

  public setSelectedFractal(nodeId: number | null): void {
    if (!this.fractalData) return;
    if (this.activeId !== null) {
      this.rowById.get(this.activeId)?.classList.remove('active');
    }
    this.activeId = nodeId;
    if (nodeId === null) return;

    // Expand ancestors lazily down to nodeId
    const anc = this.fractalData.getAncestors(nodeId);
    for (const id of anc) {
      const det = this.detailsById.get(id);
      if (det && !det.open) {
        det.open = true;
        this.populateFractalChildren(det, id);
      }
    }

    const row = this.rowById.get(nodeId);
    if (row) {
      row.classList.add('active');
      row.scrollIntoView({ block: 'nearest', behavior: 'smooth' });
    }
  }

  public setMrcaPins(aId: number | null, bId: number | null): void {
    if (this.mrcaAId !== null) this.rowById.get(this.mrcaAId)?.classList.remove('mrca-a');
    if (this.mrcaBId !== null) this.rowById.get(this.mrcaBId)?.classList.remove('mrca-b');
    this.mrcaAId = aId;
    this.mrcaBId = bId;
    if (this.mrcaAId !== null) this.rowById.get(this.mrcaAId)?.classList.add('mrca-a');
    if (this.mrcaBId !== null) this.rowById.get(this.mrcaBId)?.classList.add('mrca-b');
  }

  private renderClassicNode(clade: Clade, depth: number): HTMLElement {
    const isLeaf = clade.children.length === 0;
    const label = clade.name || (depth === 0 ? 'Root' : '(unnamed clade)');

    const row = this.buildRow(
      clade.id,
      label,
      isLeaf,
      clade.leafCount,
      clade.groupColor,
      () => this.callbacks.onSelectClade(clade, true),
      () => this.callbacks.onSetMrcaA(clade),
      () => this.callbacks.onSetMrcaB(clade),
    );
    this.rowById.set(clade.id, row);

    if (isLeaf) {
      const leafWrap = document.createElement('div');
      leafWrap.className = 'tree-leaf-item';
      leafWrap.appendChild(row);
      return leafWrap;
    }

    const details = document.createElement('details');
    details.className = 'tree-branch-item';
    details.open = depth < 2;
    this.detailsById.set(clade.id, details);

    const summary = document.createElement('summary');
    summary.appendChild(row);
    details.appendChild(summary);

    const childrenWrap = document.createElement('div');
    childrenWrap.className = 'tree-children';
    for (const child of clade.children) {
      childrenWrap.appendChild(this.renderClassicNode(child, depth + 1));
    }
    details.appendChild(childrenWrap);
    return details;
  }

  private renderFractalNode(nodeId: number, depth: number): HTMLElement {
    const data = this.fractalData!;
    const isLeaf = data.isLeaf(nodeId);
    const label = data.getDisplayName(nodeId);
    const color = data.getColorHex(nodeId);
    const leafCount = data.leafCounts[nodeId];

    const row = this.buildRow(
      nodeId,
      label,
      isLeaf,
      leafCount,
      color,
      () => this.callbacks.onSelectFractalNode(nodeId, true),
      () => this.callbacks.onSetFractalMrcaA(nodeId),
      () => this.callbacks.onSetFractalMrcaB(nodeId),
    );
    this.rowById.set(nodeId, row);

    if (isLeaf) {
      const leafWrap = document.createElement('div');
      leafWrap.className = 'tree-leaf-item';
      leafWrap.appendChild(row);
      return leafWrap;
    }

    const details = document.createElement('details');
    details.className = 'tree-branch-item';
    details.dataset.depth = String(depth);
    details.dataset.populated = '0';
    this.detailsById.set(nodeId, details);

    const summary = document.createElement('summary');
    summary.appendChild(row);
    details.appendChild(summary);

    const childrenWrap = document.createElement('div');
    childrenWrap.className = 'tree-children';
    details.appendChild(childrenWrap);

    details.addEventListener('toggle', () => {
      if (details.open) {
        this.populateFractalChildren(details, nodeId);
      }
    });

    if (depth < 2) {
      details.open = true;
      this.populateFractalChildren(details, nodeId);
    }

    return details;
  }

  private populateFractalChildren(details: HTMLDetailsElement, nodeId: number): void {
    if (!this.fractalData || details.dataset.populated === '1') return;
    details.dataset.populated = '1';

    const depth = Number.parseInt(details.dataset.depth ?? '0', 10);
    const childrenWrap = details.querySelector(':scope > .tree-children');
    if (!childrenWrap) return;

    for (const childId of this.fractalData.getChildren(nodeId)) {
      childrenWrap.appendChild(this.renderFractalNode(childId, depth + 1));
    }
  }

  private buildRow(
    id: number,
    label: string,
    isLeaf: boolean,
    leafCount: number,
    colorHex: string,
    onSelect: () => void,
    onPinA: () => void,
    onPinB: () => void,
  ): HTMLElement {
    const row = document.createElement('div');
    row.className = `tree-row ${isLeaf ? 'is-leaf' : 'is-branch'}`;
    row.dataset.cladeId = String(id);
    if (id === this.activeId) row.classList.add('active');
    if (id === this.mrcaAId) row.classList.add('mrca-a');
    if (id === this.mrcaBId) row.classList.add('mrca-b');

    const dot = document.createElement('span');
    dot.className = 'clade-dot';
    dot.style.background = colorHex;
    row.appendChild(dot);

    const nameBtn = document.createElement('button');
    nameBtn.type = 'button';
    nameBtn.className = 'tree-name-btn';
    nameBtn.textContent = label;
    nameBtn.title = label;
    nameBtn.addEventListener('click', (e) => {
      e.stopPropagation();
      onSelect();
    });
    row.appendChild(nameBtn);

    if (!isLeaf) {
      const count = document.createElement('span');
      count.className = 'tree-count';
      count.textContent = leafCount >= 1000 ? `${(leafCount / 1000).toFixed(1)}k` : String(leafCount);
      row.appendChild(count);
    }

    const actions = document.createElement('span');
    actions.className = 'row-mrca-btns';

    const btnA = document.createElement('button');
    btnA.type = 'button';
    btnA.className = 'mini-pin pin-a';
    btnA.textContent = 'A';
    btnA.title = 'Compare as Species/Clade A (MRCA)';
    btnA.addEventListener('click', (e) => {
      e.stopPropagation();
      onPinA();
    });

    const btnB = document.createElement('button');
    btnB.type = 'button';
    btnB.className = 'mini-pin pin-b';
    btnB.textContent = 'B';
    btnB.title = 'Compare as Species/Clade B (MRCA)';
    btnB.addEventListener('click', (e) => {
      e.stopPropagation();
      onPinB();
    });

    actions.append(btnA, btnB);
    row.appendChild(actions);
    return row;
  }

  private applyFilter(rawQuery: string): void {
    const q = rawQuery.trim().toLowerCase();

    if (this.fractalData && this.filterResultsWrap && this.fractalRootWrap) {
      if (!q) {
        this.filterResultsWrap.classList.add('hidden');
        this.fractalRootWrap.classList.remove('hidden');
        return;
      }

      const matches = this.fractalData.search(q, 50);
      this.filterResultsWrap.innerHTML = '';
      this.fractalRootWrap.classList.add('hidden');
      this.filterResultsWrap.classList.remove('hidden');

      if (matches.length === 0) {
        const empty = document.createElement('div');
        empty.className = 'drawer-sub';
        empty.textContent = 'No matching clades or species.';
        this.filterResultsWrap.appendChild(empty);
        return;
      }

      for (const id of matches) {
        const isLeaf = this.fractalData.isLeaf(id);
        const row = this.buildRow(
          id,
          this.fractalData.getDisplayName(id),
          isLeaf,
          this.fractalData.leafCounts[id],
          this.fractalData.getColorHex(id),
          () => this.callbacks.onSelectFractalNode(id, true),
          () => this.callbacks.onSetFractalMrcaA(id),
          () => this.callbacks.onSetFractalMrcaB(id),
        );
        this.filterResultsWrap.appendChild(row);
      }
      return;
    }

    if (!this.rootClade) return;

    const walk = (clade: Clade): boolean => {
      const selfMatches = !q || clade.name.toLowerCase().includes(q);
      let anyChildMatches = false;
      for (const child of clade.children) {
        if (walk(child)) anyChildMatches = true;
      }

      const visible = selfMatches || anyChildMatches;
      const row = this.rowById.get(clade.id);
      const det = this.detailsById.get(clade.id);

      if (det) {
        det.style.display = visible ? '' : 'none';
        if (q && anyChildMatches) det.open = true;
      } else if (row?.parentElement) {
        row.parentElement.style.display = visible ? '' : 'none';
      }

      return visible;
    };

    walk(this.rootClade);
  }
}
