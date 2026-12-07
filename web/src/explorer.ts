import { Clade, getAncestors } from './phylo';

export interface ExplorerCallbacks {
  onSelectClade: (clade: Clade, flyTo: boolean) => void;
  onSetMrcaA: (clade: Clade) => void;
  onSetMrcaB: (clade: Clade) => void;
}

export class CladeExplorer {
  private readonly rowById = new Map<number, HTMLElement>();
  private readonly detailsById = new Map<number, HTMLDetailsElement>();
  private activeId: number | null = null;
  private mrcaAId: number | null = null;
  private mrcaBId: number | null = null;
  private rootClade: Clade | null = null;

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
    this.rootClade = root;
    this.rowById.clear();
    this.detailsById.clear();
    this.activeId = null;
    this.mrcaAId = null;
    this.mrcaBId = null;
    this.filterInput.value = '';
    this.container.innerHTML = '';

    const el = this.renderNode(root, 0);
    this.container.appendChild(el);
  }

  public setSelected(clade: Clade | null): void {
    if (this.activeId !== null) {
      this.rowById.get(this.activeId)?.classList.remove('active');
    }
    this.activeId = clade?.id ?? null;

    if (!clade) return;

    // Expand every ancestor <details> so the selected node is visible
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

  public setMrcaPins(a: Clade | null, b: Clade | null): void {
    if (this.mrcaAId !== null) this.rowById.get(this.mrcaAId)?.classList.remove('mrca-a');
    if (this.mrcaBId !== null) this.rowById.get(this.mrcaBId)?.classList.remove('mrca-b');
    this.mrcaAId = a?.id ?? null;
    this.mrcaBId = b?.id ?? null;
    if (this.mrcaAId !== null) this.rowById.get(this.mrcaAId)?.classList.add('mrca-a');
    if (this.mrcaBId !== null) this.rowById.get(this.mrcaBId)?.classList.add('mrca-b');
  }

  private renderNode(clade: Clade, depth: number): HTMLElement {
    const isLeaf = clade.children.length === 0;
    const label = clade.name || (depth === 0 ? 'Root' : '(unnamed clade)');

    const row = document.createElement('div');
    row.className = `tree-row ${isLeaf ? 'is-leaf' : 'is-branch'}`;
    row.dataset.cladeId = String(clade.id);

    const dot = document.createElement('span');
    dot.className = 'clade-dot';
    dot.style.background = clade.groupColor;
    row.appendChild(dot);

    const nameBtn = document.createElement('button');
    nameBtn.type = 'button';
    nameBtn.className = 'tree-name-btn';
    nameBtn.textContent = label;
    nameBtn.title = label;
    nameBtn.addEventListener('click', (e) => {
      e.stopPropagation();
      this.callbacks.onSelectClade(clade, true);
    });
    row.appendChild(nameBtn);

    if (!isLeaf) {
      const count = document.createElement('span');
      count.className = 'tree-count';
      count.textContent = String(clade.leafCount);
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
      this.callbacks.onSetMrcaA(clade);
    });

    const btnB = document.createElement('button');
    btnB.type = 'button';
    btnB.className = 'mini-pin pin-b';
    btnB.textContent = 'B';
    btnB.title = 'Compare as Species/Clade B (MRCA)';
    btnB.addEventListener('click', (e) => {
      e.stopPropagation();
      this.callbacks.onSetMrcaB(clade);
    });

    actions.append(btnA, btnB);
    row.appendChild(actions);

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
      childrenWrap.appendChild(this.renderNode(child, depth + 1));
    }
    details.appendChild(childrenWrap);
    return details;
  }

  private applyFilter(rawQuery: string): void {
    if (!this.rootClade) return;
    const q = rawQuery.trim().toLowerCase();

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
