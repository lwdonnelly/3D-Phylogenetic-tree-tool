import { Clade, collectClades, findMrca, getAncestors } from './phylo';
import { FractalTreeData } from './fractalData';

export type QuestDifficulty = 'iconic' | 'all';

export interface QuestTarget {
  id: number;
  scientificName: string;
  /** Ordered ancestor IDs from root -> target (inclusive). */
  lineageIds: number[];
  /** Human-readable named ancestor chain. */
  lineageNames: string[];
}

export interface QuestProgress {
  onTrack: boolean;
  /** Number of forks/steps remaining down the right lineage (or total tree distance if off-track). */
  stepsRemaining: number;
  /** If off-track, how many steps up to backtrack to the divergence ancestor. */
  backtrackSteps: number;
  /** Name of the divergence ancestor to backtrack to when off-track. */
  divergenceName: string;
  /** If on-track, the next child branch ID along the path to the target. */
  nextCorrectChildId: number | null;
}

export interface QuestStats {
  elapsedSeconds: number;
  moves: number;
  wrongTurns: number;
  hintsUsed: number;
  score: number;
  streak: number;
}

/**
 * Curated recognizable species present in NCBI Vertebrata so "Iconic" mode
 * gives players fun, memorable animals with great Wikipedia photos & intuition.
 */
const ICONIC_VERTEBRATES = [
  'Homo sapiens',
  'Pan troglodytes',
  'Gorilla gorilla',
  'Orcinus orca',
  'Tursiops truncatus',
  'Balaenoptera musculus',
  'Megaptera novaeangliae',
  'Elephas maximus',
  'Loxodonta africana',
  'Mammuthus primigenius',
  'Panthera leo',
  'Panthera tigris',
  'Acinonyx jubatus',
  'Canis lupus',
  'Vulpes vulpes',
  'Ursus maritimus',
  'Ailuropoda melanoleuca',
  'Giraffa camelopardalis',
  'Hippopotamus amphibius',
  'Equus caballus',
  'Ornithorhynchus anatinus',
  'Phascolarctos cinereus',
  'Macropus giganteus',
  'Pongo pygmaeus',
  'Bradypus tridactylus',
  'Dasypus novemcinctus',
  'Falco peregrinus',
  'Aquila chrysaetos',
  'Haliaeetus leucocephalus',
  'Aptenodytes patagonicus',
  'Aptenodytes forsteri',
  'Struthio camelus',
  'Pavo cristatus',
  'Phoenicopterus roseus',
  'Bubo bubo',
  'Tyto alba',
  'Corvus corax',
  'Gallus gallus',
  'Anas platyrhynchos',
  'Varanus komodoensis',
  'Iguana iguana',
  'Anolis carolinensis',
  'Gekko gecko',
  'Chamaeleo calyptratus',
  'Python bivittatus',
  'Boa constrictor',
  'Ophiophagus hannah',
  'Crotalus adamanteus',
  'Alligator mississippiensis',
  'Crocodylus niloticus',
  'Gavialis gangeticus',
  'Chelonia mydas',
  'Dermochelys coriacea',
  'Chelydra serpentina',
  'Sphenodon punctatus',
  'Ambystoma mexicanum',
  'Dendrobates tinctorius',
  'Xenopus laevis',
  'Lithobates catesbeianus',
  'Salamandra salamandra',
  'Carcharodon carcharias',
  'Rhincodon typus',
  'Sphyrna mokarran',
  'Manta birostris',
  'Latimeria chalumnae',
  'Salmo salar',
  'Danio rerio',
  'Thunnus thynnus',
  'Amphiprion ocellaris',
  'Electrophorus electricus',
  'Acipenser oxyrinchus',
  'Petromyzon marinus',
];

export class AntQuestGame {
  public active = false;
  public won = false;
  public difficulty: QuestDifficulty = 'iconic';
  public target: QuestTarget | null = null;

  public startTimeMs = 0;
  public finishElapsedSeconds = 0;
  public moves = 0;
  public wrongTurns = 0;
  public hintsUsed = 0;
  public streak = 0;

  /** Currently hinted child branch ID at the ant's current fork (cleared when moving). */
  public hintedBranchId: number | null = null;

  private lastBranchId: number | null = null;
  private recentTargetIds: number[] = [];

  public buildTargetFromFractalId(data: FractalTreeData, chosenId: number): QuestTarget {
    this.rememberTarget(chosenId);
    return {
      id: chosenId,
      scientificName: data.names[chosenId] || data.getDisplayName(chosenId),
      lineageIds: data.getAncestors(chosenId),
      lineageNames: data.getNamedLineage(chosenId).map((x) => x.name),
    };
  }

  public pickRandomTargetFromFractal(data: FractalTreeData): QuestTarget | null {
    const pool: number[] = [];

    if (this.difficulty === 'iconic') {
      for (const name of ICONIC_VERTEBRATES) {
        const id = data.findExactByName(name);
        if (id !== null && data.isLeaf(id)) {
          pool.push(id);
        }
      }
    }

    if (pool.length === 0) {
      // Pick uniformly from all leaf species in the dataset
      for (let i = 0; i < data.nodeCount; i++) {
        if (data.isLeaf(i) && data.names[i].length > 0) {
          pool.push(i);
        }
      }
    }

    if (pool.length === 0) return null;

    const filtered = pool.filter((id) => !this.recentTargetIds.includes(id));
    const choices = filtered.length > 0 ? filtered : pool;
    const chosenId = choices[Math.floor(Math.random() * choices.length)];
    this.rememberTarget(chosenId);

    const lineageIds = data.getAncestors(chosenId);
    const lineageNames = data.getNamedLineage(chosenId).map((x) => x.name);

    return {
      id: chosenId,
      scientificName: data.names[chosenId],
      lineageIds,
      lineageNames,
    };
  }

  public pickRandomTargetFromClassic(root: Clade): QuestTarget | null {
    const leaves = collectClades(root).filter(
      (c) => c.children.length === 0 && c.name.length > 0,
    );
    if (leaves.length === 0) return null;

    const filtered = leaves.filter((c) => !this.recentTargetIds.includes(c.id));
    const choices = filtered.length > 0 ? filtered : leaves;
    const chosen = choices[Math.floor(Math.random() * choices.length)];
    this.rememberTarget(chosen.id);

    const ancestors = getAncestors(chosen);
    return {
      id: chosen.id,
      scientificName: chosen.name,
      lineageIds: ancestors.map((a) => a.id),
      lineageNames: ancestors.map((a) => a.name).filter((n) => n.length > 0),
    };
  }

  private rememberTarget(id: number): void {
    this.recentTargetIds.push(id);
    if (this.recentTargetIds.length > 15) this.recentTargetIds.shift();
  }

  public startRound(target: QuestTarget): void {
    this.active = true;
    this.won = false;
    this.target = target;
    this.startTimeMs = performance.now();
    this.finishElapsedSeconds = 0;
    this.moves = 0;
    this.wrongTurns = 0;
    this.hintsUsed = 0;
    this.hintedBranchId = null;
    this.lastBranchId = null;
  }

  public stop(): void {
    this.active = false;
    this.won = false;
    this.target = null;
    this.hintedBranchId = null;
    this.lastBranchId = null;
  }

  public getElapsedSeconds(): number {
    if (!this.active) return 0;
    if (this.won) return this.finishElapsedSeconds;
    return Math.max(0, (performance.now() - this.startTimeMs) / 1000);
  }

  public evaluateFractalProgress(
    data: FractalTreeData,
    currentBranchId: number,
  ): QuestProgress | null {
    if (!this.active || !this.target) return null;

    const targetIdxInPath = this.target.lineageIds.indexOf(currentBranchId);
    if (targetIdxInPath !== -1) {
      const stepsRemaining = this.target.lineageIds.length - 1 - targetIdxInPath;
      const nextCorrectChildId =
        stepsRemaining > 0 ? this.target.lineageIds[targetIdxInPath + 1] : null;
      return {
        onTrack: true,
        stepsRemaining,
        backtrackSteps: 0,
        divergenceName: data.getDisplayName(currentBranchId),
        nextCorrectChildId,
      };
    }

    const mrcaRes = data.findMrca(currentBranchId, this.target.id);
    return {
      onTrack: false,
      stepsRemaining: mrcaRes.pathToA.length + mrcaRes.pathToB.length,
      backtrackSteps: mrcaRes.pathToA.length,
      divergenceName: data.getDisplayName(mrcaRes.mrca),
      nextCorrectChildId: null,
    };
  }

  public evaluateClassicProgress(
    root: Clade,
    currentClade: Clade,
  ): QuestProgress | null {
    if (!this.active || !this.target) return null;

    const targetIdxInPath = this.target.lineageIds.indexOf(currentClade.id);
    if (targetIdxInPath !== -1) {
      const stepsRemaining = this.target.lineageIds.length - 1 - targetIdxInPath;
      const nextCorrectChildId =
        stepsRemaining > 0 ? this.target.lineageIds[targetIdxInPath + 1] : null;
      return {
        onTrack: true,
        stepsRemaining,
        backtrackSteps: 0,
        divergenceName: currentClade.name || 'Root',
        nextCorrectChildId,
      };
    }

    const targetClade = collectClades(root).find((c) => c.id === this.target!.id);
    if (!targetClade) return null;
    const mrcaRes = findMrca(currentClade, targetClade);
    return {
      onTrack: false,
      stepsRemaining: mrcaRes.pathToA.length + mrcaRes.pathToB.length,
      backtrackSteps: mrcaRes.pathToA.length,
      divergenceName: mrcaRes.mrca.name || 'Root',
      nextCorrectChildId: null,
    };
  }

  /**
   * Records a branch transition, counts wrong turns, and checks victory!
   * Returns `true` if this move won the round.
   */
  public recordBranchVisit(branchId: number, progress: QuestProgress | null): boolean {
    if (!this.active || this.won || !this.target) return false;
    if (branchId === this.lastBranchId) return false;

    const wasFirst = this.lastBranchId === null;
    const prevWasOnTrack =
      this.lastBranchId !== null && this.target.lineageIds.includes(this.lastBranchId);
    this.lastBranchId = branchId;
    this.hintedBranchId = null;

    if (!wasFirst) {
      this.moves++;
      if (prevWasOnTrack && progress && !progress.onTrack) {
        this.wrongTurns++;
      }
    }

    if (branchId === this.target.id) {
      this.won = true;
      this.finishElapsedSeconds = (performance.now() - this.startTimeMs) / 1000;
      this.streak++;
      return true;
    }

    return false;
  }

  public useHint(progress: QuestProgress | null): number | null {
    if (!this.active || this.won || !progress) return null;
    this.hintsUsed++;
    if (progress.onTrack && progress.nextCorrectChildId !== null) {
      this.hintedBranchId = progress.nextCorrectChildId;
      return progress.nextCorrectChildId;
    }
    return null;
  }

  public computeScore(): number {
    const secs = this.getElapsedSeconds();
    const raw =
      1000 -
      Math.round(secs * 3.5) -
      this.wrongTurns * 75 -
      this.hintsUsed * 120;
    return Math.max(100, raw);
  }

  public getStats(): QuestStats {
    return {
      elapsedSeconds: this.getElapsedSeconds(),
      moves: this.moves,
      wrongTurns: this.wrongTurns,
      hintsUsed: this.hintsUsed,
      score: this.computeScore(),
      streak: this.streak,
    };
  }
}

export function formatTimer(seconds: number): string {
  const whole = Math.max(0, Math.floor(seconds));
  const m = Math.floor(whole / 60);
  const s = whole % 60;
  return `${m}:${String(s).padStart(2, '0')}`;
}
