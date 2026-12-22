import { FractalTreeData } from './fractalData';
import { estimateFractalCousinship } from './cousinship';

export interface GuessRecord {
  guessId: number;
  guessName: string;
  mrcaId: number;
  mrcaName: string;
  mrcaDepth: number;
  distanceSteps: number;
  divergenceMa: number | null;
  cousinLabel: string | null;
  warmthEmoji: string;
  warmthClass: 'exact' | 'hot' | 'warm' | 'cool' | 'cold';
  isExact: boolean;
}

/**
 * 3D Visual Hot/Cold Guessing Engine (Metazooa-style).
 * Every guess lights up on the 3D tree and illuminates its shared MRCA branch
 * with the hidden target so players visually narrow down the exact bough!
 */
export class MetazooaGuessGame {
  public guesses: GuessRecord[] = [];
  public bestMrcaId: number | null = null;
  public bestMrcaDepth = -1;
  public bestDistance = Infinity;
  public won = false;

  public reset(): void {
    this.guesses = [];
    this.bestMrcaId = null;
    this.bestMrcaDepth = -1;
    this.bestDistance = Infinity;
    this.won = false;
  }

  public submitFractalGuess(
    data: FractalTreeData,
    guessId: number,
    targetId: number,
  ): { record: GuessRecord; duplicate: boolean } {
    const existing = this.guesses.find((g) => g.guessId === guessId);
    if (existing) {
      return { record: existing, duplicate: true };
    }

    const isExact = guessId === targetId;
    const mrcaRes = data.findMrca(guessId, targetId);
    const mrcaId = mrcaRes.mrca;
    const mrcaDepth = data.depths[mrcaId] ?? 0;
    const distanceSteps = isExact ? 0 : mrcaRes.pathToA.length + mrcaRes.pathToB.length;
    const divergenceMa = data.hasRealDates || data.distanceUnit === 'ma' ? data.getAgeMa(mrcaId) : null;

    let cousinLabel: string | null = null;
    if (!isExact && divergenceMa !== null && divergenceMa > 0 && data.unitLabel === 'species') {
      const c = estimateFractalCousinship(data, mrcaRes, guessId, targetId);
      if (c) cousinLabel = c.headline;
    }

    let warmthEmoji = '🟦';
    let warmthClass: GuessRecord['warmthClass'] = 'cold';
    if (isExact) {
      warmthEmoji = '🎯';
      warmthClass = 'exact';
    } else if (distanceSteps <= 4) {
      warmthEmoji = '🟩';
      warmthClass = 'hot';
    } else if (distanceSteps <= 8) {
      warmthEmoji = '🟨';
      warmthClass = 'warm';
    } else if (distanceSteps <= 14) {
      warmthEmoji = '🟧';
      warmthClass = 'cool';
    }

    const record: GuessRecord = {
      guessId,
      guessName: data.getFriendlyName(guessId),
      mrcaId,
      mrcaName: data.getFriendlyName(mrcaId),
      mrcaDepth,
      distanceSteps,
      divergenceMa,
      cousinLabel,
      warmthEmoji,
      warmthClass,
      isExact,
    };

    this.guesses.unshift(record);
    if (mrcaDepth > this.bestMrcaDepth || (mrcaDepth === this.bestMrcaDepth && distanceSteps < this.bestDistance)) {
      this.bestMrcaDepth = mrcaDepth;
      this.bestMrcaId = mrcaId;
      this.bestDistance = distanceSteps;
    }
    if (isExact) {
      this.won = true;
    }

    return { record, duplicate: false };
  }

  public getGuessedIds(): number[] {
    return this.guesses.map((g) => g.guessId);
  }

  public getChronologicalEmojis(): string[] {
    // guesses[] is newest-first; reverse for chronological Wordle grid
    return [...this.guesses]
      .reverse()
      .filter((g) => !g.isExact)
      .map((g) => g.warmthEmoji);
  }
}
