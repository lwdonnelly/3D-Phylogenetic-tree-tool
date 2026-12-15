export interface GeologicalPeriod {
  period: string;
  era: string;
  minMa: number;
  maxMa: number;
  color: string;
  /** Short evocative hint of Earth during this period. */
  tagline: string;
}

/**
 * International Chronostratigraphic Chart (ICS) periods spanning Vertebrate evolution.
 */
export const GEOLOGICAL_PERIODS: GeologicalPeriod[] = [
  { period: 'Quaternary', era: 'Cenozoic', minMa: 0, maxMa: 2.58, color: '#fef08a', tagline: 'Ice Ages & modern species' },
  { period: 'Neogene', era: 'Cenozoic', minMa: 2.58, maxMa: 23.03, color: '#fde047', tagline: 'Grasslands, apes & megafauna' },
  { period: 'Paleogene', era: 'Cenozoic', minMa: 23.03, maxMa: 66.0, color: '#fb923c', tagline: 'Mammal & bird radiation after K-Pg' },
  { period: 'Cretaceous', era: 'Mesozoic', minMa: 66.0, maxMa: 145.0, color: '#84cc16', tagline: 'Flowering plants & late dinosaurs' },
  { period: 'Jurassic', era: 'Mesozoic', minMa: 145.0, maxMa: 201.4, color: '#38bdf8', tagline: 'Giant dinosaurs & first birds' },
  { period: 'Triassic', era: 'Mesozoic', minMa: 201.4, maxMa: 251.9, color: '#c084fc', tagline: 'First mammals & early dinosaurs' },
  { period: 'Permian', era: 'Paleozoic', minMa: 251.9, maxMa: 298.9, color: '#f87171', tagline: 'Pangaea supercontinent & synapsids' },
  { period: 'Carboniferous', era: 'Paleozoic', minMa: 298.9, maxMa: 358.9, color: '#2dd4bf', tagline: 'Coal forests & first amniotes' },
  { period: 'Devonian', era: 'Paleozoic', minMa: 358.9, maxMa: 419.2, color: '#d97706', tagline: 'Age of Fishes & first tetrapods' },
  { period: 'Silurian', era: 'Paleozoic', minMa: 419.2, maxMa: 443.8, color: '#a7f3d0', tagline: 'Jawed vertebrates & land plants' },
  { period: 'Ordovician', era: 'Paleozoic', minMa: 443.8, maxMa: 485.4, color: '#34d399', tagline: 'Early armored marine vertebrates' },
  { period: 'Cambrian', era: 'Paleozoic', minMa: 485.4, maxMa: 541.0, color: '#10b981', tagline: 'Cambrian explosion & earliest chordates' },
  { period: 'Precambrian', era: 'Proterozoic', minMa: 541.0, maxMa: 4600, color: '#94a3b8', tagline: 'Deep ancient origins' },
];

export function getGeologicalPeriod(ageMa: number): GeologicalPeriod {
  const clamped = Math.max(0, ageMa);
  for (const p of GEOLOGICAL_PERIODS) {
    if (clamped < p.maxMa) return p;
  }
  return GEOLOGICAL_PERIODS[GEOLOGICAL_PERIODS.length - 1];
}

export function formatMa(ageMa: number): string {
  if (ageMa <= 0.05) return 'Present (0 Ma)';
  if (ageMa < 10) return `${ageMa.toFixed(1)} Ma`;
  return `${Math.round(ageMa)} Ma`;
}
