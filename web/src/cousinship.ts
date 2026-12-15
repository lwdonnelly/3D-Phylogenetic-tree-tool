import { FractalMrcaResult, FractalTreeData } from './fractalData';

export interface CousinshipEstimate {
  /** Number of generations from MRCA along lineage A. */
  generationsA: number;
  /** Number of generations from MRCA along lineage B. */
  generationsB: number;
  /** Formatted compact generation counts for display. */
  generationsALabel: string;
  generationsBLabel: string;
  /** Cousin degree: min(gA, gB) - 1 (0 if direct ancestor/descendant). */
  cousinDegree: number;
  /** Generations removed: |gA - gB|. */
  timesRemoved: number;
  /** Formatted compact times removed (e.g. "7M" or "35,000"). */
  timesRemovedLabel: string;
  /** Typical generation time (years) at the MRCA and at tips A / B. */
  mrcaGenYr: number;
  endGenYrA: number;
  endGenYrB: number;
  /** Effective harmonic-mean generation length (years/gen) along each branch. */
  avgGenYrA: number;
  avgGenYrB: number;
  /** Elapsed Ma along each branch from MRCA to A and B. */
  deltaMaA: number;
  deltaMaB: number;
  nameA: string;
  nameB: string;
  mrcaName: string;
  /** True if one selected clade is an ancestor of the other. */
  isDirectAncestor: boolean;
  /** Human-readable headline, e.g. "~28-millionth cousins, ~7M times removed". */
  headline: string;
  /** Detailed breakdown for tooltip / subtitle. */
  detail: string;
}

/**
 * Typical generation length (average age of parents at reproduction, in years)
 * for major vertebrate and mammal clades, drawn from Pacifici et al. (2013),
 * Bird et al. (2020), and IUCN life-history summaries.
 */
const CLADE_GEN_YEARS: Record<string, number> = {
  // Primates (slowing markedly from Paleocene stem -> apes -> humans)
  Homo: 24,
  'Homo sapiens': 25,
  Pan: 19,
  Gorilla: 19,
  Pongo: 21,
  Homininae: 19,
  Hominidae: 18,
  Hylobatidae: 14,
  Hominoidea: 15,
  Cercopithecidae: 10,
  Catarrhini: 10,
  Platyrrhini: 7.5,
  Simiiformes: 7.5,
  Tarsiidae: 4.5,
  Strepsirrhini: 4.5,
  Lemuriformes: 5.5,
  Primates: 3.0,

  // Elephants, sea cows, whales & ungulates
  Elephas: 25,
  Loxodonta: 25,
  Mammuthus: 25,
  Elephantidae: 24,
  Proboscidea: 22,
  Sirenia: 18,
  Balaenidae: 28,
  Balaenopteridae: 22,
  Mysticeti: 22,
  Physeteridae: 24,
  Orcinus: 24,
  Delphinidae: 15,
  Odontoceti: 15,
  Cetacea: 15,
  Hippopotamidae: 14,
  Giraffidae: 12,
  Rhinocerotidae: 16,
  Equidae: 10,
  Perissodactyla: 10,
  Camelidae: 9,
  Bovidae: 6.5,
  Cervidae: 6.0,
  Suidae: 4.5,
  Artiodactyla: 6.0,

  // Carnivores
  Ursidae: 11,
  Phocidae: 10,
  Otariidae: 10,
  Odobenidae: 15,
  Pinnipedia: 10,
  Panthera: 7.0,
  Felidae: 5.0,
  Hyaenidae: 7.0,
  Canis: 3.8,
  Canidae: 3.5,
  Mustelidae: 3.0,
  Procyonidae: 3.5,
  Carnivora: 3.5,

  // Other mammals
  Monotremata: 8.0,
  Xenarthra: 6.0,
  Pholidota: 6.0,
  Diprotodontia: 6.0,
  Macropodidae: 6.5,
  Marsupialia: 3.0,
  Metatheria: 2.5,
  Chiroptera: 5.0,
  Lagomorpha: 2.0,
  Hystricomorpha: 3.0,
  Sciuridae: 2.2,
  Muridae: 0.55,
  Cricetidae: 0.65,
  Muroidea: 0.65,
  Rodentia: 1.4,
  Eulipotyphla: 1.2,
  Afrosoricida: 1.8,
  Macroscelidea: 1.6,
  Scandentia: 1.8,
  Afrotheria: 2.0,
  Laurasiatheria: 1.5,
  Euarchontoglires: 1.5,
  Boreoeutheria: 1.5,
  Eutheria: 1.5,
  Theria: 1.5,
  Mammalia: 1.5,

  // Birds
  Sphenisciformes: 11,
  Struthioniformes: 11,
  Accipitriformes: 10,
  Psittaciformes: 10,
  Procellariiformes: 15,
  Strigiformes: 6.5,
  Falconiformes: 6.0,
  Phoenicopteriformes: 12,
  Anseriformes: 5.5,
  Corvidae: 6.0,
  Galliformes: 3.0,
  Columbiformes: 3.5,
  Passeriformes: 2.5,
  Aves: 4.0,

  // Reptiles
  Testudines: 24,
  Crocodylia: 20,
  Sphenodontia: 35,
  Varanidae: 9.0,
  Boidae: 8.5,
  Pythonidae: 8.5,
  Serpentes: 4.5,
  Squamata: 3.2,
  Lepidosauria: 3.2,
  Archosauria: 6.0,
  Sauropsida: 3.5,

  // Amphibians
  Caudata: 4.5,
  Gymnophiona: 5.0,
  Anura: 2.5,
  Amphibia: 2.8,

  // Fishes & deep vertebrate stem
  Carcharodon: 26,
  Lamniformes: 22,
  Chondrichthyes: 16,
  Coelacanthiformes: 35,
  Latimeria: 35,
  Acipenseriformes: 22,
  Scombridae: 7.0,
  Salmonidae: 4.0,
  Danio: 0.6,
  Teleostei: 2.8,
  Actinopterygii: 3.0,
  Petromyzontiformes: 6.0,
  Amniota: 2.5,
  Tetrapoda: 2.5,
  Sarcopterygii: 2.8,
  Gnathostomata: 3.0,
  Vertebrata: 2.5,
};

/**
 * Looks up the best-matching typical generation length (in years) at `nodeId`
 * by walking upward to the nearest clade present in `CLADE_GEN_YEARS`.
 */
function lookupGenYears(data: FractalTreeData, nodeId: number): number {
  let cur = nodeId;
  while (cur >= 0) {
    const name = data.names[cur];
    if (name) {
      if (name in CLADE_GEN_YEARS) return CLADE_GEN_YEARS[name];
      // Check genus match for binomial species names like "Homo sapiens" -> "Homo"
      const spIdx = name.indexOf(' ');
      if (spIdx > 0) {
        const genus = name.slice(0, spIdx);
        if (genus in CLADE_GEN_YEARS) return CLADE_GEN_YEARS[genus];
      }
    }
    cur = data.parents[cur];
  }
  return 2.5;
}

/**
 * Integrates generations along a branch of duration `deltaMa` millions of years
 * whose generation time transitions linearly from `gStart` to `gEnd` years/gen.
 */
function integrateBranchGenerations(deltaMa: number, gStart: number, gEnd: number): number {
  if (deltaMa <= 0) return 0;
  const years = deltaMa * 1_000_000;
  const a = Math.max(0.25, gStart);
  const b = Math.max(0.25, gEnd);
  if (Math.abs(a - b) < 0.02) {
    return years / a;
  }
  // Exact integral of 1 / G(t) for linear G(t) from a to b is ln(b/a) / (b - a)
  return years * (Math.log(b / a) / (b - a));
}

function roundSignificant(n: number, digits = 2): number {
  if (n <= 0) return 0;
  if (n < 100) return Math.round(n);
  const pow = Math.pow(10, Math.floor(Math.log10(n)) - (digits - 1));
  return Math.round(n / pow) * pow;
}

function ordinalSuffix(n: number): string {
  const mod100 = n % 100;
  if (mod100 >= 11 && mod100 <= 13) return 'th';
  const mod10 = n % 10;
  if (mod10 === 1) return 'st';
  if (mod10 === 2) return 'nd';
  if (mod10 === 3) return 'rd';
  return 'th';
}

function formatCousinOrdinal(degree: number): string {
  if (degree <= 0) return 'siblings';
  if (degree >= 1_000_000_000) {
    const val = degree / 1_000_000_000;
    const str = val >= 10 ? Math.round(val).toString() : val.toFixed(1).replace(/\.0$/, '');
    return `~${str}-billionth cousins`;
  }
  if (degree >= 1_000_000) {
    const val = degree / 1_000_000;
    const str = val >= 10 ? Math.round(val).toString() : val.toFixed(1).replace(/\.0$/, '');
    return `~${str}-millionth cousins`;
  }
  if (degree >= 1_000) {
    const rounded = roundSignificant(degree, 2);
    return `~${rounded.toLocaleString()}th cousins`;
  }
  const exact = Math.round(degree);
  return `~${exact}${ordinalSuffix(exact)} cousins`;
}

function formatCompactGens(n: number): string {
  if (n >= 1_000_000_000) {
    const val = n / 1_000_000_000;
    return `${val >= 10 ? Math.round(val) : val.toFixed(1).replace(/\.0$/, '')}B`;
  }
  if (n >= 1_000_000) {
    const val = n / 1_000_000;
    return `${val >= 10 ? Math.round(val) : val.toFixed(1).replace(/\.0$/, '')}M`;
  }
  if (n >= 1_000) {
    return roundSignificant(n, 2).toLocaleString();
  }
  return String(Math.round(n));
}

function countLineageGenerations(
  data: FractalTreeData,
  mrcaId: number,
  pathDown: number[],
): number {
  let prevId = mrcaId;
  let prevAge = data.getAgeMa(mrcaId) ?? 0;
  let prevGenYr = lookupGenYears(data, mrcaId);
  let totalGens = 0;

  for (const nodeId of pathDown) {
    const curAge = data.getAgeMa(nodeId) ?? 0;
    const deltaMa = Math.max(0, prevAge - curAge);
    const curGenYr = lookupGenYears(data, nodeId);
    totalGens += integrateBranchGenerations(deltaMa, prevGenYr, curGenYr);
    prevId = nodeId;
    prevAge = curAge;
    prevGenYr = curGenYr;
  }

  // Fallback if node ages were equal on a tiny terminal step
  if (totalGens === 0 && pathDown.length > 0 && prevId !== mrcaId) {
    totalGens = pathDown.length;
  }
  return totalGens;
}

/**
 * Estimates genealogical cousinship ("~22-millionth cousins, ~14M times removed")
 * between any two nodes in a time-calibrated fractal tree by integrating clade-aware
 * generation lengths along both branches descending from their MRCA.
 */
export function estimateFractalCousinship(
  data: FractalTreeData,
  mrca: FractalMrcaResult,
  idA: number,
  idB: number,
): CousinshipEstimate | null {
  if (!data.hasDates() || mrca.divergenceMa === null) return null;
  if (idA === idB) {
    const name = data.getDisplayName(idA);
    const genYr = lookupGenYears(data, idA);
    return {
      generationsA: 0,
      generationsB: 0,
      generationsALabel: '0',
      generationsBLabel: '0',
      cousinDegree: 0,
      timesRemoved: 0,
      timesRemovedLabel: '0',
      mrcaGenYr: genYr,
      endGenYrA: genYr,
      endGenYrB: genYr,
      avgGenYrA: genYr,
      avgGenYrB: genYr,
      deltaMaA: 0,
      deltaMaB: 0,
      nameA: name,
      nameB: name,
      mrcaName: name,
      isDirectAncestor: true,
      headline: 'Same clade / species',
      detail: 'Select two different clades or species to compute cousinship.',
    };
  }

  const gA = countLineageGenerations(data, mrca.mrca, mrca.pathToA);
  const gB = countLineageGenerations(data, mrca.mrca, mrca.pathToB);

  const nameA = data.getDisplayName(idA);
  const nameB = data.getDisplayName(idB);
  const mrcaName = data.getDisplayName(mrca.mrca);
  const mrcaAge = data.getAgeMa(mrca.mrca) ?? 0;
  const ageA = data.getAgeMa(idA) ?? 0;
  const ageB = data.getAgeMa(idB) ?? 0;
  const deltaMaA = Math.max(0, mrcaAge - ageA);
  const deltaMaB = Math.max(0, mrcaAge - ageB);
  const mrcaGenYr = lookupGenYears(data, mrca.mrca);
  const endGenYrA = lookupGenYears(data, idA);
  const endGenYrB = lookupGenYears(data, idB);
  const avgGenYrA = gA > 0 ? (deltaMaA * 1_000_000) / gA : endGenYrA;
  const avgGenYrB = gB > 0 ? (deltaMaB * 1_000_000) / gB : endGenYrB;
  const generationsALabel = formatCompactGens(gA);
  const generationsBLabel = formatCompactGens(gB);

  if (mrca.pathToA.length === 0 || mrca.pathToB.length === 0) {
    const gap = Math.abs(gA - gB);
    const gapLabel = formatCompactGens(gap);
    const older = mrca.pathToA.length === 0 ? nameA : nameB;
    const younger = mrca.pathToA.length === 0 ? nameB : nameA;
    return {
      generationsA: gA,
      generationsB: gB,
      generationsALabel,
      generationsBLabel,
      cousinDegree: 0,
      timesRemoved: gap,
      timesRemovedLabel: gapLabel,
      mrcaGenYr,
      endGenYrA,
      endGenYrB,
      avgGenYrA,
      avgGenYrB,
      deltaMaA,
      deltaMaB,
      nameA,
      nameB,
      mrcaName,
      isDirectAncestor: true,
      headline: `Direct ancestor (~${gapLabel} generations)`,
      detail: `${older} is an ancestral clade ~${gapLabel} generations before ${younger}.`,
    };
  }

  const minG = Math.min(gA, gB);
  const cousinDegree = Math.max(0, minG - 1);
  const timesRemoved = Math.abs(gA - gB);
  const timesRemovedLabel = formatCompactGens(timesRemoved);

  const cousinText = formatCousinOrdinal(cousinDegree);
  const showRemoved = timesRemoved >= Math.max(100, minG * 0.06);
  const headline = showRemoved
    ? `${cousinText}, ~${timesRemovedLabel} times removed`
    : cousinText;

  const detail =
    `~${generationsALabel} generations to ${nameA} vs ` +
    `~${generationsBLabel} generations to ${nameB} since ${mrcaName} ` +
    `(clade-calibrated generation lengths)`;

  return {
    generationsA: gA,
    generationsB: gB,
    generationsALabel,
    generationsBLabel,
    cousinDegree,
    timesRemoved,
    timesRemovedLabel,
    mrcaGenYr,
    endGenYrA,
    endGenYrB,
    avgGenYrA,
    avgGenYrB,
    deltaMaA,
    deltaMaB,
    nameA,
    nameB,
    mrcaName,
    isDirectAncestor: false,
    headline,
    detail,
  };
}
