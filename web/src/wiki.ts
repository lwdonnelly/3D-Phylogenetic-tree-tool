export interface WikiSummary {
  title: string;
  description: string;
  extract: string;
  thumbnailUrl: string | null;
  pageUrl: string;
}

export type WikiContext =
  | 'dinosaur'
  | 'pterosaur'
  | 'trilobite'
  | 'dog'
  | 'yeast'
  | 'citrus'
  | 'script'
  | 'language'
  | 'word'
  | 'biology'
  | null;

interface ContextSpec {
  suffixes: string[];
  searchHint: string;
  positive: RegExp;
  negative?: RegExp;
}

const CONTEXT_SPECS: Record<Exclude<WikiContext, null>, ContextSpec> = {
  dinosaur: {
    suffixes: ['(dinosaur)', '(genus)'],
    searchHint: 'dinosaur',
    positive:
      /\b(dinosaur|dinosauria|theropod|sauropod|prosauropod|ornithischian|saurischian|ornithoscelida|ceratops|hadrosaur|ankylosaur|nodosaur|stegosaur|ornithopod|iguanodont|pachycephalosaur|tyrannosaur|dromaeosaur|troodont|spinosaur|allosaur|abelisaur|titanosaur|diplodoc|brachiosaur|maniraptora|coelurosaur|avialae|archosaur|herrerasaur|cretaceous|jurassic|triassic|mesozoic)\b/i,
    negative:
      /\b(pit viper|viperidae|venomous snake|suburb of|municipality|town in|village in|city in|commune in|surname|given name|mytholog|folklore|video game|album by|film directed|rock band|river in|programming language|software)\b/i,
  },
  pterosaur: {
    suffixes: ['(pterosaur)', '(genus)'],
    searchHint: 'pterosaur',
    positive:
      /\b(pterosaur|pterosauria|pterodactyl|azhdarch|rhamphorhynch|ornithocheir|pteranodon|tapejar|flying reptile|archosaur|cretaceous|jurassic|triassic|mesozoic)\b/i,
    negative: /\b(suburb of|municipality|surname|video game|album|film|band)\b/i,
  },
  trilobite: {
    suffixes: ['(trilobite)', '(genus)'],
    searchHint: 'trilobite',
    positive:
      /\b(trilobite|trilobita|arthropod|cambrian|ordovician|silurian|devonian|carboniferous|permian|paleozoic|palaeozoic|extinct genus)\b/i,
    negative: /\b(suburb of|municipality|surname|mytholog|video game|album|film|band|greek)\b/i,
  },
  dog: {
    suffixes: ['(dog)', '(dog breed)'],
    searchHint: 'dog breed',
    positive:
      /\b(dog|breed|canine|hound|terrier|spaniel|shepherd|mastiff|retriever|spitz|canis|puppy|herding|sighthound|scenthound)\b/i,
  },
  yeast: {
    suffixes: ['(yeast)', '(beer)'],
    searchHint: 'brewing yeast',
    positive:
      /\b(yeast|saccharomyces|beer|ale|lager|brewing|brewery|ferment|saison|trappist|kveik|wine|sake|fungus|fungi|strain)\b/i,
  },
  citrus: {
    suffixes: ['(fruit)', '(citrus)'],
    searchHint: 'citrus fruit',
    positive:
      /\b(citrus|fruit|hybrid|lime|lemon|orange|mandarin|tangerine|pomelo|citron|kumquat|grapefruit|yuzu|papeda|rutaceae|cultivar)\b/i,
  },
  script: {
    suffixes: ['script', 'alphabet'],
    searchHint: 'writing system',
    positive:
      /\b(script|alphabet|abjad|abugida|syllabary|writing system|hieroglyph|cuneiform|runes|runic|glyph|character|orthography|inscriptions)\b/i,
  },
  language: {
    suffixes: ['language'],
    searchHint: 'language',
    positive: /\b(language|languages|dialect|linguistic|spoken in|language family|macrolanguage)\b/i,
  },
  word: {
    suffixes: [],
    searchHint: 'etymology',
    positive: /./,
  },
  biology: {
    suffixes: ['(genus)', '(animal)'],
    searchHint: 'species',
    positive:
      /\b(species|genus|family|order|clade|subfamily|superfamily|phylum|class|animal|mammal|bird|reptile|amphibian|fish|shark|insect|arthropod|mollusk|mollusc|worm|fungus|plant|hominin|ape|primate|fossil|extinct|vertebrate|taxon|taxonomy|organism|evolution)\b/i,
    negative:
      /\b(album by|song by|film directed|television series|video game|municipality|suburb of|politician|footballer|actor|actress|rock band|software company)\b/i,
  },
};

const cache = new Map<string, WikiSummary | null>();

function normalizeQuery(name: string): string {
  // Strip parenthetical annotations added for UI display when querying Wikipedia
  return name
    .replace(/\s*\([^)]*\)\s*/g, ' ')
    .replace(/_/g, ' ')
    .replace(/\s+/g, ' ')
    .trim();
}

function summaryMatchesContext(summary: WikiSummary, context: WikiContext): boolean {
  if (!context || context === 'word') return true;
  const spec = CONTEXT_SPECS[context];
  const lead = `${summary.title} ${summary.description}`;
  // If the Wikidata short description itself clearly confirms the domain (e.g., "Extinct species of dinosaur"), accept immediately
  // so etymology sentences in the extract ("named after a creature in Romanian folklore") never cause false rejections.
  if (summary.description && spec.positive.test(lead)) {
    return true;
  }
  const firstSentence = summary.extract.split(/(?<=[.!?])\s+/)[0] ?? '';
  const leadCheck = `${lead} ${firstSentence}`;
  if (spec.negative && spec.negative.test(leadCheck)) {
    return false;
  }
  return spec.positive.test(`${lead} ${summary.extract}`);
}

function titleMatchesSubject(returnedTitle: string, query: string): boolean {
  const cleanTitle = returnedTitle.toLowerCase().replace(/\s*\([^)]*\)/g, '').trim();
  const cleanQuery = query.toLowerCase().trim();
  if (cleanTitle === cleanQuery) return true;
  if (cleanTitle.startsWith(cleanQuery) || cleanQuery.startsWith(cleanTitle)) return true;
  // First token match (e.g. genus name in "Tyrannosaurus rex" vs "Tyrannosaurus")
  const qFirst = cleanQuery.split(/\s+/)[0];
  const tFirst = cleanTitle.split(/\s+/)[0];
  return Boolean(qFirst && qFirst.length >= 3 && qFirst === tFirst);
}

async function fetchSummaryByTitle(
  title: string,
  signal: AbortSignal,
): Promise<WikiSummary | null> {
  const url = `https://en.wikipedia.org/api/rest_v1/page/summary/${encodeURIComponent(title)}`;
  const res = await fetch(url, {
    signal,
    headers: { Accept: 'application/json' },
  });
  if (!res.ok) return null;

  const data = (await res.json()) as {
    type?: string;
    title?: string;
    description?: string;
    extract?: string;
    thumbnail?: { source?: string };
    content_urls?: { desktop?: { page?: string } };
  };

  if (data.type === 'disambiguation' || !data.extract) {
    return null;
  }

  return {
    title: data.title ?? title,
    description: data.description ?? '',
    extract: data.extract,
    thumbnailUrl: data.thumbnail?.source ?? null,
    pageUrl:
      data.content_urls?.desktop?.page ??
      `https://en.wikipedia.org/wiki/${encodeURIComponent(data.title ?? title)}`,
  };
}

async function searchCandidateTitles(
  query: string,
  signal: AbortSignal,
  limit = 3,
): Promise<string[]> {
  const url =
    `https://en.wikipedia.org/w/api.php?action=query&list=search&format=json&origin=*&srlimit=${limit}&srsearch=${encodeURIComponent(query)}`;
  const res = await fetch(url, { signal });
  if (!res.ok) return [];
  const data = (await res.json()) as {
    query?: { search?: Array<{ title?: string }> };
  };
  return (data.query?.search ?? [])
    .map((item) => item.title)
    .filter((t): t is string => Boolean(t));
}

export async function fetchWikiSummary(
  cladeName: string,
  signal: AbortSignal,
  context: WikiContext = null,
): Promise<WikiSummary | null> {
  const clean = normalizeQuery(cladeName);
  if (!clean || clean === 'OROOT' || clean.toLowerCase().startsWith('test')) {
    return null;
  }

  const cacheKey = `${context ?? 'default'}|${clean}`;
  if (cache.has(cacheKey)) {
    return cache.get(cacheKey) ?? null;
  }

  const strictContext =
    context === 'dinosaur' ||
    context === 'pterosaur' ||
    context === 'trilobite' ||
    context === 'script' ||
    context === 'language';

  try {
    // 1. Direct lookup on bare title
    const direct = await fetchSummaryByTitle(clean, signal);
    if (direct && summaryMatchesContext(direct, context)) {
      cache.set(cacheKey, direct);
      return direct;
    }

    // 2. Try domain-specific disambiguation titles (e.g., "Minmi (dinosaur)", "Tawa (dinosaur)")
    if (context && context !== 'word') {
      const spec = CONTEXT_SPECS[context];
      for (const suffix of spec.suffixes) {
        const candidate = await fetchSummaryByTitle(`${clean} ${suffix}`, signal);
        if (candidate && summaryMatchesContext(candidate, context)) {
          cache.set(cacheKey, candidate);
          return candidate;
        }
      }

      // 3. Domain-scoped Wikipedia search
      const titles = await searchCandidateTitles(`${clean} ${spec.searchHint}`, signal, 4);
      for (const title of titles) {
        if (!titleMatchesSubject(title, clean)) continue;
        const candidate = await fetchSummaryByTitle(title, signal);
        if (candidate && summaryMatchesContext(candidate, context)) {
          cache.set(cacheKey, candidate);
          return candidate;
        }
      }
    }

    // 4. For non-strict contexts, fall back to general search or bare match if available
    if (!strictContext) {
      if (direct) {
        cache.set(cacheKey, direct);
        return direct;
      }
      const titles = await searchCandidateTitles(clean, signal, 2);
      for (const title of titles) {
        if (title.toLowerCase() === clean.toLowerCase()) continue;
        const candidate = await fetchSummaryByTitle(title, signal);
        if (candidate && summaryMatchesContext(candidate, context)) {
          cache.set(cacheKey, candidate);
          return candidate;
        }
      }
    }

    cache.set(cacheKey, null);
    return null;
  } catch (err) {
    if (err instanceof DOMException && err.name === 'AbortError') {
      throw err;
    }
    return null;
  }
}
