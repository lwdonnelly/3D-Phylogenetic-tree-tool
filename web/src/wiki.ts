export interface WikiSummary {
  title: string;
  description: string;
  extract: string;
  thumbnailUrl: string | null;
  pageUrl: string;
}

const cache = new Map<string, WikiSummary | null>();

function normalizeQuery(name: string): string {
  return name.replace(/_/g, ' ').replace(/\s+/g, ' ').trim();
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

async function searchBestTitle(query: string, signal: AbortSignal): Promise<string | null> {
  const url =
    `https://en.wikipedia.org/w/api.php?action=query&list=search&format=json&origin=*&srlimit=1&srsearch=${encodeURIComponent(query)}`;
  const res = await fetch(url, { signal });
  if (!res.ok) return null;
  const data = (await res.json()) as {
    query?: { search?: Array<{ title?: string }> };
  };
  return data.query?.search?.[0]?.title ?? null;
}

export async function fetchWikiSummary(
  cladeName: string,
  signal: AbortSignal,
): Promise<WikiSummary | null> {
  const clean = normalizeQuery(cladeName);
  if (!clean || clean === 'OROOT' || clean.toLowerCase().startsWith('test')) {
    return null;
  }

  if (cache.has(clean)) {
    return cache.get(clean) ?? null;
  }

  try {
    let summary = await fetchSummaryByTitle(clean, signal);
    if (!summary) {
      // Fallback: try genus name (first word) or Wikipedia search
      const bestTitle = await searchBestTitle(clean, signal);
      if (bestTitle && bestTitle.toLowerCase() !== clean.toLowerCase()) {
        summary = await fetchSummaryByTitle(bestTitle, signal);
      }
    }
    cache.set(clean, summary);
    return summary;
  } catch (err) {
    if (err instanceof DOMException && err.name === 'AbortError') {
      throw err;
    }
    return null;
  }
}
