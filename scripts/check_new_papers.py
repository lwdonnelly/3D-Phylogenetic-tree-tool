#!/usr/bin/env python3
"""
Live Phylogenomic New-Paper Watcher (`scripts/check_new_papers.py`).

Queries open-access scientific APIs (OpenAlex + optional bioRxiv preprints) for recent
peer-reviewed phylogenomics discoveries across top evolutionary biology & genomics journals:
  - Endogenous retroviruses (ERVs), paleovirology, giant viruses & polydnaviruses
  - Horizontal gene transfer (HGT) across eukaryotes, plants, fungi & animals
  - Introgression, hybridization & reticulate evolution
  - Whole-genome duplications (WGDs) & paleopolyploidy
  - Incomplete lineage sorting (ILS), gene concordance (gCF) & rapid radiations

Automatically:
  1. Skips every DOI already present in `data/phylogenomic_events.json` or `web/src/sources.ts`
  2. Matches Latin genus/species & clade names directly against our 59k-species Mega Tree
     and 4-tree Virosphere so you immediately see which nodes already exist in the app!
  3. Suggests the best 3D visual layer (vine, spider web, shelf fungus, WGD burl, or ghost ILS)
  4. Optionally saves top candidates to `data/phylogenomic_candidates.json` for 1-step promotion
     via `python3 scripts/sync_phylogenomic_registry.py --add-doi <DOI>`.

Usage:
  python3 scripts/check_new_papers.py --days 365 --limit 12
  python3 scripts/check_new_papers.py --since 2025-01-01 --write-candidates
  python3 scripts/check_new_papers.py --category retrovirus --days 730
  python3 scripts/check_new_papers.py --include-preprints --days 90
"""

from __future__ import annotations

import argparse
import json
import re
import sys
import urllib.error
import urllib.parse
import urllib.request
from datetime import date, timedelta
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
REGISTRY_PATH = ROOT / "data" / "phylogenomic_events.json"
CANDIDATES_PATH = ROOT / "data" / "phylogenomic_candidates.json"
SOURCES_TS_PATH = ROOT / "web" / "src" / "sources.ts"
MEGA_TREE_PATH = ROOT / "web" / "public" / "data" / "phylogenomics-mega.fractal.json"
VIRO_TREE_PATH = ROOT / "web" / "public" / "data" / "virosphere.fractal.json"

USER_AGENT = "PhyloTree3D-PaperWatcher/1.0 (mailto:phylogenomics-watcher@example.org)"

TIER1_JOURNALS = {
    "nature",
    "science",
    "cell",
    "nature genetics",
    "nature ecology & evolution",
    "nature microbiology",
    "nature plants",
}

LAYER_HINTS = {
    "retrovirus": "🕷️ Viral Oak Bud + Gossamer Spider Web (or Virosphere)",
    "hgt": "🌿 Thorny Liana HGT Vine (or Shelf Fungus for Class II DNA TE)",
    "introgression": "🌿 Thorny Introgression / Hybrid Vine",
    "wgd": "🪵 Wooden WGD Bark Burl",
    "ils": "👻 3D Ghost ILS Cloudogram + Spanish Moss (gCF)",
}

# Common English words that accidentally match taxonomic names — exclude from text matching
STOP_TAXA = {
    "order", "class", "family", "genus", "species", "life", "root", "virus", "viruses",
    "animals", "plants", "fungi", "bacteria", "archaea", "eukaryotes", "birds", "fishes",
    "mammals", "insects", "snakes", "lizards", "frogs", "whales", "apes", "humans",
    "coffee", "rice", "wheat", "apple", "lemon", "orange", "potato", "maize", "oak",
    "canola", "turnip", "cabbage", "sunflower", "orchid", "fern", "moss", "kelp",
    "cancer", "iris", "boa", "cod", "gar", "bat", "rat", "cat", "dog", "fox", "pig",
    "cow", "bee", "ant", "fly", "bug", "owl", "jay", "tit", "auk", "emu", "moa",
}


def normalize_doi(raw: str | None) -> str:
    if not raw:
        return ""
    s = raw.strip()
    s = re.sub(r"^https?://(dx\.)?doi\.org/", "", s, flags=re.I)
    return s.strip().rstrip(".")


def load_known_dois(reg: dict) -> set[str]:
    known = {normalize_doi(d).lower() for d in reg.get("knownDois", []) if d}
    for e in reg.get("entries", []):
        c_doi = e.get("citation", {}).get("doi")
        if c_doi:
            known.add(normalize_doi(c_doi).lower())
    if SOURCES_TS_PATH.exists():
        src = SOURCES_TS_PATH.read_text(encoding="utf-8")
        for m in re.findall(r"https://doi\.org/([^'\"\s]+)", src):
            known.add(normalize_doi(m).lower())
    return known


def load_tree_taxon_index() -> tuple[dict[str, str], dict[str, str]]:
    """
    Returns (binomial_map, clade_map) mapping lowercase scientific names -> canonical name
    across our 59k-species Mega Tree and 4-tree Virosphere.
    """
    binomials: dict[str, str] = {}
    clades: dict[str, str] = {}
    for path in (MEGA_TREE_PATH, VIRO_TREE_PATH):
        if not path.exists():
            continue
        with open(path, "r", encoding="utf-8") as f:
            d = json.load(f)
        for nm in d.get("names", []):
            if not nm:
                continue
            clean = re.sub(r"\s*\([^)]*\)\s*", " ", nm).strip()
            low = clean.lower()
            if len(low) < 5 or low in STOP_TAXA:
                continue
            words = clean.split()
            if len(words) == 2 and words[0][0].isupper() and words[1][0].islower():
                binomials[low] = clean
            elif len(words) == 1 and words[0][0].isupper() and len(words[0]) >= 6:
                clades[low] = clean
    return binomials, clades


def match_taxa_in_text(text: str, binomials: dict[str, str], clades: dict[str, str]) -> list[str]:
    found: list[str] = []
    seen: set[str] = set()
    # 1. Exact Latin binomial scan (e.g., "Homo sapiens", "Anopheles gambiae")
    for m in re.finditer(r"\b([A-Z][a-z]{2,}\s+[a-z]{3,})\b", text):
        cand = m.group(1).lower()
        if cand in binomials and cand not in seen:
            seen.add(cand)
            found.append(binomials[cand])
    # 2. Exact higher-clade / genus scan (e.g., "Gnathostomata", "Neoaves", "Coronaviridae")
    for m in re.finditer(r"\b([A-Z][a-z]{5,})\b", text):
        cand = m.group(1).lower()
        if cand in clades and cand not in seen:
            seen.add(cand)
            found.append(clades[cand])
    return found[:8]


def reconstruct_abstract(inv_index: dict | None) -> str:
    if not inv_index or not isinstance(inv_index, dict):
        return ""
    pos_word: list[tuple[int, str]] = []
    for word, positions in inv_index.items():
        for pos in positions:
            pos_word.append((pos, word))
    pos_word.sort(key=lambda x: x[0])
    return " ".join(w for _, w in pos_word)


def format_openalex_authors(authorships: list[dict]) -> str:
    names = []
    for a in authorships or []:
        disp = (a.get("author") or {}).get("display_name") or ""
        if disp:
            names.append(disp.split()[-1])
    if not names:
        return "Unknown et al."
    if len(names) == 1:
        return names[0]
    if len(names) == 2:
        return f"{names[0]} & {names[1]}"
    return f"{names[0]} et al."


def fetch_json(url: str) -> dict:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=25) as resp:
        return json.loads(resp.read().decode("utf-8"))


def query_openalex(
    query: str,
    since_date: str,
    issns: list[str] | None,
    per_page: int = 25,
) -> list[dict]:
    filters = [
        f"from_publication_date:{since_date}",
        "type:article",
        "has_doi:true",
    ]
    if issns:
        filters.append("primary_location.source.issn:" + "|".join(issns))

    params = urllib.parse.urlencode(
        {
            "search": query,
            "filter": ",".join(filters),
            "sort": "relevance_score:desc",
            "per-page": str(per_page),
            "select": "id,doi,title,publication_year,publication_date,cited_by_count,primary_location,authorships,abstract_inverted_index",
        }
    )
    url = f"https://api.openalex.org/works?{params}"
    payload = fetch_json(url)
    return payload.get("results", [])


def query_biorxiv(since_date: str, end_date: str, max_results: int = 100) -> list[dict]:
    url = f"https://api.biorxiv.org/details/biorxiv/{since_date}/{end_date}/0"
    payload = fetch_json(url)
    out = []
    kw = re.compile(
        r"\b(phylogenom|endogenous retrovirus|horizontal gene transfer|introgression|whole-genome duplication|incomplete lineage sorting|paleovirolog|polydnavirus|giant virus)\b",
        re.I,
    )
    for item in (payload.get("collection") or [])[:max_results]:
        hay = f"{item.get('title', '')} {item.get('abstract', '')}"
        if kw.search(hay):
            out.append(item)
    return out


def classify_and_score(
    title: str,
    abstract: str,
    journal: str,
    cited_by: int,
    matched_taxa: list[str],
    default_category: str,
) -> tuple[str, float]:
    hay = f"{title} {abstract}".lower()
    cat_hits = {
        "retrovirus": len(
            re.findall(
                r"\b(endogenous retrovirus|herv|endogenous viral|paleovirolog|polydnavirus|syncytin|retrotransposon|retroviral|giant virus|virophage)\b",
                hay,
            )
        ),
        "hgt": len(
            re.findall(
                r"\b(horizontal gene transfer|lateral gene transfer|horizontally transferred|stolen gene|hgt)\b",
                hay,
            )
        ),
        "introgression": len(
            re.findall(
                r"\b(introgression|hybrid speciation|reticulate evolution|admixture|gene flow|hybrid swarm)\b",
                hay,
            )
        ),
        "wgd": len(
            re.findall(
                r"\b(whole-genome duplication|whole genome duplication|paleopolyploid|allopolyploid|polyploidization|wgd)\b",
                hay,
            )
        ),
        "ils": len(
            re.findall(
                r"\b(incomplete lineage sorting|gene concordance|gene tree discordance|rapid radiation|phylogenomic conflict|ils)\b",
                hay,
            )
        ),
    }

    best_cat = max(cat_hits, key=lambda k: cat_hits[k])
    if cat_hits[best_cat] == 0:
        best_cat = default_category

    # Penalize purely clinical/medical/oncology papers that happen to mention HERVs or HGT in cancer/AMR
    clinical_penalty = (
        18.0
        if re.search(
            r"\b(patient|clinical trial|tumor microenvironment|chemotherapy|carcinoma|melanoma|leukemia|metastasis|hospital|antibiotic resistance|carbapenem)\b",
            hay,
        )
        and not re.search(r"\b(phylogen|evolutionary|million years|clade|speciation|ancestor|divergence)\b", hay)
        else 0.0
    )

    score = 0.0
    score += cat_hits[best_cat] * 7.5
    score += sum(cat_hits.values()) * 2.0
    if re.search(r"\b(phylogenom|phylogen|evolution|speciation|ancestor|divergence|million years|domestication|co-option)\b", hay):
        score += 12.0
    if journal.lower() in TIER1_JOURNALS:
        score += 14.0
    elif journal:
        score += 6.0
    score += min(15.0, cited_by * 0.25)
    score += min(16.0, len(matched_taxa) * 3.5)
    score -= clinical_penalty
    return best_cat, round(score, 2)


def main() -> int:
    parser = argparse.ArgumentParser(description="Check OpenAlex/bioRxiv for new landmark phylogenomic papers")
    parser.add_argument("--days", type=int, default=365, help="Look back N days from today (default: 365)")
    parser.add_argument("--since", type=str, default=None, help="Explicit start date YYYY-MM-DD (overrides --days)")
    parser.add_argument("--category", type=str, default="all", help="Filter category: all|retrovirus|hgt|introgression|wgd|ils")
    parser.add_argument("--limit", type=int, default=12, help="Max top papers to display (default: 12)")
    parser.add_argument("--journal-all", action="store_true", help="Search all journals instead of tracked top journals")
    parser.add_argument("--include-preprints", action="store_true", help="Also scan recent bioRxiv preprints")
    parser.add_argument("--write-candidates", action="store_true", help="Save ranked candidates to data/phylogenomic_candidates.json")
    args = parser.parse_args()

    reg = json.loads(REGISTRY_PATH.read_text(encoding="utf-8"))
    known_dois = load_known_dois(reg)
    binomials, clades = load_tree_taxon_index()

    today = date.today()
    since_date = args.since or (today - timedelta(days=args.days)).isoformat()
    issns = None if args.journal_all else [j["issn"] for j in reg.get("meta", {}).get("trackedJournals", [])]
    queries = reg.get("meta", {}).get("searchQueries", [])
    if args.category != "all":
        queries = [q for q in queries if q["category"] == args.category]
        if not queries:
            print(f"Unknown category '{args.category}'", file=sys.stderr)
            return 1

    print(
        f"Scanning OpenAlex since {since_date} across "
        f"{'all journals' if args.journal_all else str(len(issns or [])) + ' tracked top journals'} "
        f"({len(known_dois)} known DOIs excluded)..."
    )

    by_doi: dict[str, dict] = {}
    for qspec in queries:
        cat = qspec["category"]
        try:
            works = query_openalex(qspec["query"], since_date, issns, per_page=20)
        except (urllib.error.URLError, TimeoutError, json.JSONDecodeError) as exc:
            print(f"  [warn] OpenAlex query '{cat}' failed: {exc}", file=sys.stderr)
            continue

        for w in works:
            doi = normalize_doi(w.get("doi"))
            if not doi:
                continue
            doi_low = doi.lower()
            if doi_low in known_dois:
                continue

            title = re.sub(r"\s+", " ", w.get("title") or "").strip()
            if not title:
                continue
            abstract = reconstruct_abstract(w.get("abstract_inverted_index"))
            src = ((w.get("primary_location") or {}).get("source") or {})
            journal = (src.get("display_name") or "").strip()
            year = str(w.get("publication_year") or "")
            pub_date = w.get("publication_date") or year
            cited = int(w.get("cited_by_count") or 0)
            authors = format_openalex_authors(w.get("authorships") or [])

            matched_taxa = match_taxa_in_text(f"{title} {abstract}", binomials, clades)
            best_cat, score = classify_and_score(title, abstract, journal, cited, matched_taxa, cat)

            cand = {
                "doi": doi,
                "url": f"https://doi.org/{doi}",
                "authors": authors,
                "year": year,
                "publicationDate": pub_date,
                "journal": journal,
                "title": title,
                "citedBy": cited,
                "category": best_cat,
                "suggestedLayer": LAYER_HINTS.get(best_cat, ""),
                "matchedTaxa": matched_taxa,
                "score": score,
                "isPreprint": False,
                "abstractSnippet": (abstract[:320] + "...") if len(abstract) > 320 else abstract,
            }
            if doi_low not in by_doi or cand["score"] > by_doi[doi_low]["score"]:
                by_doi[doi_low] = cand

    if args.include_preprints:
        print(f"Scanning bioRxiv preprints ({since_date} -> {today.isoformat()})...")
        try:
            preprints = query_biorxiv(since_date, today.isoformat())
            for item in preprints:
                doi = normalize_doi(item.get("doi"))
                if not doi or doi.lower() in known_dois or doi.lower() in by_doi:
                    continue
                title = re.sub(r"\s+", " ", item.get("title") or "").strip()
                abstract = re.sub(r"\s+", " ", item.get("abstract") or "").strip()
                matched_taxa = match_taxa_in_text(f"{title} {abstract}", binomials, clades)
                best_cat, score = classify_and_score(title, abstract, "bioRxiv", 0, matched_taxa, "introgression")
                by_doi[doi.lower()] = {
                    "doi": doi,
                    "url": f"https://doi.org/{doi}",
                    "authors": (item.get("authors") or "Unknown").split(";")[0].split(",")[0] + " et al.",
                    "year": (item.get("date") or "")[:4],
                    "publicationDate": item.get("date") or "",
                    "journal": "bioRxiv (Preprint)",
                    "title": title,
                    "citedBy": 0,
                    "category": best_cat,
                    "suggestedLayer": LAYER_HINTS.get(best_cat, ""),
                    "matchedTaxa": matched_taxa,
                    "score": round(score - 4.0, 2),
                    "isPreprint": True,
                    "abstractSnippet": (abstract[:320] + "...") if len(abstract) > 320 else abstract,
                }
        except (urllib.error.URLError, TimeoutError, json.JSONDecodeError) as exc:
            print(f"  [warn] bioRxiv query failed: {exc}", file=sys.stderr)

    ranked = sorted(by_doi.values(), key=lambda c: (c["score"], c["citedBy"], c["publicationDate"]), reverse=True)
    top = ranked[: args.limit]

    print(f"\nFound {len(ranked)} new candidate papers (showing top {len(top)}):\n")
    for idx, c in enumerate(top, 1):
        taxa_str = ", ".join(c["matchedTaxa"]) if c["matchedTaxa"] else "(no exact Mega/Viro taxon match — check clade or graft)"
        print(f"{idx:2d}. [{c['category'].upper()}] {c['title']}")
        print(f"    {c['authors']} ({c['publicationDate']}) · {c['journal']} · cited: {c['citedBy']} · score: {c['score']}")
        print(f"    DOI: {c['url']}")
        print(f"    Layer: {c['suggestedLayer']}")
        print(f"    Matched nodes in our trees: {taxa_str}")
        if c["abstractSnippet"]:
            print(f"    Snippet: {c['abstractSnippet'][:210]}...")
        print()

    if args.write_candidates:
        out_payload = {
            "generatedDate": today.isoformat(),
            "sinceDate": since_date,
            "totalFound": len(ranked),
            "candidates": top,
        }
        with open(CANDIDATES_PATH, "w", encoding="utf-8") as f:
            json.dump(out_payload, f, indent=2, ensure_ascii=False)
            f.write("\n")
        print(f"Saved top {len(top)} candidates to {CANDIDATES_PATH.relative_to(ROOT)}.")
        print("To promote any paper into the registry, run:")
        print("  python3 scripts/sync_phylogenomic_registry.py --add-doi <DOI>")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
