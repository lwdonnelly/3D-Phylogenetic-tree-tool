#!/usr/bin/env python3
"""
Unified Phylogenomic Registry Sync Pipeline (`scripts/sync_phylogenomic_registry.py`).

Reads `data/phylogenomic_events.json` as the single source of truth for new peer-reviewed
phylogenomic discoveries and:
  1. (Optional) Runs the base phylogenomic builders so every dataset is freshly generated
  2. Validates & applies all `status == "active"` entries (grafted taxa, node gCF/gloss updates,
     reticulation vines, viral/transposon integrations, WGD bark burls & ILS ghost cloudograms)
     to their target `web/public/data/<dataset>.fractal.json` files (100% idempotent)
  3. Auto-generates `web/src/generatedSources.ts` so every active paper automatically appears
     in the app's Sources tab AND as a direct DOI reading link in the 3D spotlight card!

Usage:
  python3 scripts/sync_phylogenomic_registry.py                 # Apply registry overlays + generate sources
  python3 scripts/sync_phylogenomic_registry.py --rebuild-base  # Run base builders first, then apply registry
  python3 scripts/sync_phylogenomic_registry.py --validate      # Dry-run taxon & schema validation only
  python3 scripts/sync_phylogenomic_registry.py --add-doi 10.1038/...  # Fetch CrossRef metadata & scaffold entry
"""

from __future__ import annotations

import argparse
import difflib
import json
import os
import re
import subprocess
import sys
import urllib.error
import urllib.parse
import urllib.request
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
REGISTRY_PATH = ROOT / "data" / "phylogenomic_events.json"
DATA_DIR = ROOT / "web" / "public" / "data"
GEN_SOURCES_PATH = ROOT / "web" / "src" / "generatedSources.ts"
INDEX_HTML_PATH = ROOT / "web" / "index.html"
RECENT_START_MARKER = "<!-- RECENT_STUDIES_START -->"
RECENT_END_MARKER = "<!-- RECENT_STUDIES_END -->"

BASE_BUILDERS = [
    "scripts/build_phylogenomics_tree.py",
    "scripts/build_extra_phylogenomics_trees.py",
    "scripts/build_new_study_phylogenomics.py",
    "scripts/build_phylogenomics_mega_tree.py",
    "scripts/build_virosphere_forest.py",
]


def load_registry() -> dict:
    with open(REGISTRY_PATH, "r", encoding="utf-8") as f:
        return json.load(f)


def save_registry(reg: dict) -> None:
    with open(REGISTRY_PATH, "w", encoding="utf-8") as f:
        json.dump(reg, f, indent=2, ensure_ascii=False)
        f.write("\n")


def normalize_doi(raw: str) -> str:
    s = raw.strip()
    s = re.sub(r"^https?://(dx\.)?doi\.org/", "", s, flags=re.I)
    return s.strip().rstrip(".")


def fetch_crossref_citation(doi: str) -> dict:
    clean = normalize_doi(doi)
    url = f"https://api.crossref.org/works/{urllib.parse.quote(clean, safe='')}"
    req = urllib.request.Request(
        url,
        headers={"User-Agent": "PhyloTree3D-Updater/1.0 (https://github.com/lwdonnelly/3D-Phylogenetic-tree-tool)"},
    )
    with urllib.request.urlopen(req, timeout=20) as resp:
        payload = json.loads(resp.read().decode("utf-8"))
    msg = payload.get("message", {})

    authors_list = msg.get("author", [])
    if not authors_list:
        authors_str = "Unknown et al."
    elif len(authors_list) == 1:
        authors_str = authors_list[0].get("family") or authors_list[0].get("name", "Unknown")
    elif len(authors_list) == 2:
        a0 = authors_list[0].get("family") or authors_list[0].get("name", "")
        a1 = authors_list[1].get("family") or authors_list[1].get("name", "")
        authors_str = f"{a0} & {a1}"
    else:
        a0 = authors_list[0].get("family") or authors_list[0].get("name", "Unknown")
        authors_str = f"{a0} et al."

    issued = (
        msg.get("published-print")
        or msg.get("published-online")
        or msg.get("issued")
        or {}
    )
    parts = issued.get("date-parts", [[""]])
    year_str = str(parts[0][0]) if parts and parts[0] else ""

    titles = msg.get("title", [])
    title = re.sub(r"\s+", " ", titles[0]).strip() if titles else clean

    containers = msg.get("container-title", [])
    journal = containers[0].strip() if containers else ""
    vol = msg.get("volume", "")
    issue = msg.get("issue", "")
    page = msg.get("page", "")
    venue_bits = [journal] if journal else []
    if vol:
        venue_bits.append(f"{vol}({issue})" if issue else vol)
    if page:
        venue_bits.append(f": {page}" if venue_bits else page)
    venue = " ".join(venue_bits).replace(" : ", ": ").strip()

    return {
        "authors": authors_str,
        "year": year_str,
        "title": title,
        "venue": venue or "Peer-Reviewed Publication",
        "doi": clean,
        "url": f"https://doi.org/{clean}",
        "note": "",
    }


def add_doi_scaffold(doi: str) -> int:
    reg = load_registry()
    clean = normalize_doi(doi)
    existing_dois = {normalize_doi(d).lower() for d in reg.get("knownDois", [])}
    for e in reg.get("entries", []):
        c_doi = e.get("citation", {}).get("doi")
        if c_doi:
            existing_dois.add(normalize_doi(c_doi).lower())

    if clean.lower() in existing_dois:
        print(f"DOI {clean} is already present in {REGISTRY_PATH.relative_to(ROOT)}.")
        return 0

    print(f"Fetching CrossRef metadata for DOI {clean}...")
    try:
        cit = fetch_crossref_citation(clean)
    except (urllib.error.URLError, TimeoutError, json.JSONDecodeError) as exc:
        print(f"Error fetching CrossRef metadata: {exc}", file=sys.stderr)
        return 1

    slug_author = re.sub(r"[^a-z0-9]+", "-", cit["authors"].split()[0].lower()).strip("-")
    slug_title = "-".join(re.findall(r"[a-z0-9]+", cit["title"].lower())[:3])
    entry_id = f"{slug_author}-{cit['year'] or 'paper'}-{slug_title}".strip("-")

    entry = {
        "id": entry_id,
        "status": "candidate",
        "addedDate": date.today().isoformat(),
        "datasets": ["phylogenomics-mega"],
        "citation": cit,
        "readingLink": {
            "pattern": slug_title.replace("-", " "),
            "wikiTitle": "",
            "paperLabel": f"{cit['authors']} {cit['year']} ({cit['venue'].split()[0] if cit['venue'] else 'DOI'})",
        },
        "nodeUpdates": [],
        "graftNodes": [],
        "reticulations": [],
        "viralIntegrations": [],
        "wgdEvents": [],
        "altTopologies": [],
    }

    reg.setdefault("entries", []).append(entry)
    if clean not in reg.setdefault("knownDois", []):
        reg["knownDois"].append(clean)
        reg["knownDois"] = sorted(set(reg["knownDois"]))
    save_registry(reg)
    print(
        f"Added candidate entry '{entry_id}' to {REGISTRY_PATH.relative_to(ROOT)}.\n"
        f"  Title:  {cit['title']}\n"
        f"  Source: {cit['authors']} ({cit['year']}) — {cit['venue']}\n"
        f"Fill in its vines/viralIntegrations/wgdEvents/altTopologies, set status='active', "
        f"then run `python3 scripts/sync_phylogenomic_registry.py`."
    )
    return 0


def build_name_lookup(data: dict) -> dict[str, int]:
    lookup: dict[str, int] = {}
    names = data.get("names", [])
    commons = data.get("commonNames") or []
    for idx, nm in enumerate(names):
        if nm:
            low = nm.strip().lower()
            if low not in lookup:
                lookup[low] = idx
    for idx, cn in enumerate(commons):
        if cn:
            for part in str(cn).split("|"):
                low = part.strip().lower()
                if low and low not in lookup:
                    lookup[low] = idx
    return lookup


def resolve_taxon(taxon_name: str, lookup: dict[str, int], dataset_key: str, entry_id: str) -> int:
    low = taxon_name.strip().lower()
    if low in lookup:
        return lookup[low]
    # Also allow prefix match before parentheticals like "Homo sapiens (Modern Human)"
    for k, idx in lookup.items():
        if k.startswith(low + " ("):
            return idx
    close = difflib.get_close_matches(low, list(lookup.keys()), n=5, cutoff=0.55)
    hint = f" Closest matches: {close}" if close else ""
    raise KeyError(
        f"[{entry_id}] Taxon '{taxon_name}' not found in dataset '{dataset_key}'.{hint}"
    )


def recompute_tree_metrics(data: dict) -> None:
    parents = data["parents"]
    n = len(parents)
    children = [[] for _ in range(n)]
    for i in range(1, n):
        p = parents[i]
        if p >= 0:
            children[p].append(i)

    order = [0]
    head = 0
    while head < len(order):
        u = order[head]
        head += 1
        for c in children[u]:
            order.append(c)

    leaf_counts = [0] * n
    for u in reversed(order):
        leaf_counts[u] = 1 if not children[u] else sum(leaf_counts[c] for c in children[u])

    data["leafCounts"] = leaf_counts
    data["nodeCount"] = n
    data["speciesCount"] = leaf_counts[0]

    if "ageMa" in data and "branchMa" in data:
        ages = data["ageMa"]
        branch_ma = [0.0] * n
        for i in range(1, n):
            p = parents[i]
            branch_ma[i] = round(max(0.05, float(ages[p]) - float(ages[i])), 3) if p >= 0 else 0.0
        data["branchMa"] = branch_ma


def apply_entry_to_dataset(entry: dict, dataset_key: str, data: dict) -> dict[str, int]:
    entry_id = entry["id"]
    lookup = build_name_lookup(data)
    stats = {"grafted": 0, "nodeUpdates": 0, "retics": 0, "virals": 0, "wgds": 0, "alts": 0}

    # 1. Graft any new species/clades cleanly
    grafted_any = False
    for g in entry.get("graftNodes", []):
        g_low = g["name"].strip().lower()
        if g_low in lookup:
            continue
        parent_id = resolve_taxon(g["parent"], lookup, dataset_key, entry_id)
        new_id = len(data["names"])
        data["names"].append(g["name"])
        data["ranks"].append(g.get("rank", "species"))
        data["parents"].append(parent_id)
        parent_color = data["colors"][parent_id] if parent_id < len(data["colors"]) else 0
        data["colors"].append(g.get("colorIdx", parent_color))
        if "ageMa" in data:
            data["ageMa"].append(float(g.get("ageMa", 0.0)))
        if "confidences" in data:
            data["confidences"].append(int(g.get("gcf", 95)))
        if "glosses" in data:
            data["glosses"].append(g.get("gloss", ""))
        if "commonNames" in data:
            data["commonNames"].append(g.get("commonName", ""))
        lookup[g_low] = new_id
        if g.get("commonName"):
            lookup[g["commonName"].strip().lower()] = new_id
        grafted_any = True
        stats["grafted"] += 1

    if grafted_any:
        recompute_tree_metrics(data)

    # 2. Node gCF / gloss updates
    for u in entry.get("nodeUpdates", []):
        nid = resolve_taxon(u["node"], lookup, dataset_key, entry_id)
        if "gcf" in u and "confidences" in data:
            data["confidences"][nid] = int(u["gcf"])
        if "gloss" in u and "glosses" in data:
            data["glosses"][nid] = u["gloss"]
        stats["nodeUpdates"] += 1

    # 3. Cellular reticulation thorny vines (deduplicated)
    retics = data.setdefault("reticulations", [])
    existing_retic_keys = {(r["from"], r["to"], r["label"].lower()) for r in retics}
    for r in entry.get("reticulations", []):
        from_id = resolve_taxon(r["from"], lookup, dataset_key, entry_id)
        to_id = resolve_taxon(r["to"], lookup, dataset_key, entry_id)
        key = (from_id, to_id, r["label"].lower())
        if key in existing_retic_keys:
            continue
        retics.append(
            {
                "from": from_id,
                "to": to_id,
                "kind": r["kind"],
                "label": r["label"],
                "percent": r.get("percent"),
                "ageMa": r.get("ageMa"),
                "summary": r["summary"],
            }
        )
        existing_retic_keys.add(key)
        stats["retics"] += 1

    # 4. Viral / Transposon integrations (deduplicated by id)
    virals = data.setdefault("viralIntegrations", [])
    existing_viral_ids = {v["id"] for v in virals}
    for v in entry.get("viralIntegrations", []):
        if v["id"] in existing_viral_ids:
            continue
        target_id = (
            resolve_taxon(v["target"], lookup, dataset_key, entry_id)
            if v.get("target") is not None
            else None
        )
        virals.append(
            {
                "id": v["id"],
                "name": v["name"],
                "commonName": v.get("commonName", v["name"]),
                "group": v.get("group", "Retroviridae"),
                "cladePath": v.get("cladePath", []),
                "kind": v["kind"],
                "target": target_id,
                "label": v["label"],
                "percent": v.get("percent"),
                "ageMa": v.get("ageMa"),
                "summary": v["summary"],
            }
        )
        existing_viral_ids.add(v["id"])
        stats["virals"] += 1

    # 5. WGD bark burls (deduplicated by node + label)
    wgds = data.setdefault("wgdEvents", [])
    existing_wgd_keys = {(w["node"], w["label"].lower()) for w in wgds}
    for w in entry.get("wgdEvents", []):
        nid = resolve_taxon(w["node"], lookup, dataset_key, entry_id)
        key = (nid, w["label"].lower())
        if key in existing_wgd_keys:
            continue
        wgds.append(
            {
                "node": nid,
                "label": w["label"],
                "ageMa": w.get("ageMa", 0.0),
                "summary": w["summary"],
            }
        )
        existing_wgd_keys.add(key)
        stats["wgds"] += 1

    # 6. 3D Ghost ILS cloudograms (deduplicated by node)
    alts = data.setdefault("altTopologies", [])
    existing_alt_nodes = {a["node"] for a in alts}
    for a in entry.get("altTopologies", []):
        nid = resolve_taxon(a["node"], lookup, dataset_key, entry_id)
        if nid in existing_alt_nodes:
            continue
        alt_branches = []
        for ab in a.get("alternatives", []):
            alt_branches.append(
                {
                    "from": resolve_taxon(ab["from"], lookup, dataset_key, entry_id),
                    "to": resolve_taxon(ab["to"], lookup, dataset_key, entry_id),
                    "pct": ab["pct"],
                    "label": ab["label"],
                }
            )
        alts.append(
            {
                "node": nid,
                "primaryPct": a["primaryPct"],
                "summary": a["summary"],
                "alternatives": alt_branches,
            }
        )
        existing_alt_nodes.add(nid)
        stats["alts"] += 1

    return stats


def html_escape(text: str) -> str:
    return (
        text.replace("&", "&amp;")
        .replace("<", "&lt;")
        .replace(">", "&gt;")
        .replace('"', "&quot;")
    )


def select_recent_entries(active_entries: list[dict], recent_date: str | None = None) -> tuple[str, list[dict]]:
    """
    Pick the batch of recent studies to populate the resetting 'Recent Studies' category.
    By default uses the newest `addedDate` among active entries so each monthly sync
    automatically replaces the previous batch while older studies stay permanently in
    the Mega / HGT / Plants / Overview trees.
    """
    dated = [e.get("addedDate", "") for e in active_entries if e.get("addedDate")]
    target_date = recent_date or (max(dated) if dated else date.today().isoformat())
    chosen: list[dict] = []
    for e in active_entries:
        if e.get("recent") is False:
            continue
        if e.get("recent") is True or e.get("addedDate") == target_date:
            chosen.append(e)
    return target_date, chosen


def infer_recent_root_id(entry: dict, data: dict, lookup: dict[str, int], ds_key: str) -> int:
    """Resolve explicit `recentTree.root` or infer the best focused clade LCA for the study."""
    rt = entry.get("recentTree") or {}
    if rt.get("root"):
        return resolve_taxon(rt["root"], lookup, ds_key, entry["id"])

    # Gather all taxon IDs referenced by this entry
    ref_ids: list[int] = []
    for u in entry.get("nodeUpdates", []):
        ref_ids.append(resolve_taxon(u["node"], lookup, ds_key, entry["id"]))
    for r in entry.get("reticulations", []):
        ref_ids.append(resolve_taxon(r["from"], lookup, ds_key, entry["id"]))
        ref_ids.append(resolve_taxon(r["to"], lookup, ds_key, entry["id"]))
    for v in entry.get("viralIntegrations", []):
        if v.get("target"):
            ref_ids.append(resolve_taxon(v["target"], lookup, ds_key, entry["id"]))
    for w in entry.get("wgdEvents", []):
        ref_ids.append(resolve_taxon(w["node"], lookup, ds_key, entry["id"]))
    for a in entry.get("altTopologies", []):
        ref_ids.append(resolve_taxon(a["node"], lookup, ds_key, entry["id"]))
    for g in entry.get("graftNodes", []):
        ref_ids.append(resolve_taxon(g["name"], lookup, ds_key, entry["id"]))

    if not ref_ids:
        return 0

    parents = data["parents"]

    def ancestors_chain(nid: int) -> list[int]:
        chain = []
        cur = nid
        while cur >= 0:
            chain.append(cur)
            cur = parents[cur]
        return list(reversed(chain))

    common = ancestors_chain(ref_ids[0])
    for nid in ref_ids[1:]:
        ch = ancestors_chain(nid)
        k = 0
        while k < len(common) and k < len(ch) and common[k] == ch[k]:
            k += 1
        common = common[:k]
    lca = common[-1] if common else 0

    # Ensure the carved tree has enough sibling context (>= 4 leaves) when possible
    leaf_counts = data.get("leafCounts", [])
    while lca > 0 and parents[lca] >= 0 and leaf_counts and leaf_counts[lca] < 4:
        parent_lc = leaf_counts[parents[lca]]
        if parent_lc > 120:
            break
        lca = parents[lca]
    return lca


def extract_study_subtree(entry: dict, source_data: dict, source_ds_key: str) -> dict:
    """
    Carve a focused, standalone 3D phylogenomic tree rooted at this study's clade
    with ONLY this study's phylogenomic overlays (vines, shelf fungi, WGD burls, ILS).
    """
    lookup = build_name_lookup(source_data)
    root_id = infer_recent_root_id(entry, source_data, lookup, source_ds_key)

    parents = source_data["parents"]
    n_src = len(parents)
    children: list[list[int]] = [[] for _ in range(n_src)]
    for i in range(1, n_src):
        p = parents[i]
        if p >= 0:
            children[p].append(i)

    # BFS collect subtree rooted at root_id
    old_ids: list[int] = [root_id]
    head = 0
    while head < len(old_ids):
        u = old_ids[head]
        head += 1
        for c in children[u]:
            old_ids.append(c)

    id_map = {old: new for new, old in enumerate(old_ids)}
    palette = source_data.get("palette") or [
        "#579961", "#3a7bd5", "#47a896", "#c97a3a", "#8b5cf6", "#d95b7a", "#38a3d1", "#a89b32"
    ]

    new_names = [source_data["names"][o] for o in old_ids]
    new_parents = [-1] + [id_map[parents[o]] for o in old_ids[1:]]
    new_colors = [source_data["colors"][o] for o in old_ids]

    # If the carved clade is monochrome, color its top-level sub-clades distinctly for 3D clarity
    if len(set(new_colors)) <= 1 and len(old_ids) > 2:
        root_kids = [c for c in range(1, len(old_ids)) if new_parents[c] == 0]
        if len(root_kids) == 2:
            grandkids = [c for c in range(1, len(old_ids)) if new_parents[c] in root_kids]
            seed_nodes = grandkids if len(grandkids) >= 3 else root_kids
        else:
            seed_nodes = root_kids
        seed_col = {nid: idx % len(palette) for idx, nid in enumerate(seed_nodes)}
        new_colors = [0] * len(old_ids)
        for nid in range(1, len(old_ids)):
            new_colors[nid] = seed_col.get(nid, new_colors[new_parents[nid]])

    cit = entry.get("citation") or {}
    rt = entry.get("recentTree") or {}
    title = rt.get("title") or cit.get("title") or entry["id"]
    source_str = (
        f"{cit.get('authors', '')} ({cit.get('year', '')}), {cit.get('venue', '')}"
        + (f" — doi:{cit['doi']}" if cit.get("doi") else "")
    ).strip(" ,—")

    sub: dict = {
        "version": 1,
        "title": title,
        "source": source_str or source_data.get("source", ""),
        "unitLabel": source_data.get("unitLabel", "species"),
        "speciesCount": 0,
        "nodeCount": len(old_ids),
        "palette": palette,
        "names": new_names,
        "parents": new_parents,
        "colors": new_colors,
        "leafCounts": [0] * len(old_ids),
        "isPhylogenomic": True,
        "reticulations": [],
        "viralIntegrations": [],
        "wgdEvents": [],
        "altTopologies": [],
    }
    if "ranks" in source_data:
        sub["ranks"] = [source_data["ranks"][o] for o in old_ids]
    if "ageMa" in source_data:
        sub["ageMa"] = [source_data["ageMa"][o] for o in old_ids]
        sub["branchMa"] = [0.0] * len(old_ids)
    elif "branchMa" in source_data:
        sub["branchMa"] = [0.0] + [source_data["branchMa"][o] for o in old_ids[1:]]
    if "confidences" in source_data:
        sub["confidences"] = [source_data["confidences"][o] for o in old_ids]
    if "glosses" in source_data:
        sub["glosses"] = [source_data["glosses"][o] for o in old_ids]
    if "commonNames" in source_data:
        sub["commonNames"] = [source_data["commonNames"][o] for o in old_ids]

    recompute_tree_metrics(sub)

    # Apply ONLY this study's phylogenomic overlays onto the carved subtree
    sub_lookup = build_name_lookup(sub)
    for r in entry.get("reticulations", []):
        f_id = resolve_taxon(r["from"], sub_lookup, f"recent-{entry['id']}", entry["id"])
        t_id = resolve_taxon(r["to"], sub_lookup, f"recent-{entry['id']}", entry["id"])
        sub["reticulations"].append(
            {
                "from": f_id,
                "to": t_id,
                "kind": r["kind"],
                "label": r["label"],
                "percent": r.get("percent"),
                "ageMa": r.get("ageMa"),
                "summary": r["summary"],
            }
        )
    for v in entry.get("viralIntegrations", []):
        t_id = (
            resolve_taxon(v["target"], sub_lookup, f"recent-{entry['id']}", entry["id"])
            if v.get("target") is not None
            else None
        )
        sub["viralIntegrations"].append(
            {
                "id": v["id"],
                "name": v["name"],
                "commonName": v.get("commonName", v["name"]),
                "group": v.get("group", "Class II DNA Transposons"),
                "cladePath": v.get("cladePath", []),
                "kind": v["kind"],
                "target": t_id,
                "label": v["label"],
                "percent": v.get("percent"),
                "ageMa": v.get("ageMa"),
                "summary": v["summary"],
            }
        )
    for w in entry.get("wgdEvents", []):
        nid = resolve_taxon(w["node"], sub_lookup, f"recent-{entry['id']}", entry["id"])
        sub["wgdEvents"].append(
            {
                "node": nid,
                "label": w["label"],
                "ageMa": w.get("ageMa", 0.0),
                "summary": w["summary"],
            }
        )
    for a in entry.get("altTopologies", []):
        nid = resolve_taxon(a["node"], sub_lookup, f"recent-{entry['id']}", entry["id"])
        sub["altTopologies"].append(
            {
                "node": nid,
                "primaryPct": a["primaryPct"],
                "summary": a["summary"],
                "alternatives": [
                    {
                        "from": resolve_taxon(ab["from"], sub_lookup, f"recent-{entry['id']}", entry["id"]),
                        "to": resolve_taxon(ab["to"], sub_lookup, f"recent-{entry['id']}", entry["id"]),
                        "pct": ab["pct"],
                        "label": ab["label"],
                    }
                    for ab in a.get("alternatives", [])
                ],
            }
        )

    return sub


def update_recent_studies_html(batch_date: str, recent_specs: list[tuple[str, str]]) -> None:
    if not INDEX_HTML_PATH.exists():
        return
    html = INDEX_HTML_PATH.read_text(encoding="utf-8")
    start = html.find(RECENT_START_MARKER)
    end = html.find(RECENT_END_MARKER)
    if start == -1 or end == -1 or end < start:
        print(
            f"Warning: {RECENT_START_MARKER}/{RECENT_END_MARKER} markers not found in web/index.html.",
            file=sys.stderr,
        )
        return

    group_label = f"Recent Studies ({batch_date} Sync — {len(recent_specs)} New Trees)"
    option_lines = [
        f'              <option value="{html_escape(url)}">{html_escape(label)}</option>'
        for url, label in recent_specs
    ]
    block = (
        f"{RECENT_START_MARKER}\n"
        f'            <optgroup label="{html_escape(group_label)}">\n'
        + ("\n".join(option_lines) + "\n" if option_lines else "")
        + "            </optgroup>\n"
        + f"            {RECENT_END_MARKER}"
    )
    updated = html[:start] + block + html[end + len(RECENT_END_MARKER) :]
    INDEX_HTML_PATH.write_text(updated, encoding="utf-8")
    print(f"Updated {INDEX_HTML_PATH.relative_to(ROOT)}: '{group_label}'")


def sync_recent_studies(
    active_entries: list[dict],
    synced_datasets: dict[str, dict],
    recent_date: str | None = None,
    validate_only: bool = False,
) -> list[tuple[str, dict]]:
    """
    Reset `web/public/data/recent-*.fractal.json` and build one focused standalone tree
    for every study in the latest sync batch. Returns `(dataset_url, entry)` pairs for sources.
    """
    batch_date, recent_entries = select_recent_entries(active_entries, recent_date)
    if not validate_only:
        removed = 0
        for stale in DATA_DIR.glob("recent-*.fractal.json"):
            stale.unlink()
            removed += 1
        if removed:
            print(f"Reset Recent Studies: removed {removed} previous recent-*.fractal.json file(s)")

    recent_specs: list[tuple[str, str]] = []
    recent_source_pairs: list[tuple[str, dict]] = []

    for entry in recent_entries:
        rt = entry.get("recentTree") or {}
        src_ds = rt.get("sourceDataset") or (entry.get("datasets") or ["phylogenomics-mega"])[0]
        if src_ds not in synced_datasets:
            ds_path = DATA_DIR / f"{src_ds}.fractal.json"
            with open(ds_path, "r", encoding="utf-8") as f:
                synced_datasets[src_ds] = json.load(f)

        sub = extract_study_subtree(entry, synced_datasets[src_ds], src_ds)
        slug = f"recent-{entry['id']}"
        ds_url = f"/data/{slug}.fractal.json"
        cit = entry.get("citation") or {}
        short_label = rt.get("label") or f"{sub['title']} ({cit.get('authors', '')} {cit.get('year', '')})".strip()
        full_label = f"{short_label} — {sub['speciesCount']} {sub['unitLabel']}"

        if validate_only:
            print(
                f"[VALID RECENT] {slug}: {sub['speciesCount']} {sub['unitLabel']} "
                f"({len(sub['reticulations'])} vines, {len(sub['viralIntegrations'])} TE/viral, "
                f"{len(sub['wgdEvents'])} WGDs, {len(sub['altTopologies'])} ILS)"
            )
        else:
            out_path = DATA_DIR / f"{slug}.fractal.json"
            with open(out_path, "w", encoding="utf-8") as f:
                json.dump(sub, f, separators=(",", ":"))
            print(
                f"Built {out_path.relative_to(ROOT)}: {sub['speciesCount']} {sub['unitLabel']} "
                f"({len(sub['reticulations'])} vines, {len(sub['viralIntegrations'])} TE/viral, "
                f"{len(sub['wgdEvents'])} WGDs, {len(sub['altTopologies'])} ILS)"
            )

        recent_specs.append((ds_url, full_label))
        recent_source_pairs.append((ds_url, entry))

    if not validate_only:
        update_recent_studies_html(batch_date, recent_specs)

    return recent_source_pairs


def generate_sources_ts(
    active_entries: list[dict],
    recent_source_pairs: list[tuple[str, dict]] | None = None,
) -> None:
    by_dataset: dict[str, list[dict]] = {}
    event_links: list[dict] = []

    def make_clean_cit(cit: dict) -> dict:
        return {
            "authors": cit.get("authors", ""),
            "year": str(cit.get("year", "")),
            "title": cit.get("title", ""),
            "venue": cit.get("venue", ""),
            "note": cit.get("note") or None,
            "url": cit.get("url") or (f"https://doi.org/{cit['doi']}" if cit.get("doi") else None),
        }

    for e in active_entries:
        cit = e.get("citation")
        if cit:
            clean_cit = make_clean_cit(cit)
            for ds in e.get("datasets", []):
                ds_url = f"/data/{ds}.fractal.json"
                by_dataset.setdefault(ds_url, []).append(clean_cit)

        rl = e.get("readingLink")
        if rl and rl.get("pattern"):
            paper_url = (cit or {}).get("url") or (
                f"https://doi.org/{cit['doi']}" if (cit or {}).get("doi") else None
            )
            event_links.append(
                {
                    "pattern": rl["pattern"],
                    "wikiTitle": rl.get("wikiTitle") or None,
                    "paperLabel": rl.get("paperLabel") or None,
                    "paperUrl": paper_url,
                }
            )

    for ds_url, e in recent_source_pairs or []:
        cit = e.get("citation")
        if cit:
            by_dataset.setdefault(ds_url, []).append(make_clean_cit(cit))

    lines = [
        "// AUTO-GENERATED by scripts/sync_phylogenomic_registry.py from data/phylogenomic_events.json",
        "// Do not edit by hand — edit data/phylogenomic_events.json and re-run the sync script.",
        "",
        "import type { SourceCitation } from './sources';",
        "",
        "export interface GeneratedEventLinkSpec {",
        "  pattern: RegExp;",
        "  wikiTitle?: string;",
        "  paperLabel?: string;",
        "  paperUrl?: string;",
        "}",
        "",
        "export const REGISTRY_DATASET_CITATIONS: Record<string, SourceCitation[]> = {",
    ]

    for ds_url, cits in sorted(by_dataset.items()):
        lines.append(f"  {json.dumps(ds_url)}: [")
        for c in cits:
            obj = {k: v for k, v in c.items() if v is not None}
            lines.append(f"    {json.dumps(obj, ensure_ascii=False)},")
        lines.append("  ],")
    lines.append("};")
    lines.append("")
    lines.append("export const REGISTRY_EVENT_LINKS: GeneratedEventLinkSpec[] = [")
    for link in event_links:
        pat_escaped = link["pattern"].replace("/", "\\/")
        parts = [f"pattern: /{pat_escaped}/i"]
        if link["wikiTitle"]:
            parts.append(f"wikiTitle: {json.dumps(link['wikiTitle'], ensure_ascii=False)}")
        if link["paperLabel"]:
            parts.append(f"paperLabel: {json.dumps(link['paperLabel'], ensure_ascii=False)}")
        if link["paperUrl"]:
            parts.append(f"paperUrl: {json.dumps(link['paperUrl'], ensure_ascii=False)}")
        lines.append("  { " + ", ".join(parts) + " },")
    lines.append("];")
    lines.append("")

    with open(GEN_SOURCES_PATH, "w", encoding="utf-8") as f:
        f.write("\n".join(lines))
    print(
        f"Generated {GEN_SOURCES_PATH.relative_to(ROOT)}: "
        f"{sum(len(v) for v in by_dataset.values())} citations, {len(event_links)} event links"
    )


def main() -> int:
    parser = argparse.ArgumentParser(description="Sync data/phylogenomic_events.json into datasets and sources.ts")
    parser.add_argument("--rebuild-base", action="store_true", help="Run all base Python tree builders before applying registry")
    parser.add_argument("--validate", action="store_true", help="Validate registry taxa without writing datasets")
    parser.add_argument("--add-doi", type=str, default=None, help="Fetch CrossRef metadata for a DOI and add a candidate entry")
    parser.add_argument("--recent-date", type=str, default=None, help="Override batch addedDate for the resetting Recent Studies category (default: latest addedDate)")
    args = parser.parse_args()

    if args.add_doi:
        return add_doi_scaffold(args.add_doi)

    if args.rebuild_base and not args.validate:
        for script in BASE_BUILDERS:
            print(f"Running {script}...")
            subprocess.run([sys.executable, str(ROOT / script)], check=True, cwd=str(ROOT))

    reg = load_registry()
    active_entries = [e for e in reg.get("entries", []) if e.get("status") == "active"]
    print(f"Loaded registry: {len(reg.get('entries', []))} total entries, {len(active_entries)} active")

    # Group active entries by dataset key
    by_dataset: dict[str, list[dict]] = {}
    for entry in active_entries:
        for ds in entry.get("datasets", []):
            by_dataset.setdefault(ds, []).append(entry)

    synced_datasets: dict[str, dict] = {}
    for ds_key, entries in sorted(by_dataset.items()):
        ds_path = DATA_DIR / f"{ds_key}.fractal.json"
        if not ds_path.exists():
            print(f"ERROR: Target dataset file not found: {ds_path}", file=sys.stderr)
            return 1
        with open(ds_path, "r", encoding="utf-8") as f:
            data = json.load(f)

        totals = {"grafted": 0, "nodeUpdates": 0, "retics": 0, "virals": 0, "wgds": 0, "alts": 0}
        for entry in entries:
            s = apply_entry_to_dataset(entry, ds_key, data)
            for k in totals:
                totals[k] += s[k]

        synced_datasets[ds_key] = data
        if args.validate:
            print(f"[VALID] {ds_key}: {len(entries)} entries checked ({totals})")
        else:
            with open(ds_path, "w", encoding="utf-8") as f:
                json.dump(data, f, separators=(",", ":"))
            print(f"Synced {ds_path.relative_to(ROOT)}: {len(entries)} active entries applied ({totals})")

    recent_source_pairs = sync_recent_studies(
        active_entries,
        synced_datasets,
        recent_date=args.recent_date,
        validate_only=args.validate,
    )

    if not args.validate:
        generate_sources_ts(active_entries, recent_source_pairs)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
