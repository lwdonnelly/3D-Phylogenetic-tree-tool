#!/usr/bin/env python3
"""
Enriches biological fractal datasets (`vertebrates.fractal.json` and
`mammals.fractal.json`) with English common names & aliases extracted from
NCBI Taxonomy (`taxdmp.zip`, filtered strictly to Vertebrata taxid 7742
to prevent plant/insect homonym collisions like Morus mulberry vs gannet).

Adds a compact columnar `"commonNames": string[]` array parallel to `"names"`:
  - "" if no common name is known for that node
  - "Primary name" or "Primary name|alias 1|alias 2" if multiple exist
"""
from __future__ import annotations

import json
import zipfile
from collections import defaultdict
from pathlib import Path

SCRATCH_ZIP = Path(
    "/home/lwdonnelly/.gemini/antigravity/brain/320b4393-44ad-417f-805b-78f69758ea0c/scratch/taxdmp.zip"
)
DATA_DIR = Path(
    "/run/media/lwdonnelly/Thicc-HDD/Panda3D-1.10.14-x64/phylogenetic-tree-project/web/public/data"
)
VERT_TAXID = 7742


def format_common_name(raw: str) -> str:
    s = raw.strip()
    if not s:
        return ""
    # Cleanly capitalize only the very first character while preserving proper nouns/acronyms
    return s[0].upper() + s[1:]


def load_vertebrate_common_names(zip_path: Path) -> dict[str, list[str]]:
    print(f"Reading Vertebrata common names from {zip_path} ...")
    children_of: dict[int, list[int]] = defaultdict(list)

    with zipfile.ZipFile(zip_path, "r") as zf:
        with zf.open("nodes.dmp") as f:
            for raw in f:
                parts = raw.decode("utf-8", errors="ignore").split("\t|\t")
                tid = int(parts[0])
                pid = int(parts[1])
                if tid != pid:
                    children_of[pid].append(tid)

        vert_tids: set[int] = set()
        stack = [VERT_TAXID]
        while stack:
            cur = stack.pop()
            vert_tids.add(cur)
            for ch in children_of.get(cur, ()):
                stack.append(ch)

        sci_by_tid: dict[int, str] = {}
        syns_by_tid: dict[int, list[str]] = defaultdict(list)
        genbank_by_tid: dict[int, str] = {}
        common_by_tid: dict[int, list[str]] = defaultdict(list)

        with zf.open("names.dmp") as f:
            for raw in f:
                parts = raw.decode("utf-8", errors="ignore").split("\t|\t")
                if len(parts) < 4:
                    continue
                tid = int(parts[0])
                if tid not in vert_tids:
                    continue
                name = parts[1].strip()
                cls = parts[3].replace("\t|", "").strip()
                if cls == "scientific name":
                    sci_by_tid[tid] = name
                elif cls == "genbank common name":
                    genbank_by_tid[tid] = name
                elif cls == "common name":
                    common_by_tid[tid].append(name)
                elif cls in ("synonym", "equivalent name"):
                    syns_by_tid[tid].append(name)

    # First pass: exact scientific names take precedence over synonyms
    name_to_commons: dict[str, list[str]] = {}

    def build_common_list(tid: int) -> list[str]:
        gb = genbank_by_tid.get(tid)
        cms = common_by_tid.get(tid, [])
        if not gb and not cms:
            return []
        out: list[str] = []
        seen: set[str] = set()
        for c in ([gb] if gb else []) + cms:
            clean = format_common_name(c)
            if not clean:
                continue
            low = clean.lower()
            if low in seen:
                continue
            seen.add(low)
            # Avoid pipe characters breaking our compact delimiter
            out.append(clean.replace("|", "/"))
            if len(out) >= 4:
                break
        return out

    for tid in vert_tids:
        sci = sci_by_tid.get(tid)
        if not sci:
            continue
        clist = build_common_list(tid)
        if not clist:
            continue
        low = sci.lower()
        if low not in name_to_commons:
            name_to_commons[low] = clist

    # Second pass: attach synonyms (for datasets like VertLife mammals using older genus names)
    for tid in vert_tids:
        clist = build_common_list(tid)
        if not clist:
            continue
        for syn in syns_by_tid.get(tid, ()):
            low = syn.lower()
            if low not in name_to_commons:
                name_to_commons[low] = clist

    print(f"Indexed {len(name_to_commons):,} scientific/synonym keys with Vertebrata common names.")
    return name_to_commons


def enrich_dataset(path: Path, lookup: dict[str, list[str]]) -> None:
    print(f"Enriching {path.name} ...")
    with path.open("r", encoding="utf-8") as f:
        data = json.load(f)

    names: list[str] = data["names"]
    common_col: list[str] = []
    matched = 0
    for nm in names:
        if nm:
            clist = lookup.get(nm.lower())
            if clist:
                common_col.append("|".join(clist))
                matched += 1
                continue
        common_col.append("")

    data["commonNames"] = common_col
    with path.open("w", encoding="utf-8") as f:
        json.dump(data, f, separators=(",", ":"), ensure_ascii=False)

    size_mb = path.stat().st_size / (1024 * 1024)
    print(f"  -> Matched {matched:,} / {len(names):,} nodes. New size: {size_mb:.2f} MB")


def main() -> None:
    lookup = load_vertebrate_common_names(SCRATCH_ZIP)
    for filename in ("vertebrates.fractal.json", "mammals.fractal.json"):
        enrich_dataset(DATA_DIR / filename, lookup)


if __name__ == "__main__":
    main()
