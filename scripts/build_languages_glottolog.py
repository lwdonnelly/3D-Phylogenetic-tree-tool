#!/usr/bin/env python3
"""
Builds a full-scale World Human Languages fractal dataset from Glottolog CLDF
(`glottolog_languages.csv` + `glottolog_values.csv`), covering ~7,900+ living
and historical human languages across all ~250+ linguistic families & isolates.

Outputs `web/public/data/languages-glottolog.fractal.json`.
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SCRATCH = Path("/home/lwdonnelly/.gemini/antigravity/brain/320b4393-44ad-417f-805b-78f69758ea0c/scratch")
LANG_CSV = SCRATCH / "glottolog_languages.csv"
VAL_CSV = SCRATCH / "glottolog_values.csv"
OUT_FILE = ROOT / "web" / "public" / "data" / "languages-glottolog.fractal.json"

PALETTE = [
    "#38bdf8",  # 0 Indo-European (sky)
    "#4ade80",  # 1 Atlantic-Congo / Niger-Congo (emerald)
    "#2dd4bf",  # 2 Austronesian (teal)
    "#facc15",  # 3 Sino-Tibetan (amber)
    "#fb923c",  # 4 Afro-Asiatic (orange)
    "#a78bfa",  # 5 Nuclear Trans New Guinea / Papuan (violet)
    "#f472b6",  # 6 Pama-Nyungan / Australian (pink)
    "#f87171",  # 7 Otomanguean / Mayan / Uto-Aztecan / Americas (coral)
    "#a3e635",  # 8 Uralic / Turkic / Mongolic / Dravidian / Eurasian (lime)
    "#60a5fa",  # 9 Austroasiatic / Tai-Kadai / Japonic / Koreanic (blue)
    "#c084fc",  # 10 Language Isolates (purple)
    "#94a3b8",  # 11 Other Families / World Root (slate)
]

# Glottolog pseudo-families to exclude from natural human language families
EXCLUDE_TOP_FAMILIES = {
    "book1242",  # Bookkeeping
    "uncl1493",  # Unclassifiable
    "unat1236",  # Unattested
    "arti1236",  # Artificial Language
    "spee1234",  # Speech Register
    "pidg1258",  # Pidgin (optional — keep or drop; dropping keeps pure genealogical families)
    "mixe1287",  # Mixed Language
}

FAMILY_COLORS: dict[str, int] = {
    "Indo-European": 0,
    "Atlantic-Congo": 1,
    "Mande": 1,
    "Nilotic": 1,
    "Central Sudanic": 1,
    "Austronesian": 2,
    "Sino-Tibetan": 3,
    "Afro-Asiatic": 4,
    "Nuclear Trans New Guinea": 5,
    "Nuclear Torricelli": 5,
    "Sepik": 5,
    "Pama-Nyungan": 6,
    "Otomanguean": 7,
    "Mayan": 7,
    "Uto-Aztecan": 7,
    "Arawakan": 7,
    "Tupian": 7,
    "Cariban": 7,
    "Quechuan": 7,
    "Algic": 7,
    "Athabaskan-Eyak-Tlingit": 7,
    "Iroquoian": 7,
    "Siouan": 7,
    "Uralic": 8,
    "Turkic": 8,
    "Mongolic-Khitan": 8,
    "Dravidian": 8,
    "Tungusic": 8,
    "Nakh-Daghestanian": 8,
    "Kartvelian": 8,
    "Austroasiatic": 9,
    "Tai-Kadai": 9,
    "Hmong-Mien": 9,
    "Japonic": 9,
    "Koreanic": 9,
}


class Node:
    __slots__ = ("code", "name", "rank", "color_idx", "gloss", "children", "leaf_count")

    def __init__(self, code: str, name: str, rank: str, color_idx: int, gloss: str = "") -> None:
        self.code = code
        self.name = name
        self.rank = rank
        self.color_idx = color_idx
        self.gloss = gloss
        self.children: list[Node] = []
        self.leaf_count = 0


def balance_polytomies(node: Node, max_children: int = 6) -> None:
    for ch in node.children:
        balance_polytomies(ch, max_children)
    if len(node.children) <= max_children:
        node.children.sort(key=lambda c: (-c.leaf_count, c.name))
        return

    def subdivide(items: list[Node]) -> list[Node]:
        if len(items) <= max_children:
            items.sort(key=lambda c: (-c.leaf_count, c.name))
            return items
        items.sort(key=lambda c: (-c.leaf_count, c.name))
        k = min(max_children, max(2, round(math.pow(len(items), 1 / max(2, math.ceil(math.log(len(items), max_children)))))))
        k = max(2, min(max_children, k))
        buckets: list[list[Node]] = [[] for _ in range(k)]
        loads = [0] * k
        for item in items:
            best = min(range(k), key=lambda idx: (loads[idx], len(buckets[idx])))
            buckets[best].append(item)
            loads[best] += item.leaf_count
        out: list[Node] = []
        for b in buckets:
            if not b:
                continue
            if len(b) == 1:
                out.append(b[0])
            else:
                b.sort(key=lambda c: (-c.leaf_count, c.name))
                grp = Node("", "", "group", b[0].color_idx)
                grp.children = subdivide(b)
                grp.leaf_count = sum(c.leaf_count for c in grp.children)
                out.append(grp)
        out.sort(key=lambda c: (-c.leaf_count, c.name))
        return out

    node.children = subdivide(node.children)


def collapse_unary(node: Node, is_root: bool = False) -> Node:
    node.children = [collapse_unary(ch, False) for ch in node.children]
    if not is_root and len(node.children) == 1 and node.rank != "family":
        # Keep iconic major subgroup names if child is unnamed; otherwise skip redundant 1-child corridors
        ch = node.children[0]
        if ch.name:
            return ch
    return node


def main() -> None:
    meta: dict[str, dict[str, str]] = {}
    with open(LANG_CSV, encoding="utf-8") as f:
        for row in csv.DictReader(f):
            meta[row["ID"]] = row

    classification: dict[str, list[str]] = {}
    with open(VAL_CSV, encoding="utf-8") as f:
        for row in csv.DictReader(f):
            if row.get("Parameter_ID") == "classification":
                val = row.get("Value", "").strip()
                classification[row["Language_ID"]] = [p for p in val.split("/") if p] if val else []

    root = Node("WORLD", "World Languages", "root", 11, "All natural human language families & isolates (Glottolog)")
    isolates_node = Node("ISOLATES", "Language Isolates", "family", 10, "Languages with no proven genealogical relatives (e.g. Basque, Ainu, Burushaski)")

    node_by_code: dict[str, Node] = {"WORLD": root, "ISOLATES": isolates_node}

    def get_or_create_family(code: str, top_fam_name: str) -> Node:
        if code in node_by_code:
            return node_by_code[code]
        info = meta.get(code, {})
        name = info.get("Name", code)
        col = FAMILY_COLORS.get(top_fam_name, 11)
        macro = info.get("Macroarea", "")
        gloss = f"{macro} language family/subgroup" if macro else "Language subgroup (Glottolog)"
        n = Node(code, name, "subgroup", col, gloss)
        node_by_code[code] = n
        return n

    added_langs = 0
    for code, row in meta.items():
        if row.get("Level") != "language":
            continue
        fam_id = row.get("Family_ID", "")
        if fam_id in EXCLUDE_TOP_FAMILIES or code in EXCLUDE_TOP_FAMILIES:
            continue
        # Exclude sign languages? Actually keeping Sign Languages as a clean branch is great, or keep all natural languages!
        path = classification.get(code, [])
        if path and path[0] in EXCLUDE_TOP_FAMILIES:
            continue

        name = row.get("Name", code).strip()
        if not name:
            continue
        macro = row.get("Macroarea", "").strip()
        iso = row.get("ISO639P3code", "").strip()
        is_isolate = row.get("Is_Isolate", "").lower() == "true" or (not fam_id and not path)

        if is_isolate:
            gloss = f"Language isolate · {macro}" + (f" · ISO {iso}" if iso else "")
            leaf = Node(code, name, "language", 10, gloss)
            isolates_node.children.append(leaf)
            added_langs += 1
            continue

        top_code = path[0] if path else fam_id
        top_name = meta.get(top_code, {}).get("Name", top_code)
        col = FAMILY_COLORS.get(top_name, 11)

        parent = root
        for depth_idx, anc_code in enumerate(path):
            anc_node = get_or_create_family(anc_code, top_name)
            if depth_idx == 0:
                anc_node.rank = "family"
            if anc_node not in parent.children:
                parent.children.append(anc_node)
            parent = anc_node

        gloss_parts = [top_name]
        if macro:
            gloss_parts.append(macro)
        if iso:
            gloss_parts.append(f"ISO {iso}")
        leaf = Node(code, name, "language", col, " · ".join(gloss_parts))
        parent.children.append(leaf)
        added_langs += 1

    if isolates_node.children:
        root.children.append(isolates_node)

    # Collapse long unary chains (e.g. 1-child corridors) for snappier exploration
    collapse_unary(root, is_root=True)

    # Compute leaf counts & prune empty internals
    def calc_counts(n: Node) -> int:
        if n.rank == "language":
            n.leaf_count = 1
            return 1
        kept: list[Node] = []
        total = 0
        for ch in n.children:
            c = calc_counts(ch)
            if c > 0:
                kept.append(ch)
                total += c
        n.children = kept
        n.leaf_count = total
        return total

    calc_counts(root)

    # Group tiny families (<15 languages) into regional buckets under root so major families shine right at 1x!
    major_fams: list[Node] = []
    small_fams: list[Node] = []
    for ch in root.children:
        if ch.leaf_count >= 25 or ch.code == "ISOLATES":
            major_fams.append(ch)
        else:
            small_fams.append(ch)
    if small_fams:
        other_node = Node("SMALL_FAMS", "Smaller World Families", "family", 11, f"{len(small_fams)} smaller independent language families")
        other_node.children = small_fams
        other_node.leaf_count = sum(c.leaf_count for c in small_fams)
        major_fams.append(other_node)
    root.children = major_fams

    balance_polytomies(root, max_children=6)

    names: list[str] = []
    ranks: list[str] = []
    parents: list[int] = []
    leaf_counts: list[int] = []
    colors: list[int] = []
    glosses: list[str] = []

    def walk(n: Node, parent_idx: int) -> None:
        my_idx = len(names)
        names.append(n.name)
        ranks.append(n.rank)
        parents.append(parent_idx)
        leaf_counts.append(n.leaf_count)
        colors.append(n.color_idx)
        glosses.append(n.gloss)
        for ch in n.children:
            walk(ch, my_idx)

    walk(root, -1)

    payload = {
        "title": "World Languages (Glottolog)",
        "source": "Glottolog CLDF (Hammarström et al., CC-BY 4.0)",
        "unitLabel": "languages",
        "distanceUnit": "none",
        "hasRealDates": False,
        "speciesCount": root.leaf_count,
        "nodeCount": len(names),
        "palette": PALETTE,
        "names": names,
        "ranks": ranks,
        "parents": parents,
        "leafCounts": leaf_counts,
        "colors": colors,
        "glosses": glosses,
    }

    OUT_FILE.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_FILE, "w", encoding="utf-8") as f:
        json.dump(payload, f, separators=(",", ":"))

    size_mb = OUT_FILE.stat().st_size / (1024 * 1024)
    print(f"Wrote {OUT_FILE} ({size_mb:.2f} MB, {payload['speciesCount']:,} languages, {payload['nodeCount']:,} nodes)")


if __name__ == "__main__":
    main()
