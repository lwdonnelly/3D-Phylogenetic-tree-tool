#!/usr/bin/env python3
"""
Builds a molecular-clock dated 5,911-species Mammalia fractal dataset from the
VertLife / MamPhy_v1 MCC tree (Upham et al. 2019, PLOS Biology).

Every branch carries exact peer-reviewed molecular divergence time (ageMa & branchMa)
and Bayesian posterior clade support (confidence 0-100), with real taxonomic Order,
Family, and Genus names mapped onto crown forks.
"""
from __future__ import annotations

import json
import re
import sys
from collections import Counter
from pathlib import Path

sys.setrecursionlimit(25000)

SRC_TRE = Path("/home/lwdonnelly/.gemini/antigravity/brain/320b4393-44ad-417f-805b-78f69758ea0c/scratch/mamphy_5911.tre")
OUT_FILE = Path("/run/media/lwdonnelly/Thicc-HDD/Panda3D-1.10.14-x64/phylogenetic-tree-project/web/public/data/mammals.fractal.json")

PALETTE = [
    "#f472b6",  # 0: Primates / Euarchonta (pink)
    "#fbbf24",  # 1: Rodentia / Lagomorpha (amber)
    "#38bdf8",  # 2: Cetacea / Artiodactyla / Perissodactyla (sky)
    "#fb923c",  # 3: Carnivora / Pholidota (orange)
    "#a78bfa",  # 4: Chiroptera (violet)
    "#4ade80",  # 5: Marsupialia (emerald)
    "#2dd4bf",  # 6: Afrotheria / Xenarthra (teal)
    "#a3e635",  # 7: Monotremata / Eulipotyphla (lime)
]

ORDER_COLOR = {
    "PRIMATES": 0, "DERMOPTERA": 0, "SCANDENTIA": 0,
    "RODENTIA": 1, "LAGOMORPHA": 1,
    "CETARTIODACTYLA": 2, "ARTIODACTYLA": 2, "PERISSODACTYLA": 2,
    "CARNIVORA": 3, "PHOLIDOTA": 3,
    "CHIROPTERA": 4,
    "DIDELPHIMORPHIA": 5, "DIPROTODONTIA": 5, "DASYUROMORPHIA": 5,
    "PERAMELEMORPHIA": 5, "PAUCITUBERCULATA": 5, "MICROBIOTHERIA": 5, "NOTORYCTEMORPHIA": 5,
    "PROBOSCIDEA": 6, "SIRENIA": 6, "HYRACOIDEA": 6, "TUBULIDENTATA": 6,
    "MACROSCELIDEA": 6, "AFROSORICIDA": 6, "CINGULATA": 6, "PILOSA": 6,
    "MONOTREMATA": 7, "EULIPOTYPHLA": 7,
}

MARSUPIAL_ORDERS = {
    "DIDELPHIMORPHIA", "DIPROTODONTIA", "DASYUROMORPHIA",
    "PERAMELEMORPHIA", "PAUCITUBERCULATA", "MICROBIOTHERIA", "NOTORYCTEMORPHIA",
}
AFROTHERIA_ORDERS = {"PROBOSCIDEA", "SIRENIA", "HYRACOIDEA", "TUBULIDENTATA", "MACROSCELIDEA", "AFROSORICIDA"}
XENARTHRA_ORDERS = {"CINGULATA", "PILOSA"}
LAURASIATHERIA_ORDERS = {"CETARTIODACTYLA", "ARTIODACTYLA", "PERISSODACTYLA", "CARNIVORA", "PHOLIDOTA", "CHIROPTERA", "EULIPOTYPHLA"}
EUARCHONTOGLIRES_ORDERS = {"PRIMATES", "DERMOPTERA", "SCANDENTIA", "RODENTIA", "LAGOMORPHA"}


class MNode:
    __slots__ = (
        "label", "name", "rank", "branch_ma", "age_ma", "confidence",
        "children", "leaf_count", "color_idx", "order", "family", "genus",
    )

    def __init__(self) -> None:
        self.label: str = ""
        self.name: str = ""
        self.rank: str = ""
        self.branch_ma: float = 0.0
        self.age_ma: float = 0.0
        self.confidence: int = -1
        self.children: list[MNode] = []
        self.leaf_count: int = 0
        self.color_idx: int = 0
        self.order: str = ""
        self.family: str = ""
        self.genus: str = ""


def parse_nexus_translate(text: str) -> dict[str, str]:
    m = re.search(r"Translate\s+(.*?);", text, re.IGNORECASE | re.DOTALL)
    if not m:
        raise RuntimeError("No Translate block found in NEXUS file")
    trans: dict[str, str] = {}
    for line in m.group(1).splitlines():
        line = line.strip().rstrip(",")
        if not line:
            continue
        parts = line.split(None, 1)
        if len(parts) == 2:
            trans[parts[0]] = parts[1].strip("'\"")
    return trans


def parse_beast_newick(newick: str, translate: dict[str, str]) -> MNode:
    # Remove leading [&R] etc.
    s = newick.strip()
    if s.startswith("["):
        end = s.find("]")
        if end != -1:
            s = s[end + 1:].strip()

    n = len(s)
    idx = 0
    post_re = re.compile(r"posterior=([0-9.eE+-]+)")
    height_re = re.compile(r"(?<![a-zA-Z_])height=([0-9.eE+-]+)")

    def skip_ws() -> None:
        nonlocal idx
        while idx < n and s[idx].isspace():
            idx += 1

    def read_comment() -> str:
        nonlocal idx
        skip_ws()
        if idx >= n or s[idx] != "[":
            return ""
        start = idx + 1
        depth = 1
        idx += 1
        while idx < n and depth > 0:
            if s[idx] == "[":
                depth += 1
            elif s[idx] == "]":
                depth -= 1
            idx += 1
        return s[start:idx - 1]

    def parse_node() -> MNode:
        nonlocal idx
        skip_ws()
        node = MNode()
        if idx < n and s[idx] == "(":
            idx += 1
            while True:
                node.children.append(parse_node())
                skip_ws()
                if idx < n and s[idx] == ",":
                    idx += 1
                elif idx < n and s[idx] == ")":
                    idx += 1
                    break
                else:
                    raise RuntimeError(f"Unexpected char at {idx}: {s[idx:idx+20]}")

        skip_ws()
        start = idx
        while idx < n and s[idx] not in ",():;[]":
            idx += 1
        tok = s[start:idx].strip()
        if tok:
            node.label = translate.get(tok, tok)

        comment = read_comment()
        if comment:
            pm = post_re.search(comment)
            if pm:
                node.confidence = max(0, min(100, round(float(pm.group(1)) * 100)))
            hm = height_re.search(comment)
            if hm:
                node.age_ma = max(0.0, float(hm.group(1)))

        skip_ws()
        if idx < n and s[idx] == ":":
            idx += 1
            read_comment()
            skip_ws()
            bstart = idx
            while idx < n and s[idx] not in ",():;[] \t\r\n":
                idx += 1
            bstr = s[bstart:idx].strip()
            if bstr:
                node.branch_ma = max(0.0, float(bstr))

        return node

    root = parse_node()
    return root


def parse_tip_metadata(raw_label: str) -> tuple[str, str, str, str]:
    """Parses 'Homo_sapiens_HOMINIDAE_PRIMATES' -> ('Homo sapiens', 'Homo', 'Hominidae', 'Primates')."""
    parts = raw_label.split("_")
    if len(parts) >= 4:
        genus = parts[0]
        species = parts[1]
        family = parts[2].capitalize()
        order = parts[3].upper()
        return f"{genus} {species}", genus, family, order
    return raw_label.replace("_", " "), parts[0] if parts else "", "", ""


def main() -> None:
    text = SRC_TRE.read_text(encoding="utf-8", errors="ignore")
    translate = parse_nexus_translate(text)
    tmatch = re.search(r"tree\s+\S+\s*=\s*(.*?;)", text, re.IGNORECASE | re.DOTALL)
    if not tmatch:
        raise RuntimeError("No tree statement found in NEXUS")

    raw_root = parse_beast_newick(tmatch.group(1), translate)

    # Prune _Anolis_carolinensis outgroup so root is crown Mammalia!
    non_outgroup = [c for c in raw_root.children if "Anolis" not in c.label]
    root = non_outgroup[0] if len(non_outgroup) == 1 else raw_root
    root.branch_ma = 0.0

    # First pass: populate tip metadata and compute exact ultrametric age_ma + leaf counts
    order_totals: Counter[str] = Counter()
    family_totals: Counter[str] = Counter()
    genus_totals: Counter[str] = Counter()

    def init_leaves(node: MNode) -> tuple[int, float]:
        if not node.children:
            sci, genus, fam, order = parse_tip_metadata(node.label)
            node.name = sci
            node.rank = "species"
            node.genus = genus
            node.family = fam
            node.order = order
            node.leaf_count = 1
            node.age_ma = 0.0
            node.color_idx = ORDER_COLOR.get(order, 0)
            if order:
                order_totals[order] += 1
            if fam:
                family_totals[fam] += 1
            if genus:
                genus_totals[genus] += 1
            return 1, 0.0

        total_leaves = 0
        max_child_height = 0.0
        for ch in node.children:
            lc, ch_h = init_leaves(ch)
            total_leaves += lc
            max_child_height = max(max_child_height, ch_h + ch.branch_ma)

        node.leaf_count = total_leaves
        # Prefer exact molecular height from branch lengths (rounded to 2 decimals)
        node.age_ma = max_child_height
        return total_leaves, max_child_height

    init_leaves(root)

    # Second pass: assign real taxonomic names (Mammalia, Theria, Marsupialia, Eutheria,
    # Orders, Families, Genera) to the exact crown nodes & sort children cleanly
    assigned_names: set[str] = set()

    def label_clades(node: MNode) -> tuple[Counter[str], Counter[str], Counter[str]]:
        if not node.children:
            oc = Counter({node.order: 1}) if node.order else Counter()
            fc = Counter({node.family: 1}) if node.family else Counter()
            gc = Counter({node.genus: 1}) if node.genus else Counter()
            return oc, fc, gc

        orders: Counter[str] = Counter()
        families: Counter[str] = Counter()
        genera: Counter[str] = Counter()

        for ch in node.children:
            co, cf, cg = label_clades(ch)
            orders.update(co)
            families.update(cf)
            genera.update(cg)

        # Sort children descending by leaf_count so dominant limbs flow naturally
        node.children.sort(key=lambda c: (-c.leaf_count, c.name))

        dom_order = orders.most_common(1)[0][0] if orders else ""
        node.color_idx = ORDER_COLOR.get(dom_order, 0)

        order_set = set(orders.keys())

        if node is root:
            node.name = "Mammalia"
            node.rank = "class"
            assigned_names.add("Mammalia")
        elif "MONOTREMATA" not in order_set and (order_set & MARSUPIAL_ORDERS) and (order_set - MARSUPIAL_ORDERS) and "Theria" not in assigned_names:
            node.name = "Theria"
            node.rank = "subclass"
            assigned_names.add("Theria")
        elif order_set and order_set.issubset(MARSUPIAL_ORDERS) and len(order_set) >= 2 and "Marsupialia" not in assigned_names:
            node.name = "Marsupialia"
            node.rank = "infraclass"
            assigned_names.add("Marsupialia")
        elif "MONOTREMATA" not in order_set and not (order_set & MARSUPIAL_ORDERS) and len(order_set) >= 8 and "Eutheria" not in assigned_names:
            node.name = "Eutheria"
            node.rank = "infraclass"
            assigned_names.add("Eutheria")
        elif order_set and order_set.issubset(AFROTHERIA_ORDERS) and len(order_set) >= 3 and "Afrotheria" not in assigned_names:
            node.name = "Afrotheria"
            node.rank = "superorder"
            assigned_names.add("Afrotheria")
        elif order_set and order_set.issubset(XENARTHRA_ORDERS) and len(order_set) == 2 and "Xenarthra" not in assigned_names:
            node.name = "Xenarthra"
            node.rank = "superorder"
            assigned_names.add("Xenarthra")
        elif order_set and order_set.issubset(LAURASIATHERIA_ORDERS) and len(order_set) >= 4 and "Laurasiatheria" not in assigned_names:
            node.name = "Laurasiatheria"
            node.rank = "superorder"
            assigned_names.add("Laurasiatheria")
        elif order_set and order_set.issubset(EUARCHONTOGLIRES_ORDERS) and len(order_set) >= 3 and "Euarchontoglires" not in assigned_names:
            node.name = "Euarchontoglires"
            node.rank = "superorder"
            assigned_names.add("Euarchontoglires")
        elif len(orders) == 1:
            ord_key = next(iter(orders))
            ord_pretty = ord_key.capitalize()
            if orders[ord_key] >= order_totals[ord_key] * 0.9 and ord_pretty not in assigned_names:
                node.name = ord_pretty
                node.rank = "order"
                assigned_names.add(ord_pretty)
            elif len(families) == 1:
                fam_key = next(iter(families))
                if families[fam_key] >= family_totals[fam_key] * 0.9 and fam_key not in assigned_names:
                    node.name = fam_key
                    node.rank = "family"
                    assigned_names.add(fam_key)
                elif len(genera) == 1:
                    gen_key = next(iter(genera))
                    if genera[gen_key] >= genus_totals[gen_key] * 0.85 and gen_key not in assigned_names:
                        node.name = gen_key
                        node.rank = "genus"
                        assigned_names.add(gen_key)

        return orders, families, genera

    label_clades(root)

    # Serialize columnar JSON with exact ageMa, branchMa, and posterior confidences
    names: list[str] = []
    ranks: list[str] = []
    parents: list[int] = []
    leaf_counts: list[int] = []
    colors: list[int] = []
    age_ma: list[float] = []
    branch_ma: list[float] = []
    confidences: list[int] = []

    def walk(node: MNode, parent_idx: int) -> None:
        my_idx = len(names)
        names.append(node.name)
        ranks.append(node.rank)
        parents.append(parent_idx)
        leaf_counts.append(node.leaf_count)
        colors.append(node.color_idx)
        age_ma.append(round(node.age_ma, 2))
        branch_ma.append(round(node.branch_ma, 2))
        confidences.append(node.confidence)
        for ch in node.children:
            walk(ch, my_idx)

    walk(root, -1)

    payload = {
        "title": "Mammalia — VertLife Molecular Tree",
        "source": "Upham et al. 2019 (PLOS Biology, MamPhy_v1)",
        "hasRealDates": True,
        "speciesCount": root.leaf_count,
        "nodeCount": len(names),
        "palette": PALETTE,
        "names": names,
        "ranks": ranks,
        "parents": parents,
        "leafCounts": leaf_counts,
        "colors": colors,
        "ageMa": age_ma,
        "branchMa": branch_ma,
        "confidences": confidences,
    }

    OUT_FILE.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_FILE, "w", encoding="utf-8") as f:
        json.dump(payload, f, separators=(",", ":"))

    size_mb = OUT_FILE.stat().st_size / (1024 * 1024)
    print(f"Wrote {OUT_FILE} ({size_mb:.2f} MB, {root.leaf_count:,} species, {len(names):,} nodes, root age {root.age_ma:.1f} Ma)")
    print(f"Named internal clades: {len(assigned_names):,}")

    # Sanity check famous divergences
    for a, b in [("Homo sapiens", "Pan troglodytes"), ("Panthera leo", "Panthera tigris"), ("Orcinus orca", "Homo sapiens"), ("Elephas maximus", "Mammuthus primigenius")]:
        if a in names and b in names:
            ia, ib = names.index(a), names.index(b)
            anc_a = []
            c = ia
            while c >= 0:
                anc_a.append(c)
                c = parents[c]
            anc_a_set = set(anc_a)
            c = ib
            while c >= 0 and c not in anc_a_set:
                c = parents[c]
            print(f"  MRCA({a}, {b}) = {names[c] or '(internal)'} at {age_ma[c]:.1f} Ma (conf={confidences[c]}%)")


if __name__ == "__main__":
    main()
