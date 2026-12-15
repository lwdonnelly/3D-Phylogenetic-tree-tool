#!/usr/bin/env python3
"""
Builds a clean, compact, fractal-ready Vertebrata phylogenetic/taxonomic tree
from NCBI Taxonomy (taxdmp.zip) for the Three.js Infinite Fractal Zoom engine.

Output: web/public/data/vertebrates.fractal.json
Format (columnar for fast parsing & small footprint):
{
  "title": "Vertebrata (All Vertebrates)",
  "source": "NCBI Taxonomy",
  "speciesCount": N,
  "nodeCount": M,
  "names": [...],        // string per node (virtual subdivision nodes start with "")
  "ranks": [...],        // short rank string or "" for virtual nodes
  "parents": [...],      // parent node index (-1 for root)
  "leafCounts": [...],   // descendant species count (1 for leaf species)
  "colors": [...],       // major clade color index into palette
  "palette": [...]       // hex color strings
}
"""
from __future__ import annotations

import json
import math
import re
import urllib.request
import zipfile
from collections import defaultdict
from pathlib import Path

TAXDMP_URL = "https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdmp.zip"
SCRATCH_ZIP = Path("/home/lwdonnelly/.gemini/antigravity/brain/320b4393-44ad-417f-805b-78f69758ea0c/scratch/taxdmp.zip")
OUT_FILE = Path("/run/media/lwdonnelly/Thicc-HDD/Panda3D-1.10.14-x64/phylogenetic-tree-project/web/public/data/vertebrates.fractal.json")

# NCBI taxid 7742 = Vertebrata
ROOT_TAXID = 7742

# Reject noisy/environmental/unclassified/hybrid names so every species is a real recognizable organism
BAD_NAME_RE = re.compile(
    r"(unclassified|uncultured|environmental|metagenome|\bsp\.|\bcf\.|\baff\.|\bsubsp\.|\bvar\.|\bhybrid\b|\bx\s|BOLD:|voucher|gen\.|indet\.|[0-9]{3,})",
    re.IGNORECASE,
)

PALETTE = [
    "#4ade80",  # emerald (Amphibia / default)
    "#38bdf8",  # sky (Actinopterygii / Fishes)
    "#fbbf24",  # amber (Aves / Birds)
    "#f472b6",  # pink (Mammalia)
    "#a78bfa",  # violet (Squamata / Lepidosauria)
    "#fb923c",  # orange (Crocodylia / Testudines)
    "#2dd4bf",  # teal (Chondrichthyes / Sharks & Rays)
    "#a3e635",  # lime (Cyclostomata / Other)
]

# Well-known major vertebrate clade taxids -> palette index
MAJOR_COLOR_TAXIDS = {
    7898: 1,   # Actinopterygii (ray-finned fishes)
    7777: 6,   # Chondrichthyes (sharks & rays)
    8292: 0,   # Amphibia
    40674: 3,  # Mammalia
    8782: 2,   # Aves (birds)
    8504: 4,   # Lepidosauria (lizards, snakes, tuatara)
    8459: 5,   # Testudines (turtles)
    1294634: 5,  # Crocodylia
    1476529: 7,  # Cyclostomata
}


def download_taxdmp() -> Path:
    SCRATCH_ZIP.parent.mkdir(parents=True, exist_ok=True)
    if SCRATCH_ZIP.exists() and SCRATCH_ZIP.stat().st_size > 20_000_000:
        print(f"Using cached {SCRATCH_ZIP} ({SCRATCH_ZIP.stat().st_size / 1e6:.1f} MB)")
        return SCRATCH_ZIP
    print(f"Downloading {TAXDMP_URL} ...")
    urllib.request.urlretrieve(TAXDMP_URL, SCRATCH_ZIP)
    print(f"Downloaded {SCRATCH_ZIP.stat().st_size / 1e6:.1f} MB")
    return SCRATCH_ZIP


def parse_taxonomy(zip_path: Path):
    print("Parsing nodes.dmp and names.dmp ...")
    parent_of: dict[int, int] = {}
    rank_of: dict[int, str] = {}
    children_of: dict[int, list[int]] = defaultdict(list)

    with zipfile.ZipFile(zip_path, "r") as zf:
        with zf.open("nodes.dmp") as f:
            for raw in f:
                parts = raw.decode("utf-8", errors="ignore").split("\t|\t")
                tid = int(parts[0])
                pid = int(parts[1])
                rank = parts[2].strip()
                parent_of[tid] = pid
                rank_of[tid] = rank
                if tid != pid:
                    children_of[pid].append(tid)

        # Collect all taxids under ROOT_TAXID (stopping at species level)
        sub_tids: set[int] = set()
        stack = [ROOT_TAXID]
        while stack:
            cur = stack.pop()
            sub_tids.add(cur)
            if rank_of.get(cur) == "species":
                continue
            for ch in children_of.get(cur, ()):
                stack.append(ch)

        print(f"Found {len(sub_tids):,} raw Vertebrata taxa")

        sci_name: dict[int, str] = {}
        with zf.open("names.dmp") as f:
            for raw in f:
                line = raw.decode("utf-8", errors="ignore")
                if "scientific name" not in line:
                    continue
                parts = line.split("\t|\t")
                tid = int(parts[0])
                if tid not in sub_tids:
                    continue
                name_class = parts[3].split("\t|")[0].strip()
                if name_class == "scientific name":
                    sci_name[tid] = parts[1].strip()

    return children_of, rank_of, sci_name


# Published TimeTree 5 / consensus crown divergence ages (Millions of years ago, Ma)
CROWN_AGES_MA: dict[str, float] = {
    "Vertebrata": 535.0,
    "Cyclostomata": 480.0,
    "Gnathostomata": 465.0,
    "Chondrichthyes": 422.0,
    "Elasmobranchii": 295.0,
    "Selachii": 225.0,
    "Batoidea": 210.0,
    "Holocephali": 170.0,
    "Euteleostomi": 430.0,
    "Actinopterygii": 380.0,
    "Actinopteri": 345.0,
    "Neopterygii": 325.0,
    "Teleostei": 310.0,
    "Osteoglossocephalai": 280.0,
    "Clupeocephala": 245.0,
    "Otomorpha": 225.0,
    "Euteleosteomorpha": 225.0,
    "Acanthomorphata": 150.0,
    "Sarcopterygii": 416.0,
    "Coelacanthiformes": 390.0,
    "Dipnotetrapodomorpha": 408.0,
    "Dipnoi": 380.0,
    "Tetrapoda": 352.0,
    "Amphibia": 322.0,
    "Batrachia": 290.0,
    "Anura": 215.0,
    "Caudata": 190.0,
    "Gymnophiona": 210.0,
    "Amniota": 319.0,
    "Mammalia": 180.8,
    "Monotremata": 55.0,
    "Theria": 160.0,
    "Marsupialia": 82.0,
    "Eutheria": 99.0,
    "Boreoeutheria": 94.0,
    "Euarchontoglires": 87.0,
    "Primates": 74.0,
    "Haplorhini": 67.0,
    "Simiiformes": 43.0,
    "Catarrhini": 29.0,
    "Hominoidea": 20.0,
    "Hominidae": 15.2,
    "Rodentia": 71.0,
    "Lagomorpha": 50.0,
    "Laurasiatheria": 82.0,
    "Chiroptera": 64.0,
    "Carnivora": 55.0,
    "Feliformia": 40.0,
    "Felidae": 11.5,
    "Caniformia": 46.0,
    "Canidae": 12.0,
    "Ursidae": 13.0,
    "Artiodactyla": 65.0,
    "Whippomorpha": 55.0,
    "Cetacea": 36.0,
    "Odontoceti": 32.0,
    "Delphinidae": 11.0,
    "Perissodactyla": 56.0,
    "Afrotheria": 82.0,
    "Proboscidea": 26.0,
    "Xenarthra": 68.0,
    "Sauropsida": 280.0,
    "Sauria": 262.0,
    "Lepidosauria": 245.0,
    "Squamata": 200.0,
    "Serpentes": 128.0,
    "Iguania": 145.0,
    "Gekkota": 130.0,
    "Archelosauria": 256.0,
    "Testudines": 210.0,
    "Archosauria": 247.0,
    "Crocodylia": 95.0,
    "Aves": 90.0,
    "Neognathae": 78.0,
    "Neoaves": 66.0,
    "Passeriformes": 50.0,
}


class Node:
    __slots__ = ("name", "rank", "color_idx", "children", "leaf_count", "age_ma", "branch_ma")

    def __init__(self, name: str, rank: str, color_idx: int):
        self.name = name
        self.rank = rank
        self.color_idx = color_idx
        self.children: list[Node] = []
        self.leaf_count: int = 0
        self.age_ma: float = 0.0
        self.branch_ma: float = 0.0


def build_clean_tree(children_of, rank_of, sci_name) -> Node:
    def build(tid: int, inherited_color: int) -> Node | None:
        name = sci_name.get(tid, "")
        rank = rank_of.get(tid, "")
        color_idx = MAJOR_COLOR_TAXIDS.get(tid, inherited_color)

        if rank == "species":
            if not name or BAD_NAME_RE.search(name):
                return None
            # Keep clean binomial names (Genus species)
            words = name.split()
            if len(words) != 2 or not words[0][0].isupper() or not words[1].islower():
                return None
            n = Node(name, "species", color_idx)
            n.leaf_count = 1
            return n

        if BAD_NAME_RE.search(name):
            return None

        built_children: list[Node] = []
        for ch_tid in children_of.get(tid, ()):
            ch_node = build(ch_tid, color_idx)
            if ch_node is not None:
                built_children.append(ch_node)

        if not built_children:
            return None

        # Collapse redundant single-child intermediate nodes unless they are iconic major ranks
        if len(built_children) == 1 and tid != ROOT_TAXID:
            if rank not in ("class", "order", "family", "superclass"):
                return built_children[0]

        n = Node(name, rank if rank != "no rank" else "", color_idx)
        n.children = built_children
        n.leaf_count = sum(c.leaf_count for c in built_children)
        return n

    root = build(ROOT_TAXID, 0)
    assert root is not None
    return root


def balance_polytomies(node: Node, max_children: int = 5) -> None:
    """
    Replaces large polytomies (> max_children) with balanced virtual subdivision
    nodes (name="") so every 3D fork has 2–5 graceful branches while preserving
    every species and real taxonomic name cleanly.
    """
    for ch in node.children:
        balance_polytomies(ch, max_children)

    # Sort children descending by leaf_count (or alphabetically for leaves) so major clades stand out
    node.children.sort(key=lambda c: (-c.leaf_count, c.name))

    if len(node.children) <= max_children:
        return

    def subdivide(items: list[Node]) -> list[Node]:
        if len(items) <= max_children:
            return items

        # Partition into `k` balanced buckets by leaf_count
        k = min(max_children, max(2, round(math.pow(len(items), 1 / max(2, math.ceil(math.log(len(items), max_children)))))))
        k = max(2, min(max_children, k))

        # Keep items sorted by richness/name and split into contiguous chunks
        # (Wait: greedy load-balancing by leaf_count makes fork thickness super harmonious!)
        buckets: list[list[Node]] = [[] for _ in range(k)]
        bucket_loads = [0] * k
        for item in items:
            # Assign to lightest bucket
            best = min(range(k), key=lambda idx: (bucket_loads[idx], len(buckets[idx])))
            buckets[best].append(item)
            bucket_loads[best] += item.leaf_count

        result: list[Node] = []
        for b in buckets:
            if not b:
                continue
            if len(b) == 1:
                result.append(b[0])
            else:
                b.sort(key=lambda c: (-c.leaf_count, c.name))
                virt = Node("", "group", b[0].color_idx)
                virt.children = subdivide(b)
                virt.leaf_count = sum(c.leaf_count for c in virt.children)
                result.append(virt)
        result.sort(key=lambda c: (-c.leaf_count, c.name))
        return result

    node.children = subdivide(node.children)


def assign_calibrated_ages(root: Node) -> None:
    """
    Assigns TimeTree crown ages (Ma) to anchored clades and smoothly interpolates
    ultrametric ages (parent_age > child_age >= 0) across all remaining nodes.
    """
    # Compute max topological depth below each node for smooth interpolation
    max_depth_below: dict[int, int] = {}

    def calc_depth(n: Node) -> int:
        if not n.children:
            max_depth_below[id(n)] = 0
            return 0
        d = 1 + max(calc_depth(c) for c in n.children)
        max_depth_below[id(n)] = d
        return d

    calc_depth(root)

    # First pass: compute minimum required age from anchored descendants
    min_req: dict[int, float] = {}

    def calc_min_req(n: Node) -> float:
        anchor = CROWN_AGES_MA.get(n.name, 0.0)
        child_req = max((calc_min_req(c) for c in n.children), default=0.0)
        req = max(anchor, child_req + (1.5 if child_req > 0 else 0.0))
        min_req[id(n)] = req
        return req

    calc_min_req(root)

    # Second pass: top-down monotonic ultrametric assignment down to 0 Ma at leaves
    def assign(n: Node, parent_age: float | None) -> None:
        if not n.children:
            n.age_ma = 0.0
            n.branch_ma = max(0.2, parent_age or 0.0)
            return

        anchor = CROWN_AGES_MA.get(n.name)
        if parent_age is None:
            n.age_ma = anchor if anchor is not None else 535.0
            n.branch_ma = 0.0
        else:
            d = max(1, max_depth_below[id(n)])
            # Smoothly interpolate between parent_age and 0 Ma (or anchor if present)
            floor = min_req[id(n)]
            if anchor is not None and anchor < parent_age:
                age = max(anchor, floor)
            else:
                # Geometric step down toward leaves, respecting anchored descendants
                step_ratio = d / (d + 1.0)
                age = max(floor, parent_age * (0.45 + 0.50 * step_ratio))
            age = min(parent_age - 0.3, max(0.3, age))
            n.age_ma = age
            n.branch_ma = max(0.3, parent_age - age)

        for c in n.children:
            assign(c, n.age_ma)

    assign(root, None)


def serialize_columnar(root: Node) -> dict:
    names: list[str] = []
    ranks: list[str] = []
    parents: list[int] = []
    leaf_counts: list[int] = []
    colors: list[int] = []
    age_ma: list[float] = []
    branch_ma: list[float] = []

    def walk(node: Node, parent_idx: int) -> None:
        my_idx = len(names)
        names.append(node.name)
        ranks.append(node.rank)
        parents.append(parent_idx)
        leaf_counts.append(node.leaf_count)
        colors.append(node.color_idx)
        age_ma.append(round(node.age_ma, 1))
        branch_ma.append(round(node.branch_ma, 1))
        for ch in node.children:
            walk(ch, my_idx)

    walk(root, -1)

    return {
        "title": "Vertebrata (All Vertebrates)",
        "source": "NCBI Taxonomy + TimeTree 5 crown calibrations",
        "hasRealDates": False,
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
    }


def main() -> None:
    zip_path = download_taxdmp()
    children_of, rank_of, sci_name = parse_taxonomy(zip_path)
    root = build_clean_tree(children_of, rank_of, sci_name)
    print(f"Clean Vertebrata species: {root.leaf_count:,}")
    balance_polytomies(root, max_children=5)
    assign_calibrated_ages(root)
    payload = serialize_columnar(root)

    OUT_FILE.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_FILE, "w", encoding="utf-8") as f:
        json.dump(payload, f, separators=(",", ":"))

    size_mb = OUT_FILE.stat().st_size / (1024 * 1024)
    print(f"Wrote {OUT_FILE} ({size_mb:.2f} MB, {payload['speciesCount']:,} species, {payload['nodeCount']:,} total nodes)")


if __name__ == "__main__":
    main()
