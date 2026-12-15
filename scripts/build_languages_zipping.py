#!/usr/bin/env python3
"""
Reproduces Benedetto, Caglioti & Loreto (2002), Physical Review Letters 88, 048702:
  "Language Trees and Zipping"

Reads real Universal Declaration of Human Rights (UDHR) translations from the
Unicode UDHR corpus, computes pairwise relative-entropy compression distances
using pure `zlib` (DEFLATE / LZ77) compression, and reconstructs the human
language phylogenetic tree via exact Saitou-Nei Neighbor-Joining (midpoint rooted).

Outputs `web/public/data/languages-zipping.fractal.json`.
"""
from __future__ import annotations

import json
import re
import xml.etree.ElementTree as ET
import zipfile
import zlib
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SCRATCH = Path("/home/lwdonnelly/.gemini/antigravity/brain/320b4393-44ad-417f-805b-78f69758ea0c/scratch")
UDHR_ZIP = SCRATCH / "udhr_repo.zip"
OUT_FILE = ROOT / "web" / "public" / "data" / "languages-zipping.fractal.json"

# Palette indexed by major language family
PALETTE = [
    "#38bdf8",  # 0 Germanic (sky)
    "#f472b6",  # 1 Romance / Italic (pink)
    "#a78bfa",  # 2 Slavic (violet)
    "#2dd4bf",  # 3 Celtic (teal)
    "#fb923c",  # 4 Baltic / Albanian / Other IE (orange)
    "#4ade80",  # 5 Uralic (emerald)
    "#facc15",  # 6 Turkic (amber)
    "#f87171",  # 7 Basque / Semitic / Isolate (coral)
    "#34d399",  # 8 Austronesian (mint)
    "#60a5fa",  # 9 Niger-Congo / Afro-Asiatic / Other World (blue)
    "#c084fc",  # 10 Indigenous Americas / Austroasiatic / Constructed (purple)
    "#94a3b8",  # 11 Mixed / Backbone (slate)
]

# Curated 60 Latin-script UDHR translations spanning Benedetto et al. (2002) + world families
# Format: (udhr_file_code, Display Name, True Family, Color Index, Wikipedia / gloss note)
TARGETS: list[tuple[str, str, str, int, str]] = [
    # Germanic
    ("eng", "English", "Germanic", 0, "West Germanic · Indo-European"),
    ("deu_1996", "German", "Germanic", 0, "West Germanic · Indo-European"),
    ("nld", "Dutch", "Germanic", 0, "West Germanic · Indo-European"),
    ("afr", "Afrikaans", "Germanic", 0, "West Germanic · Indo-European"),
    ("fri", "West Frisian", "Germanic", 0, "West Germanic · Indo-European"),
    ("ltz", "Luxembourgish", "Germanic", 0, "West Germanic · Indo-European"),
    ("swe", "Swedish", "Germanic", 0, "North Germanic · Indo-European"),
    ("dan", "Danish", "Germanic", 0, "North Germanic · Indo-European"),
    ("nob", "Norwegian Bokmål", "Germanic", 0, "North Germanic · Indo-European"),
    ("nno", "Norwegian Nynorsk", "Germanic", 0, "North Germanic · Indo-European"),
    ("isl", "Icelandic", "Germanic", 0, "North Germanic · Indo-European"),
    ("fao", "Faroese", "Germanic", 0, "North Germanic · Indo-European"),
    # Romance / Italic
    ("lat", "Latin", "Italic / Romance", 1, "Classical Italic · Indo-European"),
    ("ita", "Italian", "Italic / Romance", 1, "Italo-Romance · Indo-European"),
    ("fra", "French", "Italic / Romance", 1, "Gallo-Romance · Indo-European"),
    ("spa", "Spanish", "Italic / Romance", 1, "Ibero-Romance · Indo-European"),
    ("por_PT", "Portuguese", "Italic / Romance", 1, "Ibero-Romance · Indo-European"),
    ("glg", "Galician", "Italic / Romance", 1, "Ibero-Romance · Indo-European"),
    ("cat", "Catalan", "Italic / Romance", 1, "Occitano-Romance · Indo-European"),
    ("lnc", "Occitan", "Italic / Romance", 1, "Occitano-Romance · Indo-European"),
    ("ron_2006", "Romanian", "Italic / Romance", 1, "Eastern Romance · Indo-European"),
    ("cos", "Corsican", "Italic / Romance", 1, "Italo-Romance · Indo-European"),
    ("fur", "Friulian", "Italic / Romance", 1, "Rhaeto-Romance · Indo-European"),
    ("src", "Sardinian", "Italic / Romance", 1, "Southern Romance · Indo-European"),
    # Slavic
    ("pol", "Polish", "Slavic", 2, "West Slavic · Indo-European"),
    ("ces", "Czech", "Slavic", 2, "West Slavic · Indo-European"),
    ("slk", "Slovak", "Slavic", 2, "West Slavic · Indo-European"),
    ("hsb", "Upper Sorbian", "Slavic", 2, "West Slavic · Indo-European"),
    ("hrv", "Croatian", "Slavic", 2, "South Slavic · Indo-European"),
    ("bos_latn", "Bosnian", "Slavic", 2, "South Slavic · Indo-European"),
    ("slv", "Slovenian", "Slavic", 2, "South Slavic · Indo-European"),
    # Celtic
    ("gle", "Irish", "Celtic", 3, "Goidelic Celtic · Indo-European"),
    ("gla", "Scottish Gaelic", "Celtic", 3, "Goidelic Celtic · Indo-European"),
    ("cym", "Welsh", "Celtic", 3, "Brythonic Celtic · Indo-European"),
    ("bre", "Breton", "Celtic", 3, "Brythonic Celtic · Indo-European"),
    # Baltic & Albanian
    ("lit", "Lithuanian", "Baltic", 4, "East Baltic · Indo-European"),
    ("lav", "Latvian", "Baltic", 4, "East Baltic · Indo-European"),
    ("als", "Albanian", "Albanian", 4, "Albanian · Indo-European"),
    # Uralic
    ("fin", "Finnish", "Uralic", 5, "Finnic · Uralic"),
    ("est", "Estonian", "Uralic", 5, "Finnic · Uralic"),
    ("hun", "Hungarian", "Uralic", 5, "Ugric · Uralic"),
    ("sme", "Northern Sami", "Uralic", 5, "Sami · Uralic"),
    # Turkic
    ("tur", "Turkish", "Turkic", 6, "Oghuz · Turkic"),
    ("azj_latn", "Azerbaijani", "Turkic", 6, "Oghuz · Turkic"),
    ("tuk_latn", "Turkmen", "Turkic", 6, "Oghuz · Turkic"),
    ("uzn_latn", "Uzbek", "Turkic", 6, "Karluk · Turkic"),
    # Basque & Semitic (Maltese)
    ("eus", "Basque", "Basque", 7, "Language Isolate (Europe)"),
    ("mlt", "Maltese", "Semitic", 7, "Semitic · Afro-Asiatic (Latin script)"),
    # Austronesian
    ("ind", "Indonesian", "Austronesian", 8, "Malayo-Polynesian · Austronesian"),
    ("tgl", "Tagalog", "Austronesian", 8, "Philippine · Austronesian"),
    ("mri", "Māori", "Austronesian", 8, "Polynesian · Austronesian"),
    ("haw", "Hawaiian", "Austronesian", 8, "Polynesian · Austronesian"),
    ("plt", "Malagasy", "Austronesian", 8, "Barito · Austronesian"),
    # African
    ("swh", "Swahili", "Niger-Congo", 9, "Bantu · Niger-Congo"),
    ("yor", "Yoruba", "Niger-Congo", 9, "Volta-Niger · Niger-Congo"),
    ("hau_NG", "Hausa", "Afro-Asiatic", 9, "Chadic · Afro-Asiatic"),
    # Americas, SE Asia & Constructed
    ("qud", "Quechua", "Quechuan", 10, "Quechuan (Andes)"),
    ("gug", "Guaraní", "Tupian", 10, "Tupian (South America)"),
    ("vie", "Vietnamese", "Austroasiatic", 10, "Vietic · Austroasiatic"),
    ("epo", "Esperanto", "Constructed", 10, "Constructed International Auxiliary Language"),
]


def extract_udhr_text(z: zipfile.ZipFile, code: str) -> bytes | None:
    path = f"udhr-main/data/udhr/udhr_{code}.xml"
    if path not in z.namelist():
        return None
    raw = z.read(path)
    root = ET.fromstring(raw)
    chunks: list[str] = []
    for elem in root.iter():
        if elem.text and elem.text.strip():
            chunks.append(elem.text.strip())
    text = " ".join(chunks)
    text = re.sub(r"\s+", " ", text).strip().lower()
    data = text.encode("utf-8")
    if len(data) < 3000:
        return None
    return data


def compress_len(data: bytes) -> int:
    # Raw deflate stream (wbits=-15) avoids zlib header/adler32 overhead
    c = zlib.compressobj(level=9, wbits=-15)
    return len(c.compress(data) + c.flush())


def compute_benedetto_matrix(texts: list[bytes]) -> list[list[float]]:
    """
    Computes symmetric relative-entropy compression distance following
    Benedetto, Caglioti & Loreto (2002), PRL 88:048702:
      Split each UDHR text into a DISJOINT body `A` (first ~80%) and probe `a`
      (final ~2,000 bytes, never overlapping `A` so LZ77 cannot verbatim-copy `a`!):
        Delta(A, b) = Z(A + b) - Z(A)
        Delta(B, b) = Z(B + b) - Z(B)
        S(A || B)   = (Delta(A, b) - Delta(B, b)) / Delta(B, b)
        D(A, B)     = 0.5 * (S(A || B) + S(B || A))
    """
    n = len(texts)
    probe_len = 2000
    # Use consistent body window (up to 10,000 bytes) strictly disjoint from the final 2,000-byte probe
    ctx: list[bytes] = []
    probes: list[bytes] = []
    for t in texts:
        p_len = min(probe_len, max(800, len(t) // 5))
        body = t[:-p_len]
        if len(body) > 10000:
            body = body[-10000:]
        ctx.append(body)
        probes.append(t[-p_len:])

    z_ctx = [compress_len(c) for c in ctx]
    z_self = [compress_len(ctx[i] + probes[i]) - z_ctx[i] for i in range(n)]

    dist = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            z_ij = compress_len(ctx[i] + probes[j]) - z_ctx[i]
            z_ji = compress_len(ctx[j] + probes[i]) - z_ctx[j]
            d_ij = max(0.0, (z_ij - z_self[j]) / max(1.0, float(z_self[j])))
            d_ji = max(0.0, (z_ji - z_self[i]) / max(1.0, float(z_self[i])))
            d = 0.5 * (d_ij + d_ji)
            dist[i][j] = d
            dist[j][i] = d
    return dist


class NJNode:
    def __init__(self, name: str = "", family: str = "", color_idx: int = 11, gloss: str = "") -> None:
        self.name = name
        self.family = family
        self.color_idx = color_idx
        self.gloss = gloss
        self.children: list[tuple[NJNode, float]] = []  # (child, edge_length)
        self.neighbors: list[tuple[NJNode, float]] = []  # unrooted adjacency


def neighbor_joining(names: list[str], families: list[str], colors: list[int], glosses: list[str], dist: list[list[float]]) -> NJNode:
    """Exact Saitou & Nei (1987) Neighbor-Joining, midpoint-rooted."""
    active: list[NJNode] = [
        NJNode(names[i], families[i], colors[i], glosses[i]) for i in range(len(names))
    ]
    d_map: dict[tuple[int, int], float] = {}
    n = len(active)
    for i in range(n):
        for j in range(n):
            d_map[(i, j)] = dist[i][j]

    ids = list(range(n))
    nodes_by_id: dict[int, NJNode] = {i: active[i] for i in range(n)}
    next_id = n

    while len(ids) > 2:
        m = len(ids)
        r = {u: sum(d_map[(u, v)] for v in ids if v != u) for u in ids}

        best_q = float("inf")
        best_pair = (ids[0], ids[1])
        for idx_a in range(m):
            u = ids[idx_a]
            for idx_b in range(idx_a + 1, m):
                v = ids[idx_b]
                q = (m - 2) * d_map[(u, v)] - r[u] - r[v]
                if q < best_q:
                    best_q = q
                    best_pair = (u, v)

        u, v = best_pair
        duv = d_map[(u, v)]
        lu = max(0.004, 0.5 * duv + (r[u] - r[v]) / (2.0 * (m - 2)))
        lv = max(0.004, duv - lu)

        w_id = next_id
        next_id += 1
        w = NJNode()
        nodes_by_id[w_id] = w

        nu, nv = nodes_by_id[u], nodes_by_id[v]
        w.neighbors.append((nu, lu))
        nu.neighbors.append((w, lu))
        w.neighbors.append((nv, lv))
        nv.neighbors.append((w, lv))

        new_ids = [x for x in ids if x != u and x != v]
        d_map[(w_id, w_id)] = 0.0
        for x in new_ids:
            dwx = max(0.0, 0.5 * (d_map[(u, x)] + d_map[(v, x)] - duv))
            d_map[(w_id, x)] = dwx
            d_map[(x, w_id)] = dwx
        new_ids.append(w_id)
        ids = new_ids

    # Connect final 2 nodes
    u, v = ids[0], ids[1]
    final_len = max(0.004, d_map[(u, v)])
    nu, nv = nodes_by_id[u], nodes_by_id[v]
    nu.neighbors.append((nv, final_len))
    nv.neighbors.append((nu, final_len))

    # Midpoint rooting: find diameter path between leaves in the unrooted tree
    leaves = [nodes_by_id[i] for i in range(n)]

    def farthest(start: NJNode) -> tuple[NJNode, float, dict[NJNode, tuple[NJNode | None, float]]]:
        best_node = start
        best_d = 0.0
        parent: dict[NJNode, tuple[NJNode | None, float]] = {start: (None, 0.0)}
        stack: list[tuple[NJNode, float]] = [(start, 0.0)]
        while stack:
            cur, cur_d = stack.pop()
            if cur_d > best_d:
                best_d = cur_d
                best_node = cur
            for nb, w_len in cur.neighbors:
                if nb not in parent:
                    parent[nb] = (cur, w_len)
                    stack.append((nb, cur_d + w_len))
        return best_node, best_d, parent

    end_a, _, _ = farthest(leaves[0])
    end_b, diam, parent_map = farthest(end_a)

    # Walk back from end_b to end_a until crossing half-diameter
    half = diam * 0.5
    cur = end_b
    walked = 0.0
    root_edge = (end_b, end_a, final_len)
    split_a = half
    split_b = half
    while True:
        prev, edge_len = parent_map[cur]
        if prev is None:
            break
        if walked + edge_len >= half:
            split_cur = half - walked
            split_prev = edge_len - split_cur
            root_edge = (cur, prev, edge_len)
            split_a = max(0.004, split_cur)
            split_b = max(0.004, split_prev)
            break
        walked += edge_len
        cur = prev

    # Insert synthetic root along root_edge
    na, nb, _ = root_edge
    na.neighbors = [(x, l) for x, l in na.neighbors if x is not nb]
    nb.neighbors = [(x, l) for x, l in nb.neighbors if x is not na]

    root = NJNode(name="Human Languages (Zipping Tree)", family="World Languages", color_idx=11, gloss="Reconstructed purely via zlib compression distance (Benedetto et al. 2002)")
    root.neighbors.append((na, split_a))
    na.neighbors.append((root, split_a))
    root.neighbors.append((nb, split_b))
    nb.neighbors.append((root, split_b))

    # Orient rooted children
    def orient(node: NJNode, par: NJNode | None) -> None:
        node.children = []
        for nb_node, elen in node.neighbors:
            if nb_node is par:
                continue
            node.children.append((nb_node, elen))
            orient(nb_node, node)

    orient(root, None)
    return root


def annotate_recovered_clades(root: NJNode) -> None:
    """
    Annotates internal NJ nodes with family names ONLY when zlib naturally clustered
    all (or >=85% of) descendants from the same language family, keeping the tree
    100% honest to the compression output while making recovered families readable!
    """
    ie_families = {"Germanic", "Italic / Romance", "Slavic", "Celtic", "Baltic", "Albanian"}
    used_names: set[str] = set()

    def collect_leaves(node: NJNode) -> list[NJNode]:
        if not node.children:
            return [node]
        res: list[NJNode] = []
        for ch, _ in node.children:
            res.extend(collect_leaves(ch))
        return res

    # Sort children by richness for cleaner visual layout
    def walk(node: NJNode, is_root: bool) -> list[NJNode]:
        if not node.children:
            return [node]
        all_leaves: list[NJNode] = []
        child_sizes: list[tuple[int, NJNode, float]] = []
        for ch, elen in node.children:
            lvs = walk(ch, False)
            all_leaves.extend(lvs)
            child_sizes.append((len(lvs), ch, elen))
        child_sizes.sort(key=lambda t: (-t[0], t[1].name))
        node.children = [(ch, elen) for _, ch, elen in child_sizes]

        if is_root:
            return all_leaves

        fams = [lf.family for lf in all_leaves]
        fam_counts: dict[str, int] = {}
        for f in fams:
            fam_counts[f] = fam_counts.get(f, 0) + 1
        top_fam, top_cnt = max(fam_counts.items(), key=lambda kv: kv[1])
        purity = top_cnt / len(all_leaves)

        # Assign dominant color if pure enough
        if purity >= 0.75:
            for lf in all_leaves:
                if lf.family == top_fam:
                    node.color_idx = lf.color_idx
                    break
        else:
            node.color_idx = 11

        # Name the highest pure monophyletic cluster of each major family
        if purity == 1.0 and len(all_leaves) >= 2:
            if top_fam not in used_names:
                # Only name at the highest pure node (check happens bottom-up, so overwrite parent if parent is also pure!)
                node.name = f"{top_fam} cluster"
                node.gloss = f"Pure {top_fam} cluster recovered by zlib compression ({len(all_leaves)} languages)"
                used_names.add(top_fam)
        elif all(f in ie_families for f in fams) and len(all_leaves) >= 8:
            if "Indo-European" not in used_names:
                node.name = "Indo-European cluster"
                node.gloss = f"Indo-European languages grouped by zlib ({len(all_leaves)} languages)"
                used_names.add("Indo-European")
        return all_leaves

    # Actually do top-down labeling so the HIGHEST pure clade gets the family name (not a tiny 2-leaf twig!)
    def walk_top_down(node: NJNode, is_root: bool) -> None:
        if not node.children:
            return
        lvs = collect_leaves(node)
        if not is_root:
            fams = [lf.family for lf in lvs]
            fam_counts: dict[str, int] = {}
            for f in fams:
                fam_counts[f] = fam_counts.get(f, 0) + 1
            top_fam, top_cnt = max(fam_counts.items(), key=lambda kv: kv[1])
            purity = top_cnt / len(lvs)
            if purity >= 0.75:
                for lf in lvs:
                    if lf.family == top_fam:
                        node.color_idx = lf.color_idx
                        break
            else:
                node.color_idx = 11

            if purity == 1.0 and len(lvs) >= 2 and top_fam not in used_names:
                node.name = top_fam
                node.gloss = f"{top_fam} cluster recovered purely from zlib compression ({len(lvs)} languages)"
                used_names.add(top_fam)
            elif all(f in ie_families for f in fams) and len(set(fams)) >= 3 and "Indo-European" not in used_names:
                node.name = "Indo-European"
                node.gloss = f"Multi-branch Indo-European cluster recovered by zlib ({len(lvs)} languages)"
                used_names.add("Indo-European")

        # Sort children richest first
        node.children.sort(key=lambda pair: (-len(collect_leaves(pair[0])), pair[0].name))
        for ch, _ in node.children:
            walk_top_down(ch, False)

    walk_top_down(root, True)


def serialize(root: NJNode) -> dict:
    names: list[str] = []
    ranks: list[str] = []
    parents: list[int] = []
    leaf_counts: list[int] = []
    colors: list[int] = []
    branch_len: list[float] = []
    glosses: list[str] = []

    def count_lvs(n: NJNode) -> int:
        if not n.children:
            return 1
        return sum(count_lvs(ch) for ch, _ in n.children)

    def walk(node: NJNode, parent_idx: int, elen: float) -> None:
        my_idx = len(names)
        names.append(node.name)
        ranks.append("language" if not node.children else ("family" if node.name else "cluster"))
        parents.append(parent_idx)
        leaf_counts.append(count_lvs(node))
        colors.append(node.color_idx)
        branch_len.append(round(elen, 4))
        glosses.append(node.gloss)
        for ch, child_len in node.children:
            walk(ch, my_idx, child_len)

    walk(root, -1, 0.0)
    return {
        "title": "Human Languages — Zipping Tree (Benedetto et al. 2002)",
        "source": "Unicode UDHR corpus clustered via zlib relative-entropy compression distance + Neighbor-Joining",
        "unitLabel": "languages",
        "distanceUnit": "compression",
        "hasRealDates": False,
        "speciesCount": leaf_counts[0],
        "nodeCount": len(names),
        "palette": PALETTE,
        "names": names,
        "ranks": ranks,
        "parents": parents,
        "leafCounts": leaf_counts,
        "colors": colors,
        "branchMa": branch_len,
        "glosses": glosses,
    }


def main() -> None:
    if not UDHR_ZIP.exists():
        raise FileNotFoundError(f"Missing {UDHR_ZIP}")

    loaded_names: list[str] = []
    loaded_families: list[str] = []
    loaded_colors: list[int] = []
    loaded_glosses: list[str] = []
    loaded_texts: list[bytes] = []

    with zipfile.ZipFile(UDHR_ZIP) as z:
        for code, name, fam, col, gloss in TARGETS:
            txt = extract_udhr_text(z, code)
            if txt is None:
                print(f"  [skip] missing/short UDHR text for {code} ({name})")
                continue
            loaded_names.append(name)
            loaded_families.append(fam)
            loaded_colors.append(col)
            loaded_glosses.append(gloss)
            loaded_texts.append(txt)

    print(f"Loaded {len(loaded_texts)} UDHR translations. Computing Benedetto et al. zlib distance matrix...")
    dist = compute_benedetto_matrix(loaded_texts)

    # Sanity print nearest neighbor for a few iconic languages!
    for check in ["English", "Spanish", "Polish", "Finnish", "Turkish", "Irish", "Indonesian"]:
        if check in loaded_names:
            idx = loaded_names.index(check)
            nbs = sorted([(dist[idx][j], loaded_names[j]) for j in range(len(loaded_names)) if j != idx])[:3]
            print(f"  {check:12s} nearest by zlib: " + ", ".join(f"{n} ({d:.3f})" for d, n in nbs))

    root = neighbor_joining(loaded_names, loaded_families, loaded_colors, loaded_glosses, dist)
    annotate_recovered_clades(root)
    payload = serialize(root)

    OUT_FILE.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_FILE, "w", encoding="utf-8") as f:
        json.dump(payload, f, separators=(",", ":"))

    size_kb = OUT_FILE.stat().st_size / 1024
    print(f"Wrote {OUT_FILE} ({size_kb:.1f} KB, {payload['speciesCount']} languages, {payload['nodeCount']} nodes)")


if __name__ == "__main__":
    main()
