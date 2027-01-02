#!/usr/bin/env python3
"""
Import any published phylogenetic or phylogenomic tree (Newick, IQ-TREE .cf.tree,
NEXUS with TRANSLATE, PhyloXML, .gz, or .zip) from a URL or local file straight
into a 3D Fractal Tree dataset (`web/public/data/<slug>.fractal.json`).

Highlights:
  - No browser CORS limits: downloads directly from GitHub, Zenodo, Dryad,
    Figshare, TreeBASE, OpenTree, or journal supplementary links.
  - Auto-normalizes GitHub `/blob/` -> raw.githubusercontent.com and Zenodo
    file URLs -> `?download=1`.
  - Transparently extracts `.gz` and `.zip` archives (picking the best tree file).
  - Parses IQ-TREE concordance labels (`UFBoot/gCF/sCF`, `SH-aLRT/UFBoot/gCF/sCF`)
    and `[&gCF=...,sCF=...,posterior=...]` comments — automatically activating
    3D Spanish Moss mode (`isPhylogenomic: true`) when concordance values exist!
  - Iterative parser & converter (handles 50,000+ tip genomic trees without
    hitting Python's recursion limit).
  - Optional `--doi <DOI>` pulls citation metadata from CrossRef and updates
    `data/phylogenomic_events.json` + `web/src/generatedSources.ts`.
  - Optional `--register` adds the new tree straight to the `web/index.html`
    dataset dropdown.

Examples:
  python3 scripts/import_newick_study.py \\
    --url https://github.com/user/repo/blob/main/species.cf.tree \\
    --slug birds-2026 --title "363-Bird Phylogenome" --doi 10.1038/s41586-024-07323-1 --register

  python3 scripts/import_newick_study.py \\
    --file ./my_study.nex --slug my-study --root-age-ma 66
"""

from __future__ import annotations

import argparse
import datetime as dt
import gzip
import io
import json
import math
import re
import subprocess
import sys
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple

REPO_ROOT = Path(__file__).resolve().parent.parent
WEB_DATA_DIR = REPO_ROOT / "web" / "public" / "data"
INDEX_HTML = REPO_ROOT / "web" / "index.html"
REGISTRY_PATH = REPO_ROOT / "data" / "phylogenomic_events.json"
SYNC_SCRIPT = REPO_ROOT / "scripts" / "sync_phylogenomic_registry.py"

USER_AGENT = "PhyloTree3D-StudyImporter/1.0 (https://github.com/phylogenetic-tree-project)"

PALETTE = [
    "#579961",
    "#3a7bd5",
    "#47a896",
    "#c97a3a",
    "#8b5cf6",
    "#d95b7a",
    "#38a3d1",
    "#a89b32",
    "#2f9e6f",
    "#e07a5f",
    "#6366f1",
    "#14b8a6",
    "#d97706",
    "#ec4899",
    "#65a30d",
    "#0ea5e9",
]

TREE_FILE_PRIORITY = (
    ".cf.tree",
    ".treefile",
    ".nwk",
    ".newick",
    ".tre",
    ".tree",
    ".nex",
    ".nexus",
    ".xml",
    ".phyloxml",
)


@dataclass
class CladeNode:
    name: str = ""
    branch_length: Optional[float] = None
    confidence: Optional[float] = None
    gloss: Optional[str] = None
    has_concordance: bool = False
    children: List["CladeNode"] = field(default_factory=list)


def normalize_tree_url(raw_url: str) -> str:
    """Convert common web-viewer URLs (GitHub blob, Gist, Zenodo) to raw file downloads."""
    trimmed = raw_url.strip()
    if not trimmed:
        return trimmed
    try:
        parsed = urllib.parse.urlparse(trimmed)
    except ValueError:
        return trimmed

    host = parsed.netloc.lower()
    path = parsed.path

    # GitHub /blob/ -> raw.githubusercontent.com
    if host in ("github.com", "www.github.com"):
        m = re.match(r"^/([^/]+)/([^/]+)/blob/(.+)$", path)
        if m:
            return f"https://raw.githubusercontent.com/{m.group(1)}/{m.group(2)}/{m.group(3)}"
        m_raw = re.match(r"^/([^/]+)/([^/]+)/raw/(.+)$", path)
        if m_raw:
            return f"https://raw.githubusercontent.com/{m_raw.group(1)}/{m_raw.group(2)}/{m_raw.group(3)}"

    # GitHub Gist -> raw
    if host == "gist.github.com" and "/raw" not in path:
        return f"https://gist.githubusercontent.com{path.rstrip('/')}/raw"

    # Zenodo file page -> append ?download=1
    if host in ("zenodo.org", "www.zenodo.org") and "/files/" in path:
        qs = urllib.parse.parse_qs(parsed.query)
        if "download" not in qs:
            sep = "&" if parsed.query else "?"
            return f"{trimmed}{sep}download=1"

    return trimmed


def slugify(text: str) -> str:
    s = re.sub(r"[^a-z0-9]+", "-", text.lower()).strip("-")
    return s or "imported-tree"


def infer_name_from_source(source_str: str) -> str:
    cleaned = source_str.split("?")[0].split("#")[0]
    base = Path(cleaned).name
    for ext in (
        ".fractal.json",
        ".cf.tree",
        ".treefile",
        ".phyloxml",
        ".newick",
        ".nexus",
        ".nwk",
        ".nex",
        ".tre",
        ".tree",
        ".xml",
        ".gz",
        ".zip",
        ".txt",
    ):
        if base.lower().endswith(ext):
            base = base[: -len(ext)]
    return re.sub(r"[_-]+", " ", base).strip() or "Imported Tree"


def extract_tree_payload(raw_bytes: bytes, source_hint: str) -> Tuple[str, str]:
    """Handle .gz and .zip archives transparently and return (text, effective_filename)."""
    hint_lower = source_hint.lower().split("?")[0]

    # Check gzip magic bytes or .gz extension
    if raw_bytes[:2] == b"\x1f\x8b" or hint_lower.endswith(".gz"):
        raw_bytes = gzip.decompress(raw_bytes)
        if hint_lower.endswith(".gz"):
            source_hint = source_hint[:-3]
            hint_lower = source_hint.lower()

    # Check zip magic bytes or .zip extension
    if raw_bytes[:4] == b"PK\x03\x04" or hint_lower.endswith(".zip"):
        with zipfile.ZipFile(io.BytesIO(raw_bytes)) as zf:
            candidates = [
                n for n in zf.namelist()
                if not n.endswith("/") and not Path(n).name.startswith(".") and "__MACOSX" not in n
            ]
            if not candidates:
                raise ValueError("ZIP archive contains no files.")

            def rank(name: str) -> Tuple[int, int]:
                low = name.lower()
                for idx, ext in enumerate(TREE_FILE_PRIORITY):
                    if low.endswith(ext):
                        return (idx, len(name))
                return (len(TREE_FILE_PRIORITY) + 1, len(name))

            candidates.sort(key=rank)
            chosen = candidates[0]
            data = zf.read(chosen)
            if data[:2] == b"\x1f\x8b":
                data = gzip.decompress(data)
            return data.decode("utf-8", errors="replace"), chosen

    return raw_bytes.decode("utf-8", errors="replace"), source_hint


def download_url_bytes(url: str, timeout: int = 45) -> bytes:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read()


def clean_label(raw: str) -> str:
    s = raw.strip()
    if (s.startswith("'") and s.endswith("'")) or (s.startswith('"') and s.endswith('"')):
        s = s[1:-1]
    return re.sub(r"_+", " ", s).strip()


def parse_support_label(
    raw_label: str, is_internal: bool
) -> Tuple[str, Optional[float], Optional[str], bool]:
    """
    Parse IQ-TREE slash-separated concordance labels & numeric bootstrap/posterior supports.
    Returns (display_name, confidence_0_to_100, gloss, has_concordance).
    """
    label = clean_label(raw_label)
    if not label:
        return "", None, None, False

    if is_internal and "/" in label:
        parts = [p.strip() for p in label.split("/")]
        nums: List[Optional[float]] = []
        for p in parts:
            if p in ("-", "NA", "nan", ""):
                nums.append(None)
            else:
                try:
                    nums.append(float(p))
                except ValueError:
                    nums.append(None)

        if any(v is not None for v in nums):
            # 3-part IQ-TREE: UFBoot/gCF/sCF
            if len(parts) == 3 and nums[1] is not None:
                ufboot, gcf, scf = nums[0], nums[1], nums[2]
                conf = max(0.0, min(100.0, gcf))
                bits = [f"gCF {round(gcf)}%"]
                if scf is not None:
                    bits.append(f"sCF {round(scf)}%")
                if ufboot is not None:
                    bits.append(f"UFBoot {round(ufboot)}%")
                return "", conf, f"IQ-TREE concordance: {' · '.join(bits)}", True

            # 4-part IQ-TREE: SH-aLRT/UFBoot/gCF/sCF
            if len(parts) == 4 and nums[2] is not None:
                shalrt, ufboot, gcf, scf = nums[0], nums[1], nums[2], nums[3]
                conf = max(0.0, min(100.0, gcf))
                bits = [f"gCF {round(gcf)}%"]
                if scf is not None:
                    bits.append(f"sCF {round(scf)}%")
                if ufboot is not None:
                    bits.append(f"UFBoot {round(ufboot)}%")
                if shalrt is not None:
                    bits.append(f"SH-aLRT {round(shalrt)}%")
                return "", conf, f"IQ-TREE concordance: {' · '.join(bits)}", True

            # 2-part support: e.g. SH-aLRT/UFBoot or UFBoot/gCF
            if len(parts) == 2 and (nums[0] is not None or nums[1] is not None):
                a, b = nums[0], nums[1]
                primary = b if b is not None else a
                assert primary is not None
                conf = primary * 100.0 if 0.0 <= primary <= 1.0 else primary
                conf = max(0.0, min(100.0, conf))
                return "", conf, f"Branch support: {parts[0]} / {parts[1]}", False

    if is_internal and re.fullmatch(r"\d+(?:\.\d+)?", label):
        num = float(label)
        if 0.0 <= num <= 1.0:
            return "", round(num * 100.0, 2), f"Posterior / support: {num:.2f}", False
        if num <= 100.0:
            return "", round(num, 2), f"Bootstrap support: {round(num)}%", False

    return label, None, None, False


def parse_bracket_comment_meta(comment: str) -> Tuple[Optional[float], Optional[str], bool]:
    """Extract IQ-TREE / BEAST / FigTree `[&gCF=...,sCF=...,posterior=...]` & NHX annotations."""
    trimmed = comment.strip()
    if not trimmed.startswith("&"):
        return None, None, False

    def find_num(pattern: str) -> Optional[float]:
        m = re.search(pattern, trimmed, flags=re.IGNORECASE)
        if not m:
            return None
        try:
            return float(m.group(1))
        except ValueError:
            return None

    gcf = find_num(r"(?:^|[,:&\s])gCF\s*=\s*([0-9]+(?:\.[0-9]+)?)")
    scf = find_num(r"(?:^|[,:&\s])sCF\s*=\s*([0-9]+(?:\.[0-9]+)?)")
    ufboot = find_num(r"(?:^|[,:&\s])(?:UFboot|bootstrap|boot|label|B)\s*=\s*([0-9]+(?:\.[0-9]+)?)")
    posterior = find_num(r"(?:^|[,:&\s])(?:posterior|prob|pp)\s*=\s*([0-9]+(?:\.[0-9]+)?)")

    if gcf is not None:
        conf = max(0.0, min(100.0, gcf * 100.0 if gcf <= 1.0 else gcf))
        bits = [f"gCF {round(conf)}%"]
        if scf is not None:
            scf_pct = scf * 100.0 if scf <= 1.0 else scf
            bits.append(f"sCF {round(scf_pct)}%")
        if ufboot is not None:
            bits.append(f"UFBoot {round(ufboot)}%")
        return conf, f"IQ-TREE concordance: {' · '.join(bits)}", True

    if posterior is not None:
        conf = max(0.0, min(100.0, posterior * 100.0 if posterior <= 1.0 else posterior))
        return round(conf, 2), f"Posterior probability: {round(conf)}%", False

    if ufboot is not None:
        conf = max(0.0, min(100.0, ufboot * 100.0 if ufboot <= 1.0 else ufboot))
        return round(conf, 2), f"Bootstrap support: {round(conf)}%", False

    return None, None, False


def parse_newick(
    raw_text: str, translate_map: Optional[Dict[str, str]] = None, tree_index: int = 0
) -> CladeNode:
    """Iterative Newick parser supporting quoted labels, `[&...]` comments, and IQ-TREE gCF."""
    # Split out the Nth tree if multiple semicolon-terminated trees exist
    trees: List[str] = []
    buf: List[str] = []
    in_quote: Optional[str] = None
    in_bracket = 0
    for ch in raw_text:
        if in_quote:
            buf.append(ch)
            if ch == in_quote:
                in_quote = None
            continue
        if in_bracket > 0:
            buf.append(ch)
            if ch == "[":
                in_bracket += 1
            elif ch == "]":
                in_bracket -= 1
            continue
        if ch in ("'", '"'):
            in_quote = ch
            buf.append(ch)
        elif ch == "[":
            in_bracket += 1
            buf.append(ch)
        elif ch == ";":
            s = "".join(buf).strip()
            if s:
                trees.append(s)
            buf = []
        else:
            buf.append(ch)
    leftover = "".join(buf).strip()
    if leftover and "(" in leftover:
        trees.append(leftover)

    if not trees:
        raise ValueError("No valid Newick tree found.")
    if tree_index < 0 or tree_index >= len(trees):
        raise ValueError(f"Requested --tree-index {tree_index}, but file only contains {len(trees)} tree(s).")

    text = trees[tree_index]
    n = len(text)
    i = 0

    def skip_ws_and_comments() -> List[str]:
        nonlocal i
        comments: List[str] = []
        while i < n:
            if text[i].isspace():
                i += 1
            elif text[i] == "[":
                start = i + 1
                depth = 1
                i += 1
                while i < n and depth > 0:
                    if text[i] == "[":
                        depth += 1
                    elif text[i] == "]":
                        depth -= 1
                    i += 1
                comments.append(text[start : i - 1])
            else:
                break
        return comments

    def read_token() -> Tuple[str, List[str]]:
        nonlocal i
        comments = skip_ws_and_comments()
        if i >= n:
            return "", comments
        if text[i] in ("'", '"'):
            quote = text[i]
            i += 1
            out: List[str] = []
            while i < n:
                ch = text[i]
                if ch == quote:
                    if i + 1 < n and text[i + 1] == quote:
                        out.append(quote)
                        i += 2
                        continue
                    i += 1
                    break
                out.append(ch)
                i += 1
            comments.extend(skip_ws_and_comments())
            return "".join(out), comments
        start = i
        while i < n and text[i] not in "(),:;[]":
            i += 1
        val = text[start:i].strip()
        comments.extend(skip_ws_and_comments())
        return val, comments

    def finish_node(node: CladeNode) -> None:
        nonlocal i
        raw_label, comments = read_token()
        is_internal = len(node.children) > 0
        if not is_internal and translate_map and raw_label in translate_map:
            raw_label = translate_map[raw_label]
        name, conf, gloss, has_conc = parse_support_label(raw_label, is_internal)
        node.name = name
        node.confidence = conf
        node.gloss = gloss
        node.has_concordance = has_conc

        if i < n and text[i] == ":":
            i += 1
            len_tok, len_comments = read_token()
            comments.extend(len_comments)
            if len_tok:
                try:
                    val = float(len_tok)
                    if math.isfinite(val):
                        node.branch_length = max(0.0, val)
                except ValueError:
                    pass

        for c in comments:
            c_conf, c_gloss, c_conc = parse_bracket_comment_meta(c)
            if c_conf is not None and (c_conc or node.confidence is None):
                node.confidence = c_conf
            if c_conc:
                node.has_concordance = True
            if c_gloss and (c_conc or node.gloss is None):
                node.gloss = c_gloss

    # Iterative descent using explicit stack
    root = CladeNode()
    stack: List[CladeNode] = [root]

    while i < n:
        skip_ws_and_comments()
        if i >= n:
            break
        ch = text[i]
        if ch == "(":
            i += 1
            child = CladeNode()
            stack[-1].children.append(child)
            stack.append(child)
        elif ch == ",":
            i += 1
            if len(stack) < 2:
                raise ValueError("Malformed Newick: unexpected ',' outside parentheses.")
            stack.pop()
            sibling = CladeNode()
            stack[-1].children.append(sibling)
            stack.append(sibling)
        elif ch == ")":
            i += 1
            if len(stack) < 2:
                raise ValueError("Malformed Newick: unmatched ')'.")
            stack.pop()
            finish_node(stack[-1])
        else:
            finish_node(stack[-1])

    if not root.name:
        root.name = "Root"
    return root


def parse_nexus(raw_text: str, tree_index: int = 0) -> CladeNode:
    """Parse NEXUS `#NEXUS` files with `BEGIN TREES;` and optional `TRANSLATE` table."""
    m_block = re.search(r"BEGIN\s+TREES\s*;([\s\S]*?)END\s*;", raw_text, flags=re.IGNORECASE)
    body = m_block.group(1) if m_block else raw_text

    translate_map: Dict[str, str] = {}
    m_trans = re.search(r"\bTRANSLATE\b([\s\S]*?);", body, flags=re.IGNORECASE)
    if m_trans:
        for entry in m_trans.group(1).split(","):
            entry = re.sub(r"\[[^\]]*\]", "", entry).strip()
            if not entry:
                continue
            m_pair = re.match(r"^(\S+)\s+(.+)$", entry)
            if m_pair:
                translate_map[m_pair.group(1).strip()] = clean_label(m_pair.group(2))

    # Find all TREE definitions
    tree_newicks: List[str] = []
    for m_tree in re.finditer(
        r"\bU?TREE\s+[^=]*=\s*(?:\[[^\]]*\]\s*)*(\([\s\S]*?;)",
        body,
        flags=re.IGNORECASE,
    ):
        tree_newicks.append(m_tree.group(1))

    if not tree_newicks:
        # Fallback: first parenthesis to semicolon
        m_fb = re.search(r"(\([\s\S]*?;)", body)
        if not m_fb:
            raise ValueError("No TREE entry found inside NEXUS file.")
        tree_newicks.append(m_fb.group(1))

    if tree_index < 0 or tree_index >= len(tree_newicks):
        raise ValueError(
            f"Requested --tree-index {tree_index}, but NEXUS file only has {len(tree_newicks)} tree(s)."
        )
    return parse_newick(tree_newicks[tree_index], translate_map=translate_map or None, tree_index=0)


def parse_phyloxml(raw_text: str) -> CladeNode:
    root_el = ET.fromstring(raw_text)

    def strip_ns(tag: str) -> str:
        return tag.split("}", 1)[-1]

    first_clade = None
    for el in root_el.iter():
        if strip_ns(el.tag) == "clade":
            first_clade = el
            break
    if first_clade is None:
        raise ValueError("No <clade> elements found in PhyloXML.")

    def convert(el: ET.Element) -> CladeNode:
        node = CladeNode()
        bl_attr = el.attrib.get("branch_length")
        if bl_attr:
            try:
                node.branch_length = max(0.0, float(bl_attr))
            except ValueError:
                pass
        for child in el:
            tag = strip_ns(child.tag)
            if tag == "name" and child.text:
                node.name = child.text.strip()
            elif tag == "branch_length" and child.text:
                try:
                    node.branch_length = max(0.0, float(child.text.strip()))
                except ValueError:
                    pass
            elif tag == "confidence" and child.text:
                try:
                    val = float(child.text.strip())
                    node.confidence = val * 100.0 if 0.0 <= val <= 1.0 else val
                except ValueError:
                    pass
            elif tag == "clade":
                node.children.append(convert(child))
        return node

    res = convert(first_clade)
    if not res.name:
        res.name = "Root"
    return res


def parse_tree_text(raw_text: str, filename_hint: str = "", tree_index: int = 0) -> CladeNode:
    trimmed = raw_text.lstrip()
    low_name = filename_hint.lower()
    if trimmed.startswith("<") or low_name.endswith(".xml") or low_name.endswith(".phyloxml"):
        return parse_phyloxml(trimmed)
    if (
        re.match(r"^#nexus\b", trimmed, flags=re.IGNORECASE)
        or re.search(r"\bBEGIN\s+TREES\s*;", trimmed, flags=re.IGNORECASE)
        or low_name.endswith(".nex")
        or low_name.endswith(".nexus")
    ):
        return parse_nexus(trimmed, tree_index=tree_index)
    return parse_newick(trimmed, tree_index=tree_index)


def clade_to_fractal_json(
    root: CladeNode,
    title: str,
    source: str,
    unit_label: str = "species",
    root_age_ma: Optional[float] = None,
    force_phylogenomic: bool = False,
) -> dict:
    """Convert CladeNode hierarchy iteratively into the compact `.fractal.json` v1 schema."""
    # BFS traversal to assign contiguous integer IDs
    nodes: List[CladeNode] = [root]
    parents: List[int] = [-1]
    colors: List[int] = [0]

    # Assign distinct palette colors to major sub-clades near the root
    seed_targets: List[CladeNode] = list(root.children)
    if len(seed_targets) == 2 and all(len(c.children) >= 2 for c in seed_targets):
        expanded: List[CladeNode] = []
        for c in seed_targets:
            expanded.extend(c.children)
        seed_targets = expanded
    seed_color_map = {id(c): (idx % len(PALETTE)) for idx, c in enumerate(seed_targets)}

    idx = 0
    while idx < len(nodes):
        cur = nodes[idx]
        cur_col = colors[idx]
        for child in cur.children:
            nodes.append(child)
            parents.append(idx)
            colors.append(seed_color_map.get(id(child), cur_col))
        idx += 1

    n = len(nodes)
    # Bottom-up leaf counts
    leaf_counts = [0] * n
    for i in range(n - 1, -1, -1):
        if not nodes[i].children:
            leaf_counts[i] = 1
        p = parents[i]
        if p >= 0:
            leaf_counts[p] += leaf_counts[i]

    names = [nd.name or "" for nd in nodes]
    if not names[0]:
        names[0] = title

    any_branch_len = any(nd.branch_length is not None and nd.branch_length > 0 for nd in nodes[1:])
    any_conf = any(nd.confidence is not None for nd in nodes)
    any_conc = any(nd.has_concordance for nd in nodes)
    any_gloss = any(nd.gloss for nd in nodes)

    branch_ma: Optional[List[float]] = None
    age_ma: Optional[List[float]] = None

    if any_branch_len:
        raw_bl = [max(0.0, nd.branch_length or 0.0) for nd in nodes]
        raw_bl[0] = 0.0
        dist_from_root = [0.0] * n
        tip_dists: List[float] = []
        max_dist = 0.0
        for i in range(1, n):
            d = dist_from_root[parents[i]] + raw_bl[i]
            dist_from_root[i] = d
            if d > max_dist:
                max_dist = d
            if not nodes[i].children:
                tip_dists.append(d)

        # Optional user-specified root calibration
        scale = 1.0
        if root_age_ma is not None and root_age_ma > 0 and max_dist > 0:
            scale = root_age_ma / max_dist
        raw_bl = [round(v * scale, 5) for v in raw_bl]
        dist_from_root = [d * scale for d in dist_from_root]
        tip_dists = [d * scale for d in tip_dists]
        max_dist *= scale
        branch_ma = raw_bl

        # Detect ultrametric or time-calibrated tree
        if max_dist > 0 and tip_dists:
            min_tip = min(tip_dists)
            max_tip = max(tip_dists)
            is_ultrametric = (max_tip - min_tip) / max_tip < 0.08
            looks_like_ma = root_age_ma is not None or (max_dist >= 2.0 and max_dist <= 4500.0)
            if is_ultrametric and looks_like_ma:
                age_ma = [round(max(0.0, max_tip - d), 4) for d in dist_from_root]

    out: dict = {
        "version": 1,
        "title": title,
        "source": source,
        "unitLabel": unit_label,
        "speciesCount": leaf_counts[0],
        "nodeCount": n,
        "palette": PALETTE,
        "names": names,
        "parents": parents,
        "colors": colors,
        "leafCounts": leaf_counts,
    }
    if branch_ma is not None:
        out["branchMa"] = branch_ma
    if age_ma is not None:
        out["ageMa"] = age_ma
    if any_conf:
        out["confidences"] = [
            round(nd.confidence, 2) if nd.confidence is not None else -1 for nd in nodes
        ]
    if any_gloss:
        out["glosses"] = [nd.gloss or "" for nd in nodes]
    if any_conc or force_phylogenomic:
        out["isPhylogenomic"] = True
        out["reticulations"] = []
        out["wgdEvents"] = []
        out["altTopologies"] = []

    return out


def fetch_crossref_citation(doi: str) -> Optional[dict]:
    clean_doi = re.sub(r"^https?://(?:dx\.)?doi\.org/", "", doi.strip(), flags=re.IGNORECASE)
    url = f"https://api.crossref.org/works/{urllib.parse.quote(clean_doi, safe='')}"
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=20) as resp:
        data = json.loads(resp.read().decode("utf-8"))
    msg = data.get("message", {})
    authors_raw = msg.get("author") or []
    if authors_raw:
        first = authors_raw[0].get("family") or authors_raw[0].get("name") or "Unknown"
        authors = f"{first} et al." if len(authors_raw) > 1 else first
    else:
        authors = "Unknown"
    date_parts = (
        (msg.get("published-print") or msg.get("published-online") or msg.get("issued") or {})
        .get("date-parts", [[None]])[0]
    )
    year = str(date_parts[0]) if date_parts and date_parts[0] else str(dt.date.today().year)
    title_list = msg.get("title") or []
    paper_title = re.sub(r"<[^>]+>", "", title_list[0]).strip() if title_list else clean_doi
    container_list = msg.get("container-title") or []
    venue = container_list[0] if container_list else "Preprint / Journal"
    volume = msg.get("volume")
    page = msg.get("page")
    if volume and page:
        venue = f"{venue} {volume}: {page}"
    elif volume:
        venue = f"{venue} {volume}"
    return {
        "authors": authors,
        "year": year,
        "title": paper_title,
        "venue": venue,
        "doi": clean_doi,
        "url": f"https://doi.org/{clean_doi}",
    }


def register_doi_in_registry(slug: str, citation: dict, note: str) -> None:
    if not REGISTRY_PATH.exists():
        print(f"Warning: {REGISTRY_PATH} not found; skipping registry update.", file=sys.stderr)
        return
    reg = json.loads(REGISTRY_PATH.read_text(encoding="utf-8"))
    doi_low = citation["doi"].lower()
    known = reg.setdefault("knownDois", [])
    if not any(d.lower() == doi_low for d in known):
        known.append(citation["doi"])
        known.sort()

    entries = reg.setdefault("entries", [])
    entry_id = f"study-{slug}"
    if not any(e.get("id") == entry_id for e in entries):
        entries.append(
            {
                "id": entry_id,
                "status": "active",
                "addedDate": dt.date.today().isoformat(),
                "datasets": [slug],
                "citation": {**citation, "note": note},
                "nodeUpdates": [],
                "graftNodes": [],
                "reticulations": [],
                "viralIntegrations": [],
                "wgdEvents": [],
                "altTopologies": [],
            }
        )
        REGISTRY_PATH.write_text(json.dumps(reg, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        print(f"Added citation '{citation['authors']} ({citation['year']})' to {REGISTRY_PATH.relative_to(REPO_ROOT)}")
        if SYNC_SCRIPT.exists():
            subprocess.run([sys.executable, str(SYNC_SCRIPT)], check=False)


def register_in_index_html(slug: str, title: str, species_count: int, unit_label: str, is_phylogenomic: bool) -> None:
    if not INDEX_HTML.exists():
        print(f"Warning: {INDEX_HTML} not found; skipping HTML registration.", file=sys.stderr)
        return
    html = INDEX_HTML.read_text(encoding="utf-8")
    option_val = f"/data/{slug}.fractal.json"
    if option_val in html:
        print(f"Dataset {option_val} is already listed in web/index.html.")
        return

    esc_title = (
        title.replace("&", "&amp;")
        .replace("<", "&lt;")
        .replace(">", "&gt;")
    )
    option_line = (
        f'              <option value="{option_val}">'
        f"{esc_title} — {species_count:,} {unit_label.capitalize()}</option>\n"
    )
    anchor_group = (
        'label="Phylogenomics, Retroviruses &amp; Genome Networks"'
        if is_phylogenomic
        else 'label="Biology &amp; Evolution"'
    )
    pos = html.find(anchor_group)
    if pos == -1:
        print("Warning: Could not find target <optgroup> in web/index.html.", file=sys.stderr)
        return
    close_pos = html.find("</optgroup>", pos)
    if close_pos == -1:
        print("Warning: Could not find closing </optgroup> in web/index.html.", file=sys.stderr)
        return
    updated = html[:close_pos] + option_line + html[close_pos:]
    INDEX_HTML.write_text(updated, encoding="utf-8")
    print(f"Registered {option_val} in {INDEX_HTML.relative_to(REPO_ROOT)}")


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description="Import a published Newick, IQ-TREE .cf.tree, NEXUS, or PhyloXML tree from URL or file into .fractal.json."
    )
    src_group = parser.add_mutually_exclusive_group(required=True)
    src_group.add_argument("--url", help="URL to a Newick/NEXUS/PhyloXML/.gz/.zip tree file (GitHub & Zenodo auto-normalized)")
    src_group.add_argument("--file", help="Path to a local Newick/NEXUS/PhyloXML/.gz/.zip tree file")

    parser.add_argument("--slug", help="Output dataset slug (defaults to normalized filename)")
    parser.add_argument("--title", help="Display title for the 3D tree")
    parser.add_argument("--source", help="Source citation string (auto-filled if --doi is given)")
    parser.add_argument("--unit-label", default="species", help="Unit label for tips (default: species)")
    parser.add_argument("--root-age-ma", type=float, default=None, help="Optional root age in Ma to calibrate branch lengths")
    parser.add_argument("--tree-index", type=int, default=0, help="0-based tree index for multi-tree files (default: 0)")
    parser.add_argument("--phylogenomic", action="store_true", help="Force Phylogenomics mode (Spanish Moss) even without IQ-TREE gCF")
    parser.add_argument("--doi", help="Optional study DOI to fetch CrossRef citation & add to Sources tab")
    parser.add_argument("--register", action="store_true", help="Register the dataset in web/index.html dropdown")
    parser.add_argument("--out", help="Optional explicit output path (defaults to web/public/data/<slug>.fractal.json)")
    args = parser.parse_args(argv)

    if args.url:
        norm_url = normalize_tree_url(args.url)
        print(f"Downloading {norm_url} ...")
        raw_bytes = download_url_bytes(norm_url)
        text, eff_name = extract_tree_payload(raw_bytes, norm_url)
        default_source = f"Imported from {norm_url}"
    else:
        file_path = Path(args.file).expanduser().resolve()
        if not file_path.exists():
            print(f"Error: File not found: {file_path}", file=sys.stderr)
            return 1
        raw_bytes = file_path.read_bytes()
        text, eff_name = extract_tree_payload(raw_bytes, file_path.name)
        default_source = f"Imported from {file_path.name}"

    inferred_title = infer_name_from_source(eff_name)
    title = args.title or inferred_title
    slug = slugify(args.slug or inferred_title)

    citation = None
    source_str = args.source or default_source
    if args.doi:
        try:
            print(f"Fetching CrossRef citation for DOI {args.doi} ...")
            citation = fetch_crossref_citation(args.doi)
            if citation and not args.source:
                source_str = f"{citation['authors']} ({citation['year']}), {citation['venue']} — doi:{citation['doi']}"
        except Exception as exc:
            print(f"Warning: CrossRef lookup failed ({exc}); continuing with default source.", file=sys.stderr)

    root = parse_tree_text(text, filename_hint=eff_name, tree_index=args.tree_index)
    fractal = clade_to_fractal_json(
        root,
        title=title,
        source=source_str,
        unit_label=args.unit_label,
        root_age_ma=args.root_age_ma,
        force_phylogenomic=args.phylogenomic,
    )

    out_path = Path(args.out).expanduser().resolve() if args.out else (WEB_DATA_DIR / f"{slug}.fractal.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(fractal, separators=(",", ":"), ensure_ascii=False), encoding="utf-8")

    kb = out_path.stat().st_size / 1024.0
    print(f"\nBuilt {out_path} ({kb:.1f} KB)")
    print(f"  Title:          {fractal['title']}")
    print(f"  Tips:           {fractal['speciesCount']:,} {fractal['unitLabel']} ({fractal['nodeCount']:,} total nodes)")
    print(f"  Branch lengths: {'yes' if 'branchMa' in fractal else 'no'}")
    print(f"  Time-calibrated:{' yes (root ' + str(round(fractal['ageMa'][0], 1)) + ' Ma)' if 'ageMa' in fractal else ' no'}")
    print(f"  Confidence/gCF: {'yes (3D Spanish Moss auto-enabled!)' if fractal.get('isPhylogenomic') else ('yes (bootstrap/posterior)' if 'confidences' in fractal else 'no')}")

    if citation:
        register_doi_in_registry(
            slug,
            citation,
            note=f"Imported published tree ({fractal['speciesCount']:,} {fractal['unitLabel']})",
        )

    if args.register:
        register_in_index_html(
            slug=slug,
            title=fractal["title"],
            species_count=fractal["speciesCount"],
            unit_label=fractal["unitLabel"],
            is_phylogenomic=bool(fractal.get("isPhylogenomic")),
        )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
