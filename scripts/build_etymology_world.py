#!/usr/bin/env python3
"""
Builds a massive All-World-Roots English Etymology Tree
(`web/public/data/etymology-world.fractal.json`) from Wiktionary's
`droher/etymology-db` dataset (4.2M+ structured etymological links across
3,300+ languages).

Hierarchy:
  World Roots of English
    -> World Macro-Family (Proto-Indo-European, Germanic/Celtic, Latin/Romance/Greek,
       Indo-Iranian/Slavic, Afroasiatic/Semitic, Sino-Tibetan, Japonic/Koreanic,
       Austronesian, Turkic/Mongolic/Uralic, Indigenous Americas, Dravidian/SE Asian,
       Niger-Congo/African, Australian/Pacific, Isolates & Other)
      -> Ultimate Ancient / Proto Root (e.g. PIE `*wed-`, Arabic `ج ب ر`, Nahuatl `chocolātl`, Guugu Yimidhirr `gangurru`)
        -> Transmission Route into English (Old English, Old Norse, Latin/French, Ancient Greek, Celtic, Spanish, ...)
          -> Modern English Words (with complete historical derivation chain in `glosses`)
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DEFAULT_INPUT = Path(
    "/home/lwdonnelly/.gemini/antigravity/brain/320b4393-44ad-417f-805b-78f69758ea0c/scratch/etymology.csv.gz"
)
OUT_FILE = ROOT / "web" / "public" / "data" / "etymology-world.fractal.json"

CLEAN_EN_RE = re.compile(r"^[a-z]{2,22}$")
BIDI_RE = re.compile(r"[\u200e\u200f\u202a-\u202e\u2066-\u2069]")

# Rich 14-color palette matching World Macro-Families
PALETTE = [
    "#facc15",  # 0  Proto-Indo-European (reconstructed PIE) — gold
    "#38bdf8",  # 1  Germanic & Celtic (unreconstructed to PIE) — sky
    "#f472b6",  # 2  Latin, Romance & Hellenic — pink
    "#fb923c",  # 3  Indo-Iranian & Balto-Slavic — orange
    "#f59e0b",  # 4  Afroasiatic (Semitic, Arabic, Hebrew, Egyptian) — amber
    "#ef4444",  # 5  Sino-Tibetan (Chinese, Tibetan, Burmese) — red
    "#e879f9",  # 6  Japonic & Koreanic — fuchsia
    "#2dd4bf",  # 7  Austronesian (Malay, Polynesian, Tagalog) — teal
    "#818cf8",  # 8  Turkic, Mongolic & Uralic — indigo
    "#22c55e",  # 9  Indigenous Americas (Nahuatl, Maya, Quechua, Algonquian) — green
    "#a855f7",  # 10 Dravidian, Austroasiatic & Kra-Dai — purple
    "#84cc16",  # 11 Niger-Congo & African — lime
    "#06b6d4",  # 12 Australian & Pacific — cyan
    "#cbd5e1",  # 13 Other World Origins & Isolates — silver
]

MACRO_FAMILIES: list[tuple[str, int]] = [
    ("Proto-Indo-European", 0),
    ("Germanic & Celtic Roots", 1),
    ("Latin, Romance & Greek Roots", 2),
    ("Indo-Iranian & Slavic Roots", 3),
    ("Afroasiatic (Semitic & Egyptian)", 4),
    ("Sino-Tibetan", 5),
    ("Japonic & Koreanic", 6),
    ("Austronesian", 7),
    ("Turkic, Mongolic & Uralic", 8),
    ("Indigenous Americas", 9),
    ("Dravidian & Southeast Asian", 10),
    ("Niger-Congo & African", 11),
    ("Australian & Pacific", 12),
    ("Other World Origins & Isolates", 13),
]
MACRO_COLOR = dict(MACRO_FAMILIES)


def clean_text(s: str) -> str:
    return BIDI_RE.sub("", s).strip()


def normalize_root_term(lang: str, term: str) -> tuple[str, str]:
    """Splits optional parenthetical gloss like `*per- (fare)` into (`*per-`, `fare`)."""
    t = clean_text(term)
    hint = ""
    if lang.startswith("Proto-") and " (" in t and t.endswith(")"):
        base, rest = t.rsplit(" (", 1)
        t = base.strip()
        hint = rest[:-1].strip()
    return t, hint


def classify_macro_family(lang: str) -> str:
    low = lang.lower()

    if low == "proto-indo-european":
        return "Proto-Indo-European"

    # Afroasiatic (Semitic, Egyptian, Berber, Cushitic, Chadic)
    if any(
        k in low
        for k in (
            "semitic",
            "arabic",
            "hebrew",
            "aramaic",
            "syriac",
            "akkadian",
            "phoenician",
            "punic",
            "ugaritic",
            "amharic",
            "ge'ez",
            "geez",
            "tigrinya",
            "maltese",
            "egyptian",
            "coptic",
            "berber",
            "tamazight",
            "kabyle",
            "hausa",
            "somali",
            "oromo",
            "afroasiatic",
            "chadic",
            "cushitic",
        )
    ):
        return "Afroasiatic (Semitic & Egyptian)"

    # Sino-Tibetan
    if any(
        k in low
        for k in (
            "sino-tibetan",
            "chinese",
            "mandarin",
            "cantonese",
            "hokkien",
            "hakka",
            "min nan",
            "teochew",
            "wu",
            "tibetan",
            "burmese",
            "dzongkha",
            "sinitic",
            "lolo",
            "karen",
            "manipuri",
            "newar",
        )
    ):
        return "Sino-Tibetan"

    # Japonic & Koreanic
    if any(
        k in low
        for k in ("japanese", "japonic", "okinawan", "ryukyuan", "korean", "koreanic")
    ):
        return "Japonic & Koreanic"

    # Austronesian
    if any(
        k in low
        for k in (
            "austronesian",
            "malayo-polynesian",
            "polynesian",
            "malay",
            "indonesian",
            "tagalog",
            "filipino",
            "cebuano",
            "ilocano",
            "javanese",
            "sundanese",
            "balinese",
            "hawaiian",
            "maori",
            "māori",
            "tahitian",
            "samoan",
            "tongan",
            "fijian",
            "malagasy",
            "chamorro",
            "rapa nui",
            "marquesan",
            "rarotongan",
            "visayan",
            "bikol",
            "kapampangan",
            "pangasinan",
            "minangkabau",
            "acehnese",
            "buginese",
            "makasar",
            "tetum",
            "formosan",
            "amis",
            "atayal",
        )
    ):
        return "Austronesian"

    # Turkic, Mongolic & Uralic
    if any(
        k in low
        for k in (
            "turkic",
            "turkish",
            "azerbaijani",
            "uzbek",
            "kazakh",
            "kyrgyz",
            "turkmen",
            "tatar",
            "uyghur",
            "chuvash",
            "yakut",
            "bashkir",
            "kumyk",
            "mongol",
            "kalmyk",
            "buryat",
            "tungusic",
            "manchu",
            "evenki",
            "uralic",
            "finnic",
            "finnish",
            "estonian",
            "hungarian",
            "sami",
            "samic",
            "karelian",
            "livonian",
            "veps",
            "komi",
            "udmurt",
            "mari",
            "mordvin",
            "nenets",
            "samoyedic",
            "khanty",
            "mansi",
        )
    ):
        return "Turkic, Mongolic & Uralic"

    # Indigenous Americas
    if any(
        k in low
        for k in (
            "nahuatl",
            "nahuan",
            "aztec",
            "maya",
            "mayan",
            "yucatec",
            "k'iche'",
            "quiche",
            "quechua",
            "quechuan",
            "aymara",
            "taino",
            "taíno",
            "arawak",
            "carib",
            "kalina",
            "tupi",
            "tupí",
            "guarani",
            "guaraní",
            "algonquian",
            "algic",
            "ojibwe",
            "cree",
            "powhatan",
            "massachusett",
            "narragansett",
            "lenape",
            "unami",
            "mi'kmaq",
            "abenaki",
            "mohegan",
            "pequot",
            "shawnee",
            "blackfoot",
            "cheyenne",
            "arapaho",
            "iroquoian",
            "cherokee",
            "mohawk",
            "seneca",
            "huron",
            "wyandot",
            "siouan",
            "dakota",
            "lakota",
            "muskogean",
            "choctaw",
            "chickasaw",
            "creek",
            "muscogee",
            "seminole",
            "navajo",
            "apache",
            "athabaskan",
            "inuit",
            "inuktitut",
            "greenlandic",
            "yupik",
            "aleut",
            "eskimo",
            "chinook",
            "salish",
            "tlingit",
            "haida",
            "kwak'wala",
            "nuu-chah-nulth",
            "uto-aztecan",
            "hopi",
            "comanche",
            "shoshoni",
            "pima",
            "yaqui",
            "mapudungun",
            "mapuche",
            "chibcha",
            "muisca",
            "zapotec",
            "mixtec",
            "otomi",
            "tarascan",
            "purépecha",
            "caddo",
            "pawnee",
            "kiowa",
            "zuni",
        )
    ):
        return "Indigenous Americas"

    # Dravidian, Austroasiatic & Kra-Dai
    if any(
        k in low
        for k in (
            "dravidian",
            "tamil",
            "telugu",
            "malayalam",
            "kannada",
            "tulu",
            "brahui",
            "gondi",
            "austroasiatic",
            "mon-khmer",
            "khmer",
            "cambodian",
            "vietnamese",
            "mon",
            "munda",
            "santali",
            "khasi",
            "kra-dai",
            "tai",
            "thai",
            "siamese",
            "lao",
            "shan",
            "zhuang",
            "hmong",
            "mien",
        )
    ):
        return "Dravidian & Southeast Asian"

    # Niger-Congo & African
    if any(
        k in low
        for k in (
            "bantu",
            "niger-congo",
            "swahili",
            "yoruba",
            "igbo",
            "wolof",
            "akan",
            "twi",
            "fanti",
            "ewe",
            "fon",
            "ga",
            "zulu",
            "xhosa",
            "tswana",
            "sotho",
            "shona",
            "ndebele",
            "swazi",
            "kongo",
            "kikongo",
            "kimbundu",
            "umbundu",
            "lingala",
            "ganda",
            "luganda",
            "kikuyu",
            "rwanda",
            "rundi",
            "chichewa",
            "chewa",
            "bemba",
            "tonga",
            "mandinka",
            "manding",
            "bambara",
            "mende",
            "vai",
            "susu",
            "fula",
            "fulani",
            "serer",
            "temne",
            "kru",
            "efik",
            "ibibio",
            "tiv",
            "khoi",
            "nama",
            "san",
            "nilo-saharan",
            "nubian",
            "dinka",
            "maasai",
            "luo",
            "kanuri",
            "songhay",
        )
    ):
        return "Niger-Congo & African"

    # Australian & Pacific (non-Austronesian)
    if any(
        k in low
        for k in (
            "guugu yimidhirr",
            "dharug",
            "dharuk",
            "wiradjuri",
            "nyungar",
            "noongar",
            "gamilaraay",
            "kamilaroi",
            "yuwaalaraay",
            "pitjantjatjara",
            "warlpiri",
            "arrernte",
            "tiwi",
            "yolngu",
            "bundjalung",
            "yagara",
            "kaurna",
            "wathaurong",
            "woiwurrung",
            "pama-nyungan",
            "australian",
            "aboriginal",
            "papuan",
            "tok pisin",
            "bislama",
        )
    ):
        return "Australian & Pacific"

    # Indo-European sub-families (unreconstructed to PIE)
    if any(
        k in low
        for k in (
            "germanic",
            "english",
            "scots",
            "norse",
            "icelandic",
            "norwegian",
            "swedish",
            "danish",
            "faroese",
            "dutch",
            "flemish",
            "afrikaans",
            "frisian",
            "german",
            "saxon",
            "frankish",
            "gothic",
            "yiddish",
            "lombardic",
            "celtic",
            "brythonic",
            "gaulish",
            "irish",
            "gaelic",
            "manx",
            "welsh",
            "breton",
            "cornish",
            "cumbric",
            "pictish",
        )
    ):
        return "Germanic & Celtic Roots"

    if any(
        k in low
        for k in (
            "italic",
            "latin",
            "romance",
            "french",
            "norman",
            "anglo-norman",
            "occitan",
            "provençal",
            "catalan",
            "spanish",
            "castilian",
            "galician",
            "portuguese",
            "italian",
            "tuscan",
            "venetian",
            "neapolitan",
            "sicilian",
            "sardinian",
            "romanian",
            "romansh",
            "ladino",
            "oscan",
            "umbrian",
            "greek",
            "hellenic",
            "mycenaean",
            "attic",
            "ionic",
            "doric",
            "koine",
            "byzantine",
        )
    ):
        return "Latin, Romance & Greek Roots"

    if any(
        k in low
        for k in (
            "indo-iranian",
            "indo-aryan",
            "sanskrit",
            "vedic",
            "prakrit",
            "pali",
            "hindi",
            "urdu",
            "hindustani",
            "bengali",
            "marathi",
            "gujarati",
            "punjabi",
            "sinhalese",
            "sinhala",
            "nepali",
            "assamese",
            "odia",
            "sindhi",
            "kashmiri",
            "romani",
            "iranian",
            "persian",
            "avestan",
            "pahlavi",
            "parthian",
            "sogdian",
            "pashto",
            "kurdish",
            "ossetian",
            "scythian",
            "balto-slavic",
            "slavic",
            "baltic",
            "russian",
            "ukrainian",
            "belarusian",
            "polish",
            "czech",
            "slovak",
            "serbo-croatian",
            "serbian",
            "croatian",
            "bosnian",
            "slovene",
            "bulgarian",
            "macedonian",
            "church slavonic",
            "lithuanian",
            "latvian",
            "prussian",
            "armenian",
            "albanian",
            "anatolian",
            "hittite",
            "luwian",
            "lydian",
            "tocharian",
            "thracian",
            "phrygian",
            "illyrian",
        )
    ):
        return "Indo-Iranian & Slavic Roots"

    return "Other World Origins & Isolates"


def classify_transmission_route(chain: list[tuple[str, str]]) -> str:
    """
    Groups the entry language into clean human-readable transmission routes into English.
    Looks past Middle English to distinguish native Old English inheritance from
    French/Norman/Latin/Old Norse loans that entered during Middle English!
    """
    entry_lang = ""
    for l, _ in chain:
        low = l.lower()
        if low in ("english", "early modern english"):
            continue
        if low == "middle english":
            if not entry_lang:
                entry_lang = l
            continue
        entry_lang = l
        break
    if not entry_lang and chain:
        entry_lang = chain[0][0]

    low = entry_lang.lower()
    if "old english" in low or "middle english" in low or low == "english":
        return "Native English (Old English)"
    if any(k in low for k in ("norse", "icelandic", "norwegian", "swedish", "danish", "scandinavian")):
        return "Old Norse & Nordic"
    if any(k in low for k in ("dutch", "flemish", "afrikaans", "frisian", "low german", "german", "yiddish", "saxon", "scots")):
        return "Dutch, German & West Germanic"
    if any(k in low for k in ("french", "norman", "occitan", "provençal")):
        return "French & Norman"
    if "latin" in low or "italic" in low:
        return "Latin"
    if any(k in low for k in ("italian", "venetian", "sicilian", "neapolitan", "spanish", "portuguese", "catalan")):
        return "Italian, Spanish & Iberian"
    if "greek" in low or "hellenic" in low:
        return "Ancient Greek"
    if any(k in low for k in ("irish", "gaelic", "welsh", "breton", "cornish", "celtic", "gaulish")):
        return "Celtic"
    if any(k in low for k in ("sanskrit", "hindi", "urdu", "persian", "bengali", "pali", "prakrit", "punjabi")):
        return "Sanskrit, Persian & Indic"
    if any(k in low for k in ("russian", "polish", "czech", "slavic", "ukrainian", "serbo", "bulgarian", "lithuanian")):
        return "Slavic & Baltic"
    if any(k in low for k in ("arabic", "hebrew", "aramaic", "semitic", "egyptian")):
        return "Arabic & Semitic"
    if any(k in low for k in ("chinese", "mandarin", "cantonese", "hokkien", "tibetan")):
        return "Chinese & Sino-Tibetan"
    if any(k in low for k in ("japanese", "korean")):
        return "Japanese & Korean"
    if any(k in low for k in ("malay", "tagalog", "hawaiian", "maori", "tahitian", "samoan", "tongan", "javanese", "austronesian")):
        return "Malay & Austronesian"
    if any(k in low for k in ("nahuatl", "maya", "quechua", "taino", "algonquian", "ojibwe", "cree", "inuit", "tupi", "guarani", "arawak", "carib")):
        return "Indigenous Americas"
    if any(k in low for k in ("turkish", "ottoman", "mongol", "finnish", "hungarian", "sami")):
        return "Turkic, Mongolic & Uralic"
    return entry_lang or "Direct Loan"


class Node:
    __slots__ = ("name", "rank", "color_idx", "gloss", "children", "leaf_count")

    def __init__(self, name: str, rank: str, color_idx: int, gloss: str = "") -> None:
        self.name = name
        self.rank = rank
        self.color_idx = color_idx
        self.gloss = gloss
        self.children: list[Node] = []
        self.leaf_count = 0


def balance_polytomies(node: Node, max_children: int = 8) -> None:
    """Recursively balances wide forks into clean named/alphabetical subgroups for lush 3D/2D trees."""
    for ch in node.children:
        balance_polytomies(ch, max_children)

    if len(node.children) <= max_children:
        return

    # Sort children alphabetically (for roots/words) or by size for macro levels
    if node.rank in ("macro", "family", "route", "root"):
        items = sorted(node.children, key=lambda c: c.name.lstrip("*").lower())
    else:
        items = sorted(node.children, key=lambda c: -c.leaf_count)

    # Chunk into balanced groups of at most `max_children`
    def chunk_list(arr: list[Node]) -> list[Node]:
        if len(arr) <= max_children:
            return arr
        # Split into `k` roughly equal groups where k <= max_children
        k = min(max_children, max(2, (len(arr) + max_children - 1) // max_children))
        # Ensure recursive depth stays balanced
        step = (len(arr) + k - 1) // k
        groups: list[Node] = []
        for i in range(0, len(arr), step):
            sub = arr[i : i + step]
            if len(sub) == 1:
                groups.append(sub[0])
                continue
            sub_children = chunk_list(sub)
            first_lbl = sub[0].name.split(" (")[0][:12]
            last_lbl = sub[-1].name.split(" (")[0][:12]
            grp_name = f"{first_lbl} … {last_lbl}" if first_lbl != last_lbl else first_lbl
            grp = Node(
                name=grp_name,
                rank="group",
                color_idx=node.color_idx,
                gloss=f"Subgroup of {node.name} ({sum(c.leaf_count for c in sub):,} words)",
            )
            grp.children = sub_children
            grp.leaf_count = sum(c.leaf_count for c in sub_children)
            groups.append(grp)
        return groups

    node.children = chunk_list(items)


def main() -> None:
    parser = argparse.ArgumentParser(description="Build All-World-Roots English Etymology Tree")
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT, help="Path to etymology.csv.gz")
    parser.add_argument("--max-words", type=int, default=45000, help="Target max English leaf words")
    args = parser.parse_args()

    if not args.input.exists():
        raise FileNotFoundError(f"Missing input dataset: {args.input}")

    print(f"Pass 1: Reading {args.input} ...")

    # Priority for cross-language ancestor graph (lower number = stronger historical ancestor)
    # Note: we want direct step-by-step ancestry (inherited/borrowed/derived) PLUS has_root
    REL_PRIO = {
        "has_root": 1,
        "inherited_from": 2,
        "borrowed_from": 3,
        "derived_from": 4,
    }

    # Global cross-language parent map: (lang, term) -> (prio, parent_lang, parent_term)
    # Also keep explicit proto-root jump if present: (lang, term) -> (proto_lang, proto_term)
    global_parent: dict[tuple[str, str], tuple[int, str, str]] = {}
    global_root: dict[tuple[str, str], tuple[str, str]] = {}

    # Per-English-word collected edges
    # en_direct[word] = list of (rel, rlang, rterm) in file order (Wiktionary lists newest -> oldest!)
    en_direct: dict[str, list[tuple[str, str, str]]] = defaultdict(list)
    en_morph_base: dict[str, str] = {}  # English word -> base English stem (via has_prefix_with_root / has_affix)
    en_foreign_compound: dict[str, tuple[str, str]] = {}  # e.g. tsunami -> (Japanese, 津)

    row_count = 0
    with gzip.open(args.input, "rt", encoding="utf-8", errors="replace") as f:
        reader = csv.reader(f)
        next(reader)
        for row in reader:
            row_count += 1
            if len(row) < 7:
                continue
            lang = row[1]
            term = clean_text(row[2])
            rel = row[3]
            rlang = row[5]
            rterm = clean_text(row[6])
            if not term or not rlang or not rterm:
                continue
            if rlang in ("Undetermined", "Translingual", ""):
                continue

            if lang == "English":
                if not CLEAN_EN_RE.match(term):
                    continue
                if rel in REL_PRIO:
                    # Skip self-loops & affix stubs like `-ion`
                    if rlang == "English" and (rterm == term or rterm.startswith("-") or rterm.endswith("-")):
                        continue
                    en_direct[term].append((rel, rlang, rterm))
                elif rel == "has_prefix_with_root" and rlang == "English":
                    if CLEAN_EN_RE.match(rterm) and rterm != term and term not in en_morph_base:
                        en_morph_base[term] = rterm
                elif rel == "has_affix" and rlang == "English":
                    if (
                        not rterm.startswith("-")
                        and not rterm.endswith("-")
                        and CLEAN_EN_RE.match(rterm)
                        and rterm != term
                        and term not in en_morph_base
                    ):
                        en_morph_base[term] = rterm
                elif rel == "compound_of":
                    if rlang != "English" and term not in en_foreign_compound:
                        en_foreign_compound[term] = (rlang, rterm)
                    elif (
                        rlang == "English"
                        and CLEAN_EN_RE.match(rterm)
                        and rterm != term
                        and term not in en_morph_base
                    ):
                        en_morph_base[term] = rterm
            else:
                # Non-English term: record its historical parent in the global graph
                if rel not in REL_PRIO:
                    continue
                if rlang == lang and rterm == term:
                    continue
                key = (lang, term)
                prio = REL_PRIO[rel]
                if rel == "has_root":
                    # Prefer Proto-Indo-European or Proto-* roots over non-proto roots
                    prev_r = global_root.get(key)
                    if prev_r is None or (rlang.startswith("Proto-") and not prev_r[0].startswith("Proto-")):
                        global_root[key] = (rlang, rterm)
                else:
                    # Prefer Proto-* targets if same priority, otherwise lower prio number
                    prev = global_parent.get(key)
                    if prev is None or prio < prev[0] or (
                        prio == prev[0] and rlang.startswith("Proto-") and not prev[1].startswith("Proto-")
                    ):
                        global_parent[key] = (prio, rlang, rterm)

    print(
        f"Parsed {row_count:,} rows: {len(en_direct):,} direct-etymology English words, "
        f"{len(en_morph_base):,} morphological stems, {len(global_parent):,} cross-language links."
    )

    def resolve_word(word: str, depth: int = 0) -> tuple[tuple[str, str], str, list[tuple[str, str]]] | None:
        """
        Returns ((root_lang, root_term), first_non_en_lang, chain_newest_to_oldest)
        for an English word, or None if unresolvable.
        """
        if depth > 4:
            return None

        edges = en_direct.get(word)
        if not edges:
            # Check foreign compound (e.g. tsunami -> Japanese 津)
            if word in en_foreign_compound:
                flang, fterm = en_foreign_compound[word]
                edges = [("borrowed_from", flang, fterm)]
            elif word in en_morph_base:
                base = en_morph_base[word]
                res = resolve_word(base, depth + 1)
                if res is not None:
                    root_key, first_lang, base_chain = res
                    return root_key, first_lang, [("English", base)] + base_chain[:5]
                return None
            else:
                return None

        # Separate explicit `has_root` tags from step-by-step derivation edges
        explicit_roots = [(rl, rt) for rel, rl, rt in edges if rel == "has_root"]
        step_edges = [(rel, rl, rt) for rel, rl, rt in edges if rel != "has_root"]

        chain: list[tuple[str, str]] = []
        seen: set[tuple[str, str]] = {("English", word)}
        first_non_en = ""

        # If step edges lead to another English word (e.g. derived_from English base), note it
        en_base_fallback: str | None = None
        for rel, rl, rt in step_edges:
            if rl == "English":
                if CLEAN_EN_RE.match(rt) and en_base_fallback is None:
                    en_base_fallback = rt
                continue
            if not first_non_en:
                first_non_en = rl
            pair = (rl, rt)
            if pair not in seen:
                seen.add(pair)
                chain.append(pair)

        # If the only step_edges were English -> English and no explicit root, recurse onto English base!
        if not chain and not explicit_roots and en_base_fallback:
            res = resolve_word(en_base_fallback, depth + 1)
            if res is not None:
                root_key, fl, base_chain = res
                return root_key, fl, [("English", en_base_fallback)] + base_chain[:5]
            return None

        # Walk further backward from the oldest step in `chain` through the global cross-language graph!
        cur = chain[-1] if chain else None
        for _ in range(8):
            if cur is None:
                break
            # If this node already has an explicit Proto-* root in global_root, grab it!
            if cur in global_root:
                gr = global_root[cur]
                if gr not in seen:
                    seen.add(gr)
                    chain.append(gr)
                cur = gr
                if cur[0] == "Proto-Indo-European":
                    break
                continue
            nxt_entry = global_parent.get(cur)
            if not nxt_entry:
                break
            nxt = (nxt_entry[1], nxt_entry[2])
            if nxt in seen:
                break
            seen.add(nxt)
            chain.append(nxt)
            cur = nxt
            if cur[0] == "Proto-Indo-European":
                break

        # Choose ultimate root:
        # 1. Explicit Proto-Indo-European `has_root`
        # 2. Deepest Proto-Indo-European node in `chain`
        # 3. Explicit Proto-* `has_root`
        # 4. Deepest Proto-* node in `chain`
        # 5. Oldest historical ancestor in `chain` (so e.g. `zero` & `cipher` both reach Sanskrit शून्य via Arabic صِفْر!)
        # 6. Fallback to explicit_roots[0]
        chosen_root: tuple[str, str] | None = None
        for rl, rt in explicit_roots:
            if rl == "Proto-Indo-European":
                chosen_root = (rl, rt)
                break
        if chosen_root is None:
            for rl, rt in reversed(chain):
                if rl == "Proto-Indo-European":
                    chosen_root = (rl, rt)
                    break
        if chosen_root is None:
            for rl, rt in explicit_roots:
                if rl.startswith("Proto-"):
                    chosen_root = (rl, rt)
                    break
        if chosen_root is None:
            for rl, rt in reversed(chain):
                if rl.startswith("Proto-"):
                    chosen_root = (rl, rt)
                    break
        if chosen_root is None:
            for rl, rt in explicit_roots:
                if rl in ("Arabic", "Hebrew", "Syriac", "Aramaic") and (
                    not chain or chain[-1][0] != "Sanskrit"
                ):
                    chosen_root = (rl, rt)
                    break
        if chosen_root is None:
            if chain:
                chosen_root = chain[-1]
            elif explicit_roots:
                chosen_root = explicit_roots[0]

        if chosen_root is None:
            return None

        # Ensure chosen_root appears at the end of chain for display gloss
        if not chain or chain[-1] != chosen_root:
            chain.append(chosen_root)

        if not first_non_en:
            first_non_en = chosen_root[0]

        return chosen_root, first_non_en, chain

    print("Pass 2: Resolving English words to ultimate world roots ...")
    # Prioritize direct-etymology words first, then clean morphological derivations if under budget
    all_candidates = list(en_direct.keys())
    for w in en_foreign_compound:
        if w not in en_direct:
            all_candidates.append(w)

    resolved: dict[str, tuple[tuple[str, str], str, list[tuple[str, str]], str]] = {}
    root_hints: dict[tuple[str, str], str] = {}

    for w in all_candidates:
        res = resolve_word(w)
        if res is None:
            continue
        (rlang, rterm_raw), first_lang, chain = res
        rterm, hint = normalize_root_term(rlang, rterm_raw)
        if not rterm:
            continue
        rkey = (rlang, rterm)
        if hint and rkey not in root_hints:
            root_hints[rkey] = hint
        resolved[w] = (rkey, first_lang, chain, "direct")

    direct_count = len(resolved)
    print(f"Resolved {direct_count:,} direct-etymology English words.")

    # Add selected 1-hop morphological derivatives (skipping obscure/ultra-long words) up to --max-words
    if len(resolved) < args.max_words:
        morph_candidates = [
            w
            for w, base in en_morph_base.items()
            if w not in resolved and base in resolved and 3 <= len(w) <= 16
        ]
        # Prefer shorter, common-looking derivatives
        morph_candidates.sort(key=lambda x: (len(x), x))
        for w in morph_candidates:
            if len(resolved) >= args.max_words:
                break
            base = en_morph_base[w]
            rkey, first_lang, base_chain, _ = resolved[base]
            resolved[w] = (rkey, first_lang, [("English", base)] + base_chain[:5], "morph")

    print(f"Total resolved English words: {len(resolved):,} (direct: {direct_count:,}, morph: {len(resolved) - direct_count:,})")

    # Group words: MacroFamily -> RootKey -> TransmissionRoute -> list[(word, gloss)]
    tree_map: dict[str, dict[tuple[str, str], dict[str, list[tuple[str, str]]]]] = defaultdict(
        lambda: defaultdict(lambda: defaultdict(list))
    )

    for w, (rkey, first_lang, chain, _) in resolved.items():
        rlang, rterm = rkey
        macro = classify_macro_family(rlang)
        route = classify_transmission_route(chain)
        # Compact, readable derivation gloss (limit to 6 hops)
        chain_str = " ← ".join(f"{l} {t}" for l, t in chain[:6])
        gloss = f"{w} ← {chain_str}"
        tree_map[macro][rkey][route].append((w, gloss))

    # Build hierarchical Node tree with 4 clean World Super-Trunks (no messy range groups at the top!)
    root = Node(
        name="World Roots of English",
        rank="origin",
        color_idx=0,
        gloss=f"All-world etymological tree of {len(resolved):,} English words from Wiktionary (droher/etymology-db)",
    )

    SUPER_TRUNKS: list[tuple[str, int, list[str]]] = [
        (
            "Indo-European",
            0,
            [
                "Proto-Indo-European",
                "Latin, Romance & Greek Roots",
                "Germanic & Celtic Roots",
                "Indo-Iranian & Slavic Roots",
            ],
        ),
        (
            "Afroasiatic & African",
            4,
            [
                "Afroasiatic (Semitic & Egyptian)",
                "Niger-Congo & African",
            ],
        ),
        (
            "East, South & Central Asian",
            5,
            [
                "Japonic & Koreanic",
                "Sino-Tibetan",
                "Turkic, Mongolic & Uralic",
                "Dravidian & Southeast Asian",
            ],
        ),
        (
            "Americas, Pacific & World Isolates",
            7,
            [
                "Austronesian",
                "Indigenous Americas",
                "Australian & Pacific",
                "Other World Origins & Isolates",
            ],
        ),
    ]

    macro_nodes_by_name: dict[str, Node] = {}
    macro_stats = Counter()
    total_roots = 0

    for macro_name, color_idx in MACRO_FAMILIES:
        roots_dict = tree_map.get(macro_name)
        if not roots_dict:
            continue

        macro_node = Node(
            name=macro_name,
            rank="macro",
            color_idx=color_idx,
            gloss=f"{macro_name} — {len(roots_dict):,} ancestral roots contributing to English",
        )

        # Group roots inside macro family by root language if non-PIE and diverse (e.g. Arabic vs Hebrew vs Egyptian!)
        by_root_lang: dict[str, list[tuple[tuple[str, str], dict[str, list[tuple[str, str]]]]]] = defaultdict(list)
        for rkey, routes in roots_dict.items():
            by_root_lang[rkey[0]].append((rkey, routes))

        # For Proto-Indo-European, attach PIE roots directly under PIE (then balanced alphabetically!).
        # For multi-language macro families (e.g. Afroasiatic, Indigenous Americas, Austronesian),
        # group by source language (e.g. Arabic, Hebrew, Classical Nahuatl, Japanese) when >1 language!
        use_lang_layer = macro_name != "Proto-Indo-European" and len(by_root_lang) > 1

        def make_root_node(
            rkey: tuple[str, str],
            routes: dict[str, list[tuple[str, str]]],
            c_idx: int,
        ) -> Node:
            rlang, rterm = rkey
            hint = root_hints.get(rkey, "")
            # Format root display name cleanly
            if rlang == "Proto-Indo-European":
                r_label = f"{rterm} ({hint})" if hint else rterm
            elif use_lang_layer:
                r_label = f"{rterm} ({hint})" if hint else rterm
            else:
                r_label = f"{rlang} {rterm}"
            word_total = sum(len(ws) for ws in routes.values())
            r_gloss = f"{rlang} root {rterm}" + (f" ('{hint}')" if hint else "") + f" · {word_total:,} English words"
            r_node = Node(name=r_label, rank="root", color_idx=c_idx, gloss=r_gloss)

            if len(routes) == 1:
                only_route, words_list = next(iter(routes.items()))
                for w, g in sorted(words_list):
                    r_node.children.append(Node(name=w, rank="word", color_idx=c_idx, gloss=g))
            else:
                for route_name, words_list in sorted(routes.items(), key=lambda kv: -len(kv[1])):
                    rt_node = Node(
                        name=route_name,
                        rank="route",
                        color_idx=c_idx,
                        gloss=f"Via {route_name} from {rlang} {rterm} ({len(words_list):,} words)",
                    )
                    for w, g in sorted(words_list):
                        rt_node.children.append(Node(name=w, rank="word", color_idx=c_idx, gloss=g))
                    r_node.children.append(rt_node)
            return r_node

        if use_lang_layer:
            # Keep major source languages as named sub-branches, fold tiny 1-2 word languages into "Other <macro>"
            other_lang_roots: list[tuple[tuple[str, str], dict[str, list[tuple[str, str]]]]] = []
            for rlang, r_items in sorted(
                by_root_lang.items(),
                key=lambda kv: -sum(sum(len(ws) for ws in rts.values()) for _, rts in kv[1]),
            ):
                lang_word_count = sum(sum(len(ws) for ws in rts.values()) for _, rts in r_items)
                if lang_word_count < 8 and len(by_root_lang) > 10:
                    other_lang_roots.extend(r_items)
                    continue
                lang_node = Node(
                    name=rlang,
                    rank="family",
                    color_idx=color_idx,
                    gloss=f"{rlang} origins ({lang_word_count:,} English words across {len(r_items):,} roots)",
                )
                for rkey, routes in r_items:
                    rn = make_root_node(rkey, routes, color_idx)
                    # Collapse single-word root straight onto the language branch if only 1 word (keeps tree clean!)
                    if len(rn.children) == 1 and rn.children[0].rank == "word":
                        lang_node.children.append(rn.children[0])
                    else:
                        lang_node.children.append(rn)
                    total_roots += 1
                if lang_node.children:
                    macro_node.children.append(lang_node)

            if other_lang_roots:
                other_node = Node(
                    name=f"Other {macro_name.split(' (')[0]}",
                    rank="family",
                    color_idx=color_idx,
                    gloss=f"Smaller source languages in {macro_name}",
                )
                for rkey, routes in other_lang_roots:
                    rn = make_root_node(rkey, routes, color_idx)
                    if len(rn.children) == 1 and rn.children[0].rank == "word":
                        other_node.children.append(rn.children[0])
                    else:
                        other_node.children.append(rn)
                    total_roots += 1
                if other_node.children:
                    macro_node.children.append(other_node)
        else:
            for rkey, routes in roots_dict.items():
                rn = make_root_node(rkey, routes, color_idx)
                macro_node.children.append(rn)
                total_roots += 1

        if macro_node.children:
            macro_nodes_by_name[macro_name] = macro_node
            macro_stats[macro_name] = sum(
                sum(len(ws) for ws in rts.values()) for rts in roots_dict.values()
            )

    for super_name, super_color, member_macros in SUPER_TRUNKS:
        super_node = Node(
            name=super_name,
            rank="region",
            color_idx=super_color,
            gloss=f"{super_name} language roots contributing to English vocabulary",
        )
        for m_name in member_macros:
            if m_name in macro_nodes_by_name:
                super_node.children.append(macro_nodes_by_name[m_name])
        if super_node.children:
            root.children.append(super_node)

    def calc_counts(n: Node) -> int:
        if not n.children:
            n.leaf_count = 1
            return 1
        n.leaf_count = sum(calc_counts(ch) for ch in n.children)
        return n.leaf_count

    calc_counts(root)
    balance_polytomies(root, max_children=8)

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
        "title": "English Etymology — All World Roots (Wiktionary)",
        "source": "Wiktionary structured etymologies via droher/etymology-db (all world root families)",
        "unitLabel": "words",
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
        json.dump(payload, f, separators=(",", ":"), ensure_ascii=False)

    size_mb = OUT_FILE.stat().st_size / (1024 * 1024)
    print(f"\nWrote {OUT_FILE} ({size_mb:.2f} MB)")
    print(f"Words: {payload['speciesCount']:,} | Roots: {total_roots:,} | Total nodes: {payload['nodeCount']:,}")
    print("\nMacro-family breakdown:")
    for m, cnt in macro_stats.most_common():
        print(f"  {m:36s}: {cnt:6,d} words")

    # Sanity-check famous MRCA pairs
    idx_by_word: dict[str, int] = {}
    for i, (nm, rk) in enumerate(zip(names, ranks)):
        if rk == "word" and nm not in idx_by_word:
            idx_by_word[nm] = i

    def lineage(idx: int) -> list[int]:
        out = []
        while idx >= 0:
            out.append(idx)
            idx = parents[idx]
        return list(reversed(out))

    def mrca_name(a: str, b: str) -> str:
        if a not in idx_by_word or b not in idx_by_word:
            return f"missing ({a in idx_by_word}, {b in idx_by_word})"
        la, lb = lineage(idx_by_word[a]), lineage(idx_by_word[b])
        common = 0
        for x, y in zip(la, lb):
            if x == y:
                common = x
            else:
                break
        return f"{names[common]} [{ranks[common]}]"

    print("\nSample MRCA checks:")
    for a, b in [
        ("water", "whiskey"),
        ("star", "disaster"),
        ("zero", "cipher"),
        ("heart", "courage"),
        ("coffee", "algebra"),
        ("chocolate", "tomato"),
        ("kangaroo", "koala"),
        ("tsunami", "origami"),
    ]:
        print(f"  {a} × {b} -> {mrca_name(a, b)}")


if __name__ == "__main__":
    main()
