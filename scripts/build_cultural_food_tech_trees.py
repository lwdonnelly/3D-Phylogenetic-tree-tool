#!/usr/bin/env python3
"""
Builds 6 curated phylogenetic datasets from peer-reviewed cultural, linguistic,
manuscript, brewing, and agricultural genomics studies:
  1. folktales.fractal.json
     - Tehrani (2013) PLOS ONE ("The Phylogeny of Little Red Riding Hood")
     - da Silva & Tehrani (2016) Royal Society Open Science (Indo-European Magic Tales)
  2. writing-systems.fractal.json
     - Daniels & Bright (1996) / Unicode Script Genealogy (World Writing Systems)
  3. programming-languages.fractal.json
     - Historical Programming Language Phylogeny & Influence Tree
  4. manuscripts.fractal.json
     - Barbrook et al. (1998) Nature ("The phylogeny of The Canterbury Tales")
       + Classical & Medieval Textual Stemmatology
  5. beer-yeasts.fractal.json
     - Gallone et al. (2016) Cell ("Domestication and Divergence of S. cerevisiae Beer Yeasts")
       + Peter et al. (2018) Nature
  6. citrus.fractal.json
     - Wu et al. (2018) Nature ("Genomics of the origin and evolution of Citrus")
"""

from __future__ import annotations

import json
import os
from typing import Any, Dict, List, Optional, Tuple

OUT_DIR = "web/public/data"


def build_dated_dataset(
    tree: Dict[str, Any],
    *,
    title: str,
    source: str,
    unit_label: str,
    palette: List[str],
    has_real_dates: bool,
    distance_unit: str = "ma",
) -> Dict[str, Any]:
    names: List[str] = []
    ranks: List[str] = []
    parents: List[int] = []
    leaf_counts: List[int] = []
    colors: List[int] = []
    age_ma: List[float] = []
    branch_ma: List[float] = []
    glosses: List[str] = []
    common_names: List[str] = []

    def emit(node: Dict[str, Any], parent_idx: int, parent_age: float, inherited_color: int) -> Tuple[int, int]:
        idx = len(names)
        c_idx = node.get("color", inherited_color)
        a = float(node.get("age", 0.0))
        b = 0.0 if parent_idx < 0 else round(max(0.05, parent_age - a), 3)

        names.append(node["name"])
        ranks.append(node.get("rank", "leaf" if not node.get("children") else "clade"))
        parents.append(parent_idx)
        leaf_counts.append(0)
        colors.append(c_idx)
        age_ma.append(round(a, 3))
        branch_ma.append(b)
        glosses.append(node.get("gloss", ""))
        common_names.append(node.get("common", ""))

        children = node.get("children") or []
        if not children:
            leaf_counts[idx] = 1
            return idx, 1

        total = 0
        for ch in children:
            _, cnt = emit(ch, idx, a, c_idx)
            total += cnt
        leaf_counts[idx] = total
        return idx, total

    root_age = float(tree.get("age", 10.0))
    _, total_leaves = emit(tree, -1, root_age, 0)

    out: Dict[str, Any] = {
        "title": title,
        "source": source,
        "unitLabel": unit_label,
        "distanceUnit": distance_unit,
        "hasRealDates": has_real_dates,
        "speciesCount": total_leaves,
        "nodeCount": len(names),
        "palette": palette,
        "names": names,
        "ranks": ranks,
        "parents": parents,
        "leafCounts": leaf_counts,
        "colors": colors,
        "glosses": glosses,
        "commonNames": common_names,
    }
    if distance_unit == "ma":
        out["ageMa"] = age_ma
        out["branchMa"] = branch_ma
    return out


def leaf(name: str, gloss: str = "", common: str = "", age: float = 0.0, rank: str = "species") -> Dict[str, Any]:
    d: Dict[str, Any] = {"name": name, "rank": rank, "gloss": gloss, "age": age}
    if common:
        d["common"] = common
    return d


def clade(
    name: str,
    children: List[Dict[str, Any]],
    gloss: str = "",
    color: Optional[int] = None,
    age: float = 0.0,
    rank: str = "clade",
    common: str = "",
) -> Dict[str, Any]:
    d: Dict[str, Any] = {"name": name, "rank": rank, "gloss": gloss, "age": age, "children": children}
    if color is not None:
        d["color"] = color
    if common:
        d["common"] = common
    return d


def write_dataset(filename: str, data: Dict[str, Any]) -> None:
    os.makedirs(OUT_DIR, exist_ok=True)
    path = os.path.join(OUT_DIR, filename)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(data, f, separators=(",", ":"), ensure_ascii=False)
    size_kb = os.path.getsize(path) / 1024
    print(f"Wrote {path}: {data['speciesCount']:,} {data['unitLabel']}, {data['nodeCount']:,} nodes ({size_kb:.1f} KB)")


# =============================================================================
# 2. WRITING SYSTEMS & WORLD ALPHABETS (Daniels & Bright 1996 / Unicode)
# =============================================================================
def build_writing_systems() -> Dict[str, Any]:
    palette = [
        "#d8b88a",  # 0 Root
        "#e5c07b",  # 1 Egyptian & Phoenician
        "#61afef",  # 2 Greek, Latin, Cyrillic, Runic
        "#73c991",  # 3 Aramaic, Hebrew, Arabic, Syriac, Mongolian
        "#e06c75",  # 4 Brahmic (Indic & SE Asian)
        "#c678dd",  # 5 East Asian (Chinese, Japanese, Korean)
        "#d19a66",  # 6 Mesopotamian Cuneiform
        "#56b6c2",  # 7 Independent & New World Inventions
    ]
    tree = clade(
        "Human Writing Systems",
        [
            clade(
                "Egyptian–Sinaitic–Phoenician Superfamily (~3200 BCE)",
                [
                    clade(
                        "Egyptian Core Scripts",
                        [
                            leaf("Egyptian Hieroglyphs", "~3200 BCE · Monumental logo-consonantal script of Ancient Egypt; ultimate ancestor of nearly all alphabets", "Hieroglyphs", rank="script"),
                            leaf("Egyptian Hieratic", "~2800 BCE · Cursive priestly reed-pen script derived from Hieroglyphs", rank="script"),
                            leaf("Egyptian Demotic", "~650 BCE · Everyday cursive script on the Rosetta Stone", rank="script"),
                            leaf("Meroitic", "~300 BCE · Ancient Nubian alphasyllabary derived from Egyptian Demotic & Hieroglyphs", rank="script"),
                        ],
                        gloss="Nile Valley logographic-consonantal scripts",
                        color=1,
                    ),
                    clade(
                        "Proto-Sinaitic → Phoenician Abjad (~1850 → 1050 BCE)",
                        [
                            leaf("Phoenician", "~1050 BCE · 22-letter consonantal abjad spread across the Mediterranean by maritime trade", rank="script"),
                            leaf("Paleo-Hebrew / Samaritan", "~1000 BCE · Direct sister of Phoenician still used in Samaritan liturgy", "Samaritan", rank="script"),
                            clade(
                                "Greek & European Alphabets",
                                [
                                    leaf("Greek Alphabet", "~800 BCE · First true alphabet with dedicated vowel letters (adapted Phoenician matres lectionis)", "Greek", rank="script"),
                                    leaf("Coptic", "~2nd c. CE · Greek alphabet + 6 Demotic letters for late Egyptian", rank="script"),
                                    leaf("Gothic", "~350 CE · Bishop Ulfilas's Greek-based alphabet for East Germanic", rank="script"),
                                    clade(
                                        "Slavic Scripts",
                                        [
                                            leaf("Glagolitic", "862 CE · Devised by Saints Cyril & Methodius for Old Church Slavonic", rank="script"),
                                            leaf("Cyrillic (Russian / Serbian / Ukrainian)", "~900 CE · Developed in First Bulgarian Empire from Greek uncials + Glagolitic", "Cyrillic|Russian", rank="script"),
                                            leaf("Mongolian Cyrillic", "1941 · Cyrillic adaptation used in modern Mongolia", rank="script"),
                                        ],
                                        gloss="Scripts created for Slavic and Eurasian languages",
                                        color=2,
                                    ),
                                    clade(
                                        "Old Italic → Latin & Runic",
                                        [
                                            leaf("Etruscan (Old Italic)", "~700 BCE · Western Greek (Cumaean) alphabet adapted in central Italy", "Etruscan", rank="script"),
                                            leaf("Latin / Roman Alphabet", "~700 BCE · From Etruscan; world's most widely used script (English, Spanish, French, Turkish, Swahili)", "Latin|Roman|English Alphabet", rank="script"),
                                            leaf("Vietnamese Quốc Ngữ", "17th c. · Latin alphabet with stacked tone & vowel diacritics", "Vietnamese", rank="script"),
                                            leaf("Elder Futhark (Runic)", "~150 CE · Old Italic-influenced angular Germanic runes carved on wood & stone", "Runes|Futhark", rank="script"),
                                            leaf("Younger Futhark (Viking Runes)", "~800 CE · Simplified 16-rune Viking Age Norse script", "Viking Runes", rank="script"),
                                            leaf("Ogham", "~4th c. CE · Early Medieval Irish notched edge-carved script inspired by Latin grammar", rank="script"),
                                        ],
                                        gloss="Western Greek → Etruscan → Roman & Northern European lineage",
                                        color=2,
                                    ),
                                    clade(
                                        "Caucasian Alphabets",
                                        [
                                            leaf("Armenian", "405 CE · Created by Mesrop Mashtots modeled on Greek vowel structure", rank="script"),
                                            leaf("Georgian (Mkhedruli)", "~430 CE · Unique unicameral Caucasian alphabet", "Georgian", rank="script"),
                                        ],
                                        gloss="5th-century South Caucasus Christian alphabets",
                                        color=2,
                                    ),
                                ],
                                gloss="True alphabets encoding both consonants and vowels (~800 BCE onward)",
                                color=2,
                            ),
                            clade(
                                "Aramaic & Central/West Asian Scripts",
                                [
                                    leaf("Imperial Aramaic", "~8th c. BCE · Lingua franca abjad of the Neo-Assyrian and Achaemenid Persian Empires", "Aramaic", rank="script"),
                                    leaf("Hebrew (Square / Ashuri)", "~3rd c. BCE · Evolved from Imperial Aramaic; modern Hebrew & Yiddish", "Hebrew", rank="script"),
                                    clade(
                                        "Nabataean → Arabic Lineage",
                                        [
                                            leaf("Nabataean", "~2nd c. BCE · Aramaic cursive of Petra; direct ancestor of Arabic letter joins", rank="script"),
                                            leaf("Arabic (Naskh / Kufic)", "~4th c. CE · Cursive connected abjad; 2nd most used alphabet on Earth", "Arabic", rank="script"),
                                            leaf("Persian / Urdu (Nastaliq)", "~14th c. · Hanging calligraphic Arabic script with extra consonant dots", "Persian|Urdu", rank="script"),
                                        ],
                                        gloss="Connected cursive abjads of the Middle East & Islamic world",
                                        color=3,
                                    ),
                                    clade(
                                        "Syriac → Sogdian → Mongolian Steppe Lineage",
                                        [
                                            leaf("Syriac (Estrangela)", "~1st c. CE · Aramaic cursive of Edessa carried along the Silk Road", "Syriac", rank="script"),
                                            leaf("Sogdian", "~4th c. CE · Silk Road merchant script rotated 90° vertically", rank="script"),
                                            leaf("Old Uyghur", "~8th c. CE · Vertical cursive script of the Uyghur Khaganate", rank="script"),
                                            leaf("Traditional Mongolian (Hudum)", "1204 CE · Commissioned by Genghis Khan from Old Uyghur; written top-to-bottom", "Mongolian", rank="script"),
                                            leaf("Manchu", "1599 CE · Qing Dynasty imperial script adapted from Mongolian", rank="script"),
                                        ],
                                        gloss="Extraordinary Silk Road journey from Phoenician horizontal to vertical Mongolian!",
                                        color=3,
                                    ),
                                    leaf("Old Turkic (Orkhon Runes)", "~700 CE · Central Asian steppe script influenced by Sogdian/Aramaic", "Orkhon", rank="script"),
                                    leaf("Thaana (Maldivian)", "~17th c. · Unique abugida derived from Arabic numerals & Indic vowels", "Thaana", rank="script"),
                                ],
                                gloss="Aramaic descendants spanning from Jerusalem to Manchuria",
                                color=3,
                            ),
                            clade(
                                "Ancient South Arabian & African Lineage",
                                [
                                    leaf("Ancient South Arabian (Sabaic)", "~9th c. BCE · Geometric monumental script of Sheba/Yemen", "Sabaic", rank="script"),
                                    leaf("Ge'ez / Ethiopic (Amharic, Tigrinya)", "~4th c. CE · Evolved from Sabaic abjad into a full vowel-marked abugida", "Geez|Amharic|Ethiopic", rank="script"),
                                    leaf("Tifinagh (Berber / Amazigh)", "~3rd c. BCE · Evolved from ancient Libyco-Berber Punic-influenced script", "Tifinagh|Berber", rank="script"),
                                ],
                                gloss="South Semitic & North/East African offshoots of Proto-Sinaitic",
                                color=1,
                            ),
                            clade(
                                "Brahmic Family (Indic & Southeast Asian Abugidas)",
                                [
                                    leaf("Kharoshthi", "~4th c. BCE · Right-to-left Gandharan abugida derived directly from Aramaic", rank="script"),
                                    leaf("Ashokan Brahmi", "~3rd c. BCE · Edicts of Emperor Ashoka; ancestor of over 100 South & SE Asian scripts", "Brahmi", rank="script"),
                                    clade(
                                        "Northern Brahmic (Gupta Descendants)",
                                        [
                                            leaf("Devanagari (Hindi, Sanskrit, Nepali)", "~10th c. CE · Iconic top horizontal bar (shirorekha) abugida", "Devanagari|Hindi|Sanskrit", rank="script"),
                                            leaf("Bengali–Assamese", "~11th c. CE · Eastern Nagari abugida of Bengal", "Bengali", rank="script"),
                                            leaf("Gurmukhi (Punjabi)", "16th c. · Standardized by Guru Angad for Sikh scripture", "Gurmukhi|Punjabi", rank="script"),
                                            leaf("Gujarati", "~16th c. · Devanagari cousin that dropped the top horizontal bar", rank="script"),
                                            leaf("Tibetan", "~650 CE · Created under Songtsen Gampo from Gupta script", rank="script"),
                                            leaf("Phags-pa", "1269 CE · Kublai Khan's square vertical script from Tibetan; influenced Korean Hangul", rank="script"),
                                            leaf("Odia (Oriya)", "~14th c. · Rounded palm-leaf script of Odisha", "Odia", rank="script"),
                                        ],
                                        gloss="Gupta-descended scripts of North India, Himalayas & Bengal",
                                        color=4,
                                    ),
                                    clade(
                                        "Southern Brahmic (Pallava & Grantha Descendants)",
                                        [
                                            leaf("Tamil", "~6th c. CE · Compact Dravidian abugida derived from Tamil-Brahmi & Pallava", rank="script"),
                                            leaf("Malayalam", "~9th c. CE · Rounded Grantha-derived script of Kerala", rank="script"),
                                            leaf("Telugu", "~13th c. CE · Curved Bhattiprolu/Kadamba script ('Italian of the East')", rank="script"),
                                            leaf("Kannada", "~13th c. CE · Close twin of Telugu from Old Kannada script", rank="script"),
                                            leaf("Sinhala", "~8th c. CE · Rounded Pallava-derived script of Sri Lanka", rank="script"),
                                            leaf("Burmese (Myanmar)", "~11th c. CE · Circular palm-leaf Mon–Pallava script", "Burmese|Myanmar", rank="script"),
                                            leaf("Khmer (Cambodian)", "~611 CE · Oldest dated SE Asian Pallava script; ancestor of Thai & Lao", "Khmer", rank="script"),
                                            leaf("Thai", "1283 CE · Adapted from Old Khmer by King Ramkhamhaeng with tone markers", rank="script"),
                                            leaf("Lao", "~14th c. · Curvilinear twin of Thai script", rank="script"),
                                            leaf("Javanese (Aksara Jawa)", "~15th c. · Ornate Kawi–Pallava script of Java", "Javanese", rank="script"),
                                            leaf("Balinese", "~11th c. · Sister of Javanese used on Bali palm-leaf lontar", rank="script"),
                                            leaf("Baybayin (Pre-colonial Philippine)", "~14th c. · Tagalog Brahmic script of the Philippines", "Baybayin", rank="script"),
                                        ],
                                        gloss="South Indian & Maritime Southeast Asian Pallava radiation",
                                        color=4,
                                    ),
                                ],
                                gloss="Abugida family (consonant + inherent vowel) adapted from Aramaic contact in India (~3rd c. BCE)",
                                color=4,
                            ),
                        ],
                        gloss="First consonantal alphabet invented by Semitic workers in Sinai (~1850 BCE) from Egyptian Hieroglyphs",
                        color=1,
                    ),
                ],
                gloss="Single ancient origin in Egypt (~3200 BCE) giving rise to Latin, Cyrillic, Greek, Arabic, Hebrew, Devanagari, Thai, Mongolian & Ethiopic",
                color=1,
            ),
            clade(
                "Mesopotamian Cuneiform (~3400 BCE)",
                [
                    leaf("Sumerian Cuneiform", "~3400 BCE · World's oldest known writing; reed wedge impressions on wet clay tablets", "Cuneiform|Sumerian", rank="script"),
                    leaf("Akkadian / Babylonian Cuneiform", "~2500 BCE · Adapted Sumerian signs to Semitic syllabary (Epic of Gilgamesh, Hammurabi)", "Babylonian|Akkadian", rank="script"),
                    leaf("Hittite Cuneiform", "~1650 BCE · Earliest written Indo-European language", "Hittite", rank="script"),
                    leaf("Ugaritic Cuneiform Alphabet", "~1400 BCE · Hybrid: Semitic abjad order written with cuneiform wedges", "Ugaritic", rank="script"),
                    leaf("Old Persian Cuneiform", "~520 BCE · Semi-alphabetic wedge script invented for Darius the Great", "Old Persian", rank="script"),
                ],
                gloss="Independent origin in Sumer (modern Iraq) ~3400 BCE",
                color=6,
            ),
            clade(
                "East Asian Scripts (~1250 BCE)",
                [
                    leaf("Oracle Bone Script (Jiǎgǔwén)", "~1250 BCE · Shang Dynasty divination inscriptions on ox scapulae & turtle plastrons", "Oracle Bone", rank="script"),
                    leaf("Traditional Chinese (Hanzi)", "~200 CE (Kaishu) · Continuous 3,200-year logographic tradition (Taiwan, Hong Kong)", "Chinese|Hanzi", rank="script"),
                    leaf("Simplified Chinese", "1956 · Stroke-reduced mainland Chinese standardization of Hanzi", rank="script"),
                    leaf("Japanese Kanji", "~5th c. CE · Adopted Chinese characters integrated with Japanese grammar", "Kanji", rank="script"),
                    leaf("Japanese Hiragana", "~9th c. CE · Cursive phonetic syllabary distilled from whole Chinese characters", "Hiragana", rank="script"),
                    leaf("Japanese Katakana", "~9th c. CE · Angular phonetic syllabary distilled from fragments of Kanji", "Katakana", rank="script"),
                    leaf("Vietnamese Chữ Nôm", "~13th c. · Historic logographic script compounding Chinese radicals for Vietnamese", "Chu Nom", rank="script"),
                    leaf("Korean Hangul", "1443 CE · Featural alphabet designed by King Sejong; letter shapes mirror tongue & mouth position!", "Hangul|Korean", rank="script"),
                ],
                gloss="Independent origin in Bronze Age China (~1250 BCE) plus King Sejong's featural Korean Hangul",
                color=5,
            ),
            clade(
                "Mesoamerican & Independent Scripts",
                [
                    clade(
                        "Mesoamerican Writing (~900 BCE)",
                        [
                            leaf("Zapotec / Isthmian", "~600 BCE · Earliest Mesoamerican calendrical & phonetic glyphs", rank="script"),
                            leaf("Maya Hieroglyphs", "~300 BCE · Sophisticated logosyllabic script of Classic Mesoamerica", "Maya|Mayan", rank="script"),
                            leaf("Aztec (Nahuatl) Pictography", "~14th c. · Rebus-enhanced pictorial codices of Tenochtitlan", "Aztec", rank="script"),
                        ],
                        gloss="Fourth confirmed independent invention of writing in human history",
                        color=7,
                    ),
                    clade(
                        "Ancient Undeciphered & Aegean Scripts",
                        [
                            leaf("Linear A (Minoan Crete)", "~1800 BCE · Undeciphered Bronze Age syllabary of Knossos", rank="script"),
                            leaf("Linear B (Mycenaean Greek)", "~1450 BCE · Deciphered by Michael Ventris (1952) as archaic Greek", rank="script"),
                            leaf("Indus Valley Script", "~2600 BCE · Undeciphered seals of Harappa & Mohenjo-daro", rank="script"),
                            leaf("Rongorongo (Easter Island)", "~18th c. · Undeciphered reverse-boustrophedon wooden tablets of Rapa Nui", rank="script"),
                        ],
                        gloss="Bronze Age Mediterranean, Harappan, and Polynesian scripts",
                        color=7,
                    ),
                    clade(
                        "Modern Stimulus-Diffusion Inventions",
                        [
                            leaf("Cherokee Syllabary", "1821 · Invented by Sequoyah (85 syllable signs); achieved near-100% Cherokee literacy in years", "Cherokee", rank="script"),
                            leaf("Canadian Aboriginal Syllabics (Cree / Inuktitut)", "1840 · Rotatable geometric vowel-orientation syllabary", "Inuktitut|Cree", rank="script"),
                            leaf("Vai Syllabary (Liberia)", "1833 · Invented by Momolu Duwalu Bukele; still thrives in West Africa", "Vai", rank="script"),
                            leaf("N'Ko (West Africa)", "1949 · Right-to-left tonal alphabet invented by Solomana Kante for Manding languages", "NKo", rank="script"),
                            leaf("Adlam (Fulani)", "1989 · Invented by teenage brothers Ibrahima & Abdoulaye Barry in Guinea", "Adlam", rank="script"),
                        ],
                        gloss="Original modern scripts inspired by the idea of writing without borrowing letter values",
                        color=7,
                    ),
                ],
                gloss="Mesoamerica, Aegean, Harappan, and modern indigenous inventions",
                color=7,
            ),
        ],
        gloss="Phylogenetic tree of human writing systems tracing 5,400 years of script descent",
        color=0,
        rank="root",
    )
    return build_dated_dataset(
        tree,
        title="World Writing Systems & Alphabets (5,400-Year Script Phylogeny)",
        source="Daniels & Bright (1996) The World's Writing Systems + Unicode Script Genealogy",
        unit_label="scripts",
        palette=palette,
        has_real_dates=False,
        distance_unit="none",
    )


# =============================================================================
# 5. BEER & BREWING YEASTS (Gallone et al. 2016 Cell + Peter et al. 2018 Nature)
# =============================================================================
def build_beer_yeasts() -> Dict[str, Any]:
    palette = [
        "#d8b88a",  # 0 Root
        "#e5c07b",  # 1 Beer 1 (Belgium/Germany, Britain, US Craft)
        "#d19a66",  # 2 Beer 2 (Saison & Farmhouse)
        "#73c991",  # 3 Mixed (Trappist, Kveik, Bread, Weissbier)
        "#61afef",  # 4 Lager Hybrids (S. pastorianus)
        "#c678dd",  # 5 Wine Clade
        "#e06c75",  # 6 Sake & Asian Fermentation
        "#56b6c2",  # 7 Wild Ancestral Forest Yeasts
    ]
    tree = clade(
        "Saccharomyces Brewing & Fermentation Yeasts",
        [
            clade(
                "Saccharomyces cerevisiae (Domesticated Clades)",
                [
                    clade(
                        "Beer 1 Clade (Industrial Ale Domestication, ~1570s)",
                        [
                            clade(
                                "Belgium & Germany Ales",
                                [
                                    leaf("Westmalle Trappist Ale (WLP530 / WY3787)", "Belgium · Fruity plum & spicy phenol Abbey ale strain; POF+ retained", "Westmalle|Trappist Ale", rank="strain"),
                                    leaf("Chimay Trappist (WLP500)", "Belgium · Classic dark fruit & ester-forward Dubbel/Quadrupel strain", "Chimay", rank="strain"),
                                    leaf("Duvel / Belgian Golden Strong (WLP570)", "Belgium · High-attenuating pear-ester blonde strong ale strain", "Duvel", rank="strain"),
                                    leaf("Hoegaarden Witbier (WLP400)", "Belgium · Hazy spiced wheat beer strain with clove/orange esters", "Witbier|Hoegaarden", rank="strain"),
                                    leaf("Kölsch (WLP029 / WY2565)", "Cologne, Germany · Cool-fermenting crisp hybrid-like ale yeast", "Kolsch", rank="strain"),
                                    leaf("Düsseldorf Altbier (WY1007)", "Germany · Clean malty copper ale yeast with high flocculation", "Altbier", rank="strain"),
                                    leaf("Rochefort Trappist (WLP540)", "Belgium · Rich fig and cocoa Belgian dark strong yeast", "Rochefort", rank="strain"),
                                ],
                                gloss="Continental European Beer 1 subclade (Gallone et al. 2016, Cell)",
                                color=1,
                            ),
                            clade(
                                "British Isles Ales",
                                [
                                    leaf("Fuller's London ESB (WLP002 / WY1968)", "England · Extreme flocculation & malty diacetyl-soft English bitters", "Fullers|London ESB", rank="strain"),
                                    leaf("Burton-on-Trent Ale (WLP023)", "England · Classic English IPA yeast from Burton's sulfate waters", "Burton Ale", rank="strain"),
                                    leaf("Nottingham Ale", "England · Clean, fast-fermenting dry English ale workhorse", "Nottingham", rank="strain"),
                                    leaf("Irish Ale / Guinness Lineage (WLP004)", "Ireland · Dry roasted stout yeast with crisp finish", "Irish Ale|Guinness", rank="strain"),
                                    leaf("Scottish Ale (WLP028)", "Scotland · Cold-tolerant malty heavy-ale yeast", "Scottish Ale", rank="strain"),
                                    leaf("Ringwood Ale (WY1187)", "England · Traditional open-fermenter top-cropping bitter yeast", "Ringwood", rank="strain"),
                                    leaf("Yorkshire Square (WLP037)", "England · Slate-square top-cropping northern English ale strain", "Yorkshire Square", rank="strain"),
                                ],
                                gloss="British Beer 1 subclade — lost sexual sporulation & 4-VG phenolic off-flavor (POF−)",
                                color=1,
                            ),
                            clade(
                                "US Craft Ales",
                                [
                                    leaf("Chico / Sierra Nevada (US-05 / WLP001)", "USA · Neutral hop-forward backbone of the American Craft Beer Revolution", "Chico|US-05|Sierra Nevada", rank="strain"),
                                    leaf("Conan / Vermont Ale (Heady Topper)", "USA · Peach & apricot biotransformation pioneer of New England IPA", "Conan|NEIPA", rank="strain"),
                                    leaf("Bell's House Strain (Two Hearted)", "USA · Clean fruity Midwestern IPA strain", "Bells Yeast", rank="strain"),
                                    leaf("Anchor Liberty Ale", "USA · San Francisco craft pale ale pioneer", "Anchor Ale", rank="strain"),
                                    leaf("Rogue Pacman", "USA · High-attenuating Pacific Northwest craft strain", "Pacman", rank="strain"),
                                ],
                                gloss="US Beer 1 subclade descended from British emigrants, selected for clean hop expression",
                                color=1,
                            ),
                        ],
                        gloss="Major domesticated ale clade (~400 yrs of continuous serial repitching; high maltotriose uptake, POF−)",
                        color=1,
                    ),
                    clade(
                        "Beer 2 Clade (Saison & Farmhouse Ales)",
                        [
                            leaf("Saison Dupont (WLP565 / WY3724)", "Wallonia, Belgium · Iconic peppery, citrus farmhouse strain; thrives at 30 °C+", "Saison Dupont", rank="strain"),
                            leaf("French Saison (WY3711 / BE-134)", "Northern France · Super-attenuating STA1+ diastaticus farmhouse yeast", "French Saison", rank="strain"),
                            leaf("Bière de Garde", "Pas-de-Calais, France · Cellar-aged rustic French ale yeast", "Biere de Garde", rank="strain"),
                            leaf("Grimbergen / Belgian Abbey (BE-256)", "Belgium · Spicy phenolic Abbey strain genetically nested in Beer 2", "Grimbergen", rank="strain"),
                            leaf("Blaugies Farmhouse", "Belgium · Traditional rustic Wallonian Saison strain", rank="strain"),
                        ],
                        gloss="Independent beer domestication event closer to Wine clade; retains phenolic clove spice (POF+)",
                        color=2,
                    ),
                    clade(
                        "Mixed Clade (Kveik, Wheat, Trappist & Bread)",
                        [
                            leaf("Voss Kveik (Sigmund's)", "Norway · Centuries-old heirloom farmhouse yeast; ferments cleanly at 40 °C in 48 hours!", "Voss Kveik|Kveik", rank="strain"),
                            leaf("Hornindal Kveik", "Norway · Tropical mango/pineapple heirloom wood-ring dried yeast", "Hornindal Kveik", rank="strain"),
                            leaf("Weihenstephan Weizen (WLP300 / WY3068)", "Bavaria, Germany · Classic banana (isoamyl acetate) & clove (4-VG) Hefeweizen yeast", "Hefeweizen|Weihenstephan", rank="strain"),
                            leaf("Orval Primary Ale", "Belgium · Base Trappist yeast later co-fermented with wild Brettanomyces", "Orval", rank="strain"),
                            leaf("Baker's Yeast (Fleischmann / Red Star)", "Global · Polyploid bread-leavening domestication lineage inside the Mixed clade", "Bakers Yeast|Bread Yeast", rank="strain"),
                        ],
                        gloss="Mosaic tetraploid/allopolyploid domestication group spanning Norwegian Kveik, Weissbier & baking",
                        color=3,
                    ),
                    clade(
                        "Wine & Mediterranean Clade",
                        [
                            leaf("Champagne / Prise de Mousse (EC-1118)", "France · High-alcohol, sulfite-resistant sparkling wine standard", "Champagne Yeast|EC-1118", rank="strain"),
                            leaf("Bordeaux Red (WLP760)", "France · Full-bodied Cabernet & Merlot wine yeast", "Bordeaux", rank="strain"),
                            leaf("Montrachet / Burgundy (RC-212)", "France · Pinot Noir & Chardonnay fermentation strain", "Burgundy", rank="strain"),
                            leaf("Sherry Flor (Velum Strain)", "Jerez, Spain · Biofilm-forming yeast floating atop Fino Sherry barrels", "Sherry Flor", rank="strain"),
                            leaf("Tokaj Aszú", "Hungary · High-sugar botrytized dessert wine strain", "Tokaj", rank="strain"),
                        ],
                        gloss="Single ancient Mediterranean/Georgian domestication (~6,000+ yrs ago); high copper & sulfite tolerance",
                        color=5,
                    ),
                    clade(
                        "Sake & East Asian Clade",
                        [
                            leaf("Kyokai No. 7 (K7 · Masumi)", "Nagano, Japan (1946) · Gold-standard Ginjo sake yeast; tolerates 20% ABV!", "Kyokai 7|Sake Yeast", rank="strain"),
                            leaf("Kyokai No. 9 (K9 · Kumamoto)", "Japan (1953) · Fragrant apple/melon ester Daiginjo sake strain", "Kyokai 9", rank="strain"),
                            leaf("Shochu Yeast (Kagoshima)", "Japan · Citric-acid-tolerant sweet-potato & barley spirit yeast", "Shochu", rank="strain"),
                            leaf("Shaoxing Huangjiu", "Zhejiang, China · Traditional Chinese yellow rice-wine yeast", "Huangjiu", rank="strain"),
                        ],
                        gloss="Independent East Asian domestication selected for extreme ethanol tolerance & aromatic esters",
                        color=6,
                    ),
                    clade(
                        "Wild Ancestral S. cerevisiae (Outgroups)",
                        [
                            leaf("Primeval Chinese Oak Forest (CHN-IX)", "Taiwan / Hainan · Oldest known wild S. cerevisiae reservoir — out-of-China origin of all domesticated yeast!", "Wild Chinese Yeast", rank="strain"),
                            leaf("North American Oak Bark (YPS128)", "Pennsylvania, USA · Wild oak-exudate S. cerevisiae", rank="strain"),
                            leaf("West African Palm Wine", "Ghana / Nigeria · Traditional raffia palm-sap fermentation lineage", "Palm Wine Yeast", rank="strain"),
                            leaf("Lab Reference Strain S288c", "Berkeley, USA (1950s) · First eukaryote ever to have its full genome sequenced (1996); isolated from a rotting fig!", "S288c", rank="strain"),
                        ],
                        gloss="Wild forest & model-organism lineages showing the Out-of-China evolutionary root (Peter et al. 2018, Nature)",
                        color=7,
                    ),
                ],
                gloss="Domesticated & wild lineages of Saccharomyces cerevisiae (Gallone et al. 2016, Cell)",
                color=1,
            ),
            clade(
                "Lager Hybrids (Saccharomyces pastorianus)",
                [
                    clade(
                        "Group I — Saaz (Triploid: 1× cerevisiae + 2× eubayanus)",
                        [
                            leaf("Carlsberg Bottom Yeast #1 (1883)", "Copenhagen · First pure yeast culture ever isolated by Emil Christian Hansen (S. carlsbergensis)", "Carlsberg 1883", rank="strain"),
                            leaf("Pilsner Urquell (Czech Saaz Lager)", "Plzeň, Bohemia · Crisp, cold-fermenting ancestor of all golden pilsners", "Pilsner Urquell", rank="strain"),
                            leaf("Bohemian Lager (WLP800)", "Czech Republic · Classic malty Czech pilsner Saaz-type strain", "Bohemian Lager", rank="strain"),
                        ],
                        gloss="Cold-tolerant triploid lager hybrids from 16th-century Bavarian winter lagering caves",
                        color=4,
                    ),
                    clade(
                        "Group II — Frohberg (Tetraploid: 2× cerevisiae + 2× eubayanus)",
                        [
                            leaf("Weihenstephan 34/70 (W-34/70)", "Bavaria, Germany · World's #1 commercial lager strain (Helles, Märzen, Pilsner)", "W-34/70|Weihenstephan Lager", rank="strain"),
                            leaf("Heineken A-Yeast", "Netherlands (1886) · Isolated by Dr. Elion (Pasteur's student); iconic fruity-crisp lager", "Heineken", rank="strain"),
                            leaf("Munich Bock / Doppelbock (WLP833)", "Germany · Rich malty Bavarian strong lager yeast", "Munich Bock", rank="strain"),
                            leaf("California Common / Anchor Steam (WLP810)", "USA · Warm-fermenting (16 °C) Gold Rush steam-beer lager strain", "Anchor Steam", rank="strain"),
                        ],
                        gloss="Tetraploid Frohberg hybrids dominating 90%+ of global beer production",
                        color=4,
                    ),
                ],
                gloss="Interspecies hybrid of a Beer 1 German ale yeast (S. cerevisiae) × cold-tolerant wild S. eubayanus (~1602 CE)!",
                color=4,
            ),
            clade(
                "Wild Sister Species (Lager & Cider Parents)",
                [
                    leaf("Saccharomyces eubayanus (Patagonia / Tibet)", "Discovered in Patagonian beech galls (Libkind et al. 2011) & Tibet — the missing cold-loving parent of all Lager beer!", "S. eubayanus|Lager Parent", rank="strain"),
                    leaf("Saccharomyces uvarum", "Cold-fermenting wild cousin powering traditional French cider & Alsace white wines", "S. uvarum|Cider Yeast", rank="strain"),
                    leaf("Saccharomyces paradoxus", "Closest wild sister species to S. cerevisiae living globally on oak bark", "S. paradoxus", rank="strain"),
                ],
                gloss="Wild Saccharomyces species that hybridized to create Lager and Cider",
                color=7,
            ),
        ],
        gloss="Genomic domestication phylogeny of 46 beer, wine, sake, bread, and wild yeasts (Gallone et al. 2016, Cell)",
        color=0,
        rank="root",
    )
    return build_dated_dataset(
        tree,
        title="Beer & Brewing Yeasts (Gallone et al. 2016, Cell)",
        source="Gallone et al. (2016) Cell + Peter et al. (2018) Nature (Saccharomyces Genomics)",
        unit_label="strains",
        palette=palette,
        has_real_dates=False,
        distance_unit="none",
    )


# =============================================================================
# 6. CITRUS FRUITS GENOMICS (Wu et al. 2018, Nature — Time-Calibrated ~8 Ma!)
# =============================================================================
def build_citrus() -> Dict[str, Any]:
    palette = [
        "#a8d870",  # 0 Root
        "#73c991",  # 1 Australian & New Guinea Limes
        "#e5c07b",  # 2 Kumquats (Fortunella)
        "#56b6c2",  # 3 Papedas (Yuzu / Kaffir Lime)
        "#f0e068",  # 4 Citrons & Lemons / Limes
        "#e06c75",  # 5 Pomelos, Grapefruits & Sweet/Bitter Oranges
        "#f0944d",  # 6 Mandarins & Tangerines
    ]
    tree = clade(
        "Citrus (Southeast Asian Himalayan Radiation, ~8 Ma)",
        [
            clade(
                "Australian & New Guinea Limes (Microcitrus / Eremocitrus)",
                [
                    leaf("Australian Finger Lime (Citrus australasica)", "Rainforest lime filled with popping caviar-like citrus vesicles", "Finger Lime", age=0.0, rank="cultivar"),
                    leaf("Australian Desert Lime (Citrus glauca)", "Drought-hardy outback citrus with rapid fruit maturation", "Desert Lime", age=0.0, rank="cultivar"),
                    leaf("Australian Round Lime (Citrus australis)", "Tall Queensland rainforest lime", "Round Lime", age=0.0, rank="cultivar"),
                    leaf("Mount White Lime (Citrus garrawayi)", "Cape York rainforest finger-lime sister", "Mount White Lime", age=0.0, rank="cultivar"),
                    leaf("New Guinea Wild Lime (Citrus wintersii)", "Papua New Guinea basal Oceanic citrus", "New Guinea Lime", age=0.0, rank="cultivar"),
                ],
                gloss="Diverged ~6.5 Ma across Wallace's Line into Australia & New Guinea (Wu et al. 2018, Nature)",
                color=1,
                age=6.5,
            ),
            clade(
                "Asian True Citrus Clade",
                [
                    clade(
                        "Kumquats (Fortunella · Citrus japonica)",
                        [
                            leaf("Nagami (Oval) Kumquat", "Sweet edible peel with tart pulp; most common commercial kumquat", "Nagami Kumquat|Kumquat", age=0.0, rank="cultivar"),
                            leaf("Meiwa (Sweet) Kumquat", "Round, juicy, sweet-fleshed kumquat (possibly Nagami × Marumi)", "Meiwa Kumquat", age=0.0, rank="cultivar"),
                            leaf("Marumi (Round) Kumquat", "Cold-hardy fragrant round kumquat", "Marumi Kumquat", age=0.0, rank="cultivar"),
                            leaf("Hong Kong Wild Kumquat (Citrus hindsii)", "Pea-sized ancestral wild kumquat", "Hong Kong Kumquat", age=0.0, rank="cultivar"),
                            leaf("Calamondin / Calamansi", "Kumquat × Mandarin hybrid; beloved sour citrus of the Philippines", "Calamondin|Calamansi", age=0.0, rank="cultivar"),
                            leaf("Limequat (Eustis)", "Key Lime × Kumquat cold-hardy hybrid", "Limequat", age=0.0, rank="cultivar"),
                        ],
                        gloss="Cold-hardy miniature citrus with sweet edible rinds (~5.5 Ma split)",
                        color=2,
                        age=5.5,
                    ),
                    clade(
                        "Papedas & Aromatic East Asian Citrus",
                        [
                            leaf("Ichang Papeda (Citrus cavaleriei)", "Cold-hardiest evergreen citrus (-15 °C); wild ancestor of Yuzu", "Ichang Papeda", age=0.0, rank="cultivar"),
                            leaf("Kaffir / Makrut Lime (Citrus hystrix)", "Iconic double-lobed aromatic leaves & bumpy zest of Thai curry", "Kaffir Lime|Makrut Lime", age=0.0, rank="cultivar"),
                            leaf("Small-Flowered Papeda (Citrus micrantha)", "Philippine wild papeda — maternal ancestor of Key Lime!", "Micrantha", age=0.0, rank="cultivar"),
                            leaf("Yuzu (Citrus junos)", "Ichang Papeda × Mandarin hybrid; prized aromatic citrus of Japanese & Korean cuisine", "Yuzu", age=0.0, rank="cultivar"),
                            leaf("Sudachi", "Japanese Tokushima specialty (Yuzu × Mandarin lineage)", "Sudachi", age=0.0, rank="cultivar"),
                            leaf("Kabosu", "Oita, Japan papeda-hybrid citrus served with sashimi", "Kabosu", age=0.0, rank="cultivar"),
                        ],
                        gloss="Basal wild papedas and aromatic East Asian hybrids (~5.0 Ma)",
                        color=3,
                        age=5.0,
                    ),
                    clade(
                        "Core Domesticated Triad (Citron · Pomelo · Mandarin)",
                        [
                            clade(
                                "Citron Lineage (Citrus medica) & Lemon/Lime Hybrids",
                                [
                                    clade(
                                        "Pure Ancestral Citrons",
                                        [
                                            leaf("Buddha's Hand (Fingered Citron)", "Fragrant all-pith fingered citron used in temples & perfumery", "Buddhas Hand", age=0.0, rank="cultivar"),
                                            leaf("Etrog (Yemenite / Greek Citron)", "Ancient Mediterranean citron used in Sukkot; reached Greece ~300 BCE", "Etrog|Citron", age=0.0, rank="cultivar"),
                                            leaf("Corsican Citron", "Sweet acidless Italian/French citron used for candied peel", "Corsican Citron", age=0.0, rank="cultivar"),
                                            leaf("Diamante Citron", "Calabrian thick-rinded aromatic citron", "Diamante Citron", age=0.0, rank="cultivar"),
                                        ],
                                        gloss="One of the 3 founding wild ancestor species of almost all commercial citrus!",
                                        color=4,
                                        age=2.2,
                                    ),
                                    clade(
                                        "Lemons & Limes (Citron-Paternal Hybrids)",
                                        [
                                            leaf("Eureka / Lisbon Lemon (Citrus × limon)", "Bitter Orange × Citron hybrid (~1st c. CE Mediterranean); classic yellow culinary lemon", "Lemon|Eureka Lemon", age=0.0, rank="cultivar"),
                                            leaf("Meyer Lemon", "Citron × (Pomelo × Mandarin) Chinese garden hybrid; sweeter, floral thin skin", "Meyer Lemon", age=0.0, rank="cultivar"),
                                            leaf("Key / Mexican Lime (Citrus × aurantiifolia)", "Wild Micrantha Papeda × Citron F1 hybrid!", "Key Lime|Mexican Lime", age=0.0, rank="cultivar"),
                                            leaf("Persian / Tahiti Lime (Citrus × latifolia)", "Seedless triploid hybrid: Key Lime × Lemon — the standard supermarket green lime", "Persian Lime|Lime", age=0.0, rank="cultivar"),
                                            leaf("Ponderosa Lemon", "Pomelo × Citron massive grapefruit-sized lemon", "Ponderosa Lemon", age=0.0, rank="cultivar"),
                                            leaf("Rangpur Lime", "Mandarin × Citron sour orange-fleshed lime", "Rangpur Lime", age=0.0, rank="cultivar"),
                                        ],
                                        gloss="Lemons & Limes all inherit their sharp citric acidity from a Citron father (Wu et al. 2018)",
                                        color=4,
                                        age=1.2,
                                    ),
                                ],
                                gloss="Citrus medica — Himalayan founding species (~4.2 Ma split) & its Lemon/Lime hybrid descendants",
                                color=4,
                                age=4.2,
                            ),
                            clade(
                                "Pomelo–Mandarin Sister Clade",
                                [
                                    clade(
                                        "Pomelo Lineage (Citrus maxima) & Orange/Grapefruit Hybrids",
                                        [
                                            clade(
                                                "Pure Ancestral Pomelos",
                                                [
                                                    leaf("Siamese Sweet Pomelo", "Giant thick-rind ancestral Thai pomelo (pure C. maxima)", "Pomelo", age=0.0, rank="cultivar"),
                                                    leaf("Chandler Pink Pomelo", "Sweet pink-fleshed California pomelo cultivar", "Chandler Pomelo", age=0.0, rank="cultivar"),
                                                    leaf("Banpeiyu Pomelo", "World's largest citrus fruit (up to 4 kg!), Kumamoto Japan", "Banpeiyu", age=0.0, rank="cultivar"),
                                                    leaf("Honey Pomelo (Guanxi Miyou)", "Crisp golden Fujian heirloom pomelo", "Honey Pomelo", age=0.0, rank="cultivar"),
                                                ],
                                                gloss="Second founding wild species of commercial citrus (Malay/SE Asian origin)",
                                                color=5,
                                                age=2.0,
                                            ),
                                            clade(
                                                "Sweet & Bitter Oranges (Pomelo × Mandarin Hybrids)",
                                                [
                                                    leaf("Bitter / Seville Orange (Citrus × aurantium)", "Direct F1 hybrid: Pomelo (mother) × Mandarin (father); classic marmalade orange", "Bitter Orange|Seville Orange", age=0.0, rank="cultivar"),
                                                    leaf("Bergamot Orange (Citrus × bergamia)", "Bitter Orange × Citron Calabrian hybrid giving Earl Grey tea its aroma!", "Bergamot", age=0.0, rank="cultivar"),
                                                    leaf("Valencia Sweet Orange", "Complex ~75% Mandarin / ~25% Pomelo backcross; world's top juicing orange", "Orange|Sweet Orange|Valencia Orange", age=0.0, rank="cultivar"),
                                                    leaf("Washington Navel Orange", "Single 1820 Brazilian monastery bud-mutation clone of Sweet Orange — seedless!", "Navel Orange", age=0.0, rank="cultivar"),
                                                    leaf("Moro Blood Orange", "Sicilian Sweet Orange mutation activating anthocyanin Ruby pigment in cold nights", "Blood Orange", age=0.0, rank="cultivar"),
                                                    leaf("Cara Cara Pink Navel", "1976 Venezuelan lycopene-rich pink mutant of Washington Navel", "Cara Cara Orange", age=0.0, rank="cultivar"),
                                                ],
                                                gloss="Oranges are NOT a wild species — every orange is an ancient Mandarin × Pomelo hybrid!",
                                                color=5,
                                                age=1.1,
                                            ),
                                            clade(
                                                "Grapefruits & Tangelos (Pomelo × Sweet Orange)",
                                                [
                                                    leaf("Duncan White Grapefruit", "Accidental 18th-century Barbados hybrid of Pomelo × Sweet Orange (~63% Pomelo)", "Grapefruit|White Grapefruit", age=0.0, rank="cultivar"),
                                                    leaf("Ruby Red / Rio Red Grapefruit", "1929 Texas spontaneous pink bud-sport of Grapefruit", "Ruby Red Grapefruit", age=0.0, rank="cultivar"),
                                                    leaf("Minneola Tangelo (Honeybell)", "Duncan Grapefruit × Dancy Tangerine bell-shaped hybrid", "Tangelo|Minneola", age=0.0, rank="cultivar"),
                                                    leaf("Ugli Fruit (Jamaican Tangelo)", "1924 Jamaican wild Grapefruit × Tangerine × Orange hybrid", "Ugli Fruit", age=0.0, rank="cultivar"),
                                                ],
                                                gloss="Caribbean 1700s backcross of Sweet Orange onto Pomelo",
                                                color=5,
                                                age=0.6,
                                            ),
                                        ],
                                        gloss="Citrus maxima & its Sweet Orange, Bitter Orange, Bergamot, and Grapefruit hybrids",
                                        color=5,
                                        age=3.4,
                                    ),
                                    clade(
                                        "Mandarin Lineage (Citrus reticulata)",
                                        [
                                            leaf("Mangshan Wild Mandarin", "Hunan, China · Pure ancestral wild mandarin with zero pomelo introgression!", "Wild Mandarin", age=0.0, rank="cultivar"),
                                            leaf("Tachibana (Citrus tachibana)", "Ancient wild Japanese mandarin diverged ~2 Ma", "Tachibana", age=0.0, rank="cultivar"),
                                            leaf("Sun Chu Sha Mandarin", "Ancient Chinese pure mandarin rootstock & fruit", "Sun Chu Sha", age=0.0, rank="cultivar"),
                                            leaf("Satsuma / Unshiu (Citrus unshiu)", "Seedless easy-peel Japanese mandarin with ~22% pomelo introgression", "Satsuma", age=0.0, rank="cultivar"),
                                            leaf("Clementine", "1902 Algerian accidental hybrid: Willowleaf Mandarin × Sweet Orange", "Clementine", age=0.0, rank="cultivar"),
                                            leaf("Dancy Tangerine", "Classic zip-skin heirloom Florida/Moroccan tangerine", "Tangerine", age=0.0, rank="cultivar"),
                                            leaf("Ponkan (Chinese Honey Mandarin)", "Large sweet subtropical Asian mandarin", "Ponkan", age=0.0, rank="cultivar"),
                                            leaf("Sumo Citrus (Dekopon / Shiranui)", "1972 Japanese Kiyomi Tangor × Ponkan giant top-knot mandarin", "Sumo Citrus|Dekopon", age=0.0, rank="cultivar"),
                                            leaf("Honey Murcott (Tangor)", "High-sugar Mandarin × Sweet Orange late-season hybrid", "Murcott", age=0.0, rank="cultivar"),
                                        ],
                                        gloss="Third founding wild species (Nanling Mountains, China); Pomelo introgression made domesticated mandarins big & sweet (Wu et al. 2018)",
                                        color=6,
                                        age=3.4,
                                    ),
                                ],
                                gloss="Sister clades whose ancient crossbreeding created oranges, grapefruits & clementines",
                                color=6,
                                age=3.8,
                            ),
                        ],
                        gloss="The 3 ancestral wild species (Citron, Pomelo, Mandarin) behind 95% of supermarket citrus!",
                        color=4,
                        age=4.6,
                    ),
                ],
                gloss="East & Southeast Asian Citrus radiation from the Miocene Himalayan foothills (~7.8 Ma)",
                color=2,
                age=7.2,
            ),
        ],
        gloss="Genomic origin and hybrid evolution of Citrus (Wu et al. 2018, Nature · 8 Ma to present)",
        color=0,
        age=8.0,
        rank="root",
    )
    return build_dated_dataset(
        tree,
        title="Citrus Fruits Genomics — 8 Ma Radiation & Hybrids (Wu et al. 2018, Nature)",
        source="Wu et al. (2018) Nature — Genomics of the origin and evolution of Citrus",
        unit_label="cultivars",
        palette=palette,
        has_real_dates=True,
        distance_unit="ma",
    )



def main() -> None:
    write_dataset("writing-systems.fractal.json", build_writing_systems())
    write_dataset("beer-yeasts.fractal.json", build_beer_yeasts())
    write_dataset("citrus.fractal.json", build_citrus())


if __name__ == "__main__":
    main()
