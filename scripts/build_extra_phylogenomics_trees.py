#!/usr/bin/env python3
"""
Builds three additional curated Phylogenomic datasets for the Phylogenomics category:
  1. web/public/data/phylogenomics-hominins.fractal.json
     Great Apes, Archaic Hominins & Human Endogenous Retroviruses (ERVs + Introgression + ILS)
  2. web/public/data/phylogenomics-amniotes.fractal.json
     363-Bird (Stiller 2024) & Zoonomia 240-Mammal Rapid Radiations + Convergent Syncytin ERVs
  3. web/public/data/phylogenomics-hybrids.fractal.json
     Hybrid Speciation, Polyploidy & Reticulation Network (Citrus, Wheat, Heliconius, Canids & Big Cats)
"""

import json
import os


class PhyloGenomicBuilder:
    def __init__(self, title, source, palette):
        self.title = title
        self.source = source
        self.palette = palette
        self.names = []
        self.ranks = []
        self.parents = []
        self.colors = []
        self.age_ma = []
        self.confidences = []
        self.glosses = []
        self.common_names = []
        self.id_by_key = {}

    def add(self, key, name, parent_key, rank, color_idx, age_ma, gcf, gloss="", common=""):
        idx = len(self.names)
        parent_id = -1 if parent_key is None else self.id_by_key[parent_key]
        self.names.append(name)
        self.ranks.append(rank)
        self.parents.append(parent_id)
        self.colors.append(color_idx)
        self.age_ma.append(float(age_ma))
        self.confidences.append(int(gcf))
        self.glosses.append(gloss)
        self.common_names.append(common)
        self.id_by_key[key] = idx
        return idx

    def write(self, out_path, reticulations, wgd_events, alt_topologies, viral_integrations=None, default_viral_mode="airbornePods"):
        n = len(self.names)
        children = [[] for _ in range(n)]
        for i in range(1, n):
            children[self.parents[i]].append(i)

        depths = [0] * n
        for i in range(1, n):
            depths[i] = depths[self.parents[i]] + 1

        leaf_counts = [0] * n
        for i in sorted(range(n), key=lambda k: depths[k], reverse=True):
            leaf_counts[i] = 1 if not children[i] else sum(leaf_counts[c] for c in children[i])

        branch_ma = [0.0] * n
        for i in range(1, n):
            p = self.parents[i]
            branch_ma[i] = round(max(0.05, self.age_ma[p] - self.age_ma[i]), 3)

        retic_out = [
            {
                "from": self.id_by_key[r["from"]],
                "to": self.id_by_key[r["to"]],
                "kind": r["kind"],
                "label": r["label"],
                "percent": r.get("percent"),
                "ageMa": r.get("ageMa"),
                "summary": r["summary"],
            }
            for r in reticulations
        ]

        viral_out = [
            {
                "id": v["id"],
                "name": v["name"],
                "commonName": v["commonName"],
                "group": v["group"],
                "cladePath": v.get("cladePath", []),
                "kind": v["kind"],
                "target": self.id_by_key[v["target"]] if v.get("target") is not None else None,
                "label": v["label"],
                "percent": v.get("percent"),
                "ageMa": v.get("ageMa"),
                "summary": v["summary"],
            }
            for v in (viral_integrations or [])
        ]

        wgd_out = [
            {
                "node": self.id_by_key[w["node"]],
                "label": w["label"],
                "ageMa": w["ageMa"],
                "summary": w["summary"],
            }
            for w in wgd_events
        ]

        alt_out = [
            {
                "node": self.id_by_key[a["node"]],
                "primaryPct": a["primaryPct"],
                "summary": a["summary"],
                "alternatives": [
                    {
                        "from": self.id_by_key[alt["from"]],
                        "to": self.id_by_key[alt["to"]],
                        "pct": alt["pct"],
                        "label": alt["label"],
                    }
                    for alt in a["alternatives"]
                ],
            }
            for a in alt_topologies
        ]

        data = {
            "title": self.title,
            "source": self.source,
            "unitLabel": "species",
            "distanceUnit": "ma",
            "hasRealDates": True,
            "isPhylogenomic": True,
            "defaultViralMode": default_viral_mode,
            "speciesCount": leaf_counts[0],
            "nodeCount": n,
            "palette": self.palette,
            "names": self.names,
            "ranks": self.ranks,
            "parents": self.parents,
            "leafCounts": leaf_counts,
            "colors": self.colors,
            "ageMa": self.age_ma,
            "branchMa": branch_ma,
            "confidences": self.confidences,
            "glosses": self.glosses,
            "commonNames": self.common_names,
            "reticulations": retic_out,
            "viralIntegrations": viral_out,
            "wgdEvents": wgd_out,
            "altTopologies": alt_out,
        }
        with open(out_path, "w") as f:
            json.dump(data, f, separators=(",", ":"))
        kb = os.path.getsize(out_path) / 1024.0
        print(
            f"Built {out_path}: {n} cellular nodes, {leaf_counts[0]} leaves, maxDepth={max(depths)}, "
            f"{len(retic_out)} cellular vines, {len(viral_out)} viral/transposon integrations, "
            f"{len(wgd_out)} WGDs, {len(alt_out)} ILS ({kb:.1f} KB)"
        )


# =============================================================================
# DATASET 1: GREAT APES, ARCHAIC HOMININS & HUMAN ENDOGENOUS RETROVIRUSES
# =============================================================================
def build_hominins_phylogenome():
    palette = [
        "#d946ef",  # 0: Human & Primate Endogenous Retroviruses
        "#22c55e",  # 1: Strepsirrhines & Tarsiers
        "#38bdf8",  # 2: New & Old World Monkeys
        "#f59e0b",  # 3: Gibbons & Orangutans
        "#34d399",  # 4: Gorillas & Chimpanzees
        "#fb7185",  # 5: Archaic Hominins (Neanderthals, Denisovans, Ghost lineages)
        "#a78bfa",  # 6: Modern Homo sapiens populations
    ]
    tb = PhyloGenomicBuilder(
        "Great Apes, Archaic Hominins & Human Retroviruses",
        "Whole-Genome Primate & Ancient DNA Phylogenomics (HERVs, Introgression & ILS)",
        palette,
    )

    tb.add("root", "Primates", None, "order", 1, 74.0, 98,
           "74 Ma cellular primate radiation shaped externally by endogenous retroviruses, Alu bursts & hominin interbreeding",
           "Primates")

    # Primate Crown Tree
    tb.add("strepsirrhini", "Strepsirrhini (Lemurs & Lorises)", "root", "suborder", 1, 58.0, 99,
           "Wet-nosed primates — diverged before Simiiformes captured Syncytin-2 & MER41", "Lemurs & Lorises")
    tb.add("lemur", "Microcebus murinus", "strepsirrhini", "species", 1, 0.0, 99, "2.5 Gb Gray Mouse Lemur", "Gray Mouse Lemur")
    tb.add("sifaka", "Propithecus coquereli", "strepsirrhini", "species", 1, 0.0, 99, "2.8 Gb Coquerel's Sifaka", "Coquerel's Sifaka")

    tb.add("haplorhini", "Haplorhini (Tarsiers, Monkeys & Apes)", "root", "suborder", 2, 65.0, 96,
           "Dry-nosed primates", "Tarsiers, Monkeys & Apes")
    tb.add("tarsier", "Carlito syrichta", "haplorhini", "species", 1, 0.0, 99, "3.4 Gb Philippine Tarsier", "Philippine Tarsier")

    tb.add("simiiformes", "Simiiformes (Monkeys & Apes)", "haplorhini", "infraorder", 2, 45.0, 99,
           "Acquired Syncytin-2 (HERV-FRD), MER41 interferon enhancers & THE1B birth-clock retroelement!", "Monkeys & Apes")
    tb.add("platyrrhini", "Platyrrhini (New World Monkeys)", "simiiformes", "parvorder", 2, 24.0, 99,
           "Central & South American monkeys — carry Syncytin-2 & MER41, lack Syncytin-1", "New World Monkeys")
    tb.add("marmoset", "Callithrix jacchus", "platyrrhini", "species", 2, 0.0, 99, "2.8 Gb Common Marmoset", "Common Marmoset")
    tb.add("capuchin", "Cebus imitator", "platyrrhini", "species", 2, 0.0, 99, "2.7 Gb White-Faced Capuchin", "Capuchin Monkey")

    tb.add("catarrhini", "Catarrhini (Old World Monkeys & Apes)", "simiiformes", "parvorder", 2, 29.0, 99,
           "Captured Syncytin-1 (HERV-W) placenta fusion gene & HERV-E salivary amylase promoter!", "Old World Monkeys & Apes")
    tb.add("cercopithecidae", "Cercopithecidae (Old World Monkeys)", "catarrhini", "family", 2, 18.0, 99,
           "Macaques, baboons & vervets", "Old World Monkeys")
    tb.add("macaque", "Macaca mulatta", "cercopithecidae", "species", 2, 0.0, 99, "2.9 Gb Rhesus Macaque", "Rhesus Macaque")
    tb.add("baboon", "Papio anubis", "cercopithecidae", "species", 2, 0.0, 99, "2.9 Gb Olive Baboon — widespread interspecies baboon hybridization!", "Olive Baboon")

    tb.add("hominoidea", "Hominoidea (Apes & Humans)", "catarrhini", "superfamily", 3, 21.0, 99,
           "Lost tail via AluY insertion in TBXT + HERV-H stem-cell pluripotency expansion!", "Apes & Humans")
    tb.add("gibbon", "Nomascus leucogenys", "hominoidea", "species", 3, 0.0, 99,
           "2.9 Gb Northern White-Cheeked Gibbon — rapid karyotype shuffling by LAVA retrotransposons", "Gibbon")

    tb.add("hominidae", "Hominidae (Great Apes & Humans)", "hominoidea", "family", 3, 15.5, 84,
           "Orangutans, gorillas, chimpanzees, bonobos & humans — acquired ERV9 germline guard", "Great Apes")
    tb.add("pongo", "Pongo (Orangutans)", "hominidae", "genus", 3, 3.4, 99, "Three living Asian great ape species", "Orangutans")
    tb.add("sumatran_orang", "Pongo abelii", "pongo", "species", 3, 0.0, 99, "3.1 Gb Sumatran Orangutan", "Sumatran Orangutan")
    tb.add("bornean_orang", "Pongo pygmaeus", "pongo", "species", 3, 0.0, 99, "3.1 Gb Bornean Orangutan", "Bornean Orangutan")
    tb.add("tapanuli_orang", "Pongo tapanuliensis", "pongo", "species", 3, 0.0, 95, "Tapanuli Orangutan — deepest Orangutan split (~3.4 Ma) with later gene flow", "Tapanuli Orangutan")

    tb.add("homininae", "Homininae (African Great Apes & Humans)", "hominidae", "subfamily", 4, 9.0, 70,
           "Textbook Incomplete Lineage Sorting: 70% loci group Human+Chimp, 15% Human+Gorilla, 15% Chimp+Gorilla!", "African Apes & Humans")
    tb.add("gorilla_clade", "Gorilla", "homininae", "genus", 4, 1.7, 99,
           "~15% of the human genome is closer to Gorilla than to Chimp via ILS!", "Gorillas")
    tb.add("w_gorilla", "Gorilla gorilla", "gorilla_clade", "species", 4, 0.0, 99, "3.1 Gb Western Lowland Gorilla", "Western Gorilla")
    tb.add("e_gorilla", "Gorilla beringei", "gorilla_clade", "species", 4, 0.0, 99, "Eastern / Mountain Gorilla — carries rare archaic ghost admixture", "Mountain Gorilla")

    tb.add("hominini", "Hominini (Pan & Homo)", "homininae", "tribe", 4, 6.5, 70,
           "Human-Chimpanzee split ~6.5 Ma; ~98.8% DNA identity", "Chimps & Humans")
    tb.add("pan", "Pan (Chimpanzees & Bonobos)", "hominini", "genus", 4, 1.8, 94,
           "Diverged ~1.8 Ma across the Congo River, with ancient post-split hybridization!", "Chimps & Bonobos")
    tb.add("chimp", "Pan troglodytes", "pan", "species", 4, 0.0, 99, "3.1 Gb Common Chimpanzee — ~1% ancient Bonobo admixture", "Chimpanzee")
    tb.add("bonobo", "Pan paniscus", "pan", "species", 4, 0.0, 99, "3.1 Gb Bonobo — ~3% of human loci match Bonobo or Chimp asymmetrically via ILS", "Bonobo")

    # Hominin Fossil & Ancient DNA Radiation
    tb.add("hominina", "Hominina (Bipedal Hominins)", "hominini", "subtribe", 5, 4.4, 92,
           "Bipedal human relatives from Australopithecus to Homo sapiens", "Bipedal Hominins")
    tb.add("afarensis", "Australopithecus afarensis", "hominina", "species", 5, 2.9, 94,
           "Extinct (~3.9–2.9 Ma; 'Lucy') — iconic bipedal hominin ancestor", "Lucy (A. afarensis)")
    tb.add("homo", "Homo (Human Genus)", "hominina", "genus", 5, 2.5, 90,
           "Expanded brain volume, stone tools & active HERV-K insertions", "Genus Homo")
    tb.add("erectus", "Homo erectus", "homo", "species", 5, 0.11, 93,
           "Extinct (~1.9–0.11 Ma) — likely contributed 'super-archaic' ghost DNA into Denisovans!", "Homo erectus")
    tb.add("ghost_w_africa", "West African Ghost Archaic", "homo", "clade", 5, 0.15, 58,
           "Extinct unsampled archaic hominin detected statistically in modern West African genomes (Durvasula & Sankararaman 2020 Science Advances)!",
           "West African Ghost Hominin")

    tb.add("crown_homo", "Late Pleistocene Crown Homo", "homo", "clade", 5, 0.65, 76,
           "Shared ancestor of Neanderthals, Denisovans & Modern Humans (~650 ka; ~22% ILS across the three!)", "Crown Humans")
    tb.add("neand_denis", "Neanderthal–Denisovan Clade", "crown_homo", "clade", 5, 0.42, 78,
           "Eurasian sister lineages that split ~420 ka — and even had a first-generation hybrid daughter ('Denny'!) ~90 ka", "Neanderthals & Denisovans")
    tb.add("neanderthal", "Homo neanderthalensis", "neand_denis", "species", 5, 0.04, 98,
           "Extinct (~40 ka) — contributed ~2% DNA to all non-African humans + received ~3% early H. sapiens DNA!", "Neanderthal")
    tb.add("denisova", "Homo denisova", "neand_denis", "species", 5, 0.04, 98,
           "Extinct (~40 ka) — contributed ~4.8% to Oceanian genomes & Tibetan EPAS1 high-altitude gene!", "Denisovan")

    tb.add("sapiens", "Homo sapiens (Modern Humans)", "crown_homo", "species", 6, 0.30, 99,
           "3.1 Gb T2T whole genome: ~8% ERVs, active HERV-K embryo shield, Neanderthal & Denisovan introgression!", "Modern Humans")
    tb.add("san_african", "Homo sapiens (Southern African)", "sapiens", "population", 6, 0.0, 98,
           "Deepest-diverging living human lineages (~200–300 ka); highest genetic diversity on Earth", "Southern African Lineages")
    tb.add("west_african", "Homo sapiens (West African)", "sapiens", "population", 6, 0.0, 96,
           "Carries ~2–8% signal from an unsampled archaic African 'ghost' hominin (~500 ka split)", "West African Lineages")
    tb.add("eurasian", "Out-of-Africa Dispersal (~60 ka)", "sapiens", "clade", 6, 0.06, 94,
           "Encountered & interbred with Neanderthals in the Levant/Eurasia ~55 ka (~2% shared DNA)", "Out-of-Africa")
    tb.add("european", "Homo sapiens (European)", "eurasian", "population", 6, 0.0, 98,
           "~1.8–2.1% Neanderthal ancestry (innate immunity TLRs, skin keratin, circadian genes)", "European Lineages")
    tb.add("east_asian", "Homo sapiens (East Asian)", "eurasian", "population", 6, 0.0, 98,
           "~2.1–2.4% Neanderthal + ~0.2% Denisovan ancestry", "East Asian Lineages")
    tb.add("tibetan", "Homo sapiens (Tibetan Plateau)", "eurasian", "population", 6, 0.0, 97,
           "Inherited Denisovan EPAS1 oxygen-sensing allele enabling survival above 4,000 m altitude!", "Tibetan Lineages")
    tb.add("oceanian", "Homo sapiens (Melanesian / Oceanian)", "eurasian", "population", 6, 0.0, 98,
           "Carries ~2% Neanderthal PLUS ~4–5% Denisovan ancestry — highest known archaic DNA in living people!", "Oceanian / Melanesian")

    reticulations = [
        # Archaic Hominin & Ape Introgression
        {
            "from": "neanderthal", "to": "eurasian", "kind": "introgression",
            "label": "Neanderthal Introgression (~2% DNA · ~55 ka)", "percent": 2.1, "ageMa": 0.055,
            "summary": "Interbreeding ~55,000 years ago left ~1.8–2.4% Neanderthal DNA across all non-African modern humans, including innate immunity (TLR1/6/10), keratin/skin, and cold-metabolism alleles.",
        },
        {
            "from": "sapiens", "to": "neanderthal", "kind": "introgression",
            "label": "Early H. sapiens → Altai Neanderthal (~3% · ~100 ka)", "percent": 3.0, "ageMa": 0.1,
            "summary": "Gene flow went BOTH ways! An early out-of-Africa wave of Homo sapiens interbred with eastern Neanderthals ~100–200 ka, even replacing the Neanderthal Y chromosome and mitochondrial DNA!",
        },
        {
            "from": "denisova", "to": "oceanian", "kind": "introgression",
            "label": "Denisovan → Oceanian Introgression (~4.8% · ~45 ka)", "percent": 4.8, "ageMa": 0.045,
            "summary": "At least two distinct Denisovan pulses contributed ~4–5% of Melanesian, Papuan, and Indigenous Australian genomes — enriching immune HLA & metabolic diversity.",
        },
        {
            "from": "denisova", "to": "tibetan", "kind": "introgression",
            "label": "Denisovan EPAS1 High-Altitude Gene (~45 ka)", "percent": 1.2, "ageMa": 0.045,
            "summary": "Modern Tibetans inherited a specialized variant of the EPAS1 hypoxia-sensing gene directly from Denisovans (Huerta-Sánchez et al. 2014 Nature), preventing altitude sickness above 4,000 meters!",
        },
        {
            "from": "neanderthal", "to": "denisova", "kind": "hybrid",
            "label": "Neanderthal × Denisovan ('Denny' F1 Hybrid · ~90 ka)", "percent": 1.5, "ageMa": 0.09,
            "summary": "A 90,000-year-old bone fragment from Denisova Cave ('Denny', Slon et al. 2018 Nature) belonged to a direct first-generation hybrid girl with a Neanderthal mother and a Denisovan father!",
        },
        {
            "from": "erectus", "to": "denisova", "kind": "introgression",
            "label": "Super-Archaic Ghost → Denisovan (~1% · ~250 ka)", "percent": 1.0, "ageMa": 0.25,
            "summary": "Denisovan genomes harbor ~1% DNA from an even deeper-diverging 'super-archaic' Eurasian hominin (>1 Ma divergence — likely Homo erectus!).",
        },
        {
            "from": "ghost_w_africa", "to": "west_african", "kind": "introgression",
            "label": "African Ghost Archaic → West Africans (~4% · ~43 ka)", "percent": 4.0, "ageMa": 0.043,
            "summary": "Whole-genome modeling (Durvasula & Sankararaman 2020) revealed ~2–8% ancestry in West African populations from an unsampled archaic African hominin that split before Neanderthals!",
        },
        {
            "from": "bonobo", "to": "chimp", "kind": "introgression",
            "label": "Ancient Bonobo → Chimpanzee Gene Flow (~1% · ~350 ka)", "percent": 1.0, "ageMa": 0.35,
            "summary": "Central and eastern chimpanzees carry ~1% Bonobo DNA from ancient interbreeding episodes after the two apes separated across the Congo River (de Manuel et al. 2016 Science).",
        },
    ]

    viral_integrations = [
        {
            "id": "herv_frd", "name": "HERV-FRD (Syncytin-2)", "commonName": "Syncytin-2 ERV",
            "group": "Class I (Gammaretrovirus-like)",
            "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class I (Gamma-like)"],
            "kind": "retrovirus", "target": "simiiformes",
            "label": "Syncytin-2 Placenta (HERV-FRD · ~40 Ma)", "ageMa": 40.0,
            "summary": "Class I retroviral envelope protein captured ~40 Ma in ancestral monkeys & apes; fuses placental cells AND uses its viral immunosuppressive domain to protect the fetus from maternal rejection.",
        },
        {
            "id": "mer41", "name": "MER41 (Interferon Enhancer)", "commonName": "MER41 Immune ERV",
            "group": "Class I (Gammaretrovirus-like)",
            "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class I (Gamma-like)"],
            "kind": "retrovirus", "target": "simiiformes",
            "label": "MER41 Interferon Immune Network (~50 Ma)", "ageMa": 50.0,
            "summary": "Over 1,000 Class I MER41 retroviral LTRs wired interferon-gamma switches directly onto human innate immune genes like AIM2 (Chuong et al. 2016 Science).",
        },
        {
            "id": "the1b", "name": "THE1B (CRH Birth-Clock)", "commonName": "THE1B Retroelement",
            "group": "Class III (Spuma / MaLR)",
            "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class III (Spuma / MaLR)"],
            "kind": "retroelement", "target": "simiiformes",
            "label": "THE1B Human Birth-Clock Enhancer (~45 Ma)", "ageMa": 45.0,
            "summary": "A Class III MaLR retroelement (THE1B) inserted upstream of the CRH hormone gene, putting the timing of human labor and birth under placental control (Dunn-Fletcher et al. 2018 PLOS Biology)!",
        },
        {
            "id": "herv_w", "name": "HERV-W (Syncytin-1)", "commonName": "Syncytin-1 ERV",
            "group": "Class I (Gammaretrovirus-like)",
            "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class I (Gamma-like)"],
            "kind": "retrovirus", "target": "catarrhini",
            "label": "Syncytin-1 Placenta (HERV-W · ~28 Ma)", "ageMa": 28.0,
            "summary": "A Class I HERV-W retrovirus infected Old World primates ~28 Ma; its fusogenic envelope gene became human Syncytin-1, forming the seamless syncytiotrophoblast layer in every human placenta.",
        },
        {
            "id": "herv_e", "name": "HERV-E (AMY1 Salivary LTR)", "commonName": "Salivary Amylase ERV",
            "group": "Class I (Gammaretrovirus-like)",
            "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class I (Gamma-like)"],
            "kind": "retrovirus", "target": "catarrhini",
            "label": "AMY1 Salivary Starch Digestion (HERV-E · ~30 Ma)", "ageMa": 30.0,
            "summary": "A Class I HERV-E retroviral promoter turned pancreatic amylase ON in salivary glands ~30 Ma, letting apes & humans break down dietary starch right in their mouths!",
        },
        {
            "id": "alu_tbxt", "name": "AluY-TBXT (Tail-Loss Element)", "commonName": "Tail-Loss Alu",
            "group": "Non-LTR Retroelements (SINE)",
            "cladePath": ["Revtraviricetes", "Non-LTR (LINE/SINE)"],
            "kind": "retroelement", "target": "hominoidea",
            "label": "AluY-TBXT Ape Tail Loss (~25 Ma)", "ageMa": 25.0,
            "summary": "A single primate Alu SINE retrotransposon (mobilized by L1 reverse transcriptase) hopped into an intron of the TBXT developmental gene ~25 Ma (Xia et al. 2024 Nature), causing alternative splicing that eliminated the tail in all apes & humans!",
        },
        {
            "id": "herv_h", "name": "HERV-H (Stem-Cell Pluripotency)", "commonName": "HERV-H ERV",
            "group": "Class I (Gammaretrovirus-like)",
            "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class I (Gamma-like)"],
            "kind": "retrovirus", "target": "hominoidea",
            "label": "HERV-H Stem-Cell Pluripotency (~20 Ma)", "ageMa": 20.0,
            "summary": "Class I HERV-H retroviral transcripts act as essential 3D chromatin anchors and enhancers keeping human embryonic stem cells pluripotent (Zhang et al. 2019 Nature Genetics).",
        },
        {
            "id": "erv9", "name": "ERV9 (Testicular p63 Guard)", "commonName": "ERV9 Germline ERV",
            "group": "Class I (Gammaretrovirus-like)",
            "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class I (Gamma-like)"],
            "kind": "retrovirus", "target": "hominidae",
            "label": "ERV9 Germline Tumor Guard (~15 Ma)", "ageMa": 15.0,
            "summary": "A Class I ERV9 retroviral promoter integrated upstream of TP63 in Great Apes ~15 Ma, driving a specialized testicular guardian (GTAp63) that eliminates DNA-damaged sperm cells!",
        },
        {
            "id": "herv_k", "name": "HERV-K (HML-2 Embryo Shield)", "commonName": "HERV-K Embryo ERV",
            "group": "Class II (Betaretrovirus-like)",
            "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class II (Beta-like)"],
            "kind": "retrovirus", "target": "sapiens",
            "label": "HERV-K 8-Cell Embryo Antiviral Shield (~2 Ma)", "percent": 8.0, "ageMa": 2.0,
            "summary": "Human-specific Class II (Betaretrovirus-like) HERV-K (HML-2) retroviruses wake up inside 8-cell human embryos (Grow et al. 2015 Nature), producing viral Rec proteins that activate IFITM1 to block live viral infections!",
        },
        # Iconic primate-relevant exogenous viruses fleshing out the Retrovirus Tree
        {
            "id": "hiv1", "name": "HIV-1 (Lentivirus)", "commonName": "Human Immunodeficiency Virus 1",
            "group": "Lentivirus",
            "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Lentivirus"],
            "kind": "retrovirus", "target": None,
            "label": "HIV-1 — Exogenous Human Lentivirus", "ageMa": None,
            "summary": "HIV-1 crossed into humans from chimpanzee SIVcpz in the early 20th century. Unlike HERVs, HIV-1 infects somatic immune cells rather than integrating permanently into germline DNA.",
        },
        {
            "id": "sivcpz", "name": "SIVcpz (Chimpanzee Lentivirus)", "commonName": "Chimpanzee SIV",
            "group": "Lentivirus",
            "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Lentivirus"],
            "kind": "retrovirus", "target": None,
            "label": "SIVcpz — Chimpanzee Ancestor of HIV-1", "ageMa": None,
            "summary": "Chimpanzee Simian Immunodeficiency Virus (SIVcpz) arose itself as a recombinant of two monkey SIV lineages (red-capped mangabey + greater spot-nosed monkey) before jumping to humans and gorillas!",
        },
        {
            "id": "htlv1", "name": "HTLV-1 (Deltaretrovirus)", "commonName": "Human T-Lymphotropic Virus 1",
            "group": "Deltaretrovirus",
            "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Deltaretrovirus"],
            "kind": "retrovirus", "target": None,
            "label": "HTLV-1 — First Human Retrovirus Discovered (1980)", "ageMa": None,
            "summary": "Discovered in 1980, HTLV-1 is an exogenous human Deltaretrovirus whose genetic strains trace ancient human dispersals out of Africa and across the Pacific.",
        },
        {
            "id": "sfv", "name": "SFV (Simian Foamy Virus)", "commonName": "Simian Foamy Virus",
            "group": "Class III (Spuma / MaLR)",
            "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class III (Spuma / MaLR)"],
            "kind": "retrovirus", "target": None,
            "label": "Simian Foamy Virus — Primate Co-Evolving Retrovirus", "ageMa": None,
            "summary": "Simian Foamy Viruses have co-speciated in lockstep with Old World monkeys, New World monkeys, and apes for >40 million years without causing disease.",
        },
        {
            "id": "hbv", "name": "HBV (Hepatitis B Virus)", "commonName": "Hepatitis B Virus",
            "group": "Hepadnaviridae",
            "cladePath": ["Revtraviricetes", "Blubervirales", "Hepadnaviridae"],
            "kind": "retrovirus", "target": None,
            "label": "Hepatitis B Virus — Reverse-Transcribing DNA Virus", "ageMa": None,
            "summary": "Hepatitis B Virus (Order Blubervirales) infects humans and great apes worldwide using a reverse transcriptase homologous to retroviruses.",
        },
    ]

    alt_topologies = [
        {
            "node": "homininae", "primaryPct": 70,
            "summary": "Rapid African Great Ape split (~9 → 6.5 Ma): ~70% of human genomic loci group Human+Chimp, ~15% group Human+Gorilla, and ~15% group Chimp+Gorilla via Incomplete Lineage Sorting!",
            "alternatives": [
                {"from": "sapiens", "to": "w_gorilla", "pct": 15, "label": "15% loci: Human + Gorilla sister (ILS)"},
                {"from": "chimp", "to": "w_gorilla", "pct": 15, "label": "15% loci: Chimp + Gorilla sister (ILS)"},
            ],
        },
        {
            "node": "crown_homo", "primaryPct": 78,
            "summary": "Across ~650 ka Crown Homo divergence, ~22% of loci sort discordantly between Modern Humans, Neanderthals & Denisovans even before post-split interbreeding!",
            "alternatives": [
                {"from": "sapiens", "to": "neanderthal", "pct": 11, "label": "11% loci: Modern Human + Neanderthal (ILS)"},
                {"from": "sapiens", "to": "denisova", "pct": 11, "label": "11% loci: Modern Human + Denisovan (ILS)"},
            ],
        },
        {
            "node": "hominini", "primaryPct": 94,
            "summary": "Around ~3% of the human genome is asymmetrically closer to either Chimpanzee or Bonobo due to ancestral Pan population polymorphism (Prüfer et al. 2012 Nature).",
            "alternatives": [
                {"from": "sapiens", "to": "bonobo", "pct": 3, "label": "3% loci: Human + Bonobo asymmetric ILS"},
                {"from": "sapiens", "to": "chimp", "pct": 3, "label": "3% loci: Human + Chimp asymmetric ILS"},
            ],
        },
        {
            "node": "hominidae", "primaryPct": 84,
            "summary": "Even at the ~15.5 Ma Orangutan split, ~16% of genomic regions show deep coalescent discordance across Great Apes.",
            "alternatives": [
                {"from": "sumatran_orang", "to": "w_gorilla", "pct": 8, "label": "8% loci: Orangutan + Gorilla deep ILS"},
                {"from": "sumatran_orang", "to": "sapiens", "pct": 8, "label": "8% loci: Orangutan + Human deep ILS"},
            ],
        },
    ]

    tb.write("web/public/data/phylogenomics-hominins.fractal.json", reticulations, [], alt_topologies, viral_integrations, default_viral_mode="companionTree")


# =============================================================================
# DATASET 2: 363-BIRD (STILLER 2024) & ZOONOMIA 240-MAMMAL RAPID RADIATIONS
# =============================================================================
def build_amniotes_radiation():
    palette = [
        "#d946ef",  # 0: Animal Retroviruses & Jumping Transposons
        "#22c55e",  # 1: Reptiles & Amphibians
        "#38bdf8",  # 2: Palaeognathae, Waterfowl & Neoaves Birds
        "#60a5fa",  # 3: Telluraves Landbirds
        "#fb923c",  # 4: Monotremes, Marsupials & Atlantogenata
        "#34d399",  # 5: Laurasiatheria Mammals
        "#a78bfa",  # 6: Euarchontoglires (Rodents, Rabbits & Primates)
    ]
    tb = PhyloGenomicBuilder(
        "363-Bird & Zoonomia Mammalian Rapid Radiations",
        "Stiller et al. 2024 (Nature 363-Bird) + Zoonomia 240-Mammal Phylogenomics & Convergent ERVs",
        palette,
    )

    tb.add("root", "Tetrapoda", None, "superclass", 1, 355.0, 98,
           "355 Ma land-vertebrate phylogenome showcasing the K-Pg rapid radiations of Birds & Mammals plus 7 independent Syncytin retroviruses!",
           "Tetrapods")

    # Amphibian Outgroup (with WGD!)
    tb.add("amphibia", "Amphibia (WGD Outgroup)", "root", "class", 1, 210.0, 99, "Frogs & salamanders", "Amphibians")
    tb.add("xenopus_l", "Xenopus laevis", "amphibia", "species", 1, 0.0, 99,
           "3.1 Gb African Clawed Frog — classic allotetraploid Whole-Genome Duplication (~18 Ma) from two extinct frog species!", "African Clawed Frog")
    tb.add("axolotl", "Ambystoma mexicanum", "amphibia", "species", 1, 0.0, 99,
           "32 Gb Axolotl genome — 10× human size packed with LTR retroelements", "Axolotl")

    # SAUROPSIDA & 363-BIRD PHYLOGENOME (Stiller et al. 2024 Nature)
    tb.add("sauropsida", "Sauropsida (Reptiles & 363-Bird Phylogenome)", "root", "clade", 1, 280.0, 98,
           "Reptiles and compact-genome (~1.1 Gb) avian dinosaurs", "Reptiles & Birds")
    tb.add("squamata", "Squamata (Lizards & Snakes)", "sauropsida", "order", 1, 195.0, 98,
           "Source of horizontal BovB retrotransposons & independent lizard retroviral placentas", "Lizards & Snakes")
    tb.add("anolis", "Anolis carolinensis", "squamata", "species", 1, 0.0, 99, "1.8 Gb Green Anole — recipient of Space Invaders (SPIN) horizontal transposon!", "Green Anole")
    tb.add("mabuya", "Mabuya unimarginata", "squamata", "species", 1, 0.0, 98, "Live-bearing skink with retroviral Syncytin-Mab1 placenta", "Mabuya Skink")
    tb.add("python", "Python bivittatus", "squamata", "species", 1, 0.0, 99, "1.4 Gb Burmese Python — rich in BovB retroelements carried horizontally to cattle via ticks!", "Burmese Python")

    tb.add("aves", "Aves (363-Bird Phylogenome)", "sauropsida", "class", 2, 100.0, 99,
           "Stiller et al. 2024 (Nature): 363 whole bird genomes (~1.0–1.3 Gb) exposing massive K-Pg ILS!", "Modern Birds")
    tb.add("palaeognathae", "Palaeognathae (Ostriches & Kiwis)", "aves", "infraclass", 2, 78.0, 96, "Flightless ratites & tinamous", "Ostriches & Kiwis")
    tb.add("ostrich", "Struthio camelus", "palaeognathae", "species", 2, 0.0, 99, "1.2 Gb Common Ostrich", "Ostrich")
    tb.add("kiwi", "Apteryx mantelli", "palaeognathae", "species", 2, 0.0, 98, "1.6 Gb North Island Brown Kiwi", "Brown Kiwi")

    tb.add("galloanserae", "Galloanserae (Fowl & Waterfowl)", "aves", "superorder", 2, 74.0, 99, "Chickens, ducks & geese", "Fowl & Waterfowl")
    tb.add("chicken", "Gallus gallus", "galloanserae", "species", 2, 0.0, 99, "1.06 Gb Chicken", "Chicken")
    tb.add("mallard", "Anas platyrhynchos", "galloanserae", "species", 2, 0.0, 99, "1.1 Gb Mallard Duck — rampant waterfowl hybridization!", "Mallard Duck")

    # NEOAVES RAPID K-PG RADIATION (gCF ~36% -> Bare glowing bark!)
    tb.add("neoaves", "Neoaves (K-Pg Rapid Bird Radiation)", "aves", "clade", 2, 66.0, 36,
           "Stiller et al. 2024 (Nature): Right after the 66 Ma asteroid impact, 95% of bird species exploded so fast that gCF drops to ~36%!",
           "Neoaves (K-Pg Burst)")
    tb.add("mirandornithes", "Mirandornithes (Flamingos & Grebes)", "neoaves", "clade", 2, 58.0, 52, "Ancient chromosome-inversion discordance in Neoaves", "Flamingos & Grebes")
    tb.add("flamingo", "Phoenicopterus ruber", "mirandornithes", "species", 2, 0.0, 98, "1.1 Gb American Flamingo", "Flamingo")
    tb.add("pigeon", "Columba livia", "neoaves", "species", 2, 0.0, 97, "1.1 Gb Rock Pigeon (Columbaves)", "Rock Pigeon")
    tb.add("hummingbird", "Calypte anna", "neoaves", "species", 2, 0.0, 96, "1.06 Gb Anna's Hummingbird (Strisores)", "Anna's Hummingbird")

    tb.add("elementaves", "Elementaves & Waterbirds (Stiller 2024)", "neoaves", "clade", 2, 63.0, 40,
           "Newly discovered 2024 phylogenomic clade uniting penguins, pelicans, cranes & shorebirds (gCF ~40%!)", "Waterbirds & Penguins")
    tb.add("penguin", "Aptenodytes forsteri", "elementaves", "species", 2, 0.0, 98, "1.26 Gb Emperor Penguin", "Emperor Penguin")
    tb.add("albatross", "Diomedea exulans", "elementaves", "species", 2, 0.0, 98, "1.2 Gb Wandering Albatross", "Wandering Albatross")
    tb.add("crane", "Grus americana", "elementaves", "species", 2, 0.0, 97, "1.2 Gb Whooping Crane", "Whooping Crane")

    tb.add("telluraves", "Telluraves (Core Landbirds Radiation)", "neoaves", "clade", 3, 62.0, 46,
           "Eagles, owls, parrots, falcons & songbirds — severe rapid-radiation ILS (gCF ~46%)!", "Core Landbirds")
    tb.add("eagle", "Haliaeetus leucocephalus", "telluraves", "species", 3, 0.0, 99, "1.2 Gb Bald Eagle", "Bald Eagle")
    tb.add("owl", "Tyto alba", "telluraves", "species", 3, 0.0, 98, "1.2 Gb Barn Owl", "Barn Owl")
    tb.add("falcon", "Falco peregrinus", "telluraves", "species", 3, 0.0, 99, "1.2 Gb Peregrine Falcon — closer to Parrots than to Eagles!", "Peregrine Falcon")
    tb.add("parrot", "Melopsittacus undulatus", "telluraves", "species", 3, 0.0, 99, "1.1 Gb Budgerigar Parrot — convergent vocal learning with humans & hummingbirds", "Budgerigar Parrot")
    tb.add("passeriformes", "Passeriformes (Songbirds)", "telluraves", "order", 3, 47.0, 99, "Over 6,000 songbird species", "Songbirds")
    tb.add("crow", "Corvus brachyrhynchos", "passeriformes", "species", 3, 0.0, 99, "1.09 Gb American Crow", "American Crow")
    tb.add("zebra_finch", "Taeniopygia guttata", "passeriformes", "species", 3, 0.0, 99, "1.05 Gb Zebra Finch — carries a germline-restricted chromosome!", "Zebra Finch")
    tb.add("medium_finch", "Geospiza fortis", "passeriformes", "species", 3, 0.0, 97, "Darwin's Medium Ground Finch — famous beak-shape ALX1 adaptive introgression!", "Darwin's Ground Finch")
    tb.add("cactus_finch", "Geospiza scandens", "passeriformes", "species", 3, 0.0, 97, "Darwin's Cactus Finch — hybridizes with Ground Finches during El Niño droughts!", "Darwin's Cactus Finch")

    # MAMMALIA (ZOONOMIA 240 WHOLE GENOMES!)
    tb.add("mammalia", "Mammalia (Zoonomia 240-Genome Project)", "root", "class", 4, 180.0, 99,
           "240 whole placental genomes (Zoonomia 2023 Science) mapping conserved DNA & rapid Cretaceous/K-Pg radiations!", "Mammals")
    tb.add("platypus", "Ornithorhynchus anatinus", "mammalia", "species", 4, 0.0, 99, "1.9 Gb Platypus — 10 sex chromosomes", "Platypus")
    tb.add("marsupialia", "Marsupialia", "mammalia", "infraclass", 4, 82.0, 99, "Pouched mammals", "Marsupials")
    tb.add("opossum", "Monodelphis domestica", "marsupialia", "species", 4, 0.0, 99, "3.6 Gb Gray Short-Tailed Opossum — hit by SPIN horizontal transposon!", "Opossum")
    tb.add("koala", "Phascolarctos cinereus", "marsupialia", "species", 4, 0.0, 99, "3.2 Gb Koala — actively being invaded by KoRV retrovirus today!", "Koala")

    # PLACENTALIA RAPID RADIATION (gCF ~44% -> Bare glowing bark!)
    tb.add("placentalia", "Placentalia (Zoonomia Rapid Root)", "mammalia", "infraclass", 4, 100.0, 44,
           "Three placental superorders diverged within a few million years — Zoonomia reveals ~44% gCF and massive ILS!", "Placental Mammals")
    tb.add("atlantogenata", "Atlantogenata (Afrotheria & Xenarthra)", "placentalia", "magnorder", 4, 94.0, 52,
           "African elephants, tenrecs & South American armadillos/sloths (gCF ~52%)", "Elephants, Tenrecs & Sloths")
    tb.add("elephant", "Loxodonta africana", "atlantogenata", "species", 4, 0.0, 99, "3.2 Gb African Elephant — 20 copies of TP53 cancer suppressor", "African Elephant")
    tb.add("tenrec", "Echinops telfairi", "atlantogenata", "species", 4, 0.0, 98, "Lesser Hedgehog Tenrec — independently captured Syncytin-Ten1 AND SPIN transposon!", "Madagascar Tenrec")
    tb.add("armadillo", "Dasypus novemcinctus", "atlantogenata", "species", 4, 0.0, 98, "3.6 Gb Nine-Banded Armadillo", "Armadillo")
    tb.add("sloth", "Choloepus didactylus", "atlantogenata", "species", 4, 0.0, 98, "Two-Toed Sloth", "Two-Toed Sloth")

    tb.add("boreoeutheria", "Boreoeutheria", "placentalia", "magnorder", 5, 92.0, 62,
           "Northern placental mammals (Laurasiatheria + Euarchontoglires)", "Boreoeutheria")

    # LAURASIATHERIA RAPID RADIATION (gCF ~48% -> Bare glowing bark!)
    tb.add("laurasiatheria", "Laurasiatheria (Rapid Superorder Burst)", "boreoeutheria", "superorder", 5, 82.0, 48,
           "Bats, carnivores, horses, whales & cattle exploded rapidly — classic phylogenomic conflict (gCF ~48%)!", "Laurasiatheria")
    tb.add("bat", "Myotis lucifugus", "laurasiatheria", "species", 5, 0.0, 98, "2.0 Gb Little Brown Bat — dampened inflammasome tolerates viruses", "Little Brown Bat")
    tb.add("horse", "Equus caballus", "laurasiatheria", "species", 5, 0.0, 99, "2.5 Gb Horse (Perissodactyla)", "Horse")

    tb.add("carnivora", "Carnivora (Syncytin-Car1)", "laurasiatheria", "order", 5, 58.0, 98,
           "Captured oldest intact mammalian Syncytin-Car1 (~60 Ma); rampant canid & bear introgression", "Carnivores")
    tb.add("wolf", "Canis lupus", "carnivora", "species", 5, 0.0, 98, "2.4 Gb Gray Wolf", "Gray Wolf")
    tb.add("coyote", "Canis latrans", "carnivora", "species", 5, 0.0, 98, "Coyote — interbreeds extensively with Gray Wolves across North America", "Coyote")
    tb.add("brown_bear", "Ursus arctos", "carnivora", "species", 5, 0.0, 98, "Brown / Grizzly Bear — carries ~2–9% Polar Bear introgression!", "Brown Bear")
    tb.add("polar_bear", "Ursus maritimus", "carnivora", "species", 5, 0.0, 98, "Polar Bear — split rapidly from Brown Bears ~400 ka with repeated Arctic gene flow", "Polar Bear")
    tb.add("cat", "Felis catus", "carnivora", "species", 5, 0.0, 99, "2.5 Gb Domestic Cat", "Domestic Cat")

    tb.add("cetartiodactyla", "Cetartiodactyla (Whales & Ruminants)", "laurasiatheria", "order", 5, 64.0, 96, "Whales, dolphins, cattle & sheep", "Whales & Ruminants")
    tb.add("dolphin", "Tursiops truncatus", "cetartiodactyla", "species", 5, 0.0, 99, "2.4 Gb Bottlenose Dolphin", "Bottlenose Dolphin")
    tb.add("ruminantia", "Ruminantia (Syncytin-Rum1)", "cetartiodactyla", "suborder", 5, 32.0, 99,
           "Captured retroviral Syncytin-Rum1 (~30 Ma) + huge BovB horizontal retroelement expansion!", "Ruminants")
    tb.add("cow", "Bos taurus", "ruminantia", "species", 5, 0.0, 99, "2.7 Gb Cattle — ~25% of genome from horizontal snake/tick BovB retroelements!", "Cattle")
    tb.add("sheep", "Ovis aries", "ruminantia", "species", 5, 0.0, 99, "2.6 Gb Sheep — carries protective enJSRV endogenous retrovirus", "Sheep")

    tb.add("euarchontoglires", "Euarchontoglires (Rodents, Rabbits & Primates)", "boreoeutheria", "superorder", 6, 86.0, 74,
           "Rodents, lagomorphs & primates — three independent Syncytin captures!", "Rodents, Rabbits & Primates")
    tb.add("rabbit", "Oryctolagus cuniculus", "euarchontoglires", "species", 6, 0.0, 99,
           "2.7 Gb European Rabbit — independently domesticated retroviral Syncytin-Ory1 (~15 Ma)!", "European Rabbit")
    tb.add("rodentia", "Rodentia", "euarchontoglires", "order", 6, 68.0, 98, "Fastest-evolving mammalian molecular clocks", "Rodents")
    tb.add("mouse", "Mus musculus", "rodentia", "species", 6, 0.0, 99, "2.7 Gb House Mouse — Syncytin-A/B retroviral placenta", "House Mouse")
    tb.add("viscacha_rat", "Tympanoctomys barrerae", "rodentia", "species", 6, 0.0, 98,
           "Red Viscacha Rat — famous mammal with 102 chromosomes (~8.4 Gb, giant tetraploid-like genome expansion)!", "Red Viscacha Rat")
    tb.add("primates", "Primates (Syncytin-1 & 2)", "euarchontoglires", "order", 6, 72.0, 99, "Bushbabies, monkeys, apes & humans", "Primates")
    tb.add("bushbaby", "Otolemur garnettii", "primates", "species", 6, 0.0, 99, "Greater Bushbaby — recipient of Space Invaders (SPIN) horizontal transposon!", "Greater Bushbaby")
    tb.add("human", "Homo sapiens", "primates", "species", 6, 0.0, 99, "3.1 Gb Modern Human — Zoonomia conserved-element benchmark (~8% ERVs)", "Modern Human")

    reticulations = [
        # Cellular-to-Cellular Horizontal Gene Transfer & Adaptive Introgression
        {"from": "python", "to": "cow", "kind": "hgt", "label": "BovB Snake→Tick→Cow Jump (~25% DNA!)", "percent": 25.0, "ageMa": 35.0,
         "summary": "Blood-feeding ticks vectored the BovB retrotransposon horizontally from snakes/lizards into ancestral ruminants — today ~25% of the entire cow genome descends from this horizontal jump!"},
        {"from": "polar_bear", "to": "brown_bear", "kind": "introgression", "label": "Polar → Brown Bear Introgression (~6% Arctic DNA)", "percent": 6.0, "ageMa": 0.12,
         "summary": "Repeated Pleistocene hybridization infused ~2–9% Polar Bear ancestry into Alaskan ABC-Island & Irish Brown Bears (Cahill et al. 2015 PNAS)."},
        {"from": "coyote", "to": "wolf", "kind": "introgression", "label": "Coyote ↔ Wolf Introgression (~10–25%)", "percent": 15.0, "ageMa": 0.02,
         "summary": "Extensive North American wolf–coyote admixture shaped Eastern Wolves and Great Lakes wolves."},
        {"from": "cactus_finch", "to": "medium_finch", "kind": "introgression", "label": "Darwin's Finch Beak Gene (ALX1/HMGA2)", "percent": 5.0, "ageMa": 0.01,
         "summary": "Hybridization among Galápagos Darwin's finches transfers beak-shape genes (ALX1, HMGA2) directly between species within a single drought generation (Lamichhaney et al. 2015 Nature)!"},
    ]

    viral_integrations = [
        {"id": "sync_prim", "name": "HERV-W/FRD (Primate Syncytins)", "commonName": "Primate Syncytin ERVs",
         "group": "Class I (Gammaretrovirus-like)",
         "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class I (Gamma-like)"],
         "kind": "retrovirus", "target": "primates",
         "label": "Primate Syncytin-1 & 2 (HERV-W/FRD)", "ageMa": 40.0,
         "summary": "Primates captured Class I retroviruses HERV-FRD (~40 Ma) and HERV-W (~28 Ma) to fuse placental trophoblast cells."},
        {"id": "sync_rod", "name": "Syncytin-A/B (Rodent ERVs)", "commonName": "Rodent Syncytin ERVs",
         "group": "Class I (Gammaretrovirus-like)",
         "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class I (Gamma-like)"],
         "kind": "retrovirus", "target": "mouse",
         "label": "Rodent Syncytin-A & B (~20 Ma)", "ageMa": 20.0,
         "summary": "Mice & rats independently hijacked two different Class I retroviruses ~20 Ma for identical placental cell fusion."},
        {"id": "sync_ory", "name": "Syncytin-Ory1 (Rabbit ERV)", "commonName": "Rabbit Syncytin ERV",
         "group": "Class I (Gammaretrovirus-like)",
         "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class I (Gamma-like)"],
         "kind": "retrovirus", "target": "rabbit",
         "label": "Rabbit Syncytin-Ory1 (~15 Ma)", "ageMa": 15.0,
         "summary": "Rabbits & hares captured yet another distinct Class I retrovirus (Syncytin-Ory1, Heidmann et al. 2009) to build their placenta!"},
        {"id": "sync_car", "name": "Syncytin-Car1 (Carnivore ERV)", "commonName": "Carnivore Syncytin ERV",
         "group": "Class I (Gammaretrovirus-like)",
         "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class I (Gamma-like)"],
         "kind": "retrovirus", "target": "carnivora",
         "label": "Carnivore Syncytin-Car1 (~60 Ma)", "ageMa": 60.0,
         "summary": "Dogs, cats, bears & seals share Syncytin-Car1 — the oldest intact mammalian Class I retroviral placenta gene known."},
        {"id": "sync_rum", "name": "Syncytin-Rum1 (Ruminant ERV)", "commonName": "Ruminant Syncytin ERV",
         "group": "Class I (Gammaretrovirus-like)",
         "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class I (Gamma-like)"],
         "kind": "retrovirus", "target": "ruminantia",
         "label": "Ruminant Syncytin-Rum1 (~30 Ma)", "ageMa": 30.0,
         "summary": "Cattle, sheep & deer independently domesticated Syncytin-Rum1 to fuse binucleate placental cells."},
        {"id": "sync_ten", "name": "Syncytin-Ten1 (Tenrec ERV)", "commonName": "Tenrec Syncytin ERV",
         "group": "Class I (Gammaretrovirus-like)",
         "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class I (Gamma-like)"],
         "kind": "retrovirus", "target": "tenrec",
         "label": "Tenrec Syncytin-Ten1 (~25 Ma)", "ageMa": 25.0,
         "summary": "Madagascar tenrecs (Afrotheria) independently captured their own unique Class I placental retrovirus (Cornelis et al. 2014)!"},
        {"id": "sync_mab", "name": "Syncytin-Mab1 (Skink ERV)", "commonName": "Lizard Syncytin ERV",
         "group": "Class I (Gammaretrovirus-like)",
         "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class I (Gamma-like)"],
         "kind": "retrovirus", "target": "mabuya",
         "label": "Lizard Syncytin-Mab1 (~25 Ma)", "ageMa": 25.0,
         "summary": "Live-bearing Mabuya skinks prove even reptiles independently domesticated Class I retroviral envelope proteins for placentas!"},
        {"id": "korv", "name": "KoRV (Live Koala Retrovirus)", "commonName": "Live Koala ERV",
         "group": "Live Gammaretroviruses",
         "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Gammaretrovirus (Live)"],
         "kind": "retrovirus", "target": "koala",
         "label": "KoRV Live Germline Invasion (Today!)", "ageMa": 0.05,
         "summary": "Koala Retrovirus (a live Gammaretrovirus) is endogenizing in real time across Australian koala populations right now."},
        {"id": "spin_bushbaby", "name": "SPIN DNA Transposon (Bushbaby)", "commonName": "Space Invaders DNA Transposon",
         "group": "Class II DNA Transposons", "cladePath": [], "kind": "dnaTransposon", "target": "bushbaby",
         "label": "Space Invaders (SPIN) → Bushbaby (~30 Ma)", "ageMa": 30.0,
         "summary": "The 'Space Invaders' Class II cut-and-paste DNA transposon (Pace et al. 2008 PNAS — unrelated to retroviruses!) jumped horizontally into bushbabies, tenrecs, opossums, lizards & frogs within the same narrow window ~30 Ma!"},
        {"id": "spin_tenrec", "name": "SPIN DNA Transposon (Tenrec)", "commonName": "Space Invaders DNA Transposon",
         "group": "Class II DNA Transposons", "cladePath": [], "kind": "dnaTransposon", "target": "tenrec",
         "label": "Space Invaders (SPIN) → Tenrec (~30 Ma)", "ageMa": 30.0,
         "summary": "Identical 96%-matching copies of the SPIN DNA transposon landed in Madagascar tenrecs & African bushbabies despite >95 Ma of evolutionary separation!"},
        {"id": "spin_anolis", "name": "SPIN DNA Transposon (Green Anole)", "commonName": "Space Invaders DNA Transposon",
         "group": "Class II DNA Transposons", "cladePath": [], "kind": "dnaTransposon", "target": "anolis",
         "label": "Space Invaders (SPIN) → Green Anole (~30 Ma)", "ageMa": 30.0,
         "summary": "The exact same SPIN Class II DNA transposon even crossed between mammals and reptiles (Green Anole lizard), likely carried by poxviruses or parasites!"},
        # Iconic vertebrate exogenous retroviruses fleshing out the Retrovirus Tree
        {"id": "rsv", "name": "RSV (Rous Sarcoma Virus)", "commonName": "Rous Sarcoma Virus",
         "group": "Alpharetrovirus",
         "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Alpharetrovirus"],
         "kind": "retrovirus", "target": None,
         "label": "Rous Sarcoma Virus — Avian Alpharetrovirus (1911)", "ageMa": None,
         "summary": "First cancer-causing virus ever discovered (Peyton Rous, 1911) and cornerstone of the discovery of reverse transcriptase and cellular oncogenes (v-src) in birds."},
        {"id": "hiv1", "name": "HIV-1 (Lentivirus)", "commonName": "Human Immunodeficiency Virus 1",
         "group": "Lentivirus",
         "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Lentivirus"],
         "kind": "retrovirus", "target": None,
         "label": "HIV-1 — Exogenous Primate Lentivirus", "ageMa": None,
         "summary": "Human Immunodeficiency Virus 1 — exogenous lentivirus that jumped from chimpanzees into humans in early 20th-century Central Africa."},
        {"id": "fiv", "name": "FIV (Feline Lentivirus)", "commonName": "Feline Immunodeficiency Virus",
         "group": "Lentivirus",
         "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Lentivirus"],
         "kind": "retrovirus", "target": None,
         "label": "FIV — Carnivore & Cat Lentivirus", "ageMa": None,
         "summary": "Feline Immunodeficiency Virus circulates widely in domestic cats, lions, and pumas, serving as a major evolutionary model of lentivirus–host adaptation."},
        {"id": "mlv", "name": "MLV (Murine Leukemia Virus)", "commonName": "Murine Leukemia Virus",
         "group": "Class I (Gammaretrovirus-like)",
         "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class I (Gamma-like)"],
         "kind": "retrovirus", "target": None,
         "label": "MLV — Murine Gammaretrovirus", "ageMa": None,
         "summary": "Murine Leukemia Virus is the classic rodent Gammaretrovirus closely related to KoRV and the ancient retroviruses that donated mammalian Syncytins."},
        {"id": "mmtv", "name": "MMTV (Betaretrovirus)", "commonName": "Mouse Mammary Tumor Virus",
         "group": "Class II (Betaretrovirus-like)",
         "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class II (Beta-like)"],
         "kind": "retrovirus", "target": None,
         "label": "MMTV — Rodent Betaretrovirus", "ageMa": None,
         "summary": "Milk-transmitted rodent Betaretrovirus closely related to HERV-K and sheep enJSRV."},
        {"id": "hbv", "name": "HBV (Hepatitis B Virus)", "commonName": "Hepatitis B Virus",
         "group": "Hepadnaviridae",
         "cladePath": ["Revtraviricetes", "Blubervirales", "Hepadnaviridae"],
         "kind": "retrovirus", "target": None,
         "label": "Hepatitis B Virus — Vertebrate Hepadnavirus", "ageMa": None,
         "summary": "Hepatitis B Virus and its avian/reptilian hepadnavirus cousins replicate compact DNA genomes via a Revtraviricetes reverse transcriptase."},
    ]

    wgd_events = [
        {"node": "xenopus_l", "label": "Xenopus Allotetraploid WGD (~18 Ma)", "ageMa": 18.0,
         "summary": "Two extinct frog species hybridized ~18 Ma and doubled their combined genome (Session et al. 2016 Nature), leaving Xenopus laevis with asymmetric L and S subgenomes!"},
        {"node": "viscacha_rat", "label": "Red Viscacha Rat 102-Chr Genome Expansion", "ageMa": 6.0,
         "summary": "Tympanoctomys barrerae possesses 102 chromosomes and an ~8.4 Gb genome — the largest chromosome count and genome duplication/expansion among mammals!"},
    ]

    alt_topologies = [
        {
            "node": "neoaves", "primaryPct": 36,
            "summary": "Post-asteroid K-Pg burst (Stiller et al. 2024 Nature): Modern bird lineages radiated in <2 Myr so 64% of gene trees conflict across Flamingos, Pigeons, Hummingbirds, Penguins & Landbirds!",
            "alternatives": [
                {"from": "hummingbird", "to": "penguin", "pct": 33, "label": "33% loci: Alternative Neoaves rapid-radiation fork"},
                {"from": "flamingo", "to": "telluraves", "pct": 31, "label": "31% loci: Alternative Mirandornithes–Landbird fork"},
            ],
        },
        {
            "node": "telluraves", "primaryPct": 46,
            "summary": "Core Landbird rapid radiation (62 Ma): Owls, Eagles, Falcons & Songbirds show heavy ILS across >50% of whole-genome loci.",
            "alternatives": [
                {"from": "owl", "to": "eagle", "pct": 29, "label": "29% loci: Owl + Eagle Afroaves grouping"},
                {"from": "owl", "to": "falcon", "pct": 25, "label": "25% loci: Owl + Falcon alternative ILS"},
            ],
        },
        {
            "node": "placentalia", "primaryPct": 44,
            "summary": "Zoonomia 240-genome placental root (~100 Ma): ~44% support Atlantogenata, ~31% support Epitheria (Afrotheria+Boreoeutheria), and ~25% support Exafroplacentalia (Xenarthra+Boreoeutheria).",
            "alternatives": [
                {"from": "elephant", "to": "boreoeutheria", "pct": 31, "label": "31% loci: Epitheria (Afrotheria + Boreoeutheria)"},
                {"from": "armadillo", "to": "boreoeutheria", "pct": 25, "label": "25% loci: Exafroplacentalia (Xenarthra + Boreoeutheria)"},
            ],
        },
        {
            "node": "laurasiatheria", "primaryPct": 48,
            "summary": "Laurasiatheria rapid burst (~82 Ma): Bats, Horses, Carnivores & Whales/Ruminants have ~52% gene-tree conflict (Pegasoferae vs Scrotifera vs Zooamata).",
            "alternatives": [
                {"from": "bat", "to": "horse", "pct": 27, "label": "27% loci: Pegasoferae (Bats + Horses + Carnivores)"},
                {"from": "horse", "to": "cetartiodactyla", "pct": 25, "label": "25% loci: Euungulata (Horses + Whales/Cattle)"},
            ],
        },
    ]

    tb.write("web/public/data/phylogenomics-amniotes.fractal.json", reticulations, wgd_events, alt_topologies, viral_integrations, default_viral_mode="companionTree")


# =============================================================================
# DATASET 3: HYBRID SPECIATION, POLYPLOIDY & RETICULATION NETWORK
# =============================================================================
def build_hybrids_network():
    palette = [
        "#22c55e",  # 0: Citrus Fruits Hybrid Web
        "#eab308",  # 1: Polyploid Crops (Wheat, Coffee, Cotton, Brassica)
        "#facc15",  # 2: Brewing & Hybrid Yeasts
        "#ec4899",  # 3: Heliconius Butterflies (Mimicry & Hybrid Speciation)
        "#38bdf8",  # 4: Cichlids & Salmonid WGDs
        "#fb923c",  # 5: Big Cats (Panthera) & Canids/Bears
    ]
    tb = PhyloGenomicBuilder(
        "Hybrid Speciation, Polyploidy & Reticulation Network",
        "Classic Whole-Genome Hybrid & Polyploid Phylogenomics (Citrus, Wheat, Heliconius, Big Cats & Canids)",
        palette,
    )

    tb.add("root", "Eukaryotic Hybrid & Polyploid Genomes", None, "domain", 0, 1500.0, 97,
           "Where two branches visibly fuse into one! Iconic examples of hybrid speciation, polyploid crops & adaptive introgression.",
           "Hybrid & Polyploid Genomes")

    # 1. PLANTS: CITRUS HYBRID WEB + POLYPLOID CROPS (Wu et al. 2018 Nature + Crop WGDs)
    tb.add("plants", "Angiospermae (Polyploid & Hybrid Plants)", "root", "clade", 0, 192.0, 96,
           "Ancestral ε/ζ Whole-Genome Duplications + rampant hybridization created nearly all our modern fruits & grains!", "Flowering Plants")

    # 1A. Citrus (Wu et al. 2018 Nature!)
    tb.add("citrus", "Citrus (Wu et al. 2018 Hybrid Network)", "plants", "genus", 0, 8.0, 68,
           "Almost EVERY grocery-store citrus fruit is an interspecies hybrid of three ancestral species: Pomelo, Mandarin & Citron!", "Citrus Fruits")
    tb.add("pomelo", "Citrus maxima (Pomelo)", "citrus", "species", 0, 0.0, 99, "Ancestral parent species #1 — parent of Sweet Orange, Bitter Orange & Grapefruit!", "Pomelo")
    tb.add("mandarin", "Citrus reticulata (Wild Mandarin)", "citrus", "species", 0, 0.0, 99, "Ancestral parent species #2 — crossed with Pomelo to create Oranges!", "Wild Mandarin")
    tb.add("citron", "Citrus medica (Citron)", "citrus", "species", 0, 0.0, 99, "Ancestral parent species #3 — crossed with Bitter Orange to make Lemon & with Micrantha to make Key Lime!", "Citron")
    tb.add("micrantha", "Citrus micrantha (Papeda)", "citrus", "species", 0, 0.0, 98, "Wild Philippine papeda — maternal parent of Key Lime!", "Micrantha Papeda")
    tb.add("sweet_orange", "Citrus × sinensis (Sweet Orange)", "citrus", "species", 0, 0.0, 62,
           "Complex Pomelo × Mandarin hybrid (~25% Pomelo, ~75% Mandarin genome)!", "Sweet Orange")
    tb.add("bitter_orange", "Citrus × aurantium (Bitter Orange)", "citrus", "species", 0, 0.0, 64,
           "Direct F1 Pomelo × Mandarin hybrid — and maternal parent of Lemon!", "Bitter Orange")
    tb.add("grapefruit", "Citrus × paradisi (Grapefruit)", "citrus", "species", 0, 0.0, 58,
           "Born in 18th-century Barbados from Sweet Orange × Pomelo (~63% Pomelo, ~37% Mandarin)!", "Grapefruit")
    tb.add("lemon", "Citrus × limon (Lemon)", "citrus", "species", 0, 0.0, 60,
           "Direct hybrid of Bitter Orange × Citron!", "Lemon")
    tb.add("key_lime", "Citrus × aurantiifolia (Key Lime)", "citrus", "species", 0, 0.0, 60,
           "Direct hybrid of Micrantha Papeda × Citron!", "Key Lime")

    # 1B. Polyploid Crops (Wheat 6n, Coffee 4n, Cotton 4n, Brassica Triangle of U!)
    tb.add("crops", "Polyploid Crop Genomes (Allopolyploids)", "plants", "clade", 1, 140.0, 95,
           "Whole-genome doubling after interspecies hybridization created bread wheat, coffee, cotton & canola!", "Polyploid Crops")
    tb.add("triticeae", "Triticeae (Bread Wheat 6n Origin)", "crops", "tribe", 1, 6.5, 86,
           "Two successive hybridizations + WGDs built the giant 17 Gb hexaploid (AABBDD) Bread Wheat genome!", "Wheat Family")
    tb.add("t_urartu", "Triticum urartu (A-Genome Wheat)", "triticeae", "species", 1, 0.0, 99, "Diploid (2n) wild einkorn — donated the A subgenome of Bread Wheat", "Wild A-Genome Wheat")
    tb.add("ae_speltoides", "Aegilops speltoides (B-Genome Grass)", "triticeae", "species", 1, 0.0, 98, "Wild goatgrass relative — donated the B subgenome of Pasta & Bread Wheat", "B-Genome Goatgrass")
    tb.add("ae_tauschii", "Aegilops tauschii (D-Genome Grass)", "triticeae", "species", 1, 0.0, 99, "Wild goatgrass — fused with tetraploid Emmer ~8,500 yrs ago to give Bread Wheat its gluten baking power!", "D-Genome Goatgrass")
    tb.add("bread_wheat", "Triticum aestivum (Hexaploid Bread Wheat)", "triticeae", "species", 1, 0.0, 74,
           "17 Gb Hexaploid (6n = AABBDD) — 5.5× human genome size from TWO hybrid WGDs!", "Bread Wheat (6n)")

    tb.add("brassica", "Brassica (Triangle of U)", "crops", "genus", 1, 12.0, 56,
           "Classic 'Triangle of U' allopolyploid network (gCF ~56%): three diploid veggies fused pairwise into three tetraploid crops!", "Brassica Crops")
    tb.add("b_rapa", "Brassica rapa (Turnip / Bok Choy · AA)", "brassica", "species", 1, 0.0, 99, "Diploid AA genome", "Turnip / Bok Choy")
    tb.add("b_oleracea", "Brassica oleracea (Cabbage / Broccoli · CC)", "brassica", "species", 1, 0.0, 99, "Diploid CC genome", "Broccoli / Cabbage")
    tb.add("b_napus", "Brassica napus (Canola / Rapeseed · AACC)", "brassica", "species", 1, 0.0, 68,
           "Allotetraploid (4n = AACC) formed ~7,500 yrs ago by B. rapa × B. oleracea hybridization + WGD!", "Canola / Rapeseed (4n)")

    tb.add("coffea", "Coffea (Arabica Coffee 4n)", "crops", "genus", 1, 10.0, 94, "Origin of Arabica coffee (~600 ka hybrid WGD)", "Coffee Genus")
    tb.add("c_canephora", "Coffea canephora (Robusta)", "coffea", "species", 1, 0.0, 99, "Diploid Robusta — parent #1 of Arabica Coffee", "Robusta Coffee")
    tb.add("c_eugenioides", "Coffea eugenioides", "coffea", "species", 1, 0.0, 99, "Wild East African coffee — parent #2 of Arabica Coffee", "Wild Eugenioid Coffee")
    tb.add("c_arabica", "Coffea arabica (Arabica Coffee · 4n)", "coffea", "species", 1, 0.0, 78,
           "Allotetraploid (4n) born ~600,000 years ago from a single natural C. canephora × C. eugenioides hybridization + WGD!", "Arabica Coffee (4n)")

    # 2. FUNGI (YEAST HYBRID WGD + LAGER YEAST!)
    tb.add("yeasts", "Saccharomyces (Hybrid Brewing Yeasts)", "root", "genus", 2, 100.0, 96,
           "Ancient hybrid WGD invented fermentation, and a 15th-century cold-tolerant hybrid invented Lager beer!", "Brewing Yeasts")
    tb.add("s_cerevisiae", "Saccharomyces cerevisiae (Ale & Baker's Yeast)", "yeasts", "species", 2, 0.0, 99,
           "Underwent a landmark interspecies hybrid WGD ~100 Ma creating rapid ethanol fermentation!", "Baker's & Ale Yeast")
    tb.add("s_eubayanus", "Saccharomyces eubayanus (Patagonian Yeast)", "yeasts", "species", 2, 0.0, 99,
           "Cold-loving beech-tree yeast that crossed with Ale Yeast in 15th-century Bavarian caves!", "Patagonian Wild Yeast")
    tb.add("s_pastorianus", "Saccharomyces pastorianus (Lager Yeast)", "yeasts", "species", 2, 0.0, 74,
           "Allopolyploid hybrid of S. cerevisiae × S. eubayanus — brews ~90% of all beer on Earth!", "Lager Beer Yeast")

    # 3. ANIMALS: HELICONIUS BUTTERFLIES, SALMON/CICHLIDS, BIG CATS & CANIDS
    tb.add("animals", "Metazoa (Animal Hybrids & Introgression)", "root", "kingdom", 3, 620.0, 96,
           "Butterflies swapping wing patterns, rapid big-cat gene flow, and wolf/bear hybridization!", "Animals")

    # 3A. Heliconius Butterflies (Edelman et al. 2019 Science!)
    tb.add("heliconius", "Heliconius Butterflies (Edelman 2019)", "animals", "genus", 3, 12.0, 50,
           "Textbook animal hybrid speciation & Müllerian mimicry gene-swapping across the Amazon (gCF ~50%)!", "Heliconius Butterflies")
    tb.add("h_melpomene", "Heliconius melpomene (Postman)", "heliconius", "species", 3, 0.0, 97,
           "Red-banded warning pattern (optix gene) — repeatedly donated via hybridization to unrelated mimic species!", "Postman Butterfly")
    tb.add("h_cydno", "Heliconius cydno", "heliconius", "species", 3, 0.0, 96,
           "White/yellow-banded forest butterfly — crossed with H. melpomene to create hybrid species H. heurippa!", "Cydno Longwing")
    tb.add("h_heurippa", "Heliconius heurippa (Hybrid Species!)", "heliconius", "species", 3, 0.0, 52,
           "One of the clearest cases of homoploid hybrid speciation in animals — combines H. melpomene red + H. cydno yellow bands!", "Heurippa Hybrid Butterfly")
    tb.add("h_timareta", "Heliconius timareta", "heliconius", "species", 3, 0.0, 74,
           "Closely related to H. cydno, yet 'stole' H. melpomene's red wing-pattern gene (optix) via adaptive introgression!", "Timareta Longwing")

    # 3B. Fishes (4R Salmonid WGD + Lake Victoria Cichlid Hybrid Swarm!)
    tb.add("fishes", "Teleostei (4R Salmonid WGD & Cichlid Swarms)", "animals", "infraclass", 4, 320.0, 98,
           "Whole-genome duplication in salmon + hybrid swarm explosion of 500 Lake Victoria cichlids in 15,000 years!", "Fishes")
    tb.add("salmon", "Salmo salar (Atlantic Salmon · 4R WGD)", "fishes", "species", 4, 0.0, 99,
           "Experienced the 4R Salmonid Whole-Genome Duplication (~80 Ma) — genome still rediploidizing today!", "Atlantic Salmon (4R)")
    tb.add("cichlids", "Lake Victoria Cichlid Hybrid Swarm", "fishes", "clade", 4, 0.15, 42,
           "Two ancient riverine cichlid lineages hybridized ~150 ka (Meier et al. 2017 Nature Comms), fueling 500 new species in 15,000 years (gCF ~42%)!", "Cichlid Hybrid Swarm")
    tb.add("cichlid_nile", "Astatotilapia (Upper Nile Lineage)", "cichlids", "species", 4, 0.0, 94, "Parent lineage #1 of the Lake Victoria hybrid swarm", "Upper Nile Cichlid")
    tb.add("cichlid_congo", "Thoracochromis (Congolese Lineage)", "cichlids", "species", 4, 0.0, 94, "Parent lineage #2 of the Lake Victoria hybrid swarm", "Congolese Cichlid")
    tb.add("cichlid_pundamilia", "Pundamilia nyererei (Victoria Hybrid)", "cichlids", "species", 4, 0.0, 62,
           "Vibrant Lake Victoria cichlid built from recombined Nile × Congo ancient alleles!", "Lake Victoria Cichlid")

    # 3C. Mammalian Carnivores (Panthera Big Cats + Canids + Bears!)
    tb.add("carnivores", "Carnivora (Big Cats, Wolves & Bears)", "animals", "order", 5, 58.0, 98,
           "Whole-genome phylogenomics reveals historic gene flow across Lions, Leopards, Wolves, Coyotes & Polar Bears!", "Big Cats, Wolves & Bears")

    tb.add("panthera", "Panthera (Big Cats Reticulation)", "carnivores", "genus", 5, 6.0, 48,
           "Figueiró et al. 2017 (Science Advances): Lions, Leopards, Jaguars, Tigers & Snow Leopards radiated rapidly with extensive ancient hybridization (gCF ~48%)!", "Big Cats (Panthera)")
    tb.add("tiger", "Panthera tigris (Tiger)", "panthera", "species", 5, 0.0, 99, "2.4 Gb Tiger", "Tiger")
    tb.add("snow_leopard", "Panthera uncia (Snow Leopard)", "panthera", "species", 5, 0.0, 98,
           "Sister to Tiger in whole genomes, yet carries ancient Lion/Leopard-like mitochondrial DNA from historical hybridization!", "Snow Leopard")
    tb.add("lion", "Panthera leo (Lion)", "panthera", "species", 5, 0.0, 98, "2.4 Gb Lion", "Lion")
    tb.add("leopard", "Panthera pardus (Leopard)", "panthera", "species", 5, 0.0, 98, "2.4 Gb Leopard — shares ancient introgressed genomic tracts with Lion & Jaguar", "Leopard")
    tb.add("jaguar", "Panthera onca (Jaguar)", "panthera", "species", 5, 0.0, 98, "Jaguar — inherited Lion-lineage head/jaw development alleles via ancient hybridization!", "Jaguar")

    tb.add("canis", "Canis (Wolves, Coyotes & Hybrids)", "carnivores", "genus", 5, 3.5, 58,
           "North American canids form a reticulated web of wolf–coyote–dog gene flow (gCF ~58%)!", "Wolves & Coyotes")
    tb.add("gray_wolf", "Canis lupus (Gray Wolf)", "canis", "species", 5, 0.0, 99, "2.4 Gb Gray Wolf", "Gray Wolf")
    tb.add("coyote", "Canis latrans (Coyote)", "canis", "species", 5, 0.0, 99, "Coyote", "Coyote")
    tb.add("red_wolf", "Canis rufus (Red Wolf)", "canis", "species", 5, 0.0, 56,
           "Endangered American Red Wolf — whole genomes reveal a rich ~25% Wolf / ~75% Coyote admixed mosaic!", "Red Wolf")
    tb.add("dog", "Canis familiaris (Domestic Dog)", "canis", "species", 5, 0.0, 99,
           "Black coat color (CBD103) in North American wild Gray Wolves actually jumped BACK from Domestic Dogs!", "Domestic Dog")

    tb.add("ursus", "Ursus (Polar & Brown Bears)", "carnivores", "genus", 5, 1.5, 76,
           "Repeated climate-driven hybridization between Polar Bears & Brown Bears", "Bears")
    tb.add("polar_bear", "Ursus maritimus (Polar Bear)", "ursus", "species", 5, 0.0, 98, "Polar Bear", "Polar Bear")
    tb.add("brown_bear", "Ursus arctos (Brown Bear)", "ursus", "species", 5, 0.0, 98, "Brown / Grizzly Bear", "Brown Bear")

    reticulations = [
        # Citrus Hybrid Web (Wu et al. 2018 Nature)
        {"from": "pomelo", "to": "sweet_orange", "kind": "hybrid", "label": "Pomelo → Sweet Orange (~25% DNA)", "percent": 25.0, "ageMa": 0.01,
         "summary": "Sweet Orange originated in ancient China from complex Pomelo × Mandarin backcrossing (~25% Pomelo, ~75% Mandarin)."},
        {"from": "mandarin", "to": "sweet_orange", "kind": "hybrid", "label": "Mandarin → Sweet Orange (~75% DNA)", "percent": 75.0, "ageMa": 0.01,
         "summary": "Wild Mandarin contributed ~75% of the Sweet Orange genome (Wu et al. 2018 Nature)."},
        {"from": "sweet_orange", "to": "grapefruit", "kind": "hybrid", "label": "Sweet Orange × Pomelo → Grapefruit", "percent": 50.0, "ageMa": 0.001,
         "summary": "Grapefruit arose accidentally in 18th-century Barbados when a Sweet Orange crossed back with a Pomelo!"},
        {"from": "pomelo", "to": "grapefruit", "kind": "hybrid", "label": "Pomelo → Grapefruit (Parent #2)", "percent": 50.0, "ageMa": 0.001,
         "summary": "Pomelo contributed the second half of the Grapefruit hybrid genome, giving it its giant size and tangy flavor."},
        {"from": "citron", "to": "lemon", "kind": "hybrid", "label": "Citron × Bitter Orange → Lemon", "percent": 50.0, "ageMa": 0.005,
         "summary": "Every Lemon is a direct F1 hybrid between a male Citron and a female Bitter Orange!"},
        {"from": "bitter_orange", "to": "lemon", "kind": "hybrid", "label": "Bitter Orange → Lemon (Parent #2)", "percent": 50.0, "ageMa": 0.005,
         "summary": "Bitter Orange (itself a Pomelo × Mandarin F1!) provided the maternal genome of modern Lemons."},
        {"from": "citron", "to": "key_lime", "kind": "hybrid", "label": "Citron × Micrantha → Key Lime", "percent": 50.0, "ageMa": 0.005,
         "summary": "Key Lime arose from a cross between Citron and the wild Philippine papeda Citrus micrantha."},
        {"from": "micrantha", "to": "key_lime", "kind": "hybrid", "label": "Micrantha → Key Lime (Parent #2)", "percent": 50.0, "ageMa": 0.005,
         "summary": "Citrus micrantha donated the maternal genome of Key Lime."},

        # Polyploid Crop & Lager Yeast Hybrids
        {"from": "t_urartu", "to": "bread_wheat", "kind": "hybrid", "label": "A-Genome Wheat → Bread Wheat (33%)", "percent": 33.0, "ageMa": 0.5,
         "summary": "Triticum urartu hybridized with a B-genome goatgrass ~500 ka to create tetraploid Pasta/Emmer wheat."},
        {"from": "ae_speltoides", "to": "bread_wheat", "kind": "hybrid", "label": "B-Genome Goatgrass → Bread Wheat (33%)", "percent": 33.0, "ageMa": 0.5,
         "summary": "A wild B-genome goatgrass fused with T. urartu to form the AABB subgenomes of wheat."},
        {"from": "ae_tauschii", "to": "bread_wheat", "kind": "hybrid", "label": "D-Genome Goatgrass → Bread Wheat (33%)", "percent": 33.0, "ageMa": 0.0085,
         "summary": "~8,500 years ago near the Caspian Sea, wild Aegilops tauschii crossed with Emmer wheat + doubled its genome, giving Bread Wheat (6n) its stretchy gluten proteins for leavened bread!"},
        {"from": "b_rapa", "to": "b_napus", "kind": "hybrid", "label": "Turnip (AA) + Broccoli (CC) → Canola (AACC)", "percent": 50.0, "ageMa": 0.0075,
         "summary": "Rapeseed/Canola (Brassica napus) formed ~7,500 years ago via hybridization + whole-genome doubling of Turnip × Cabbage/Broccoli."},
        {"from": "b_oleracea", "to": "b_napus", "kind": "hybrid", "label": "Broccoli/Cabbage (CC) → Canola (AACC)", "percent": 50.0, "ageMa": 0.0075,
         "summary": "Brassica oleracea contributed the C subgenome of allotetraploid Canola."},
        {"from": "c_canephora", "to": "c_arabica", "kind": "hybrid", "label": "Robusta × Eugenioides → Arabica Coffee", "percent": 50.0, "ageMa": 0.6,
         "summary": "All Arabica coffee on Earth descends from a single natural hybridization + WGD event ~600 ka between Robusta and C. eugenioides (Salojärvi et al. 2024 Nature Genetics)!"},
        {"from": "c_eugenioides", "to": "c_arabica", "kind": "hybrid", "label": "C. eugenioides → Arabica Coffee (50%)", "percent": 50.0, "ageMa": 0.6,
         "summary": "Coffea eugenioides contributed the smooth, aromatic half of the tetraploid Arabica genome."},
        {"from": "s_cerevisiae", "to": "s_pastorianus", "kind": "hybrid", "label": "Ale × Patagonian Yeast → Lager Yeast", "percent": 50.0, "ageMa": 0.0005,
         "summary": "In 15th-century Bavarian cold cellars, Ale Yeast hybridized with cold-tolerant wild S. eubayanus to invent Lager beer yeast!"},
        {"from": "s_eubayanus", "to": "s_pastorianus", "kind": "hybrid", "label": "S. eubayanus → Lager Yeast (Cold Tolerance)", "percent": 50.0, "ageMa": 0.0005,
         "summary": "Wild cold-loving S. eubayanus gave Lager yeast the ability to ferment crisp beer at near-freezing winter temperatures."},

        # Animal Hybrids & Adaptive Introgression
        {"from": "h_melpomene", "to": "h_heurippa", "kind": "hybrid", "label": "H. melpomene × H. cydno → H. heurippa", "percent": 20.0, "ageMa": 0.4,
         "summary": "Heliconius heurippa evolved as a brand-new hybrid butterfly species combining red wing bands from H. melpomene with yellow bands from H. cydno!"},
        {"from": "h_cydno", "to": "h_heurippa", "kind": "hybrid", "label": "H. cydno → H. heurippa (~80% genome)", "percent": 80.0, "ageMa": 0.4,
         "summary": "H. cydno forms the genomic backbone of hybrid species H. heurippa, reproductively isolated from both parents by mate choice!"},
        {"from": "h_melpomene", "to": "h_timareta", "kind": "introgression", "label": "Mimicry Wing-Pattern optix Gene Swap", "percent": 4.0, "ageMa": 0.3,
         "summary": "H. timareta borrowed the red wing-pattern gene (optix) directly from H. melpomene via hybridization to copy its toxic warning coloration (Heliconius Genome Consortium 2012 Nature)!"},
        {"from": "cichlid_nile", "to": "cichlid_pundamilia", "kind": "hybrid", "label": "Nile × Congo Hybrid Swarm (500 Cichlids!)", "percent": 50.0, "ageMa": 0.15,
         "summary": "Ancient hybridization between Upper Nile & Congolese cichlids supplied the genetic fuel for 500 Lake Victoria cichlid species to evolve in just 15,000 years!"},
        {"from": "cichlid_congo", "to": "cichlid_pundamilia", "kind": "hybrid", "label": "Congolese Cichlid → Victoria Hybrid Swarm", "percent": 50.0, "ageMa": 0.15,
         "summary": "Congolese cichlids donated vision and jaw-shape alleles that recombined into hundreds of ecological specialists."},
        {"from": "lion", "to": "jaguar", "kind": "introgression", "label": "Ancient Lion → Jaguar Introgression (~2%)", "percent": 2.0, "ageMa": 2.0,
         "summary": "Whole-genome analysis (Figueiró et al. 2017) found ancient gene flow from the Lion lineage into Jaguars — including genes shaping the Jaguar's massive bone-crushing skull!"},
        {"from": "lion", "to": "snow_leopard", "kind": "introgression", "label": "Big-Cat Ancient Hybridization (mtDNA Capture)", "percent": 3.0, "ageMa": 2.5,
         "summary": "Snow Leopards are nuclear sisters to Tigers, yet carry Lion/Leopard-branch mitochondrial DNA from ancient Panthera interbreeding!"},
        {"from": "gray_wolf", "to": "red_wolf", "kind": "hybrid", "label": "Gray Wolf × Coyote → Red Wolf (~25% Wolf)", "percent": 25.0, "ageMa": 0.01,
         "summary": "Whole-genome sequencing shows the endangered Red Wolf carries an admixed mosaic of Gray Wolf and Coyote ancestry."},
        {"from": "coyote", "to": "red_wolf", "kind": "hybrid", "label": "Coyote → Red Wolf (~75% Coyote)", "percent": 75.0, "ageMa": 0.01,
         "summary": "Coyote ancestry dominates the Red Wolf genome following historic habitat overlap in the American Southeast."},
        {"from": "dog", "to": "gray_wolf", "kind": "introgression", "label": "Domestic Dog → Wild Wolf Black Coat (CBD103)", "percent": 1.0, "ageMa": 0.005,
         "summary": "Black-furred wild wolves in Yellowstone got their dark coat mutation (CBD103) from ancient interbreeding with Indigenous North American Domestic Dogs (Anderson et al. 2009 Science)!"},
        {"from": "polar_bear", "to": "brown_bear", "kind": "introgression", "label": "Polar → Brown Bear Arctic Gene Flow (~6%)", "percent": 6.0, "ageMa": 0.12,
         "summary": "Repeated Pleistocene encounters left up to 9% Polar Bear ancestry in coastal Alaskan Brown Bears."},
    ]

    wgd_events = [
        {"node": "plants", "label": "ε / ζ Flowering Plant WGDs (~192 Ma)", "ageMa": 192.0,
         "summary": "Two ancestral seed-plant & angiosperm Whole-Genome Duplications sparked the rise of flowering plants."},
        {"node": "bread_wheat", "label": "Hexaploid Bread Wheat 6n WGD (~8.5 ka)", "ageMa": 0.0085,
         "summary": "Two consecutive hybrid Whole-Genome Duplications merged 3 wild grass genomes (A+B+D) into a 17 Gb hexaploid titan!"},
        {"node": "b_napus", "label": "Canola Allotetraploid 4n WGD (~7.5 ka)", "ageMa": 0.0075,
         "summary": "Hybrid genome doubling of Brassica rapa (AA) × B. oleracea (CC) produced allotetraploid Rapeseed/Canola (AACC)."},
        {"node": "c_arabica", "label": "Arabica Coffee 4n WGD (~600 ka)", "ageMa": 0.6,
         "summary": "Allotetraploid genome doubling of C. canephora × C. eugenioides created Coffea arabica."},
        {"node": "s_cerevisiae", "label": "Baker's Yeast Hybrid WGD (~100 Ma)", "ageMa": 100.0,
         "summary": "Ancient yeast hybridization + WGD enabled rapid aerobic ethanol fermentation (Crabtree effect)!"},
        {"node": "fishes", "label": "3R Teleost Fish WGD (~320 Ma)", "ageMa": 320.0,
         "summary": "Whole-genome duplication at the base of 30,000+ modern teleost fishes."},
        {"node": "salmon", "label": "4R Salmonid WGD (~80 Ma)", "ageMa": 80.0,
         "summary": "Fourth vertebrate Whole-Genome Duplication in salmon & trout — still rediploidizing today!"},
    ]

    alt_topologies = [
        {
            "node": "panthera", "primaryPct": 48,
            "summary": "Rapid Panthera big-cat radiation (~6 → 3.5 Ma): over 52% of genomic windows disagree on Lion, Leopard, Jaguar, Tiger & Snow Leopard relationships due to ILS + ancient hybridization!",
            "alternatives": [
                {"from": "lion", "to": "jaguar", "pct": 28, "label": "28% loci: Lion + Jaguar sister (ILS + introgression)"},
                {"from": "leopard", "to": "snow_leopard", "pct": 24, "label": "24% loci: Leopard + Snow Leopard alternative topology"},
            ],
        },
        {
            "node": "heliconius", "primaryPct": 50,
            "summary": "Rampant gene flow & ILS across Heliconius butterflies leave ~50% of chromosome windows disagreeing with the consensus tree (Edelman et al. 2019 Science)!",
            "alternatives": [
                {"from": "h_melpomene", "to": "h_timareta", "pct": 28, "label": "28% loci: H. melpomene + H. timareta (mimicry loci!)"},
                {"from": "h_cydno", "to": "h_melpomene", "pct": 22, "label": "22% loci: H. cydno + H. melpomene (ILS)"},
            ],
        },
        {
            "node": "cichlids", "primaryPct": 42,
            "summary": "Explosive Lake Victoria cichlid hybrid swarm: ~58% of genomic blocks sort discordantly between Nile & Congolese parental ancestry!",
            "alternatives": [
                {"from": "cichlid_nile", "to": "cichlid_pundamilia", "pct": 30, "label": "30% loci: Upper Nile parental haplotype blocks"},
                {"from": "cichlid_congo", "to": "cichlid_pundamilia", "pct": 28, "label": "28% loci: Congolese parental haplotype blocks"},
            ],
        },
        {
            "node": "canis", "primaryPct": 58,
            "summary": "Rapid Pleistocene Canis radiation + Wolf–Coyote admixture leaves ~42% gene-tree discordance across North American wolves, coyotes & dogs.",
            "alternatives": [
                {"from": "coyote", "to": "red_wolf", "pct": 26, "label": "26% loci: Coyote + Red Wolf"},
                {"from": "gray_wolf", "to": "coyote", "pct": 16, "label": "16% loci: Gray Wolf + Coyote ILS"},
            ],
        },
    ]

    tb.write("web/public/data/phylogenomics-hybrids.fractal.json", reticulations, wgd_events, alt_topologies)


if __name__ == "__main__":
    build_hominins_phylogenome()
    build_amniotes_radiation()
    build_hybrids_network()
