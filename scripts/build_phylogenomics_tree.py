#!/usr/bin/env python3
"""
Builds web/public/data/phylogenomics.fractal.json:
A curated whole-genome Phylogenomic Tree of Life & Retroviral DNA dataset featuring:
  - Endogenous Retroviruses (ERVs) & Retroelement integrations (Arc, RAG1/2, PEG10/RTL1,
    Syncytin-1, Syncytin-2, Syncytin-A/B, Syncytin-Car1, Syncytin-Rum1, Syncytin-Mab1,
    HERV-E salivary amylase, MER41 innate immunity, HERV-K, enJSRV, live KoRV!)
  - Primary & Secondary Endosymbiosis (Mitochondria, Chloroplasts, Red-algal plastids)
  - Archaic Human Introgression (Neanderthal ~2%, Denisovan ~4-5%)
  - Whole-Genome Duplications (1R/2R Vertebrate, 3R Teleost, 4R Salmonid, Angiosperm, Yeast)
  - Real Gene Concordance Factors (gCF 0-100%) driving Mossy Bark Consensus mode
  - Top Alternative Gene-Tree Topologies (3D Ghost Filaments for ILS / rapid radiations)
"""

import json
import os

PALETTE = [
    "#d946ef",  # 0: Retroviridae & Mobile Elements (electric magenta/violet)
    "#22d3ee",  # 1: Bacteria (cyan)
    "#fb923c",  # 2: Archaea (amber-orange)
    "#22c55e",  # 3: Archaeplastida / Plants & Algae (emerald)
    "#38bdf8",  # 4: SAR / Protists (sky blue)
    "#facc15",  # 5: Fungi (warm gold)
    "#f43f5e",  # 6: Invertebrate Metazoa (coral rose)
    "#60a5fa",  # 7: Fishes & Non-Mammalian Vertebrates (cobalt)
    "#34d399",  # 8: Mammals (teal-green)
    "#a78bfa",  # 9: Primates & Hominins (royal violet)
]


class TreeBuilder:
    def __init__(self):
        self.names = []
        self.ranks = []
        self.parents = []
        self.colors = []
        self.age_ma = []
        self.confidences = []
        self.glosses = []
        self.common_names = []
        self.id_by_key = {}

    def add(
        self,
        key,
        name,
        parent_key,
        rank,
        color_idx,
        age_ma,
        gcf,
        gloss="",
        common="",
    ):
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

    def build_json(self, reticulations, wgd_events, alt_topologies, viral_integrations=None, default_viral_mode="companionTree"):
        n = len(self.names)
        children = [[] for _ in range(n)]
        for i in range(1, n):
            children[self.parents[i]].append(i)

        depths = [0] * n
        for i in range(1, n):
            depths[i] = depths[self.parents[i]] + 1

        leaf_counts = [0] * n
        for i in sorted(range(n), key=lambda k: depths[k], reverse=True):
            if not children[i]:
                leaf_counts[i] = 1
            else:
                leaf_counts[i] = sum(leaf_counts[c] for c in children[i])

        branch_ma = [0.0] * n
        for i in range(1, n):
            p = self.parents[i]
            dt = max(0.05, self.age_ma[p] - self.age_ma[i])
            branch_ma[i] = round(dt, 3)

        retic_out = []
        for r in reticulations:
            retic_out.append({
                "from": self.id_by_key[r["from"]],
                "to": self.id_by_key[r["to"]],
                "kind": r["kind"],
                "label": r["label"],
                "percent": r.get("percent"),
                "ageMa": r.get("ageMa"),
                "summary": r["summary"],
            })

        viral_out = []
        for v in (viral_integrations or []):
            t_key = v.get("target")
            viral_out.append({
                "id": v["id"],
                "name": v["name"],
                "commonName": v["commonName"],
                "group": v["group"],
                "cladePath": v.get("cladePath", []),
                "kind": v["kind"],
                "target": self.id_by_key[t_key] if t_key is not None else None,
                "label": v["label"],
                "percent": v.get("percent"),
                "ageMa": v.get("ageMa"),
                "summary": v["summary"],
            })

        wgd_out = []
        for w in wgd_events:
            wgd_out.append({
                "node": self.id_by_key[w["node"]],
                "label": w["label"],
                "ageMa": w["ageMa"],
                "summary": w["summary"],
            })

        alt_out = []
        for a in alt_topologies:
            alt_out.append({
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
            })

        return {
            "title": "Phylogenomic Tree of Life & Retroviral DNA",
            "source": "Whole-Genome Phylogenomics (Endosymbiosis, Endogenous Retroviruses, WGDs & Gene Concordance)",
            "unitLabel": "species",
            "distanceUnit": "ma",
            "hasRealDates": True,
            "isPhylogenomic": True,
            "defaultViralMode": default_viral_mode,
            "speciesCount": leaf_counts[0],
            "nodeCount": n,
            "palette": PALETTE,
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


def main():
    tb = TreeBuilder()

    # Root: Pure Cellular Tree of Life (LUCA ~3,900 Ma; viruses/transposons live in the external Virosphere!)
    tb.add(
        "root", "LUCA (Cellular Tree of Life)", None, "root", 1, 3900.0, 96,
        "Last Universal Common Ancestor of all cellular life (~3.9 Ga) — interacting externally with the Virosphere!",
        "Universal Cellular Tree of Life",
    )

    # =========================================================================
    # 2. BACTERIA (Endosymbiosis Donors + HGT)
    # =========================================================================
    tb.add(
        "bacteria", "Bacteria", "root", "domain", 1, 3700.0, 92,
        "Prokaryotic domain; donors of eukaryotic mitochondria & chloroplasts plus massive horizontal gene transfer",
        "Bacteria",
    )
    tb.add(
        "proteobacteria", "Pseudomonadota (Proteobacteria)", "bacteria", "phylum", 1, 2900.0, 88,
        "Diverse gram-negative bacteria including the ancestor of all eukaryotic mitochondria",
        "Proteobacteria",
    )
    tb.add(
        "alphaproteo", "Alphaproteobacteria", "proteobacteria", "class", 1, 2300.0, 94,
        "Lineage that entered an Asgard archaeon ~1.9 Ga to become the eukaryotic mitochondrion!",
        "Mitochondrial Ancestor Clade",
    )
    tb.add("rickettsia", "Rickettsia prowazekii", "alphaproteo", "species", 1, 0.0, 98, "1.1 Mb streamlined intracellular genome; classic mitochondrial relative", "Rickettsia")
    tb.add("pelagibacter", "Pelagibacter ubique", "alphaproteo", "species", 1, 0.0, 97, "1.3 Mb ultra-compact genome; most abundant ocean bacterium on Earth", "SAR11 Marine Bacterium")
    tb.add("rhizobium", "Rhizobium leguminosarum", "alphaproteo", "species", 1, 0.0, 96, "7.7 Mb nitrogen-fixing plant symbiont rich in mobile symbiosis plasmids", "Root-Nodule Bacterium")

    tb.add("gammaproteo", "Gammaproteobacteria", "proteobacteria", "class", 1, 2100.0, 91, "Major bacterial class famous for rapid plasmid-mediated horizontal gene transfer", "Gammaproteobacteria")
    tb.add("ecoli", "Escherichia coli", "gammaproteo", "species", 1, 0.0, 99, "4.6 Mb genome; up to ~18% acquired via horizontal gene transfer!", "E. coli")
    tb.add("pseudomonas", "Pseudomonas aeruginosa", "gammaproteo", "species", 1, 0.0, 98, "6.3 Mb versatile environmental genome with rich antibiotic-resistance islands", "Pseudomonas")

    tb.add(
        "terrabacteria", "Terrabacteria", "bacteria", "clade", 1, 3100.0, 84,
        "Oxygen-producing cyanobacteria and gram-positive bacteria",
        "Terrabacteria",
    )
    tb.add(
        "cyanobacteria", "Cyanobacteria", "terrabacteria", "phylum", 1, 2500.0, 97,
        "Invented oxygenic photosynthesis (Great Oxidation Event) & entered Eukaryotes ~1.5 Ga to become plant chloroplasts!",
        "Cyanobacteria (Blue-Green Algae)",
    )
    tb.add("prochlorococcus", "Prochlorococcus marinus", "cyanobacteria", "species", 1, 0.0, 99, "1.7 Mb genome; generates ~20% of Earth's atmospheric oxygen", "Prochlorococcus")
    tb.add("synechocystis", "Synechocystis sp. PCC 6803", "cyanobacteria", "species", 1, 0.0, 98, "3.6 Mb model photosynthetic cyanobacterium", "Synechocystis")
    tb.add("nostoc", "Nostoc punctiforme", "cyanobacteria", "species", 1, 0.0, 97, "9.0 Mb filamentous nitrogen-fixing cyanobacterium", "Nostoc")

    tb.add("gram_pos", "Bacillota & Actinomycetota", "terrabacteria", "clade", 1, 2600.0, 89, "Gram-positive bacteria including soil antibiotic producers", "Gram-Positive Bacteria")
    tb.add("bacillus", "Bacillus subtilis", "gram_pos", "species", 1, 0.0, 98, "4.2 Mb model spore-forming soil bacterium", "Bacillus subtilis")
    tb.add("streptomyces", "Streptomyces coelicolor", "gram_pos", "species", 1, 0.0, 98, "8.7 Mb linear-chromosome genome; source of most natural antibiotics", "Streptomyces")

    # =========================================================================
    # 3. ARCHAEA & EUKARYOTA (Two-Domain / Eocyte Phylogenomic Tree!)
    # =========================================================================
    tb.add(
        "archaea_euk", "Archaea & Eukaryota (Eocyte Clade)", "root", "superdomain", 2, 3500.0, 89,
        "Modern whole-genome phylogenomics nests Eukaryotes directly INSIDE Asgard Archaea (two-domain tree of life)",
        "Archaea & Eukaryotes",
    )
    tb.add("euryarchaeota", "Euryarchaeota", "archaea_euk", "phylum", 2, 3100.0, 91, "Methanogens and salt-loving extremophile archaea", "Euryarchaeota")
    tb.add("methanocaldococcus", "Methanocaldococcus jannaschii", "euryarchaeota", "species", 2, 0.0, 98, "1.7 Mb hydrothermal vent archaeon — first archaeal genome sequenced (1996)", "Deep-Vent Methanogen")
    tb.add("halobacterium", "Halobacterium salinarum", "euryarchaeota", "species", 2, 0.0, 97, "2.6 Mb hypersaline archaeon with massive bacterial HGT (~1,000 genes!)", "Salt-Loving Archaeon")

    tb.add("sulfolobus", "Sulfolobus acidocaldarius", "archaea_euk", "species", 2, 0.0, 96, "2.2 Mb acid-hot-spring TACK archaeon", "Sulfolobus")

    tb.add(
        "asgard_euk", "Asgardarchaeota + Eukaryota", "archaea_euk", "clade", 2, 2300.0, 62,
        "Phylogenomic sisterhood (gCF ~62%): Eukaryotes emerged from an Asgard archaeal host + Alphaproteobacterial symbiont",
        "Asgard-Eukaryote Clade",
    )
    tb.add("asgard", "Asgardarchaeota", "asgard_euk", "superphylum", 2, 2100.0, 90, "Closest known prokaryotic relatives of all complex life; encode actin, profilin & ESCRT proteins", "Asgard Archaea")
    tb.add("prometheo", "Prometheoarchaeum syntrophicum", "asgard", "species", 2, 0.0, 96, "4.4 Mb tentacle-bearing Lokiarchaeon cultured from deep-sea methane sediment", "Lokiarchaeon")
    tb.add("heimdall", "Heimdallarchaeum", "asgard", "species", 2, 0.0, 91, "Hodarchaeales/Heimdallarchaeia — closest phylogenomic sister group to Eukaryota!", "Heimdall Archaeon")

    # =========================================================================
    # 4. EUKARYOTA
    # =========================================================================
    tb.add(
        "eukaryota", "Eukaryota", "asgard_euk", "domain", 3, 1900.0, 99,
        "Chimeric genome born from Asgard archaeal host + Alphaproteobacterial mitochondrion (~1.9 Ga)",
        "Eukaryotes",
    )

    # 4A. Archaeplastida & SAR
    tb.add(
        "archaeplastida", "Archaeplastida", "eukaryota", "clade", 3, 1500.0, 95,
        "Captured a Cyanobacterium ~1.5 Ga in Primary Plastid Endosymbiosis — ancestor of all land plants & algae!",
        "Plants & Algae",
    )
    tb.add("rhodophyta", "Porphyra umbilicalis", "archaeplastida", "species", 3, 0.0, 97, "87 Mb Red Alga genome; red algal lineage donated chloroplasts to kelp & diatoms via secondary endosymbiosis", "Red Alga (Nori)")
    tb.add("viridiplantae", "Viridiplantae (Green Plants)", "archaeplastida", "clade", 3, 1100.0, 98, "Green algae and all land plants", "Green Plants")
    tb.add("chlamy", "Chlamydomonas reinhardtii", "viridiplantae", "species", 3, 0.0, 99, "111 Mb unicellular green alga model genome", "Green Alga")
    tb.add("embryophyta", "Embryophyta (Land Plants)", "viridiplantae", "clade", 3, 480.0, 99, "Colonized land ~480 Ma; acquired key stress-tolerance genes via HGT from soil fungi & bacteria!", "Land Plants")
    tb.add("physcomitrium", "Physcomitrium patens", "embryophyta", "species", 3, 0.0, 98, "473 Mb moss genome; retains ancient land-plant HGT genes", "Spreading Earthmoss")
    tb.add(
        "angiospermae", "Angiospermae (Flowering Plants)", "embryophyta", "clade", 3, 192.0, 96,
        "Underwent ancestral seed-plant (ζ) & angiosperm (ε) Whole-Genome Duplications fueling floral diversity!",
        "Flowering Plants",
    )
    tb.add("amborella", "Amborella trichopoda", "angiospermae", "species", 3, 0.0, 97, "706 Mb genome — sister to all other flowering plants; even absorbed entire mitochondrial genomes from mosses!", "Amborella")
    tb.add("oryza", "Oryza sativa", "angiospermae", "species", 3, 0.0, 99, "389 Mb compact cereal genome with grass-specific ρ WGD", "Rice")
    tb.add("arabidopsis", "Arabidopsis thaliana", "angiospermae", "species", 3, 0.0, 99, "135 Mb model plant genome; experienced 3 nested WGDs", "Thale Cress")
    tb.add("quercus", "Quercus robur", "angiospermae", "species", 3, 0.0, 98, "750 Mb English Oak genome with huge expanded disease-resistance gene arrays", "English Oak")

    tb.add("sar", "SAR Supergroup (Kelp, Diatoms & Ciliates)", "eukaryota", "clade", 4, 1300.0, 88, "Marine giants and unicellular eukaryotes shaped by secondary endosymbiosis", "SAR Protists")
    tb.add(
        "stramenopiles", "Stramenopiles", "sar", "clade", 4, 1000.0, 92,
        "Acquired photosynthesis by engulfing a Red Alga (Secondary Plastid Endosymbiosis)!",
        "Kelp & Diatoms",
    )
    tb.add("kelp", "Macrocystis pyrifera", "stramenopiles", "species", 4, 0.0, 97, "Giant Kelp — independently evolved multicellular forests using red-algal-derived plastids", "Giant Kelp")
    tb.add("diatom", "Phaeodactylum tricornutum", "stramenopiles", "species", 4, 0.0, 98, "27 Mb silica-shelled marine diatom; ~5% of genes acquired via bacterial HGT!", "Marine Diatom")
    tb.add("paramecium", "Paramecium tetraurelia", "sar", "species", 4, 0.0, 96, "72 Mb ciliate genome; underwent at least 3 whole-genome duplications!", "Paramecium")

    # 4B. Opisthokonta (Fungi & Animals)
    tb.add("opisthokonta", "Opisthokonta (Fungi & Animals)", "eukaryota", "supergroup", 5, 1300.0, 96, "Rear-flagellated eukaryotes uniting all Fungi and Animals", "Fungi & Animals")

    tb.add("fungi", "Fungi", "opisthokonta", "kingdom", 5, 1000.0, 98, "Compact, intron-light eukaryotic genomes with frequent metabolic HGT", "Fungi")
    tb.add(
        "saccharomyces", "Saccharomyces cerevisiae", "fungi", "species", 5, 0.0, 99,
        "12 Mb genome; underwent a landmark Whole-Genome Duplication ~100 Ma (via interspecies hybridization) creating Crabtree fermentation!",
        "Baker's Yeast",
    )
    tb.add("aspergillus", "Aspergillus nidulans", "fungi", "species", 5, 0.0, 98, "30 Mb filamentous mold genome rich in secondary-metabolite clusters", "Aspergillus Mold")
    tb.add("agaricus", "Agaricus bisporus", "fungi", "species", 5, 0.0, 98, "30 Mb basidiomycete mushroom genome", "Button Mushroom")

    # =========================================================================
    # 5. METAZOA (Animals)
    # =========================================================================
    tb.add(
        "metazoa", "Metazoa (Animals)", "opisthokonta", "kingdom", 6, 780.0, 54,
        "Multicellular animals; famous phylogenomic debate at the root (gCF ~54%: Ctenophora-sister vs Porifera-sister!)",
        "Animals",
    )
    tb.add("ctenophora", "Mnemiopsis leidyi", "metazoa", "species", 6, 0.0, 94, "156 Mb Comb Jelly genome; synteny phylogenomics (Schultz et al. 2023 Nature) places Ctenophores as sister to all other animals!", "Comb Jelly")
    tb.add("porifera", "Amphimedon queenslandica", "metazoa", "species", 6, 0.0, 95, "167 Mb Great Barrier Reef Sponge; alternative sister to all other animals in ~34% of gene trees", "Marine Sponge")

    tb.add("eumetazoa", "ParaHoxozoa (Cnidaria & Bilateria)", "metazoa", "clade", 6, 680.0, 74, "Animals with true nervous systems and Hox/ParaHox patterning", "Cnidarians & Bilaterians")
    tb.add("nematostella", "Nematostella vectensis", "eumetazoa", "species", 6, 0.0, 98, "269 Mb Starlet Sea Anemone — remarkably conserved ancient bilaterian-like synteny!", "Sea Anemone")

    tb.add("bilateria", "Bilateria", "eumetazoa", "clade", 6, 635.0, 96, "Bilaterally symmetrical animals", "Bilaterians")
    tb.add("protostomia", "Protostomia", "bilateria", "clade", 6, 610.0, 92, "Insects, worms, mollusks & cephalopods", "Protostomes")
    tb.add("drosophila", "Drosophila melanogaster", "protostomia", "species", 6, 0.0, 99, "143 Mb Fruit Fly — cornerstone of modern genetics; rich in LTR retrotransposons", "Fruit Fly")
    tb.add("celegans", "Caenorhabditis elegans", "protostomia", "species", 6, 0.0, 99, "100 Mb Nematode — first multicellular animal genome ever sequenced (1998)", "C. elegans Roundworm")
    tb.add("octopus", "Octopus bimaculoides", "protostomia", "species", 6, 0.0, 98, "2.7 Gb genome; massive independent expansion of brain protocadherin genes & extensive RNA editing", "California Two-Spot Octopus")

    tb.add("deuterostomia", "Deuterostomia", "bilateria", "clade", 7, 590.0, 78, "Echinoderms, lancelets & vertebrates", "Deuterostomes")
    tb.add("urchin", "Strongylocentrotus purpuratus", "deuterostomia", "species", 7, 0.0, 98, "814 Mb Purple Sea Urchin genome", "Purple Sea Urchin")
    tb.add("amphioxus", "Branchiostoma floridae", "deuterostomia", "species", 7, 0.0, 98, "520 Mb Lancelet — living pre-2R chordate blueprint with a single ancestral Hox cluster!", "Amphioxus (Lancelet)")

    # =========================================================================
    # 6. VERTEBRATA (1R/2R/3R/4R WGDs + RAG1/2 + Arc!)
    # =========================================================================
    tb.add(
        "vertebrata", "Vertebrata", "deuterostomia", "subphylum", 7, 535.0, 98,
        "Experienced the 1R Whole-Genome Duplication (~500 Ma) expanding neural crest & craniofacial gene networks!",
        "Vertebrates",
    )
    tb.add("lamprey", "Petromyzon marinus", "vertebrata", "species", 7, 0.0, 99, "1.1 Gb Sea Lamprey; undergoes programmed genome elimination in somatic cells!", "Sea Lamprey")
    tb.add(
        "gnathostomata", "Gnathostomata (Jawed Vertebrates)", "vertebrata", "infraphylum", 7, 450.0, 99,
        "2R Whole-Genome Duplication (4 Hox clusters!) + Transib transposon integration creating RAG1/RAG2 adaptive antibody immunity!",
        "Jawed Vertebrates",
    )
    tb.add("chondrichthyes", "Chondrichthyes (Sharks & Chimaeras)", "gnathostomata", "class", 7, 420.0, 99, "Slowest-evolving vertebrate nuclear genomes known!", "Sharks & Rays")
    tb.add("elephant_shark", "Callorhinchus milii", "chondrichthyes", "species", 7, 0.0, 99, "0.97 Gb Elephant Shark — slowest-evolving vertebrate genome ever measured!", "Australian Ghostshark")
    tb.add("great_white", "Carcharodon carcharias", "chondrichthyes", "species", 7, 0.0, 99, "4.6 Gb Great White Shark — enriched in DNA-repair & wound-healing genes", "Great White Shark")

    tb.add("actinopterygii", "Actinopterygii (Ray-Finned Fishes)", "gnathostomata", "class", 7, 395.0, 98, "Over 30,000 living fish species", "Ray-Finned Fishes")
    tb.add("polypterus", "Polypterus senegalus", "actinopterygii", "species", 7, 0.0, 99, "3.7 Gb Bichir — basal ray-finned fish predating the 3R Teleost WGD", "Senegal Bichir")
    tb.add(
        "teleostei", "Teleostei", "actinopterygii", "infraclass", 7, 320.0, 99,
        "Experienced the 3R Teleost Whole-Genome Duplication (~320 Ma), fueling an explosion of 30,000+ fish species!",
        "Teleost Fishes",
    )
    tb.add("zebrafish", "Danio rerio", "teleostei", "species", 7, 0.0, 99, "1.4 Gb Zebrafish — model vertebrate genome retaining ~20% of 3R duplicated gene pairs", "Zebrafish")
    tb.add("fugu", "Takifugu rubripes", "teleostei", "species", 7, 0.0, 99, "0.39 Gb Pufferfish — smallest known vertebrate genome (stripped out nearly all repetitive DNA!)", "Fugu Pufferfish")
    tb.add(
        "salmonidae", "Salmo salar", "teleostei", "species", 7, 0.0, 99,
        "2.9 Gb Atlantic Salmon — underwent a 4th Whole-Genome Duplication (4R Salmonid WGD, ~80 Ma) still rediploidizing today!",
        "Atlantic Salmon",
    )

    tb.add("sarcopterygii", "Sarcopterygii (Lobe-Finned Vertebrates)", "gnathostomata", "class", 7, 415.0, 95, "Coelacanths, lungfishes & four-limbed tetrapods", "Lobe-Finned Vertebrates")
    tb.add("coelacanth", "Latimeria chalumnae", "sarcopterygii", "species", 7, 0.0, 98, "2.8 Gb African Coelacanth — ultra-slow protein-coding evolution", "Coelacanth")
    tb.add("lungfish", "Neoceratodus forsteri", "sarcopterygii", "species", 7, 0.0, 98, "43 Gb Australian Lungfish — one of the largest animal genomes on Earth (~14× human size, packed with retrotransposons!)", "Australian Lungfish")

    # =========================================================================
    # 7. TETRAPODA (Arc Memory Gene Integration!)
    # =========================================================================
    tb.add(
        "tetrapoda", "Tetrapoda", "sarcopterygii", "superclass", 7, 375.0, 99,
        "Domesticated a Ty3/Gypsy retroviral capsid gene into Arc (~375 Ma) — forming virus-like capsids that shuttle RNA between brain neurons for memory!",
        "Tetrapods",
    )
    tb.add("amphibia", "Amphibia", "tetrapoda", "class", 7, 330.0, 99, "Frogs & salamanders (salamanders harbor gigantic retrotransposon-bloated genomes!)", "Amphibians")
    tb.add("xenopus", "Xenopus tropicalis", "amphibia", "species", 7, 0.0, 99, "1.5 Gb Western Clawed Frog — diploid amphibian reference genome", "Western Clawed Frog")
    tb.add("axolotl", "Ambystoma mexicanum", "amphibia", "species", 7, 0.0, 99, "32 Gb Axolotl — 10× human genome size due to giant introns & LTR retroelements; regenerates whole limbs!", "Axolotl")

    tb.add("amniota", "Amniota", "tetrapoda", "clade", 7, 318.0, 99, "Reptiles, birds, and mammals", "Amniotes")
    tb.add("sauropsida", "Sauropsida (Reptiles & Birds)", "amniota", "clade", 7, 280.0, 97, "Lizards, crocodilians, and compact-genome birds", "Reptiles & Birds")
    tb.add("squamata", "Squamata (Lizards & Snakes)", "sauropsida", "order", 7, 200.0, 98, "Lizards & snakes — includes independent retroviral placenta evolution!", "Lizards & Snakes")
    tb.add("anolis", "Anolis carolinensis", "squamata", "species", 7, 0.0, 99, "1.8 Gb Green Anole — first non-avian reptile genome sequenced", "Green Anole")
    tb.add(
        "mabuya", "Mabuya unimarginata", "squamata", "species", 7, 0.0, 98,
        "Live-bearing skink that independently captured retroviral Syncytin-Mab1 (~25 Ma) to build a mammal-like placenta!",
        "Viviparous Mabuya Skink",
    )

    tb.add("archosauria", "Archosauria (Crocs & Birds)", "sauropsida", "clade", 7, 245.0, 99, "Crocodilians and avian dinosaurs", "Archosaurs")
    tb.add("alligator", "Alligator mississippiensis", "archosauria", "species", 7, 0.0, 99, "2.2 Gb American Alligator — slow molecular evolution rate", "American Alligator")
    tb.add("aves", "Aves (Modern Birds)", "archosauria", "class", 7, 100.0, 99, "Ultra-compact ~1.0–1.2 Gb genomes stripped of excess introns & transposons for high-metabolism flight!", "Birds")
    tb.add("chicken", "Gallus gallus", "aves", "species", 7, 0.0, 99, "1.06 Gb Red Junglefowl / Chicken genome", "Chicken")
    tb.add(
        "neoaves", "Neoaves (Rapid K-Pg Bird Radiation)", "aves", "clade", 7, 66.0, 36,
        "Famous phylogenomic rapid radiation right after the 66 Ma asteroid impact (Stiller et al. 2024 Nature: gCF ~36%, extreme ILS!)",
        "Neoaves (Modern Birds)",
    )
    tb.add("hummingbird", "Calypte anna", "neoaves", "species", 7, 0.0, 96, "1.06 Gb Anna's Hummingbird — vocal-learning convergent brain genes", "Anna's Hummingbird")
    tb.add("penguin", "Aptenodytes forsteri", "neoaves", "species", 7, 0.0, 96, "1.26 Gb Emperor Penguin — marine cold-adaptation genes", "Emperor Penguin")
    tb.add("crow", "Corvus brachyrhynchos", "neoaves", "species", 7, 0.0, 97, "1.09 Gb American Crow — complex avian cognition", "American Crow")
    tb.add("zebra_finch", "Taeniopygia guttata", "neoaves", "species", 7, 0.0, 97, "1.05 Gb Zebra Finch — vocal learning model; carries a germline-restricted chromosome!", "Zebra Finch")

    # =========================================================================
    # 8. MAMMALIA (PEG10/RTL1 + Convergent Syncytins + KoRV + Zoonomia!)
    # =========================================================================
    tb.add("mammalia", "Mammalia", "amniota", "class", 8, 180.0, 99, "Egg-laying monotremes and live-bearing therians", "Mammals")
    tb.add("platypus", "Ornithorhynchus anatinus", "mammalia", "species", 8, 0.0, 99, "1.9 Gb Platypus — 10 sex chromosomes (5 X + 5 Y) & egg-yolk vitellogenin genes retained alongside milk genes!", "Platypus")

    tb.add(
        "theria", "Theria (Live-Bearing Mammals)", "mammalia", "subclass", 8, 160.0, 99,
        "Domesticated Sushi-ichi retroelement genes PEG10 & RTL1 (~160 Ma) — essential for placenta formation and live birth!",
        "Live-Bearing Mammals",
    )
    tb.add("marsupialia", "Marsupialia", "theria", "infraclass", 8, 82.0, 99, "Pouched mammals", "Marsupials")
    tb.add("opossum", "Monodelphis domestica", "marsupialia", "species", 8, 0.0, 99, "3.6 Gb Gray Short-Tailed Opossum — shares PEG10 with placentals", "Gray Short-Tailed Opossum")
    tb.add(
        "koala", "Phascolarctos cinereus", "marsupialia", "species", 8, 0.0, 99,
        "3.2 Gb Koala — currently undergoing LIVE retroviral endogenization by KoRV (new viral copies entering koala sperm & eggs today!)",
        "Koala",
    )

    tb.add(
        "placentalia", "Placentalia (Zoonomia Rapid Radiation)", "theria", "infraclass", 8, 100.0, 44,
        "Major placental superorders split rapidly (Zoonomia 240-genome project: gCF ~44% at the Boreoeutheria / Atlantogenata root!)",
        "Placental Mammals",
    )
    tb.add("atlantogenata", "Atlantogenata (Afrotheria & Xenarthra)", "placentalia", "magnorder", 8, 95.0, 56, "Elephants, manatees, sloths & armadillos", "Elephants & Armadillos")
    tb.add("elephant", "Loxodonta africana", "atlantogenata", "species", 8, 0.0, 99, "3.2 Gb African Elephant — evolved 20 copies of tumor-suppressor TP53 (Peto's paradox cancer resistance!)", "African Elephant")
    tb.add("armadillo", "Dasypus novemcinctus", "atlantogenata", "species", 8, 0.0, 98, "3.6 Gb Nine-Banded Armadillo", "Nine-Banded Armadillo")

    tb.add("boreoeutheria", "Boreoeutheria", "placentalia", "magnorder", 8, 92.0, 64, "Laurasiatheria + Euarchontoglires", "Boreoeutheria")
    tb.add(
        "laurasiatheria", "Laurasiatheria", "boreoeutheria", "superorder", 8, 82.0, 48,
        "Bats, carnivores, whales & ungulates — classic rapid-radiation gene discordance (gCF ~48%)",
        "Laurasiatheria",
    )
    tb.add("bat", "Myotis lucifugus", "laurasiatheria", "species", 8, 0.0, 98, "2.0 Gb Little Brown Bat — dampened inflammasome tolerates viruses & extends lifespan 3×!", "Little Brown Bat")
    tb.add(
        "carnivora", "Carnivora", "laurasiatheria", "order", 8, 60.0, 99,
        "Captured retroviral Syncytin-Car1 (~60 Ma) — oldest intact Syncytin placental fusion gene in mammals!",
        "Carnivores",
    )
    tb.add("wolf", "Canis lupus", "carnivora", "species", 8, 0.0, 99, "2.4 Gb Gray Wolf — retains Syncytin-Car1; shows widespread wolf-coyote-dog introgression", "Gray Wolf")
    tb.add("cat", "Felis catus", "carnivora", "species", 8, 0.0, 99, "2.5 Gb Domestic Cat — shares Syncytin-Car1 with dogs, bears & seals", "Domestic Cat")

    tb.add("cetartiodactyla", "Cetartiodactyla (Ungulates & Whales)", "laurasiatheria", "order", 8, 65.0, 96, "Even-toed ungulates and marine cetaceans", "Ungulates & Whales")
    tb.add("dolphin", "Tursiops truncatus", "cetartiodactyla", "species", 8, 0.0, 99, "2.4 Gb Bottlenose Dolphin — lost 85+ terrestrial genes (hair, taste, salivary) upon returning to the sea", "Bottlenose Dolphin")
    tb.add(
        "ruminantia", "Ruminantia", "cetartiodactyla", "suborder", 8, 32.0, 99,
        "Captured retroviral Syncytin-Rum1 (~30 Ma) to fuse specialized ruminant placental trophoblast cells!",
        "Ruminants",
    )
    tb.add("cow", "Bos taurus", "ruminantia", "species", 8, 0.0, 99, "2.7 Gb Cattle — ~25% of its genome traces to horizontal transfer of BovB retrotransposons via ticks & snakes!", "Cattle")
    tb.add(
        "sheep", "Ovis aries", "ruminantia", "species", 8, 0.0, 99,
        "2.6 Gb Domestic Sheep — harbors protective endogenous retrovirus enJSRV blocking live viral infection & aiding placenta growth!",
        "Domestic Sheep",
    )

    # 8B. Euarchontoglires (Rodents + Primates + Hominins!)
    tb.add("euarchontoglires", "Euarchontoglires", "boreoeutheria", "superorder", 9, 87.0, 74, "Rodents, rabbits, and primates", "Rodents & Primates")
    tb.add(
        "muridae", "Muridae (Mice & Rats)", "euarchontoglires", "family", 8, 22.0, 99,
        "Independently captured retroviral Syncytin-A & Syncytin-B (~20 Ma) — knockout of Syncytin-A is lethal to mouse embryos!",
        "Mice & Rats",
    )
    tb.add("mouse", "Mus musculus", "muridae", "species", 8, 0.0, 99, "2.7 Gb House Mouse — fast molecular clock; ~10% ERV DNA including Syncytin-A/B", "House Mouse")
    tb.add("rat", "Rattus norvegicus", "muridae", "species", 8, 0.0, 99, "2.8 Gb Brown Rat — shares Syncytin-A & Syncytin-B", "Brown Rat")

    tb.add("primates", "Primates", "euarchontoglires", "order", 9, 74.0, 99, "Lemurs, monkeys, apes & humans", "Primates")
    tb.add("lemur", "Microcebus murinus", "primates", "species", 9, 0.0, 99, "2.5 Gb Gray Mouse Lemur — lacks primate Syncytin-1 & Syncytin-2!", "Mouse Lemur")
    tb.add(
        "simiiformes", "Simiiformes (Monkeys & Apes)", "primates", "infraorder", 9, 45.0, 99,
        "Acquired Syncytin-2 (HERV-FRD, ~40 Ma) for placental fusion + MER41 retroviral enhancers (~50 Ma) rewiring innate interferon immunity!",
        "Monkeys & Apes",
    )
    tb.add("marmoset", "Callithrix jacchus", "simiiformes", "species", 9, 0.0, 99, "2.8 Gb Common Marmoset — carries Syncytin-2 & MER41, predating Syncytin-1", "Common Marmoset")
    tb.add(
        "catarrhini", "Catarrhini (Old World Monkeys & Apes)", "simiiformes", "parvorder", 9, 29.0, 99,
        "Captured Syncytin-1 (HERV-W, ~28 Ma) AND HERV-E LTR promoter (~30 Ma) switching salivary amylase ON to digest starch!",
        "Old World Monkeys & Apes",
    )
    tb.add("macaque", "Macaca mulatta", "catarrhini", "species", 9, 0.0, 99, "2.9 Gb Rhesus Macaque — ~93% DNA sequence identity with humans", "Rhesus Macaque")
    tb.add(
        "hominoidea", "Hominoidea (Apes & Humans)", "catarrhini", "superfamily", 9, 20.0, 99,
        "Active HERV-K (HML-2) retrovirus lineage + Alu retrotransposon bursts; lost tail via an Alu insertion in TBXT!",
        "Apes & Humans",
    )
    tb.add("gibbon", "Nomascus leucogenys", "hominoidea", "species", 9, 0.0, 99, "2.9 Gb Northern White-Cheeked Gibbon — rapid chromosomal rearrangements via LAVA retrotransposons", "Gibbon")
    tb.add("orangutan", "Pongo abelii", "hominoidea", "species", 9, 0.0, 99, "3.1 Gb Sumatran Orangutan — ~97% DNA identity with humans", "Sumatran Orangutan")

    tb.add(
        "homininae", "Homininae (African Great Apes & Humans)", "hominoidea", "subfamily", 9, 9.0, 70,
        "Classic Incomplete Lineage Sorting (ILS): ~70% of genome groups Human+Chimp, ~15% Human+Gorilla, ~15% Chimp+Gorilla!",
        "African Apes & Humans",
    )
    tb.add("gorilla", "Gorilla gorilla", "homininae", "species", 9, 0.0, 99, "3.1 Gb Western Gorilla — ~15% of human genome is closer to Gorilla than to Chimp due to ILS!", "Western Gorilla")
    tb.add("hominini", "Hominini (Chimps & Humans)", "homininae", "tribe", 9, 6.5, 70, "Human-Chimpanzee divergence ~6.5 Ma", "Chimpanzees & Humans")
    tb.add("pan", "Pan (Chimpanzees & Bonobos)", "hominini", "genus", 9, 1.8, 99, "Closest living relatives of Homo sapiens (~98.8% DNA identity)", "Chimps & Bonobos")
    tb.add("chimp", "Pan troglodytes", "pan", "species", 9, 0.0, 99, "3.1 Gb Chimpanzee — shares Syncytin-1, Syncytin-2, HERV-E amylase & Arc with humans", "Chimpanzee")
    tb.add("bonobo", "Pan paniscus", "pan", "species", 9, 0.0, 99, "3.1 Gb Bonobo — ~3% of human genome is closer to Bonobo or Chimp asymmetrically via ILS", "Bonobo")

    tb.add("homo", "Homo (Human Lineage)", "hominini", "genus", 9, 2.5, 96, "Archaic and modern humans shaped by HERV-K insertions & interbreeding introgression", "Humans")
    tb.add("homo_erectus", "Homo erectus", "homo", "species", 9, 0.11, 95, "Extinct (~1.9–0.11 Ma) — first hominin to disperse across Eurasia", "Homo erectus")
    tb.add("neanderthal", "Homo neanderthalensis", "homo", "species", 9, 0.04, 98, "Extinct (~40 ka) — 3.1 Gb ancient DNA sequenced; contributed ~2% of non-African modern human genomes (immunity, skin, altitude)!", "Neanderthal")
    tb.add("denisova", "Homo denisova", "homo", "species", 9, 0.04, 98, "Extinct (~40 ka) — ancient DNA from Siberia/Tibet; contributed ~4–5% to Oceanian genomes & Tibetan EPAS1 high-altitude gene!", "Denisovan")
    tb.add("human", "Homo sapiens", "homo", "species", 9, 0.0, 99, "3.1 Gb T2T whole genome: ~8% Endogenous Retroviruses (100,000+ ERV fragments!), ~2% Neanderthal & up to 5% Denisovan DNA!", "Modern Human")

    # =========================================================================
    # RETICULATION BRIDGES (Retroviral Integrations, Endosymbiosis & Introgression!)
    # =========================================================================
    reticulations = [
        # --- Endosymbiosis (Cyan-Emerald) ---
        {
            "from": "alphaproteo",
            "to": "eukaryota",
            "kind": "endosymbiosis",
            "label": "Mitochondria Endosymbiosis (~1.9 Ga)",
            "percent": 10.0,
            "ageMa": 1900,
            "summary": "An Alphaproteobacterium was engulfed by an Asgard Archaeon ~1.9 billion years ago, transferring hundreds of bacterial genes to the host nucleus and creating mitochondria — powering all complex eukaryotic life.",
        },
        {
            "from": "cyanobacteria",
            "to": "archaeplastida",
            "kind": "endosymbiosis",
            "label": "Chloroplast Endosymbiosis (~1.5 Ga)",
            "percent": 18.0,
            "ageMa": 1500,
            "summary": "An ancestral eukaryote engulfed a photosynthetic Cyanobacterium ~1.5 billion years ago, transforming it into the chloroplast and giving rise to all algae and land plants.",
        },
        {
            "from": "rhodophyta",
            "to": "stramenopiles",
            "kind": "endosymbiosis",
            "label": "Secondary Red-Algal Plastid (~1.0 Ga)",
            "percent": 8.0,
            "ageMa": 1000,
            "summary": "Ancestral Stramenopiles (giant kelp & marine diatoms) engulfed an entire eukaryotic Red Alga, acquiring photosynthesis second-hand!",
        },

        # --- Archaic Human Introgression (Cellular Reticulations) ---
        {
            "from": "neanderthal",
            "to": "human",
            "kind": "introgression",
            "label": "Neanderthal Introgression (~2% DNA · ~55 ka)",
            "percent": 2.0,
            "ageMa": 0.055,
            "summary": "Interbreeding in Eurasia ~55,000 years ago left ~1.8–2.4% Neanderthal DNA in non-African modern humans, including key innate-immunity (TLR), keratin/skin, and cold-metabolism alleles.",
        },
        {
            "from": "denisova",
            "to": "human",
            "kind": "introgression",
            "label": "Denisovan Introgression (~4–5% DNA · ~45 ka)",
            "percent": 4.5,
            "ageMa": 0.045,
            "summary": "Ancient interbreeding contributed ~4–5% Denisovan DNA to Oceanian/Melanesian populations and gave modern Tibetans the EPAS1 high-altitude oxygen-adaptation gene!",
        },

        # --- Horizontal Gene Transfer (Cellular -> Cellular) ---
        {
            "from": "gammaproteo",
            "to": "diatom",
            "kind": "hgt",
            "label": "Bacterial HGT into Diatoms (~5% genes)",
            "percent": 5.0,
            "ageMa": 200,
            "summary": "Marine diatoms absorbed hundreds of bacterial genes (~5% of their genome, Bowler et al. 2008 Nature), acquiring an animal-like urea cycle and nutrient-scavenging enzymes that let them dominate Earth's oceans!",
        },
        {
            "from": "squamata",
            "to": "cow",
            "kind": "hgt",
            "label": "BovB Retrotransposon Jump (~25% of Cow DNA!)",
            "percent": 25.0,
            "ageMa": 35,
            "summary": "One of the most jaw-dropping horizontal transfers in vertebrates (Walsh et al. 2013 PNAS): parasitic ticks carried the BovB retroelement from snakes/lizards directly into ancestral ruminants — today BovB copies make up ~25% of the entire cow genome!",
        },
    ]

    # =========================================================================
    # EXTERNAL VIROSPHERE (Revtraviricetes Miniature Oak Tree w/ Buds) &
    # CLASS II DNA TRANSPOSONS (Bracket / Shelf Fungi directly on Host Bark!)
    # =========================================================================
    viral_integrations = [
        {
            "id": "ty3_gypsy", "name": "Ty3/Gypsy (Arc Capsid)", "commonName": "Arc Retroviral Donor",
            "group": "Metaviridae (Ty3/Gypsy)",
            "cladePath": ["Revtraviricetes", "Ortervirales", "Metaviridae (Ty3/Gypsy)"],
            "kind": "retroelement", "target": "tetrapoda",
            "label": "Arc Memory Gene (Ty3/Gypsy · ~375 Ma)", "ageMa": 375,
            "summary": "An ancient retrovirus-like Ty3/Gypsy capsid gene (Metaviridae) integrated into early Tetrapods ~375 Ma (Pastuzyn et al. 2018 Cell). Today Arc forms literal virus-like protein capsids inside your brain that shuttle mRNA between neurons — essential for long-term memory!",
        },
        {
            "id": "transib", "name": "Transib DNA Transposon (RAG1/2)", "commonName": "RAG1/2 DNA Transposon",
            "group": "Class II DNA Transposons",
            "cladePath": [],
            "kind": "dnaTransposon", "target": "gnathostomata",
            "label": "RAG1/RAG2 Antibodies (Transib · ~450 Ma)", "ageMa": 450,
            "summary": "A cut-and-paste Class II DNA transposon (Transib — unrelated to retroviruses!) inserted into early jawed vertebrates ~450 Ma, giving rise to RAG1 & RAG2 enzymes that shuffle antibody and T-cell receptor DNA (V(D)J recombination) — inventing adaptive immunity!",
        },
        {
            "id": "sushi_ichi", "name": "Sushi-ichi (PEG10/RTL1)", "commonName": "PEG10 Placenta Donor",
            "group": "Metaviridae (Ty3/Gypsy)",
            "cladePath": ["Revtraviricetes", "Ortervirales", "Metaviridae (Ty3/Gypsy)"],
            "kind": "retroelement", "target": "theria",
            "label": "PEG10 & RTL1 Placenta (Sushi-ichi · ~160 Ma)", "ageMa": 160,
            "summary": "A retroviral gag-pol gene from a Sushi-ichi LTR retrotransposon (Metaviridae) integrated into the ancestor of marsupials and placental mammals ~160 Ma. Mice lacking PEG10 cannot form a placenta and die early in development.",
        },
        {
            "id": "herv_frd", "name": "HERV-FRD (Syncytin-2)", "commonName": "Syncytin-2 Retrovirus",
            "group": "Class I (Gammaretrovirus-like)",
            "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class I (Gamma-like)"],
            "kind": "retrovirus", "target": "simiiformes",
            "label": "Syncytin-2 Placenta (HERV-FRD · ~40 Ma)", "ageMa": 40,
            "summary": "A Class I Gammaretrovirus-like envelope protein (HERV-FRD) integrated into ancestral monkeys & apes ~40 Ma. Syncytin-2 both fuses placental cells AND uses its viral immunosuppressive domain to stop the mother's immune system from rejecting the fetus!",
        },
        {
            "id": "mer41", "name": "MER41 (Interferon Enhancer)", "commonName": "MER41 Immune ERV",
            "group": "Class I (Gammaretrovirus-like)",
            "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class I (Gamma-like)"],
            "kind": "retrovirus", "target": "simiiformes",
            "label": "MER41 Innate Immunity (ERV · ~50 Ma)", "ageMa": 50,
            "summary": "Over 1,000 copies of the Class I MER41 retrovirus scattered across primate genomes ~50 Ma (Chuong et al. 2016 Science), wiring interferon-responsive enhancers directly onto human innate immune genes like AIM2.",
        },
        {
            "id": "herv_w", "name": "HERV-W (Syncytin-1)", "commonName": "Syncytin-1 Retrovirus",
            "group": "Class I (Gammaretrovirus-like)",
            "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class I (Gamma-like)"],
            "kind": "retrovirus", "target": "catarrhini",
            "label": "Syncytin-1 Placenta (HERV-W · ~28 Ma)", "ageMa": 28,
            "summary": "A Class I HERV-W retrovirus infected an Old World primate ancestor ~28 Ma. Its viral envelope fusion gene became human Syncytin-1, fusing cells into the seamless syncytiotrophoblast layer that nourishes every human baby in the womb!",
        },
        {
            "id": "herv_e", "name": "HERV-E (AMY1 Salivary LTR)", "commonName": "Salivary Amylase ERV",
            "group": "Class I (Gammaretrovirus-like)",
            "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class I (Gamma-like)"],
            "kind": "retrovirus", "target": "catarrhini",
            "label": "AMY1 Salivary Amylase (HERV-E · ~30 Ma)", "ageMa": 30,
            "summary": "A Class I HERV-E retroviral promoter landed right upstream of the pancreatic amylase gene ~30 Ma, hijacking its expression into salivary glands so apes and humans can digest starchy foods right in their mouths!",
        },
        {
            "id": "herv_k", "name": "HERV-K (HML-2)", "commonName": "HERV-K Embryo ERV",
            "group": "Class II (Betaretrovirus-like)",
            "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class II (Beta-like)"],
            "kind": "retrovirus", "target": "human",
            "label": "HERV-K Embryo Shield (~5 Ma–200 ka)", "percent": 8.0, "ageMa": 2.0,
            "summary": "The youngest human Class II (Betaretrovirus-like) ERV family (~8% of the human genome is ERV DNA overall). HERV-K proteins switch on inside 8-cell human embryos, activating an antiviral shield (IFITM1) that protects the embryo from new viral infections!",
        },
        {
            "id": "erv_rodent", "name": "Syncytin-A/B Retrovirus", "commonName": "Rodent Syncytin ERV",
            "group": "Class I (Gammaretrovirus-like)",
            "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class I (Gamma-like)"],
            "kind": "retrovirus", "target": "muridae",
            "label": "Syncytin-A/B Convergent Placenta (~20 Ma)", "ageMa": 20,
            "summary": "Completely independent of primate Syncytin-1/2, mice & rats hijacked TWO different Class I retroviruses (~20 Ma) to perform the exact same placental cell-fusion job!",
        },
        {
            "id": "erv_carnivora", "name": "Syncytin-Car1 Retrovirus", "commonName": "Carnivore Syncytin ERV",
            "group": "Class I (Gammaretrovirus-like)",
            "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class I (Gamma-like)"],
            "kind": "retrovirus", "target": "carnivora",
            "label": "Syncytin-Car1 Convergent Placenta (~60 Ma)", "ageMa": 60,
            "summary": "Dogs, cats, bears, and seals all share Syncytin-Car1 — an independent Class I retroviral envelope gene captured ~60 Ma, the oldest intact mammalian Syncytin known.",
        },
        {
            "id": "erv_ruminant", "name": "Syncytin-Rum1 Retrovirus", "commonName": "Ruminant Syncytin ERV",
            "group": "Class I (Gammaretrovirus-like)",
            "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class I (Gamma-like)"],
            "kind": "retrovirus", "target": "ruminantia",
            "label": "Syncytin-Rum1 Convergent Placenta (~30 Ma)", "ageMa": 30,
            "summary": "Cattle, sheep, and deer independently domesticated yet another Class I retrovirus (~30 Ma) to build their specialized ruminant placenta.",
        },
        {
            "id": "enjsrv", "name": "enJSRV (Sheep ERV)", "commonName": "Sheep Protective ERV",
            "group": "Class II (Betaretrovirus-like)",
            "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class II (Beta-like)"],
            "kind": "retrovirus", "target": "sheep",
            "label": "enJSRV Viral Immunity & Placenta (~5 Ma)", "ageMa": 5,
            "summary": "Endogenous Jaagsiekte sheep Betaretroviruses integrated into sheep DNA actually BLOCK modern infectious JSRV lung retroviruses from entering cells — viral DNA defending the host against its own viral cousins!",
        },
        {
            "id": "korv", "name": "KoRV (Koala Retrovirus)", "commonName": "Live Koala ERV",
            "group": "Class I (Gammaretrovirus-like)",
            "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class I (Gamma-like)"],
            "kind": "retrovirus", "target": "koala",
            "label": "KoRV Live Germline Invasion (Today!)", "ageMa": 0.05,
            "summary": "Koala Retrovirus (a live Gammaretrovirus) is actively endogenizing right now: northern Australian koalas carry ~100 inherited genomic copies while some southern populations are still uninfected — letting scientists watch how human ERVs originally entered our DNA!",
        },
        {
            "id": "erv_mabuya", "name": "Syncytin-Mab1 Retrovirus", "commonName": "Lizard Syncytin ERV",
            "group": "Class I (Gammaretrovirus-like)",
            "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class I (Gamma-like)"],
            "kind": "retrovirus", "target": "mabuya",
            "label": "Syncytin-Mab1 Lizard Placenta (~25 Ma)", "ageMa": 25,
            "summary": "Even outside mammals! Live-bearing Mabuya skinks independently captured a Class I retroviral envelope gene ~25 Ma to fuse cells in their reptile placenta.",
        },
        # --- Iconic Exogenous / Standalone Revtraviricetes (fleshing out the viral tree!) ---
        {
            "id": "hiv1", "name": "HIV-1 (Lentivirus)", "commonName": "Human Immunodeficiency Virus 1",
            "group": "Lentivirus",
            "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Lentivirus"],
            "kind": "retrovirus", "target": None,
            "label": "HIV-1 — Iconic Exogenous Lentivirus", "ageMa": None,
            "summary": "Human Immunodeficiency Virus 1 (HIV-1) is an exogenous Lentivirus that crossed into humans from chimpanzee SIVcpz in early 20th-century Central Africa. Unlike ERVs, HIV-1 infects somatic CD4+ T cells rather than germline DNA.",
        },
        {
            "id": "siv", "name": "SIV (Simian Lentivirus)", "commonName": "Simian Immunodeficiency Virus",
            "group": "Lentivirus",
            "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Lentivirus"],
            "kind": "retrovirus", "target": None,
            "label": "SIV — Ancient African Primate Lentivirus", "ageMa": None,
            "summary": "Simian Immunodeficiency Viruses circulate naturally in over 40 African primate species (including chimpanzees and sooty mangabeys), having co-evolved with primate innate-immunity genes like APOBEC3G and tetherin for millions of years.",
        },
        {
            "id": "fiv", "name": "FIV (Feline Lentivirus)", "commonName": "Feline Immunodeficiency Virus",
            "group": "Lentivirus",
            "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Lentivirus"],
            "kind": "retrovirus", "target": None,
            "label": "FIV — Big Cat & Domestic Cat Lentivirus", "ageMa": None,
            "summary": "Feline Immunodeficiency Virus infects domestic cats, lions, pumas, and hyenas worldwide — a close cousin of primate lentiviruses that helps virologists trace deep carnivore–virus co-evolution.",
        },
        {
            "id": "htlv1", "name": "HTLV-1 (Deltaretrovirus)", "commonName": "Human T-Lymphotropic Virus 1",
            "group": "Deltaretrovirus",
            "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Deltaretrovirus"],
            "kind": "retrovirus", "target": None,
            "label": "HTLV-1 — First Human Retrovirus Discovered (1980)", "ageMa": None,
            "summary": "Discovered in 1980 (Poiesz et al. PNAS), HTLV-1 was the very first retrovirus proven to infect humans. Its viral phylogeny closely mirrors ancient human migrations across Africa, Asia, and the Americas.",
        },
        {
            "id": "rsv", "name": "RSV (Rous Sarcoma Virus)", "commonName": "Rous Sarcoma Virus",
            "group": "Alpharetrovirus",
            "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Alpharetrovirus"],
            "kind": "retrovirus", "target": None,
            "label": "Rous Sarcoma Virus — Oncogenes & Reverse Transcriptase", "ageMa": None,
            "summary": "Isolated from chickens by Peyton Rous in 1911 (1966 Nobel Prize), RSV proved that viruses can cause cancer, led to the discovery of reverse transcriptase (Temin & Baltimore, 1975 Nobel), and revealed the first cellular oncogene (v-src)!",
        },
        {
            "id": "mlv", "name": "MLV (Murine Leukemia Virus)", "commonName": "Murine Leukemia Virus",
            "group": "Class I (Gammaretrovirus-like)",
            "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class I (Gamma-like)"],
            "kind": "retrovirus", "target": None,
            "label": "MLV — Classic Lab Gammaretrovirus", "ageMa": None,
            "summary": "Murine Leukemia Virus is the canonical Gammaretrovirus used to pioneer retroviral gene therapy vectors and study how exogenous viruses transition into endogenous germline copies.",
        },
        {
            "id": "mmtv", "name": "MMTV (Betaretrovirus)", "commonName": "Mouse Mammary Tumor Virus",
            "group": "Class II (Betaretrovirus-like)",
            "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class II (Beta-like)"],
            "kind": "retrovirus", "target": None,
            "label": "MMTV — Milk-Transmitted Betaretrovirus", "ageMa": None,
            "summary": "Mouse Mammary Tumor Virus is a milk-borne Betaretrovirus closely related to human HERV-K (HML-2) and sheep JSRV — famous for encoding a viral superantigen and hormone-responsive LTR promoter.",
        },
        {
            "id": "sfv", "name": "SFV (Simian Foamy Virus)", "commonName": "Simian Foamy Virus",
            "group": "Class III (Spuma / MaLR)",
            "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class III (Spuma / MaLR)"],
            "kind": "retrovirus", "target": None,
            "label": "Simian Foamy Virus — 450 Ma Co-Evolving Retrovirus", "ageMa": None,
            "summary": "Foamy viruses (Spumaretrovirinae) are the oldest known vertebrate retrovirus lineage (~450+ Ma, tracing back to jawed fishes!) and co-speciate faithfully alongside monkeys, apes, and mammals without causing disease.",
        },
        {
            "id": "camv", "name": "CaMV (Cauliflower Mosaic Virus)", "commonName": "Cauliflower Mosaic Virus",
            "group": "Caulimoviridae",
            "cladePath": ["Revtraviricetes", "Ortervirales", "Caulimoviridae"],
            "kind": "retrovirus", "target": None,
            "label": "CaMV — Reverse-Transcribing Plant Virus (35S Promoter)", "ageMa": None,
            "summary": "Cauliflower Mosaic Virus is a double-stranded DNA plant pararetrovirus in Order Ortervirales that replicates via reverse transcription. Its powerful 35S promoter became one of the most widely used tools in plant molecular biology.",
        },
        {
            "id": "hbv", "name": "HBV (Hepatitis B Virus)", "commonName": "Hepatitis B Virus",
            "group": "Hepadnaviridae",
            "cladePath": ["Revtraviricetes", "Blubervirales", "Hepadnaviridae"],
            "kind": "retrovirus", "target": None,
            "label": "Hepatitis B Virus — Reverse-Transcribing DNA Virus", "ageMa": None,
            "summary": "Hepatitis B Virus (Order Blubervirales, Family Hepadnaviridae) is a compact 3.2 kb circular DNA virus that still replicates through an RNA intermediate using a homologous Revtraviricetes reverse transcriptase!",
        },
    ]

    # =========================================================================
    # WHOLE-GENOME DUPLICATIONS (Golden Bark Rings!)
    # =========================================================================
    wgd_events = [
        {
            "node": "vertebrata",
            "label": "1R Vertebrate WGD (~500 Ma)",
            "ageMa": 500,
            "summary": "First Whole-Genome Duplication at the base of all vertebrates, doubling developmental regulatory genes (Hox, neural crest).",
        },
        {
            "node": "gnathostomata",
            "label": "2R Jawed-Vertebrate WGD (~450 Ma)",
            "ageMa": 450,
            "summary": "Second Whole-Genome Duplication (via ancient autotetraploidy/allotetraploidy) leaving jawed vertebrates with 4 Hox gene clusters and a massively expanded brain & skeletal toolkit!",
        },
        {
            "node": "teleostei",
            "label": "3R Teleost Fish WGD (~320 Ma)",
            "ageMa": 320,
            "summary": "Third Whole-Genome Duplication at the root of teleost fishes — fueling the evolutionary radiation of over 30,000 modern fish species.",
        },
        {
            "node": "salmonidae",
            "label": "4R Salmonid WGD (~80 Ma)",
            "ageMa": 80,
            "summary": "A fourth Whole-Genome Duplication in the ancestor of salmon and trout — parts of the salmon genome are STILL rediploidizing 80 million years later!",
        },
        {
            "node": "angiospermae",
            "label": "ε / ζ Flowering Plant WGDs (~192 Ma)",
            "ageMa": 192,
            "summary": "Two ancestral plant Whole-Genome Duplications diversified MADS-box floral genes, sparking Darwin's 'abominable mystery' of flowering plant dominance.",
        },
        {
            "node": "saccharomyces",
            "label": "Yeast Hybrid WGD (~100 Ma)",
            "ageMa": 100,
            "summary": "An ancient interspecies yeast hybridization doubled the genome ~100 Ma, enabling rapid aerobic ethanol fermentation (the Crabtree effect) used in baking and brewing!",
        },
    ]

    # =========================================================================
    # ALTERNATIVE GENE-TREE TOPOLOGIES (3D Ghost Filaments for ILS Discordance!)
    # =========================================================================
    alt_topologies = [
        {
            "node": "homininae",
            "primaryPct": 70,
            "summary": "Because Human, Chimp & Gorilla split in quick succession (~9 → 6.5 Ma), ~30% of human genomic loci disagree with the species tree via Incomplete Lineage Sorting (ILS)!",
            "alternatives": [
                {"from": "human", "to": "gorilla", "pct": 15, "label": "15% loci: Human + Gorilla sister (ILS)"},
                {"from": "chimp", "to": "gorilla", "pct": 15, "label": "15% loci: Chimp + Gorilla sister (ILS)"},
            ],
        },
        {
            "node": "metazoa",
            "primaryPct": 54,
            "summary": "Animal Root Debate: Chromosome synteny supports Ctenophora-sister (~54%), while ~34% of gene trees place Sponges (Porifera) at the base.",
            "alternatives": [
                {"from": "ctenophora", "to": "eumetazoa", "pct": 34, "label": "34% gene trees: Porifera-sister (Ctenophores + Eumetazoa)"},
            ],
        },
        {
            "node": "placentalia",
            "primaryPct": 44,
            "summary": "Rapid Cretaceous placental radiation: ~44% of loci support Boreoeutheria+Atlantogenata, while ~31% group Afrotheria+Boreoeutheria (Exafroplacentalia) and ~25% group Xenarthra+Boreoeutheria.",
            "alternatives": [
                {"from": "elephant", "to": "boreoeutheria", "pct": 31, "label": "31% loci: Epitheria (Afrotheria + Boreoeutheria)"},
                {"from": "armadillo", "to": "boreoeutheria", "pct": 25, "label": "25% loci: Exafroplacentalia (Xenarthra + Boreoeutheria)"},
            ],
        },
        {
            "node": "neoaves",
            "primaryPct": 36,
            "summary": "Post-asteroid K-Pg burst (66 Ma): Modern bird orders exploded so fast that 64% of gene trees conflict across Hummingbirds, Penguins, Crows & Songbirds (Stiller et al. 2024 Nature)!",
            "alternatives": [
                {"from": "hummingbird", "to": "penguin", "pct": 33, "label": "33% loci: Alternative Neoaves rapid-radiation grouping"},
                {"from": "penguin", "to": "crow", "pct": 31, "label": "31% loci: Alternative Neoaves rapid-radiation grouping"},
            ],
        },
    ]

    data = tb.build_json(reticulations, wgd_events, alt_topologies, viral_integrations, default_viral_mode="companionTree")
    out_path = os.path.join("web", "public", "data", "phylogenomics.fractal.json")
    with open(out_path, "w") as f:
        json.dump(data, f, separators=(",", ":"))
    size_kb = os.path.getsize(out_path) / 1024.0
    print(
        f"Built {out_path}: {data['nodeCount']} cellular nodes, {data['speciesCount']} leaves, "
        f"{len(data['reticulations'])} cellular reticulations, {len(data['viralIntegrations'])} external viral/transposon integrations, "
        f"{len(data['wgdEvents'])} WGDs, {len(data['altTopologies'])} ILS ({size_kb:.1f} KB)"
    )


if __name__ == "__main__":
    main()
