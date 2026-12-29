#!/usr/bin/env python3
"""
Builds `web/public/data/phylogenomics-mega.fractal.json`:
The flagship **Mega Phylogenomic Tree of Life** combining:
  - Full 3-Domain / Two-Domain Tree of Life backbone from LUCA (~3,900 Ma):
    Bacteria, Archaea (Asgard), Plants & Algae (including Citrus Hybrid Network &
    Polyploid Crops: Bread Wheat 6n, Arabica Coffee 4n, Canola 4n), SAR, Fungi
    (including Lager Yeast hybrid), and Invertebrate Metazoa (including Heliconius
    butterflies)
  - ALL 59,190 real living vertebrate species grafted directly from
    `web/public/data/vertebrates.fractal.json` (with full TimeTree divergence ages &
    26,699+ NCBI common names) + grafted archaic hominins (Neanderthal, Denisovan,
    Homo erectus, Australopithecus afarensis, West African Ghost Archaic) and
    Domestic Dog (Canis lupus familiaris)
  - Whole-genome gene concordance factors (gCF) across all ~68,000 nodes:
    enriched with real VertLife molecular support scores from `mammals.fractal.json`,
    curated peer-reviewed rapid-radiation gCF scores (Neoaves 36%, Placentalia 44%,
    Laurasiatheria 48%, Metazoa 54%, Homininae 70%, Panthera 48%, Heliconius 50%),
    and branch-length-informed gCF estimates so 3D Hanging Spanish Moss reveals
    rapid radiations across the entire 60,000-species tree!
  - Full phylogenomic overlays across all zoom scales:
      * 28 cellular reticulation thorny vines (endosymbiosis, HGT, hybrids, introgression)
      * 13 Whole-Genome Duplication wooden bark burls (1R/2R/3R/4R, Xenopus, Wheat 6n, etc.)
      * 9 3D Ghost Gene-Tree ILS Cloudograms
      * 29-branch miniature oak-bark Revtraviricetes Retrovirus Tree (19 host-integrating
        ERVs/retroelements with gossamer spider-web silk + 10 iconic standalone viruses:
        HIV-1, SIV, FIV, HTLV-1, RSV, MLV, MMTV, SFV, CaMV, HBV)
      * 4 Class II DNA Transposon Shelf Fungi (Transib RAG1/2 + 3 SPIN Space Invaders)
"""

import json
import math
import os


def main():
    vert_path = os.path.join("web", "public", "data", "vertebrates.fractal.json")
    mam_path = os.path.join("web", "public", "data", "mammals.fractal.json")
    with open(vert_path, "r") as f:
        vert = json.load(f)
    with open(mam_path, "r") as f:
        mam = json.load(f)

    # Map real VertLife mammal molecular support scores by lowercase scientific name
    mam_conf_by_name = {}
    mam_confs = mam.get("confidences", [])
    for idx, nm in enumerate(mam.get("names", [])):
        if nm and idx < len(mam_confs) and mam_confs[idx] >= 0:
            low = nm.strip().lower()
            if low not in mam_conf_by_name:
                mam_conf_by_name[low] = int(mam_confs[idx])

    # Keep the exact 8-color vertebrates palette at indices 0..7 so grafted nodes need zero remapping
    palette = list(vert["palette"])

    names = []
    ranks = []
    parents = []
    colors = []
    age_ma = []
    confidences = []
    glosses = []
    common_names = []
    id_by_key = {}

    def add(key, name, parent_key, rank, color_idx, age, conf, gloss="", common=""):
        idx = len(names)
        id_by_key[key] = idx
        names.append(name)
        ranks.append(rank)
        parents.append(-1 if parent_key is None else id_by_key[parent_key])
        colors.append(color_idx)
        age_ma.append(float(age))
        confidences.append(int(conf))
        glosses.append(gloss)
        common_names.append(common)
        return idx

    # =========================================================================
    # 1. LUCA & PROKARYOTES (Bacteria + Archaea / Asgard Two-Domain Tree)
    # =========================================================================
    add(
        "root", "LUCA (Mega Phylogenomic Tree of Life)", None, "root", 6, 3900.0, 96,
        "Last Universal Common Ancestor (~3.9 Ga) — uniting all domains of life, 59,000+ living vertebrates, hybrid crops, archaic hominins, endosymbiosis, WGDs, ILS & the external Revtraviricetes virosphere!",
        "Tree of Life",
    )

    # Bacteria
    add("bacteria", "Bacteria", "root", "domain", 1, 3700.0, 92,
        "Prokaryotic domain; donors of eukaryotic mitochondria & chloroplasts plus massive horizontal gene transfer", "Bacteria")
    add("proteobacteria", "Pseudomonadota (Proteobacteria)", "bacteria", "phylum", 1, 2900.0, 88,
        "Gram-negative bacteria including the ancestor of all eukaryotic mitochondria", "Proteobacteria")
    add("alphaproteo", "Alphaproteobacteria", "proteobacteria", "class", 1, 2300.0, 94,
        "Entered an Asgard archaeon ~1.9 Ga to become the eukaryotic mitochondrion!", "Mitochondrial Ancestor Clade")
    add("rickettsia", "Rickettsia prowazekii", "alphaproteo", "species", 1, 0.0, 98, "1.1 Mb intracellular mitochondrial relative", "Rickettsia")
    add("pelagibacter", "Pelagibacter ubique", "alphaproteo", "species", 1, 0.0, 97, "1.3 Mb ultra-compact SAR11 marine bacterium", "SAR11 Bacterium")
    add("rhizobium", "Rhizobium leguminosarum", "alphaproteo", "species", 1, 0.0, 96, "7.7 Mb nitrogen-fixing plant symbiont", "Root-Nodule Bacterium")
    add("agrobacterium", "Agrobacterium tumefaciens", "alphaproteo", "species", 1, 0.0, 99,
        "Natural genetic engineer: inserted T-DNA hormone genes into cultivated Sweet Potato ~8,000 years ago (Kyndt et al. 2015 PNAS)!", "Agrobacterium")
    add("wolbachia", "Wolbachia pipientis", "alphaproteo", "species", 1, 0.0, 99,
        "Endosymbiotic bacterium that transferred almost its entire chromosome directly into Drosophila!", "Wolbachia")

    add("gammaproteo", "Gammaproteobacteria", "proteobacteria", "class", 1, 2100.0, 91,
        "Major bacterial class famous for rapid plasmid-mediated horizontal gene transfer", "Gammaproteobacteria")
    add("ecoli", "Escherichia coli", "gammaproteo", "species", 1, 0.0, 99, "4.6 Mb genome; ~18% acquired via HGT", "E. coli")
    add("pseudomonas", "Pseudomonas aeruginosa", "gammaproteo", "species", 1, 0.0, 98, "6.3 Mb environmental genome", "Pseudomonas")

    add("terrabacteria", "Terrabacteria", "bacteria", "clade", 1, 3100.0, 84,
        "Oxygen-producing cyanobacteria and gram-positive bacteria", "Terrabacteria")
    add("cyanobacteria", "Cyanobacteria", "terrabacteria", "phylum", 6, 2500.0, 97,
        "Invented oxygenic photosynthesis & entered Eukaryotes ~1.5 Ga to become plant chloroplasts!", "Cyanobacteria")
    add("prochlorococcus", "Prochlorococcus marinus", "cyanobacteria", "species", 6, 0.0, 99, "Generates ~20% of Earth's oxygen", "Prochlorococcus")
    add("synechocystis", "Synechocystis sp. PCC 6803", "cyanobacteria", "species", 6, 0.0, 98, "Model photosynthetic cyanobacterium", "Synechocystis")
    add("nostoc", "Nostoc punctiforme", "cyanobacteria", "species", 6, 0.0, 97, "Filamentous nitrogen-fixing cyanobacterium", "Nostoc")

    add("gram_pos", "Bacillota & Actinomycetota", "terrabacteria", "clade", 1, 2600.0, 89, "Gram-positive bacteria", "Gram-Positive Bacteria")
    add("bacillus", "Bacillus subtilis", "gram_pos", "species", 1, 0.0, 98, "Model soil bacterium", "Bacillus subtilis")
    add("streptomyces", "Streptomyces coelicolor", "gram_pos", "species", 1, 0.0, 98, "Source of most natural antibiotics", "Streptomyces")

    # Archaea & Eukaryota (Eocyte Two-Domain Clade)
    add("archaea_euk", "Archaea & Eukaryota (Eocyte Clade)", "root", "superdomain", 4, 3500.0, 89,
        "Whole-genome phylogenomics nests Eukaryotes directly INSIDE Asgard Archaea", "Archaea & Eukaryotes")
    add("euryarchaeota", "Euryarchaeota", "archaea_euk", "phylum", 4, 3100.0, 91, "Methanogens and halophilic archaea", "Euryarchaeota")
    add("methanocaldococcus", "Methanocaldococcus jannaschii", "euryarchaeota", "species", 4, 0.0, 98, "First archaeal genome sequenced (1996)", "Deep-Vent Methanogen")
    add("halobacterium", "Halobacterium salinarum", "euryarchaeota", "species", 4, 0.0, 97, "Hypersaline archaeon with ~1,000 bacterial HGT genes", "Salt-Loving Archaeon")
    add("sulfolobus", "Sulfolobus acidocaldarius", "archaea_euk", "species", 4, 0.0, 96, "Acid-hot-spring TACK archaeon", "Sulfolobus")

    add("asgard_euk", "Asgardarchaeota + Eukaryota", "archaea_euk", "clade", 4, 2300.0, 62,
        "Phylogenomic sisterhood (gCF ~62%): Eukaryotes emerged from an Asgard archaeon + Alphaproteobacterium", "Asgard–Eukaryote Clade")
    add("asgard", "Asgardarchaeota", "asgard_euk", "superphylum", 4, 2100.0, 90,
        "Closest prokaryotic relatives of all complex life", "Asgard Archaea")
    add("prometheo", "Prometheoarchaeum syntrophicum", "asgard", "species", 4, 0.0, 96, "Cultured deep-sea Lokiarchaeon", "Lokiarchaeon")
    add("heimdall", "Heimdallarchaeum", "asgard", "species", 4, 0.0, 91, "Closest phylogenomic sister group to Eukaryota", "Heimdall Archaeon")

    # =========================================================================
    # 2. EUKARYOTA (Plants + Hybrid Crops, SAR, Fungi + Lager Yeast, Metazoa)
    # =========================================================================
    add("eukaryota", "Eukaryota", "asgard_euk", "domain", 0, 1900.0, 99,
        "Chimeric genome born from Asgard archaeal host + Alphaproteobacterial mitochondrion (~1.9 Ga)", "Eukaryotes")

    # 2.0 Amoebozoa (Giant Virus & Polinton Host)
    add("amoebozoa", "Amoebozoa", "eukaryota", "supergroup", 6, 1400.0, 94,
        "Free-living amoebae — evolutionary melting pots trading genes with Giant Viruses (Mimivirus, Pandoravirus, Tupanvirus)!", "Amoebae")
    add("acanthamoeba", "Acanthamoeba castellanii", "amoebozoa", "species", 6, 0.0, 98,
        "Host of 1.2–2.5 Mb Giant Viruses (Nucleocytoviricota) & Polinton/Maverick giant virus-like transposons!", "Acanthamoeba")

    # 2A. Archaeplastida (Plants, K-Pg WGDs, Citrus Hybrids & Polyploid Crops)
    add("archaeplastida", "Archaeplastida (Plants & Algae)", "eukaryota", "clade", 0, 1500.0, 95,
        "Captured a Cyanobacterium ~1.5 Ga in Primary Plastid Endosymbiosis!", "Plants & Algae")
    add("rhodophyta", "Porphyra umbilicalis", "archaeplastida", "species", 3, 0.0, 97,
        "Red Alga lineage that donated chloroplasts to kelp & diatoms via secondary endosymbiosis", "Red Alga (Nori)")
    add("viridiplantae", "Viridiplantae (Green Plants)", "archaeplastida", "clade", 0, 1100.0, 98, "Green algae and all land plants", "Green Plants")
    add("chlamy", "Chlamydomonas reinhardtii", "viridiplantae", "species", 0, 0.0, 99, "Model unicellular green alga", "Green Alga")
    add("embryophyta", "Embryophyta (Land Plants)", "viridiplantae", "clade", 0, 480.0, 99,
        "Colonized land ~480 Ma; acquired stress-tolerance genes via HGT from soil fungi & bacteria", "Land Plants")
    add("physcomitrium", "Physcomitrium patens", "embryophyta", "species", 0, 0.0, 98, "Model moss genome", "Spreading Earthmoss")
    add("hornwort", "Anthoceros agrestis", "embryophyta", "species", 0, 0.0, 97,
        "Hornwort bryophyte that horizontally donated the chimeric Neochrome photoreceptor to ferns ~179 Ma (Li et al. 2014 PNAS)!", "Field Hornwort")
    add("fern", "Ceratopteris richardii", "embryophyta", "species", 0, 0.0, 98,
        "Polypod fern enabled to thrive under dark flowering-plant canopies by stolen hornwort Neochrome!", "C-Fern")
    add("spermatophyta", "Spermatophyta (Seed Plants · ζ WGD)", "embryophyta", "clade", 0, 325.0, 99,
        "Ancestral ζ (zeta) Seed-Plant Whole-Genome Duplication (~319 Ma) doubled seed-development gene families!", "Seed Plants")
    add("ginkgo", "Ginkgo biloba", "spermatophyta", "species", 0, 0.0, 99, "10.6 Gb living-fossil gymnosperm genome", "Ginkgo")

    add("angiospermae", "Angiospermae (Flowering Plants · ε WGD)", "spermatophyta", "clade", 0, 192.0, 96,
        "Ancestral ε Whole-Genome Duplication (~192 Ma) fueled flowering plant dominance!", "Flowering Plants")
    add("amborella", "Amborella trichopoda", "angiospermae", "species", 0, 0.0, 97, "Sister to all other flowering plants", "Amborella")
    add("mesangiospermae", "Mesangiospermae (Core Flowering Plants)", "angiospermae", "clade", 0, 145.0, 41,
        "Kew 9,500-Genera (Zuntini 2024 Nature) & OneKP rapid-radiation ILS (gCF = 41%): Magnoliids, Monocots & Core Eudicots!", "Core Flowering Plants")
    add("magnolia", "Magnolia biondii", "mesangiospermae", "species", 0, 0.0, 97, "Magnoliid lineage in the Mesangiospermae 3-way rapid-radiation fork", "Magnolia")

    # Monocots (Orchids + Polyploid Grasses, Maize & Bread Wheat 6n)
    add("monocots", "Monocotyledonae (Monocots)", "mesangiospermae", "clade", 7, 132.0, 94,
        "Shaped by nested τ monocot WGD + K-Pg Orchid & Grass WGDs", "Monocots")
    add("orchid", "Phalaenopsis equestris", "monocots", "species", 7, 0.0, 97,
        "Orchidaceae K-Pg WGD (~66 Ma) fueled >28,000 orchid species!", "Moth Orchid")
    add("poaceae", "Poaceae (Grasses & Cereals)", "monocots", "family", 7, 70.0, 98,
        "Cereal crops shaped by nested WGDs and interspecies hybridization", "Grasses & Cereals")
    add("oryza", "Oryza sativa", "poaceae", "species", 7, 0.0, 99, "389 Mb rice genome with grass ρ WGD", "Rice")
    add("maize", "Zea mays", "poaceae", "species", 7, 0.0, 99, "Allotetraploid Maize WGD (~11 Ma) + massive TE expansion", "Maize / Corn")
    add("triticeae", "Triticeae (Wheat & Goatgrasses)", "poaceae", "tribe", 7, 12.0, 92,
        "Allopolyploid hybridization created Durum (4n) and Bread Wheat (6n = AABBDD)!", "Wheat & Relatives")
    add("einkorn", "Triticum urartu", "triticeae", "species", 7, 0.0, 99, "Wild diploid A-genome donor of wheat", "Wild Einkorn (AA)")
    add("speltoides", "Aegilops speltoides", "triticeae", "species", 7, 0.0, 98, "Wild diploid B-genome relative of wheat", "B-Genome Goatgrass (BB)")
    add("tauschii", "Aegilops tauschii", "triticeae", "species", 7, 0.0, 99, "Wild diploid D-genome donor giving bread wheat gluten elasticity", "D-Genome Goatgrass (DD)")
    add("durum", "Triticum turgidum", "triticeae", "species", 7, 0.0, 95, "Allotetraploid (4n = AABB) pasta wheat (~500 ka)", "Durum Pasta Wheat (4n)")
    add("bread_wheat", "Triticum aestivum", "triticeae", "species", 7, 0.0, 96, "Hexaploid (6n = AABBDD, 16 Gb!) Bread Wheat born ~8,500 yrs ago in Fertile Crescent", "Bread Wheat (6n)")

    # Core Eudicots (γ Hexaploidy 3x ~120 Ma!)
    add("eudicots", "Core Eudicots (γ Hexaploidy 3×)", "mesangiospermae", "clade", 0, 125.0, 96,
        "Every Core Eudicot (~75% of all flowering plants) descends from the γ Whole-Genome Triplication (~120 Ma)!", "Core Eudicots")
    add("quercus", "Quercus robur", "eudicots", "species", 0, 0.0, 98, "750 Mb English Oak genome", "English Oak")
    add("dionaea", "Dionaea muscipula", "eudicots", "species", 0, 0.0, 97,
        "Carnivory WGD (~60 Ma) repurposed duplicated root genes into insect-digesting snap traps!", "Venus Flytrap")
    add("sunflower", "Helianthus annuus", "eudicots", "species", 0, 0.0, 99,
        "Asteraceae K-Pg WGD burst (~66 Ma) driving >32,000 sunflower & daisy species!", "Sunflower")
    add("sweet_potato", "Ipomoea batatas", "eudicots", "species", 0, 0.0, 99,
        "Naturally transgenic crop: every cultivated sweet potato carries Agrobacterium T-DNA inserted ~8,000 years ago (Kyndt et al. 2015 PNAS)!", "Sweet Potato")
    add("dodder", "Cuscuta campestris", "eudicots", "species", 0, 0.0, 96,
        "Parasitic plant vine that stole >100 functional genes directly from host plants (Yang et al. 2019 Nature Plants)!", "Parasitic Dodder")

    # Rosaceae (Apple WGD + Octoploid Strawberry 8n)
    add("rosaceae", "Rosaceae (Apples & Strawberries)", "eudicots", "family", 0, 95.0, 95,
        "Maleae apple WGD + allo-octoploid (8n) Garden Strawberry!", "Rose Family")
    add("apple", "Malus domestica", "rosaceae", "species", 0, 0.0, 99, "Maleae WGD (~50 Ma) created fleshy pome fruits", "Apple")
    add("f_vesca", "Fragaria vesca", "rosaceae", "species", 0, 0.0, 99, "Wild diploid parent of octoploid garden strawberry", "Woodland Strawberry (2n)")
    add("f_iinumae", "Fragaria iinumae", "rosaceae", "species", 0, 0.0, 98, "Second diploid ancestor of octoploid strawberry", "Japanese Strawberry (2n)")
    add("strawberry", "Fragaria × ananassa", "rosaceae", "species", 0, 0.0, 94,
        "Allo-octoploid (8n!) combining 4 wild diploid genomes (Edger et al. 2019 Nature Genetics)!", "Garden Strawberry (8n)")

    # Brassica / Triangle of U & Arabidopsis
    add("brassicaceae", "Brassicaceae (Mustards & Canola)", "eudicots", "family", 0, 35.0, 98,
        "Famous Triangle of U allopolyploid hybrids + Arabidopsis thaliana", "Mustards & Brassicas")
    add("arabidopsis", "Arabidopsis thaliana", "brassicaceae", "species", 0, 0.0, 99, "Model plant genome (3 nested WGDs)", "Thale Cress")
    add("b_rapa", "Brassica rapa", "brassicaceae", "species", 0, 0.0, 99, "Turnip / Napa Cabbage (AA diploid parent of Canola)", "Turnip (AA)")
    add("b_oleracea", "Brassica oleracea", "brassicaceae", "species", 0, 0.0, 99, "Cabbage / Broccoli / Kale (CC diploid parent of Canola)", "Wild Cabbage (CC)")
    add("canola", "Brassica napus", "brassicaceae", "species", 0, 0.0, 97, "Allotetraploid Canola (AACC) hybrid (~7,500 yrs ago)", "Canola / Rapeseed (4n)")

    # Arabica Coffee 4n
    add("coffea", "Coffea (Coffee Genus)", "eudicots", "genus", 0, 10.0, 97,
        "Arabica coffee arose as a natural allotetraploid hybrid (~600 ka) of C. canephora × C. eugenioides", "Coffee")
    add("robusta", "Coffea canephora", "coffea", "species", 0, 0.0, 99, "Diploid Robusta parent of Arabica", "Robusta Coffee")
    add("eugenioides", "Coffea eugenioides", "coffea", "species", 0, 0.0, 99, "Sweet low-caffeine diploid parent of Arabica", "Eugenioides Coffee")
    add("arabica", "Coffea arabica", "coffea", "species", 0, 0.0, 97, "Allotetraploid (4n) Arabica Coffee (~600 ka, Salojärvi et al. 2024)", "Arabica Coffee (4n)")

    # Citrus Hybrid Web (Wu et al. 2018 Nature)
    add("citrus", "Citrus (Hybrid Fruit Network)", "eudicots", "genus", 2, 8.0, 74,
        "Almost every grocery-store citrus fruit is a complex genomic hybrid of wild Pomelo, Mandarin & Citron (Wu et al. 2018 Nature)!", "Citrus Fruits")
    add("citron", "Citrus medica", "citrus", "species", 2, 0.0, 99, "Pure ancestral wild Citron — father of Lemon & Key Lime", "Citron")
    add("pomelo", "Citrus maxima", "citrus", "species", 2, 0.0, 99, "Pure ancestral wild Pomelo — parent of Orange & Grapefruit", "Pomelo")
    add("mandarin", "Citrus reticulata", "citrus", "species", 2, 0.0, 98, "Ancestral Mandarin — parent of Sweet & Bitter Orange", "Mandarin")
    add("bitter_orange", "Citrus × aurantium", "citrus", "species", 2, 0.0, 88, "Pure F1 hybrid of Pomelo × Mandarin", "Bitter Orange")
    add("sweet_orange", "Citrus × sinensis", "citrus", "species", 2, 0.0, 86, "Complex hybrid (~25% Pomelo + ~75% Mandarin)", "Sweet Orange")
    add("grapefruit", "Citrus × paradisi", "citrus", "species", 2, 0.0, 90, "Caribbean backcross hybrid of Pomelo × Sweet Orange (~1750)", "Grapefruit")
    add("lemon", "Citrus × limon", "citrus", "species", 2, 0.0, 88, "Hybrid of Citron × Bitter Orange!", "Lemon")

    # 2B. SAR Supergroup
    add("sar", "SAR Supergroup (Kelp, Diatoms & Ciliates)", "eukaryota", "clade", 6, 1300.0, 88,
        "Shaped by secondary red-algal endosymbiosis & bacterial HGT", "SAR Protists")
    add("stramenopiles", "Stramenopiles", "sar", "clade", 6, 1000.0, 92,
        "Acquired photosynthesis by engulfing a Red Alga!", "Kelp & Diatoms")
    add("kelp", "Macrocystis pyrifera", "stramenopiles", "species", 6, 0.0, 97, "Giant Kelp forests", "Giant Kelp")
    add("diatom", "Phaeodactylum tricornutum", "stramenopiles", "species", 6, 0.0, 98, "~5% of genes acquired via bacterial HGT!", "Marine Diatom")
    add("paramecium", "Paramecium tetraurelia", "sar", "species", 6, 0.0, 96, "Ciliate genome with at least 3 WGDs!", "Paramecium")

    # 2C. Opisthokonta (Fungi + Lager Yeast & Animals)
    add("opisthokonta", "Opisthokonta (Fungi & Animals)", "eukaryota", "supergroup", 5, 1300.0, 96, "Fungi and Animals", "Fungi & Animals")
    add("fungi", "Fungi", "opisthokonta", "kingdom", 5, 1000.0, 98, "Compact eukaryotic genomes", "Fungi")
    add("saccharomyces_g", "Saccharomyces (Brewing Yeasts)", "fungi", "genus", 5, 25.0, 96,
        "Underwent hybrid WGD ~100 Ma + 15th-century cold-brewing Lager Yeast hybridization!", "Brewing Yeasts")
    add("saccharomyces", "Saccharomyces cerevisiae", "saccharomyces_g", "species", 5, 0.0, 99,
        "Baker's & Ale Yeast — ancestral hybrid WGD (~100 Ma) enabled Crabtree fermentation", "Baker's & Ale Yeast")
    add("eubayanus", "Saccharomyces eubayanus", "saccharomyces_g", "species", 5, 0.0, 99,
        "Cold-tolerant wild Patagonian/Tibetan yeast — parent of Lager Yeast!", "Wild Lager Parent")
    add("pastorianus", "Saccharomyces pastorianus", "saccharomyces_g", "species", 5, 0.0, 95,
        "Allopolyploid hybrid of S. cerevisiae × S. eubayanus born in 15th-century Bavarian cellars!", "Lager Yeast (Hybrid)")
    add("aspergillus", "Aspergillus nidulans", "fungi", "species", 5, 0.0, 98, "Filamentous mold genome", "Aspergillus Mold")
    add("mucor", "Mucoromycota (Carotenoid Fungi)", "fungi", "phylum", 5, 580.0, 95,
        "Donated carotenoid pigment biosynthesis genes directly to Pea Aphids via HGT (Moran & Jarvik 2010 Science)!", "Carotenoid Fungi")
    add("agaricus", "Agaricus bisporus", "fungi", "species", 5, 0.0, 98, "Button mushroom genome", "Button Mushroom")

    # 2D. Metazoa (Invertebrates + Heliconius Butterflies + Chordata)
    add("metazoa", "Metazoa (Animals)", "opisthokonta", "kingdom", 3, 780.0, 54,
        "Famous phylogenomic root debate (gCF ~54%: Ctenophora-sister vs Porifera-sister!)", "Animals")
    add("ctenophora", "Mnemiopsis leidyi", "metazoa", "species", 3, 0.0, 94,
        "Synteny phylogenomics (Schultz et al. 2023 Nature) places Ctenophores sister to all other animals!", "Comb Jelly")
    add("parahoxozoa", "ParaHoxozoa + Porifera", "metazoa", "clade", 3, 750.0, 58, "Sponges, cnidarians, and bilaterians", "Sponges & Bilaterians")
    add("porifera", "Amphimedon queenslandica", "parahoxozoa", "species", 3, 0.0, 96, "Great Barrier Reef demosponge", "Marine Sponge")
    add("eumetazoa", "Eumetazoa", "parahoxozoa", "clade", 3, 700.0, 92, "Cnidarians and Bilaterians", "True-Tissue Animals")
    add("cnidaria", "Nematostella vectensis", "eumetazoa", "species", 3, 0.0, 98, "Starlet Sea Anemone", "Starlet Sea Anemone")

    add("bilateria", "Bilateria", "eumetazoa", "clade", 3, 635.0, 98, "Bilaterally symmetrical animals", "Bilaterians")
    add("protostomia", "Protostomia (Insects, Rotifers & Mollusks)", "bilateria", "clade", 3, 600.0, 96,
        "Includes Heliconius butterflies, Anopheles malaria mosquitoes, Parasitoid Wasps, Whitefly, Pea Aphid & Bdelloid Rotifers!", "Protostomes")
    add("rotifer", "Adineta vaga", "protostomia", "species", 3, 0.0, 97,
        "Bdelloid Rotifer asexual for >40 Myr — survived by vacuuming ~8–10% of its functional genes from Bacteria, Fungi & Plants (Flot et al. 2013 Nature)!", "Bdelloid Rotifer")
    add("drosophila", "Drosophila ananassae", "protostomia", "species", 3, 0.0, 99,
        "Fruit fly that absorbed nearly an entire Wolbachia bacterial chromosome via HGT!", "Fruit Fly")
    add("octopus", "Octopus bimaculoides", "protostomia", "species", 3, 0.0, 98, "Cephalopod genome with massive RNA editing", "Two-Spot Octopus")
    add("pea_aphid", "Acyrthosiphon pisum", "protostomia", "species", 3, 0.0, 99,
        "Stole carotenoid pigment biosynthesis genes from Fungi ~50 Ma (Moran & Jarvik 2010 Science)!", "Pea Aphid")
    add("whitefly", "Bemisia tabaci", "protostomia", "species", 3, 0.0, 99,
        "First confirmed Plant → Insect functional HGT: stole plant gene BtPMaT1 to detoxify host leaves (Xia et al. 2021 Cell)!", "Sweetpotato Whitefly")
    add("cotesia", "Cotesia congregata (Braconid Wasp)", "protostomia", "species", 3, 0.0, 99,
        "Domesticated an entire Nudivirus (Bracovirus) ~103 Ma ago as a biological syringe against caterpillar immunity (Bézier et al. 2009 Science)!", "Braconid Parasitoid Wasp")
    add("hyposoter", "Hyposoter didymator (Ichneumonid Wasp)", "protostomia", "species", 3, 0.0, 99,
        "Independently domesticated an Ichnovirus polydnavirus into its own chromosomes!", "Ichneumonid Parasitoid Wasp")
    add("anopheles_complex", "Anopheles gambiae Complex (98% Autosome Swap)", "protostomia", "clade", 3, 1.85, 12,
        "Fontaine et al. (2015 Science): Rampant hybridization overwrote 98% of autosomal gene trees — ONLY the X chromosome preserves the true species tree (gCF = 12%)!", "Malaria Mosquito Complex")
    add("a_gambiae", "Anopheles gambiae", "anopheles_complex", "species", 3, 0.0, 66, "Primary African malaria vector carrying arid-adapted 2La inversion from A. arabiensis!", "African Malaria Mosquito")
    add("a_coluzzii", "Anopheles coluzzii", "anopheles_complex", "species", 3, 0.0, 68, "Exchanged pyrethroid insecticide resistance (kdr) with A. gambiae", "Coluzzii Mosquito")
    add("a_arabiensis", "Anopheles arabiensis", "anopheles_complex", "species", 3, 0.0, 62, "Swapped ~98% of autosomal gene trees with A. gambiae despite being X-sister to A. quadriannulatus!", "Arabiensis Mosquito")
    add("a_quadriannulatus", "Anopheles quadriannulatus", "anopheles_complex", "species", 3, 0.0, 82, "True X-chromosome sister of A. arabiensis!", "Cattle-Biting Anopheles")
    add("heliconius", "Heliconius (Mimicry Butterflies)", "protostomia", "genus", 3, 12.0, 50,
        "Neotropical butterflies famous for swapping red wing-pattern genes (optix) & hybrid speciation (Edelman et al. 2019 Science)!", "Heliconius Butterflies")
    add("h_melpomene", "Heliconius melpomene", "heliconius", "species", 3, 0.0, 98, "Postman Butterfly — donated optix red wing-pattern alleles!", "Postman Butterfly")
    add("h_cydno", "Heliconius cydno", "heliconius", "species", 3, 0.0, 97, "Co-parent of hybrid species H. heurippa", "Cydno Longwing")
    add("h_heurippa", "Heliconius heurippa", "heliconius", "species", 3, 0.0, 94, "Iconic homoploid hybrid butterfly species (~H. cydno × H. melpomene)!", "Heurippa Hybrid Butterfly")
    add("h_timareta", "Heliconius timareta", "heliconius", "species", 3, 0.0, 96, "Borrowed red optix mimicry alleles directly from H. melpomene!", "Timareta Longwing")

    add("deuterostomia", "Deuterostomia", "bilateria", "clade", 1, 580.0, 86, "Echinoderms and Chordates", "Deuterostomes")
    add("urchin", "Strongylocentrotus purpuratus", "deuterostomia", "species", 1, 0.0, 98, "Purple Sea Urchin", "Purple Sea Urchin")
    add("chordata", "Chordata", "deuterostomia", "phylum", 0, 555.0, 97, "Amphioxus, tunicates & all 59,000+ vertebrates", "Chordates")
    add("amphioxus", "Branchiostoma floridae", "chordata", "species", 0, 0.0, 98, "Single pre-1R/2R Hox cluster — vertebrate baseline!", "Florida Lancelet")
    add("ciona", "Ciona intestinalis", "chordata", "species", 0, 0.0, 98, "Invertebrate sister group to Vertebrata", "Sea Squirt")

    # =========================================================================
    # 3. GRAFT ALL 67,802 NODES (59,190 REAL SPECIES!) OF VERTEBRATES MEGA-TREE
    # =========================================================================
    vert_offset = len(names)
    chordata_id = id_by_key["chordata"]

    v_names = vert["names"]
    v_ranks = vert["ranks"]
    v_parents = vert["parents"]
    v_colors = vert["colors"]
    v_ages = vert["ageMa"]
    v_branch = vert["branchMa"]
    v_commons = vert.get("commonNames") or [""] * len(v_names)

    # Curated peer-reviewed gCF overrides for iconic vertebrate radiations & landmarks
    curated_gcf = {
        "vertebrata": 99,
        "gnathostomata": 99,
        "teleostei": 99,
        "salmonidae": 99,
        "tetrapoda": 99,
        "amphibia": 95,
        "mammalia": 99,
        "theria": 99,
        "eutheria": 44,          # Zoonomia Placentalia rapid root (44% gCF!)
        "boreoeutheria": 62,
        "laurasiatheria": 48,    # Zoonomia Laurasiatheria rapid burst (48% gCF!)
        "euarchontoglires": 74,
        "primates": 98,
        "simiiformes": 99,
        "catarrhini": 99,
        "hominoidea": 99,
        "hominidae": 84,
        "homininae": 70,         # Human/Chimp/Gorilla 70/15/15% ILS!
        "panthera": 48,          # Big-Cat rapid radiation ILS (48% gCF!)
        "aves": 99,
        "neoaves": 36,           # Stiller et al. 2024 363-Bird K-Pg burst (36% gCF!)
        "telluraves": 46,        # Core Landbird rapid burst (46% gCF!)
        "cichlidae": 68,
        "haplochromis": 52,      # Lake Victoria Cichlid hybrid swarm ILS!
        "geospiza": 64,          # Darwin's Finches adaptive radiation!
        "mysticeti": 42,         # Árnason et al. 2018 Baleen Whale reticulation & ILS!
        "balaenopteridae": 44,
        "papio": 44,             # Kuderna & Sørensen 2023 Science Baboon hybrid swarm!
        "macaca": 54,            # Macaque ancient introgression!
        "squamata": 97,
        "carnivora": 96,
        "ruminantia": 96,
    }

    curated_gloss = {
        "vertebrata": "1R Whole-Genome Duplication (~500 Ma) doubled ancestral Hox & neural crest toolkit!",
        "gnathostomata": "2R WGD (~450 Ma) + RetroMyelin ERV RNA element (Ghosh 2024 Cell — myelinated nerves!) + Transib DNA transposon (RAG1/2 adaptive antibodies)!",
        "clupea harengus": "Atlantic Herring — donated Type II Antifreeze Protein directly to Rainbow Smelt (>250 Myr apart!) via vertebrate-to-vertebrate HGT (Graham & Davies 2021)!",
        "osmerus mordax": "Rainbow Smelt — carries a >95%-identical Herring Type II Antifreeze Protein gene (including intron!) acquired via vertebrate HGT!",
        "mysticeti": "Árnason et al. (2018 Science Advances): Baleen whales radiated via a reticulated hybridization web (Blue × Fin, Humpback × Gray) with ~58% discordant gene trees!",
        "balaenoptera musculus": "Blue Whale — carries ~3.5% Fin Whale introgressed DNA from fertile Blue × Fin hybrids!",
        "monodon monoceros": "Narwhal — mother of the confirmed wild Greenland 'Narluga' (Narwhal × Beluga) hybrid (Skovrind et al. 2019)!",
        "papio": "Primate Genomes Project (Kuderna & Sørensen 2023 Science): all 6 African baboon species form a living reticulated hybrid swarm!",
        "macaca": "Asian macaques show pervasive ancient introgression (~25% Rhesus → Crab-Eating Macaque & hybrid Stump-Tailed Macaque)!",
        "haplorrhini": "Acquired endogenous Bornavirus nucleoprotein fossils (hsEBLN-1..4) ~40 Ma via LINE-1 reverse transcription (Horie et al. 2010 Nature)!",
        "myotis lucifugus": "Little Brown Bat — carries ~30 Ma endogenous Ebola/Marburg-like Filovirus DNA fossils (NIRVs, Taylor et al. 2010)!",
        "ictidomys tridecemlineatus": "13-Lined Ground Squirrel — expresses endogenous Bornavirus (itEBLN) as a live antiviral shield against Borna Disease Virus!",
        "teleostei": "3R Teleost Whole-Genome Duplication (~320 Ma) fueling 30,000+ ray-finned fish species!",
        "salmonidae": "4R Salmonid Whole-Genome Duplication (~80 Ma) — still actively rediploidizing!",
        "tetrapoda": "Domesticated Ty3/Gypsy retroviral capsid into Arc (~375 Ma) — neuronal RNA shuttles for memory!",
        "xenopus laevis": "Allotetraploid hybrid frog (WGD ~18 Ma) retaining asymmetric L & S subgenomes!",
        "theria": "Captured Sushi-ichi retrotransposon into PEG10/RTL1 (~160 Ma) — essential for placental development!",
        "eutheria": "Zoonomia 240-genome placental root (~100 Ma): rapid Cretaceous split with ~56% gene-tree discordance (gCF ~44%)!",
        "laurasiatheria": "Rapid Cretaceous burst (~82 Ma) of bats, horses, carnivores & whales/ruminants (gCF ~48%)!",
        "neoaves": "Stiller et al. (2024 Nature) 363-Bird K-Pg rapid burst (~66 Ma): 64% of gene trees conflict across modern birds (gCF ~36%)!",
        "telluraves": "Core Landbird rapid radiation (62 Ma): >50% whole-genome gene-tree discordance (gCF ~46%)!",
        "simiiformes": "Captured Syncytin-2 (HERV-FRD), MER41 interferon immune switches & THE1B birth-clock retroelement!",
        "catarrhini": "Captured Syncytin-1 (HERV-W) placenta fusion gene, HERV-E salivary amylase & HERV-H stem-cell chromatin enhancers!",
        "hominoidea": "Single AluY retrotransposon insertion in TBXT (~25 Ma) eliminated the tail in all apes & humans!",
        "hominidae": "Acquired ERV9 promoter guarding male germline (GTAp63) against DNA damage!",
        "homininae": "Textbook Incomplete Lineage Sorting: 70% loci group Human+Chimp, 15% Human+Gorilla, 15% Chimp+Gorilla!",
        "homo sapiens": "3.1 Gb T2T genome: ~8% ERVs, HERV-K 8-cell embryo shield, plus Neanderthal (~2%) & Denisovan (~4.5%) DNA!",
        "phascolarctos cinereus": "Actively undergoing KoRV retroviral germline endogenization in real time today!",
        "panthera": "Big-cat rapid radiation (~4 Ma) with ~52% gene-tree discordance & ancient Lion→Jaguar / Snow Leopard gene flow!",
        "haplochromis": "Lake Victoria hybrid swarm: ~500 endemic cichlid species erupted in <15,000 years!",
        "tympanoctomys barrerae": "Red Viscacha Rat — 102 chromosomes & ~8.4 Gb genome expansion!",
        "otolemur garnettii": "Greater Bushbaby — recipient of horizontal Space Invaders (SPIN) DNA transposon (~30 Ma)!",
        "echinops telfairi": "Lesser Hedgehog Tenrec — recipient of horizontal Space Invaders (SPIN) DNA transposon (~30 Ma)!",
        "anolis carolinensis": "Green Anole — recipient of horizontal Space Invaders (SPIN) DNA transposon (~30 Ma)!",
    }

    vert_id_by_lower = {}
    for vi in range(len(v_names)):
        nm = v_names[vi]
        low = nm.strip().lower() if nm else ""
        gid = vert_offset + vi
        if low and low not in vert_id_by_lower:
            vert_id_by_lower[low] = gid

        p_local = v_parents[vi]
        p_global = chordata_id if p_local < 0 else (vert_offset + p_local)

        # Whole-genome gene concordance (gCF): curated landmark -> real VertLife mammal score -> branch-length gCF model
        if low in curated_gcf:
            conf = curated_gcf[low]
        elif low in mam_conf_by_name:
            conf = mam_conf_by_name[low]
        else:
            bma = float(v_branch[vi]) if vi < len(v_branch) else 5.0
            if v_ranks[vi] == "species":
                conf = 98
            elif bma < 0.8:
                conf = 52
            elif bma < 2.0:
                conf = 64
            elif bma < 4.5:
                conf = 78
            elif bma < 9.0:
                conf = 90
            else:
                conf = 96

        names.append(nm)
        ranks.append(v_ranks[vi])
        parents.append(p_global)
        colors.append(int(v_colors[vi]))
        age_ma.append(float(v_ages[vi]))
        confidences.append(int(conf))
        glosses.append(curated_gloss.get(low, ""))
        common_names.append(v_commons[vi] if vi < len(v_commons) else "")

    def vid(sci_name):
        idx = vert_id_by_lower.get(sci_name.lower())
        if idx is None:
            raise KeyError(f"Could not find vertebrate taxon '{sci_name}' in vertebrates.fractal.json!")
        return idx

    # Helper to graft a fossil/domesticated species cleanly onto a grafted vertebrate parent ID
    def graft(key, name, parent_id, rank, color_idx, age, conf, gloss="", common=""):
        idx = len(names)
        id_by_key[key] = idx
        names.append(name)
        ranks.append(rank)
        parents.append(parent_id)
        colors.append(color_idx)
        age_ma.append(float(age))
        confidences.append(int(conf))
        glosses.append(gloss)
        common_names.append(common)
        return idx

    # Graft Archaic Hominins right alongside Homo sapiens inside Homininae / Homo!
    homo_id = vid("Homo")
    homo_color = colors[homo_id]
    graft("neanderthal", "Homo neanderthalensis", homo_id, "species", homo_color, 0.04, 98,
          "Extinct (~40 ka) — contributed ~2% DNA to all non-African humans + received early H. sapiens DNA!", "Neanderthal")
    graft("denisova", "Homo denisova", homo_id, "species", homo_color, 0.04, 98,
          "Extinct (~40 ka) — contributed ~4.5% to Oceanian genomes & Tibetan EPAS1 high-altitude gene!", "Denisovan")
    graft("erectus", "Homo erectus", homo_id, "species", homo_color, 0.11, 93,
          "Extinct (~1.9–0.11 Ma) — likely contributed super-archaic ghost DNA into Denisovans", "Homo erectus")
    graft("ghost_w_africa", "West African Ghost Archaic", homo_id, "clade", homo_color, 0.15, 58,
          "Extinct unsampled archaic African hominin detected in modern West African genomes (Durvasula & Sankararaman 2020)", "West African Ghost Hominin")
    graft("afarensis", "Australopithecus afarensis", vid("Homininae"), "species", homo_color, 2.9, 94,
          "Extinct (~3.9–2.9 Ma; 'Lucy') — iconic bipedal hominin relative", "Lucy (A. afarensis)")

    # Graft Domestic Dog inside Canis for the famous CBD103 black-coat introgression into wild wolves
    canis_id = vid("Canis")
    graft("dog", "Canis lupus familiaris", canis_id, "subspecies", colors[canis_id], 0.0, 99,
          "Domesticated ~20–30 ka — transferred the dominant black-coat CBD103 allele back into wild North American Gray Wolves!", "Domestic Dog")

    # =========================================================================
    # 4. RECOMPUTE LEAF COUNTS & BRANCH LENGTHS FOR COMPLETE ~68,000-NODE TREE
    # =========================================================================
    n = len(names)
    children = [[] for _ in range(n)]
    for i in range(1, n):
        p = parents[i]
        if p >= 0:
            children[p].append(i)

    # Iterative BFS depth + bottom-up leafCount (safe for 68,000+ nodes without recursion)
    depths = [0] * n
    order = [0]
    head = 0
    while head < len(order):
        u = order[head]
        head += 1
        du = depths[u] + 1
        for c in children[u]:
            depths[c] = du
            order.append(c)

    leaf_counts = [0] * n
    for u in reversed(order):
        if not children[u]:
            leaf_counts[u] = 1
        else:
            leaf_counts[u] = sum(leaf_counts[c] for c in children[u])

    branch_ma = [0.0] * n
    for i in range(1, n):
        p = parents[i]
        dt = max(0.05, age_ma[p] - age_ma[i])
        branch_ma[i] = round(dt, 3)

    # =========================================================================
    # 5. CELLULAR RETICULATION THORNY VINES (28 LANDMARKS ACROSS ALL SCALES!)
    # =========================================================================
    def nid(ref):
        if ref in id_by_key:
            return id_by_key[ref]
        return vid(ref)

    reticulations = [
        # Deep-time Endosymbiosis (1x Overview)
        {"from": nid("alphaproteo"), "to": nid("eukaryota"), "kind": "endosymbiosis",
         "label": "Mitochondria Endosymbiosis (~1.9 Ga)", "percent": 10.0, "ageMa": 1900.0,
         "summary": "An Alphaproteobacterium was engulfed by an Asgard Archaeon ~1.9 billion years ago, transferring hundreds of bacterial genes to the host nucleus and creating mitochondria — powering all complex eukaryotic life."},
        {"from": nid("cyanobacteria"), "to": nid("archaeplastida"), "kind": "endosymbiosis",
         "label": "Chloroplast Endosymbiosis (~1.5 Ga)", "percent": 18.0, "ageMa": 1500.0,
         "summary": "An ancestral eukaryote engulfed a photosynthetic Cyanobacterium ~1.5 billion years ago, transforming it into the chloroplast and giving rise to all algae and land plants."},
        {"from": nid("rhodophyta"), "to": nid("stramenopiles"), "kind": "endosymbiosis",
         "label": "Secondary Red-Algal Plastid (~1.0 Ga)", "percent": 8.0, "ageMa": 1000.0,
         "summary": "Ancestral Stramenopiles (giant kelp & marine diatoms) engulfed an entire eukaryotic Red Alga, acquiring photosynthesis second-hand!"},

        # Cross-Domain & Vertebrate Horizontal Gene Transfer
        {"from": nid("gammaproteo"), "to": nid("diatom"), "kind": "hgt",
         "label": "Bacterial HGT into Diatoms (~5% genes)", "percent": 5.0, "ageMa": 200.0,
         "summary": "Marine diatoms absorbed hundreds of bacterial genes (~5% of their genome, Bowler et al. 2008 Nature), acquiring an animal-like urea cycle that let them dominate Earth's oceans!"},
        {"from": nid("Squamata"), "to": nid("Bos taurus"), "kind": "hgt",
         "label": "BovB Retrotransposon Jump (~25% of Cow DNA!)", "percent": 25.0, "ageMa": 35.0,
         "summary": "Parasitic ticks carried the BovB retroelement horizontally from snakes/lizards directly into ancestral ruminants (Walsh et al. 2013 PNAS) — today BovB copies make up ~25% of the entire cow genome!"},

        # Cross-Kingdom "Stolen Genes" (HGT Studies)
        {"from": nid("eudicots"), "to": nid("whitefly"), "kind": "hgt",
         "label": "Plant → Whitefly Toxin-Shield Gene (BtPMaT1 · Xia 2021 Cell)", "percent": 0.2, "ageMa": 60.0,
         "summary": "The Sweetpotato Whitefly (Bemisia tabaci) stole a flowering-plant detoxification gene (BtPMaT1) via HGT (Xia et al. 2021 Cell), letting it neutralize plant toxins across >600 crop species!"},
        {"from": nid("mucor"), "to": nid("pea_aphid"), "kind": "hgt",
         "label": "Fungi → Pea Aphid Carotenoid Pigment Genes (Moran 2010 Science)", "percent": 0.3, "ageMa": 50.0,
         "summary": "Pea Aphids stole an entire fungal carotenoid enzyme cassette (Moran & Jarvik 2010 Science) to synthesize their own red/green camouflage pigments!"},
        {"from": nid("hornwort"), "to": nid("fern"), "kind": "hgt",
         "label": "Hornwort → Fern Neochrome Photoreceptor (Li 2014 PNAS)", "percent": 0.1, "ageMa": 179.0,
         "summary": "A single horizontal transfer of the chimeric red+blue light sensor Neochrome from Hornworts into Ferns ~179 Ma let ferns thrive beneath shady angiosperm canopies!"},
        {"from": nid("Clupea harengus"), "to": nid("Osmerus mordax"), "kind": "hgt",
         "label": "Herring → Smelt Type II Antifreeze Protein (Vertebrate HGT!)", "percent": 0.1, "ageMa": 20.0,
         "summary": "Separated by >250 Myr, Atlantic Herring and Rainbow Smelt share a >95%-identical Type II Antifreeze Protein gene — including its intron! — one of the cleanest confirmed vertebrate-to-vertebrate HGTs (Graham & Davies 2021)."},
        {"from": nid("gammaproteo"), "to": nid("rotifer"), "kind": "hgt",
         "label": "Bacteria → Bdelloid Rotifer (~8–10% Genome HGT!)", "percent": 9.0, "ageMa": 30.0,
         "summary": "Bdelloid rotifers (Adineta vaga) survived 40+ Myr without sex by vacuuming ~8–10% of their functional genes from Bacteria, Fungi & Plants (Flot et al. 2013 Nature)!"},
        {"from": nid("agrobacterium"), "to": nid("sweet_potato"), "kind": "hgt",
         "label": "Agrobacterium → Sweet Potato Natural GMO (~8 ka)", "percent": 0.1, "ageMa": 0.008,
         "summary": "Every cultivated Sweet Potato carries Agrobacterium T-DNA genes naturally inserted ~8,000 years ago — a natural transgenic crop (Kyndt et al. 2015 PNAS)!"},
        {"from": nid("eudicots"), "to": nid("dodder"), "kind": "hgt",
         "label": "Host Plants → Parasitic Dodder (>100 Stolen Genes!)", "percent": 1.5, "ageMa": 15.0,
         "summary": "Parasitic Dodder vines (Cuscuta) siphon >100 functional protein-coding genes directly from host plants through feeding haustoria (Yang et al. 2019 Nature Plants)."},
        {"from": nid("wolbachia"), "to": nid("drosophila"), "kind": "hgt",
         "label": "Wolbachia → Drosophila Whole-Chromosome HGT", "percent": 1.2, "ageMa": 0.5,
         "summary": "Nearly the entire ~1.2 Mb bacterial chromosome of Wolbachia pipientis integrated directly into chromosome 2 of Drosophila ananassae (Dunning Hotopp et al. 2007 Science)!"},

        # Anopheles 98% Autosomal Introgression (Fontaine 2015 Science)
        {"from": nid("a_arabiensis"), "to": nid("a_gambiae"), "kind": "introgression",
         "label": "98% Autosomal Introgression (A. arabiensis ↔ A. gambiae)", "percent": 62.0, "ageMa": 0.9,
         "summary": "Rampant hybridization between A. arabiensis and A. gambiae overwrote 98% of autosomal gene trees, leaving only the X chromosome to preserve the true species tree (Fontaine et al. 2015 Science)!"},
        {"from": nid("a_arabiensis"), "to": nid("a_coluzzii"), "kind": "introgression",
         "label": "2La Arid-Climate Inversion Flow (Anopheles)", "percent": 15.0, "ageMa": 0.5,
         "summary": "The giant 22 Mb 2La chromosomal inversion jumped from arid-adapted A. arabiensis into A. gambiae & A. coluzzii!"},

        # 233-Primate Baboon & Macaque Reticulation (Kuderna 2023 Science)
        {"from": nid("Papio anubis"), "to": nid("Papio cynocephalus"), "kind": "introgression",
         "label": "Olive → Yellow Baboon Introgression (Kuderna & Sørensen 2023)", "percent": 18.0, "ageMa": 0.15,
         "summary": "Active adaptive introgression between Olive and Yellow Baboons in East Africa — a living parallel to archaic human admixture (Sørensen & Kuderna 2023 Science)!"},
        {"from": nid("Macaca mulatta"), "to": nid("Macaca fascicularis"), "kind": "introgression",
         "label": "Rhesus → Crab-Eating Macaque Introgression (~25%)", "percent": 25.0, "ageMa": 0.4,
         "summary": "Mainland Crab-Eating Macaques carry up to ~30% introgressed DNA from Rhesus Macaques!"},
        {"from": nid("Macaca nemestrina"), "to": nid("Macaca arctoides"), "kind": "hybrid",
         "label": "Hybrid Origin of Stump-Tailed Macaque (M. arctoides)", "percent": 32.0, "ageMa": 1.8,
         "summary": "Whole-genome phylogenomics revealed Stump-Tailed Macaque originated via ancient interspecies hybridization among ancestral macaque lineages!"},

        # Baleen Whales & Cetacean Reticulation (Árnason 2018 Sci Adv)
        {"from": nid("Balaenoptera physalus"), "to": nid("Balaenoptera musculus"), "kind": "introgression",
         "label": "Blue × Fin Whale Introgression (~3.5% DNA · Árnason 2018)", "percent": 3.5, "ageMa": 0.5,
         "summary": "Blue Whales carry ~3.5% Fin Whale DNA from fertile Blue × Fin hybrids across ~8.5 Myr of divergence (Árnason et al. 2018 Sci Adv; Jossey et al. 2024)!"},
        {"from": nid("Megaptera novaeangliae"), "to": nid("Eschrichtius robustus"), "kind": "introgression",
         "label": "Humpback × Gray Whale Ancient Introgression", "percent": 6.0, "ageMa": 5.0,
         "summary": "Ancient Miocene gene flow linked Gray Whales, Humpbacks & Fin Whales during the baleen-whale radiation (Árnason et al. 2018)!"},
        {"from": nid("Delphinapterus leucas"), "to": nid("Monodon monoceros"), "kind": "hybrid",
         "label": "Narwhal × Beluga ('Narluga' Hybrid · Skovrind 2019)", "percent": 50.0, "ageMa": 0.001,
         "summary": "Ancient DNA from a Greenland whale skull confirmed a wild first-generation Narwhal mother × Beluga father 'Narluga' hybrid (Skovrind et al. 2019)!"},

        # African Great Lakes Cichlid Swarms (Tanganyika + Malawi + Victoria)
        {"from": nid("Neolamprologus brichardi"), "to": nid("Tropheus moorii"), "kind": "introgression",
         "label": "Lake Tanganyika Inter-Tribal Introgression (Ronco 2021 Nature)", "percent": 8.0, "ageMa": 6.0,
         "summary": "240 Lake Tanganyika cichlid species erupted in <10 Myr out of ancestral inter-lineage hybridization (Ronco et al. 2021 Nature)!"},
        {"from": nid("Astatotilapia calliptera"), "to": nid("Maylandia zebra"), "kind": "introgression",
         "label": "Riverine → Lake Malawi 800-Species Flock (Malinsky 2018)", "percent": 11.0, "ageMa": 0.3,
         "summary": "Riverine Astatotilapia calliptera repeatedly injected fresh alleles into the 800-species Lake Malawi adaptive radiation (Malinsky et al. 2018 Nature E&E)!"},

        # Octoploid Garden Strawberry 8n
        {"from": nid("f_iinumae"), "to": nid("strawberry"), "kind": "hybrid",
         "label": "4 Wild Diploids → Octoploid Strawberry (8n · Edger 2019)", "percent": 50.0, "ageMa": 1.1,
         "summary": "Garden Strawberry (Fragaria × ananassa) is an allo-octoploid (8n) uniting four distinct wild diploid strawberry subgenomes (Edger et al. 2019 Nature Genetics)!"},

        # Archaic Hominin & Great Ape Introgression (blooms inside Primates -> Homininae!)
        {"from": nid("neanderthal"), "to": nid("Homo sapiens"), "kind": "introgression",
         "label": "Neanderthal Introgression (~2% DNA · ~55 ka)", "percent": 2.0, "ageMa": 0.055,
         "summary": "Interbreeding ~55,000 years ago left ~1.8–2.4% Neanderthal DNA in non-African modern humans, including innate-immunity (TLR), skin keratin, and cold-metabolism alleles."},
        {"from": nid("denisova"), "to": nid("Homo sapiens"), "kind": "introgression",
         "label": "Denisovan Introgression & EPAS1 (~4.5% · ~45 ka)", "percent": 4.5, "ageMa": 0.045,
         "summary": "Ancient interbreeding contributed ~4–5% Denisovan DNA to Oceanian populations and gave modern Tibetans the EPAS1 high-altitude hypoxia-adaptation gene!"},
        {"from": nid("neanderthal"), "to": nid("denisova"), "kind": "hybrid",
         "label": "Neanderthal × Denisovan ('Denny' F1 Hybrid · ~90 ka)", "percent": 1.5, "ageMa": 0.09,
         "summary": "A 90,000-year-old bone fragment from Denisova Cave ('Denny', Slon et al. 2018 Nature) belonged to a first-generation hybrid girl with a Neanderthal mother and a Denisovan father!"},
        {"from": nid("ghost_w_africa"), "to": nid("Homo sapiens"), "kind": "introgression",
         "label": "African Ghost Archaic → Modern Humans (~4% · ~43 ka)", "percent": 4.0, "ageMa": 0.043,
         "summary": "Whole-genome modeling (Durvasula & Sankararaman 2020) uncovered ~2–8% ancestry in West African genomes from an unsampled archaic African hominin lineage!"},
        {"from": nid("Pan paniscus"), "to": nid("Pan troglodytes"), "kind": "introgression",
         "label": "Ancient Bonobo → Chimpanzee Gene Flow (~1% · ~350 ka)", "percent": 1.0, "ageMa": 0.35,
         "summary": "Central and eastern chimpanzees carry ~1% Bonobo DNA from ancient post-split interbreeding across the Congo River (de Manuel et al. 2016 Science)."},

        # Carnivores, Bears, Big Cats, Birds & Cichlids
        {"from": nid("Ursus maritimus"), "to": nid("Ursus arctos"), "kind": "introgression",
         "label": "Polar → Brown Bear Introgression (~6% Arctic DNA)", "percent": 6.0, "ageMa": 0.12,
         "summary": "Repeated Pleistocene hybridization infused ~2–9% Polar Bear ancestry into Alaskan ABC-Island & Irish Brown Bears (Cahill et al. 2015)."},
        {"from": nid("Canis latrans"), "to": nid("Canis lupus"), "kind": "introgression",
         "label": "Coyote ↔ Wolf Introgression (~15%)", "percent": 15.0, "ageMa": 0.02,
         "summary": "Extensive North American wolf–coyote admixture shaped Eastern Wolves and Great Lakes wolves."},
        {"from": nid("dog"), "to": nid("Canis lupus"), "kind": "introgression",
         "label": "Domestic Dog → Gray Wolf Black Coat (CBD103)", "percent": 2.0, "ageMa": 0.005,
         "summary": "Black North American gray wolves inherited their melanistic CBD103 coat-color gene directly from ancient Indigenous domestic dogs (Anderson et al. 2009 Science)!"},
        {"from": nid("Panthera leo"), "to": nid("Panthera onca"), "kind": "introgression",
         "label": "Lion → Jaguar Ancient Introgression (Figueiró et al. 2017)", "percent": 4.0, "ageMa": 2.0,
         "summary": "Big-cat whole genomes revealed ancient Lion-lineage introgression into Jaguars, including vision-related genes (Figueiró et al. 2017 Science Advances)."},
        {"from": nid("Panthera uncia"), "to": nid("Panthera tigris"), "kind": "introgression",
         "label": "Snow Leopard ↔ Tiger High-Altitude Admixture", "percent": 3.0, "ageMa": 1.8,
         "summary": "Snow Leopards and Tigers exchanged alleles after diverging during the rapid Panthera big-cat radiation."},
        {"from": nid("Geospiza scandens"), "to": nid("Geospiza fortis"), "kind": "introgression",
         "label": "Darwin's Finch Beak Gene (ALX1/HMGA2)", "percent": 5.0, "ageMa": 0.01,
         "summary": "Hybridization among Galápagos Darwin's finches transfers beak-shape genes (ALX1, HMGA2) directly between species within a single drought generation (Lamichhaney et al. 2015 Nature)!"},
        {"from": nid("Oreochromis niloticus"), "to": nid("Haplochromis"), "kind": "hybrid",
         "label": "Hybrid Swarm Fueling 500 Lake Victoria Cichlids", "percent": 20.0, "ageMa": 0.15,
         "summary": "Ancient hybridization between distant Nile and Congo cichlid lineages injected massive standing variation that fueled the explosive radiation of 500 Lake Victoria cichlids in <15,000 years (Meier et al. 2017)!"},

        # Heliconius Butterflies
        {"from": nid("h_melpomene"), "to": nid("h_timareta"), "kind": "introgression",
         "label": "Heliconius optix Red Mimicry Gene Swap", "percent": 6.0, "ageMa": 1.2,
         "summary": "Heliconius timareta literally borrowed the optix red wing-pattern gene cassette from H. melpomene to match local Müllerian mimicry rings (Edelman et al. 2019 Science)!"},
        {"from": nid("h_melpomene"), "to": nid("h_heurippa"), "kind": "hybrid",
         "label": "Heliconius heurippa Hybrid Speciation", "percent": 18.0, "ageMa": 0.4,
         "summary": "Heliconius heurippa is a textbook animal homoploid hybrid species formed by natural hybridization between H. cydno and H. melpomene!"},

        # Iconic Plant & Yeast Hybrids (Citrus, Wheat 6n, Coffee 4n, Canola 4n, Lager Yeast)
        {"from": nid("pomelo"), "to": nid("sweet_orange"), "kind": "hybrid",
         "label": "Pomelo → Sweet Orange Hybrid (~25% Pomelo)", "percent": 25.0, "ageMa": 0.01,
         "summary": "Sweet Orange (Citrus × sinensis) is a complex interspecies hybrid carrying ~25% Pomelo and ~75% Mandarin ancestry (Wu et al. 2018 Nature)!"},
        {"from": nid("pomelo"), "to": nid("grapefruit"), "kind": "hybrid",
         "label": "Pomelo × Sweet Orange → Grapefruit (~1750)", "percent": 63.0, "ageMa": 0.001,
         "summary": "Grapefruit arose spontaneously in 18th-century Barbados as a natural backcross hybrid between Pomelo and Sweet Orange!"},
        {"from": nid("citron"), "to": nid("lemon"), "kind": "hybrid",
         "label": "Citron × Bitter Orange → Lemon Hybrid", "percent": 50.0, "ageMa": 0.002,
         "summary": "Every Lemon is a direct hybrid of a Citron pollen parent crossed with a Bitter Orange seed parent!"},
        {"from": nid("speltoides"), "to": nid("durum"), "kind": "hybrid",
         "label": "B-Genome Goatgrass → Durum Pasta Wheat (4n)", "percent": 50.0, "ageMa": 0.5,
         "summary": "Wild B-genome goatgrass hybridized with Einkorn (AA) ~500 ka to create tetraploid Durum Pasta Wheat (AABB)."},
        {"from": nid("tauschii"), "to": nid("bread_wheat"), "kind": "hybrid",
         "label": "D-Genome Goatgrass → Bread Wheat (6n = AABBDD)", "percent": 33.0, "ageMa": 0.0085,
         "summary": "Around 8,500 years ago, tetraploid Emmer/Durum Wheat crossed with wild Aegilops tauschii (DD) to create hexaploid Bread Wheat (6n = AABBDD, 16 Gb)!"},
        {"from": nid("robusta"), "to": nid("arabica"), "kind": "hybrid",
         "label": "Robusta × Eugenioides → Arabica Coffee (4n)", "percent": 50.0, "ageMa": 0.6,
         "summary": "Arabica Coffee arose ~600,000 years ago from a single natural allopolyploid hybridization between Coffea canephora and C. eugenioides (Salojärvi et al. 2024 Nature Genetics)!"},
        {"from": nid("b_rapa"), "to": nid("canola"), "kind": "hybrid",
         "label": "Triangle of U: Turnip × Cabbage → Canola (4n)", "percent": 50.0, "ageMa": 0.0075,
         "summary": "Canola / Rapeseed (Brassica napus, AACC) formed ~7,500 years ago by hybridizing Turnip (AA) and Cabbage (CC) (Chalhoub et al. 2014 Science)."},
        {"from": nid("eubayanus"), "to": nid("pastorianus"), "kind": "hybrid",
         "label": "S. cerevisiae × S. eubayanus → Lager Yeast", "percent": 50.0, "ageMa": 0.0005,
         "summary": "Cold-brewing Lager Yeast (S. pastorianus) was born in 15th-century Bavarian cellars when Ale Yeast hybridized with cold-tolerant wild S. eubayanus (Libkind et al. 2011 PNAS)!"},
    ]

    # =========================================================================
    # 6. WHOLE-GENOME DUPLICATIONS (13 WOODEN BARK BURLS ACROSS ALL LIFE!)
    # =========================================================================
    wgd_events = [
        {"node": nid("Vertebrata"), "label": "1R Vertebrate WGD (~500 Ma)", "ageMa": 500.0,
         "summary": "First Whole-Genome Duplication at the base of all vertebrates, doubling developmental regulatory genes (Hox, neural crest)."},
        {"node": nid("Gnathostomata"), "label": "2R Jawed-Vertebrate WGD (~450 Ma)", "ageMa": 450.0,
         "summary": "Second Whole-Genome Duplication leaving jawed vertebrates with 4 Hox gene clusters and a massively expanded brain & skeletal toolkit!"},
        {"node": nid("Teleostei"), "label": "3R Teleost Fish WGD (~320 Ma)", "ageMa": 320.0,
         "summary": "Third Whole-Genome Duplication at the root of teleost fishes — fueling the evolutionary radiation of over 30,000 modern fish species."},
        {"node": nid("Salmonidae"), "label": "4R Salmonid WGD (~80 Ma)", "ageMa": 80.0,
         "summary": "A fourth Whole-Genome Duplication in the ancestor of salmon and trout — parts of the salmon genome are STILL rediploidizing 80 million years later!"},
        {"node": nid("Xenopus laevis"), "label": "Xenopus Allotetraploid WGD (~18 Ma)", "ageMa": 18.0,
         "summary": "Two extinct frog species hybridized ~18 Ma and doubled their combined genome (Session et al. 2016 Nature), leaving Xenopus laevis with asymmetric L and S subgenomes!"},
        {"node": nid("Tympanoctomys barrerae"), "label": "Red Viscacha Rat 102-Chr Expansion", "ageMa": 6.0,
         "summary": "Tympanoctomys barrerae possesses 102 chromosomes and an ~8.4 Gb genome — the largest chromosome count and genome expansion among mammals!"},
        {"node": nid("spermatophyta"), "label": "ζ (Zeta) Seed-Plant WGD (~319 Ma)", "ageMa": 319.0,
         "summary": "Ancestral seed-plant genome doubling (Jiao et al. 2011 Nature) that diversified seed-development genes."},
        {"node": nid("angiospermae"), "label": "ε (Epsilon) Flowering Plant WGD (~192 Ma)", "ageMa": 192.0,
         "summary": "Ancestral angiosperm Whole-Genome Duplication diversified MADS-box floral genes, sparking Darwin's 'abominable mystery'."},
        {"node": nid("eudicots"), "label": "γ (Gamma) Core Eudicot Hexaploidy (3× · ~120 Ma)", "ageMa": 120.0,
         "summary": "Massive whole-genome TRIPLICATION at the base of Core Eudicots (~75% of all flowering plants)!"},
        {"node": nid("orchid"), "label": "Orchidaceae K-Pg WGD (~66 Ma)", "ageMa": 66.0,
         "summary": "Part of the global K-Pg plant polyploidy wave that fueled >28,000 orchid species!"},
        {"node": nid("sunflower"), "label": "Asteraceae K-Pg WGD Burst (~66 Ma)", "ageMa": 66.0,
         "summary": "K-Pg whole-genome duplication/triplication propelling sunflowers & daisies to >32,000 species!"},
        {"node": nid("dionaea"), "label": "Venus Flytrap Carnivory WGD (~60 Ma)", "ageMa": 60.0,
         "summary": "Genome doubling repurposed duplicated root genes into prey-digesting snap traps (Palfalvi et al. 2020)!"},
        {"node": nid("apple"), "label": "Apple / Maleae WGD (~50 Ma)", "ageMa": 50.0,
         "summary": "Genome doubling in ancestral apples & pears that enabled fleshy pome fruits."},
        {"node": nid("maize"), "label": "Maize Allotetraploid WGD (~11 Ma)", "ageMa": 11.0,
         "summary": "Recent genome doubling in the ancestor of Corn (Zea mays)."},
        {"node": nid("strawberry"), "label": "Octoploid Strawberry WGD (8n · ~1 Ma)", "ageMa": 1.1,
         "summary": "Nested polyploidy uniting four wild diploid genomes into 8n Garden Strawberry (Edger et al. 2019)!"},
        {"node": nid("durum"), "label": "Durum Wheat Allotetraploid WGD (4n)", "ageMa": 0.5,
         "summary": "Allotetraploid genome doubling (AABB) combining wild Einkorn and B-genome goatgrass ~500 ka."},
        {"node": nid("bread_wheat"), "label": "Bread Wheat Hexaploid WGD (6n = AABBDD)", "ageMa": 0.0085,
         "summary": "Second polyploidization event creating the gigantic 16 Gb hexaploid Bread Wheat genome (IWGSC 2018 Science)!"},
        {"node": nid("arabica"), "label": "Arabica Coffee Allotetraploid WGD (4n)", "ageMa": 0.6,
         "summary": "Allotetraploid genome doubling in Coffea arabica ~600 ka."},
        {"node": nid("canola"), "label": "Canola Allotetraploid WGD (AACC)", "ageMa": 0.0075,
         "summary": "Triangle of U hybrid genome doubling uniting Brassica rapa (AA) and B. oleracea (CC)."},
        {"node": nid("saccharomyces"), "label": "Baker's Yeast Hybrid WGD (~100 Ma)", "ageMa": 100.0,
         "summary": "Ancient interspecies yeast hybridization doubled the genome ~100 Ma, enabling aerobic ethanol fermentation (the Crabtree effect)!"},
        {"node": nid("paramecium"), "label": "Paramecium Triple WGD", "ageMa": 300.0,
         "summary": "The ciliate Paramecium tetraurelia underwent at least three successive whole-genome duplications, retaining ~40,000 genes!"},
    ]

    # =========================================================================
    # 7. 3D GHOST GENE-TREE ILS CLOUDOGRAMS (9 LANDMARK RAPID RADIATIONS!)
    # =========================================================================
    alt_topologies = [
        {
            "node": nid("metazoa"), "primaryPct": 54,
            "summary": "Animal Root Debate (Schultz et al. 2023 Nature): Synteny supports Ctenophora-sister (~54%), while ~34% of gene trees place Sponges (Porifera) at the base.",
            "alternatives": [
                {"from": nid("ctenophora"), "to": nid("eumetazoa"), "pct": 34, "label": "34% gene trees: Porifera-sister (Ctenophores + Eumetazoa)"},
            ],
        },
        {
            "node": nid("Eutheria"), "primaryPct": 44,
            "summary": "Zoonomia 240-genome placental root (~100 Ma): ~44% support Boreoeutheria+Atlantogenata, ~31% Epitheria (Afrotheria+Boreoeutheria), and ~25% Exafroplacentalia (Xenarthra+Boreoeutheria).",
            "alternatives": [
                {"from": nid("Afrotheria"), "to": nid("Boreoeutheria"), "pct": 31, "label": "31% loci: Epitheria (Afrotheria + Boreoeutheria)"},
                {"from": nid("Xenarthra"), "to": nid("Boreoeutheria"), "pct": 25, "label": "25% loci: Exafroplacentalia (Xenarthra + Boreoeutheria)"},
            ],
        },
        {
            "node": nid("Laurasiatheria"), "primaryPct": 48,
            "summary": "Laurasiatheria rapid burst (~82 Ma): Bats, Horses, Carnivores & Artiodactyls have ~52% gene-tree conflict.",
            "alternatives": [
                {"from": nid("Pteropus alecto"), "to": nid("Equus caballus"), "pct": 27, "label": "27% loci: Pegasoferae (Bats + Horses + Carnivores)"},
                {"from": nid("Equus caballus"), "to": nid("Artiodactyla"), "pct": 25, "label": "25% loci: Euungulata (Horses + Whales/Cattle)"},
            ],
        },
        {
            "node": nid("Neoaves"), "primaryPct": 36,
            "summary": "Stiller et al. (2024 Nature) 363-Bird K-Pg rapid burst (66 Ma): Modern bird orders exploded so fast that 64% of gene trees conflict across 10,004 Neoaves species!",
            "alternatives": [
                {"from": nid("Calypte anna"), "to": nid("Aptenodytes forsteri"), "pct": 33, "label": "33% loci: Alternative Neoaves K-Pg rapid-radiation fork"},
                {"from": nid("Phoenicopterus ruber"), "to": nid("Telluraves"), "pct": 31, "label": "31% loci: Alternative Mirandornithes–Landbird fork"},
            ],
        },
        {
            "node": nid("Telluraves"), "primaryPct": 46,
            "summary": "Core Landbird rapid radiation (62 Ma): Owls, Eagles, Falcons & Songbirds show >50% whole-genome ILS.",
            "alternatives": [
                {"from": nid("Tyto alba"), "to": nid("Aquila chrysaetos"), "pct": 29, "label": "29% loci: Owl + Eagle Afroaves grouping"},
                {"from": nid("Tyto alba"), "to": nid("Falco peregrinus"), "pct": 25, "label": "25% loci: Owl + Falcon alternative ILS"},
            ],
        },
        {
            "node": nid("Homininae"), "primaryPct": 70,
            "summary": "African Great Ape split (~9 → 6.5 Ma): ~70% of human genomic loci group Human+Chimp, ~15% Human+Gorilla, and ~15% Chimp+Gorilla via Incomplete Lineage Sorting!",
            "alternatives": [
                {"from": nid("Homo sapiens"), "to": nid("Gorilla gorilla"), "pct": 15, "label": "15% loci: Human + Gorilla sister (ILS)"},
                {"from": nid("Pan troglodytes"), "to": nid("Gorilla gorilla"), "pct": 15, "label": "15% loci: Chimp + Gorilla sister (ILS)"},
            ],
        },
        {
            "node": nid("Panthera"), "primaryPct": 48,
            "summary": "Big-Cat rapid radiation (~4 Ma, Figueiró et al. 2017): Lions, Tigers, Jaguars, Leopards & Snow Leopards split so rapidly that ~52% of gene trees disagree!",
            "alternatives": [
                {"from": nid("Panthera leo"), "to": nid("Panthera onca"), "pct": 27, "label": "27% loci: Lion + Jaguar alternative ILS"},
                {"from": nid("Panthera tigris"), "to": nid("Panthera leo"), "pct": 25, "label": "25% loci: Tiger + Lion alternative ILS"},
            ],
        },
        {
            "node": nid("heliconius"), "primaryPct": 50,
            "summary": "Heliconius butterfly radiation (Edelman et al. 2019 Science): ~50% of genomic windows disagree due to rapid speciation plus pervasive mimicry gene flow!",
            "alternatives": [
                {"from": nid("h_melpomene"), "to": nid("h_timareta"), "pct": 28, "label": "28% windows: H. melpomene + H. timareta"},
                {"from": nid("h_cydno"), "to": nid("h_melpomene"), "pct": 22, "label": "22% windows: H. cydno + H. melpomene"},
            ],
        },
        {
            "node": nid("Haplochromis"), "primaryPct": 52,
            "summary": "Lake Victoria Cichlid adaptive radiation: ~500 species erupted so rapidly that ~48% of loci sort discordantly across ancient hybrid alleles!",
            "alternatives": [
                {"from": nid("Oreochromis niloticus"), "to": nid("Haplochromis"), "pct": 48, "label": "48% loci: Standing ancestral hybrid polymorphism"},
            ],
        },
        {
            "node": nid("anopheles_complex"), "primaryPct": 12,
            "summary": "Fontaine et al. (2015 Science): Only ~12% of genomic windows (X chromosome) match the true Anopheles species tree; 62% of autosomes group A. gambiae + A. arabiensis!",
            "alternatives": [
                {"from": nid("a_gambiae"), "to": nid("a_arabiensis"), "pct": 62, "label": "62% autosomal windows: A. gambiae + A. arabiensis (Introgression!)"},
                {"from": nid("a_coluzzii"), "to": nid("a_arabiensis"), "pct": 26, "label": "26% windows: Secondary autosomal discordance"},
            ],
        },
        {
            "node": nid("mesangiospermae"), "primaryPct": 41,
            "summary": "Kew 9,500-Genera (Zuntini 2024 Nature) & OneKP: Magnoliids, Monocots & Core Eudicots radiated so fast ~145 Ma that ~59% of gene trees conflict!",
            "alternatives": [
                {"from": nid("magnolia"), "to": nid("eudicots"), "pct": 33, "label": "33% gene trees: Magnoliids + Core Eudicots"},
                {"from": nid("magnolia"), "to": nid("monocots"), "pct": 26, "label": "26% gene trees: Magnoliids + Monocots"},
            ],
        },
        {
            "node": nid("Mysticeti"), "primaryPct": 42,
            "summary": "Árnason et al. (2018 Science Advances): Baleen whales show ~58% discordant gene trees around Blue, Fin, Humpback & Gray Whales!",
            "alternatives": [
                {"from": nid("Balaenoptera musculus"), "to": nid("Balaenoptera physalus"), "pct": 31, "label": "31% windows: Blue + Fin Whale (ILS + Introgression)"},
                {"from": nid("Eschrichtius robustus"), "to": nid("Megaptera novaeangliae"), "pct": 27, "label": "27% windows: Gray Whale + Humpback"},
            ],
        },
    ]

    # =========================================================================
    # 8. EXTERNAL REVTRAVIRICETES MINIATURE OAK TREE (29 VIRUSES) + 4 SHELF FUNGI
    # =========================================================================
    viral_integrations = [
        # --- Ancient LTR Retroelements (Metaviridae) ---
        {"id": "retromyelin", "name": "RetroMyelin (ERV RNA Element)", "commonName": "Myelin Retrovirus (2024)",
         "group": "Metaviridae (Ty3/Gypsy)",
         "cladePath": ["Revtraviricetes", "Ortervirales", "Metaviridae (Ty3/Gypsy)"],
         "kind": "retroelement", "target": nid("Gnathostomata"),
         "label": "RetroMyelin — Myelin Sheaths (Ghosh 2024 Cell)", "percent": None, "ageMa": 440.0,
         "summary": "Landmark 2024 discovery (Ghosh et al. Cell): an ancient retroviral RNA element ('RetroMyelin') integrated into ancestral jawed vertebrates ~440 Ma and regulates MBP expression — enabling myelinated nerves & rapid impulse conduction!"},
        {"id": "ty3_gypsy", "name": "Ty3/Gypsy (Arc Capsid)", "commonName": "Arc Retroviral Donor",
         "group": "Metaviridae (Ty3/Gypsy)",
         "cladePath": ["Revtraviricetes", "Ortervirales", "Metaviridae (Ty3/Gypsy)"],
         "kind": "retroelement", "target": nid("Tetrapoda"),
         "label": "Arc Memory Gene (Ty3/Gypsy · ~375 Ma)", "percent": None, "ageMa": 375.0,
         "summary": "An ancient retrovirus-like Ty3/Gypsy capsid gene (Metaviridae) integrated into early Tetrapods ~375 Ma (Pastuzyn et al. 2018 Cell). Today Arc forms virus-like capsids in your brain that shuttle mRNA between neurons for long-term memory!"},
        {"id": "sushi_ichi", "name": "Sushi-ichi (PEG10/RTL1)", "commonName": "PEG10 Placenta Donor",
         "group": "Metaviridae (Ty3/Gypsy)",
         "cladePath": ["Revtraviricetes", "Ortervirales", "Metaviridae (Ty3/Gypsy)"],
         "kind": "retroelement", "target": nid("Theria"),
         "label": "PEG10 & RTL1 Placenta (Sushi-ichi · ~160 Ma)", "percent": None, "ageMa": 160.0,
         "summary": "A retroviral gag-pol gene from a Sushi-ichi retrotransposon integrated into ancestral marsupials and placental mammals ~160 Ma — essential for forming a placenta!"},

        # --- Non-LTR Retroelements (LINE/SINE) ---
        {"id": "alu_tbxt", "name": "AluY-TBXT (Tail-Loss Element)", "commonName": "Tail-Loss Alu",
         "group": "Non-LTR Retroelements (SINE)",
         "cladePath": ["Revtraviricetes", "Non-LTR (LINE/SINE)"],
         "kind": "retroelement", "target": nid("Hominoidea"),
         "label": "AluY-TBXT Ape Tail Loss (~25 Ma)", "percent": None, "ageMa": 25.0,
         "summary": "A single primate Alu SINE retrotransposon hopped into an intron of the TBXT gene ~25 Ma (Xia et al. 2024 Nature), causing alternative splicing that eliminated the tail in all apes & humans!"},

        # --- Primate & Animal Endogenous Retroviruses (Retroviridae) ---
        {"id": "herv_frd", "name": "HERV-FRD (Syncytin-2)", "commonName": "Syncytin-2 Retrovirus",
         "group": "Class I (Gammaretrovirus-like)",
         "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class I (Gamma-like)"],
         "kind": "retrovirus", "target": nid("Simiiformes"),
         "label": "Syncytin-2 Placenta (HERV-FRD · ~40 Ma)", "percent": None, "ageMa": 40.0,
         "summary": "Class I retroviral envelope protein captured ~40 Ma in ancestral monkeys & apes; fuses placental cells AND uses its immunosuppressive domain to protect the fetus."},
        {"id": "mer41", "name": "MER41 (Interferon Enhancer)", "commonName": "MER41 Immune ERV",
         "group": "Class I (Gammaretrovirus-like)",
         "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class I (Gamma-like)"],
         "kind": "retrovirus", "target": nid("Simiiformes"),
         "label": "MER41 Innate Immunity (ERV · ~50 Ma)", "percent": None, "ageMa": 50.0,
         "summary": "Over 1,000 Class I MER41 retroviral LTRs wired interferon-gamma switches directly onto human innate immune genes like AIM2 (Chuong et al. 2016 Science)."},
        {"id": "the1b", "name": "THE1B (CRH Birth-Clock)", "commonName": "THE1B Retroelement",
         "group": "Class III (Spuma / MaLR)",
         "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class III (Spuma / MaLR)"],
         "kind": "retroelement", "target": nid("Simiiformes"),
         "label": "THE1B Human Birth-Clock Enhancer (~45 Ma)", "percent": None, "ageMa": 45.0,
         "summary": "A Class III MaLR retroelement inserted upstream of the CRH hormone gene, putting human labor timing under placental control (Dunn-Fletcher et al. 2018 PLOS Biology)!"},
        {"id": "herv_w", "name": "HERV-W (Syncytin-1)", "commonName": "Syncytin-1 Retrovirus",
         "group": "Class I (Gammaretrovirus-like)",
         "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class I (Gamma-like)"],
         "kind": "retrovirus", "target": nid("Catarrhini"),
         "label": "Syncytin-1 Placenta (HERV-W · ~28 Ma)", "percent": None, "ageMa": 28.0,
         "summary": "A Class I HERV-W retrovirus infected Old World primates ~28 Ma; its fusogenic envelope gene became human Syncytin-1, building the syncytiotrophoblast layer in every human placenta!"},
        {"id": "herv_e", "name": "HERV-E (AMY1 Salivary LTR)", "commonName": "Salivary Amylase ERV",
         "group": "Class I (Gammaretrovirus-like)",
         "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class I (Gamma-like)"],
         "kind": "retrovirus", "target": nid("Catarrhini"),
         "label": "AMY1 Salivary Amylase (HERV-E · ~30 Ma)", "percent": None, "ageMa": 30.0,
         "summary": "A Class I HERV-E retroviral promoter turned pancreatic amylase ON in salivary glands ~30 Ma so apes & humans digest starch right in their mouths!"},
        {"id": "herv_h", "name": "HERV-H (Stem-Cell Pluripotency)", "commonName": "HERV-H ERV",
         "group": "Class I (Gammaretrovirus-like)",
         "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class I (Gamma-like)"],
         "kind": "retrovirus", "target": nid("Hominoidea"),
         "label": "HERV-H Stem-Cell Pluripotency (~20 Ma)", "percent": None, "ageMa": 20.0,
         "summary": "Class I HERV-H retroviral transcripts act as 3D chromatin anchors keeping human embryonic stem cells pluripotent (Zhang et al. 2019 Nature Genetics)."},
        {"id": "erv9", "name": "ERV9 (Testicular p63 Guard)", "commonName": "ERV9 Germline ERV",
         "group": "Class I (Gammaretrovirus-like)",
         "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class I (Gamma-like)"],
         "kind": "retrovirus", "target": nid("Hominidae"),
         "label": "ERV9 Germline Tumor Guard (~15 Ma)", "percent": None, "ageMa": 15.0,
         "summary": "A Class I ERV9 retroviral promoter drives GTAp63 in Great Ape testes, eliminating DNA-damaged sperm cells (Beyer et al. 2011 PNAS)!"},
        {"id": "herv_k", "name": "HERV-K (HML-2)", "commonName": "HERV-K Embryo ERV",
         "group": "Class II (Betaretrovirus-like)",
         "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class II (Beta-like)"],
         "kind": "retrovirus", "target": nid("Homo sapiens"),
         "label": "HERV-K 8-Cell Embryo Shield (~2 Ma)", "percent": 8.0, "ageMa": 2.0,
         "summary": "Youngest human Class II ERV family (~8% of human DNA is ERV-derived). HERV-K proteins switch on in 8-cell human embryos, activating an IFITM1 antiviral shield (Grow et al. 2015 Nature)!"},

        # --- Convergent Animal Syncytins & Live KoRV ---
        {"id": "erv_rodent", "name": "Syncytin-A/B Retrovirus", "commonName": "Rodent Syncytin ERV",
         "group": "Class I (Gammaretrovirus-like)",
         "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class I (Gamma-like)"],
         "kind": "retrovirus", "target": nid("Muridae"),
         "label": "Syncytin-A/B Rodent Placenta (~20 Ma)", "percent": None, "ageMa": 20.0,
         "summary": "Mice & rats independently hijacked two different Class I retroviruses ~20 Ma for identical placental cell fusion!"},
        {"id": "erv_rabbit", "name": "Syncytin-Ory1 Retrovirus", "commonName": "Rabbit Syncytin ERV",
         "group": "Class I (Gammaretrovirus-like)",
         "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class I (Gamma-like)"],
         "kind": "retrovirus", "target": nid("Leporidae"),
         "label": "Syncytin-Ory1 Rabbit Placenta (~15 Ma)", "percent": None, "ageMa": 15.0,
         "summary": "Rabbits & hares captured their own distinct Class I retrovirus (Syncytin-Ory1, Heidmann et al. 2009 PNAS) for placental morphogenesis!"},
        {"id": "erv_carnivora", "name": "Syncytin-Car1 Retrovirus", "commonName": "Carnivore Syncytin ERV",
         "group": "Class I (Gammaretrovirus-like)",
         "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class I (Gamma-like)"],
         "kind": "retrovirus", "target": nid("Carnivora"),
         "label": "Syncytin-Car1 Carnivore Placenta (~60 Ma)", "percent": None, "ageMa": 60.0,
         "summary": "Dogs, cats, bears & seals share Syncytin-Car1 — the oldest intact mammalian retroviral placenta gene known."},
        {"id": "erv_ruminant", "name": "Syncytin-Rum1 Retrovirus", "commonName": "Ruminant Syncytin ERV",
         "group": "Class I (Gammaretrovirus-like)",
         "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class I (Gamma-like)"],
         "kind": "retrovirus", "target": nid("Ruminantia"),
         "label": "Syncytin-Rum1 Ruminant Placenta (~30 Ma)", "percent": None, "ageMa": 30.0,
         "summary": "Cattle, sheep & deer independently domesticated Syncytin-Rum1 (~30 Ma) to build their ruminant placenta."},
        {"id": "erv_tenrec", "name": "Syncytin-Ten1 Retrovirus", "commonName": "Tenrec Syncytin ERV",
         "group": "Class I (Gammaretrovirus-like)",
         "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class I (Gamma-like)"],
         "kind": "retrovirus", "target": nid("Tenrecidae"),
         "label": "Syncytin-Ten1 Tenrec Placenta (~25 Ma)", "percent": None, "ageMa": 25.0,
         "summary": "Madagascar tenrecs independently captured their own unique placental retrovirus (Cornelis et al. 2014 PNAS)!"},
        {"id": "enjsrv", "name": "enJSRV (Sheep ERV)", "commonName": "Sheep Protective ERV",
         "group": "Class II (Betaretrovirus-like)",
         "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class II (Beta-like)"],
         "kind": "retrovirus", "target": nid("Ovis aries"),
         "label": "enJSRV Sheep Antiviral ERV (~5 Ma)", "percent": None, "ageMa": 5.0,
         "summary": "Endogenous Jaagsiekte sheep Betaretroviruses integrated into sheep DNA actually BLOCK modern infectious JSRV lung retroviruses!"},
        {"id": "korv", "name": "KoRV (Koala Retrovirus)", "commonName": "Live Koala ERV",
         "group": "Class I (Gammaretrovirus-like)",
         "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class I (Gamma-like)"],
         "kind": "retrovirus", "target": nid("Phascolarctos cinereus"),
         "label": "KoRV Live Germline Invasion (Today!)", "percent": None, "ageMa": 0.05,
         "summary": "Koala Retrovirus is endogenizing in real time across Australian koalas right now — letting scientists watch how ERVs originally entered our DNA!"},
        {"id": "erv_mabuya", "name": "Syncytin-Mab1 Retrovirus", "commonName": "Lizard Syncytin ERV",
         "group": "Class I (Gammaretrovirus-like)",
         "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class I (Gamma-like)"],
         "kind": "retrovirus", "target": nid("Mabuya"),
         "label": "Syncytin-Mab1 Lizard Placenta (~25 Ma)", "percent": None, "ageMa": 25.0,
         "summary": "Live-bearing Mabuya skinks independently captured a Class I retroviral envelope gene ~25 Ma to build a reptile placenta!"},

        # --- 10 Iconic Standalone Exogenous Revtraviricetes (NO spider web to cellular oak!) ---
        {"id": "hiv1", "name": "HIV-1 (Lentivirus)", "commonName": "Human Immunodeficiency Virus 1",
         "group": "Lentivirus", "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Lentivirus"],
         "kind": "retrovirus", "target": None, "label": "HIV-1 — Iconic Exogenous Lentivirus", "percent": None, "ageMa": None,
         "summary": "Human Immunodeficiency Virus 1 crossed into humans from chimpanzee SIVcpz in early 20th-century Central Africa. Unlike ERVs, HIV-1 infects somatic immune cells rather than germline DNA."},
        {"id": "siv", "name": "SIV (Simian Lentivirus)", "commonName": "Simian Immunodeficiency Virus",
         "group": "Lentivirus", "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Lentivirus"],
         "kind": "retrovirus", "target": None, "label": "SIV — Ancient African Primate Lentivirus", "percent": None, "ageMa": None,
         "summary": "Simian Immunodeficiency Viruses circulate naturally in >40 African primate species, co-evolving with primate innate-immunity genes like APOBEC3G."},
        {"id": "fiv", "name": "FIV (Feline Lentivirus)", "commonName": "Feline Immunodeficiency Virus",
         "group": "Lentivirus", "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Lentivirus"],
         "kind": "retrovirus", "target": None, "label": "FIV — Big Cat & Domestic Cat Lentivirus", "percent": None, "ageMa": None,
         "summary": "Feline Immunodeficiency Virus infects domestic cats, lions, and pumas worldwide — a close cousin of primate lentiviruses."},
        {"id": "htlv1", "name": "HTLV-1 (Deltaretrovirus)", "commonName": "Human T-Lymphotropic Virus 1",
         "group": "Deltaretrovirus", "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Deltaretrovirus"],
         "kind": "retrovirus", "target": None, "label": "HTLV-1 — First Human Retrovirus Discovered (1980)", "percent": None, "ageMa": None,
         "summary": "Discovered in 1980 (Poiesz et al. PNAS), HTLV-1 was the very first retrovirus proven to infect humans."},
        {"id": "rsv", "name": "RSV (Rous Sarcoma Virus)", "commonName": "Rous Sarcoma Virus",
         "group": "Alpharetrovirus", "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Alpharetrovirus"],
         "kind": "retrovirus", "target": None, "label": "Rous Sarcoma Virus — Oncogenes & Reverse Transcriptase", "percent": None, "ageMa": None,
         "summary": "Isolated by Peyton Rous in 1911 (Nobel Prize), RSV proved viruses can cause cancer and led to the discovery of reverse transcriptase and cellular oncogenes (v-src)!"},
        {"id": "mlv", "name": "MLV (Murine Leukemia Virus)", "commonName": "Murine Leukemia Virus",
         "group": "Class I (Gammaretrovirus-like)", "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class I (Gamma-like)"],
         "kind": "retrovirus", "target": None, "label": "MLV — Classic Lab Gammaretrovirus", "percent": None, "ageMa": None,
         "summary": "Murine Leukemia Virus is the canonical Gammaretrovirus used to pioneer retroviral gene therapy vectors."},
        {"id": "mmtv", "name": "MMTV (Betaretrovirus)", "commonName": "Mouse Mammary Tumor Virus",
         "group": "Class II (Betaretrovirus-like)", "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class II (Beta-like)"],
         "kind": "retrovirus", "target": None, "label": "MMTV — Milk-Transmitted Betaretrovirus", "percent": None, "ageMa": None,
         "summary": "Mouse Mammary Tumor Virus is a milk-borne Betaretrovirus closely related to HERV-K and sheep enJSRV."},
        {"id": "sfv", "name": "SFV (Simian Foamy Virus)", "commonName": "Simian Foamy Virus",
         "group": "Class III (Spuma / MaLR)", "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class III (Spuma / MaLR)"],
         "kind": "retrovirus", "target": None, "label": "Simian Foamy Virus — 450 Ma Co-Evolving Retrovirus", "percent": None, "ageMa": None,
         "summary": "Foamy viruses (Spumaretrovirinae) are the oldest known vertebrate retrovirus lineage (~450+ Ma), co-speciating faithfully alongside hosts without causing disease."},
        {"id": "camv", "name": "CaMV (Cauliflower Mosaic Virus)", "commonName": "Cauliflower Mosaic Virus",
         "group": "Caulimoviridae", "cladePath": ["Revtraviricetes", "Ortervirales", "Caulimoviridae"],
         "kind": "retrovirus", "target": None, "label": "CaMV — Reverse-Transcribing Plant Virus (35S Promoter)", "percent": None, "ageMa": None,
         "summary": "Cauliflower Mosaic Virus is a dsDNA plant pararetrovirus in Order Ortervirales whose 35S promoter became a cornerstone tool of plant biology."},
        {"id": "hbv", "name": "HBV (Hepatitis B Virus)", "commonName": "Hepatitis B Virus",
         "group": "Hepadnaviridae", "cladePath": ["Revtraviricetes", "Blubervirales", "Hepadnaviridae"],
         "kind": "retrovirus", "target": None, "label": "Hepatitis B Virus — Reverse-Transcribing DNA Virus", "percent": None, "ageMa": None,
         "summary": "Hepatitis B Virus (Order Blubervirales) is a compact circular DNA virus that replicates through an RNA intermediate via a homologous Revtraviricetes reverse transcriptase!"},

        # --- Multi-Realm Paleovirology & Viral Symbiosis (Riboviria + Naldaviricetes + Varidnaviria!) ---
        {"id": "ebln_primate", "name": "hsEBLN (Bornavirus Fossil)", "commonName": "Human Bornavirus NIRV",
         "group": "Bornaviridae", "cladePath": ["Riboviria (RNA Viruses)", "Mononegavirales", "Bornaviridae"],
         "kind": "retrovirus", "target": nid("Haplorrhini"),
         "label": "Endogenous Bornavirus (hsEBLN · ~40 Ma)", "percent": None, "ageMa": 40.0,
         "summary": "Non-retroviral RNA virus fossil! Ancient Bornavirus nucleoprotein mRNAs were reverse-transcribed by LINE-1 into ancestral primate DNA ~40 Ma (Horie et al. 2010 Nature)."},
        {"id": "ebln_squirrel", "name": "itEBLN (Squirrel Antiviral Bornavirus)", "commonName": "Squirrel Bornavirus Shield",
         "group": "Bornaviridae", "cladePath": ["Riboviria (RNA Viruses)", "Mononegavirales", "Bornaviridae"],
         "kind": "retrovirus", "target": nid("Ictidomys tridecemlineatus"),
         "label": "Squirrel Bornavirus Antiviral Shield (itEBLN)", "percent": None, "ageMa": 12.0,
         "summary": "13-lined ground squirrels express an endogenous Bornavirus protein (itEBLN) that actively blocks modern Borna Disease Virus infection (Fujino et al. 2014 PNAS)!"},
        {"id": "filo_bat", "name": "Endogenous Filovirus (Bat Ebola Fossil)", "commonName": "Bat Ebola/Filovirus NIRV",
         "group": "Filoviridae", "cladePath": ["Riboviria (RNA Viruses)", "Mononegavirales", "Filoviridae"],
         "kind": "retrovirus", "target": nid("Myotis lucifugus"),
         "label": "Ancient Ebola/Filovirus Fossil in Bats (~30 Ma)", "percent": None, "ageMa": 30.0,
         "summary": "Ancient Ebola/Marburg-like Filovirus genes (NIRVs) were reverse-transcribed into bat & rodent chromosomes ~30 Ma ago (Taylor et al. 2010 BMC Evol Biol)!"},
        {"id": "ebola_exo", "name": "Zaire Ebolavirus (Exogenous)", "commonName": "Ebolavirus",
         "group": "Filoviridae", "cladePath": ["Riboviria (RNA Viruses)", "Mononegavirales", "Filoviridae"],
         "kind": "retrovirus", "target": None, "label": "Ebolavirus — Exogenous Filovirus", "percent": None, "ageMa": None,
         "summary": "Negative-sense RNA filovirus whose ancient relatives left fossil VP35 & NP genes inside bat genomes."},
        {"id": "bracovirus", "name": "Bracovirus (Domesticated Nudivirus)", "commonName": "Wasp Bracovirus Syringe",
         "group": "Bracovirus (Nudiviridae)", "cladePath": ["Naldaviricetes (Polydnaviruses)", "Bracovirus (Nudiviridae)"],
         "kind": "retrovirus", "target": nid("cotesia"),
         "label": "Domesticated Wasp Bracovirus (~103 Ma · Bézier 2009)", "percent": None, "ageMa": 103.0,
         "summary": "A Nudivirus permanently fused into Braconid wasp chromosomes ~103 Ma ago (Bézier et al. 2009 Science); wasp ovaries manufacture viral particles to shut down caterpillar immune systems!"},
        {"id": "ichnovirus", "name": "Ichnovirus (Domesticated Polydnavirus)", "commonName": "Wasp Ichnovirus Syringe",
         "group": "Ichnovirus", "cladePath": ["Naldaviricetes (Polydnaviruses)", "Ichnovirus"],
         "kind": "retrovirus", "target": nid("hyposoter"),
         "label": "Domesticated Wasp Ichnovirus (~105 Ma)", "percent": None, "ageMa": 105.0,
         "summary": "Ichneumonid wasps independently domesticated an unrelated large nuclear DNA virus into their chromosomes to inject immune-suppressors into caterpillars!"},
        {"id": "mimivirus", "name": "Acanthamoeba Mimivirus (1.2 Mb)", "commonName": "Giant Mimivirus",
         "group": "Mimiviridae", "cladePath": ["Varidnaviria (Giant Viruses)", "Nucleocytoviricota", "Mimiviridae"],
         "kind": "retrovirus", "target": nid("acanthamoeba"),
         "label": "Giant Mimivirus ↔ Amoeba Gene Exchange (1.2 Mb!)", "percent": None, "ageMa": 500.0,
         "summary": "Physically larger than some bacteria (~750 nm) with ~1,000 genes — trading metabolic & translation genes with Acanthamoeba hosts (Schulz et al. 2020 Nature)!"},
        {"id": "pandoravirus", "name": "Pandoravirus salinus (2.5 Mb)", "commonName": "Giant Pandoravirus",
         "group": "Pandoraviridae", "cladePath": ["Varidnaviria (Giant Viruses)", "Nucleocytoviricota", "Pandoraviridae"],
         "kind": "retrovirus", "target": nid("acanthamoeba"),
         "label": "Pandoravirus (2.5 Mb Giant Virus)", "percent": None, "ageMa": 400.0,
         "summary": "Amphora-shaped giant virus carrying ~2.5 Mb of DNA and >2,500 genes — larger than many parasitic bacteria!"},
        {"id": "tupanvirus", "name": "Tupanvirus (Deep-Sea Giant Virus)", "commonName": "Giant Tupanvirus",
         "group": "Mimiviridae", "cladePath": ["Varidnaviria (Giant Viruses)", "Nucleocytoviricota", "Mimiviridae"],
         "kind": "retrovirus", "target": None, "label": "Tupanvirus — Almost Complete Translation Apparatus", "percent": None, "ageMa": None,
         "summary": "Deep-ocean giant virus encoding 20 aminoacyl-tRNA synthetases and ~70 tRNAs!"},

        # --- 5 Class II Cut-and-Paste DNA Transposons (3D Shelf Fungi on Host Bark!) ---
        {"id": "polinton", "name": "Polinton / Maverick (Virus-Like DNA TE)", "commonName": "Polinton Virophage TE",
         "group": "Class II DNA Transposons", "cladePath": [], "kind": "dnaTransposon", "target": nid("acanthamoeba"),
         "label": "Polinton / Maverick Giant Virus-Like Transposon", "percent": None, "ageMa": 1200.0,
         "summary": "Self-synthesizing ~20 kb eukaryotic DNA transposons encoding viral capsid & DNA-polymerase genes — evolutionary bridges between virophages and transposons!"},
        {"id": "transib", "name": "Transib DNA Transposon (RAG1/2)", "commonName": "RAG1/2 DNA Transposon",
         "group": "Class II DNA Transposons", "cladePath": [], "kind": "dnaTransposon", "target": nid("Gnathostomata"),
         "label": "RAG1/RAG2 Antibodies (Transib · ~450 Ma)", "percent": None, "ageMa": 450.0,
         "summary": "A cut-and-paste Class II DNA transposon (Transib — unrelated to retroviruses!) inserted into early jawed vertebrates ~450 Ma, creating RAG1 & RAG2 enzymes that shuffle antibody and T-cell receptor DNA — inventing adaptive immunity!"},
        {"id": "spin_bushbaby", "name": "SPIN DNA Transposon (Bushbaby)", "commonName": "Space Invaders DNA Transposon",
         "group": "Class II DNA Transposons", "cladePath": [], "kind": "dnaTransposon", "target": nid("Otolemur garnettii"),
         "label": "Space Invaders (SPIN) → Bushbaby (~30 Ma)", "percent": None, "ageMa": 30.0,
         "summary": "The 'Space Invaders' Class II DNA transposon (Pace et al. 2008 PNAS) jumped horizontally into bushbabies, tenrecs, opossums, lizards & frogs within the same narrow window ~30 Ma!"},
        {"id": "spin_tenrec", "name": "SPIN DNA Transposon (Tenrec)", "commonName": "Space Invaders DNA Transposon",
         "group": "Class II DNA Transposons", "cladePath": [], "kind": "dnaTransposon", "target": nid("Echinops telfairi"),
         "label": "Space Invaders (SPIN) → Tenrec (~30 Ma)", "percent": None, "ageMa": 30.0,
         "summary": "Identical 96%-matching copies of the SPIN DNA transposon landed in Madagascar tenrecs & African bushbabies despite >95 Ma of evolutionary separation!"},
        {"id": "spin_anolis", "name": "SPIN DNA Transposon (Green Anole)", "commonName": "Space Invaders DNA Transposon",
         "group": "Class II DNA Transposons", "cladePath": [], "kind": "dnaTransposon", "target": nid("Anolis carolinensis"),
         "label": "Space Invaders (SPIN) → Green Anole (~30 Ma)", "percent": None, "ageMa": 30.0,
         "summary": "The exact same SPIN Class II DNA transposon even crossed between mammals and reptiles (Green Anole lizard), likely carried by poxviruses or parasites!"},
    ]

    data = {
        "title": "Mega Phylogenomic Tree of Life (~59,300 Species)",
        "source": "All Living Vertebrates (TimeTree / NCBI) + Zoonomia + 363-Bird + Citrus/Wheat/Heliconius Hybrids + Revtraviricetes Virosphere",
        "unitLabel": "species",
        "distanceUnit": "ma",
        "hasRealDates": True,
        "isPhylogenomic": True,
        "speciesCount": leaf_counts[0],
        "nodeCount": n,
        "palette": palette,
        "names": names,
        "ranks": ranks,
        "parents": parents,
        "leafCounts": leaf_counts,
        "colors": colors,
        "ageMa": age_ma,
        "branchMa": branch_ma,
        "confidences": confidences,
        "glosses": glosses,
        "commonNames": common_names,
        "reticulations": reticulations,
        "viralIntegrations": viral_integrations,
        "wgdEvents": wgd_events,
        "altTopologies": alt_topologies,
    }

    out_path = os.path.join("web", "public", "data", "phylogenomics-mega.fractal.json")
    with open(out_path, "w") as f:
        json.dump(data, f, separators=(",", ":"))
    size_mb = os.path.getsize(out_path) / (1024.0 * 1024.0)
    print(
        f"Built {out_path}: {n:,} cellular nodes, {leaf_counts[0]:,} species, maxDepth={max(depths)}, "
        f"{len(reticulations)} cellular vines, {len(viral_integrations)} viral/transposon entries, "
        f"{len(wgd_events)} WGDs, {len(alt_topologies)} ILS ({size_mb:.2f} MB)"
    )


if __name__ == "__main__":
    main()
