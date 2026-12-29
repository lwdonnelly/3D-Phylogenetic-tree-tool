#!/usr/bin/env python3
"""
Builds 7 landmark curated Phylogenomic study datasets:
  1. web/public/data/phylogenomics-hgt.fractal.json
     Cross-Kingdom "Stolen Genes" — Horizontal Gene Transfer Network
  2. web/public/data/phylogenomics-virome.fractal.json
     Viral Symbiosis, Paleovirology & The Dark Virome (RetroMyelin, Polydnaviruses, EBLNs, Filoviruses & Giant Viruses)
  3. web/public/data/phylogenomics-anopheles.fractal.json
     Anopheles Malaria Mosquitoes — 98% Autosomal Introgression vs X-Chromosome Species Tree (Fontaine et al. 2015)
  4. web/public/data/phylogenomics-plants.fractal.json
     Flowering Plant Phylogenome, K-Pg WGD Bursts & Polyploidy (Zuntini et al. 2024 Kew / OneKP 2019)
  5. web/public/data/phylogenomics-primates.fractal.json
     233-Species Primate Phylogenome — Baboon, Macaque & Lemur Reticulation (Kuderna et al. 2023 Science)
  6. web/public/data/phylogenomics-cetaceans.fractal.json
     Baleen Whales & Cetacean Reticulation — Blue×Fin, Humpback×Gray & Narluga (Arnason et al. 2018)
  7. web/public/data/phylogenomics-cichlids.fractal.json
     African Great Lakes Cichlids — Tanganyika, Malawi & Victoria Hybrid Swarms (Ronco et al. 2021 Nature)
"""

import json
import os
from build_extra_phylogenomics_trees import PhyloGenomicBuilder


# =============================================================================
# 1. CROSS-KINGDOM "STOLEN GENES" (HORIZONTAL GENE TRANSFER NETWORK)
# =============================================================================
def build_hgt_network():
    palette = [
        "#38bdf8",  # 0: Bacteria
        "#22c55e",  # 1: Plants (Bryophytes, Ferns, Angiosperms)
        "#f59e0b",  # 2: Fungi
        "#f472b6",  # 3: Invertebrates (Rotifers, Insects, Mollusks)
        "#a78bfa",  # 4: Vertebrates (Herring, Smelt, Reptiles, Mammals)
        "#2dd4bf",  # 5: Protists & Algae
    ]
    tb = PhyloGenomicBuilder(
        "Cross-Kingdom 'Stolen Genes' (HGT Network)",
        "Confirmed Eukaryotic & Cross-Kingdom Horizontal Gene Transfers (Cell, Science, Nature, PNAS)",
        palette,
    )

    tb.add("root", "LUCA (Cross-Kingdom HGT Network)", None, "root", 5, 3900.0, 96,
           "Genes jumping directly across Bacteria, Fungi, Plants & Animals — defying vertical tree-only inheritance!", "Tree of Life")

    # Bacteria donors
    tb.add("bacteria", "Bacteria", "root", "domain", 0, 3600.0, 94, "Major source of horizontally acquired eukaryotic metabolic & defense genes", "Bacteria")
    tb.add("alphaproteo", "Alphaproteobacteria", "bacteria", "class", 0, 2300.0, 95, "Includes mitochondrial ancestors, Agrobacterium & Wolbachia", "Alphaproteobacteria")
    tb.add("agrobacterium", "Agrobacterium tumefaciens", "alphaproteo", "species", 0, 0.0, 99,
           "Natural genetic engineer: inserted T-DNA genes into Sweet Potato ~8,000 years ago (Kyndt et al. 2015 PNAS)!", "Agrobacterium")
    tb.add("wolbachia", "Wolbachia pipientis", "alphaproteo", "species", 0, 0.0, 99,
           "Intracellular arthropod endosymbiont that transferred nearly its entire 1.2 Mb chromosome into Drosophila ananassae (Dunning Hotopp et al. 2007 Science)!", "Wolbachia")
    tb.add("rickettsia", "Rickettsia prowazekii", "alphaproteo", "species", 0, 0.0, 98, "Mitochondrial sister lineage", "Rickettsia")
    tb.add("cyanobacteria", "Cyanobacteria", "bacteria", "phylum", 5, 2500.0, 98, "Donated chloroplasts to Archaeplastida ~1.5 Ga", "Cyanobacteria")
    tb.add("soil_bacteria", "Soil & Gut Bacteria (Bacillota/Proteobacteria)", "bacteria", "clade", 0, 2200.0, 92,
           "Donors of cellulase, detoxification & repair genes to rotifers, nematodes, springtails & beetles", "Soil Bacteria")

    # Eukaryota
    tb.add("eukaryota", "Eukaryota", "root", "domain", 5, 1900.0, 98, "Eukaryotic lineages repeatedly transformed by stolen cross-kingdom genes", "Eukaryotes")

    # Plants
    tb.add("plants", "Archaeplastida (Plants & Algae)", "eukaryota", "clade", 1, 1500.0, 96, "Photosynthetic eukaryotes", "Plants & Algae")
    tb.add("vaucheria", "Vaucheria litorea (Algal Plastid Donor)", "eukaryota", "species", 5, 0.0, 97,
           "Yellow-green alga whose chloroplasts are stolen and kept alive for months inside Elysia sea slugs (kleptoplasty)!", "Vaucheria Alga")
    tb.add("land_plants", "Embryophyta (Land Plants)", "plants", "clade", 1, 480.0, 98, "Mosses, hornworts, ferns & flowering plants", "Land Plants")
    tb.add("hornwort", "Anthoceros agrestis (Hornwort)", "land_plants", "species", 1, 0.0, 97,
           "Bryophyte that donated the chimeric red/blue-light photoreceptor gene Neochrome directly to ferns ~180 Ma (Li et al. 2014 PNAS)!", "Field Hornwort")
    tb.add("fern", "Ceratopteris richardii (Polypod Fern)", "land_plants", "species", 1, 0.0, 98,
           "Acquired Neochrome from hornworts via HGT, allowing ferns to thrive in the dark understory of flowering-plant forests!", "C-Fern")
    tb.add("angiosperms", "Angiospermae (Flowering Plants)", "land_plants", "clade", 1, 192.0, 97, "Flowering plants", "Flowering Plants")
    tb.add("sweet_potato", "Ipomoea batatas (Sweet Potato)", "angiosperms", "species", 1, 0.0, 99,
           "Naturally transgenic crop: every cultivated sweet potato carries Agrobacterium T-DNA genes inserted ~8,000 years ago (Kyndt et al. 2015 PNAS)!", "Sweet Potato")
    tb.add("solanales_host", "Solanaceae & Fabaceae (Host Plants)", "angiosperms", "clade", 1, 95.0, 96,
           "Flowering plants whose phenolic-glycoside detox gene (BtPMaT1) was stolen by the Sweetpotato Whitefly!", "Toxic-Defense Plants")
    tb.add("dodder", "Cuscuta campestris (Parasitic Dodder)", "angiosperms", "species", 1, 0.0, 97,
           "Parasitic vine that stole >100 functional genes directly from its host plants via haustoria (Yang et al. 2019 Nature Plants)!", "Field Dodder")
    tb.add("sorghum", "Sorghum bicolor (Grass Host)", "angiosperms", "species", 1, 0.0, 99, "Cereal grass parasitized by Striga witchweed", "Sorghum")
    tb.add("striga", "Striga hermonthica (Witchweed)", "angiosperms", "species", 1, 0.0, 97,
           "Parasitic plant carrying dozens of horizontally stolen cereal grass genes (Yoshida et al. 2010 Science)!", "Purple Witchweed")

    # Fungi
    tb.add("opisthokonta", "Opisthokonta (Fungi & Animals)", "eukaryota", "supergroup", 2, 1300.0, 97, "Fungi and Animals", "Fungi & Animals")
    tb.add("fungi", "Fungi", "opisthokonta", "kingdom", 2, 1000.0, 98, "Frequent donors of pigment, sugar-metabolism & cell-wall-degrading enzymes to animals", "Fungi")
    tb.add("mucor", "Mucoromycota / Zygomycete Fungi", "fungi", "phylum", 2, 600.0, 95,
           "Donated carotenoid pigment biosynthesis genes (torulene/lycopene) directly to Pea Aphids & Spider Mites (Moran & Jarvik 2010 Science)!", "Carotenoid Fungi")
    tb.add("ascomycota", "Ascomycota (Sac Fungi)", "fungi", "phylum", 2, 550.0, 97, "Donated metabolic genes to Bdelloid Rotifers & plant-eating insects", "Sac Fungi")

    # Animals
    tb.add("animals", "Metazoa (Animals)", "opisthokonta", "kingdom", 3, 780.0, 94, "Animals carrying verified horizontally stolen genes", "Animals")
    tb.add("protostomia", "Protostomia", "animals", "clade", 3, 610.0, 96, "Rotifers, mollusks & arthropods", "Protostomes")

    tb.add("rotifer", "Adineta vaga (Bdelloid Rotifer)", "protostomia", "species", 3, 0.0, 97,
           "Microscopic animal asexual for >40 Myr — survived by vacuuming ~8–10% of its functional genes from Bacteria, Fungi & Plants (Flot et al. 2013 Nature)!", "Bdelloid Rotifer")
    tb.add("elysia", "Elysia chlorotica (Solar-Powered Sea Slug)", "protostomia", "species", 3, 0.0, 96,
           "Emerald sea slug that steals living Vaucheria chloroplasts and survives months strictly on sunlight!", "Eastern Emerald Elysia")
    tb.add("springtail", "Folsomia candida (Soil Springtail)", "protostomia", "species", 3, 0.0, 97,
           "Carries ~809 horizontally transferred bacterial & fungal genes (~3% of genome) — including penicillin-biosynthesis beta-lactam genes!", "Soil Springtail")
    tb.add("arthropods", "Arthropoda", "protostomia", "phylum", 3, 540.0, 98, "Insects & mites with dramatic cross-kingdom HGT", "Arthropods")
    tb.add("spider_mite", "Tetranychus urticae (Two-Spotted Spider Mite)", "arthropods", "species", 3, 0.0, 98,
           "Stole fungal carotenoid pigment genes (independent of aphids!) plus bacterial detox genes (Grbic et al. 2011 Nature)!", "Spider Mite")
    tb.add("insects", "Insecta", "arthropods", "class", 3, 410.0, 98, "Insects", "Insects")
    tb.add("hemiptera", "Hemiptera (Aphids & Whiteflies)", "insects", "order", 3, 280.0, 96, "Plant-sap feeders", "True Bugs")
    tb.add("pea_aphid", "Acyrthosiphon pisum (Pea Aphid)", "hemiptera", "species", 3, 0.0, 99,
           "Stole carotenoid biosynthesis genes straight from Fungi ~50 Ma — letting aphids synthesize their own red/green camouflage pigments (Moran & Jarvik 2010 Science)!", "Pea Aphid")
    tb.add("whitefly", "Bemisia tabaci (Sweetpotato Whitefly)", "hemiptera", "species", 3, 0.0, 99,
           "First confirmed Plant → Insect functional HGT: stole plant gene BtPMaT1 (~35–86 Ma) to disarm toxic phenolic glycosides in host leaves (Xia et al. 2021 Cell)!", "Sweetpotato Whitefly")
    tb.add("d_ananassae", "Drosophila ananassae (Fruit Fly)", "insects", "species", 3, 0.0, 98,
           "Absorbed almost an entire Wolbachia bacterial genome directly into its nuclear chromosome 2!", "Ananassae Fruit Fly")
    tb.add("coffee_borer", "Hypothenemus hampei (Coffee Berry Borer)", "insects", "species", 3, 0.0, 98,
           "Stole a bacterial mannanase gene (HhMAN1) so it can digest hard coffee-bean galactomannans (Acuña et al. 2012 PNAS)!", "Coffee Berry Borer")

    # Vertebrates (Herring ↔ Smelt & BovB Snake → Cow)
    tb.add("vertebrates", "Vertebrata", "animals", "subphylum", 4, 535.0, 99, "Vertebrate-to-vertebrate HGT landmarks", "Vertebrates")
    tb.add("teleosts", "Teleostei (Ray-Finned Fishes)", "vertebrates", "infraclass", 4, 320.0, 98, "Bony fishes", "Teleost Fishes")
    tb.add("herring", "Clupea harengus (Atlantic Herring)", "teleosts", "species", 4, 0.0, 99,
           "Donated a Type II Antifreeze Protein (AFP) gene directly to Rainbow Smelt — one of the cleanest confirmed vertebrate-to-vertebrate HGT events (Graham & Davies 2021)!", "Atlantic Herring")
    tb.add("smelt", "Osmerus mordax (Rainbow Smelt)", "teleosts", "species", 4, 0.0, 99,
           "Separated from herring by >250 Myr, yet shares a nearly identical Type II Antifreeze Protein gene (including intron sequence!) acquired via sperm-mediated HGT!", "Rainbow Smelt")
    tb.add("amniotes", "Amniota (Reptiles & Mammals)", "vertebrates", "clade", 4, 315.0, 98, "Reptiles and Mammals", "Amniotes")
    tb.add("snake", "Boidae / Squamata (Snakes & Lizards)", "amniotes", "order", 4, 150.0, 97, "Donor of BovB retrotransposon to ruminants via tick vectors", "Snakes")
    tb.add("cattle", "Bos taurus (Cattle & Ruminants)", "amniotes", "species", 4, 0.0, 99,
           "~25% of the cow genome consists of BovB retrotransposons horizontally vectored from snakes via ticks ~40 Ma (Walsh et al. 2013 PNAS)!", "Domestic Cattle")

    reticulations = [
        {"from": "solanales_host", "to": "whitefly", "kind": "hgt",
         "label": "Plant → Whitefly Toxin-Shield Gene (BtPMaT1 · Xia 2021 Cell)", "percent": 0.2, "ageMa": 60.0,
         "summary": "The Sweetpotato Whitefly (Bemisia tabaci) stole a flowering-plant detoxification gene (BtPMaT1) via horizontal gene transfer (Xia et al. 2021 Cell), letting it neutralize plant phenolic glycoside toxins and feed on >600 crop species!"},
        {"from": "mucor", "to": "pea_aphid", "kind": "hgt",
         "label": "Fungi → Pea Aphid Carotenoid Pigment Genes (Moran 2010 Science)", "percent": 0.3, "ageMa": 50.0,
         "summary": "Animals normally cannot synthesize carotenoids — except Pea Aphids, which stole an entire fungal carotenoid enzyme cassette (Moran & Jarvik 2010 Science) to control whether they are red or green for predator camouflage!"},
        {"from": "mucor", "to": "spider_mite", "kind": "hgt",
         "label": "Fungi → Spider Mite Carotenoid HGT (Independent Event!)", "percent": 0.2, "ageMa": 80.0,
         "summary": "Two-spotted Spider Mites independently stole fungal carotenoid genes (Grbic et al. 2011 Nature) to produce their vivid orange-red diapause pigment!"},
        {"from": "hornwort", "to": "fern", "kind": "hgt",
         "label": "Hornwort → Fern Neochrome Photoreceptor (Li 2014 PNAS)", "percent": 0.1, "ageMa": 179.0,
         "summary": "A single horizontal transfer of the chimeric red+blue light sensor Neochrome from Hornworts into Ferns ~179 Ma (Li et al. 2014 PNAS) let ferns see dim light and thrive beneath dark angiosperm forest canopies!"},
        {"from": "herring", "to": "smelt", "kind": "hgt",
         "label": "Herring → Smelt Type II Antifreeze Protein (Vertebrate HGT!)", "percent": 0.1, "ageMa": 20.0,
         "summary": "Despite >250 Ma of evolutionary separation, Atlantic Herring and Rainbow Smelt share a >95%-identical Type II Antifreeze Protein gene — including its non-coding intron! — transferred directly between fishes (Graham & Davies 2021 Trends Genet)."},
        {"from": "soil_bacteria", "to": "rotifer", "kind": "hgt",
         "label": "Bacteria → Bdelloid Rotifer (~8–10% Genome HGT!)", "percent": 9.0, "ageMa": 30.0,
         "summary": "Bdelloid rotifers (Adineta vaga) survived 40+ million years without sex by absorbing ~8–10% of their genes from Bacteria, Fungi & Plants whenever their DNA shatters and reassembles after desiccation (Flot et al. 2013 Nature)!"},
        {"from": "ascomycota", "to": "rotifer", "kind": "hgt",
         "label": "Fungi → Bdelloid Rotifer Repair & Metabolic HGT", "percent": 2.5, "ageMa": 25.0,
         "summary": "Fungal enzymes horizontally captured by Bdelloid Rotifers help break down tough detritus and neutralize toxins."},
        {"from": "agrobacterium", "to": "sweet_potato", "kind": "hgt",
         "label": "Agrobacterium → Sweet Potato Natural GMO (~8 ka)", "percent": 0.1, "ageMa": 0.008,
         "summary": "Every cultivated Sweet Potato on Earth carries expressed Agrobacterium T-DNA hormone genes naturally inserted ~8,000 years ago — making sweet potato a natural transgenic crop (Kyndt et al. 2015 PNAS)!"},
        {"from": "solanales_host", "to": "dodder", "kind": "hgt",
         "label": "Host Plants → Parasitic Dodder (>100 Stolen Genes!)", "percent": 1.5, "ageMa": 15.0,
         "summary": "Parasitic Dodder vines (Cuscuta) siphon >100 functional protein-coding genes directly from host plants through feeding haustoria (Yang et al. 2019 Nature Plants)."},
        {"from": "sorghum", "to": "striga", "kind": "hgt",
         "label": "Sorghum Grass → Parasitic Witchweed (Striga HGT)", "percent": 0.6, "ageMa": 10.0,
         "summary": "Purple Witchweed (Striga hermonthica) horizontally captured functional genes directly from its cereal grass hosts (Yoshida et al. 2010 Science)."},
        {"from": "wolbachia", "to": "d_ananassae", "kind": "hgt",
         "label": "Wolbachia → Drosophila Whole-Chromosome HGT", "percent": 1.2, "ageMa": 0.5,
         "summary": "Nearly the entire ~1.2 Mb bacterial chromosome of Wolbachia pipientis integrated directly into chromosome 2 of Drosophila ananassae (Dunning Hotopp et al. 2007 Science)!"},
        {"from": "soil_bacteria", "to": "springtail", "kind": "hgt",
         "label": "Bacteria/Fungi → Springtail Penicillin Genes (~809 HGTs!)", "percent": 3.0, "ageMa": 120.0,
         "summary": "The soil springtail Folsomia candida carries ~809 stolen bacterial and fungal genes — including a working beta-lactam (penicillin-family) antibiotic synthesis cluster!"},
        {"from": "soil_bacteria", "to": "coffee_borer", "kind": "hgt",
         "label": "Bacteria → Coffee Berry Borer Mannanase (HhMAN1)", "percent": 0.1, "ageMa": 20.0,
         "summary": "The Coffee Berry Borer beetle stole a bacterial mannanase enzyme (Acuña et al. 2012 PNAS), enabling it to digest rock-hard coffee seeds."},
        {"from": "vaucheria", "to": "elysia", "kind": "endosymbiosis",
         "label": "Vaucheria → Elysia Sea Slug Kleptoplasty", "percent": 1.0, "ageMa": 10.0,
         "summary": "The Emerald Sea Slug (Elysia chlorotica) slurps living chloroplasts from Vaucheria algae and runs solar photosynthesis inside its own skin for months!"},
        {"from": "snake", "to": "cattle", "kind": "hgt",
         "label": "BovB Retrotransposon (Snake → Tick → Cattle · ~25% DNA)", "percent": 25.0, "ageMa": 40.0,
         "summary": "Tick-vectored horizontal transfer carried BovB retrotransposons from snakes into ancestral ruminants ~40 Ma; today BovB makes up ~25% of the cow genome (Walsh et al. 2013 PNAS)!"},
        {"from": "rickettsia", "to": "eukaryota", "kind": "endosymbiosis",
         "label": "Mitochondria Endosymbiosis (~1.9 Ga)", "percent": 35.0, "ageMa": 1900.0,
         "summary": "The ultimate horizontal gene capture: an Alphaproteobacterium merged into an Asgard archaeon ~1.9 Ga, donating hundreds of bacterial genes to the eukaryotic nucleus."},
        {"from": "cyanobacteria", "to": "plants", "kind": "endosymbiosis",
         "label": "Chloroplast Endosymbiosis (~1.5 Ga)", "percent": 18.0, "ageMa": 1500.0,
         "summary": "A Cyanobacterium merged into early Archaeplastida ~1.5 Ga, transferring thousands of photosynthetic genes into plant nuclear chromosomes."},
    ]

    wgd_events = [
        {"node": "vertebrates", "label": "1R / 2R Vertebrate WGDs (~500–450 Ma)", "ageMa": 475.0,
         "summary": "Two ancient whole-genome duplications expanded the vertebrate regulatory toolkit."},
        {"node": "rotifer", "label": "Bdelloid Rotifer Ancient Tetraploidy", "ageMa": 50.0,
         "summary": "Bdelloid rotifers are degenerate tetraploids whose duplicated chromosomes diverge independently without meiosis."},
    ]

    alt_topologies = [
        {
            "node": "rotifer", "primaryPct": 78,
            "summary": "Because ~8–10% of Adineta vaga genes were acquired horizontally from Bacteria, Fungi & Plants, gene trees across its genome point to three different domains of life!",
            "alternatives": [
                {"from": "soil_bacteria", "to": "rotifer", "pct": 14, "label": "~9% genes cluster directly inside Bacteria"},
                {"from": "ascomycota", "to": "rotifer", "pct": 8, "label": "Fungal & plant HGT gene clusters"},
            ],
        },
    ]

    tb.write(
        os.path.join("web", "public", "data", "phylogenomics-hgt.fractal.json"),
        reticulations, wgd_events, alt_topologies, [],
    )


# =============================================================================
# 2. VIRAL SYMBIOSIS, PALEOVIROLOGY & THE DARK VIROME (MULTI-REALM VIROSPHERE!)
# =============================================================================
def build_dark_virome():
    palette = [
        "#2dd4bf",  # 0: Amoebae / Protists
        "#f59e0b",  # 1: Parasitoid Wasps & Arthropods
        "#38bdf8",  # 2: Jawed Vertebrates / Fish / Amphibians
        "#4ade80",  # 3: Bats & Rodents
        "#a78bfa",  # 4: Primates & Humans
        "#f472b6",  # 5: Marsupials (Koala)
    ]
    tb = PhyloGenomicBuilder(
        "Viral Symbiosis, Paleovirology & The Dark Virome",
        "RetroMyelin (Ghosh 2024 Cell), Wasp Polydnaviruses (Bézier 2009), Bornavirus/Ebola NIRVs & Giant Viruses",
        palette,
    )

    tb.add("root", "Eukaryota (Viral Symbiosis & Paleovirology)", None, "domain", 0, 1900.0, 98,
           "Cellular hosts reshaped by FOUR distinct viral realms: Revtraviricetes, Riboviria (RNA fossils), Naldaviricetes (wasp polydnaviruses) & Varidnaviria (Giant Viruses)!", "Eukaryotes")

    # Amoebae (Giant Virus hosts)
    tb.add("amoebozoa", "Amoebozoa", "root", "supergroup", 0, 1400.0, 94, "Free-living amoebae — evolutionary melting pots for Giant Viruses", "Amoebae")
    tb.add("acanthamoeba", "Acanthamoeba castellanii", "amoebozoa", "species", 0, 0.0, 98,
           "Host of Mimivirus, Pandoravirus & Tupanvirus — exchanges hundreds of genes with Giant Viruses (Schulz et al. 2020 Nature)!", "Acanthamoeba")
    tb.add("dictyostelium", "Dictyostelium discoideum", "amoebozoa", "species", 0, 0.0, 98, "Social amoeba slime mold", "Slime Mold")

    # Animals
    tb.add("metazoa", "Metazoa (Animals)", "root", "kingdom", 1, 780.0, 96, "Animals shaped by viral domestications & paleoviruses", "Animals")

    # Parasitoid Wasps (Polydnaviruses!)
    tb.add("hymenoptera", "Hymenoptera (Parasitoid Wasps)", "metazoa", "order", 1, 240.0, 98,
           "Two wasp families independently domesticated whole DNA viruses into permanent genome-encoded biological syringes!", "Parasitoid Wasps")
    tb.add("ichneumonoidea", "Ichneumonoidea", "hymenoptera", "superfamily", 1, 145.0, 97, "Braconid & Ichneumonid parasitoid wasps", "Parasitoid Superfamily")
    tb.add("braconidae", "Braconidae (Cotesia & Microplitis)", "ichneumonoidea", "family", 1, 103.0, 98,
           "Integrated an entire Nudivirus ~103 Ma ago (Bézier et al. 2009 Science); wasp ovaries mass-produce Bracovirus syringes to paralyze caterpillar immunity!", "Braconid Wasps")
    tb.add("cotesia", "Cotesia congregata", "braconidae", "species", 1, 0.0, 99, "Tobacco Hornworm parasitoid wasp powered by domesticated Bracovirus", "Cotesia Wasp")
    tb.add("microplitis", "Microplitis demolitor", "braconidae", "species", 1, 0.0, 98, "Model Bracovirus-carrying parasitoid wasp", "Microplitis Wasp")
    tb.add("ichneumonidae", "Ichneumonidae (Hyposoter & Campoletis)", "ichneumonoidea", "family", 1, 105.0, 97,
           "Independently domesticated an unrelated large DNA virus (Ichnovirus) into their own wasp chromosomes!", "Ichneumonid Wasps")
    tb.add("hyposoter", "Hyposoter didymator", "ichneumonidae", "species", 1, 0.0, 99, "Model Ichnovirus-producing parasitoid wasp", "Hyposoter Wasp")
    tb.add("apis", "Apis mellifera (Honeybee)", "hymenoptera", "species", 1, 0.0, 99, "Non-polydnavirus hymenopteran outgroup", "Honeybee")

    # Jawed Vertebrates (RetroMyelin 2024 + RAG1/2 + ERVs + Bornavirus/Filovirus NIRVs!)
    tb.add("gnathostomata", "Gnathostomata (Jawed Vertebrates)", "metazoa", "infraphylum", 2, 450.0, 99,
           "Co-opted BOTH a retroviral RNA element (RetroMyelin, Ghosh et al. 2024 Cell) for myelinated nerves AND Transib RAG1/2 for adaptive antibodies!", "Jawed Vertebrates")
    tb.add("chondrichthyes", "Callorhinchus milii (Elephant Shark)", "gnathostomata", "species", 2, 0.0, 99,
           "Cartilaginous fish carrying myelinated nerves & independent RetroMyelin retrotransposon co-option!", "Elephant Shark")
    tb.add("teleosts", "Danio rerio (Zebrafish)", "gnathostomata", "species", 2, 0.0, 99,
           "Knockdown of RetroMyelin in zebrafish & frogs prevents oligodendrocytes from making myelin sheaths (Ghosh et al. 2024 Cell)!", "Zebrafish")
    tb.add("tetrapoda", "Tetrapoda", "gnathostomata", "superclass", 2, 375.0, 99,
           "Captured Ty3/Gypsy Arc neuronal memory capsid (~375 Ma) & RetroMyelin nerve insulation!", "Tetrapods")
    tb.add("xenopus", "Xenopus laevis (African Clawed Frog)", "tetrapoda", "species", 2, 0.0, 99, "Model amphibian in RetroMyelin myelin-sheath study", "Clawed Frog")

    # Mammals
    tb.add("mammalia", "Mammalia", "tetrapoda", "class", 3, 180.0, 99, "Mammals rich in ERVs, Bornavirus EBLNs & ancient Ebola/Filovirus fossils", "Mammals")
    tb.add("koala", "Phascolarctos cinereus (Koala)", "mammalia", "species", 5, 0.0, 99, "Experiencing live KoRV germline invasion right now!", "Koala")
    tb.add("eutheria", "Eutheria (Placental Mammals)", "mammalia", "infraclass", 3, 100.0, 92, "Placental mammals", "Placental Mammals")

    # Bats (Filovirus/Ebola NIRV fossils!)
    tb.add("chiroptera", "Chiroptera (Bats)", "eutheria", "order", 3, 64.0, 96,
           "Carry ~30 Ma endogenous Ebola/Marburg-like Filovirus fossils (NIRVs) & extraordinary viral tolerance (Taylor et al. 2010)!", "Bats")
    tb.add("myotis", "Myotis lucifugus (Little Brown Bat)", "chiroptera", "species", 3, 0.0, 98,
           "Contains ancient endogenous Filovirus (VP35-like) DNA fossils integrated via LINE-1 reverse transcription!", "Little Brown Bat")
    tb.add("eptesicus", "Eptesicus fuscus (Big Brown Bat)", "chiroptera", "species", 3, 0.0, 98, "Carries ancient conserved Filovirus-like VP35 gene", "Big Brown Bat")

    # Rodents (Ground Squirrel Bornavirus immunity!)
    tb.add("rodentia", "Rodentia", "eutheria", "order", 3, 68.0, 97, "Rodents carrying endogenous Bornavirus & Filovirus NIRVs", "Rodents")
    tb.add("squirrel", "Ictidomys tridecemlineatus (13-Lined Ground Squirrel)", "rodentia", "species", 3, 0.0, 99,
           "Expresses an endogenous Bornavirus protein (itEBLN) that actively BLOCKS modern Borna Disease Virus infection (Fujino et al. 2014 PNAS)!", "13-Lined Ground Squirrel")
    tb.add("mouse", "Mus musculus (House Mouse)", "rodentia", "species", 3, 0.0, 99, "Carries ancient rodent Bornavirus EBLN & Syncytin-A/B ERVs", "House Mouse")

    # Primates (Haplorrhini EBLN Bornavirus + Syncytin-1 + HERV-K)
    tb.add("haplorrhini", "Haplorrhini (Monkeys, Apes & Humans)", "eutheria", "suborder", 4, 60.0, 98,
           "Acquired endogenous Bornavirus nucleoprotein genes (hsEBLN-1..4) ~40 Ma via LINE-1 reverse transcription (Horie et al. 2010 Nature)!", "Dry-Nosed Primates")
    tb.add("catarrhini", "Catarrhini (Old World Primates)", "haplorrhini", "parvorder", 4, 29.0, 99, "Captured HERV-W Syncytin-1 (~28 Ma)", "Old World Primates")
    tb.add("macaque", "Macaca mulatta (Rhesus Macaque)", "catarrhini", "species", 4, 0.0, 99, "Shares hsEBLN Bornavirus fossils & Syncytin-1", "Rhesus Macaque")
    tb.add("human", "Homo sapiens (Modern Human)", "catarrhini", "species", 4, 0.0, 99,
           "Carries ~8% ERVs, RetroMyelin nerve sheaths, Arc memory capsids, Syncytin-1/2, HERV-K & 4 ancient Bornavirus EBLN genes!", "Modern Human")

    # Multi-Realm Virosphere miniature oak tree!
    viral_integrations = [
        # --- Realm 1: Revtraviricetes (Retroviruses & Retroelements) ---
        {"id": "retromyelin", "name": "RetroMyelin (ERV RNA Element)", "commonName": "Myelin Retrovirus (2024)",
         "group": "Metaviridae (Ty3/Gypsy)",
         "cladePath": ["Revtraviricetes", "Ortervirales", "Metaviridae (Ty3/Gypsy)"],
         "kind": "retroelement", "target": "gnathostomata",
         "label": "RetroMyelin — Myelin Sheaths (Ghosh 2024 Cell)", "percent": None, "ageMa": 440.0,
         "summary": "Landmark 2024 discovery (Ghosh et al. Cell): an ancient retroviral RNA element ('RetroMyelin') integrated into jawed vertebrates ~440 Ma and regulates MBP expression — enabling myelinated axons, rapid nerve conduction & large vertebrate brains!"},
        {"id": "ty3_gypsy", "name": "Ty3/Gypsy (Arc Capsid)", "commonName": "Arc Memory Virus",
         "group": "Metaviridae (Ty3/Gypsy)",
         "cladePath": ["Revtraviricetes", "Ortervirales", "Metaviridae (Ty3/Gypsy)"],
         "kind": "retroelement", "target": "tetrapoda",
         "label": "Arc Memory Gene (Ty3/Gypsy · ~375 Ma)", "percent": None, "ageMa": 375.0,
         "summary": "Domesticated Ty3/Gypsy retroviral Gag capsid forming virus-like vesicles in neurons to transfer mRNA for synaptic memory (Pastuzyn et al. 2018 Cell)."},
        {"id": "herv_w", "name": "HERV-W (Syncytin-1)", "commonName": "Syncytin-1 ERV",
         "group": "Class I (Gamma-like)",
         "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class I (Gamma-like)"],
         "kind": "retrovirus", "target": "catarrhini",
         "label": "Syncytin-1 Placenta (HERV-W · ~28 Ma)", "percent": None, "ageMa": 28.0,
         "summary": "Class I retroviral envelope protein powering human placental cell fusion (Mi et al. 2000 Nature)."},
        {"id": "herv_k", "name": "HERV-K (HML-2)", "commonName": "HERV-K Embryo Shield",
         "group": "Class II (Beta-like)",
         "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class II (Beta-like)"],
         "kind": "retrovirus", "target": "human",
         "label": "HERV-K 8-Cell Embryo Shield (~2 Ma)", "percent": 8.0, "ageMa": 2.0,
         "summary": "Human-specific Class II ERV activating an antiviral IFITM1 shield in 8-cell human embryos (Grow et al. 2015 Nature)."},
        {"id": "korv", "name": "KoRV (Koala Retrovirus)", "commonName": "Live Koala ERV",
         "group": "Class I (Gamma-like)",
         "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class I (Gamma-like)"],
         "kind": "retrovirus", "target": "koala",
         "label": "KoRV Live Germline Invasion (Today!)", "percent": None, "ageMa": 0.05,
         "summary": "Live retrovirus caught in the act of becoming a permanent endogenous retrovirus across Australian koalas."},
        {"id": "hiv1", "name": "HIV-1 (Lentivirus)", "commonName": "HIV-1 (Exogenous)",
         "group": "Lentivirus",
         "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Lentivirus"],
         "kind": "retrovirus", "target": None,
         "label": "HIV-1 — Exogenous Lentivirus", "percent": None, "ageMa": None,
         "summary": "Iconic exogenous human lentivirus (infects somatic T-cells rather than germline DNA)."},

        # --- Realm 2: Riboviria (Non-Retroviral RNA Virus Fossils — Bornaviruses & Ebola/Filoviruses!) ---
        {"id": "ebln_primate", "name": "hsEBLN-1..4 (Bornavirus Fossil)", "commonName": "Human Bornavirus NIRV",
         "group": "Bornaviridae",
         "cladePath": ["Riboviria (RNA Viruses)", "Mononegavirales", "Bornaviridae"],
         "kind": "retrovirus", "target": "haplorrhini",
         "label": "Endogenous Bornavirus (hsEBLN · ~40 Ma)", "percent": None, "ageMa": 40.0,
         "summary": "Non-retroviral RNA virus fossil! Ancient Bornavirus nucleoprotein mRNAs were accidentally reverse-transcribed by LINE-1 into ancestral primate DNA ~40 Ma (Horie et al. 2010 Nature) — and remain actively transcribed in humans today!"},
        {"id": "ebln_squirrel", "name": "itEBLN (Squirrel Antiviral Bornavirus)", "commonName": "Squirrel Bornavirus Shield",
         "group": "Bornaviridae",
         "cladePath": ["Riboviria (RNA Viruses)", "Mononegavirales", "Bornaviridae"],
         "kind": "retrovirus", "target": "squirrel",
         "label": "Squirrel Bornavirus Antiviral Shield (itEBLN)", "percent": None, "ageMa": 12.0,
         "summary": "13-lined ground squirrels co-opted an endogenous Bornavirus fossil (itEBLN) as a live dominant-negative antiviral shield that blocks modern Borna Disease Virus replication (Fujino et al. 2014 PNAS)!"},
        {"id": "filo_bat", "name": "Endogenous Filovirus (VP35-like NIRV)", "commonName": "Ancient Bat Ebola Fossil",
         "group": "Filoviridae",
         "cladePath": ["Riboviria (RNA Viruses)", "Mononegavirales", "Filoviridae"],
         "kind": "retrovirus", "target": "myotis",
         "label": "Ancient Ebola/Filovirus Fossil in Bats (~30 Ma)", "percent": None, "ageMa": 30.0,
         "summary": "Ancient Ebola/Marburg-like Filovirus genes (NIRVs) were reverse-transcribed into bat & rodent chromosomes ~30 Ma ago (Taylor et al. 2010 BMC Evol Biol), proving filoviruses have co-evolved with mammals for tens of millions of years!"},
        {"id": "ebola_exo", "name": "Zaire Ebolavirus (Exogenous)", "commonName": "Ebolavirus",
         "group": "Filoviridae",
         "cladePath": ["Riboviria (RNA Viruses)", "Mononegavirales", "Filoviridae"],
         "kind": "retrovirus", "target": None,
         "label": "Ebolavirus — Exogenous Filovirus", "percent": None, "ageMa": None,
         "summary": "Modern negative-sense RNA filovirus; ancient relatives left permanent VP35 & NP gene fossils inside bat and marsupial genomes."},
        {"id": "bdv_exo", "name": "Borna Disease Virus 1 (Exogenous)", "commonName": "Borna Disease Virus",
         "group": "Bornaviridae",
         "cladePath": ["Riboviria (RNA Viruses)", "Mononegavirales", "Bornaviridae"],
         "kind": "retrovirus", "target": None,
         "label": "Borna Disease Virus — Nuclear RNA Virus", "percent": None, "ageMa": None,
         "summary": "Unusual neurotropic RNA virus that replicates directly inside the host cell nucleus — explaining why host LINE-1 enzymes repeatedly copied it into mammalian chromosomes!"},

        # --- Realm 3: Naldaviricetes (Domesticated Wasp Polydnaviruses!) ---
        {"id": "bracovirus", "name": "Bracovirus (Domesticated Nudivirus)", "commonName": "Wasp Bracovirus Syringe",
         "group": "Bracovirus (Nudiviridae)",
         "cladePath": ["Naldaviricetes (Polydnaviruses)", "Bracovirus (Nudiviridae)"],
         "kind": "retrovirus", "target": "braconidae",
         "label": "Domesticated Wasp Bracovirus (~103 Ma · Bézier 2009)", "percent": None, "ageMa": 103.0,
         "summary": "Over 100 million years ago, a Nudivirus permanently fused into ancestral Braconid wasp chromosomes (Bézier et al. 2009 Science). Today >18,000 wasp species manufacture viral particles in their ovaries to inject into caterpillars and shut down host immunity!"},
        {"id": "ichnovirus", "name": "Ichnovirus (Domesticated Polydnavirus)", "commonName": "Wasp Ichnovirus Syringe",
         "group": "Ichnovirus",
         "cladePath": ["Naldaviricetes (Polydnaviruses)", "Ichnovirus"],
         "kind": "retrovirus", "target": "ichneumonidae",
         "label": "Domesticated Wasp Ichnovirus (~105 Ma)", "percent": None, "ageMa": 105.0,
         "summary": "Ichneumonid parasitoid wasps independently domesticated a completely different large nuclear DNA virus (Ichnovirus) into their genome to deliver immune-suppressing genes into host caterpillars!"},
        {"id": "baculovirus", "name": "Autographa Baculovirus (Exogenous)", "commonName": "Baculovirus",
         "group": "Naldaviricetes (Polydnaviruses)",
         "cladePath": ["Naldaviricetes (Polydnaviruses)", "Bracovirus (Nudiviridae)"],
         "kind": "retrovirus", "target": None,
         "label": "Baculovirus — Insect dsDNA Virus Relative", "percent": None, "ageMa": None,
         "summary": "Free-living insect-infecting dsDNA virus cousin of the nudiviruses domesticated by Braconid wasps."},

        # --- Realm 4: Varidnaviria (Giant Viruses — Nucleocytoviricota!) ---
        {"id": "mimivirus", "name": "Acanthamoeba Mimivirus (1.2 Mb)", "commonName": "Giant Mimivirus",
         "group": "Mimiviridae",
         "cladePath": ["Varidnaviria (Giant Viruses)", "Nucleocytoviricota", "Mimiviridae"],
         "kind": "retrovirus", "target": "acanthamoeba",
         "label": "Giant Mimivirus ↔ Amoeba Gene Exchange (1.2 Mb!)", "percent": None, "ageMa": 500.0,
         "summary": "Discovered in 2003, Mimivirus is physically larger than some bacteria (~750 nm) with ~1,000 genes — trading metabolic & translation genes back and forth with Acanthamoeba hosts (Schulz et al. 2020 Nature)!"},
        {"id": "pandoravirus", "name": "Pandoravirus salinus (2.5 Mb)", "commonName": "Giant Pandoravirus",
         "group": "Pandoraviridae",
         "cladePath": ["Varidnaviria (Giant Viruses)", "Nucleocytoviricota", "Pandoraviridae"],
         "kind": "retrovirus", "target": "acanthamoeba",
         "label": "Pandoravirus (2.5 Mb Giant Virus · 2,500 Genes)", "percent": None, "ageMa": 400.0,
         "summary": "Amphora-shaped giant virus carrying ~2.5 Mb of DNA and >2,500 genes — larger than many parasitic bacteria — co-evolving with Acanthamoeba."},
        {"id": "tupanvirus", "name": "Tupanvirus (Deep-Sea Giant Virus)", "commonName": "Giant Tupanvirus",
         "group": "Mimiviridae",
         "cladePath": ["Varidnaviria (Giant Viruses)", "Nucleocytoviricota", "Mimiviridae"],
         "kind": "retrovirus", "target": None,
         "label": "Tupanvirus — Almost Complete Translation Apparatus", "percent": None, "ageMa": None,
         "summary": "Deep-ocean giant virus encoding 20 aminoacyl-tRNA synthetases and ~70 tRNAs — blurring the boundary between viruses and cellular life!"},

        # --- Class II DNA Transposons / Polinton-Maverick Giant Virus-Like TEs (3D Shelf Fungi!) ---
        {"id": "transib", "name": "Transib DNA Transposon (RAG1/2)", "commonName": "RAG1/2 Transposon",
         "group": "Class II DNA Transposons", "cladePath": [], "kind": "dnaTransposon", "target": "gnathostomata",
         "label": "RAG1/RAG2 Antibodies (Transib · ~450 Ma)", "percent": None, "ageMa": 450.0,
         "summary": "Cut-and-paste Class II DNA transposon domesticated ~450 Ma in Gnathostomata to create RAG1/2 antibody-shuffling enzymes — right alongside RetroMyelin!"},
        {"id": "polinton", "name": "Polinton / Maverick (Virus-Like DNA TE)", "commonName": "Polinton Virophage TE",
         "group": "Class II DNA Transposons", "cladePath": [], "kind": "dnaTransposon", "target": "acanthamoeba",
         "label": "Polinton / Maverick Giant Virus-Like Transposon", "percent": None, "ageMa": 1200.0,
         "summary": "Self-synthesizing ~20 kb eukaryotic DNA transposons encoding viral capsid & DNA-polymerase genes — evolutionary missing links between virophages, adenoviruses, and eukaryotic transposons (Krupovic & Koonin 2015)!"},
    ]

    wgd_events = [
        {"node": "gnathostomata", "label": "2R Jawed-Vertebrate WGD (~450 Ma)", "ageMa": 450.0,
         "summary": "Whole-genome duplication coinciding with RetroMyelin myelination and RAG1/2 adaptive immunity."},
        {"node": "xenopus", "label": "Xenopus Allotetraploid WGD (~18 Ma)", "ageMa": 18.0,
         "summary": "Allotetraploid genome doubling in Xenopus laevis."},
    ]

    tb.write(
        os.path.join("web", "public", "data", "phylogenomics-virome.fractal.json"),
        [], wgd_events, [], viral_integrations,
    )


# =============================================================================
# 3. ANOPHELES MALARIA MOSQUITOES (FONTAINE ET AL. 2015 SCIENCE — 98% AUTOSOME SWAP!)
# =============================================================================
def build_anopheles_phylogenome():
    palette = [
        "#f472b6",  # 0: Anopheles gambiae complex (massive autosomal introgression!)
        "#fbbf24",  # 1: Sister African Anopheles
        "#38bdf8",  # 2: Asian & American Anopheles
        "#4ade80",  # 3: Culicinae Outgroup (Aedes, Culex)
    ]
    tb = PhyloGenomicBuilder(
        "Anopheles Malaria Mosquitoes (Fontaine et al. 2015)",
        "Fontaine et al. (2015 Science) — 98% Autosomal Introgression vs. X-Chromosome Species Tree",
        palette,
    )

    tb.add("root", "Culicidae (Mosquitoes)", None, "family", 3, 217.0, 99,
           "Mosquitoes — anchored by the most dramatic phylogenomic discordance ever measured in animals (Fontaine et al. 2015 Science)!", "Mosquitoes")
    tb.add("culicinae", "Culicinae (Aedes & Culex)", "root", "subfamily", 3, 130.0, 99, "Dengue/Zika & West Nile mosquito vectors", "Culicine Mosquitoes")
    tb.add("aedes", "Aedes aegypti", "culicinae", "species", 3, 0.0, 99, "Yellow Fever & Dengue mosquito (1.3 Gb TE-rich genome)", "Yellow Fever Mosquito")
    tb.add("culex", "Culex quinquefasciatus", "culicinae", "species", 3, 0.0, 99, "Southern House Mosquito (West Nile vector)", "Southern House Mosquito")

    tb.add("anophelinae", "Anopheles (Malaria Mosquitoes)", "root", "genus", 2, 100.0, 97, "Malaria-transmitting mosquitoes across Africa, Asia & the Americas", "Anopheles Mosquitoes")
    tb.add("a_darlingi", "Anopheles darlingi", "anophelinae", "species", 2, 0.0, 99, "Primary South American malaria vector (Nyssorhynchus)", "Amazon Malaria Mosquito")
    tb.add("cellia_anoph", "Subgenus Cellia (Old World Malaria Vectors)", "anophelinae", "subgenus", 2, 58.0, 94, "African & Asian malaria vectors", "Old World Anopheles")
    tb.add("a_stephensi", "Anopheles stephensi", "cellia_anoph", "species", 2, 0.0, 99, "Urban Asian & invasive East African malaria vector", "Asian Urban Malaria Mosquito")
    tb.add("a_funestus", "Anopheles funestus", "cellia_anoph", "species", 2, 0.0, 98, "Major sub-Saharan African malaria vector", "Funestus Malaria Mosquito")
    tb.add("pyretophorus", "Series Pyretophorus", "cellia_anoph", "series", 1, 28.0, 88, "Closest relatives of the A. gambiae species complex", "Pyretophorus Group")
    tb.add("a_epiroticus", "Anopheles epiroticus", "pyretophorus", "species", 1, 0.0, 98, "Southeast Asian coastal malaria vector", "Coastal Asian Anopheles")
    tb.add("a_christyi", "Anopheles christyi", "pyretophorus", "species", 1, 0.0, 95, "Highland East African sister species to the gambiae complex", "Christyi Mosquito")

    # The Famous Anopheles gambiae Species Complex (X-chromosome true species tree!)
    tb.add("gambiae_complex", "Anopheles gambiae Complex (True X-Chr Tree)", "pyretophorus", "clade", 0, 1.85, 12,
           "EXTREME DISCORDANCE (gCF = 12%!): Pervasive autosomal introgression overwrote 98% of the genome — ONLY the X chromosome preserves the true species tree (Fontaine et al. 2015 Science)!", "Gambiae Complex")
    tb.add("a_merus", "Anopheles merus", "gambiae_complex", "species", 0, 0.0, 74, "Saltwater East African coastal species", "Saltwater Gambiae (merus)")
    tb.add("gambiae_core", "Core Gambiae–Arabiensis–Melas Clade", "gambiae_complex", "clade", 0, 1.65, 16,
           "Massive Spanish moss: autosomes group A. gambiae + A. arabiensis, while the X chromosome reveals A. arabiensis + A. quadriannulatus!", "Core Complex")
    tb.add("a_melas", "Anopheles melas", "gambiae_core", "species", 0, 0.0, 76, "West African brackish-water mangrove mosquito", "Mangrove Gambiae (melas)")
    tb.add("arabiensis_quad", "A. arabiensis + A. quadriannulatus (True X-Chr Clade)", "gambiae_core", "clade", 0, 1.45, 19,
           "True species sisterhood preserved ONLY on the X chromosome (Fontaine et al. 2015 Science)!", "Arabiensis–Quadriannulatus")
    tb.add("a_quadriannulatus", "Anopheles quadriannulatus", "arabiensis_quad", "species", 0, 0.0, 82,
           "Cattle-biting non-vector species; true X-chromosome sister of A. arabiensis!", "Cattle-Biting Anopheles")
    tb.add("a_arabiensis", "Anopheles arabiensis", "arabiensis_quad", "species", 0, 0.0, 62,
           "Arid-savanna malaria vector; swapped ~98% of autosomal gene trees & the heat-tolerant 2La inversion with A. gambiae!", "Arabiensis Malaria Mosquito")
    tb.add("gambiae_coluzzii", "A. gambiae + A. coluzzii (Major Human Vectors)", "gambiae_core", "clade", 0, 0.55, 42,
           "Anthropophilic malaria super-vectors exchanging insecticide resistance (kdr) via adaptive introgression!", "Gambiae–Coluzzii")
    tb.add("a_gambiae", "Anopheles gambiae (sensu stricto)", "gambiae_coluzzii", "species", 0, 0.0, 66,
           "Primary African malaria vector — inherited the arid-climate 2La inversion from A. arabiensis!", "African Malaria Mosquito")
    tb.add("a_coluzzii", "Anopheles coluzzii (M-Form)", "gambiae_coluzzii", "species", 0, 0.0, 68,
           "Urban/rice-field sister species that acquired pyrethroid resistance (kdr) from A. gambiae!", "Coluzzii Malaria Mosquito")

    reticulations = [
        {"from": "a_arabiensis", "to": "a_gambiae", "kind": "introgression",
         "label": "98% Autosomal Introgression (A. arabiensis ↔ A. gambiae)", "percent": 62.0, "ageMa": 0.9,
         "summary": "Massive post-speciation hybridization between A. arabiensis and A. gambiae completely overwrote the species tree across ~98% of autosomal loci — leaving only the X chromosome to record true species history (Fontaine et al. 2015 Science)!"},
        {"from": "a_arabiensis", "to": "a_coluzzii", "kind": "introgression",
         "label": "2La Arid-Climate Inversion Flow (A. arabiensis → A. gambiae/coluzzii)", "percent": 15.0, "ageMa": 0.5,
         "summary": "The giant 22 Mb '2La' chromosomal inversion jumped from arid-adapted A. arabiensis into A. gambiae & A. coluzzii, letting malaria mosquitoes expand from rainforests into dry sub-Saharan savannas!"},
        {"from": "a_gambiae", "to": "a_coluzzii", "kind": "introgression",
         "label": "Insecticide Resistance (kdr) Adaptive Introgression", "percent": 8.0, "ageMa": 0.001,
         "summary": "Within the past few decades, bed-net insecticide resistance mutations (Vgsc kdr) jumped directly from A. gambiae into A. coluzzii across West Africa (Norris et al. 2015 PNAS)!"},
        {"from": "a_quadriannulatus", "to": "a_merus", "kind": "introgression",
         "label": "Ancient A. quadriannulatus ↔ A. merus Gene Flow", "percent": 4.0, "ageMa": 1.1,
         "summary": "Secondary ancestral gene flow detected across chromosome 3 between East African lineages (Fontaine et al. 2015)."},
    ]

    alt_topologies = [
        {
            "node": "gambiae_complex", "primaryPct": 12,
            "summary": "Fontaine et al. (2015 Science): Only ~12% of genomic windows (concentrated on the X chromosome) support the true species tree; ~62% of the autosomes group A. gambiae + A. arabiensis, and ~26% support other discordant topologies!",
            "alternatives": [
                {"from": "a_gambiae", "to": "a_arabiensis", "pct": 62, "label": "62% autosomal windows: A. gambiae + A. arabiensis (Introgression!)"},
                {"from": "a_gambiae", "to": "a_merus", "pct": 14, "label": "14% windows: A. gambiae + A. merus ILS/introgression"},
                {"from": "a_arabiensis", "to": "a_melas", "pct": 12, "label": "12% windows: A. arabiensis + A. melas ILS"},
            ],
        },
    ]

    tb.write(
        os.path.join("web", "public", "data", "phylogenomics-anopheles.fractal.json"),
        reticulations, [], alt_topologies, [],
    )


# =============================================================================
# 4. FLOWERING PLANT PHYLOGENOME & K-PG WGD BURSTS (ZUNTINI 2024 NATURE / 1KP)
# =============================================================================
def build_plants_phylogenome():
    palette = [
        "#2dd4bf",  # 0: Algae, Mosses, Hornworts & Ferns
        "#f59e0b",  # 1: Gymnosperms & Basal Angiosperms
        "#38bdf8",  # 2: Monocots (Orchids, Palms, Grasses, Wheat, Maize)
        "#4ade80",  # 3: Rosids (Roses, Apples, Strawberries, Citrus, Brassicas, Legumes)
        "#f472b6",  # 4: Asterids (Coffee, Potatoes, Sunflowers, Sweet Potato, Carnivores)
        "#a78bfa",  # 5: Magnoliids
    ]
    tb = PhyloGenomicBuilder(
        "Flowering Plant Phylogenome & K-Pg WGD Bursts",
        "Zuntini et al. (2024 Nature, Kew 9,500 Genera) & OneKP (Leebens-Mack et al. 2019 Nature)",
        palette,
    )

    tb.add("root", "Viridiplantae (Green Plants)", None, "clade", 0, 1100.0, 99,
           "Plant evolution is driven by recurrent Whole-Genome Duplications (13 bark burls!) — especially a dramatic global WGD burst clustered right around the 66 Ma K-Pg extinction!", "Green Plants")
    tb.add("chlamy", "Chlamydomonas reinhardtii", "root", "species", 0, 0.0, 99, "Unicellular green alga baseline (no land-plant WGDs)", "Green Alga")
    tb.add("embryophyta", "Embryophyta (Land Plants)", "root", "clade", 0, 480.0, 98, "Colonized land ~480 Ma", "Land Plants")

    # Bryophytes & Ferns (Neochrome HGT!)
    tb.add("bryophytes", "Bryophyta & Anthocerotophyta", "embryophyta", "clade", 0, 460.0, 84, "Mosses & Hornworts", "Mosses & Hornworts")
    tb.add("physcomitrium", "Physcomitrium patens", "bryophytes", "species", 0, 0.0, 99, "Spreading Earthmoss (2 moss WGDs)", "Earthmoss")
    tb.add("hornwort", "Anthoceros agrestis", "bryophytes", "species", 0, 0.0, 97, "Donated Neochrome photoreceptor directly to ferns via HGT!", "Field Hornwort")
    tb.add("tracheophyta", "Tracheophyta (Vascular Plants)", "embryophyta", "clade", 0, 430.0, 99, "Ferns & Seed Plants", "Vascular Plants")
    tb.add("fern", "Ceratopteris richardii", "tracheophyta", "species", 0, 0.0, 98, "Polypod fern transformed by hornwort Neochrome HGT & fern WGD", "C-Fern")

    # Seed Plants (ζ WGD!)
    tb.add("spermatophyta", "Spermatophyta (Seed Plants)", "tracheophyta", "clade", 1, 330.0, 99,
           "Ancestral ζ (zeta) Seed-Plant WGD (~319 Ma) doubled seed-development gene families!", "Seed Plants")
    tb.add("gymnosperms", "Gymnospermae (Conifers & Ginkgo)", "spermatophyta", "clade", 1, 300.0, 96, "Giant-genome conifers (20+ Gb) & Ginkgo", "Conifers & Ginkgo")
    tb.add("ginkgo", "Ginkgo biloba", "gymnosperms", "species", 1, 0.0, 99, "10.6 Gb living fossil genome", "Ginkgo")
    tb.add("spruce", "Picea abies (Norway Spruce)", "gymnosperms", "species", 1, 0.0, 98, "20 Gb conifer genome expanded by LTR retroelements", "Norway Spruce")

    # Angiosperms (ε WGD!)
    tb.add("angiosperms", "Angiospermae (Flowering Plants)", "spermatophyta", "clade", 1, 195.0, 97,
           "Ancestral ε (epsilon) Angiosperm WGD (~192 Ma) diversified MADS-box floral genes — sparking Darwin's 'abominable mystery'!", "Flowering Plants")
    tb.add("amborella", "Amborella trichopoda", "angiosperms", "species", 1, 0.0, 98, "Sister to all other flowering plants; lacks later eudicot/monocot WGDs!", "Amborella")
    tb.add("nymphaea", "Nymphaea colorata (Water Lily)", "angiosperms", "species", 1, 0.0, 97, "Early-diverging water lily with its own ancient WGD", "Blue Water Lily")

    # Mesangiospermae Rapid Radiation (41% gCF — Magnoliids vs Monocots vs Eudicots!)
    tb.add("mesangiospermae", "Mesangiospermae (Core Flowering Plants)", "angiosperms", "clade", 5, 145.0, 41,
           "Iconic phylogenomic ILS fork (gCF = 41% in Zuntini 2024 & OneKP): Magnoliids, Monocots & Eudicots exploded within a few million years!", "Core Flowering Plants")

    # Magnoliids
    tb.add("magnoliids", "Magnoliids (Avocado & Magnolia)", "mesangiospermae", "clade", 5, 125.0, 88, "Ancient aromatic flowering trees", "Magnoliids")
    tb.add("magnolia", "Magnolia biondii", "magnoliids", "species", 5, 0.0, 97, "Ancient Magnolia lineage with two magnoliid WGDs", "Magnolia")
    tb.add("avocado", "Persea americana", "magnoliids", "species", 5, 0.0, 98, "Laurales tree sharing magnoliid polyploidy", "Avocado")

    # Monocots (τ/σ/ρ WGDs + Orchids + Maize + Wheat 6n!)
    tb.add("monocots", "Monocotyledonae (Monocots)", "mesangiospermae", "clade", 2, 132.0, 94,
           "Shaped by nested τ (tau) monocot WGD + grass σ/ρ WGDs!", "Monocots")
    tb.add("orchid", "Phalaenopsis equestris (Orchid)", "monocots", "species", 2, 0.0, 97,
           "Orchidaceae K-Pg WGD (~66 Ma) fueled >28,000 orchid species!", "Moth Orchid")
    tb.add("poaceae", "Poaceae (Grasses & Cereals)", "monocots", "family", 2, 70.0, 98,
           "ρ (rho) Grass WGD (~70 Ma) right before the K-Pg boundary!", "Grasses & Cereals")
    tb.add("rice", "Oryza sativa", "poaceae", "species", 2, 0.0, 99, "Compact 389 Mb cereal reference genome", "Rice")
    tb.add("maize", "Zea mays (Corn / Maize)", "poaceae", "species", 2, 0.0, 99,
           "Experienced its own young allotetraploid WGD ~11 Ma followed by massive TE expansion!", "Maize / Corn")
    tb.add("triticeae", "Triticeae (Wheat & Goatgrasses)", "poaceae", "tribe", 2, 12.0, 93, "Nested hybrid polyploidy creating Durum (4n) & Bread Wheat (6n)", "Wheats")
    tb.add("einkorn", "Triticum urartu (AA)", "triticeae", "species", 2, 0.0, 99, "Wild diploid A-genome donor", "Einkorn (AA)")
    tb.add("speltoides", "Aegilops speltoides (BB)", "triticeae", "species", 2, 0.0, 98, "Wild B-genome donor", "B-Goatgrass")
    tb.add("tauschii", "Aegilops tauschii (DD)", "triticeae", "species", 2, 0.0, 99, "Wild D-genome donor", "D-Goatgrass")
    tb.add("bread_wheat", "Triticum aestivum (Bread Wheat 6n)", "triticeae", "species", 2, 0.0, 96,
           "Hexaploid (6n = AABBDD, 16 Gb) Bread Wheat from two sequential hybrid WGDs!", "Bread Wheat (6n)")

    # Core Eudicots (γ Hexaploidy WGT ~120 Ma!)
    tb.add("eudicots", "Core Eudicots (γ Hexaploidy Clade)", "mesangiospermae", "clade", 3, 125.0, 96,
           "Every Core Eudicot (~75% of all flowering plants!) descends from the γ (gamma) Whole-Genome Triplication (~120 Ma)!", "Core Eudicots")

    # Rosids
    tb.add("rosids", "Rosids", "eudicots", "clade", 3, 112.0, 68, "Rapid Cretaceous radiation (gCF ~68%) of legumes, roses, apples, citrus & brassicas", "Rosids")
    tb.add("fabaceae", "Glycine max (Soybean / Legumes)", "rosids", "species", 3, 0.0, 99,
           "Legume K-Pg WGD (~59 Ma) + young Soybean WGD (~13 Ma) enabled nitrogen-fixing root nodules!", "Soybean")
    tb.add("rosaceae", "Rosaceae (Apples, Roses & Strawberries)", "rosids", "family", 3, 95.0, 95, "Home to polyploid apples & octoploid garden strawberries!", "Rose Family")
    tb.add("apple", "Malus domestica (Apple)", "rosaceae", "species", 3, 0.0, 99,
           "Underwent a Maleae WGD (~50 Ma) that created the fleshy pome fruit!", "Apple")
    tb.add("f_vesca", "Fragaria vesca (Woodland Strawberry 2n)", "rosaceae", "species", 3, 0.0, 99, "Diploid parent of octoploid garden strawberry", "Woodland Strawberry (2n)")
    tb.add("f_iinumae", "Fragaria iinumae (Japanese Strawberry 2n)", "rosaceae", "species", 3, 0.0, 98, "Second diploid ancestor of octoploid garden strawberry", "Japanese Strawberry (2n)")
    tb.add("strawberry", "Fragaria × ananassa (Garden Strawberry 8n)", "rosaceae", "species", 3, 0.0, 94,
           "Allo-octoploid (8n!) combining 4 wild diploid strawberry subgenomes (~1 Ma, Edger et al. 2019 Nature Genetics)!", "Garden Strawberry (8n)")
    tb.add("brassica_clade", "Brassicaceae (Mustards & Canola)", "rosids", "family", 3, 35.0, 98, "Arabidopsis + Triangle of U polyploid brassicas", "Brassicas")
    tb.add("b_rapa", "Brassica rapa (Turnip AA)", "brassica_clade", "species", 3, 0.0, 99, "Turnip parent of Canola", "Turnip (AA)")
    tb.add("b_oleracea", "Brassica oleracea (Cabbage CC)", "brassica_clade", "species", 3, 0.0, 99, "Cabbage/Broccoli parent of Canola", "Cabbage (CC)")
    tb.add("canola", "Brassica napus (Canola 4n)", "brassica_clade", "species", 3, 0.0, 97, "Allotetraploid hybrid (AACC)", "Canola (4n)")
    tb.add("citrus_clade", "Citrus (Pomelo, Mandarin & Orange)", "rosids", "genus", 3, 8.0, 76, "Iconic hybrid fruit network (Wu et al. 2018 Nature)", "Citrus")
    tb.add("pomelo", "Citrus maxima (Pomelo)", "citrus_clade", "species", 3, 0.0, 99, "Ancestral Pomelo", "Pomelo")
    tb.add("mandarin", "Citrus reticulata (Mandarin)", "citrus_clade", "species", 3, 0.0, 98, "Ancestral Mandarin", "Mandarin")
    tb.add("sweet_orange", "Citrus × sinensis (Sweet Orange)", "citrus_clade", "species", 3, 0.0, 86, "25% Pomelo + 75% Mandarin hybrid", "Sweet Orange")

    # Asterids + Carnivorous Plants
    tb.add("asterids", "Asterids (Coffee, Sunflowers, Potatoes & Carnivores)", "eudicots", "clade", 4, 114.0, 92,
           "Explosive K-Pg WGD bursts in Sunflowers (Asteraceae) & Nightshades (Solanaceae)!", "Asterids")
    tb.add("sunflower", "Helianthus annuus (Sunflower)", "asterids", "species", 4, 0.0, 99,
           "Asteraceae K-Pg WGD (~66 Ma) + Heliantheae WGD (~29 Ma) drove >32,000 daisy-family species!", "Sunflower")
    tb.add("dionaea", "Dionaea muscipula (Venus Flytrap)", "eudicots", "species", 4, 0.0, 97,
           "Carnivorous-plant WGD repurposed duplicated root-absorption genes into insect-digesting snap traps (Palfalvi et al. 2020 Current Biology)!", "Venus Flytrap")
    tb.add("solanales", "Solanales (Potato, Sweet Potato & Dodder)", "asterids", "order", 4, 85.0, 95, "Nightshades & Morning Glories", "Solanales")
    tb.add("potato", "Solanum tuberosum (Potato 4n)", "solanales", "species", 4, 0.0, 98, "Solanaceae K-Pg WGT (~66 Ma) + autotetraploid potato crop", "Potato")
    tb.add("sweet_potato", "Ipomoea batatas (Sweet Potato 6n)", "solanales", "species", 4, 0.0, 98, "Hexaploid naturally transgenic sweet potato", "Sweet Potato")
    tb.add("dodder", "Cuscuta campestris (Parasitic Dodder)", "solanales", "species", 4, 0.0, 96, "Stole >100 functional genes from host plants via HGT!", "Dodder Vine")
    tb.add("coffea", "Coffea (Arabica & Robusta)", "asterids", "genus", 4, 10.0, 97, "Coffee genus", "Coffee")
    tb.add("robusta", "Coffea canephora (Robusta)", "coffea", "species", 4, 0.0, 99, "Diploid parent of Arabica", "Robusta Coffee")
    tb.add("eugenioides", "Coffea eugenioides", "coffea", "species", 4, 0.0, 99, "Diploid parent of Arabica", "Eugenioides Coffee")
    tb.add("arabica", "Coffea arabica (Arabica 4n)", "coffea", "species", 4, 0.0, 97, "Allotetraploid hybrid (~600 ka, Salojärvi 2024)", "Arabica Coffee (4n)")

    reticulations = [
        {"from": "hornwort", "to": "fern", "kind": "hgt",
         "label": "Hornwort → Fern Neochrome Photoreceptor (Li 2014 PNAS)", "percent": 0.1, "ageMa": 179.0,
         "summary": "Ferns horizontally stole the chimeric Neochrome photoreceptor from Hornworts ~179 Ma, enabling ferns to diversify in the shady canopy beneath flowering plants!"},
        {"from": "speltoides", "to": "bread_wheat", "kind": "hybrid",
         "label": "B-Genome Goatgrass → Wheat Hybridization", "percent": 33.0, "ageMa": 0.5,
         "summary": "Wild B-genome goatgrass crossed with Einkorn (AA) to form tetraploid Emmer/Durum wheat."},
        {"from": "tauschii", "to": "bread_wheat", "kind": "hybrid",
         "label": "D-Genome Goatgrass → Bread Wheat (6n = AABBDD)", "percent": 33.0, "ageMa": 0.0085,
         "summary": "Aegilops tauschii (DD) hybridized with tetraploid wheat ~8,500 yrs ago to create 16 Gb hexaploid Bread Wheat!"},
        {"from": "f_iinumae", "to": "strawberry", "kind": "hybrid",
         "label": "4 Wild Diploids → Octoploid Strawberry (8n · Edger 2019)", "percent": 50.0, "ageMa": 1.1,
         "summary": "The modern Garden Strawberry (Fragaria × ananassa) is an allo-octoploid (8n) uniting four distinct wild diploid strawberry genomes (Edger et al. 2019 Nature Genetics)!"},
        {"from": "b_rapa", "to": "canola", "kind": "hybrid",
         "label": "Turnip × Cabbage → Canola (4n AACC)", "percent": 50.0, "ageMa": 0.0075,
         "summary": "Triangle of U hybridization uniting Brassica rapa (AA) and B. oleracea (CC)."},
        {"from": "pomelo", "to": "sweet_orange", "kind": "hybrid",
         "label": "Pomelo → Sweet Orange Hybrid (~25%)", "percent": 25.0, "ageMa": 0.01,
         "summary": "Sweet Orange combines ~25% Pomelo and ~75% Mandarin ancestry (Wu et al. 2018 Nature)."},
        {"from": "robusta", "to": "arabica", "kind": "hybrid",
         "label": "Robusta × Eugenioides → Arabica Coffee (4n)", "percent": 50.0, "ageMa": 0.6,
         "summary": "Natural allotetraploid hybridization ~600 ka created Coffea arabica (Salojärvi et al. 2024 Nature Genetics)."},
        {"from": "fabaceae", "to": "dodder", "kind": "hgt",
         "label": "Host Legumes → Parasitic Dodder (>100 Stolen Genes)", "percent": 1.5, "ageMa": 15.0,
         "summary": "Dodder (Cuscuta) horizontally steals functional genes directly from host plants through its haustoria (Yang et al. 2019 Nature Plants)."},
    ]

    wgd_events = [
        {"node": "spermatophyta", "label": "ζ (Zeta) Seed-Plant WGD (~319 Ma)", "ageMa": 319.0,
         "summary": "Ancestral seed-plant genome doubling (Jiao et al. 2011 Nature) that diversified seed-development genes."},
        {"node": "angiosperms", "label": "ε (Epsilon) Flowering-Plant WGD (~192 Ma)", "ageMa": 192.0,
         "summary": "Ancestral angiosperm WGD creating the floral MADS-box toolkit behind all ~350,000 flowering plant species!"},
        {"node": "eudicots", "label": "γ (Gamma) Core Eudicot Hexaploidy (3× · ~120 Ma)", "ageMa": 120.0,
         "summary": "Massive whole-genome TRIPLICATION at the base of Core Eudicots — shared by roses, oaks, coffee, citrus, sunflowers & legumes!"},
        {"node": "monocots", "label": "τ (Tau) Monocot WGD (~130 Ma)", "ageMa": 130.0,
         "summary": "Ancient monocot whole-genome duplication shared by palms, orchids, bananas & grasses."},
        {"node": "poaceae", "label": "ρ (Rho) Grass K-Pg WGD (~70 Ma)", "ageMa": 70.0,
         "summary": "Cereal-family WGD right before the K-Pg asteroid impact, fueling the global expansion of grasslands!"},
        {"node": "orchid", "label": "Orchidaceae K-Pg WGD (~66 Ma)", "ageMa": 66.0,
         "summary": "Part of the famous plant K-Pg polyploidy wave (Vanneste et al. 2014): polyploid plants survived the impact winter better than diploids!"},
        {"node": "fabaceae", "label": "Legume K-Pg WGD (~59 Ma)", "ageMa": 59.0,
         "summary": "Whole-genome duplication in legumes enabling evolution of nitrogen-fixing root nodules."},
        {"node": "sunflower", "label": "Asteraceae K-Pg WGD Burst (~66 Ma)", "ageMa": 66.0,
         "summary": "Whole-genome triplication/duplication at the K-Pg boundary propelling the sunflower/daisy family to >32,000 species!"},
        {"node": "potato", "label": "Solanaceae K-Pg Triplication (~66 Ma)", "ageMa": 66.0,
         "summary": "Nightshade whole-genome triplication driving tomato, potato, pepper & eggplant diversity."},
        {"node": "dionaea", "label": "Venus Flytrap Carnivory WGD (~60 Ma)", "ageMa": 60.0,
         "summary": "Genome doubling let the ancestor of Venus Flytrap & Sundews repurpose duplicated root genes into prey-digesting snap traps (Palfalvi 2020)!"},
        {"node": "apple", "label": "Apple / Maleae WGD (~50 Ma)", "ageMa": 50.0,
         "summary": "Genome doubling in ancestral apples & pears that transformed dry capsules into fleshy pome fruits."},
        {"node": "maize", "label": "Maize Allotetraploid WGD (~11 Ma)", "ageMa": 11.0,
         "summary": "Recent genome doubling in the ancestor of Corn (Zea mays)."},
        {"node": "strawberry", "label": "Octoploid Strawberry WGD (8n · ~1 Ma)", "ageMa": 1.1,
         "summary": "Nested polyploidy uniting four wild diploid genomes into 8n Garden Strawberry!"},
        {"node": "bread_wheat", "label": "Bread Wheat Hexaploid WGD (6n · ~8.5 ka)", "ageMa": 0.0085,
         "summary": "Double hybridization creating 16 Gb hexaploid Bread Wheat (AABBDD)."},
    ]

    alt_topologies = [
        {
            "node": "mesangiospermae", "primaryPct": 41,
            "summary": "Kew 9,500-Genera (Zuntini 2024 Nature) & OneKP (2019): Magnoliids, Monocots & Core Eudicots radiated so rapidly ~145 Ma that ~59% of gene trees disagree on their branching order!",
            "alternatives": [
                {"from": "magnoliids", "to": "eudicots", "pct": 33, "label": "33% gene trees: Magnoliids + Core Eudicots"},
                {"from": "magnoliids", "to": "monocots", "pct": 26, "label": "26% gene trees: Magnoliids + Monocots"},
            ],
        },
        {
            "node": "rosids", "primaryPct": 54,
            "summary": "COM-clade / Fabid vs Malvid rapid Cretaceous radiation (~112 Ma): heavy gene-tree discordance across major rosid orders.",
            "alternatives": [
                {"from": "fabaceae", "to": "brassica_clade", "pct": 25, "label": "25% gene trees: Alternative COM-clade Malvid grouping"},
                {"from": "rosaceae", "to": "citrus_clade", "pct": 21, "label": "21% gene trees: Alternative Fabid–Malvid fork"},
            ],
        },
    ]

    tb.write(
        os.path.join("web", "public", "data", "phylogenomics-plants.fractal.json"),
        reticulations, wgd_events, alt_topologies, [],
    )


# =============================================================================
# 5. 233-SPECIES PRIMATE PHYLOGENOME (KUDERNA ET AL. 2023 SCIENCE)
# =============================================================================
def build_primates_233_phylogenome():
    palette = [
        "#22c55e",  # 0: Strepsirrhini (Lemurs & Lorises)
        "#38bdf8",  # 1: Platyrrhini (New World Monkeys)
        "#f59e0b",  # 2: Cercopithecidae (Baboons, Macaques, Guenons, Colobines)
        "#f472b6",  # 3: Gibbons & Great Apes
        "#a78bfa",  # 4: Hominins
    ]
    tb = PhyloGenomicBuilder(
        "233-Species Primate Phylogenome (Kuderna et al. 2023)",
        "Primate Genomes Project (Kuderna et al. 2023 Science; 233 Species, 86% of Primate Genera)",
        palette,
    )

    tb.add("root", "Primates (233-Genome Study)", None, "order", 0, 68.0, 99,
           "233-species whole-genome Primate phylogeny (Kuderna et al. 2023 Science) revealing massive ILS & pervasive baboon, macaque, guenon & hominin hybridization!", "Primates")

    # Strepsirrhini (Lemurs & Lorises)
    tb.add("strepsirrhini", "Strepsirrhini (Lemurs & Bushbabies)", "root", "suborder", 0, 58.0, 98, "Wet-nosed primates", "Lemurs & Lorises")
    tb.add("galago", "Otolemur garnettii (Bushbaby)", "strepsirrhini", "species", 0, 0.0, 99, "Carries horizontally transferred SPIN Space Invaders DNA transposon!", "Greater Bushbaby")
    tb.add("lemurs", "Lemuriformes (Madagascar Lemurs)", "strepsirrhini", "infraorder", 0, 45.0, 64,
           "Rapid Madagascar adaptive radiation with extensive ILS among lemur families!", "Madagascar Lemurs")
    tb.add("ringtail", "Lemur catta (Ring-Tailed Lemur)", "lemurs", "species", 0, 0.0, 97, "Iconic Madagascar lemur", "Ring-Tailed Lemur")
    tb.add("eulemur_f", "Eulemur fulvus (Common Brown Lemur)", "lemurs", "species", 0, 0.0, 88, "Active hybrid zones with collared & red-fronted lemurs in Madagascar", "Brown Lemur")
    tb.add("eulemur_r", "Eulemur rufifrons (Red-Fronted Lemur)", "lemurs", "species", 0, 0.0, 88, "Exchanges alleles across natural Malagasy hybrid zones", "Red-Fronted Lemur")
    tb.add("sifaka", "Propithecus coquereli (Coquerel's Sifaka)", "lemurs", "species", 0, 0.0, 96, "Indriid leaping lemur", "Coquerel's Sifaka")
    tb.add("aye_aye", "Daubentonia madagascariensis (Aye-Aye)", "lemurs", "species", 0, 0.0, 99, "Basal Madagascar lemur lineage", "Aye-Aye")

    # Haplorrhini
    tb.add("haplorrhini", "Haplorrhini", "root", "suborder", 1, 61.0, 98, "Tarsiers, Monkeys & Apes — acquired Bornavirus EBLN fossils ~40 Ma!", "Dry-Nosed Primates")
    tb.add("tarsier", "Carlito syrichta (Philippine Tarsier)", "haplorrhini", "species", 1, 0.0, 98, "Nocturnal tarsier sister to Simiiformes", "Philippine Tarsier")
    tb.add("simiiformes", "Simiiformes (Monkeys & Apes)", "haplorrhini", "infraorder", 1, 43.0, 99, "Captured Syncytin-2 & MER41 immunity ERVs", "Monkeys & Apes")

    # Platyrrhini (New World Monkeys — rapid family radiation!)
    tb.add("platyrrhini", "Platyrrhini (New World Monkeys)", "simiiformes", "parvorder", 1, 21.0, 56,
           "Rapid South American radiation after transatlantic rafting (~21 Ma) — heavy 3-way ILS between Cebidae, Atelidae & Pitheciidae (Kuderna 2023)!", "New World Monkeys")
    tb.add("marmoset", "Callithrix jacchus (Common Marmoset)", "platyrrhini", "species", 1, 0.0, 97, "Cebidae — chimeric twins & rapid callitrichid evolution", "Common Marmoset")
    tb.add("capuchin", "Cebus imitator (White-Faced Capuchin)", "platyrrhini", "species", 1, 0.0, 96, "Tool-using Cebid monkey", "Capuchin Monkey")
    tb.add("howler", "Alouatta palliata (Mantled Howler)", "platyrrhini", "species", 1, 0.0, 96, "Atelidae — independently evolved trichromatic vision", "Howler Monkey")
    tb.add("saki", "Pithecia pithecia (White-Faced Saki)", "platyrrhini", "species", 1, 0.0, 95, "Pitheciidae seed-predator monkey", "White-Faced Saki")

    # Catarrhini (Old World Monkeys & Apes)
    tb.add("catarrhini", "Catarrhini (Old World Primates)", "simiiformes", "parvorder", 2, 29.0, 99, "Old World Monkeys & Apes", "Old World Primates")

    # Cercopithecidae (Baboons, Macaques, Guenons — Reticulation Hotspots!)
    tb.add("cercopithecidae", "Cercopithecidae (Old World Monkeys)", "catarrhini", "family", 2, 18.0, 98, "Colobines, Guenons, Macaques & Baboons", "Old World Monkeys")
    tb.add("colobus", "Colobus angolensis (Angolan Colobus)", "cercopithecidae", "species", 2, 0.0, 98, "Leaf-eating colobine monkey", "Angolan Colobus")
    tb.add("snub_nose", "Rhinopithecus roxellana (Golden Snub-Nosed Monkey)", "cercopithecidae", "species", 2, 0.0, 96,
           "High-altitude colobine shaped by ancestral hybrid speciation (Wu et al. 2023 Science — sister paper in the same issue)!", "Golden Snub-Nosed Monkey")

    tb.add("cercopithecinae", "Cercopithecinae (Guenons, Macaques & Baboons)", "cercopithecidae", "subfamily", 2, 11.5, 46,
           "Major phylogenomic reticulation hotspot in Kuderna et al. (2023 Science): massive gene flow among Baboons, Macaques & African Guenons!", "Baboons, Macaques & Guenons")
    tb.add("guenons", "Cercopithecini (African Guenons)", "cercopithecinae", "tribe", 2, 7.5, 48,
           "Rapid African forest radiation with extensive ILS & reticulate hybridization (Kuderna 2023)!", "African Guenons")
    tb.add("vervet", "Chlorocebus sabaeus (Green Monkey / Vervet)", "guenons", "species", 2, 0.0, 95, "Savanna guenon", "Vervet Monkey")
    tb.add("mona", "Cercopithecus mona (Mona Monkey)", "guenons", "species", 2, 0.0, 92, "Rainforest guenon exchanging alleles across West African species", "Mona Monkey")
    tb.add("diana", "Cercopithecus diana (Diana Monkey)", "guenons", "species", 2, 0.0, 93, "West African forest guenon", "Diana Monkey")

    tb.add("macaca", "Macaca (Macaques)", "cercopithecinae", "genus", 2, 5.5, 54,
           "Asian macaques experienced widespread ancient hybridization — including the hybrid origin of the Stump-Tailed Macaque!", "Macaques")
    tb.add("m_mulatta", "Macaca mulatta (Rhesus Macaque)", "macaca", "species", 2, 0.0, 96, "Exchanged ~20–30% introgressed DNA with Crab-Eating Macaques!", "Rhesus Macaque")
    tb.add("m_fascicularis", "Macaca fascicularis (Crab-Eating Macaque)", "macaca", "species", 2, 0.0, 94, "Extensive mainland introgression from Rhesus Macaque", "Crab-Eating Macaque")
    tb.add("m_nemestrina", "Macaca nemestrina (Pig-Tailed Macaque)", "macaca", "species", 2, 0.0, 95, "Co-parent of the hybrid Stump-Tailed Macaque lineage", "Pig-Tailed Macaque")
    tb.add("m_arctoides", "Macaca arctoides (Stump-Tailed Macaque)", "macaca", "species", 2, 0.0, 84,
           "Classic primate hybrid species combining ~70% sinica-group and ~30% fascicularis/mulatta ancestry (Fan et al. 2018 / Kuderna 2023)!", "Stump-Tailed Macaque")

    tb.add("papio", "Papio (Baboons — Reticulated Hybrid Swarm)", "cercopithecinae", "genus", 2, 2.5, 44,
           "One of the clearest models for human archaic admixture: all 6 African baboon species have repeatedly interbred over the past 2 Myr (Rogers 2019; Sørensen 2023 Science)!", "Baboons")
    tb.add("p_anubis", "Papio anubis (Olive Baboon)", "papio", "species", 2, 0.0, 82, "Active hybrid zones with Yellow & Hamadryas baboons", "Olive Baboon")
    tb.add("p_cynocephalus", "Papio cynocephalus (Yellow Baboon)", "papio", "species", 2, 0.0, 82, "Receives heavy adaptive introgression from Olive Baboons in Amboseli!", "Yellow Baboon")
    tb.add("p_hamadryas", "Papio hamadryas (Hamadryas Baboon)", "papio", "species", 2, 0.0, 85, "Horn of Africa & Arabian baboon hybridizing with Olive Baboons", "Hamadryas Baboon")
    tb.add("p_kindae", "Papio kindae (Kinda Baboon)", "papio", "species", 2, 0.0, 78, "Small Zambian baboon carrying ancient northern+southern hybrid ancestry!", "Kinda Baboon")
    tb.add("p_ursinus", "Papio ursinus (Chacma Baboon)", "papio", "species", 2, 0.0, 86, "Southern African baboon", "Chacma Baboon")

    # Hominoidea (Gibbons, Great Apes & Archaic Hominins)
    tb.add("hominoidea", "Hominoidea (Apes & Humans)", "catarrhini", "superfamily", 3, 20.0, 98, "Tail-loss AluY-TBXT & HERV-H stem-cell ERVs", "Apes & Humans")
    tb.add("gibbons", "Hylobatidae (Gibbons — Rapid Karyotype Burst)", "hominoidea", "family", 3, 5.2, 42,
           "All 4 gibbon genera diverged so fast (~5 Ma) that ~58% of gene trees conflict alongside rapid chromosome rearrangements (Carbone 2014; Kuderna 2023)!", "Gibbons")
    tb.add("hylobates", "Hylobates lar (Lar Gibbon)", "gibbons", "species", 3, 0.0, 92, "44-chromosome gibbon", "Lar Gibbon")
    tb.add("nomascus", "Nomascus leucogenys (Crested Gibbon)", "gibbons", "species", 3, 0.0, 92, "52-chromosome gibbon", "Crested Gibbon")
    tb.add("symphalangus", "Symphalangus syndactylus (Siamang)", "gibbons", "species", 3, 0.0, 92, "50-chromosome siamang", "Siamang")

    tb.add("hominidae", "Hominidae (Great Apes)", "hominoidea", "family", 3, 15.5, 99, "Orangutans, Gorillas, Chimpanzees & Humans", "Great Apes")
    tb.add("orangutan", "Pongo abelii (Sumatran Orangutan)", "hominidae", "species", 3, 0.0, 99, "Asian Great Ape", "Sumatran Orangutan")
    tb.add("homininae", "Homininae (African Great Apes)", "hominidae", "subfamily", 4, 8.8, 70, "70% Human+Chimp / 15% Human+Gorilla / 15% Chimp+Gorilla ILS", "African Apes")
    tb.add("gorilla", "Gorilla gorilla (Western Gorilla)", "homininae", "species", 4, 0.0, 99, "15% of human loci match Gorilla closer than Chimp!", "Western Gorilla")
    tb.add("pan_homo", "Hominini (Chimps & Humans)", "homininae", "tribe", 4, 6.5, 95, "Human and Pan clades", "Hominini")
    tb.add("pan", "Pan (Chimpanzee & Bonobo)", "pan_homo", "genus", 4, 1.8, 96, "Post-split Bonobo → Chimpanzee introgression", "Chimps & Bonobos")
    tb.add("chimp", "Pan troglodytes (Chimpanzee)", "pan", "species", 4, 0.0, 98, "Received ~1% ancient Bonobo gene flow", "Chimpanzee")
    tb.add("bonobo", "Pan paniscus (Bonobo)", "pan", "species", 4, 0.0, 99, "Central African sister species to Chimpanzee", "Bonobo")
    tb.add("homo", "Homo (Humans & Archaic Relatives)", "pan_homo", "genus", 4, 2.4, 97, "Homo sapiens, Neanderthals & Denisovans", "Humans")
    tb.add("neanderthal", "Homo neanderthalensis", "homo", "species", 4, 0.04, 96, "Donated ~2% DNA to non-African Homo sapiens", "Neanderthal")
    tb.add("denisovan", "Homo denisova", "homo", "species", 4, 0.05, 95, "Donated ~4–5% DNA to Oceanians & EPAS1 altitude gene to Tibetans", "Denisovan")
    tb.add("human", "Homo sapiens", "homo", "species", 4, 0.0, 99, "Modern Human", "Modern Human")

    reticulations = [
        {"from": "p_anubis", "to": "p_cynocephalus", "kind": "introgression",
         "label": "Olive → Yellow Baboon Adaptive Introgression (Sørensen 2023 Science)", "percent": 18.0, "ageMa": 0.15,
         "summary": "In Amboseli & East Africa, Olive Baboons actively introgress into Yellow Baboons — a living parallel for Neanderthal–human admixture (Kuderna & Sørensen 2023 Science)!"},
        {"from": "p_anubis", "to": "p_hamadryas", "kind": "introgression",
         "label": "Olive ↔ Hamadryas Baboon Gene Flow", "percent": 8.0, "ageMa": 0.3,
         "summary": "Ongoing natural hybrid zone in Ethiopia's Awash National Park between Olive and Hamadryas baboons."},
        {"from": "p_ursinus", "to": "p_kindae", "kind": "hybrid",
         "label": "Northern × Southern Baboon → Kinda Baboon Ancestry", "percent": 22.0, "ageMa": 0.6,
         "summary": "Kinda Baboons carry a mosaic genome blending northern and southern African baboon clades (Rogers et al. 2019 Science Advances)."},
        {"from": "m_mulatta", "to": "m_fascicularis", "kind": "introgression",
         "label": "Rhesus → Crab-Eating Macaque Introgression (~25%)", "percent": 25.0, "ageMa": 0.4,
         "summary": "Mainland Southeast Asian Crab-Eating Macaques carry up to ~30% introgressed DNA from Rhesus Macaques!"},
        {"from": "m_nemestrina", "to": "m_arctoides", "kind": "hybrid",
         "label": "Hybrid Origin of Stump-Tailed Macaque (M. arctoides)", "percent": 32.0, "ageMa": 1.8,
         "summary": "Whole-genome phylogenomics shows the Stump-Tailed Macaque originated via ancient interspecies hybridization between ancestral macaque clades!"},
        {"from": "mona", "to": "diana", "kind": "introgression",
         "label": "West African Guenon Introgression (Kuderna 2023)", "percent": 6.0, "ageMa": 1.2,
         "summary": "African forest guenons (Cercopithecus) frequently hybridize in nature and share pervasive autosomal introgression."},
        {"from": "eulemur_f", "to": "eulemur_r", "kind": "introgression",
         "label": "Madagascar Eulemur Natural Hybrid Zone", "percent": 10.0, "ageMa": 0.2,
         "summary": "True lemurs (Eulemur) maintain active natural hybrid zones across Madagascar."},
        {"from": "bonobo", "to": "chimp", "kind": "introgression",
         "label": "Bonobo → Chimpanzee Ancient Gene Flow (~1%)", "percent": 1.0, "ageMa": 0.4,
         "summary": "Central & Eastern Chimpanzees carry ~1% introgressed Bonobo ancestry from ~400 ka (de Manuel et al. 2016 Science)."},
        {"from": "neanderthal", "to": "human", "kind": "introgression",
         "label": "Neanderthal Introgression (~2% DNA · ~55 ka)", "percent": 2.0, "ageMa": 0.055,
         "summary": "~2% of every non-African human genome comes from Neanderthals."},
        {"from": "denisovan", "to": "human", "kind": "introgression",
         "label": "Denisovan Introgression & Tibetan EPAS1 (~4–5%)", "percent": 4.5, "ageMa": 0.045,
         "summary": "Denisovan admixture gifted high-altitude EPAS1 to Tibetans and ~4–5% ancestry to Oceanians."},
    ]

    alt_topologies = [
        {
            "node": "platyrrhini", "primaryPct": 52,
            "summary": "New World Monkey rapid radiation (~21 Ma): ~48% of gene trees conflict over the branching order of Cebidae, Atelidae & Pitheciidae (Kuderna et al. 2023 Science).",
            "alternatives": [
                {"from": "capuchin", "to": "howler", "pct": 26, "label": "26% loci: Cebidae + Atelidae"},
                {"from": "howler", "to": "saki", "pct": 22, "label": "22% loci: Atelidae + Pitheciidae"},
            ],
        },
        {
            "node": "guenons", "primaryPct": 46,
            "summary": "Cercopithecini Guenon & Baboon/Macaque burst: >50% gene-tree conflict driven by rapid African woodland radiation plus rampant hybridization.",
            "alternatives": [
                {"from": "vervet", "to": "mona", "pct": 30, "label": "30% loci: Vervet + Mona Guenon"},
                {"from": "vervet", "to": "diana", "pct": 24, "label": "24% loci: Vervet + Diana Guenon"},
            ],
        },
        {
            "node": "gibbons", "primaryPct": 42,
            "summary": "Gibbon 4-genus rapid burst (~5 Ma): all four gibbon genera diverged almost simultaneously with extreme ILS (~58% discordant gene trees).",
            "alternatives": [
                {"from": "hylobates", "to": "nomascus", "pct": 31, "label": "31% loci: Hylobates + Nomascus"},
                {"from": "nomascus", "to": "symphalangus", "pct": 27, "label": "27% loci: Nomascus + Siamang"},
            ],
        },
        {
            "node": "homininae", "primaryPct": 70,
            "summary": "African Great Ape ILS: 70% Human+Chimp, 15% Human+Gorilla, 15% Chimp+Gorilla.",
            "alternatives": [
                {"from": "human", "to": "gorilla", "pct": 15, "label": "15% loci: Human + Gorilla"},
                {"from": "chimp", "to": "gorilla", "pct": 15, "label": "15% loci: Chimp + Gorilla"},
            ],
        },
    ]

    viral_integrations = [
        {"id": "ebln_primate", "name": "hsEBLN (Bornavirus Fossil)", "commonName": "Primate Bornavirus NIRV",
         "group": "Bornaviridae", "cladePath": ["Riboviria (RNA Viruses)", "Mononegavirales", "Bornaviridae"],
         "kind": "retrovirus", "target": "haplorrhini",
         "label": "Endogenous Bornavirus (hsEBLN · ~40 Ma)", "percent": None, "ageMa": 40.0,
         "summary": "Non-retroviral RNA virus fossil reverse-transcribed by LINE-1 into Haplorrhine primate DNA ~40 Ma (Horie et al. 2010 Nature)."},
        {"id": "herv_w", "name": "HERV-W (Syncytin-1)", "commonName": "Syncytin-1 ERV",
         "group": "Class I (Gamma-like)", "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class I (Gamma-like)"],
         "kind": "retrovirus", "target": "catarrhini",
         "label": "Syncytin-1 Placenta (HERV-W · ~28 Ma)", "percent": None, "ageMa": 28.0,
         "summary": "Class I retroviral envelope driving human & Old World primate placental syncytium formation."},
        {"id": "alu_tbxt", "name": "AluY-TBXT (Tail-Loss SINE)", "commonName": "Tail-Loss Alu",
         "group": "Non-LTR (LINE/SINE)", "cladePath": ["Revtraviricetes", "Non-LTR (LINE/SINE)"],
         "kind": "retroelement", "target": "hominoidea",
         "label": "AluY-TBXT Ape Tail Loss (~25 Ma)", "percent": None, "ageMa": 25.0,
         "summary": "Single Alu SINE insertion in TBXT intron eliminated the tail in all apes & humans (Xia et al. 2024 Nature)."},
        {"id": "herv_k", "name": "HERV-K (HML-2)", "commonName": "HERV-K Embryo ERV",
         "group": "Class II (Beta-like)", "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Class II (Beta-like)"],
         "kind": "retrovirus", "target": "human",
         "label": "HERV-K 8-Cell Embryo Shield (~2 Ma)", "percent": 8.0, "ageMa": 2.0,
         "summary": "Human Class II ERV acting as an antiviral shield in 8-cell embryos."},
        {"id": "siv", "name": "SIV (Simian Lentivirus)", "commonName": "SIV (Exogenous)",
         "group": "Lentivirus", "cladePath": ["Revtraviricetes", "Ortervirales", "Retroviridae", "Lentivirus"],
         "kind": "retrovirus", "target": None,
         "label": "SIV — African Primate Lentivirus", "percent": None, "ageMa": None,
         "summary": "Circulates naturally across >40 African monkey and ape species."},
        {"id": "spin_bushbaby", "name": "SPIN DNA Transposon (Bushbaby)", "commonName": "Space Invaders TE",
         "group": "Class II DNA Transposons", "cladePath": [], "kind": "dnaTransposon", "target": "galago",
         "label": "Space Invaders (SPIN) → Bushbaby (~30 Ma)", "percent": None, "ageMa": 30.0,
         "summary": "Horizontally transferred Class II DNA transposon shared between bushbabies, tenrecs & anoles!"},
    ]

    tb.write(
        os.path.join("web", "public", "data", "phylogenomics-primates.fractal.json"),
        reticulations, [], alt_topologies, viral_integrations,
    )


# =============================================================================
# 6. BALEEN WHALES & CETACEAN RETICULATION (ÁRNASON 2018 SCI ADV / MCGOWEN 2020)
# =============================================================================
def build_cetaceans_phylogenome():
    palette = [
        "#22c55e",  # 0: Hippopotamus Outgroup
        "#38bdf8",  # 1: Mysticeti (Baleen Whales — Blue, Fin, Humpback, Gray, Bowhead)
        "#a78bfa",  # 2: Odontoceti (Sperm, Beaked, Narwhal, Beluga)
        "#f472b6",  # 3: Delphinidae (Orca, Dolphins, Pilot Whales)
    ]
    tb = PhyloGenomicBuilder(
        "Baleen Whales & Cetacean Reticulation",
        "Árnason et al. (2018 Science Advances) & McGowen et al. (2020 Systematic Biology)",
        palette,
    )

    tb.add("root", "Whippomorpha (Hippos & Whales)", None, "clade", 0, 54.0, 99,
           "Whole-genome whale phylogenomics revealing rampant baleen-whale hybridization (Blue × Fin, Humpback × Gray), the Narluga (Narwhal × Beluga), and deep Mysticeti ILS!", "Whales & Hippos")
    tb.add("hippo", "Hippopotamus amphibius (Hippo)", "root", "species", 0, 0.0, 99, "Closest living land relative of whales and dolphins", "Hippopotamus")
    tb.add("cetacea", "Cetacea (Whales & Dolphins)", "root", "infraorder", 1, 36.0, 99, "Returned to the oceans ~50 Ma", "Cetaceans")

    # Mysticeti (Baleen Whales — Heavy ILS & Rorqual Introgression!)
    tb.add("mysticeti", "Mysticeti (Baleen Whales)", "cetacea", "parvorder", 1, 28.0, 42,
           "Árnason et al. (2018 Science Advances): Baleen whales radiated via a reticulated web of hybridization — Gray Whales nest INSIDE Rorquals with ~58% discordant gene trees!", "Baleen Whales")
    tb.add("balaenidae", "Balaenidae (Right & Bowhead Whales)", "mysticeti", "family", 1, 14.0, 97, "Long-lived Arctic/temperate filter feeders", "Right & Bowhead Whales")
    tb.add("bowhead", "Balaena mysticetus (Bowhead Whale)", "balaenidae", "species", 1, 0.0, 99, "Lives >200 years with enhanced DNA-repair genes", "Bowhead Whale")
    tb.add("right_whale", "Eubalaena glacialis (North Atlantic Right Whale)", "balaenidae", "species", 1, 0.0, 99, "Critically endangered right whale", "Right Whale")

    tb.add("balaenopteroidea", "Balaenopteroidea (Rorquals & Gray Whale)", "mysticeti", "superfamily", 1, 15.0, 44,
           "Massive Spanish moss: Blue, Fin, Humpback, Gray, Sei & Minke whales diverged with extensive inter-genus gene flow!", "Rorquals & Gray Whale")
    tb.add("minke", "Balaenoptera acutorostrata (Minke Whale)", "balaenopteroidea", "species", 1, 0.0, 94, "Smallest rorqual whale", "Common Minke Whale")
    tb.add("core_rorquals", "Core Rorqual–Gray Whale Web", "balaenopteroidea", "clade", 1, 10.5, 40,
           "Blue, Fin, Humpback & Gray Whales still produce fertile hybrids across ~10 Myr of divergence!", "Core Rorquals")
    tb.add("blue_sei", "Blue & Sei Whale Clade", "core_rorquals", "clade", 1, 7.5, 58, "Blue, Sei & Bryde's whales", "Blue–Sei Clade")
    tb.add("blue_whale", "Balaenoptera musculus (Blue Whale)", "blue_sei", "species", 1, 0.0, 96,
           "Largest animal ever to live — carries ~3.5% Fin Whale introgressed DNA from ongoing & ancient Blue × Fin hybrids (Jossey et al. 2024)!", "Blue Whale")
    tb.add("sei_whale", "Balaenoptera borealis (Sei Whale)", "blue_sei", "species", 1, 0.0, 94, "Fast pelagic rorqual", "Sei Whale")
    tb.add("bryde_whale", "Balaenoptera edeni (Bryde's Whale)", "blue_sei", "species", 1, 0.0, 93, "Warm-water rorqual sister to Sei Whale", "Bryde's Whale")
    tb.add("fin_hump_gray", "Fin, Humpback & Gray Whale Clade", "core_rorquals", "clade", 1, 8.2, 46,
           "Gray Whale (Eschrichtius) nests right beside Humpback & Fin whales with extensive ancient introgression!", "Fin–Humpback–Gray")
    tb.add("fin_whale", "Balaenoptera physalus (Fin Whale)", "fin_hump_gray", "species", 1, 0.0, 95,
           "Second-largest animal on Earth; hybridizes repeatedly with Blue Whales despite ~8.5 Myr divergence!", "Fin Whale")
    tb.add("humpback", "Megaptera novaeangliae (Humpback Whale)", "fin_hump_gray", "species", 1, 0.0, 95,
           "Shares ancient introgression with both Fin Whales and Gray Whales!", "Humpback Whale")
    tb.add("gray_whale", "Eschrichtius robustus (Gray Whale)", "fin_hump_gray", "species", 1, 0.0, 92,
           "Bottom-feeding baleen whale nested deep inside rorquals with mosaic introgressed ancestry (Árnason 2018)!", "Gray Whale")

    # Odontoceti (Toothed Whales & Dolphins)
    tb.add("odontoceti", "Odontoceti (Toothed Whales & Dolphins)", "cetacea", "parvorder", 2, 33.0, 96, "Echolocating whales, narwhals, belugas & dolphins", "Toothed Whales")
    tb.add("sperm_whale", "Physeter macrocephalus (Sperm Whale)", "odontoceti", "species", 2, 0.0, 99, "Deep-diving giant squid hunter", "Sperm Whale")
    tb.add("beaked_whale", "Ziphius cavirostris (Cuvier's Beaked Whale)", "odontoceti", "species", 2, 0.0, 98, "Deepest-diving mammal (>2,992 m!)", "Cuvier's Beaked Whale")
    tb.add("delphinoidea", "Delphinoidea (Monodontidae & Dolphins)", "odontoceti", "superfamily", 2, 19.0, 94, "Narwhals, Belugas, Porpoises & Oceanic Dolphins", "Dolphins & Arctic Whales")

    tb.add("monodontidae", "Monodontidae (Narwhal & Beluga)", "delphinoidea", "family", 2, 5.5, 98,
           "Arctic cousins that produced a confirmed wild 'Narluga' skull hybrid in Greenland (Skovrind et al. 2019 Sci Reports)!", "Narwhal & Beluga")
    tb.add("narwhal", "Monodon monoceros (Narwhal)", "monodontidae", "species", 2, 0.0, 99, "Unicorn tusk whale — mother of the confirmed Greenland Narluga hybrid!", "Narwhal")
    tb.add("beluga", "Delphinapterus leucas (Beluga Whale)", "monodontidae", "species", 2, 0.0, 99, "White Arctic whale — father of the confirmed Narluga hybrid!", "Beluga Whale")
    tb.add("porpoise", "Phocoena phocoena (Harbor Porpoise)", "delphinoidea", "species", 2, 0.0, 99, "Coastal porpoise", "Harbor Porpoise")

    tb.add("delphinidae", "Delphinidae (Oceanic Dolphins & Orca)", "delphinoidea", "family", 3, 11.0, 52,
           "Explosive oceanic dolphin radiation (~11 Ma) with rampant ILS & wild inter-genus hybrids ('Wholphins')!", "Oceanic Dolphins")
    tb.add("orca", "Orcinus orca (Killer Whale / Orca)", "delphinidae", "species", 3, 0.0, 96, "Apex marine predator with culturally diverging ecotypes", "Orca")
    tb.add("pilot_whale", "Globicephala melas (Long-Finned Pilot Whale)", "delphinidae", "species", 3, 0.0, 94, "Deep-diving Globicephalinae dolphin", "Pilot Whale")
    tb.add("false_killer", "Pseudorca crassidens (False Killer Whale)", "delphinidae", "species", 3, 0.0, 93, "Hybridizes with Bottlenose Dolphins ('Wholphin')!", "False Killer Whale")
    tb.add("bottlenose", "Tursiops truncatus (Common Bottlenose Dolphin)", "delphinidae", "species", 3, 0.0, 90,
           "Exchanges genes across Delphininae & produces viable 'Wholphin' hybrids with False Killer Whales!", "Bottlenose Dolphin")
    tb.add("spinner", "Stenella longirostris (Spinner Dolphin)", "delphinidae", "species", 3, 0.0, 91, "Pelagic leaping dolphin", "Spinner Dolphin")

    reticulations = [
        {"from": "fin_whale", "to": "blue_whale", "kind": "introgression",
         "label": "Blue × Fin Whale Introgression (~3.5% DNA · Árnason 2018)", "percent": 3.5, "ageMa": 0.5,
         "summary": "North Atlantic Blue Whales carry ~3.5% Fin Whale DNA from fertile Blue × Fin hybrids despite ~8.5 Myr of separation (Árnason et al. 2018 Sci Adv; Jossey et al. 2024)!"},
        {"from": "humpback", "to": "gray_whale", "kind": "introgression",
         "label": "Humpback × Gray Whale Ancient Introgression", "percent": 6.0, "ageMa": 5.0,
         "summary": "Whole-genome D-statistics revealed substantial ancient gene flow linking Gray Whales, Humpbacks & Fin Whales during the Miocene rorqual radiation (Árnason et al. 2018)!"},
        {"from": "fin_whale", "to": "humpback", "kind": "introgression",
         "label": "Fin ↔ Humpback Whale Rorqual Admixture", "percent": 4.0, "ageMa": 4.5,
         "summary": "Extensive ancestral introgression among core rorqual lineages."},
        {"from": "beluga", "to": "narwhal", "kind": "hybrid",
         "label": "Narwhal × Beluga ('Narluga' Hybrid · Skovrind 2019)", "percent": 50.0, "ageMa": 0.001,
         "summary": "Ancient DNA from a bizarre toothed whale skull found in West Greenland confirmed a first-generation wild Narwhal mother × Beluga father hybrid — a 'Narluga' (Skovrind et al. 2019 Scientific Reports)!"},
        {"from": "false_killer", "to": "bottlenose", "kind": "hybrid",
         "label": "False Killer × Bottlenose Dolphin ('Wholphin')", "percent": 4.0, "ageMa": 1.5,
         "summary": "Oceanic dolphins across distinct genera still hybridize and show widespread historical introgression (McGowen et al. 2020; Moura et al. 2020)."},
        {"from": "bottlenose", "to": "spinner", "kind": "introgression",
         "label": "Delphininae Inter-Genus Gene Flow (Tursiops ↔ Stenella)", "percent": 7.0, "ageMa": 2.0,
         "summary": "Pervasive gene flow among Bottlenose, Spotted & Spinner dolphins blurs traditional genus boundaries."},
    ]

    alt_topologies = [
        {
            "node": "mysticeti", "primaryPct": 42,
            "summary": "Árnason et al. (2018 Science Advances): Baleen whale genomes show ~58% discordant gene trees around Gray Whale, Humpback, Fin & Blue Whale!",
            "alternatives": [
                {"from": "blue_whale", "to": "fin_whale", "pct": 31, "label": "31% windows: Blue + Fin Whale sister (ILS + Introgression)"},
                {"from": "gray_whale", "to": "humpback", "pct": 27, "label": "27% windows: Gray Whale + Humpback sister"},
            ],
        },
        {
            "node": "delphinidae", "primaryPct": 52,
            "summary": "Oceanic Dolphin burst (~11 Ma, McGowen et al. 2020): Orca, Pilot Whales & Bottlenose/Spinner Dolphins split so fast that ~48% of gene trees conflict!",
            "alternatives": [
                {"from": "orca", "to": "pilot_whale", "pct": 26, "label": "26% loci: Orca + Globicephalinae"},
                {"from": "pilot_whale", "to": "bottlenose", "pct": 22, "label": "22% loci: Pilot Whale + Delphininae"},
            ],
        },
    ]

    tb.write(
        os.path.join("web", "public", "data", "phylogenomics-cetaceans.fractal.json"),
        reticulations, [], alt_topologies, [],
    )


# =============================================================================
# 7. AFRICAN GREAT LAKES CICHLIDS (RONCO 2021 NATURE / MEIER 2017 / MALINSKY 2018)
# =============================================================================
def build_cichlids_phylogenome():
    palette = [
        "#38bdf8",  # 0: Basal Riverine & Tilapiine Cichlids
        "#f59e0b",  # 1: Lake Tanganyika Tribes (~240 species in 10 Myr)
        "#4ade80",  # 2: Lake Malawi Flock (~800 species in 1 Myr)
        "#f472b6",  # 3: Lake Victoria Superflock (~500 species in 15 kyr!)
    ]
    tb = PhyloGenomicBuilder(
        "African Great Lakes Cichlids & Hybrid Swarms",
        "Ronco et al. (2021 Nature), Malinsky et al. (2018 Nature E&E) & Meier et al. (2017 Nat Commun)",
        palette,
    )

    tb.add("root", "Cichlidae (African Great Lakes Radiations)", None, "family", 0, 55.0, 98,
           "Over 1,500 cichlid fish species exploded across Lakes Tanganyika, Malawi & Victoria — supercharged by ancient hybrid swarms and massive ILS!", "African Cichlids")
    tb.add("nile_tilapia", "Oreochromis niloticus (Nile Tilapia)", "root", "species", 0, 0.0, 99,
           "Nile riverine lineage — co-ancestor of the ancient hybrid swarm that seeded Lake Victoria!", "Nile Tilapia")
    tb.add("congo_cichlid", "Thoracochromis brauschi (Congo River Cichlid)", "root", "species", 0, 0.0, 97,
           "Congo riverine lineage — second parent of the Lake Victoria hybrid swarm (Meier et al. 2017)!", "Congo River Cichlid")

    # East African Radiation (Lake Tanganyika — Ronco et al. 2021 Nature!)
    tb.add("tanganyika_rad", "Lake Tanganyika Radiation (~240 Species · 10 Ma)", "root", "clade", 1, 9.7, 38,
           "Ronco et al. (2021 Nature): 240 species across 12 ecologically extreme tribes erupted in <10 Myr out of ancestral hybridization — heavy Spanish Moss (gCF = 38%)!", "Lake Tanganyika Flock")
    tb.add("boulengerochromis", "Boulengerochromis microlepis (Emperor Cichlid)", "tanganyika_rad", "species", 1, 0.0, 96, "World's largest cichlid (up to 80 cm)", "Emperor Cichlid")
    tb.add("lamprologini", "Neolamprologus brichardi (Princess of Burundi)", "tanganyika_rad", "species", 1, 0.0, 86, "Cooperatively breeding shell- & rock-dwelling Lamprologini tribe", "Princess Cichlid")
    tb.add("perissodini", "Perissodus microlepis (Scale-Eating Cichlid)", "tanganyika_rad", "species", 1, 0.0, 88, "Left- & right-handed asymmetric jaws specialized for eating scales off living fish!", "Scale-Eater Cichlid")
    tb.add("cyphotilapiini", "Cyphotilapia frontosa (Frontosa)", "tanganyika_rad", "species", 1, 0.0, 90, "Deep-water ambush predator tribe", "Frontosa Cichlid")
    tb.add("ectodini", "Ophthalmotilapia ventralis (Featherfin)", "tanganyika_rad", "species", 1, 0.0, 84, "Sand-crater bower-building Ectodini tribe", "Featherfin Cichlid")
    tb.add("tropheini", "Tropheus moorii (Algae-Grazing Tropheini)", "tanganyika_rad", "species", 1, 0.0, 74,
           "Sister tribe to Modern Haplochromines — carries extensive Tanganyika inter-tribal introgression!", "Moorii Tropheus")

    # Modern Haplochromines (Lake Malawi + Lake Victoria!)
    tb.add("haplochromini", "Modern Haplochromini (Malawi + Victoria)", "tanganyika_rad", "tribe", 2, 3.2, 48,
           "Gave rise to >1,300 species across Lakes Malawi and Victoria in a geological blink!", "Modern Haplochromines")
    tb.add("a_calliptera", "Astatotilapia calliptera (Riverine Founder)", "haplochromini", "species", 2, 0.0, 86,
           "Riverine generalist species still exchanging genes with the 800-species Lake Malawi flock (Malinsky et al. 2018 Nature E&E)!", "Eastern Happy Cichlid")

    # Lake Malawi (~800 species in ~1 Myr!)
    tb.add("malawi_flock", "Lake Malawi Flock (~800 Species · ~0.8 Ma)", "haplochromini", "clade", 2, 0.85, 32,
           "Malinsky et al. (2018 Nature E&E): ~800 species separated by less DNA difference than two human populations — massive ILS (gCF = 32%) & ongoing hybridization!", "Lake Malawi Flock")
    tb.add("mbuna_zebra", "Maylandia zebra (Zebra Mbuna)", "malawi_flock", "species", 2, 0.0, 72, "Rock-dwelling algae grazer (Mbuna)", "Zebra Mbuna")
    tb.add("rhamphochromis", "Rhamphochromis esox (Pelagic Predator)", "malawi_flock", "species", 2, 0.0, 78, "Open-water barracuda-like predator", "Malawi Tigerfish Cichlid")
    tb.add("diplotaxodon", "Diplotaxodon limnothrissa (Deep-Water)", "malawi_flock", "species", 2, 0.0, 76, "Deep-lake twilight hunter", "Deep-Water Malawi Cichlid")
    tb.add("aulonocara", "Aulonocara stuartgranti (Peacock Cichlid)", "malawi_flock", "species", 2, 0.0, 74, "Sonar-pored sand-sifting Peacock cichlid", "Peacock Cichlid")

    # Lake Victoria (~500 species in <15,000 years!)
    tb.add("victoria_flock", "Lake Victoria Superflock (~500 Species · 15 ka!)", "haplochromini", "clade", 3, 0.015, 28,
           "Meier et al. (2017 Nat Commun): Lake Victoria dried out ~15,000 yrs ago — an ancient hybrid swarm fueled the fastest vertebrate adaptive radiation on Earth (500 species in 15 kyr, gCF = 28%)!", "Lake Victoria Superflock")
    tb.add("p_nyererei", "Pundamilia nyererei (Red Deep-Water)", "victoria_flock", "species", 3, 0.0, 68, "Deep-water red-shifted vision opsin specialist", "Nyerere's Cichlid")
    tb.add("p_pundamilia", "Pundamilia pundamilia (Blue Shallow-Water)", "victoria_flock", "species", 3, 0.0, 68, "Shallow-water blue-shifted sibling species hybridizing in murky water!", "Blue Pundamilia")
    tb.add("h_chilotes", "Haplochromis chilotes (Thick-Lipped Insectivore)", "victoria_flock", "species", 3, 0.0, 70, "Hypertrophied lips for sucking insects from rock crevices", "Thick-Lipped Victoria Cichlid")
    tb.add("h_sauvagei", "Haplochromis sauvagei (Snail Crusher)", "victoria_flock", "species", 3, 0.0, 70, "Heavy pharyngeal jaws adapted for crushing snails", "Snail-Crusher Cichlid")

    reticulations = [
        {"from": "congo_cichlid", "to": "victoria_flock", "kind": "hybrid",
         "label": "Congo × Upper Nile Hybrid Swarm → 500 Lake Victoria Cichlids (Meier 2017)", "percent": 24.0, "ageMa": 0.15,
         "summary": "Ancient hybridization between distant Congo and Upper Nile riverine lineages injected massive standing genetic variation — fueling 500 Lake Victoria species in <15,000 years (Meier et al. 2017 Nature Communications)!"},
        {"from": "nile_tilapia", "to": "tanganyika_rad", "kind": "hybrid",
         "label": "Ancestral Tanganyika Hybridization Pulse (Ronco 2021 Nature)", "percent": 14.0, "ageMa": 9.5,
         "summary": "Whole genomes of 240 Lake Tanganyika species revealed early inter-lineage hybridization at the very base of the Tanganyika explosive radiation (Ronco et al. 2021 Nature)!"},
        {"from": "lamprologini", "to": "ectodini", "kind": "introgression",
         "label": "Tanganyika Inter-Tribal Introgression (Ronco 2021)", "percent": 5.0, "ageMa": 6.0,
         "summary": "Ancient cross-tribe gene flow shared key jaw and sensory alleles across Lake Tanganyika cichlid tribes."},
        {"from": "a_calliptera", "to": "mbuna_zebra", "kind": "introgression",
         "label": "Riverine → Lake Malawi Mbuna Gene Flow (Malinsky 2018)", "percent": 11.0, "ageMa": 0.3,
         "summary": "Riverine Astatotilapia calliptera repeatedly injected fresh variation into the 800-species Lake Malawi flock (Malinsky et al. 2018 Nature Ecology & Evolution)!"},
        {"from": "rhamphochromis", "to": "aulonocara", "kind": "introgression",
         "label": "Malawi Predator ↔ Sand-Dweller Hybridization", "percent": 8.0, "ageMa": 0.4,
         "summary": "Deep-water predators and shallow sand-sifting cichlids exchanged vision and jaw alleles inside Lake Malawi."},
        {"from": "p_nyererei", "to": "p_pundamilia", "kind": "introgression",
         "label": "Vision-Gene (LWS Opsin) Swap in Lake Victoria", "percent": 12.0, "ageMa": 0.005,
         "summary": "Shallow blue and deep red Pundamilia species rapidly swap color-vision opsin alleles — and collapse into hybrid swarms whenever water turbidity rises!"},
    ]

    wgd_events = [
        {"node": "root", "label": "3R Teleost Fish WGD Ancestor (~320 Ma)", "ageMa": 320.0,
         "summary": "All African Great Lakes cichlids inherit the duplicated gene toolkit of the 3R Teleost Whole-Genome Duplication, providing extra opsin & jaw-development paralogs for explosive speciation!"},
    ]

    alt_topologies = [
        {
            "node": "tanganyika_rad", "primaryPct": 38,
            "summary": "Ronco et al. (2021 Nature): Lake Tanganyika's 12 tribes erupted so rapidly ~9.7 Ma that ~62% of gene trees conflict across the base of the radiation!",
            "alternatives": [
                {"from": "lamprologini", "to": "tropheini", "pct": 33, "label": "33% loci: Lamprologini + Tropheini"},
                {"from": "ectodini", "to": "perissodini", "pct": 29, "label": "29% loci: Ectodini + Scale-Eaters"},
            ],
        },
        {
            "node": "malawi_flock", "primaryPct": 32,
            "summary": "Lake Malawi ~800-species radiation (~0.8 Ma, Malinsky et al. 2018): 68% of genomic windows sort discordantly via extreme ILS!",
            "alternatives": [
                {"from": "mbuna_zebra", "to": "aulonocara", "pct": 36, "label": "36% loci: Mbuna + Peacock Cichlids"},
                {"from": "rhamphochromis", "to": "diplotaxodon", "pct": 32, "label": "32% loci: Pelagic + Deep-Water Predators"},
            ],
        },
    ]

    tb.write(
        os.path.join("web", "public", "data", "phylogenomics-cichlids.fractal.json"),
        reticulations, wgd_events, alt_topologies, [],
    )


def enrich_dog_breeds_and_languages():
    """Add real peer-reviewed admixture/contact reticulation vines onto Dog Breeds & Languages Zipping."""
    # 1. Modern Dog Breeds (Parker et al. 2017 Cell Reports inter-clade haplotype sharing)
    dog_path = os.path.join("web", "public", "data", "dog-breeds.fractal.json")
    with open(dog_path, "r") as f:
        dog = json.load(f)
    dog_id = {nm: i for i, nm in enumerate(dog["names"]) if nm}
    dog["isPhylogenomic"] = True
    dog["reticulations"] = [
        {"from": dog_id["Pug"], "to": dog_id["Brussels Griffon"], "kind": "hybrid",
         "label": "Pug → Brussels Griffon Toy Admixture (Parker 2017)", "percent": 18.0, "ageMa": None,
         "summary": "Parker et al. (2017 Cell Reports) identified strong haplotype sharing from Asian Toy Pugs into European Brussels Griffons & Affenpinschers during 19th-century toy-breed creation."},
        {"from": dog_id["Pug"], "to": dog_id["French Bulldog"], "kind": "hybrid",
         "label": "Pug → French Bulldog Brachycephalic Cross", "percent": 12.0, "ageMa": None,
         "summary": "Asian Toy Pug ancestry contributed to miniature French Bulldogs alongside English Bulldog stock (Parker et al. 2017)."},
        {"from": dog_id["Jack Russell Terrier"], "to": dog_id["Bull Terrier"], "kind": "hybrid",
         "label": "English Bulldog × Terrier → Bull Terrier (1835)", "percent": 35.0, "ageMa": None,
         "summary": "Classic 19th-century 'Bull-and-Terrier' hybridization crossing European Mastiff/Bulldog lineages with British Terriers (Parker et al. 2017 Cell Reports)."},
        {"from": dog_id["Saluki"], "to": dog_id["Borzoi"], "kind": "introgression",
         "label": "Saluki → Russian Borzoi Sighthound Gene Flow", "percent": 15.0, "ageMa": None,
         "summary": "Middle Eastern sighthounds (Saluki clade) were historically crossed into Russian Borzoi & UK sighthounds for speed and endurance."},
        {"from": dog_id["Greyhound"], "to": dog_id["Rhodesian Ridgeback"], "kind": "introgression",
         "label": "Sighthound → Rhodesian Ridgeback Admixture", "percent": 10.0, "ageMa": None,
         "summary": "Parker et al. (2017) detected clear UK sighthound & European mastiff haplotype sharing blended with African hunting-dog roots in Rhodesian Ridgebacks."},
        {"from": dog_id["Newfoundland"], "to": dog_id["Leonberger"], "kind": "hybrid",
         "label": "Newfoundland × Saint Bernard/Pyrenees → Leonberger (1846)", "percent": 30.0, "ageMa": None,
         "summary": "Documented 1846 German breed creation crossing Newfoundland, Saint Bernard, and Great Pyrenees mountain lineages!"},
        {"from": dog_id["Dalmatian"], "to": dog_id["Australian Cattle Dog"], "kind": "hybrid",
         "label": "Dalmatian × Collie/Dingo → Australian Cattle Dog", "percent": 14.0, "ageMa": None,
         "summary": "19th-century Australian ranchers crossed British Collies with Dalmatians and wild Dingoes to create the heat-hardy speckled Australian Cattle Dog!"},
        {"from": dog_id["Standard Poodle"], "to": dog_id["Irish Water Spaniel"], "kind": "introgression",
         "label": "Poodle ↔ Water Spaniel Retriever Admixture", "percent": 16.0, "ageMa": None,
         "summary": "Curly water-retrieving breeds share extensive cross-clade haplotype blocks between the Poodle/Barbet clade and Retriever/Spaniel clades (Parker et al. 2017)."},
    ]
    with open(dog_path, "w") as f:
        json.dump(dog, f, separators=(",", ":"))
    print(f"Enriched {dog_path} with {len(dog['reticulations'])} Parker et al. (2017) admixture vines")

    # 2. Human Languages Zipping Tree (Benedetto et al. 2002 — historical loanword & contact bridges!)
    lang_path = os.path.join("web", "public", "data", "languages-zipping.fractal.json")
    with open(lang_path, "r") as f:
        lang = json.load(f)
    lang_id = {nm: i for i, nm in enumerate(lang["names"]) if nm}
    lang["isPhylogenomic"] = True
    lang["reticulations"] = [
        {"from": lang_id["French"], "to": lang_id["English"], "kind": "hgt",
         "label": "Norman French → English (~29% Vocabulary · 1066 CE)", "percent": 29.0, "ageMa": None,
         "summary": "After the 1066 Norman Conquest, Old French poured ~10,000+ legal, culinary, and literary loanwords into Germanic English — pulling English right next to Romance in compression-based language trees!"},
        {"from": lang_id["Danish"], "to": lang_id["English"], "kind": "introgression",
         "label": "Old Norse → English (Danelaw Contact · 9th–11th c.)", "percent": 6.0, "ageMa": None,
         "summary": "Viking settlement in northern England (the Danelaw) transferred even core grammar pronouns (they, them, their) and everyday nouns (sky, window, knife, leg) from North Germanic into English!"},
        {"from": lang_id["Latin"], "to": lang_id["Welsh"], "kind": "hgt",
         "label": "Roman & Church Latin → Celtic (Welsh & Irish)", "percent": 12.0, "ageMa": None,
         "summary": "Four centuries of Roman Britain and medieval ecclesiastical Latin infused hundreds of core nouns (window, book, wall, bridge) into Brythonic & Goidelic Celtic."},
        {"from": lang_id["French"], "to": lang_id["Breton"], "kind": "introgression",
         "label": "French → Breton Intensive Bilingual Contact", "percent": 20.0, "ageMa": None,
         "summary": "Over a millennium of intense French–Breton bilingualism in Brittany heavily reshaped Breton vocabulary and phonology."},
        {"from": lang_id["Croatian"], "to": lang_id["Romanian"], "kind": "hgt",
         "label": "South Slavic → Romanian Superstratum (~15% Lexicon)", "percent": 15.0, "ageMa": None,
         "summary": "Eastern Romance Romanian absorbed extensive South Slavic vocabulary (e.g., da 'yes', prieten 'friend') and Balkan Sprachbund grammar features."},
        {"from": lang_id["Italian"], "to": lang_id["Maltese"], "kind": "hybrid",
         "label": "Sicilian/Italian → Maltese (~50% Romance Lexicon!)", "percent": 50.0, "ageMa": None,
         "summary": "Maltese descends from Siculo-Arabic (Semitic grammar) yet ~50% of its modern dictionary comes from Sicilian & Italian — a dramatic linguistic hybrid!"},
        {"from": lang_id["Spanish"], "to": lang_id["Tagalog"], "kind": "hgt",
         "label": "Spanish → Tagalog Loanwords (~20% Everyday Lexicon)", "percent": 20.0, "ageMa": None,
         "summary": "Over 330 years of Spanish contact infused ~4,000+ Spanish words (mesa, silya, kumusta, oras) into Austronesian Tagalog/Filipino!"},
        {"from": lang_id["Spanish"], "to": lang_id["Guaraní"], "kind": "introgression",
         "label": "Spanish ↔ Guaraní Bilingual Contact (Jopara)", "percent": 15.0, "ageMa": None,
         "summary": "Paraguayan bilingualism created deep two-way borrowing between Spanish and Indigenous Guaraní."},
        {"from": lang_id["Swedish"], "to": lang_id["Finnish"], "kind": "hgt",
         "label": "North Germanic / Swedish → Finnish Contact", "percent": 8.0, "ageMa": None,
         "summary": "Centuries of Finnic–Germanic contact donated hundreds of ancient Germanic and Swedish loanwords into Uralic Finnish and Estonian."},
        {"from": lang_id["Dutch"], "to": lang_id["Indonesian"], "kind": "hgt",
         "label": "Dutch → Indonesian Historical Loanwords", "percent": 5.0, "ageMa": None,
         "summary": "Historical contact introduced thousands of Dutch technical, administrative, and everyday terms (kantor, gratis, apotek) into Austronesian Indonesian."},
    ]
    with open(lang_path, "w") as f:
        json.dump(lang, f, separators=(",", ":"))
    print(f"Enriched {lang_path} with {len(lang['reticulations'])} historical language-contact vines")


if __name__ == "__main__":
    build_hgt_network()
    build_dark_virome()
    build_anopheles_phylogenome()
    build_plants_phylogenome()
    build_primates_233_phylogenome()
    build_cetaceans_phylogenome()
    build_cichlids_phylogenome()
    enrich_dog_breeds_and_languages()
