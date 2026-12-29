#!/usr/bin/env python3
"""
Builds `web/public/data/virosphere.fractal.json`:
A standalone, deeply fleshed-out **4-Tree Polyphyletic Virosphere Grove** (`isForest: true`,
`isPhylogenomic: true`, `unitLabel: "viruses"`) following ICTV megataxonomy (Koonin et al. 2020):

  Tree 1: Riboviria (True RNA Viruses — Orthornavirae; ~47 viruses)
  Tree 2: Revtraviricetes (Retroviruses, ERVs & Reverse-Transcribing Viruses; ~33 viruses)
  Tree 3: Varidnaviria (Giant Viruses, Poxviruses, Adenoviruses & Virophages; ~25 viruses)
  Tree 4: Naldaviricetes (Domesticated Wasp Polydnaviruses, Baculoviruses & Arthropod Giant DNA Viruses; ~14 viruses)

Includes whole-genome gCF (3D Spanish Moss on recombination/reassortment hotspots),
9 real viral reticulation vines (Influenza triple-reassortment, SARS-CoV-2 Spike recombination,
Sputnik/Mavirus virophages, SIV->HIV zoonoses, Polinton-Virophage link, etc.), and
3 3D Ghost gene-tree cloudograms!
"""

import json
import os


class VirosphereBuilder:
    def __init__(self):
        self.palette = [
            "#38bdf8",  # 0: Riboviria (Negative-sense RNA — Filo, Borna, Flu, Paramyxo)
            "#4ade80",  # 1: Riboviria (Positive-sense & dsRNA — Corona, Flavi, Picorna, TMV, Rota)
            "#f472b6",  # 2: Revtraviricetes (Retroviruses, ERVs, Metaviridae, HBV)
            "#fbbf24",  # 3: Varidnaviria (Giant Viruses, Pox, Adenoviruses & Virophages)
            "#a78bfa",  # 4: Naldaviricetes (Wasp Polydnaviruses, Baculoviruses & Arthropod DNA)
            "#2dd4bf",  # 5: Phages & Archaeal Relatives
        ]
        self.names = []
        self.ranks = []
        self.parents = []
        self.colors = []
        self.confidences = []
        self.glosses = []
        self.id_by_key = {}

    def add(self, key, name, parent_key, rank, color_idx, gcf, gloss=""):
        idx = len(self.names)
        self.id_by_key[key] = idx
        self.names.append(name)
        self.ranks.append(rank)
        self.parents.append(-1 if parent_key is None else self.id_by_key[parent_key])
        self.colors.append(color_idx)
        self.confidences.append(int(gcf))
        self.glosses.append(gloss)
        return idx

    def write(self, out_path, reticulations, alt_topologies):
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

        retic_out = [
            {
                "from": self.id_by_key[r["from"]],
                "to": self.id_by_key[r["to"]],
                "kind": r["kind"],
                "label": r["label"],
                "percent": r.get("percent"),
                "ageMa": None,
                "summary": r["summary"],
            }
            for r in reticulations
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
            "title": "The Virosphere — 4 Independent Viral Realms",
            "source": "ICTV Master Species List & Global Virus Megataxonomy (Koonin et al. 2020 MMBR; Wolf et al. 2018)",
            "unitLabel": "viruses",
            "distanceUnit": "none",
            "hasRealDates": False,
            "isForest": True,
            "isPhylogenomic": True,
            "speciesCount": leaf_counts[0],
            "nodeCount": n,
            "palette": self.palette,
            "names": self.names,
            "ranks": self.ranks,
            "parents": self.parents,
            "leafCounts": leaf_counts,
            "colors": self.colors,
            "confidences": self.confidences,
            "glosses": self.glosses,
            "reticulations": retic_out,
            "viralIntegrations": [],
            "wgdEvents": [],
            "altTopologies": alt_out,
        }
        with open(out_path, "w") as f:
            json.dump(data, f, separators=(",", ":"))
        kb = os.path.getsize(out_path) / 1024.0
        roots = [(self.names[i], leaf_counts[i]) for i, p in enumerate(self.parents) if p == 0]
        print(
            f"Built {out_path}: {n} nodes, {leaf_counts[0]} viruses across {len(roots)} independent trees "
            f"{roots}, maxDepth={max(depths)}, {len(retic_out)} viral reticulation vines, "
            f"{len(alt_out)} ghost cloudograms ({kb:.1f} KB)"
        )


def main():
    tb = VirosphereBuilder()

    # Virtual Forest Root (NOT drawn as a trunk — viruses are polyphyletic!)
    tb.add(
        "root",
        "The Virosphere (4 Independent Realms)",
        None,
        "grove",
        2,
        99,
        "Polyphyletic Virosphere: unlike cellular life, viruses originated multiple independent times — standing here as 4 physically separate evolutionary trees!",
    )

    # =========================================================================
    # TREE 1: RIBOVIRIA — TRUE RNA VIRUSES (KINGDOM ORTHORNAVIRAE · RdRp)
    # =========================================================================
    tb.add(
        "riboviria",
        "Riboviria (True RNA Viruses)",
        "root",
        "realm",
        0,
        96,
        "Realm Riboviria (Kingdom Orthornavirae): united by homologous RNA-dependent RNA Polymerase (RdRp). Includes Ebola, Influenza, Coronaviruses, Measles, Polio, Dengue, Rotavirus & TMV!",
    )

    # 1A. Negarnaviricota (Negative-sense RNA viruses)
    tb.add("negarna", "Negarnaviricota (Negative-Sense RNA)", "riboviria", "phylum", 0, 94,
           "Negative-strand ssRNA viruses: Filoviruses, Bornaviruses, Rabies, Measles, Influenza & Bunyaviruses")

    tb.add("mononega", "Mononegavirales (Unsegmented −ssRNA)", "negarna", "order", 0, 96,
           "Non-segmented negative-strand RNA viruses — two families left permanent DNA fossils (NIRVs) inside mammalian chromosomes!")
    tb.add("filoviridae", "Filoviridae (Ebola & Marburg)", "mononega", "family", 0, 97,
           "Filamentous hemorrhagic fever viruses; ancient relatives integrated into bat & rodent DNA ~30 Ma (Taylor et al. 2010)!")
    tb.add("ebola_zaire", "Zaire Ebolavirus", "filoviridae", "species", 0, 99, "19 kb −ssRNA filovirus; natural reservoir linked to African fruit bats")
    tb.add("ebola_sudan", "Sudan Ebolavirus", "filoviridae", "species", 0, 99, "Distinct African ebolavirus species")
    tb.add("marburg", "Marburg Marburgvirus", "filoviridae", "species", 0, 99, "First filovirus identified (1967); carried by Egyptian fruit bats (Rousettus)")
    tb.add("filo_nirv", "Bat Endogenous Filovirus (VP35 NIRV)", "filoviridae", "species", 0, 95,
           "~30 Ma non-retroviral filovirus gene fossil reverse-transcribed into Myotis & Eptesicus bat chromosomes!")

    tb.add("bornaviridae", "Bornaviridae (Nuclear RNA Viruses)", "mononega", "family", 0, 97,
           "Unusual −ssRNA viruses replicating inside the host cell nucleus — repeatedly copied by host LINE-1 into primate & squirrel DNA!")
    tb.add("bdv1", "Borna Disease Virus 1 (BoDV-1)", "bornaviridae", "species", 0, 99, "Neurotropic nuclear-replicating RNA virus")
    tb.add("ebln_human", "Primate hsEBLN-1..4 (~40 Ma Fossil)", "bornaviridae", "species", 0, 96,
           "Bornavirus nucleoprotein fossils captured in Haplorrhine primates ~40 Ma (Horie et al. 2010 Nature) — still transcribed in humans!")
    tb.add("ebln_squirrel", "Squirrel itEBLN (Antiviral Shield)", "bornaviridae", "species", 0, 96,
           "Co-opted endogenous Bornavirus protein in 13-lined ground squirrels that actively blocks modern BoDV-1 infection (Fujino 2014)!")

    tb.add("rhabdoviridae", "Rhabdoviridae (Bullet-Shaped)", "mononega", "family", 0, 98, "Bullet-shaped −ssRNA viruses")
    tb.add("rabies", "Rabies Lyssavirus (RABV)", "rhabdoviridae", "species", 0, 99, "Neurotropic mammal virus; basis of Louis Pasteur's 1885 vaccine")
    tb.add("vsv", "Vesicular Stomatitis Virus (VSV)", "rhabdoviridae", "species", 0, 99, "Workhorse model virus & pseudotyping vector (used in Ebola rVSV-ZEBOV vaccine)")

    tb.add("paramyxo_pneumo", "Paramyxoviridae & Pneumoviridae", "mononega", "clade", 0, 95, "Respiratory & systemic −ssRNA viruses")
    tb.add("measles", "Measles Morbillivirus (MeV)", "paramyxo_pneumo", "species", 0, 99, "One of the most contagious known viruses (R0 ~12–18); diverged from cattle Rinderpest")
    tb.add("mumps", "Mumps Orthorubulavirus", "paramyxo_pneumo", "species", 0, 99, "Salivary-gland paramyxovirus")
    tb.add("nipah", "Nipah Henipavirus (NiV)", "paramyxo_pneumo", "species", 0, 99, "High-fatality bat-borne paramyxovirus (Pteropus flying foxes)")
    tb.add("hendra", "Hendra Henipavirus (HeV)", "paramyxo_pneumo", "species", 0, 99, "Australian flying-fox paramyxovirus crossing to horses & humans")
    tb.add("hrsv", "Human Respiratory Syncytial Virus (RSV)", "paramyxo_pneumo", "species", 0, 99, "Pneumoviridae — causes giant fused syncytia in lung cells")

    # Segmented −ssRNA: Orthomyxoviridae (Influenza — heavy reassortment Spanish Moss!)
    tb.add("orthomyxoviridae", "Orthomyxoviridae (Influenza · Reassortment!)", "negarna", "family", 0, 34,
           "EXTREME GENOMIC MOSAIC (gCF = 34%): 8 separate RNA segments constantly shuffle across birds, pigs & humans via antigenic shift reassortment!")
    tb.add("flu_1918", "Influenza A (1918 H1N1)", "orthomyxoviridae", "species", 0, 82, "1918 pandemic lineage reconstructed from Alaskan permafrost RNA")
    tb.add("flu_2009", "Influenza A (2009 Swine H1N1)", "orthomyxoviridae", "species", 0, 52,
           "Triple-reassortant combining North American avian/human/swine segments + Eurasian swine NA & M segments (Smith et al. 2009 Nature)!")
    tb.add("flu_h5n1", "Influenza A (H5N1 Avian)", "orthomyxoviridae", "species", 0, 86, "Highly pathogenic avian influenza circulating globally in wild birds & mammals")
    tb.add("flu_h3n2", "Influenza A (H3N2 Seasonal)", "orthomyxoviridae", "species", 0, 78, "Emerged in 1968 via avian–human reassortment; major seasonal flu donor")
    tb.add("flu_b", "Influenza B Virus", "orthomyxoviridae", "species", 0, 98, "Primarily human-adapted 8-segment influenza")
    tb.add("flu_c", "Influenza C Virus", "orthomyxoviridae", "species", 0, 98, "7-segment mild respiratory influenza")

    # Bunyavirales (Segmented −ssRNA)
    tb.add("bunyavirales", "Bunyavirales (Segmented Arboviruses)", "negarna", "order", 0, 88, "Tri-segmented & bi-segmented hemorrhagic viruses")
    tb.add("hantavirus", "Sin Nombre Orthohantavirus", "bunyavirales", "species", 0, 98, "Rodent-borne pulmonary hantavirus")
    tb.add("lassa", "Lassa Mammarenavirus", "bunyavirales", "species", 0, 98, "West African ambisense RNA arenavirus (Mastomys rodent host)")
    tb.add("cchf", "Crimean-Congo Hemorrhagic Fever Virus", "bunyavirales", "species", 0, 98, "Tick-borne nairovirus across Africa, Asia & Europe")
    tb.add("rvfv", "Rift Valley Fever Phlebovirus", "bunyavirales", "species", 0, 98, "Mosquito-borne livestock & human bunyavirus")

    # 1B. Pisuviricota (+ssRNA: Coronaviruses, Picornaviruses & Caliciviruses)
    tb.add("pisuviricota", "Pisuviricota (+ssRNA · Corona & Picorna)", "riboviria", "phylum", 1, 92,
           "Positive-sense RNA viruses whose genomes act directly as mRNA inside host cells")
    tb.add("coronaviridae", "Coronaviridae (Coronaviruses · Mosaic!)", "pisuviricota", "family", 1, 42,
           "Largest RNA virus genomes (~30 kb) with proofreading exonuclease & pervasive Sarbecovirus recombination (gCF = 42%, Boni et al. 2020)!")
    tb.add("sars_cov_2", "SARS-CoV-2 (COVID-19)", "coronaviridae", "species", 1, 68,
           "29.9 kb Betacoronavirus (Sarbecovirus) carrying a recombinant ACE2 receptor-binding motif shaped by horseshoe-bat coronavirus mosaicism!")
    tb.add("ratg13", "Bat Coronavirus RaTG13", "coronaviridae", "species", 1, 84, "Rhinolophus affinis horseshoe-bat sarbecovirus (~96.2% whole-genome identity to SARS-CoV-2)")
    tb.add("pangolin_cov", "Pangolin Sarbecovirus (GD/1)", "coronaviridae", "species", 1, 74,
           "Carries a nearly identical ACE2 receptor-binding domain motif to SARS-CoV-2 via ancestral sarbecovirus recombination!")
    tb.add("sars_cov_1", "SARS-CoV-1 (2003)", "coronaviridae", "species", 1, 95, "2002–2003 Severe Acute Respiratory Syndrome coronavirus")
    tb.add("mers_cov", "MERS-CoV (Camel Coronavirus)", "coronaviridae", "species", 1, 98, "Dromedary-camel-transmitted Merbecovirus")
    tb.add("hcov_oc43", "HCoV-OC43 (Common Cold CoV)", "coronaviridae", "species", 1, 98, "Endemic human seasonal Embecovirus (~1890s bovine spillover)")

    tb.add("picornaviridae", "Picornaviridae (Tiny Capsid +ssRNA)", "pisuviricota", "family", 1, 96, "Small non-enveloped +ssRNA viruses")
    tb.add("polio", "Poliovirus (Enterovirus C)", "picornaviridae", "species", 1, 99, "7.5 kb +ssRNA enterovirus nearly eradicated worldwide")
    tb.add("rhinovirus", "Human Rhinovirus A (Common Cold)", "picornaviridae", "species", 1, 99, "Primary cause of the human common cold (>160 serotypes)")
    tb.add("hav", "Hepatitis A Virus (HAV)", "picornaviridae", "species", 1, 99, "Water/food-borne hepatovirus")
    tb.add("fmdv", "Foot-and-Mouth Disease Virus (FMDV)", "picornaviridae", "species", 1, 99, "First animal virus ever discovered (Loeffler & Frosch, 1898!)")
    tb.add("norovirus", "Norovirus (Caliciviridae)", "pisuviricota", "species", 1, 98, "Leading global cause of viral gastroenteritis")

    # 1C. Kitrinoviricota (+ssRNA: Flaviviruses, Togaviruses & Tobacco Mosaic Virus)
    tb.add("kitrinoviricota", "Kitrinoviricota (Flavi, Toga & Plant +ssRNA)", "riboviria", "phylum", 1, 94,
           "Mosquito-borne Flaviviruses & Togaviruses plus Tobacco Mosaic Virus")
    tb.add("flaviviridae", "Flaviviridae (Arboviruses & Hep C)", "kitrinoviricota", "family", 1, 96, "Enveloped +ssRNA viruses")
    tb.add("dengue", "Dengue Virus (DENV-1..4)", "flaviviridae", "species", 1, 99, "Aedes-borne global tropical flavivirus")
    tb.add("yellow_fever", "Yellow Fever Virus (YFV)", "flaviviridae", "species", 1, 99, "Prototype flavivirus; first human virus proven to be mosquito-borne (1900)")
    tb.add("zika", "Zika Virus (ZIKV)", "flaviviridae", "species", 1, 99, "Discovered in Uganda's Zika Forest (1947)")
    tb.add("west_nile", "West Nile Virus (WNV)", "flaviviridae", "species", 1, 99, "Bird–Culex mosquito flavivirus")
    tb.add("hcv", "Hepatitis C Virus (Hepacivirus)", "flaviviridae", "species", 1, 99, "Blood-borne liver flavivirus (2020 Nobel Prize discovery)")

    tb.add("togaviridae", "Togaviridae (Alphaviruses & Rubella)", "kitrinoviricota", "family", 1, 96, "Spherical enveloped +ssRNA viruses")
    tb.add("chikungunya", "Chikungunya Virus (CHIKV)", "togaviridae", "species", 1, 99, "Aedes-transmitted joint-fever alphavirus")
    tb.add("rubella", "Rubella Virus (Matonaviridae)", "togaviridae", "species", 1, 98, "German measles virus (sister family Matonaviridae)")
    tb.add("eeev", "Eastern Equine Encephalitis Virus", "togaviridae", "species", 1, 99, "High-virulence mosquito-borne North American alphavirus")
    tb.add("tmv", "Tobacco Mosaic Virus (TMV · 1898!)", "kitrinoviricota", "species", 1, 99,
           "The VERY FIRST virus ever discovered (Ivanovsky 1892 / Beijerinck 1898) & first virus crystallized (Wendell Stanley, 1935)!")

    # 1D. Duplornaviricota (dsRNA) & Lenarviricota (RNA Phages)
    tb.add("duplorna", "Duplornaviricota (Double-Stranded RNA)", "riboviria", "phylum", 1, 96, "Segmented dsRNA icosahedral viruses")
    tb.add("rotavirus", "Rotavirus A (11-Segment dsRNA)", "duplorna", "species", 1, 99, "Wheel-shaped 11-segment dsRNA virus")
    tb.add("bluetongue", "Bluetongue Virus (Orbivirus)", "duplorna", "species", 1, 99, "Midge-borne 10-segment ruminant dsRNA virus")
    tb.add("lenarviricota", "Lenarviricota (RNA Bacteriophages)", "riboviria", "phylum", 5, 95, "Ancestral bacterial +ssRNA phages")
    tb.add("phage_ms2", "Bacteriophage MS2 (1976 First Genome!)", "lenarviricota", "species", 5, 99,
           "3,569-nucleotide RNA phage — the VERY FIRST complete organism/viral genome ever sequenced in history (Fiers et al. 1976 Nature)!")
    tb.add("phage_qb", "Bacteriophage Qβ", "lenarviricota", "species", 5, 99, "Classic molecular-evolution model RNA phage (Spiegelman's Monster!)")

    # =========================================================================
    # TREE 2: REVTRAVIRICETES — RETROVIRUSES, ERVs & REVERSE-TRANSCRIBING VIRUSES
    # =========================================================================
    tb.add(
        "revtraviricetes",
        "Revtraviricetes (Retroviruses & ERVs)",
        "root",
        "class",
        2,
        98,
        "Reverse-Transcribing Viruses (Kingdom Pararnavirae): united by Reverse Transcriptase (RT). Shaped ~8% of human DNA — gifting us myelin, neuronal Arc memory & mammalian placentas!",
    )

    tb.add("ortervirales", "Ortervirales (Retroviruses, LTRs & CaMV)", "revtraviricetes", "order", 2, 97,
           "Unites true Retroviruses, Metaviridae (Ty3/Gypsy), and plant Caulimoviridae")

    tb.add("retroviridae", "Retroviridae (True Enveloped Retroviruses)", "ortervirales", "family", 2, 97,
           "Splice DNA copies permanently into host chromosomes — creating Endogenous Retroviruses (ERVs) whenever they infect germline cells!")

    tb.add("lentivirus", "Lentivirus (HIV, SIV & FIV)", "retroviridae", "genus", 2, 94,
           "Complex exogenous retroviruses infecting immune cells across primates, cats & horses")
    tb.add("hiv1", "HIV-1 (M-Group Pandemic)", "lentivirus", "species", 2, 96, "Crossed from chimpanzee SIVcpz into humans in early 20th-century Central Africa")
    tb.add("sivcpz", "SIVcpz (Chimpanzee Lentivirus)", "lentivirus", "species", 2, 97, "Direct wild ancestor of HIV-1 (itself a chimera of two monkey SIVs!)")
    tb.add("hiv2", "HIV-2 (West African)", "lentivirus", "species", 2, 98, "Independently crossed into humans from Sooty Mangabey SIVsmm")
    tb.add("sivsmm", "SIVsmm (Sooty Mangabey)", "lentivirus", "species", 2, 98, "Natural West African monkey lentivirus ancestor of HIV-2")
    tb.add("fiv", "FIV (Feline Immunodeficiency Virus)", "lentivirus", "species", 2, 99, "Infects domestic cats, lions & pumas worldwide")
    tb.add("eiav", "EIAV (Equine Infectious Anemia Virus)", "lentivirus", "species", 2, 99, "First animal lentivirus ever described (1904)")

    tb.add("deltaretro", "Deltaretrovirus (HTLV & BLV)", "retroviridae", "genus", 2, 98, "Oncogenic T-cell retroviruses")
    tb.add("htlv1", "HTLV-1 (First Human Retrovirus · 1980)", "deltaretro", "species", 2, 99, "First retrovirus ever proven to infect humans (Poiesz et al. 1980 PNAS)")
    tb.add("htlv2", "HTLV-2", "deltaretro", "species", 2, 99, "Endemic human deltaretrovirus")
    tb.add("blv", "Bovine Leukemia Virus (BLV)", "deltaretro", "species", 2, 99, "Cattle B-cell deltaretrovirus")

    tb.add("alpharetro", "Alpharetrovirus (Avian Oncoviruses)", "retroviridae", "genus", 2, 98, "Avian retroviruses that founded cancer genetics")
    tb.add("rsv_rous", "Rous Sarcoma Virus (RSV · 1911)", "alpharetro", "species", 2, 99,
           "Isolated by Peyton Rous in 1911 (Nobel Prize) — led to discovery of reverse transcriptase & cellular oncogenes (v-src)!")
    tb.add("alv", "Avian Leukosis Virus (ALV)", "alpharetro", "species", 2, 99, "Classic helper avian retrovirus")

    tb.add("gamma_class1", "Gammaretrovirus & Class I ERVs", "retroviridae", "clade", 2, 95,
           "Prolific donors of Syncytin placental genes across mammals & lizards, plus active KoRV!")
    tb.add("mlv", "Murine Leukemia Virus (MLV)", "gamma_class1", "species", 2, 99, "Canonical lab gammaretrovirus & gene-therapy vector")
    tb.add("felv", "Feline Leukemia Virus (FeLV)", "gamma_class1", "species", 2, 99, "Infectious domestic-cat gammaretrovirus")
    tb.add("korv", "KoRV (Live Koala Germline Invasion!)", "gamma_class1", "species", 2, 97, "Actively converting from infectious virus into a permanent koala ERV right now!")
    tb.add("herv_w", "HERV-W (Human Syncytin-1 · ~28 Ma)", "gamma_class1", "species", 2, 99, "Domesticated envelope gene fusing human placental syncytiotrophoblast cells!")
    tb.add("herv_frd", "HERV-FRD (Syncytin-2 · ~40 Ma)", "gamma_class1", "species", 2, 99, "Placental fusion + fetal immune-protection ERV captured in Simiiformes")
    tb.add("herv_e", "HERV-E (Salivary Amylase LTR · ~30 Ma)", "gamma_class1", "species", 2, 99, "Retroviral promoter switching AMY1 starch digestion ON in human saliva!")
    tb.add("herv_h", "HERV-H (Stem-Cell Pluripotency)", "gamma_class1", "species", 2, 98, "3D chromatin architecture anchors in human embryonic stem cells")
    tb.add("mer41", "MER41 (Interferon Immune Enhancer)", "gamma_class1", "species", 2, 98, ">1,000 retroviral LTR switches wiring AIM2 innate immunity (Chuong 2016 Science)")
    tb.add("sync_car1", "Syncytin-Car1 (Carnivore Placenta · ~60 Ma)", "gamma_class1", "species", 2, 98, "Oldest intact mammalian placental ERV (dogs, cats, bears & seals)")
    tb.add("sync_mab1", "Syncytin-Mab1 (Mabuya Lizard Placenta)", "gamma_class1", "species", 2, 98, "Independent reptile ERV capture powering a live-bearing lizard placenta!")

    tb.add("beta_class2", "Betaretrovirus & Class II ERVs", "retroviridae", "clade", 2, 97, "Includes HERV-K, MMTV & protective sheep enJSRV")
    tb.add("herv_k", "HERV-K / HML-2 (8-Cell Embryo Shield)", "beta_class2", "species", 2, 99, "Youngest human ERV family; activates IFITM1 antiviral defense in 8-cell human embryos!")
    tb.add("mmtv", "Mouse Mammary Tumor Virus (MMTV)", "beta_class2", "species", 2, 99, "Milk-transmitted betaretrovirus")
    tb.add("enjsrv", "Sheep enJSRV (Antiviral ERV)", "beta_class2", "species", 2, 99, "Endogenous sheep betaretrovirus that blocks modern infectious JSRV lung tumors!")

    tb.add("spuma_class3", "Spumaretrovirinae & Class III MaLR", "retroviridae", "clade", 2, 98, "Ancient ~450 Ma co-speciating foamy viruses")
    tb.add("sfv", "Simian Foamy Virus (SFV)", "spuma_class3", "species", 2, 99, "Co-evolved faithfully with vertebrates for >450 million years without causing disease!")
    tb.add("the1b", "THE1B (Human Birth-Clock Enhancer)", "spuma_class3", "species", 2, 98, "Class III MaLR retroelement regulating placental CRH birth timing")

    tb.add("metaviridae", "Metaviridae (Ty3/Gypsy LTR Retroelements)", "ortervirales", "family", 2, 96,
           "Ancient LTR retrotransposons that gifted vertebrates Arc memory capsids & RetroMyelin nerve sheaths!")
    tb.add("retromyelin", "RetroMyelin (Myelin Sheaths · Ghosh 2024)", "metaviridae", "species", 2, 98,
           "Retroviral RNA element acquired ~440 Ma in jawed vertebrates enabling myelinated nerves & rapid brain signaling (Ghosh et al. 2024 Cell)!")
    tb.add("arc_ty3", "Ty3/Gypsy Arc Capsid (~375 Ma Memory)", "metaviridae", "species", 2, 98,
           "Domesticated retroviral Gag protein forming virus-like RNA shuttles between neurons for long-term memory (Pastuzyn et al. 2018 Cell)!")
    tb.add("sushi_ichi", "Sushi-ichi (PEG10 / RTL1 Placenta)", "metaviridae", "species", 2, 98, "Essential mammalian placental gene captured ~160 Ma")

    tb.add("caulimoviridae", "Caulimoviridae (Plant Pararetroviruses)", "ortervirales", "family", 2, 98, "dsDNA reverse-transcribing plant viruses")
    tb.add("camv", "Cauliflower Mosaic Virus (CaMV 35S)", "caulimoviridae", "species", 2, 99, "Source of the famous 35S promoter used across plant molecular biology")
    tb.add("bsv", "Banana Streak Virus (Endogenous eBSV)", "caulimoviridae", "species", 2, 98, "Integrated inside banana chromosomes — can re-awaken into infectious particles under stress!")

    tb.add("blubervirales", "Blubervirales (Hepadnaviridae)", "revtraviricetes", "order", 2, 98, "Compact circular reverse-transcribing DNA viruses")
    tb.add("hbv", "Hepatitis B Virus (HBV)", "blubervirales", "species", 2, 99, "3.2 kb circular DNA virus replicating via an RNA pregenome & reverse transcriptase")
    tb.add("ehbv", "Endogenous Bird Hepadnavirus (eHBV)", "blubervirales", "species", 2, 97, "~19 Ma hepatitis-B-like fossil sequences preserved inside zebra finch & songbird DNA!")

    # =========================================================================
    # TREE 3: VARIDNAVIRIA — GIANT VIRUSES, POXVIRUSES, ADENOVIRUSES & VIROPHAGES
    # =========================================================================
    tb.add(
        "varidnaviria",
        "Varidnaviria (Giant Viruses, Pox & Adeno)",
        "root",
        "realm",
        3,
        94,
        "Double-Jelly-Roll Capsid dsDNA Realm: spans bacterial phages, Adenoviruses, Virophages, Smallpox, and 2.5 Mb amoeba-infecting Giant Viruses!",
    )

    tb.add("nucleocytoviricota", "Nucleocytoviricota (Giant DNA Viruses · Chimeric!)", "varidnaviria", "phylum", 3, 48,
           "Nucleocytoplasmic Large DNA Viruses (gCF = 48%): massive chimeric genomes trading hundreds of genes with amoebae, eukaryotes & virophages (Schulz 2020 Nature)!")

    tb.add("mimiviridae", "Mimiviridae (Amoeba & Marine Giants)", "nucleocytoviricota", "family", 3, 86,
           "Giant viruses rivaling bacteria in physical size (~750 nm) & encoding translation genes!")
    tb.add("mimivirus", "Acanthamoeba Mimivirus (1.2 Mb)", "mimiviridae", "species", 3, 94,
           "First giant virus recognized (2003); ~1,000 genes and infected by its own virus (Sputnik Virophage)!")
    tb.add("tupanvirus", "Tupanvirus (Deep-Sea Giant)", "mimiviridae", "species", 3, 95,
           "Encodes 20 aminoacyl-tRNA synthetases & ~70 tRNAs — nearly a complete cellular translation apparatus!")
    tb.add("megavirus", "Megavirus chilensis (1.26 Mb)", "mimiviridae", "species", 3, 96, "Marine giant virus isolated off the coast of Chile")
    tb.add("crov", "Cafeteria roenbergensis Virus (CroV)", "mimiviridae", "species", 3, 94,
           "Marine flagellate giant virus actively countered by the host-integrated Mavirus Virophage!")

    tb.add("pandora_clade", "Pandoraviruses, Pithovirus & Marseillevirus", "nucleocytoviricota", "clade", 3, 74,
           "Amphora-shaped mega-genomes (>2.5 Mb!) & 30,000-year Siberian permafrost giants")
    tb.add("pandoravirus", "Pandoravirus salinus (2.5 Mb · 2,500 Genes!)", "pandora_clade", "species", 3, 95,
           "Carries a 2.5 Mb genome (>90% orphan genes!) — larger than many parasitic bacteria!")
    tb.add("pithovirus", "Pithovirus sibericum (30,000-yr Permafrost!)", "pandora_clade", "species", 3, 96,
           "1.5 μm giant virus revived live from 30,000-year-old Siberian permafrost (Legendre et al. 2014 PNAS)!")
    tb.add("marseillevirus", "Marseillevirus (Histone-Encoding Giant)", "pandora_clade", "species", 3, 95, "Packages its DNA using eukaryotic-like viral histones!")
    tb.add("medusavirus", "Medusavirus (Hot-Spring Giant)", "pandora_clade", "species", 3, 96, "Encodes all 5 eukaryotic core histones & turns amoebae into stone-like cysts")

    tb.add("poxviridae", "Poxviridae (Vertebrate Brick-Shaped Giants)", "nucleocytoviricota", "family", 3, 97,
           "Cytoplasmic dsDNA giant viruses of vertebrates (~130–375 kb)")
    tb.add("variola", "Variola Virus (Smallpox · Eradicated 1980)", "poxviridae", "species", 3, 99,
           "The ONLY human infectious disease completely eradicated worldwide (WHO, 1980)!")
    tb.add("mpox", "Mpox Virus (Monkeypox)", "poxviridae", "species", 3, 99, "Rodent-reservoir orthopoxvirus closely related to Variola")
    tb.add("vaccinia", "Vaccinia Virus (Smallpox Vaccine)", "poxviridae", "species", 3, 99, "Orthopoxvirus that powered the global eradication of smallpox")
    tb.add("myxoma", "Myxoma Virus (Rabbit Biocontrol)", "poxviridae", "species", 3, 99, "Classic textbook model of host–pathogen co-evolution in Australian rabbits")

    tb.add("asfar_phyco", "Asfarviridae, Iridoviridae & Phycodnaviridae", "nucleocytoviricota", "clade", 3, 88,
           "Giant algal-bloom, amphibian & swine viruses")
    tb.add("asfv", "African Swine Fever Virus (ASFV)", "asfar_phyco", "species", 3, 99, "Tick-borne icosahedral giant DNA virus")
    tb.add("fv3", "Frog Virus 3 (Ranavirus)", "asfar_phyco", "species", 3, 99, "Amphibian iridovirus")
    tb.add("ehv", "Emiliania huxleyi Virus (Algal Bloom Killer)", "asfar_phyco", "species", 3, 98,
           "Terminates ocean-wide coccolithophore algal blooms visible from space, driving marine carbon cycling!")
    tb.add("pbcv1", "Chlorella Virus PBCV-1", "asfar_phyco", "species", 3, 98, "Freshwater green-alga giant virus encoding its own potassium ion channels!")

    tb.add("preplasmiviricota", "Preplasmiviricota (Adeno, Virophages & Polintons)", "varidnaviria", "phylum", 3, 84,
           "Virophages (viruses that infect Giant Viruses!), Adenoviruses & eukaryotic Polinton transposons")
    tb.add("adeno5", "Human Adenovirus 5 (HAdV-5)", "preplasmiviricota", "species", 3, 99, "36 kb dsDNA respiratory virus & classic gene-therapy vector")
    tb.add("chadox1", "Chimpanzee Adenovirus (ChAdOx1)", "preplasmiviricota", "species", 3, 99, "Non-human primate adenovirus vaccine platform")
    tb.add("virophages", "Lavidaviridae (Virophages — Virus Parasites!)", "preplasmiviricota", "family", 3, 90,
           "Small dsDNA viruses that hijack the replication factories of Giant Viruses (Mimivirus & CroV)!")
    tb.add("sputnik", "Sputnik Virophage (Infects Mimivirus!)", "virophages", "species", 3, 97,
           "First virophage discovered (La Scola et al. 2008 Nature): parasitizes Acanthamoeba Mimivirus factories and shuttles genes between giant viruses!")
    tb.add("mavirus", "Mavirus Virophage (Host Genome Guardian!)", "virophages", "species", 3, 97,
           "Integrates into host protist chromosomes like a Polinton — then awakens to destroy invading CroV Giant Viruses (Fischer & Hackl 2016 Nature)!")
    tb.add("zamilon", "Zamilon Virophage", "virophages", "species", 3, 97, "Led to the discovery of the MIMIVIRE CRISPR-like anti-virophage defense in Mimivirus!")
    tb.add("polinton", "Polinton / Maverick (Self-Synthesizing TE)", "preplasmiviricota", "species", 3, 92,
           "~20 kb eukaryotic DNA transposons encoding viral capsid & DNA-polymerase genes — evolutionary missing link between Virophages and Adenoviruses!")

    tb.add("varidna_prok", "Prokaryotic Double-Jelly-Roll Ancestors", "varidnaviria", "clade", 5, 92,
           "Proves the Double-Jelly-Roll capsid fold predates the origin of Eukaryotes!")
    tb.add("prd1", "Bacteriophage PRD1 (Tectiviridae)", "varidna_prok", "species", 5, 99,
           "Bacterial phage sharing the EXACT structural double-jelly-roll capsid architecture as Human Adenovirus 5!")
    tb.add("stiv", "Sulfolobus Turreted Icosahedral Virus (STIV)", "varidna_prok", "species", 5, 99,
           "Boiling-acid Yellowstone archaeal virus sharing the Varidnaviria capsid fold across all 3 domains of life!")

    # =========================================================================
    # TREE 4: NALDAVIRICETES — DOMESTICATED WASP POLYDNAVIRUSES & BACULOVIRUSES
    # =========================================================================
    tb.add(
        "naldaviricetes",
        "Naldaviricetes (Polydnaviruses & Baculoviruses)",
        "root",
        "class",
        4,
        96,
        "Nuclear Arthropod Large DNA Viruses (ICTV Class Naldaviricetes): famous for TWO independent domestications into parasitoid wasp chromosomes as biological syringes (~103 Ma)!",
    )

    tb.add("lefavirales", "Lefavirales (Nudiviruses, Bracoviruses & Baculoviruses)", "naldaviricetes", "order", 4, 97,
           "United by homologous per os infectivity factor (PIF) envelope proteins & circular dsDNA genomes")

    tb.add("nudiviridae", "Nudiviridae & Domesticated Bracoviruses", "lefavirales", "family", 4, 97,
           "An ancestral Nudivirus fused permanently into Braconid wasp chromosomes ~103 Ma (Bézier et al. 2009 Science)!")
    tb.add("cotesia_bv", "Cotesia Bracovirus (~103 Ma Wasp Syringe)", "nudiviridae", "species", 4, 99,
           "Manufactured inside Cotesia wasp ovaries and injected into caterpillars to shut down host immunity so wasp larvae survive!")
    tb.add("microplitis_bv", "Microplitis Bracovirus", "nudiviridae", "species", 4, 99, "Model domesticated polydnavirus whose chromosomal loci span the wasp genome")
    tb.add("oryctes_nv", "Oryctes Rhinoceros Beetle Nudivirus", "nudiviridae", "species", 4, 99, "Free-living insect nudivirus used globally as coconut-pest biocontrol")
    tb.add("tipula_nv", "Tipula Crane-Fly Nudivirus", "nudiviridae", "species", 4, 98, "Free-living dipteran nudivirus")

    tb.add("baculoviridae", "Baculoviridae (Insect dsDNA Workhorses)", "lefavirales", "family", 4, 99,
           "Rod-shaped insect viruses enclosed in crystalline protein polyhedra")
    tb.add("acmnv", "Autographa californica NPV (AcMNPV)", "baculoviridae", "species", 4, 99,
           "Biotech powerhouse used to express recombinant human vaccine proteins (e.g., HPV & flu vaccines)!")
    tb.add("bmnv", "Bombyx mori NPV (Silkworm Baculovirus)", "baculoviridae", "species", 4, 99, "Classic silkworm nuclear polyhedrosis virus")
    tb.add("cpgv", "Codling Moth Granulovirus (CpGV)", "baculoviridae", "species", 4, 99, "Widely used organic orchard biocontrol virus")
    tb.add("hytrosa", "Glossina Tsetse Hytrosavirus (Hytrosaviridae)", "lefavirales", "species", 4, 98,
           "Causes salivary gland hypertrophy in tsetse flies")

    tb.add("ichno_clade", "Ichnoviruses & Giant Arthropod DNA Relatives", "naldaviricetes", "clade", 4, 88,
           "Convergent parasitoid-wasp viral symbionts & massive crustacean/lepidopteran dsDNA viruses")
    tb.add("hyposoter_iv", "Hyposoter Ichnovirus (~105 Ma Convergent!)", "ichno_clade", "species", 4, 98,
           "Independently domesticated inside Ichneumonid wasp chromosomes — remarkable convergent evolution alongside Bracoviruses!")
    tb.add("campoletis_iv", "Campoletis Ichnovirus", "ichno_clade", "species", 4, 98, "Ichneumonid wasp genome-encoded polydnavirus")
    tb.add("wssv", "White Spot Syndrome Virus (Nimaviridae)", "ichno_clade", "species", 4, 98,
           "300 kb tailed giant dsDNA virus of marine shrimp sharing PIF infectivity factors with Baculoviruses")
    tb.add("ascovirus", "Spodoptera Ascovirus (Ascoviridae)", "ichno_clade", "species", 4, 97,
           "Transmitted on parasitoid wasp ovipositors; transforms caterpillar cells into floating virus-filled vesicles!")

    # =========================================================================
    # REAL VIRAL PHYLOGENOMIC RETICULATION VINES (REASSORTMENT, RECOMBINATION & VIROPHAGES!)
    # =========================================================================
    reticulations = [
        {"from": "flu_h5n1", "to": "flu_2009", "kind": "hybrid",
         "label": "Triple-Reassortant 2009 Pandemic Flu (Avian/Swine/Human)", "percent": 38.0,
         "summary": "The 2009 H1N1 pandemic emerged when avian, human (H3N2), and Eurasian/North American swine Influenza A viruses co-infected pigs and shuffled their 8 RNA segments (Smith et al. 2009 Nature)!"},
        {"from": "flu_h3n2", "to": "flu_2009", "kind": "hybrid",
         "label": "Human H3N2 PB1 Segment → 2009 Swine H1N1", "percent": 12.5,
         "summary": "The polymerase PB1 segment of 2009 H1N1 traced back to seasonal human H3N2 via swine triple-reassortment."},
        {"from": "pangolin_cov", "to": "sars_cov_2", "kind": "introgression",
         "label": "SARS-CoV-2 Spike RBD Recombination (Boni 2020 Nat Microbiol)", "percent": 4.0,
         "summary": "While Bat RaTG13 is ~96.2% identical across the genome, the ACE2 receptor-binding motif of SARS-CoV-2 closely matches Pangolin sarbecoviruses — a classic signature of ancestral recombination among bat sarbecoviruses!"},
        {"from": "sivcpz", "to": "hiv1", "kind": "introgression",
         "label": "SIVcpz → HIV-1 Zoonotic Emergence & Recombinant CRFs", "percent": 92.0,
         "summary": "SIVcpz itself arose via recombination between two monkey lentiviruses (red-capped mangabey + spot-nosed guenon) before crossing into humans as HIV-1!"},
        {"from": "sivsmm", "to": "hiv2", "kind": "introgression",
         "label": "SIVsmm → HIV-2 Independent Cross-Species Jump", "percent": 94.0,
         "summary": "Sooty Mangabey SIVsmm jumped independently into West African humans to create HIV-2."},
        {"from": "sputnik", "to": "mimivirus", "kind": "hgt",
         "label": "Sputnik Virophage ↔ Mimivirus Parasitism & Gene Shuttling", "percent": 6.0,
         "summary": "Sputnik infects Acanthamoeba Mimivirus replication factories inside amoebae, crippling Mimivirus yields while shuttling genes laterally between Giant Virus strains (La Scola et al. 2008 Nature)!"},
        {"from": "mavirus", "to": "crov", "kind": "endosymbiosis",
         "label": "Mavirus Virophage Antiviral Symbiosis vs. Giant CroV", "percent": 10.0,
         "summary": "Mavirus integrates silently into the host marine flagellate's chromosomes and wakes up whenever Giant CroV infects the cell — sacrificing infected cells to protect the host population (Fischer & Hackl 2016 Nature)!"},
        {"from": "polinton", "to": "mavirus", "kind": "hgt",
         "label": "Polinton / Maverick ↔ Mavirus Virophage Evolutionary Bridge", "percent": 25.0,
         "summary": "Mavirus Virophages share homologous retrovirus-like integrase, capsid & DNA-polymerase modules with eukaryotic Polinton/Maverick transposons (Krupovic & Koonin 2015)!"},
        {"from": "acmnv", "to": "cotesia_bv", "kind": "hgt",
         "label": "Shared PIF Infectivity Machinery (Baculovirus ↔ Bracovirus)", "percent": 15.0,
         "summary": "Domesticated wasp Bracoviruses retain the exact per os infectivity factor (PIF) entry genes inherited from their free-living Nudivirus/Baculovirus ancestors (Bézier et al. 2009 Science)!"},
    ]

    # =========================================================================
    # 3D GHOST RECOMBINATION / REASSORTMENT CLOUDOGRAMS
    # =========================================================================
    alt_topologies = [
        {
            "node": "orthomyxoviridae", "primaryPct": 34,
            "summary": "Influenza A 8-segment reassortment mosaic (gCF = 34%): HA, NA, PB1, PB2 & NP segments frequently tell completely different evolutionary trees across avian, swine & human hosts!",
            "alternatives": [
                {"from": "flu_2009", "to": "flu_h5n1", "pct": 38, "label": "38% segments (PB2/PA/Avian-like): 2009 H1N1 + Avian lineage"},
                {"from": "flu_2009", "to": "flu_h3n2", "pct": 28, "label": "28% segments (PB1): 2009 H1N1 + Human H3N2 lineage"},
            ],
        },
        {
            "node": "coronaviridae", "primaryPct": 42,
            "summary": "Sarbecovirus recombination mosaic (Boni et al. 2020): different windows of the 30 kb coronavirus genome swap sister relationships across horseshoe-bat & pangolin lineages!",
            "alternatives": [
                {"from": "sars_cov_2", "to": "pangolin_cov", "pct": 31, "label": "31% Spike RBD / local windows: SARS-CoV-2 + Pangolin CoV"},
                {"from": "sars_cov_2", "to": "sars_cov_1", "pct": 27, "label": "27% conserved ORF1ab blocks: SARS-CoV-2 + SARS-CoV-1"},
            ],
        },
        {
            "node": "nucleocytoviricota", "primaryPct": 48,
            "summary": "Giant Virus chimeric evolution (Schulz et al. 2020 Nature): ~52% of accessory genes show conflicting histories due to rampant gene acquisition inside amoeba 'melting pots'!",
            "alternatives": [
                {"from": "mimivirus", "to": "pandoravirus", "pct": 28, "label": "28% shared amoeba-host HGT gene families"},
                {"from": "mimivirus", "to": "pbcv1", "pct": 24, "label": "24% core NCLDV hallmark gene tree conflict"},
            ],
        },
    ]

    out_path = os.path.join("web", "public", "data", "virosphere.fractal.json")
    tb.write(out_path, reticulations, alt_topologies)


if __name__ == "__main__":
    main()
