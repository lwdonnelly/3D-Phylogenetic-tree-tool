import { REGISTRY_DATASET_CITATIONS, REGISTRY_EVENT_LINKS } from './generatedSources';

export interface SourceCitation {
  authors: string;
  year: string;
  title: string;
  venue: string;
  note?: string;
  url?: string;
}

export interface DatasetSourceBundle {
  overview: string;
  citations: SourceCitation[];
}

const DATASET_SOURCES: Record<string, DatasetSourceBundle> = {
  '/data/phylogenomics-mega.fractal.json': {
    overview:
      'Flagship 59,283-species Mega Phylogenomic Tree of Life uniting all living vertebrates (TimeTree 5 + NCBI Taxonomy + VertLife mammal support), Bacteria, Asgard Archaea, Amoebozoa, Flowering Plant K-Pg WGD bursts, Citrus/Wheat/Strawberry/Coffee hybrids, Cross-Kingdom HGT (Whitefly, Aphids, Ferns, Herring→Smelt, Rotifers, Sweet Potato), Anopheles 98% autosome swap, 233-Primate baboon/macaque & Baleen Whale reticulations, African Great Lakes cichlid swarms, archaic hominins, and a 4-realm Virosphere oak tree (RetroMyelin, ERVs, Wasp Polydnaviruses, Bornavirus/Ebola fossils & Giant Viruses) + 5 DNA-transposon Shelf Fungi.',
    citations: [
      {
        authors: 'Kumar et al. (2022) & Schoch et al. (2020)',
        year: '2022',
        title: 'TimeTree 5 & NCBI Taxonomy (59,190 Living Vertebrate Species Backbone)',
        venue: 'Mol Biol Evol 39(8): msac174 · Database 2020: baaa062',
        note: 'Time-calibrated vertebrate mega-tree with 26,699+ common names',
        url: 'https://timetree.org',
      },
      {
        authors: 'Ghosh et al. (2024), Bézier et al. (2009), Horie et al. (2010) & Schulz et al. (2020)',
        year: '2009–2024',
        title: 'Multi-Realm Virosphere: RetroMyelin, Domesticated Wasp Polydnaviruses, Bornavirus/Filovirus NIRVs & Giant Viruses',
        venue: 'Cell 187 · Science 323 · Nature 463 · Nature 578',
        url: 'https://doi.org/10.1016/j.cell.2024.01.011',
      },
      {
        authors: 'Xia et al. (2021), Moran & Jarvik (2010), Li et al. (2014), Flot et al. (2013) & Graham & Davies (2021)',
        year: '2010–2021',
        title: 'Cross-Kingdom Horizontal Gene Transfer: Whitefly BtPMaT1, Aphid Carotenoids, Fern Neochrome, Bdelloid Rotifers & Herring→Smelt Antifreeze',
        venue: 'Cell · Science · PNAS · Nature · Trends Genet',
        url: 'https://doi.org/10.1016/j.cell.2021.02.014',
      },
      {
        authors: 'Fontaine et al. (2015), Zuntini et al. (2024), Kuderna et al. (2023), Árnason et al. (2018) & Ronco et al. (2021)',
        year: '2015–2024',
        title: 'Anopheles 98% Autosomal Introgression, Kew 9,500 Flowering Plants, 233-Primate Genomes, Baleen Whales & Lake Tanganyika Cichlids',
        venue: 'Science · Nature · Science Advances',
        url: 'https://doi.org/10.1126/science.1258524',
      },
      {
        authors: 'Upham, Esselstyn & Jetz (2019), Stiller et al. (2024) & Foley et al. / Zoonomia (2023)',
        year: '2019–2024',
        title: 'VertLife Mammal Support, 363-Bird Phylogenome & Zoonomia 240-Mammal Genomic Timescale',
        venue: 'PLOS Biology · Nature 629 · Science 380',
        url: 'https://doi.org/10.1038/s41586-024-07323-1',
      },
      {
        authors: 'Pastuzyn et al. (2018), Mi et al. (2000), Grow et al. (2015), Xia et al. (2024) & Kapitonov & Jurka (2005)',
        year: '2000–2024',
        title: 'Endogenous Retroviruses & DNA Transposons (Arc, Syncytins, HERV-K, AluY-TBXT, KoRV, Transib RAG1/2 & SPIN)',
        venue: 'Cell · Nature · Science · PLOS Biology · PNAS',
        url: 'https://doi.org/10.1016/j.cell.2017.12.024',
      },
      {
        authors: 'Green et al. (2010), Reich et al. (2010), Wu et al. (2018), IWGSC (2018) & Edger et al. (2019)',
        year: '2010–2019',
        title: 'Archaic Hominin Introgression, Citrus Hybrids, Bread Wheat (6n) & Octoploid Strawberry (8n)',
        venue: 'Science · Nature · Nature Genetics',
        url: 'https://doi.org/10.1126/science.1188021',
      },
    ],
  },

  '/data/phylogenomics-hgt.fractal.json': {
    overview:
      'Confirmed cross-kingdom Horizontal Gene Transfer (HGT) network spanning Bacteria, Fungi, Plants, Insects, Rotifers & Fishes — showing functional genes jumping across distant domains of life.',
    citations: [
      {
        authors: 'Xia et al.',
        year: '2021',
        title: 'Whitefly hijacks a plant detoxification gene that neutralizes plant toxins',
        venue: 'Cell 184(7): 1693–1705',
        note: 'First confirmed Plant → Insect functional HGT (BtPMaT1)',
        url: 'https://doi.org/10.1016/j.cell.2021.02.014',
      },
      {
        authors: 'Moran & Jarvik',
        year: '2010',
        title: 'Lateral transfer of genes from fungi underlies carotenoid production in aphids',
        venue: 'Science 328(5978): 624–627',
        note: 'Fungi → Pea Aphid red/green pigment synthesis',
        url: 'https://doi.org/10.1126/science.1187113',
      },
      {
        authors: 'Li et al.',
        year: '2014',
        title: 'Horizontal transfer of an adaptive chimeric photoreceptor from bryophytes to ferns',
        venue: 'PNAS 111(18): 6672–6677',
        note: 'Hornwort → Fern Neochrome light-sensor transfer (~179 Ma)',
        url: 'https://doi.org/10.1073/pnas.1319929111',
      },
      {
        authors: 'Graham & Davies',
        year: '2021',
        title: 'Horizontal gene transfer in vertebrates: a fishy tale',
        venue: 'Trends in Genetics 37(6): 501–503',
        note: 'Atlantic Herring → Rainbow Smelt Type II Antifreeze Protein HGT',
        url: 'https://doi.org/10.1016/j.tig.2021.02.006',
      },
      {
        authors: 'Flot et al.',
        year: '2013',
        title: 'Genomic evidence for ameiotic evolution in the bdelloid rotifer Adineta vaga',
        venue: 'Nature 500: 453–457',
        note: '~8–10% of genes acquired horizontally from bacteria, fungi & plants',
        url: 'https://doi.org/10.1038/nature12326',
      },
      {
        authors: 'Kyndt et al.',
        year: '2015',
        title: 'The genome of cultivated sweet potato contains Agrobacterium T-DNAs with expressed genes: An example of a naturally transgenic food crop',
        venue: 'PNAS 112(18): 5844–5849',
        note: 'Natural transgenic Sweet Potato (~8,000 years ago)',
        url: 'https://doi.org/10.1073/pnas.1419685112',
      },
      {
        authors: 'Yang et al. (2019) & Dunning Hotopp et al. (2007)',
        year: '2007–2019',
        title: 'Landscape of horizontal gene transfer in parasitic plants (Cuscuta) & Wolbachia whole-chromosome transfer in Drosophila',
        venue: 'Nature Plants 5: 991–1001 · Science 317: 1753–1756',
        url: 'https://doi.org/10.1038/s41477-019-0458-0',
      },
    ],
  },

  '/data/virosphere.fractal.json': {
    overview:
      'Polyphyletic 4-tree Forest Grove of 117 iconic viruses following ICTV viral megataxonomy — showing Riboviria (True RNA), Revtraviricetes (Retroviruses & ERVs), Varidnaviria (Giant Viruses, Pox & Adenoviruses), and Naldaviricetes (Domesticated Wasp Polydnaviruses & Baculoviruses) as four independent origins with real reassortment, recombination & virophage reticulations.',
    citations: [
      {
        authors: 'Koonin et al. (ICTV Virus Megataxonomy)',
        year: '2020',
        title: 'Global Organization and Proposed Megataxonomy of the Virus World',
        venue: 'Microbiology and Molecular Biology Reviews 84(2): e00061-19',
        note: 'Foundational polyphyletic multi-realm classification of the global virosphere',
        url: 'https://doi.org/10.1128/MMBR.00061-19',
      },
      {
        authors: 'Wolf et al.',
        year: '2018',
        title: 'Origins and Evolution of the Global RNA Virome',
        venue: 'mBio 9(6): e02329-18',
        note: 'Five major phyla of Orthornavirae (Riboviria) united by RdRp phylogeny',
        url: 'https://doi.org/10.1128/mBio.02329-18',
      },
      {
        authors: 'Smith et al. (2009) & Boni et al. (2020)',
        year: '2009–2020',
        title: 'Origins and evolutionary genomics of the 2009 swine-origin H1N1 influenza A epidemic & Sarbecovirus recombination',
        venue: 'Nature 459: 1122–1125 · Nature Microbiology 5: 1408–1417',
        note: '8-segment Influenza A triple-reassortment & SARS-CoV-2 Spike mosaic evolution',
        url: 'https://doi.org/10.1038/nature08182',
      },
      {
        authors: 'La Scola et al. (2008), Fischer & Hackl (2016) & Schulz et al. (2020)',
        year: '2008–2020',
        title: 'The Sputnik virophage, Mavirus host-defense symbiosis & Nucleocytoviricota giant virus diversity',
        venue: 'Nature 455: 100–104 · Nature 540: 288–291 · Nature 578: 432–436',
        note: 'Giant viruses (1.2–2.5 Mb) & virophages that infect giant-virus factories',
        url: 'https://doi.org/10.1038/nature07218',
      },
      {
        authors: 'Ghosh et al. (2024), Pastuzyn et al. (2018) & Bézier et al. (2009)',
        year: '2009–2024',
        title: 'RetroMyelin, Arc Neuronal Capsids & Domesticated Wasp Bracoviruses',
        venue: 'Cell 187 · Cell 172 · Science 323',
        url: 'https://doi.org/10.1016/j.cell.2024.01.011',
      },
    ],
  },

  '/data/phylogenomics-virome.fractal.json': {
    overview:
      'Multi-realm paleovirology and viral symbiosis network connecting four distinct viral realms (Revtraviricetes, Riboviria, Naldaviricetes & Varidnaviria) to their eukaryotic hosts.',
    citations: [
      {
        authors: 'Ghosh et al.',
        year: '2024',
        title: 'A retroviral link to vertebrate myelination through retrotransposon-RNA-mediated control of myelin gene expression',
        venue: 'Cell 187(4): 814–830',
        note: 'RetroMyelin — retroviral RNA element enabling jawed-vertebrate myelin sheaths',
        url: 'https://doi.org/10.1016/j.cell.2024.01.011',
      },
      {
        authors: 'Bézier et al.',
        year: '2009',
        title: 'Polydnaviruses of braconid wasps derive from an ancestral nudivirus',
        venue: 'Science 323(5916): 926–930',
        note: '103 Ma domestication of Nudivirus into Bracovirus wasp syringes',
        url: 'https://doi.org/10.1126/science.1166788',
      },
      {
        authors: 'Horie et al. (2010) & Fujino et al. (2014)',
        year: '2010–2014',
        title: 'Endogenous non-retroviral RNA virus elements in mammalian genomes (EBLNs) & Squirrel antiviral defense',
        venue: 'Nature 463: 84–87 · PNAS 111: 13175–13180',
        note: 'Ancient Bornavirus nucleoprotein fossils reverse-transcribed by LINE-1',
        url: 'https://doi.org/10.1038/nature08695',
      },
      {
        authors: 'Taylor, Leach & Bruenn',
        year: '2010',
        title: 'Filoviruses are ancient and integrated into mammalian genomes',
        venue: 'BMC Evolutionary Biology 10: 193',
        note: '~30 Ma endogenous Ebola/Marburg-like Filovirus DNA fossils in bats & rodents',
        url: 'https://doi.org/10.1186/1471-2148-10-193',
      },
      {
        authors: 'Schulz et al. (2020) & Krupovic & Koonin (2015)',
        year: '2015–2020',
        title: 'Giant virus diversity and host interactions (Nucleocytoviricota) & Polintons/Mavericks',
        venue: 'Nature 578: 432–436 · Nature Reviews Microbiology 13: 105–115',
        url: 'https://doi.org/10.1038/s41586-020-1957-x',
      },
    ],
  },

  '/data/phylogenomics-anopheles.fractal.json': {
    overview:
      'Landmark malaria-mosquito phylogenomic study proving that rampant autosomal hybridization overwrote 98% of the genome, leaving only the X chromosome to preserve the true species tree.',
    citations: [
      {
        authors: 'Fontaine et al.',
        year: '2015',
        title: 'Extensive introgression in a malaria vector species complex revealed by phylogenomics',
        venue: 'Science 347(6217): 1258524',
        note: '98% autosomal introgression vs. 2% X-chromosome species tree in Anopheles gambiae complex',
        url: 'https://doi.org/10.1126/science.1258524',
      },
      {
        authors: 'Norris et al.',
        year: '2015',
        title: 'Adaptive introgression in an African malaria mosquito coincident with the increased usage of insecticide-treated bed nets',
        venue: 'PNAS 112(3): 815–820',
        note: 'Rapid kdr insecticide-resistance gene transfer from A. gambiae to A. coluzzii',
        url: 'https://doi.org/10.1073/pnas.1418892112',
      },
    ],
  },

  '/data/phylogenomics-plants.fractal.json': {
    overview:
      'Flowering-plant phylogenome highlighting 14 landmark Whole-Genome Duplications (ζ, ε, γ 3×, τ, ρ, and the K-Pg polyploidy wave), Mesangiospermae ILS, and hybrid crops.',
    citations: [
      {
        authors: 'Zuntini et al. (PAFTOL / Kew Tree of Life)',
        year: '2024',
        title: 'Phylogenomics and the rise of the angiosperms',
        venue: 'Nature 629: 843–850',
        note: '9,506 flowering plant genera (~58% of all angiosperm genera) & rapid early angiosperm ILS',
        url: 'https://doi.org/10.1038/s41586-024-07324-0',
      },
      {
        authors: 'Leebens-Mack et al. (OneKP Initiative)',
        year: '2019',
        title: 'One thousand plant transcriptomes and the phylogenomics of green plants',
        venue: 'Nature 574: 679–685',
        note: '244 ancient WGD events mapped across Viridiplantae',
        url: 'https://doi.org/10.1038/s41586-019-1693-2',
      },
      {
        authors: 'Vanneste, Baele, Maere & Van de Peer (2014) & Jiao et al. (2011)',
        year: '2011–2014',
        title: 'Ancestral polyploidy in seed plants & angiosperms (ζ, ε) and the K-Pg global WGD wave',
        venue: 'Nature 473: 97–100 · Genome Research 24: 1334–1347',
        url: 'https://doi.org/10.1038/nature09916',
      },
      {
        authors: 'Edger et al. (2019) & Palfalvi et al. (2020)',
        year: '2019–2020',
        title: 'Origin of octoploid garden strawberry (8n) & carnivorous Venus Flytrap WGD',
        venue: 'Nature Genetics 51: 541–547 · Current Biology 30: 2312–2320',
        url: 'https://doi.org/10.1038/s41588-019-0356-4',
      },
    ],
  },

  '/data/phylogenomics-primates.fractal.json': {
    overview:
      'Primate Genomes Project (233 species across 86% of primate genera) highlighting rampant baboon, macaque, guenon & lemur hybridization alongside New World Monkey and Gibbon rapid-radiation ILS.',
    citations: [
      {
        authors: 'Kuderna et al. (Primate Genomes Project)',
        year: '2023',
        title: 'A global catalog of whole-genome diversity from 233 primate species',
        venue: 'Science 380(6648): 906–913',
        note: 'Whole-genome phylogeny & introgression across 16 primate families',
        url: 'https://doi.org/10.1126/science.abn7829',
      },
      {
        authors: 'Sørensen et al. (2023) & Rogers et al. (2019)',
        year: '2019–2023',
        title: 'Genome-wide coancestry reveals details of ancient and recent male-driven reticulation in baboons',
        venue: 'Science 380(6648): eabn8153 · Science Advances 5: eaau6947',
        note: 'Living Papio baboon hybrid swarm parallel to archaic hominin admixture',
        url: 'https://doi.org/10.1126/science.abn8153',
      },
      {
        authors: 'Wu et al. (2023) & Fan et al. (2018)',
        year: '2018–2023',
        title: 'Hybrid speciation in Golden Snub-Nosed Monkeys & Stump-Tailed Macaques',
        venue: 'Science 380(6648): eabl4997 · Mol Biol Evol 35: 2049–2063',
        url: 'https://doi.org/10.1126/science.abl4997',
      },
    ],
  },

  '/data/phylogenomics-cetaceans.fractal.json': {
    overview:
      'Whole-genome cetacean phylogenomics revealing extensive baleen-whale hybridization (Blue × Fin, Humpback × Gray), the wild Greenland Narluga (Narwhal × Beluga), and oceanic dolphin rapid-radiation ILS.',
    citations: [
      {
        authors: 'Árnason et al.',
        year: '2018',
        title: 'Whole-genome sequencing of the blue whale and other rorquals finds signatures for introgressive gene flow',
        venue: 'Science Advances 4(4): eaap9873',
        note: 'Reticulated baleen whale evolution & Gray Whale nested inside Rorquals',
        url: 'https://doi.org/10.1126/sciadv.aap9873',
      },
      {
        authors: 'McGowen et al. (2020) & Jossey et al. (2024)',
        year: '2020–2024',
        title: 'Phylogenomic resolution of the cetacean tree of life & ~3.5% Fin Whale introgression in North Atlantic Blue Whales',
        venue: 'Systematic Biology 69(3): 479–501 · Conservation Genetics 25: 593–605',
        url: 'https://doi.org/10.1093/sysbio/syz068',
      },
      {
        authors: 'Skovrind et al.',
        year: '2019',
        title: 'Hybridization between two high Arctic cetaceans confirmed by genomic analysis',
        venue: 'Scientific Reports 9: 7729',
        note: 'Confirmed wild Narwhal × Beluga ("Narluga") first-generation hybrid',
        url: 'https://doi.org/10.1038/s41598-019-44038-0',
      },
    ],
  },

  '/data/phylogenomics-cichlids.fractal.json': {
    overview:
      'Explosive adaptive radiations of >1,500 African Great Lakes cichlid species across Lakes Tanganyika (~10 Ma), Malawi (~0.8 Ma) & Victoria (~15 ka), supercharged by ancient hybrid swarms and massive ILS.',
    citations: [
      {
        authors: 'Ronco et al.',
        year: '2021',
        title: 'Drivers and dynamics of a massive adaptive radiation in cichlid fishes',
        venue: 'Nature 589: 76–81',
        note: '240 Lake Tanganyika species across 12 tribes & early hybridization pulse',
        url: 'https://doi.org/10.1038/s41586-020-2930-4',
      },
      {
        authors: 'Malinsky et al.',
        year: '2018',
        title: 'Whole-genome sequences of Malawi cichlids reveal multiple radiations interconnected by gene flow',
        venue: 'Nature Ecology & Evolution 2: 1940–1955',
        note: '~800 Lake Malawi species with massive ILS & riverine Astatotilapia gene flow',
        url: 'https://doi.org/10.1038/s41559-018-0717-x',
      },
      {
        authors: 'Meier et al.',
        year: '2017',
        title: 'Ancient hybridization fuels rapid cichlid fish adaptive radiations',
        venue: 'Nature Communications 8: 14363',
        note: 'Congo × Upper Nile hybrid swarm driving 500 Lake Victoria species in <15,000 years',
        url: 'https://doi.org/10.1038/ncomms14363',
      },
    ],
  },

  '/data/phylogenomics.fractal.json': {
    overview:
      'Curated whole-genome Tree of Life integrating two-domain Archaea–Eukaryote phylogenomics, endosymbiotic organelle captures, endogenous retroviruses (ERVs), whole-genome duplications (WGDs), and gene concordance factors (gCF).',
    citations: [
      {
        authors: 'Pastuzyn et al.',
        year: '2018',
        title: 'The Neuronal Gene Arc Encodes a Repurposed Retrotransposon Gag Protein that Mediates Intercellular RNA Transfer',
        venue: 'Cell 172(1–2): 275–288',
        note: 'Ty3/Gypsy retroviral capsid domesticated in Tetrapoda (~375 Ma) for synaptic memory',
        url: 'https://doi.org/10.1016/j.cell.2017.12.024',
      },
      {
        authors: 'Mi et al.',
        year: '2000',
        title: 'Syncytin is a captive retroviral envelope protein involved in human placental morphogenesis',
        venue: 'Nature 403: 785–789',
        note: 'HERV-W (Syncytin-1) captured in Catarrhini (~28 Ma)',
        url: 'https://doi.org/10.1038/35001608',
      },
      {
        authors: 'Blaise et al.',
        year: '2003',
        title: 'Genomewide screening for fusogenic human endogenous retrovirus envelopes identifies syncytin 2',
        venue: 'PNAS 100(22): 13013–13018',
        note: 'HERV-FRD (Syncytin-2) captured in Simiiformes (~40 Ma)',
        url: 'https://doi.org/10.1073/pnas.2132646100',
      },
      {
        authors: 'Chuong, Elde & Feschotte',
        year: '2016',
        title: 'Regulatory evolution of innate immunity through co-option of endogenous retroviruses',
        venue: 'Science 351(6277): 1083–1087',
        note: 'MER41 retroviral enhancers wiring AIM2 interferon immunity',
        url: 'https://doi.org/10.1126/science.aad5497',
      },
      {
        authors: 'Grow et al.',
        year: '2015',
        title: 'Intrinsic retroviral reactivation in human preimplantation embryos and pluripotent cells',
        venue: 'Nature 522: 221–225',
        note: 'HERV-K (HML-2) antiviral shield in 8-cell human embryos',
        url: 'https://doi.org/10.1038/nature14308',
      },
      {
        authors: 'Cornelis et al.',
        year: '2012–2017',
        title: 'Convergent capture of retroviral syncytin envelope genes across carnivores, ruminants, and viviparous Mabuya lizards',
        venue: 'PNAS 109 / 110 / 114',
        note: 'Syncytin-Car1, Syncytin-Rum1 & Syncytin-Mab1 independent captures',
        url: 'https://doi.org/10.1073/pnas.1714590114',
      },
      {
        authors: 'Tarlinton, Meers & Young',
        year: '2006',
        title: 'Retroviral invasion of the koala genome',
        venue: 'Nature 442: 79–81',
        note: 'Live KoRV germline endogenization happening today',
        url: 'https://doi.org/10.1038/nature04841',
      },
      {
        authors: 'Walsh et al.',
        year: '2013',
        title: 'Widespread horizontal transfer of retrotransposons (BovB)',
        venue: 'PNAS 110(3): 1012–1016',
        note: 'Horizontal transfer of BovB via ticks/snakes (~25% of cattle DNA)',
        url: 'https://doi.org/10.1073/pnas.1205856110',
      },
      {
        authors: 'Imachi et al.',
        year: '2020',
        title: 'Isolation of an archaeon at the prokaryote–eukaryote interface',
        venue: 'Nature 577: 519–525',
        note: 'Asgard archaeal host (Prometheoarchaeum) + Alphaproteobacterial mitochondria',
        url: 'https://doi.org/10.1038/s41586-019-1916-6',
      },
      {
        authors: 'Schultz et al.',
        year: '2023',
        title: 'Ancient gene linkages support ctenophores as sister to other animals',
        venue: 'Nature 618: 110–117',
        note: 'Metazoa root Ctenophora vs. Porifera phylogenomic debate',
        url: 'https://doi.org/10.1038/s41586-023-05936-6',
      },
      {
        authors: 'Stiller et al.',
        year: '2024',
        title: 'Complexity of avian evolution revealed by family-level genomes',
        venue: 'Nature 629: 851–860',
        note: '363-bird whole-genome phylogeny & Neoaves K-Pg ILS',
        url: 'https://doi.org/10.1038/s41586-024-07323-1',
      },
      {
        authors: 'Dehal & Boore',
        year: '2005',
        title: 'Two Rounds of Whole Genome Duplication in the Ancestral Vertebrate',
        venue: 'PLOS Biology 3(10): e314',
        note: '1R & 2R vertebrate WGDs (plus 3R teleost & 4R salmonid WGDs)',
        url: 'https://doi.org/10.1371/journal.pbio.0030314',
      },
      {
        authors: 'Green et al. (2010) & Reich et al. (2010)',
        year: '2010',
        title: 'Draft sequences of the Neandertal and Denisovan genomes',
        venue: 'Science 328: 710–722 · Nature 468: 1053–1060',
        note: 'Neanderthal (~2%) & Denisovan (~4–5%) introgression into Homo sapiens',
        url: 'https://doi.org/10.1126/science.1188021',
      },
    ],
  },

  '/data/phylogenomics-hominins.fractal.json': {
    overview:
      'Primate, Great Ape, and Archaic Hominin phylogenome focusing on Human Endogenous Retroviruses (HERVs), Alu tail-loss genetics, ancient DNA introgression, and Incomplete Lineage Sorting (ILS).',
    citations: [
      {
        authors: 'Xia et al.',
        year: '2024',
        title: 'On the genetic basis of tail-loss evolution in humans and apes',
        venue: 'Nature 626: 1042–1048',
        note: 'AluY insertion in TBXT intron driving ape tail loss (~25 Ma)',
        url: 'https://doi.org/10.1038/s41586-024-07095-8',
      },
      {
        authors: 'Dunn-Fletcher et al.',
        year: '2018',
        title: 'Anthropoid primate–specific retroviral element THE1B controls expression of CRH in placenta and alters gestation length',
        venue: 'PLOS Biology 16(9): e2006337',
        note: 'THE1B retroelement wiring human birth-timing hormone CRH',
        url: 'https://doi.org/10.1371/journal.pbio.2006337',
      },
      {
        authors: 'Zhang et al.',
        year: '2019',
        title: 'Transcriptionally active HERV-H retrotransposons demarcate topologically associating domains in human pluripotent stem cells',
        venue: 'Nature Genetics 51: 1380–1388',
        note: 'HERV-H chromatin architecture in human embryonic stem cells',
        url: 'https://doi.org/10.1038/s41588-019-0479-7',
      },
      {
        authors: 'Beyer et al.',
        year: '2011',
        title: 'Endogenous retrovirus LTR-driven transcription of GTAp63 guards the human male germline',
        venue: 'PNAS 108(9): 3624–3629',
        note: 'ERV9 promoter driving tumor-suppressor p63 in Great Ape testes',
        url: 'https://doi.org/10.1073/pnas.1016201108',
      },
      {
        authors: 'Scally et al.',
        year: '2012',
        title: 'Insights into hominid evolution from the gorilla genome sequence',
        venue: 'Nature 483: 169–175',
        note: 'Human / Chimp / Gorilla 70% / 15% / 15% Incomplete Lineage Sorting',
        url: 'https://doi.org/10.1038/nature10842',
      },
      {
        authors: 'Prüfer et al.',
        year: '2012',
        title: 'The bonobo genome compared with the chimpanzee and human genomes',
        venue: 'Nature 486: 527–531',
        note: '~3% asymmetric Human–Bonobo / Human–Chimp ILS',
        url: 'https://doi.org/10.1038/nature11128',
      },
      {
        authors: 'Slon et al.',
        year: '2018',
        title: 'The genome of the offspring of a Neanderthal mother and a Denisovan father',
        venue: 'Nature 561: 113–116',
        note: 'Direct first-generation hybrid ("Denny", ~90 ka)',
        url: 'https://doi.org/10.1038/s41586-018-0455-x',
      },
      {
        authors: 'Huerta-Sánchez et al.',
        year: '2014',
        title: 'Altitude adaptation in Tibetans caused by introgression of Denisovan-like DNA',
        venue: 'Nature 512: 194–197',
        note: 'Denisovan EPAS1 hypoxia-adaptation allele in Tibetan populations',
        url: 'https://doi.org/10.1038/nature13408',
      },
      {
        authors: 'Durvasula & Sankararaman',
        year: '2020',
        title: 'Recovering signals of ghost archaic introgression in African populations',
        venue: 'Science Advances 6(7): eaax5097',
        note: 'Unsampled West African archaic "ghost" hominin admixture',
        url: 'https://doi.org/10.1126/sciadv.aax5097',
      },
      {
        authors: 'de Manuel et al.',
        year: '2016',
        title: 'Chimpanzee genomic diversity reveals ancient admixture with bonobos',
        venue: 'Science 354(6311): 477–481',
        note: 'Post-split Bonobo → Chimpanzee gene flow',
        url: 'https://doi.org/10.1126/science.aag2602',
      },
    ],
  },

  '/data/phylogenomics-amniotes.fractal.json': {
    overview:
      'Combines the Stiller et al. (2024) 363-Bird Phylogenome and the Zoonomia 240-Mammal Project to spotlight post-K-Pg rapid radiations, seven independent Syncytin ERV captures, and tetrapod horizontal transposons.',
    citations: [
      {
        authors: 'Stiller et al.',
        year: '2024',
        title: 'Complexity of avian evolution revealed by family-level genomes',
        venue: 'Nature 629: 851–860',
        note: '363-bird whole genomes, Elementaves clade & Neoaves K-Pg rapid-radiation ILS',
        url: 'https://doi.org/10.1038/s41586-024-07323-1',
      },
      {
        authors: 'Foley et al. (Zoonomia Consortium)',
        year: '2023',
        title: 'A genomic timescale for placental mammal evolution',
        venue: 'Science 380(6643): eabl8189',
        note: '240 placental mammal genomes, Placentalia & Laurasiatheria ILS',
        url: 'https://doi.org/10.1126/science.abl8189',
      },
      {
        authors: 'Cornelis et al. & Heidmann et al.',
        year: '2009–2017',
        title: 'Seven independent captures of retroviral Syncytin genes across mammals and Mabuya lizards',
        venue: 'PNAS 106 / 109 / 110 / 111 / 114',
        note: 'Primate, Rodent, Rabbit (Ory1), Carnivore (Car1), Ruminant (Rum1), Tenrec (Ten1) & Skink (Mab1)',
        url: 'https://doi.org/10.1073/pnas.1412268111',
      },
      {
        authors: 'Pace, Gilbert, Clark & Feschotte',
        year: '2008',
        title: 'Repeated horizontal transfer of a DNA transposon in mammals and other tetrapods',
        venue: 'PNAS 105(44): 17023–17028',
        note: '"Space Invaders" (SPIN) transposon jumping across bushbabies, tenrecs, opossums & anoles',
        url: 'https://doi.org/10.1073/pnas.0806548105',
      },
      {
        authors: 'Lamichhaney et al.',
        year: '2015',
        title: 'Evolution of Darwin’s finches and their beaks revealed by genome sequencing',
        venue: 'Nature 518: 371–375',
        note: 'Adaptive beak-shape ALX1 introgression among Galápagos finches',
        url: 'https://doi.org/10.1038/nature14181',
      },
      {
        authors: 'Cahill et al.',
        year: '2015',
        title: 'Genomic evidence of geographically widespread effect of gene flow from polar bears into brown bears',
        venue: 'Molecular Ecology / PNAS',
        note: 'Polar → Brown Bear Arctic introgression',
        url: 'https://doi.org/10.1111/mec.13038',
      },
      {
        authors: 'Session et al.',
        year: '2016',
        title: 'Genome evolution in the allotetraploid frog Xenopus laevis',
        venue: 'Nature 538: 336–343',
        note: 'Allotetraploid hybrid WGD (~18 Ma)',
        url: 'https://doi.org/10.1038/nature19840',
      },
    ],
  },

  '/data/phylogenomics-hybrids.fractal.json': {
    overview:
      'Showcases iconic eukaryotic hybrid speciation, allopolyploid crops, hybrid brewing yeasts, mimicry butterflies, cichlid hybrid swarms, and reticulated carnivore phylogenies.',
    citations: [
      {
        authors: 'Wu et al.',
        year: '2018',
        title: 'Genomics of the origin and evolution of Citrus',
        venue: 'Nature 554: 311–316',
        note: 'Hybrid origins of Sweet Orange, Bitter Orange, Grapefruit, Lemon & Key Lime',
        url: 'https://doi.org/10.1038/nature25447',
      },
      {
        authors: 'IWGSC (Appels et al.)',
        year: '2018',
        title: 'Shifting the limits in wheat research and breeding using a fully annotated reference genome',
        venue: 'Science 361(6403): eaar7191',
        note: 'Hexaploid (6n = AABBDD) Bread Wheat dual-hybridization WGD',
        url: 'https://doi.org/10.1126/science.aar7191',
      },
      {
        authors: 'Salojärvi et al.',
        year: '2024',
        title: 'The genome and population genomics of allopolyploid Coffea arabica reveal the diversification history of modern coffee cultivars',
        venue: 'Nature Genetics 56: 721–731',
        note: 'Arabica coffee allotetraploid origin (~600 ka)',
        url: 'https://doi.org/10.1038/s41588-024-01695-w',
      },
      {
        authors: 'Chalhoub et al.',
        year: '2014',
        title: 'Early allopolyploid evolution in the post-Neolithic Brassica napus oilseed genome',
        venue: 'Science 345(6199): 950–953',
        note: 'Triangle of U / Canola (AACC) hybrid WGD',
        url: 'https://doi.org/10.1126/science.1253435',
      },
      {
        authors: 'Libkind et al.',
        year: '2011',
        title: 'Microbe domestication and the identification of the wild genetic stock of lager-brewing yeast',
        venue: 'PNAS 108(35): 14539–14544',
        note: 'S. cerevisiae × S. eubayanus → Lager yeast (S. pastorianus)',
        url: 'https://doi.org/10.1073/pnas.1105430108',
      },
      {
        authors: 'Edelman et al.',
        year: '2019',
        title: 'Genomic architecture and introgression shape a butterfly radiation',
        venue: 'Science 366(6465): 594–599',
        note: 'Heliconius hybrid speciation (H. heurippa) & optix mimicry gene swapping',
        url: 'https://doi.org/10.1126/science.aaw2090',
      },
      {
        authors: 'Meier et al.',
        year: '2017',
        title: 'Ancient hybridization fuels rapid cichlid fish adaptive radiations',
        venue: 'Nature Communications 8: 14363',
        note: 'Nile × Congo hybrid swarm fueling 500 Lake Victoria cichlids',
        url: 'https://doi.org/10.1038/ncomms14363',
      },
      {
        authors: 'Figueiró et al.',
        year: '2017',
        title: 'Genome-wide signatures of complex introgression and adaptive evolution in the big cats',
        venue: 'Science Advances 3(7): e1700299',
        note: 'Panthera rapid radiation ILS + Lion→Jaguar & Snow Leopard introgression',
        url: 'https://doi.org/10.1126/sciadv.1700299',
      },
      {
        authors: 'Anderson et al.',
        year: '2009',
        title: 'Molecular and Evolutionary History of Melanism in North American Gray Wolves',
        venue: 'Science 323(5919): 1339–1343',
        note: 'Domestic Dog → Wild Wolf black coat CBD103 introgression',
        url: 'https://doi.org/10.1126/science.1165448',
      },
    ],
  },

  '/data/vertebrates.fractal.json': {
    overview: 'Time-calibrated phylogeny of 59,190 living vertebrate species combining NCBI Taxonomy, TimeTree divergence dates, and enriched common names.',
    citations: [
      {
        authors: 'Kumar et al.',
        year: '2022',
        title: 'TimeTree 5: An Expanded Resource for Species Divergence Times',
        venue: 'Molecular Biology and Evolution 39(8): msac174',
        url: 'https://timetree.org',
      },
      {
        authors: 'Schoch et al.',
        year: '2020',
        title: 'NCBI Taxonomy: a comprehensive update on curation, resources and tools',
        venue: 'Database 2020: baaa062',
        url: 'https://www.ncbi.nlm.nih.gov/taxonomy',
      },
    ],
  },

  'api:opentree': {
    overview: 'Live-streamed synthetic Tree of Life covering ~2.38 million named taxa directly from the Open Tree of Life REST API.',
    citations: [
      {
        authors: 'Hinchliff et al.',
        year: '2015',
        title: 'Synthesis of phylogeny and taxonomy into a comprehensive tree of life',
        venue: 'PNAS 112(41): 12764–12769',
        url: 'https://tree.opentreeoflife.org',
      },
    ],
  },

  '/data/mammals.fractal.json': {
    overview: '5,911 living and recently extinct mammal species from the VertLife node-dated molecular consensus phylogeny with branch support scores.',
    citations: [
      {
        authors: 'Upham, Esselstyn & Jetz',
        year: '2019',
        title: 'Inferring the mammal tree: Species-level sets of phylogenies for questions in ecology, evolution, and conservation',
        venue: 'PLOS Biology 17(12): e3000494',
        url: 'https://doi.org/10.1371/journal.pbio.3000494',
      },
    ],
  },

  '/data/hominins.fractal.json': {
    overview: 'Fossil hominins and ape relatives spanning 22 million years of primate and human evolution.',
    citations: [
      {
        authors: 'Wood & Boyle',
        year: '2016',
        title: 'Hominin taxic diversity: Fact or fantasy?',
        venue: 'American Journal of Physical Anthropology 159: S37–S78',
        url: 'https://doi.org/10.1002/ajpa.22902',
      },
    ],
  },

  '/data/dinosaurs.fractal.json': {
    overview: '1,499 Mesozoic dinosaur genera from the Paleobiology Database (PBDB) following the classic Seeley (1887) / Langer et al. (2017) Saurischia–Ornithischia split.',
    citations: [
      {
        authors: 'Seeley (1887) & Langer et al. (2017)',
        year: '2017',
        title: 'Untangling the dinosaur family tree',
        venue: 'Nature 551: E1–E3',
        url: 'https://doi.org/10.1038/nature24011',
      },
      {
        authors: 'Paleobiology Database (PBDB)',
        year: '2024',
        title: 'Mesozoic Dinosauria taxonomic & stratigraphic occurrences',
        venue: 'paleobiodb.org',
        url: 'https://paleobiodb.org',
      },
    ],
  },

  '/data/dinosaurs-ornithoscelida.fractal.json': {
    overview: '1,499 Mesozoic dinosaur genera from PBDB rearranged under the Baron, Norman & Barrett (2017) Ornithoscelida hypothesis.',
    citations: [
      {
        authors: 'Baron, Norman & Barrett',
        year: '2017',
        title: 'A new hypothesis of dinosaur relationships and early dinosaur evolution',
        venue: 'Nature 543: 501–506',
        url: 'https://doi.org/10.1038/nature21700',
      },
      {
        authors: 'Paleobiology Database (PBDB)',
        year: '2024',
        title: 'Mesozoic Dinosauria taxonomic & stratigraphic occurrences',
        venue: 'paleobiodb.org',
        url: 'https://paleobiodb.org',
      },
    ],
  },

  '/data/pterosaurs.fractal.json': {
    overview: '223 Mesozoic flying reptile genera compiled from the Paleobiology Database (PBDB).',
    citations: [
      {
        authors: 'Paleobiology Database (PBDB)',
        year: '2024',
        title: 'Pterosauria taxonomic & stratigraphic dataset',
        venue: 'paleobiodb.org',
        url: 'https://paleobiodb.org',
      },
    ],
  },

  '/data/trilobites.fractal.json': {
    overview: '3,477 Paleozoic marine arthropod genera compiled from the Paleobiology Database (PBDB).',
    citations: [
      {
        authors: 'Paleobiology Database (PBDB)',
        year: '2024',
        title: 'Trilobita taxonomic & stratigraphic dataset',
        venue: 'paleobiodb.org',
        url: 'https://paleobiodb.org',
      },
    ],
  },

  '/data/cenozoic-megafauna.fractal.json': {
    overview: 'True cladistic phylogeny of 85 iconic extinct Cenozoic giants across mammals, birds, and reptiles.',
    citations: [
      {
        authors: 'Paleobiology Database (PBDB) & TimeTree',
        year: '2024',
        title: 'Cenozoic fossil mammal, bird, and reptile divergence synthesis',
        venue: 'paleobiodb.org',
        url: 'https://paleobiodb.org',
      },
    ],
  },

  '/data/dog-breeds.fractal.json': {
    overview: 'Genomic cladogram of 179 modern dog breeds grouped into 23 clades from whole-genome SNP analyses.',
    citations: [
      {
        authors: 'Parker et al.',
        year: '2017',
        title: 'Genomic Analyses Reveal the Influence of Geographic Origin, Migration, and Hybridization on Modern Dog Breed Development',
        venue: 'Cell Reports 19(4): 697–708',
        url: 'https://doi.org/10.1016/j.celrep.2017.03.079',
      },
    ],
  },

  '/data/beer-yeasts.fractal.json': {
    overview: 'Whole-genome phylogeny of 52 domesticated industrial ale, lager, wine, and sake Saccharomyces strains.',
    citations: [
      {
        authors: 'Gallone et al.',
        year: '2016',
        title: 'Domestication and Divergence of Saccharomyces cerevisiae Beer Yeasts',
        venue: 'Cell 166(6): 1397–1410',
        url: 'https://doi.org/10.1016/j.cell.2016.08.020',
      },
    ],
  },

  '/data/citrus.fractal.json': {
    overview: 'Genomic phylogeny of 50 wild citrus species, cultivars, and ancestral hybrid lineages.',
    citations: [
      {
        authors: 'Wu et al.',
        year: '2018',
        title: 'Genomics of the origin and evolution of Citrus',
        venue: 'Nature 554: 311–316',
        url: 'https://doi.org/10.1038/nature25447',
      },
    ],
  },

  '/data/languages-glottolog.fractal.json': {
    overview: '7,913 world languages organized into genealogical families and subfamilies from Glottolog.',
    citations: [
      {
        authors: 'Hammarström, Forkel, Haspelmath & Bank',
        year: '2024',
        title: 'Glottolog 5.0',
        venue: 'Max Planck Institute for Evolutionary Anthropology',
        url: 'https://glottolog.org',
      },
    ],
  },

  '/data/languages-zipping.fractal.json': {
    overview: 'Language similarity tree constructed using zlib relative-entropy compression distances on parallel texts.',
    citations: [
      {
        authors: 'Benedetto, Caglioti & Loreto',
        year: '2002',
        title: 'Language Trees and Zipping',
        venue: 'Physical Review Letters 88(4): 048702',
        url: 'https://doi.org/10.1103/PhysRevLett.88.048702',
      },
    ],
  },

  '/data/etymology-pie.fractal.json': {
    overview: '817 English words traced back to reconstructed Proto-Indo-European (PIE) roots and cognates.',
    citations: [
      {
        authors: 'Wiktionary & Pokorny / Watkins PIE Lexicon',
        year: '2024',
        title: 'Indo-European etymological root database',
        venue: 'en.wiktionary.org',
        url: 'https://en.wiktionary.org/wiki/Category:Proto-Indo-European_roots',
      },
    ],
  },

  '/data/etymology-world.fractal.json': {
    overview: '45,000 English words traced to ancestral donor languages and historical etymological roots worldwide.',
    citations: [
      {
        authors: 'Wiktionary Etymology Corpus (Kaikki / kaikki.org)',
        year: '2024',
        title: 'Structured English etymology & donor-language graph',
        venue: 'kaikki.org / en.wiktionary.org',
        url: 'https://kaikki.org',
      },
    ],
  },

  '/data/writing-systems.fractal.json': {
    overview: 'Genealogy of 81 human writing systems and alphabets spanning 5,400 years from Proto-Cuneiform and Egyptian Hieroglyphs to modern scripts.',
    citations: [
      {
        authors: 'Daniels & Bright',
        year: '1996',
        title: 'The World’s Writing Systems',
        venue: 'Oxford University Press',
      },
      {
        authors: 'Unicode Consortium (ISO 15924)',
        year: '2024',
        title: 'Script lineage & historical classification',
        venue: 'unicode.org',
        url: 'https://unicode.org/iso15924/',
      },
    ],
  },
};

export interface ReadingLink {
  label: string;
  url: string;
  kind: 'paper' | 'wiki' | 'google';
}

interface CuratedTopicMatch {
  pattern: RegExp;
  wikiTitle?: string;
  paperLabel?: string;
  paperUrl?: string;
}

const CURATED_EVENT_LINKS: CuratedTopicMatch[] = [
  { pattern: /\barc memory\b|\bty3\/gypsy\b/i, wikiTitle: 'Activity-regulated_cytoskeleton-associated_protein', paperLabel: 'Pastuzyn et al. 2018 (Cell)', paperUrl: 'https://doi.org/10.1016/j.cell.2017.12.024' },
  { pattern: /\brag1\b|\btransib\b/i, wikiTitle: 'V(D)J_recombination', paperLabel: 'Kapitonov & Jurka 2005 (PLOS Biol)', paperUrl: 'https://doi.org/10.1371/journal.pbio.0030181' },
  { pattern: /\bpeg10\b|\bsushi-ichi\b/i, wikiTitle: 'PEG10', paperLabel: 'Ono et al. 2006 (Nature Genet)', paperUrl: 'https://doi.org/10.1038/ng1699' },
  { pattern: /\bsyncytin-1\b|\bherv-w\b/i, wikiTitle: 'Syncytin-1', paperLabel: 'Mi et al. 2000 (Nature)', paperUrl: 'https://doi.org/10.1038/35001608' },
  { pattern: /\bsyncytin-2\b|\bherv-frd\b/i, wikiTitle: 'HERV-FRD', paperLabel: 'Blaise et al. 2003 (PNAS)', paperUrl: 'https://doi.org/10.1073/pnas.2132646100' },
  { pattern: /\bmer41\b/i, wikiTitle: 'Endogenous_retrovirus', paperLabel: 'Chuong et al. 2016 (Science)', paperUrl: 'https://doi.org/10.1126/science.aad5497' },
  { pattern: /\bamy1\b|\bherv-e\b/i, wikiTitle: 'Salivary_amylase', paperLabel: 'Samuelson et al. 1990 (Mol Cell Biol)', paperUrl: 'https://doi.org/10.1128/mcb.10.6.2513-2520.1990' },
  { pattern: /\bherv-k\b/i, wikiTitle: 'Human_endogenous_retrovirus_K', paperLabel: 'Grow et al. 2015 (Nature)', paperUrl: 'https://doi.org/10.1038/nature14308' },
  { pattern: /\bherv-h\b/i, wikiTitle: 'Endogenous_retrovirus', paperLabel: 'Zhang et al. 2019 (Nature Genet)', paperUrl: 'https://doi.org/10.1038/s41588-019-0479-7' },
  { pattern: /\bthe1b\b|\bbirth-clock\b/i, wikiTitle: 'Corticotropin-releasing_hormone', paperLabel: 'Dunn-Fletcher et al. 2018 (PLOS Biol)', paperUrl: 'https://doi.org/10.1371/journal.pbio.2006337' },
  { pattern: /\baluy-tbxt\b|\btail loss\b/i, wikiTitle: 'Alu_element', paperLabel: 'Xia et al. 2024 (Nature)', paperUrl: 'https://doi.org/10.1038/s41586-024-07095-8' },
  { pattern: /\berv9\b|\bgtap63\b/i, wikiTitle: 'TP63', paperLabel: 'Beyer et al. 2011 (PNAS)', paperUrl: 'https://doi.org/10.1073/pnas.1016201108' },
  { pattern: /\bsyncytin-a\b|\bsyncytin-b\b/i, wikiTitle: 'Syncytin', paperLabel: 'Dupressoir et al. 2005 (PNAS)', paperUrl: 'https://doi.org/10.1073/pnas.0406509102' },
  { pattern: /\bsyncytin-ory1\b/i, wikiTitle: 'Syncytin', paperLabel: 'Heidmann et al. 2009 (PNAS)', paperUrl: 'https://doi.org/10.1073/pnas.0906423106' },
  { pattern: /\bsyncytin-car1\b/i, wikiTitle: 'Syncytin', paperLabel: 'Cornelis et al. 2012 (PNAS)', paperUrl: 'https://doi.org/10.1073/pnas.1119415109' },
  { pattern: /\bsyncytin-rum1\b/i, wikiTitle: 'Syncytin', paperLabel: 'Cornelis et al. 2013 (PNAS)', paperUrl: 'https://doi.org/10.1073/pnas.1219415110' },
  { pattern: /\bsyncytin-ten1\b/i, wikiTitle: 'Syncytin', paperLabel: 'Cornelis et al. 2014 (PNAS)', paperUrl: 'https://doi.org/10.1073/pnas.1412268111' },
  { pattern: /\bsyncytin-mab1\b/i, wikiTitle: 'Mabuya', paperLabel: 'Cornelis et al. 2017 (PNAS)', paperUrl: 'https://doi.org/10.1073/pnas.1714590114' },
  { pattern: /\benjsrv\b/i, wikiTitle: 'Jaagsiekte_sheep_retrovirus', paperLabel: 'Arnaud et al. 2007 (PLOS Pathog)', paperUrl: 'https://doi.org/10.1371/journal.ppat.0030170' },
  { pattern: /\bkorv\b|koala retrovirus/i, wikiTitle: 'Koala_retrovirus', paperLabel: 'Tarlinton et al. 2006 (Nature)', paperUrl: 'https://doi.org/10.1038/nature04841' },
  { pattern: /\bhiv-1\b/i, wikiTitle: 'HIV-1', paperLabel: 'Sharp & Hahn 2011 (CSH Perspect Med)', paperUrl: 'https://doi.org/10.1101/cshperspect.a006841' },
  { pattern: /\bsivcpz\b|\bsiv\b|simian immunodeficiency/i, wikiTitle: 'Simian_immunodeficiency_virus', paperLabel: 'Keele et al. 2006 (Science)', paperUrl: 'https://doi.org/10.1126/science.1126531' },
  { pattern: /\bfiv\b|feline immunodeficiency/i, wikiTitle: 'Feline_immunodeficiency_virus', paperLabel: 'Troyer et al. 2005 (J Virol)', paperUrl: 'https://doi.org/10.1128/JVI.79.13.8282-8294.2005' },
  { pattern: /\bhtlv-1\b|human t-lymphotropic/i, wikiTitle: 'Human_T-lymphotropic_virus_1', paperLabel: 'Poiesz et al. 1980 (PNAS)', paperUrl: 'https://doi.org/10.1073/pnas.77.12.7415' },
  { pattern: /\brous sarcoma\b|\brsv\b/i, wikiTitle: 'Rous_sarcoma_virus', paperLabel: 'Rous 1911 (J Exp Med)', paperUrl: 'https://doi.org/10.1084/jem.13.4.397' },
  { pattern: /\bmurine leukemia\b|\bmlv\b/i, wikiTitle: 'Murine_leukemia_virus' },
  { pattern: /\bmmtv\b|mouse mammary tumor/i, wikiTitle: 'Mouse_mammary_tumor_virus' },
  { pattern: /\bfoamy virus\b|\bsfv\b|spumaretrovir/i, wikiTitle: 'Spumaretrovirinae', paperLabel: 'Aiewsakun & Katzourakis 2017 (Nat Comms)', paperUrl: 'https://doi.org/10.1038/ncomms13954' },
  { pattern: /\bcauliflower mosaic\b|\bcamv\b/i, wikiTitle: 'Cauliflower_mosaic_virus' },
  { pattern: /\bhepatitis b\b|\bhbv\b|hepadnavir/i, wikiTitle: 'Hepatitis_B_virus' },
  { pattern: /\brevtraviricetes\b|\bortervirales\b|\bretroviridae\b/i, wikiTitle: 'Retrovirus' },
  { pattern: /\bmitochondria\b/i, wikiTitle: 'Symbiogenesis', paperLabel: 'Imachi et al. 2020 (Nature)', paperUrl: 'https://doi.org/10.1038/s41586-019-1916-6' },
  { pattern: /\bchloroplast\b|\bsecondary red-algal plastid\b/i, wikiTitle: 'Symbiogenesis', paperLabel: 'Archibald 2015 (Curr Biol)', paperUrl: 'https://doi.org/10.1016/j.cub.2015.07.055' },
  { pattern: /\bbovb\b/i, wikiTitle: 'Horizontal_gene_transfer', paperLabel: 'Walsh et al. 2013 (PNAS)', paperUrl: 'https://doi.org/10.1073/pnas.1205856110' },
  { pattern: /\bspace invaders\b|\bspin\b/i, wikiTitle: 'Horizontal_gene_transfer', paperLabel: 'Pace et al. 2008 (PNAS)', paperUrl: 'https://doi.org/10.1073/pnas.0806548105' },
  { pattern: /\bdiatoms?\b/i, wikiTitle: 'Phaeodactylum_tricornutum', paperLabel: 'Bowler et al. 2008 (Nature)', paperUrl: 'https://doi.org/10.1038/nature07410' },
  { pattern: /\bepas1\b|tibetan/i, wikiTitle: 'EPAS1', paperLabel: 'Huerta-Sánchez et al. 2014 (Nature)', paperUrl: 'https://doi.org/10.1038/nature13408' },
  { pattern: /\bdenny\b/i, wikiTitle: 'Denny_(hybrid_hominin)', paperLabel: 'Slon et al. 2018 (Nature)', paperUrl: 'https://doi.org/10.1038/s41586-018-0455-x' },
  { pattern: /\bafrican ghost\b|ghost archaic/i, wikiTitle: 'Archaic_human_admixture_with_modern_humans', paperLabel: 'Durvasula & Sankararaman 2020', paperUrl: 'https://doi.org/10.1126/sciadv.aax5097' },
  { pattern: /\bneanderthal\b/i, wikiTitle: 'Interbreeding_between_archaic_and_modern_humans', paperLabel: 'Green et al. 2010 (Science)', paperUrl: 'https://doi.org/10.1126/science.1188021' },
  { pattern: /\bdenisov/i, wikiTitle: 'Denisovan', paperLabel: 'Reich et al. 2010 (Nature)', paperUrl: 'https://doi.org/10.1038/nature09710' },
  { pattern: /\bbonobo\b.*\bchimp/i, wikiTitle: 'Bonobo', paperLabel: 'de Manuel et al. 2016 (Science)', paperUrl: 'https://doi.org/10.1126/science.aag2602' },
  { pattern: /\b1r\b|\b2r\b.*vertebrate/i, wikiTitle: '2R_hypothesis', paperLabel: 'Dehal & Boore 2005 (PLOS Biol)', paperUrl: 'https://doi.org/10.1371/journal.pbio.0030314' },
  { pattern: /\b3r\b.*teleost/i, wikiTitle: 'Teleost', paperLabel: 'Jaillon et al. 2004 (Nature)', paperUrl: 'https://doi.org/10.1038/nature03025' },
  { pattern: /\b4r\b.*salmon/i, wikiTitle: 'Atlantic_salmon', paperLabel: 'Lien et al. 2016 (Nature)', paperUrl: 'https://doi.org/10.1038/nature17164' },
  { pattern: /\bxenopus\b/i, wikiTitle: 'African_clawed_frog', paperLabel: 'Session et al. 2016 (Nature)', paperUrl: 'https://doi.org/10.1038/nature19840' },
  { pattern: /\bviscacha rat\b/i, wikiTitle: 'Plains_viscacha_rat', paperLabel: 'Gallardo et al. 1999 (Nature)', paperUrl: 'https://doi.org/10.1038/43815' },
  { pattern: /\bflowering plant wgd|angiosperm/i, wikiTitle: 'Paleopolyploidy', paperLabel: 'Jiao et al. 2011 (Nature)', paperUrl: 'https://doi.org/10.1038/nature09916' },
  { pattern: /\byeast hybrid wgd|baker's yeast/i, wikiTitle: 'Saccharomyces_cerevisiae', paperLabel: 'Wolfe & Shields 1997 (Nature)', paperUrl: 'https://doi.org/10.1038/42711' },
  { pattern: /\blager yeast|eubayanus/i, wikiTitle: 'Saccharomyces_pastorianus', paperLabel: 'Libkind et al. 2011 (PNAS)', paperUrl: 'https://doi.org/10.1073/pnas.1105430108' },
  { pattern: /\bbread wheat|goatgrass|a-genome wheat|b-genome|d-genome/i, wikiTitle: 'Common_wheat', paperLabel: 'IWGSC 2018 (Science)', paperUrl: 'https://doi.org/10.1126/science.aar7191' },
  { pattern: /\bcanola|rapeseed|triangle of u|brassica/i, wikiTitle: 'Triangle_of_U', paperLabel: 'Chalhoub et al. 2014 (Science)', paperUrl: 'https://doi.org/10.1126/science.1253435' },
  { pattern: /\barabica coffee|eugenioides/i, wikiTitle: 'Coffea_arabica', paperLabel: 'Salojärvi et al. 2024 (Nature Genet)', paperUrl: 'https://doi.org/10.1038/s41588-024-01695-w' },
  { pattern: /\bsweet orange|grapefruit|lemon|key lime|pomelo|citron|bitter orange|micrantha/i, wikiTitle: 'Citrus_taxonomy', paperLabel: 'Wu et al. 2018 (Nature)', paperUrl: 'https://doi.org/10.1038/nature25447' },
  { pattern: /\bheliconius|optix|heurippa|timareta/i, wikiTitle: 'Heliconius', paperLabel: 'Edelman et al. 2019 (Science)', paperUrl: 'https://doi.org/10.1126/science.aaw2090' },
  { pattern: /\bcichlid|victoria/i, wikiTitle: 'Lake_Victoria_cichlids', paperLabel: 'Meier et al. 2017 (Nature Comms)', paperUrl: 'https://doi.org/10.1038/ncomms14363' },
  { pattern: /\blion|jaguar|snow leopard|panthera|big-cat/i, wikiTitle: 'Panthera', paperLabel: 'Figueiró et al. 2017 (Sci Adv)', paperUrl: 'https://doi.org/10.1126/sciadv.1700299' },
  { pattern: /\bblack coat|cbd103/i, wikiTitle: 'Black_wolf', paperLabel: 'Anderson et al. 2009 (Science)', paperUrl: 'https://doi.org/10.1126/science.1165448' },
  { pattern: /\bred wolf|coyote/i, wikiTitle: 'Red_wolf', paperLabel: 'vonHoldt et al. 2016 (Sci Adv)', paperUrl: 'https://doi.org/10.1126/sciadv.1501714' },
  { pattern: /\bpolar.*brown bear/i, wikiTitle: 'Grizzly–polar_bear_hybrid', paperLabel: 'Cahill et al. 2015 (Mol Ecol)', paperUrl: 'https://doi.org/10.1111/mec.13038' },
  { pattern: /\bfinch|alx1/i, wikiTitle: "Darwin's_finches", paperLabel: 'Lamichhaney et al. 2015 (Nature)', paperUrl: 'https://doi.org/10.1038/nature14181' },
  { pattern: /\bhomininae|human.*gorilla.*chimp/i, wikiTitle: 'Incomplete_lineage_sorting', paperLabel: 'Scally et al. 2012 (Nature)', paperUrl: 'https://doi.org/10.1038/nature10842' },
  { pattern: /\bneoaves|telluraves|k-pg/i, wikiTitle: 'Neoaves', paperLabel: 'Stiller et al. 2024 (Nature)', paperUrl: 'https://doi.org/10.1038/s41586-024-07323-1' },
  { pattern: /\bplacentalia|laurasiatheria|zoonomia/i, wikiTitle: 'Placentalia', paperLabel: 'Foley et al. 2023 (Science)', paperUrl: 'https://doi.org/10.1126/science.abl8189' },
  { pattern: /\bmetazoa|ctenophora|porifera/i, wikiTitle: 'Ctenophora', paperLabel: 'Schultz et al. 2023 (Nature)', paperUrl: 'https://doi.org/10.1038/s41586-023-05936-6' },
];

/**
 * Builds direct Further Reading links (peer-reviewed paper DOI, Wikipedia article,
 * and pre-filled Google Search) for any clicked reticulation vine, WGD burl, or ILS filament.
 */
export function getEventReadingLinks(
  label: string,
  summary: string,
  fallbackKindTerm: string,
): ReadingLink[] {
  const haystack = `${label} ${summary}`;
  const links: ReadingLink[] = [];

  for (const entry of [...REGISTRY_EVENT_LINKS, ...CURATED_EVENT_LINKS]) {
    if (entry.pattern.test(haystack)) {
      if (entry.paperUrl && entry.paperLabel) {
        links.push({ label: `📄 ${entry.paperLabel}`, url: entry.paperUrl, kind: 'paper' });
      }
      if (entry.wikiTitle) {
        links.push({
          label: '📖 Wikipedia',
          url: `https://en.wikipedia.org/wiki/${entry.wikiTitle}`,
          kind: 'wiki',
        });
      }
      break;
    }
  }

  // Clean query for Google Search (strip age/percent parentheses like "(~28 Ma)" or "(~2% DNA)")
  const cleanLabel = label
    .replace(/\([^)]*\d+\s*(?:Ma|Ga|ka|%|yrs?)[^)]*\)/gi, '')
    .replace(/[·→×]/g, ' ')
    .replace(/\s+/g, ' ')
    .trim();
  const query = `${cleanLabel} ${fallbackKindTerm}`.trim();
  links.push({
    label: '🔍 Search Google',
    url: `https://www.google.com/search?q=${encodeURIComponent(query)}`,
    kind: 'google',
  });

  return links;
}

export function getDatasetSources(
  datasetUrl: string,
  fallbackTitle?: string,
  fallbackSource?: string,
): DatasetSourceBundle {
  const exact = DATASET_SOURCES[datasetUrl];
  const extra = REGISTRY_DATASET_CITATIONS[datasetUrl] ?? [];
  if (exact) {
    if (extra.length === 0) return exact;
    const seenUrls = new Set(exact.citations.map((c) => (c.url ?? '').toLowerCase()));
    const merged = [
      ...extra.filter((c) => !c.url || !seenUrls.has(c.url.toLowerCase())),
      ...exact.citations,
    ];
    return { overview: exact.overview, citations: merged };
  }
  if (extra.length > 0) {
    return {
      overview: fallbackSource || `Tree loaded from ${fallbackTitle || datasetUrl}.`,
      citations: extra,
    };
  }
  return {
    overview: fallbackSource || `Tree loaded from ${fallbackTitle || datasetUrl}.`,
    citations: [
      {
        authors: 'Uploaded / Standard Dataset',
        year: '—',
        title: fallbackTitle || datasetUrl,
        venue: fallbackSource || 'PhyloXML / Newick tree input',
      },
    ],
  };
}
