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

  for (const entry of CURATED_EVENT_LINKS) {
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
  if (exact) return exact;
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
