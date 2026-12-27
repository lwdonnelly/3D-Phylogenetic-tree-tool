import * as THREE from 'three';

export type AncestorAvatarId =
  | 'ant'
  | 'bear'
  | 'cat'
  | 'dog'
  | 'whale'
  | 'seal'
  | 'hoofed'
  | 'elephant'
  | 'bat'
  | 'ape'
  | 'primate'
  | 'rabbit'
  | 'rodent'
  | 'marsupial'
  | 'platypus'
  | 'mammal'
  | 'penguin'
  | 'bird'
  | 'dinosaur'
  | 'sauropod'
  | 'ceratopsian'
  | 'stegosaur'
  | 'ankylosaur'
  | 'hadrosaur'
  | 'pterosaur'
  | 'croc'
  | 'turtle'
  | 'snake'
  | 'lizard'
  | 'frog'
  | 'salamander'
  | 'ray'
  | 'shark'
  | 'fish'
  | 'octopus'
  | 'trilobite'
  | 'spider'
  | 'crustacean'
  | 'butterfly'
  | 'worm'
  | 'starfish'
  | 'jellyfish'
  | 'mushroom'
  | 'plant'
  | 'microbe';

export interface AncestorAvatarInfo {
  id: AncestorAvatarId;
  emoji: string;
  label: string;
  matchedClade: string | null;
}

export interface AncestorAvatarVisual {
  id: AncestorAvatarId;
  root: THREE.Group;
  bodyGroup: THREE.Group;
  animate: (gaitPhase: number, elapsed: number, isMoving: boolean) => void;
  dispose: () => void;
}

interface CladeRule {
  id: AncestorAvatarId;
  emoji: string;
  label: string;
  /** Exact normalized clade/genus names (lowercase). */
  exact: string[];
  /** Substring keywords matched against common/scientific names as fallback. */
  keywords?: string[];
}

const AVATAR_META: Record<AncestorAvatarId, { emoji: string; label: string }> = {
  ant: { emoji: '🐜', label: 'Ant' },
  bear: { emoji: '🐻', label: 'Bear' },
  cat: { emoji: '🦁', label: 'Felid' },
  dog: { emoji: '🐺', label: 'Canid' },
  whale: { emoji: '🐋', label: 'Cetacean' },
  seal: { emoji: '🦭', label: 'Pinniped' },
  hoofed: { emoji: '🦌', label: 'Ungulate' },
  elephant: { emoji: '🐘', label: 'Proboscidean' },
  bat: { emoji: '🦇', label: 'Bat' },
  ape: { emoji: '🦍', label: 'Great Ape' },
  primate: { emoji: '🐒', label: 'Primate' },
  rabbit: { emoji: '🐇', label: 'Lagomorph' },
  rodent: { emoji: '🐿️', label: 'Rodent' },
  marsupial: { emoji: '🦘', label: 'Marsupial' },
  platypus: { emoji: '🦆', label: 'Monotreme' },
  mammal: { emoji: '🦡', label: 'Early Mammal' },
  penguin: { emoji: '🐧', label: 'Penguin' },
  bird: { emoji: '🐦', label: 'Ancestral Bird' },
  dinosaur: { emoji: '🦖', label: 'Theropod Dinosaur' },
  sauropod: { emoji: '🦕', label: 'Sauropod' },
  ceratopsian: { emoji: '🦏', label: 'Ceratopsian' },
  stegosaur: { emoji: '🦕', label: 'Stegosaur' },
  ankylosaur: { emoji: '🛡️', label: 'Ankylosaur' },
  hadrosaur: { emoji: '🦆', label: 'Hadrosaur' },
  pterosaur: { emoji: '🪽', label: 'Pterosaur' },
  croc: { emoji: '🐊', label: 'Crocodilian' },
  turtle: { emoji: '🐢', label: 'Turtle' },
  snake: { emoji: '🐍', label: 'Serpent' },
  lizard: { emoji: '🦎', label: 'Ancestral Reptile' },
  frog: { emoji: '🐸', label: 'Frog' },
  salamander: { emoji: '🦎', label: 'Early Tetrapod' },
  ray: { emoji: '🌊', label: 'Ray' },
  shark: { emoji: '🦈', label: 'Ancestral Shark' },
  fish: { emoji: '🐟', label: 'Ancestral Fish' },
  octopus: { emoji: '🐙', label: 'Mollusk' },
  trilobite: { emoji: '🪲', label: 'Trilobite' },
  spider: { emoji: '🕷️', label: 'Arachnid' },
  crustacean: { emoji: '🦞', label: 'Crustacean' },
  butterfly: { emoji: '🦋', label: 'Butterfly' },
  worm: { emoji: '🪱', label: 'Worm' },
  starfish: { emoji: '⭐', label: 'Echinoderm' },
  jellyfish: { emoji: '🪼', label: 'Early Metazoan' },
  mushroom: { emoji: '🍄', label: 'Fungus' },
  plant: { emoji: '🌿', label: 'Plant Ancestor' },
  microbe: { emoji: '🦠', label: 'LUCA / Microbe' },
};

/**
 * Ordered taxonomy mapping rules. `resolveAncestorAvatar` walks the branch's
 * lineage from the current clade upward to root and picks the most specific match!
 */
const CLADE_RULES: CladeRule[] = [
  // --- Specific Mammal Families & Orders ---
  {
    id: 'bear',
    emoji: '🐻',
    label: 'Bear',
    exact: ['ursidae', 'ursus', 'ailuropoda', 'tremarctos', 'helarctos', 'melursus', 'ursoidea', 'tremarctinae', 'ursinae', 'arctodus', 'arctotherium'],
    keywords: ['bear', 'panda', 'grizzly', 'polar bear'],
  },
  {
    id: 'cat',
    emoji: '🦁',
    label: 'Felid',
    exact: [
      'felidae',
      'feliformia',
      'panthera',
      'felis',
      'lynx',
      'acinonyx',
      'puma',
      'leopardus',
      'neofelis',
      'feloidea',
      'hyaenidae',
      'viverridae',
      'herpestidae',
      'machairodontinae',
      'smilodon',
      'homotherium',
      'nimravidae',
      'barbourofelis',
      'hoplophoneus',
      'pantherinae',
      'pachycrocuta',
    ],
    keywords: ['lion', 'tiger', 'leopard', 'cheetah', 'jaguar', 'cougar', 'lynx', 'cat', 'hyena', 'saber-tooth', 'sabertooth'],
  },
  {
    id: 'seal',
    emoji: '🦭',
    label: 'Pinniped',
    exact: ['pinnipedia', 'phocidae', 'otariidae', 'odobenidae', 'phoca', 'zalophus', 'odobenus'],
    keywords: ['seal', 'sea lion', 'walrus'],
  },
  {
    id: 'dog',
    emoji: '🐺',
    label: 'Canid',
    exact: [
      'canidae',
      'canis',
      'vulpes',
      'lycaon',
      'cuon',
      'nyctereutes',
      'caniformia',
      'mustelidae',
      'procyonidae',
      'mephitidae',
      'ailuridae',
      'canis lupus familiaris',
      'aenocyon',
      'epicyon',
      'borophaginae',
      'caninae',
      'amphicyonidae',
      'amphicyon',
    ],
    keywords: [
      'wolf',
      'fox',
      'dog',
      'coyote',
      'jackal',
      'dingo',
      'otter',
      'weasel',
      'raccoon',
      'badger',
      'retriever',
      'shepherd',
      'terrier',
      'hound',
      'spaniel',
      'poodle',
      'bulldog',
      'husky',
      'spitz',
      'mastiff',
      'collie',
      'corgi',
      'beagle',
      'dachshund',
      'chihuahua',
      'shiba',
      'akita',
    ],
  },
  {
    id: 'whale',
    emoji: '🐋',
    label: 'Cetacean',
    exact: [
      'cetacea',
      'whippomorpha',
      'odontoceti',
      'mysticeti',
      'delphinidae',
      'balaenopteridae',
      'balaenidae',
      'physeteridae',
      'physeteroidea',
      'phocoenidae',
      'ziphiidae',
      'monodontidae',
      'orca',
      'orcinus',
      'tursiops',
      'megaptera',
      'balaenoptera',
      'physeter',
      'basilosaurus',
      'dorudon',
      'ambulocetus',
      'pakicetus',
      'livyatan',
      'pakicetidae',
      'ambulocetidae',
      'basilosauridae',
      'pelagiceti',
      'neoceti',
    ],
    keywords: ['whale', 'dolphin', 'porpoise', 'orca', 'narwhal', 'beluga'],
  },
  {
    id: 'elephant',
    emoji: '🐘',
    label: 'Proboscidean',
    exact: [
      'proboscidea',
      'elephantidae',
      'elephas',
      'loxodonta',
      'tethytheria',
      'paenungulata',
      'sirenia',
      'mammuthus',
      'mammut',
      'deinotherium',
      'gomphotherium',
      'palaeoloxodon',
      'stegodon',
      'platybelodon',
      'moeritherium',
      'moeritheriidae',
      'deinotheriidae',
      'mammutidae',
      'gomphotheriidae',
      'elephantiformes',
      'cuvieronius',
      'embrithopoda',
      'arsinoitheriidae',
      'arsinoitherium',
      'hydrodamalis',
      'dugongidae',
    ],
    keywords: ['elephant', 'mammoth', 'mastodon'],
  },
  {
    id: 'hoofed',
    emoji: '🦌',
    label: 'Ungulate',
    exact: [
      'artiodactyla',
      'cetartiodactyla',
      'ruminantia',
      'cervidae',
      'bovidae',
      'equidae',
      'perissodactyla',
      'suidae',
      'tayassuidae',
      'camelidae',
      'giraffidae',
      'hippopotamidae',
      'rhinocerotidae',
      'tapiridae',
      'antilocapridae',
      'cervus',
      'bos',
      'equus',
      'ovis',
      'capra',
      'giraffa',
      'camelus',
      'sus',
      'hippopotamus',
      'paraceratherium',
      'elasmotherium',
      'megaloceros',
      'chalicotherium',
      'brontotheriidae',
      'megacerops',
      'entelodontidae',
      'daeodon',
      'macrauchenia',
      'toxodon',
      'andrewsarchus',
      'andrewsarchidae',
      'uintatherium',
      'uintatheriidae',
      'dinocerata',
      'euungulata',
      'panperissodactyla',
      'meridiungulata',
      'notoungulata',
      'litopterna',
      'paraceratheriidae',
      'chalicotheriidae',
      'coelodonta',
      'titanotylopus',
      'sivatherium',
      'bison',
      'tylopoda',
      'pecora',
      'cetancodontamorpha',
    ],
    keywords: [
      'deer',
      'elk',
      'moose',
      'horse',
      'zebra',
      'cow',
      'bison',
      'buffalo',
      'giraffe',
      'camel',
      'sheep',
      'goat',
      'antelope',
      'gazelle',
      'pig',
      'boar',
      'rhino',
      'hippo',
      'tapir',
    ],
  },
  {
    id: 'bat',
    emoji: '🦇',
    label: 'Bat',
    exact: [
      'chiroptera',
      'pteropodidae',
      'vespertilionidae',
      'phyllostomidae',
      'rhinolophidae',
      'molossidae',
      'yangochiroptera',
      'yinpterochiroptera',
      'microchiroptera',
      'megachiroptera',
    ],
    keywords: ['bat', 'flying fox'],
  },
  {
    id: 'ape',
    emoji: '🦍',
    label: 'Great Ape',
    exact: [
      'hominidae',
      'hominoidea',
      'homininae',
      'hominini',
      'hominina',
      'homo',
      'pan',
      'gorilla',
      'pongo',
      'hylobatidae',
      'australopithecus',
      'paranthropus',
      'ardipithecus',
      'sahelanthropus',
      'orrorin',
      'proconsul',
      'kenyanthropus',
      'dryopithecus',
      'gigantopithecus',
      'sivapithecus',
    ],
    keywords: ['human', 'chimpanzee', 'bonobo', 'gorilla', 'orangutan', 'gibbon', 'ape', 'hominin', 'neanderthal', 'denisovan'],
  },
  {
    id: 'primate',
    emoji: '🐒',
    label: 'Primate',
    exact: [
      'primates',
      'haplorhini',
      'strepsirrhini',
      'simiiformes',
      'catarrhini',
      'platyrrhini',
      'cercopithecidae',
      'cebidae',
      'atelidae',
      'callitrichidae',
      'lemuridae',
      'tarsiidae',
      'lorisidae',
      'galagidae',
      'macaca',
      'papio',
      'lemur',
    ],
    keywords: ['monkey', 'lemur', 'baboon', 'macaque', 'marmoset', 'tamarin', 'tarsier', 'loris'],
  },
  {
    id: 'rabbit',
    emoji: '🐇',
    label: 'Lagomorph',
    exact: ['lagomorpha', 'leporidae', 'ochotonidae', 'oryctolagus', 'lepus', 'sylvilagus'],
    keywords: ['rabbit', 'hare', 'pika', 'bunny'],
  },
  {
    id: 'rodent',
    emoji: '🐿️',
    label: 'Rodent',
    exact: [
      'rodentia',
      'glires',
      'muridae',
      'cricetidae',
      'sciuridae',
      'castoridae',
      'caviidae',
      'hystricomorpha',
      'myomorpha',
      'sciuromorpha',
      'mus',
      'rattus',
      'sciurus',
      'castor',
      'castoroides',
      'castorimorpha',
      'dinomyidae',
      'josephoartigasia',
    ],
    keywords: ['mouse', 'rat', 'squirrel', 'beaver', 'hamster', 'chipmunk', 'porcupine', 'capybara', 'marmot', 'gopher'],
  },
  {
    id: 'marsupial',
    emoji: '🦘',
    label: 'Marsupial',
    exact: [
      'marsupialia',
      'metatheria',
      'diprotodontia',
      'macropodidae',
      'phascolarctidae',
      'vombatidae',
      'didelphimorphia',
      'didelphidae',
      'dasyuromorphia',
      'dasyuridae',
      'macropus',
      'phascolarctos',
      'diprotodon',
      'thylacoleo',
      'thylacinus',
      'procoptodon',
      'thylacosmilus',
      'sparassodonta',
      'thylacosmilidae',
      'borhyaenidae',
      'borhyaena',
      'australidelphia',
      'thylacinidae',
      'vombatiformes',
      'diprotodontidae',
      'thylacoleonidae',
      'palorchestes',
      'macropodiformes',
    ],
    keywords: ['kangaroo', 'wallaby', 'koala', 'wombat', 'opossum', 'possum', 'tasmanian devil', 'thylacine'],
  },
  {
    id: 'platypus',
    emoji: '🦆',
    label: 'Monotreme',
    exact: ['monotremata', 'prototheria', 'ornithorhynchidae', 'tachyglossidae', 'ornithorhynchus', 'tachyglossus'],
    keywords: ['platypus', 'echidna'],
  },
  {
    id: 'mammal',
    emoji: '🦡',
    label: 'Early Mammal',
    exact: [
      'mammalia',
      'theria',
      'eutheria',
      'boreoeutheria',
      'laurasiatheria',
      'euarchontoglires',
      'afrotheria',
      'xenarthra',
      'carnivora',
      'eulipotyphla',
      'soricidae',
      'erinaceidae',
      'talpidae',
      'pholidota',
      'scandentia',
      'dermoptera',
      'synapsida',
      'dasypodidae',
      'bradypodidae',
      'myrmecophagidae',
      'megatherium',
      'glyptodon',
      'doedicurus',
      'mylodon',
      'megatheriidae',
      'megalonychidae',
      'mylodontidae',
      'cingulata',
      'pilosa',
      'folivora',
      'chlamyphoridae',
      'atlantogenata',
      'ferae',
      'hyaenodonta',
      'hyaenodon',
      'simbakubwa',
      'placentalia',
    ],
    keywords: ['shrew', 'hedgehog', 'mole', 'sloth', 'armadillo', 'anteater', 'pangolin', 'glyptodont'],
  },

  // --- Birds, Dinosaurs & Reptiles ---
  {
    id: 'penguin',
    emoji: '🐧',
    label: 'Penguin',
    exact: ['sphenisciformes', 'spheniscidae', 'aptenodytes', 'pygoscelis', 'spheniscus', 'eudyptes', 'anthropornis'],
    keywords: ['penguin'],
  },
  {
    id: 'bird',
    emoji: '🐦',
    label: 'Ancestral Bird',
    exact: [
      'aves',
      'neornithes',
      'neoaves',
      'passeriformes',
      'galloanserae',
      'palaeognathae',
      'accipitriformes',
      'falconiformes',
      'strigiformes',
      'psittaciformes',
      'columbiformes',
      'charadriiformes',
      'anseriformes',
      'galliformes',
      'pelecaniformes',
      'suliformes',
      'piciformes',
      'coraciiformes',
      'apodiformes',
      'struthioniformes',
      'corvidae',
      'anatidae',
      'accipitridae',
      'strigidae',
      'phorusrhacidae',
      'kelenken',
      'titanis',
      'gastornis',
      'dinornis',
      'aepyornis',
      'raphus',
      'argentavis',
      'pelagornis',
      'pelagornithidae',
      'dromornithidae',
      'dromornis',
      'gastornithidae',
      'dinornithiformes',
      'aepyornithiformes',
      'vorombe',
      'pezophaps',
      'raphinae',
      'teratornithidae',
      'cathartiformes',
      'accipitrimorphae',
      'telluraves',
      'australaves',
      'cariamiformes',
      'neognathae',
      'hieraaetus',
    ],
    keywords: [
      'bird',
      'eagle',
      'hawk',
      'owl',
      'falcon',
      'parrot',
      'crow',
      'raven',
      'duck',
      'goose',
      'swan',
      'chicken',
      'sparrow',
      'robin',
      'hummingbird',
      'flamingo',
      'ostrich',
      'pelican',
      'seagull',
      'albatross',
      'woodpecker',
      'pigeon',
      'terror bird',
      'moa',
      'dodo',
      'elephant bird',
    ],
  },
  {
    id: 'croc',
    emoji: '🐊',
    label: 'Crocodilian',
    exact: [
      'crocodylia',
      'crocodilia',
      'crocodylidae',
      'alligatoridae',
      'gavialidae',
      'alligator',
      'crocodylus',
      'caiman',
      'purussaurus',
      'deinosuchus',
      'sarcosuchus',
      'quinkana',
      'alligatoroidea',
      'crocodyloidea',
      'caimaninae',
      'mekosuchinae',
    ],
    keywords: ['crocodile', 'alligator', 'caiman', 'gharial'],
  },
  {
    id: 'pterosaur',
    emoji: '🪽',
    label: 'Pterosaur',
    exact: [
      'pterosauria',
      'pterodactyloidea',
      'azhdarchidae',
      'azhdarchoidea',
      'pteranodontidae',
      'pteranodontia',
      'rhamphorhynchidae',
      'rhamphorhynchoidea',
      'dimorphodontidae',
      'tapejaridae',
      'dsungaripteridae',
      'ornithocheiridae',
      'anhangueridae',
      'anurognathidae',
      'ctenochasmatidae',
      'nyctosauridae',
      'pteranodon',
      'quetzalcoatlus',
      'pterodactylus',
      'rhamphorhynchus',
      'dimorphodon',
      'hatzegopteryx',
      'tapejara',
      'anhanguera',
      'nyctosaurus',
    ],
    keywords: ['pterosaur', 'pterodactyl', 'pteranodon', 'quetzalcoatlus'],
  },
  {
    id: 'sauropod',
    emoji: '🦕',
    label: 'Sauropod',
    exact: [
      'sauropodomorpha',
      'sauropoda',
      'eusauropoda',
      'neosauropoda',
      'diplodocoidea',
      'diplodocidae',
      'dicraeosauridae',
      'rebbachisauridae',
      'macronaria',
      'camarasauridae',
      'brachiosauridae',
      'titanosauriformes',
      'titanosauria',
      'saltasauridae',
      'plateosauridae',
      'massospondylidae',
      'diplodocus',
      'brachiosaurus',
      'apatosaurus',
      'brontosaurus',
      'argentinosaurus',
      'patagotitan',
      'camarasaurus',
      'dreadnoughtus',
      'giraffatitan',
      'plateosaurus',
    ],
    keywords: ['sauropod', 'diplodocus', 'brachiosaurus', 'apatosaurus', 'brontosaurus', 'titanosaur'],
  },
  {
    id: 'ceratopsian',
    emoji: '🦏',
    label: 'Ceratopsian',
    exact: [
      'ceratopsia',
      'marginocephalia',
      'neoceratopsia',
      'ceratopsidae',
      'chasmosaurinae',
      'centrosaurinae',
      'protoceratopsidae',
      'leptoceratopsidae',
      'psittacosauridae',
      'pachycephalosauria',
      'pachycephalosauridae',
      'triceratops',
      'styracosaurus',
      'torosaurus',
      'chasmosaurus',
      'centrosaurus',
      'protoceratops',
      'psittacosaurus',
      'pachyrhinosaurus',
      'pachycephalosaurus',
    ],
    keywords: ['ceratops', 'triceratops', 'styracosaurus', 'pachycephalosaurus'],
  },
  {
    id: 'stegosaur',
    emoji: '🦕',
    label: 'Stegosaur',
    exact: [
      'stegosauria',
      'stegosauridae',
      'huayangosauridae',
      'stegosaurus',
      'kentrosaurus',
      'tuojiangosaurus',
      'dacentrurus',
      'miragaia',
      'huayangosaurus',
      'lexovisaurus',
      'hesperosaurus',
    ],
    keywords: ['stegosaur', 'stegosaurus'],
  },
  {
    id: 'ankylosaur',
    emoji: '🛡️',
    label: 'Ankylosaur',
    exact: [
      'ankylosauria',
      'ankylosauridae',
      'nodosauridae',
      'polacanthidae',
      'thyreophora',
      'eurypoda',
      'ankylosaurus',
      'euoplocephalus',
      'edmontonia',
      'nodosaurus',
      'borealopelta',
      'zuul',
      'polacanthus',
      'scelidosaurus',
      'minmi',
    ],
    keywords: ['ankylosaur', 'ankylosaurus', 'nodosaur'],
  },
  {
    id: 'hadrosaur',
    emoji: '🦆',
    label: 'Hadrosaur',
    exact: [
      'ornithopoda',
      'euornithopoda',
      'iguanodontia',
      'iguanodontidae',
      'hadrosauroidea',
      'hadrosauridae',
      'lambeosaurinae',
      'saurolophinae',
      'hadrosaurinae',
      'camptosauridae',
      'dryosauridae',
      'hypsilophodontidae',
      'heterodontosauridae',
      'cerapoda',
      'neornithischia',
      'parasaurolophus',
      'edmontosaurus',
      'corythosaurus',
      'maiasaura',
      'lambeosaurus',
      'iguanodon',
      'hypsilophodon',
      'dryosaurus',
    ],
    keywords: ['hadrosaur', 'iguanodon', 'parasaurolophus', 'edmontosaurus', 'duckbill'],
  },
  {
    id: 'dinosaur',
    emoji: '🦖',
    label: 'Theropod Dinosaur',
    exact: [
      'dinosauria',
      'archosauria',
      'theropoda',
      'saurischia',
      'ornithischia',
      'ornithoscelida',
      'avemetatarsalia',
      'maniraptora',
      'coelurosauria',
      'tetanurae',
      'avetheropoda',
      'neotheropoda',
      'ceratosauria',
      'abelisauridae',
      'tyrannosauroidea',
      'tyrannosauridae',
      'dromaeosauridae',
      'troodontidae',
      'spinosauridae',
      'megalosauroidea',
      'allosauroidea',
      'allosauridae',
      'carcharodontosauridae',
      'ornithomimosauria',
      'therizinosauria',
      'oviraptorosauria',
      'herrerasauridae',
      'tyrannosaurus',
      'velociraptor',
      'spinosaurus',
      'allosaurus',
      'deinonychus',
      'carnotaurus',
      'giganotosaurus',
      'archaeopteryx',
    ],
    keywords: ['dinosaur', 'tyrannosaur', 'raptor', 'theropod'],
  },
  {
    id: 'turtle',
    emoji: '🐢',
    label: 'Turtle',
    exact: [
      'testudines',
      'testudinata',
      'cryptodira',
      'pleurodira',
      'testudinidae',
      'cheloniidae',
      'emydidae',
      'trionychidae',
      'chelonia',
      'meiolaniidae',
      'meiolania',
      'podocnemididae',
      'stupendemys',
      'megalochelys',
    ],
    keywords: ['turtle', 'tortoise', 'terrapin'],
  },
  {
    id: 'snake',
    emoji: '🐍',
    label: 'Serpent',
    exact: [
      'serpentes',
      'ophidia',
      'colubridae',
      'viperidae',
      'elapidae',
      'boidae',
      'pythonidae',
      'python',
      'boa',
      'naja',
      'crotalus',
      'vipera',
      'titanoboa',
      'madtsoiidae',
      'wonambi',
    ],
    keywords: ['snake', 'cobra', 'viper', 'python', 'boa', 'rattlesnake', 'mamba', 'anaconda', 'titanoboa'],
  },
  {
    id: 'lizard',
    emoji: '🦎',
    label: 'Ancestral Reptile',
    exact: [
      'squamata',
      'lepidosauria',
      'sauria',
      'reptilia',
      'sauropsida',
      'amniota',
      'archelosauria',
      'bifurcata',
      'iguania',
      'gekkota',
      'scincoidea',
      'anguimorpha',
      'lacertidae',
      'varanidae',
      'chamaeleonidae',
      'iguanidae',
      'agamidae',
      'rhynchocephalia',
      'sphenodon',
    ],
    keywords: ['lizard', 'gecko', 'iguana', 'chameleon', 'skink', 'monitor', 'komodo', 'tuatara'],
  },

  // --- Amphibians & Fish ---
  {
    id: 'frog',
    emoji: '🐸',
    label: 'Frog',
    exact: ['anura', 'salientia', 'ranidae', 'hylidae', 'bufonidae', 'dendrobatidae', 'pipidae', 'rana', 'bufo', 'hyla', 'xenopus'],
    keywords: ['frog', 'toad', 'tadpole'],
  },
  {
    id: 'salamander',
    emoji: '🦎',
    label: 'Early Tetrapod',
    exact: [
      'amphibia',
      'lissamphibia',
      'urodela',
      'caudata',
      'salamandridae',
      'ambystomatidae',
      'plethodontidae',
      'gymnophiona',
      'tetrapoda',
      'dipnotetrapodomorpha',
      'batrachia',
      'ambystoma',
      'salamandra',
    ],
    keywords: ['salamander', 'newt', 'axolotl', 'caecilian'],
  },
  {
    id: 'ray',
    emoji: '🌊',
    label: 'Ray',
    exact: ['batoidea', 'rajiformes', 'myliobatiformes', 'torpediniformes', 'rhinopristiformes', 'myliobatidae', 'dasyatidae', 'mobula'],
    keywords: ['stingray', 'manta', 'skate', 'electric ray'],
  },
  {
    id: 'shark',
    emoji: '🦈',
    label: 'Ancestral Shark',
    exact: [
      'chondrichthyes',
      'elasmobranchii',
      'selachii',
      'selachimorpha',
      'holocephali',
      'chimaeriformes',
      'carcharhiniformes',
      'lamniformes',
      'squaliformes',
      'orectolobiformes',
      'carcharodon',
      'carcharhinus',
      'sphyrna',
      'otodus',
      'otodontidae',
    ],
    keywords: ['shark', 'chimaera', 'dogfish', 'hammerhead', 'megalodon'],
  },
  {
    id: 'fish',
    emoji: '🐟',
    label: 'Ancestral Fish',
    exact: [
      'vertebrata',
      'gnathostomata',
      'euteleostomi',
      'osteichthyes',
      'actinopterygii',
      'neopterygii',
      'teleostei',
      'sarcopterygii',
      'coelacanthiformes',
      'dipnoi',
      'craniata',
      'chordata',
      'cyclostomata',
      'petromyzontiformes',
      'myxiniformes',
      'acanthomorpha',
      'percomorphaceae',
      'ostariophysi',
      'salmoniformes',
      'cypriniformes',
      'perciformes',
      'gadiformes',
      'anguilliformes',
      'syngnathiformes',
    ],
    keywords: ['fish', 'salmon', 'trout', 'tuna', 'cod', 'bass', 'carp', 'eel', 'seahorse', 'clownfish', 'goldfish', 'coelacanth', 'lungfish', 'lamprey', 'hagfish'],
  },

  // --- Invertebrates, Fungi, Plants & Deep Tree of Life ---
  {
    id: 'octopus',
    emoji: '🐙',
    label: 'Mollusk',
    exact: ['cephalopoda', 'octopoda', 'decapodiformes', 'mollusca', 'gastropoda', 'bivalvia', 'coleoidea', 'octopus', 'sepia', 'loligo'],
    keywords: ['octopus', 'squid', 'cuttlefish', 'nautilus', 'snail', 'slug', 'clam', 'oyster', 'mussel'],
  },
  {
    id: 'trilobite',
    emoji: '🪲',
    label: 'Trilobite',
    exact: [
      'trilobita',
      'phacopida',
      'ptychopariida',
      'asaphida',
      'redlichiida',
      'agnostida',
      'corynexochida',
      'lichida',
      'proetida',
      'odontopleurida',
      'harpetida',
      'phacops',
      'elrathia',
      'isotelus',
      'olenellus',
      'calymene',
      'paradoxides',
      'walliserops',
      'triarthrus',
    ],
    keywords: ['trilobite'],
  },
  {
    id: 'spider',
    emoji: '🕷️',
    label: 'Arachnid',
    exact: ['arachnida', 'araneae', 'chelicerata', 'scorpiones', 'acari', 'opiliones'],
    keywords: ['spider', 'tarantula', 'scorpion', 'tick', 'mite'],
  },
  {
    id: 'crustacean',
    emoji: '🦞',
    label: 'Crustacean',
    exact: ['crustacea', 'malacostraca', 'decapoda', 'isopoda', 'amphipoda', 'pancrustacea', 'copepoda', 'cirripedia', 'branchiopoda'],
    keywords: ['crab', 'lobster', 'shrimp', 'prawn', 'crayfish', 'krill', 'barnacle', 'woodlouse', 'isopod'],
  },
  {
    id: 'butterfly',
    emoji: '🦋',
    label: 'Butterfly',
    exact: ['lepidoptera', 'papilionoidea', 'nymphalidae', 'papilionidae', 'pieridae', 'saturniidae'],
    keywords: ['butterfly', 'moth', 'monarch', 'swallowtail'],
  },
  {
    id: 'ant',
    emoji: '🐜',
    label: 'Arthropod',
    exact: [
      'formicidae',
      'hymenoptera',
      'insecta',
      'hexapoda',
      'arthropoda',
      'coleoptera',
      'diptera',
      'hemiptera',
      'orthoptera',
      'odonata',
      'ecdysozoa',
      'protostomia',
    ],
    keywords: ['ant', 'bee', 'wasp', 'beetle', 'fly', 'mosquito', 'dragonfly', 'grasshopper', 'cricket', 'mantis', 'cockroach'],
  },
  {
    id: 'worm',
    emoji: '🪱',
    label: 'Worm',
    exact: [
      'nematoda',
      'chromadorea',
      'enoplea',
      'rhabditida',
      'caenorhabditis',
      'annelida',
      'polychaeta',
      'clitellata',
      'oligochaeta',
      'hirudinea',
      'platyhelminthes',
      'nemertea',
      'nematomorpha',
      'rotifera',
      'acanthocephala',
      'chaetognatha',
      'priapulida',
      'spiralia',
      'lophotrochozoa',
      'bilateria',
      'deuterostomia',
    ],
    keywords: ['nematode', 'roundworm', 'earthworm', 'flatworm', 'tapeworm', 'leech', 'worm'],
  },
  {
    id: 'starfish',
    emoji: '⭐',
    label: 'Echinoderm',
    exact: [
      'echinodermata',
      'asteroidea',
      'ophiuroidea',
      'echinoidea',
      'holothuroidea',
      'crinoidea',
    ],
    keywords: ['starfish', 'sea star', 'sea urchin', 'sand dollar', 'sea cucumber', 'brittle star'],
  },
  {
    id: 'jellyfish',
    emoji: '🪼',
    label: 'Early Metazoan',
    exact: [
      'cnidaria',
      'anthozoa',
      'medusozoa',
      'scyphozoa',
      'hydrozoa',
      'ctenophora',
      'porifera',
      'eumetazoa',
      'metazoa',
      'animalia',
    ],
    keywords: ['jellyfish', 'coral', 'anemone', 'sponge', 'hydra'],
  },
  {
    id: 'mushroom',
    emoji: '🍄',
    label: 'Fungus',
    exact: ['fungi', 'holomycota', 'basidiomycota', 'ascomycota', 'agaricomycetes', 'saccharomycetales', 'saccharomyces', 'saccharomycetaceae'],
    keywords: ['mushroom', 'fungus', 'toadstool', 'yeast', 'mold', 'truffle', 'ale', 'lager', 'saison', 'kveik', 'brewing'],
  },
  {
    id: 'plant',
    emoji: '🌿',
    label: 'Plant Ancestor',
    exact: [
      'viridiplantae',
      'plantae',
      'archaeplastida',
      'streptophyta',
      'chlorophyta',
      'embryophyta',
      'tracheophyta',
      'spermatophyta',
      'angiospermae',
      'magnoliopsida',
      'liliopsida',
      'eudicotyledons',
      'rosids',
      'asterids',
      'pinopsida',
      'polypodiopsida',
      'bryophyta',
      'citrus',
      'fortunella',
      'microcitrus',
      'eremocitrus',
      'rutaceae',
    ],
    keywords: ['oak', 'pine', 'fern', 'moss', 'rose', 'grass', 'tree', 'flower', 'palm', 'cactus', 'algae', 'citrus', 'lemon', 'lime', 'orange', 'mandarin', 'pomelo', 'citron', 'kumquat', 'grapefruit', 'yuzu'],
  },
  {
    id: 'microbe',
    emoji: '🦠',
    label: 'LUCA / Microbe',
    exact: ['eukaryota', 'bacteria', 'archaea', 'cellular organisms', 'life', 'biota', 'prokaryota', 'sar', 'amoebozoa', 'excavata'],
    keywords: ['bacteria', 'archaea', 'amoeba', 'paramecium', 'diatom', 'microbe', 'protist'],
  },
];

// Fast O(1) lookup table from normalized clade name -> rule
const EXACT_CLADE_MAP = new Map<string, CladeRule>();
for (const rule of CLADE_RULES) {
  for (const name of rule.exact) {
    if (!EXACT_CLADE_MAP.has(name)) {
      EXACT_CLADE_MAP.set(name, rule);
    }
  }
}

function normalizeTaxonToken(raw: string): string {
  return raw
    .toLowerCase()
    .replace(/[_-]+/g, ' ')
    .replace(/\(.*?\)/g, ' ')
    .replace(/[^a-z0-9\s]/g, ' ')
    .replace(/\s+/g, ' ')
    .trim();
}

/**
 * Resolves the best common-ancestor avatar for a branch given its lineage
 * names ordered from MOST SPECIFIC (current branch) -> ROOT.
 */
export function resolveAncestorAvatar(
  lineageNames: string[],
  isBiologicalTree = true,
): AncestorAvatarInfo {
  if (!isBiologicalTree || lineageNames.length === 0) {
    return { id: 'ant', emoji: '🐜', label: 'Ant', matchedClade: null };
  }

  // Pass 1: Exact scientific clade / genus match from most specific branch upward
  for (const raw of lineageNames) {
    const norm = normalizeTaxonToken(raw);
    if (!norm) continue;
    const direct = EXACT_CLADE_MAP.get(norm);
    if (direct) {
      return { id: direct.id, emoji: direct.emoji, label: direct.label, matchedClade: raw };
    }
    // Check first word (genus name in binomials like "Ursus arctos")
    const firstWord = norm.split(' ')[0];
    if (firstWord && firstWord !== norm) {
      const genusMatch = EXACT_CLADE_MAP.get(firstWord);
      if (genusMatch) {
        return { id: genusMatch.id, emoji: genusMatch.emoji, label: genusMatch.label, matchedClade: raw };
      }
    }
  }

  // Pass 2: Keyword fallback on the current branch & nearest common names (helps custom trees!)
  const probeCount = Math.min(3, lineageNames.length);
  for (let i = 0; i < probeCount; i++) {
    const norm = ` ${normalizeTaxonToken(lineageNames[i])} `;
    if (norm.length <= 2) continue;
    for (const rule of CLADE_RULES) {
      if (!rule.keywords) continue;
      for (const kw of rule.keywords) {
        if (norm.includes(` ${kw} `)) {
          return { id: rule.id, emoji: rule.emoji, label: rule.label, matchedClade: lineageNames[i] };
        }
      }
    }
  }

  return { id: 'ant', emoji: '🐜', label: 'Ant', matchedClade: null };
}

export function getAncestorAvatarMeta(id: AncestorAvatarId): { emoji: string; label: string } {
  return AVATAR_META[id];
}

// ---------------------------------------------------------------------------
// Procedural 3D Creature Builder Factory
// All creatures share the exact bark frame: +Z forward, +Y bark normal, +X right,
// resting cleanly at y = 0 with ~1.3-1.7 unit body length.
// ---------------------------------------------------------------------------

interface BuilderCtx {
  root: THREE.Group;
  bodyGroup: THREE.Group;
  geometries: THREE.BufferGeometry[];
  materials: THREE.Material[];
  geo: <T extends THREE.BufferGeometry>(g: T) => T;
  mat: (color: number, opts?: { roughness?: number; metalness?: number; emissive?: number; emissiveIntensity?: number; transparent?: boolean; opacity?: number; side?: THREE.Side }) => THREE.MeshStandardMaterial;
  eyeMat: THREE.MeshStandardMaterial;
  addPart: (
    parent: THREE.Object3D,
    g: THREE.BufferGeometry,
    m: THREE.Material,
    x: number,
    y: number,
    z: number,
    rx?: number,
    ry?: number,
    rz?: number,
  ) => THREE.Mesh;
}

function makeBuilderCtx(id: AncestorAvatarId): BuilderCtx {
  const root = new THREE.Group();
  root.name = `AncestorAvatar_${id}`;
  const bodyGroup = new THREE.Group();
  root.add(bodyGroup);

  const geometries: THREE.BufferGeometry[] = [];
  const materials: THREE.Material[] = [];

  const geo = <T extends THREE.BufferGeometry>(g: T): T => {
    geometries.push(g);
    return g;
  };
  const mat: BuilderCtx['mat'] = (color, opts = {}) => {
    const m = new THREE.MeshStandardMaterial({
      color,
      roughness: opts.roughness ?? 0.62,
      metalness: opts.metalness ?? 0.06,
      emissive: opts.emissive !== undefined ? new THREE.Color(opts.emissive) : new THREE.Color(0x000000),
      emissiveIntensity: opts.emissiveIntensity ?? 0,
      transparent: opts.transparent ?? false,
      opacity: opts.opacity ?? 1,
      side: opts.side ?? THREE.FrontSide,
    });
    materials.push(m);
    return m;
  };

  const eyeMat = mat(0x090b10, { roughness: 0.08, metalness: 0.45 });

  const addPart: BuilderCtx['addPart'] = (parent, g, m, x, y, z, rx = 0, ry = 0, rz = 0) => {
    const mesh = new THREE.Mesh(g, m);
    mesh.position.set(x, y, z);
    mesh.rotation.set(rx, ry, rz);
    mesh.castShadow = true;
    parent.add(mesh);
    return mesh;
  };

  return { root, bodyGroup, geometries, materials, geo, mat, eyeMat, addPart };
}

function finishVisual(
  id: AncestorAvatarId,
  ctx: BuilderCtx,
  animate: (gaitPhase: number, elapsed: number, isMoving: boolean) => void,
): AncestorAvatarVisual {
  return {
    id,
    root: ctx.root,
    bodyGroup: ctx.bodyGroup,
    animate,
    dispose: () => {
      for (const g of ctx.geometries) g.dispose();
      for (const m of ctx.materials) m.dispose();
    },
  };
}

interface QuadLeg {
  pivot: THREE.Group;
  phaseOffset: number;
}

function addQuadrupedLegs(
  ctx: BuilderCtx,
  legMat: THREE.Material,
  pawMat: THREE.Material,
  cfg: {
    frontZ: number;
    backZ: number;
    spreadX: number;
    hipY: number;
    radiusTop: number;
    radiusBot: number;
    length: number;
    pawRadius?: number;
  },
): QuadLeg[] {
  const legGeo = ctx.geo(new THREE.CylinderGeometry(cfg.radiusTop, cfg.radiusBot, cfg.length, 8));
  legGeo.translate(0, -cfg.length * 0.5, 0);
  const pawGeo = ctx.geo(new THREE.SphereGeometry(cfg.pawRadius ?? cfg.radiusBot * 1.25, 8, 6));
  pawGeo.scale(1.0, 0.58, 1.32);

  const specs = [
    { x: -cfg.spreadX, z: cfg.frontZ, phase: 0 },
    { x: cfg.spreadX, z: cfg.frontZ, phase: Math.PI },
    { x: -cfg.spreadX, z: cfg.backZ, phase: Math.PI },
    { x: cfg.spreadX, z: cfg.backZ, phase: 0 },
  ];

  const legs: QuadLeg[] = [];
  for (const s of specs) {
    const pivot = new THREE.Group();
    pivot.position.set(s.x, cfg.hipY, s.z);
    ctx.addPart(pivot, legGeo, legMat, 0, 0, 0);
    ctx.addPart(pivot, pawGeo, pawMat, 0, -cfg.length + 0.03, cfg.radiusBot * 0.35);
    ctx.bodyGroup.add(pivot);
    legs.push({ pivot, phaseOffset: s.phase });
  }
  return legs;
}

function animateQuadruped(
  ctx: BuilderCtx,
  legs: QuadLeg[],
  tail: THREE.Object3D | null,
  gaitPhase: number,
  elapsed: number,
  isMoving: boolean,
  amp = 0.42,
  bob = 0.04,
  tailWag = 0.28,
): void {
  const swingAmp = isMoving ? amp : 0;
  for (const l of legs) {
    l.pivot.rotation.x = Math.sin(gaitPhase + l.phaseOffset) * swingAmp;
  }
  ctx.bodyGroup.position.y = isMoving ? Math.abs(Math.sin(gaitPhase)) * bob : Math.sin(elapsed * 2.2) * 0.01;
  if (tail) {
    tail.rotation.y = Math.sin(isMoving ? gaitPhase * 0.8 : elapsed * 3.1) * (isMoving ? tailWag : tailWag * 0.45);
  }
}

// --- 1. Classic Ant ---
function buildAnt(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('ant');
  const chitinDark = ctx.mat(0x5c1f14, { emissive: 0x260904, emissiveIntensity: 0.25, roughness: 0.28, metalness: 0.18 });
  const chitinWarm = ctx.mat(0x8c331e, { emissive: 0x330d05, emissiveIntensity: 0.22, roughness: 0.26, metalness: 0.16 });

  const gasterGeo = ctx.geo(new THREE.SphereGeometry(0.32, 16, 12));
  gasterGeo.scale(0.86, 0.8, 1.38);
  ctx.addPart(ctx.bodyGroup, gasterGeo, chitinDark, 0, 0.36, -0.62, 0.14);

  ctx.addPart(ctx.bodyGroup, ctx.geo(new THREE.TorusGeometry(0.245, 0.035, 8, 18)), chitinWarm, 0, 0.37, -0.58, 0.14);
  ctx.addPart(ctx.bodyGroup, ctx.geo(new THREE.SphereGeometry(0.11, 10, 8)), chitinWarm, 0, 0.29, -0.22);

  const thoraxGeo = ctx.geo(new THREE.SphereGeometry(0.22, 14, 10));
  thoraxGeo.scale(0.82, 0.85, 1.45);
  ctx.addPart(ctx.bodyGroup, thoraxGeo, chitinWarm, 0, 0.34, 0.1);

  const headGeo = ctx.geo(new THREE.SphereGeometry(0.21, 14, 12));
  headGeo.scale(1.02, 0.88, 1.08);
  ctx.addPart(ctx.bodyGroup, headGeo, chitinDark, 0, 0.37, 0.52, 0.24);

  const eyeGeo = ctx.geo(new THREE.SphereGeometry(0.065, 10, 8));
  const mandibleGeo = ctx.geo(new THREE.ConeGeometry(0.045, 0.18, 6));
  for (const side of [-1, 1] as const) {
    ctx.addPart(ctx.bodyGroup, eyeGeo, ctx.eyeMat, side * 0.16, 0.42, 0.57);
    ctx.addPart(ctx.bodyGroup, mandibleGeo, chitinWarm, side * 0.08, 0.26, 0.72, Math.PI * 0.58, 0, side * 0.38);
  }

  const scapeGeo = ctx.geo(new THREE.CylinderGeometry(0.018, 0.022, 0.28, 6));
  scapeGeo.translate(0, 0.14, 0);
  const flagGeo = ctx.geo(new THREE.CylinderGeometry(0.012, 0.018, 0.32, 6));
  flagGeo.translate(0, 0.16, 0);

  const makeAntenna = (side: -1 | 1) => {
    const pivot = new THREE.Group();
    pivot.position.set(side * 0.09, 0.43, 0.65);
    ctx.addPart(pivot, scapeGeo, chitinWarm, 0, 0, 0, 0.75, 0, -side * 0.55);
    const elbow = new THREE.Group();
    elbow.position.set(side * 0.12, 0.18, 0.18);
    ctx.addPart(elbow, flagGeo, chitinDark, 0, 0, 0, 1.25, 0, -side * 0.18);
    pivot.add(elbow);
    ctx.bodyGroup.add(pivot);
    return pivot;
  };
  const antL = makeAntenna(-1);
  const antR = makeAntenna(1);

  const femurGeo = ctx.geo(new THREE.CylinderGeometry(0.022, 0.028, 0.34, 6));
  femurGeo.translate(0, 0.17, 0);
  const tibiaGeo = ctx.geo(new THREE.CylinderGeometry(0.014, 0.022, 0.46, 6));
  tibiaGeo.translate(0, -0.23, 0);

  const legs: Array<{ pivot: THREE.Group; baseRotY: number; tripod: 0 | 1; side: -1 | 1 }> = [];
  const legSpecs = [
    { z: 0.26, yaw: 0.48 },
    { z: 0.08, yaw: 0.0 },
    { z: -0.1, yaw: -0.52 },
  ];
  for (const side of [-1, 1] as const) {
    legSpecs.forEach((spec, idx) => {
      const pivot = new THREE.Group();
      pivot.position.set(side * 0.14, 0.3, spec.z);
      ctx.addPart(pivot, femurGeo, chitinDark, 0, 0, 0, 0, 0, -side * 0.92);
      const knee = new THREE.Group();
      knee.position.set(side * 0.27, 0.21, 0);
      ctx.addPart(knee, tibiaGeo, chitinWarm, 0, 0, 0, 0, 0, side * 0.28);
      pivot.add(knee);
      const baseRotY = side * spec.yaw;
      pivot.rotation.y = baseRotY;
      ctx.bodyGroup.add(pivot);
      legs.push({ pivot, baseRotY, tripod: ((idx + (side === 1 ? 1 : 0)) % 2) as 0 | 1, side });
    });
  }

  return finishVisual('ant', ctx, (gaitPhase, elapsed, isMoving) => {
    const amp = isMoving ? 0.34 : 0;
    const lift = isMoving ? 0.18 : 0;
    for (const leg of legs) {
      const phase = gaitPhase + (leg.tripod === 1 ? Math.PI : 0);
      leg.pivot.rotation.y = leg.baseRotY + Math.sin(phase) * amp * leg.side;
      leg.pivot.rotation.z = Math.max(0, Math.cos(phase)) * lift * leg.side;
    }
    ctx.bodyGroup.position.y = isMoving ? Math.abs(Math.sin(gaitPhase)) * 0.035 : 0;
    const sniff = Math.sin(elapsed * 5.2) * 0.14;
    const sniff2 = Math.cos(elapsed * 3.7) * 0.12;
    antL.rotation.set(sniff, sniff2 * 0.7, 0);
    antR.rotation.set(-sniff * 0.8, -sniff2, 0);
  });
}

// --- 2. Bear (Ursidae) ---
function buildBear(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('bear');
  const fur = ctx.mat(0x5c3a21, { roughness: 0.88, emissive: 0x1a0e06, emissiveIntensity: 0.18 });
  const furLight = ctx.mat(0x8a5e3c, { roughness: 0.86 });
  const dark = ctx.mat(0x231710, { roughness: 0.55 });

  // Broad barrel torso + iconic grizzly shoulder hump
  const torsoGeo = ctx.geo(new THREE.SphereGeometry(0.42, 16, 12));
  torsoGeo.scale(0.92, 0.86, 1.48);
  ctx.addPart(ctx.bodyGroup, torsoGeo, fur, 0, 0.52, -0.05);

  const humpGeo = ctx.geo(new THREE.SphereGeometry(0.34, 14, 10));
  humpGeo.scale(0.98, 0.9, 1.05);
  ctx.addPart(ctx.bodyGroup, humpGeo, fur, 0, 0.64, 0.25);

  // Broad head + pale muzzle + dark nose + rounded bear ears
  const headGeo = ctx.geo(new THREE.SphereGeometry(0.28, 14, 12));
  headGeo.scale(1.04, 0.94, 1.02);
  ctx.addPart(ctx.bodyGroup, headGeo, fur, 0, 0.61, 0.64);

  const snoutGeo = ctx.geo(new THREE.SphereGeometry(0.14, 12, 10));
  snoutGeo.scale(0.95, 0.78, 1.35);
  ctx.addPart(ctx.bodyGroup, snoutGeo, furLight, 0, 0.54, 0.87);

  ctx.addPart(ctx.bodyGroup, ctx.geo(new THREE.SphereGeometry(0.06, 10, 8)), dark, 0, 0.57, 1.02);

  const earGeo = ctx.geo(new THREE.SphereGeometry(0.095, 10, 8));
  earGeo.scale(1.0, 1.0, 0.55);
  const eyeGeo = ctx.geo(new THREE.SphereGeometry(0.04, 8, 8));
  for (const s of [-1, 1] as const) {
    ctx.addPart(ctx.bodyGroup, earGeo, fur, s * 0.21, 0.84, 0.58);
    ctx.addPart(ctx.bodyGroup, eyeGeo, ctx.eyeMat, s * 0.13, 0.67, 0.84);
  }

  // Stumpy round tail
  const tail = new THREE.Group();
  tail.position.set(0, 0.52, -0.68);
  ctx.addPart(tail, ctx.geo(new THREE.SphereGeometry(0.11, 10, 8)), fur, 0, 0, -0.04);
  ctx.bodyGroup.add(tail);

  const legs = addQuadrupedLegs(ctx, fur, dark, {
    frontZ: 0.34,
    backZ: -0.38,
    spreadX: 0.24,
    hipY: 0.38,
    radiusTop: 0.13,
    radiusBot: 0.105,
    length: 0.38,
    pawRadius: 0.13,
  });

  return finishVisual('bear', ctx, (gp, el, mv) => {
    animateQuadruped(ctx, legs, tail, gp, el, mv, 0.36, 0.045, 0.16);
    ctx.bodyGroup.rotation.z = mv ? Math.sin(gp) * 0.055 : 0;
  });
}

// --- 3. Big Cat (Felidae) ---
function buildCat(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('cat');
  const tawny = ctx.mat(0xd49442, { roughness: 0.78, emissive: 0x3b2106, emissiveIntensity: 0.14 });
  const cream = ctx.mat(0xf2d9a6, { roughness: 0.82 });
  const dark = ctx.mat(0x3a2310, { roughness: 0.6 });

  const torsoGeo = ctx.geo(new THREE.SphereGeometry(0.28, 14, 12));
  torsoGeo.scale(0.82, 0.86, 1.95);
  ctx.addPart(ctx.bodyGroup, torsoGeo, tawny, 0, 0.48, -0.02);

  const chestGeo = ctx.geo(new THREE.SphereGeometry(0.24, 12, 10));
  chestGeo.scale(0.88, 0.95, 1.05);
  ctx.addPart(ctx.bodyGroup, chestGeo, cream, 0, 0.49, 0.34);

  const headGeo = ctx.geo(new THREE.SphereGeometry(0.21, 14, 12));
  headGeo.scale(1.04, 0.92, 1.05);
  ctx.addPart(ctx.bodyGroup, headGeo, tawny, 0, 0.62, 0.62);

  const muzzleGeo = ctx.geo(new THREE.SphereGeometry(0.095, 10, 8));
  muzzleGeo.scale(1.05, 0.78, 1.1);
  ctx.addPart(ctx.bodyGroup, muzzleGeo, cream, 0, 0.56, 0.79);
  ctx.addPart(ctx.bodyGroup, ctx.geo(new THREE.SphereGeometry(0.038, 8, 6)), dark, 0, 0.59, 0.88);

  const earGeo = ctx.geo(new THREE.ConeGeometry(0.07, 0.15, 6));
  const eyeGeo = ctx.geo(new THREE.SphereGeometry(0.038, 8, 8));
  for (const s of [-1, 1] as const) {
    ctx.addPart(ctx.bodyGroup, earGeo, tawny, s * 0.14, 0.8, 0.58, -0.1, 0, -s * 0.22);
    ctx.addPart(ctx.bodyGroup, eyeGeo, ctx.eyeMat, s * 0.11, 0.66, 0.77);
  }

  // Long swishing feline tail
  const tail = new THREE.Group();
  tail.position.set(0, 0.52, -0.54);
  const seg = ctx.geo(new THREE.CylinderGeometry(0.035, 0.048, 0.42, 8));
  seg.rotateX(Math.PI * 0.5);
  seg.translate(0, 0, -0.21);
  ctx.addPart(tail, seg, tawny, 0, 0, 0, 0.25);
  const tip = ctx.geo(new THREE.CylinderGeometry(0.025, 0.036, 0.36, 8));
  tip.rotateX(Math.PI * 0.5);
  tip.translate(0, 0, -0.18);
  ctx.addPart(tail, tip, dark, 0, 0.1, -0.38, 0.55);
  ctx.bodyGroup.add(tail);

  const legs = addQuadrupedLegs(ctx, tawny, cream, {
    frontZ: 0.36,
    backZ: -0.38,
    spreadX: 0.17,
    hipY: 0.44,
    radiusTop: 0.08,
    radiusBot: 0.055,
    length: 0.44,
  });

  return finishVisual('cat', ctx, (gp, el, mv) => animateQuadruped(ctx, legs, tail, gp, el, mv, 0.52, 0.05, 0.4));
}

// --- 4. Wolf / Canid (Canidae / Caniformia) ---
function buildDog(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('dog');
  const coat = ctx.mat(0x7d7a72, { roughness: 0.84, emissive: 0x1a1917, emissiveIntensity: 0.14 });
  const belly = ctx.mat(0xd8d3c5, { roughness: 0.86 });
  const dark = ctx.mat(0x272522, { roughness: 0.6 });

  const torsoGeo = ctx.geo(new THREE.SphereGeometry(0.27, 14, 12));
  torsoGeo.scale(0.82, 0.9, 1.85);
  ctx.addPart(ctx.bodyGroup, torsoGeo, coat, 0, 0.5, -0.04);

  const neckGeo = ctx.geo(new THREE.CylinderGeometry(0.14, 0.19, 0.28, 10));
  ctx.addPart(ctx.bodyGroup, neckGeo, coat, 0, 0.62, 0.42, 0.5);

  const headGeo = ctx.geo(new THREE.SphereGeometry(0.19, 12, 10));
  headGeo.scale(0.95, 0.9, 1.15);
  ctx.addPart(ctx.bodyGroup, headGeo, coat, 0, 0.72, 0.58);

  const snoutGeo = ctx.geo(new THREE.ConeGeometry(0.105, 0.3, 8));
  snoutGeo.rotateX(Math.PI * 0.5);
  ctx.addPart(ctx.bodyGroup, snoutGeo, belly, 0, 0.68, 0.82);
  ctx.addPart(ctx.bodyGroup, ctx.geo(new THREE.SphereGeometry(0.038, 8, 6)), dark, 0, 0.7, 0.97);

  const earGeo = ctx.geo(new THREE.ConeGeometry(0.07, 0.2, 6));
  const eyeGeo = ctx.geo(new THREE.SphereGeometry(0.036, 8, 8));
  for (const s of [-1, 1] as const) {
    ctx.addPart(ctx.bodyGroup, earGeo, dark, s * 0.12, 0.91, 0.54, 0.1, 0, -s * 0.14);
    ctx.addPart(ctx.bodyGroup, eyeGeo, ctx.eyeMat, s * 0.1, 0.76, 0.72);
  }

  // Bushy wolf tail
  const tail = new THREE.Group();
  tail.position.set(0, 0.54, -0.52);
  const bush = ctx.geo(new THREE.SphereGeometry(0.12, 10, 8));
  bush.scale(0.85, 0.95, 2.35);
  ctx.addPart(tail, bush, coat, 0, -0.06, -0.26, -0.32);
  ctx.bodyGroup.add(tail);

  const legs = addQuadrupedLegs(ctx, coat, belly, {
    frontZ: 0.34,
    backZ: -0.36,
    spreadX: 0.17,
    hipY: 0.46,
    radiusTop: 0.075,
    radiusBot: 0.052,
    length: 0.46,
  });

  return finishVisual('dog', ctx, (gp, el, mv) => animateQuadruped(ctx, legs, tail, gp, el, mv, 0.5, 0.048, 0.46));
}

// --- 5. Cetacean / Whale ---
function buildWhale(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('whale');
  const ocean = ctx.mat(0x28567a, { roughness: 0.28, metalness: 0.12, emissive: 0x0a2136, emissiveIntensity: 0.2 });
  const belly = ctx.mat(0xc8e0f0, { roughness: 0.35 });

  const bodyGeo = ctx.geo(new THREE.SphereGeometry(0.36, 16, 12));
  bodyGeo.scale(0.88, 0.78, 2.05);
  ctx.addPart(ctx.bodyGroup, bodyGeo, ocean, 0, 0.42, 0.12);

  const bellyGeo = ctx.geo(new THREE.SphereGeometry(0.31, 14, 10));
  bellyGeo.scale(0.84, 0.55, 1.72);
  ctx.addPart(ctx.bodyGroup, bellyGeo, belly, 0, 0.27, 0.18);

  // Dorsal fin
  const dorsalGeo = ctx.geo(new THREE.ConeGeometry(0.14, 0.32, 6));
  dorsalGeo.scale(0.35, 1.0, 1.25);
  ctx.addPart(ctx.bodyGroup, dorsalGeo, ocean, 0, 0.74, -0.05, -0.32);

  // Pectoral flippers
  const flipGeo = ctx.geo(new THREE.SphereGeometry(0.18, 10, 8));
  flipGeo.scale(1.85, 0.2, 0.78);
  const flipL = new THREE.Group();
  flipL.position.set(-0.26, 0.3, 0.26);
  ctx.addPart(flipL, flipGeo, ocean, -0.18, -0.02, -0.04, 0, 0.32, 0.2);
  const flipR = new THREE.Group();
  flipR.position.set(0.26, 0.3, 0.26);
  ctx.addPart(flipR, flipGeo, ocean, 0.18, -0.02, -0.04, 0, -0.32, -0.2);
  ctx.bodyGroup.add(flipL, flipR);

  const eyeGeo = ctx.geo(new THREE.SphereGeometry(0.042, 8, 8));
  for (const s of [-1, 1] as const) {
    ctx.addPart(ctx.bodyGroup, eyeGeo, ctx.eyeMat, s * 0.25, 0.44, 0.58);
  }

  // Horizontal undulating tail fluke
  const tailPivot = new THREE.Group();
  tailPivot.position.set(0, 0.4, -0.56);
  const peduncle = ctx.geo(new THREE.CylinderGeometry(0.13, 0.06, 0.44, 10));
  peduncle.rotateX(Math.PI * 0.5);
  ctx.addPart(tailPivot, peduncle, ocean, 0, 0, -0.2);
  const flukeGeo = ctx.geo(new THREE.SphereGeometry(0.24, 10, 8));
  flukeGeo.scale(1.9, 0.16, 0.62);
  ctx.addPart(tailPivot, flukeGeo, ocean, 0, 0, -0.44);
  ctx.bodyGroup.add(tailPivot);

  return finishVisual('whale', ctx, (gp, el, mv) => {
    const p = mv ? gp * 0.85 : el * 2.5;
    const amp = mv ? 0.38 : 0.14;
    tailPivot.rotation.x = Math.sin(p) * amp;
    ctx.bodyGroup.position.y = 0.06 + Math.sin(p - 0.6) * (mv ? 0.05 : 0.02);
    flipL.rotation.z = Math.sin(p) * 0.18;
    flipR.rotation.z = -Math.sin(p) * 0.18;
  });
}

// --- 6. Pinniped / Seal ---
function buildSeal(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('seal');
  const coat = ctx.mat(0x5a6570, { roughness: 0.42, metalness: 0.08 });
  const dark = ctx.mat(0x282f36, { roughness: 0.38 });

  const bodyGeo = ctx.geo(new THREE.SphereGeometry(0.31, 14, 12));
  bodyGeo.scale(0.88, 0.74, 1.9);
  ctx.addPart(ctx.bodyGroup, bodyGeo, coat, 0, 0.28, -0.02);

  const headGeo = ctx.geo(new THREE.SphereGeometry(0.19, 12, 10));
  ctx.addPart(ctx.bodyGroup, headGeo, coat, 0, 0.44, 0.58);
  ctx.addPart(ctx.bodyGroup, ctx.geo(new THREE.SphereGeometry(0.05, 8, 6)), dark, 0, 0.42, 0.78);

  const eyeGeo = ctx.geo(new THREE.SphereGeometry(0.044, 8, 8));
  for (const s of [-1, 1] as const) {
    ctx.addPart(ctx.bodyGroup, eyeGeo, ctx.eyeMat, s * 0.12, 0.49, 0.7);
  }

  const flipGeo = ctx.geo(new THREE.SphereGeometry(0.16, 10, 8));
  flipGeo.scale(1.6, 0.22, 0.75);
  const flipL = new THREE.Group();
  flipL.position.set(-0.24, 0.16, 0.24);
  ctx.addPart(flipL, flipGeo, dark, -0.14, -0.04, 0, 0, 0.25, 0.15);
  const flipR = new THREE.Group();
  flipR.position.set(0.24, 0.16, 0.24);
  ctx.addPart(flipR, flipGeo, dark, 0.14, -0.04, 0, 0, -0.25, -0.15);
  ctx.bodyGroup.add(flipL, flipR);

  const tail = new THREE.Group();
  tail.position.set(0, 0.18, -0.58);
  for (const s of [-1, 1] as const) {
    ctx.addPart(tail, flipGeo, dark, s * 0.11, -0.02, -0.18, 0, s * 0.45, 0);
  }
  ctx.bodyGroup.add(tail);

  return finishVisual('seal', ctx, (gp, el, mv) => {
    const p = mv ? gp : el * 2.4;
    flipL.rotation.y = mv ? Math.sin(p) * 0.4 : 0;
    flipR.rotation.y = mv ? -Math.sin(p) * 0.4 : 0;
    tail.rotation.y = Math.sin(p) * (mv ? 0.28 : 0.08);
    ctx.bodyGroup.position.y = mv ? Math.abs(Math.sin(p)) * 0.05 : 0;
  });
}

// --- 7. Hoofed Ungulate (Deer / Artiodactyla / Perissodactyla) ---
function buildHoofed(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('hoofed');
  const hide = ctx.mat(0xa66a3c, { roughness: 0.78, emissive: 0x261408, emissiveIntensity: 0.14 });
  const cream = ctx.mat(0xebd8b7, { roughness: 0.84 });
  const antlerMat = ctx.mat(0xd7c7a3, { roughness: 0.65 });
  const hoofMat = ctx.mat(0x231b14, { roughness: 0.45 });

  const torsoGeo = ctx.geo(new THREE.SphereGeometry(0.27, 14, 12));
  torsoGeo.scale(0.8, 0.88, 1.75);
  ctx.addPart(ctx.bodyGroup, torsoGeo, hide, 0, 0.56, -0.04);

  const neckGeo = ctx.geo(new THREE.CylinderGeometry(0.11, 0.16, 0.42, 10));
  ctx.addPart(ctx.bodyGroup, neckGeo, hide, 0, 0.78, 0.42, 0.35);

  const headGeo = ctx.geo(new THREE.SphereGeometry(0.15, 12, 10));
  headGeo.scale(0.88, 0.85, 1.45);
  ctx.addPart(ctx.bodyGroup, headGeo, hide, 0, 0.94, 0.6);

  // Branching antlers + alert ears
  const beamGeo = ctx.geo(new THREE.CylinderGeometry(0.018, 0.026, 0.34, 6));
  beamGeo.translate(0, 0.17, 0);
  const tineGeo = ctx.geo(new THREE.CylinderGeometry(0.013, 0.018, 0.18, 6));
  tineGeo.translate(0, 0.09, 0);
  const earGeo = ctx.geo(new THREE.ConeGeometry(0.055, 0.18, 6));
  const eyeGeo = ctx.geo(new THREE.SphereGeometry(0.032, 8, 8));
  for (const s of [-1, 1] as const) {
    ctx.addPart(ctx.bodyGroup, beamGeo, antlerMat, s * 0.08, 1.03, 0.52, -0.22, 0, -s * 0.36);
    ctx.addPart(ctx.bodyGroup, tineGeo, antlerMat, s * 0.16, 1.18, 0.5, 0.45, 0, -s * 0.15);
    ctx.addPart(ctx.bodyGroup, earGeo, hide, s * 0.14, 0.99, 0.48, -0.25, 0, -s * 0.65);
    ctx.addPart(ctx.bodyGroup, eyeGeo, ctx.eyeMat, s * 0.095, 0.97, 0.69);
  }

  const tail = new THREE.Group();
  tail.position.set(0, 0.62, -0.5);
  ctx.addPart(tail, ctx.geo(new THREE.ConeGeometry(0.065, 0.18, 6)), cream, 0, 0.02, -0.06, -0.8);
  ctx.bodyGroup.add(tail);

  const legs = addQuadrupedLegs(ctx, hide, hoofMat, {
    frontZ: 0.32,
    backZ: -0.34,
    spreadX: 0.16,
    hipY: 0.52,
    radiusTop: 0.062,
    radiusBot: 0.042,
    length: 0.52,
    pawRadius: 0.055,
  });

  return finishVisual('hoofed', ctx, (gp, el, mv) => animateQuadruped(ctx, legs, tail, gp, el, mv, 0.55, 0.05, 0.3));
}

// --- 8. Elephant (Proboscidea) ---
function buildElephant(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('elephant');
  const gray = ctx.mat(0x7c8085, { roughness: 0.86, emissive: 0x16181a, emissiveIntensity: 0.14 });
  const ivory = ctx.mat(0xf5eedc, { roughness: 0.32 });
  const dark = ctx.mat(0x45484c, { roughness: 0.85 });

  const bodyGeo = ctx.geo(new THREE.SphereGeometry(0.45, 16, 12));
  bodyGeo.scale(0.95, 0.92, 1.32);
  ctx.addPart(ctx.bodyGroup, bodyGeo, gray, 0, 0.62, -0.06);

  const headGeo = ctx.geo(new THREE.SphereGeometry(0.32, 14, 12));
  ctx.addPart(ctx.bodyGroup, headGeo, gray, 0, 0.72, 0.52);

  // Big flapping ears
  const earGeo = ctx.geo(new THREE.SphereGeometry(0.28, 12, 10));
  earGeo.scale(0.2, 1.05, 0.9);
  const earL = new THREE.Group();
  earL.position.set(-0.26, 0.76, 0.44);
  ctx.addPart(earL, earGeo, gray, -0.1, -0.03, -0.06, 0, 0.45, 0);
  const earR = new THREE.Group();
  earR.position.set(0.26, 0.76, 0.44);
  ctx.addPart(earR, earGeo, gray, 0.1, -0.03, -0.06, 0, -0.45, 0);
  ctx.bodyGroup.add(earL, earR);

  // Trunk
  const trunkPivot = new THREE.Group();
  trunkPivot.position.set(0, 0.62, 0.78);
  const t1 = ctx.geo(new THREE.CylinderGeometry(0.09, 0.065, 0.36, 8));
  t1.translate(0, -0.18, 0);
  ctx.addPart(trunkPivot, t1, gray, 0, 0, 0, 0.32);
  const t2 = ctx.geo(new THREE.CylinderGeometry(0.062, 0.042, 0.28, 8));
  t2.translate(0, -0.14, 0);
  ctx.addPart(trunkPivot, t2, gray, 0, -0.33, 0.1, 0.85);
  ctx.bodyGroup.add(trunkPivot);

  // Ivory tusks & eyes
  const tuskGeo = ctx.geo(new THREE.ConeGeometry(0.042, 0.36, 8));
  const eyeGeo = ctx.geo(new THREE.SphereGeometry(0.038, 8, 8));
  for (const s of [-1, 1] as const) {
    ctx.addPart(ctx.bodyGroup, tuskGeo, ivory, s * 0.15, 0.56, 0.86, Math.PI * 0.38, 0, -s * 0.18);
    ctx.addPart(ctx.bodyGroup, eyeGeo, ctx.eyeMat, s * 0.2, 0.79, 0.74);
  }

  const tail = new THREE.Group();
  tail.position.set(0, 0.55, -0.62);
  const tailGeo = ctx.geo(new THREE.CylinderGeometry(0.025, 0.02, 0.34, 6));
  tailGeo.translate(0, -0.17, 0);
  ctx.addPart(tail, tailGeo, dark, 0, 0, 0, -0.25);
  ctx.bodyGroup.add(tail);

  const legs = addQuadrupedLegs(ctx, gray, dark, {
    frontZ: 0.26,
    backZ: -0.34,
    spreadX: 0.25,
    hipY: 0.44,
    radiusTop: 0.135,
    radiusBot: 0.12,
    length: 0.44,
    pawRadius: 0.135,
  });

  return finishVisual('elephant', ctx, (gp, el, mv) => {
    animateQuadruped(ctx, legs, tail, gp, el, mv, 0.28, 0.035, 0.22);
    trunkPivot.rotation.x = Math.sin(mv ? gp * 0.7 : el * 2.2) * 0.24;
    const flap = Math.sin(el * 3.1) * 0.16;
    earL.rotation.y = flap;
    earR.rotation.y = -flap;
  });
}

// --- 9. Bat (Chiroptera) ---
function buildBat(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('bat');
  const fur = ctx.mat(0x3a2f3d, { roughness: 0.78, emissive: 0x160f1a, emissiveIntensity: 0.2 });
  const wingMat = ctx.mat(0x251d2a, { roughness: 0.58, side: THREE.DoubleSide });

  const bodyGeo = ctx.geo(new THREE.SphereGeometry(0.24, 12, 10));
  bodyGeo.scale(0.85, 0.85, 1.45);
  ctx.addPart(ctx.bodyGroup, bodyGeo, fur, 0, 0.36, 0);

  const headGeo = ctx.geo(new THREE.SphereGeometry(0.17, 12, 10));
  ctx.addPart(ctx.bodyGroup, headGeo, fur, 0, 0.44, 0.36);

  const earGeo = ctx.geo(new THREE.ConeGeometry(0.065, 0.24, 6));
  const eyeGeo = ctx.geo(new THREE.SphereGeometry(0.034, 8, 8));
  for (const s of [-1, 1] as const) {
    ctx.addPart(ctx.bodyGroup, earGeo, fur, s * 0.11, 0.63, 0.34, 0.15, 0, -s * 0.22);
    ctx.addPart(ctx.bodyGroup, eyeGeo, ctx.eyeMat, s * 0.085, 0.47, 0.49);
  }

  // Outstretched leathery wings
  const wingGeo = ctx.geo(new THREE.BoxGeometry(0.76, 0.025, 0.46));
  const makeWing = (side: -1 | 1) => {
    const p = new THREE.Group();
    p.position.set(side * 0.16, 0.4, 0.06);
    ctx.addPart(p, wingGeo, wingMat, side * 0.38, 0.05, -0.06, 0.08, -side * 0.16, side * 0.12);
    ctx.bodyGroup.add(p);
    return p;
  };
  const wingL = makeWing(-1);
  const wingR = makeWing(1);

  return finishVisual('bat', ctx, (gp, el, mv) => {
    const p = mv ? gp * 1.4 : el * 4.5;
    const flap = Math.sin(p) * (mv ? 0.55 : 0.16);
    wingL.rotation.z = flap;
    wingR.rotation.z = -flap;
    ctx.bodyGroup.position.y = 0.08 + Math.cos(p) * (mv ? 0.06 : 0.02);
  });
}

// --- 10. Great Ape (Hominidae / Hominoidea) ---
function buildApe(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('ape');
  const fur = ctx.mat(0x3a2c24, { roughness: 0.86, emissive: 0x120c08, emissiveIntensity: 0.15 });
  const skin = ctx.mat(0x7c5c48, { roughness: 0.7 });

  // Broad knuckle-walking chest + angled back
  const torsoGeo = ctx.geo(new THREE.SphereGeometry(0.32, 14, 12));
  torsoGeo.scale(0.96, 0.92, 1.32);
  ctx.addPart(ctx.bodyGroup, torsoGeo, fur, 0, 0.54, 0.04, -0.35);

  const headGeo = ctx.geo(new THREE.SphereGeometry(0.22, 14, 12));
  ctx.addPart(ctx.bodyGroup, headGeo, fur, 0, 0.82, 0.38);

  const faceGeo = ctx.geo(new THREE.SphereGeometry(0.145, 10, 8));
  faceGeo.scale(1.0, 0.92, 0.82);
  ctx.addPart(ctx.bodyGroup, faceGeo, skin, 0, 0.78, 0.54);

  const earGeo = ctx.geo(new THREE.SphereGeometry(0.06, 8, 6));
  const eyeGeo = ctx.geo(new THREE.SphereGeometry(0.034, 8, 8));
  for (const s of [-1, 1] as const) {
    ctx.addPart(ctx.bodyGroup, earGeo, skin, s * 0.21, 0.82, 0.4);
    ctx.addPart(ctx.bodyGroup, eyeGeo, ctx.eyeMat, s * 0.075, 0.83, 0.62);
  }

  // Longer front arms + shorter hind legs (authentic knuckle-walking ape proportions)
  const frontGeo = ctx.geo(new THREE.CylinderGeometry(0.088, 0.072, 0.56, 8));
  frontGeo.translate(0, -0.28, 0);
  const backGeo = ctx.geo(new THREE.CylinderGeometry(0.095, 0.074, 0.42, 8));
  backGeo.translate(0, -0.21, 0);
  const handGeo = ctx.geo(new THREE.SphereGeometry(0.082, 8, 6));

  const legs: QuadLeg[] = [];
  const specs = [
    { x: -0.25, y: 0.56, z: 0.28, g: frontGeo, len: 0.56, ph: 0 },
    { x: 0.25, y: 0.56, z: 0.28, g: frontGeo, len: 0.56, ph: Math.PI },
    { x: -0.21, y: 0.42, z: -0.32, g: backGeo, len: 0.42, ph: Math.PI },
    { x: 0.21, y: 0.42, z: -0.32, g: backGeo, len: 0.42, ph: 0 },
  ];
  for (const s of specs) {
    const p = new THREE.Group();
    p.position.set(s.x, s.y, s.z);
    ctx.addPart(p, s.g, fur, 0, 0, 0);
    ctx.addPart(p, handGeo, skin, 0, -s.len + 0.03, 0.02);
    ctx.bodyGroup.add(p);
    legs.push({ pivot: p, phaseOffset: s.ph });
  }

  return finishVisual('ape', ctx, (gp, el, mv) => animateQuadruped(ctx, legs, null, gp, el, mv, 0.42, 0.045, 0));
}

// --- 11. Primate (Monkey / Lemur) ---
function buildPrimate(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('primate');
  const fur = ctx.mat(0x8d5b34, { roughness: 0.82, emissive: 0x221308, emissiveIntensity: 0.14 });
  const face = ctx.mat(0xd7ae86, { roughness: 0.72 });

  const torsoGeo = ctx.geo(new THREE.SphereGeometry(0.22, 14, 10));
  torsoGeo.scale(0.84, 0.84, 1.78);
  ctx.addPart(ctx.bodyGroup, torsoGeo, fur, 0, 0.44, 0);

  const headGeo = ctx.geo(new THREE.SphereGeometry(0.18, 12, 10));
  ctx.addPart(ctx.bodyGroup, headGeo, fur, 0, 0.62, 0.46);
  ctx.addPart(ctx.bodyGroup, ctx.geo(new THREE.SphereGeometry(0.12, 10, 8)), face, 0, 0.58, 0.58);

  const earGeo = ctx.geo(new THREE.SphereGeometry(0.06, 8, 6));
  const eyeGeo = ctx.geo(new THREE.SphereGeometry(0.036, 8, 8));
  for (const s of [-1, 1] as const) {
    ctx.addPart(ctx.bodyGroup, earGeo, face, s * 0.17, 0.64, 0.46);
    ctx.addPart(ctx.bodyGroup, eyeGeo, ctx.eyeMat, s * 0.07, 0.63, 0.65);
  }

  // Long curled monkey tail
  const tail = new THREE.Group();
  tail.position.set(0, 0.48, -0.38);
  const t1 = ctx.geo(new THREE.CylinderGeometry(0.032, 0.04, 0.46, 8));
  t1.rotateX(Math.PI * 0.5);
  t1.translate(0, 0, -0.23);
  ctx.addPart(tail, t1, fur, 0, 0, 0, 0.52);
  const t2 = ctx.geo(new THREE.CylinderGeometry(0.025, 0.032, 0.36, 8));
  t2.rotateX(Math.PI * 0.5);
  t2.translate(0, 0, -0.18);
  ctx.addPart(tail, t2, fur, 0, 0.22, -0.38, 1.2);
  ctx.bodyGroup.add(tail);

  const legs = addQuadrupedLegs(ctx, fur, face, {
    frontZ: 0.28,
    backZ: -0.28,
    spreadX: 0.15,
    hipY: 0.4,
    radiusTop: 0.062,
    radiusBot: 0.048,
    length: 0.4,
  });

  return finishVisual('primate', ctx, (gp, el, mv) => animateQuadruped(ctx, legs, tail, gp, el, mv, 0.5, 0.05, 0.35));
}

// --- 12. Rabbit / Lagomorph ---
function buildRabbit(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('rabbit');
  const fur = ctx.mat(0xc9b9a6, { roughness: 0.88, emissive: 0x241e18, emissiveIntensity: 0.12 });
  const white = ctx.mat(0xf5f2eb, { roughness: 0.9 });
  const pink = ctx.mat(0xe09aa6, { roughness: 0.72 });

  const bodyGeo = ctx.geo(new THREE.SphereGeometry(0.3, 14, 12));
  bodyGeo.scale(0.88, 0.92, 1.38);
  ctx.addPart(ctx.bodyGroup, bodyGeo, fur, 0, 0.34, -0.04);

  const headGeo = ctx.geo(new THREE.SphereGeometry(0.2, 12, 10));
  ctx.addPart(ctx.bodyGroup, headGeo, fur, 0, 0.5, 0.42);
  ctx.addPart(ctx.bodyGroup, ctx.geo(new THREE.SphereGeometry(0.036, 8, 6)), pink, 0, 0.47, 0.62);

  // Iconic long rabbit ears
  const earGeo = ctx.geo(new THREE.SphereGeometry(0.065, 10, 8));
  earGeo.scale(0.75, 3.2, 0.45);
  const eyeGeo = ctx.geo(new THREE.SphereGeometry(0.038, 8, 8));
  for (const s of [-1, 1] as const) {
    ctx.addPart(ctx.bodyGroup, earGeo, fur, s * 0.095, 0.78, 0.36, -0.22, 0, -s * 0.15);
    ctx.addPart(ctx.bodyGroup, eyeGeo, ctx.eyeMat, s * 0.12, 0.54, 0.55);
  }

  // Fluffy cotton tail
  ctx.addPart(ctx.bodyGroup, ctx.geo(new THREE.SphereGeometry(0.11, 10, 8)), white, 0, 0.34, -0.48);

  const legs = addQuadrupedLegs(ctx, fur, white, {
    frontZ: 0.24,
    backZ: -0.22,
    spreadX: 0.17,
    hipY: 0.24,
    radiusTop: 0.08,
    radiusBot: 0.06,
    length: 0.24,
  });

  return finishVisual('rabbit', ctx, (gp, el, mv) => {
    const hop = mv ? Math.abs(Math.sin(gp * 0.8)) : 0;
    ctx.bodyGroup.position.y = hop * 0.16;
    for (const l of legs) {
      l.pivot.rotation.x = mv ? Math.sin(gp * 0.8 + (l.phaseOffset === 0 ? 0 : 0.4)) * 0.48 : 0;
    }
    ctx.bodyGroup.rotation.x = mv ? Math.cos(gp * 0.8) * 0.12 : Math.sin(el * 2.5) * 0.02;
  });
}

// --- 13. Rodent (Squirrel / Mouse) ---
function buildRodent(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('rodent');
  const fur = ctx.mat(0xa06436, { roughness: 0.84, emissive: 0x241408, emissiveIntensity: 0.14 });
  const belly = ctx.mat(0xe8d5bc, { roughness: 0.86 });

  const bodyGeo = ctx.geo(new THREE.SphereGeometry(0.25, 14, 10));
  bodyGeo.scale(0.86, 0.86, 1.48);
  ctx.addPart(ctx.bodyGroup, bodyGeo, fur, 0, 0.32, -0.02);

  const headGeo = ctx.geo(new THREE.SphereGeometry(0.17, 12, 10));
  headGeo.scale(0.95, 0.88, 1.25);
  ctx.addPart(ctx.bodyGroup, headGeo, fur, 0, 0.44, 0.42);

  const earGeo = ctx.geo(new THREE.SphereGeometry(0.068, 8, 6));
  earGeo.scale(0.9, 1.1, 0.45);
  const eyeGeo = ctx.geo(new THREE.SphereGeometry(0.036, 8, 8));
  for (const s of [-1, 1] as const) {
    ctx.addPart(ctx.bodyGroup, earGeo, fur, s * 0.12, 0.58, 0.36);
    ctx.addPart(ctx.bodyGroup, eyeGeo, ctx.eyeMat, s * 0.1, 0.47, 0.54);
  }

  // Plumed squirrel tail curving upward
  const tail = new THREE.Group();
  tail.position.set(0, 0.38, -0.38);
  const plume = ctx.geo(new THREE.SphereGeometry(0.16, 12, 10));
  plume.scale(0.85, 2.2, 0.9);
  ctx.addPart(tail, plume, fur, 0, 0.24, -0.14, -0.45);
  ctx.bodyGroup.add(tail);

  const legs = addQuadrupedLegs(ctx, fur, belly, {
    frontZ: 0.24,
    backZ: -0.22,
    spreadX: 0.15,
    hipY: 0.22,
    radiusTop: 0.06,
    radiusBot: 0.045,
    length: 0.22,
  });

  return finishVisual('rodent', ctx, (gp, el, mv) => animateQuadruped(ctx, legs, tail, gp, el, mv, 0.55, 0.05, 0.38));
}

// --- 14. Marsupial (Wallaby / Opossum) ---
function buildMarsupial(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('marsupial');
  const fur = ctx.mat(0xb87a4b, { roughness: 0.84, emissive: 0x261508, emissiveIntensity: 0.14 });
  const cream = ctx.mat(0xead9be, { roughness: 0.86 });

  const bodyGeo = ctx.geo(new THREE.SphereGeometry(0.28, 14, 12));
  bodyGeo.scale(0.84, 0.92, 1.5);
  ctx.addPart(ctx.bodyGroup, bodyGeo, fur, 0, 0.46, -0.05, -0.25);

  const headGeo = ctx.geo(new THREE.SphereGeometry(0.16, 12, 10));
  headGeo.scale(0.88, 0.85, 1.45);
  ctx.addPart(ctx.bodyGroup, headGeo, fur, 0, 0.72, 0.44);

  const earGeo = ctx.geo(new THREE.ConeGeometry(0.06, 0.22, 6));
  const eyeGeo = ctx.geo(new THREE.SphereGeometry(0.034, 8, 8));
  for (const s of [-1, 1] as const) {
    ctx.addPart(ctx.bodyGroup, earGeo, fur, s * 0.11, 0.89, 0.38, -0.1, 0, -s * 0.18);
    ctx.addPart(ctx.bodyGroup, eyeGeo, ctx.eyeMat, s * 0.095, 0.75, 0.56);
  }

  // Thick counterbalancing tail
  const tail = new THREE.Group();
  tail.position.set(0, 0.36, -0.45);
  const tGeo = ctx.geo(new THREE.ConeGeometry(0.095, 0.68, 8));
  tGeo.rotateX(-Math.PI * 0.5);
  tGeo.translate(0, 0, -0.34);
  ctx.addPart(tail, tGeo, fur, 0, 0, 0, -0.12);
  ctx.bodyGroup.add(tail);

  const legs = addQuadrupedLegs(ctx, fur, cream, {
    frontZ: 0.28,
    backZ: -0.24,
    spreadX: 0.17,
    hipY: 0.38,
    radiusTop: 0.08,
    radiusBot: 0.055,
    length: 0.38,
  });

  return finishVisual('marsupial', ctx, (gp, el, mv) => {
    const hop = mv ? Math.abs(Math.sin(gp * 0.85)) : 0;
    ctx.bodyGroup.position.y = hop * 0.14;
    for (const l of legs) {
      l.pivot.rotation.x = mv ? Math.sin(gp * 0.85) * 0.48 : 0;
    }
    tail.rotation.x = mv ? -Math.sin(gp * 0.85) * 0.2 : Math.sin(el * 2) * 0.05;
  });
}

// --- 15. Platypus / Monotreme ---
function buildPlatypus(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('platypus');
  const fur = ctx.mat(0x523928, { roughness: 0.72, emissive: 0x170e08, emissiveIntensity: 0.15 });
  const billMat = ctx.mat(0x475569, { roughness: 0.4 });

  const bodyGeo = ctx.geo(new THREE.SphereGeometry(0.28, 14, 10));
  bodyGeo.scale(0.95, 0.64, 1.75);
  ctx.addPart(ctx.bodyGroup, bodyGeo, fur, 0, 0.24, 0);

  // Iconic flat duck bill
  const billGeo = ctx.geo(new THREE.SphereGeometry(0.14, 12, 8));
  billGeo.scale(1.1, 0.32, 1.85);
  ctx.addPart(ctx.bodyGroup, billGeo, billMat, 0, 0.22, 0.66);

  // Broad flat beaver tail
  const tail = new THREE.Group();
  tail.position.set(0, 0.22, -0.46);
  const tailGeo = ctx.geo(new THREE.SphereGeometry(0.16, 10, 8));
  tailGeo.scale(1.15, 0.28, 1.9);
  ctx.addPart(tail, tailGeo, fur, 0, -0.02, -0.24);
  ctx.bodyGroup.add(tail);

  const eyeGeo = ctx.geo(new THREE.SphereGeometry(0.034, 8, 8));
  for (const s of [-1, 1] as const) {
    ctx.addPart(ctx.bodyGroup, eyeGeo, ctx.eyeMat, s * 0.14, 0.34, 0.44);
  }

  const legs = addQuadrupedLegs(ctx, fur, billMat, {
    frontZ: 0.28,
    backZ: -0.26,
    spreadX: 0.22,
    hipY: 0.18,
    radiusTop: 0.065,
    radiusBot: 0.06,
    length: 0.18,
    pawRadius: 0.095,
  });

  return finishVisual('platypus', ctx, (gp, el, mv) => animateQuadruped(ctx, legs, tail, gp, el, mv, 0.42, 0.03, 0.32));
}

// --- 16. Early Mammal (Morganucodon / Juramaia ancestor) ---
function buildEarlyMammal(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('mammal');
  const fur = ctx.mat(0x7c5338, { roughness: 0.84, emissive: 0x1e1109, emissiveIntensity: 0.15 });
  const cream = ctx.mat(0xd7be9d, { roughness: 0.86 });
  const nose = ctx.mat(0x2a1d17, { roughness: 0.5 });

  const bodyGeo = ctx.geo(new THREE.SphereGeometry(0.24, 14, 10));
  bodyGeo.scale(0.85, 0.82, 1.75);
  ctx.addPart(ctx.bodyGroup, bodyGeo, fur, 0, 0.34, 0);

  const headGeo = ctx.geo(new THREE.SphereGeometry(0.16, 12, 10));
  headGeo.scale(0.92, 0.86, 1.38);
  ctx.addPart(ctx.bodyGroup, headGeo, fur, 0, 0.42, 0.48);

  const snoutGeo = ctx.geo(new THREE.ConeGeometry(0.08, 0.22, 8));
  snoutGeo.rotateX(Math.PI * 0.5);
  ctx.addPart(ctx.bodyGroup, snoutGeo, cream, 0, 0.38, 0.72);
  ctx.addPart(ctx.bodyGroup, ctx.geo(new THREE.SphereGeometry(0.032, 8, 6)), nose, 0, 0.39, 0.83);

  const earGeo = ctx.geo(new THREE.SphereGeometry(0.065, 8, 6));
  earGeo.scale(0.85, 1.0, 0.45);
  const eyeGeo = ctx.geo(new THREE.SphereGeometry(0.034, 8, 8));
  for (const s of [-1, 1] as const) {
    ctx.addPart(ctx.bodyGroup, earGeo, fur, s * 0.12, 0.54, 0.44);
    ctx.addPart(ctx.bodyGroup, eyeGeo, ctx.eyeMat, s * 0.095, 0.45, 0.6);
  }

  const tail = new THREE.Group();
  tail.position.set(0, 0.34, -0.4);
  const tailGeo = ctx.geo(new THREE.ConeGeometry(0.055, 0.65, 8));
  tailGeo.rotateX(-Math.PI * 0.5);
  tailGeo.translate(0, 0, -0.32);
  ctx.addPart(tail, tailGeo, fur, 0, 0, 0, 0.14);
  ctx.bodyGroup.add(tail);

  const legs = addQuadrupedLegs(ctx, fur, cream, {
    frontZ: 0.28,
    backZ: -0.26,
    spreadX: 0.16,
    hipY: 0.26,
    radiusTop: 0.058,
    radiusBot: 0.044,
    length: 0.26,
  });

  return finishVisual('mammal', ctx, (gp, el, mv) => animateQuadruped(ctx, legs, tail, gp, el, mv, 0.52, 0.04, 0.34));
}

// --- 17. Penguin ---
function buildPenguin(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('penguin');
  const black = ctx.mat(0x1e242b, { roughness: 0.48 });
  const white = ctx.mat(0xf4f7fa, { roughness: 0.65 });
  const orange = ctx.mat(0xf59e0b, { roughness: 0.45 });

  const bodyGeo = ctx.geo(new THREE.SphereGeometry(0.32, 14, 12));
  bodyGeo.scale(0.88, 1.48, 0.82);
  ctx.addPart(ctx.bodyGroup, bodyGeo, black, 0, 0.58, 0);

  const bellyGeo = ctx.geo(new THREE.SphereGeometry(0.27, 12, 10));
  bellyGeo.scale(0.82, 1.32, 0.55);
  ctx.addPart(ctx.bodyGroup, bellyGeo, white, 0, 0.54, 0.13);

  ctx.addPart(ctx.bodyGroup, ctx.geo(new THREE.SphereGeometry(0.2, 12, 10)), black, 0, 1.06, 0.04);

  const beakGeo = ctx.geo(new THREE.ConeGeometry(0.06, 0.2, 6));
  beakGeo.rotateX(Math.PI * 0.5);
  ctx.addPart(ctx.bodyGroup, beakGeo, orange, 0, 1.04, 0.28);

  const eyeGeo = ctx.geo(new THREE.SphereGeometry(0.034, 8, 8));
  const footGeo = ctx.geo(new THREE.SphereGeometry(0.09, 8, 6));
  footGeo.scale(0.95, 0.35, 1.5);
  for (const s of [-1, 1] as const) {
    ctx.addPart(ctx.bodyGroup, eyeGeo, white, s * 0.12, 1.1, 0.18);
    ctx.addPart(ctx.bodyGroup, footGeo, orange, s * 0.12, 0.04, 0.08);
  }

  const wingGeo = ctx.geo(new THREE.SphereGeometry(0.11, 10, 8));
  wingGeo.scale(0.32, 2.35, 0.72);
  const wL = new THREE.Group();
  wL.position.set(-0.27, 0.78, 0.02);
  ctx.addPart(wL, wingGeo, black, -0.04, -0.18, 0, 0, 0, -0.18);
  const wR = new THREE.Group();
  wR.position.set(0.27, 0.78, 0.02);
  ctx.addPart(wR, wingGeo, black, 0.04, -0.18, 0, 0, 0, 0.18);
  ctx.bodyGroup.add(wL, wR);

  return finishVisual('penguin', ctx, (gp, el, mv) => {
    ctx.bodyGroup.rotation.z = mv ? Math.sin(gp) * 0.18 : Math.sin(el * 2) * 0.03;
    ctx.bodyGroup.position.y = mv ? Math.abs(Math.sin(gp)) * 0.05 : 0;
    const flap = Math.sin(mv ? gp : el * 3) * (mv ? 0.28 : 0.08);
    wL.rotation.z = -0.2 + flap;
    wR.rotation.z = 0.2 - flap;
  });
}

// --- 18. Ancestral Bird (Aves) ---
function buildBird(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('bird');
  const plumage = ctx.mat(0x2563eb, { roughness: 0.62, emissive: 0x0b2256, emissiveIntensity: 0.18 });
  const breast = ctx.mat(0xf59e0b, { roughness: 0.7 });
  const beakMat = ctx.mat(0xfbbf24, { roughness: 0.42 });

  const bodyGeo = ctx.geo(new THREE.SphereGeometry(0.26, 14, 12));
  bodyGeo.scale(0.84, 0.86, 1.48);
  ctx.addPart(ctx.bodyGroup, bodyGeo, plumage, 0, 0.46, 0, -0.2);

  const breastGeo = ctx.geo(new THREE.SphereGeometry(0.22, 12, 10));
  breastGeo.scale(0.82, 0.85, 1.05);
  ctx.addPart(ctx.bodyGroup, breastGeo, breast, 0, 0.43, 0.14);

  ctx.addPart(ctx.bodyGroup, ctx.geo(new THREE.SphereGeometry(0.16, 12, 10)), plumage, 0, 0.72, 0.34);

  // Crest + Beak
  ctx.addPart(ctx.bodyGroup, ctx.geo(new THREE.ConeGeometry(0.05, 0.16, 5)), plumage, 0, 0.88, 0.28, -0.45);
  const beakGeo = ctx.geo(new THREE.ConeGeometry(0.055, 0.22, 6));
  beakGeo.rotateX(Math.PI * 0.5);
  ctx.addPart(ctx.bodyGroup, beakGeo, beakMat, 0, 0.71, 0.56);

  const eyeGeo = ctx.geo(new THREE.SphereGeometry(0.034, 8, 8));
  for (const s of [-1, 1] as const) {
    ctx.addPart(ctx.bodyGroup, eyeGeo, ctx.eyeMat, s * 0.1, 0.75, 0.44);
  }

  // Feathered wings
  const wingGeo = ctx.geo(new THREE.SphereGeometry(0.24, 10, 8));
  wingGeo.scale(1.85, 0.18, 0.85);
  const wL = new THREE.Group();
  wL.position.set(-0.2, 0.54, 0.04);
  ctx.addPart(wL, wingGeo, plumage, -0.26, 0.02, -0.05, 0, 0.22, 0.15);
  const wR = new THREE.Group();
  wR.position.set(0.2, 0.54, 0.04);
  ctx.addPart(wR, wingGeo, plumage, 0.26, 0.02, -0.05, 0, -0.22, -0.15);
  ctx.bodyGroup.add(wL, wR);

  // Tail fan
  const tail = new THREE.Group();
  tail.position.set(0, 0.42, -0.36);
  const fanGeo = ctx.geo(new THREE.BoxGeometry(0.26, 0.03, 0.38));
  ctx.addPart(tail, fanGeo, plumage, 0, 0.04, -0.18, 0.22);
  ctx.bodyGroup.add(tail);

  // Bipedal legs
  const legGeo = ctx.geo(new THREE.CylinderGeometry(0.028, 0.022, 0.32, 6));
  legGeo.translate(0, -0.16, 0);
  const legL = new THREE.Group();
  legL.position.set(-0.09, 0.32, -0.02);
  ctx.addPart(legL, legGeo, beakMat, 0, 0, 0);
  const legR = new THREE.Group();
  legR.position.set(0.09, 0.32, -0.02);
  ctx.addPart(legR, legGeo, beakMat, 0, 0, 0);
  ctx.bodyGroup.add(legL, legR);

  return finishVisual('bird', ctx, (gp, el, mv) => {
    const p = mv ? gp * 1.1 : el * 3.5;
    legL.rotation.x = mv ? Math.sin(gp) * 0.55 : 0;
    legR.rotation.x = mv ? -Math.sin(gp) * 0.55 : 0;
    const flap = Math.sin(p) * (mv ? 0.5 : 0.1);
    wL.rotation.z = flap;
    wR.rotation.z = -flap;
    ctx.bodyGroup.position.y = mv ? Math.abs(Math.sin(gp)) * 0.07 : 0;
    tail.rotation.x = Math.sin(p * 0.7) * 0.14;
  });
}

// --- 19. Dinosaur / Archosaur (Dinosauria / Archosauria) ---
function buildDinosaur(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('dinosaur');
  const scaleMat = ctx.mat(0x4d7c4a, { roughness: 0.68, emissive: 0x122611, emissiveIntensity: 0.16 });
  const crestMat = ctx.mat(0xc2542b, { roughness: 0.58 });
  const bellyMat = ctx.mat(0xc7c292, { roughness: 0.78 });

  const torsoGeo = ctx.geo(new THREE.SphereGeometry(0.28, 14, 12));
  torsoGeo.scale(0.78, 0.88, 1.55);
  ctx.addPart(ctx.bodyGroup, torsoGeo, scaleMat, 0, 0.56, 0);

  const neckGeo = ctx.geo(new THREE.CylinderGeometry(0.11, 0.16, 0.34, 8));
  ctx.addPart(ctx.bodyGroup, neckGeo, scaleMat, 0, 0.74, 0.36, 0.58);

  const headGeo = ctx.geo(new THREE.BoxGeometry(0.22, 0.2, 0.38));
  ctx.addPart(ctx.bodyGroup, headGeo, scaleMat, 0, 0.88, 0.6);
  ctx.addPart(ctx.bodyGroup, ctx.geo(new THREE.ConeGeometry(0.05, 0.18, 5)), crestMat, 0, 1.02, 0.54, -0.35);

  // Tiny theropod arms
  const armGeo = ctx.geo(new THREE.CylinderGeometry(0.032, 0.025, 0.22, 6));
  const eyeGeo = ctx.geo(new THREE.SphereGeometry(0.036, 8, 8));
  for (const s of [-1, 1] as const) {
    ctx.addPart(ctx.bodyGroup, armGeo, scaleMat, s * 0.19, 0.54, 0.3, 0.7);
    ctx.addPart(ctx.bodyGroup, eyeGeo, crestMat, s * 0.115, 0.91, 0.66);
  }

  // Long counterbalancing tail
  const tail = new THREE.Group();
  tail.position.set(0, 0.58, -0.38);
  const tGeo = ctx.geo(new THREE.ConeGeometry(0.13, 0.85, 8));
  tGeo.rotateX(-Math.PI * 0.5);
  tGeo.translate(0, 0, -0.42);
  ctx.addPart(tail, tGeo, scaleMat, 0, 0, 0, 0.08);
  ctx.bodyGroup.add(tail);

  // Muscular bipedal hind legs
  const legGeo = ctx.geo(new THREE.CylinderGeometry(0.11, 0.065, 0.52, 8));
  legGeo.translate(0, -0.26, 0);
  const footGeo = ctx.geo(new THREE.SphereGeometry(0.1, 8, 6));
  footGeo.scale(1.0, 0.4, 1.65);

  const legL = new THREE.Group();
  legL.position.set(-0.18, 0.52, -0.06);
  ctx.addPart(legL, legGeo, scaleMat, 0, 0, 0);
  ctx.addPart(legL, footGeo, bellyMat, 0, -0.5, 0.08);

  const legR = new THREE.Group();
  legR.position.set(0.18, 0.52, -0.06);
  ctx.addPart(legR, legGeo, scaleMat, 0, 0, 0);
  ctx.addPart(legR, footGeo, bellyMat, 0, -0.5, 0.08);
  ctx.bodyGroup.add(legL, legR);

  return finishVisual('dinosaur', ctx, (gp, el, mv) => {
    legL.rotation.x = mv ? Math.sin(gp) * 0.55 : 0;
    legR.rotation.x = mv ? -Math.sin(gp) * 0.55 : 0;
    ctx.bodyGroup.position.y = mv ? Math.abs(Math.sin(gp)) * 0.06 : 0;
    tail.rotation.y = Math.sin(mv ? gp : el * 2.2) * (mv ? 0.3 : 0.1);
  });
}

// --- 20. Crocodilian ---
function buildCroc(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('croc');
  const scale = ctx.mat(0x3f5e36, { roughness: 0.62, emissive: 0x0f1c0c, emissiveIntensity: 0.16 });
  const ridge = ctx.mat(0x273b21, { roughness: 0.58 });

  const bodyGeo = ctx.geo(new THREE.SphereGeometry(0.24, 12, 10));
  bodyGeo.scale(1.05, 0.56, 2.2);
  ctx.addPart(ctx.bodyGroup, bodyGeo, scale, 0, 0.2, 0);

  // Long armored snout
  const snoutGeo = ctx.geo(new THREE.BoxGeometry(0.22, 0.13, 0.56));
  ctx.addPart(ctx.bodyGroup, snoutGeo, scale, 0, 0.21, 0.72);

  // Dorsal scute bumps
  const scuteGeo = ctx.geo(new THREE.ConeGeometry(0.045, 0.08, 4));
  for (let i = 0; i < 6; i++) {
    ctx.addPart(ctx.bodyGroup, scuteGeo, ridge, 0, 0.34, 0.34 - i * 0.15);
  }

  const eyeGeo = ctx.geo(new THREE.SphereGeometry(0.04, 8, 8));
  for (const s of [-1, 1] as const) {
    ctx.addPart(ctx.bodyGroup, eyeGeo, ctx.eyeMat, s * 0.1, 0.3, 0.54);
  }

  // Ridged swimming tail
  const tail = new THREE.Group();
  tail.position.set(0, 0.18, -0.5);
  const tGeo = ctx.geo(new THREE.ConeGeometry(0.14, 0.72, 6));
  tGeo.rotateX(-Math.PI * 0.5);
  tGeo.translate(0, 0, -0.36);
  ctx.addPart(tail, tGeo, scale, 0, 0, 0);
  ctx.bodyGroup.add(tail);

  const legs = addQuadrupedLegs(ctx, scale, ridge, {
    frontZ: 0.3,
    backZ: -0.32,
    spreadX: 0.26,
    hipY: 0.16,
    radiusTop: 0.068,
    radiusBot: 0.052,
    length: 0.16,
  });

  return finishVisual('croc', ctx, (gp, el, mv) => {
    animateQuadruped(ctx, legs, tail, gp, el, mv, 0.45, 0.025, 0.38);
    ctx.bodyGroup.rotation.y = mv ? Math.sin(gp) * 0.12 : 0;
  });
}

// --- 21. Turtle (Testudines) ---
function buildTurtle(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('turtle');
  const shell = ctx.mat(0x4d6b3c, { roughness: 0.52, emissive: 0x131f0d, emissiveIntensity: 0.16 });
  const rim = ctx.mat(0x8d6e42, { roughness: 0.65 });
  const skin = ctx.mat(0x6c8c56, { roughness: 0.72 });

  // Domed carapace
  const domeGeo = ctx.geo(new THREE.SphereGeometry(0.42, 16, 12, 0, Math.PI * 2, 0, Math.PI * 0.58));
  domeGeo.scale(0.95, 0.85, 1.18);
  ctx.addPart(ctx.bodyGroup, domeGeo, shell, 0, 0.18, 0);

  const rimGeo = ctx.geo(new THREE.TorusGeometry(0.41, 0.055, 8, 20));
  rimGeo.rotateX(Math.PI * 0.5);
  rimGeo.scale(0.95, 1.0, 1.18);
  ctx.addPart(ctx.bodyGroup, rimGeo, rim, 0, 0.18, 0);

  // Head + neck
  const neckGeo = ctx.geo(new THREE.CylinderGeometry(0.08, 0.1, 0.24, 8));
  neckGeo.rotateX(Math.PI * 0.36);
  ctx.addPart(ctx.bodyGroup, neckGeo, skin, 0, 0.25, 0.52);
  ctx.addPart(ctx.bodyGroup, ctx.geo(new THREE.SphereGeometry(0.125, 10, 8)), skin, 0, 0.3, 0.68);

  const eyeGeo = ctx.geo(new THREE.SphereGeometry(0.032, 8, 8));
  for (const s of [-1, 1] as const) {
    ctx.addPart(ctx.bodyGroup, eyeGeo, ctx.eyeMat, s * 0.08, 0.34, 0.75);
  }

  const tail = new THREE.Group();
  tail.position.set(0, 0.18, -0.46);
  const tGeo = ctx.geo(new THREE.ConeGeometry(0.05, 0.18, 6));
  tGeo.rotateX(-Math.PI * 0.5);
  ctx.addPart(tail, tGeo, skin, 0, 0, -0.06);
  ctx.bodyGroup.add(tail);

  const legs = addQuadrupedLegs(ctx, skin, rim, {
    frontZ: 0.26,
    backZ: -0.26,
    spreadX: 0.3,
    hipY: 0.18,
    radiusTop: 0.08,
    radiusBot: 0.07,
    length: 0.18,
  });

  return finishVisual('turtle', ctx, (gp, el, mv) => animateQuadruped(ctx, legs, tail, gp, el, mv, 0.38, 0.02, 0.2));
}

// --- 22. Serpent / Snake (true sinusoidal slither!) ---
function buildSnake(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('snake');
  const scaleA = ctx.mat(0x2e8b57, { roughness: 0.35, metalness: 0.1, emissive: 0x0a2e1a, emissiveIntensity: 0.18 });
  const scaleB = ctx.mat(0x84cc16, { roughness: 0.42 });
  const tongueMat = ctx.mat(0xef4444, { roughness: 0.4 });

  const segs: THREE.Group[] = [];
  const count = 9;
  for (let i = 0; i < count; i++) {
    const g = new THREE.Group();
    const frac = i / (count - 1);
    const r = i === 0 ? 0.15 : Math.max(0.042, 0.135 * (1 - frac * 0.7));
    const sGeo = ctx.geo(new THREE.SphereGeometry(r, 10, 8));
    sGeo.scale(1.05, 0.78, i === 0 ? 1.45 : 1.35);
    ctx.addPart(g, sGeo, i % 2 === 0 ? scaleA : scaleB, 0, r * 0.85, 0);
    if (i === 0) {
      const eyeGeo = ctx.geo(new THREE.SphereGeometry(0.036, 8, 8));
      for (const s of [-1, 1] as const) {
        ctx.addPart(g, eyeGeo, ctx.eyeMat, s * 0.1, 0.17, 0.1);
      }
      ctx.addPart(g, ctx.geo(new THREE.BoxGeometry(0.025, 0.015, 0.16)), tongueMat, 0, 0.1, 0.25);
    }
    g.position.set(0, 0, 0.65 - i * 0.185);
    ctx.bodyGroup.add(g);
    segs.push(g);
  }

  return finishVisual('snake', ctx, (gp, el, mv) => {
    const phase = mv ? gp * 1.15 : el * 2.4;
    const amp = mv ? 0.18 : 0.04;
    for (let i = 0; i < segs.length; i++) {
      const wave = Math.sin(phase - i * 0.72) * amp * (0.4 + 0.6 * (i / segs.length));
      segs[i].position.x = wave;
      segs[i].rotation.y = Math.cos(phase - i * 0.72) * amp * 1.4;
    }
  });
}

// --- 23. Lizard / Ancestral Reptile (Squamata / Amniota / Reptilia) ---
function buildLizard(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('lizard');
  const green = ctx.mat(0x4f9d53, { roughness: 0.48, emissive: 0x112b13, emissiveIntensity: 0.16 });
  const crest = ctx.mat(0xd97706, { roughness: 0.5 });

  const bodyGeo = ctx.geo(new THREE.SphereGeometry(0.22, 12, 10));
  bodyGeo.scale(0.88, 0.65, 2.0);
  ctx.addPart(ctx.bodyGroup, bodyGeo, green, 0, 0.22, 0.02);

  const headGeo = ctx.geo(new THREE.ConeGeometry(0.15, 0.34, 7));
  headGeo.rotateX(Math.PI * 0.5);
  headGeo.scale(1.0, 0.72, 1.0);
  ctx.addPart(ctx.bodyGroup, headGeo, green, 0, 0.27, 0.58);

  const spineGeo = ctx.geo(new THREE.ConeGeometry(0.03, 0.09, 4));
  for (let i = 0; i < 5; i++) {
    ctx.addPart(ctx.bodyGroup, spineGeo, crest, 0, 0.36, 0.34 - i * 0.16);
  }

  const eyeGeo = ctx.geo(new THREE.SphereGeometry(0.038, 8, 8));
  for (const s of [-1, 1] as const) {
    ctx.addPart(ctx.bodyGroup, eyeGeo, ctx.eyeMat, s * 0.095, 0.32, 0.54);
  }

  const tail = new THREE.Group();
  tail.position.set(0, 0.2, -0.4);
  const tGeo = ctx.geo(new THREE.ConeGeometry(0.095, 0.78, 7));
  tGeo.rotateX(-Math.PI * 0.5);
  tGeo.translate(0, 0, -0.39);
  ctx.addPart(tail, tGeo, green, 0, 0, 0);
  ctx.bodyGroup.add(tail);

  const legs = addQuadrupedLegs(ctx, green, crest, {
    frontZ: 0.3,
    backZ: -0.26,
    spreadX: 0.24,
    hipY: 0.18,
    radiusTop: 0.052,
    radiusBot: 0.038,
    length: 0.18,
  });

  return finishVisual('lizard', ctx, (gp, el, mv) => {
    animateQuadruped(ctx, legs, tail, gp, el, mv, 0.55, 0.025, 0.45);
    ctx.bodyGroup.rotation.y = mv ? Math.sin(gp) * 0.14 : 0;
  });
}

// --- 24. Frog (Anura) ---
function buildFrog(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('frog');
  const green = ctx.mat(0x34b249, { roughness: 0.32, metalness: 0.08, emissive: 0x0b2d12, emissiveIntensity: 0.18 });
  const gold = ctx.mat(0xfacc15, { roughness: 0.22 });

  const bodyGeo = ctx.geo(new THREE.SphereGeometry(0.32, 14, 12));
  bodyGeo.scale(1.05, 0.72, 1.18);
  ctx.addPart(ctx.bodyGroup, bodyGeo, green, 0, 0.28, 0.02, -0.18);

  // Bulging golden frog eyes
  const eyeBallGeo = ctx.geo(new THREE.SphereGeometry(0.095, 10, 8));
  const pupilGeo = ctx.geo(new THREE.SphereGeometry(0.055, 8, 8));
  for (const s of [-1, 1] as const) {
    ctx.addPart(ctx.bodyGroup, eyeBallGeo, gold, s * 0.18, 0.48, 0.26);
    ctx.addPart(ctx.bodyGroup, pupilGeo, ctx.eyeMat, s * 0.21, 0.5, 0.33);
  }

  const legs = addQuadrupedLegs(ctx, green, green, {
    frontZ: 0.22,
    backZ: -0.2,
    spreadX: 0.26,
    hipY: 0.2,
    radiusTop: 0.075,
    radiusBot: 0.055,
    length: 0.2,
    pawRadius: 0.085,
  });

  return finishVisual('frog', ctx, (gp, el, mv) => {
    const hop = mv ? Math.abs(Math.sin(gp * 0.78)) : 0;
    ctx.bodyGroup.position.y = hop * 0.22;
    ctx.bodyGroup.rotation.x = mv ? Math.cos(gp * 0.78) * 0.18 : Math.sin(el * 3) * 0.02;
    for (const l of legs) {
      l.pivot.rotation.x = mv ? Math.sin(gp * 0.78) * 0.6 : 0;
    }
  });
}

// --- 25. Early Tetrapod / Salamander (Tiktaalik / Tetrapoda / Amphibia) ---
function buildSalamander(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('salamander');
  const skin = ctx.mat(0x2f5d62, { roughness: 0.35, metalness: 0.08, emissive: 0x0b1f22, emissiveIntensity: 0.2 });
  const spot = ctx.mat(0xf59e0b, { roughness: 0.4 });

  const bodyGeo = ctx.geo(new THREE.SphereGeometry(0.22, 12, 10));
  bodyGeo.scale(1.0, 0.62, 2.05);
  ctx.addPart(ctx.bodyGroup, bodyGeo, skin, 0, 0.2, 0.02);

  // Broad flat Tiktaalik/salamander head
  const headGeo = ctx.geo(new THREE.SphereGeometry(0.2, 12, 10));
  headGeo.scale(1.18, 0.56, 1.32);
  ctx.addPart(ctx.bodyGroup, headGeo, skin, 0, 0.22, 0.56);

  // Golden amphibian spots + eyes
  const spotGeo = ctx.geo(new THREE.SphereGeometry(0.048, 8, 6));
  const eyeGeo = ctx.geo(new THREE.SphereGeometry(0.042, 8, 8));
  for (const s of [-1, 1] as const) {
    ctx.addPart(ctx.bodyGroup, eyeGeo, spot, s * 0.11, 0.3, 0.62);
    ctx.addPart(ctx.bodyGroup, spotGeo, spot, s * 0.1, 0.31, 0.16);
    ctx.addPart(ctx.bodyGroup, spotGeo, spot, s * 0.09, 0.3, -0.14);
  }

  // Paddle tail
  const tail = new THREE.Group();
  tail.position.set(0, 0.2, -0.4);
  const tGeo = ctx.geo(new THREE.ConeGeometry(0.11, 0.76, 8));
  tGeo.rotateX(-Math.PI * 0.5);
  tGeo.scale(0.55, 1.35, 1.0);
  tGeo.translate(0, 0, -0.38);
  ctx.addPart(tail, tGeo, skin, 0, 0, 0);
  ctx.bodyGroup.add(tail);

  const legs = addQuadrupedLegs(ctx, skin, spot, {
    frontZ: 0.28,
    backZ: -0.26,
    spreadX: 0.24,
    hipY: 0.16,
    radiusTop: 0.056,
    radiusBot: 0.044,
    length: 0.16,
  });

  return finishVisual('salamander', ctx, (gp, el, mv) => {
    animateQuadruped(ctx, legs, tail, gp, el, mv, 0.5, 0.025, 0.45);
    ctx.bodyGroup.rotation.y = mv ? Math.sin(gp) * 0.16 : 0;
  });
}

// --- 26. Ray (Batoidea) ---
function buildRay(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('ray');
  const top = ctx.mat(0x334e68, { roughness: 0.35, metalness: 0.12, emissive: 0x0d1b2a, emissiveIntensity: 0.18 });
  const under = ctx.mat(0xd9e2ec, { roughness: 0.48 });

  const discGeo = ctx.geo(new THREE.SphereGeometry(0.32, 14, 10));
  discGeo.scale(1.15, 0.28, 1.45);
  ctx.addPart(ctx.bodyGroup, discGeo, top, 0, 0.22, 0.08);

  const bellyGeo = ctx.geo(new THREE.SphereGeometry(0.28, 12, 8));
  bellyGeo.scale(1.08, 0.18, 1.32);
  ctx.addPart(ctx.bodyGroup, bellyGeo, under, 0, 0.16, 0.08);

  // Broad, flat horizontal manta/stingray pectoral wings (squash X before ±90° Z rotation -> thin in Y, broad in Z!)
  const wingGeo = ctx.geo(new THREE.ConeGeometry(0.36, 0.68, 4));
  wingGeo.scale(0.18, 1.0, 1.32);
  const wL = new THREE.Group();
  wL.position.set(-0.2, 0.21, 0.08);
  ctx.addPart(wL, wingGeo, top, -0.28, 0, -0.04, 0, 0.18, Math.PI * 0.5);
  const wR = new THREE.Group();
  wR.position.set(0.2, 0.21, 0.08);
  ctx.addPart(wR, wingGeo, top, 0.28, 0, -0.04, 0, -0.18, -Math.PI * 0.5);
  ctx.bodyGroup.add(wL, wR);

  const eyeGeo = ctx.geo(new THREE.SphereGeometry(0.04, 8, 8));
  for (const s of [-1, 1] as const) {
    ctx.addPart(ctx.bodyGroup, eyeGeo, under, s * 0.14, 0.29, 0.34);
  }

  const tail = new THREE.Group();
  tail.position.set(0, 0.2, -0.35);
  const tGeo = ctx.geo(new THREE.ConeGeometry(0.04, 0.72, 6));
  tGeo.rotateX(-Math.PI * 0.5);
  tGeo.translate(0, 0, -0.36);
  ctx.addPart(tail, tGeo, top, 0, 0, 0);
  ctx.bodyGroup.add(tail);

  return finishVisual('ray', ctx, (gp, el, mv) => {
    const p = mv ? gp : el * 2.8;
    const flap = Math.sin(p) * (mv ? 0.32 : 0.12);
    wL.rotation.z = flap;
    wR.rotation.z = -flap;
    tail.rotation.y = Math.sin(p) * 0.28;
    ctx.bodyGroup.position.y = 0.06 + Math.sin(p) * 0.04;
  });
}

// --- 27. Shark (Chondrichthyes) ---
function buildShark(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('shark');
  const slate = ctx.mat(0x4b6378, { roughness: 0.32, metalness: 0.16, emissive: 0x101c26, emissiveIntensity: 0.18 });
  const belly = ctx.mat(0xe2e8f0, { roughness: 0.42 });

  const bodyGeo = ctx.geo(new THREE.SphereGeometry(0.28, 16, 12));
  bodyGeo.scale(0.82, 0.85, 2.35);
  ctx.addPart(ctx.bodyGroup, bodyGeo, slate, 0, 0.36, 0.08);

  const bellyGeo = ctx.geo(new THREE.SphereGeometry(0.24, 12, 10));
  bellyGeo.scale(0.78, 0.55, 1.9);
  ctx.addPart(ctx.bodyGroup, bellyGeo, belly, 0, 0.25, 0.12);

  // Iconic tall dorsal fin
  const dorsalGeo = ctx.geo(new THREE.ConeGeometry(0.14, 0.42, 5));
  dorsalGeo.scale(0.26, 1.0, 1.25);
  ctx.addPart(ctx.bodyGroup, dorsalGeo, slate, 0, 0.68, 0.08, -0.32);

  // Swept pectoral fins
  const pecGeo = ctx.geo(new THREE.ConeGeometry(0.14, 0.45, 5));
  pecGeo.scale(0.22, 1.0, 1.0);
  for (const s of [-1, 1] as const) {
    ctx.addPart(ctx.bodyGroup, pecGeo, slate, s * 0.28, 0.24, 0.2, 0, -s * 0.3, s * 1.25);
    ctx.addPart(ctx.bodyGroup, ctx.geo(new THREE.SphereGeometry(0.038, 8, 8)), ctx.eyeMat, s * 0.15, 0.4, 0.54);
  }

  // Sweeping heterocercal tail fin
  const tail = new THREE.Group();
  tail.position.set(0, 0.36, -0.52);
  const upperLobe = ctx.geo(new THREE.ConeGeometry(0.12, 0.44, 5));
  upperLobe.scale(0.22, 1.0, 1.1);
  ctx.addPart(tail, upperLobe, slate, 0, 0.14, -0.18, -0.68);
  const lowerLobe = ctx.geo(new THREE.ConeGeometry(0.08, 0.24, 5));
  lowerLobe.scale(0.22, 1.0, 1.0);
  ctx.addPart(tail, lowerLobe, slate, 0, -0.09, -0.14, Math.PI + 0.5);
  ctx.bodyGroup.add(tail);

  return finishVisual('shark', ctx, (gp, el, mv) => {
    const p = mv ? gp * 1.1 : el * 3.0;
    const amp = mv ? 0.42 : 0.15;
    tail.rotation.y = Math.sin(p) * amp;
    ctx.bodyGroup.rotation.y = -Math.sin(p) * (amp * 0.28);
    ctx.bodyGroup.position.y = 0.08 + Math.sin(el * 2.2) * 0.025;
  });
}

// --- 28. Ancestral Fish (Vertebrata / Gnathostomata / Osteichthyes) ---
function buildFish(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('fish');
  const teal = ctx.mat(0x2a9d8f, { roughness: 0.28, metalness: 0.28, emissive: 0x0a302b, emissiveIntensity: 0.22 });
  const silver = ctx.mat(0xbae6fd, { roughness: 0.24, metalness: 0.35 });
  const finMat = ctx.mat(0xf59e0b, { roughness: 0.45, transparent: true, opacity: 0.9 });

  const bodyGeo = ctx.geo(new THREE.SphereGeometry(0.28, 16, 12));
  bodyGeo.scale(0.68, 0.96, 1.95);
  ctx.addPart(ctx.bodyGroup, bodyGeo, teal, 0, 0.38, 0.06);

  const bellyGeo = ctx.geo(new THREE.SphereGeometry(0.24, 12, 10));
  bellyGeo.scale(0.62, 0.65, 1.65);
  ctx.addPart(ctx.bodyGroup, bellyGeo, silver, 0, 0.28, 0.1);

  // Dorsal fin
  const dorsalGeo = ctx.geo(new THREE.ConeGeometry(0.13, 0.28, 5));
  dorsalGeo.scale(0.22, 1.0, 1.5);
  ctx.addPart(ctx.bodyGroup, dorsalGeo, finMat, 0, 0.68, 0.04, -0.3);

  // Pectoral fins & glossy eyes
  const pecGeo = ctx.geo(new THREE.SphereGeometry(0.14, 8, 6));
  pecGeo.scale(1.4, 0.18, 0.72);
  const finL = new THREE.Group();
  finL.position.set(-0.18, 0.32, 0.2);
  ctx.addPart(finL, pecGeo, finMat, -0.1, -0.02, -0.04, 0, 0.4, 0.2);
  const finR = new THREE.Group();
  finR.position.set(0.18, 0.32, 0.2);
  ctx.addPart(finR, pecGeo, finMat, 0.1, -0.02, -0.04, 0, -0.4, -0.2);
  ctx.bodyGroup.add(finL, finR);

  const eyeRing = ctx.geo(new THREE.SphereGeometry(0.055, 10, 8));
  const pupil = ctx.geo(new THREE.SphereGeometry(0.036, 8, 8));
  for (const s of [-1, 1] as const) {
    ctx.addPart(ctx.bodyGroup, eyeRing, finMat, s * 0.15, 0.44, 0.4);
    ctx.addPart(ctx.bodyGroup, pupil, ctx.eyeMat, s * 0.175, 0.44, 0.42);
  }

  // Forked swimming tail
  const tail = new THREE.Group();
  tail.position.set(0, 0.38, -0.44);
  const lobeGeo = ctx.geo(new THREE.ConeGeometry(0.11, 0.34, 5));
  lobeGeo.scale(0.2, 1.0, 1.0);
  ctx.addPart(tail, lobeGeo, finMat, 0, 0.1, -0.16, -0.82);
  ctx.addPart(tail, lobeGeo, finMat, 0, -0.1, -0.16, Math.PI + 0.82);
  ctx.bodyGroup.add(tail);

  return finishVisual('fish', ctx, (gp, el, mv) => {
    const p = mv ? gp * 1.25 : el * 3.4;
    const amp = mv ? 0.48 : 0.16;
    tail.rotation.y = Math.sin(p) * amp;
    ctx.bodyGroup.rotation.y = -Math.sin(p) * (amp * 0.26);
    finL.rotation.y = Math.sin(p) * 0.28;
    finR.rotation.y = -Math.sin(p) * 0.28;
    ctx.bodyGroup.position.y = 0.08 + Math.sin(el * 2.6) * 0.03;
  });
}

// --- 29. Octopus / Mollusk ---
function buildOctopus(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('octopus');
  const coral = ctx.mat(0xd9467a, { roughness: 0.38, emissive: 0x3b0c1e, emissiveIntensity: 0.22 });
  const eyeGold = ctx.mat(0xfde047, { roughness: 0.25 });

  const mantleGeo = ctx.geo(new THREE.SphereGeometry(0.32, 14, 12));
  mantleGeo.scale(0.95, 1.18, 1.08);
  ctx.addPart(ctx.bodyGroup, mantleGeo, coral, 0, 0.56, -0.04, -0.25);

  for (const s of [-1, 1] as const) {
    ctx.addPart(ctx.bodyGroup, ctx.geo(new THREE.SphereGeometry(0.068, 8, 8)), eyeGold, s * 0.17, 0.38, 0.22);
    ctx.addPart(ctx.bodyGroup, ctx.geo(new THREE.SphereGeometry(0.038, 8, 8)), ctx.eyeMat, s * 0.19, 0.38, 0.27);
  }

  const tentGeo = ctx.geo(new THREE.ConeGeometry(0.06, 0.58, 7));
  tentGeo.rotateX(Math.PI * 0.5);
  tentGeo.translate(0, 0, 0.28);
  const tents: Array<{ pivot: THREE.Group; idx: number }> = [];
  for (let i = 0; i < 8; i++) {
    const angle = (i / 8) * Math.PI * 2;
    const p = new THREE.Group();
    p.position.set(Math.sin(angle) * 0.18, 0.18, Math.cos(angle) * 0.18);
    p.rotation.y = angle;
    ctx.addPart(p, tentGeo, coral, 0, -0.06, 0, 0.25);
    ctx.bodyGroup.add(p);
    tents.push({ pivot: p, idx: i });
  }

  return finishVisual('octopus', ctx, (gp, el, mv) => {
    const p = mv ? gp : el * 3.0;
    for (const t of tents) {
      t.pivot.rotation.x = Math.sin(p + t.idx * 0.85) * (mv ? 0.32 : 0.14);
    }
    ctx.bodyGroup.position.y = Math.abs(Math.sin(p * 0.5)) * (mv ? 0.08 : 0.03);
  });
}

// --- 30. Spider / Arachnid ---
function buildSpider(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('spider');
  const dark = ctx.mat(0x241f29, { roughness: 0.42, metalness: 0.16, emissive: 0x0e0a14, emissiveIntensity: 0.2 });
  const mark = ctx.mat(0xef4444, { roughness: 0.35, emissive: 0x7f1d1d, emissiveIntensity: 0.25 });

  const abdGeo = ctx.geo(new THREE.SphereGeometry(0.32, 14, 12));
  abdGeo.scale(0.95, 0.88, 1.22);
  ctx.addPart(ctx.bodyGroup, abdGeo, dark, 0, 0.34, -0.34);
  ctx.addPart(ctx.bodyGroup, ctx.geo(new THREE.SphereGeometry(0.11, 8, 6)), mark, 0, 0.56, -0.34);

  ctx.addPart(ctx.bodyGroup, ctx.geo(new THREE.SphereGeometry(0.2, 12, 10)), dark, 0, 0.28, 0.22);
  for (const s of [-1, 1] as const) {
    ctx.addPart(ctx.bodyGroup, ctx.geo(new THREE.SphereGeometry(0.038, 8, 6)), mark, s * 0.06, 0.34, 0.4);
    ctx.addPart(ctx.bodyGroup, ctx.geo(new THREE.SphereGeometry(0.025, 6, 6)), mark, s * 0.12, 0.33, 0.38);
  }

  const femur = ctx.geo(new THREE.CylinderGeometry(0.02, 0.024, 0.42, 6));
  femur.translate(0, 0.21, 0);
  const tibia = ctx.geo(new THREE.CylinderGeometry(0.014, 0.02, 0.56, 6));
  tibia.translate(0, -0.28, 0);

  const legs: Array<{ pivot: THREE.Group; baseRotY: number; phase: number; side: -1 | 1 }> = [];
  const yaws = [0.65, 0.22, -0.22, -0.68];
  for (const side of [-1, 1] as const) {
    yaws.forEach((yaw, i) => {
      const p = new THREE.Group();
      p.position.set(side * 0.15, 0.26, 0.24 - i * 0.1);
      ctx.addPart(p, femur, dark, 0, 0, 0, 0, 0, -side * 0.72);
      const knee = new THREE.Group();
      knee.position.set(side * 0.28, 0.3, 0);
      ctx.addPart(knee, tibia, dark, 0, 0, 0, 0, 0, side * 0.32);
      p.add(knee);
      p.rotation.y = side * yaw;
      ctx.bodyGroup.add(p);
      legs.push({ pivot: p, baseRotY: side * yaw, phase: (i + (side === 1 ? 1 : 0)) % 2 === 0 ? 0 : Math.PI, side });
    });
  }

  return finishVisual('spider', ctx, (gp, _el, mv) => {
    for (const l of legs) {
      l.pivot.rotation.y = l.baseRotY + (mv ? Math.sin(gp + l.phase) * 0.32 * l.side : 0);
      l.pivot.rotation.z = mv ? Math.max(0, Math.cos(gp + l.phase)) * 0.18 * l.side : 0;
    }
  });
}

// --- 31. Crustacean (Lobster / Crab) ---
function buildCrustacean(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('crustacean');
  const shell = ctx.mat(0xd94826, { roughness: 0.32, metalness: 0.18, emissive: 0x3b1006, emissiveIntensity: 0.2 });
  const clawMat = ctx.mat(0xf97316, { roughness: 0.36, metalness: 0.14 });

  const bodyGeo = ctx.geo(new THREE.SphereGeometry(0.24, 12, 10));
  bodyGeo.scale(1.05, 0.68, 1.7);
  ctx.addPart(ctx.bodyGroup, bodyGeo, shell, 0, 0.26, 0.08);

  // Segmented tail fan
  const tailGeo = ctx.geo(new THREE.SphereGeometry(0.18, 10, 8));
  tailGeo.scale(0.9, 0.55, 1.4);
  ctx.addPart(ctx.bodyGroup, tailGeo, shell, 0, 0.22, -0.46, -0.2);

  // Pincer claws
  const clawGeo = ctx.geo(new THREE.SphereGeometry(0.14, 10, 8));
  clawGeo.scale(0.75, 0.55, 1.65);
  const clawL = new THREE.Group();
  clawL.position.set(-0.24, 0.24, 0.44);
  ctx.addPart(clawL, clawGeo, clawMat, -0.06, 0, 0.22, 0, -0.22);
  const clawR = new THREE.Group();
  clawR.position.set(0.24, 0.24, 0.44);
  ctx.addPart(clawR, clawGeo, clawMat, 0.06, 0, 0.22, 0, 0.22);
  ctx.bodyGroup.add(clawL, clawR);

  for (const s of [-1, 1] as const) {
    ctx.addPart(ctx.bodyGroup, ctx.geo(new THREE.SphereGeometry(0.042, 8, 8)), ctx.eyeMat, s * 0.12, 0.38, 0.48);
  }

  const legs = addQuadrupedLegs(ctx, shell, clawMat, {
    frontZ: 0.24,
    backZ: -0.22,
    spreadX: 0.26,
    hipY: 0.2,
    radiusTop: 0.036,
    radiusBot: 0.025,
    length: 0.2,
  });

  return finishVisual('crustacean', ctx, (gp, el, mv) => {
    animateQuadruped(ctx, legs, null, gp, el, mv, 0.45, 0.02, 0);
    const snap = Math.sin(el * 3.5) * 0.12;
    clawL.rotation.y = snap;
    clawR.rotation.y = -snap;
  });
}

// --- 32. Butterfly (Lepidoptera) ---
function buildButterfly(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('butterfly');
  const bodyMat = ctx.mat(0x1f2937, { roughness: 0.55 });
  const wingMat = ctx.mat(0xf59e0b, { roughness: 0.35, metalness: 0.12, emissive: 0x7c2d12, emissiveIntensity: 0.24, side: THREE.DoubleSide });
  const wingAccent = ctx.mat(0x38bdf8, { roughness: 0.32, emissive: 0x0c4a6e, emissiveIntensity: 0.22 });

  const bodyGeo = ctx.geo(new THREE.CylinderGeometry(0.055, 0.045, 0.78, 8));
  bodyGeo.rotateX(Math.PI * 0.5);
  ctx.addPart(ctx.bodyGroup, bodyGeo, bodyMat, 0, 0.32, 0);
  ctx.addPart(ctx.bodyGroup, ctx.geo(new THREE.SphereGeometry(0.085, 8, 8)), bodyMat, 0, 0.34, 0.42);

  const foreGeo = ctx.geo(new THREE.SphereGeometry(0.32, 10, 8));
  foreGeo.scale(1.55, 0.08, 1.05);
  const hindGeo = ctx.geo(new THREE.SphereGeometry(0.22, 10, 8));
  hindGeo.scale(1.3, 0.08, 1.0);

  const makeWing = (s: -1 | 1) => {
    const p = new THREE.Group();
    p.position.set(s * 0.05, 0.35, 0.06);
    ctx.addPart(p, foreGeo, wingMat, s * 0.38, 0.04, 0.12, 0, -s * 0.18, s * 0.22);
    ctx.addPart(p, hindGeo, wingAccent, s * 0.28, 0.02, -0.22, 0, s * 0.18, s * 0.18);
    ctx.bodyGroup.add(p);
    return p;
  };
  const wL = makeWing(-1);
  const wR = makeWing(1);

  return finishVisual('butterfly', ctx, (gp, el, mv) => {
    const p = mv ? gp * 1.4 : el * 4.2;
    const flap = Math.sin(p) * (mv ? 0.65 : 0.28);
    wL.rotation.z = flap;
    wR.rotation.z = -flap;
    ctx.bodyGroup.position.y = 0.12 + Math.cos(p) * 0.05;
  });
}

// --- 32b. Worm / Nematode / Annelid ---
function buildWorm(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('worm');
  const cuticle = ctx.mat(0xe09f87, { roughness: 0.34, metalness: 0.06, emissive: 0x3b1b12, emissiveIntensity: 0.18 });
  const band = ctx.mat(0xc97b63, { roughness: 0.42 });

  const segs: THREE.Group[] = [];
  const count = 10;
  for (let i = 0; i < count; i++) {
    const g = new THREE.Group();
    const frac = i / (count - 1);
    // Smooth spindle taper at both head and tail (authentic roundworm/nematode profile)
    const profile = Math.sin(Math.PI * (0.1 + 0.8 * frac));
    const r = 0.045 + 0.085 * profile;
    const sGeo = ctx.geo(new THREE.SphereGeometry(r, 10, 8));
    sGeo.scale(1.0, 0.88, 1.45);
    ctx.addPart(g, sGeo, i % 3 === 1 ? band : cuticle, 0, r * 0.9, 0);
    g.position.set(0, 0, 0.72 - i * 0.16);
    ctx.bodyGroup.add(g);
    segs.push(g);
  }

  return finishVisual('worm', ctx, (gp, el, mv) => {
    const phase = mv ? gp * 1.35 : el * 3.0;
    const amp = mv ? 0.16 : 0.045;
    for (let i = 0; i < segs.length; i++) {
      segs[i].position.x = Math.sin(phase - i * 0.68) * amp;
      segs[i].rotation.y = Math.cos(phase - i * 0.68) * amp * 1.35;
    }
  });
}

// --- 32c. Echinoderm / Starfish ---
function buildStarfish(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('starfish');
  const bodyMat = ctx.mat(0xe06d3b, { roughness: 0.62, emissive: 0x3d1607, emissiveIntensity: 0.18 });
  const bumpMat = ctx.mat(0xfbbf24, { roughness: 0.55 });

  const centerGeo = ctx.geo(new THREE.SphereGeometry(0.24, 12, 8));
  centerGeo.scale(1.0, 0.48, 1.0);
  ctx.addPart(ctx.bodyGroup, centerGeo, bodyMat, 0, 0.11, 0);

  const armGeo = ctx.geo(new THREE.ConeGeometry(0.115, 0.54, 7));
  armGeo.rotateX(Math.PI * 0.5);
  armGeo.scale(1.0, 0.55, 1.0);
  armGeo.translate(0, 0, 0.27);
  const bumpGeo = ctx.geo(new THREE.SphereGeometry(0.032, 6, 6));

  const arms: Array<{ pivot: THREE.Group; idx: number }> = [];
  for (let i = 0; i < 5; i++) {
    const angle = (i / 5) * Math.PI * 2;
    const p = new THREE.Group();
    p.position.set(Math.sin(angle) * 0.14, 0.09, Math.cos(angle) * 0.14);
    p.rotation.y = angle;
    ctx.addPart(p, armGeo, bodyMat, 0, 0, 0);
    ctx.addPart(p, bumpGeo, bumpMat, 0, 0.06, 0.18);
    ctx.addPart(p, bumpGeo, bumpMat, 0, 0.045, 0.34);
    ctx.bodyGroup.add(p);
    arms.push({ pivot: p, idx: i });
  }

  return finishVisual('starfish', ctx, (gp, el, mv) => {
    const p = mv ? gp : el * 2.4;
    for (const a of arms) {
      a.pivot.rotation.x = Math.sin(p + a.idx * 1.25) * (mv ? 0.18 : 0.06);
    }
    ctx.bodyGroup.rotation.y = mv ? Math.sin(gp * 0.5) * 0.18 : 0;
  });
}

// --- 33. Early Metazoan / Jellyfish ---
function buildJellyfish(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('jellyfish');
  const bellMat = ctx.mat(0x67e8f9, { roughness: 0.18, metalness: 0.1, emissive: 0x0891b2, emissiveIntensity: 0.45, transparent: true, opacity: 0.82 });
  const coreMat = ctx.mat(0xf472b6, { roughness: 0.25, emissive: 0xdb2777, emissiveIntensity: 0.4 });

  const bell = ctx.addPart(
    ctx.bodyGroup,
    ctx.geo(new THREE.SphereGeometry(0.36, 16, 12, 0, Math.PI * 2, 0, Math.PI * 0.6)),
    bellMat,
    0,
    0.42,
    0,
  );
  ctx.addPart(ctx.bodyGroup, ctx.geo(new THREE.SphereGeometry(0.16, 10, 8)), coreMat, 0, 0.48, 0);

  const tendrilGeo = ctx.geo(new THREE.CylinderGeometry(0.02, 0.01, 0.44, 6));
  tendrilGeo.translate(0, -0.22, 0);
  const tendrils: THREE.Group[] = [];
  for (let i = 0; i < 6; i++) {
    const a = (i / 6) * Math.PI * 2;
    const g = new THREE.Group();
    g.position.set(Math.cos(a) * 0.2, 0.4, Math.sin(a) * 0.2);
    ctx.addPart(g, tendrilGeo, coreMat, 0, 0, 0);
    ctx.bodyGroup.add(g);
    tendrils.push(g);
  }

  return finishVisual('jellyfish', ctx, (gp, el, mv) => {
    const p = mv ? gp : el * 3.0;
    const pulse = 1 + Math.sin(p) * 0.14;
    bell.scale.set(pulse, 1 / Math.sqrt(pulse), pulse);
    ctx.bodyGroup.position.y = 0.08 + Math.sin(p) * 0.06;
    tendrils.forEach((t, idx) => {
      t.rotation.x = (mv ? -0.35 : 0) + Math.sin(p + idx) * 0.18;
    });
  });
}

// --- 34. Fungus / Mushroom ---
function buildMushroom(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('mushroom');
  const cap = ctx.mat(0xdc2626, { roughness: 0.55, emissive: 0x450a0a, emissiveIntensity: 0.18 });
  const stem = ctx.mat(0xfef3c7, { roughness: 0.78 });

  ctx.addPart(ctx.bodyGroup, ctx.geo(new THREE.CylinderGeometry(0.14, 0.18, 0.42, 10)), stem, 0, 0.28, 0);
  const capGeo = ctx.geo(new THREE.SphereGeometry(0.42, 16, 10, 0, Math.PI * 2, 0, Math.PI * 0.52));
  ctx.addPart(ctx.bodyGroup, capGeo, cap, 0, 0.44, 0);

  const spotGeo = ctx.geo(new THREE.SphereGeometry(0.06, 8, 6));
  for (let i = 0; i < 6; i++) {
    const a = (i / 6) * Math.PI * 2;
    ctx.addPart(ctx.bodyGroup, spotGeo, stem, Math.cos(a) * 0.26, 0.66, Math.sin(a) * 0.26);
  }
  for (const s of [-1, 1] as const) {
    ctx.addPart(ctx.bodyGroup, ctx.geo(new THREE.SphereGeometry(0.032, 8, 8)), ctx.eyeMat, s * 0.075, 0.34, 0.15);
  }

  return finishVisual('mushroom', ctx, (gp, el, mv) => {
    ctx.bodyGroup.position.y = mv ? Math.abs(Math.sin(gp)) * 0.12 : 0;
    ctx.bodyGroup.rotation.z = mv ? Math.sin(gp) * 0.16 : Math.sin(el * 2) * 0.03;
  });
}

// --- 35. Plant Ancestor / Sproutling ---
function buildPlant(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('plant');
  const leaf = ctx.mat(0x22c55e, { roughness: 0.48, emissive: 0x064e3b, emissiveIntensity: 0.22 });
  const stem = ctx.mat(0x84cc16, { roughness: 0.62 });

  ctx.addPart(ctx.bodyGroup, ctx.geo(new THREE.SphereGeometry(0.22, 12, 10)), stem, 0, 0.24, 0);
  ctx.addPart(ctx.bodyGroup, ctx.geo(new THREE.CylinderGeometry(0.045, 0.06, 0.36, 8)), stem, 0, 0.46, 0);

  const leafGeo = ctx.geo(new THREE.SphereGeometry(0.22, 10, 8));
  leafGeo.scale(1.65, 0.22, 0.78);
  const crown = new THREE.Group();
  crown.position.set(0, 0.64, 0);
  for (let i = 0; i < 3; i++) {
    const a = (i / 3) * Math.PI * 2;
    ctx.addPart(crown, leafGeo, leaf, Math.cos(a) * 0.22, 0.05, Math.sin(a) * 0.22, 0, -a, 0.32);
  }
  ctx.bodyGroup.add(crown);

  for (const s of [-1, 1] as const) {
    ctx.addPart(ctx.bodyGroup, ctx.geo(new THREE.SphereGeometry(0.035, 8, 8)), ctx.eyeMat, s * 0.09, 0.28, 0.2);
  }

  return finishVisual('plant', ctx, (gp, el, mv) => {
    crown.rotation.y = el * (mv ? 2.4 : 0.8);
    ctx.bodyGroup.position.y = mv ? Math.abs(Math.sin(gp)) * 0.09 : 0;
  });
}

// --- 36. LUCA / Microbe ---
function buildMicrobe(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('microbe');
  const membrane = ctx.mat(0x2dd4bf, { roughness: 0.18, metalness: 0.1, emissive: 0x0f766e, emissiveIntensity: 0.45, transparent: true, opacity: 0.78 });
  const nucleus = ctx.mat(0xfde047, { roughness: 0.22, emissive: 0xca8a04, emissiveIntensity: 0.55 });

  const cellGeo = ctx.geo(new THREE.SphereGeometry(0.28, 16, 12));
  cellGeo.scale(0.88, 0.82, 1.55);
  ctx.addPart(ctx.bodyGroup, cellGeo, membrane, 0, 0.34, 0.08);
  ctx.addPart(ctx.bodyGroup, ctx.geo(new THREE.SphereGeometry(0.13, 12, 10)), nucleus, 0, 0.34, 0.12);

  // Whipping flagellum segments
  const flagSegs: THREE.Group[] = [];
  const segGeo = ctx.geo(new THREE.SphereGeometry(0.036, 8, 6));
  for (let i = 0; i < 6; i++) {
    const g = new THREE.Group();
    g.position.set(0, 0.34, -0.36 - i * 0.12);
    ctx.addPart(g, segGeo, membrane, 0, 0, 0);
    ctx.bodyGroup.add(g);
    flagSegs.push(g);
  }

  return finishVisual('microbe', ctx, (gp, el, mv) => {
    const p = mv ? gp * 1.6 : el * 5.0;
    flagSegs.forEach((s, idx) => {
      s.position.x = Math.sin(p - idx * 0.85) * 0.12;
      s.position.y = 0.34 + Math.cos(p - idx * 0.85) * 0.08;
    });
    ctx.bodyGroup.position.y = 0.06 + Math.sin(el * 3.0) * 0.03;
  });
}

// --- 37. Sauropod Dinosaur (Diplodocus / Brachiosaurus / Titanosauria) ---
function buildSauropod(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('sauropod');
  const hide = ctx.mat(0x5f7d6e, { roughness: 0.72, emissive: 0x111e18, emissiveIntensity: 0.16 });
  const ridge = ctx.mat(0x3f574b, { roughness: 0.65 });
  const belly = ctx.mat(0xb8c4b0, { roughness: 0.82 });

  // Massive barrel torso
  const torsoGeo = ctx.geo(new THREE.SphereGeometry(0.32, 14, 12));
  torsoGeo.scale(0.86, 0.92, 1.48);
  ctx.addPart(ctx.bodyGroup, torsoGeo, hide, 0, 0.56, -0.02);

  // Towering gracefully curved neck + tiny sauropod head
  const neckPivot = new THREE.Group();
  neckPivot.position.set(0, 0.64, 0.36);
  const neck1 = ctx.geo(new THREE.CylinderGeometry(0.11, 0.17, 0.54, 10));
  ctx.addPart(neckPivot, neck1, hide, 0, 0.22, 0.14, 0.52);
  const neck2 = ctx.geo(new THREE.CylinderGeometry(0.075, 0.11, 0.56, 10));
  ctx.addPart(neckPivot, neck2, hide, 0, 0.64, 0.34, 0.32);
  const headGeo = ctx.geo(new THREE.SphereGeometry(0.115, 10, 8));
  headGeo.scale(0.82, 0.76, 1.38);
  ctx.addPart(neckPivot, headGeo, hide, 0, 0.92, 0.48);
  const eyeGeo = ctx.geo(new THREE.SphereGeometry(0.024, 8, 8));
  for (const s of [-1, 1] as const) {
    ctx.addPart(neckPivot, eyeGeo, ctx.eyeMat, s * 0.075, 0.95, 0.52);
  }
  ctx.bodyGroup.add(neckPivot);

  // Long counterbalancing whip tail
  const tail = new THREE.Group();
  tail.position.set(0, 0.56, -0.44);
  const tGeo = ctx.geo(new THREE.ConeGeometry(0.14, 1.15, 8));
  tGeo.rotateX(-Math.PI * 0.5);
  tGeo.translate(0, 0, -0.56);
  ctx.addPart(tail, tGeo, hide, 0, 0, 0, 0.06);
  ctx.bodyGroup.add(tail);

  // Dorsal spine bumps
  const bumpGeo = ctx.geo(new THREE.SphereGeometry(0.045, 6, 6));
  for (let i = 0; i < 5; i++) {
    ctx.addPart(ctx.bodyGroup, bumpGeo, ridge, 0, 0.84 - Math.abs(i - 2) * 0.025, 0.24 - i * 0.15);
  }

  const legs = addQuadrupedLegs(ctx, hide, belly, {
    frontZ: 0.28,
    backZ: -0.28,
    spreadX: 0.22,
    hipY: 0.48,
    radiusTop: 0.11,
    radiusBot: 0.09,
    length: 0.48,
  });

  return finishVisual('sauropod', ctx, (gp, el, mv) => {
    animateQuadruped(ctx, legs, tail, gp, el, mv, 0.42, 0.035, 0.34);
    neckPivot.rotation.x = Math.sin(mv ? gp * 0.5 : el * 1.4) * (mv ? 0.09 : 0.04);
    neckPivot.rotation.y = Math.sin(el * 1.1) * 0.08;
  });
}

// --- 38. Ceratopsian (Triceratops / Styracosaurus) ---
function buildCeratopsian(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('ceratopsian');
  const hide = ctx.mat(0x8c6244, { roughness: 0.72, emissive: 0x22150c, emissiveIntensity: 0.16 });
  const frillMat = ctx.mat(0xb84c2e, { roughness: 0.62, emissive: 0x2b1008, emissiveIntensity: 0.15 });
  const hornMat = ctx.mat(0xf2e8cf, { roughness: 0.38 });

  const torsoGeo = ctx.geo(new THREE.SphereGeometry(0.32, 14, 12));
  torsoGeo.scale(0.95, 0.92, 1.38);
  ctx.addPart(ctx.bodyGroup, torsoGeo, hide, 0, 0.42, -0.06);

  // Iconic wide scalloped frill + 3 horns
  const headGroup = new THREE.Group();
  headGroup.position.set(0, 0.46, 0.42);
  const skullGeo = ctx.geo(new THREE.BoxGeometry(0.26, 0.22, 0.36));
  ctx.addPart(headGroup, skullGeo, hide, 0, 0, 0.14);
  const beakGeo = ctx.geo(new THREE.ConeGeometry(0.11, 0.22, 5));
  beakGeo.rotateX(Math.PI * 0.55);
  ctx.addPart(headGroup, beakGeo, hornMat, 0, -0.04, 0.36);

  // Broad decorative neck frill
  const frillGeo = ctx.geo(new THREE.CylinderGeometry(0.34, 0.34, 0.055, 14));
  frillGeo.rotateX(Math.PI * 0.34);
  frillGeo.scale(1.15, 1.0, 0.9);
  ctx.addPart(headGroup, frillGeo, frillMat, 0, 0.22, -0.06);

  // 2 long brow horns + 1 nasal horn
  const browHorn = ctx.geo(new THREE.ConeGeometry(0.038, 0.38, 7));
  browHorn.rotateX(Math.PI * 0.42);
  for (const s of [-1, 1] as const) {
    ctx.addPart(headGroup, browHorn, hornMat, s * 0.11, 0.16, 0.24, 0, s * 0.12, 0);
    ctx.addPart(headGroup, ctx.geo(new THREE.SphereGeometry(0.032, 8, 8)), ctx.eyeMat, s * 0.135, 0.04, 0.18);
  }
  const noseHorn = ctx.geo(new THREE.ConeGeometry(0.03, 0.16, 6));
  noseHorn.rotateX(Math.PI * 0.18);
  ctx.addPart(headGroup, noseHorn, hornMat, 0, 0.1, 0.34);
  ctx.bodyGroup.add(headGroup);

  const tail = new THREE.Group();
  tail.position.set(0, 0.38, -0.46);
  const tGeo = ctx.geo(new THREE.ConeGeometry(0.11, 0.52, 7));
  tGeo.rotateX(-Math.PI * 0.5);
  tGeo.translate(0, 0, -0.25);
  ctx.addPart(tail, tGeo, hide, 0, 0, 0, -0.14);
  ctx.bodyGroup.add(tail);

  const legs = addQuadrupedLegs(ctx, hide, hornMat, {
    frontZ: 0.24,
    backZ: -0.28,
    spreadX: 0.25,
    hipY: 0.32,
    radiusTop: 0.095,
    radiusBot: 0.075,
    length: 0.32,
  });

  return finishVisual('ceratopsian', ctx, (gp, el, mv) => {
    animateQuadruped(ctx, legs, tail, gp, el, mv, 0.48, 0.035, 0.22);
    headGroup.rotation.x = Math.sin(mv ? gp : el * 1.6) * (mv ? 0.07 : 0.03);
  });
}

// --- 39. Stegosaur (Stegosaurus / Kentrosaurus) ---
function buildStegosaur(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('stegosaur');
  const hide = ctx.mat(0x4b7454, { roughness: 0.7, emissive: 0x101f13, emissiveIntensity: 0.16 });
  const plateMat = ctx.mat(0xc96c38, { roughness: 0.52, emissive: 0x331608, emissiveIntensity: 0.18 });
  const spikeMat = ctx.mat(0xeae0c8, { roughness: 0.38 });

  // High-arched back torso
  const torsoGeo = ctx.geo(new THREE.SphereGeometry(0.3, 14, 12));
  torsoGeo.scale(0.84, 1.05, 1.48);
  ctx.addPart(ctx.bodyGroup, torsoGeo, hide, 0, 0.44, -0.02);

  // Small low-slung head & neck
  const neckGeo = ctx.geo(new THREE.CylinderGeometry(0.07, 0.11, 0.3, 8));
  neckGeo.rotateX(Math.PI * 0.45);
  ctx.addPart(ctx.bodyGroup, neckGeo, hide, 0, 0.34, 0.48);
  const headGeo = ctx.geo(new THREE.SphereGeometry(0.1, 10, 8));
  headGeo.scale(0.8, 0.72, 1.45);
  ctx.addPart(ctx.bodyGroup, headGeo, hide, 0, 0.3, 0.68);
  for (const s of [-1, 1] as const) {
    ctx.addPart(ctx.bodyGroup, ctx.geo(new THREE.SphereGeometry(0.025, 8, 8)), ctx.eyeMat, s * 0.07, 0.33, 0.71);
  }

  // Two staggered rows of tall diamond dorsal plates!
  const plateGeo = ctx.geo(new THREE.OctahedronGeometry(0.16, 0));
  plateGeo.scale(0.22, 1.35, 0.85);
  const plateZ = [0.34, 0.16, -0.02, -0.2, -0.36];
  const plateScale = [0.68, 0.92, 1.15, 0.98, 0.72];
  for (let i = 0; i < plateZ.length; i++) {
    const s = i % 2 === 0 ? -1 : 1;
    const p = ctx.addPart(ctx.bodyGroup, plateGeo, plateMat, s * 0.065, 0.74 + (plateScale[i] - 0.8) * 0.1, plateZ[i]);
    p.scale.setScalar(plateScale[i]);
  }

  // Muscular tail with 4 thagomizer spikes!
  const tail = new THREE.Group();
  tail.position.set(0, 0.44, -0.44);
  const tGeo = ctx.geo(new THREE.ConeGeometry(0.12, 0.72, 7));
  tGeo.rotateX(-Math.PI * 0.5);
  tGeo.translate(0, 0, -0.36);
  ctx.addPart(tail, tGeo, hide, 0, 0, 0);
  const spikeGeo = ctx.geo(new THREE.ConeGeometry(0.026, 0.24, 6));
  for (const s of [-1, 1] as const) {
    ctx.addPart(tail, spikeGeo, spikeMat, s * 0.08, 0.05, -0.52, -0.2, 0, -s * 0.85);
    ctx.addPart(tail, spikeGeo, spikeMat, s * 0.06, 0.04, -0.64, -0.25, 0, -s * 0.95);
  }
  ctx.bodyGroup.add(tail);

  const legs = addQuadrupedLegs(ctx, hide, spikeMat, {
    frontZ: 0.24,
    backZ: -0.24,
    spreadX: 0.22,
    hipY: 0.34,
    radiusTop: 0.09,
    radiusBot: 0.072,
    length: 0.34,
  });

  return finishVisual('stegosaur', ctx, (gp, el, mv) =>
    animateQuadruped(ctx, legs, tail, gp, el, mv, 0.45, 0.03, 0.36),
  );
}

// --- 40. Ankylosaur (Ankylosaurus / Nodosauridae) ---
function buildAnkylosaur(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('ankylosaur');
  const armor = ctx.mat(0x6e6856, { roughness: 0.65, emissive: 0x1a1812, emissiveIntensity: 0.16 });
  const spikeMat = ctx.mat(0xd6cbb2, { roughness: 0.45 });
  const clubMat = ctx.mat(0x4f4a3d, { roughness: 0.6 });

  // Wide low domed armored carapace
  const shellGeo = ctx.geo(new THREE.SphereGeometry(0.38, 14, 10));
  shellGeo.scale(1.12, 0.56, 1.42);
  ctx.addPart(ctx.bodyGroup, shellGeo, armor, 0, 0.28, 0);

  // Lateral perimeter spikes + dorsal osteoderm rows
  const sideSpike = ctx.geo(new THREE.ConeGeometry(0.04, 0.16, 5));
  for (let i = 0; i < 4; i++) {
    const z = 0.28 - i * 0.19;
    for (const s of [-1, 1] as const) {
      ctx.addPart(ctx.bodyGroup, sideSpike, spikeMat, s * 0.42, 0.24, z, 0, 0, -s * Math.PI * 0.44);
      ctx.addPart(ctx.bodyGroup, sideSpike, spikeMat, s * 0.16, 0.47, z, 0, 0, -s * 0.18);
    }
  }

  // Boxy horned head
  const headGeo = ctx.geo(new THREE.BoxGeometry(0.24, 0.16, 0.28));
  ctx.addPart(ctx.bodyGroup, headGeo, armor, 0, 0.26, 0.6);
  for (const s of [-1, 1] as const) {
    ctx.addPart(ctx.bodyGroup, sideSpike, spikeMat, s * 0.14, 0.3, 0.5, -0.3, 0, -s * 0.9);
    ctx.addPart(ctx.bodyGroup, ctx.geo(new THREE.SphereGeometry(0.028, 8, 8)), ctx.eyeMat, s * 0.125, 0.29, 0.64);
  }

  // Heavy bony tail club!
  const tail = new THREE.Group();
  tail.position.set(0, 0.24, -0.48);
  const tShaft = ctx.geo(new THREE.CylinderGeometry(0.05, 0.095, 0.64, 7));
  tShaft.rotateX(Math.PI * 0.5);
  tShaft.translate(0, 0, -0.32);
  ctx.addPart(tail, tShaft, armor, 0, 0, 0);
  const clubGeo = ctx.geo(new THREE.SphereGeometry(0.14, 10, 8));
  clubGeo.scale(1.35, 0.72, 1.15);
  ctx.addPart(tail, clubGeo, clubMat, 0, 0, -0.68);
  ctx.bodyGroup.add(tail);

  const legs = addQuadrupedLegs(ctx, armor, spikeMat, {
    frontZ: 0.26,
    backZ: -0.26,
    spreadX: 0.3,
    hipY: 0.22,
    radiusTop: 0.088,
    radiusBot: 0.072,
    length: 0.22,
  });

  return finishVisual('ankylosaur', ctx, (gp, el, mv) =>
    animateQuadruped(ctx, legs, tail, gp, el, mv, 0.42, 0.022, 0.44),
  );
}

// --- 41. Hadrosaur (Parasaurolophus / Ornithopoda) ---
function buildHadrosaur(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('hadrosaur');
  const hide = ctx.mat(0x5b8266, { roughness: 0.66, emissive: 0x112416, emissiveIntensity: 0.16 });
  const crestMat = ctx.mat(0xd48b3b, { roughness: 0.52, emissive: 0x331c08, emissiveIntensity: 0.18 });
  const belly = ctx.mat(0xd7d1a8, { roughness: 0.8 });

  const torsoGeo = ctx.geo(new THREE.SphereGeometry(0.28, 14, 12));
  torsoGeo.scale(0.8, 0.9, 1.52);
  ctx.addPart(ctx.bodyGroup, torsoGeo, hide, 0, 0.52, 0);

  // Curved neck + duck-billed head + iconic swept-back Parasaurolophus crest!
  const neckGeo = ctx.geo(new THREE.CylinderGeometry(0.095, 0.14, 0.36, 8));
  ctx.addPart(ctx.bodyGroup, neckGeo, hide, 0, 0.72, 0.36, 0.55);

  const headGeo = ctx.geo(new THREE.SphereGeometry(0.125, 10, 8));
  headGeo.scale(0.85, 0.78, 1.55);
  ctx.addPart(ctx.bodyGroup, headGeo, hide, 0, 0.86, 0.58);

  const billGeo = ctx.geo(new THREE.BoxGeometry(0.15, 0.07, 0.2));
  ctx.addPart(ctx.bodyGroup, billGeo, belly, 0, 0.81, 0.75);

  // Swept-back cranial trumpet crest
  const crestGeo = ctx.geo(new THREE.CylinderGeometry(0.036, 0.055, 0.48, 8));
  ctx.addPart(ctx.bodyGroup, crestGeo, crestMat, 0, 1.04, 0.38, -0.88);

  for (const s of [-1, 1] as const) {
    ctx.addPart(ctx.bodyGroup, ctx.geo(new THREE.SphereGeometry(0.032, 8, 8)), ctx.eyeMat, s * 0.095, 0.89, 0.62);
    ctx.addPart(ctx.bodyGroup, ctx.geo(new THREE.CylinderGeometry(0.042, 0.034, 0.32, 6)), hide, s * 0.19, 0.4, 0.28, 0.38);
  }

  // Deep flat ornithopod tail
  const tail = new THREE.Group();
  tail.position.set(0, 0.52, -0.38);
  const tGeo = ctx.geo(new THREE.ConeGeometry(0.14, 0.9, 8));
  tGeo.rotateX(-Math.PI * 0.5);
  tGeo.scale(0.62, 1.2, 1.0);
  tGeo.translate(0, 0, -0.45);
  ctx.addPart(tail, tGeo, hide, 0, 0, 0, 0.04);
  ctx.bodyGroup.add(tail);

  // Powerful bipedal legs
  const legGeo = ctx.geo(new THREE.CylinderGeometry(0.11, 0.068, 0.5, 8));
  legGeo.translate(0, -0.25, 0);
  const legL = new THREE.Group();
  legL.position.set(-0.17, 0.5, -0.05);
  ctx.addPart(legL, legGeo, hide, 0, 0, 0);
  const legR = new THREE.Group();
  legR.position.set(0.17, 0.5, -0.05);
  ctx.addPart(legR, legGeo, hide, 0, 0, 0);
  ctx.bodyGroup.add(legL, legR);

  return finishVisual('hadrosaur', ctx, (gp, el, mv) => {
    legL.rotation.x = mv ? Math.sin(gp) * 0.52 : 0;
    legR.rotation.x = mv ? -Math.sin(gp) * 0.52 : 0;
    ctx.bodyGroup.position.y = mv ? Math.abs(Math.sin(gp)) * 0.055 : 0;
    tail.rotation.y = Math.sin(mv ? gp : el * 2.0) * (mv ? 0.28 : 0.08);
  });
}

// --- 42. Pterosaur (Pteranodon / Quetzalcoatlus) ---
function buildPterosaur(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('pterosaur');
  const bodyMat = ctx.mat(0x9a6d4b, { roughness: 0.65, emissive: 0x22150c, emissiveIntensity: 0.16 });
  const wingMat = ctx.mat(0xc98a55, { roughness: 0.55, side: THREE.DoubleSide, emissive: 0x2b1a0c, emissiveIntensity: 0.14 });
  const crestMat = ctx.mat(0xc94932, { roughness: 0.48 });

  // Sleek aerodynamic torso
  const torsoGeo = ctx.geo(new THREE.SphereGeometry(0.18, 12, 10));
  torsoGeo.scale(0.82, 0.78, 1.55);
  ctx.addPart(ctx.bodyGroup, torsoGeo, bodyMat, 0, 0.46, 0);

  // Neck + sharp Pteranodon beak & swept cranial crest
  const neckGeo = ctx.geo(new THREE.CylinderGeometry(0.065, 0.085, 0.34, 8));
  ctx.addPart(ctx.bodyGroup, neckGeo, bodyMat, 0, 0.62, 0.24, 0.62);

  const beakGeo = ctx.geo(new THREE.ConeGeometry(0.075, 0.56, 6));
  beakGeo.rotateX(Math.PI * 0.5);
  ctx.addPart(ctx.bodyGroup, beakGeo, crestMat, 0, 0.72, 0.64);

  const crestGeo = ctx.geo(new THREE.ConeGeometry(0.06, 0.44, 5));
  crestGeo.rotateX(-Math.PI * 0.42);
  ctx.addPart(ctx.bodyGroup, crestGeo, crestMat, 0, 0.82, 0.16);

  for (const s of [-1, 1] as const) {
    ctx.addPart(ctx.bodyGroup, ctx.geo(new THREE.SphereGeometry(0.028, 8, 8)), ctx.eyeMat, s * 0.068, 0.74, 0.42);
  }

  // Dramatic wide leathery wings!
  const wingGeo = ctx.geo(new THREE.BoxGeometry(0.88, 0.022, 0.34));
  const sparGeo = ctx.geo(new THREE.CylinderGeometry(0.022, 0.014, 0.92, 6));
  sparGeo.rotateZ(Math.PI * 0.5);

  const wL = new THREE.Group();
  wL.position.set(-0.14, 0.5, 0.08);
  ctx.addPart(wL, wingGeo, wingMat, -0.44, 0, -0.04, 0, 0.16, 0);
  ctx.addPart(wL, sparGeo, bodyMat, -0.44, 0.01, 0.1, 0, 0.16, 0);

  const wR = new THREE.Group();
  wR.position.set(0.14, 0.5, 0.08);
  ctx.addPart(wR, wingGeo, wingMat, 0.44, 0, -0.04, 0, -0.16, 0);
  ctx.addPart(wR, sparGeo, bodyMat, 0.44, 0.01, 0.1, 0, -0.16, 0);
  ctx.bodyGroup.add(wL, wR);

  // Rear trailing legs
  const legGeo = ctx.geo(new THREE.CylinderGeometry(0.026, 0.02, 0.34, 6));
  for (const s of [-1, 1] as const) {
    ctx.addPart(ctx.bodyGroup, legGeo, bodyMat, s * 0.09, 0.36, -0.32, 1.18);
  }

  return finishVisual('pterosaur', ctx, (gp, el, mv) => {
    const p = mv ? gp * 0.95 : el * 2.8;
    const flap = Math.sin(p) * (mv ? 0.52 : 0.18);
    wL.rotation.z = flap;
    wR.rotation.z = -flap;
    ctx.bodyGroup.position.y = 0.08 + Math.sin(p) * (mv ? 0.09 : 0.035);
  });
}

// --- 43. Trilobite (Paleozoic 3-Lobed Marine Arthropod) ---
function buildTrilobite(): AncestorAvatarVisual {
  const ctx = makeBuilderCtx('trilobite');
  const shell = ctx.mat(0x8a6f4e, { roughness: 0.42, metalness: 0.22, emissive: 0x241a0e, emissiveIntensity: 0.18 });
  const axial = ctx.mat(0x634d34, { roughness: 0.38, metalness: 0.25 });
  const spineMat = ctx.mat(0xb8996e, { roughness: 0.4 });

  // Semicircular cephalon (head shield) + glabella + compound crescent eyes + swept genal spines
  const cephGeo = ctx.geo(new THREE.SphereGeometry(0.38, 16, 10, 0, Math.PI * 2, 0, Math.PI * 0.5));
  cephGeo.scale(1.12, 0.42, 0.78);
  ctx.addPart(ctx.bodyGroup, cephGeo, shell, 0, 0.08, 0.42);

  const glabGeo = ctx.geo(new THREE.SphereGeometry(0.14, 10, 8));
  glabGeo.scale(0.85, 0.65, 1.35);
  ctx.addPart(ctx.bodyGroup, glabGeo, axial, 0, 0.18, 0.46);

  const genalGeo = ctx.geo(new THREE.ConeGeometry(0.042, 0.48, 6));
  genalGeo.rotateX(-Math.PI * 0.5);
  for (const s of [-1, 1] as const) {
    ctx.addPart(ctx.bodyGroup, genalGeo, spineMat, s * 0.38, 0.1, 0.12, 0, s * 0.12, 0);
    // Raised schizochroal crescent eyes
    ctx.addPart(ctx.bodyGroup, ctx.geo(new THREE.SphereGeometry(0.048, 8, 8)), ctx.eyeMat, s * 0.16, 0.22, 0.48);
  }

  // 7 articulated 3-lobed thoracic segments (axial central lobe + 2 pleural side lobes)
  const segs: THREE.Group[] = [];
  for (let i = 0; i < 7; i++) {
    const g = new THREE.Group();
    const taper = 1 - i * 0.085;
    g.position.set(0, 0.08, 0.2 - i * 0.115);

    const pleuralGeo = ctx.geo(new THREE.BoxGeometry(0.68 * taper, 0.075, 0.095));
    ctx.addPart(g, pleuralGeo, shell, 0, 0.04, 0);

    const axGeo = ctx.geo(new THREE.CylinderGeometry(0.11 * taper, 0.12 * taper, 0.1, 8));
    axGeo.rotateX(Math.PI * 0.5);
    ctx.addPart(g, axGeo, axial, 0, 0.09, 0);

    ctx.bodyGroup.add(g);
    segs.push(g);
  }

  // Rounded pygidium (tail shield)
  const pygGeo = ctx.geo(new THREE.SphereGeometry(0.2, 12, 8, 0, Math.PI * 2, 0, Math.PI * 0.5));
  pygGeo.scale(1.15, 0.4, 0.95);
  ctx.addPart(ctx.bodyGroup, pygGeo, shell, 0, 0.08, -0.62);

  return finishVisual('trilobite', ctx, (gp, el, mv) => {
    const p = mv ? gp * 1.2 : el * 2.5;
    const amp = mv ? 0.045 : 0.012;
    for (let i = 0; i < segs.length; i++) {
      segs[i].position.x = Math.sin(p - i * 0.55) * amp;
      segs[i].rotation.y = Math.cos(p - i * 0.55) * amp * 1.5;
    }
    ctx.bodyGroup.position.y = mv ? Math.abs(Math.sin(gp)) * 0.025 : 0;
  });
}

export function createAncestorAvatarVisual(id: AncestorAvatarId): AncestorAvatarVisual {
  switch (id) {
    case 'bear':
      return buildBear();
    case 'cat':
      return buildCat();
    case 'dog':
      return buildDog();
    case 'whale':
      return buildWhale();
    case 'seal':
      return buildSeal();
    case 'hoofed':
      return buildHoofed();
    case 'elephant':
      return buildElephant();
    case 'bat':
      return buildBat();
    case 'ape':
      return buildApe();
    case 'primate':
      return buildPrimate();
    case 'rabbit':
      return buildRabbit();
    case 'rodent':
      return buildRodent();
    case 'marsupial':
      return buildMarsupial();
    case 'platypus':
      return buildPlatypus();
    case 'mammal':
      return buildEarlyMammal();
    case 'penguin':
      return buildPenguin();
    case 'bird':
      return buildBird();
    case 'dinosaur':
      return buildDinosaur();
    case 'sauropod':
      return buildSauropod();
    case 'ceratopsian':
      return buildCeratopsian();
    case 'stegosaur':
      return buildStegosaur();
    case 'ankylosaur':
      return buildAnkylosaur();
    case 'hadrosaur':
      return buildHadrosaur();
    case 'pterosaur':
      return buildPterosaur();
    case 'croc':
      return buildCroc();
    case 'turtle':
      return buildTurtle();
    case 'snake':
      return buildSnake();
    case 'lizard':
      return buildLizard();
    case 'frog':
      return buildFrog();
    case 'salamander':
      return buildSalamander();
    case 'ray':
      return buildRay();
    case 'shark':
      return buildShark();
    case 'fish':
      return buildFish();
    case 'octopus':
      return buildOctopus();
    case 'trilobite':
      return buildTrilobite();
    case 'spider':
      return buildSpider();
    case 'crustacean':
      return buildCrustacean();
    case 'butterfly':
      return buildButterfly();
    case 'worm':
      return buildWorm();
    case 'starfish':
      return buildStarfish();
    case 'jellyfish':
      return buildJellyfish();
    case 'mushroom':
      return buildMushroom();
    case 'plant':
      return buildPlant();
    case 'microbe':
      return buildMicrobe();
    case 'ant':
    default:
      return buildAnt();
  }
}
