/**
 * Comprehensive Common-Name <-> Scientific-Name index for biological trees
 * (Vertebrates 59k, Mammals 5.9k, All Life 2.38M, Primates, Reptiles).
 *
 * Allows players in 3D Guess (Metazooa), main search, and Custom Pruned Tree Builder
 * to type everyday animal names ("dog", "cat", "lion", "human", "bald eagle",
 * "great white shark", "axolotl", "penguin", "whale", "frog", "mammals", "birds")
 * and immediately match the exact scientific taxon!
 */

export interface CommonNameEntry {
  /** Primary display common name (e.g. "Lion", "Domestic Dog", "Bald Eagle"). */
  label: string;
  /** Primary scientific name in NCBI / VertLife / Open Tree. */
  scientific: string;
  /** Alternate scientific synonyms used across datasets (e.g. Mammalia vs VertLife). */
  scientificAliases?: string[];
  /** Additional everyday aliases / synonyms (lowercase). */
  aliases?: string[];
}

export const COMMON_NAME_ENTRIES: CommonNameEntry[] = [
  // --- Primates & Humans ---
  { label: 'Human', scientific: 'Homo sapiens', aliases: ['person', 'people', 'homo sapiens'] },
  { label: 'Chimpanzee', scientific: 'Pan troglodytes', aliases: ['chimp'] },
  { label: 'Bonobo', scientific: 'Pan paniscus', aliases: ['pygmy chimpanzee'] },
  { label: 'Western Gorilla', scientific: 'Gorilla gorilla', aliases: ['gorilla'] },
  { label: 'Bornean Orangutan', scientific: 'Pongo pygmaeus', aliases: ['orangutan'] },
  { label: 'Sumatran Orangutan', scientific: 'Pongo abelii' },
  { label: 'Rhesus Macaque', scientific: 'Macaca mulatta', aliases: ['macaque', 'monkey'] },
  { label: 'Olive Baboon', scientific: 'Papio anubis', aliases: ['baboon'] },
  { label: 'Ring-tailed Lemur', scientific: 'Lemur catta', aliases: ['lemur'] },
  { label: 'Aye-aye', scientific: 'Daubentonia madagascariensis' },
  { label: 'Lar Gibbon', scientific: 'Hylobates lar', aliases: ['gibbon'] },
  { label: 'Siamang', scientific: 'Symphalangus syndactylus' },
  { label: 'Capuchin Monkey', scientific: 'Cebus capucinus', aliases: ['capuchin'] },
  { label: 'Howler Monkey', scientific: 'Alouatta palliata', aliases: ['howler'] },
  { label: 'Spider Monkey', scientific: 'Ateles geoffroyi' },
  { label: 'Mandrill', scientific: 'Mandrillus sphinx' },
  { label: 'Proboscis Monkey', scientific: 'Nasalis larvatus' },
  { label: 'Tarsier', scientific: 'Carlito syrichta', aliases: ['philippine tarsier'] },
  { label: 'Slow Loris', scientific: 'Nycticebus coucang', aliases: ['loris'] },

  // --- Carnivorans (Cats, Dogs, Bears, Seals, Mustelids) ---
  { label: 'Gray Wolf / Domestic Dog', scientific: 'Canis lupus', aliases: ['dog', 'wolf', 'puppy', 'domestic dog', 'grey wolf', 'dingo'] },
  { label: 'Domestic Cat', scientific: 'Felis catus', aliases: ['cat', 'house cat', 'kitty', 'kitten'] },
  { label: 'Lion', scientific: 'Panthera leo' },
  { label: 'Tiger', scientific: 'Panthera tigris' },
  { label: 'Leopard', scientific: 'Panthera pardus' },
  { label: 'Jaguar', scientific: 'Panthera onca' },
  { label: 'Snow Leopard', scientific: 'Panthera uncia' },
  { label: 'Cheetah', scientific: 'Acinonyx jubatus' },
  { label: 'Cougar / Mountain Lion', scientific: 'Puma concolor', aliases: ['puma', 'mountain lion', 'panther'] },
  { label: 'Eurasian Lynx', scientific: 'Lynx lynx', aliases: ['lynx'] },
  { label: 'Bobcat', scientific: 'Lynx rufus' },
  { label: 'Ocelot', scientific: 'Leopardus pardalis' },
  { label: 'Caracal', scientific: 'Caracal caracal' },
  { label: 'Serval', scientific: 'Leptailurus serval' },
  { label: 'Red Fox', scientific: 'Vulpes vulpes', aliases: ['fox'] },
  { label: 'Arctic Fox', scientific: 'Vulpes lagopus' },
  { label: 'Fennec Fox', scientific: 'Vulpes zerda', aliases: ['fennec'] },
  { label: 'Coyote', scientific: 'Canis latrans' },
  { label: 'African Wild Dog', scientific: 'Lycaon pictus' },
  { label: 'Polar Bear', scientific: 'Ursus maritimus' },
  { label: 'Brown Bear / Grizzly', scientific: 'Ursus arctos', aliases: ['bear', 'grizzly', 'grizzly bear'] },
  { label: 'American Black Bear', scientific: 'Ursus americanus', aliases: ['black bear'] },
  { label: 'Giant Panda', scientific: 'Ailuropoda melanoleuca', aliases: ['panda'] },
  { label: 'Red Panda', scientific: 'Ailurus fulgens' },
  { label: 'Raccoon', scientific: 'Procyon lotor' },
  { label: 'Spotted Hyena', scientific: 'Crocuta crocuta', aliases: ['hyena'] },
  { label: 'Meerkat', scientific: 'Suricata suricatta' },
  { label: 'Mongoose', scientific: 'Urva javanica', scientificAliases: ['Herpestes javanicus', 'Herpestes ichneumon'] },
  { label: 'Sea Otter', scientific: 'Enhydra lutris', aliases: ['otter'] },
  { label: 'River Otter', scientific: 'Lontra canadensis' },
  { label: 'European Badger', scientific: 'Meles meles', aliases: ['badger'] },
  { label: 'Honey Badger', scientific: 'Mellivora capensis' },
  { label: 'Wolverine', scientific: 'Gulo gulo' },
  { label: 'Stoat / Weasel', scientific: 'Mustela erminea', aliases: ['weasel', 'ermine'] },
  { label: 'Ferret / Polecat', scientific: 'Mustela putorius', aliases: ['ferret', 'polecat'] },
  { label: 'American Mink', scientific: 'Neogale vison', scientificAliases: ['Neovison vison'], aliases: ['mink'] },
  { label: 'Striped Skunk', scientific: 'Mephitis mephitis', aliases: ['skunk'] },
  { label: 'Harbor Seal', scientific: 'Phoca vitulina', aliases: ['seal'] },
  { label: 'California Sea Lion', scientific: 'Zalophus californianus', aliases: ['sea lion'] },
  { label: 'Walrus', scientific: 'Odobenus rosmarus' },
  { label: 'Southern Elephant Seal', scientific: 'Mirounga leonina', aliases: ['elephant seal'] },

  // --- Whales, Dolphins & Ungulates ---
  { label: 'Orca / Killer Whale', scientific: 'Orcinus orca', aliases: ['orca', 'killer whale'] },
  { label: 'Bottlenose Dolphin', scientific: 'Tursiops truncatus', aliases: ['dolphin'] },
  { label: 'Blue Whale', scientific: 'Balaenoptera musculus', aliases: ['whale'] },
  { label: 'Humpback Whale', scientific: 'Megaptera novaeangliae' },
  { label: 'Sperm Whale', scientific: 'Physeter macrocephalus', scientificAliases: ['Physeter catodon'], aliases: ['sperm whale'] },
  { label: 'Beluga Whale', scientific: 'Delphinapterus leucas', aliases: ['beluga'] },
  { label: 'Narwhal', scientific: 'Monodon monoceros' },
  { label: 'Gray Whale', scientific: 'Eschrichtius robustus', aliases: ['grey whale'] },
  { label: 'Harbor Porpoise', scientific: 'Phocoena phocoena', aliases: ['porpoise'] },
  { label: 'Hippopotamus', scientific: 'Hippopotamus amphibius', aliases: ['hippo'] },
  { label: 'Giraffe', scientific: 'Giraffa camelopardalis' },
  { label: 'Okapi', scientific: 'Okapia johnstoni' },
  { label: 'Domestic Cow / Cattle', scientific: 'Bos taurus', aliases: ['cow', 'cattle', 'bull', 'ox'] },
  { label: 'American Bison', scientific: 'Bison bison', aliases: ['bison', 'buffalo'] },
  { label: 'Domestic Sheep', scientific: 'Ovis aries', aliases: ['sheep', 'lamb'] },
  { label: 'Domestic Goat', scientific: 'Capra hircus', aliases: ['goat'] },
  { label: 'Domestic Pig / Wild Boar', scientific: 'Sus scrofa', aliases: ['pig', 'boar', 'hog', 'wild boar'] },
  { label: 'Dromedary Camel', scientific: 'Camelus dromedarius', aliases: ['camel'] },
  { label: 'Bactrian Camel', scientific: 'Camelus bactrianus' },
  { label: 'Llama', scientific: 'Lama glama' },
  { label: 'Alpaca', scientific: 'Vicugna pacos' },
  { label: 'White-tailed Deer', scientific: 'Odocoileus virginianus', aliases: ['deer'] },
  { label: 'Red Deer', scientific: 'Cervus elaphus', aliases: ['elk'] },
  { label: 'Moose', scientific: 'Alces alces' },
  { label: 'Reindeer / Caribou', scientific: 'Rangifer tarandus', aliases: ['reindeer', 'caribou'] },
  { label: 'Pronghorn', scientific: 'Antilocapra americana' },
  { label: 'Impala', scientific: 'Aepyceros melampus', aliases: ['antelope'] },
  { label: 'Horse', scientific: 'Equus caballus', aliases: ['domestic horse', 'pony'] },
  { label: 'Donkey', scientific: 'Equus asinus', aliases: ['ass'] },
  { label: 'Plains Zebra', scientific: 'Equus quagga', aliases: ['zebra'] },
  { label: 'White Rhinoceros', scientific: 'Ceratotherium simum', aliases: ['rhino', 'rhinoceros'] },
  { label: 'Black Rhinoceros', scientific: 'Diceros bicornis' },
  { label: 'Malayan Tapir', scientific: 'Tapirus indicus', aliases: ['tapir'] },

  // --- Elephants, Afrotheria, Xenarthra, Rodents, Rabbits, Bats ---
  { label: 'Asian Elephant', scientific: 'Elephas maximus', aliases: ['elephant'] },
  { label: 'African Bush Elephant', scientific: 'Loxodonta africana', aliases: ['african elephant'] },
  { label: 'Woolly Mammoth', scientific: 'Mammuthus primigenius', aliases: ['mammoth'] },
  { label: 'West Indian Manatee', scientific: 'Trichechus manatus', aliases: ['manatee', 'sea cow'] },
  { label: 'Dugong', scientific: 'Dugong dugon' },
  { label: 'Aardvark', scientific: 'Orycteropus afer' },
  { label: 'Rock Hyrax', scientific: 'Procavia capensis', aliases: ['hyrax'] },
  { label: 'Three-toed Sloth', scientific: 'Bradypus tridactylus', aliases: ['sloth'] },
  { label: 'Nine-banded Armadillo', scientific: 'Dasypus novemcinctus', aliases: ['armadillo'] },
  { label: 'Giant Anteater', scientific: 'Myrmecophaga tridactyla', aliases: ['anteater'] },
  { label: 'Sunda Pangolin', scientific: 'Manis javanica', aliases: ['pangolin'] },
  { label: 'House Mouse', scientific: 'Mus musculus', aliases: ['mouse'] },
  { label: 'Brown Rat', scientific: 'Rattus norvegicus', aliases: ['rat'] },
  { label: 'Eastern Gray Squirrel', scientific: 'Sciurus carolinensis', aliases: ['squirrel'] },
  { label: 'American Beaver', scientific: 'Castor canadensis', aliases: ['beaver'] },
  { label: 'Capybara', scientific: 'Hydrochoerus hydrochaeris' },
  { label: 'Guinea Pig', scientific: 'Cavia porcellus' },
  { label: 'Golden Hamster', scientific: 'Mesocricetus auratus', aliases: ['hamster'] },
  { label: 'Chinchilla', scientific: 'Chinchilla lanigera' },
  { label: 'North American Porcupine', scientific: 'Erethizon dorsatum', aliases: ['porcupine'] },
  { label: 'Naked Mole-rat', scientific: 'Heterocephalus glaber', aliases: ['mole rat'] },
  { label: 'Chipmunk', scientific: 'Tamias striatus' },
  { label: 'Groundhog / Woodchuck', scientific: 'Marmota monax', aliases: ['groundhog', 'woodchuck', 'marmot'] },
  { label: 'European Rabbit', scientific: 'Oryctolagus cuniculus', aliases: ['rabbit', 'bunny'] },
  { label: 'Snowshoe Hare', scientific: 'Lepus americanus', aliases: ['hare'] },
  { label: 'European Hedgehog', scientific: 'Erinaceus europaeus', aliases: ['hedgehog'] },
  { label: 'European Mole', scientific: 'Talpa europaea', aliases: ['mole'] },
  { label: 'Common Shrew', scientific: 'Sorex araneus', aliases: ['shrew'] },
  { label: 'Vampire Bat', scientific: 'Desmodus rotundus', aliases: ['bat'] },
  { label: 'Flying Fox / Fruit Bat', scientific: 'Pteropus vampyrus', aliases: ['fruit bat', 'flying fox'] },
  { label: 'Little Brown Bat', scientific: 'Myotis lucifugus' },

  // --- Marsupials & Monotremes ---
  { label: 'Platypus', scientific: 'Ornithorhynchus anatinus', aliases: ['duck-billed platypus'] },
  { label: 'Short-beaked Echidna', scientific: 'Tachyglossus aculeatus', aliases: ['echidna'] },
  { label: 'Koala', scientific: 'Phascolarctos cinereus' },
  { label: 'Eastern Grey Kangaroo', scientific: 'Macropus giganteus', aliases: ['kangaroo'] },
  { label: 'Red Kangaroo', scientific: 'Osphranter rufus', scientificAliases: ['Macropus rufus'] },
  { label: 'Common Wombat', scientific: 'Vombatus ursinus', aliases: ['wombat'] },
  { label: 'Tasmanian Devil', scientific: 'Sarcophilus harrisii' },
  { label: 'Virginia Opossum', scientific: 'Didelphis virginiana', aliases: ['opossum', 'possum'] },
  { label: 'Sugar Glider', scientific: 'Petaurus breviceps' },

  // --- Birds ---
  { label: 'Chicken / Red Junglefowl', scientific: 'Gallus gallus', aliases: ['chicken', 'rooster', 'hen'] },
  { label: 'Wild Turkey', scientific: 'Meleagris gallopavo', aliases: ['turkey'] },
  { label: 'Mallard Duck', scientific: 'Anas platyrhynchos', aliases: ['duck', 'mallard'] },
  { label: 'Canada Goose', scientific: 'Branta canadensis', aliases: ['goose'] },
  { label: 'Mute Swan', scientific: 'Cygnus olor', aliases: ['swan'] },
  { label: 'Peregrine Falcon', scientific: 'Falco peregrinus', aliases: ['falcon'] },
  { label: 'Golden Eagle', scientific: 'Aquila chrysaetos', aliases: ['eagle'] },
  { label: 'Bald Eagle', scientific: 'Haliaeetus leucocephalus' },
  { label: 'Red-tailed Hawk', scientific: 'Buteo jamaicensis', aliases: ['hawk'] },
  { label: 'Turkey Vulture', scientific: 'Cathartes aura', aliases: ['vulture'] },
  { label: 'California Condor', scientific: 'Gymnogyps californianus', aliases: ['condor'] },
  { label: 'Emperor Penguin', scientific: 'Aptenodytes forsteri', aliases: ['penguin'] },
  { label: 'King Penguin', scientific: 'Aptenodytes patagonicus' },
  { label: 'Common Ostrich', scientific: 'Struthio camelus', aliases: ['ostrich'] },
  { label: 'Emu', scientific: 'Dromaius novaehollandiae' },
  { label: 'Southern Cassowary', scientific: 'Casuarius casuarius', aliases: ['cassowary'] },
  { label: 'Brown Kiwi', scientific: 'Apteryx australis', aliases: ['kiwi'] },
  { label: 'Indian Peafowl / Peacock', scientific: 'Pavo cristatus', aliases: ['peacock', 'peafowl'] },
  { label: 'Greater Flamingo', scientific: 'Phoenicopterus roseus', aliases: ['flamingo'] },
  { label: 'Eurasian Eagle-owl', scientific: 'Bubo bubo', aliases: ['owl'] },
  { label: 'Barn Owl', scientific: 'Tyto alba' },
  { label: 'Snowy Owl', scientific: 'Bubo scandiacus' },
  { label: 'Common Raven', scientific: 'Corvus corax', aliases: ['raven'] },
  { label: 'American Crow', scientific: 'Corvus brachyrhynchos', aliases: ['crow'] },
  { label: 'Rock Pigeon / Dove', scientific: 'Columba livia', aliases: ['pigeon', 'dove'] },
  { label: 'House Sparrow', scientific: 'Passer domesticus', aliases: ['sparrow'] },
  { label: 'American Robin', scientific: 'Turdus migratorius', aliases: ['robin'] },
  { label: 'Northern Cardinal', scientific: 'Cardinalis cardinalis', aliases: ['cardinal'] },
  { label: 'Ruby-throated Hummingbird', scientific: 'Archilochus colubris', aliases: ['hummingbird'] },
  { label: 'Scarlet Macaw', scientific: 'Ara macao', aliases: ['macaw', 'parrot'] },
  { label: 'Budgerigar / Parakeet', scientific: 'Melopsittacus undulatus', aliases: ['parakeet', 'budgie'] },
  { label: 'African Grey Parrot', scientific: 'Psittacus erithacus', aliases: ['grey parrot'] },
  { label: 'Toco Toucan', scientific: 'Ramphastos toco', aliases: ['toucan'] },
  { label: 'Atlantic Puffin', scientific: 'Fratercula arctica', aliases: ['puffin'] },
  { label: 'Wandering Albatross', scientific: 'Diomedea exulans', aliases: ['albatross'] },
  { label: 'Herring Gull / Seagull', scientific: 'Larus argentatus', aliases: ['seagull', 'gull'] },
  { label: 'Brown Pelican', scientific: 'Pelecanus occidentalis', aliases: ['pelican'] },
  { label: 'Great Blue Heron', scientific: 'Ardea herodias', aliases: ['heron'] },
  { label: 'White Stork', scientific: 'Ciconia ciconia', aliases: ['stork'] },
  { label: 'Pileated Woodpecker', scientific: 'Dryocopus pileatus', aliases: ['woodpecker'] },
  { label: 'Common Kingfisher', scientific: 'Alcedo atthis', aliases: ['kingfisher'] },

  // --- Reptiles (Lizards, Snakes, Turtles, Crocodilians) ---
  { label: 'Komodo Dragon', scientific: 'Varanus komodoensis', aliases: ['monitor lizard'] },
  { label: 'Green Iguana', scientific: 'Iguana iguana', aliases: ['iguana'] },
  { label: 'Green Anole', scientific: 'Anolis carolinensis', aliases: ['anole', 'lizard'] },
  { label: 'Tokay Gecko', scientific: 'Gekko gecko', aliases: ['gecko'] },
  { label: 'Veiled Chameleon', scientific: 'Chamaeleo calyptratus', aliases: ['chameleon'] },
  { label: 'Bearded Dragon', scientific: 'Pogona vitticeps' },
  { label: 'Gila Monster', scientific: 'Heloderma suspectum' },
  { label: 'Burmese Python', scientific: 'Python bivittatus', aliases: ['python'] },
  { label: 'Boa Constrictor', scientific: 'Boa constrictor', aliases: ['boa'] },
  { label: 'Green Anaconda', scientific: 'Eunectes murinus', aliases: ['anaconda'] },
  { label: 'King Cobra', scientific: 'Ophiophagus hannah', aliases: ['cobra'] },
  { label: 'Black Mamba', scientific: 'Dendroaspis polylepis', aliases: ['mamba'] },
  { label: 'Eastern Diamondback Rattlesnake', scientific: 'Crotalus adamanteus', aliases: ['rattlesnake', 'snake'] },
  { label: 'Common Garter Snake', scientific: 'Thamnophis sirtalis', aliases: ['garter snake'] },
  { label: 'American Alligator', scientific: 'Alligator mississippiensis', aliases: ['alligator', 'gator'] },
  { label: 'Nile Crocodile', scientific: 'Crocodylus niloticus', aliases: ['crocodile', 'croc'] },
  { label: 'Saltwater Crocodile', scientific: 'Crocodylus porosus' },
  { label: 'Gharial', scientific: 'Gavialis gangeticus' },
  { label: 'Green Sea Turtle', scientific: 'Chelonia mydas', aliases: ['sea turtle', 'turtle'] },
  { label: 'Leatherback Sea Turtle', scientific: 'Dermochelys coriacea', aliases: ['leatherback'] },
  { label: 'Common Snapping Turtle', scientific: 'Chelydra serpentina', aliases: ['snapping turtle'] },
  { label: 'Galapagos Tortoise', scientific: 'Chelonoidis porteri', scientificAliases: ['Chelonoidis nigra', 'Chelonoidis nigra species complex'], aliases: ['tortoise'] },
  { label: 'Tuatara', scientific: 'Sphenodon punctatus' },

  // --- Amphibians ---
  { label: 'Axolotl', scientific: 'Ambystoma mexicanum' },
  { label: 'Dyeing Poison Dart Frog', scientific: 'Dendrobates tinctorius', aliases: ['poison dart frog', 'dart frog'] },
  { label: 'African Clawed Frog', scientific: 'Xenopus laevis', aliases: ['frog'] },
  { label: 'American Bullfrog', scientific: 'Aquarana catesbeiana', scientificAliases: ['Lithobates catesbeianus', 'Rana catesbeiana'], aliases: ['bullfrog'] },
  { label: 'Fire Salamander', scientific: 'Salamandra salamandra', aliases: ['salamander'] },
  { label: 'Cane Toad', scientific: 'Rhinella marina', aliases: ['toad'] },
  { label: 'Red-eyed Tree Frog', scientific: 'Agalychnis callidryas', aliases: ['tree frog'] },
  { label: 'Eastern Newt', scientific: 'Notophthalmus viridescens', aliases: ['newt'] },

  // --- Sharks, Rays, Bony Fish & Jawless Fish ---
  { label: 'Great White Shark', scientific: 'Carcharodon carcharias', aliases: ['shark', 'white shark'] },
  { label: 'Whale Shark', scientific: 'Rhincodon typus' },
  { label: 'Great Hammerhead Shark', scientific: 'Sphyrna mokarran', aliases: ['hammerhead', 'hammerhead shark'] },
  { label: 'Tiger Shark', scientific: 'Galeocerdo cuvier' },
  { label: 'Bull Shark', scientific: 'Carcharhinus leucas' },
  { label: 'Giant Manta Ray', scientific: 'Mobula birostris', scientificAliases: ['Manta birostris'], aliases: ['manta ray', 'stingray', 'ray'] },
  { label: 'West Indian Ocean Coelacanth', scientific: 'Latimeria chalumnae', aliases: ['coelacanth'] },
  { label: 'Atlantic Salmon', scientific: 'Salmo salar', aliases: ['salmon'] },
  { label: 'Rainbow Trout', scientific: 'Oncorhynchus mykiss', aliases: ['trout'] },
  { label: 'Zebrafish', scientific: 'Danio rerio', aliases: ['fish'] },
  { label: 'Goldfish', scientific: 'Carassius auratus' },
  { label: 'Common Carp', scientific: 'Cyprinus carpio', aliases: ['carp'] },
  { label: 'Atlantic Bluefin Tuna', scientific: 'Thunnus thynnus', aliases: ['tuna'] },
  { label: 'Ocellaris Clownfish', scientific: 'Amphiprion ocellaris', aliases: ['clownfish', 'nemo'] },
  { label: 'Electric Eel', scientific: 'Electrophorus electricus', aliases: ['eel'] },
  { label: 'Atlantic Sturgeon', scientific: 'Acipenser oxyrinchus', aliases: ['sturgeon'] },
  { label: 'Sea Lamprey', scientific: 'Petromyzon marinus', aliases: ['lamprey'] },
  { label: 'Atlantic Cod', scientific: 'Gadus morhua', aliases: ['cod'] },
  { label: 'Atlantic Herring', scientific: 'Clupea harengus', aliases: ['herring'] },
  { label: 'Swordfish', scientific: 'Xiphias gladius' },
  { label: 'Great Barracuda', scientific: 'Sphyraena barracuda', aliases: ['barracuda'] },
  { label: 'Red-bellied Piranha', scientific: 'Pygocentrus nattereri', aliases: ['piranha'] },
  { label: 'Channel Catfish', scientific: 'Ictalurus punctatus', aliases: ['catfish'] },
  { label: 'Lined Seahorse', scientific: 'Hippocampus erectus', aliases: ['seahorse'] },
  { label: 'Atlantic Halibut', scientific: 'Hippoglossus hippoglossus', aliases: ['halibut', 'flounder'] },
  { label: 'Australian Lungfish', scientific: 'Neoceratodus forsteri', aliases: ['lungfish'] },

  // --- Major Higher Clades (everyday group names) ---
  { label: 'Vertebrates', scientific: 'Vertebrata' },
  { label: 'Mammals', scientific: 'Mammalia', aliases: ['mammal'] },
  { label: 'Birds', scientific: 'Aves', aliases: ['bird'] },
  { label: 'Dinosaurs & Birds', scientific: 'Dinosauria', aliases: ['dinosaur', 'dinosaurs'] },
  { label: 'Reptiles & Birds', scientific: 'Archelosauria', scientificAliases: ['Sauropsida', 'Reptilia'], aliases: ['reptile', 'reptiles'] },
  { label: 'Amphibians', scientific: 'Amphibia', aliases: ['amphibian'] },
  { label: 'Sharks & Rays', scientific: 'Chondrichthyes', aliases: ['sharks', 'cartilaginous fish'] },
  { label: 'Ray-finned Fishes', scientific: 'Actinopterygii', aliases: ['bony fish'] },
  { label: 'Primates', scientific: 'Primates', aliases: ['primate'] },
  { label: 'Great Apes', scientific: 'Hominidae', aliases: ['apes', 'ape'] },
  { label: 'Cats (Felidae)', scientific: 'Felidae', aliases: ['cats', 'felines'] },
  { label: 'Dogs & Wolves (Canidae)', scientific: 'Canidae', aliases: ['dogs', 'canines', 'wolves'] },
  { label: 'Bears (Ursidae)', scientific: 'Ursidae', aliases: ['bears'] },
  { label: 'Whales & Dolphins', scientific: 'Cetacea', aliases: ['whales', 'dolphins'] },
  { label: 'Bats', scientific: 'Chiroptera', aliases: ['bats'] },
  { label: 'Rodents', scientific: 'Rodentia', aliases: ['rodents', 'rodent'] },
  { label: 'Marsupials', scientific: 'Metatheria', aliases: ['marsupial'] },
  { label: 'Monotremes', scientific: 'Monotremata', aliases: ['monotreme'] },
  { label: 'Snakes', scientific: 'Serpentes', aliases: ['snakes'] },
  { label: 'Lizards & Snakes', scientific: 'Squamata', aliases: ['lizards'] },
  { label: 'Turtles & Tortoises', scientific: 'Testudines', aliases: ['turtles', 'tortoises'] },
  { label: 'Crocodilians', scientific: 'Crocodylia', aliases: ['crocodiles', 'alligators'] },
  { label: 'Frogs & Toads', scientific: 'Anura', aliases: ['frogs', 'toads'] },
  { label: 'Salamanders & Newts', scientific: 'Caudata', aliases: ['salamanders', 'newts'] },
  { label: 'Penguins', scientific: 'Sphenisciformes', aliases: ['penguins'] },
  { label: 'Owls', scientific: 'Strigiformes', aliases: ['owls'] },
  { label: 'Parrots', scientific: 'Psittaciformes', aliases: ['parrots'] },

  // --- Iconic Invertebrates, Plants & Fungi (for All Life 2.38M streaming tree) ---
  { label: 'Common Octopus', scientific: 'Octopus vulgaris', aliases: ['octopus'] },
  { label: 'Giant Squid', scientific: 'Architeuthis dux', aliases: ['squid'] },
  { label: 'Western Honey Bee', scientific: 'Apis mellifera', aliases: ['honeybee', 'honey bee', 'bee'] },
  { label: 'Monarch Butterfly', scientific: 'Danaus plexippus', aliases: ['butterfly'] },
  { label: 'Red Imported Fire Ant', scientific: 'Solenopsis invicta', aliases: ['ant', 'fire ant'] },
  { label: 'Fruit Fly', scientific: 'Drosophila melanogaster', aliases: ['fly'] },
  { label: 'American Lobster', scientific: 'Homarus americanus', aliases: ['lobster'] },
  { label: 'Atlantic Blue Crab', scientific: 'Callinectes sapidus', aliases: ['crab'] },
  { label: 'Moon Jellyfish', scientific: 'Aurelia aurita', aliases: ['jellyfish'] },
  { label: 'Common Earthworm', scientific: 'Lumbricus terrestris', aliases: ['earthworm', 'worm'] },
  { label: 'Black Widow Spider', scientific: 'Latrodectus mactans', aliases: ['spider', 'black widow'] },
  { label: 'Emperor Scorpion', scientific: 'Pandinus imperator', aliases: ['scorpion'] },
  { label: 'Giant Sequoia', scientific: 'Sequoiadendron giganteum', aliases: ['sequoia', 'redwood'] },
  { label: 'English Oak', scientific: 'Quercus robur', aliases: ['oak', 'oak tree'] },
  { label: 'Common Sunflower', scientific: 'Helianthus annuus', aliases: ['sunflower'] },
  { label: 'Fly Agaric Mushroom', scientific: 'Amanita muscaria', aliases: ['mushroom', 'toadstool'] },
  { label: "Baker's Yeast", scientific: 'Saccharomyces cerevisiae', aliases: ['yeast'] },
  { label: 'E. coli', scientific: 'Escherichia coli', aliases: ['bacteria'] },
];

export interface CommonNameMatch {
  scientificPrimary: string;
  scientificCandidates: string[];
  label: string;
  score: number;
}

const SCIENTIFIC_LOWER_TO_COMMON = new Map<string, string>();
const SEARCH_INDEX: Array<{
  term: string;
  scientificPrimary: string;
  scientificCandidates: string[];
  label: string;
}> = [];

for (const entry of COMMON_NAME_ENTRIES) {
  const candidates = [entry.scientific, ...(entry.scientificAliases ?? [])].map((s) => s.toLowerCase());
  for (const sciLow of candidates) {
    if (!SCIENTIFIC_LOWER_TO_COMMON.has(sciLow)) {
      SCIENTIFIC_LOWER_TO_COMMON.set(sciLow, entry.label);
    }
  }
  const base = {
    scientificPrimary: entry.scientific,
    scientificCandidates: candidates,
    label: entry.label,
  };
  SEARCH_INDEX.push({ term: entry.label.toLowerCase(), ...base });
  if (entry.aliases) {
    for (const alias of entry.aliases) {
      SEARCH_INDEX.push({ term: alias.toLowerCase(), ...base });
    }
  }
}

export function getCommonNameForScientific(scientificName: string): string | null {
  if (!scientificName) return null;
  return SCIENTIFIC_LOWER_TO_COMMON.get(scientificName.trim().toLowerCase()) ?? null;
}

/**
 * Matches an everyday English animal/clade query against our common-name table,
 * returning ordered matching scientific candidates (exact > prefix > word-boundary > contains).
 */
export function matchCommonNameQuery(query: string): CommonNameMatch[] {
  const q = query.trim().toLowerCase();
  if (q.length < 2) return [];

  const bestByPrimary = new Map<string, CommonNameMatch>();

  for (const item of SEARCH_INDEX) {
    const idx = item.term.indexOf(q);
    if (idx === -1) continue;

    let score = 40;
    if (item.term === q) {
      score = 100;
    } else if (idx === 0) {
      score = 85;
    } else if (item.term[idx - 1] === ' ' || item.term[idx - 1] === '-' || item.term[idx - 1] === '/') {
      score = 70;
    }

    const key = item.scientificCandidates[0];
    const prev = bestByPrimary.get(key);
    if (!prev || score > prev.score) {
      bestByPrimary.set(key, {
        scientificPrimary: item.scientificPrimary,
        scientificCandidates: item.scientificCandidates,
        label: item.label,
        score,
      });
    }
  }

  return Array.from(bestByPrimary.values()).sort((a, b) => b.score - a.score);
}
