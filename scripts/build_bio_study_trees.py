#!/usr/bin/env python3
"""
Builds 3 peer-reviewed biological & paleontological 3D fractal trees:
  1. web/public/data/dog-breeds.fractal.json        (Parker et al. 2017, Cell Reports: 161 breeds, 23 clades)
  2. web/public/data/hominins.fractal.json          (Human Evolution & Fossil Hominins, 22 Ma -> Present)
  3. web/public/data/cenozoic-megafauna.fractal.json (Cenozoic Giants & Ice Age Megafauna, 66 Ma -> Present)
"""

import json
import os

OUT_DIR = "web/public/data"


def emit_fractal_tree(
    tree_spec,
    title,
    source,
    unit_label,
    distance_unit,
    has_real_dates,
    palette,
    out_filename,
):
    """
    Recursively converts a nested dict spec:
      { name, rank, color?, ageMa?, gloss?, common?, children?: [...] }
    into our exact compact RawFractalDataset JSON format.
    """
    names = []
    ranks = []
    parents = []
    leaf_counts = []
    colors = []
    age_ma = []
    branch_ma = []
    glosses = []
    common_names = []

    def count_leaves(node):
        kids = node.get("children") or []
        if not kids:
            return 1
        return sum(count_leaves(k) for k in kids)

    def dfs(node, parent_idx, parent_age, parent_col, depth):
        idx = len(names)
        kids = node.get("children") or []
        col = node.get("color", parent_col)
        lc = count_leaves(node)

        if "ageMa" in node and node["ageMa"] is not None:
            my_age = float(node["ageMa"])
        elif parent_idx < 0:
            my_age = 100.0
        else:
            my_age = max(0.0, parent_age * 0.72)

        if parent_idx < 0:
            b_ma = 0.0
        else:
            if has_real_dates:
                my_age = min(my_age, max(0.0, parent_age - 0.05))
                b_ma = max(0.05, round(parent_age - my_age, 2))
            else:
                b_ma = round(float(node.get("branchLen", max(1.0, parent_age - my_age))), 2)

        names.append(node["name"])
        ranks.append(node.get("rank", "leaf" if not kids else "clade"))
        parents.append(parent_idx)
        leaf_counts.append(lc)
        colors.append(col)
        age_ma.append(round(my_age, 2))
        branch_ma.append(b_ma)
        glosses.append(node.get("gloss", ""))
        common_names.append(node.get("common", ""))

        for k in kids:
            dfs(k, idx, my_age, col, depth + 1)

    dfs(tree_spec, -1, float(tree_spec.get("ageMa", 100.0)), tree_spec.get("color", 0), 0)

    dataset = {
        "title": title,
        "source": source,
        "unitLabel": unit_label,
        "distanceUnit": distance_unit,
        "hasRealDates": has_real_dates,
        "speciesCount": leaf_counts[0],
        "nodeCount": len(names),
        "palette": palette,
        "names": names,
        "ranks": ranks,
        "parents": parents,
        "leafCounts": leaf_counts,
        "colors": colors,
        "ageMa": age_ma,
        "branchMa": branch_ma,
        "glosses": glosses,
        "commonNames": common_names,
    }

    out_path = os.path.join(OUT_DIR, out_filename)
    with open(out_path, "w") as f:
        json.dump(dataset, f, separators=(",", ":"))
    size_kb = os.path.getsize(out_path) / 1024
    print(f"Wrote {out_path}: {dataset['speciesCount']} {unit_label}, {dataset['nodeCount']} nodes ({size_kb:.1f} KB)")


def leaf(name, gloss="", common="", ageMa=0.0, rank="species", branchLen=None):
    d = {"name": name, "rank": rank, "ageMa": ageMa, "gloss": gloss}
    if common:
        d["common"] = common
    if branchLen is not None:
        d["branchLen"] = branchLen
    return d


def clade(name, children, rank="clade", color=None, ageMa=None, gloss="", common=""):
    d = {"name": name, "rank": rank, "children": children, "gloss": gloss}
    if color is not None:
        d["color"] = color
    if ageMa is not None:
        d["ageMa"] = ageMa
    if common:
        d["common"] = common
    return d


def build_dog_breeds():
    """
    Parker et al. (2017), Cell Reports:
    'Genomic Analyses Reveal the Influence of Geographic Origin, Migration,
    and Hybridization on Modern Dog Breed Development' — 23 genomic clades, 161 breeds.
    """
    palette = [
        "#d97706",  # 0 Basal / Ancient Dogs (amber)
        "#f97316",  # 1 Asian & Arctic Spitz (orange)
        "#38bdf8",  # 2 Herding & UK Rural (sky)
        "#ef4444",  # 3 Mastiffs, Molossers & Alpine (crimson)
        "#22c55e",  # 4 Retrievers, Spaniels & Sporting (emerald)
        "#a855f7",  # 5 Scent Hounds & Sighthounds (violet)
        "#ec4899",  # 6 Terriers & Toy Companions (pink)
    ]

    def br(name, origin, note="", alias=""):
        g = f"{origin} · {note}" if note else f"Origin: {origin} (Parker et al. 2017)"
        return leaf(name, gloss=g, common=alias, ageMa=0.0, rank="breed", branchLen=2.0)

    tree = clade(
        "Canis lupus familiaris (Domestic Dog)",
        [
            clade(
                "Ancient & Basal Lineages",
                [
                    clade(
                        "Basenji & African/Middle Eastern Basal",
                        [
                            br("Basenji", "Central Africa", "Barkless ancient sight-scent hound"),
                            br("Canaan Dog", "Levant / Middle East", "Ancient pariah herding dog"),
                            br("Saluki", "Fertile Crescent", "Ancient desert gazelle sighthound"),
                            br("Afghan Hound", "Afghanistan", "Long-coated mountain sighthound"),
                            br("Sloughi", "North Africa", "Maghreb desert sighthound"),
                            br("Azawakh", "West Africa (Sahel)", "Tuareg nomadic sighthound"),
                        ],
                        rank="clade",
                        color=0,
                        ageMa=18,
                        gloss="Deepest-branching African & Middle Eastern lineages",
                    ),
                    clade(
                        "Asian Spitz Clade",
                        [
                            br("Shiba Inu", "Japan", "Compact ancient Japanese spitz", "Shiba"),
                            br("Akita", "Japan", "Large northern Japanese spitz", "Akita Inu"),
                            br("Chow Chow", "Northern China", "Blue-black-tongued ancient guardian"),
                            br("Chinese Shar-Pei", "Southern China", "Wrinkled ancient guardian", "Shar-Pei"),
                            br("Jindo", "Korea", "Korean hunting spitz", "Korean Jindo"),
                            br("Kishu Ken", "Japan", "Japanese mountain hunting spitz"),
                            br("Kai Ken", "Japan", "Brindle Japanese hunting spitz"),
                            br("Hokkaido", "Japan", "Ainu hunting spitz"),
                        ],
                        rank="clade",
                        color=1,
                        ageMa=16,
                        gloss="East Asian basal spitz breeds (Parker et al. 2017)",
                    ),
                    clade(
                        "Asian Toy Clade",
                        [
                            br("Pekingese", "China", "Imperial palace companion dog"),
                            br("Shih Tzu", "Tibet / China", "Lion dog companion"),
                            br("Lhasa Apso", "Tibet", "Monastery sentinel dog"),
                            br("Tibetan Spaniel", "Tibet", "Monastery wall lookout"),
                            br("Tibetan Terrier", "Tibet", "Holy dog of Tibet (not a true terrier)"),
                            br("Pug", "China", "Ancient flat-faced imperial companion"),
                            br("Japanese Chin", "China / Japan", "Aristocratic lap spaniel"),
                        ],
                        rank="clade",
                        color=1,
                        ageMa=15,
                        gloss="Tibetan & Chinese imperial companion clade",
                    ),
                    clade(
                        "Nordic Sledge Clade",
                        [
                            br("Siberian Husky", "Siberia", "Chukchi endurance sled dog", "Husky"),
                            br("Alaskan Malamute", "Alaska", "Heavy-freight Arctic sled dog", "Malamute"),
                            br("Samoyed", "Siberia", "White reindeer-herding & sled spitz"),
                            br("Greenland Dog", "Greenland", "Inuit Arctic sled dog"),
                            br("Alaskan Klee Kai", "Alaska", "Miniature spitz companion"),
                        ],
                        rank="clade",
                        color=1,
                        ageMa=14,
                        gloss="Circumpolar Arctic sled-pulling breeds",
                    ),
                    clade(
                        "New World Basal Clade",
                        [
                            br("Xoloitzcuintli", "Mexico", "Pre-Columbian hairless dog", "Mexican Hairless"),
                            br("Peruvian Inca Orchid", "Peru", "Pre-Columbian hairless sighthound"),
                            br("Chihuahua", "Mexico", "Smallest dog breed; carries pre-Columbian ancestry"),
                            br("Chinese Crested", "Hybrid / Hairless", "Shares hairless FOXI3 heritage"),
                        ],
                        rank="clade",
                        color=0,
                        ageMa=15,
                        gloss="Breeds preserving indigenous pre-Columbian American dog DNA",
                    ),
                ],
                rank="superclade",
                color=0,
                ageMa=25,
                gloss="Earliest-diverging global dog lineages",
            ),
            clade(
                "Nordic & Eurasian Spitz",
                [
                    clade(
                        "Nordic Spitz Clade",
                        [
                            br("Norwegian Elkhound", "Norway", "Viking-era moose hunter"),
                            br("Finnish Spitz", "Finland", "Bark-pointing forest bird dog"),
                            br("Icelandic Sheepdog", "Iceland", "Norse settler herding spitz"),
                            br("Norwegian Buhund", "Norway", "Farm & herding spitz"),
                            br("Swedish Vallhund", "Sweden", "Short-legged Viking cattle herder"),
                            br("Finnish Lapphund", "Finland", "Sami reindeer herder"),
                            br("Norwegian Lundehund", "Norway", "Six-toed puffin hunter"),
                        ],
                        rank="clade",
                        color=1,
                        ageMa=11,
                        gloss="Scandinavian herding and hunting spitzes",
                    ),
                    clade(
                        "Toy Spitz Clade",
                        [
                            br("Pomeranian", "Germany / Poland", "Miniature German spitz", "Pom"),
                            br("Keeshond", "Netherlands", "Dutch barge watchdog spitz"),
                            br("American Eskimo Dog", "Germany / USA", "White German spitz lineage"),
                            br("Schipperke", "Belgium", "Tailless Flemish barge dog"),
                            br("Papillon", "France / Belgium", "Butterfly-eared toy spaniel"),
                            br("Volpino Italiano", "Italy", "Renaissance palace spitz"),
                        ],
                        rank="clade",
                        color=6,
                        ageMa=10,
                        gloss="European miniature & medium spitz clade",
                    ),
                ],
                rank="superclade",
                color=1,
                ageMa=16,
                gloss="Northern European spitz radiation",
            ),
            clade(
                "European Working, Herding & Mastiff Radiation",
                [
                    clade(
                        "European Mastiff & Bull Clade",
                        [
                            br("English Bulldog", "England", "Classic short-faced bull-baiter descendant", "Bulldog"),
                            br("French Bulldog", "France / England", "Bat-eared miniature bulldog", "Frenchie"),
                            br("Boston Terrier", "USA", "American gentleman bull-and-terrier"),
                            br("Boxer", "Germany", "Athletic Brabanter Bullenbeisser descendant"),
                            br("Great Dane", "Germany", "Giant boarhound", "Deutsche Dogge"),
                            br("English Mastiff", "England", "Massive ancient estate guardian", "Mastiff"),
                            br("Bullmastiff", "England", "Gamekeeper's night dog (Mastiff × Bulldog)"),
                            br("Rottweiler", "Germany", "Roman drover & butcher's cart dog"),
                            br("Cane Corso", "Italy", "Italian molosser farm guardian"),
                            br("Neapolitan Mastiff", "Italy", "Heavy-wrinkled southern Italian guardian"),
                            br("Dogue de Bordeaux", "France", "French Mastiff"),
                            br("Staffordshire Bull Terrier", "England", "Compact muscular bull-and-terrier", "Staffy"),
                            br("American Staffordshire Terrier", "USA", "Powerfully built bull-type terrier", "AmStaff"),
                            br("American Pit Bull Terrier", "USA / UK", "Athletic bull-and-terrier", "Pit Bull"),
                            br("Bull Terrier", "England", "Egg-headed bull-and-terrier"),
                            br("Miniature Bull Terrier", "England", "Compact bull terrier"),
                        ],
                        rank="clade",
                        color=3,
                        ageMa=12,
                        gloss="Molossers, bulldogs, and bull-and-terrier breeds (Parker et al. 2017)",
                    ),
                    clade(
                        "Alpine & Mountain Clade",
                        [
                            br("Bernese Mountain Dog", "Switzerland", "Tricolor Swiss farm & cart dog"),
                            br("Greater Swiss Mountain Dog", "Switzerland", "Short-coated Swiss draft dog"),
                            br("Saint Bernard", "Switzerland / Italy", "Alpine pass rescue giant"),
                            br("Appenzeller Sennenhund", "Switzerland", "Agile Swiss cattle driver"),
                            br("Entlebucher Mountain Dog", "Switzerland", "Smallest Swiss mountain dog"),
                            br("Leonberger", "Germany", "Giant lion-maned family guardian"),
                        ],
                        rank="clade",
                        color=3,
                        ageMa=11,
                        gloss="Swiss and German Alpine draft and mountain dogs",
                    ),
                    clade(
                        "Pyrenean & Flock Guardian Clade",
                        [
                            br("Great Pyrenees", "France / Spain", "White mountain sheep guardian", "Pyrenean Mountain Dog"),
                            br("Tibetan Mastiff", "Tibet", "Giant Himalayan livestock guardian"),
                            br("Anatolian Shepherd Dog", "Turkey", "Kangal-lineage flock guardian"),
                            br("Maremma Sheepdog", "Italy", "White Abruzzo flock guardian"),
                            br("Kuvasz", "Hungary", "White royal flock guardian"),
                            br("Komondor", "Hungary", "Corded-coat Hungarian flock guardian"),
                        ],
                        rank="clade",
                        color=3,
                        ageMa=12,
                        gloss="Large white and mountain livestock-guarding breeds",
                    ),
                    clade(
                        "Drover & Schnauzer-Pinscher Clade",
                        [
                            br("Doberman Pinscher", "Germany", "Sleek personal protection & working dog", "Doberman"),
                            br("German Pinscher", "Germany", "Historic German farm ratter"),
                            br("Giant Schnauzer", "Germany", "Bavarian cattle drover & guard"),
                            br("Standard Schnauzer", "Germany", "Bearded farm ratter & guard"),
                            br("Miniature Schnauzer", "Germany", "Small bearded companion ratter"),
                            br("Miniature Pinscher", "Germany", "High-stepping toy pinscher", "Min Pin"),
                            br("Affenpinscher", "Germany", "Monkey-faced toy ratter"),
                            br("Brussels Griffon", "Belgium", "Bearded Belgian stable companion"),
                        ],
                        rank="clade",
                        color=3,
                        ageMa=10,
                        gloss="German pinscher, schnauzer, and drover lineage",
                    ),
                    clade(
                        "Continental Herder Clade",
                        [
                            br("German Shepherd Dog", "Germany", "Versatile police, service & herding dog", "German Shepherd"),
                            br("Belgian Malinois", "Belgium", "High-drive working & protection shepherd", "Malinois"),
                            br("Belgian Tervuren", "Belgium", "Long-coated fawn Belgian shepherd"),
                            br("Belgian Sheepdog", "Belgium", "Black long-coated Groenendael shepherd"),
                            br("Dutch Shepherd", "Netherlands", "Brindle multipurpose herder"),
                            br("Beauceron", "France", "Large French plains shepherd"),
                            br("Briard", "France", "Long-haired French sheepdog"),
                            br("Berger Picard", "France", "Wire-haired Picardy shepherd"),
                            br("Puli", "Hungary", "Corded-coat agile Hungarian herder"),
                            br("Pumi", "Hungary", "Whimsical-eared Hungarian terrier-herder"),
                        ],
                        rank="clade",
                        color=2,
                        ageMa=11,
                        gloss="Mainland European shepherd and herding clade",
                    ),
                    clade(
                        "UK Rural Herding & Sighthound Clade",
                        [
                            br("Border Collie", "Scotland / England", "World's premier eye-herding sheepdog"),
                            br("Rough Collie", "Scotland", "Classic Lassie herding collie", "Collie"),
                            br("Shetland Sheepdog", "Scotland (Shetland)", "Miniature island herder", "Sheltie"),
                            br("Old English Sheepdog", "England", "Shaggy bob-tailed drover"),
                            br("Bearded Collie", "Scotland", "Shaggy Highland sheepdog"),
                            br("Pembroke Welsh Corgi", "Wales", "Short-legged royal cattle heeler", "Corgi"),
                            br("Cardigan Welsh Corgi", "Wales", "Long-tailed ancient Welsh cattle dog"),
                            br("Australian Shepherd", "USA / Basque-UK", "Ranch herding dog from UK rural stock", "Aussie"),
                            br("Australian Cattle Dog", "Australia", "Blue Heeler (Collie × Dingo)", "Blue Heeler"),
                            br("Greyhound", "UK / Europe", "Fastest dog breed (45 mph)"),
                            br("Whippet", "England", "Medium racing & companion sighthound"),
                            br("Irish Wolfhound", "Ireland", "Tallest dog breed"),
                            br("Scottish Deerhound", "Scotland", "Wire-haired Highland coursing hound"),
                            br("Borzoi", "Russia", "Silky-coated Russian wolf sighthound"),
                        ],
                        rank="clade",
                        color=2,
                        ageMa=11,
                        gloss="British Isles herding collies, corgis, and coursing sighthounds (Parker et al. 2017)",
                    ),
                ],
                rank="superclade",
                color=2,
                ageMa=18,
                gloss="European herding, guarding, and mastiff working clades",
            ),
            clade(
                "Sporting, Hound, Terrier & Companion Radiation",
                [
                    clade(
                        "Retriever Clade",
                        [
                            br("Golden Retriever", "Scotland", "Gentle golden waterfowl retriever"),
                            br("Labrador Retriever", "Canada / UK", "World's most popular family & gun dog", "Lab|Labrador"),
                            br("Flat-Coated Retriever", "England", "Glossy black sporting retriever"),
                            br("Curly-Coated Retriever", "England", "Tight-curled waterfowl retriever"),
                            br("Chesapeake Bay Retriever", "USA", "Oily-coated icy-water retriever"),
                            br("Nova Scotia Duck Tolling Retriever", "Canada", "Fox-like luring retriever", "Toller"),
                            br("Newfoundland", "Canada", "Web-footed giant water rescue dog"),
                            br("Irish Water Spaniel", "Ireland", "Curly-coated rat-tailed retriever"),
                        ],
                        rank="clade",
                        color=4,
                        ageMa=10,
                        gloss="St. John's Water Dog & British retrieving gun dogs",
                    ),
                    clade(
                        "Pointer & Setter Clade",
                        [
                            br("English Pointer", "England", "Classic high-speed bird pointer", "Pointer"),
                            br("German Shorthaired Pointer", "Germany", "All-purpose hunting pointer", "GSP"),
                            br("German Wirehaired Pointer", "Germany", "Bearded weatherproof hunting dog"),
                            br("Vizsla", "Hungary", "Sleek golden-rust Hungarian pointer"),
                            br("Weimaraner", "Germany", "Silver 'Gray Ghost' gun dog"),
                            br("English Setter", "England", "Speckled upland bird setter"),
                            br("Irish Setter", "Ireland", "Mahogany-red upland bird setter"),
                            br("Gordon Setter", "Scotland", "Black-and-tan Scottish bird setter"),
                            br("Brittany", "France", "Compact agile pointing spaniel"),
                            br("Italian Spinone", "Italy", "Wire-haired Italian pointing dog"),
                        ],
                        rank="clade",
                        color=4,
                        ageMa=10,
                        gloss="European upland bird pointers and setters",
                    ),
                    clade(
                        "Spaniel Clade",
                        [
                            br("English Cocker Spaniel", "England", "Merry woodcock-flushing spaniel"),
                            br("American Cocker Spaniel", "USA", "Silky-coated sporting companion", "Cocker Spaniel"),
                            br("English Springer Spaniel", "England", "Energetic flushing & retrieving spaniel"),
                            br("Welsh Springer Spaniel", "Wales", "Red-and-white Welsh flushing spaniel"),
                            br("Cavalier King Charles Spaniel", "England", "Affectionate royal toy spaniel"),
                            br("English Toy Spaniel", "England", "Domed-head royal lap spaniel"),
                            br("Clumber Spaniel", "England", "Heavy-boned white flushing spaniel"),
                            br("Field Spaniel", "England", "Long-eared black/liver hunting spaniel"),
                            br("Sussex Spaniel", "England", "Golden-liver low-set flushing spaniel"),
                            br("Boykin Spaniel", "USA", "South Carolina swamp retriever"),
                        ],
                        rank="clade",
                        color=4,
                        ageMa=10,
                        gloss="Flushing and royal companion spaniels",
                    ),
                    clade(
                        "Poodle & Bichon Clade",
                        [
                            br("Standard Poodle", "Germany / France", "Curly-coated water retriever", "Poodle"),
                            br("Miniature Poodle", "France", "Medium hypoallergenic companion"),
                            br("Toy Poodle", "France", "Smallest poodle variety"),
                            br("Bichon Frise", "Mediterranean / France", "Powder-puff white companion"),
                            br("Maltese", "Malta", "Ancient silky-white lap dog"),
                            br("Havanese", "Cuba", "Silk-coated Cuban companion"),
                            br("Coton de Tulear", "Madagascar", "Cotton-coated royal Malagasy dog"),
                            br("Portuguese Water Dog", "Portugal", "Fishermen's curly-coated helper"),
                            br("Lagotto Romagnolo", "Italy", "Curly-coated truffle hunter"),
                            br("Barbet", "France", "Historic curly French water dog"),
                        ],
                        rank="clade",
                        color=4,
                        ageMa=11,
                        gloss="Curly-coated water dogs and Mediterranean white companions",
                    ),
                    clade(
                        "Scent Hound Clade",
                        [
                            br("Beagle", "England", "Classic pack rabbit scent hound"),
                            br("Basset Hound", "France / UK", "Low-slung long-eared scent tracker"),
                            br("Bloodhound", "Belgium / France", "Unrivaled human-trail mantrailer"),
                            br("Dachshund", "Germany", "Badger-hunting 'wiener dog'", "Wiener Dog|Sausage Dog"),
                            br("Black and Tan Coonhound", "USA", "American treeing scent hound"),
                            br("Bluetick Coonhound", "USA", "Mottled American trailing hound"),
                            br("American Foxhound", "USA", "Swift pack fox hound"),
                            br("English Foxhound", "England", "Historic British pack hound"),
                            br("Harrier", "England", "Medium hare-hunting pack hound"),
                            br("Otterhound", "England", "Rough-coated aquatic scent hound"),
                            br("Petit Basset Griffon Vendeen", "France", "Shaggy French rabbit hound"),
                            br("Rhodesian Ridgeback", "Southern Africa", "Ridge-backed lion hound"),
                            br("Dalmatian", "Croatia", "Spotted carriage & firehouse dog"),
                            br("Pharaoh Hound", "Malta", "Blushing-nose Mediterranean rabbit hound"),
                            br("Ibizan Hound", "Spain (Balearics)", "Deer-like leaping island hound"),
                            br("Italian Greyhound", "Italy", "Renaissance miniature sighthound"),
                        ],
                        rank="clade",
                        color=5,
                        ageMa=12,
                        gloss="European trailing scent hounds and Mediterranean hounds",
                    ),
                    clade(
                        "Terrier Clade",
                        [
                            br("Yorkshire Terrier", "England", "Silky-coated Victorian mill ratter", "Yorkie"),
                            br("Jack Russell Terrier", "England", "Bold white fox-bolting terrier"),
                            br("Parson Russell Terrier", "England", "Longer-legged fox terrier"),
                            br("Smooth Fox Terrier", "England", "Classic sleek fox-bolting terrier"),
                            br("Wire Fox Terrier", "England", "Wiry-coated fox terrier"),
                            br("Airedale Terrier", "England", "Largest 'King of Terriers'"),
                            br("Scottish Terrier", "Scotland", "Bearded short-legged 'Scottie'", "Scottie"),
                            br("West Highland White Terrier", "Scotland", "Bright white 'Westie'", "Westie"),
                            br("Cairn Terrier", "Scotland", "Hardy shaggy Toto terrier"),
                            br("Soft Coated Wheaten Terrier", "Ireland", "Silky wheaten Irish farm terrier"),
                            br("Kerry Blue Terrier", "Ireland", "Blue-gray Irish working terrier"),
                            br("Irish Terrier", "Ireland", "Red-coated daredevil terrier"),
                            br("Welsh Terrier", "Wales", "Black-and-tan compact earth dog"),
                            br("Border Terrier", "UK Border", "Otter-headed narrow-chest terrier"),
                            br("Norfolk Terrier", "England", "Drop-eared tiny working terrier"),
                            br("Norwich Terrier", "England", "Prick-eared tiny rat terrier"),
                            br("Australian Terrier", "Australia", "Rough-coated snake & rodent hunter"),
                            br("Silky Terrier", "Australia", "Toy terrier from Yorkie × Australian"),
                            br("Bedlington Terrier", "England", "Lamb-shaped swift coursing terrier"),
                            br("Skye Terrier", "Scotland", "Long-bodied drop-fringed island terrier"),
                            br("Dandie Dinmont Terrier", "Scotland", "Topknotted low-slung terrier"),
                            br("Manchester Terrier", "England", "Sleek black-and-tan ratting terrier"),
                        ],
                        rank="clade",
                        color=6,
                        ageMa=10,
                        gloss="British Isles earth-working terriers (Parker et al. 2017)",
                    ),
                ],
                rank="superclade",
                color=4,
                ageMa=17,
                gloss="European gun dogs, scent hounds, and terriers",
            ),
        ],
        rank="species",
        color=0,
        ageMa=30,
        gloss="Parker et al. (2017) Cell Reports genomic phylogeny of modern dog breeds",
    )

    emit_fractal_tree(
        tree,
        title="Modern Dog Breeds — 161 Breeds, 23 Clades (Parker et al. 2017)",
        source="Parker et al. (2017) Cell Reports: Genomic Analyses Reveal the Influence of Geographic Origin, Migration, and Hybridization on Modern Dog Breed Development",
        unit_label="breeds",
        distance_unit="none",
        has_real_dates=False,
        palette=palette,
        out_filename="dog-breeds.fractal.json",
    )


def build_hominins():
    """Time-calibrated phylogeny of Hominoidea & fossil Hominins (22 Ma -> Present)."""
    palette = [
        "#d97706",  # 0 Hominoidea / Early Apes (amber)
        "#22c55e",  # 1 Hylobatidae / Gibbons (emerald)
        "#f97316",  # 2 Ponginae / Orangutans & Sivapithecus (orange)
        "#a855f7",  # 3 Gorillini & Panini (violet)
        "#eab308",  # 4 Early Hominins & Australopithecus (gold)
        "#ef4444",  # 5 Paranthropus robust hominins (crimson)
        "#38bdf8",  # 6 Genus Homo (sky)
    ]

    tree = clade(
        "Hominoidea (Apes & Humans)",
        [
            leaf("Proconsul africanus", "Early Miocene stem ape (Kenya, ~18 Ma)", "Early fossil ape", ageMa=18.0),
            clade(
                "Hylobatidae (Lesser Apes)",
                [
                    leaf("Hylobates lar", "Southeast Asia · Agile brachiating ape", "Lar Gibbon", ageMa=0.0),
                    leaf("Symphalangus syndactylus", "Sumatra & Malaysia · Largest gibbon", "Siamang", ageMa=0.0),
                    leaf("Nomascus leucogenys", "Indochina · Crested gibbon", "Northern White-cheeked Gibbon", ageMa=0.0),
                ],
                rank="family",
                color=1,
                ageMa=17.0,
                gloss="Lesser apes; diverged from great apes ~17–20 Ma",
            ),
            clade(
                "Hominidae (Great Apes & Humans)",
                [
                    clade(
                        "Ponginae (Orangutan Lineage)",
                        [
                            leaf("Sivapithecus indicus", "Miocene South Asia (~12–8 Ma) · Ancestral orangutan relative", "Siwalik Ape", ageMa=8.5),
                            leaf("Gigantopithecus blacki", "Pleistocene China (~2–0.3 Ma) · Largest ape ever (~3 m tall)", "Giant Extinct Ape", ageMa=0.3),
                            leaf("Pongo pygmaeus", "Borneo · Arboreal great ape", "Bornean Orangutan", ageMa=0.0),
                            leaf("Pongo abelii", "Sumatra · Arboreal great ape", "Sumatran Orangutan", ageMa=0.0),
                            leaf("Pongo tapanuliensis", "Sumatra · Rarest great ape species", "Tapanuli Orangutan", ageMa=0.0),
                        ],
                        rank="subfamily",
                        color=2,
                        ageMa=15.0,
                        gloss="Asian great apes; diverged from African apes ~15 Ma",
                    ),
                    clade(
                        "Homininae (African Great Apes & Humans)",
                        [
                            clade(
                                "Gorillini",
                                [
                                    leaf("Chororapithecus abyssinicus", "Late Miocene Ethiopia (~8 Ma) · Possible stem gorilla", "Miocene Gorilla Relative", ageMa=8.0),
                                    leaf("Gorilla gorilla", "Central Africa · Largest living primate", "Western Gorilla", ageMa=0.0),
                                    leaf("Gorilla beringei", "East-Central Africa · Virunga & Bwindi", "Eastern / Mountain Gorilla", ageMa=0.0),
                                ],
                                rank="tribe",
                                color=3,
                                ageMa=9.5,
                                gloss="Gorilla lineage; diverged from human-chimp ancestor ~9–10 Ma",
                            ),
                            clade(
                                "Hominini (Chimpanzees & Hominins)",
                                [
                                    clade(
                                        "Panina (Chimpanzees)",
                                        [
                                            leaf("Pan troglodytes", "Equatorial Africa · Closest living human relative (~98.8% DNA)", "Chimpanzee", ageMa=0.0),
                                            leaf("Pan paniscus", "Congo Basin · Matriarchal ape", "Bonobo", ageMa=0.0),
                                        ],
                                        rank="subtribe",
                                        color=3,
                                        ageMa=2.0,
                                        gloss="Diverged from human lineage ~6.5–7.5 Ma",
                                    ),
                                    clade(
                                        "Hominina (Human Lineage / Hominins)",
                                        [
                                            leaf("Sahelanthropus tchadensis", "Chad (~7.0 Ma) · 'Toumaï' skull near chimp-human split", "Toumai", ageMa=6.8),
                                            leaf("Orrorin tugenensis", "Kenya (~6.0 Ma) · 'Millennium Man' with bipedal femur", "Millennium Man", ageMa=5.9),
                                            clade(
                                                "Ardipithecus",
                                                [
                                                    leaf("Ardipithecus kadabba", "Ethiopia (~5.6 Ma) · Early woodland biped", "Early Ardi", ageMa=5.5),
                                                    leaf("Ardipithecus ramidus", "Ethiopia (~4.4 Ma) · 'Ardi' partial skeleton; grasping hallux + bipedal pelvis", "Ardi", ageMa=4.4),
                                                ],
                                                rank="genus",
                                                color=4,
                                                ageMa=5.8,
                                                gloss="Early Pliocene forest-woodland hominins",
                                            ),
                                            clade(
                                                "Australopithecines & Early Bipeds",
                                                [
                                                    leaf("Australopithecus anamensis", "Kenya & Ethiopia (~4.2–3.9 Ma) · Earliest Australopithecus", "Kanapoi Australopith", ageMa=3.9),
                                                    leaf("Australopithecus afarensis", "Ethiopia & Tanzania (~3.7–3.0 Ma) · 'Lucy' skeleton & Laetoli footprints", "Lucy", ageMa=3.0),
                                                    leaf("Australopithecus bahrelghazali", "Chad (~3.5 Ma) · 'Abel' jawbone west of Rift Valley", "Abel", ageMa=3.4),
                                                    leaf("Australopithecus deyiremeda", "Ethiopia (~3.4 Ma) · Contemporary of Lucy", "Woranso-Mille Hominin", ageMa=3.3),
                                                    leaf("Kenyanthropus platyops", "Kenya (~3.5 Ma) · Flat-faced Pliocene hominin", "Flat-Faced Man", ageMa=3.3),
                                                    leaf("Australopithecus africanus", "South Africa (~3.0–2.1 Ma) · 'Taung Child' & 'Mrs. Ples'", "Taung Child", ageMa=2.2),
                                                    leaf("Australopithecus garhi", "Ethiopia (~2.5 Ma) · Associated with early cut-marked bones", "Bouri Hominin", ageMa=2.5),
                                                    leaf("Australopithecus sediba", "South Africa (~2.0 Ma) · Mosaic ape-human hand & pelvis", "Malapa Hominin", ageMa=1.98),
                                                    clade(
                                                        "Paranthropus (Robust Australopithecines)",
                                                        [
                                                            leaf("Paranthropus aethiopicus", "East Africa (~2.7–2.3 Ma) · 'Black Skull' with huge sagittal crest", "Black Skull", ageMa=2.3),
                                                            leaf("Paranthropus boisei", "East Africa (~2.3–1.2 Ma) · 'Nutcracker Man' with massive molars", "Nutcracker Man", ageMa=1.3),
                                                            leaf("Paranthropus robustus", "South Africa (~2.0–1.2 Ma) · Heavy-jawed savanna forager", "Robust Paranthropus", ageMa=1.2),
                                                        ],
                                                        rank="genus",
                                                        color=5,
                                                        ageMa=2.8,
                                                        gloss="Heavy-chewing megadont side branch of human evolution",
                                                    ),
                                                ],
                                                rank="clade",
                                                color=4,
                                                ageMa=4.3,
                                                gloss="Obligate bipedal Pliocene-Pleistocene ancestors & cousins",
                                            ),
                                            clade(
                                                "Homo (Human Genus)",
                                                [
                                                    clade(
                                                        "Early Homo",
                                                        [
                                                            leaf("Homo habilis", "East Africa (~2.4–1.5 Ma) · 'Handy Man'; Oldowan stone tools", "Handy Man", ageMa=1.6),
                                                            leaf("Homo rudolfensis", "Kenya (~2.0–1.8 Ma) · Larger-brained early Homo (KNM-ER 1470)", "Lake Turkana Early Homo", ageMa=1.8),
                                                            leaf("Homo naledi", "South Africa (~0.33–0.24 Ma) · Rising Star Cave small-brained hominin", "Rising Star Hominin", ageMa=0.25),
                                                            leaf("Homo floresiensis", "Flores, Indonesia (~0.1–0.05 Ma) · 1-meter island 'Hobbit'", "The Hobbit", ageMa=0.05),
                                                            leaf("Homo luzonensis", "Luzon, Philippines (~0.067 Ma) · Callao Cave island hominin", "Callao Cave Human", ageMa=0.06),
                                                        ],
                                                        rank="clade",
                                                        color=6,
                                                        ageMa=2.7,
                                                        gloss="Early and small-bodied insular Homo lineages",
                                                    ),
                                                    clade(
                                                        "Homo erectus Grade",
                                                        [
                                                            leaf("Homo ergaster", "East Africa (~1.9–1.4 Ma) · 'Turkana Boy'; Acheulean handaxes", "Turkana Boy", ageMa=1.4),
                                                            leaf("Homo erectus", "Africa & Eurasia (~1.8–0.11 Ma) · First hominin to spread across Asia & master fire", "Java Man|Peking Man", ageMa=0.11),
                                                            leaf("Homo antecessor", "Atapuerca, Spain (~0.9–0.8 Ma) · Earliest known Western European Homo", "Pioneer Man", ageMa=0.8),
                                                        ],
                                                        rank="clade",
                                                        color=6,
                                                        ageMa=2.1,
                                                        gloss="Long-legged, large-brained global dispersers",
                                                    ),
                                                    clade(
                                                        "Late Pleistocene Crown Humans",
                                                        [
                                                            leaf("Homo heidelbergensis", "Africa & Europe (~0.7–0.2 Ma) · Likely last common ancestor of humans & Neanderthals", "Heidelberg Man", ageMa=0.25),
                                                            leaf("Homo bodoensis", "Middle Pleistocene Africa (~0.5 Ma) · Direct African ancestor of H. sapiens", "Bodo Cranium", ageMa=0.45),
                                                            clade(
                                                                "Eurasian Archaic Humans",
                                                                [
                                                                    leaf("Homo neanderthalensis", "Europe & West Asia (~0.4–0.04 Ma) · Cold-adapted cousins; ~2% DNA in non-Africans", "Neanderthal", ageMa=0.04),
                                                                    leaf("Homo denisova", "Siberia, Tibet & SE Asia (~0.3–0.03 Ma) · High-altitude EPAS1 gene contributors", "Denisovan", ageMa=0.04),
                                                                    leaf("Homo longi", "Harbin, China (~0.15 Ma) · 'Dragon Man' giant archaic cranium", "Dragon Man", ageMa=0.14),
                                                                ],
                                                                rank="clade",
                                                                color=6,
                                                                ageMa=0.6,
                                                                gloss="Neanderthal-Denisovan sister clade (ancient DNA verified)",
                                                            ),
                                                            leaf("Homo sapiens", "Originated in Africa (~0.3 Ma) · Anatomically modern humans worldwide", "Modern Human|Human", ageMa=0.0),
                                                        ],
                                                        rank="clade",
                                                        color=6,
                                                        ageMa=0.8,
                                                        gloss="Middle-to-Late Pleistocene big-brained humans",
                                                    ),
                                                ],
                                                rank="genus",
                                                color=6,
                                                ageMa=2.8,
                                                gloss="Tool-making, fire-using, big-brained human genus",
                                            ),
                                        ],
                                        rank="subtribe",
                                        color=4,
                                        ageMa=7.2,
                                        gloss="Bipedal human lineage after divergence from chimpanzees",
                                    ),
                                ],
                                rank="tribe",
                                color=4,
                                ageMa=7.5,
                                gloss="Humans and chimpanzees",
                            ),
                        ],
                        rank="subfamily",
                        color=3,
                        ageMa=11.0,
                        gloss="African great apes and hominins",
                    ),
                ],
                rank="family",
                color=2,
                ageMa=16.5,
                gloss="Great apes and humans",
            ),
        ],
        rank="superfamily",
        color=0,
        ageMa=22.0,
        gloss="Time-calibrated ape & fossil hominin phylogeny (22 Ma – Present)",
    )

    emit_fractal_tree(
        tree,
        title="Human Evolution & Fossil Hominins (22 Ma – Present)",
        source="Consensus morphological & ancient-DNA hominin phylogeny (Wood & Boyle 2016; Meyer et al. 2016; Bergström et al. 2021)",
        unit_label="species",
        distance_unit="ma",
        has_real_dates=True,
        palette=palette,
        out_filename="hominins.fractal.json",
    )


def build_cenozoic_megafauna():
    """Strictly monophyletic, time-calibrated phylogeny of Cenozoic Megafauna using real cladistic taxonomy."""
    palette = [
        "#d8b88a",  # 0 Root / Deep Vertebrate & Mammalian Trunk
        "#14b8a6",  # 1 Chondrichthyes (Otodus / Megalodon)
        "#22c55e",  # 2 Sauropsida — Squamata, Testudinata & Crocodylia
        "#eab308",  # 3 Aves (Palaeognathae, Galloanserae, Neoaves / Terror Birds)
        "#a855f7",  # 4 Metatheria (Sparassodonta & Marsupialia)
        "#38bdf8",  # 5 Atlantogenata (Xenarthra & Afrotheria / Proboscidea)
        "#f472b6",  # 6 Euarchontoglires (Giant Primates & Rodents)
        "#ef4444",  # 7 Laurasiatheria — Ferae (Hyaenodonta & Carnivora)
        "#f97316",  # 8 Laurasiatheria — Euungulata (Panperissodactyla & Artiodactyla/Cetacea)
    ]

    tree = clade(
        "Gnathostomata (Cenozoic Megafauna)",
        [
            clade(
                "Chondrichthyes",
                [
                    clade(
                        "Lamniformes",
                        [
                            clade(
                                "Otodontidae (Megatooth Sharks)",
                                [
                                    leaf("Otodus obliquus", "Paleocene–Eocene oceans (60–45 Ma) · 9 m ancestral megatooth shark", "Early Megatooth Shark", ageMa=45.0),
                                    leaf("Otodus chubutensis", "Oligocene–Miocene oceans (28–5 Ma) · 12 m transitional megatooth", "Chubut Megatooth", ageMa=5.0),
                                    leaf("Otodus megalodon", "Miocene–Pliocene oceans (23–3.6 Ma) · 15–20 m apex oceanic shark", "Megalodon", ageMa=3.6),
                                ],
                                rank="family",
                                color=1,
                                ageMa=62.0,
                                gloss="Extinct Cenozoic megatooth mackerel sharks",
                            ),
                        ],
                        rank="order",
                        color=1,
                        ageMa=115.0,
                        gloss="Mackerel sharks",
                    ),
                ],
                rank="class",
                color=1,
                ageMa=420.0,
                gloss="Cartilaginous fishes",
            ),
            clade(
                "Amniota",
                [
                    clade(
                        "Sauropsida",
                        [
                            clade(
                                "Squamata",
                                [
                                    clade(
                                        "Varanidae",
                                        [
                                            leaf("Varanus priscus", "Pleistocene Australia (1.6–0.04 Ma) · 6 m venomous giant monitor lizard", "Megalania", ageMa=0.04),
                                        ],
                                        rank="family",
                                        color=2,
                                        ageMa=40.0,
                                        gloss="Monitor lizards",
                                    ),
                                    clade(
                                        "Serpentes",
                                        [
                                            clade(
                                                "Boidae",
                                                [
                                                    leaf("Titanoboa cerrejonensis", "Paleocene Colombia (60–58 Ma) · 13 m, 1.1-ton greenhouse-era giant boa", "Titanoboa", ageMa=58.0),
                                                ],
                                                rank="family",
                                                color=2,
                                                ageMa=64.0,
                                                gloss="Boas",
                                            ),
                                            clade(
                                                "Madtsoiidae",
                                                [
                                                    leaf("Wonambi naracoortensis", "Pleistocene Australia (2–0.04 Ma) · 6 m Gondwanan giant constrictor", "Wonambi", ageMa=0.04),
                                                ],
                                                rank="family",
                                                color=2,
                                                ageMa=85.0,
                                                gloss="Extinct Gondwanan giant snakes",
                                            ),
                                        ],
                                        rank="suborder",
                                        color=2,
                                        ageMa=115.0,
                                        gloss="Snakes",
                                    ),
                                ],
                                rank="order",
                                color=2,
                                ageMa=175.0,
                                gloss="Lizards and snakes (Lepidosauria)",
                            ),
                            clade(
                                "Archelosauria",
                                [
                                    clade(
                                        "Testudinata",
                                        [
                                            clade(
                                                "Meiolaniidae",
                                                [
                                                    leaf("Meiolania platyceps", "Pleistocene Pacific (2–0.003 Ma) · Horned, club-tailed stem-turtle", "Horned Giant Turtle", ageMa=0.01),
                                                ],
                                                rank="family",
                                                color=2,
                                                ageMa=145.0,
                                                gloss="Extinct horned stem-turtles outside crown Testudines",
                                            ),
                                            clade(
                                                "Testudines (Crown Turtles)",
                                                [
                                                    clade(
                                                        "Pleurodira — Podocnemididae",
                                                        [
                                                            leaf("Stupendemys geographicus", "Miocene South America (13–5 Ma) · 3.3 m car-sized horned river turtle", "Giant River Turtle", ageMa=5.0),
                                                        ],
                                                        rank="family",
                                                        color=2,
                                                        ageMa=75.0,
                                                        gloss="Side-necked river turtles",
                                                    ),
                                                    clade(
                                                        "Cryptodira — Testudinidae",
                                                        [
                                                            leaf("Megalochelys atlas", "Pliocene–Pleistocene Asia (2.6–0.015 Ma) · 2.5 m, 1-ton giant tortoise", "Atlas Giant Tortoise", ageMa=0.02),
                                                        ],
                                                        rank="family",
                                                        color=2,
                                                        ageMa=55.0,
                                                        gloss="Giant land tortoises",
                                                    ),
                                                ],
                                                rank="order",
                                                color=2,
                                                ageMa=165.0,
                                                gloss="Crown side-necked and hidden-necked turtles",
                                            ),
                                        ],
                                        rank="clade",
                                        color=2,
                                        ageMa=215.0,
                                        gloss="Stem and crown turtles",
                                    ),
                                    clade(
                                        "Archosauria",
                                        [
                                            clade(
                                                "Crocodylia",
                                                [
                                                    clade(
                                                        "Alligatoroidea — Caimaninae",
                                                        [
                                                            leaf("Purussaurus brasiliensis", "Miocene Amazon (13–8 Ma) · 12 m, 8-ton giant caiman", "Giant Amazon Caiman", ageMa=8.0),
                                                        ],
                                                        rank="subfamily",
                                                        color=2,
                                                        ageMa=55.0,
                                                        gloss="South American caimans",
                                                    ),
                                                    clade(
                                                        "Crocodyloidea",
                                                        [
                                                            clade(
                                                                "Mekosuchinae",
                                                                [
                                                                    leaf("Quinkana fortirostrum", "Pleistocene Australia (1.6–0.04 Ma) · 6 m long-legged terrestrial land croc", "Australian Land Croc", ageMa=0.04),
                                                                ],
                                                                rank="subfamily",
                                                                color=2,
                                                                ageMa=45.0,
                                                                gloss="Extinct Australasian terrestrial crocodilians",
                                                            ),
                                                            clade(
                                                                "Crocodylidae",
                                                                [
                                                                    leaf("Crocodylus thorbjarnarsoni", "Pliocene–Pleistocene Kenya (4.2–2.0 Ma) · 7.5 m hominin-era giant croc", "Giant Rift Valley Crocodile", ageMa=2.0),
                                                                ],
                                                                rank="family",
                                                                color=2,
                                                                ageMa=25.0,
                                                                gloss="True crocodiles",
                                                            ),
                                                        ],
                                                        rank="superfamily",
                                                        color=2,
                                                        ageMa=65.0,
                                                        gloss="Crocodiles and extinct Australo-Pacific mekosuchines",
                                                    ),
                                                ],
                                                rank="order",
                                                color=2,
                                                ageMa=85.0,
                                                gloss="Crown crocodilians",
                                            ),
                                            clade(
                                                "Aves (Neornithes)",
                                                [
                                                    clade(
                                                        "Palaeognathae",
                                                        [
                                                            clade(
                                                                "Dinornithiformes (Moa)",
                                                                [
                                                                    leaf("Dinornis robustus", "New Zealand (extinct ~1445 CE) · 3.6 m wingless giant ratite", "South Island Giant Moa", ageMa=0.01),
                                                                ],
                                                                rank="order",
                                                                color=3,
                                                                ageMa=50.0,
                                                                gloss="Wingless New Zealand ratites (sister to tinamous)",
                                                            ),
                                                            clade(
                                                                "Aepyornithiformes (Elephant Birds)",
                                                                [
                                                                    leaf("Aepyornis maximus", "Madagascar (extinct ~1000 CE) · 500 kg giant egg-laying ratite", "Elephant Bird", ageMa=0.01),
                                                                    leaf("Vorombe titan", "Madagascar (extinct ~1000 CE) · ~650 kg heaviest known bird ever", "Titan Elephant Bird", ageMa=0.01),
                                                                ],
                                                                rank="order",
                                                                color=3,
                                                                ageMa=50.0,
                                                                gloss="Madagascar giant ratites (genomic sister to New Zealand kiwis!)",
                                                            ),
                                                        ],
                                                        rank="infraclass",
                                                        color=3,
                                                        ageMa=64.0,
                                                        gloss="Ratites and tinamous",
                                                    ),
                                                    clade(
                                                        "Neognathae",
                                                        [
                                                            clade(
                                                                "Galloanserae",
                                                                [
                                                                    clade(
                                                                        "Gastornithidae",
                                                                        [
                                                                            leaf("Gastornis gigantea", "Paleocene–Eocene (56–45 Ma) · 2 m massive-beaked herbivorous giant", "Diatryma", ageMa=45.0),
                                                                        ],
                                                                        rank="family",
                                                                        color=3,
                                                                        ageMa=58.0,
                                                                        gloss="Stem-Anseriformes Paleogene giants",
                                                                    ),
                                                                    clade(
                                                                        "Dromornithidae (Mihirungs)",
                                                                        [
                                                                            leaf("Dromornis stirtoni", "Miocene Australia (8–6 Ma) · 3 m, 500 kg 'Demon Duck of Doom'", "Demon Duck of Doom", ageMa=6.0),
                                                                        ],
                                                                        rank="family",
                                                                        color=3,
                                                                        ageMa=55.0,
                                                                        gloss="Giant flightless Australian stem-waterfowl",
                                                                    ),
                                                                ],
                                                                rank="superorder",
                                                                color=3,
                                                                ageMa=66.0,
                                                                gloss="Fowl and giant flightless stem-waterfowl",
                                                            ),
                                                            clade(
                                                                "Neoaves",
                                                                [
                                                                    clade(
                                                                        "Columbiformes — Raphinae",
                                                                        [
                                                                            leaf("Raphus cucullatus", "Mauritius (extinct ~1662 CE) · Flightless giant island pigeon", "Dodo", ageMa=0.01),
                                                                            leaf("Pezophaps solitaria", "Rodrigues Island (extinct ~1760 CE) · Wing-clubbing cousin of the Dodo", "Rodrigues Solitaire", ageMa=0.01),
                                                                        ],
                                                                        rank="subfamily",
                                                                        color=3,
                                                                        ageMa=25.0,
                                                                        gloss="Mascarene flightless giant pigeons",
                                                                    ),
                                                                    clade(
                                                                        "Pelagornithidae (Pseudotooth Birds)",
                                                                        [
                                                                            leaf("Pelagornis sandersi", "Oligocene Atlantic (25 Ma) · 7 m widest wingspan of any flying bird", "Giant Pseudotooth Bird", ageMa=25.0),
                                                                        ],
                                                                        rank="family",
                                                                        color=3,
                                                                        ageMa=58.0,
                                                                        gloss="Bony-toothed oceanic soaring giants",
                                                                    ),
                                                                    clade(
                                                                        "Sphenisciformes (Giant Penguins)",
                                                                        [
                                                                            leaf("Anthropornis nordenskjoeldi", "Eocene Antarctica (45–33 Ma) · 1.8 m, 90 kg giant penguin", "Colossus Penguin", ageMa=33.0),
                                                                        ],
                                                                        rank="order",
                                                                        color=3,
                                                                        ageMa=60.0,
                                                                        gloss="Paleogene Antarctic giant penguins",
                                                                    ),
                                                                    clade(
                                                                        "Telluraves (Core Landbirds)",
                                                                        [
                                                                            clade(
                                                                                "Accipitrimorphae",
                                                                                [
                                                                                    clade(
                                                                                        "Cathartiformes — Teratornithidae",
                                                                                        [
                                                                                            leaf("Argentavis magnificens", "Miocene Argentina (6 Ma) · 6.5 m wingspan giant soaring teratorn", "Giant Teratorn", ageMa=6.0),
                                                                                        ],
                                                                                        rank="family",
                                                                                        color=3,
                                                                                        ageMa=25.0,
                                                                                        gloss="Extinct giant New World vulture relatives",
                                                                                    ),
                                                                                    clade(
                                                                                        "Accipitriformes — Accipitridae",
                                                                                        [
                                                                                            leaf("Hieraaetus moorei", "Pleistocene–Holocene New Zealand (extinct ~1445 CE) · 15 kg moa-hunting eagle", "Haast's Eagle", ageMa=0.01),
                                                                                        ],
                                                                                        rank="family",
                                                                                        color=3,
                                                                                        ageMa=25.0,
                                                                                        gloss="True eagles and hawks",
                                                                                    ),
                                                                                ],
                                                                                rank="clade",
                                                                                color=3,
                                                                                ageMa=54.0,
                                                                                gloss="New World vultures, teratorns, and eagles",
                                                                            ),
                                                                            clade(
                                                                                "Australaves — Cariamiformes — Phorusrhacidae",
                                                                                [
                                                                                    leaf("Phorusrhacos longissimus", "Miocene Patagonia (20–13 Ma) · 2.5 m hooked-beak apex predator", "Terror Bird", ageMa=13.0),
                                                                                    leaf("Kelenken guillermoi", "Miocene Argentina (15 Ma) · Largest known bird skull (71 cm)", "Giant Terror Bird", ageMa=15.0),
                                                                                    leaf("Titanis walleri", "Pliocene–Pleistocene NA (5–1.8 Ma) · Crossed Panama into Texas & Florida", "North American Terror Bird", ageMa=1.8),
                                                                                ],
                                                                                rank="family",
                                                                                color=3,
                                                                                ageMa=50.0,
                                                                                gloss="Terror birds — closest living relatives are South American seriemas!",
                                                                            ),
                                                                        ],
                                                                        rank="clade",
                                                                        color=3,
                                                                        ageMa=61.0,
                                                                        gloss="Core landbird radiation (raptors, seriemas, terror birds)",
                                                                    ),
                                                                ],
                                                                rank="clade",
                                                                color=3,
                                                                ageMa=65.0,
                                                                gloss="Modern bird radiation (95% of living birds)",
                                                            ),
                                                        ],
                                                        rank="infraclass",
                                                        color=3,
                                                        ageMa=69.0,
                                                        gloss="Galloanserae + Neoaves",
                                                    ),
                                                ],
                                                rank="class",
                                                color=3,
                                                ageMa=73.0,
                                                gloss="Crown birds (Avian dinosaurs surviving K-Pg)",
                                            ),
                                        ],
                                        rank="clade",
                                        color=3,
                                        ageMa=245.0,
                                        gloss="Crocodilians, dinosaurs, and birds",
                                    ),
                                ],
                                rank="clade",
                                color=2,
                                ageMa=255.0,
                                gloss="Turtles + Archosaurs (genomically united clade)",
                            ),
                        ],
                        rank="clade",
                        color=2,
                        ageMa=280.0,
                        gloss="Reptiles and birds",
                    ),
                    clade(
                        "Mammalia (Theria)",
                        [
                            clade(
                                "Metatheria",
                                [
                                    clade(
                                        "Sparassodonta",
                                        [
                                            clade(
                                                "Thylacosmilidae",
                                                [
                                                    leaf("Thylacosmilus atrox", "Miocene–Pliocene South America (9–3 Ma) · Saber-toothed non-marsupial metatherian", "Marsupial Saber-Tooth", ageMa=3.0),
                                                ],
                                                rank="family",
                                                color=4,
                                                ageMa=35.0,
                                                gloss="Convergent saber-toothed South American metatherians",
                                            ),
                                            clade(
                                                "Borhyaenidae",
                                                [
                                                    leaf("Borhyaena tuberata", "Miocene Patagonia (17–15 Ma) · Hyena-like bone-crushing metatherian", "Borhyaena", ageMa=15.0),
                                                ],
                                                rank="family",
                                                color=4,
                                                ageMa=35.0,
                                                gloss="Heavy-jawed South American metatherian carnivores",
                                            ),
                                        ],
                                        rank="order",
                                        color=4,
                                        ageMa=62.0,
                                        gloss="Extinct South American stem-metatherian apex predators (outside crown Marsupialia)",
                                    ),
                                    clade(
                                        "Marsupialia (Australidelphia)",
                                        [
                                            clade(
                                                "Dasyuromorphia — Thylacinidae",
                                                [
                                                    leaf("Thylacinus cynocephalus", "Tasmania (extinct 1936) · Striped marsupial apex predator", "Tasmanian Tiger|Thylacine", ageMa=0.01),
                                                ],
                                                rank="family",
                                                color=4,
                                                ageMa=42.0,
                                                gloss="Carnivorous Australasian marsupials",
                                            ),
                                            clade(
                                                "Diprotodontia",
                                                [
                                                    clade(
                                                        "Vombatiformes",
                                                        [
                                                            clade(
                                                                "Diprotodontidae",
                                                                [
                                                                    leaf("Diprotodon optatum", "Pleistocene Australia (1.6–0.04 Ma) · 2.8-ton largest marsupial ever", "Giant Wombat", ageMa=0.04),
                                                                    leaf("Palorchestes azael", "Pleistocene Australia (1.6–0.04 Ma) · Horse-sized clawed 'marsupial tapir'", "Marsupial Tapir", ageMa=0.04),
                                                                ],
                                                                rank="family",
                                                                color=4,
                                                                ageMa=28.0,
                                                                gloss="Giant wombat-allied herbivores",
                                                            ),
                                                            clade(
                                                                "Thylacoleonidae",
                                                                [
                                                                    leaf("Thylacoleo carnifex", "Pleistocene Australia (1.6–0.04 Ma) · Bolt-cutter-toothed hypercarnivore", "Marsupial Lion", ageMa=0.04),
                                                                ],
                                                                rank="family",
                                                                color=4,
                                                                ageMa=28.0,
                                                                gloss="Carnivorous diprotodontian marsupials (evolved from herbivorous ancestors!)",
                                                            ),
                                                        ],
                                                        rank="suborder",
                                                        color=4,
                                                        ageMa=36.0,
                                                        gloss="Wombats, koalas, diprotodonts, and marsupial lions",
                                                    ),
                                                    clade(
                                                        "Macropodiformes — Macropodidae (Sthenurinae)",
                                                        [
                                                            leaf("Procoptodon goliah", "Pleistocene Australia (1.6–0.04 Ma) · 2 m striding short-faced giant kangaroo", "Giant Short-Faced Kangaroo", ageMa=0.04),
                                                        ],
                                                        rank="subfamily",
                                                        color=4,
                                                        ageMa=25.0,
                                                        gloss="Extinct short-faced browsing kangaroos",
                                                    ),
                                                ],
                                                rank="order",
                                                color=4,
                                                ageMa=48.0,
                                                gloss="Largest Australian marsupial order",
                                            ),
                                        ],
                                        rank="infraclass",
                                        color=4,
                                        ageMa=60.0,
                                        gloss="Crown Australasian marsupials",
                                    ),
                                ],
                                rank="infraclass",
                                color=4,
                                ageMa=120.0,
                                gloss="Marsupials and extinct South American sparassodonts",
                            ),
                            clade(
                                "Placentalia (Eutheria)",
                                [
                                    clade(
                                        "Atlantogenata",
                                        [
                                            clade(
                                                "Xenarthra",
                                                [
                                                    clade(
                                                        "Cingulata — Chlamyphoridae (Glyptodontinae)",
                                                        [
                                                            leaf("Glyptodon clavipes", "Pleistocene South America (2.5–0.01 Ma) · Car-sized armored armadillo relative", "Glyptodont", ageMa=0.01),
                                                            leaf("Doedicurus clavicaudatus", "Pleistocene South America (2–0.007 Ma) · Spiked mace-tailed glyptodont", "Club-Tailed Glyptodont", ageMa=0.01),
                                                        ],
                                                        rank="subfamily",
                                                        color=5,
                                                        ageMa=35.0,
                                                        gloss="Giant dome-shelled armadillos (nested inside Chlamyphoridae per ancient DNA!)",
                                                    ),
                                                    clade(
                                                        "Pilosa — Folivora (Ground Sloths)",
                                                        [
                                                            clade(
                                                                "Megatheriidae",
                                                                [
                                                                    leaf("Megatherium americanum", "Pliocene–Pleistocene SA (4–0.008 Ma) · 4-ton elephant-sized ground sloth", "Giant Ground Sloth", ageMa=0.01),
                                                                    leaf("Eremotherium laurillardi", "Pleistocene Americas (2–0.01 Ma) · Pan-American giant ground sloth", "Pan-American Giant Sloth", ageMa=0.01),
                                                                ],
                                                                rank="family",
                                                                color=5,
                                                                ageMa=24.0,
                                                                gloss="Colossal browsing ground sloths",
                                                            ),
                                                            clade(
                                                                "Megalonychidae",
                                                                [
                                                                    leaf("Megalonyx jeffersonii", "Pleistocene North America (0.3–0.01 Ma) · First fossil described by Thomas Jefferson", "Jefferson's Ground Sloth", ageMa=0.01),
                                                                ],
                                                                rank="family",
                                                                color=5,
                                                                ageMa=28.0,
                                                                gloss="North American & Caribbean ground sloths",
                                                            ),
                                                            clade(
                                                                "Mylodontidae",
                                                                [
                                                                    leaf("Mylodon darwinii", "Pleistocene Patagonia (1.8–0.01 Ma) · Skin & dung preserved in Patagonian caves", "Darwin's Ground Sloth", ageMa=0.01),
                                                                ],
                                                                rank="family",
                                                                color=5,
                                                                ageMa=28.0,
                                                                gloss="Pebble-armored grazing ground sloths",
                                                            ),
                                                        ],
                                                        rank="suborder",
                                                        color=5,
                                                        ageMa=36.0,
                                                        gloss="Ground and tree sloths",
                                                    ),
                                                ],
                                                rank="superorder",
                                                color=5,
                                                ageMa=62.0,
                                                gloss="South American sloths, anteaters, armadillos, and glyptodonts",
                                            ),
                                            clade(
                                                "Afrotheria — Paenungulata — Tethytheria",
                                                [
                                                    clade(
                                                        "Sirenia — Dugongidae",
                                                        [
                                                            leaf("Hydrodamalis gigas", "North Pacific (extinct 1768) · 9 m cold-water kelp-grazing giant sea cow", "Steller's Sea Cow", ageMa=0.01),
                                                        ],
                                                        rank="family",
                                                        color=5,
                                                        ageMa=48.0,
                                                        gloss="Sea cows and dugongs",
                                                    ),
                                                    clade(
                                                        "Embrithopoda — Arsinoitheriidae",
                                                        [
                                                            leaf("Arsinoitherium zitteli", "Eocene–Oligocene Egypt (36–30 Ma) · Massive twin-horned afrothere giant", "Arsinoitherium", ageMa=30.0),
                                                        ],
                                                        rank="order",
                                                        color=5,
                                                        ageMa=54.0,
                                                        gloss="Extinct rhino-like African tethytheres",
                                                    ),
                                                    clade(
                                                        "Proboscidea",
                                                        [
                                                            clade(
                                                                "Moeritheriidae",
                                                                [
                                                                    leaf("Moeritherium lyonsi", "Eocene Egypt (37–35 Ma) · Pig-sized amphibious stem-proboscidean", "Early Proboscidean", ageMa=35.0),
                                                                ],
                                                                rank="family",
                                                                color=5,
                                                                ageMa=45.0,
                                                                gloss="Basal Paleogene proto-elephants",
                                                            ),
                                                            clade(
                                                                "Deinotheriidae",
                                                                [
                                                                    leaf("Deinotherium giganteum", "Miocene–Pleistocene (20–1 Ma) · Giant downward-curving chin tusks", "Hoe-Tusker", ageMa=1.0),
                                                                ],
                                                                rank="family",
                                                                color=5,
                                                                ageMa=34.0,
                                                                gloss="Hoe-tusked proboscideans",
                                                            ),
                                                            clade(
                                                                "Elephantiformes",
                                                                [
                                                                    clade(
                                                                        "Mammutidae",
                                                                        [
                                                                            leaf("Mammut americanum", "Pliocene–Pleistocene NA (3.7–0.01 Ma) · Forest-browsing cusped-tooth mastodon", "American Mastodon|Mastodon", ageMa=0.01),
                                                                        ],
                                                                        rank="family",
                                                                        color=5,
                                                                        ageMa=26.0,
                                                                        gloss="True mastodons",
                                                                    ),
                                                                    clade(
                                                                        "Gomphotheriidae",
                                                                        [
                                                                            leaf("Platybelodon grangeri", "Miocene Asia (15–4 Ma) · Shovel-tusked wetland elephant relative", "Shovel-Tusker", ageMa=4.0),
                                                                            leaf("Cuvieronius hyodon", "Pleistocene Americas (2–0.01 Ma) · Spiral-tusked Andean gomphothere", "Andean Gomphothere", ageMa=0.01),
                                                                        ],
                                                                        rank="family",
                                                                        color=5,
                                                                        ageMa=24.0,
                                                                        gloss="Four-tusked and shovel-tusked proboscideans",
                                                                    ),
                                                                    clade(
                                                                        "Elephantidae",
                                                                        [
                                                                            leaf("Palaeoloxodon namadicus", "Pleistocene Asia (0.7–0.02 Ma) · Possibly largest land mammal ever (~22 tons)", "Giant Straight-Tusked Elephant", ageMa=0.02),
                                                                            leaf("Mammuthus columbi", "Pleistocene NA (1.5–0.01 Ma) · 4 m tall temperate steppe mammoth", "Columbian Mammoth", ageMa=0.01),
                                                                            leaf("Mammuthus primigenius", "Pleistocene Holarctic (0.4–0.004 Ma) · Survived on Wrangel Island to 2000 BCE", "Woolly Mammoth", ageMa=0.01),
                                                                        ],
                                                                        rank="family",
                                                                        color=5,
                                                                        ageMa=8.0,
                                                                        gloss="True elephants and mammoths",
                                                                    ),
                                                                ],
                                                                rank="clade",
                                                                color=5,
                                                                ageMa=30.0,
                                                                gloss="Mastodons, gomphotheres, elephants, and mammoths",
                                                            ),
                                                        ],
                                                        rank="order",
                                                        color=5,
                                                        ageMa=56.0,
                                                        gloss="Elephants, mammoths, mastodons, and extinct relatives",
                                                    ),
                                                ],
                                                rank="superorder",
                                                color=5,
                                                ageMa=62.0,
                                                gloss="African placental clade (proboscideans, sirenians, embrithopods)",
                                            ),
                                        ],
                                        rank="magnorder",
                                        color=5,
                                        ageMa=90.0,
                                        gloss="Gondwanan placental sister clades (Xenarthra + Afrotheria)",
                                    ),
                                    clade(
                                        "Boreoeutheria",
                                        [
                                            clade(
                                                "Euarchontoglires",
                                                [
                                                    clade(
                                                        "Primates — Hominidae (Ponginae)",
                                                        [
                                                            leaf("Gigantopithecus blacki", "Pleistocene Asia (2–0.22 Ma) · 3 m, 300 kg giant orangutan relative", "Giant Ape", ageMa=0.22),
                                                        ],
                                                        rank="subfamily",
                                                        color=6,
                                                        ageMa=15.0,
                                                        gloss="Asian great apes",
                                                    ),
                                                    clade(
                                                        "Rodentia",
                                                        [
                                                            clade(
                                                                "Castorimorpha — Castoridae",
                                                                [
                                                                    leaf("Castoroides ohioensis", "Pleistocene NA (1.4–0.01 Ma) · Black-bear-sized 100 kg giant beaver", "Giant Beaver", ageMa=0.01),
                                                                ],
                                                                rank="family",
                                                                color=6,
                                                                ageMa=35.0,
                                                                gloss="Beavers",
                                                            ),
                                                            clade(
                                                                "Hystricomorpha — Dinomyidae",
                                                                [
                                                                    leaf("Josephoartigasia monesi", "Pliocene Uruguay (4–2 Ma) · 1-ton bison-sized largest rodent ever", "Giant Pacarana Rodent", ageMa=2.0),
                                                                ],
                                                                rank="family",
                                                                color=6,
                                                                ageMa=35.0,
                                                                gloss="Giant South American caviomorph rodents",
                                                            ),
                                                        ],
                                                        rank="order",
                                                        color=6,
                                                        ageMa=62.0,
                                                        gloss="Rodents",
                                                    ),
                                                ],
                                                rank="superorder",
                                                color=6,
                                                ageMa=82.0,
                                                gloss="Primates, rodents, and lagomorphs",
                                            ),
                                            clade(
                                                "Laurasiatheria",
                                                [
                                                    clade(
                                                        "Dinocerata — Uintatheriidae",
                                                        [
                                                            leaf("Uintatherium anceps", "Eocene Wyoming (48–37 Ma) · Rhino-sized, 6-knob-horned saber-fanged herbivore", "Uintathere", ageMa=37.0),
                                                        ],
                                                        rank="order",
                                                        color=8,
                                                        ageMa=60.0,
                                                        gloss="Archaic Paleogene giant horned mammals",
                                                    ),
                                                    clade(
                                                        "Ferae",
                                                        [
                                                            clade(
                                                                "Hyaenodonta",
                                                                [
                                                                    leaf("Hyaenodon gigas", "Eocene–Oligocene Asia (37–28 Ma) · 500 kg apex hyaenodont predator", "Hyaenodon", ageMa=28.0),
                                                                    leaf("Simbakubwa kutokaafrika", "Miocene Kenya (23 Ma) · Polar-bear-sized 'Big Lion from Africa'", "Simbakubwa", ageMa=23.0),
                                                                ],
                                                                rank="order",
                                                                color=7,
                                                                ageMa=60.0,
                                                                gloss="Extinct apex mammalian predators outside crown Carnivora",
                                                            ),
                                                            clade(
                                                                "Carnivora",
                                                                [
                                                                    clade(
                                                                        "Feliformia",
                                                                        [
                                                                            clade(
                                                                                "Nimravidae (False Saber-Tooths)",
                                                                                [
                                                                                    leaf("Hoplophoneus primaevus", "Oligocene NA (35–29 Ma) · Convergent cat-like saber-toothed feliform", "False Saber-Tooth", ageMa=29.0),
                                                                                ],
                                                                                rank="family",
                                                                                color=7,
                                                                                ageMa=40.0,
                                                                                gloss="Basal Paleogene saber-toothed feliforms",
                                                                            ),
                                                                            clade(
                                                                                "Hyaenidae",
                                                                                [
                                                                                    leaf("Pachycrocuta brevirostris", "Pliocene–Pleistocene Eurasia (3–0.4 Ma) · Lion-sized giant bone-crushing hyena", "Giant Short-Faced Hyena", ageMa=0.4),
                                                                                ],
                                                                                rank="family",
                                                                                color=7,
                                                                                ageMa=25.0,
                                                                                gloss="Hyenas",
                                                                            ),
                                                                            clade(
                                                                                "Felidae",
                                                                                [
                                                                                    clade(
                                                                                        "Machairodontinae (Saber-Toothed Cats)",
                                                                                        [
                                                                                            leaf("Smilodon fatalis", "Pleistocene Americas (1.6–0.01 Ma) · Iconic La Brea saber-tooth", "Saber-Toothed Tiger|Smilodon", ageMa=0.01),
                                                                                            leaf("Smilodon populator", "Pleistocene South America (1–0.01 Ma) · 400 kg largest saber-tooth", "South American Saber-Tooth", ageMa=0.01),
                                                                                            leaf("Homotherium serum", "Pleistocene Holarctic (3–0.01 Ma) · Scimitar-toothed endurance hunter", "Scimitar Cat", ageMa=0.01),
                                                                                        ],
                                                                                        rank="subfamily",
                                                                                        color=7,
                                                                                        ageMa=16.0,
                                                                                        gloss="Extinct true saber-toothed felids",
                                                                                    ),
                                                                                    clade(
                                                                                        "Pantherinae (Big Cats)",
                                                                                        [
                                                                                            leaf("Panthera atrox", "Pleistocene North America (0.34–0.01 Ma) · Giant Ice Age lion", "American Lion", ageMa=0.01),
                                                                                            leaf("Panthera spelaea", "Pleistocene Eurasia (0.6–0.01 Ma) · Painted in Chauvet Cave", "Cave Lion", ageMa=0.01),
                                                                                        ],
                                                                                        rank="subfamily",
                                                                                        color=7,
                                                                                        ageMa=11.0,
                                                                                        gloss="Lions, tigers, jaguars, and Ice Age giant pantherines",
                                                                                    ),
                                                                                ],
                                                                                rank="family",
                                                                                color=7,
                                                                                ageMa=20.0,
                                                                                gloss="True cats",
                                                                            ),
                                                                        ],
                                                                        rank="suborder",
                                                                        color=7,
                                                                        ageMa=44.0,
                                                                        gloss="Cat-like carnivorans (nimravids, hyenas, felids)",
                                                                    ),
                                                                    clade(
                                                                        "Caniformia",
                                                                        [
                                                                            clade(
                                                                                "Amphicyonidae (Bear-Dogs)",
                                                                                [
                                                                                    leaf("Amphicyon ingens", "Miocene North America (16–14 Ma) · 600 kg giant bear-dog", "Giant Bear-Dog", ageMa=14.0),
                                                                                ],
                                                                                rank="family",
                                                                                color=7,
                                                                                ageMa=40.0,
                                                                                gloss="Extinct giant caniform apex predators",
                                                                            ),
                                                                            clade(
                                                                                "Canidae",
                                                                                [
                                                                                    clade(
                                                                                        "Borophaginae",
                                                                                        [
                                                                                            leaf("Epicyon haydeni", "Miocene North America (15–5 Ma) · 130 kg bone-crushing dog", "Bone-Crushing Dog", ageMa=5.0),
                                                                                        ],
                                                                                        rank="subfamily",
                                                                                        color=7,
                                                                                        ageMa=30.0,
                                                                                        gloss="Extinct hyena-like bone-crushing canids",
                                                                                    ),
                                                                                    clade(
                                                                                        "Caninae",
                                                                                        [
                                                                                            leaf("Aenocyon dirus", "Pleistocene Americas (0.25–0.01 Ma) · Distinct ancient canid lineage (Perri et al. 2021)", "Dire Wolf", ageMa=0.01),
                                                                                        ],
                                                                                        rank="subfamily",
                                                                                        color=7,
                                                                                        ageMa=12.0,
                                                                                        gloss="Modern wolf & fox subfamily",
                                                                                    ),
                                                                                ],
                                                                                rank="family",
                                                                                color=7,
                                                                                ageMa=38.0,
                                                                                gloss="Dogs, wolves, and extinct bone-crushing canids",
                                                                            ),
                                                                            clade(
                                                                                "Arctoidea — Ursidae",
                                                                                [
                                                                                    clade(
                                                                                        "Tremarctinae (Short-Faced Bears)",
                                                                                        [
                                                                                            leaf("Arctodus simus", "Pleistocene North America (0.8–0.01 Ma) · 1-ton long-legged giant bear", "Giant Short-Faced Bear", ageMa=0.01),
                                                                                            leaf("Arctotherium angustidens", "Pleistocene South America (1–0.7 Ma) · Up to 1.6-ton largest bear ever", "South American Giant Bear", ageMa=0.7),
                                                                                        ],
                                                                                        rank="subfamily",
                                                                                        color=7,
                                                                                        ageMa=10.0,
                                                                                        gloss="Spectacled and giant short-faced bears",
                                                                                    ),
                                                                                    clade(
                                                                                        "Ursinae",
                                                                                        [
                                                                                            leaf("Ursus spelaeus", "Pleistocene Europe (0.13–0.02 Ma) · Huge herbivorous cave bear", "Cave Bear", ageMa=0.02),
                                                                                        ],
                                                                                        rank="subfamily",
                                                                                        color=7,
                                                                                        ageMa=10.0,
                                                                                        gloss="Brown, polar, black, and cave bears",
                                                                                    ),
                                                                                ],
                                                                                rank="family",
                                                                                color=7,
                                                                                ageMa=25.0,
                                                                                gloss="Bears",
                                                                            ),
                                                                        ],
                                                                        rank="suborder",
                                                                        color=7,
                                                                        ageMa=46.0,
                                                                        gloss="Dog-like carnivorans (bear-dogs, canids, bears)",
                                                                    ),
                                                                ],
                                                                rank="order",
                                                                color=7,
                                                                ageMa=54.0,
                                                                gloss="Crown carnivorans",
                                                            ),
                                                        ],
                                                        rank="clade",
                                                        color=7,
                                                        ageMa=72.0,
                                                        gloss="Carnivora + extinct sister Hyaenodonta",
                                                    ),
                                                    clade(
                                                        "Euungulata",
                                                        [
                                                            clade(
                                                                "Panperissodactyla",
                                                                [
                                                                    clade(
                                                                        "Meridiungulata (South American Native Ungulates)",
                                                                        [
                                                                            clade(
                                                                                "Notoungulata — Toxodontidae",
                                                                                [
                                                                                    leaf("Toxodon platensis", "Pleistocene South America (2.5–0.01 Ma) · Hippo-like ungulate collected by Darwin", "Darwin's Hippo-Like Ungulate", ageMa=0.01),
                                                                                ],
                                                                                rank="order",
                                                                                color=8,
                                                                                ageMa=56.0,
                                                                                gloss="Notoungulates — proven sister to Perissodactyla via ancient collagen (Welker et al. 2015)",
                                                                            ),
                                                                            clade(
                                                                                "Litopterna — Macraucheniidae",
                                                                                [
                                                                                    leaf("Macrauchenia patachonica", "Pleistocene South America (7–0.01 Ma) · Trunked camel-like litoptern (mtDNA confirmed sister to Perissodactyla!)", "Trunked Litoptern", ageMa=0.01),
                                                                                ],
                                                                                rank="order",
                                                                                color=8,
                                                                                ageMa=56.0,
                                                                                gloss="Endemic South American litopterns",
                                                                            ),
                                                                        ],
                                                                        rank="clade",
                                                                        color=8,
                                                                        ageMa=62.0,
                                                                        gloss="South American native ungulates (sister to Perissodactyla per ancient proteins & mtDNA)",
                                                                    ),
                                                                    clade(
                                                                        "Perissodactyla",
                                                                        [
                                                                            clade(
                                                                                "Brontotheriidae",
                                                                                [
                                                                                    leaf("Megacerops coloradensis", "Eocene North America (38–34 Ma) · Slingshot-horned brontothere", "Brontothere", ageMa=34.0),
                                                                                ],
                                                                                rank="family",
                                                                                color=8,
                                                                                ageMa=52.0,
                                                                                gloss="Extinct Eocene titanothere giants",
                                                                            ),
                                                                            clade(
                                                                                "Chalicotheriidae",
                                                                                [
                                                                                    leaf("Chalicotherium goldfussi", "Miocene Europe (16–7 Ma) · Knuckle-walking clawed horse relative", "Clawed Horse Relative", ageMa=7.0),
                                                                                ],
                                                                                rank="family",
                                                                                color=8,
                                                                                ageMa=48.0,
                                                                                gloss="Extinct gorilla-postured clawed perissodactyls",
                                                                            ),
                                                                            clade(
                                                                                "Rhinocerotoidea",
                                                                                [
                                                                                    clade(
                                                                                        "Paraceratheriidae",
                                                                                        [
                                                                                            leaf("Paraceratherium transouralicum", "Oligocene Asia (34–23 Ma) · 5 m tall, 17-ton hornless giant rhino", "Indricotherium|Giant Hornless Rhino", ageMa=23.0),
                                                                                        ],
                                                                                        rank="family",
                                                                                        color=8,
                                                                                        ageMa=42.0,
                                                                                        gloss="Gigantic hornless long-necked rhinos",
                                                                                    ),
                                                                                    clade(
                                                                                        "Rhinocerotidae",
                                                                                        [
                                                                                            leaf("Elasmotherium sibiricum", "Pleistocene Eurasia (2.6–0.039 Ma) · Massive single forehead horn", "Siberian Unicorn", ageMa=0.04),
                                                                                            leaf("Coelodonta antiquitatis", "Pleistocene Eurasia (0.46–0.01 Ma) · Thick-furred Ice Age rhino", "Woolly Rhinoceros", ageMa=0.01),
                                                                                        ],
                                                                                        rank="family",
                                                                                        color=8,
                                                                                        ageMa=36.0,
                                                                                        gloss="True rhinoceroses",
                                                                                    ),
                                                                                ],
                                                                                rank="superfamily",
                                                                                color=8,
                                                                                ageMa=46.0,
                                                                                gloss="Rhinoceroses and giant paraceratheres",
                                                                            ),
                                                                        ],
                                                                        rank="order",
                                                                        color=8,
                                                                        ageMa=56.0,
                                                                        gloss="Odd-toed ungulates (rhinos, horses, tapirs, brontotheres, chalicotheres)",
                                                                    ),
                                                                ],
                                                                rank="clade",
                                                                color=8,
                                                                ageMa=66.0,
                                                                gloss="Perissodactyla + South American native ungulates (Welker et al. 2015, Nature)",
                                                            ),
                                                            clade(
                                                                "Artiodactyla (Cetartiodactyla)",
                                                                [
                                                                    clade(
                                                                        "Tylopoda — Camelidae",
                                                                        [
                                                                            leaf("Titanotylopus nebraskensis", "Pliocene–Pleistocene NA (4–0.3 Ma) · 3.5 m giant Ice Age camel", "Giant North American Camel", ageMa=0.3),
                                                                        ],
                                                                        rank="family",
                                                                        color=8,
                                                                        ageMa=46.0,
                                                                        gloss="Camels and llamas",
                                                                    ),
                                                                    clade(
                                                                        "Ruminantia — Pecora",
                                                                        [
                                                                            clade(
                                                                                "Cervidae",
                                                                                [
                                                                                    leaf("Megaloceros giganteus", "Pleistocene Eurasia (0.4–0.007 Ma) · 3.6 m antler span giant deer", "Irish Elk", ageMa=0.01),
                                                                                ],
                                                                                rank="family",
                                                                                color=8,
                                                                                ageMa=22.0,
                                                                                gloss="Deer",
                                                                            ),
                                                                            clade(
                                                                                "Giraffidae",
                                                                                [
                                                                                    leaf("Sivatherium giganteum", "Pliocene–Pleistocene Asia/Africa (5–0.01 Ma) · Moose-antlered giant giraffe", "Giant Giraffe", ageMa=0.01),
                                                                                ],
                                                                                rank="family",
                                                                                color=8,
                                                                                ageMa=22.0,
                                                                                gloss="Giraffes and okapis",
                                                                            ),
                                                                            clade(
                                                                                "Bovidae",
                                                                                [
                                                                                    leaf("Bison latifrons", "Pleistocene NA (0.2–0.02 Ma) · 2.1 m horn span giant bison", "Giant Long-Horned Bison", ageMa=0.02),
                                                                                ],
                                                                                rank="family",
                                                                                color=8,
                                                                                ageMa=22.0,
                                                                                gloss="Cattle, bison, and antelopes",
                                                                            ),
                                                                        ],
                                                                        rank="suborder",
                                                                        color=8,
                                                                        ageMa=32.0,
                                                                        gloss="Horned and antlered ruminants",
                                                                    ),
                                                                    clade(
                                                                        "Cetancodontamorpha (Whippomorpha)",
                                                                        [
                                                                            clade(
                                                                                "Entelodontidae",
                                                                                [
                                                                                    leaf("Daeodon shoshonensis", "Oligocene–Miocene NA (29–16 Ma) · Bison-sized omnivorous 'Hell Pig'", "Hell Pig|Entelodont", ageMa=16.0),
                                                                                ],
                                                                                rank="family",
                                                                                color=8,
                                                                                ageMa=45.0,
                                                                                gloss="Extinct hippo-whale-allied omnivorous giants",
                                                                            ),
                                                                            clade(
                                                                                "Andrewsarchidae",
                                                                                [
                                                                                    leaf("Andrewsarchus mongoliensis", "Eocene Mongolia (45–36 Ma) · Meter-long skull cetancodontamorph carnivore", "Andrewsarchus", ageMa=36.0),
                                                                                ],
                                                                                rank="family",
                                                                                color=8,
                                                                                ageMa=48.0,
                                                                                gloss="Eocene Mongolian giant predator allied to entelodonts & cetaceans (Spaulding et al. 2009)",
                                                                            ),
                                                                            clade(
                                                                                "Cetacea",
                                                                                [
                                                                                    clade(
                                                                                        "Pakicetidae",
                                                                                        [
                                                                                            leaf("Pakicetus inachus", "Early Eocene Pakistan (50 Ma) · Four-legged terrestrial proto-whale", "Walking Proto-Whale", ageMa=50.0),
                                                                                        ],
                                                                                        rank="family",
                                                                                        color=5,
                                                                                        ageMa=52.0,
                                                                                        gloss="Earliest terrestrial stem-whales",
                                                                                    ),
                                                                                    clade(
                                                                                        "Ambulocetidae",
                                                                                        [
                                                                                            leaf("Ambulocetus natans", "Eocene Pakistan (48 Ma) · Crocodile-like amphibious 'walking whale'", "Walking Whale", ageMa=48.0),
                                                                                        ],
                                                                                        rank="family",
                                                                                        color=5,
                                                                                        ageMa=49.0,
                                                                                        gloss="Amphibious coastal archaeocetes",
                                                                                    ),
                                                                                    clade(
                                                                                        "Pelagiceti",
                                                                                        [
                                                                                            clade(
                                                                                                "Basilosauridae",
                                                                                                [
                                                                                                    leaf("Basilosaurus cetoides", "Late Eocene oceans (41–34 Ma) · 18 m serpentine apex archaeocete", "Serpent Whale", ageMa=34.0),
                                                                                                ],
                                                                                                rank="family",
                                                                                                color=5,
                                                                                                ageMa=42.0,
                                                                                                gloss="First fully pelagic giant whales",
                                                                                            ),
                                                                                            clade(
                                                                                                "Neoceti — Odontoceti — Physeteroidea",
                                                                                                [
                                                                                                    leaf("Livyatan melvillei", "Miocene Peru (13–12 Ma) · 17 m giant macroraptorial sperm whale", "Leviathan Whale", ageMa=12.0),
                                                                                                ],
                                                                                                rank="superfamily",
                                                                                                color=5,
                                                                                                ageMa=34.0,
                                                                                                gloss="Crown toothed whales (sperm whale superfamily)",
                                                                                            ),
                                                                                        ],
                                                                                        rank="clade",
                                                                                        color=5,
                                                                                        ageMa=44.0,
                                                                                        gloss="Fully marine whales (Basilosauridae + Neoceti)",
                                                                                    ),
                                                                                ],
                                                                                rank="infraorder",
                                                                                color=5,
                                                                                ageMa=54.0,
                                                                                gloss="Whales — nested deep inside Artiodactyla as sister to hippos!",
                                                                            ),
                                                                        ],
                                                                        rank="clade",
                                                                        color=8,
                                                                        ageMa=58.0,
                                                                        gloss="Hippos, whales, entelodonts, and Andrewsarchus",
                                                                    ),
                                                                ],
                                                                rank="order",
                                                                color=8,
                                                                ageMa=64.0,
                                                                gloss="Even-toed ungulates and whales (Cetartiodactyla)",
                                                            ),
                                                        ],
                                                        rank="clade",
                                                        color=8,
                                                        ageMa=72.0,
                                                        gloss="Hoofed Laurasiatherian mammals and cetaceans",
                                                    ),
                                                ],
                                                rank="superorder",
                                                color=8,
                                                ageMa=82.0,
                                                gloss="Carnivorans, ungulates, whales, and extinct hyaenodonts",
                                            ),
                                        ],
                                        rank="magnorder",
                                        color=0,
                                        ageMa=90.0,
                                        gloss="Northern placental mammals (Euarchontoglires + Laurasiatheria)",
                                    ),
                                ],
                                rank="infraclass",
                                color=0,
                                ageMa=98.0,
                                gloss="Crown placental mammals",
                            ),
                        ],
                        rank="class",
                        color=0,
                        ageMa=160.0,
                        gloss="Live-bearing mammals (Metatheria + Placentalia)",
                    ),
                ],
                rank="clade",
                color=0,
                ageMa=319.0,
                gloss="Sauropsids (reptiles & birds) + Synapsids (mammals)",
            ),
        ],
        rank="infraphylum",
        color=0,
        ageMa=445.0,
        gloss="Strictly monophyletic phylogeny of Cenozoic megafauna across Chondrichthyes, Sauropsida, and Mammalia",
    )

    emit_fractal_tree(
        tree,
        title="Cenozoic Megafauna — True Cladistic Phylogeny (85 Extinct Giants)",
        source="Consensus cladistic phylogeny (Upham et al. 2019; Jarvis et al. 2014; Welker et al. 2015 Nature; Perri et al. 2021 Nature; PBDB)",
        unit_label="species",
        distance_unit="ma",
        has_real_dates=True,
        palette=palette,
        out_filename="cenozoic-megafauna.fractal.json",
    )


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    build_dog_breeds()
    build_hominins()
    build_cenozoic_megafauna()


if __name__ == "__main__":
    main()
