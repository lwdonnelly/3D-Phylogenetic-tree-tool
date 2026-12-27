#!/usr/bin/env python3
"""
Builds 4 time-calibrated 3D fractal phylogenetic trees directly from
Paleobiology Database (PBDB v1.2) fossil taxon exports:
  1. web/public/data/dinosaurs.fractal.json                (Classic Saurischia / Ornithischia)
  2. web/public/data/dinosaurs-ornithoscelida.fractal.json (Baron et al. 2017 Ornithoscelida)
  3. web/public/data/pterosaurs.fractal.json               (Mesozoic Flying Reptiles)
  4. web/public/data/trilobites.fractal.json               (Cambrian-Permian Marine Arthropods)
"""

import json
import os
from collections import defaultdict

SCRATCH_PBDB = "/home/lwdonnelly/.gemini/antigravity/brain/320b4393-44ad-417f-805b-78f69758ea0c/scratch/pbdb"
OUT_DIR = "web/public/data"

PBDB_RANK_NAMES = {
    25: "clade",
    20: "superclass",
    17: "class",
    16: "subclass",
    15: "infraclass",
    14: "superorder",
    13: "order",
    12: "suborder",
    11: "infraorder",
    10: "superfamily",
    9: "family",
    8: "subfamily",
    7: "tribe",
    6: "subtribe",
    5: "genus",
}

DINO_COMMON_ALIASES = {
    "Tyrannosaurus": "T. rex|Tyrannosaurus rex",
    "Velociraptor": "Raptor|Mongolian raptor",
    "Deinonychus": "Terrible claw raptor",
    "Utahraptor": "Giant raptor",
    "Microraptor": "Four-winged feathered dino",
    "Archaeopteryx": "First bird|Urvogel",
    "Allosaurus": "Jurassic apex predator",
    "Spinosaurus": "Sail-backed fish-eating giant",
    "Baryonyx": "Heavy claw spinosaur",
    "Carnotaurus": "Horned meat-eating bull",
    "Ceratosaurus": "Horned Jurassic theropod",
    "Dilophosaurus": "Double-crested theropod",
    "Coelophysis": "Early Triassic theropod",
    "Compsognathus": "Tiny Jurassic theropod",
    "Therizinosaurus": "Giant clawed herbivorous theropod",
    "Oviraptor": "Egg-brooding feathered theropod",
    "Gallimimus": "Ostrich-mimic dinosaur",
    "Giganotosaurus": "Giant South American predator",
    "Carcharodontosaurus": "Shark-toothed giant theropod",
    "Acrocanthosaurus": "High-spined theropod",
    "Diplodocus": "Whip-tailed long-neck sauropod",
    "Brachiosaurus": "Giraffe-like tall sauropod",
    "Apatosaurus": "Brontosaurus relative|Thunder lizard",
    "Brontosaurus": "Thunder lizard",
    "Argentinosaurus": "Heaviest known titanosaur",
    "Patagotitan": "Patagonian giant titanosaur",
    "Dreadnoughtus": "Massive armored-name titanosaur",
    "Plateosaurus": "Early Triassic prosauropod",
    "Camarasaurus": "Chambered-vertebra sauropod",
    "Amargasaurus": "Double-spined neck sauropod",
    "Triceratops": "Three-horned dinosaur",
    "Styracosaurus": "Spiked-frill ceratopsian",
    "Protoceratops": "Early horned dinosaur",
    "Pachyrhinosaurus": "Thick-nosed ceratopsian",
    "Torosaurus": "Giant-frilled ceratopsian",
    "Stegosaurus": "Plated spiked-tail dinosaur",
    "Kentrosaurus": "African spiky stegosaur",
    "Ankylosaurus": "Armored club-tailed tank",
    "Euoplocephalus": "Armored ankylosaur",
    "Nodosaurus": "Spiked clubless ankylosaur",
    "Parasaurolophus": "Crested trombone duckbill",
    "Edmontosaurus": "Giant duck-billed hadrosaur",
    "Corythosaurus": "Helmet-crested duckbill",
    "Maiasaura": "Good mother duckbill",
    "Iguanodon": "Thumb-spiked ornithopod",
    "Pachycephalosaurus": "Dome-headed dinosaur",
    "Stygimoloch": "Spiky dome-headed dinosaur",
    "Psittacosaurus": "Parrot-beaked early ceratopsian",
    "Heterodontosaurus": "Early tusked ornithischian",
    "Theropoda": "Bipedal carnivorous dinosaurs & stem birds",
    "Sauropodomorpha": "Long-necked sauropods & prosauropods",
    "Ornithischia": "Bird-hipped armored, horned & duckbill dinosaurs",
    "Saurischia": "Lizard-hipped dinosaurs",
    "Ornithoscelida": "Theropods + Ornithischians (Baron et al. 2017)",
    "Ceratopsia": "Horned & frilled dinosaurs",
    "Stegosauria": "Plated & spiked-tail dinosaurs",
    "Ankylosauria": "Armored tank dinosaurs",
    "Hadrosauridae": "Duck-billed dinosaurs",
    "Tyrannosauridae": "Tyrant dinosaurs",
    "Dromaeosauridae": "Raptors (sickle-clawed dinosaurs)",
    "Titanosauria": "Colossal Cretaceous sauropods",
}

PTERO_COMMON_ALIASES = {
    "Pteranodon": "Crested toothless giant pterosaur",
    "Quetzalcoatlus": "Giraffe-tall giant azhdarchid",
    "Hatzegopteryx": "Transylvanian giant azhdarchid",
    "Pterodactylus": "Pterodactyl|First named pterosaur",
    "Rhamphorhynchus": "Long-tailed Jurassic pterosaur",
    "Dimorphodon": "Two-tooth-form early pterosaur",
    "Eudimorphodon": "Early Triassic pterosaur",
    "Tapejara": "Crested Brazilian pterosaur",
    "Tupandactylus": "Sail-crested pterosaur",
    "Pterodaustro": "Flamingo-beaked filter-feeding pterosaur",
    "Anurognathus": "Tiny frog-mouthed insectivore pterosaur",
    "Anhanguera": "Fish-catching crested pterosaur",
    "Nyctosaurus": "Antler-crested pterosaur",
    "Dsungaripterus": "Shell-crushing pterosaur",
    "Cearadactylus": "Toothed Brazilian pterosaur",
    "Sordes": "Furry/pycnofiber Jurassic pterosaur",
    "Darwinopterus": "Transitional pterosaur",
}

TRILO_COMMON_ALIASES = {
    "Elrathia": "Classic Utah Cambrian trilobite",
    "Phacops": "Big-eyed Devonian rolling trilobite",
    "Eldredgeops": "North American Devonian phacopid",
    "Walliserops": "Trident-horned Moroccan trilobite",
    "Isotelus": "Giant Ordovician trilobite",
    "Paradoxides": "Giant Cambrian paradoxidid",
    "Olenellus": "Early Cambrian spiny trilobite",
    "Calymene": "Classic Silurian-Ordovician trilobite",
    "Flexicalymene": "Cincinnatian rolling trilobite",
    "Triarthrus": "Pyritized soft-tissue trilobite",
    "Ceraurus": "Spiny cheirurid trilobite",
    "Dicranurus": "Ram-horned spiny trilobite",
    "Comura": "Ultra-spiny Devonian trilobite",
    "Asaphus": "Stalk-eyed Russian Ordovician trilobite",
    "Trinucleus": "Lace-collared blind trilobite",
    "Agnostus": "Tiny blind Cambrian trilobite",
    "Ogygopsis": "Burgess Shale trilobite",
}


def load_valid_pbdb(filename):
    raw = json.load(open(os.path.join(SCRATCH_PBDB, filename)))["records"]
    valid = {}
    for r in raw:
        if r.get("tdf"):
            continue
        flg = r.get("flg", "")
        if "I" in flg or "F" in flg:
            continue
        if r.get("acc"):
            continue
        oid = r["oid"]
        valid[oid] = r
    return valid


def is_descendant_of(oid, ancestor_oid, valid):
    cur = oid
    seen = set()
    while cur and cur not in seen:
        if cur == ancestor_oid:
            return True
        seen.add(cur)
        r = valid.get(cur)
        if not r:
            break
        cur = r.get("par")
    return False


def build_pbdb_fractal(
    valid,
    root_name,
    title,
    source,
    palette,
    color_rules,
    common_aliases,
    out_filename,
    exclude_clades=(),
    reparent_overrides=None,
    virtual_nodes=None,
    default_root_ma=245.0,
    min_leaf_ma=66.0,
    require_min_fea_ma=None,
):
    reparent_overrides = reparent_overrides or {}
    virtual_nodes = virtual_nodes or {}

    by_name = {r["nam"]: oid for oid, r in valid.items()}
    root_oid = by_name[root_name]

    # Combine valid + virtual nodes
    nodes = {}
    for oid, r in valid.items():
        nodes[oid] = dict(r)
    for void, vrec in virtual_nodes.items():
        nodes[void] = dict(vrec)

    # Apply reparenting (by taxon name -> new parent oid)
    for child_name, new_par_oid in reparent_overrides.items():
        coid = by_name.get(child_name)
        if coid and coid in nodes:
            nodes[coid]["par"] = new_par_oid

    exclude_oids = {by_name[nm] for nm in exclude_clades if nm in by_name}

    # Build children adjacency, excluding excluded clades and disconnected nodes
    children = defaultdict(list)
    for oid, r in nodes.items():
        if oid == root_oid:
            continue
        if require_min_fea_ma is not None and r.get("rnk") == 5:
            fea_val = r.get("fea")
            if fea_val is not None and float(fea_val) < require_min_fea_ma:
                continue
        # Exclude descendants of excluded clades
        skip = False
        cur = oid
        seen = set()
        reaches_root = False
        while cur and cur not in seen:
            if cur in exclude_oids:
                skip = True
                break
            if cur == root_oid:
                reaches_root = True
                break
            seen.add(cur)
            rec = nodes.get(cur)
            if not rec:
                break
            cur = rec.get("par")
        if skip or not reaches_root:
            continue
        par = r.get("par")
        if par in nodes:
            children[par].append(oid)

    # Prune internal clades that have NO genus leaves (rnk == 5) underneath them
    kept = set()

    def mark_kept(oid):
        r = nodes[oid]
        kids = children.get(oid, [])
        if r.get("rnk") == 5 and len(kids) == 0:
            kept.add(oid)
            return True
        any_kid = False
        for k in kids:
            if mark_kept(k):
                any_kid = True
        if any_kid or (r.get("rnk") == 5):
            kept.add(oid)
            return True
        return False

    mark_kept(root_oid)

    # Filter children to kept only, and also collapse unnamed/empty single-child wrappers if any
    kept_children = {oid: [k for k in children.get(oid, []) if k in kept] for oid in kept}

    # Compute raw ages from PBDB first appearance (midpoint of fea/fla) and last appearance (lla)
    raw_age = {}
    leaf_counts = {}

    def compute_stats(oid):
        r = nodes[oid]
        kids = kept_children.get(oid, [])
        fea = r.get("fea")
        fla = r.get("fla")
        lla = r.get("lla")
        if fea is not None and fla is not None:
            est = 0.5 * (float(fea) + float(fla))
        elif fea is not None:
            est = float(fea)
        elif lla is not None:
            est = float(lla) + 5.0
        else:
            est = min_leaf_ma + 10.0

        if not kids:
            leaf_counts[oid] = 1
            # For fossil genera, use midpoint of their existence or first appearance
            if lla is not None:
                raw_age[oid] = max(min_leaf_ma, float(lla))
            else:
                raw_age[oid] = max(min_leaf_ma, est)
            return leaf_counts[oid], raw_age[oid]

        total = 0
        oldest_kid = 0.0
        for k in kids:
            c, a = compute_stats(k)
            total += c
            if a > oldest_kid:
                oldest_kid = a
        leaf_counts[oid] = total
        raw_age[oid] = max(est, oldest_kid + 1.5)
        return total, raw_age[oid]

    compute_stats(root_oid)
    raw_age[root_oid] = max(default_root_ma, raw_age[root_oid])

    # Top-down monotonic age calibration + color propagation + DFS linearization
    names = []
    ranks = []
    parents = []
    out_leaf_counts = []
    colors = []
    age_ma = []
    branch_ma = []
    glosses = []
    common_names = []

    def pick_color(name, parent_col):
        if name in color_rules:
            return color_rules[name]
        return parent_col

    def format_gloss(r, is_leaf):
        parts = []
        tei = r.get("tei")
        tli = r.get("tli")
        fea = r.get("fea")
        lla = r.get("lla")
        if tei and tli and tei != tli:
            parts.append(f"{tei}–{tli}")
        elif tei:
            parts.append(tei)
        if fea is not None and lla is not None:
            parts.append(f"{round(float(fea), 1)}–{round(float(lla), 1)} Ma")
        elif fea is not None:
            parts.append(f"~{round(float(fea), 1)} Ma")
        if r.get("custom_gloss"):
            parts.append(r["custom_gloss"])
        elif is_leaf:
            prl = r.get("prl")
            if prl:
                parts.append(f"Fossil genus in {prl} (PBDB)")
            else:
                parts.append("Fossil genus (PBDB)")
        else:
            parts.append("Paleobiology Database clade")
        return " · ".join(parts)

    def dfs(oid, parent_idx, parent_age, parent_col):
        idx = len(names)
        r = nodes[oid]
        nm = r["nam"]
        kids = kept_children.get(oid, [])
        # Sort children richest first so main evolutionary trunks stay balanced
        kids.sort(key=lambda k: (-leaf_counts[k], nodes[k]["nam"]))
        is_leaf = len(kids) == 0

        col = pick_color(nm, parent_col)
        if parent_idx < 0:
            my_age = round(raw_age[oid], 1)
            b_ma = 0.0
        else:
            # Ensure strict monotonic descent (at least 0.5 Ma below parent)
            my_age = min(raw_age[oid], parent_age - 0.5)
            my_age = max(0.0, round(my_age, 1))
            b_ma = max(0.5, round(parent_age - my_age, 1))

        names.append(nm)
        ranks.append("genus" if is_leaf else PBDB_RANK_NAMES.get(r.get("rnk", 25), "clade"))
        parents.append(parent_idx)
        out_leaf_counts.append(leaf_counts[oid])
        colors.append(col)
        age_ma.append(my_age)
        branch_ma.append(b_ma)
        glosses.append(format_gloss(r, is_leaf))
        common_names.append(common_aliases.get(nm, ""))

        for k in kids:
            dfs(k, idx, my_age, col)

    dfs(root_oid, -1, raw_age[root_oid], 0)

    dataset = {
        "title": title,
        "source": source,
        "unitLabel": "genera",
        "distanceUnit": "ma",
        "hasRealDates": True,
        "speciesCount": leaf_counts[root_oid],
        "nodeCount": len(names),
        "palette": palette,
        "names": names,
        "ranks": ranks,
        "parents": parents,
        "leafCounts": out_leaf_counts,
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
    print(f"Wrote {out_path}: {dataset['speciesCount']} genera, {dataset['nodeCount']} nodes ({size_kb:.1f} KB)")


def main():
    os.makedirs(OUT_DIR, exist_ok=True)

    # 1 & 2. Extinct Dinosaurs (Classic Saurischia/Ornithischia AND Baron et al. 2017 Ornithoscelida)
    dino_valid = load_valid_pbdb("dinosauria.json")
    dino_by_name = {r["nam"]: oid for oid, r in dino_valid.items()}

    dino_palette = [
        "#d97706",  # 0 Dinosauria / basal (amber)
        "#ef4444",  # 1 Theropoda (crimson)
        "#f97316",  # 2 Tyrannosauroidea / Coelurosauria (orange)
        "#38bdf8",  # 3 Sauropodomorpha (sky blue)
        "#22c55e",  # 4 Ornithischia / Ornithopoda (emerald)
        "#a855f7",  # 5 Marginocephalia / Ceratopsia (violet)
        "#eab308",  # 6 Thyreophora / Stegosauria & Ankylosauria (gold)
    ]
    dino_colors = {
        "Theropoda": 1,
        "Coelurosauria": 2,
        "Tyrannosauroidea": 2,
        "Maniraptora": 2,
        "Sauropodomorpha": 3,
        "Sauropoda": 3,
        "Ornithischia": 4,
        "Ornithopoda": 4,
        "Marginocephalia": 5,
        "Ceratopsia": 5,
        "Pachycephalosauria": 5,
        "Thyreophora": 6,
        "Stegosauria": 6,
        "Ankylosauria": 6,
    }

    # Classic Seeley (1887) / Benson et al. (2018) Saurischia (Theropoda + Sauropodomorpha) vs Ornithischia
    dino_exclude = ("Aves", "Neornithes", "Galliformes", "Colymbidae")
    build_pbdb_fractal(
        valid=dino_valid,
        root_name="Dinosauria",
        title="Extinct Dinosaurs — Classic Saurischia/Ornithischia (PBDB)",
        source="Paleobiology Database (PBDB v1.2) non-avian Dinosauria under classic Saurischia/Ornithischia topology (Seeley 1887; Benson et al. 2018)",
        palette=dino_palette,
        color_rules=dino_colors,
        common_aliases=DINO_COMMON_ALIASES,
        out_filename="dinosaurs.fractal.json",
        exclude_clades=dino_exclude,
        reparent_overrides={"Theropoda": dino_by_name["Saurischia"]},
        default_root_ma=245.0,
        min_leaf_ma=66.0,
        require_min_fea_ma=65.5,
    )

    # Baron, Norman & Barrett (2017) Nature Ornithoscelida hypothesis:
    # Ornithoscelida (Theropoda + Ornithischia) vs restricted Saurischia (Sauropodomorpha + Herrerasauridae)
    ornithoscelida_oid = "virt:ornithoscelida"
    build_pbdb_fractal(
        valid=dino_valid,
        root_name="Dinosauria",
        title="Extinct Dinosaurs — Ornithoscelida Hypothesis (Baron et al. 2017)",
        source="Baron, Norman & Barrett (2017) Nature Ornithoscelida hypothesis (Theropoda + Ornithischia sister to Sauropodomorpha) populated with PBDB v1.2 fossil genera",
        palette=dino_palette,
        color_rules={**dino_colors, "Ornithoscelida": 2},
        common_aliases=DINO_COMMON_ALIASES,
        out_filename="dinosaurs-ornithoscelida.fractal.json",
        exclude_clades=dino_exclude,
        virtual_nodes={
            ornithoscelida_oid: {
                "oid": ornithoscelida_oid,
                "nam": "Ornithoscelida",
                "par": dino_by_name["Dinosauria"],
                "rnk": 25,
                "fea": 243.0,
                "fla": 240.0,
                "lla": 66.0,
                "tei": "Middle Triassic",
                "tli": "Late Cretaceous",
                "custom_gloss": "Baron, Norman & Barrett (2017) Nature clade uniting Theropoda & Ornithischia",
            }
        },
        reparent_overrides={
            "Theropoda": ornithoscelida_oid,
            "Ornithischia": ornithoscelida_oid,
        },
        default_root_ma=245.0,
        min_leaf_ma=66.0,
        require_min_fea_ma=65.5,
    )

    # 3. Pterosaurs (Mesozoic Flying Reptiles)
    ptero_valid = load_valid_pbdb("pterosauria.json")
    ptero_palette = [
        "#38bdf8",  # 0 Pterosauria basal (sky)
        "#0ea5e9",  # 1 Rhamphorhynchidae (azure)
        "#a855f7",  # 2 Pterodactyloidea (violet)
        "#f59e0b",  # 3 Azhdarchoidea / Tapejaridae (amber)
        "#ec4899",  # 4 Pteranodontoidea / Ornithocheiroidea (pink)
        "#22c55e",  # 5 Ctenochasmatoidea (emerald)
    ]
    ptero_colors = {
        "Rhamphorhynchidae": 1,
        "Pterodactyloidea": 2,
        "Azhdarchoidea": 3,
        "Azhdarchidae": 3,
        "Tapejaridae": 3,
        "Pteranodontoidea": 4,
        "Pteranodontidae": 4,
        "Ornithocheiridae": 4,
        "Anhangueridae": 4,
        "Ctenochasmatoidea": 5,
    }
    build_pbdb_fractal(
        valid=ptero_valid,
        root_name="Pterosauria",
        title="Pterosaurs — Mesozoic Flying Reptiles (PBDB)",
        source="Paleobiology Database (PBDB v1.2) Pterosauria phylogeny & stratigraphic ranges (Triassic–Cretaceous)",
        palette=ptero_palette,
        color_rules=ptero_colors,
        common_aliases=PTERO_COMMON_ALIASES,
        out_filename="pterosaurs.fractal.json",
        default_root_ma=228.0,
        min_leaf_ma=66.0,
    )

    # 4. Trilobites (Cambrian–Permian Marine Arthropods)
    trilo_valid = load_valid_pbdb("trilobita.json")
    trilo_palette = [
        "#14b8a6",  # 0 Trilobita basal (teal)
        "#f59e0b",  # 1 Redlichiida (amber)
        "#ef4444",  # 2 Phacopida (crimson)
        "#38bdf8",  # 3 Asaphida (sky)
        "#a855f7",  # 4 Corynexochida (violet)
        "#22c55e",  # 5 Ptychopariida (emerald)
        "#ec4899",  # 6 Proetida (pink)
        "#eab308",  # 7 Lichida / Odontopleurida (gold)
    ]
    trilo_colors = {
        "Redlichiida": 1,
        "Phacopida": 2,
        "Asaphida": 3,
        "Corynexochida": 4,
        "Ptychopariida": 5,
        "Proetida": 6,
        "Lichida": 7,
        "Odontopleurida": 7,
    }
    build_pbdb_fractal(
        valid=trilo_valid,
        root_name="Trilobita",
        title="Trilobites — Cambrian–Permian Marine Arthropods (PBDB)",
        source="Paleobiology Database (PBDB v1.2) Trilobita orders, families & fossil genera (521–252 Ma)",
        palette=trilo_palette,
        color_rules=trilo_colors,
        common_aliases=TRILO_COMMON_ALIASES,
        out_filename="trilobites.fractal.json",
        default_root_ma=521.0,
        min_leaf_ma=251.9,
    )


if __name__ == "__main__":
    main()
