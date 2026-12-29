#!/usr/bin/env python3
"""
Enables native 3D Forest / Grove mode (`isForest: true`) on polyphyletic / independent-origin
human cultural & linguistic datasets so unrelated families stand as physically separate
grounded oak trees on the meadow instead of sharing a false common trunk:

  1. web/public/data/languages-glottolog.fractal.json
     37 independent Glottolog language families in a meadow forest
  2. web/public/data/etymology-world.fractal.json
     Promotes 11 distinct linguistic source families (removing artificial continent buckets)
     directly under virtual root 0 so English's 45,000 words grow from 11 independent trees
  3. web/public/data/writing-systems.fractal.json
     Promotes the 6 distinct independent script origins (Egyptian–Phoenician, East Asian,
     Mesopotamian Cuneiform, Mesoamerican, Ancient Undeciphered/Aegean, Stimulus-Diffusion)
     directly under virtual root 0
"""

import json
import os


def compact_remove_wrappers(data: dict, wrapper_names: set[str]) -> dict:
    """
    Reparents children of any L1 wrapper node in `wrapper_names` directly to virtual root 0,
    drops the now-empty wrapper nodes, remaps all node indices cleanly, and recomputes leafCounts.
    """
    names = data["names"]
    parents = data["parents"]
    n = len(names)

    remove_ids = {i for i in range(1, n) if parents[i] == 0 and names[i] in wrapper_names}
    if not remove_ids:
        return data

    # Build old->new index map (keeping 0 at 0)
    old_to_new = {}
    kept_old = []
    for i in range(n):
        if i in remove_ids:
            continue
        old_to_new[i] = len(kept_old)
        kept_old.append(i)

    new_n = len(kept_old)
    new_parents = []
    for old_i in kept_old:
        p = parents[old_i]
        if p < 0:
            new_parents.append(-1)
        elif p in remove_ids:
            new_parents.append(0)
        else:
            new_parents.append(old_to_new[p])

    # Slice all per-node arrays cleanly
    per_node_keys = ["names", "ranks", "colors", "ageMa", "branchMa", "confidences", "glosses", "commonNames"]
    for key in per_node_keys:
        if key in data and isinstance(data[key], list) and len(data[key]) == n:
            data[key] = [data[key][old_i] for old_i in kept_old]

    data["parents"] = new_parents
    data["nodeCount"] = new_n

    # Recompute exact leafCounts iteratively (safe for 61k+ nodes)
    children = [[] for _ in range(new_n)]
    for i in range(1, new_n):
        children[new_parents[i]].append(i)
    order = [0]
    head = 0
    while head < len(order):
        u = order[head]
        head += 1
        for c in children[u]:
            order.append(c)
    leaf_counts = [0] * new_n
    for u in reversed(order):
        leaf_counts[u] = 1 if not children[u] else sum(leaf_counts[c] for c in children[u])
    data["leafCounts"] = leaf_counts
    data["speciesCount"] = leaf_counts[0]
    return data


def main():
    # 1. World Languages (Glottolog) — 37 independent families
    glotto_path = os.path.join("web", "public", "data", "languages-glottolog.fractal.json")
    with open(glotto_path, "r") as f:
        glotto = json.load(f)
    glotto["isForest"] = True
    with open(glotto_path, "w") as f:
        json.dump(glotto, f, separators=(",", ":"))
    glotto_trees = [glotto["names"][i] for i, p in enumerate(glotto["parents"]) if p == 0]
    print(f"Updated {glotto_path}: isForest=True, {len(glotto_trees)} independent language-family trees")

    # 2. English Etymology — All World Roots (promote 11 distinct source families!)
    etym_path = os.path.join("web", "public", "data", "etymology-world.fractal.json")
    with open(etym_path, "r") as f:
        etym = json.load(f)
    etym = compact_remove_wrappers(
        etym,
        {
            "Afroasiatic & African",
            "East, South & Central Asian",
            "Americas, Pacific & World Isolates",
        },
    )
    etym["isForest"] = True
    with open(etym_path, "w") as f:
        json.dump(etym, f, separators=(",", ":"))
    etym_trees = [
        (etym["names"][i], etym["leafCounts"][i])
        for i, p in enumerate(etym["parents"])
        if p == 0
    ]
    etym_trees.sort(key=lambda x: -x[1])
    print(f"Updated {etym_path}: isForest=True, {len(etym_trees)} independent source-family trees: {etym_trees}")

    # 3. World Writing Systems — promote 6 independent script-origin trees!
    ws_path = os.path.join("web", "public", "data", "writing-systems.fractal.json")
    with open(ws_path, "r") as f:
        ws = json.load(f)
    ws = compact_remove_wrappers(ws, {"Mesoamerican & Independent Scripts"})
    ws["isForest"] = True
    with open(ws_path, "w") as f:
        json.dump(ws, f, separators=(",", ":"))
    ws_trees = [
        (ws["names"][i], ws["leafCounts"][i])
        for i, p in enumerate(ws["parents"])
        if p == 0
    ]
    ws_trees.sort(key=lambda x: -x[1])
    print(f"Updated {ws_path}: isForest=True, {len(ws_trees)} independent writing-origin trees: {ws_trees}")


if __name__ == "__main__":
    main()
