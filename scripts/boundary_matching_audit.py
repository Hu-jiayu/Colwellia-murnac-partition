import csv
import gzip
import os
import random
import re
import shlex
from collections import defaultdict
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
MATRIX = ROOT / "modules/gene_content/input/MEGAMATRIX_renamed.txt"
MASTER = ROOT / "data/inputs/validation/master113_verified.tsv"
TREE = ROOT / "data/reference/reconciliation/species_tree_113_labeled.nwk"

# Transfer records (661,791 rows) are redistributed gzipped.
EDGES = Path(os.environ.get("TRANSFER_EDGES", ROOT / "data/reference/transfer_edges.tsv.gz"))

FAMILIES = {
    "MurQ": "cluster_001634",
    "MupP": "cluster_002550",
    "AmgK": "cluster_002170",
    "MurU": "cluster_002149",
    "cphA": "cluster_004592",
    "cphB": "cluster_005148",
}


def genus_of(name):
    if name.startswith("Cognaticolwellia"):
        return "Cognaticolwellia"
    if name.startswith("Colwellia_A"):
        return "Colwellia_A"
    if name.startswith("Pseudocolwellia"):
        return "Pseudocolwellia"
    if name.startswith("Colwellia"):
        return "Colwellia"
    raise ValueError(name)


def endpoint_classes():
    with open(MASTER, newline="") as f:
        master = {row["accession"]: row["genus"] for row in csv.DictReader(f, delimiter="\t")}
    newick = TREE.read_text().strip()
    tokens = re.findall(r"\(|\)|,|:|;|[^(),:;]+", newick)
    pos = 0

    def parse_node():
        nonlocal pos
        children = []
        if tokens[pos] == "(":
            pos += 1
            children.append(parse_node())
            while tokens[pos] == ",":
                pos += 1
                children.append(parse_node())
            if tokens[pos] != ")":
                raise ValueError("Malformed Newick tree")
            pos += 1
        label = ""
        if pos < len(tokens) and tokens[pos] not in {",", ")", ":", ";"}:
            label = tokens[pos].strip()
            pos += 1
        if pos < len(tokens) and tokens[pos] == ":":
            pos += 2
        leaves = [label] if not children else [tip for _, child_tips in children for tip in child_tips]
        return label, leaves

    tree_label, tips = parse_node()
    if len(tips) != 113:
        raise ValueError(f"expected 113 tips, found {len(tips)}")
    # Re-parse to collect each named node and its descendants.
    pos = 0

    def collect():
        nonlocal pos
        children = []
        if tokens[pos] == "(":
            pos += 1
            children.append(collect())
            while tokens[pos] == ",":
                pos += 1
                children.append(collect())
            pos += 1
        label = ""
        if pos < len(tokens) and tokens[pos] not in {",", ")", ":", ";"}:
            label = tokens[pos].strip()
            pos += 1
        if pos < len(tokens) and tokens[pos] == ":":
            pos += 2
        descendants = [label] if not children else [t for child in children for t in child[1]]
        return label, descendants

    parsed = collect()
    nodes = {}

    def traverse(node):
        label, descendants = node
        nodes[label] = descendants
        # Children are reconstructed by walking the Newick tokens below instead.
    # Parse once into a nested tuple for easy traversal.
    pos = 0

    def nested():
        nonlocal pos
        children = []
        if tokens[pos] == "(":
            pos += 1
            children.append(nested())
            while tokens[pos] == ",":
                pos += 1
                children.append(nested())
            pos += 1
        label = ""
        if pos < len(tokens) and tokens[pos] not in {",", ")", ":", ";"}:
            label = tokens[pos].strip()
            pos += 1
        if pos < len(tokens) and tokens[pos] == ":":
            pos += 2
        return label, children

    root = nested()

    def collect_desc(node):
        label, children = node
        if not children:
            nodes[label] = [label]
            return [label]
        desc = []
        for child in children:
            desc.extend(collect_desc(child))
        nodes[label] = desc
        return desc

    collect_desc(root)
    labels = {}
    for name, descendants in nodes.items():
        gs = {master[tip] for tip in descendants}
        labels[name] = "spanning" if "Colwellia" in gs and len(gs) > 1 else ("MurQ" if gs == {"Colwellia"} else "kinase")
    return labels


def matrix_data():
    family = {}
    with open(MATRIX) as f:
        header = shlex.split(next(f))
        genome_names = header[1:114]
        genera = [genus_of(n) for n in genome_names]
        for line in f:
            fields = shlex.split(line)
            fid = fields[0]
            counts = np.asarray(fields[1:114], dtype=int)
            present = counts > 0
            occupancy = int(present.sum())
            col = sum(present[i] and genera[i] == "Colwellia" for i in range(113))
            f_col = col / occupancy if occupancy else 0
            family[fid] = {
                "counts": counts,
                "occupancy": occupancy,
                "f_col": f_col,
                "max_copy": int(counts.max()),
                "n_col": int(col),
                "n_other": int(occupancy - col),
            }
    return family


def transfer_metrics(labels):
    total = defaultdict(float)
    cross = defaultdict(float)
    opener = gzip.open if str(EDGES).endswith(".gz") else open
    with opener(EDGES, "rt", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            fam = "cluster_" + row["family"].split("_")[-1]
            w = float(row["expected_transfers"])
            total[fam] += w
            d, r = labels[row["donor"]], labels[row["recipient"]]
            if {d, r} == {"MurQ", "kinase"}:
                cross[fam] += w
    return total, cross


def bh(ps):
    order = np.argsort(ps)
    q = np.empty(len(ps), dtype=float)
    running = 1.0
    for rank0 in range(len(ps) - 1, -1, -1):
        i = order[rank0]
        running = min(running, ps[i] * len(ps) / (rank0 + 1))
        q[i] = running
    return q


def main():
    labels = endpoint_classes()
    family = matrix_data()
    total, cross = transfer_metrics(labels)
    cand_ids = set(FAMILIES.values())
    for fid in cand_ids:
        d = family[fid]
        d["total"] = total[fid]
        d["cross"] = cross[fid]
        opportunities = d["n_col"] * 61 + d["n_other"] * 52
        d["opportunities"] = opportunities
        d["fraction"] = d["cross"] / d["total"] if d["total"] else 0
        d["rate"] = d["cross"] / opportunities if opportunities else 0

    pools = {}
    for name, fid in FAMILIES.items():
        c = family[fid]
        lo, hi = sorted((c["total"] * 0.4, c["total"] * 2.5))
        pools[name] = [g for g, d in family.items()
                       if g not in cand_ids
                       and abs(d["occupancy"] - c["occupancy"]) <= 12
                       and abs(d["f_col"] - c["f_col"]) <= 0.20
                       and d["max_copy"] == c["max_copy"]
                       and lo <= total[g] <= hi
                       and (d["n_col"] * 61 + d["n_other"] * 52) > 0]

    print("family metrics and pool sizes")
    for name, fid in FAMILIES.items():
        d = family[fid]
        print(name, fid, "occ", d["occupancy"], "f_col", round(d["f_col"], 3), "max_copy", d["max_copy"],
              "total", round(total[fid], 4), "cross", round(cross[fid], 4), "fraction", round(d["fraction"], 6),
              "rate", round(d["rate"], 9), "pool", len(pools[name]))

    print("pairwise pool intersections")
    for i, a in enumerate(FAMILIES):
        for b in list(FAMILIES)[i+1:]:
            inter = set(pools[a]) & set(pools[b])
            if inter:
                print(a, b, len(inter))

    sets = {"MurNAc": ["MurQ", "MupP", "AmgK", "MurU"], "cphAB": ["cphA", "cphB"]}
    rng = random.Random(20261123)
    niter = 100000
    obs = {}
    for sname, members in sets.items():
        obs[sname] = [np.mean([family[FAMILIES[x]]["fraction"] for x in members]),
                      np.mean([family[FAMILIES[x]]["rate"] for x in members])]
        controls = {"independent": np.zeros((niter, 2)), "unique": np.zeros((niter, 2))}
        for mode in controls:
            for it in range(niter):
                while True:
                    chosen = [rng.choice(pools[member]) for member in members]
                    if mode == "independent" or len(set(chosen)) == len(chosen):
                        break
                chosen_metrics = []
                for g in chosen:
                    d = family[g]
                    opp = d["n_col"] * 61 + d["n_other"] * 52
                    chosen_metrics.append((cross[g] / total[g] if total[g] else 0,
                                           cross[g] / opp if opp else 0))
                controls[mode][it] = np.mean(chosen_metrics, axis=0)
        for mode, vals in controls.items():
            pvals = [((vals[:, j] <= obs[sname][j]).sum() + 1) / (niter + 1) for j in range(2)]
            print("set", sname, "observed", obs[sname], mode, "null_mean", vals.mean(axis=0).tolist(), "p", pvals)


if __name__ == "__main__":
    main()
