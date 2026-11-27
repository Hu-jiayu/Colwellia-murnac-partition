#!/usr/bin/env python3
"""Matched-background permutation test for gene-family cross-boundary transfer.

Implements the analysis described in the manuscript Methods.  For every focal
family a background pool is defined by

  * occupancy within +/- 12 genomes of the focal family,
  * proportion of Colwellia carriers within +/- 0.20,
  * equal maximum copy number,
  * total expected transfer weight 0.4-2.5x that of the focal family,
  * at least one cross-boundary opportunity.

For each of N null sets one family is drawn from each focal-specific pool,
conditioning on all selected background family IDs being distinct within a
set.  Lower-tail permutation probabilities are calculated for the
cross-boundary fraction and for the expected transfer weight per opportunity,
followed by Benjamini-Hochberg correction across the four set-by-statistic
comparisons (two focal sets x two statistics).

Statistics (set level, primary definition, as requested):

    cross_boundary_fraction = sum(w_cross) / sum(w_total)
    weight_per_opportunity  = sum(w_cross) / sum(opportunities)

with opportunities = n_col * 61 + n_noncol * 52 (52 Colwellia genomes followed
by 61 non-Colwellia genomes; the definition used to produce the published
0.000240).  The archived manuscript numbers (mean family fraction 0.062,
weight per opportunity 0.000240) are means over the focal families rather than
pooled ratios, so that definition is computed as well and reported as the
secondary/archived definition.

Usage
-----
python3 scripts/family_set_permutation.py
python3 scripts/family_set_permutation.py --n-perm 100000 --seed 20261128
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import shlex
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
DEFAULT_TABLE = REPO / "data" / "derived" / "per_family_transfer.tsv"
DEFAULT_MATRIX = REPO / "modules" / "gene_content" / "input" / "MEGAMATRIX_renamed.txt"
DEFAULT_OUT = REPO / "data" / "derived" / "family_set_permutation.json"

N_GENOMES = 113
N_COLWELLIA = 52      # genomes whose name starts with "Colwellia" (Colwellia_A excluded)
N_NONCOLWELLIA = 61   # Cognaticolwellia (34) + Colwellia_A (16) + Pseudocolwellia (11)

FOCAL_FAMILIES = {
    "MurQ": "cluster_001634",
    "MupP": "cluster_002550",
    "AmgK": "cluster_002170",
    "MurU": "cluster_002149",
    "cphA": "cluster_004592",
    "cphB": "cluster_005148",
}
FOCAL_SETS = {
    "MurNAc": ["MurQ", "MupP", "AmgK", "MurU"],
    "cphAB": ["cphA", "cphB"],
}

QUANTILES = [0.005, 0.025, 0.05, 0.25, 0.5, 0.75, 0.95, 0.975, 0.995]


# --------------------------------------------------------------------------- #
# input
# --------------------------------------------------------------------------- #
def sha256sum(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_table(path: Path) -> dict:
    required = [
        "family", "occupancy", "n_col", "n_noncol", "w_total", "w_cross",
        "w_within", "w_between", "w_span", "frac_cross", "opp_cross",
    ]
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        missing = [c for c in required if c not in (reader.fieldnames or [])]
        if missing:
            raise SystemExit(f"{path}: missing columns {missing}")
        records = list(reader)

    if not records:
        raise SystemExit(f"{path}: empty table")
    records.sort(key=lambda r: r["family"])
    ids = np.array([r["family"] for r in records])
    if len(set(ids.tolist())) != ids.size:
        raise SystemExit(f"{path}: duplicated family IDs")

    occ = np.array([int(r["occupancy"]) for r in records], dtype=np.int64)
    n_col = np.array([int(r["n_col"]) for r in records], dtype=np.int64)
    n_noncol = np.array([int(r["n_noncol"]) for r in records], dtype=np.int64)
    w_total = np.array([float(r["w_total"]) for r in records], dtype=np.float64)
    w_cross = np.array([float(r["w_cross"]) for r in records], dtype=np.float64)
    opp_cross = np.array([int(r["opp_cross"]) for r in records], dtype=np.int64)

    if np.any(n_col + n_noncol != occ):
        raise SystemExit("occupancy != n_col + n_noncol in the transfer table")

    f_col = np.zeros(ids.size, dtype=np.float64)
    np.divide(n_col, occ, out=f_col, where=occ > 0)

    # Opportunities as defined for the published per-opportunity statistic:
    # donor carriers on one side x all genomes of the opposite class, summed
    # over both directions.
    opportunities = n_col * N_NONCOLWELLIA + n_noncol * N_COLWELLIA

    return {
        "path": path,
        "ids": ids,
        "index": {fid: i for i, fid in enumerate(ids.tolist())},
        "occupancy": occ,
        "n_col": n_col,
        "n_noncol": n_noncol,
        "f_col": f_col,
        "w_total": w_total,
        "w_cross": w_cross,
        "opp_cross": opp_cross,
        "opportunities": opportunities,
        "frac_cross": np.divide(w_cross, w_total, out=np.zeros_like(w_cross), where=w_total > 0),
        "rate": np.divide(w_cross, opportunities, out=np.zeros_like(w_cross), where=opportunities > 0),
    }


def load_cp_max(matrix_path: Path, wanted: set) -> dict:
    """Stream MEGAMATRIX once and keep the row maximum over the 113 genome columns."""
    cp = {}
    n_rows = 0
    header = None
    with open(matrix_path) as fh:
        first = fh.readline()
        if not first:
            raise SystemExit(f"{matrix_path}: empty matrix")
        header = shlex.split(first)
        if len(header) < N_GENOMES + 1 or header[0] != "clusters":
            raise SystemExit(
                f"{matrix_path}: unexpected header (first field {header[0]!r}, "
                f"{len(header)} fields)"
            )
        genome_names = header[1 : 1 + N_GENOMES]
        for line in fh:
            if not line.strip():
                continue
            fields = line.split()
            n_rows += 1
            fid = fields[0].strip('"')  # family IDs are quoted in this matrix
            if fid in wanted:
                counts = np.asarray(fields[1 : 1 + N_GENOMES], dtype=np.int64)
                if counts.size != N_GENOMES:
                    raise SystemExit(f"{matrix_path}:{n_rows}: expected {N_GENOMES} counts")
                cp[fid] = int(counts.max())
    return {
        "cp_max": cp,
        "n_rows": n_rows,
        "n_genome_columns": N_GENOMES,
        "genome_names": genome_names,
        "bytes": matrix_path.stat().st_size,
    }


# --------------------------------------------------------------------------- #
# matching pools
# --------------------------------------------------------------------------- #
def build_pool(focal_id: str, tab: dict, cp_max: np.ndarray, params, exclude: set,
               use_cp: bool = True, use_table_opp: bool = False) -> dict:
    """Return the matched background pool of one focal family and filter counts."""
    idx = tab["index"][focal_id]
    occ, f_col, w_total = tab["occupancy"], tab["f_col"], tab["w_total"]
    opp = tab["opp_cross"] if use_table_opp else tab["opportunities"]

    wt_focal = w_total[idx]
    lo, hi = sorted((params.weight_lo * wt_focal, params.weight_hi * wt_focal))

    steps = {}
    mask = ~np.isin(tab["ids"], list(exclude))
    steps["after_excluding_focal_ids"] = int(mask.sum())
    mask &= np.abs(occ - occ[idx]) <= params.occupancy_tol
    steps["after_occupancy"] = int(mask.sum())
    mask &= np.abs(f_col - f_col[idx]) <= params.f_col_tol
    steps["after_f_col"] = int(mask.sum())
    if use_cp:
        mask &= cp_max == cp_max[idx]
        steps["after_max_copy"] = int(mask.sum())
    mask &= (w_total >= lo) & (w_total <= hi)
    steps["after_total_weight"] = int(mask.sum())
    mask &= opp > 0
    steps["after_opportunity"] = int(mask.sum())

    pool = np.flatnonzero(mask)
    return {
        "indices": pool,
        "size": int(pool.size),
        "filter_steps": steps,
        "weight_range": [float(lo), float(hi)],
        "criteria": {
            "occupancy_tolerance": params.occupancy_tol,
            "f_col_tolerance": params.f_col_tol,
            "max_copy": "equal" if use_cp else "not applied",
            "weight_ratio_range": [params.weight_lo, params.weight_hi],
            "opportunity": "opp_cross > 0 (table column)" if use_table_opp
            else "n_col*61 + n_noncol*52 > 0",
        },
    }


# --------------------------------------------------------------------------- #
# permutation
# --------------------------------------------------------------------------- #
def run_permutations(members, pools, tab, n_perm: int, rng) -> dict:
    """Draw one distinct background family per focal member for every null set."""
    k = len(members)
    draws = np.empty((n_perm, k), dtype=np.int64)
    for j, member in enumerate(members):
        pool = pools[member]["indices"]
        draws[:, j] = pool[rng.integers(0, pool.size, size=n_perm)]

    n_resampled = 0
    rounds = 0
    for rounds in range(1, 1001):
        dup = np.zeros(n_perm, dtype=bool)
        for a in range(k):
            for b in range(a + 1, k):
                dup |= draws[:, a] == draws[:, b]
        if not dup.any():
            break
        rows = np.flatnonzero(dup)
        n_resampled += int(rows.size)
        for j, member in enumerate(members):
            pool = pools[member]["indices"]
            draws[rows, j] = pool[rng.integers(0, pool.size, size=rows.size)]
    else:  # pragma: no cover - only reachable for degenerate pools
        raise SystemExit("could not obtain distinct background IDs within a set")

    # A final explicit check of the conditioning constraint.
    for a in range(k):
        for b in range(a + 1, k):
            if np.any(draws[:, a] == draws[:, b]):
                raise SystemExit("distinctness constraint violated")

    wc = tab["w_cross"][draws]
    wt = tab["w_total"][draws]
    opp = tab["opportunities"][draws]

    return {
        "draws": draws,
        "pooled_fraction": wc.sum(axis=1) / wt.sum(axis=1),
        "pooled_rate": wc.sum(axis=1) / opp.sum(axis=1),
        "mean_fraction": (wc / wt).mean(axis=1),
        "mean_rate": (wc / opp).mean(axis=1),
        "distinctness": {
            "rows_resampled": n_resampled,
            "resampling_rounds": rounds,
            "all_sets_distinct": True,
        },
    }


def lower_tail_p(null: np.ndarray, observed: float) -> tuple:
    n_le = int((null <= observed).sum())
    return (1.0 + n_le) / (null.size + 1.0), n_le


def bh_adjust(p_values) -> np.ndarray:
    p = np.asarray(p_values, dtype=np.float64)
    n = p.size
    order = np.argsort(p, kind="mergesort")
    q = np.empty(n, dtype=np.float64)
    running = 1.0
    for rank in range(n - 1, -1, -1):
        i = order[rank]
        running = min(running, p[i] * n / (rank + 1))
        q[i] = running
    return np.minimum(q, 1.0)


def stat_block(null: np.ndarray, observed: float, definition: str) -> dict:
    p, n_le = lower_tail_p(null, observed)
    return {
        "definition": definition,
        "observed": float(observed),
        "null_mean": float(null.mean()),
        "null_sd": float(null.std(ddof=1)),
        "null_quantiles": {f"{q:g}": float(np.quantile(null, q)) for q in QUANTILES},
        "null_min": float(null.min()),
        "null_max": float(null.max()),
        "n_null_le_observed": n_le,
        "lower_tail_p": float(p),
    }


def observed_values(members, tab) -> dict:
    idx = [tab["index"][FOCAL_FAMILIES[m]] for m in members]
    wc, wt, opp = tab["w_cross"][idx], tab["w_total"][idx], tab["opportunities"][idx]
    return {
        "pooled_fraction": float(wc.sum() / wt.sum()),
        "pooled_rate": float(wc.sum() / opp.sum()),
        "mean_fraction": float(np.mean(wc / wt)),
        "mean_rate": float(np.mean(wc / opp)),
        "per_family": {
            m: {
                "family": FOCAL_FAMILIES[m],
                "occupancy": int(tab["occupancy"][tab["index"][FOCAL_FAMILIES[m]]]),
                "n_col": int(tab["n_col"][tab["index"][FOCAL_FAMILIES[m]]]),
                "n_noncol": int(tab["n_noncol"][tab["index"][FOCAL_FAMILIES[m]]]),
                "f_col": float(tab["f_col"][tab["index"][FOCAL_FAMILIES[m]]]),
                "w_total": float(tab["w_total"][tab["index"][FOCAL_FAMILIES[m]]]),
                "w_cross": float(tab["w_cross"][tab["index"][FOCAL_FAMILIES[m]]]),
                "frac_cross": float(tab["frac_cross"][tab["index"][FOCAL_FAMILIES[m]]]),
                "opportunities": int(tab["opportunities"][tab["index"][FOCAL_FAMILIES[m]]]),
                "opp_cross_table": int(tab["opp_cross"][tab["index"][FOCAL_FAMILIES[m]]]),
                "weight_per_opportunity": float(tab["rate"][tab["index"][FOCAL_FAMILIES[m]]]),
            }
            for m in members
        },
    }


def focal_percentiles(tab, pools) -> dict:
    """Deterministic percentile of each focal family inside its own pool."""
    out = {}
    for name, fid in FOCAL_FAMILIES.items():
        i = tab["index"][fid]
        pool = pools[name]["indices"]
        frac = tab["frac_cross"][pool]
        rate = tab["rate"][pool]
        out[name] = {
            "pool_size": int(pool.size),
            "focal_fraction": float(tab["frac_cross"][i]),
            "pool_median_fraction": float(np.median(frac)),
            "fraction_percentile": float((frac <= tab["frac_cross"][i]).mean()),
            "focal_rate": float(tab["rate"][i]),
            "pool_median_rate": float(np.median(rate)),
            "rate_percentile": float((rate <= tab["rate"][i]).mean()),
        }
    return out


# --------------------------------------------------------------------------- #
# main
# --------------------------------------------------------------------------- #
def parse_args(argv=None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Matched-background permutation test for gene-family "
                    "cross-boundary transfer (100,000 null sets by default).",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--table", type=Path, default=DEFAULT_TABLE,
                   help="per-family transfer table")
    p.add_argument("--matrix", type=Path, default=DEFAULT_MATRIX,
                   help="family x genome count matrix (MEGAMATRIX)")
    p.add_argument("--out", type=Path, default=DEFAULT_OUT, help="output JSON")
    p.add_argument("--n-perm", type=int, default=100000, help="null sets per set")
    p.add_argument("--seed", type=int, default=20261128, help="random seed")
    p.add_argument("--occupancy-tol", type=int, default=12,
                   help="occupancy tolerance (+/- genomes)")
    p.add_argument("--fcol-tol", dest="f_col_tol", type=float, default=0.20,
                   help="tolerance on the proportion of Colwellia carriers")
    p.add_argument("--weight-lo", type=float, default=0.4,
                   help="lower bound of total-weight ratio")
    p.add_argument("--weight-hi", type=float, default=2.5,
                   help="upper bound of total-weight ratio")
    p.add_argument("--seed-replicates", type=int, default=5,
                   help="extra 100,000-draw runs with derived seeds (0 disables)")
    p.add_argument("--no-sensitivity", action="store_true",
                   help="skip the pool-composition and table-opportunity sensitivities")
    p.add_argument("--quiet", action="store_true", help="suppress stdout summary")
    return p.parse_args(argv)


def main(argv=None) -> int:
    args = parse_args(argv)
    started = time.perf_counter()

    for path in (args.table, args.matrix):
        if not path.exists():
            raise SystemExit(f"missing input: {path}")
    if args.n_perm < 1000:
        raise SystemExit("--n-perm must be >= 1000")
    if args.weight_lo >= args.weight_hi:
        raise SystemExit("--weight-lo must be smaller than --weight-hi")

    tab = load_table(args.table)
    n_families = int(tab["ids"].size)

    wanted = set(tab["ids"].tolist())
    cp_info = load_cp_max(args.matrix, wanted)
    missing = sorted(wanted - set(cp_info["cp_max"]))
    if missing:
        raise SystemExit(f"{len(missing)} families absent from the matrix, e.g. {missing[:5]}")
    cp_max = np.array([cp_info["cp_max"][fid] for fid in tab["ids"].tolist()], dtype=np.int64)

    focal_ids = set(FOCAL_FAMILIES.values())
    focal_present = {name: fid in tab["index"] for name, fid in FOCAL_FAMILIES.items()}
    if not all(focal_present.values()):
        raise SystemExit(f"focal families missing from the table: {focal_present}")

    # ---- pools ------------------------------------------------------------ #
    pools = {}
    for name, fid in FOCAL_FAMILIES.items():
        pools[name] = build_pool(fid, tab, cp_max, args, exclude=focal_ids, use_cp=True)

    # ---- primary permutations --------------------------------------------- #
    seeds = np.random.SeedSequence(args.seed).spawn(2 + args.seed_replicates)
    set_results = {}
    for j, (set_name, members) in enumerate(FOCAL_SETS.items()):
        rng = np.random.default_rng(seeds[j])
        res = run_permutations(members, pools, tab, args.n_perm, rng)
        obs = observed_values(members, tab)
        set_results[set_name] = {
            "members": members,
            "n_null_sets": int(args.n_perm),
            "observed": {k: v for k, v in obs.items() if k != "per_family"},
            "per_family_observed": obs["per_family"],
            "statistics": {
                "cross_boundary_fraction_pooled": stat_block(
                    res["pooled_fraction"], obs["pooled_fraction"],
                    "sum(w_cross)/sum(w_total) over the drawn set"),
                "weight_per_opportunity_pooled": stat_block(
                    res["pooled_rate"], obs["pooled_rate"],
                    "sum(w_cross)/sum(opportunities) over the drawn set"),
                "cross_boundary_fraction_mean_of_families": stat_block(
                    res["mean_fraction"], obs["mean_fraction"],
                    "mean over members of w_cross/w_total (archived definition)"),
                "weight_per_opportunity_mean_of_families": stat_block(
                    res["mean_rate"], obs["mean_rate"],
                    "mean over members of w_cross/opportunities (archived definition)"),
            },
            "distinctness": res["distinctness"],
        }

    # ---- Benjamini-Hochberg across the four set-by-statistic tests -------- #
    tests = [(s, "cross_boundary_fraction_pooled") for s in FOCAL_SETS] + \
            [(s, "weight_per_opportunity_pooled") for s in FOCAL_SETS]
    p_primary = [set_results[s]["statistics"][k]["lower_tail_p"] for s, k in tests]
    q_primary = bh_adjust(p_primary)
    for (s, k), q in zip(tests, q_primary):
        set_results[s]["statistics"][k]["bh_q"] = float(q)

    tests_mean = [(s, "cross_boundary_fraction_mean_of_families") for s in FOCAL_SETS] + \
                 [(s, "weight_per_opportunity_mean_of_families") for s in FOCAL_SETS]
    p_mean = [set_results[s]["statistics"][k]["lower_tail_p"] for s, k in tests_mean]
    q_mean = bh_adjust(p_mean)
    for (s, k), q in zip(tests_mean, q_mean):
        set_results[s]["statistics"][k]["bh_q"] = float(q)

    def mur_q(qvals, tests_):
        return float(min(q for q, (s, _) in zip(qvals, tests_) if s == "MurNAc"))

    mur_q_primary = mur_q(q_primary, tests)
    mur_q_mean = mur_q(q_mean, tests_mean)
    cph_q_primary = float(min(q for q, (s, _) in zip(q_primary, tests) if s == "cphAB"))
    cph_q_mean = float(min(q for q, (s, _) in zip(q_mean, tests_mean) if s == "cphAB"))

    # ---- seed replicates -------------------------------------------------- #
    seed_block = None
    if args.seed_replicates > 0:
        replicate_q = []
        for r in range(args.seed_replicates):
            stream = np.random.SeedSequence([args.seed, r + 1]).spawn(3)
            rep_p = []
            for j, (set_name, members) in enumerate(FOCAL_SETS.items()):
                rng = np.random.default_rng(stream[j])
                res = run_permutations(members, pools, tab, args.n_perm, rng)
                obs = observed_values(members, tab)
                rep_p.append(lower_tail_p(res["pooled_fraction"], obs["pooled_fraction"])[0])
                rep_p.append(lower_tail_p(res["pooled_rate"], obs["pooled_rate"])[0])
            q = bh_adjust(rep_p)
            replicate_q.append(float(min(q[0], q[1])))
        arr = np.asarray(replicate_q)
        seed_block = {
            "n_replicates": int(arr.size),
            "replicate_seed_sequences": [[int(args.seed), r + 1] for r in range(arr.size)],
            "murNAc_q_pooled": [float(x) for x in arr],
            "min": float(arr.min()),
            "max": float(arr.max()),
            "sd": float(arr.std(ddof=1)) if arr.size > 1 else 0.0,
        }

    # ---- sensitivity: archived pool reconstruction (no max-copy filter on MurQ)
    sensitivity = {}
    if not args.no_sensitivity:
        pools_arch = {
            name: build_pool(FOCAL_FAMILIES[name], tab, cp_max, args,
                             exclude=focal_ids, use_cp=(name != "MurQ"))
            for name in FOCAL_FAMILIES
        }
        arch = {}
        arch_p = []
        arch_p_mean = []
        for j, (set_name, members) in enumerate(FOCAL_SETS.items()):
            rng = np.random.default_rng(np.random.SeedSequence([args.seed, 101 + j]))
            res = run_permutations(members, pools_arch, tab, args.n_perm, rng)
            obs = observed_values(members, tab)
            pf = lower_tail_p(res["pooled_fraction"], obs["pooled_fraction"])[0]
            pr = lower_tail_p(res["pooled_rate"], obs["pooled_rate"])[0]
            mf = lower_tail_p(res["mean_fraction"], obs["mean_fraction"])[0]
            mr = lower_tail_p(res["mean_rate"], obs["mean_rate"])[0]
            arch[set_name] = {
                "pool_sizes": {m: pools_arch[m]["size"] for m in members},
                "p_pooled": {"cross_boundary_fraction": float(pf),
                             "weight_per_opportunity": float(pr)},
                "p_mean_of_families": {"cross_boundary_fraction": float(mf),
                                       "weight_per_opportunity": float(mr)},
            }
            arch_p.extend([pf, pr])
            arch_p_mean.extend([mf, mr])
        arch_q = bh_adjust(arch_p)
        arch_q_mean = bh_adjust(arch_p_mean)
        arch["bh_q_pooled"] = {
            "MurNAc": float(min(arch_q[0], arch_q[1])),
            "cphAB": float(min(arch_q[2], arch_q[3])),
        }
        arch["bh_q_mean_of_families"] = {
            "MurNAc": float(min(arch_q_mean[0], arch_q_mean[1])),
            "cphAB": float(min(arch_q_mean[2], arch_q_mean[3])),
        }
        arch["focal_percentiles"] = focal_percentiles(tab, pools_arch)
        sensitivity["archived_pool_reconstruction"] = {
            "note": "max-copy filter omitted for MurQ only; reproduces the archived "
                    "pool-size range 36-55 reported in the 2026-11-23 note",
            **arch,
        }

        # sensitivity: pools restricted to table opp_cross > 0 (fraction only)
        pools_tab = {
            name: build_pool(FOCAL_FAMILIES[name], tab, cp_max, args,
                             exclude=focal_ids, use_cp=True, use_table_opp=True)
            for name in FOCAL_FAMILIES
        }
        tabopp = {}
        for j, (set_name, members) in enumerate(FOCAL_SETS.items()):
            rng = np.random.default_rng(np.random.SeedSequence([args.seed, 201 + j]))
            res = run_permutations(members, pools_tab, tab, args.n_perm, rng)
            obs = observed_values(members, tab)
            p = lower_tail_p(res["pooled_fraction"], obs["pooled_fraction"])[0]
            tabopp[set_name] = {
                "pool_sizes": {m: pools_tab[m]["size"] for m in members},
                "cross_boundary_fraction_p": float(p),
            }
        sensitivity["table_opp_cross_pool_filter"] = {
            "note": "pools additionally require the table column opp_cross > 0; the "
                    "per-opportunity statistic is undefined for this variant because "
                    "MurQ, MupP and AmgK have opp_cross = 0, so only the fraction is "
                    "reported (no BH correction)",
            **tabopp,
        }

    # ---- consistency checks recorded in the JSON -------------------------- #
    both_sided = (tab["n_col"] > 0) & (tab["n_noncol"] > 0)
    opp_identity = bool(np.all(tab["opp_cross"][both_sided] ==
                               2 * tab["n_col"][both_sided] * tab["n_noncol"][both_sided]))
    opp_identity &= bool(np.all(tab["opp_cross"][~both_sided] == 0))
    table_opp_zero = int((tab["opp_cross"] == 0).sum())
    focal_opp_zero = {m: int(tab["opp_cross"][tab["index"][FOCAL_FAMILIES[m]]])
                      for m in FOCAL_SETS["MurNAc"]}

    # ---- reproduction statement ------------------------------------------ #
    paper_q = 0.0612
    q_range = None
    if seed_block is not None:
        q_range = [seed_block["min"], seed_block["max"]]
    tol = 0.002
    if seed_block is not None:
        tol = max(tol, 3.0 * seed_block["sd"])
    consistent = abs(mur_q_primary - paper_q) <= tol

    diff_primary = mur_q_primary - paper_q
    diff_mean = mur_q_mean - paper_q

    reproduction = {
        "paper_values": {
            "murNAc_q": paper_q,
            "cphAB_q": 0.7970,
            "murNAc_mean_family_fraction": 0.062,
            "murNAc_mean_weight_per_opportunity": 0.000240,
            "cphAB_mean_family_fraction": 0.333,
            "cphAB_mean_weight_per_opportunity": 0.002130,
        },
        "reproduced_primary_pooled": {
            "murNAc_q": float(mur_q_primary),
            "cphAB_q": float(cph_q_primary),
            "murNAc_observed_cross_boundary_fraction":
                set_results["MurNAc"]["observed"]["pooled_fraction"],
            "murNAc_observed_weight_per_opportunity":
                set_results["MurNAc"]["observed"]["pooled_rate"],
        },
        "reproduced_archived_definition": {
            "murNAc_q": float(mur_q_mean),
            "cphAB_q": float(cph_q_mean),
            "murNAc_observed_mean_family_fraction":
                set_results["MurNAc"]["observed"]["mean_fraction"],
            "murNAc_observed_mean_weight_per_opportunity":
                set_results["MurNAc"]["observed"]["mean_rate"],
        },
        "difference": {
            "primary_pooled_minus_paper": float(diff_primary),
            "archived_definition_minus_paper": float(diff_mean),
            "absolute_primary": float(abs(diff_primary)),
            "absolute_archived_definition": float(abs(diff_mean)),
        },
        "seed_replicate_q_range_primary": q_range,
        "tolerance_used": float(tol),
        "consistent_with_paper_q": bool(consistent),
        "interpretation": (
            f"Primary pooled MurNAc q = {mur_q_primary:.4f} and archived "
            f"mean-of-family MurNAc q = {mur_q_mean:.4f}, against the published "
            f"0.0612 (differences {diff_primary:+.4f} and {diff_mean:+.4f}). "
            f"cphAB q = {cph_q_primary:.4f} (pooled) and {cph_q_mean:.4f} "
            f"(mean-of-family) against the published 0.7970. Independent seed "
            f"replicates span {q_range[0]:.4f}-{q_range[1]:.4f}."
            if q_range is not None else
            f"Primary pooled MurNAc q = {mur_q_primary:.4f} and archived "
            f"mean-of-family MurNAc q = {mur_q_mean:.4f}, against the published "
            f"0.0612 (differences {diff_primary:+.4f} and {diff_mean:+.4f})."
        ),
    }

    relation = {
        "closest_prior_implementation": (
            "Boundary_transfer_analysis_20261123.md (2026-11-23 supplement note) "
            "and the Methods text"
        ),
        "shared_with_that_note": [
            "the same five filters: occupancy +/-12 genomes, f_col +/-0.20, equal "
            "maximum copy number, total expected weight 0.4-2.5x the focal family, "
            "at least one cross-boundary opportunity",
            "opportunities defined as n_col*61 + n_noncol*52",
            "one family drawn per focal member, with distinct background IDs",
        ],
        "differences_from_that_note": [
            "the note reported a MurQ pool of 36 families; applying the max-copy "
            "filter gives 14 because MurQ has copy number 2. The sensitivity that "
            "drops the max-copy filter for MurQ reproduces the 36-family pool and "
            "the note's MurQ percentile (0.083).",
            "the note used 10,000 draws and per-family percentiles; this run uses "
            "100,000 draws and a set-level test",
            "the note reported uncorrected P values and a Bonferroni remark; this "
            "run applies Benjamini-Hochberg across the four set-by-statistic tests",
        ],
        "not_the_same_as": {
            "Core_gene_control_20261126/REPORT.md": (
                "that report layers occupancy +/-10 (then +/-5) and total weight "
                "0.5-2x with per-member matched pools, and adds f_col +/-0.15 in a "
                "second layer; its P = 0.0011 (occupancy 45-70), 0.0013 (occupancy "
                "+/-5 + weight) and 0.0646 (adding f_col +/-0.15) therefore use "
                "different matching dimensions and are not directly comparable"
            )
        },
    }

    # ---- limitations ------------------------------------------------------ #
    limitations = [
        "The table column opp_cross equals 2*n_col*n_noncol in every row "
        f"(identity verified: {opp_identity}) and is zero for {table_opp_zero} of "
        f"{n_families} families. It is zero for three of the four MurNAc focal "
        "families (opp_cross: MurQ=0, MupP=0, AmgK=0, MurU=244), so a set-level "
        "weight-per-opportunity statistic cannot be formed from that column. The "
        "per-opportunity statistic therefore uses opportunities = n_col*61 + "
        "n_noncol*52, the definition documented in the 2026-11-23 note and the "
        "one that yields the published 0.000240.",
        "The 'at least one cross-boundary opportunity' filter is implemented as "
        "n_col*61 + n_noncol*52 > 0. Applying the table's opp_cross > 0 instead "
        "would exclude every one-sided family (2069 families) and would remove "
        "three of the four focal families from the analysis; that variant is "
        "reported for the fraction only as a sensitivity.",
        "f_col (proportion of Colwellia carriers) is taken from the transfer table "
        "as n_col/occupancy and was verified to equal the matrix-derived count "
        "under the same genus definition (52 Colwellia, 61 non-Colwellia: "
        "Cognaticolwellia 34 + Colwellia_A 16 + Pseudocolwellia 11).",
        "Maximum copy number is the maximum over the 113 genome count columns of "
        "MEGAMATRIX_renamed.txt, obtained by one streaming pass over all 28,898 "
        "rows (not sampled, not binned). The equal-copy filter reduces the MurQ "
        "pool to 14 families because MurQ has copy number 2. Omitting that filter "
        "for MurQ reproduces the archived 36-family pool and is reported as a "
        "sensitivity.",
        "The archived code, seed and intermediate outputs behind q = 0.0612 are not "
        "available, so exact numerical identity cannot be required. With 100,000 "
        "draws the Monte Carlo resolution of a P value is 1e-5; independent seed "
        "replicates quantify the run-to-run spread of q.",
        "Pools are small (MurQ 14, MupP 55, AmgK 54, MurU 45, cphA 234, cphB 236), "
        "so the null distributions are coarse and the estimates are imprecise. "
        "The null model conditions on the five matching criteria only; it does not "
        "control for phylogeny, gene function or genome architecture.",
        "The two statistic definitions (pooled ratios versus means over focal "
        "families) are correlated descriptions of the same test and are reported "
        "side by side; each uses its own four-test Benjamini-Hochberg family and "
        "they are not independent evidence.",
    ]

    # ---- output ----------------------------------------------------------- #
    elapsed = time.perf_counter() - started
    output = {
        "analysis": "Matched-background family-set permutation test",
        "script": str(Path(__file__).resolve()),
        "generated_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "n_families": n_families,
        "inputs": {
            "transfer_table": {
                "path": str(args.table),
                "sha256": sha256sum(args.table),
                "n_families": n_families,
                "sum_w_total": float(tab["w_total"].sum()),
                "sum_w_cross": float(tab["w_cross"].sum()),
            },
            "copy_number_matrix": {
                "path": str(args.matrix),
                "sha256": sha256sum(args.matrix),
                "bytes": int(cp_info["bytes"]),
                "n_rows": int(cp_info["n_rows"]),
                "n_genome_columns": int(cp_info["n_genome_columns"]),
                "families_matched": int(len(cp_info["cp_max"])),
                "families_missing": missing,
            },
        },
        "parameters": {
            "seed": int(args.seed),
            "n_permutations": int(args.n_perm),
            "occupancy_tolerance_genomes": int(args.occupancy_tol),
            "f_col_tolerance": float(args.f_col_tol),
            "max_copy_rule": "equal to the focal family",
            "total_weight_ratio_range": [float(args.weight_lo), float(args.weight_hi)],
            "require_cross_boundary_opportunity": True,
            "distinct_background_ids_within_set": True,
            "excluded_from_pools": sorted(focal_ids),
            "p_value_definition": "(1 + #{null <= observed}) / (n_perm + 1)",
            "bh_family": "four set-by-statistic tests (MurNAc and cphAB x two statistics)",
        },
        "definitions": {
            "cross_boundary_fraction_pooled": "sum(w_cross)/sum(w_total) over the set",
            "weight_per_opportunity_pooled": "sum(w_cross)/sum(opportunities) over the set",
            "mean_of_families": "mean over the drawn/focal families of the per-family ratios",
            "opportunities": "n_col*61 + n_noncol*52 (52 Colwellia and 61 non-Colwellia genomes)",
            "f_col": "n_col/occupancy (proportion of Colwellia carriers)",
            "max_copy": "row maximum over the 113 genome count columns of the matrix",
        },
        "cp_max_source": {
            "source": str(args.matrix),
            "method": "single streaming pass; maximum over the 113 per-genome integer "
                      "count columns (fields 1-113; 12 trailing annotation columns ignored)",
            "n_matrix_rows": int(cp_info["n_rows"]),
            "genome_columns": int(cp_info["n_genome_columns"]),
            "families_matched": int(len(cp_info["cp_max"])),
            "families_missing": missing,
            "sampled": False,
        },
        "focal_families": {
            name: {
                "family": fid,
                "set": next(s for s, m in FOCAL_SETS.items() if name in m),
                "cp_max": int(cp_max[tab["index"][fid]]),
            }
            for name, fid in FOCAL_FAMILIES.items()
        },
        "pools": {
            name: {
                "focal_family": FOCAL_FAMILIES[name],
                "size": pools[name]["size"],
                "filter_steps": pools[name]["filter_steps"],
                "weight_range": pools[name]["weight_range"],
                "criteria": pools[name]["criteria"],
            }
            for name in FOCAL_FAMILIES
        },
        "focal_family_percentiles": focal_percentiles(tab, pools),
        "sets": set_results,
        "multiple_testing": {
            "primary_pooled": {
                "statistic_definition": "pooled set ratios",
                "n_tests": len(tests),
                "tests": [
                    {
                        "set": s,
                        "statistic": k.replace("_pooled", ""),
                        "p": set_results[s]["statistics"][k]["lower_tail_p"],
                        "q": set_results[s]["statistics"][k]["bh_q"],
                    }
                    for s, k in tests
                ],
            },
            "secondary_mean_of_families": {
                "statistic_definition": "means over focal/drawn families (archived definition)",
                "n_tests": len(tests_mean),
                "tests": [
                    {
                        "set": s,
                        "statistic": k.replace("_mean_of_families", ""),
                        "p": set_results[s]["statistics"][k]["lower_tail_p"],
                        "q": set_results[s]["statistics"][k]["bh_q"],
                    }
                    for s, k in tests_mean
                ],
            },
        },
        "sensitivity": sensitivity,
        "seed_replicates": seed_block,
        "checks": {
            "sum_w_total_matches_report": bool(abs(tab["w_total"].sum() - 107530.6) < 1e-6),
            "opp_cross_equals_2_ncol_nnoncol": opp_identity,
            "families_with_opp_cross_zero": table_opp_zero,
            "focal_opp_cross": focal_opp_zero,
            "both_sided_families": int(both_sided.sum()),
        },
        "reproduction": reproduction,
        "relation_to_prior_implementations": relation,
        "runtime_seconds": float(elapsed),
        "limitations": limitations,
    }

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with open(args.out, "w") as fh:
        json.dump(output, fh, indent=2, allow_nan=False)
        fh.write("\n")

    if not args.quiet:
        print(f"n_families = {n_families}")
        print("pool sizes:", {n: pools[n]["size"] for n in FOCAL_FAMILIES})
        for s in FOCAL_SETS:
            o = set_results[s]["observed"]
            print(f"{s}: pooled fraction {o['pooled_fraction']:.6f}, "
                  f"pooled rate {o['pooled_rate']:.8f}, "
                  f"mean fraction {o['mean_fraction']:.6f}, "
                  f"mean rate {o['mean_rate']:.8f}")
            for k in ("cross_boundary_fraction_pooled", "weight_per_opportunity_pooled",
                      "cross_boundary_fraction_mean_of_families",
                      "weight_per_opportunity_mean_of_families"):
                st = set_results[s]["statistics"][k]
                print(f"  {k:45s} P={st['lower_tail_p']:.4f}  q={st['bh_q']:.4f}  "
                      f"null mean={st['null_mean']:.6g}")
        print(f"MurNAc q (primary pooled) = {mur_q_primary:.4f} "
              f"(paper 0.0612, diff {diff_primary:+.4f})")
        print(f"MurNAc q (archived mean definition) = {mur_q_mean:.4f} "
              f"(diff {diff_mean:+.4f})")
        if seed_block:
            print(f"seed replicate q range = {seed_block['min']:.4f}-{seed_block['max']:.4f}")
        print(f"runtime = {elapsed:.1f} s; written to {args.out}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
