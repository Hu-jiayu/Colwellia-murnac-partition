#!/usr/bin/env python3
"""Family bootstrap for cross-boundary expected transfer weight.

Resamples gene families with replacement and reports the proportion of
expected transfer weight crossing the MurNAc pathway boundary and the rate
ratio across that boundary, with 95% percentile confidence intervals.

Input table: per-family transfer weights with columns w_total, w_cross,
w_between, w_within and w_span (expected transfer weight units).

Usage:
    python3 scripts/bootstrap_transfer_ci.py --table data/derived/per_family_transfer.tsv
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np

# Ordered donor-recipient genome pairs available to each transfer class.
OPP_BETWEEN = 2188.0
OPP_CROSS = 6344.0


def load_weights(path):
    rows = []
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            rows.append({k: (v if k == "family" else float(v)) for k, v in row.items()})
    return {key: np.array([row[key] for row in rows]) for key in ("w_total", "w_cross", "w_between")}


def percentile_ci(values):
    return [float(v) for v in np.percentile(values, [2.5, 97.5])]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--table", default="data/derived/per_family_transfer.tsv")
    parser.add_argument("--out", default="data/derived/bootstrap_transfer_ci.json")
    parser.add_argument("--replicates", type=int, default=20000)
    parser.add_argument("--seed", type=int, default=20261126)
    args = parser.parse_args()

    table = Path(args.table)
    weights = load_weights(table)
    n = len(weights["w_total"])
    total = weights["w_total"].sum()
    cross = weights["w_cross"].sum()
    between = weights["w_between"].sum()

    share = cross / total
    rate_cross = cross / OPP_CROSS * 1000
    rate_between = between / OPP_BETWEEN * 1000

    rng = np.random.default_rng(args.seed)
    b = args.replicates
    draws = {key: np.empty(b) for key in ("share", "cross", "between", "diff", "ratio")}
    for i in range(b):
        idx = rng.integers(0, n, n)
        st = weights["w_total"][idx].sum()
        sc = weights["w_cross"][idx].sum()
        sb = weights["w_between"][idx].sum()
        draws["share"][i] = sc / st
        draws["cross"][i] = rc = sc / OPP_CROSS * 1000
        draws["between"][i] = rb = sb / OPP_BETWEEN * 1000
        draws["diff"][i] = rc - rb
        draws["ratio"][i] = rc / rb

    result = {
        "share": share,
        "share_ci": percentile_ci(draws["share"]),
        "r_cross": rate_cross,
        "r_cross_ci": percentile_ci(draws["cross"]),
        "r_between": rate_between,
        "r_between_ci": percentile_ci(draws["between"]),
        "diff": rate_cross - rate_between,
        "diff_ci": percentile_ci(draws["diff"]),
        "ratio": rate_cross / rate_between,
        "ratio_ci": percentile_ci(draws["ratio"]),
        "B": b,
        "n_families": n,
    }

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(result, indent=2) + "\n")

    print("families:", n)
    print("cross-boundary share: %.2f%%  95%% CI [%.2f, %.2f]" % (100 * share, 100 * result["share_ci"][0], 100 * result["share_ci"][1]))
    print("rate per 1000 pairs: across=%.0f [%.0f, %.0f]  same=%.0f [%.0f, %.0f]" % (
        rate_cross, result["r_cross_ci"][0], result["r_cross_ci"][1],
        rate_between, result["r_between_ci"][0], result["r_between_ci"][1]))
    print("ratio: %.3f  95%% CI [%.3f, %.3f]" % (result["ratio"], result["ratio_ci"][0], result["ratio_ci"][1]))
    print("written:", out)


if __name__ == "__main__":
    main()
