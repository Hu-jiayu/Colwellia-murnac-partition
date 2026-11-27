#!/usr/bin/env python3
"""Recompute the numbers quoted in Results 4 / Fig. 4 text from the archived
outputs of envclass_update_66_47 and print PASS/FAIL for each.

Run:  python3 verify_key_numbers.py
"""
import json
import pathlib

import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
OLD = HERE.parent / "envclass_update_20261015"   # 65/48 reference run


def show(tag, got, want, tol=1e-6):
    if isinstance(want, str):
        ok = str(got).strip() == want
    else:
        ok = abs(float(got) - float(want)) <= tol
    print(f"[{'PASS' if ok else 'FAIL'}] {tag}: got {got}, expected {want}")
    return ok


def main():
    ok = True

    # ---- tips ----
    tips = pd.read_csv(HERE / "pastml_tip_states.tsv", sep="\t")
    ann = pd.read_csv(HERE / "fig6_inputs/annotations_env.tsv", sep="\t")
    m = tips.merge(ann, left_on="tip", right_on="genome", how="left")
    ok &= show("n tips", len(tips), 113)
    ok &= show("cold tips", (tips.env_class == "cold").sum(), 66)
    ok &= show("temperate tips", (tips.env_class == "temperate").sum(), 47)
    tab = m.groupby(["gtdb_genus", "env_class_x"]).size()
    for genus, cold, temp in [("Cognaticolwellia", 20, 14), ("Colwellia", 28, 24),
                              ("Colwellia_A", 16, 0), ("Pseudocolwellia", 2, 9)]:
        ok &= show(f"{genus} cold", tab.get((genus, "cold"), 0), cold)
        ok &= show(f"{genus} temperate", tab.get((genus, "temperate"), 0), temp)

    # ---- PastML ----
    params = pd.read_csv(HERE / "pastml_work/params.character_env_class.method_MPPA.model_F81.tab",
                         sep="\t").set_index("parameter")["value"]
    ok &= show("pastml version", params["pastml_version"].strip(), "1.9.50")
    ok &= show("num_unresolved_nodes", params["num_unresolved_nodes"], 26)
    ok &= show("num_nodes", params["num_nodes"], 225)
    ok &= show("num_tips (pastml)", params["num_tips"], 113)
    pp = pd.read_csv(HERE / "pastml_marginal_probabilities.tsv", sep="\t").set_index("node")
    ok &= show("root P(cold)", pp.loc["N0001", "cold"], 0.3993, 1e-4)
    ok &= show("root P(temperate)", pp.loc["N0001", "temperate"], 0.6007, 1e-4)
    tipset = set(tips.tip)
    internal = pp[~pp.index.isin(tipset)]
    ok &= show("internal nodes", len(internal), 112)
    ok &= show("internal nodes with both states >0.25",
               (((internal[["cold", "temperate"]] > 0.25).sum(axis=1)) == 2).sum(), 26)
    ok &= show("internal nodes with max posterior >0.90",
               ((internal[["cold", "temperate"]].max(axis=1)) > 0.90).sum(), 68)

    # ---- AleRax summary (not rerun; relabelled only) ----
    rec = json.load(open(HERE / "summary_full/reconciliation_summary.json"))
    ok &= show("families summarised", rec["families_summarized"], 9763)
    ok &= show("transfer edge records", rec["transfer_edges"], 661791)
    ev = rec["event_totals"]
    ok &= show("expected D", ev["duplications"], 3247.4, 0.05)
    ok &= show("expected L", ev["losses"], 114837.3, 0.05)
    ok &= show("expected T", ev["transfers"], 107530.6, 0.05)

    # ---- habitat partition ----
    hs = pd.read_csv(HERE / "summary_full/habitat_transfer_summary.tsv", sep="\t")

    def klass(r):
        if r.donor_habitat == "ambiguous" or r.recipient_habitat == "ambiguous":
            return "ambiguous"
        return "same" if r.donor_habitat == r.recipient_habitat else "cross"

    hs["cls"] = hs.apply(klass, axis=1)
    agg = hs.groupby("cls").expected_transfers.sum()
    ok &= show("same-habitat E[T]", round(agg["same"], 1), 54630.0, 0.11)
    ok &= show("cross-habitat E[T]", round(agg["cross"], 1), 29907.7, 0.11)
    ok &= show("ambiguous-involving E[T]", round(agg["ambiguous"], 1), 22992.9, 0.11)
    for d, r, v in [("cold", "cold", 38197.5), ("temperate", "temperate", 16432.5),
                    ("cold", "temperate", 15137.7), ("temperate", "cold", 14770.0)]:
        got = float(hs[(hs.donor_habitat == d) & (hs.recipient_habitat == r)].expected_transfers.iloc[0])
        ok &= show(f"{d}->{r} E[T]", round(got, 1), v, 0.11)

    bg = pd.read_csv(HERE / "summary_full/between_genus_cross_habitat_direction_summary.tsv", sep="\t")
    ok &= show("between-genus cross-habitat E[T] total", round(bg.expected_transfers.sum(), 1), 11317.2, 0.11)
    top = bg.iloc[0]
    ok &= show("top between-genus pair", f"{top.donor_genus_scope}->{top.recipient_genus_scope}",
               "Colwellia->Cognaticolwellia")
    ok &= show("top between-genus E[T]", round(top.expected_transfers, 1), 1231.3, 0.11)

    # ---- >=0.5 edge subset used by the figure ----
    e = pd.read_csv(HERE / "fig6_inputs/transfer_edges_ge_0.5_relabeled.tsv", sep="\t")
    ok &= show("ge0.5 edges", len(e), 32860)
    ok &= show("ge0.5 E[T] total", round(e.expected_transfers.sum(), 1), 21829.6, 0.11)
    is_tip = lambda s: str(s).startswith(("GCF_", "GCA_"))
    within = e[e.donor.map(is_tip) & e.recipient.map(is_tip)
               & (e.donor_genus_scope == e.recipient_genus_scope)
               & (e.donor_habitat == e.recipient_habitat)]
    ok &= show("within-hub tip-tip edges", len(within), 7795)
    fam = e.groupby("family").agg(n=("expected_transfers", "size"))
    ok &= show("families with >=1 ge0.5 edge", len(fam), 6406)
    e2 = e.copy()
    e2["cross"] = (e2.donor_habitat != e2.recipient_habitat) & \
                  (e2.donor_habitat != "ambiguous") & (e2.recipient_habitat != "ambiguous")
    famx = e2.groupby("family").agg(ncross=("cross", "sum"))
    ok &= show("families with zero between-class edge", int((famx.ncross == 0).sum()), 2426)

    gen = pd.read_csv(HERE / "summary_full/genus_habitat_transfer_summary.tsv", sep="\t")
    within = gen[gen.donor_genus_scope == gen.recipient_genus_scope].expected_transfers.sum()
    between = gen[gen.donor_genus_scope != gen.recipient_genus_scope].expected_transfers.sum()
    ok &= show("within-genus E[T]", round(within, 1), 71623.7, 0.11)
    ok &= show("between-genus E[T]", round(between, 1), 35906.9, 0.11)

    classified = agg["same"] + agg["cross"]
    ok &= show("classified E[T]", round(classified, 1), 84537.7, 0.11)

    cand = e[e.family.isin(["cluster_004592", "cluster_005148"])].copy()
    cand["cross"] = (cand.donor_habitat != cand.recipient_habitat) & \
                    (cand.donor_habitat != "ambiguous") & (cand.recipient_habitat != "ambiguous")
    ok &= show("cphA/cphB ge0.5 edges", len(cand), 5)
    ok &= show("cphA/cphB cross-habitat edges", int(cand.cross.sum()), 0)

    # ---- MurNAc configuration census (Table S5, live copy) ----
    s5 = pd.read_csv(HERE.parent / "补充表/Table_S5_MurNAc选定家族_逐基因组.tsv", sep="\t")
    q = s5.MurQ_cluster_001634 == 1
    k = s5.selected_MupP_AmgK_MurU_joint == 1
    murq = set(s5.loc[q, "genome"])
    kin = set(s5.loc[k, "genome"])
    ok &= show("Table S5 genomes", len(s5), 113)
    ok &= show("MurQ carriers", int(q.sum()), 52)
    ok &= show("MupP-AmgK-MurU joint carriers", int(k.sum()), 61)
    ok &= show("genomes with both configurations", int((q & k).sum()), 0)
    ok &= show("genomes with neither configuration", int((~q & ~k).sum()), 0)
    ok &= show("MurU carriers (AmgK-adjacent definition)", int(s5.MurU_cluster_002149.sum()), 61)

    # ---- tree: basal split == MurNAc partition; crown posteriors ----
    def _parse(s, i):
        node = {"name": None, "children": []}
        if s[i] == "(":
            i += 1
            while True:
                ch, i = _parse(s, i)
                node["children"].append(ch)
                if s[i] == ",":
                    i += 1
                    continue
                if s[i] == ")":
                    i += 1
                    break
        j = i
        while i < len(s) and s[i] not in ",():":
            i += 1
        node["name"] = s[j:i].strip() or None
        if i < len(s) and s[i] == ":":
            i += 1
            while i < len(s) and s[i] not in ",()":
                i += 1
        return node, i

    tree_s = (HERE / "species_tree_113_labeled.nwk").read_text().strip()
    tree_root, _ = _parse(tree_s, 0)
    all_nodes = []

    def _walk(n):
        all_nodes.append(n)
        for c in n["children"]:
            _walk(c)

    _walk(tree_root)

    def _tips(n):
        if not n["children"]:
            return [n["name"]]
        out = []
        for c in n["children"]:
            out += _tips(c)
        return out

    branch_a = set(_tips(tree_root["children"][0]))
    branch_b = set(_tips(tree_root["children"][1]))
    ok &= show("basal branch A size", len(branch_a), 61)
    ok &= show("basal branch B size", len(branch_b), 52)
    ok &= show("basal split == kinase partition", len(branch_a ^ kin), 0)
    ok &= show("basal split == MurQ partition", len(branch_b ^ murq), 0)

    def _mrca(tset):
        best = None
        for n in all_nodes:
            t = set(_tips(n))
            if tset <= t and (best is None or len(t) < len(_tips(best))):
                best = n
        return best

    for genus, want in [("Cognaticolwellia", 0.119), ("Colwellia_A", 0.583),
                        ("Colwellia", 0.387), ("Pseudocolwellia", 0.208)]:
        crown = _mrca(set(ann.loc[ann.gtdb_genus == genus, "genome"]))
        ok &= show(f"{genus} crown P(cold)", round(float(pp.loc[crown["name"], "cold"]), 3), want, 0.0015)

    ca = set(ann.loc[ann.gtdb_genus == "Colwellia_A", "genome"])
    below = [float(pp.loc[n["name"], "cold"]) for n in all_nodes
             if n["children"] and len(set(_tips(n))) >= 2 and set(_tips(n)) < ca]
    ok &= show("Colwellia_A: nodes below crown", len(below), 14)
    ok &= show("Colwellia_A: min P(cold) below crown", round(min(below), 3), 0.905, 0.0015)

    # ---- genus transfer matrix normalisation ----
    core = OLD.parent / "系统发育调和important_results_full_20261010/03_core_tables"
    if core.exists():
        raw = pd.read_csv(core / "genus_transfer_matrix_wide.tsv", sep="\t").set_index("donor_genus_scope")
        nsize = {"Colwellia": 52, "Colwellia_A": 16, "Cognaticolwellia": 34, "Pseudocolwellia": 11}
        for d, r, want in [("Colwellia_A", "Colwellia_A", 38.03), ("Pseudocolwellia", "Pseudocolwellia", 36.51),
                           ("Cognaticolwellia", "Cognaticolwellia", 19.51), ("Colwellia", "Colwellia", 13.79)]:
            den = nsize[d] * (nsize[r] - 1) if d == r else nsize[d] * nsize[r]
            ok &= show(f"normalised {d}->{r}", round(float(raw.loc[d, r]) / den, 2), want, 0.011)

    # ---- 65/48 comparison ----
    rec0 = json.load(open(OLD / "summary_full/reconciliation_summary.json"))
    ok &= show("65/48 expected T (unchanged, AleRax not rerun)",
               round(rec0["event_totals"]["transfers"], 1), 107530.6, 0.11)
    p0 = pd.read_csv(OLD / "pastml_work/params.character_env_class.method_MPPA.model_F81.tab",
                     sep="\t").set_index("parameter")["value"]
    ok &= show("65/48 unresolved nodes", p0["num_unresolved_nodes"], 27)

    print("\n", "ALL CHECKS PASSED" if ok else "SOME CHECKS FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
