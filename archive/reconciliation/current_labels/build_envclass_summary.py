#!/usr/bin/env python3
"""Rebuild summary_full/ and fig6_inputs/ for envclass_update_66_47.

What this does
--------------
- Reads Table S1 tip labels (66 cold / 47 temperate) and the PastML MPPA/F81
  ancestral states already produced in this directory.
- Relabels donor/recipient habitats on the archived AleRax transfer-edge tables
  (AleRax itself is NOT re-run; D/L/T totals do not depend on habitat labels).
- Writes habitat / genus×habitat aggregates and the Fig. 6 input tables.

Theme-bar filters (important)
-----------------------------
Two theme tables are written on purpose; they differ by an order of magnitude
because the filters differ:

1. fig6_inputs/hgt_theme_same_vs_cross_habitat.tsv
   = transfer_edges_ge_0.5 × tip–tip × between-genus × cold/temperate ends
   This is what plot_fig6_envclass.R reads (membrane 44.8 / 24.7 / …).

2. summary_full/hgt_theme_all_between_genus.tsv
   = ALL remapped edges × between-genus × cold/temperate ends
   Broader background (membrane hundreds). Do not quote these numbers in the
   figure caption; ranking of named themes is the same as (1).

Also writes summary_full/hgt_theme_same_vs_cross_habitat.tsv as a copy of (1)
so the two folders no longer disagree on the figure-facing table.

Run
---
  python3 build_envclass_summary.py
  python3 verify_key_numbers.py
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import shutil
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]  # …/12_case_Colwellia
OLD = HERE.parent / "envclass_update_20261015"
DEFAULT_SOURCE = ROOT / "Colwellia_8/核查附件/10_原始来源分层分析/source_detail.tsv"
EDGES_ALL = ROOT / "系统发育调和important_results_full_20261010/04_detailed_tables/transfer_edges.tsv"
EDGES_GE = ROOT / "系统发育调和important_results_full_20261010/04_detailed_tables/transfer_edges_ge_0.5.tsv"

GROUPS = {"Cognaticolwellia", "Colwellia", "Colwellia_A", "Pseudocolwellia"}
THEME_PAT = {
    "cyanophycin_N_storage": r"cyanophycin|cphA|cphB|cyanophycinase",
    "nitrogen_metabolism": (
        r"nitrate|nitrite|nitrogenase|ammonia|glutamine synthetase|"
        r"glutamate synthase|urea|amino acid permease|aminotransferase|nitrogen"
    ),
    "membrane_transport": (
        r"transporter|ABC transporter|permease|porin|outer membrane|"
        r"TonB|efflux|MFS|PTS system|membrane protein"
    ),
    "cold_stress_CSP": r"cold shock|CspA|CspB|CspC|CspE|RNA helicase|DEAD",
    "peptidoglycan_MurNAc": r"MurQ|AmgK|MurNAc|peptidoglycan|N-acetylmuramic|anhydromuramic",
    "secondary_metabolism": r"RiPP|YcaO|radical SAM|lanthipeptide|bacteriocin|NRPS|PKS|biosynthetic",
}


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict], fieldnames: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows and fieldnames is None:
        raise ValueError(f"no rows and no fieldnames for {path}")
    fieldnames = fieldnames or list(rows[0].keys())
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def habitat_label(states: set[str]) -> str:
    clean = {s for s in states if s in {"cold", "temperate"}}
    if len(clean) == 1:
        return next(iter(clean))
    if len(clean) > 1:
        return "ambiguous"
    return "unknown"


def theme_of(text: str) -> list[str]:
    hits = [k for k, pat in THEME_PAT.items() if re.search(pat, text or "", re.I)]
    return hits or ["other_unclassified"]


def genus_from_matrix_name(name: str) -> str:
    if name.startswith("Colwellia_A_"):
        return "Colwellia_A"
    return name.split("_", 1)[0]


def load_tips(source_detail: Path) -> dict[str, str]:
    rows = read_tsv(source_detail)
    tips = {r["tree_tip"]: r["env_class_master"] for r in rows}
    counts = Counter(tips.values())
    if counts.get("cold") != 66 or counts.get("temperate") != 47 or len(tips) != 113:
        raise SystemExit(f"expected 66/47 on 113 tips, got {dict(counts)} n={len(tips)}")
    if tips.get("GCF_000764225") != "cold":
        raise SystemExit("GCF_000764225 must be cold under Table S1 66/47")
    return tips


def ensure_tip_tables(tips: dict[str, str]) -> None:
    """Refresh tip-facing tables from the authoritative 66/47 map."""
    old_order = [r["id"] for r in read_tsv(OLD / "pastml_metadata.tsv")]
    if set(old_order) != set(tips):
        raise SystemExit("tip ID set differs from 65/48 PastML metadata")
    write_tsv(
        HERE / "pastml_metadata.tsv",
        [{"id": tid, "env_class": tips[tid]} for tid in old_order],
        ["id", "env_class"],
    )
    write_tsv(
        HERE / "pastml_tip_states.tsv",
        [{"tip": tid, "env_class": tips[tid]} for tid in old_order],
        ["tip", "env_class"],
    )

    gm_rows = read_tsv(OLD / "genome_mapping.tsv")
    for row in gm_rows:
        row["env_class"] = tips[row["tree_tip"]]
    write_tsv(HERE / "genome_mapping.tsv", gm_rows)

    ann_rows = read_tsv(OLD / "fig6_inputs/annotations_env.tsv")
    for row in ann_rows:
        row["env_class"] = tips[row["genome"]]
    write_tsv(HERE / "fig6_inputs/annotations_env.tsv", ann_rows)

    genus_agg: dict[str, dict[str, int]] = defaultdict(
        lambda: {"samples": 0, "cold": 0, "temperate": 0, "unknown": 0}
    )
    for row in gm_rows:
        genus = genus_from_matrix_name(row["matrix_name"])
        env = row["env_class"] if row["env_class"] in {"cold", "temperate"} else "unknown"
        genus_agg[genus]["samples"] += 1
        genus_agg[genus][env] += 1
    write_tsv(
        HERE / "summary_full/genus_sample_summary.tsv",
        [{"genus": g, **genus_agg[g]} for g in sorted(genus_agg)],
        ["genus", "samples", "cold", "temperate", "unknown"],
    )


def node_habitat_fn(tips: dict[str, str], pastml_states: dict[str, set[str]]):
    def node_habitat(label: str) -> str:
        if label in tips:
            return tips[label] if tips[label] in {"cold", "temperate"} else "unknown"
        return habitat_label(pastml_states.get(label, set()))

    return node_habitat


def remap_edges(src: Path, dst: Path, node_habitat) -> tuple[int, int]:
    rows_out: list[dict[str, str]] = []
    changed = 0
    with src.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            dh = node_habitat(row["donor"])
            rh = node_habitat(row["recipient"])
            if dh != row["donor_habitat"] or rh != row["recipient_habitat"]:
                changed += 1
            new = dict(row)
            new["donor_habitat"] = dh
            new["recipient_habitat"] = rh
            rows_out.append(new)
    write_tsv(dst, rows_out)
    return len(rows_out), changed


def aggregate_habitat(edge_path: Path) -> list[dict]:
    hab_agg: dict[tuple[str, str], dict] = {}
    fam_sets: dict[tuple[str, str], set[str]] = defaultdict(set)
    with edge_path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            key = (row["donor_habitat"], row["recipient_habitat"])
            cell = hab_agg.setdefault(key, {"expected_transfers": 0.0, "edge_records": 0})
            cell["expected_transfers"] += float(row["expected_transfers"])
            cell["edge_records"] += 1
            fam_sets[key].add(row["family"])
    rows = []
    for (dh, rh), cell in sorted(hab_agg.items(), key=lambda kv: -kv[1]["expected_transfers"]):
        rows.append(
            {
                "donor_habitat": dh,
                "recipient_habitat": rh,
                "expected_transfers": round(cell["expected_transfers"], 1),
                "edge_records": cell["edge_records"],
                "families": len(fam_sets[(dh, rh)]),
            }
        )
    return rows


def aggregate_genus_habitat(edge_path: Path) -> list[dict]:
    agg: dict[tuple[str, str, str, str], dict] = {}
    fams: dict[tuple[str, str, str, str], set[str]] = defaultdict(set)
    with edge_path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            key = (
                row["donor_genus_scope"],
                row["recipient_genus_scope"],
                row["donor_habitat"],
                row["recipient_habitat"],
            )
            cell = agg.setdefault(key, {"expected_transfers": 0.0, "edge_records": 0})
            cell["expected_transfers"] += float(row["expected_transfers"])
            cell["edge_records"] += 1
            fams[key].add(row["family"])
    rows = []
    for key, cell in sorted(agg.items(), key=lambda kv: -kv[1]["expected_transfers"]):
        dg, rg, dh, rh = key
        rows.append(
            {
                "donor_genus_scope": dg,
                "recipient_genus_scope": rg,
                "donor_habitat": dh,
                "recipient_habitat": rh,
                "expected_transfers": round(cell["expected_transfers"], 1),
                "edge_records": cell["edge_records"],
                "families": len(fams[key]),
            }
        )
    return rows


def between_genus_cross(gh_rows: list[dict]) -> list[dict]:
    out = []
    for row in gh_rows:
        dg, rg = row["donor_genus_scope"], row["recipient_genus_scope"]
        dh, rh = row["donor_habitat"], row["recipient_habitat"]
        if (
            dg in GROUPS
            and rg in GROUPS
            and dg != rg
            and dh in {"cold", "temperate"}
            and rh in {"cold", "temperate"}
            and dh != rh
        ):
            out.append(
                {
                    "donor_genus_scope": dg,
                    "recipient_genus_scope": rg,
                    "donor_habitat": dh,
                    "recipient_habitat": rh,
                    "expected_transfers": row["expected_transfers"],
                    "n_edges": row["edge_records"],
                    "n_families": row["families"],
                }
            )
    return out


def theme_rows_from_edges(
    edge_path: Path,
    *,
    tip_ids: set[str] | None,
    tip_tip_only: bool,
) -> list[dict]:
    same: Counter[str] = Counter()
    cross: Counter[str] = Counter()
    a2c: Counter[str] = Counter()
    with edge_path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if tip_tip_only:
                assert tip_ids is not None
                if row["donor"] not in tip_ids or row["recipient"] not in tip_ids:
                    continue
            dg, rg = row["donor_genus_scope"], row["recipient_genus_scope"]
            if dg not in GROUPS or rg not in GROUPS or dg == rg:
                continue
            dh, rh = row["donor_habitat"], row["recipient_habitat"]
            if dh not in {"cold", "temperate"} or rh not in {"cold", "temperate"}:
                continue
            weight = float(row["expected_transfers"])
            for theme in theme_of(row.get("annotation", "")):
                (cross if dh != rh else same)[theme] += weight
                if (
                    dg == "Colwellia_A"
                    and rg == "Colwellia"
                    and dh == "cold"
                    and rh == "temperate"
                ):
                    a2c[theme] += weight
    themes = sorted(set(same) | set(cross) | set(a2c))
    rows = [
        {
            "theme": theme,
            "expected_same_habitat": round(same[theme], 1),
            "expected_cross_habitat": round(cross[theme], 1),
            "expected_A_cold_to_Col_temp": round(a2c[theme], 1),
        }
        for theme in themes
    ]
    rows.sort(key=lambda r: -r["expected_A_cold_to_Col_temp"])
    return rows


def update_branch_event_summary(tips: dict[str, str], pastml_states: dict[str, set[str]]) -> None:
    rows = read_tsv(OLD / "fig6_inputs/branch_event_summary.tsv")
    for row in rows:
        label = row["species_label"]
        if label in tips:
            hab = tips[label]
            row["habitat_call"] = hab
            row["habitat_states"] = hab
        else:
            states = sorted(s for s in pastml_states.get(label, set()) if s in {"cold", "temperate"})
            row["habitat_call"] = habitat_label(set(states))
            row["habitat_states"] = "/".join(states) if states else "unknown"
    write_tsv(HERE / "fig6_inputs/branch_event_summary.tsv", rows)
    write_tsv(HERE / "summary_full/branch_event_summary.tsv", rows)


def write_reconciliation_summary(
    tips: dict[str, str],
    hab_rows: list[dict],
    n_edges: int,
    pastml_params: dict[str, str],
    root_pp: dict[str, float],
) -> None:
    old_sum = json.loads((OLD / "summary_full/reconciliation_summary.json").read_text())
    genus_sample = read_tsv(HERE / "summary_full/genus_sample_summary.tsv")
    summary = {
        "label": "full_envclass_66_47",
        "families_summarized": old_sum.get("families_summarized"),
        "transfer_edges": n_edges,
        "event_totals": old_sum.get("event_totals"),
        "genus_sample_summary": [
            {
                "genus": r["genus"],
                "samples": int(r["samples"]),
                "cold": int(r["cold"]),
                "temperate": int(r["temperate"]),
                "unknown": int(r["unknown"]),
            }
            for r in genus_sample
        ],
        "habitat_transfer_summary": [
            {
                **r,
                "expected_transfers": float(r["expected_transfers"]),
                "edge_records": int(r["edge_records"]),
                "families": int(r["families"]),
            }
            for r in hab_rows
        ],
        "pastml": {
            "method": "MPPA",
            "model": "F81",
            "version": pastml_params.get("pastml_version", "1.9.50"),
            "tip_labels": "66_cold_47_temperate",
            "root_marginal": root_pp,
            "num_unresolved_nodes": int(float(pastml_params["num_unresolved_nodes"])),
            "flipped_tip_vs_65_48": "GCF_000764225 temperate->cold",
            "n_tips": len(tips),
        },
        "theme_table_note": {
            "figure_facing": "fig6_inputs/hgt_theme_same_vs_cross_habitat.tsv = ge0.5 × tip–tip × between-genus",
            "background": "summary_full/hgt_theme_all_between_genus.tsv = ALL edges × between-genus",
        },
        "notes": [
            "AleRax UndatedDTL family events not re-run; only tip/ACR habitat labels remapped.",
            "PastML re-run on Table S1 66/47 tip labels.",
            "Built by build_envclass_summary.py",
        ],
    }
    (HERE / "summary_full/reconciliation_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--source-detail",
        type=Path,
        default=DEFAULT_SOURCE,
        help="Table with tree_tip + env_class_master (66/47)",
    )
    args = parser.parse_args()

    for required in (
        HERE / "pastml_ancestral_states.tsv",
        HERE / "pastml_marginal_probabilities.tsv",
        HERE / "pastml_work/params.character_env_class.method_MPPA.model_F81.tab",
        EDGES_ALL,
        EDGES_GE,
        OLD / "fig6_inputs/branch_event_summary.tsv",
        OLD / "fig6_inputs/annotations_env.tsv",
        OLD / "genome_mapping.tsv",
    ):
        if not required.exists():
            raise SystemExit(f"missing required input: {required}")

    tips = load_tips(args.source_detail)
    ensure_tip_tables(tips)

    pastml_states: dict[str, set[str]] = defaultdict(set)
    for row in read_tsv(HERE / "pastml_ancestral_states.tsv"):
        pastml_states[row["node"]].add(row["env_class"])
    node_habitat = node_habitat_fn(tips, pastml_states)

    # Keep tree + PastML copies in fig6_inputs in sync
    tree = HERE / "species_tree_113_labeled.nwk"
    if tree.exists():
        shutil.copy(tree, HERE / "fig6_inputs/species_tree_from_pastml.nwk")
    shutil.copy(HERE / "pastml_ancestral_states.tsv", HERE / "fig6_inputs/pastml_ancestral_states.tsv")
    shutil.copy(
        HERE / "pastml_marginal_probabilities.tsv",
        HERE / "fig6_inputs/pastml_marginal_probabilities.tsv",
    )
    shutil.copy(HERE / "pastml_ancestral_states.tsv", HERE / "summary_full/pastml_ancestral_states.tsv")

    n_all, ch_all = remap_edges(
        EDGES_ALL, HERE / "summary_full/transfer_edges_relabeled.tsv", node_habitat
    )
    n_ge, ch_ge = remap_edges(
        EDGES_GE, HERE / "fig6_inputs/transfer_edges_ge_0.5_relabeled.tsv", node_habitat
    )
    print(f"remapped all edges: {n_all} (habitat-changed rows {ch_all})")
    print(f"remapped ge0.5 edges: {n_ge} (habitat-changed rows {ch_ge})")

    hab_rows = aggregate_habitat(HERE / "summary_full/transfer_edges_relabeled.tsv")
    write_tsv(HERE / "summary_full/habitat_transfer_summary.tsv", hab_rows)

    gh_rows = aggregate_genus_habitat(HERE / "summary_full/transfer_edges_relabeled.tsv")
    write_tsv(HERE / "summary_full/genus_habitat_transfer_summary.tsv", gh_rows)

    bg_rows = between_genus_cross(gh_rows)
    write_tsv(HERE / "summary_full/between_genus_cross_habitat_direction_summary.tsv", bg_rows)
    write_tsv(HERE / "fig6_inputs/between_genus_cross_habitat_direction_summary.tsv", bg_rows)

    tip_ids = set(tips)
    theme_fig = theme_rows_from_edges(
        HERE / "fig6_inputs/transfer_edges_ge_0.5_relabeled.tsv",
        tip_ids=tip_ids,
        tip_tip_only=True,
    )
    theme_all = theme_rows_from_edges(
        HERE / "summary_full/transfer_edges_relabeled.tsv",
        tip_ids=None,
        tip_tip_only=False,
    )
    # Figure-facing table (both folders identical)
    write_tsv(HERE / "fig6_inputs/hgt_theme_same_vs_cross_habitat.tsv", theme_fig)
    write_tsv(HERE / "summary_full/hgt_theme_same_vs_cross_habitat.tsv", theme_fig)
    write_tsv(HERE / "summary_full/hgt_theme_all_between_genus.tsv", theme_all)
    print("figure theme membrane:", next(r for r in theme_fig if r["theme"] == "membrane_transport"))
    print("all-edge theme membrane:", next(r for r in theme_all if r["theme"] == "membrane_transport"))

    update_branch_event_summary(tips, pastml_states)

    params = {
        r["parameter"]: r["value"]
        for r in read_tsv(HERE / "pastml_work/params.character_env_class.method_MPPA.model_F81.tab")
    }
    pp = {r["node"]: r for r in read_tsv(HERE / "pastml_marginal_probabilities.tsv")}
    root_pp = {
        "cold": float(pp["N0001"]["cold"]),
        "temperate": float(pp["N0001"]["temperate"]),
    }
    write_reconciliation_summary(tips, hab_rows, n_all, params, root_pp)

    # tip QC on ge0.5
    mismatch = 0
    with (HERE / "fig6_inputs/transfer_edges_ge_0.5_relabeled.tsv").open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["donor"] in tips and row["donor_habitat"] != tips[row["donor"]]:
                mismatch += 1
            if row["recipient"] in tips and row["recipient_habitat"] != tips[row["recipient"]]:
                mismatch += 1
    if mismatch:
        raise SystemExit(f"tip habitat mismatches on ge0.5 edges: {mismatch}")
    print("tip habitat mismatches on ge0.5 edges: 0")
    print("DONE — next: python3 verify_key_numbers.py")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
