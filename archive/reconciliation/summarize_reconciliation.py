#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path

from Bio import Phylo


EVENT_FIELDS = [
    "speciations",
    "duplications",
    "losses",
    "transfers",
    "presence",
    "origination",
    "copies",
    "singletons",
    "transfers_to",
]


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_event_table(path: Path) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, skipinitialspace=True)
        for raw in reader:
            row: dict[str, object] = {"species_label": raw["species_label"].strip()}
            for field in EVENT_FIELDS:
                row[field] = float(raw[field])
            rows.append(row)
    return rows


def write_tsv(path: Path, fieldnames: list[str], rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def habitat_label(states: set[str]) -> str:
    clean = {state for state in states if state in {"cold", "temperate"}}
    if len(clean) == 1:
        return next(iter(clean))
    if len(clean) > 1:
        return "ambiguous"
    return "unknown"


def genus_from_name(name: str) -> str:
    if name.startswith("Colwellia_A_"):
        return "Colwellia_A"
    genus = name.split("_", 1)[0]
    return genus if genus else "unknown"


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-root", type=Path, required=True)
    parser.add_argument("--label", default="pilot100")
    args = parser.parse_args()

    root = args.project_root.resolve()
    work = root / "work"
    results = root / "results"
    alerax_dir = results / f"alerax_{args.label}"
    reconciliation_dir = alerax_dir / "reconciliations"
    summaries_dir = reconciliation_dir / "summaries"
    output_dir = results / f"summary_{args.label}"
    output_dir.mkdir(parents=True, exist_ok=True)

    sentinel = reconciliation_dir / "totalSpeciesEventCounts.txt"
    if not sentinel.exists():
        raise FileNotFoundError(f"AleRax run is incomplete: {sentinel}")

    selection_path = results / (
        "full_family_selection.tsv" if args.label == "full" else "pilot_family_selection.tsv"
    )
    family_metadata = {row["family"]: row for row in read_tsv(selection_path)}
    genome_rows = read_tsv(results / "genome_mapping.tsv")
    tip_metadata: dict[str, dict[str, str]] = {}
    for row in genome_rows:
        tip_metadata[row["tree_tip"]] = {
            "habitat": row["env_class"] if row["env_class"] in {"cold", "temperate"} else "unknown",
            "genus": genus_from_name(row["matrix_name"]),
            "matrix_name": row["matrix_name"],
        }

    genus_sample_aggregate: dict[str, dict[str, int]] = {}
    for item in tip_metadata.values():
        genus = item["genus"]
        habitat = item["habitat"]
        cell = genus_sample_aggregate.setdefault(
            genus,
            {"samples": 0, "cold": 0, "temperate": 0, "unknown": 0},
        )
        cell["samples"] += 1
        cell[habitat] += 1
    genus_sample_rows = [
        {"genus": genus, **counts}
        for genus, counts in sorted(genus_sample_aggregate.items())
    ]
    write_tsv(
        output_dir / "genus_sample_summary.tsv",
        ["genus", "samples", "cold", "temperate", "unknown"],
        genus_sample_rows,
    )

    pastml_states: dict[str, set[str]] = defaultdict(set)
    for row in read_tsv(results / "pastml_ancestral_states.tsv"):
        pastml_states[row["node"]].add(row["env_class"])

    tree = Phylo.read(work / "species_tree_113_labeled.nwk", "newick")
    node_genus: dict[str, str] = {}
    for clade in tree.find_clades(order="preorder"):
        if not clade.name:
            continue
        descendant_genera = {
            tip_metadata[tip.name]["genus"]
            for tip in clade.get_terminals()
            if tip.name in tip_metadata
        }
        node_genus[clade.name] = (
            next(iter(descendant_genera)) if len(descendant_genera) == 1 else "mixed"
        )

    def node_habitat(label: str) -> str:
        if label in tip_metadata:
            return tip_metadata[label]["habitat"]
        return habitat_label(pastml_states.get(label, set()))

    def node_states(label: str) -> str:
        if label in tip_metadata:
            return tip_metadata[label]["habitat"]
        states = sorted(pastml_states.get(label, set()))
        return "|".join(states) if states else "unknown"

    total_events = read_event_table(sentinel)
    branch_rows: list[dict[str, object]] = []
    for row in total_events:
        label = str(row["species_label"])
        branch_rows.append(
            {
                "species_label": label,
                "genus_scope": node_genus.get(label, tip_metadata.get(label, {}).get("genus", "unknown")),
                "habitat_call": node_habitat(label),
                "habitat_states": node_states(label),
                **{field: row[field] for field in EVENT_FIELDS},
            }
        )
    write_tsv(
        output_dir / "branch_event_summary.tsv",
        ["species_label", "genus_scope", "habitat_call", "habitat_states", *EVENT_FIELDS],
        branch_rows,
    )

    genus_event_aggregate: dict[str, dict[str, float]] = {}
    for row in branch_rows:
        genus = str(row["genus_scope"])
        cell = genus_event_aggregate.setdefault(
            genus, {field: 0.0 for field in EVENT_FIELDS}
        )
        for field in EVENT_FIELDS:
            cell[field] += float(row[field])
    genus_event_rows = [
        {"genus_scope": genus, **values}
        for genus, values in sorted(genus_event_aggregate.items())
    ]
    write_tsv(
        output_dir / "genus_event_summary.tsv",
        ["genus_scope", *EVENT_FIELDS],
        genus_event_rows,
    )

    family_rows: list[dict[str, object]] = []
    family_genus_rows: list[dict[str, object]] = []
    transfer_rows: list[dict[str, object]] = []
    habitat_aggregate: dict[tuple[str, str], dict[str, object]] = {}
    genus_transfer_aggregate: dict[tuple[str, str], dict[str, object]] = {}
    genus_habitat_aggregate: dict[tuple[str, str, str, str], dict[str, object]] = {}
    for event_path in sorted(summaries_dir.glob("*_meanSpeciesEventCounts.txt")):
        family = event_path.name.removesuffix("_meanSpeciesEventCounts.txt")
        event_rows = read_event_table(event_path)
        totals = {field: sum(float(row[field]) for row in event_rows) for field in EVENT_FIELDS}
        meta = family_metadata.get(family, {})
        per_genus_events: dict[str, dict[str, float]] = {}
        for event_row in event_rows:
            label = str(event_row["species_label"])
            genus = node_genus.get(
                label, tip_metadata.get(label, {}).get("genus", "unknown")
            )
            cell = per_genus_events.setdefault(
                genus, {field: 0.0 for field in EVENT_FIELDS}
            )
            for field in EVENT_FIELDS:
                cell[field] += float(event_row[field])
        for genus, values in per_genus_events.items():
            family_genus_rows.append(
                {
                    "family": family,
                    "category": meta.get("category", "unknown"),
                    "annotation": meta.get("annotation", "unannotated"),
                    "genus_scope": genus,
                    **values,
                }
            )
        transfer_path = summaries_dir / f"{family}_meanTransfers.txt"
        family_transfer_weight = 0.0
        if transfer_path.exists():
            with transfer_path.open(encoding="utf-8") as handle:
                for line in handle:
                    fields = line.split()
                    if len(fields) != 3:
                        continue
                    donor, recipient, weight_text = fields
                    weight = float(weight_text)
                    family_transfer_weight += weight
                    donor_habitat = node_habitat(donor)
                    recipient_habitat = node_habitat(recipient)
                    donor_genus = node_genus.get(donor, tip_metadata.get(donor, {}).get("genus", "unknown"))
                    recipient_genus = node_genus.get(recipient, tip_metadata.get(recipient, {}).get("genus", "unknown"))
                    transfer_rows.append(
                        {
                            "family": family,
                            "category": meta.get("category", "unknown"),
                            "annotation": meta.get("annotation", "unannotated"),
                            "donor": donor,
                            "recipient": recipient,
                            "expected_transfers": weight,
                            "donor_habitat": donor_habitat,
                            "recipient_habitat": recipient_habitat,
                            "donor_genus_scope": donor_genus,
                            "recipient_genus_scope": recipient_genus,
                        }
                    )
                    key = (donor_habitat, recipient_habitat)
                    cell = habitat_aggregate.setdefault(
                        key,
                        {"expected_transfers": 0.0, "edge_records": 0, "families": set()},
                    )
                    cell["expected_transfers"] = float(cell["expected_transfers"]) + weight
                    cell["edge_records"] = int(cell["edge_records"]) + 1
                    cast_families = cell["families"]
                    assert isinstance(cast_families, set)
                    cast_families.add(family)

                    genus_key = (donor_genus, recipient_genus)
                    genus_cell = genus_transfer_aggregate.setdefault(
                        genus_key,
                        {"expected_transfers": 0.0, "edge_records": 0, "families": set()},
                    )
                    genus_cell["expected_transfers"] = (
                        float(genus_cell["expected_transfers"]) + weight
                    )
                    genus_cell["edge_records"] = int(genus_cell["edge_records"]) + 1
                    genus_families = genus_cell["families"]
                    assert isinstance(genus_families, set)
                    genus_families.add(family)

                    genus_habitat_key = (
                        donor_genus,
                        recipient_genus,
                        donor_habitat,
                        recipient_habitat,
                    )
                    genus_habitat_cell = genus_habitat_aggregate.setdefault(
                        genus_habitat_key,
                        {"expected_transfers": 0.0, "edge_records": 0, "families": set()},
                    )
                    genus_habitat_cell["expected_transfers"] = (
                        float(genus_habitat_cell["expected_transfers"]) + weight
                    )
                    genus_habitat_cell["edge_records"] = (
                        int(genus_habitat_cell["edge_records"]) + 1
                    )
                    genus_habitat_families = genus_habitat_cell["families"]
                    assert isinstance(genus_habitat_families, set)
                    genus_habitat_families.add(family)

        family_rows.append(
            {
                "family": family,
                "category": meta.get("category", "unknown"),
                "occupancy": meta.get("occupancy", ""),
                "total_genes": meta.get("total_genes", ""),
                "max_copy": meta.get("max_copy", ""),
                "annotation": meta.get("annotation", "unannotated"),
                "duplications": totals["duplications"],
                "losses": totals["losses"],
                "transfers": totals["transfers"],
                "transfer_pair_weight_sum": family_transfer_weight,
                "originations": totals["origination"],
            }
        )

    family_rows.sort(key=lambda row: (-float(row["transfers"]), str(row["family"])))
    family_genus_rows.sort(
        key=lambda row: (
            -float(row["transfers"]),
            str(row["family"]),
            str(row["genus_scope"]),
        )
    )
    transfer_rows.sort(key=lambda row: (-float(row["expected_transfers"]), str(row["family"])))
    write_tsv(
        output_dir / "family_event_summary.tsv",
        [
            "family",
            "category",
            "occupancy",
            "total_genes",
            "max_copy",
            "annotation",
            "duplications",
            "losses",
            "transfers",
            "transfer_pair_weight_sum",
            "originations",
        ],
        family_rows,
    )
    write_tsv(
        output_dir / "family_genus_event_summary.tsv",
        ["family", "category", "annotation", "genus_scope", *EVENT_FIELDS],
        family_genus_rows,
    )
    write_tsv(
        output_dir / "transfer_edges.tsv",
        [
            "family",
            "category",
            "annotation",
            "donor",
            "recipient",
            "expected_transfers",
            "donor_habitat",
            "recipient_habitat",
            "donor_genus_scope",
            "recipient_genus_scope",
        ],
        transfer_rows,
    )

    habitat_rows: list[dict[str, object]] = []
    for (donor, recipient), cell in sorted(
        habitat_aggregate.items(), key=lambda item: -float(item[1]["expected_transfers"])
    ):
        families = cell["families"]
        assert isinstance(families, set)
        habitat_rows.append(
            {
                "donor_habitat": donor,
                "recipient_habitat": recipient,
                "expected_transfers": round(float(cell["expected_transfers"]), 6),
                "edge_records": cell["edge_records"],
                "families": len(families),
            }
        )
    write_tsv(
        output_dir / "habitat_transfer_summary.tsv",
        ["donor_habitat", "recipient_habitat", "expected_transfers", "edge_records", "families"],
        habitat_rows,
    )

    genus_transfer_rows: list[dict[str, object]] = []
    for (donor, recipient), cell in sorted(
        genus_transfer_aggregate.items(),
        key=lambda item: -float(item[1]["expected_transfers"]),
    ):
        families = cell["families"]
        assert isinstance(families, set)
        genus_transfer_rows.append(
            {
                "donor_genus_scope": donor,
                "recipient_genus_scope": recipient,
                "expected_transfers": round(float(cell["expected_transfers"]), 6),
                "edge_records": cell["edge_records"],
                "families": len(families),
                "transfer_class": "within_genus" if donor == recipient else "between_genera",
            }
        )
    write_tsv(
        output_dir / "genus_transfer_matrix.tsv",
        [
            "donor_genus_scope",
            "recipient_genus_scope",
            "expected_transfers",
            "edge_records",
            "families",
            "transfer_class",
        ],
        genus_transfer_rows,
    )

    genus_habitat_rows: list[dict[str, object]] = []
    for (donor_genus, recipient_genus, donor_habitat, recipient_habitat), cell in sorted(
        genus_habitat_aggregate.items(),
        key=lambda item: -float(item[1]["expected_transfers"]),
    ):
        families = cell["families"]
        assert isinstance(families, set)
        genus_habitat_rows.append(
            {
                "donor_genus_scope": donor_genus,
                "recipient_genus_scope": recipient_genus,
                "donor_habitat": donor_habitat,
                "recipient_habitat": recipient_habitat,
                "expected_transfers": round(float(cell["expected_transfers"]), 6),
                "edge_records": cell["edge_records"],
                "families": len(families),
            }
        )
    write_tsv(
        output_dir / "genus_habitat_transfer_summary.tsv",
        [
            "donor_genus_scope",
            "recipient_genus_scope",
            "donor_habitat",
            "recipient_habitat",
            "expected_transfers",
            "edge_records",
            "families",
        ],
        genus_habitat_rows,
    )

    event_totals = {
        "duplications": sum(float(row["duplications"]) for row in family_rows),
        "losses": sum(float(row["losses"]) for row in family_rows),
        "transfers": sum(float(row["transfers"]) for row in family_rows),
        "originations": sum(float(row["originations"]) for row in family_rows),
    }
    summary = {
        "label": args.label,
        "families_summarized": len(family_rows),
        "transfer_edges": len(transfer_rows),
        "event_totals": event_totals,
        "top_transfer_families": family_rows[:10],
        "habitat_transfer_summary": habitat_rows,
        "genus_sample_summary": genus_sample_rows,
        "genus_event_summary": genus_event_rows,
        "genus_transfer_summary": genus_transfer_rows,
    }
    (output_dir / "reconciliation_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
