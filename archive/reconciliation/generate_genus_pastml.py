#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import json
import subprocess
from collections import Counter
from pathlib import Path

from Bio import Phylo


GROUPS = {"Colwellia", "Colwellia_A", "Cognaticolwellia", "Pseudocolwellia"}


def group_from_name(name: str) -> str:
    if name.startswith("Colwellia_A_"):
        return "Colwellia_A"
    return name.split("_", 1)[0]


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate a four-group PastML HTML species tree.")
    parser.add_argument("--project-root", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()

    root = args.project_root.resolve()
    mapping_path = root / "results" / "genome_mapping.tsv"
    tree_path = root / "work" / "species_tree_113_labeled.nwk"
    report_dir = root / "results" / "final_report_full"
    work_dir = root / "results" / "pastml_genus_work"
    metadata_path = root / "work" / "pastml_genus_metadata.tsv"
    states_path = report_dir / "species_tree_four_groups_ancestral_states.tsv"
    html_path = report_dir / "species_tree_four_groups.html"
    compressed_path = report_dir / "species_tree_four_groups_compressed.html"
    summary_path = report_dir / "species_tree_four_groups_summary.json"

    report_dir.mkdir(parents=True, exist_ok=True)
    work_dir.mkdir(parents=True, exist_ok=True)

    with mapping_path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))

    labels: dict[str, str] = {}
    for row in rows:
        tip = row["tree_tip"]
        group = group_from_name(row["matrix_name"])
        if group not in GROUPS:
            raise ValueError(f"Unexpected phylogenetic group for {tip}: {group}")
        if tip in labels:
            raise ValueError(f"Duplicate tree tip in genome mapping: {tip}")
        labels[tip] = group

    tree = Phylo.read(tree_path, "newick")
    tree_tips = {tip.name for tip in tree.get_terminals()}
    mapping_tips = set(labels)
    if tree_tips != mapping_tips:
        missing = sorted(tree_tips - mapping_tips)
        extra = sorted(mapping_tips - tree_tips)
        raise ValueError(f"Tree/mapping mismatch: missing={missing}, extra={extra}")

    with metadata_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["id", "phylogenetic_group"])
        for tip in sorted(labels):
            writer.writerow([tip, labels[tip]])

    command = [
        "pastml",
        "-t",
        str(tree_path),
        "-d",
        str(metadata_path),
        "-c",
        "phylogenetic_group",
        "--prediction_method",
        "MPPA",
        "-m",
        "F81",
        "-o",
        str(states_path),
        "--work_dir",
        str(work_dir),
        "--html",
        str(html_path),
        "--html_compressed",
        str(compressed_path),
        "--offline",
        "--threads",
        str(args.threads),
        "-v",
    ]
    subprocess.run(command, check=True)

    counts = Counter(labels.values())
    summary = {
        "tree_tips": len(tree_tips),
        "groups": {group: counts[group] for group in sorted(GROUPS)},
        "metadata": str(metadata_path),
        "ancestral_states": str(states_path),
        "html": str(html_path),
        "html_compressed": str(compressed_path),
    }
    summary_path.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
