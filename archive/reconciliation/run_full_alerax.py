#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import json
import shlex
import subprocess
import time
from pathlib import Path


def nonempty(path: Path) -> bool:
    return path.is_file() and path.stat().st_size > 0


def run_logged(command: list[str], log_path: Path) -> None:
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with log_path.open("a", encoding="utf-8") as log_handle:
        log_handle.write(f"\n[{time.strftime('%Y-%m-%d %H:%M:%S')}] {shlex.join(command)}\n")
        log_handle.flush()
        subprocess.run(command, stdout=log_handle, stderr=subprocess.STDOUT, check=True)


def main() -> None:
    parser = argparse.ArgumentParser(description="Run AleRax after the full gene-tree stage.")
    parser.add_argument("--project-root", type=Path, required=True)
    parser.add_argument("--ranks", type=int, default=8)
    parser.add_argument("--gene-tree-samples", type=int, default=100)
    parser.add_argument("--allow-missing", action="store_true")
    parser.add_argument("--memory-savings", action="store_true")
    parser.add_argument("--reuse-ccp", action="store_true")
    args = parser.parse_args()
    if args.gene_tree_samples < 1:
        raise ValueError("gene-tree-samples must be positive")

    root = args.project_root.resolve()
    results = root / "results"
    work = root / "work"
    selection_file = results / "full_family_selection.tsv"
    tree_dir = work / "gene_tree_distributions_full"
    mapping_dir = work / "mappings_full"
    families_path = work / "alerax_families_full.txt"
    missing_path = results / "full_missing_gene_trees.tsv"
    alerax_prefix = results / "alerax_full"
    alerax_log = root / "logs" / "alerax_full.log"
    sentinel = alerax_prefix / "reconciliations" / "totalSpeciesEventCounts.txt"

    with selection_file.open(encoding="utf-8", newline="") as handle:
        families = [row["family"] for row in csv.DictReader(handle, delimiter="\t")]

    successful: list[tuple[str, Path, Path]] = []
    missing: list[list[str]] = []
    for family in families:
        mapping = mapping_dir / f"{family}.link"
        metadata_path = tree_dir / f"{family}.fullrun.json"
        metadata: dict[str, object] = {}
        if nonempty(metadata_path):
            try:
                metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
            except (OSError, ValueError, TypeError):
                metadata = {}
        gene_tree = Path(str(metadata.get("gene_tree_distribution", "")))
        reasons: list[str] = []
        if not metadata:
            reasons.append("missing_run_metadata")
        if not nonempty(gene_tree):
            reasons.append("missing_gene_tree")
        if not nonempty(mapping):
            reasons.append("missing_mapping")
        if reasons:
            missing.append([family, ",".join(reasons)])
        else:
            successful.append((family, gene_tree, mapping))

    with missing_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["family", "reason"])
        writer.writerows(missing)
    with families_path.open("w", encoding="utf-8") as handle:
        handle.write("[FAMILIES]\n")
        for family, gene_tree, mapping in successful:
            handle.write(f"- {family}\n")
            handle.write(f"gene_tree = {gene_tree}\n")
            handle.write(f"mapping = {mapping}\n")

    if missing and not args.allow_missing:
        raise RuntimeError(
            f"{len(missing)} families lack completed inputs; see {missing_path}. "
            "Rerun run_full_gene_trees.py, or explicitly use --allow-missing."
        )
    if not successful:
        raise RuntimeError("No completed gene families are available for AleRax")

    ranks = min(args.ranks, len(successful))
    summary = {
        "selected_families": len(families),
        "reconciled_families": len(successful),
        "missing_families": len(missing),
        "alerax_ranks": ranks,
        "gene_tree_samples": args.gene_tree_samples,
        "alerax_prefix": str(alerax_prefix),
        "alerax_complete": True,
        "memory_savings": args.memory_savings,
        "reused_ccp_cache": args.reuse_ccp,
    }
    if nonempty(sentinel):
        (results / "pipeline_summary_full.json").write_text(
            json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
        )
        print(json.dumps(summary, indent=2, ensure_ascii=False))
        return

    command = [
        "mpirun",
        "-np",
        str(ranks),
        "alerax",
        "-f",
        str(families_path),
        "-s",
        str(work / "species_tree_113_labeled.nwk"),
        "-p",
        str(alerax_prefix),
        "-r",
        "UndatedDTL",
        "--gene-tree-rooting",
        "MAD",
        "--species-tree-search",
        "SKIP",
        "--fraction-missing-file",
        str(work / "fraction_missing.tsv"),
        "--seed",
        "20260929",
        "--gene-tree-samples",
        str(args.gene_tree_samples),
    ]
    if args.memory_savings:
        command.append("--memory-savings")
    if args.reuse_ccp:
        command.append("--reuse-ccp")
    run_logged(command, alerax_log)
    if not nonempty(sentinel):
        raise RuntimeError(f"AleRax did not create completion output: {sentinel}")

    (results / "pipeline_summary_full.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
