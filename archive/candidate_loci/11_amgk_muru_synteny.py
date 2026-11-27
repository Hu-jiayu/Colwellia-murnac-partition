#!/usr/bin/env python3
"""Test whether AmgK and MurU are neighboring CDS, and whether MurQ genomes
still contain an AmgK-like protein.
"""
from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path

from Bio import SeqIO
from Bio.Align import PairwiseAligner

ROOT = Path(__file__).resolve().parents[2]
MATRIX = ROOT / "data/Shiny_app-clowellia/input/MEGAMATRIX_renamed.txt"
FASTA = ROOT / "data/Shiny_app-clowellia/input/combined_proteins.fasta"
PFAM = ROOT / "data/Shiny_app-clowellia/result/pfam_out/PFAM_annotation.txt"
OUT = ROOT / "result/03_属间比较统计表"

AMGK = "cluster_002170"
MURU = "cluster_002149"
MUPP = "cluster_002550"
MURQ = "cluster_001634"
TARGETS = {AMGK, MURU, MUPP, MURQ}


def genus_of(genome: str) -> str:
    if genome.startswith("Colwellia_a_") or genome.startswith("Colwellia_A"):
        return "Colwellia_A"
    if genome.startswith("Cognaticolwellia"):
        return "Cognaticolwellia"
    if genome.startswith("Pseudocolwellia"):
        return "Pseudocolwellia"
    if genome.startswith("Colwellia"):
        return "Colwellia"
    return "Unknown"


def gene_no(gene_id: str) -> int:
    return int(gene_id.rsplit("|", 1)[1])


def genome_of(gene_id: str) -> str:
    return gene_id.rsplit("|", 1)[0]


def load_annotations():
    gene_ann: dict[str, tuple[str, str, str]] = {}
    members: dict[str, list[str]] = {k: [] for k in TARGETS}
    with MATRIX.open(newline="") as handle:
        reader = csv.reader(handle, delimiter=" ", quotechar='"')
        header = next(reader)
        idx = {name: i for i, name in enumerate(header)}
        for row in reader:
            cid = row[0]
            prokka = row[idx["prokkadescription"]]
            pfam = row[idx["pfamid"]]
            genes = [g for g in row[idx["descriptions"]].split(",") if "|" in g]
            if cid in TARGETS:
                members[cid] = genes
            # Keep annotations for genes in genomes that carry one of the four enzymes.
            # Filled after a second pass once genome keys are known.
            for gene in genes:
                gene_ann[gene] = (cid, prokka, pfam)
    return gene_ann, members


def closest(anchor: str, others: list[str]) -> tuple[str, int] | None:
    if not others:
        return None
    best = min(others, key=lambda gene: abs(gene_no(gene) - gene_no(anchor)))
    return best, gene_no(best) - gene_no(anchor)


def kmer_set(seq: str, k: int = 4) -> set[str]:
    return {seq[i : i + k] for i in range(len(seq) - k + 1)} if len(seq) >= k else set()


def containment(seq: str, universe: set[str], k: int = 4) -> float:
    kmers = kmer_set(seq, k)
    if not kmers:
        return 0.0
    return len(kmers & universe) / len(kmers)


def local_identity(aligner: PairwiseAligner, query: str, target: str) -> tuple[int, int, float]:
    alignment = aligner.align(query, target)[0]
    counts = alignment.counts()
    identities = int(counts.identities)
    aligned = int(counts.identities + counts.mismatches)
    identity = identities / aligned if aligned else 0.0
    return identities, aligned, identity


def main() -> None:
    gene_ann, members = load_annotations()
    by_genome: dict[str, dict[str, list[str]]] = defaultdict(lambda: defaultdict(list))
    for cid, genes in members.items():
        for gene in genes:
            by_genome[genome_of(gene)][cid].append(gene)

    rows = []
    windows = []
    for genome, clusters in sorted(by_genome.items()):
        amgk = clusters.get(AMGK, [])
        muru = clusters.get(MURU, [])
        mupp = clusters.get(MUPP, [])
        murq = clusters.get(MURQ, [])
        pair = None
        if amgk:
            # One AmgK per genome in this matrix. Use the first if a future duplicate appears.
            pair = closest(amgk[0], muru)
        elif muru:
            pair = None
        mupp_pair = closest(amgk[0], mupp) if amgk else None
        offset = pair[1] if pair else None
        rows.append(
            {
                "genome": genome,
                "genus": genus_of(genome),
                "n_AmgK": len(amgk),
                "n_MurU": len(muru),
                "n_MupP": len(mupp),
                "n_MurQ": len(murq),
                "AmgK": amgk[0] if amgk else "",
                "MurU_nearest": pair[0] if pair else "",
                "AmgK_to_MurU_cds_offset": "" if offset is None else offset,
                "AmgK_MurU_adjacent": "yes" if offset is not None and abs(offset) == 1 else "no",
                "order": (
                    "AmgK then MurU" if offset == 1 else "MurU then AmgK" if offset == -1 else ""
                ),
                "MupP_nearest": mupp_pair[0] if mupp_pair else "",
                "AmgK_to_MupP_cds_offset": "" if mupp_pair is None else mupp_pair[1],
            }
        )
        if amgk:
            anchor_no = gene_no(amgk[0])
            prefix = genome + "|"
            neighbors = []
            for gene, (cid, prokka, pfam) in gene_ann.items():
                if not gene.startswith(prefix):
                    continue
                diff = gene_no(gene) - anchor_no
                if abs(diff) <= 4:
                    neighbors.append((diff, gene, cid, prokka, pfam))
            for diff, gene, cid, prokka, pfam in sorted(neighbors):
                windows.append(
                    {
                        "genome": genome,
                        "genus": genus_of(genome),
                        "cds_offset_from_AmgK": diff,
                        "gene": gene,
                        "cluster": cid,
                        "prokkadescription": prokka,
                        "pfamid": pfam,
                    }
                )

    OUT.mkdir(parents=True, exist_ok=True)
    row_fields = list(rows[0].keys())
    with (OUT / "amgk_muru_neighborhood.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=row_fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    win_fields = list(windows[0].keys()) if windows else []
    with (OUT / "amgk_neighbor_window.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=win_fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(windows)

    # Sequence test: AmgK k-mers versus every Colwellia protein, plus controls.
    amgk_ids = set(members[AMGK])
    murq_ids = set(members[MURQ])
    colwellia_pf01636 = []
    with PFAM.open() as handle:
        for line in handle:
            if line.startswith("#") or "PF01636" not in line:
                continue
            protein = line.split()[0]
            if genus_of(genome_of(protein)) == "Colwellia":
                colwellia_pf01636.append(protein)
    needed = set(amgk_ids) | set(murq_ids) | set(colwellia_pf01636)
    seqs: dict[str, str] = {}
    colwellia_seqs: list[tuple[str, str]] = []
    for record in SeqIO.parse(FASTA, "fasta"):
        if record.id in needed:
            seqs[record.id] = str(record.seq)
        elif genus_of(genome_of(record.id)) == "Colwellia":
            colwellia_seqs.append((record.id, str(record.seq)))

    amgk_universe: set[str] = set()
    for gene in amgk_ids:
        amgk_universe |= kmer_set(seqs[gene])

    scored = [(containment(seq, amgk_universe), gene, seq) for gene, seq in colwellia_seqs]
    scored.sort(reverse=True)
    top = scored[:25]

    aligner = PairwiseAligner()
    aligner.mode = "local"
    aligner.match_score = 1
    aligner.mismatch_score = -1
    aligner.open_gap_score = -2
    aligner.extend_gap_score = -0.5

    amgk_rep = sorted(amgk_ids)[0]
    murq_rep = sorted(murq_ids)[0]
    # A second AmgK from another genus, as the positive control.
    amgk_other = next(gene for gene in sorted(amgk_ids) if genus_of(genome_of(gene)) != genus_of(genome_of(amgk_rep)))

    comparisons = []

    def add_comparison(kind: str, query: str, target: str) -> None:
        identities, aligned, identity = local_identity(aligner, seqs[query], seqs[target])
        comparisons.append(
            {
                "kind": kind,
                "query": query,
                "query_genus": genus_of(genome_of(query)),
                "query_length": len(seqs[query]),
                "target": target,
                "target_length": len(seqs[target]),
                "local_identities": identities,
                "local_aligned_columns": aligned,
                "local_identity": f"{identity:.3f}",
                "kmer4_containment_in_AmgK": f"{containment(seqs[target], amgk_universe):.3f}",
            }
        )

    add_comparison("AmgK_vs_AmgK_positive_control", amgk_rep, amgk_other)
    add_comparison("MurQ_vs_AmgK", murq_rep, amgk_rep)
    for gene in colwellia_pf01636:
        if gene in seqs:
            add_comparison("Colwellia_PF01636_vs_AmgK", amgk_rep, gene)
    for score, gene, seq in top:
        seqs[gene] = seq
        add_comparison("Colwellia_top_kmer_vs_AmgK", amgk_rep, gene)

    with (OUT / "amgk_sequence_vs_colwellia.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(comparisons[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(comparisons)

    adjacent = [r for r in rows if r["AmgK_MurU_adjacent"] == "yes"]
    amgk_rows = [r for r in rows if r["n_AmgK"]]
    print(f"genomes_with_AmgK {len(amgk_rows)}")
    print(f"AmgK_MurU_adjacent {len(adjacent)}")
    print("offset_counts")
    from collections import Counter
    print(Counter(str(r["AmgK_to_MurU_cds_offset"]) for r in amgk_rows))
    print("mupp_offset_abs_median_like")
    mupp_off = [abs(int(r["AmgK_to_MupP_cds_offset"])) for r in amgk_rows if r["AmgK_to_MupP_cds_offset"] != ""]
    print(sorted(mupp_off)[:8], "...", sorted(mupp_off)[-3:], "n", len(mupp_off))
    print("colwellia_with_MurU_only")
    for r in rows:
        if r["genus"] == "Colwellia" and r["n_MurU"] and not r["n_AmgK"]:
            print(r["genome"], r["MurU_nearest"] or r["n_MurU"], "MurQ", r["n_MurQ"])
    print("top_kmer", [(round(s, 3), g) for s, g, _ in top[:8]])
    print("amgk_self_containment", round(containment(seqs[amgk_rep], amgk_universe), 3))
    print("murq_containment", round(containment(seqs[murq_rep], amgk_universe), 3))
    print("comparisons", len(comparisons))
    for row in comparisons:
        if row["kind"] != "Colwellia_top_kmer_vs_AmgK" or float(row["local_identity"]) >= 0.3:
            print(row["kind"], row["target"], row["local_identity"], row["local_aligned_columns"], row["target_length"])


if __name__ == "__main__":
    main()
