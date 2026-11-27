#!/usr/bin/env python3
"""AmgK–MurU locus tracks (cyanophycin-style), plus MurQ singleton contrast.

Uses bacLIFE gene IDs from amgk_muru_neighborhood.tsv, maps proteins onto
pyrodigal GFF by exact translated-FFN match (DIAMOND fallback), then draws
adjacency stats and representative neighbourhoods.
"""
from __future__ import annotations

import csv
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

from Bio.Seq import Seq
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.gridspec import GridSpec
import numpy as np

ROOT = Path("/Users/hujiayu/Desktop/cursor/12_case_Colwellia")
BIN = Path("/Applications/TBtools-II.app/Contents/java/app/bin")
NEIGH = ROOT / "result/03_属间比较统计表/amgk_muru_neighborhood.tsv"
XMAP = ROOT / "06_table/baclife_x_to_genome.tsv"
TRAITS = ROOT / "result/03_属间比较统计表/followup_traits_per_genome.tsv"
FASTA = ROOT / "data/Shiny_app-clowellia/input/combined_proteins.fasta"
PROKKA = ROOT / "data/Shiny_app-clowellia/result/prokka_annotation.txt"
GFFD = ROOT / "data/07_gff"
FFND = ROOT / "data/07_ffn"
WORK = ROOT / "result/08_TBtools/amgk_muru_locus"
OUT_TAB = ROOT / "result/08_TBtools/tables"
OUT_FIG = ROOT / "figures/baclife_pub"
OUT_C8 = ROOT / "Colwellia_8/图件"

# Same genus colours as Fig. 3a / the Fig. 1 tree.
GENUS_COLOR = {
    "Cognaticolwellia": "#C9965E",
    "Colwellia_A": "#B87494",
    "Colwellia": "#5F9E8C",
    "Pseudocolwellia": "#8B84B8",
}
INK = "#2C2C2C"
MUTED = "#6E6E6E"
PANEL = "#FFFFFF"
AMGK = "#A9C4CE"
MURU = "#D4C6A8"
MURQ = "#C9B3B8"
OTHER = "#F3F3F3"
EDGE = "#C6C6C6"
WIN_BP = 9000


def setup_style() -> None:
    mpl.rcParams.update(
        {
            "figure.facecolor": "white",
            "axes.facecolor": PANEL,
            "savefig.facecolor": "white",
            "font.family": "sans-serif",
            "font.sans-serif": ["Helvetica Neue", "Arial", "DejaVu Sans"],
            "font.size": 9,
            "pdf.fonttype": 42,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.linewidth": 0.7,
            "axes.edgecolor": INK,
            "axes.labelcolor": INK,
            "xtick.color": INK,
            "ytick.color": INK,
            "legend.frameon": False,
        }
    )


def sample_from_fna(fna: str) -> str:
    name = Path(fna).name
    return name[: -len("_O.fna")] if name.endswith("_O.fna") else name.replace(".fna", "")


def load_xmap() -> dict[str, dict]:
    out = {}
    for row in csv.DictReader(XMAP.open(), delimiter="\t"):
        acc = row["genome"].split(".")[0]
        out[row["baclife_id"]] = {
            "accession": acc,
            "sample": sample_from_fna(row["fna"]),
        }
    return out


def load_traits() -> dict[str, dict]:
    return {r["sample"]: r for r in csv.DictReader(TRAITS.open(), delimiter="\t")}


def load_prokka() -> dict[str, str]:
    ann: dict[str, str] = {}
    with PROKKA.open() as fh:
        next(fh)
        for line in fh:
            parts = line.strip().split('" "')
            if len(parts) < 2:
                continue
            ann[parts[0].lstrip('"')] = parts[1].rstrip('"')
    return ann


def extract_proteins(wanted: set[str]) -> dict[str, str]:
    seqs: dict[str, str] = {}
    name = None
    chunks: list[str] = []
    with FASTA.open() as fh:
        for line in fh:
            if line.startswith(">"):
                if name in wanted:
                    seqs[name] = "".join(chunks)
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
        if name in wanted:
            seqs[name] = "".join(chunks)
    return seqs


def load_gff(acc: str) -> list[dict]:
    rows = []
    path = GFFD / f"{acc}.gff"
    if not path.exists():
        return rows
    for line in path.read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        cols = line.split("\t")
        if len(cols) < 9 or cols[2] != "CDS":
            continue
        attrs = dict(x.split("=", 1) for x in cols[8].strip().split(";") if "=" in x)
        gid = attrs.get("ID")
        if not gid:
            continue
        rows.append(
            {
                "chrom": cols[0],
                "id": gid,
                "start": int(cols[3]),
                "end": int(cols[4]),
                "strand": cols[6],
            }
        )
    return rows


def load_ffn_pep(acc: str) -> list[tuple[str, str]]:
    ffn = FFND / f"{acc}.ffn"
    recs: list[tuple[str, str]] = []
    if not ffn.exists():
        return recs
    name = None
    chunks: list[str] = []
    with ffn.open() as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    nt = "".join(chunks)
                    aa = str(Seq(nt).translate(table=11, to_stop=False)).rstrip("*").replace("*", "X")
                    recs.append((name, aa))
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
        if name:
            nt = "".join(chunks)
            aa = str(Seq(nt).translate(table=11, to_stop=False)).rstrip("*").replace("*", "X")
            recs.append((name, aa))
    return recs


def write_faa(path: Path, records: list[tuple[str, str]]) -> None:
    with path.open("w") as fh:
        for hid, seq in records:
            fh.write(f">{hid}\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i : i + 60] + "\n")


def diamond_map(query_faa: Path, subject_faa: Path, out: Path) -> dict[str, str]:
    db = subject_faa.with_suffix("")
    subprocess.run(
        [str(BIN / "diamond"), "makedb", "--in", str(subject_faa), "-d", str(db), "--quiet"],
        check=True,
    )
    subprocess.run(
        [
            str(BIN / "diamond"),
            "blastp",
            "-q",
            str(query_faa),
            "-d",
            str(db),
            "-o",
            str(out),
            "--outfmt",
            "6",
            "qseqid",
            "sseqid",
            "pident",
            "qcovhsp",
            "evalue",
            "bitscore",
            "--max-target-seqs",
            "1",
            "--evalue",
            "1e-5",
            "--threads",
            "2",
            "--quiet",
        ],
        check=True,
    )
    hits: dict[str, str] = {}
    if not out.exists() or out.stat().st_size == 0:
        return hits
    for line in out.read_text().splitlines():
        q, s, pident, qcov, *_ = line.split("\t")
        if float(pident) >= 70 and float(qcov) >= 70:
            hits[q.split("|", 1)[0]] = s
    return hits


def map_queries(
    queries: list[tuple[str, str]],
    pep: list[tuple[str, str]],
    gff: list[dict],
    gdir: Path,
) -> dict[str, dict]:
    """Map kind -> GFF record. Prefer exact AA; fall back to DIAMOND."""
    gff_by_id = {r["id"]: r for r in gff}
    pep_by_aa: dict[str, list[str]] = defaultdict(list)
    for gid, aa in pep:
        pep_by_aa[aa].append(gid)
        # tolerate trailing X vs stop
        pep_by_aa[aa.rstrip("X")].append(gid)

    hits: dict[str, dict] = {}
    missing: list[tuple[str, str]] = []
    for kind, aa in queries:
        aa2 = aa.rstrip("*").replace("*", "X")
        cands = pep_by_aa.get(aa2) or pep_by_aa.get(aa2.rstrip("X")) or []
        if cands:
            gid = cands[0]
            rec = gff_by_id.get(gid)
            if rec:
                hits[kind] = {**rec, "map_source": "exact"}
                continue
        missing.append((kind, aa2))

    if missing:
        gdir.mkdir(parents=True, exist_ok=True)
        qfa = gdir / "query.faa"
        sfa = gdir / "subject.faa"
        write_faa(qfa, [(f"{k}|q", s) for k, s in missing])
        write_faa(sfa, pep)
        dhits = diamond_map(qfa, sfa, gdir / "map.tsv")
        for kind, sid in dhits.items():
            rec = gff_by_id.get(sid)
            if rec:
                hits[kind] = {**rec, "map_source": "diamond"}
    return hits


def gene_arrow(ax, x0, x1, y, h, color, strand) -> None:
    x0, x1 = (x0, x1) if x0 < x1 else (x1, x0)
    w = x1 - x0
    head = min(0.35, max(0.12, w * 0.22))
    if strand == "+":
        xs = [x0, x1 - head, x1, x1 - head, x0]
        ys = [y - h / 2, y - h / 2, y, y + h / 2, y + h / 2]
    else:
        xs = [x1, x0 + head, x0, x0 + head, x1]
        ys = [y - h / 2, y - h / 2, y, y + h / 2, y + h / 2]
    ax.fill(xs, ys, facecolor=color, edgecolor=EDGE, lw=0.35, zorder=3)


def short_name(sample: str) -> str:
    parts = sample.split("_")
    # keep informative tail
    for i, p in enumerate(parts):
        if p.startswith(("GCF", "GCA", "NB", "PAMC", "BRX", "IC", "ACAM", "KCTC", "Bg", "MB", "DT")):
            return "_".join(parts[i:])[:18]
    return parts[-1][:18]


def load_neighbourhood_rows() -> list[dict]:
    return list(csv.DictReader(NEIGH.open(), delimiter="\t"))


def process_loci() -> tuple[list[dict], list[dict]]:
    xmap = load_xmap()
    traits = load_traits()
    neigh = load_neighbourhood_rows()

    wanted: set[str] = set()
    amgk_rows = []
    murq_rows = []
    for r in neigh:
        bac = r["genome"]
        meta = xmap.get(bac)
        if not meta:
            continue
        sample = meta["sample"]
        tr = traits.get(sample, {})
        genus = tr.get("genus") or r["genus"]
        env = tr.get("env", "unknown")
        if r["n_AmgK"] == "1" and r["AmgK"] and r["MurU_nearest"]:
            wanted.add(r["AmgK"])
            wanted.add(r["MurU_nearest"])
            amgk_rows.append(
                {
                    "baclife_id": bac,
                    "sample": sample,
                    "accession": meta["accession"],
                    "genus": genus,
                    "env": env,
                    "AmgK_id": r["AmgK"],
                    "MurU_id": r["MurU_nearest"],
                    "cds_offset": int(r["AmgK_to_MurU_cds_offset"]),
                    "adjacent_cds": r["AmgK_MurU_adjacent"] == "yes",
                    "order_index": r["order"],
                    "MupP_id": r["MupP_nearest"] or "",
                    "AmgK_to_MupP_cds_offset": r["AmgK_to_MupP_cds_offset"],
                }
            )
    # MurQ gene IDs from cluster member list (neighbourhood TSV has counts only)
    murq_ids_path = ROOT / "result/08_TBtools/input/cluster_gene_ids/MurQ.ids.txt"
    murq_by_bac: dict[str, list[str]] = defaultdict(list)
    for line in murq_ids_path.read_text().splitlines():
        if "|" not in line:
            continue
        bac, _ = line.strip().rsplit("|", 1)
        murq_by_bac[bac].append(line.strip())
        wanted.add(line.strip())

    for bac, ids in murq_by_bac.items():
        meta = xmap.get(bac)
        if not meta:
            continue
        sample = meta["sample"]
        tr = traits.get(sample, {})
        murq_rows.append(
            {
                "baclife_id": bac,
                "sample": sample,
                "accession": meta["accession"],
                "genus": tr.get("genus", "Colwellia"),
                "env": tr.get("env", "unknown"),
                "MurQ_id": ids[0],
            }
        )

    seqs = extract_proteins(wanted)
    WORK.mkdir(parents=True, exist_ok=True)

    for loc in amgk_rows:
        acc = loc["accession"]
        gdir = WORK / acc
        pep = load_ffn_pep(acc)
        gff = load_gff(acc)
        queries = []
        for kind, gid in (("AmgK", loc["AmgK_id"]), ("MurU", loc["MurU_id"])):
            if gid in seqs:
                queries.append((kind, seqs[gid]))
        hits = map_queries(queries, pep, gff, gdir) if pep and gff else {}
        loc["hits"] = hits
        loc["mapped"] = "AmgK" in hits and "MurU" in hits
        loc["same_contig"] = False
        loc["bp_gap"] = None
        loc["order"] = loc["order_index"]
        loc["a_strand"] = ""
        loc["u_strand"] = ""
        if loc["mapped"]:
            ha, hu = hits["AmgK"], hits["MurU"]
            loc["same_contig"] = ha["chrom"] == hu["chrom"]
            loc["a_strand"] = ha["strand"]
            loc["u_strand"] = hu["strand"]
            if loc["same_contig"]:
                a0, a1 = ha["start"], ha["end"]
                u0, u1 = hu["start"], hu["end"]
                # Non-coding spacer (negative = stop/start overlap, common for adjacent CDS).
                if a1 < u0:
                    loc["bp_gap"] = u0 - a1 - 1
                elif u1 < a0:
                    loc["bp_gap"] = a0 - u1 - 1
                else:
                    loc["bp_gap"] = -(min(a1, u1) - max(a0, u0) + 1)
                # Order by genomic start (handles 1–4 bp stop/start overlaps).
                if a0 <= u0:
                    loc["order"] = "AmgK-MurU"
                else:
                    loc["order"] = "MurU-AmgK"
            else:
                loc["order"] = "split_contigs"
        # write map.tsv for redraw
        if hits:
            gdir.mkdir(parents=True, exist_ok=True)
            with (gdir / "map.tsv").open("w") as fh:
                for kind, rec in hits.items():
                    fh.write(f"{kind}|query\t{rec['id']}\t100\t100\t0\t0\n")

    for loc in murq_rows:
        acc = loc["accession"]
        gdir = WORK / f"{acc}_MurQ"
        pep = load_ffn_pep(acc)
        gff = load_gff(acc)
        queries = []
        if loc["MurQ_id"] in seqs:
            queries.append(("MurQ", seqs[loc["MurQ_id"]]))
        hits = map_queries(queries, pep, gff, gdir) if pep and gff else {}
        loc["hits"] = hits
        loc["mapped"] = "MurQ" in hits
        if hits:
            gdir.mkdir(parents=True, exist_ok=True)
            with (gdir / "map.tsv").open("w") as fh:
                for kind, rec in hits.items():
                    fh.write(f"{kind}|query\t{rec['id']}\t100\t100\t0\t0\n")

    return amgk_rows, murq_rows


def write_tables(amgk_rows: list[dict], murq_rows: list[dict]) -> None:
    OUT_TAB.mkdir(parents=True, exist_ok=True)
    cols = [
        "sample",
        "accession",
        "genus",
        "env",
        "AmgK_id",
        "MurU_id",
        "cds_offset",
        "adjacent_cds",
        "mapped",
        "same_contig",
        "bp_gap",
        "order",
        "a_strand",
        "u_strand",
        "AmgK_chrom",
        "AmgK_start",
        "AmgK_end",
        "MurU_chrom",
        "MurU_start",
        "MurU_end",
        "map_source",
        "MupP_id",
        "AmgK_to_MupP_cds_offset",
    ]
    path = OUT_TAB / "amgk_muru_locus_coordinates.tsv"
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for loc in amgk_rows:
            ha = loc.get("hits", {}).get("AmgK", {})
            hu = loc.get("hits", {}).get("MurU", {})
            src = []
            if ha:
                src.append(ha.get("map_source", ""))
            if hu:
                src.append(hu.get("map_source", ""))
            row = {
                **loc,
                "AmgK_chrom": ha.get("chrom", ""),
                "AmgK_start": ha.get("start", ""),
                "AmgK_end": ha.get("end", ""),
                "MurU_chrom": hu.get("chrom", ""),
                "MurU_start": hu.get("start", ""),
                "MurU_end": hu.get("end", ""),
                "map_source": ",".join(sorted(set(src))),
            }
            w.writerow(row)

    # summary stats
    mapped = [r for r in amgk_rows if r["mapped"] and r["same_contig"]]
    gaps = [r["bp_gap"] for r in mapped if r["bp_gap"] is not None]
    order_c = Counter(r["order"] for r in mapped)
    stats_path = OUT_TAB / "amgk_muru_locus_stats.tsv"
    with stats_path.open("w") as fh:
        fh.write("metric\tvalue\n")
        fh.write(f"n_AmgK_MurU_genomes\t{len(amgk_rows)}\n")
        fh.write(f"n_adjacent_cds\t{sum(1 for r in amgk_rows if r['adjacent_cds'])}\n")
        fh.write(f"n_mapped_same_contig\t{len(mapped)}\n")
        fh.write(f"bp_gap_median\t{np.median(gaps) if gaps else ''}\n")
        fh.write(f"bp_gap_min\t{min(gaps) if gaps else ''}\n")
        fh.write(f"bp_gap_max\t{max(gaps) if gaps else ''}\n")
        for k, v in order_c.items():
            fh.write(f"order_{k}\t{v}\n")
        fh.write(f"n_MurQ_mapped\t{sum(1 for r in murq_rows if r['mapped'])}\n")

    # copy into Colwellia_8 figures folder companion
    OUT_C8.mkdir(parents=True, exist_ok=True)
    (OUT_C8 / "amgk_muru_locus_coordinates.tsv").write_text(path.read_text())
    (OUT_C8 / "amgk_muru_locus_stats.tsv").write_text(stats_path.read_text())


def pick_amgk(amgk_rows: list[dict], n_per: int = 2) -> list[dict]:
    keys = [
        ("Cognaticolwellia", "cold"),
        ("Cognaticolwellia", "temperate"),
        ("Colwellia_A", "cold"),
        ("Pseudocolwellia", "temperate"),
        ("Pseudocolwellia", "cold"),
    ]
    prefer = ("NB0971", "PAMC21821", "PAMC20917", "IC037", "KCTC", "aestuarii", "mytili")
    picked: list[dict] = []
    used = set()
    for genus, env in keys:
        cands = [
            r
            for r in amgk_rows
            if r["genus"] == genus and r["env"] == env and r["mapped"] and r["same_contig"]
        ]
        cands.sort(
            key=lambda r: (
                0 if any(p in r["sample"] for p in prefer) else 1,
                0 if r["order"] == "AmgK-MurU" else 1,
                r["sample"],
            )
        )
        for c in cands[:n_per]:
            if c["sample"] not in used:
                picked.append(c)
                used.add(c["sample"])
    # ensure both orders represented
    have_orders = {r["order"] for r in picked}
    for want in ("AmgK-MurU", "MurU-AmgK"):
        if want not in have_orders:
            for r in amgk_rows:
                if r["mapped"] and r["same_contig"] and r["order"] == want and r["sample"] not in used:
                    picked.append(r)
                    used.add(r["sample"])
                    break
    return picked[:12]


def pick_murq(murq_rows: list[dict], n: int = 3) -> list[dict]:
    prefer = ("BAA68134H", "ACAM459", "12G3", "Bg1128", "demingiae")
    cands = [r for r in murq_rows if r["mapped"]]
    cands.sort(key=lambda r: (0 if any(p in r["sample"] for p in prefer) else 1, r["sample"]))
    return cands[:n]


def plot_figure(amgk_rows: list[dict], murq_rows: list[dict]) -> Path:
    setup_style()
    picked_a = pick_amgk(amgk_rows)
    picked_q = pick_murq(murq_rows)

    fig = plt.figure(figsize=(11.2, 9.2))
    gs = GridSpec(
        3,
        2,
        height_ratios=[0.85, 1.55, 0.85],
        width_ratios=[1.0, 1.05],
        hspace=0.42,
        wspace=0.28,
        left=0.10,
        right=0.98,
        top=0.90,
        bottom=0.06,
    )

    # A: adjacency by genus
    ax = fig.add_subplot(gs[0, 0])
    genera = ["Cognaticolwellia", "Colwellia_A", "Pseudocolwellia"]
    xs = np.arange(len(genera))
    tot = [sum(1 for r in amgk_rows if r["genus"] == g) for g in genera]
    adj = [sum(1 for r in amgk_rows if r["genus"] == g and r["adjacent_cds"]) for g in genera]
    mapped = [
        sum(1 for r in amgk_rows if r["genus"] == g and r["mapped"] and r["same_contig"])
        for g in genera
    ]
    ax.bar(xs - 0.22, tot, 0.28, color="#E4DFD4", label="AmgK+MurU present")
    ax.bar(xs + 0.06, adj, 0.28, color=AMGK, label="Adjacent CDS")
    ax.bar(xs + 0.34, mapped, 0.28, color=MURU, label="GFF same contig")
    for i, (t, a, m) in enumerate(zip(tot, adj, mapped)):
        ax.text(i + 0.06, a + 0.4, f"{a}/{t}", ha="center", fontsize=7, color=INK)
        ax.text(i + 0.34, m + 0.4, str(m), ha="center", fontsize=7, color=INK)
    ax.set_xticks(xs)
    ax.set_xticklabels(["Cognati.", "Colwellia_A", "Pseudo."])
    ax.set_ylabel("Genomes")
    ax.set_ylim(0, max(tot + [1]) + 4)
    ax.set_title("AmgK–MurU: co-occurrence is always neighbourhood")
    ax.legend(loc="upper right", fontsize=7)
    ax.text(-0.10, 1.10, "A", transform=ax.transAxes, fontsize=12, fontweight="bold", color=INK)

    # B: order + spacer
    ax = fig.add_subplot(gs[0, 1])
    mapped_all = [r for r in amgk_rows if r["mapped"] and r["same_contig"]]
    orders = ["AmgK-MurU", "MurU-AmgK"]
    oc = Counter(r["order"] for r in mapped_all)
    ax.barh([1, 0], [oc.get(o, 0) for o in orders], color=[AMGK, MURU], height=0.55)
    for i, o in enumerate(orders):
        ax.text(oc.get(o, 0) + 0.5, 1 - i, f"{oc.get(o, 0)}", va="center", fontsize=8, color=INK)
    ax.set_yticks([1, 0])
    ax.set_yticklabels(orders)
    ax.set_xlabel("Mapped genomes")
    gaps = [r["bp_gap"] for r in mapped_all if r["bp_gap"] is not None]
    med = float(np.median(gaps)) if gaps else float("nan")
    ax.set_title(
        f"Gene order not fixed  |  spacer median {med:.0f} bp (n={len(gaps)})"
        if gaps
        else "Gene order"
    )
    ax.text(-0.10, 1.10, "B", transform=ax.transAxes, fontsize=12, fontweight="bold", color=INK)

    # C: AmgK–MurU tracks
    ax = fig.add_subplot(gs[1, :])
    drawn = []
    for loc in picked_a:
        ha, hu = loc["hits"]["AmgK"], loc["hits"]["MurU"]
        gff = load_gff(loc["accession"])
        core = (min(ha["start"], hu["start"]) + max(ha["end"], hu["end"])) / 2
        win = [
            g
            for g in gff
            if g["chrom"] == ha["chrom"]
            and g["end"] >= core - WIN_BP
            and g["start"] <= core + WIN_BP
        ]
        drawn.append((loc, ha, hu, win, core))

    n_draw = len(drawn)
    for i, (loc, ha, hu, win, core) in enumerate(drawn):
        y = n_draw - i - 1
        for g in win:
            x0 = (g["start"] - core) / 1000
            x1 = (g["end"] - core) / 1000
            if g["id"] == ha["id"]:
                col, lab = AMGK, "AmgK"
            elif g["id"] == hu["id"]:
                col, lab = MURU, "MurU"
            else:
                col, lab = OTHER, None
            gene_arrow(ax, x0, x1, y, 0.55, col, g["strand"])
            if lab:
                ax.text(
                    (x0 + x1) / 2,
                    y + 0.38,
                    lab,
                    ha="center",
                    va="bottom",
                    fontsize=7,
                    color=INK,
                    fontstyle="italic",
                )
        short = short_name(loc["sample"])
        ax.text(
            -9.6,
            y,
            f"{short}  {loc['env'][:4]}  {loc['order']}",
            ha="right",
            va="center",
            fontsize=7.2,
            color=GENUS_COLOR.get(loc["genus"], INK),
        )

    ax.axvline(0, color="#DDD8CE", lw=0.6, zorder=0)
    ax.set_xlim(-10.0, 10.0)
    ax.set_ylim(-0.8, n_draw + 0.4)
    ax.set_yticks([])
    ax.set_xlabel("kb from midpoint of the AmgK–MurU pair")
    ax.set_title(f"C  Representative AmgK–MurU loci (n={n_draw}; arrows = strand)")
    ax.legend(
        handles=[
            mpatches.Patch(color=AMGK, label="AmgK"),
            mpatches.Patch(color=MURU, label="MurU"),
            mpatches.Patch(color=OTHER, label="flanking CDS"),
        ],
        loc="lower right",
        fontsize=7.5,
        ncol=3,
    )
    ax.text(-0.02, 1.03, "C", transform=ax.transAxes, fontsize=12, fontweight="bold", color=INK)

    # D: MurQ singleton contrast
    ax = fig.add_subplot(gs[2, :])
    drawn_q = []
    for loc in picked_q:
        hq = loc["hits"]["MurQ"]
        gff = load_gff(loc["accession"])
        core = (hq["start"] + hq["end"]) / 2
        win = [
            g
            for g in gff
            if g["chrom"] == hq["chrom"]
            and g["end"] >= core - WIN_BP
            and g["start"] <= core + WIN_BP
        ]
        drawn_q.append((loc, hq, win, core))

    nq = len(drawn_q)
    for i, (loc, hq, win, core) in enumerate(drawn_q):
        y = nq - i - 1
        for g in win:
            x0 = (g["start"] - core) / 1000
            x1 = (g["end"] - core) / 1000
            col = MURQ if g["id"] == hq["id"] else OTHER
            lab = "MurQ" if g["id"] == hq["id"] else None
            gene_arrow(ax, x0, x1, y, 0.55, col, g["strand"])
            if lab:
                ax.text(
                    (x0 + x1) / 2,
                    y + 0.38,
                    lab,
                    ha="center",
                    va="bottom",
                    fontsize=7,
                    color=INK,
                    fontstyle="italic",
                )
        ax.text(
            -9.6,
            y,
            f"{short_name(loc['sample'])}  {loc['env'][:4]}",
            ha="right",
            va="center",
            fontsize=7.2,
            color=GENUS_COLOR.get(loc["genus"], INK),
        )
    ax.axvline(0, color="#DDD8CE", lw=0.6, zorder=0)
    ax.set_xlim(-10.0, 10.0)
    ax.set_ylim(-0.8, max(nq, 1) + 0.3)
    ax.set_yticks([])
    ax.set_xlabel("kb from MurQ midpoint")
    ax.set_title(
        f"D  Colwellia MurQ singleton loci (n={nq}; no AmgK/MurU partner)  |  "
        f"MupP never adjacent to AmgK (CDS offset ≥ 141)"
    )
    ax.legend(
        handles=[
            mpatches.Patch(color=MURQ, label="MurQ"),
            mpatches.Patch(color=OTHER, label="flanking CDS"),
        ],
        loc="lower right",
        fontsize=7.5,
        ncol=2,
    )
    ax.text(-0.02, 1.08, "D", transform=ax.transAxes, fontsize=12, fontweight="bold", color=INK)

    n_pair = len(amgk_rows)
    n_adj = sum(1 for r in amgk_rows if r["adjacent_cds"])
    n_map = sum(1 for r in amgk_rows if r["mapped"] and r["same_contig"])
    fig.suptitle(
        f"MurNAc recycling neighbourhood  |  AmgK–MurU adjacent {n_adj}/{n_pair}; "
        f"GFF-mapped {n_map}/{n_pair}  |  MupP not in locus",
        fontsize=11,
        color=INK,
    )

    OUT_FIG.mkdir(parents=True, exist_ok=True)
    OUT_C8.mkdir(parents=True, exist_ok=True)
    out_pdf = OUT_FIG / "Fig_amgk_muru_neighborhood.pdf"
    out_png = OUT_FIG / "Fig_amgk_muru_neighborhood.png"
    fig.savefig(out_pdf)
    fig.savefig(out_png, dpi=300)
    fig.savefig(OUT_C8 / "Fig_amgk_muru_neighborhood.pdf")
    fig.savefig(OUT_C8 / "Fig_amgk_muru_neighborhood.png", dpi=300)
    plt.close()
    return out_png


def _cached_hit(acc: str, kind: str, murq: bool = False) -> dict | None:
    gdir = WORK / (f"{acc}_MurQ" if murq else acc)
    mp = gdir / "map.tsv"
    if not mp.exists():
        return None
    gid = None
    for line in mp.read_text().splitlines():
        parts = line.split("\t")
        if parts and parts[0].startswith(kind + "|"):
            gid = parts[1]
            break
    if not gid:
        return None
    for rec in load_gff(acc):
        if rec["id"] == gid:
            return rec
    return None


def _prefer_key(sample: str, prefer: tuple[str, ...]) -> tuple:
    return (0 if any(p in sample for p in prefer) else 1, sample)


def redraw_panel_c() -> Path:
    """Four neighbourhoods: one + and one − strand for each route."""
    import csv

    setup_style()
    coords = list(csv.DictReader((OUT_TAB / "amgk_muru_locus_coordinates.tsv").open(), delimiter="\t"))
    prefer_k = ("NB0971", "PAMC21821", "PAMC20917", "IC037", "KCTC", "aestuarii")
    plus = [r for r in coords if r["a_strand"] == "+" and r["order"] == "AmgK-MurU" and r["mapped"] == "True"]
    minus = [r for r in coords if r["a_strand"] == "-" and r["order"] == "MurU-AmgK" and r["mapped"] == "True"]
    plus.sort(key=lambda r: _prefer_key(r["sample"], prefer_k))
    minus.sort(key=lambda r: _prefer_key(r["sample"], prefer_k))

    def flanks_ok(loc) -> bool:
        acc = loc["accession"]
        ha, hu = _cached_hit(acc, "AmgK"), _cached_hit(acc, "MurU")
        if not ha or not hu:
            return False
        on = [g for g in load_gff(acc) if g["chrom"] == ha["chrom"]]
        if not on:
            return False
        core = (min(ha["start"], hu["start"]) + max(ha["end"], hu["end"])) / 2
        return (core - min(g["start"] for g in on)) >= WIN_BP and (max(g["end"] for g in on) - core) >= WIN_BP

    # Skip pairs sitting on a short contig; the ±9 kb window would look truncated.
    kin_plus = next(r for r in plus if r["genus"] == "Cognaticolwellia" and flanks_ok(r))
    kin_minus = next(r for r in minus if r["genus"] == "Colwellia_A" and flanks_ok(r))

    xmap = load_xmap()
    traits = load_traits()
    by_acc = {v["accession"]: v for v in xmap.values()}
    murq_plus, murq_minus = [], []
    for mp in WORK.glob("*_MurQ/map.tsv"):
        acc = mp.parent.name[: -len("_MurQ")]
        hit = _cached_hit(acc, "MurQ", murq=True)
        meta = by_acc.get(acc)
        if not hit or not meta:
            continue
        tr = traits.get(meta["sample"], {})
        if tr.get("genus") != "Colwellia":
            continue
        rec = {"sample": meta["sample"], "accession": acc, "genus": "Colwellia", "env": tr.get("env", ""), "hit": hit}
        (murq_plus if hit["strand"] == "+" else murq_minus).append(rec)
    prefer_q = ("BAA68134H", "ACAM459", "12G3", "Bg1128", "demingiae")
    murq_plus.sort(key=lambda r: _prefer_key(r["sample"], prefer_q))
    murq_minus.sort(key=lambda r: _prefer_key(r["sample"], prefer_q))
    if not murq_plus or not murq_minus:
        raise SystemExit(f"MurQ strands + {len(murq_plus)} − {len(murq_minus)}")

    tracks = []
    for loc, strand_lab in ((kin_plus, "+"), (kin_minus, "−")):
        acc = loc["accession"]
        ha, hu = _cached_hit(acc, "AmgK"), _cached_hit(acc, "MurU")
        tracks.append(("kinase", strand_lab, loc, ha, hu, None))
    for loc, strand_lab in ((murq_plus[0], "+"), (murq_minus[0], "−")):
        tracks.append(("etherase", strand_lab, loc, None, None, loc["hit"]))

    # Frames share the Fig. 1 x-scale: each one runs from the first to the last tip of that route.
    flank = "#D6D6D6"
    fig = plt.figure(figsize=(560 / 72, 46 / 72))
    fig.patch.set_facecolor("white")
    span = 114.0

    def figx(data_x: float) -> float:
        return (data_x + 1.5) / span

    kin_frame = (figx(-0.40), figx(60.40))
    eth_frame = (figx(60.60), figx(112.40))
    kin_names = 0.058
    eth_names = 0.088
    kin_ax_w = 0.375
    eth_ax_w = 0.352
    kin_block = kin_names + 0.006 + kin_ax_w
    kin_ax_left = kin_frame[0] + (kin_frame[1] - kin_frame[0] - kin_block) / 2 + kin_names + 0.006
    eth_ax_left = eth_frame[1] - eth_names - eth_ax_w
    arrow_h = 0.10
    ys = (0.062, -0.062)
    names = {AMGK: "AmgK", MURU: "MurU", MURQ: "MurQ"}
    ax_box = {
        "kinase": [kin_ax_left, 0.30, kin_ax_w, 0.64],
        "etherase": [eth_ax_left, 0.30, eth_ax_w, 0.64],
    }
    for route in ("kinase", "etherase"):
        ax = fig.add_axes(ax_box[route])
        ax.set_facecolor("white")
        subset = [t for t in tracks if t[0] == route]
        for y, (_, strand_lab, loc, ha, hu, hq) in zip(ys, subset):
            acc = loc["accession"]
            if route == "kinase":
                core = (min(ha["start"], hu["start"]) + max(ha["end"], hu["end"])) / 2
                chrom = ha["chrom"]
                focal = {ha["id"]: AMGK, hu["id"]: MURU}
                label_x, label_ha = -5.08, "right"
            else:
                core = (hq["start"] + hq["end"]) / 2
                chrom = hq["chrom"]
                focal = {hq["id"]: MURQ}
                label_x, label_ha = 5.08, "left"
            half = 5000
            win = [
                g
                for g in load_gff(acc)
                if g["chrom"] == chrom and g["end"] >= core - half and g["start"] <= core + half
            ]
            for g in win:
                x0 = (g["start"] - core) / 1000
                x1 = (g["end"] - core) / 1000
                col = focal.get(g["id"], flank)
                gene_arrow(ax, x0, x1, y, arrow_h, col, g["strand"])
                gene_name = names.get(col)
                if gene_name:
                    ax.text(
                        (min(x0, x1) + max(x0, x1)) / 2,
                        y,
                        gene_name,
                        ha="center",
                        va="center",
                        fontsize=5.7,
                        color=INK,
                        fontstyle="italic",
                        zorder=4,
                        clip_on=False,
                    )
            ax.text(
                label_x,
                y,
                f"{strand_lab}  {short_name(loc['sample'])}",
                ha=label_ha,
                va="center",
                fontsize=6.2,
                color=MUTED,
                clip_on=False,
            )
            print(route, strand_lab, loc["genus"], loc["sample"])
        ax.axvline(0, color="#E4E4E4", lw=0.4, zorder=0)
        ax.set_xlim(-5, 5)
        ax.set_xticks([-5, -2.5, 0, 2.5, 5])
        ax.set_ylim(-0.128, 0.128)
        ax.set_yticks([])
        ax.tick_params(colors=MUTED, labelsize=6.0, length=2.0, pad=0.5)
        for side in ("top", "left", "right"):
            ax.spines[side].set_visible(False)
        ax.spines["bottom"].set_color("#D0D0D0")
    for (left, right), edge in (
        (kin_frame, "#7AA8C4"),
        (eth_frame, "#D4A3AB"),
    ):
        fig.add_artist(
            mpatches.Rectangle(
                (left, 0.04),
                right - left,
                0.92,
                transform=fig.transFigure,
                facecolor="none",
                edgecolor=edge,
                linewidth=0.9,
                joinstyle="miter",
                zorder=6,
                clip_on=False,
            )
        )
    out = ROOT / "Colwellia_8/图件/figure-last/Fig3_amgk_muru_neighborhood.pdf"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out)
    fig.savefig(out.with_suffix(".png"), dpi=220)
    plt.close()
    print(out)
    return out


def main() -> None:
    print("mapping AmgK–MurU and MurQ onto GFF …")
    amgk_rows, murq_rows = process_loci()
    write_tables(amgk_rows, murq_rows)
    mapped = [r for r in amgk_rows if r["mapped"] and r["same_contig"]]
    gaps = [r["bp_gap"] for r in mapped if r["bp_gap"] is not None]
    print(
        f"AmgK–MurU genomes {len(amgk_rows)}  adjacent_cds "
        f"{sum(1 for r in amgk_rows if r['adjacent_cds'])}  "
        f"mapped_same_contig {len(mapped)}"
    )
    if gaps:
        print(f"bp_gap median {np.median(gaps):.0f}  min {min(gaps)}  max {max(gaps)}")
    print("order", Counter(r["order"] for r in mapped))
    print(f"MurQ mapped {sum(1 for r in murq_rows if r['mapped'])}/{len(murq_rows)}")
    src = Counter()
    for r in amgk_rows:
        for h in r.get("hits", {}).values():
            src[h.get("map_source", "?")] += 1
    print("map_source", dict(src))
    out = plot_figure(amgk_rows, murq_rows)
    print("wrote", out)


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "panel-c":
        redraw_panel_c()
    else:
        main()
