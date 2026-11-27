#!/usr/bin/env python3
"""Gene neighbourhoods for the 25 PF11999-direct-screen genomes.

One track per genome: densest IBP locus (±4 CDS), genomic bp order (not column-aligned).
"""
from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Polygon, Rectangle
from Bio import Phylo

ROOT = Path("/Users/hujiayu/Desktop/cursor/12_case_Colwellia")
OUT = ROOT / "Colwellia_8" / "图件" / "figure-last"
FONT = "/System/Library/Fonts/Supplemental/Arial.ttf"
font_manager.fontManager.addfont(FONT)

INK, MUTED, PAPER = "#2C2C2C", "#6E6E6E", "#FFFFFF"
GENUS_COLOR = {
    "Cognaticolwellia": "#C9965E",
    "Colwellia_A": "#B87494",
    "Pseudocolwellia": "#8B84B8",
    "Colwellia": "#5F9E8C",
}
FAMILY_COLOR = {
    "cluster_003930": "#5F9E8C",
    "cluster_000118": "#6FA4C4",
    "cluster_003874": "#B85C38",
    "cluster_008238": "#C9965E",
    "cluster_004028": "#B87494",
    "cluster_008052": "#8B84B8",
    "cluster_009639": "#7A8F72",
    "cluster_026681": "#D4A59A",
    "cluster_002608": "#3D5A73",
}
FAMILY_ORDER = list(FAMILY_COLOR)
FLANK = "#D8D8D8"
WIN = 4


def fp(size, weight="regular"):
    return font_manager.FontProperties(fname=FONT, size=size, weight=weight)


def tip_gene(ax, x0, x1, y, h, color, strand):
    if x1 <= x0:
        return
    head = min((x1 - x0) * 0.28, 0.18)
    body = h * 0.58
    if strand == "+":
        xs = [x0, x1 - head, x1 - head, x1, x1 - head, x1 - head, x0]
    else:
        xs = [x1, x0 + head, x0 + head, x0, x0 + head, x0 + head, x1]
    ys = [y - body / 2, y - body / 2, y - h / 2, y, y + h / 2, y + body / 2, y + body / 2]
    ax.add_patch(Polygon(list(zip(xs, ys)), closed=True, facecolor=color, edgecolor="none", lw=0, zorder=3))


def tip_order():
    tree = Phylo.read(ROOT / "Colwellia_8/trees/07_colwelliafaa.tre-b1000.figtree_increase.treefile", "newick")
    ingroup = next(c for c in tree.root.clades if not (c.name or "").startswith("o_"))
    tips = []

    def walk(clade):
        if clade.is_terminal():
            tips.append(clade.name)
            return
        for ch in clade.clades:
            walk(ch)

    walk(ingroup)
    return tips


def load_ibp():
    return [
        r
        for r in csv.DictReader(
            open(ROOT / "Colwellia_8/全113株功能机制核验_20261020/results/PF11999_domain_tip_mapping.tsv", encoding="utf-8"),
            delimiter="\t",
        )
        if r["GA_pass"] == "True" and float(r["hmm_coverage"]) >= 0.6
    ]


def load_neigh(ibp_genes: set[str]):
    by = defaultdict(list)
    for r in csv.DictReader(
        open(ROOT / "Colwellia_8/全113株功能机制核验_20261020/results/focal_neighborhoods_with_GC.tsv", encoding="utf-8"),
        delimiter="\t",
    ):
        if r["focal_gene"] in ibp_genes and abs(int(r["offset_CDS"])) <= WIN:
            by[r["focal_gene"]].append(r)
    return by


def cluster_loci(genes, gap=20000):
    genes = sorted(genes, key=lambda g: g["start"])
    loci, cur = [], [genes[0]]
    for g in genes[1:]:
        if g["start"] - cur[-1]["end"] <= gap:
            cur.append(g)
        else:
            loci.append(cur)
            cur = [g]
    loci.append(cur)
    return loci


def build_tracks(ibp_rows, neigh, order):
    info = {r["gene"]: r for r in ibp_rows}
    by_genome = defaultdict(list)
    for gene, rec in info.items():
        zero = [r for r in neigh.get(gene, []) if int(r["offset_CDS"]) == 0]
        if not zero:
            continue
        z = zero[0]
        by_genome[rec["genome"]].append(
            {
                "gene": gene,
                "family": rec["family"],
                "product": rec["prokka_product"],
                "start": int(z["start"]),
                "end": int(z["end"]),
                "strand": z["strand"],
                "genus": rec["genus"],
            }
        )

    tracks = []
    for tip in order:
        if tip not in by_genome:
            continue
        genes = by_genome[tip]
        densest = sorted(max(cluster_loci(genes), key=len), key=lambda g: g["start"])
        focal = densest[len(densest) // 2]["gene"]
        window = sorted(neigh[focal], key=lambda r: int(r["start"]))
        seen, keep = set(), []
        for r in window:
            if r["gene"] in seen:
                continue
            seen.add(r["gene"])
            keep.append(r)
        tracks.append(
            {
                "tip": tip,
                "genus": densest[0]["genus"],
                "n_ibp": len(genes),
                "n_loci": len(cluster_loci(genes)),
                "n_fam": len({g["family"] for g in genes}),
                "genes": keep,
                "ibp_gene_ids": {g["gene"] for g in densest},
            }
        )
    return tracks


def color_for(gene_row, ibp_ids, ibp_info):
    gid = gene_row["gene"]
    if gid in ibp_ids:
        fam = ibp_info[gid]["family"]
        return FAMILY_COLOR.get(fam, "#7A8F72"), fam
    fam = gene_row.get("family") or ""
    if fam in FAMILY_COLOR:
        return FAMILY_COLOR[fam], fam
    return FLANK, None


def draw(tracks, ibp_info):
    n = len(tracks)
    fig_h = max(8.5, 0.32 * n + 2.2)
    fig = plt.figure(figsize=(10.5, fig_h), dpi=150)
    fig.patch.set_facecolor(PAPER)
    ax = fig.add_axes([0.20, 0.06, 0.62, 0.88])
    ax.set_xlim(0, 11)
    ax.set_ylim(n + 0.8, -1.6)
    ax.axis("off")

    ax.text(
        0.0,
        -0.85,
        "IBP neighbourhoods · 25 genomes (densest locus, ±4 CDS)",
        ha="left",
        va="center",
        color=INK,
        fontproperties=fp(10, "bold"),
    )
    ax.text(
        0.0,
        -0.25,
        "Coloured arrows = PF11999 family hits; grey = flanking CDS. "
        "003874 (LpxD-rich) in terracotta. One track per genome (tip order).",
        ha="left",
        va="center",
        color=MUTED,
        fontproperties=fp(6.5),
    )

    gene_h = 0.55
    for i, tr in enumerate(tracks):
        y = i
        genes = tr["genes"]
        if not genes:
            continue
        lo = min(int(g["start"]) for g in genes)
        hi = max(int(g["end"]) for g in genes)
        span = max(hi - lo, 1)
        x0, x1 = 0.15, 10.5

        def px(pos):
            return x0 + (pos - lo) / span * (x1 - x0)

        ax.add_patch(
            Rectangle((-0.12, y - 0.28), 0.10, 0.56, facecolor=GENUS_COLOR[tr["genus"]], edgecolor="none", zorder=2, clip_on=False)
        )
        short = tr["tip"].replace("GCF_", "").replace("GCA_", "")
        ax.text(-0.18, y, short, ha="right", va="center", color=INK, fontproperties=fp(5.5), clip_on=False)
        ax.text(
            10.65,
            y,
            f"{tr['n_ibp']} prot · {tr['n_fam']} fam · {tr['n_loci']} loc",
            ha="left",
            va="center",
            color=MUTED,
            fontproperties=fp(5.0),
            clip_on=False,
        )

        for g in genes:
            s, e = int(g["start"]), int(g["end"])
            col, fam = color_for(g, tr["ibp_gene_ids"], ibp_info)
            tip_gene(ax, px(s), px(e), y, gene_h, col, g["strand"])
            if g["gene"] in tr["ibp_gene_ids"] and fam:
                ax.text(
                    (px(s) + px(e)) / 2,
                    y,
                    fam.replace("cluster_", ""),
                    ha="center",
                    va="center",
                    color="#FFFFFF",
                    fontproperties=fp(3.6),
                    zorder=4,
                    clip_on=False,
                )

    lx, ly = 0.20, n + 0.35
    ax.text(lx, ly, "IBP families", ha="left", va="center", color=MUTED, fontproperties=fp(6.0), clip_on=False)
    lx += 1.15
    for fam in FAMILY_ORDER:
        ax.add_patch(Rectangle((lx, ly - 0.14), 0.28, 0.28, facecolor=FAMILY_COLOR[fam], edgecolor="none", clip_on=False))
        ax.text(lx + 0.34, ly, fam.replace("cluster_", ""), ha="left", va="center", fontproperties=fp(5.0), color=INK, clip_on=False)
        lx += 1.05
    ax.add_patch(Rectangle((lx, ly - 0.14), 0.28, 0.28, facecolor=FLANK, edgecolor="none", clip_on=False))
    ax.text(lx + 0.34, ly, "flank", ha="left", va="center", fontproperties=fp(5.0), color=INK, clip_on=False)

    OUT.mkdir(parents=True, exist_ok=True)
    pdf = OUT / "Fig_IBP_neighborhoods_25.pdf"
    png = OUT / "Fig_IBP_neighborhoods_25.png"
    fig.savefig(pdf, format="pdf")
    fig.savefig(png, format="png", dpi=200)
    plt.close(fig)
    print(pdf)


def main():
    ibp_rows = load_ibp()
    ibp_info = {r["gene"]: r for r in ibp_rows}
    neigh = load_neigh(set(ibp_info))
    tracks = build_tracks(ibp_rows, neigh, tip_order())
    draw(tracks, ibp_info)


if __name__ == "__main__":
    main()
