#!/usr/bin/env python3
"""Preview: module_21 + ±2 flanks for all 34 cph loci, faceted by genus."""
from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Polygon, Rectangle

ROOT = Path("/Users/hujiayu/Desktop/cursor/12_case_Colwellia")
OUT = ROOT / "Colwellia_8" / "图件" / "figure-last"
FONT = "/System/Library/Fonts/Supplemental/Arial.ttf"
font_manager.fontManager.addfont(FONT)

INK = "#2C2C2C"
MUTED = "#6E6E6E"
GENUS_COLOR = {
    "Cognaticolwellia": "#C9965E",
    "Colwellia_A": "#B87494",
    "Colwellia": "#5F9E8C",
}
GENUS_ORDER = ["Colwellia_A", "Cognaticolwellia", "Colwellia"]
MODULE_FAM = {
    "cluster_005148": ("cphB", "#D4C6A8"),
    "cluster_004592": ("cphA", "#A9C4CE"),
    "cluster_003797": ("003797", "#7A8F72"),
    "cluster_004337": ("004337", "#8B84B8"),
}
# recurrent outer flanks called out by colour
FLANK_SPECIAL = {
    "cluster_003781": ("UbiB", "#E8A07A"),
    "cluster_001994": ("HU-β", "#7AA8C4"),
    "cluster_003750": ("IpsA/CytR", "#C4A07A"),
    "cluster_003482": ("hyp.", "#B0B0B0"),
}
FLANK_DEFAULT = "#D0D0D0"


def fp(size, weight="regular"):
    return font_manager.FontProperties(fname=FONT, size=size, weight=weight)


def italic(size):
    return font_manager.FontProperties(fname=FONT, size=size, style="italic")


def tip_gene(ax, x0, x1, y, h, color, strand):
    if x1 <= x0:
        return
    head = min((x1 - x0) * 0.32, 0.22)
    body = h * 0.58
    if strand == "+":
        xs = [x0, x1 - head, x1 - head, x1, x1 - head, x1 - head, x0]
    else:
        xs = [x1, x0 + head, x0 + head, x0, x0 + head, x0 + head, x1]
    ys = [y - body / 2, y - body / 2, y - h / 2, y, y + h / 2, y + body / 2, y + body / 2]
    ax.add_patch(Polygon(list(zip(xs, ys)), closed=True, facecolor=color, edgecolor="none", lw=0, zorder=3))


def load_loci():
    path = ROOT / "Colwellia_8/机制深化_20261017/results/cyanophycin_34_loci_sequence_verified.tsv"
    return {r["tree_tip"]: r for r in csv.DictReader(open(path, encoding="utf-8"), delimiter="\t")}


def load_windows(tips):
    path = ROOT / "Colwellia_8/全113株功能机制核验_20261020/results/target_neighborhoods_5CDS.tsv"
    by = defaultdict(list)
    for r in csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"):
        if r["focal_family"] != "cluster_004592":
            continue
        if r["tree_tip"] not in tips:
            continue
        if abs(int(r["offset_CDS"])) <= 2:
            by[r["tree_tip"]].append(r)
    out = {}
    for tip, rs in by.items():
        seen = set()
        keep = []
        for r in sorted(rs, key=lambda x: int(x["start"])):
            if r["gene"] in seen:
                continue
            seen.add(r["gene"])
            keep.append(r)
        out[tip] = keep
    return out


def orient_to_transcription(genes):
    """Flip coordinates so cphB → cphA reads left → right (display +)."""
    by_fam = {g["family"]: g for g in genes}
    a = by_fam.get("cluster_004592")
    b = by_fam.get("cluster_005148")
    if a is None or b is None:
        return genes, False
    a0, a1 = int(a["start"]), int(a["end"])
    b0, b1 = int(b["start"]), int(b["end"])
    # native transcriptional order: cphB upstream of cphA on the shared strand
    strand = a["strand"]
    if strand == "+":
        already = b1 < a0
    else:
        already = b0 > a1
    if already and strand == "+":
        return genes, False
    # need flip: reverse strand labels and mirror coordinates
    lo = min(int(g["start"]) for g in genes)
    hi = max(int(g["end"]) for g in genes)
    flipped = []
    for g in genes:
        s, e = int(g["start"]), int(g["end"])
        ng = dict(g)
        ng["start"] = str(lo + (hi - e))
        ng["end"] = str(lo + (hi - s))
        ng["strand"] = "-" if g["strand"] == "+" else "+"
        flipped.append(ng)
    flipped.sort(key=lambda x: int(x["start"]))
    return flipped, True


def gene_color(fam):
    if fam in MODULE_FAM:
        return MODULE_FAM[fam][1]
    if fam in FLANK_SPECIAL:
        return FLANK_SPECIAL[fam][1]
    return FLANK_DEFAULT


def gene_label(fam, product):
    if fam in MODULE_FAM:
        return MODULE_FAM[fam][0]
    if fam in FLANK_SPECIAL:
        return FLANK_SPECIAL[fam][0]
    prod = (product or "").strip()
    if prod and prod.lower() != "hypothetical protein":
        short = prod.split()[0]
        return short[:8]
    return "flank"


def draw_track(ax, genes, y, x_left, width, ig_bp, h=0.55):
    lo = min(int(g["start"]) for g in genes)
    hi = max(int(g["end"]) for g in genes)
    span = max(hi - lo, 1)
    ax.plot([x_left, x_left + width], [y, y], color="#E6E6E6", lw=0.45, zorder=1)

    # mark cphB–cphA intergenic gap
    by_fam = {g["family"]: g for g in genes}
    a, b = by_fam.get("cluster_004592"), by_fam.get("cluster_005148")
    if a and b:
        ends = sorted([(int(a["start"]), int(a["end"])), (int(b["start"]), int(b["end"]))])
        gs, ge = ends[0][1], ends[1][0]
        gx0 = x_left + (gs - lo) / span * width
        gx1 = x_left + (ge - lo) / span * width
        if gx1 > gx0:
            ax.add_patch(
                Rectangle(
                    (gx0, y - h * 0.22),
                    gx1 - gx0,
                    h * 0.44,
                    facecolor="#F3F6F9",
                    edgecolor="#3D5A73",
                    lw=0.35,
                    zorder=2,
                )
            )
            ax.text(
                (gx0 + gx1) / 2,
                y,
                f"{ig_bp}",
                ha="center",
                va="center",
                color="#3D5A73",
                fontproperties=fp(4.0),
                zorder=4,
            )

    for g in genes:
        s, e = int(g["start"]), int(g["end"])
        x0 = x_left + (s - lo) / span * width
        x1 = x_left + (e - lo) / span * width
        # stretch tiny flank arrows slightly for visibility
        if x1 - x0 < 0.12:
            mid = (x0 + x1) / 2
            x0, x1 = mid - 0.06, mid + 0.06
        fam = g["family"]
        tip_gene(ax, x0, x1, y, h, gene_color(fam), g["strand"] if g["strand"] in "+-" else "+")
        if fam in MODULE_FAM or fam in FLANK_SPECIAL:
            ax.text(
                (x0 + x1) / 2,
                y + h * 0.62,
                gene_label(fam, g.get("product")),
                ha="center",
                va="bottom",
                color=MUTED,
                fontproperties=fp(3.6),
                clip_on=False,
            )


def main():
    loci = load_loci()
    windows = load_windows(set(loci))

    # sort within genus: by intergenic bp, then tip
    by_genus = {g: [] for g in GENUS_ORDER}
    for tip, row in loci.items():
        by_genus[row["genus"]].append(tip)
    for g in GENUS_ORDER:
        by_genus[g].sort(key=lambda t: (int(loci[t]["intergenic_bp"]), t))

    n_rows = sum(len(by_genus[g]) for g in GENUS_ORDER)
    # layout: header + genus blocks with small gaps
    row_h = 1.0
    gap_genus = 0.55
    header = 2.4
    footer = 2.0
    total_h = header + n_rows * row_h + (len(GENUS_ORDER) - 1) * gap_genus + footer

    fig_h = max(9.5, 0.28 * total_h)
    fig = plt.figure(figsize=(7.4, fig_h), dpi=170)
    fig.patch.set_facecolor("#FFFFFF")
    ax = fig.add_axes([0.18, 0.04, 0.78, 0.92])
    ax.set_xlim(0, 10)
    ax.set_ylim(total_h, 0)
    ax.axis("off")

    ax.text(0.05, 0.15, "module_21 + ±2 flanks  ·  34 cph loci", ha="left", va="top", color=INK, fontproperties=fp(9.5))
    ax.text(
        0.05,
        0.85,
        "All tracks oriented so cphB → cphA reads left → right. Number in the gap = intergenic bp.",
        ha="left",
        va="top",
        color=MUTED,
        fontproperties=fp(5.4),
    )

    # colour key (display order after orientation is typically 004337–cphB–cphA–003797)
    ax.text(0.05, 1.55, "key", ha="left", va="center", color=MUTED, fontproperties=fp(5.0))
    sch = [
        ("004337", MODULE_FAM["cluster_004337"][1]),
        ("cphB", MODULE_FAM["cluster_005148"][1]),
        ("cphA", MODULE_FAM["cluster_004592"][1]),
        ("003797", MODULE_FAM["cluster_003797"][1]),
        ("UbiB", FLANK_SPECIAL["cluster_003781"][1]),
        ("HU-β", FLANK_SPECIAL["cluster_001994"][1]),
        ("other", FLANK_DEFAULT),
    ]
    x = 1.2
    for lab, col in sch:
        tip_gene(ax, x, x + 0.7, 1.55, 0.38, col, "+")
        ax.text(x + 0.35, 1.95, lab, ha="center", va="bottom", color=MUTED, fontproperties=fp(4.2))
        x += 1.05

    y = header
    x_left, width = 2.15, 7.5
    for gi, genus in enumerate(GENUS_ORDER):
        tips = by_genus[genus]
        # genus band
        band_h = len(tips) * row_h
        ax.add_patch(
            Rectangle(
                (0.02, y - 0.15),
                0.12,
                band_h - 0.05,
                facecolor=GENUS_COLOR[genus],
                edgecolor="none",
                zorder=0,
            )
        )
        ax.text(
            0.28,
            y + band_h / 2 - 0.15,
            genus.replace("_", " "),
            ha="left",
            va="center",
            color=GENUS_COLOR[genus],
            fontproperties=italic(6.2),
            rotation=90,
        )
        for tip in tips:
            genes = windows.get(tip, [])
            ig = int(loci[tip]["intergenic_bp"])
            ax.text(0.22, y + 0.35, tip.replace("GCF_", "").replace("GCA_", ""), ha="left", va="center", color=MUTED, fontproperties=fp(4.0))
            if not genes:
                ax.text(x_left, y + 0.35, "no neighbourhood", ha="left", va="center", color=MUTED, fontproperties=fp(5.0))
            else:
                genes, _ = orient_to_transcription(genes)
                # light highlight for Col_A long allele
                if genus == "Colwellia_A" and ig >= 499:
                    ax.add_patch(
                        Rectangle(
                            (x_left - 0.08, y + 0.05),
                            width + 0.16,
                            0.7,
                            facecolor="#F8EEF3",
                            edgecolor="none",
                            zorder=0,
                        )
                    )
                elif genus == "Colwellia_A" and ig < 400:
                    ax.add_patch(
                        Rectangle(
                            (x_left - 0.08, y + 0.05),
                            width + 0.16,
                            0.7,
                            facecolor="#F4F4F4",
                            edgecolor="none",
                            zorder=0,
                        )
                    )
                draw_track(ax, genes, y + 0.38, x_left, width, ig)
            y += row_h
        if gi < len(GENUS_ORDER) - 1:
            y += gap_genus

    # footer note
    ax.text(
        0.05,
        total_h - 1.35,
        "Pink band: Colwellia_A long spacer allele (499–504 bp). Grey band: Colwellia_A outlier DT21 (229 bp), "
        "closer in spacer sequence to Cognaticolwellia / Colwellia.",
        ha="left",
        va="top",
        color=MUTED,
        fontproperties=fp(4.8),
        wrap=True,
    )
    ax.text(
        0.05,
        total_h - 0.55,
        "Module order is the same four-family block (orientation flipped for display). "
        "Outer non-module flank differs by genus (UbiB recurrent in Colwellia_A; HU-β in Colwellia).",
        ha="left",
        va="top",
        color=MUTED,
        fontproperties=fp(4.8),
    )

    OUT.mkdir(parents=True, exist_ok=True)
    pdf = OUT / "Fig4_module21_flanks_preview.pdf"
    png = OUT / "Fig4_module21_flanks_preview.png"
    fig.savefig(pdf, format="pdf")
    fig.savefig(png, format="png", dpi=200)
    plt.close(fig)
    print(pdf)
    print(png)


if __name__ == "__main__":
    main()
