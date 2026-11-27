#!/usr/bin/env python3
"""Fig. 4: cphA–cphB adjacency, PF11999 families with sea-ice counts, cyanophycin OR."""
from __future__ import annotations

import csv
import math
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
INK = "#2C2C2C"
MUTED = "#6E6E6E"
PAPER = "#FFFFFF"
GENUS_COLOR = {
    "Cognaticolwellia": "#C9965E",
    "Colwellia_A": "#B87494",
    "Pseudocolwellia": "#8B84B8",
    "Colwellia": "#5F9E8C",
}
GENUS_LABEL = {
    "Cognaticolwellia": "Cognaticolwellia",
    "Colwellia_A": "Colwellia_A",
    "Pseudocolwellia": "Pseudocolwellia",
    "Colwellia": "Colwellia",
}
# Tree tip order, top to bottom.
GENERA = ["Cognaticolwellia", "Colwellia_A", "Pseudocolwellia", "Colwellia"]
PAIR = {"Cognaticolwellia": (16, 34), "Colwellia_A": (11, 16), "Pseudocolwellia": (0, 11), "Colwellia": (7, 52)}
# Direct PF11999 screen, genomes per family. Order is genome count, then identifier.
FAMILIES = [
    ("003930", [9, 10, 0, 2]),
    ("000118", [7, 5, 0, 0]),
    ("003874", [0, 11, 0, 1]),
    ("008238", [2, 1, 0, 1]),
    ("004028", [2, 0, 0, 1]),
    ("008052", [0, 0, 0, 1]),
    ("009639", [0, 0, 0, 1]),
    ("026681", [0, 0, 0, 1]),
    ("002608", [0, 0, 0, 1]),
]
# Within-genus sea-ice vs non-sea-ice counts. Not odds ratios.
SEA = {
    "keyword": {
        "Cognaticolwellia": ((6, 10), (2, 24)),
        "Colwellia_A": ((9, 11), (1, 5)),
        "Colwellia": ((1, 5), (3, 47)),
    },
    "selected": {
        "Cognaticolwellia": ((1, 10), (0, 24)),
        "Colwellia_A": ((10, 11), (1, 5)),
        "Colwellia": ((1, 5), (0, 47)),
    },
}
FOREST = [
    ("Cognaticolwellia", "uncorrected", 14.0, 2.3694477164745, 82.7196981966539),
    ("Cognaticolwellia", "phylogenetic", 1.00062447874322, 0.534148897132726, 1.87447611112703),
    ("Colwellia", "uncorrected", 10.875, 1.20104177609862, 98.4692017824439),
    ("Colwellia", "phylogenetic", 5.46669841487358, 0.700141621079466, 42.683923736894),
]


def fp(size, weight="regular"):
    return font_manager.FontProperties(fname=FONT, size=size, weight=weight)


def italic(size):
    return font_manager.FontProperties(fname=FONT, size=size, style="italic")


def letter(ax, text):
    ax.text(
        -0.08,
        1.08,
        text,
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        color=INK,
        fontproperties=fp(10, "bold"),
        clip_on=False,
    )


def _draw_panel_a_legend(ax):
    """Right-side legend: same physical size as the reference (0.11 in square, 0.148 in pitch, 8.5 pt)."""
    ax.set_xlim(0, 1)
    ax.set_ylim(1, 0)
    ax.axis("off")
    fig = ax.figure
    bbox = ax.get_position()
    ax_h_in = bbox.height * fig.get_figheight()
    ax_w_in = bbox.width * fig.get_figwidth()
    # Measured from the user reference PNG (swatch ~21 px, pitch ~29.5 px at ~190 px/in).
    sw = 0.11 / ax_w_in
    sh = 0.11 / ax_h_in
    row = 0.148 / ax_h_in
    gap_big = 0.55 / ax_h_in  # reference gap before "Genome (outer -> inner)"
    x = 0.02
    y = 0.02
    lab_pt, head_pt = 8.5, 8.0

    def header(title):
        nonlocal y
        ax.text(x, y, title, ha="left", va="center", color=INK, fontproperties=fp(head_pt), clip_on=False)
        y += row

    def item(col, lab, it=False):
        nonlocal y
        edge = "#D0D0D0" if col.upper() in {"#E4E4E4", "#E8F0F4", "#EAEEF2", "#E8EBE7", "#E8E8E8"} else "none"
        ax.add_patch(
            Rectangle((x, y - sh / 2), sw, sh, facecolor=col, edgecolor=edge, lw=0.3, clip_on=False)
        )
        ax.text(
            x + sw + 0.055 / ax_w_in,
            y,
            lab,
            ha="left",
            va="center",
            color=INK,
            fontproperties=italic(lab_pt) if it else fp(lab_pt),
            clip_on=False,
        )
        y += row

    # Top block: genus colours (italic names), same flat style as reference top rows.
    header("Genus")
    for g in GENERA:
        item(GENUS_COLOR[g], GENUS_LABEL[g], it=True)
    y += gap_big

    header("Source")
    item("#6FA4C4", "cold")
    item("#D4A59A", "temperate")
    y += row * 0.35

    header("Presence (cphA / cphB)")
    item("#7A96A8", "present")
    item("#E4E4E4", "absent")
    item("#E8F0F4", "sea-ice row")
    y += row * 0.35

    header("IBP")
    item("#7A8F72", "present (>=1 hit)")
    item("#E4E4E4", "absent")

def arrow(ax, x0, x1, y, h, color, label):
    head = min(0.34, (x1 - x0) * 0.22)
    body = h * 0.62
    xs = [x0, x1 - head, x1 - head, x1, x1 - head, x1 - head, x0]
    ys = [y - body / 2, y - body / 2, y - h / 2, y, y + h / 2, y + body / 2, y + body / 2]
    ax.add_patch(Polygon(list(zip(xs, ys)), closed=True, facecolor=color, edgecolor="#FFFFFF", lw=0.4, zorder=3))
    ax.text((x0 + x1) / 2, y, label, ha="center", va="center", color=INK, fontproperties=italic(7.0), zorder=4)


def tip_gene(ax, x0, x1, y, h, color, strand):
    """Tiny gene arrow at one tip; strand '+' points right, '-' points left."""
    if x1 <= x0:
        return
    head = min((x1 - x0) * 0.32, 0.018)
    body = h * 0.58
    if strand == "+":
        xs = [x0, x1 - head, x1 - head, x1, x1 - head, x1 - head, x0]
    else:
        xs = [x1, x0 + head, x0 + head, x0, x0 + head, x0 + head, x1]
    ys = [y - body / 2, y - body / 2, y - h / 2, y, y + h / 2, y + body / 2, y + body / 2]
    ax.add_patch(
        Polygon(list(zip(xs, ys)), closed=True, facecolor=color, edgecolor="none", lw=0, zorder=4, clip_on=False)
    )


def wilson_ci(k, n, z=1.96):
    """Wilson score interval for a binomial proportion. Returns (p, lo, hi)."""
    if n <= 0:
        return 0.0, 0.0, 0.0
    p = k / n
    den = 1.0 + z * z / n
    centre = (p + z * z / (2.0 * n)) / den
    half = z * math.sqrt((p * (1.0 - p) / n) + z * z / (4.0 * n * n)) / den
    return p, max(0.0, centre - half), min(1.0, centre + half)


def load_sea_ice_detail():
    rows = list(
        csv.DictReader(
            open(
                ROOT / "Colwellia_8/写作数据包_65cold_48temperate/04_来源细分_海冰与深海/source_detail.tsv",
                encoding="utf-8",
            ),
            delimiter="\t",
        )
    )
    return {r["tree_tip"]: r for r in rows}


def draw_tip_triangle(ax, x, y, size=0.028, color="#3A3A3A"):
    """Solid tip mark (▲) for sea-ice genomes; size is half-width in data units."""
    ax.add_patch(
        Polygon(
            [(x, y + size * 0.95), (x - size, y - size * 0.75), (x + size, y - size * 0.75)],
            closed=True,
            facecolor=color,
            edgecolor="none",
            lw=0,
            zorder=6,
            clip_on=False,
        )
    )


def draw_vertical_brace(ax, x, y0, y1, tip=0.012, color="#3A3A3A"):
    """Simple square brace on the left of the tree (y0 above y1 in inverted axes)."""
    top, bot = min(y0, y1), max(y0, y1)
    ax.plot([x, x], [top, bot], color=color, lw=0.7, solid_capstyle="butt", clip_on=False, zorder=6)
    ax.plot([x, x + tip], [top, top], color=color, lw=0.7, solid_capstyle="butt", clip_on=False, zorder=6)
    ax.plot([x, x + tip], [bot, bot], color=color, lw=0.7, solid_capstyle="butt", clip_on=False, zorder=6)


def contiguous_y_runs(ys):
    """Maximal contiguous integer tip-index runs from a sorted list of tip._y values."""
    if not ys:
        return []
    ordered = sorted(ys)
    runs = [[ordered[0], ordered[0]]]
    for y in ordered[1:]:
        if abs(y - runs[-1][1] - 1.0) < 1e-6:
            runs[-1][1] = y
        else:
            runs.append([y, y])
    return runs


def panel_seaice_mosaic(ax):
    """Corner summary: cyanophycin-pair × sea-ice mosaic + within-genus rates (no p-values)."""
    sea = load_sea_ice_detail()
    mod = {
        r["tree_tip"]: r
        for r in csv.DictReader(
            open(
                ROOT / "Colwellia_8/写作数据包_65cold_48temperate/03_预指定模块_cyanophycin_IBP/模块逐基因组_65cold_48temperate.tsv",
                encoding="utf-8",
            ),
            delimiter="\t",
        )
    }
    ax.set_xlim(0, 10)
    ax.set_ylim(10, 0)
    ax.axis("off")
    ax.text(0.0, 0.15, "cyanophycin pair × sea ice", ha="left", va="top", color=INK, fontproperties=fp(6.4))
    ax.text(
        0.0,
        0.85,
        "sampling metadata only; not tested in this figure",
        ha="left",
        va="top",
        color=MUTED,
        fontproperties=fp(4.8),
    )

    # Mosaic: row height ∝ sea/not n; within-row width ∝ pair+/pair− (area ∝ count).
    n_sp = sum(1 for t, r in mod.items() if sea[t]["sea_ice_contrast"] == "sea_ice" and r["cyanophycin_pair"] == "1")
    n_sm = sum(1 for t, r in mod.items() if sea[t]["sea_ice_contrast"] == "sea_ice" and r["cyanophycin_pair"] != "1")
    n_np = sum(1 for t, r in mod.items() if sea[t]["sea_ice_contrast"] != "sea_ice" and r["cyanophycin_pair"] == "1")
    n_nm = sum(1 for t, r in mod.items() if sea[t]["sea_ice_contrast"] != "sea_ice" and r["cyanophycin_pair"] != "1")
    total = n_sp + n_sm + n_np + n_nm
    n_sea, n_not = n_sp + n_sm, n_np + n_nm
    x_left, width, y0, block_h = 1.70, 8.0, 1.35, 3.15
    h_sea = block_h * (n_sea / total)
    h_not = block_h * (n_not / total)
    mosaic = [
        (y0, h_sea, "sea ice", [(n_sp, "#3D5A73"), (n_sm, "#A9C4CE")]),
        (y0 + h_sea, h_not, "not sea ice", [(n_np, "#7A8F72"), (n_nm, "#D8D8D8")]),
    ]
    for y, h, row_lab, pair in mosaic:
        ax.text(0.02, y + h / 2, row_lab, ha="left", va="center", color=MUTED, fontproperties=fp(5.0))
        n_row = sum(n for n, _ in pair)
        cursor = x_left
        for n, col in pair:
            w = width * (n / n_row) if n_row else 0
            ax.add_patch(Rectangle((cursor, y), w, h, facecolor=col, edgecolor="#FFFFFF", lw=0.55, clip_on=False))
            if n:
                ax.text(
                    cursor + w / 2,
                    y + h / 2,
                    str(n),
                    ha="center",
                    va="center",
                    color="#FFFFFF" if col in ("#3D5A73", "#7A8F72") else INK,
                    fontproperties=fp(5.8),
                )
            cursor += w
    ax.text(x_left + width * 0.22, y0 + block_h + 0.28, "pair+", ha="center", va="top", color=MUTED, fontproperties=fp(5.0))
    ax.text(x_left + width * 0.72, y0 + block_h + 0.28, "pair−", ha="center", va="top", color=MUTED, fontproperties=fp(5.0))
    ax.text(
        0.0,
        y0 + block_h + 0.85,
        f"overall {n_sp}/26 sea ice vs {n_np}/87 not  (n = {total})",
        ha="left",
        va="top",
        color=INK,
        fontproperties=fp(5.2),
    )

    # Within-genus sea-ice pair prevalence with Wilson 95% CI (descriptive).
    ax.text(0.0, 5.55, "within-genus pair rate (sea ice)", ha="left", va="top", color=INK, fontproperties=fp(6.0))
    genus_rows = []
    for g in GENERA:
        tips_g = [t for t, r in mod.items() if r["genus"] == g]
        sea_tips = [t for t in tips_g if sea[t]["sea_ice_contrast"] == "sea_ice"]
        k = sum(1 for t in sea_tips if mod[t]["cyanophycin_pair"] == "1")
        n = len(sea_tips)
        genus_rows.append((g, k, n, *wilson_ci(k, n)))
    bar_x0, bar_w = 3.4, 5.8
    for i, (g, k, n, p, lo, hi) in enumerate(genus_rows):
        y = 6.15 + i * 0.78
        ax.text(0.05, y, GENUS_LABEL[g], ha="left", va="center", color=INK, fontproperties=italic(5.2))
        if n == 0:
            ax.text(bar_x0, y, "no sea-ice genome", ha="left", va="center", color=MUTED, fontproperties=fp(4.8))
            continue
        ax.plot([bar_x0, bar_x0 + bar_w], [y, y], color="#E0E0E0", lw=0.6, solid_capstyle="butt")
        ax.plot([bar_x0 + lo * bar_w, bar_x0 + hi * bar_w], [y, y], color="#3A3A3A", lw=1.1, solid_capstyle="butt")
        ax.plot([bar_x0 + lo * bar_w, bar_x0 + lo * bar_w], [y - 0.12, y + 0.12], color="#3A3A3A", lw=0.7)
        ax.plot([bar_x0 + hi * bar_w, bar_x0 + hi * bar_w], [y - 0.12, y + 0.12], color="#3A3A3A", lw=0.7)
        ax.scatter([bar_x0 + p * bar_w], [y], s=10, color="#3A3A3A", zorder=3, clip_on=False)
        ax.text(bar_x0 + bar_w + 0.15, y, f"{k}/{n}", ha="left", va="center", color=MUTED, fontproperties=fp(5.0))
    ax.text(bar_x0, 9.35, "0", ha="center", va="top", color=MUTED, fontproperties=fp(4.6))
    ax.text(bar_x0 + bar_w, 9.35, "1", ha="center", va="top", color=MUTED, fontproperties=fp(4.6))
    ax.text(
        0.0,
        9.85,
        "20/26 sea-ice genomes are from PRJNA420923.",
        ha="left",
        va="top",
        color=MUTED,
        fontproperties=fp(5.0),
    )


def panel_a(ax_gene, ax_bar, mark="b"):
    ax_gene.set_xlim(0, 10)
    ax_gene.set_ylim(0, 3.2)
    ax_gene.axis("off")
    letter(ax_gene, mark)
    arrow(ax_gene, 0.35, 2.15, 1.85, 0.72, "#D4C6A8", "cphB")
    arrow(ax_gene, 2.85, 7.55, 1.85, 0.72, "#A9C4CE", "cphA")
    ax_gene.annotate(
        "",
        xy=(2.75, 1.15),
        xytext=(2.25, 1.15),
        arrowprops={"arrowstyle": "-", "color": MUTED, "lw": 0.6},
    )
    ax_gene.plot([2.25, 2.25], [1.05, 1.25], color=MUTED, lw=0.6)
    ax_gene.plot([2.75, 2.75], [1.05, 1.25], color=MUTED, lw=0.6)
    ax_gene.text(2.5, 0.82, "213–504 bp", ha="center", va="top", color=MUTED, fontproperties=fp(6.0))
    ax_gene.text(3.9, 2.55, "transcription", ha="center", va="bottom", color=MUTED, fontproperties=fp(6.0))
    ax_gene.annotate(
        "",
        xy=(6.3, 2.48),
        xytext=(4.7, 2.48),
        arrowprops={"arrowstyle": "-|>", "color": MUTED, "lw": 0.6, "mutation_scale": 6},
    )
    ax_gene.text(
        0.35,
        0.28,
        "34/34 adjacent CDS, same contig and strand",
        ha="left",
        va="center",
        color=INK,
        fontproperties=fp(6.5),
    )

    ax_bar.set_xlim(0, 1.05)
    ax_bar.set_ylim(-0.55, 3.55)
    for i, genus in enumerate(reversed(GENERA)):
        pos, n = PAIR[genus]
        ax_bar.barh(i, pos / n, height=0.52, color=GENUS_COLOR[genus], zorder=3)
        ax_bar.text(
            pos / n + 0.02,
            i,
            f"{pos}/{n}",
            ha="left",
            va="center",
            color=INK,
            fontproperties=fp(6.2),
        )
        ax_bar.text(
            -0.02,
            i,
            GENUS_LABEL[genus],
            ha="right",
            va="center",
            color=INK,
            fontproperties=italic(6.4),
        )
    ax_bar.set_yticks([])
    ax_bar.set_xlabel("genomes with the pair", color=INK, fontproperties=fp(6.4))
    ax_bar.tick_params(axis="x", labelsize=6, colors=INK, length=2.5, width=0.4)
    ax_bar.set_xticks([0, 0.5, 1.0])
    for sp in ("top", "right", "left"):
        ax_bar.spines[sp].set_visible(False)
    ax_bar.spines["bottom"].set_color("#C8C8C8")
    ax_bar.spines["bottom"].set_linewidth(0.4)
    ax_bar.tick_params(axis="y", length=0)


def panel_b(ax_heat, ax_sea):
    import numpy as np

    mat = np.array([row for _, row in FAMILIES], dtype=float)
    show = mat
    labels = [fid for fid, _ in FAMILIES]
    ax_heat.imshow(show, cmap="Blues", vmin=0, vmax=11, aspect="auto")
    ax_heat.set_xticks(range(4))
    ax_heat.set_xticklabels([GENUS_LABEL[g] for g in GENERA], fontproperties=italic(5.6), rotation=30, ha="right")
    ax_heat.set_yticks(range(9))
    ax_heat.set_yticklabels(labels, fontproperties=fp(5.6))
    ax_heat.tick_params(length=0, pad=2)
    for i in range(9):
        for j in range(4):
            val = int(show[i, j])
            ax_heat.text(
                j,
                i,
                str(val),
                ha="center",
                va="center",
                color="#FFFFFF" if val >= 6 else INK,
                fontproperties=fp(5.8),
            )
    ax_heat.set_title(
        "direct PF11999 families (n genomes)",
        loc="left",
        color=INK,
        fontproperties=fp(6.2),
        pad=4,
    )
    letter(ax_heat, "b")
    for sp in ax_heat.spines.values():
        sp.set_visible(False)

    sea_genera = ["Cognaticolwellia", "Colwellia_A", "Colwellia"]
    ymap = {g: i for i, g in enumerate(reversed(sea_genera))}
    ax_sea.set_xlim(-0.05, 1.62)
    ax_sea.set_ylim(-0.7, 2.7)
    for genus in sea_genera:
        y = ymap[genus]
        for dx, key, marker in ((-0.13, "keyword", "o"), (0.13, "selected", "s")):
            (sea_pos, sea_n), (non_pos, non_n) = SEA[key][genus]
            # Two x positions stay on the proportion scale; marker distinguishes the definition.
            ax_sea.plot(
                [non_pos / non_n, sea_pos / sea_n],
                [y + dx, y + dx],
                color="#D0D0D0",
                lw=0.6,
                zorder=2,
            )
            ax_sea.scatter(
                [non_pos / non_n],
                [y + dx],
                s=18,
                marker=marker,
                facecolor="#FFFFFF",
                edgecolor=GENUS_COLOR[genus],
                linewidths=0.7,
                zorder=3,
            )
            ax_sea.scatter(
                [sea_pos / sea_n],
                [y + dx],
                s=18,
                marker=marker,
                facecolor=GENUS_COLOR[genus],
                edgecolor=GENUS_COLOR[genus],
                linewidths=0.4,
                zorder=3,
            )
            ax_sea.text(
                1.05,
                y + dx,
                f"{sea_pos}/{sea_n}    {non_pos}/{non_n}",
                ha="left",
                va="center",
                color=INK,
                fontproperties=fp(5.2),
                clip_on=False,
            )
        ax_sea.text(
            -0.05,
            y,
            GENUS_LABEL[genus],
            ha="right",
            va="center",
            color=INK,
            fontproperties=italic(6.0),
            clip_on=False,
        )
    ax_sea.set_yticks([])
    ax_sea.set_xlabel("proportion", color=INK, fontproperties=fp(6.2))
    ax_sea.set_title(
        "sea ice vs not (keyword n=22 · selected n=13)",
        loc="left",
        color=INK,
        fontproperties=fp(5.8),
        pad=4,
    )
    ax_sea.text(1.05, 2.55, "sea     not", ha="left", va="bottom", color=MUTED, fontproperties=fp(5.2), clip_on=False)
    ax_sea.tick_params(axis="x", labelsize=6, colors=INK, length=2.5, width=0.4)
    ax_sea.set_xticks([0, 0.5, 1.0])
    for sp in ("top", "right", "left"):
        ax_sea.spines[sp].set_visible(False)
    ax_sea.spines["bottom"].set_color("#C8C8C8")
    ax_sea.spines["bottom"].set_linewidth(0.4)
    ax_sea.text(
        0.0,
        -0.55,
        "Pseudocolwellia 0/11, no sea-ice genome",
        ha="left",
        va="center",
        color=MUTED,
        fontproperties=fp(5.6),
    )
    ax_sea.scatter([], [], s=18, marker="o", facecolor=INK, edgecolor=INK, label="keyword, sea ice")
    ax_sea.scatter([], [], s=18, marker="o", facecolor="#FFFFFF", edgecolor=INK, label="keyword, not sea ice")
    ax_sea.scatter([], [], s=18, marker="s", facecolor=INK, edgecolor=INK, label="selected family, sea ice")
    ax_sea.scatter([], [], s=18, marker="s", facecolor="#FFFFFF", edgecolor=INK, label="selected family, not sea ice")
    ax_sea.legend(
        frameon=False,
        fontsize=5.2,
        loc="upper left",
        bbox_to_anchor=(0.0, -0.22),
        ncol=2,
        borderaxespad=0,
        handletextpad=0.3,
        columnspacing=0.8,
    )


def panel_c(ax_name, ax, ax_num, mark="c"):
    """One row per estimate: square at the odds ratio, line for the Wald interval."""
    rows = [
        ("Cognaticolwellia", "uncorrected", 2.85, "14.0 (2.37–82.7)"),
        ("Cognaticolwellia", "phylogenetic", 2.05, "1.00 (0.53–1.87)"),
        ("Colwellia", "uncorrected", 0.85, "10.9 (1.20–98.5)"),
        ("Colwellia", "phylogenetic", 0.05, "5.47 (0.70–42.7)"),
    ]
    lookup = {(g, m): (o, lo, hi) for g, m, o, lo, hi in FOREST}
    ymin, ymax = -0.45, 3.55
    for host in (ax_name, ax, ax_num):
        host.set_ylim(ymin, ymax)
    ax.set_xscale("log")
    ax.set_xlim(0.25, 180)
    ax.axvline(1, color="#9A9A9A", lw=0.6, zorder=0)
    cap = 0.13
    for genus, model, y, text in rows:
        odd, lo, hi = lookup[(genus, model)]
        color = GENUS_COLOR[genus]
        ax.plot([lo, hi], [y, y], color=color, lw=0.8, zorder=2, solid_capstyle="butt")
        ax.plot([lo, lo], [y - cap, y + cap], color=color, lw=0.7, zorder=2, solid_capstyle="butt")
        ax.plot([hi, hi], [y - cap, y + cap], color=color, lw=0.7, zorder=2, solid_capstyle="butt")
        ax.scatter([odd], [y], s=18, marker="s", color=color, zorder=3, linewidths=0)
        ax_num.text(0.0, y, text, ha="left", va="center", color=INK, fontproperties=fp(5.8))
    ax_name.text(1.0, 3.25, "Cognaticolwellia", ha="right", va="center", color=INK, fontproperties=italic(6.2))
    ax_name.text(1.0, 1.25, "Colwellia", ha="right", va="center", color=INK, fontproperties=italic(6.2))
    for genus, model, y, _ in rows:
        ax_name.text(1.0, y, model, ha="right", va="center", color=MUTED, fontproperties=fp(5.6))
    ax_num.text(0.0, 3.25, "OR (95% CI)", ha="left", va="center", color=MUTED, fontproperties=fp(5.6))
    ax.set_yticks([])
    ax.set_xlabel("odds ratio, cold / temperate", color=INK, fontproperties=fp(6.4))
    ax.set_xticks([0.5, 1, 10, 100])
    ax.set_xticklabels(["0.5", "1", "10", "100"])
    ax.tick_params(axis="x", labelsize=6, colors=INK, length=2.5, width=0.4)
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    ax.spines["bottom"].set_color("#C8C8C8")
    ax.spines["bottom"].set_linewidth(0.4)
    ax_name.axis("off")
    ax_num.axis("off")
    letter(ax_name, mark)


def _hex_to_rgb(h):
    h = h.lstrip("#")
    return tuple(int(h[i : i + 2], 16) for i in (0, 2, 4))


def _rgb_to_hex(rgb):
    return "#{:02X}{:02X}{:02X}".format(*(max(0, min(255, int(round(c)))) for c in rgb))


def _lerp_hex(c0, c1, t):
    """Linear blend of two hex colors; t in [0, 1]."""
    t = max(0.0, min(1.0, float(t)))
    a, b = _hex_to_rgb(c0), _hex_to_rgb(c1)
    return _rgb_to_hex(tuple(a[i] + (b[i] - a[i]) * t for i in range(3)))


def _ink_on(face):
    r, g, b = _hex_to_rgb(face)
    y = (0.299 * r + 0.587 * g + 0.114 * b) / 255.0
    return "#FFFFFF" if y < 0.55 else "#2C2C2C"


def _draw_rate_cell(ax, x, w, ty, by, cell, p, lo, hi, n, ink, face, track):
    """k/n label + Wilson CI track at (ty, by) within column [x, x+w]. n=0 → label only."""
    # Split ratio and percent with clear vertical gap (tip-row units ≈ 1.0).
    lines = cell.split("\n")
    if len(lines) == 2:
        ax.text(x + w / 2, ty - 0.48, lines[0], ha="center", va="center", color=ink, fontproperties=fp(4.2), zorder=5, clip_on=False)
        ax.text(x + w / 2, ty + 0.48, lines[1], ha="center", va="center", color=ink, fontproperties=fp(4.0), zorder=5, clip_on=False)
    else:
        ax.text(x + w / 2, ty, cell, ha="center", va="center", color=ink, fontproperties=fp(4.2), zorder=5, clip_on=False)
    if n <= 0:
        return
    pad = w * 0.12
    bx0, bx1 = x + pad, x + w - pad
    ax.plot([bx0, bx1], [by, by], color=track, lw=0.85, solid_capstyle="butt", zorder=5)
    ax.plot([bx1, bx1], [by - 0.12, by + 0.12], color=track, lw=0.75, zorder=5)
    ax.plot(
        [bx0 + lo * (bx1 - bx0), bx0 + hi * (bx1 - bx0)],
        [by, by],
        color=ink,
        lw=2.0,
        solid_capstyle="butt",
        zorder=6,
    )
    ax.scatter(
        [bx0 + p * (bx1 - bx0)],
        [by],
        s=18,
        color=ink,
        edgecolor=face,
        linewidths=0.45,
        zorder=7,
        clip_on=False,
    )


def _draw_genus_rate_pair(ax, tips, meta, sea_detail, runs, xs, widths, keys, titles, present_fn, lo_face, hi_face, empty_face, track, sea_key):
    """Genus-block carriage: fill colour scales with k/n (low→hi); n=0 uses empty_face."""
    for key, title in zip(keys, titles):
        xc = xs[key] + widths[key] / 2
        ax.text(
            xc,
            -1.05,
            title,
            ha="left",
            va="bottom",
            rotation=55,
            rotation_mode="anchor",
            color=INK,
            fontproperties=fp(4.8),
            clip_on=False,
        )

    for g, y0, y1 in runs:
        top = min(y0, y1) - 0.42
        tip_bot = max(y0, y1) + 0.42
        mid = (top + tip_bot) / 2
        ty, by = mid - 0.40, mid + 1.05
        tips_g = [t.name for t in tips if meta[t.name]["genus"] == g]
        groups = [
            (keys[0], [t for t in tips_g if sea_detail[t]["sea_ice_contrast"] != "sea_ice"]),
            (keys[1], [t for t in tips_g if sea_detail[t]["sea_ice_contrast"] == "sea_ice"]),
        ]
        for key, group in groups:
            x = xs[key]
            w = widths[key]
            if group:
                k = sum(1 for t in group if present_fn(t))
                n = len(group)
                p, lo, hi = wilson_ci(k, n)
                cell = f"{k}/{n}\n({100 * p:.0f}%)"
                face = _lerp_hex(lo_face, hi_face, p)
            else:
                # No genomes in this stratum (e.g. Pseudocolwellia has no sea-ice genome).
                k, n, p, lo, hi = 0, 0, 0.0, 0.0, 0.0
                cell = "n = 0"
                face = empty_face
            ink = _ink_on(face)
            ax.add_patch(Rectangle((x, top), w, tip_bot - top, facecolor=face, edgecolor="none", zorder=3, clip_on=False))
            if key == sea_key:
                ax.plot([x, x], [top, tip_bot], color="#FFFFFF", lw=0.9, solid_capstyle="butt", zorder=4)

            _draw_rate_cell(ax, x, w, ty, by, cell, p, lo, hi, n, ink, face, track)


def _draw_genus_seaice_rate_columns(ax, tips, meta, mod, sea_detail, runs, xs, widths):
    """Two columns left of IBP: non-sea-ice | sea-ice cyanophycin-pair carriage per genus."""
    _draw_genus_rate_pair(
        ax,
        tips,
        meta,
        sea_detail,
        runs,
        xs,
        widths,
        keys=("non_sea", "sea"),
        titles=("not sea ice", "sea ice"),
        present_fn=lambda t: mod[t]["cyanophycin_pair"] == "1",
        lo_face="#EAEEF2",
        hi_face="#7A96A8",
        empty_face="#E8E8E8",
        track="#B8C9D4",
        sea_key="sea",
    )


def _draw_genus_ibp_seaice_rate_columns(ax, tips, meta, sea_detail, runs, xs, widths, ibp_copies):
    """Two columns right of IBP: non-sea-ice | sea-ice PF11999 direct-screen carriage per genus."""
    _draw_genus_rate_pair(
        ax,
        tips,
        meta,
        sea_detail,
        runs,
        xs,
        widths,
        keys=("ibp_non_sea", "ibp_sea"),
        titles=("IBP not", "IBP sea"),
        present_fn=lambda t: ibp_copies.get(t, 0) > 0,
        lo_face="#E8EBE7",
        hi_face="#7A8F72",
        empty_face="#E8E8E8",
        track="#C5D4C8",
        sea_key="ibp_sea",
    )


def panel_tree(ax, seaice_scheme=None):
    """Vertical phylogram. First tip at the top, same order as Figure 3. Strips sit to the right of the tips.

    seaice_scheme: None or one of A–F preview encodings (see write_seaice_scheme_previews).
    """
    meta = {
        r["tree_tip"]: r
        for r in csv.DictReader(
            open(ROOT / "Colwellia_8/补充表/Table_S1_113基因组主标签.tsv", encoding="utf-8"),
            delimiter="\t",
        )
    }
    mod = {
        r["tree_tip"]: r
        for r in csv.DictReader(
            open(
                ROOT / "Colwellia_8/写作数据包_65cold_48temperate/03_预指定模块_cyanophycin_IBP/模块逐基因组_65cold_48temperate.tsv",
                encoding="utf-8",
            ),
            delimiter="\t",
        )
    }
    sea_detail = load_sea_ice_detail() if seaice_scheme else {}
    # PF11999 IBP: protein copy number per tip (direct screen).
    ibp_rows = [
        r
        for r in csv.DictReader(
            open(
                ROOT / "Colwellia_8/全113株功能机制核验_20261020/results/PF11999_domain_tip_mapping.tsv",
                encoding="utf-8",
            ),
            delimiter="\t",
        )
        if r["GA_pass"] == "True" and float(r["hmm_coverage"]) >= 0.6
    ]
    ibp_genes: dict[str, set[str]] = defaultdict(set)
    for r in ibp_rows:
        ibp_genes[r["genome"]].add(r["gene"])
    ibp_copies = {g: len(genes) for g, genes in ibp_genes.items()}
    loci = {
        r["tree_tip"]: r
        for r in csv.DictReader(
            open(
                ROOT / "Colwellia_8/机制深化_20261017/results/cyanophycin_34_loci_sequence_verified.tsv",
                encoding="utf-8",
            ),
            delimiter="\t",
        )
    }

    tree = Phylo.read(ROOT / "Colwellia_8/trees/07_colwelliafaa.tre-b1000.figtree_increase.treefile", "newick")
    ingroup = next(c for c in tree.root.clades if not (c.name or "").startswith("o_"))

    def layout(clade, depth, tips):
        if clade.is_terminal():
            clade._y = float(len(tips))
            clade._x = depth
            tips.append(clade)
            return
        for child in clade.clades:
            layout(child, depth + (child.branch_length or 0.0), tips)
        # Midpoint of the two daughter branches, so the stem meets the crossbar in its centre.
        clade._y = sum(c._y for c in clade.clades) / len(clade.clades)
        clade._x = depth

    tips = []
    layout(ingroup, 0.0, tips)
    missing = [t.name for t in tips if t.name not in meta or t.name not in mod]
    if missing:
        raise SystemExit(f"tree tips missing from tables: {missing[:3]}")
    genus_of = {name: rec["genus"] for name, rec in meta.items()}

    def mono(clade):
        names = {genus_of.get(t.name) for t in clade.get_terminals()}
        names.discard(None)
        return next(iter(names)) if len(names) == 1 else None

    def stroke(clade):
        if clade.is_terminal():
            return
        # Same join as Figure 3: one crossbar on the parent, one stem per child.
        g = mono(clade)
        bar = GENUS_COLOR[g] if g else "#4E4E4E"
        ys = [c._y for c in clade.clades]
        ax.plot([clade._x, clade._x], [min(ys), max(ys)], color=bar, lw=0.9, solid_capstyle="butt", zorder=2)
        for child in clade.clades:
            cg = mono(child)
            col = GENUS_COLOR[cg] if cg else "#4E4E4E"
            ax.plot([clade._x, child._x], [child._y, child._y], color=col, lw=0.9, solid_capstyle="butt", zorder=2)
            stroke(child)

    depth = max(t._x for t in tips)
    # Genus strip stays; everything after it (source/cph/IBP cells + cassette gap) ×1.2.
    after_genus = 1.2
    col_w, genus_w = 0.055 * 1.2 * after_genus, 0.022
    col_gap = 0.012 * after_genus
    need_mark_lane = seaice_scheme in {"B", "E"}
    need_brace = seaice_scheme == "B"
    need_margin_f = seaice_scheme == "F"
    mark_gap = 0.034 if need_mark_lane else 0.0
    x0 = depth + 0.04 + mark_gap
    keys = ["genus", "source", "cphA", "cphB", "IBP"]
    xs, widths = {}, {}
    cursor = x0
    # Mid-gap: cassette + intergenic curve take the width freed by dropping rate columns.
    mid_total = (cursor - (-0.02)) / 7.0 * 4.0 * 1.2 * after_genus * 1.35 * 1.55
    cassette_w = mid_total * 0.68
    curve_w = mid_total * 0.32  # intergenic-bp lane
    cassette_x0 = None
    curve_x0 = None
    for key in keys:
        w = genus_w if key == "genus" else col_w
        if key == "IBP":
            # cassette + intergenic curve, then IBP strip.
            cassette_x0 = cursor + col_gap * 0.3
            curve_x0 = cassette_x0 + cassette_w
            cursor = curve_x0 + curve_w + col_gap * 0.5
        xs[key] = cursor
        widths[key] = w
        cursor += w + (col_gap if key != "genus" else 0.012)
    # After IBP strip: copy-number ECG only (no sea-ice carriage columns).
    xs["ibp_curve"] = cursor
    widths["ibp_curve"] = curve_w
    cursor = xs["ibp_curve"] + curve_w + col_gap * 0.5
    x_right = cursor - col_gap + (0.08 if need_margin_f else 0.04)
    x_left = -0.085 if need_brace else -0.02
    ax.set_xlim(x_left, x_right)
    ax.set_ylim(len(tips) + 1.6, -15.0)
    ax.axis("off")
    stroke(ingroup)
    half = 0.42
    # C: pale row bands from the tree stem through IBP copies.
    if seaice_scheme == "C":
        band_x0 = 0.0
        band_x1 = xs["ibp_curve"] + widths["ibp_curve"]
        for tip in tips:
            if sea_detail[tip.name]["sea_ice_contrast"] == "sea_ice":
                ax.add_patch(
                    Rectangle(
                        (band_x0, tip._y - half),
                        band_x1 - band_x0,
                        half * 2,
                        facecolor="#E8F0F4",
                        edgecolor="none",
                        zorder=1,
                        clip_on=False,
                    )
                )
    source_c = {"cold": "#6FA4C4", "temperate": "#D4A59A"}
    pair_c = "#7A96A8"
    on = {"cphA": pair_c, "cphB": pair_c, "IBP": "#7A8F72"}
    off = "#E4E4E4"
    for tip in tips:
        rec = mod[tip.name]
        env = meta[tip.name]["env_class_master"]
        n_ibp = ibp_copies.get(tip.name, 0)
        present = {
            "source": source_c[env],
            "cphA": on["cphA"] if rec["cphA_selected"] == "1" else off,
            "cphB": on["cphB"] if rec["cyanophycinase_selected"] == "1" else off,
            "IBP": on["IBP"] if n_ibp else off,
        }
        for key in ("source", "cphA", "cphB", "IBP"):
            ax.add_patch(
                Rectangle((xs[key], tip._y - half), widths[key], half * 2, facecolor=present[key], edgecolor="none", zorder=3)
            )
    # B: tip triangles + PRJNA420923 braces.
    if seaice_scheme == "B":
        tri_x = depth + 0.018
        prj_ys = []
        for tip in tips:
            rec = sea_detail[tip.name]
            if rec["sea_ice_contrast"] == "sea_ice":
                draw_tip_triangle(ax, tri_x, tip._y, size=0.030)
                if rec["bioproject"] == "PRJNA420923":
                    prj_ys.append(tip._y)
        brace_x = -0.055
        runs = contiguous_y_runs(prj_ys)
        for y0, y1 in runs:
            pad = 0.35 if y0 != y1 else 0.22
            draw_vertical_brace(ax, brace_x, y0 - pad, y1 + pad, tip=0.014)
        if runs:
            y0, y1 = max(runs, key=lambda r: r[1] - r[0])
            ax.text(
                brace_x - 0.012,
                (y0 + y1) / 2,
                "PRJNA420923",
                ha="right",
                va="center",
                rotation=90,
                rotation_mode="anchor",
                color="#3A3A3A",
                fontproperties=fp(5.2),
                clip_on=False,
                zorder=6,
            )
        ax.text(
            tri_x,
            -1.05,
            "▲ sea ice",
            ha="left",
            va="bottom",
            rotation=55,
            rotation_mode="anchor",
            color="#3A3A3A",
            fontproperties=fp(4.6),
            clip_on=False,
        )
    # E: sparse tick marks only (26 short lines); not a filled gene-style column.
    if seaice_scheme == "E":
        tick_x0 = depth + 0.012
        tick_x1 = depth + 0.038
        for tip in tips:
            if sea_detail[tip.name]["sea_ice_contrast"] == "sea_ice":
                ax.plot(
                    [tick_x0, tick_x1],
                    [tip._y, tip._y],
                    color="#3A3A3A",
                    lw=1.15,
                    solid_capstyle="butt",
                    zorder=6,
                    clip_on=False,
                )
        ax.text(
            (tick_x0 + tick_x1) / 2,
            -1.05,
            "sea ice",
            ha="left",
            va="bottom",
            rotation=55,
            rotation_mode="anchor",
            color="#3A3A3A",
            fontproperties=fp(4.6),
            clip_on=False,
        )
    runs = []
    for tip in tips:
        g = meta[tip.name]["genus"]
        if not runs or runs[-1][0] != g:
            runs.append([g, tip._y, tip._y])
        else:
            runs[-1][2] = tip._y
    for g, y0, y1 in runs:
        top, bot = min(y0, y1) - 0.5, max(y0, y1) + 0.5
        ax.add_patch(
            Rectangle((xs["genus"], top), widths["genus"], bot - top, facecolor=GENUS_COLOR[g], edgecolor="none", zorder=3)
        )
    for key in ("source", "cphA", "cphB", "IBP"):
        ax.text(
            xs[key] + col_w / 2,
            -1.05,
            key,
            ha="left",
            va="bottom",
            rotation=55,
            rotation_mode="anchor",
            color=INK,
            fontproperties=fp(5.0),
            clip_on=False,
        )
    # Four-gene module strip: IadA/MurE caps hug the cph cassette (not lane edges).
    pad = cassette_w * 0.04
    inner0, inner1 = cassette_x0 + pad, cassette_x0 + cassette_w - pad
    span = inner1 - inner0
    cphb_c, cpha_c = "#D4C6A8", "#A9C4CE"
    mure_c, iada_c = "#C4A05A", "#8B84B8"  # MurE ochre (not IBP sage #7A8F72)
    gene_h = 0.62 * 1.2 * 1.15  # modest extra scale on arrow height
    gene_len = 1.15  # modest extra scale on drawn gene length vs gap
    flank_w = span * 0.070  # slightly more visible IadA / MurE caps
    flank_gap = span * 0.008
    # Reserve room for both caps; scale cphB–spacer–cphA inside the remaining span.
    core_span = span - 2 * (flank_w + flank_gap)

    def locus_bp(row):
        a0, a1 = int(row["cphA_start"]), int(row["cphA_end"])
        b0, b1 = int(row["cyanophycinase_start"]), int(row["cyanophycinase_end"])
        return abs(a1 - a0) + 1, abs(b1 - b0) + 1, int(row["intergenic_bp"])

    # Genes at fixed lengths so only the labeled intergenic spacer scales with bp
    # (avoids e.g. short cphB making a 222 bp spacer row look shorter than 215 bp).
    ig_boost = 6.0
    la_fix = sorted(locus_bp(r)[0] for r in loci.values())[len(loci) // 2]
    lb_fix = sorted(locus_bp(r)[1] for r in loci.values())[len(loci) // 2]
    max_bp = la_fix * gene_len + lb_fix * gene_len + max(locus_bp(r)[2] for r in loci.values()) * ig_boost
    bp_scale = core_span / max_bp
    wa = la_fix * gene_len * bp_scale
    wb = lb_fix * gene_len * bp_scale
    gene_tail = inner0  # rightmost gene end across tips; curve origin sits at this edge
    for tip in tips:
        row = loci.get(tip.name)
        if row is None:
            continue
        _, _, ig = locus_bp(row)
        y = tip._y
        gap = ig * ig_boost * bp_scale
        # All 34 loci drawn in one transcriptional orientation (left → right):
        # IadA → cphB → cphA → MurE (cphB upstream of cphA). Contig strand ignored.
        x = inner0
        tip_gene(ax, x, x + flank_w, y, gene_h * 0.98, iada_c, "+")
        x += flank_w + flank_gap
        xb0, xb1 = x, x + wb
        tip_gene(ax, xb0, xb1, y, gene_h, cphb_c, "+")
        x = xb1 + gap
        xa0, xa1 = x, x + wa
        tip_gene(ax, xa0, xa1, y, gene_h, cpha_c, "+")
        x = xa1 + flank_gap
        tip_gene(ax, x, x + flank_w, y, gene_h * 0.98, mure_c, "+")
        gx0, gx1 = xb1, xa0
        gene_tail = max(gene_tail, x + flank_w)
        ax.text(
            (gx0 + gx1) / 2,
            y,
            f"{ig} bp",
            ha="center",
            va="center",
            color=MUTED,
            fontproperties=fp(3.4),
            clip_on=False,
            zorder=5,
        )
        # D: locus-level mark on the 34 cassette rows that are sea-ice genomes (21/34).
        if seaice_scheme == "D" and sea_detail[tip.name]["sea_ice_contrast"] == "sea_ice":
            ax.scatter(
                [inner0 - 0.012],
                [y],
                s=9,
                marker="D",
                facecolor="#3A3A3A",
                edgecolor="none",
                zorder=6,
                clip_on=False,
            )
    # Intergenic-bp curve: gene-tail edge = 0; no pair → 0; pair → true intergenic bp.
    curve0 = gene_tail + (curve_x0 - cassette_x0) * 0.02
    # Keep curve inside the reserved curve lane (before IBP strip).
    curve1 = min(curve_x0 + curve_w * 0.92, xs["IBP"] - col_gap * 0.35)
    ig_max = max((int(r["intergenic_bp"]) for r in loci.values()), default=504)
    ig_max = max(ig_max, 520)

    def ig_x(val):
        return curve0 + (val / ig_max) * (curve1 - curve0)

    # Light guides at 0 / 250 / 500; one continuous diagonal polyline.
    y_top, y_bot = tips[0]._y - 0.55, tips[-1]._y + 0.55
    for tick in (0, 250, 500):
        if tick <= ig_max:
            ax.plot(
                [ig_x(tick), ig_x(tick)],
                [y_top, y_bot],
                color="#E8E8E8",
                lw=0.45,
                ls=(0, (1.2, 1.2)),
                zorder=2,
                solid_capstyle="butt",
            )
            if tick > 0:
                ax.text(
                    ig_x(tick),
                    -1.05,
                    str(tick),
                    ha="center",
                    va="bottom",
                    color=MUTED,
                    fontproperties=fp(4.2),
                    clip_on=False,
                )
    ax.text(
        (curve0 + curve1) / 2,
        -2.55,
        "intergenic bp",
        ha="center",
        va="top",
        color=MUTED,
        fontproperties=fp(4.6),
        clip_on=False,
    )
    curve_xy = []
    for tip in tips:
        row = loci.get(tip.name)
        val = int(row["intergenic_bp"]) if row is not None else 0
        curve_xy.append((ig_x(val), tip._y, val))
    ax.plot(
        [p[0] for p in curve_xy],
        [p[1] for p in curve_xy],
        color="#3D5A73",
        lw=0.85,
        solid_capstyle="round",
        solid_joinstyle="round",
        zorder=5,
        clip_on=False,
    )
    for x, y, val in curve_xy:
        ax.scatter(
            [x],
            [y],
            s=5 if val else 3,
            color="#3D5A73" if val else "#B0B0B0",
            edgecolor="none",
            zorder=6,
            clip_on=False,
        )
    # IBP copy-number ECG: same lane width / style as intergenic-bp curve.
    ibp_c0 = xs["ibp_curve"] + widths["ibp_curve"] * 0.04
    ibp_c1 = xs["ibp_curve"] + widths["ibp_curve"] * 0.92
    ibp_max = max(ibp_copies.values(), default=8)
    ibp_max = max(ibp_max, 8)

    def ibp_x(val):
        return ibp_c0 + (val / ibp_max) * (ibp_c1 - ibp_c0)

    # All tips are drawn, including 0-copy (no-hit) genomes as grey dots at the origin.
    for tick in (0, 2, 4, 6, 8):
        if tick <= ibp_max:
            ax.plot(
                [ibp_x(tick), ibp_x(tick)],
                [y_top, y_bot],
                color="#E8E8E8",
                lw=0.45,
                ls=(0, (1.2, 1.2)),
                zorder=2,
                solid_capstyle="butt",
            )
            ax.text(
                ibp_x(tick),
                -1.05,
                str(tick),
                ha="center",
                va="bottom",
                color=MUTED,
                fontproperties=fp(4.2),
                clip_on=False,
            )
    ax.text(
        (ibp_c0 + ibp_c1) / 2,
        -2.55,
        "IBP copies",
        ha="center",
        va="top",
        color=MUTED,
        fontproperties=fp(4.6),
        clip_on=False,
    )
    ibp_curve_xy = [(ibp_x(ibp_copies.get(tip.name, 0)), tip._y, ibp_copies.get(tip.name, 0)) for tip in tips]
    ax.plot(
        [p[0] for p in ibp_curve_xy],
        [p[1] for p in ibp_curve_xy],
        color="#7A8F72",
        lw=0.85,
        solid_capstyle="round",
        solid_joinstyle="round",
        zorder=5,
        clip_on=False,
    )
    for x, y, val in ibp_curve_xy:
        ax.scatter(
            [x],
            [y],
            s=5 if val else 3,
            color="#7A8F72" if val else "#B0B0B0",
            edgecolor="none",
            zorder=6,
            clip_on=False,
        )
    if seaice_scheme == "D":
        n_sea_loc = sum(1 for t in loci if sea_detail[t]["sea_ice_contrast"] == "sea_ice")
        ax.text(
            inner0 - 0.012,
            -1.05,
            f"sea-ice locus ({n_sea_loc}/34)",
            ha="left",
            va="bottom",
            rotation=55,
            rotation_mode="anchor",
            color="#3A3A3A",
            fontproperties=fp(4.4),
            clip_on=False,
        )
    # F: within-genus sea-ice vs not pair-rate dots at the right of each genus block.
    if seaice_scheme == "F":
        fx0 = xs["IBP"] + widths["IBP"] + 0.025
        fx1 = fx0 + 0.16
        ax.text(
            (fx0 + fx1) / 2,
            -1.05,
            "pair rate",
            ha="left",
            va="bottom",
            rotation=55,
            rotation_mode="anchor",
            color=MUTED,
            fontproperties=fp(4.4),
            clip_on=False,
        )
        genus_runs = []
        for tip in tips:
            g = meta[tip.name]["genus"]
            if not genus_runs or genus_runs[-1][0] != g:
                genus_runs.append([g, tip._y, tip._y])
            else:
                genus_runs[-1][2] = tip._y
        for g, y0, y1 in genus_runs:
            mid = (y0 + y1) / 2
            tips_g = [t.name for t in tips if meta[t.name]["genus"] == g]
            sea_g = [t for t in tips_g if sea_detail[t]["sea_ice_contrast"] == "sea_ice"]
            non_g = [t for t in tips_g if sea_detail[t]["sea_ice_contrast"] != "sea_ice"]
            ax.plot([fx0, fx1], [mid, mid], color="#E0E0E0", lw=0.5, zorder=5, clip_on=False)
            for group, mkr, yoff in ((sea_g, "o", -0.18), (non_g, "s", 0.18)):
                if not group:
                    continue
                k = sum(1 for t in group if mod[t]["cyanophycin_pair"] == "1")
                p = k / len(group)
                ax.scatter(
                    [fx0 + p * (fx1 - fx0)],
                    [mid + yoff],
                    s=12,
                    marker=mkr,
                    facecolor="#3A3A3A" if mkr == "o" else "#FFFFFF",
                    edgecolor="#3A3A3A",
                    lw=0.6,
                    zorder=6,
                    clip_on=False,
                )
            ax.text(fx1 + 0.01, mid - 0.18, "sea", ha="left", va="center", color=MUTED, fontproperties=fp(3.6), clip_on=False)
            ax.text(fx1 + 0.01, mid + 0.18, "not", ha="left", va="center", color=MUTED, fontproperties=fp(3.6), clip_on=False)
    # Header above the cassette (inverted y: more negative is higher on the page).
    # Labels match fixed transcriptional order: IadA → cphB → cphA → MurE.
    xi_lab = inner0 + flank_w * 0.5
    xb_lab = inner0 + flank_w + flank_gap + core_span * 0.18
    xa_lab = inner0 + flank_w + flank_gap + core_span * 0.72
    xm_lab = inner1 - flank_w * 0.5
    y_title, y_br = -11.2, -9.4
    y_name, y_role, y_arrow = -7.6, -6.3, -0.55
    ax.text(
        (inner0 + inner1) / 2,
        y_title,
        "functional system (cyanophycin)",
        ha="center",
        va="top",
        color=INK,
        fontproperties=fp(5.0),
        clip_on=False,
        zorder=5,
    )
    ax.plot(
        [inner0, inner0, inner1, inner1],
        [y_br - 0.55, y_br, y_br, y_br - 0.55],
        color="#6E6E6E",
        lw=0.7,
        solid_capstyle="butt",
        solid_joinstyle="miter",
        clip_on=False,
        zorder=5,
    )
    # Gene names bold+larger; roles bold but tighter so neighbours do not collide.
    ax.text(xi_lab - 0.012, y_name, "IadA", ha="center", va="top", color=iada_c, fontproperties=fp(5.6, "bold"), clip_on=False, zorder=5)
    ax.text(xb_lab, y_name, "cphB", ha="center", va="top", color=cphb_c, fontproperties=fp(6.0, "bold"), clip_on=False, zorder=5)
    ax.text(xb_lab - 0.010, y_role, "mobilization", ha="center", va="top", color=cphb_c, fontproperties=fp(5.0, "bold"), clip_on=False, zorder=5)
    ax.text(xa_lab, y_name, "cphA", ha="center", va="top", color=cpha_c, fontproperties=fp(6.0, "bold"), clip_on=False, zorder=5)
    ax.text(xa_lab + 0.010, y_role, "synthesis", ha="center", va="top", color=cpha_c, fontproperties=fp(5.0, "bold"), clip_on=False, zorder=5)
    ax.text(xm_lab + 0.012, y_name, "MurE", ha="center", va="top", color=mure_c, fontproperties=fp(5.6, "bold"), clip_on=False, zorder=5)
    for x, col in ((xb_lab, cphb_c), (xa_lab, cpha_c)):
        ax.annotate(
            "",
            xy=(x, y_arrow),
            xytext=(x, y_role + 0.85),
            arrowprops={"arrowstyle": "-|>", "color": col, "lw": 0.7, "mutation_scale": 5.5},
            clip_on=False,
            zorder=5,
        )
    letter(ax, "a")


SCHEME_BLURB = {
    "A": "A · corner mosaic only (no tip encoding)",
    "B": "B · tip ▲ + PRJNA420923 braces",
    "C": "C · sea-ice row background bands",
    "D": "D · locus marks on sea-ice cassettes (21/34)",
    "E": "E · sparse tick column (26 lines)",
    "F": "F · genus-block pair-rate dots (sea vs not)",
}


def write_seaice_scheme_previews():
    """One preview page per sea-ice display scheme A–F."""
    OUT.mkdir(parents=True, exist_ok=True)
    for scheme in ("A", "B", "C", "D", "E", "F"):
        fig = plt.figure(figsize=(8.27, 11.69), dpi=160)
        fig.patch.set_facecolor(PAPER)
        left = 0.045 if scheme == "B" else 0.02
        width = 0.30 if scheme in {"B", "F"} else 0.255
        ax_tree = fig.add_axes([left, 0.14, width, 0.765])
        panel_tree(ax_tree, seaice_scheme=scheme if scheme != "A" else None)
        if scheme == "A":
            ax_mosaic = fig.add_axes([0.48, 0.42, 0.44, 0.42])
            panel_seaice_mosaic(ax_mosaic)
            ax_mosaic.text(
                -0.02,
                -0.02,
                "c",
                transform=ax_mosaic.transAxes,
                ha="left",
                va="top",
                color=INK,
                fontproperties=fp(10, "bold"),
                clip_on=False,
            )
        fig.text(
            0.02,
            0.975,
            SCHEME_BLURB[scheme],
            ha="left",
            va="top",
            color=INK,
            fontproperties=fp(8.0),
        )
        fig.text(
            0.02,
            0.955,
            "Sea-ice status is sampling metadata only; strongly confounded with BioProject (20/26 from PRJNA420923).",
            ha="left",
            va="top",
            color=MUTED,
            fontproperties=fp(5.2),
        )
        pdf = OUT / f"Fig4_seaice_scheme_{scheme}_preview.pdf"
        fig.savefig(pdf, format="pdf")
        fig.savefig(pdf.with_suffix(".png"), format="png", dpi=180)
        plt.close(fig)
        print(pdf)


def write_seaice_ba_preview():
    """Combined B+A recommendation preview."""
    fig = plt.figure(figsize=(8.27, 11.69), dpi=160)
    fig.patch.set_facecolor(PAPER)
    ax_tree = fig.add_axes([0.045, 0.14, 0.30, 0.765])
    ax_mosaic = fig.add_axes([0.52, 0.48, 0.40, 0.38])
    panel_tree(ax_tree, seaice_scheme="B")
    panel_seaice_mosaic(ax_mosaic)
    fig.text(0.02, 0.975, "B+A · recommended combination", ha="left", va="top", color=INK, fontproperties=fp(8.0))
    OUT.mkdir(parents=True, exist_ok=True)
    pdf = OUT / "Fig4_cph_IBP_seaice_BA_preview.pdf"
    fig.savefig(pdf, format="pdf")
    fig.savefig(pdf.with_suffix(".png"), format="png", dpi=200)
    plt.close(fig)
    print(pdf)


def main():
    # A4 portrait: tree fills page; legend flush to the right edge.
    fig = plt.figure(figsize=(8.27, 11.69), dpi=160)
    fig.patch.set_facecolor(PAPER)
    margin_l, margin_r, margin_t, margin_b = 0.015, 0.012, 0.012, 0.018
    leg_w, leg_h, gap = 1.55 / 8.27, 0.70, 0.012
    tree_w = 1.0 - margin_l - margin_r - gap - leg_w
    tree_h = 1.0 - margin_t - margin_b
    tree_b = margin_b
    ax_tree = fig.add_axes([margin_l, tree_b, tree_w, tree_h])
    ax_leg = fig.add_axes([1.0 - margin_r - leg_w, 0.20, leg_w, leg_h])

    panel_tree(ax_tree, seaice_scheme="C")
    _draw_panel_a_legend(ax_leg)
    OUT.mkdir(parents=True, exist_ok=True)
    pdf = OUT / "Fig4_cph_IBP.pdf"
    png = OUT / "Fig4_cph_IBP.png"
    fig.savefig(pdf, format="pdf")
    fig.savefig(png, format="png", dpi=200)
    plt.close(fig)
    print(pdf)
    write_a4()
    # Genome×family matrix + definition / annotation / 2×2 / sea-ice Fisher tables.
    import importlib.util

    _sup = ROOT / "Colwellia_8/scripts/write_fig4_ibp_support.py"
    _spec = importlib.util.spec_from_file_location("write_fig4_ibp_support", _sup)
    _mod = importlib.util.module_from_spec(_spec)
    assert _spec.loader is not None
    _spec.loader.exec_module(_mod)
    _mod.main()


def write_a4():
    """Neighbourhood schematic and the forest plot on one A4 page."""
    fig = plt.figure(figsize=(8.27, 11.69), dpi=160)
    fig.patch.set_facecolor(PAPER)
    gs = fig.add_gridspec(
        2, 1, height_ratios=[1.0, 1.05],
        left=0.10, right=0.96, top=0.96, bottom=0.05, hspace=0.16,
    )
    gs_a = gs[0, 0].subgridspec(2, 1, height_ratios=[1.05, 1.0], hspace=0.06)
    ax_gene = fig.add_subplot(gs_a[0, 0])
    ax_bar = fig.add_subplot(gs_a[1, 0])
    gs_c = gs[1, 0].subgridspec(1, 3, width_ratios=[1.05, 1.25, 1.15], wspace=0.05)
    ax_name = fig.add_subplot(gs_c[0, 0])
    ax_or = fig.add_subplot(gs_c[0, 1])
    ax_num = fig.add_subplot(gs_c[0, 2])
    panel_a(ax_gene, ax_bar, mark="a")
    panel_c(ax_name, ax_or, ax_num, mark="b")
    out = OUT / "Fig4_cph_neighbourhood_forest_A4.pdf"
    fig.savefig(out, format="pdf")
    fig.savefig(out.with_suffix(".png"), format="png", dpi=160)
    plt.close(fig)
    print(out)


if __name__ == "__main__":
    main()
