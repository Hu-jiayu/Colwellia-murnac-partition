#!/usr/bin/env python3
"""Compose Fig. 3 (MurNAc) on portrait A4 as a / b / c.

  a  two-route schematic
  b  genus × gene prevalence, with genus totals
  c  two neighbourhood frames

GCF2651 is omitted here (separate BGC figure).
"""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pymupdf
from Bio import Phylo
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle

ROOT = Path("/Users/hujiayu/Desktop/cursor/12_case_Colwellia/Colwellia_8")
PATHWAY = ROOT / "图件" / "figure-last" / "Fig3_pathway.pdf"
TREE_NWK = ROOT / "trees" / "07_colwelliafaa.tre-b1000.figtree_increase.treefile"
META = ROOT / "补充表" / "Table_S1_113基因组主标签.tsv"
S5 = ROOT / "补充表" / "Table_S5_MurNAc选定家族_逐基因组.tsv"
LOCI = ROOT / "图件" / "figure-last" / "Fig3_amgk_muru_neighborhood.pdf"
HEAT_PDF = ROOT / "图件" / "figure-last" / "Fig3_MurNAc_prevalence_heatmap.pdf"
CROWN_PDF = ROOT / "图件" / "figure-last" / "Fig3_fig1_crown.pdf"
BRANCH_PDF = ROOT / "图件" / "figure-last" / "Fig3_fig1_tree_horizontal.pdf"
OUT_PDF = ROOT / "图件" / "figure-last" / "Fig3_MurNAc_abc.pdf"
OUT_PNG = ROOT / "图件" / "figure-last" / "Fig3_MurNAc_abc.png"

# Same genus colours as the Fig. 1 tree.
FIG1_COLOR = {
    "Cognaticolwellia": "#C9965E",
    "Colwellia_A": "#B87494",
    "Colwellia": "#5F9E8C",
    "Pseudocolwellia": "#8B84B8",
}
BRANCH = "#4E4E4E"


def draw_heatmap() -> Path:
    genes = ["MurQ", "MupP", "AmgK", "MurU"]
    genera = ["Cognaticolwellia", "Colwellia_A", "Pseudocolwellia", "Colwellia"]
    counts = np.array(
        [
            [0, 0, 0, 52],
            [34, 16, 11, 0],
            [34, 16, 11, 0],
            [34, 16, 11, 0],
        ],
        dtype=float,
    )
    ns = np.array([34, 16, 11, 52], dtype=float)
    pct = counts / ns[None, :] * 100.0
    cmap = LinearSegmentedColormap.from_list(
        "mur", ["#FFFFFF", "#DCE8C8", "#8FAE6F", "#4F7340"]
    )

    fig, ax = plt.subplots(figsize=(4.8, 4.0))
    im = ax.imshow(pct, cmap=cmap, vmin=0, vmax=100, aspect="equal")
    for i in range(4):
        for j in range(4):
            val = pct[i, j]
            ax.text(
                j,
                i,
                f"{int(counts[i, j])}/{int(ns[j])}",
                ha="center",
                va="center",
                fontsize=11,
                color="#222222" if val < 55 else "white",
            )
    ax.set_xticks(range(4))
    for j, genus in enumerate(genera):
        ax.text(
            j,
            -0.95,
            f"{int(ns[j])}/{int(ns[j])}",
            ha="center",
            va="center",
            fontsize=7.5,
            color="white",
            fontweight="bold",
            bbox={"boxstyle": "circle,pad=0.22", "facecolor": FIG1_COLOR[genus], "edgecolor": "none"},
            clip_on=False,
        )
    ax.set_ylim(3.55, -1.45)
    ax.set_xticklabels(genera, fontsize=9.2, rotation=28, ha="right")
    for tick, genus in zip(ax.get_xticklabels(), genera):
        tick.set_color(FIG1_COLOR[genus])
    ax.set_yticks(range(4))
    ax.set_yticklabels(genes, fontsize=11)
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_title("Route enzymes", loc="left", fontsize=11, pad=14)
    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
    cbar.set_label("Prevalence (%)", fontsize=8)
    cbar.set_ticks([0, 50, 100])
    cbar.ax.tick_params(labelsize=7.5)
    fig.tight_layout()
    fig.savefig(HEAT_PDF)
    fig.savefig(HEAT_PDF.with_suffix(".png"), dpi=220)
    plt.close(fig)
    return HEAT_PDF


def draw_fig1_horizontal() -> tuple[Path, Path]:
    """Fig. 1 phylogram split so neighbourhood tracks can sit under the genus lines."""
    meta = pd.read_csv(META, sep="\t")
    genus_of = dict(zip(meta["tree_tip"].astype(str), meta["genus"].astype(str)))
    genus_of.update(dict(zip(meta["genome"].astype(str), meta["genus"].astype(str))))

    tree = Phylo.read(TREE_NWK, "newick")
    ingroup = next(c for c in tree.root.clades if not (c.name or "").startswith("o_"))

    def layout(clade, depth, tips):
        if clade.is_terminal():
            clade._x = float(len(tips))
            clade._y = depth
            tips.append(clade)
            return
        for child in clade.clades:
            layout(child, depth + (child.branch_length or 0.0), tips)
        xs = [t._x for t in clade.get_terminals()]
        clade._x = 0.5 * (min(xs) + max(xs))
        clade._y = depth

    tips: list = []
    layout(ingroup, 0.0, tips)
    tip_y = max(t._y for t in tips)

    def mono(clade):
        names = {genus_of.get(t.name) for t in clade.get_terminals()}
        names.discard(None)
        return next(iter(names)) if len(names) == 1 else None

    # Genus crowns: coloured span, count, name. Order is the Fig. 1 tip order.
    runs = []
    for tip in tips:
        g = genus_of.get(tip.name, "")
        if not runs or runs[-1][0] != g:
            runs.append([g, tip._x, tip._x])
        else:
            runs[-1][2] = tip._x
    crown = tip_y + 0.045
    y_top = crown + 0.22
    y_lo = -0.04
    # Same points-per-branch as the former 560×112 tree, so the split keeps that scale.
    pt_per = 112.0 / (y_top - y_lo)
    y_hi = crown + (11.0 + 1.4 + 11.0 + 2.2 + 8.0 + 9.0) / pt_per
    fig_w = 560 / 72
    xlim = (-1.5, len(tips) - 0.5)

    def blank(y0: float, y1: float):
        fig, ax = plt.subplots(figsize=(fig_w, (y1 - y0) * pt_per / 72))
        fig.patch.set_facecolor("white")
        ax.set_facecolor("white")
        ax.set_xlim(*xlim)
        ax.set_ylim(y0, y1)
        ax.axis("off")
        fig.subplots_adjust(0, 0, 1, 1)
        return fig, ax

    def stroke(ax, clade):
        if clade.is_terminal():
            return
        g = mono(clade)
        bar = FIG1_COLOR[g] if g else BRANCH
        xs = [c._x for c in clade.clades]
        ax.plot([min(xs), max(xs)], [clade._y, clade._y], color=bar, lw=1.7, solid_capstyle="butt", zorder=2)
        for child in clade.clades:
            cg = mono(child)
            col = FIG1_COLOR[cg] if cg else BRANCH
            ax.plot([child._x, child._x], [clade._y, child._y], color=col, lw=1.7, solid_capstyle="butt", zorder=2)
            stroke(ax, child)

    # Two state rows just above each tip: MurQ, then MupP–AmgK–MurU.
    s5 = pd.read_csv(S5, sep="\t")
    s5["genome"] = s5["genome"].astype(str)
    murq_on = dict(zip(s5["genome"], pd.to_numeric(s5["MurQ_cluster_001634"], errors="coerce").fillna(0) > 0))
    kinase_on = dict(
        zip(s5["genome"], pd.to_numeric(s5["selected_MupP_AmgK_MurU_joint"], errors="coerce").fillna(0) > 0)
    )
    missing = [t.name for t in tips if t.name not in murq_on or t.name not in kinase_on]
    if missing:
        raise SystemExit(f"state table missing {len(missing)} tips, e.g. {missing[:3]}")
    # Deeper than the route washes (#FBF7F7 / #F5F8FB), same hue.
    murq_c, kinase_c, off = "#D4A3AB", "#7AA8C4", "#E4E4E4"
    row_h, row_gap, above = 0.042, 0.012, 0.030
    kinase_y = tip_y + above
    murq_y = kinase_y + row_h + row_gap
    y1 = murq_y + row_h + 0.016
    fig, ax = blank(y_lo, y1)
    stroke(ax, ingroup)
    half = 0.40
    for tip in tips:
        x = tip._x
        ax.add_patch(
            Rectangle(
                (x - half, murq_y),
                half * 2,
                row_h,
                facecolor=murq_c if murq_on[tip.name] else off,
                edgecolor="none",
                zorder=3,
            )
        )
        ax.add_patch(
            Rectangle(
                (x - half, kinase_y),
                half * 2,
                row_h,
                facecolor=kinase_c if kinase_on[tip.name] else off,
                edgecolor="none",
                zorder=3,
            )
        )
    lx, sw = 0.2, 0.85
    ly0 = 0.012
    ax.add_patch(Rectangle((lx, ly0 + 0.055), sw, 0.034, facecolor=murq_c, edgecolor="none", zorder=5))
    ax.text(lx + sw + 0.35, ly0 + 0.072, "MurQ", ha="left", va="center", fontsize=6.0, color="#2C2C2C", zorder=5)
    ax.add_patch(Rectangle((lx, ly0), sw, 0.034, facecolor=kinase_c, edgecolor="none", zorder=5))
    ax.text(lx + sw + 0.35, ly0 + 0.017, "MupP–AmgK–MurU", ha="left", va="center", fontsize=6.0, color="#2C2C2C", zorder=5)
    BRANCH_PDF.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(BRANCH_PDF, format="pdf")
    fig.savefig(BRANCH_PDF.with_suffix(".png"), dpi=220)
    plt.close(fig)

    fig, ax = blank(crown - 0.004, y_hi)
    ax.add_patch(Rectangle((0, crown), 60.5, y_hi - crown, facecolor="#F5F8FB", edgecolor="none", zorder=0))
    ax.add_patch(Rectangle((60.5, crown), 51.5, y_hi - crown, facecolor="#FBF7F7", edgecolor="none", zorder=0))
    radius = 11.0
    cy = crown + (radius + 1.4) / pt_per
    name_y = cy + (radius + 2.2) / pt_per
    for g, x0, x1 in runs:
        col = FIG1_COLOR.get(g, BRANCH)
        ax.plot([x0, x1], [crown, crown], color=col, lw=1.8, solid_capstyle="butt", zorder=4)
        cx = 0.5 * (x0 + x1)
        n = sum(1 for t in tips if genus_of.get(t.name) == g and x0 - 0.1 <= t._x <= x1 + 0.1)
        ax.scatter([cx], [cy], s=3.1416 * radius * radius, c=col, zorder=5, linewidths=0)
        ax.text(cx, cy, f"{n}/{n}", ha="center", va="center", fontsize=6.3, color="white", fontweight="bold", zorder=6)
        ax.text(cx, name_y, g, ha="center", va="bottom", fontsize=7.4, color="#2C2C2C", style="italic", zorder=6)
    ax.text(
        1.0,
        name_y + 9.0 / pt_per,
        "route prevalence",
        ha="left",
        va="bottom",
        fontsize=6.2,
        color="#2C2C2C",
        zorder=6,
    )
    fig.savefig(CROWN_PDF, format="pdf")
    fig.savefig(CROWN_PDF.with_suffix(".png"), dpi=220)
    plt.close(fig)
    return CROWN_PDF, BRANCH_PDF


def fit(src_w: float, src_h: float, max_w: float, max_h: float) -> tuple[float, float]:
    s = min(max_w / src_w, max_h / src_h)
    return src_w * s, src_h * s


def place(
    page: pymupdf.Page,
    doc: pymupdf.Document,
    slot: pymupdf.Rect,
    clip: pymupdf.Rect | None = None,
    valign: str = "center",
    halign: str = "center",
) -> tuple[float, float, float, float]:
    clip = clip or doc[0].rect
    dw, dh = fit(clip.width, clip.height, slot.width, slot.height)
    if halign == "left":
        x0 = slot.x0
    elif halign == "right":
        x0 = slot.x1 - dw
    else:
        x0 = slot.x0 + (slot.width - dw) / 2
    if valign == "top":
        y0 = slot.y0
    elif valign == "bottom":
        y0 = slot.y1 - dh
    else:
        y0 = slot.y0 + (slot.height - dh) / 2
    page.show_pdf_page(pymupdf.Rect(x0, y0, x0 + dw, y0 + dh), doc, 0, clip=clip)
    return x0, y0, dw, dh


def main() -> None:
    for p in (PATHWAY, TREE_NWK, META, LOCI):
        if not p.exists():
            raise SystemExit(f"missing {p}")
    crown_path, branch_path = draw_fig1_horizontal()

    pathway = pymupdf.open(PATHWAY)
    crown = pymupdf.open(crown_path)
    branches = pymupdf.open(branch_path)
    loci = pymupdf.open(LOCI)

    page_w, page_h = pymupdf.paper_size("a4")
    mx, my = 14.0, 12.0
    gap_y = 4.0
    content_w = page_w - 2 * mx
    content_h = page_h - 2 * my

    # Pathway and tree share one x-scale so the washes land on the genus lines.
    path_h = 300.0
    path_native_w, path_native_h = 560.0, 368.0
    scale = min(content_w / path_native_w, path_h / path_native_h)

    out = pymupdf.open()
    page = out.new_page(width=page_w, height=page_h)

    aw, ah = path_native_w * scale, path_native_h * scale
    ax0 = mx + (content_w - aw) / 2
    ay0 = my
    page.show_pdf_page(pymupdf.Rect(ax0, ay0, ax0 + aw, ay0 + ah), pathway, 0)

    def stack(doc: pymupdf.Document, y: float) -> float:
        rect = doc[0].rect
        h = rect.height * (aw / rect.width)
        page.show_pdf_page(pymupdf.Rect(ax0, y, ax0 + aw, y + h), doc, 0)
        return h

    crown_h = stack(crown, ay0 + ah)
    loci_h = stack(loci, ay0 + ah + crown_h)
    branch_h = stack(branches, ay0 + ah + crown_h + loci_h)

    ink = (0.12, 0.12, 0.12)

    def panel_letter(x: float, y: float, letter: str) -> None:
        page.draw_rect(pymupdf.Rect(x, y - 11, x + 14, y + 3), color=None, fill=(1, 1, 1))
        page.insert_text(pymupdf.Point(x, y), letter, fontname="hebo", fontsize=13, color=ink)

    letter_x = ax0 / 2
    panel_letter(letter_x, ay0 + 13, "a")
    loci_top = ay0 + ah + crown_h
    panel_letter(letter_x, loci_top + loci_h * 0.42, "b")

    OUT_PDF.parent.mkdir(parents=True, exist_ok=True)
    out.save(OUT_PDF, garbage=4, deflate=True)
    pix = page.get_pixmap(matrix=pymupdf.Matrix(2.0, 2.0), alpha=False)
    pix.save(OUT_PNG)
    print(
        f"A4 {page_w:.0f}x{page_h:.0f}; "
        f"a-path {aw:.0f}x{ah:.0f}; crown {aw:.0f}x{crown_h:.0f}; "
        f"loci {aw:.0f}x{loci_h:.0f}; branches {aw:.0f}x{branch_h:.0f}"
    )
    print(OUT_PDF)
    pathway.close()
    crown.close()
    branches.close()
    loci.close()
    out.close()


if __name__ == "__main__":
    main()
