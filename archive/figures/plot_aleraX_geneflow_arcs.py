#!/usr/bin/env python3
"""AleRax-only within-genus gene-flow arcs (NOT filtered by PopCOGenT).

Tip order = species tree. Arc colour = genus. Width ∝ aggregated tip–tip E[T].
Undirected pairs with E[T] >= ET_MIN. Output is a separate preview PDF.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from Bio import Phylo
from matplotlib.collections import LineCollection
from matplotlib.patches import FancyBboxPatch, Rectangle

ROOT = Path(__file__).resolve().parent
INP = ROOT / "fig6_inputs"
OUT = ROOT / "figures"
OUT.mkdir(exist_ok=True)

TREE = INP / "species_tree_from_pastml.nwk"
ANN = INP / "annotations_env.tsv"
EDGES = INP / "transfer_edges_ge_0.5_relabeled.tsv"
META = ROOT.parent / "树图优化_IBP_nosZ_cph_20261023" / "genome_source_data113.tsv"

ET_MIN = 5.0  # readability; all pairs above this, no Pop filter

GENUS_PAL = {
    "Cognaticolwellia": "#C9965E",
    "Colwellia_A": "#B87494",
    "Pseudocolwellia": "#8B84B8",
    "Colwellia": "#5F9E8C",
}


def norm_id(x: str) -> str:
    s = str(x)
    return s.rsplit(".", 1)[0] if s[:3] in {"GCA", "GCF"} and "." in s else s


def tip_order(tree_path: Path) -> list[str]:
    tr = Phylo.read(str(tree_path), "newick")
    return [norm_id(c.name) for c in tr.get_terminals() if c.name]


def tree_segments(tree_path: Path, y_of: dict[str, float], depth_max: float):
    tr = Phylo.read(str(tree_path), "newick")
    depths = tr.depths()

    def clade_y(cl):
        tips = [norm_id(t.name) for t in cl.get_terminals() if t.name]
        ys = [y_of[t] for t in tips if t in y_of]
        return float(np.mean(ys)) if ys else 0.0

    segs = []
    for parent in tr.find_clades(order="level"):
        px = depths[parent] / depth_max if depth_max else 0.0
        py = clade_y(parent)
        for child in parent.clades:
            cx = depths[child] / depth_max if depth_max else 0.0
            cy = clade_y(child)
            segs.append([(px, py), (px, cy)])
            segs.append([(px, cy), (cx, cy)])
    return segs


def main() -> None:
    order = tip_order(TREE)
    ann = pd.read_csv(ANN, sep="\t")
    ann["genome"] = ann["genome"].map(norm_id)
    meta = pd.read_csv(META, sep="\t")
    meta["genome"] = meta["accession"].map(norm_id)
    name = dict(zip(meta["genome"], meta["sample"].astype(str)))

    tips = pd.DataFrame({"genome": order}).merge(ann, on="genome", how="left")
    tips["y"] = np.arange(len(tips), 0, -1, dtype=float)
    tips["label"] = tips["genome"].map(lambda g: name.get(g, g))
    tips["col"] = tips["gtdb_genus"].map(GENUS_PAL).fillna("#888888")
    y_of = dict(zip(tips["genome"], tips["y"]))
    genus_of = dict(zip(tips["genome"], tips["gtdb_genus"]))

    edges = pd.read_csv(EDGES, sep="\t")
    edges["donor"] = edges["donor"].map(norm_id)
    edges["recipient"] = edges["recipient"].map(norm_id)
    wg = edges[
        (edges["donor_genus_scope"] == edges["recipient_genus_scope"])
        & (edges["donor_genus_scope"] != "mixed")
        & edges["donor"].isin(y_of)
        & edges["recipient"].isin(y_of)
        & (edges["donor"] != edges["recipient"])
    ].copy()
    wg["g1"] = wg[["donor", "recipient"]].min(axis=1)
    wg["g2"] = wg[["donor", "recipient"]].max(axis=1)
    arcs = (
        wg.groupby(["g1", "g2", "donor_genus_scope"], as_index=False)["expected_transfers"]
        .sum()
        .rename(columns={"donor_genus_scope": "genus", "expected_transfers": "et"})
    )
    arcs = arcs[arcs["et"] >= ET_MIN].copy()
    arcs["y1"] = arcs["g1"].map(y_of)
    arcs["y2"] = arcs["g2"].map(y_of)
    arcs["color"] = arcs["genus"].map(GENUS_PAL).fillna("#888888")

    n = len(tips)
    fig_h = max(10.0, n * 0.11)
    fig = plt.figure(figsize=(7.4, fig_h), facecolor="white")
    ax_t = fig.add_axes([0.04, 0.03, 0.10, 0.94])
    ax_b = fig.add_axes([0.145, 0.03, 0.025, 0.94], sharey=ax_t)
    ax_l = fig.add_axes([0.175, 0.03, 0.36, 0.94], sharey=ax_t)
    ax_a = fig.add_axes([0.54, 0.03, 0.42, 0.94], sharey=ax_t)

    ymin, ymax = 0.5, n + 0.5
    for ax in (ax_t, ax_b, ax_l, ax_a):
        ax.set_ylim(ymin, ymax)
        ax.set_xlim(0, 1)
        ax.axis("off")
        ax.set_facecolor("white")

    tr = Phylo.read(str(TREE), "newick")
    depth_max = max(tr.depths().values()) or 1.0
    segs = tree_segments(TREE, y_of, depth_max)
    if segs:
        xs = [p[0] for s in segs for p in s]
        xmax = max(xs) if xs else 1.0
        lc = [[(p[0] / xmax, p[1]) for p in s] for s in segs]
        ax_t.add_collection(
            LineCollection(lc, colors="#666666", linewidths=0.55, capstyle="round")
        )
    ax_t.set_xlim(-0.02, 1.05)

    for _, r in tips.iterrows():
        y = r["y"]
        col = r["col"]
        ax_b.add_patch(Rectangle((0.05, y - 0.42), 0.9, 0.84, facecolor=col, edgecolor="none"))
        ax_l.add_patch(
            FancyBboxPatch(
                (0.0, y - 0.42),
                1.0,
                0.84,
                boxstyle="square,pad=0",
                facecolor=col,
                edgecolor="none",
                alpha=0.14,
            )
        )
        ax_l.text(
            0.02,
            y,
            r["label"],
            ha="left",
            va="center",
            fontsize=5.0,
            color=col,
            fontstyle="italic",
            clip_on=False,
        )

    et = arcs["et"].to_numpy(float)
    et_max = float(et.max()) if len(et) else 1.0
    lw = 0.25 + 2.4 * np.sqrt(et / et_max)
    max_half = float(np.max(np.abs(arcs["y1"] - arcs["y2"]) / 2)) if len(arcs) else 1.0
    x_scale = 0.95 / max(max_half, 1.0)

    # draw thin arcs first so thick ones sit on top
    order_i = np.argsort(et)
    for i in order_i:
        r = arcs.iloc[int(i)]
        y1, y2 = float(r["y1"]), float(r["y2"])
        if y1 == y2:
            continue
        ym = 0.5 * (y1 + y2)
        half = 0.5 * abs(y2 - y1)
        th = np.linspace(-np.pi / 2, np.pi / 2, 50)
        xs = 0.02 + half * x_scale * np.cos(th)
        ys = ym + half * np.sin(th)
        ax_a.plot(
            xs,
            ys,
            color=r["color"],
            lw=float(lw[int(i)]),
            alpha=0.55,
            solid_capstyle="round",
        )

    ax_l.text(0.02, n + 0.15, "Genome", fontsize=7, fontweight="bold", color="#222222")
    ax_b.text(0.5, n + 0.15, "Genus", ha="center", fontsize=7, fontweight="bold", color="#222222")
    ax_a.text(
        0.02,
        n + 0.15,
        f"AleRax within-genus gene flow (E[T] ≥ {ET_MIN:g})",
        fontsize=7,
        fontweight="bold",
        color="#222222",
    )

    # linewidth legend
    if len(arcs):
        vals = [et.min(), float(np.median(et)), et.max()]
        leg_y0 = 10.0
        for i, v in enumerate(vals):
            w = 0.25 + 2.4 * np.sqrt(v / et_max)
            yy = leg_y0 - i * 2.4
            ax_a.plot([0.05, 0.28], [yy, yy], color="#333333", lw=w, solid_capstyle="round")
            ax_a.text(0.32, yy, f"E[T] ≈ {v:.0f}", va="center", fontsize=5.5, color="#333333")
        ax_a.text(0.05, leg_y0 + 2.2, "AleRax E[T]", fontsize=6.2, fontweight="bold", color="#222222")
        ax_a.text(
            0.05,
            leg_y0 - 8.5,
            "No PopCOGenT filter\n(undirected tip–tip sum)",
            fontsize=5.2,
            color="#555555",
        )

    out_pdf = OUT / "Fig6_aleraX_within_genus_geneflow.pdf"
    out_png = OUT / "Fig6_aleraX_within_genus_geneflow.png"
    fig.savefig(out_pdf, dpi=300, facecolor="white")
    fig.savefig(out_png, dpi=300, facecolor="white")
    plt.close(fig)
    print(f"wrote {out_pdf}")
    print(f"wrote {out_png}")
    print(f"tips={n}; arcs={len(arcs)}; E[T] {et.min():.1f}–{et.max():.1f}; min={ET_MIN}")


if __name__ == "__main__":
    main()
