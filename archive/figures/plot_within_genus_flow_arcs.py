#!/usr/bin/env python3
"""Within-genus gene-flow arc strip (reference style).

Layout (left → right): mini tree · Pop colour bar · tip labels · arcs.
Arc width ∝ aggregated AleRax E[T] for undirected within-genus tip pairs
that fall inside the same multi-member PopCOGenT population (section 3.3).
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
POP = INP / "population_tip_strip.tsv"
EDGES = INP / "transfer_edges_ge_0.5_relabeled.tsv"
META = (
    ROOT.parent
    / "树图优化_IBP_nosZ_cph_20261023"
    / "genome_source_data113.tsv"
)


def norm_id(x: str) -> str:
    s = str(x)
    return s.rsplit(".", 1)[0] if s[:3] in {"GCA", "GCF"} and "." in s else s


def tip_order(tree_path: Path) -> list[str]:
    tr = Phylo.read(str(tree_path), "newick")
    return [norm_id(c.name) for c in tr.get_terminals() if c.name]


def tree_segments(tree_path: Path, y_of: dict[str, float], depth_max: float):
    """Return list of ((x0,y0),(x1,y1)) in [0,1]×tip-y for a left mini-tree."""
    tr = Phylo.read(str(tree_path), "newick")
    # assign x = depth from root
    depths = tr.depths()
    # map clade → y (midpoint of tips)
    tip_set = {norm_id(c.name): c for c in tr.get_terminals() if c.name}

    def clade_y(cl):
        tips = [norm_id(t.name) for t in cl.get_terminals() if t.name]
        ys = [y_of[t] for t in tips if t in y_of]
        return float(np.mean(ys)) if ys else 0.0

    segs = []
    for parent in tr.find_clades(order="level"):
        if parent.count_terminals() < 2 and parent not in tip_set.values():
            # still draw to tips
            pass
        px = depths[parent] / depth_max if depth_max else 0.0
        py = clade_y(parent)
        for child in parent.clades:
            cx = depths[child] / depth_max if depth_max else 0.0
            cy = clade_y(child)
            # elbow: horizontal then vertical (cladogram-ish)
            segs.append([(px, py), (px, cy)])
            segs.append([(px, cy), (cx, cy)])
    return segs


def main() -> None:
    order = tip_order(TREE)
    ann = pd.read_csv(ANN, sep="\t")
    ann["genome"] = ann["genome"].map(norm_id)
    pop = pd.read_csv(POP, sep="\t")
    pop["genome"] = pop["genome"].map(norm_id)
    meta = pd.read_csv(META, sep="\t")
    meta["genome"] = meta["accession"].map(norm_id)
    name = dict(zip(meta["genome"], meta["sample"].astype(str)))

    tips = (
        pd.DataFrame({"genome": order})
        .merge(ann, on="genome", how="left")
        .merge(pop, on="genome", how="left")
    )
    tips["y"] = np.arange(len(tips), 0, -1, dtype=float)  # top = first tip
    tips["label"] = tips["genome"].map(lambda g: name.get(g, g))
    tips["population_color"] = tips["population_color"].fillna("#DCE1E4")
    tips.loc[tips["display_population"].fillna("singleton") == "singleton", "population_color"] = (
        "#DCE1E4"
    )
    y_of = dict(zip(tips["genome"], tips["y"]))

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
    agg = (
        wg.groupby(["g1", "g2", "donor_genus_scope"], as_index=False)["expected_transfers"]
        .sum()
        .rename(columns={"donor_genus_scope": "genus", "expected_transfers": "et"})
    )
    pm = dict(zip(pop["genome"], pop["display_population"]))
    pc = dict(zip(pop["genome"], pop["population_color"]))
    agg["p1"] = agg["g1"].map(pm)
    agg["p2"] = agg["g2"].map(pm)
    # arcs inside multi-member populations only (reference-style blocks)
    arcs = agg[
        (agg["p1"] == agg["p2"])
        & (agg["p1"].notna())
        & (agg["p1"] != "singleton")
        & (agg["et"] >= 0.5)
    ].copy()
    arcs["y1"] = arcs["g1"].map(y_of)
    arcs["y2"] = arcs["g2"].map(y_of)
    arcs["color"] = arcs["g1"].map(pc).fillna("#888888")

    # figure geometry
    n = len(tips)
    fig_h = max(10.0, n * 0.11)
    fig_w = 7.2
    fig = plt.figure(figsize=(fig_w, fig_h), facecolor="white")
    # axes fractions: tree | bar | labels | arcs
    ax_t = fig.add_axes([0.04, 0.03, 0.10, 0.94])
    ax_b = fig.add_axes([0.145, 0.03, 0.025, 0.94], sharey=ax_t)
    ax_l = fig.add_axes([0.175, 0.03, 0.38, 0.94], sharey=ax_t)
    ax_a = fig.add_axes([0.56, 0.03, 0.40, 0.94], sharey=ax_t)

    ymin, ymax = 0.5, n + 0.5
    for ax in (ax_t, ax_b, ax_l, ax_a):
        ax.set_ylim(ymin, ymax)
        ax.set_xlim(0, 1)
        ax.axis("off")
        ax.set_facecolor("white")

    # --- mini tree ---
    tr = Phylo.read(str(TREE), "newick")
    depth_max = max(tr.depths().values()) or 1.0
    segs = tree_segments(TREE, y_of, depth_max)
    if segs:
        # rescale x into axis
        xs = [p[0] for s in segs for p in s]
        xmax = max(xs) if xs else 1.0
        lc = []
        for s in segs:
            lc.append([(p[0] / xmax, p[1]) for p in s])
        ax_t.add_collection(
            LineCollection(lc, colors="#666666", linewidths=0.55, capstyle="round")
        )
    ax_t.set_xlim(-0.02, 1.05)

    # --- pop colour bar + label wash ---
    for _, r in tips.iterrows():
        y = r["y"]
        col = r["population_color"]
        ax_b.add_patch(Rectangle((0.05, y - 0.42), 0.9, 0.84, facecolor=col, edgecolor="none"))
        # soft wash behind labels
        ax_l.add_patch(
            FancyBboxPatch(
                (0.0, y - 0.42),
                1.0,
                0.84,
                boxstyle="square,pad=0",
                facecolor=col,
                edgecolor="none",
                alpha=0.18,
            )
        )
        ax_l.text(
            0.02,
            y,
            r["label"],
            ha="left",
            va="center",
            fontsize=5.2,
            color=col if r["display_population"] != "singleton" else "#555555",
            fontstyle="italic",
            clip_on=False,
        )

    # genus strip ticks on far left of label panel
    for genus, g in tips.groupby("gtdb_genus", sort=False):
        y0, y1 = g["y"].min() - 0.42, g["y"].max() + 0.42
        ax_l.plot([-0.04, -0.04], [y0, y1], color="#444444", lw=1.2, clip_on=False)

    # --- arcs (right) ---
    # radius in x grows with |Δy|; linewidth ∝ sqrt(E[T])
    if len(arcs):
        et = arcs["et"].to_numpy(float)
        lw = 0.35 + 2.8 * np.sqrt(et / et.max())
        for (_, r), w in zip(arcs.iterrows(), lw):
            y1, y2 = float(r["y1"]), float(r["y2"])
            if y1 == y2:
                continue
            ym = 0.5 * (y1 + y2)
            dy = abs(y2 - y1)
            # semicircle to the right; radius in data y, mapped to x
            rad = 0.5 * dy
            # x extent: scale so largest span uses most of panel
            x_scale = 0.92 / max(0.5 * tips["y"].max(), 1.0)
            theta = np.linspace(-np.pi / 2, np.pi / 2, 60)
            xs = 0.02 + rad * x_scale * np.cos(theta)
            ys = ym + rad * np.sin(theta)
            # orient from lower to upper
            if y1 > y2:
                ys = ym - rad * np.sin(theta)
            ax_a.plot(xs, ys, color=r["color"], lw=w, alpha=0.78, solid_capstyle="round")

    # headers
    ax_l.text(0.02, n + 0.15, "Genome", fontsize=7, fontweight="bold", color="#222222")
    ax_b.text(0.5, n + 0.15, "Pop", ha="center", fontsize=7, fontweight="bold", color="#222222")
    ax_a.text(0.02, n + 0.15, "Within-genus gene flow (E[T])", fontsize=7, fontweight="bold", color="#222222")

    # linewidth legend
    if len(arcs):
        leg_y0 = 8.0
        for i, v in enumerate([et.min(), np.median(et), et.max()]):
            w = 0.35 + 2.8 * np.sqrt(v / et.max())
            yy = leg_y0 - i * 2.2
            ax_a.plot([0.05, 0.28], [yy, yy], color="#444444", lw=w, solid_capstyle="round")
            ax_a.text(0.32, yy, f"E[T] ≈ {v:.0f}", va="center", fontsize=5.5, color="#333333")

    out_pdf = OUT / "Fig_within_genus_flow_arcs.pdf"
    out_png = OUT / "Fig_within_genus_flow_arcs.png"
    fig.savefig(out_pdf, dpi=300, facecolor="white")
    fig.savefig(out_png, dpi=300, facecolor="white")
    plt.close(fig)
    print(f"wrote {out_pdf}")
    print(f"wrote {out_png}")
    print(f"tips={n}; arcs={len(arcs)}; E[T] range {arcs['et'].min():.1f}–{arcs['et'].max():.1f}")


if __name__ == "__main__":
    main()
