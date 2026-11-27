#!/usr/bin/env python3
"""Fig2c draft: tip-up AAI + narrow Fig.1 tree on left hypotenuse + 18 gene rows.

Top: pairwise AAI tip-up triangle; Fig.1 species tree compressed along left slant.
Middle: env track.
Bottom: 18 binary presence rows grouped into 6 pathways.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.colors import LinearSegmentedColormap, Normalize
import numpy as np
import pandas as pd
from Bio import Phylo

REPRO = Path(__file__).resolve().parents[1]
INPUT = REPRO / "input"
META = INPUT / "followup_traits_per_genome.tsv"
AAI = INPUT / "aai_summary.tsv"
MAT = INPUT / "manuscript_matrix113.tsv"
MASTER = INPUT / "master113_verified.tsv"
SOURCE = INPUT / "source_detail.tsv"
TREE = INPUT / "07_colwelliafaa.tre-b1000.figtree_increase.treefile"
OUT = REPRO / "figures"
OUT.mkdir(parents=True, exist_ok=True)
BRANCH = "#6E6E6E"

GENUS_ORDER = ["Colwellia", "Cognaticolwellia", "Colwellia_A", "Pseudocolwellia"]
GENUS_COLOR = {
    "Colwellia": "#5F9E8C",
    "Cognaticolwellia": "#C9965E",
    "Colwellia_A": "#B87494",
    "Pseudocolwellia": "#8B84B8",
}
ENV_COLOR = {"cold": "#6FA4C4", "temperate": "#C98A8A"}
# Focal modules first (stable adjacency / Fig.3 story), then N-cycle & transport
# Cyanophycin / IBP / MurNAc keep original colours; only the three that clashed are remapped
GROUPS: list[tuple[str, str, list[tuple[str, str, str]]]] = [
    (
        "Cyanophycin",
        "#4A8F9C",
        [
            ("cphA", "cphA_selected", "mk"),
            ("cyanophycinase", "cyanophycinase_selected", "mk"),
        ],
    ),
    (
        "IBP",
        "#B098B0",
        [("IBP (PF11999)", "IBP_direct_PF11999", "ms")],
    ),
    (
        "MurNAc recycling",
        "#8FAE6F",
        [
            ("MurQ", "MurQ_selected", "mk"),
            ("MupP", "MupP_cluster_002550", "mk"),
            ("AmgK", "AmgK_selected", "mk"),
            ("MurU", "MurU_cluster_002149", "mk"),
        ],
    ),
    (
        "Denitrification",
        "#7BA3B5",
        [
            ("narGHI", "narGHI_candidate", "ms"),
            ("napAB", "napAB_candidate", "ms"),
            ("nirK", "nirK_candidate_domain_supported", "ms"),
            ("nirS", "nirS_candidate_domain_supported", "ms"),
            ("norBC", "norBC_candidate", "ms"),
            ("nosZ", "nosZ_candidate_domain_supported", "ms"),
        ],
    ),
    (
        "Assimilatory N",
        "#C9B05E",
        [
            ("nasA", "nasA_candidate_domain_supported", "ms"),
            ("urease", "urease_annotation", "mk"),
            ("ammonium transport", "ammonium_transport_annotation", "mk"),
        ],
    ),
    (
        "Btu/Cnt transport",
        "#A86B7E",
        [
            ("BtuD-like", "BtuD_selected_domain_supported", "ms"),
            ("CntI-like", "CntI_selected_domain_supported", "ms"),
        ],
    ),
]
INK = "#3A3A3A"
MUTED = "#7A7A7A"
CMAP_AAI = LinearSegmentedColormap.from_list(
    "aai_violet", ["#F7F5FB", "#D4C4E8", "#8E6BB8", "#5B3A8C", "#2E1A4A"]
)


def setup_style() -> None:
    from matplotlib import font_manager

    for fp in (
        Path("/System/Library/Fonts/Supplemental/Arial.ttf"),
        Path("/Library/Fonts/Arial.ttf"),
    ):
        if fp.exists():
            font_manager.fontManager.addfont(str(fp))
            break
    mpl.rcParams.update(
        {
            "figure.facecolor": "white",
            "savefig.facecolor": "white",
            "font.family": "Arial",
            "font.size": 8,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )


def square_from_pairs(ids, pairs, val_col, a_col="A", b_col="B"):
    idx = {k: i for i, k in enumerate(ids)}
    n = len(ids)
    M = np.full((n, n), np.nan)
    np.fill_diagonal(M, 100.0)
    for a, b, v in zip(pairs[a_col], pairs[b_col], pairs[val_col].astype(float)):
        if a not in idx or b not in idx:
            continue
        i, j = idx[a], idx[b]
        if np.isnan(M[i, j]):
            M[i, j] = M[j, i] = v
        else:
            M[i, j] = M[j, i] = 0.5 * (M[i, j] + v)
    return M


def fig1_tip_order() -> list[str]:
    """Ingroup tip order from Fig1-b1000 Newick (= excel order001…order113)."""
    tree = Phylo.read(TREE, "newick")
    tips = []
    for t in tree.get_terminals():
        if not t.name or str(t.name).startswith("o_"):
            continue
        tips.append(norm_acc(t.name))
    return tips


def load_env(ids: list[str]) -> list[str]:
    env: dict[str, str] = {}
    if SOURCE.exists():
        sd = pd.read_csv(SOURCE, sep="\t")
        for _, r in sd.iterrows():
            e = str(r.get("env_class_master", "")).strip()
            if e not in ENV_COLOR:
                continue
            for k in ("matrix_name", "tree_tip", "accession"):
                if k in r and pd.notna(r[k]):
                    env[str(r[k]).split(".")[0]] = e
    ms = pd.read_csv(MAT, sep="\t")
    for _, r in ms.iterrows():
        acc = str(r["accession"])
        if acc not in env:
            e = str(r["env_class_master"]).strip()
            if e in ENV_COLOR:
                env[acc] = e
    return [env.get(a, env.get(a.split(".")[0], "unknown")) for a in ids]


def tip_up_diamond(i: int, j: int, half: float = 0.48):
    cx = 0.5 * (i + j)
    cy = 0.5 * (j - i)
    return [(cx, cy + half), (cx + half, cy), (cx, cy - half), (cx - half, cy)]


def tip_up_xy(i: float, j: float) -> tuple[float, float]:
    """Matrix (row i, col j) → tip-up triangle coordinates (need j >= i)."""
    return 0.5 * (i + j), 0.5 * (j - i)


def genus_block_ranges(meta: pd.DataFrame, ids: list[str]) -> dict[str, tuple[int, int]]:
    """Contiguous genus blocks along tip/AAI base order (insertion = left→right)."""
    acc2g = dict(zip(meta.accession.astype(str), meta.genus))
    ranges: dict[str, tuple[int, int]] = {}
    i = 0
    n = len(ids)
    while i < n:
        g = acc2g[ids[i]]
        j = i + 1
        while j < n and acc2g[ids[j]] == g:
            j += 1
        ranges[g] = (i, j - 1)
        i = j
    return ranges


def median_aai_matrix(aai: pd.DataFrame) -> np.ndarray:
    med = np.zeros((len(GENUS_ORDER), len(GENUS_ORDER)))
    same = aai["gA"] == aai["gB"]
    for i, g1 in enumerate(GENUS_ORDER):
        for j, g2 in enumerate(GENUS_ORDER):
            if i == j:
                med[i, j] = aai[same & (aai.gA == g1)]["Mean AAI"].median()
            else:
                sub = aai[
                    ((aai.gA == g1) & (aai.gB == g2)) | ((aai.gA == g2) & (aai.gB == g1))
                ]
                med[i, j] = sub["Mean AAI"].median()
    return med


def annotate_tipup_block_medians(ax, meta, ids, med: np.ndarray):
    """Genus-block median AAI labels on the tip-up triangle (same numbers as Fig8)."""
    from matplotlib import patheffects as pe

    ranges = genus_block_ranges(meta, ids)
    block_order = list(ranges.keys())
    g2med = {g: i for i, g in enumerate(GENUS_ORDER)}
    for bi, g1 in enumerate(block_order):
        for bj, g2 in enumerate(block_order):
            if bj < bi:
                continue
            if g1 not in g2med or g2 not in g2med:
                continue
            r0, r1 = ranges[g1]
            c0, c1 = ranges[g2]
            h = (r1 - r0) + 1
            w = (c1 - c0) + 1
            on_diag = bi == bj
            if on_diag:
                ii = r0 + 0.32 * (h - 1)
                jj = c0 + 0.62 * (w - 1)
                fs = 9.0 if h >= 20 else (8.0 if h >= 10 else 7.0)
                halo_r = max(1.8, min(h, w) * 0.12)
            else:
                ii = 0.5 * (r0 + r1)
                jj = 0.5 * (c0 + c1)
                fs = 7.0 if min(h, w) >= 12 else 6.2
                halo_r = max(1.4, min(h, w) * 0.14)
            cx, cy = tip_up_xy(ii, jj)
            mi, mj = g2med[g1], g2med[g2]
            val = float(med[mi, mj] if mi <= mj else med[mj, mi])
            ax.add_patch(
                mpatches.Circle(
                    (cx, cy),
                    radius=halo_r,
                    facecolor="white",
                    edgecolor="none",
                    alpha=0.62 if on_diag else 0.50,
                    zorder=7,
                    clip_on=True,
                )
            )
            ax.text(
                cx,
                cy,
                f"{val:.1f}",
                ha="center",
                va="center",
                fontsize=fs,
                fontweight="bold" if on_diag else "normal",
                color="#1A1A1A",
                zorder=8,
                path_effects=[pe.withStroke(linewidth=1.0 if on_diag else 0.85, foreground="white")],
            )


def norm_acc(a: str) -> str:
    a = str(a).strip()
    if a.startswith("o_"):
        a = a[2:]
    return a.split(".")[0]


def load_tree():
    tree = Phylo.read(TREE, "newick")
    for tip in list(tree.get_terminals()):
        if tip.name and tip.name.startswith("o_"):
            tree.prune(tip)
    for tip in tree.get_terminals():
        tip.name = norm_acc(tip.name)
    return tree


def layout_tree(tree, tip_order: list[str]):
    """Fig.1 topology with tip ranks = Fig1 tip / AAI base order."""
    y_rank = {norm_acc(a): i for i, a in enumerate(tip_order)}
    y_at, x_at = {}, {}

    def depths(clade, d=0.0):
        x_at[clade] = d
        for child in clade.clades:
            bl = child.branch_length if child.branch_length is not None else 0.0
            depths(child, d + bl)

    def ys(clade):
        if clade.is_terminal():
            y_at[clade] = float(y_rank[norm_acc(clade.name)])
            return y_at[clade]
        child_y = [ys(ch) for ch in clade.clades]
        y_at[clade] = sum(child_y) / len(child_y)
        return y_at[clade]

    depths(tree.root)
    ys(tree.root)
    return x_at, y_at


def map_point_to_left_hypotenuse(
    depth: float,
    yrank: float,
    xmax: float,
    tree_width: float,
    tip_gap: float = 1.8,
):
    """Left of tip-up triangle: tips sit tip_gap outside the diagonal (no overlap)."""
    outward = np.array([-1.0, 1.0], dtype=float)
    outward /= np.linalg.norm(outward)
    edge = np.array([0.5 * yrank, 0.5 * yrank], dtype=float)
    frac = (1.0 - depth / xmax) if xmax else 0.0
    dist = tip_gap + frac * max(tree_width - tip_gap, 0.0)
    return edge + dist * outward


def tree_segments_on_left_hypotenuse(
    tree, x_at, y_at, *, tree_width: float = 9.0, tip_gap: float = 1.8
):
    xmax = max(x_at.values()) or 1.0
    segs = []

    def walk(clade):
        if not clade.clades:
            return
        ys = [y_at[ch] for ch in clade.clades]
        d0 = x_at[clade]
        p_lo = map_point_to_left_hypotenuse(d0, min(ys), xmax, tree_width, tip_gap)
        p_hi = map_point_to_left_hypotenuse(d0, max(ys), xmax, tree_width, tip_gap)
        segs.append([tuple(p_lo), tuple(p_hi)])
        for ch in clade.clades:
            y1 = y_at[ch]
            p_corner = map_point_to_left_hypotenuse(d0, y1, xmax, tree_width, tip_gap)
            p_ch = map_point_to_left_hypotenuse(x_at[ch], y1, xmax, tree_width, tip_gap)
            segs.append([tuple(p_corner), tuple(p_ch)])
            walk(ch)

    walk(tree.root)
    return segs, xmax


def load_components(ids: list[str]):
    ms = pd.read_csv(MAT, sep="\t").set_index("accession").reindex(ids)
    mk = pd.read_csv(MASTER, sep="\t").set_index("accession").reindex(ids)
    rows = []
    meta_rows = []
    for gname, gcol, comps in GROUPS:
        for lab, col, src in comps:
            tab = ms if src == "ms" else mk
            s = (pd.to_numeric(tab[col], errors="coerce").fillna(0).to_numpy() > 0).astype(np.uint8)
            rows.append(s)
            meta_rows.append((gname, gcol, lab, int(s.sum())))
    return np.vstack(rows), meta_rows


def main() -> None:
    setup_style()
    meta = pd.read_csv(META, sep="\t")
    meta["accession"] = meta["accession"].astype(str)
    aai = pd.read_csv(AAI, sep="\t")
    aai["A"] = aai["#Genome A"].astype(str)
    aai["B"] = aai["Genome B"].astype(str)
    acc2g = dict(zip(meta.accession.astype(str), meta.genus))
    aai["gA"] = aai.A.map(acc2g)
    aai["gB"] = aai.B.map(acc2g)

    ids = fig1_tip_order()
    assert len(ids) == 113
    assert set(ids) == set(meta.accession.astype(str).map(norm_acc))
    # map tip ids back to meta accession keys used in tables
    tip2meta = {norm_acc(a): a for a in meta.accession.astype(str)}
    ids = [tip2meta[a] for a in ids]
    genera = [acc2g[a] for a in ids]
    envs = load_env(ids)
    M = square_from_pairs(ids, aai, "Mean AAI")
    med_aai = median_aai_matrix(aai)
    pav, row_meta = load_components(ids)
    n = len(ids)
    n_r = pav.shape[0]

    fig = plt.figure(figsize=(11.6, 9.6))

    ax_t = fig.add_axes([0.12, 0.46, 0.74, 0.48])
    norm = Normalize(vmin=65, vmax=100)
    polys, cols = [], []
    for i in range(n):
        for j in range(i, n):
            v = M[i, j]
            if not np.isfinite(v):
                continue
            polys.append(tip_up_diamond(i, j))
            cols.append(CMAP_AAI(norm(float(v))))
    ax_t.add_collection(
        PolyCollection(polys, facecolors=cols, edgecolors="none", linewidths=0, rasterized=False)
    )
    annotate_tipup_block_medians(ax_t, meta, ids, med_aai)

    # Fig.1 species tree along left hypotenuse; legend in upper-right blank
    tree_width = 9.0
    tip_gap = 2.0
    tree = load_tree()
    tip_names = {norm_acc(t.name) for t in tree.get_terminals()}
    missing = [norm_acc(a) for a in ids if norm_acc(a) not in tip_names]
    if missing:
        raise SystemExit(f"tree missing tips: {missing[:5]}")
    x_at, y_at = layout_tree(tree, ids)
    tsegs, _ = tree_segments_on_left_hypotenuse(
        tree, x_at, y_at, tree_width=tree_width, tip_gap=tip_gap
    )
    ax_t.add_collection(
        LineCollection(tsegs, colors=BRANCH, linewidths=0.40, capstyle="round", zorder=4)
    )
    tips = list(tree.get_terminals())
    tip_xy = np.array(
        [
            map_point_to_left_hypotenuse(
                x_at[t], y_at[t], max(x_at.values()) or 1.0, tree_width, tip_gap
            )
            for t in tips
        ]
    )
    tip_c = [GENUS_COLOR.get(genera[int(y_at[t])], "#888") for t in tips]
    ax_t.scatter(
        tip_xy[:, 0],
        tip_xy[:, 1],
        c=tip_c,
        s=3.5,
        linewidths=0,
        zorder=5,
        clip_on=False,
    )
    # Genus strip follows actual tip/base order (contiguous runs), not GENUS_ORDER
    i0 = 0
    while i0 < n:
        g = genera[i0]
        i1 = i0 + 1
        while i1 < n and genera[i1] == g:
            i1 += 1
        x0, x1 = i0 - 0.5, i1 - 0.5
        ax_t.plot(
            [x0, x1],
            [-0.85, -0.85],
            color=GENUS_COLOR[g],
            lw=4.0,
            solid_capstyle="butt",
            clip_on=False,
        )
        ax_t.text(
            0.5 * (x0 + x1),
            -1.35,
            g,
            ha="center",
            va="top",
            fontsize=7.0,
            color=GENUS_COLOR[g],
            clip_on=False,
        )
        i0 = i1
    x_left = -tree_width * 1.15
    ax_t.set_xlim(x_left, n)
    ax_t.set_ylim(-1.8, n * 0.55)
    ax_t.set_aspect("equal")
    ax_t.axis("off")

    # Align env / PAV under the AAI base (x=0…n), not under the tree overhang
    ax_t_left, ax_t_w = 0.12, 0.74
    base_left = ax_t_left + ax_t_w * (0.0 - x_left) / (n - x_left)
    base_w = ax_t_w * n / (n - x_left)

    cax = fig.add_axes([0.955, 0.55, 0.015, 0.28])
    gp, gc = [], []
    for a, b in zip(np.linspace(65, 100, 200)[:-1], np.linspace(65, 100, 200)[1:]):
        gp.append([(0, a), (1, a), (1, b), (0, b)])
        gc.append(CMAP_AAI(norm(0.5 * (a + b))))
    cax.add_collection(PolyCollection(gp, facecolors=gc, edgecolors="none", rasterized=False))
    cax.set_xlim(0, 1)
    cax.set_ylim(65, 100)
    cax.set_xticks([])
    cax.yaxis.tick_right()
    cax.set_ylabel("AAI (%)", fontsize=7)
    cax.yaxis.set_label_position("right")
    cax.tick_params(labelsize=6.5)

    # Keep a clear gap under AAI genus labels so text is not clipped/overlaid
    ax_env = fig.add_axes([base_left, 0.422, base_w, 0.016])
    env_polys, env_cols = [], []
    for j, e in enumerate(envs):
        env_polys.append([(j - 0.5, 0), (j + 0.5, 0), (j + 0.5, 1), (j - 0.5, 1)])
        env_cols.append(ENV_COLOR.get(e, "#CCCCCC"))
    ax_env.add_collection(
        PolyCollection(env_polys, facecolors=env_cols, edgecolors="none", rasterized=False)
    )
    ax_env.set_xlim(-0.5, n - 0.5)
    ax_env.set_ylim(0, 1)
    ax_env.set_yticks([])
    ax_env.set_xticks([])
    ax_env.set_ylabel("Env", fontsize=6.5, rotation=0, ha="right", va="center", labelpad=8, color=MUTED)
    for sp in ax_env.spines.values():
        sp.set_visible(False)

    # Labels | colour side-bar | matrix  (separate axes so text cannot cross the bar)
    lab_w, bar_w, gap = 0.132, 0.011, 0.003
    pav_y, pav_h = 0.068, 0.340
    ax_lab = fig.add_axes([base_left - lab_w - bar_w - gap - 0.002, pav_y, lab_w, pav_h])
    ax_bar = fig.add_axes([base_left - bar_w - 0.001, pav_y, bar_w, pav_h], sharey=ax_lab)
    ax_p = fig.add_axes([base_left, pav_y, base_w, pav_h], sharey=ax_lab)
    for ax_ in (ax_lab, ax_bar):
        ax_.set_ylim(n_r - 0.5, -0.5)
        ax_.axis("off")
    ax_lab.set_xlim(0, 1)
    ax_bar.set_xlim(0, 1)
    ax_p.set_facecolor("#FCFBF8")
    segs, scol = [], []
    for ri in range(n_r):
        gcol = row_meta[ri][1]
        for j in np.flatnonzero(pav[ri]):
            segs.append(
                [
                    (j - 0.42, ri - 0.38),
                    (j + 0.42, ri - 0.38),
                    (j + 0.42, ri + 0.38),
                    (j - 0.42, ri + 0.38),
                ]
            )
            scol.append(gcol)
    ax_p.add_collection(
        PolyCollection(segs, facecolors=scol, edgecolors="none", linewidths=0, rasterized=False)
    )

    boundaries = []
    cur = None
    for i, m in enumerate(row_meta):
        if m[0] != cur:
            if i > 0:
                boundaries.append(i - 0.5)
            cur = m[0]
    for b in boundaries:
        ax_p.axhline(b, color="#D8D4CC", lw=0.8, zorder=3)

    # Side bars only in ax_bar; gene names only in ax_lab (right-aligned, never past the bar)
    i0 = 0
    for gname, gcol, comps in GROUPS:
        i1 = i0 + len(comps) - 1
        ax_bar.add_patch(
            mpatches.Rectangle(
                (0.05, i0 - 0.38),
                0.90,
                (i1 - i0) + 0.76,
                linewidth=0,
                facecolor=gcol,
            )
        )
        i0 = i1 + 1
    for ri, m in enumerate(row_meta):
        ax_lab.text(
            0.98,
            ri,
            m[2],
            ha="right",
            va="center",
            fontsize=6.4,
            color=m[1],
            clip_on=False,
        )

    ax_p.set_yticks([])
    ax_p.set_xlim(-0.5, n - 0.5)
    ax_p.set_ylim(n_r - 0.5, -0.5)
    ax_p.set_xticks([])
    for i in range(1, n):
        if genera[i] != genera[i - 1]:
            ax_p.axvline(i - 0.5, color="#C8C4BC", lw=0.7, zorder=1)
            ax_env.axvline(i - 0.5, color="white", lw=0.7)
    for sp in ax_p.spines.values():
        sp.set_visible(False)
    ax_p.tick_params(length=0)

    # Upper-right legends: larger type, equal vertical gaps between the three blocks
    g_handles = [mpatches.Patch(color=GENUS_COLOR[g], label=g) for g in GENUS_ORDER]
    e_handles = [
        mpatches.Patch(color=ENV_COLOR["cold"], label="cold"),
        mpatches.Patch(color=ENV_COLOR["temperate"], label="temperate"),
    ]
    p_handles = [mpatches.Patch(color=c, label=n) for n, c, _ in GROUPS]
    leg_kw = dict(
        loc="upper left",
        frameon=False,
        fontsize=7.2,
        title_fontsize=7.8,
        ncol=1,
        borderaxespad=0.0,
        labelspacing=0.30,
        handlelength=1.0,
        handleheight=0.85,
        handletextpad=0.45,
        alignment="left",
    )
    leg_x = 0.765
    y_top = 0.860
    gap = 0.024
    blocks = [
        (g_handles, "Genus"),
        (e_handles, "Source"),
        (p_handles, "Pathway group"),
    ]
    legends = []
    for handles, title in blocks:
        leg = fig.legend(handles=handles, title=title, bbox_to_anchor=(leg_x, y_top), **leg_kw)
        fig.add_artist(leg)
        legends.append(leg)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    inv = fig.transFigure.inverted()
    y_cursor = y_top
    for i, leg in enumerate(legends):
        bb = leg.get_window_extent(renderer)
        x0, y0 = inv.transform((bb.x0, bb.y0))
        x1, y1 = inv.transform((bb.x1, bb.y1))
        h = y1 - y0
        if i == 0:
            y_cursor = y_top
        else:
            y_cursor = y_cursor - gap
        leg.set_bbox_to_anchor((leg_x, y_cursor))
        # next block starts below this one
        y_cursor = y_cursor - h
    fig.canvas.draw()

    ax_n = fig.add_axes([0.878, pav_y, 0.095, pav_h], sharey=ax_p)
    ns = [m[3] for m in row_meta]
    for ri in range(n_r):
        ax_p.axhline(ri + 0.5, color="#E6E2DA", lw=0.45, zorder=0)
        ax_n.axhline(ri + 0.5, color="#E6E2DA", lw=0.45, zorder=0)
    ax_n.barh(range(n_r), ns, color=[m[1] for m in row_meta], height=0.68, edgecolor="none", zorder=2)
    for ri, nv in enumerate(ns):
        ax_n.text(
            nv + 2.0,
            ri,
            str(nv),
            ha="left",
            va="center",
            fontsize=5.4,
            color=INK,
            clip_on=False,
            zorder=3,
        )
    ax_n.set_xlim(0, 148)
    ax_n.set_xticks([0, 113])
    ax_n.set_xticklabels(["0", "113"], fontsize=5.5)
    ax_n.set_xlabel("Genomes with gene (n)", fontsize=5.8, color=MUTED)
    ax_n.tick_params(axis="y", left=False, labelleft=False, length=0)
    for sp in ("top", "right", "left"):
        ax_n.spines[sp].set_visible(False)

    cap = (
        "Draft Fig2c: tip-up AAI with a narrow Fig.1 species tree along the left "
        f"hypotenuse; below, {n_r} pathway component "
        "markers (binary presence). IBP = binary PF11999 support. Annotation support only."
    )
    (OUT / "Fig2c_aai_triangle_pav_draft_caption.txt").write_text(cap + "\n", encoding="utf-8")
    pdf = OUT / "Fig2c_aai_triangle_pav_draft.pdf"
    png = OUT / "Fig2c_aai_triangle_pav_draft.png"
    fig.savefig(pdf, bbox_inches="tight", pad_inches=0.12)
    fig.savefig(png, dpi=220, bbox_inches="tight", pad_inches=0.12)
    plt.close(fig)
    print(pdf)
    print(cap)


if __name__ == "__main__":
    main()
