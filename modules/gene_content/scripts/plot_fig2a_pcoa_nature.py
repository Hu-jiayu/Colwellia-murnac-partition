#!/usr/bin/env python3
"""Fig2a: accessory-gene Dice PCoA with genus PC1 curves, source PC2 boxes, R² null.

Encoding
- Colour = genus; shape = source (cold ♦ / temperate ●)
- Top: smooth genus density curves along PCoA1
- Right of PCoA: PCoA2 boxplots by cold / temperate (same points as scatter; share y)
- Far right: R² observed vs null
"""

from __future__ import annotations

import csv
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import font_manager
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
from matplotlib.patches import Ellipse
from scipy.spatial.distance import pdist, squareform
from scipy.stats import chi2, gaussian_kde

REPRO = Path(__file__).resolve().parents[1]
INPUT = REPRO / "input"
OUT = REPRO / "figures"
OUT_DIR = REPRO / "stats"
OUT.mkdir(parents=True, exist_ok=True)
OUT_DIR.mkdir(parents=True, exist_ok=True)
MATRIX = INPUT / "MEGAMATRIX_renamed.txt"
LABELS = INPUT / "Table_S1_113基因组主标签.tsv"
SOURCE = INPUT / "source_detail.tsv"
WORKBOOK = INPUT / "02_Colwellia_g_90_5_drep_3.xlsx"
OLD = INPUT / "PCoA_axis_polarity_reference_53cold_60temperate_SUPERSEDED.tsv"

GENUS_ORDER = ["Cognaticolwellia", "Colwellia_A", "Pseudocolwellia", "Colwellia"]
GENUS_COLOR = {
    "Cognaticolwellia": "#C9965E",
    "Colwellia_A": "#B87494",
    "Pseudocolwellia": "#8B84B8",
    "Colwellia": "#5F9E8C",
}
ENV_ORDER = ["cold", "temperate"]
ENV_COLOR = {"cold": "#6FA4C4", "temperate": "#C98A8A"}
SOURCE_MARKER = {"cold": "D", "temperate": "o"}
SOURCE_GREY = "#6E6E6E"
N_NULL = 999
SEED = 42
POINT_SIZE = 42
POINT_ALPHA = 0.72
EDGE_LW = 0.65
# The source P value comes from the separate 9,999-permutation analysis.
# The genus P value is calculated from this run's unrestricted null draws.
P_SOURCE_AFTER_GENUS = 0.0001


def norm_genome_id(x) -> str:
    a = str(x).strip()
    for p in ("RS_", "GB_", "o_"):
        if a.startswith(p):
            a = a[len(p) :]
    return a.split(".")[0]


def parse_ogt_midpoint(value) -> float | None:
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return None
    s = str(value).strip()
    if not s or s.lower() in {"nan", "none", "-"}:
        return None
    m = re.match(r"^(\d+(?:\.\d+)?)\s*[-–—]\s*(\d+(?:\.\d+)?)$", s)
    if m:
        return 0.5 * (float(m.group(1)) + float(m.group(2)))
    try:
        return float(s)
    except ValueError:
        return None


def load_ogt_table() -> pd.DataFrame:
    """Curated workbook OGT (°C) for genomes with a source class."""
    df = pd.read_excel(WORKBOOK)
    rows = []
    for _, row in df.iterrows():
        ogt = parse_ogt_midpoint(row.get("OGT"))
        if ogt is None:
            continue
        env = str(row.get("env_class") or "").strip().lower()
        if env not in ENV_COLOR:
            continue
        rows.append({"genome": norm_genome_id(row["genome"]), "env": env, "OGT_C": float(ogt)})
    return pd.DataFrame(rows)


def gower(dist: np.ndarray) -> np.ndarray:
    a = -0.5 * dist * dist
    n = a.shape[0]
    cent = np.eye(n) - np.ones((n, n)) / n
    return cent @ a @ cent


def hat(design: np.ndarray) -> np.ndarray:
    q, r = np.linalg.qr(design, mode="reduced")
    diag = np.abs(np.diag(r))
    tol = 1e-8 * (diag.max() if len(diag) else 1.0)
    q = q[:, diag > tol]
    return q @ q.T


def design_genus(genus: np.ndarray) -> np.ndarray:
    cols = [np.ones(len(genus))]
    for name in GENUS_ORDER[1:]:
        cols.append((genus == name).astype(float))
    return np.column_stack(cols)


def design_genus_source(genus: np.ndarray, env: np.ndarray) -> np.ndarray:
    return np.column_stack([design_genus(genus), (env == "cold").astype(float)])


def r2_genus(gmat: np.ndarray, genus: np.ndarray) -> float:
    ss_total = float(np.trace(gmat))
    return float(np.trace(hat(design_genus(genus)) @ gmat)) / ss_total


def r2_source_after_genus(gmat: np.ndarray, genus: np.ndarray, env: np.ndarray) -> float:
    ss_total = float(np.trace(gmat))
    ss_g = float(np.trace(hat(design_genus(genus)) @ gmat))
    ss_gs = float(np.trace(hat(design_genus_source(genus, env)) @ gmat))
    return (ss_gs - ss_g) / ss_total


def tiny_jitter(x, y, scale=0.0048):
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    key = np.round(x / scale).astype(int) * 100000 + np.round(y / scale).astype(int)
    xo, yo = x.copy(), y.copy()
    for k in np.unique(key):
        idx = np.where(key == k)[0]
        if len(idx) <= 1:
            continue
        ang = np.linspace(0, 2 * np.pi, len(idx), endpoint=False)
        rad = scale * 0.5
        xo[idx] = x[idx] + rad * np.cos(ang)
        yo[idx] = y[idx] + rad * np.sin(ang)
    return xo, yo


def conf_ellipse(ax, x, y, color, level=0.95):
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    if len(x) < 3:
        return
    cov = np.cov(x, y)
    if not np.isfinite(cov).all() or np.linalg.det(cov) <= 0:
        return
    vals, vecs = np.linalg.eigh(cov)
    order = vals.argsort()[::-1]
    vals, vecs = vals[order], vecs[:, order]
    theta = np.degrees(np.arctan2(*vecs[:, 0][::-1]))
    scale = chi2.ppf(level, df=2)
    width, height = 2 * np.sqrt(vals * scale)
    ax.add_patch(
        Ellipse(
            xy=(x.mean(), y.mean()),
            width=width,
            height=height,
            angle=theta,
            facecolor=color,
            edgecolor=color,
            alpha=0.14,
            lw=1.35,
            zorder=1,
        )
    )


def _fmt_p(p: float) -> str:
    """Reference-style P text (P = .0001)."""
    if p < 0.001:
        return "P = .0001" if p <= 0.0001 else f"P = {p:.4f}".replace("P = 0", "P = .")
    return f"P = {p:.4f}"


def plot_r2_null_hist(
    ax,
    null_vals,
    obs,
    color,
    title,
    p_val,
    *,
    ylabel: bool = True,
    footnote: str | None = None,
):
    """Stacked null-histogram style matching the reference R² panels."""
    null_pct = np.asarray(null_vals, float) * 100.0
    obs_pct = float(obs) * 100.0
    # bins cover null + a little past observed so the dashed line sits in-frame
    x_hi = max(float(np.percentile(null_pct, 99.5)) * 1.15, obs_pct * 1.12, 1.0)
    n_bins = 28 if x_hi > 10 else 22
    # Soft pastel tint of the panel accent (null cloud)
    ax.hist(
        null_pct,
        bins=np.linspace(0.0, x_hi, n_bins),
        density=True,
        color=color,
        alpha=0.28,
        edgecolor="white",
        linewidth=0.45,
        zorder=1,
    )
    ymin, ymax = ax.get_ylim()
    y_top = ymax * 0.88 if ymax > 0 else 1.0
    ax.plot([obs_pct, obs_pct], [0.0, y_top], color=color, ls="--", lw=1.45, zorder=3)
    ax.scatter([obs_pct], [y_top], s=22, c=color, zorder=4, linewidths=0)
    # label: % above the dot, P below / beside
    ax.text(
        obs_pct,
        y_top + ymax * 0.04,
        f"{obs_pct:.1f}%",
        ha="center",
        va="bottom",
        fontsize=8.2,
        fontweight="bold",
        color=color,
        clip_on=False,
        zorder=5,
    )
    ax.text(
        obs_pct + x_hi * 0.02,
        y_top - ymax * 0.02,
        _fmt_p(p_val),
        ha="left",
        va="top",
        fontsize=7.0,
        color="#333333",
        clip_on=False,
        zorder=5,
    )
    ax.set_xlim(0.0, x_hi)
    ax.set_ylim(0.0, ymax * 1.18)
    ax.set_title(title, fontsize=8.4, pad=3, loc="left", color="#222222")
    ax.set_xlabel("$R^2$ (%)", fontsize=7.6, labelpad=2)
    if ylabel:
        ax.set_ylabel("Density", fontsize=7.6, labelpad=2)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(length=2.8, labelsize=7.0)
    ax.grid(False)
    if footnote:
        ax.text(
            0.0,
            -0.22,
            footnote,
            transform=ax.transAxes,
            fontsize=6.0,
            color="#666666",
            ha="left",
            va="top",
            clip_on=False,
            linespacing=1.25,
        )


def main(simple: bool = False) -> None:
    """If simple=True, export PCoA only (Fig2b) with a one-line R² note — no null panel."""
    for fp in ("/System/Library/Fonts/Supplemental/Arial.ttf",):
        try:
            font_manager.fontManager.addfont(fp)
        except Exception:
            pass
    plt.rcParams.update(
        {"font.family": "Arial", "font.size": 9, "pdf.fonttype": 42, "axes.linewidth": 0.7}
    )
    rng = np.random.default_rng(SEED)

    with MATRIX.open(newline="") as f:
        r = csv.reader(f, delimiter=" ", quotechar='"')
        h = next(r)
        genomes = h[1:114]
        rows = [
            np.fromiter((int(x) for x in row[1:114]), dtype=np.int16, count=113) > 0 for row in r
        ]
    present = np.vstack(rows)
    prev = present.sum(1)
    mask = (prev >= 3) & (prev <= 110)
    acc = present[mask].T.astype(bool)
    dist = squareform(pdist(acc, metric="dice"))
    dist = np.nan_to_num(dist, nan=1.0)
    gmat = gower(dist)
    eigval, eigvec = np.linalg.eigh(gmat)
    o = np.argsort(eigval)[::-1]
    eigval, eigvec = eigval[o], eigvec[:, o]
    pos = eigval > 1e-8
    coords = (eigvec * np.sqrt(np.clip(eigval, 0, None)))[:, :2]
    var = (100.0 * eigval[pos] / eigval[pos].sum())[:2]

    env_map = {}
    with SOURCE.open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            env_map[row["matrix_name"]] = row["env_class_master"]
            env_map[row["tree_tip"]] = row["env_class_master"]
    lab = pd.read_csv(LABELS, sep="\t")
    old = pd.read_csv(OLD, sep="\t")
    meta = pd.DataFrame({"sample": genomes, "PC1": coords[:, 0], "PC2": coords[:, 1]})
    meta = meta.merge(
        lab[["matrix_name", "tree_tip", "genus"]], left_on="sample", right_on="matrix_name"
    )
    meta["env"] = meta["tree_tip"].map(env_map)
    meta = meta.merge(old[["sample", "PC1", "PC2"]], on="sample", suffixes=("", "_old"))
    if np.corrcoef(meta.PC1, meta.PC1_old)[0, 1] < 0:
        meta["PC1"] *= -1
    if np.corrcoef(meta.PC2, meta.PC2_old)[0, 1] < 0:
        meta["PC2"] *= -1

    genus = meta["genus"].to_numpy()
    env = meta["env"].to_numpy()
    obs_g = r2_genus(gmat, genus)
    obs_s = r2_source_after_genus(gmat, genus, env)

    null_g = null_s = None
    if not simple:
        null_g = np.empty(N_NULL)
        for i in range(N_NULL):
            null_g[i] = r2_genus(gmat, rng.permutation(genus))
        groups = [np.where(genus == name)[0] for name in GENUS_ORDER]
        null_s = np.empty(N_NULL)
        for i in range(N_NULL):
            perm = env.copy()
            for idx in groups:
                perm[idx] = rng.permutation(perm[idx])
            null_s[i] = r2_source_after_genus(gmat, genus, perm)

    if simple:
        fig = plt.figure(figsize=(5.4, 4.8))
        ax = fig.add_axes([0.12, 0.12, 0.84, 0.82])
        ax_top = ax_v = ax_r2g = ax_r2s = None
    else:
        # Top: genus PC1 curves; main: PCoA; mid-right: source PC2 boxes;
        # far-right: stacked R² null histograms (genus / source)
        fig = plt.figure(figsize=(9.6, 6.0))
        gs = GridSpec(
            2,
            3,
            height_ratios=[1.05, 3.85],
            width_ratios=[3.40, 0.90, 1.85],
            hspace=0.04,
            wspace=0.10,
            left=0.07,
            right=0.98,
            top=0.93,
            bottom=0.14,
        )
        ax_top = fig.add_subplot(gs[0, 0])
        ax = fig.add_subplot(gs[1, 0], sharex=ax_top)
        ax_v = fig.add_subplot(gs[1, 1], sharey=ax)
        gs_r2 = gs[:, 2].subgridspec(2, 1, hspace=0.42)
        ax_r2g = fig.add_subplot(gs_r2[0])
        ax_r2s = fig.add_subplot(gs_r2[1])

    for g in GENUS_ORDER:
        bit = meta[meta.genus == g]
        conf_ellipse(ax, bit.PC1.values, bit.PC2.values, GENUS_COLOR[g])

    for env_lab, marker in (("temperate", "o"), ("cold", "D")):
        for g in GENUS_ORDER:
            bit = meta[(meta.genus == g) & (meta.env == env_lab)]
            if bit.empty:
                continue
            x, y = tiny_jitter(bit.PC1.values, bit.PC2.values)
            ax.scatter(
                x,
                y,
                s=POINT_SIZE,
                c=GENUS_COLOR[g],
                marker=marker,
                alpha=POINT_ALPHA,
                linewidths=EDGE_LW,
                edgecolors="white",
                zorder=3,
            )

    ax.axhline(0, color="#E8E8E8", lw=0.75, zorder=0)
    ax.axvline(0, color="#E8E8E8", lw=0.75, zorder=0)
    ax.grid(True, color="#F0F0F0", lw=0.55, zorder=0)
    ax.set_axisbelow(True)
    ax.set_xlabel(f"PCoA1 ({var[0]:.1f}%)", fontsize=9.5)
    ax.set_ylabel(f"PCoA2 ({var[1]:.1f}%)", fontsize=9.5)
    for sp in ax.spines.values():
        sp.set_visible(True)
        sp.set_linewidth(0.9)
        sp.set_color("#222222")
    ax.tick_params(
        which="both",
        direction="in",
        length=3.2,
        width=0.8,
        labelsize=8.0,
        top=True,
        right=True,
        bottom=True,
        left=True,
    )
    if simple:
        unexplained = 100.0 - 100.0 * (obs_g + obs_s)
        ax.text(
            0.03,
            0.97,
            (
                "10,790 accessory families (3–110 genomes)\n"
                f"Genus $R^2$={obs_g*100:.1f}%; "
                f"source after genus $R^2$={obs_s*100:.1f}% "
                f"($P$={P_SOURCE_AFTER_GENUS:.4f}); "
                f"{unexplained:.1f}% unexplained"
            ),
            transform=ax.transAxes,
            fontsize=6.6,
            color="#555555",
            va="top",
            ha="left",
            linespacing=1.35,
        )
    else:
        ax.text(
            0.03,
            0.97,
            "10,790 families (present in 3–110 genomes)",
            transform=ax.transAxes,
            fontsize=7.2,
            color="#555555",
            va="top",
            ha="left",
        )

    # Encoding legend (source shape; genus colours shown in top density)
    source_handles = [
        Line2D(
            [0],
            [0],
            marker=SOURCE_MARKER[e],
            color="none",
            markerfacecolor=SOURCE_GREY,
            markeredgecolor="white",
            markeredgewidth=0.65,
            markersize=7.0,
            label=e,
        )
        for e in ENV_ORDER
    ]
    genus_handles = [
        Line2D(
            [0],
            [0],
            marker="o",
            color="none",
            markerfacecolor=GENUS_COLOR[g],
            markeredgecolor="white",
            markeredgewidth=0.65,
            markersize=6.5,
            alpha=0.9,
            label=g,
        )
        for g in GENUS_ORDER
    ]
    if ax_top is None:
        # Simple PCoA: Genus | Source side-by-side, upper right
        leg_g = ax.legend(
            handles=genus_handles,
            loc="upper left",
            bbox_to_anchor=(0.62, 0.98),
            frameon=False,
            fontsize=7.0,
            title="Genus",
            title_fontsize=7.4,
            labelspacing=0.22,
            handletextpad=0.3,
            borderaxespad=0.2,
        )
        ax.add_artist(leg_g)
        ax.legend(
            handles=source_handles,
            loc="upper left",
            bbox_to_anchor=(0.84, 0.98),
            frameon=False,
            fontsize=7.0,
            title="Source",
            title_fontsize=7.4,
            labelspacing=0.22,
            handletextpad=0.3,
            borderaxespad=0.2,
        )

    if ax_top is not None:
        # Smooth genus density curves along PCoA1
        x_all = meta.PC1.to_numpy(dtype=float)
        xpad = 0.06 * (np.nanmax(x_all) - np.nanmin(x_all) + 1e-9)
        x_grid = np.linspace(np.nanmin(x_all) - xpad, np.nanmax(x_all) + xpad, 320)
        for g in GENUS_ORDER:
            vals = meta.loc[meta.genus == g, "PC1"].to_numpy(dtype=float)
            if len(vals) < 2 or np.std(vals) < 1e-9:
                continue
            dens = gaussian_kde(vals)(x_grid)
            ax_top.fill_between(x_grid, dens, color=GENUS_COLOR[g], alpha=0.18, linewidth=0)
            ax_top.plot(x_grid, dens, color=GENUS_COLOR[g], lw=1.55, solid_capstyle="round", label=g)
        ax_top.set_ylabel("Density", fontsize=8.0)
        ax_top.set_ylim(bottom=0)
        ax_top.tick_params(labelbottom=False, labelsize=7.0, length=2.8, width=0.7)
        ax_top.spines["top"].set_visible(False)
        ax_top.spines["right"].set_visible(False)
        ax_top.grid(axis="y", color="#F0F0F0", lw=0.55, zorder=0)
        ax_top.set_axisbelow(True)
        # Genus | Source side-by-side on the density strip
        leg_g = ax_top.legend(
            handles=genus_handles,
            loc="upper left",
            bbox_to_anchor=(0.52, 1.05),
            frameon=False,
            fontsize=6.2,
            title="Genus",
            title_fontsize=6.6,
            labelspacing=0.18,
            handletextpad=0.35,
            borderaxespad=0.05,
            ncol=1,
        )
        ax_top.add_artist(leg_g)
        ax_top.legend(
            handles=source_handles,
            loc="upper left",
            bbox_to_anchor=(0.78, 1.05),
            frameon=False,
            fontsize=6.2,
            title="Source",
            title_fontsize=6.6,
            labelspacing=0.18,
            handletextpad=0.35,
            borderaxespad=0.05,
            ncol=1,
        )

    if ax_v is not None:
        # PCoA2 boxplots by source (same 66 cold / 47 temperate points as the scatter)
        box_color = {"cold": "#5BA3C6", "temperate": "#D97A7A"}
        data_by_env = {
            e: meta.loc[meta.env == e, "PC2"].to_numpy(dtype=float) for e in ENV_ORDER
        }
        box_pos = [0.0, 0.38]
        bp = ax_v.boxplot(
            [data_by_env[e] for e in ENV_ORDER],
            positions=box_pos,
            widths=0.18,
            patch_artist=True,
            showfliers=False,
            whis=1.5,
            manage_ticks=False,
            zorder=3,
        )
        for box, e in zip(bp["boxes"], ENV_ORDER):
            box.set_facecolor(box_color[e])
            box.set_edgecolor("#2A2A2A")
            box.set_linewidth(0.95)
            box.set_alpha(0.55)
        for med in bp["medians"]:
            med.set_color("#1A1A1A")
            med.set_linewidth(1.2)
        for w in bp["whiskers"] + bp["caps"]:
            w.set_color("#2A2A2A")
            w.set_linewidth(0.9)
        for i, e in enumerate(ENV_ORDER):
            vals = data_by_env[e]
            if len(vals) == 0:
                continue
            ax_v.scatter(
                np.full(len(vals), box_pos[i]) + rng.uniform(-0.045, 0.045, size=len(vals)),
                vals,
                s=11,
                c=box_color[e],
                edgecolors="white",
                linewidths=0.35,
                alpha=0.85,
                zorder=4,
            )
        ax_v.set_xlim(-0.28, 0.66)
        ax_v.set_xticks(box_pos)
        ax_v.set_xticklabels(
            [f"cold\n(n={len(data_by_env['cold'])})", f"temperate\n(n={len(data_by_env['temperate'])})"],
            fontsize=6.8,
        )
        ax_v.tick_params(labelleft=False, labelsize=6.8, length=2.8, width=0.7)
        ax_v.spines["top"].set_visible(False)
        ax_v.spines["right"].set_visible(False)
        ax_v.grid(axis="y", color="#F0F0F0", lw=0.55, zorder=0)
        ax_v.set_axisbelow(True)

    if ax_r2g is not None:
        # Reference-style null histograms with observed dashed line
        plot_r2_null_hist(
            ax_r2g,
            null_g,
            obs_g,
            "#4D8076",
            "Genus (marginal)",
            (np.count_nonzero(null_g >= obs_g) + 1) / (len(null_g) + 1),
            ylabel=True,
        )
        plot_r2_null_hist(
            ax_r2s,
            null_s,
            obs_s,
            "#4672A4",
            "Source after genus",
            P_SOURCE_AFTER_GENUS,
            ylabel=False,
        )

    OUT.mkdir(parents=True, exist_ok=True)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    if simple:
        for p in (
            OUT / "Fig2b_PCoA_simple.pdf",
            OUT / "Fig2b_PCoA_simple.png",
            OUT_DIR / "Fig2b_PCoA_simple.pdf",
        ):
            fig.savefig(p, dpi=260 if p.suffix == ".png" else None)
        plt.close(fig)
        print(f"wrote Fig2b simple PCoA; genus R²={obs_g*100:.2f}% source={obs_s*100:.2f}%")
        return

    # Keep a small gap between PCoA and source boxplots (not flush);
    # park the stacked R² histograms just to the right of the boxes.
    fig.canvas.draw()
    pos_a = ax.get_position()
    pos_v = ax_v.get_position()
    pos_g = ax_r2g.get_position()
    pos_s = ax_r2s.get_position()
    ax_v.set_position([pos_a.x1 + 0.014, pos_a.y0, pos_v.width, pos_a.height])
    pos_v = ax_v.get_position()
    r2_x0 = pos_v.x1 + 0.028
    r2_w = pos_g.width
    ax_r2g.set_position([r2_x0, pos_g.y0, r2_w, pos_g.height])
    ax_r2s.set_position([r2_x0, pos_s.y0, r2_w, pos_s.height])

    for p in (OUT / "Fig2_PCoA_style_Nature_preview.png", OUT / "Fig2a_PCoA_Nature_refined.png"):
        fig.savefig(p, dpi=260)
    for p in (
        OUT / "Fig2_PCoA_style_Nature_preview.pdf",
        OUT / "Fig2a_PCoA_Nature_refined.pdf",
        OUT_DIR / "Fig2a_PCoA_Nature_refined.pdf",
    ):
        fig.savefig(p)
    plt.close(fig)

    pd.DataFrame(
        {"null_r2_genus_marginal": null_g, "null_r2_source_after_genus": null_s}
    ).to_csv(OUT_DIR / "Fig2a_R2_null_distributions.tsv", sep="\t", index=False)
    print(
        f"wrote refined Fig2a; genus R²={obs_g*100:.2f}% source_inc={obs_s*100:.2f}% "
        f"(null {N_NULL})"
    )


if __name__ == "__main__":
    import sys

    main(simple="--simple" in sys.argv)
