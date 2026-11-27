#!/usr/bin/env python3
"""Fig. 2: accessory Dice PCoA + sequential variance (primary: 10,790 families).

Primary family set: present in 3–110 of 113 genomes (excludes singletons /
doubletons and near-ubiquitous families). Sensitivity: all prevalence <95%
auxiliary families (27,557) is written to the stats table only.

Panel b reports shares of *total* sum of squares under genus-first order:
  - genus (marginal)
  - source after genus (incremental)
  - remaining
Partial R² and source-first marginal R² are reported in the footer / stats,
not as bars that look commensurate with the genus marginal.
"""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import font_manager
from matplotlib.lines import Line2D
from scipy.spatial.distance import pdist, squareform

REPRO = Path(__file__).resolve().parents[1]
INPUT = REPRO / "input"
MATRIX = INPUT / "MEGAMATRIX_renamed.txt"
LABELS = INPUT / "Table_S1_113基因组主标签.tsv"
SOURCE = INPUT / "source_detail.tsv"
OLD_COORDS = INPUT / "PCoA_axis_polarity_reference_53cold_60temperate_SUPERSEDED.tsv"
OUT_DIR = REPRO / "stats"
FIG_LAST = REPRO / "figures"
OUT_DIR.mkdir(parents=True, exist_ok=True)
FIG_LAST.mkdir(parents=True, exist_ok=True)
OUT_STEM = "Fig2_accessory_PCoA_variance"
N_PERM = 9999
SEED = 42
# Primary analysis filter (Methods): present in 3–110 genomes.
MIN_PREV, MAX_PREV = 3, 110

GENUS_ORDER = ["Cognaticolwellia", "Colwellia_A", "Pseudocolwellia", "Colwellia"]
GENUS_COLOR = {
    "Cognaticolwellia": "#C9965E",
    "Colwellia_A": "#B87494",
    "Pseudocolwellia": "#8B84B8",
    "Colwellia": "#5F9E8C",
}
INK = "#222222"


def load_matrix():
    with MATRIX.open(newline="") as handle:
        reader = csv.reader(handle, delimiter=" ", quotechar='"')
        header = next(reader)
        genomes = header[1:114]
        if len(genomes) != 113:
            raise SystemExit(f"expected 113 genomes, got {len(genomes)}")
        rows = []
        for row in reader:
            vals = np.fromiter((int(x) for x in row[1:114]), dtype=np.int16, count=113)
            rows.append(vals > 0)
    return genomes, np.vstack(rows)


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


def design_source(env: np.ndarray) -> np.ndarray:
    return np.column_stack([np.ones(len(env)), (env == "cold").astype(float)])


def design_genus_source(genus: np.ndarray, env: np.ndarray) -> np.ndarray:
    return np.column_stack(
        [design_genus(genus), (env == "cold").astype(float)]
    )


def sequential_terms(g: np.ndarray, genus: np.ndarray, env: np.ndarray) -> dict:
    ss_total = float(np.trace(g))
    h_g = hat(design_genus(genus))
    h_s = hat(design_source(env))
    h_gs = hat(design_genus_source(genus, env))
    ss_genus = float(np.trace(h_g @ g))
    ss_source_marginal = float(np.trace(h_s @ g))
    ss_full_gs = float(np.trace(h_gs @ g))
    ss_source_after_genus = ss_full_gs - ss_genus
    ss_genus_after_source = ss_full_gs - ss_source_marginal
    df_res = len(genus) - int(np.linalg.matrix_rank(design_genus_source(genus, env), tol=1e-8))
    ms_res = (ss_total - ss_full_gs) / df_res
    return {
        "ss_total": ss_total,
        "r2_genus_marginal": ss_genus / ss_total,
        "r2_source_marginal": ss_source_marginal / ss_total,
        "r2_source_after_genus": ss_source_after_genus / ss_total,
        "r2_genus_after_source": ss_genus_after_source / ss_total,
        "partial_r2_source_after_genus": ss_source_after_genus / (ss_total - ss_genus),
        "partial_r2_genus_after_source": ss_genus_after_source
        / (ss_total - ss_source_marginal),
        "r2_remaining_genus_first": 1.0 - ss_full_gs / ss_total,
        "pseudo_f_source_after_genus": (ss_source_after_genus / 1.0) / ms_res,
        "df_res": df_res,
        "ss_full_genus_first": ss_full_gs,
    }


def within_genus_p(gmat: np.ndarray, genus: np.ndarray, env: np.ndarray, obs_full: float) -> float:
    rng = np.random.default_rng(SEED)
    groups = [np.where(genus == name)[0] for name in GENUS_ORDER]
    exceed = 0
    for _ in range(N_PERM):
        perm = env.copy()
        for idx in groups:
            perm[idx] = rng.permutation(perm[idx])
        ss_full = float(np.trace(hat(design_genus_source(genus, perm)) @ gmat))
        if ss_full >= obs_full - 1e-8:
            exceed += 1
    return (exceed + 1) / (N_PERM + 1)


def pcoa(gmat: np.ndarray):
    eigval, eigvec = np.linalg.eigh(gmat)
    order = np.argsort(eigval)[::-1]
    eigval = eigval[order]
    eigvec = eigvec[:, order]
    pos = eigval > 1e-8
    scale = np.sqrt(np.clip(eigval, 0, None))
    coords = eigvec * scale
    var = 100.0 * eigval[pos] / eigval[pos].sum()
    return coords[:, :2], var[:2]


def load_env_map() -> dict[str, str]:
    out = {}
    with SOURCE.open(newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            out[r["tree_tip"]] = r["env_class_master"]
            out[r["matrix_name"]] = r["env_class_master"]
    with LABELS.open(newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            out.setdefault(r["tree_tip"], r["env_class_master"])
            out.setdefault(r["matrix_name"], r["env_class_master"])
            out.setdefault(r["genome"], r["env_class_master"])
    return out


def fit_family_set(present, genomes, labels, env_map, mask, set_name: str):
    counts = present.sum(axis=0).astype(int)
    acc = present[mask].T.astype(bool)
    dist = squareform(pdist(acc, metric="dice"))
    dist = np.nan_to_num(dist, nan=1.0)
    gmat = gower(dist)
    coords, var = pcoa(gmat)
    old = pd.read_csv(OLD_COORDS, sep="\t")
    meta = pd.DataFrame(
        {"sample": genomes, "n_families": counts, "PC1": coords[:, 0], "PC2": coords[:, 1]}
    )
    meta = meta.merge(
        labels[["matrix_name", "tree_tip", "genus"]],
        left_on="sample",
        right_on="matrix_name",
        how="left",
    )
    meta["env_class_master"] = meta["tree_tip"].map(env_map)
    miss = meta["env_class_master"].isna()
    if miss.any():
        meta.loc[miss, "env_class_master"] = meta.loc[miss, "sample"].map(env_map)
    meta = meta.merge(old[["sample", "PC1", "PC2"]], on="sample", suffixes=("", "_old"))
    if meta["genus"].isna().any() or meta["env_class_master"].isna().any():
        raise SystemExit(f"{set_name}: sample names did not match labels")
    if np.corrcoef(meta.PC1, meta.PC1_old)[0, 1] < 0:
        meta["PC1"] *= -1
    if np.corrcoef(meta.PC2, meta.PC2_old)[0, 1] < 0:
        meta["PC2"] *= -1

    genus = meta["genus"].to_numpy()
    env = meta["env_class_master"].to_numpy()
    fit = sequential_terms(gmat, genus, env)
    p_source = within_genus_p(gmat, genus, env, fit["ss_full_genus_first"])
    n_cold = int((env == "cold").sum())
    n_temp = int((env == "temperate").sum())
    row = {
        "family_set": set_name,
        "n_families": int(mask.sum()),
        "n_cold": n_cold,
        "n_temperate": n_temp,
        "pcoa1_pct": var[0],
        "pcoa2_pct": var[1],
        **{k: v for k, v in fit.items() if k != "ss_full_genus_first"},
        "P_within_genus_source_after_genus": p_source,
        "n_perm": N_PERM,
    }
    return meta, var, fit, p_source, row


def main() -> None:
    for fp in (
        "/System/Library/Fonts/Supplemental/Arial.ttf",
        "/System/Library/Fonts/Supplemental/Arial Bold.ttf",
    ):
        try:
            font_manager.fontManager.addfont(fp)
        except Exception:
            pass
    plt.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 8,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.linewidth": 0.6,
            "axes.edgecolor": INK,
        }
    )

    genomes, present = load_matrix()
    prev = present.sum(axis=1)
    primary_mask = (prev >= MIN_PREV) & (prev <= MAX_PREV)
    sens_mask = prev < int(np.ceil(0.95 * present.shape[1]))
    if int(primary_mask.sum()) != 10790:
        raise SystemExit(f"expected 10790 families, got {int(primary_mask.sum())}")

    labels = pd.read_csv(LABELS, sep="\t")
    env_map = load_env_map()

    meta, var, fit, p_source, primary_row = fit_family_set(
        present, genomes, labels, env_map, primary_mask, "present_3_to_110"
    )
    _, _, _, _, sens_row = fit_family_set(
        present, genomes, labels, env_map, sens_mask, "auxiliary_lt95_27557"
    )
    if (primary_row["n_cold"], primary_row["n_temperate"]) != (66, 47):
        raise SystemExit(
            f"expected 66/47, got {primary_row['n_cold']}/{primary_row['n_temperate']}"
        )

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    stats = pd.DataFrame([primary_row, sens_row])
    stats_path = OUT_DIR / "Fig2_accessory_Dice_66cold_47temperate.tsv"
    stats.to_csv(stats_path, sep="\t", index=False)
    meta[
        ["sample", "tree_tip", "genus", "env_class_master", "n_families", "PC1", "PC2"]
    ].to_csv(OUT_DIR / "Fig2_accessory_PCoA_coords_66cold_47temperate.tsv", sep="\t", index=False)

    g_pct = fit["r2_genus_marginal"] * 100
    s_inc = fit["r2_source_after_genus"] * 100
    rem = fit["r2_remaining_genus_first"] * 100
    s_marg = fit["r2_source_marginal"] * 100
    partial = fit["partial_r2_source_after_genus"] * 100
    print(
        f"PRIMARY 10790: genus_marg={g_pct:.4f}% source_inc={s_inc:.4f}% "
        f"partial={partial:.4f}% remaining={rem:.4f}% "
        f"source_marg={s_marg:.4f}% P={p_source} PCoA={var[0]:.2f}/{var[1]:.2f}"
    )
    print(
        f"SENS 27557: genus={sens_row['r2_genus_marginal']*100:.4f}% "
        f"source_inc={sens_row['r2_source_after_genus']*100:.4f}%"
    )

    fig, axes = plt.subplots(
        1, 2, figsize=(7.8, 3.65), gridspec_kw={"width_ratios": [1.12, 1.05], "wspace": 0.40}
    )
    fig.subplots_adjust(left=0.08, right=0.98, top=0.82, bottom=0.22)

    ax = axes[0]
    marker = {"cold": "D", "temperate": "o"}
    for gname in GENUS_ORDER:
        for env_lab in ("cold", "temperate"):
            bit = meta[(meta.genus == gname) & (meta.env_class_master == env_lab)]
            if bit.empty:
                continue
            ax.scatter(
                bit.PC1,
                bit.PC2,
                s=22,
                c=GENUS_COLOR[gname],
                marker=marker[env_lab],
                linewidths=0.35 if env_lab == "cold" else 0,
                edgecolors="white" if env_lab == "cold" else "none",
                zorder=3,
            )
    ax.axhline(0, color="#E3E3E3", lw=0.6, zorder=0)
    ax.axvline(0, color="#E3E3E3", lw=0.6, zorder=0)
    ax.set_xlabel(f"PCoA1 ({var[0]:.1f}%)")
    ax.set_ylabel(f"PCoA2 ({var[1]:.1f}%)")
    ax.tick_params(length=2.5, labelsize=7.5)
    ax.set_title(
        "Accessory families present in 3–110 genomes",
        loc="left",
        fontsize=9,
        pad=6,
    )
    genus_handles = [
        Line2D(
            [0],
            [0],
            marker="o",
            color="none",
            markerfacecolor=GENUS_COLOR[g],
            markersize=5.5,
            label=g.replace("_", " "),
        )
        for g in GENUS_ORDER
    ]
    source_handles = [
        Line2D(
            [0],
            [0],
            marker=marker[lab],
            color="none",
            markerfacecolor="#666666",
            markeredgecolor="white",
            markeredgewidth=0.4,
            markersize=5.5,
            label=lab,
        )
        for lab in ("cold", "temperate")
    ]
    leg1 = ax.legend(
        handles=genus_handles,
        frameon=False,
        fontsize=6.0,
        loc="upper left",
        bbox_to_anchor=(0.0, 1.02),
        handletextpad=0.25,
        borderpad=0.1,
        title="Genus",
        title_fontsize=6.0,
    )
    ax.add_artist(leg1)
    ax.legend(
        handles=source_handles,
        frameon=False,
        fontsize=6.0,
        loc="lower left",
        bbox_to_anchor=(0.0, 0.0),
        handletextpad=0.25,
        borderpad=0.1,
        title="Source",
        title_fontsize=6.0,
    )

    ax2 = axes[1]
    # Bars = shares of TOTAL SS under genus-first order only.
    values = [g_pct, s_inc, rem]
    shown = [f"{g_pct:.1f}%", f"{s_inc:.1f}%", f"{rem:.1f}%"]
    labels_bar = [
        "Genus\n(marginal)",
        "Source after genus\n(incremental)",
        "Remaining\n(unexplained)",
    ]
    colors = ["#3D3D3D", "#0072B2", "#D9D9D9"]
    y = np.array([2, 1, 0])
    ax2.barh(y, values, color=colors, height=0.58, zorder=2)
    for yi, text, value in zip(y, shown, values):
        ax2.text(value + 1.0, yi, text, va="center", ha="left", fontsize=8, color=INK)
    ax2.set_yticks(y)
    ax2.set_yticklabels(labels_bar, fontsize=7.2)
    ax2.set_xlim(0, 100)
    ax2.set_xlabel("Share of total sum of squares (genus-first order)")
    ax2.tick_params(length=2.5, labelsize=7.5)
    ax2.set_title(
        f"Dice distance, {int(primary_mask.sum()):,} families",
        loc="left",
        fontsize=9,
        pad=6,
    )
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    p_txt = f"{p_source:g}" if p_source >= 0.0001 else "<0.0001"
    ax2.text(
        0,
        -1.15,
        (
            f"66 cold / 47 temperate. Bars are % of total SS (not partial R²). "
            f"Partial R² for source after genus = {partial:.1f}%. "
            f"Source-first marginal R² = {s_marg:.1f}% (reverse order). "
            f"Source after genus: {N_PERM:,} within-genus permutations, P = {p_txt}."
        ),
        fontsize=6.2,
        color="#333333",
        ha="left",
        va="top",
        wrap=True,
    )

    for axis, letter in zip(axes, "ab"):
        axis.text(
            -0.14,
            1.08,
            letter,
            transform=axis.transAxes,
            fontsize=11,
            fontweight="bold",
            color=INK,
            va="bottom",
            ha="left",
        )

    pdf = OUT_DIR / f"{OUT_STEM}.pdf"
    png = OUT_DIR / f"{OUT_STEM}.png"
    fig.savefig(pdf)
    fig.savefig(png, dpi=300)
    plt.close(fig)

    FIG_LAST.mkdir(parents=True, exist_ok=True)
    for dest in (FIG_LAST / "Fig2.pdf", FIG_LAST / "Figure2.pdf"):
        dest.write_bytes(pdf.read_bytes())
    (FIG_LAST / "Fig2.png").write_bytes(png.read_bytes())

    # Align Methods draft numbers to the primary set.
    methods = REPRO / "deprecated_notes" / "methods_stub.md"  # optional; skipped if missing
    if methods.exists():
        text = methods.read_text(encoding="utf-8")
        old = (
            "在基因组层面计算每个家族的 presence/absence。全数据集出现频率低于 95% 的 "
            "27,557 个家族定义为辅助家族。以二元 Dice 不相似度构建距离矩阵；距离模型先纳入属身份，"
            "再评估来源类别加入后的额外关联。对来源项的检验使用 9,999 次在属内限制的标签置换，"
            "并报告属项对应总变异比例、来源项额外解释的总变异比例及其相对于属模型残差的比例。"
            "用于二维排序展示的 7,404 个家族是单独过滤的可视化集合，不能将该排序的轴百分比解释为完整 "
            "27,557 个家族距离模型的方差分解。"
        )
        new = (
            "在基因组层面计算每个家族的 presence/absence。主分析保留在 3–110 个基因组中出现的 "
            "10,790 个家族（剔除仅在 1–2 个基因组出现的稀有家族及近遍在家族），以二元 Dice "
            "不相似度构建距离矩阵。顺序距离模型先纳入属身份，再评估来源类别加入后的增量；"
            "同时报告来源先入的边际 R²，以避免只读单一进入顺序。属项与来源增量均以占总平方和的"
            "比例报告；来源项另给出相对属模型残差的 partial R²。对来源增量的检验使用 9,999 次"
            "属内限制置换。全部出现频率低于 95% 的 27,557 个辅助家族作为敏感性分析；"
            "旧稿中用于二维展示的 7,404 个家族（携带数 5–108）不是本距离模型的输入。"
        )
        if old in text:
            methods.write_text(text.replace(old, new), encoding="utf-8")
            print("updated Methods draft family-set paragraph")
        else:
            print("Methods draft paragraph not found for auto-replace; numbers in stats tsv")

    print("wrote", pdf)
    print("wrote", stats_path)


if __name__ == "__main__":
    main()
