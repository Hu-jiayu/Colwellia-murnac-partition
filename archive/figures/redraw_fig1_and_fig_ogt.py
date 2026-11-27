#!/usr/bin/env python3
"""Redraw Fig1 and Fig_OGT from the Colwellia_8 workbook."""

from __future__ import annotations

import csv
import importlib.util
import math
import re
import shutil
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from Bio import Phylo
from matplotlib.lines import Line2D

ROOT = Path("/Users/hujiayu/Desktop/cursor/12_case_Colwellia")
WORKBOOK = ROOT / "Colwellia_8" / "02_Colwellia_g_90_5_drep_3.xlsx"
SOURCE = ROOT / "Colwellia_8" / "核查附件" / "10_原始来源分层分析" / "source_detail.tsv"
TABLE_S2 = ROOT / "Colwellia_8" / "补充表" / "Table_S2_17物种温度代理.tsv"
OUT_DIR = ROOT / "Colwellia_8" / "图件"
SCRIPT25 = ROOT / "scripts" / "25_plot_fig1_tree_ribbon_map.py"

# Depths missing or incomplete in source_detail but confirmed in literature / notes.
PAPER_DEPTH_M = {
    "GCF_001444365": 10476.0,  # MT41
    "GCF_001432325": 10918.0,  # MT2012
    "GCF_001440345": 9161.0,  # TT2012
    "GCF_000378625": 6278.0,  # piezophila
    "GCF_000764185": 1472.0,  # GAB14E
    "GCF_003333305": 2570.0,
    "GCA_965261045": 1510.0,
    "GCA_002163005": 1150.0,  # 1,100–1,200 midpoint for placement; label uses range
    "GCA_002162675": 1150.0,
    "GCA_913062815": 1150.0,
    "GCA_040779365": 1300.0,
    "GCA_029938115": 2005.0,
    "GCF_003061515": 3018.0,
}
RANGE_LABEL = {
    "GCA_002163005": (1100, 1200),
    "GCA_002162675": (1100, 1200),
    "GCA_913062815": (1100, 1200),
}

# Manual leader offsets on the rotated Robinson map (inches in figure space).
DEPTH_OFFSET = {
    (11.369, 142.433): (0.52, 0.22),
    (11.205, 142.258): (0.58, -0.22),
    (-22.940, -174.730): (0.45, 0.18),
    (22.750, -158.000): (0.38, 0.28),
    (40.047, 144.277): (0.42, -0.18),
    (82.830, -159.150): (0.20, -0.28),
    (-14.235, -51.925): (-0.50, 0.10),
    (27.006, -111.409): (-0.48, 0.18),
    (43.979, -6.483): (0.35, 0.22),
    (-34.546, 130.666): (0.40, -0.20),
    (16.850, 150.080): (0.48, 0.05),
    (28.740, -88.370): (-0.45, -0.18),
}


def load_mod(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def norm_id(x: str) -> str:
    return str(x).split(".")[0]


def parse_depth_m(text: str):
    if not text:
        return None
    t = str(text)
    if "mbsf" in t.lower():
        return None
    m = re.search(r"(\d[\d,]*(?:\.\d+)?)\s*[-–]\s*(\d[\d,]*(?:\.\d+)?)", t)
    if m:
        a = float(m.group(1).replace(",", ""))
        b = float(m.group(2).replace(",", ""))
        if max(a, b) >= 1000:
            return (a + b) / 2.0
        return None
    nums = [float(x.replace(",", "")) for x in re.findall(r"\d[\d,]*(?:\.\d+)?", t)]
    if not nums:
        return None
    v = max(nums)
    return v if v >= 1000 else None


def format_depth_label(metres: float, genomes: list[str]) -> str:
    ranges = [RANGE_LABEL[g] for g in genomes if g in RANGE_LABEL]
    if ranges:
        a, b = ranges[0]
        return f"-{a:,.0f}–{b:,.0f} m".replace(",", ",")
    n = int(round(metres))
    return f"-{n:,} m".replace(",", ",")


def build_depth_table() -> pd.DataFrame:
    rows = []
    with SOURCE.open(newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            g = norm_id(r["tree_tip"])
            d = parse_depth_m(r.get("depth", ""))
            if d is None and g in PAPER_DEPTH_M:
                d = PAPER_DEPTH_M[g]
            if d is not None and d >= 1000:
                rows.append({"genome": g, "depth_m": float(d)})
    have = {r["genome"] for r in rows}
    for g, d in PAPER_DEPTH_M.items():
        if g not in have:
            rows.append({"genome": g, "depth_m": float(d)})
    return pd.DataFrame(rows)


def format_ogt_label(value) -> str | None:
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return None
    text = str(value).strip()
    if not text or text.lower() == "nan":
        return None
    text = text.replace("–", "-").replace("—", "-")
    if re.fullmatch(r"-?\d+(?:\.\d+)?", text):
        num = float(text)
        if num.is_integer():
            return str(int(num))
        return f"{num:g}"
    return text.replace("-", "–")


def parse_ogt_midpoint(value) -> float | None:
    """Parse workbook OGT cells such as 8, 8-9, or 10-13 into a midpoint."""
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return None
    if isinstance(value, (int, float)) and not isinstance(value, bool):
        return float(value)
    text = str(value).strip().replace("–", "-").replace("—", "-")
    if not text or text.lower() == "nan":
        return None
    if re.fullmatch(r"-?\d+(?:\.\d+)?", text):
        return float(text)
    m = re.fullmatch(r"(-?\d+(?:\.\d+)?)\s*-\s*(-?\d+(?:\.\d+)?)", text)
    if m:
        return (float(m.group(1)) + float(m.group(2))) / 2.0
    return None


def parse_temp_bound(value) -> float | None:
    """Numeric growth bounds only; reject inequalities such as '<15'."""
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return None
    if isinstance(value, (int, float)) and not isinstance(value, bool):
        return float(value)
    text = str(value).strip().replace("–", "-").replace("—", "-")
    if not text or text.lower() == "nan":
        return None
    if re.fullmatch(r"-?\d+(?:\.\d+)?", text):
        return float(text)
    return None


def short_strain_label(strain: str, species: str) -> str:
    strain = str(strain or "").strip()
    if ";" in strain:
        strain = strain.split(";")[-1].strip()
    if strain:
        return strain
    sp = str(species or "").replace("_", " ").strip()
    parts = sp.split()
    if len(parts) >= 2:
        return f"{parts[0][0]}. {parts[-1]}"
    return sp or "unknown"


def workbook_ogt_labels() -> dict[str, str]:
    """Curated strain-level OGT labels from the master workbook (19 after 2026-10-23)."""
    df = pd.read_excel(WORKBOOK)
    labels = {}
    for _, row in df.iterrows():
        raw = row.get("OGT")
        if raw is None or (isinstance(raw, float) and math.isnan(raw)):
            raw = row.get("最适生长温度_C")
        label = format_ogt_label(raw)
        if label:
            labels[norm_id(row["genome"])] = label
    return labels


def workbook_genome_ogt_table() -> pd.DataFrame:
    """One row per genome with a curated OGT in the workbook."""
    df = pd.read_excel(WORKBOOK)
    rows = []
    for _, row in df.iterrows():
        ogt = parse_ogt_midpoint(row.get("OGT"))
        if ogt is None:
            continue
        tax = str(row.get("gtdb_taxonomy") or "")
        genus_m = re.search(r";g__([^;]+);", tax)
        species_m = re.search(r";s__([^;]+)$", tax)
        genus = genus_m.group(1) if genus_m else ""
        species = species_m.group(1) if species_m else ""
        strain = str(row.get("ncbi_strain_identifiers") or "").strip()
        rows.append(
            {
                "genome": norm_id(row["genome"]),
                "strain": strain,
                "label": short_strain_label(strain, species),
                "gtdb_genus": genus,
                "gtdb_species": species,
                "env_class": str(row.get("env_class") or "").strip().lower(),
                "OGT_C": float(ogt),
                "OGT_raw": row.get("OGT"),
                "Tmin_C": parse_temp_bound(row.get("temp_low")),
                "Tmax_C": parse_temp_bound(row.get("temp_high")),
            }
        )
    out = pd.DataFrame(rows)
    out = out[out["env_class"].isin(["cold", "temperate"])].copy()
    return out.reset_index(drop=True)


def workbook_env_coords() -> tuple[dict, dict, dict]:
    df = pd.read_excel(WORKBOOK)
    df["genome"] = df["genome"].map(norm_id)
    env = dict(zip(df["genome"], df["env_class"]))
    lat = dict(zip(df["genome"], df["latitude"].astype(float)))
    lon = dict(zip(df["genome"], df["longitude"].astype(float)))
    return env, lat, lon


def sea_ice_contrast_map() -> dict[str, str]:
    """Formal sea-ice / non-sea-ice labels from source_detail.tsv (26 / 87)."""
    out: dict[str, str] = {}
    with SOURCE.open(newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            g = norm_id(r["tree_tip"])
            lab = str(r.get("sea_ice_contrast") or "").strip()
            if lab in {"sea_ice", "non_sea_ice"}:
                out[g] = lab
    return out


def draw_tree_with_support(mod, ax, clade, x_of, color_of):
    if clade.is_terminal():
        return
    px = x_of(clade.x)
    ys = [c.layout_y for c in clade.clades]
    # Round caps + slightly thicker strokes reduce stair-stepping when the
    # figure is rasterized or screen-zoomed; PDF paths stay vector.
    ax.plot(
        [px, px],
        [min(ys), max(ys)],
        color=mod.BRANCH,
        lw=0.75,
        solid_capstyle="round",
        solid_joinstyle="round",
        antialiased=True,
        zorder=4,
    )
    for child in clade.clades:
        color = color_of(child) if child.is_terminal() else mod.BRANCH
        ax.plot(
            [px, x_of(child.x)],
            [child.layout_y, child.layout_y],
            color=color,
            lw=0.95 if child.is_terminal() else 0.75,
            solid_capstyle="round",
            solid_joinstyle="round",
            antialiased=True,
            zorder=4,
        )
        draw_tree_with_support(mod, ax, child, x_of, color_of)
    # Support: only nodes with ≥3 tips and UFBoot ≥70; never label 2-tip nodes.
    n_tips = len(clade.get_terminals())
    if n_tips < 3:
        return
    conf = clade.confidence
    if conf is None:
        return
    try:
        val = int(round(float(conf)))
    except (TypeError, ValueError):
        return
    if val < 70:
        return
    # Sit just above the node so digits do not cut through the branch.
    ax.text(
        px + 0.018,
        clade.layout_y + 0.014,
        str(val),
        ha="left",
        va="bottom",
        fontsize=3.6,
        color="#4A4A4A",
        fontweight="normal",
        fontfamily="Arial",
        zorder=6,
        clip_on=False,
    )


def redraw_fig1(tree_path: Path | None = None, dest_name: str = "Fig1.pdf") -> Path:
    mod = load_mod(SCRIPT25, "fig1_mod")
    sm = mod.load_map_module()
    sm.TABLE = WORKBOOK
    env_map, lat_map, lon_map = workbook_env_coords()
    depth_df = build_depth_table()

    orig_read_csv = pd.read_csv

    def read_csv_overlay(path, *args, **kwargs):
        df = orig_read_csv(path, *args, **kwargs)
        path_s = str(path)
        if "annotations.tsv" in path_s:
            df = df.copy()
            df["genome"] = df["genome"].map(norm_id)
            df["env_class"] = df["genome"].map(lambda g: env_map.get(g, df.loc[df["genome"] == g, "env_class"].iloc[0] if (df["genome"] == g).any() else "temperate"))
            df["env_class"] = df["genome"].map(env_map).fillna(df["env_class"])
        if "cold_subtype_per_genome.tsv" in path_s:
            base = df.copy()
            base["genome"] = base["genome"].map(norm_id)
            base = base.drop(columns=["depth_m"], errors="ignore")
            base = base.merge(depth_df, on="genome", how="left")
            return base
        return df

    pd.read_csv = read_csv_overlay
    mod.draw_tree = lambda ax, clade, x_of, color_of: draw_tree_with_support(
        mod, ax, clade, x_of, color_of
    )

    # Patch load_genomes coordinates from workbook decimals if present.
    orig_load = sm.load_genomes

    def load_genomes_wb():
        df = orig_load()
        df["genome"] = df["genome"].map(norm_id)
        df["lat"] = df["genome"].map(lat_map).astype(float)
        df["lon"] = df["genome"].map(lon_map).astype(float)
        return df

    sm.load_genomes = load_genomes_wb
    mod.load_map_module = lambda: sm

    tmp = Path("/tmp/colwellia_fig1_redraw")
    tmp.mkdir(parents=True, exist_ok=True)
    for p in tmp.glob("Fig1*"):
        p.unlink()
    mod.OUT_DIR = tmp

    # Replace the deep-label block by wrapping fig.savefig after main builds... 
    # Instead, run a surgically patched main source.
    src = SCRIPT25.read_text()
    old_block = '''    # Only sites with a reported water depth. Sea ice is stored as 0 m and is
    # not a sounding; 83 genomes have no depth at all.
    deep = genomes[genomes["depth_m"].fillna(-1) >= 1000].copy()
    deep["lat_r"] = deep["lat"].round(4)
    deep["lon_r"] = deep["lon"].round(4)
    for (lat, lon), sub in deep.groupby(["lat_r", "lon_r"], sort=False):
        xs, ys = layout_xy([float(lon)], [float(lat)])
        x = float(np.atleast_1d(xs)[0])
        y = float(np.atleast_1d(ys)[0])
        metres = int(round(float(sub["depth_m"].median())))
        if metres >= 6000:
            label, dx, dy = "6,278 m", 0.55, -0.15
        else:
            label, dx, dy = "~4,000 m", 0.35, 0.28
        ax.annotate(
            label,
            xy=(x, y),
            xytext=(x + dx, y + dy),
            ha="center",
            va="center",
            fontsize=6.6,
            color="#1C2830",
            fontfamily="Arial",
            zorder=9,
            arrowprops={"arrowstyle": "-", "color": "#1C2830", "lw": 0.45},
            bbox={"boxstyle": "round,pad=0.12", "fc": "white", "ec": "none", "alpha": 0.9},
        )
'''
    new_block = '''    # All reported water-column depths >= 1000 m, labelled with a leading minus.
    deep = genomes[genomes["depth_m"].fillna(-1) >= 1000].copy()
    deep["lat_r"] = deep["lat"].round(3)
    deep["lon_r"] = deep["lon"].round(3)
    _RANGE = {
        "GCA_002163005": (1100, 1200),
        "GCA_002162675": (1100, 1200),
        "GCA_913062815": (1100, 1200),
    }
    items = []
    for (lat, lon), sub in deep.groupby(["lat_r", "lon_r"], sort=False):
        xs, ys = layout_xy([float(lon)], [float(lat)])
        x = float(np.atleast_1d(xs)[0])
        y = float(np.atleast_1d(ys)[0])
        metres = float(sub["depth_m"].median())
        genomes_here = [norm_id(g) for g in sub["genome"].tolist()]
        ranges = [_RANGE[g] for g in genomes_here if g in _RANGE]
        if ranges:
            a, b = ranges[0]
            label = f"-{a:,}–{b:,} m"
        else:
            label = f"-{int(round(metres)):,} m"
        items.append((x, y, label))

    def _label_box(cx, cy, label):
        w = 0.048 * len(label) + 0.16
        h = 0.20
        return (cx - w / 2, cy - h / 2, w, h)

    def _overlap(a, b, pad=0.03):
        ax0, ay0, aw, ah = a
        bx0, by0, bw, bh = b
        return not (ax0 + aw + pad <= bx0 or bx0 + bw + pad <= ax0 or ay0 + ah + pad <= by0 or by0 + bh + pad <= ay0)

    map_cx = map_x0 + map_w / 2
    map_cy = map_y0 + map_h / 2
    placed = []
    site_pts = [(x, y) for x, y, _ in items]
    for x, y, label in sorted(items, key=lambda t: (round(t[1], 2), t[0])):
        outward = math.atan2(y - map_cy, x - map_cx)
        chosen = None
        for dist in (0.32, 0.46, 0.60, 0.76, 0.94, 1.12):
            for step in range(0, 18):
                sign = 1 if step % 2 == 0 else -1
                ang = outward + sign * (step // 2) * (math.pi / 9)
                dx = dist * math.cos(ang)
                dy = dist * math.sin(ang)
                box = _label_box(x + dx, y + dy, label)
                if box[0] < map_x0 + 0.02 or box[0] + box[2] > map_x0 + map_w - 0.02:
                    continue
                if box[1] < map_y0 + 0.02 or box[1] + box[3] > map_y0 + map_h - 0.02:
                    continue
                if any(_overlap(box, prev) for prev in placed):
                    continue
                cx, cy = x + dx, y + dy
                if any((cx - px) ** 2 + (cy - py) ** 2 < 0.09 ** 2 for px, py in site_pts):
                    continue
                chosen = (dx, dy, box)
                break
            if chosen is not None:
                break
        if chosen is None:
            dx, dy = 0.55 * math.cos(outward), 0.55 * math.sin(outward)
            chosen = (dx, dy, _label_box(x + dx, y + dy, label))
        placed.append(chosen[2])
        ax.annotate(
            label,
            xy=(x, y),
            xytext=(x + chosen[0], y + chosen[1]),
            ha="center",
            va="center",
            fontsize=5.6,
            color="#1C2830",
            fontfamily="Arial",
            zorder=9,
            arrowprops={"arrowstyle": "-", "color": "#1C2830", "lw": 0.4},
            bbox={"boxstyle": "round,pad=0.08", "fc": "white", "ec": "none", "alpha": 0.94},
        )
'''
    if old_block not in src:
        raise SystemExit("Fig1 depth-label block not found for patching")
    patched = src.replace(old_block, new_block)
    # Cleaner vector export + high-DPI PNG (160 dpi looked stair-stepped when zoomed).
    rc_old = '''    plt.rcParams.update({
        "font.family": "Arial",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "figure.facecolor": "white",
        "savefig.facecolor": "white",
    })'''
    rc_new = '''    plt.rcParams.update({
        "font.family": "Arial",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "path.simplify": False,
        "agg.path.chunksize": 0,
        "lines.antialiased": True,
        "patch.antialiased": True,
        "figure.facecolor": "white",
        "savefig.facecolor": "white",
    })'''
    if rc_old not in patched:
        raise SystemExit("Fig1 rcParams block not found for patching")
    patched = patched.replace(rc_old, rc_new, 1)
    save_old = "    fig.savefig(pdf)\n    fig.savefig(png, dpi=160)"
    save_new = "    fig.savefig(pdf, dpi=600)\n    fig.savefig(png, dpi=450)"
    if save_old not in patched:
        raise SystemExit("Fig1 savefig block not found for patching")
    patched = patched.replace(save_old, save_new, 1)
    # Cold/temperate strip with curated OGT numerals; thin sea-ice column beside it.
    ice_map = sea_ice_contrast_map()
    ice_ids = sorted(g for g, v in ice_map.items() if v == "sea_ice")
    ice_literal = ",\n".join(f"    {g!r}" for g in ice_ids)
    ogt_literal = ",\n".join(
        f"    {k!r}: {v!r}" for k, v in sorted(workbook_ogt_labels().items())
    )
    strip_old = '''    strip_x0, strip_x1 = 2.78, 3.02
    label_x = 3.16'''
    strip_new = '''    strip_x0, strip_x1 = 2.78, 3.14
    ice_x0, ice_x1 = 3.18, 3.30
    label_x = 3.62
    SEA_ICE_MARK = "#1F6F8B"
    sea_ice_ids = {
''' + ice_literal + '''
    }
    ogt_of_id = {
''' + ogt_literal + '''
    }'''
    if strip_old not in patched:
        raise SystemExit("Fig1 strip constants not found for patching")
    patched = patched.replace(strip_old, strip_new, 1)
    rect_old = '''        ax.add_patch(Rectangle(
            (strip_x0, tip.layout_y - spacing * 0.46),
            strip_x1 - strip_x0,
            spacing * 0.92,
            facecolor=ENV_COLOR.get(env_of_id.get(tip.name, ""), "#C8C8C8"),
            edgecolor="none",
            zorder=4,
        ))'''
    rect_new = '''        ax.add_patch(Rectangle(
            (strip_x0, tip.layout_y - spacing * 0.46),
            strip_x1 - strip_x0,
            spacing * 0.92,
            facecolor=ENV_COLOR.get(env_of_id.get(tip.name, ""), "#C8C8C8"),
            edgecolor="none",
            zorder=4,
        ))
        ogt_label = ogt_of_id.get(norm_id(tip.name))
        if ogt_label:
            ax.text(
                (strip_x0 + strip_x1) / 2,
                tip.layout_y,
                ogt_label,
                ha="center",
                va="center",
                fontsize=3.5,
                color="#1A1A1A",
                fontfamily="Arial",
                zorder=5,
                clip_on=False,
            )
        if norm_id(tip.name) in sea_ice_ids:
            ax.add_patch(Rectangle(
                (ice_x0, tip.layout_y - spacing * 0.46),
                ice_x1 - ice_x0,
                spacing * 0.92,
                facecolor=SEA_ICE_MARK,
                edgecolor="none",
                zorder=5,
            ))'''
    if rect_old not in patched:
        raise SystemExit("Fig1 env strip block not found for patching")
    patched = patched.replace(rect_old, rect_new, 1)
    genus_old = '''    for flow in flows:
        cy = float(np.mean([t.layout_y for t in flow["tips"]]))
        g = flow["genus"]
        ax.text(label_x, cy, g, ha="left", va="center",
                fontproperties=label_prop, color=INK, zorder=6)'''
    genus_new = '''    strip_bottom = min(t.layout_y for t in ingroup) - spacing * 0.55
    ax.text(
        (strip_x0 + strip_x1) / 2,
        strip_bottom - 0.16,
        "env-class",
        ha="center",
        va="top",
        fontsize=6.4,
        color=INK,
        fontfamily="Arial",
        zorder=6,
        clip_on=False,
    )
    ax.text(
        (ice_x0 + ice_x1) / 2,
        strip_bottom - 0.16,
        "ice",
        ha="center",
        va="top",
        fontsize=6.4,
        color=INK,
        fontfamily="Arial",
        zorder=6,
        clip_on=False,
    )
    bracket_x = ice_x1 + 0.07
    for flow in flows:
        ys = [t.layout_y for t in flow["tips"]]
        y_lo = min(ys) - spacing * 0.42
        y_hi = max(ys) + spacing * 0.42
        cy = float(np.mean(ys))
        g = flow["genus"]
        ax.plot(
            [bracket_x, bracket_x], [y_lo, y_hi],
            color=GENUS_COLOR[g], lw=0.9, solid_capstyle="butt",
            zorder=6, clip_on=False,
        )
        ax.plot(
            [ice_x1 + 0.015, bracket_x], [y_hi, y_hi],
            color=GENUS_COLOR[g], lw=0.9, solid_capstyle="butt",
            zorder=6, clip_on=False,
        )
        ax.plot(
            [ice_x1 + 0.015, bracket_x], [y_lo, y_lo],
            color=GENUS_COLOR[g], lw=0.9, solid_capstyle="butt",
            zorder=6, clip_on=False,
        )
        ax.plot(
            [bracket_x, label_x - 0.04], [cy, cy],
            color=GENUS_COLOR[g], lw=0.75, solid_capstyle="butt",
            zorder=6, clip_on=False,
        )
        ax.text(label_x, cy, g, ha="left", va="center",
                fontproperties=label_prop, color=INK, zorder=6)'''
    if genus_old not in patched:
        raise SystemExit("Fig1 genus-label block not found for patching")
    patched = patched.replace(genus_old, genus_new, 1)
    legend_old = '''    key_y = 0.20
    ax.text(x_root, key_y, "Isolate environment", ha="left", va="center",
            fontsize=7.0, color=INK, fontfamily="Arial", zorder=6)
    kx = x_root + text_width_in("Isolate environment", FontProperties(family="Arial", size=7)) + 0.12
    for lab in ("cold", "temperate"):
        ax.add_patch(Rectangle((kx, key_y - 0.07), 0.18, 0.14,
                               facecolor=ENV_COLOR[lab], edgecolor="none", zorder=6))
        ax.text(kx + 0.24, key_y, lab, ha="left", va="center",
                fontsize=7.0, color=INK, fontfamily="Arial", zorder=6)
        kx += 0.24 + text_width_in(lab, FontProperties(family="Arial", size=7)) + 0.14'''
    legend_new = '''    key_y = 0.20
    ax.text(x_root, key_y, "Isolate environment", ha="left", va="center",
            fontsize=7.0, color=INK, fontfamily="Arial", zorder=6)
    kx = x_root + text_width_in("Isolate environment", FontProperties(family="Arial", size=7)) + 0.12
    for lab in ("cold", "temperate"):
        ax.add_patch(Rectangle((kx, key_y - 0.07), 0.18, 0.14,
                               facecolor=ENV_COLOR[lab], edgecolor="none", zorder=6))
        ax.text(kx + 0.24, key_y, lab, ha="left", va="center",
                fontsize=7.0, color=INK, fontfamily="Arial", zorder=6)
        kx += 0.24 + text_width_in(lab, FontProperties(family="Arial", size=7)) + 0.14
    kx += 0.10
    ax.add_patch(Rectangle((kx, key_y - 0.07), 0.10, 0.14,
                           facecolor=SEA_ICE_MARK, edgecolor="none", zorder=6))
    ax.text(kx + 0.16, key_y, "sea ice", ha="left", va="center",
            fontsize=7.0, color=INK, fontfamily="Arial", zorder=6)'''
    if legend_old not in patched:
        raise SystemExit("Fig1 legend block not found for patching")
    patched = patched.replace(legend_old, legend_new, 1)
    # Keep OUT_DIR assignment but force after import via mod.OUT_DIR
    tmp_py = tmp / "_fig1_patched.py"
    tmp_py.write_text(patched)
    pmod = load_mod(tmp_py, "fig1_patched")
    # Re-apply overlays on the patched module
    pmod.OUT_DIR = tmp
    psm = pmod.load_map_module()
    psm.TABLE = WORKBOOK

    def load_genomes_wb2():
        df = pd.read_excel(WORKBOOK)
        df["genus"] = df["gtdb_taxonomy"].map(psm.genus_of)
        df["genome"] = df["genome"].map(norm_id)
        df["lat"] = df["genome"].map(lat_map).astype(float)
        df["lon"] = df["genome"].map(lon_map).astype(float)
        df["genus"] = pd.Categorical(df["genus"], categories=psm.GENUS_ORDER, ordered=True)
        return df.sort_values(["genus", "genome"]).reset_index(drop=True)

    psm.load_genomes = load_genomes_wb2
    pmod.load_map_module = lambda: psm
    orig_read_csv2 = pd.read_csv

    def read_csv_overlay2(path, *args, **kwargs):
        df = orig_read_csv2(path, *args, **kwargs)
        path_s = str(path)
        if "annotations.tsv" in path_s:
            df = df.copy()
            df["genome"] = df["genome"].map(norm_id)
            df["env_class"] = df["genome"].map(env_map).fillna(df["env_class"])
        if "cold_subtype_per_genome.tsv" in path_s:
            base = df.copy()
            base["genome"] = base["genome"].map(norm_id)
            if "depth_m" in base.columns:
                base = base.drop(columns=["depth_m"])
            base = base.merge(depth_df, on="genome", how="left")
            return base
        return df

    pd.read_csv = read_csv_overlay2
    pmod.draw_tree = lambda ax, clade, x_of, color_of: draw_tree_with_support(
        pmod, ax, clade, x_of, color_of
    )
    if tree_path is not None:
        pmod.TREE_PATH = Path(tree_path)
    pmod.main()
    pd.read_csv = orig_read_csv2

    src_pdf = tmp / "Fig1_tree_ribbon_map.pdf"
    dest = OUT_DIR / dest_name
    shutil.copy2(src_pdf, dest)
    src_png = tmp / "Fig1_tree_ribbon_map.png"
    if src_png.exists():
        shutil.copy2(src_png, dest.with_suffix(".png"))
    print("wrote", dest)
    print("deep sites", len(depth_df), depth_df.sort_values("depth_m", ascending=False).to_string(index=False))
    return dest


def species_base(sp: str) -> str:
    return re.sub(r"_[A-Z]$", "", sp or "")


def recompute_majority(s2: pd.DataFrame) -> pd.DataFrame:
    wb = pd.read_excel(WORKBOOK)
    wb["genome"] = wb["genome"].map(norm_id)
    wb["gtdb_species"] = wb["gtdb_taxonomy"].str.extract(r";s__([^;]+)$", expand=False).fillna("")
    wb["species_base"] = wb["gtdb_species"].map(species_base)
    # Map workbook species_base to Table S2 keys (genus + epithet)
    wb["genus"] = wb["gtdb_taxonomy"].str.extract(r";g__([^;]+);", expand=False)
    counts = (
        wb.groupby(["genus", "species_base", "env_class"], observed=True)
        .size()
        .unstack(fill_value=0)
    )
    out = s2.copy()
    n_cold, n_temp, maj = [], [], []
    for _, r in out.iterrows():
        epithet = r["species_base"].split()[-1]
        genus = r["gtdb_genus"]
        key = (genus, epithet)
        if key in counts.index:
            c = int(counts.loc[key].get("cold", 0)) if "cold" in counts.columns else 0
            t = int(counts.loc[key].get("temperate", 0)) if "temperate" in counts.columns else 0
        else:
            c, t = int(r["n_cold_label"]), int(r["n_temperate_label"])
        n_cold.append(c)
        n_temp.append(t)
        maj.append("cold" if c >= t and c > 0 else ("temperate" if t > 0 else r["majority_env"]))
        # tie: keep cold if equal and both >0? use >= cold
        if c == t and c > 0:
            maj[-1] = "cold"
        elif t > c:
            maj[-1] = "temperate"
        elif c > t:
            maj[-1] = "cold"
    out["n_cold_label"] = n_cold
    out["n_temperate_label"] = n_temp
    out["majority_env"] = maj
    return out


def draw_range_ibeam(ax, x, y_min, y_max, color="#8B3A3A", half=0.045):
    """Separated I-beam: caps at the reported minimum and maximum."""
    ax.plot([x, x], [y_min, y_max], color=color, lw=0.9, solid_capstyle="butt", zorder=3)
    ax.plot([x - half, x + half], [y_max, y_max], color=color, lw=1.05, solid_capstyle="butt", zorder=3)
    ax.plot([x - half, x + half], [y_min, y_min], color=color, lw=1.05, solid_capstyle="butt", zorder=3)


def assign_range_lanes(rows: list[tuple[float, float, str]]) -> dict[str, int]:
    """Give overlapping growth ranges their own horizontal lane."""
    lanes: list[list[tuple[float, float]]] = []
    assigned: dict[str, int] = {}
    for ymin, ymax, key in sorted(rows, key=lambda item: (item[0], item[1], item[2])):
        placed = False
        for index, lane in enumerate(lanes):
            if all(ymax < lo - 0.4 or ymin > hi + 0.4 for lo, hi in lane):
                lane.append((ymin, ymax))
                assigned[key] = index
                placed = True
                break
        if not placed:
            lanes.append([(ymin, ymax)])
            assigned[key] = len(lanes) - 1
    return assigned


def redraw_fig_ogt() -> Path:
    """Plot every genome with a workbook OGT, split by that genome's source label."""
    d = workbook_genome_ogt_table()
    if d.empty:
        raise SystemExit(f"no genome OGT values found in {WORKBOOK}")

    env_fill = {"cold": "#0072B2", "temperate": "#E69F00"}
    # Same genus palette as Fig1 tree tips / ribbons.
    genus_color = {
        "Colwellia": "#5F9E8C",
        "Colwellia_A": "#B87494",
        "Cognaticolwellia": "#C9965E",
        "Pseudocolwellia": "#8B84B8",
    }
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "font.size": 9,
            "axes.linewidth": 0.8,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )
    fig, ax = plt.subplots(figsize=(5.4, 4.8))
    env_order = ["cold", "temperate"]
    box_data = [d.loc[d["env_class"] == e, "OGT_C"].values for e in env_order]
    bp = ax.boxplot(
        box_data,
        positions=[0, 1],
        widths=0.48,
        patch_artist=True,
        showfliers=False,
        medianprops=dict(color="0.15", linewidth=1.4),
        whiskerprops=dict(color="0.35", linewidth=0.9),
        capprops=dict(color="0.35", linewidth=0.9),
        boxprops=dict(linewidth=0.9, color="0.35"),
    )
    for patch, env in zip(bp["boxes"], env_order):
        patch.set_facecolor(env_fill[env])
        patch.set_alpha(0.22)
    for i in range(len(env_order)):
        whisk = bp["whiskers"][2 * i + 1]
        ydata = whisk.get_ydata()
        if abs(float(ydata[0]) - float(ydata[1])) < 0.05:
            whisk.set_linewidth(0)
            bp["caps"][2 * i + 1].set_linewidth(0)

    rng = np.random.default_rng(42)
    point_xy = {}
    for i, env in enumerate(env_order):
        sub = d[d["env_class"] == env].copy().reset_index(drop=True)
        xs = i + rng.uniform(-0.14, 0.14, size=len(sub))
        for j, r in sub.iterrows():
            x = float(xs[j])
            y = float(r["OGT_C"])
            point_xy[r["genome"]] = (x, y, env, r)
            ax.scatter(
                x,
                y,
                s=68,
                facecolors=env_fill[env],
                edgecolors=genus_color.get(r["gtdb_genus"], "0.2"),
                linewidths=1.45,
                zorder=5,
                alpha=1.0,
            )

    annotate = {
        "GCF_002104515": (0.22, 0.0, "C. polaris MCCC 1C00015"),
        "GCF_002104455": (0.22, 1.6, "C. chukchiensis BCw111"),
        "GCF_000012325": (0.22, 1.4, "C. psychrerythraea 34H"),
        "GCF_000764225": (0.22, -1.2, "C. psychrerythraea ND2E"),
        "GCA_040779365": (0.22, 1.0, "C. multivorans MEBiC 14330"),
    }
    for gid, (dx, dy, label) in annotate.items():
        if gid not in point_xy:
            continue
        x, y, env, r = point_xy[gid]
        ax.annotate(
            label,
            xy=(x, y),
            xytext=(x + dx, y + dy),
            fontsize=6.5,
            fontstyle="italic",
            color="0.2",
            arrowprops=dict(arrowstyle="-", color="0.5", lw=0.55),
            zorder=6,
            ha="left",
            va="center",
        )

    ax.axhspan(0, 15, facecolor="#0072B2", alpha=0.04, zorder=0)
    ax.axhline(15, color="0.55", ls="--", lw=0.7, zorder=1)
    ax.text(0.50, 16.2, "15°C", ha="center", va="bottom", fontsize=7, color="0.45")
    ax.set_xlim(-0.55, 1.55)
    ymin = float(d["OGT_C"].min())
    ymax = float(d["OGT_C"].max())
    ax.set_ylim(ymin - 2.0, ymax + 2.0)
    xticklabels = []
    for env, title in (("cold", "Cold"), ("temperate", "Temperate")):
        y = d.loc[d["env_class"] == env, "OGT_C"]
        xticklabels.append(f"{title}\nisolation label\n$n$={len(y)}, {y.median():.1f}°C")
    ax.set_xticks([0, 1])
    ax.set_xticklabels(xticklabels)
    ax.set_ylabel("OGT (°C)")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    genus_handles = [
        Line2D(
            [0],
            [0],
            marker="o",
            color="w",
            markerfacecolor="0.92",
            markeredgecolor=genus_color[g],
            markeredgewidth=1.5,
            markersize=6.5,
            label=g.replace("_", " "),
        )
        for g in ["Colwellia", "Colwellia_A", "Cognaticolwellia", "Pseudocolwellia"]
    ]
    ax.legend(
        handles=genus_handles,
        frameon=False,
        fontsize=6.5,
        loc="center left",
        ncol=1,
        bbox_to_anchor=(1.02, 0.55),
        borderaxespad=0.0,
        labelspacing=0.55,
        handletextpad=0.40,
    )

    print("OGT by genome env_class:", d.groupby("env_class").size().to_dict())
    print("genomes plotted:", len(d))
    for _, r in d.sort_values(["env_class", "OGT_C"]).iterrows():
        print(
            f"  {r['genome']} {r['label']}: OGT {r['OGT_C']:g} "
            f"(raw {r['OGT_raw']}), {r['env_class']}"
        )

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    dest = OUT_DIR / "Fig_OGT.pdf"
    fig.savefig(dest, bbox_inches="tight")
    fig.savefig(OUT_DIR / "Fig_OGT.png", dpi=200, bbox_inches="tight")
    # Keep Supplementary_Fig1_OGT.pdf in sync for Fig1 panel b.
    fig_last = OUT_DIR / "figure-last"
    if fig_last.is_dir():
        shutil.copy2(dest, fig_last / "Supplementary_Fig1_OGT.pdf")
        shutil.copy2(OUT_DIR / "Fig_OGT.png", fig_last / "Supplementary_Fig1_OGT.png")
        print("wrote", fig_last / "Supplementary_Fig1_OGT.pdf")
    plt.close(fig)
    print("wrote", dest)
    return dest


TREE_B1000 = (
    ROOT / "Colwellia_8" / "trees" / "07_colwelliafaa.tre-b1000.figtree_increase.treefile"
)
FIG1_B1000 = Path("figure-last") / "Fig1-b1000.pdf"


if __name__ == "__main__":
    import sys

    if len(sys.argv) > 1 and sys.argv[1] == "fig1":
        redraw_fig1(tree_path=TREE_B1000, dest_name=str(FIG1_B1000))
    elif len(sys.argv) > 1 and sys.argv[1] == "all":
        redraw_fig1(tree_path=TREE_B1000, dest_name=str(FIG1_B1000))
        redraw_fig_ogt()
    else:
        redraw_fig_ogt()
