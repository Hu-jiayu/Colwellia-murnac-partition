from __future__ import annotations

import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact


GENUS_ORDER = [
    "Cognaticolwellia",
    "Colwellia_A",
    "Colwellia",
    "Pseudocolwellia",
]


def canonical_genus(value):
    text = str(value).strip().strip('"').strip("'")
    normalized = re.sub(r"[\s\-]+", "_", text.lower())
    if "cognaticolwellia" in normalized:
        return "Cognaticolwellia"
    if "pseudocolwellia" in normalized:
        return "Pseudocolwellia"
    if re.search(r"colwellia_+a(?:_|$)", normalized):
        return "Colwellia_A"
    if normalized == "colwellia":
        return "Colwellia"
    return None


def normalize_sample(value):
    text = str(value).strip().strip('"').strip("'").replace("\\", "/")
    text = text.rsplit("/", 1)[-1]
    previous = None
    while text != previous:
        previous = text
        text = re.sub(r"\.(fna|fa|fasta|gbk|gbff|gz|txt)$", "", text, flags=re.I)
    return re.sub(r"[^a-z0-9]+", "_", text.lower()).strip("_")


def normalize_gcf(value):
    text = str(value).strip().strip('"').strip("'")
    match = re.search(r"(?:GCF)?0*(\d+)$", text, flags=re.I)
    return f"GCF{int(match.group(1))}" if match else text


def read_mapping(path):
    path = Path(path)
    lines = [line for line in path.read_text(encoding="utf-8-sig", errors="replace").splitlines() if line.strip()]
    if not lines:
        raise ValueError("mapping_file_genus.txt为空")

    first = lines[0]
    if "\t" in first:
        sep = "\t"
    elif "," in first:
        sep = ","
    else:
        sep = r"\s+"

    first_tokens = [x.strip().lower() for x in re.split(r"\t|,|\s+", first.strip())]
    header_words = {"sample", "samples", "genome", "strain", "file", "filename", "name", "genus", "group"}
    has_header = bool(set(first_tokens) & header_words)

    frame = pd.read_csv(path, sep=sep, engine="python", header=0 if has_header else None, dtype=str)
    frame = frame.dropna(how="all").dropna(axis=1, how="all")
    if frame.shape[1] < 2:
        raise ValueError(f"mapping至少需要两列，当前识别为{frame.shape[1]}列")

    genus_scores = {}
    for column in frame.columns:
        values = frame[column].dropna().astype(str)
        known_ratio = values.map(canonical_genus).notna().mean() if len(values) else 0
        unique_ratio = values.nunique() / max(len(values), 1)
        genus_scores[column] = known_ratio + 0.5 * (1 - unique_ratio)

    genus_column = max(genus_scores, key=genus_scores.get)
    if frame[genus_column].map(canonical_genus).notna().mean() < 0.80:
        raise ValueError("无法可靠识别mapping中的属名列")

    remaining = [c for c in frame.columns if c != genus_column]
    preferred = [c for c in remaining if any(k in str(c).lower() for k in ["sample", "genome", "strain", "file", "name"])]
    sample_column = preferred[0] if preferred else max(remaining, key=lambda c: frame[c].nunique())

    output = frame[[sample_column, genus_column]].copy()
    output.columns = ["sample", "genus"]
    output["sample"] = output["sample"].astype(str).str.strip().str.strip('"').str.strip("'")
    output["genus"] = output["genus"].map(canonical_genus)
    output = output.dropna().drop_duplicates("sample")
    return output, str(sample_column), str(genus_column)


def read_binary(path):
    frame = pd.read_csv(path, sep="\t", dtype=str)
    if frame.shape[1] < 2:
        frame = pd.read_csv(path, sep=",", dtype=str)
    if frame.shape[1] < 2:
        frame = pd.read_csv(path, sep=r"\s+", engine="python", dtype=str)
    if frame.shape[1] < 2:
        raise ValueError("无法识别binary table的分隔符")

    gcf_column = frame.columns[0]
    frame[gcf_column] = frame[gcf_column].map(normalize_gcf)
    frame = frame.set_index(gcf_column)
    frame = frame.apply(pd.to_numeric, errors="coerce").fillna(0)
    frame = (frame > 0).astype(np.int8)
    frame.index.name = "GCF"
    if frame.index.duplicated().any():
        frame = frame.groupby(level=0).max()
    return frame


def align_mapping(matrix, mapping):
    exact = dict(zip(mapping["sample"], mapping["genus"]))
    normalized_groups = {}
    for sample, genus in zip(mapping["sample"], mapping["genus"]):
        normalized_groups.setdefault(normalize_sample(sample), set()).add(genus)

    assignments = {}
    unmatched = []
    ambiguous = []
    for sample in matrix.columns:
        if sample in exact:
            assignments[sample] = exact[sample]
            continue
        key = normalize_sample(sample)
        groups = normalized_groups.get(key, set())
        if len(groups) == 1:
            assignments[sample] = next(iter(groups))
        elif len(groups) > 1:
            ambiguous.append(sample)
        else:
            unmatched.append(sample)

    if unmatched or ambiguous:
        message = []
        if unmatched:
            message.append("未匹配样本: " + ", ".join(unmatched[:15]))
        if ambiguous:
            message.append("匹配不唯一: " + ", ".join(ambiguous[:15]))
        raise ValueError("；".join(message))

    series = pd.Series(assignments, name="genus").reindex(matrix.columns)
    return series


def bh_adjust(values):
    p = np.asarray(values, dtype=float)
    order = np.argsort(p)
    ranked = p[order]
    m = len(p)
    adjusted = ranked * m / np.arange(1, m + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    adjusted = np.clip(adjusted, 0, 1)
    output = np.empty(m, dtype=float)
    output[order] = adjusted
    return output


def classify_pattern(rates, total_positive):
    ordered = sorted(rates.items(), key=lambda item: item[1], reverse=True)
    values = [item[1] for item in ordered]
    top, second = values[0], values[1]
    third = values[2] if len(values) > 2 else 0
    high_30 = sum(value >= 0.30 for value in values)
    present_20 = sum(value >= 0.20 for value in values)

    if total_positive < 3:
        return "低频/证据不足"
    if top >= 0.50 and second <= 0.10 and top - second >= 0.40:
        return "单属特异"
    if high_30 == 2 and third <= 0.10:
        return "两属共有"
    if present_20 >= 3 and max(values) - min(values) <= 0.25:
        return "广泛分布"
    if present_20 >= 3:
        return "多属差异分布"
    if top - min(values) >= 0.30:
        return "单属富集"
    return "无明显分群"


def load_annotation(path):
    if not path:
        return {}
    frame = pd.read_csv(path, sep=",", header=None, dtype=str)
    if frame.shape[1] < 2:
        return {}
    return {
        normalize_gcf(gcf): annotation.strip().strip('"')
        for gcf, annotation in zip(frame.iloc[:, 0], frame.iloc[:, 1])
        if str(gcf).strip() and str(annotation).strip()
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--binary", required=True)
    parser.add_argument("--mapping", required=True)
    parser.add_argument("--annotation")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    output_dir = Path(args.output)
    output_dir.mkdir(parents=True, exist_ok=True)

    mapping, sample_column, genus_column = read_mapping(args.mapping)
    matrix = read_binary(args.binary)
    groups = align_mapping(matrix, mapping)
    annotation = load_annotation(args.annotation)

    group_counts = groups.value_counts().reindex(GENUS_ORDER, fill_value=0)
    unexpected = sorted(set(groups.dropna()) - set(GENUS_ORDER))
    if unexpected:
        raise ValueError("存在未预期的属分组: " + ", ".join(unexpected))

    summary_rows = []
    enrichment_rows = []

    for gcf, row in matrix.iterrows():
        rates = {}
        positives = {}
        record = {
            "GCF": gcf,
            "BGC_class": annotation.get(gcf, ""),
            "total_positive": int(row.sum()),
        }

        for genus in GENUS_ORDER:
            samples = groups.index[groups == genus]
            positive = int(row.loc[samples].sum())
            total = int(len(samples))
            rate = positive / total if total else np.nan
            positives[genus] = positive
            rates[genus] = rate
            record[f"{genus}_positive"] = positive
            record[f"{genus}_total"] = total
            record[f"{genus}_rate"] = rate

            other_samples = groups.index[groups != genus]
            a = positive
            b = total - positive
            c = int(row.loc[other_samples].sum())
            d = int(len(other_samples) - c)
            _, p_value = fisher_exact([[a, b], [c, d]], alternative="greater")
            corrected_or = ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5))
            target_rate_corrected = (a + 0.5) / (a + b + 1)
            rest_rate_corrected = (c + 0.5) / (c + d + 1)
            fold_enrichment = target_rate_corrected / rest_rate_corrected

            enrichment_rows.append({
                "GCF": gcf,
                "BGC_class": annotation.get(gcf, ""),
                "tested_genus": genus,
                "target_positive": a,
                "target_negative": b,
                "rest_positive": c,
                "rest_negative": d,
                "target_rate": rate,
                "rest_rate": c / len(other_samples) if len(other_samples) else np.nan,
                "odds_ratio_corrected": corrected_or,
                "fold_enrichment_corrected": fold_enrichment,
                "fisher_p": p_value,
            })

        valid_rates = {g: r for g, r in rates.items() if not pd.isna(r)}
        ordered = sorted(valid_rates, key=valid_rates.get, reverse=True)
        top_genus = ordered[0]
        top_rate = valid_rates[top_genus]
        second_rate = valid_rates[ordered[1]]

        record["enriched_genus"] = top_genus
        record["max_rate"] = top_rate
        record["minimum_rate"] = min(valid_rates.values())
        record["max_rate_difference"] = top_rate - min(valid_rates.values())
        record["top_vs_second_difference"] = top_rate - second_rate
        record["distribution_pattern"] = classify_pattern(valid_rates, record["total_positive"])
        record["rate_profile"] = "; ".join(f"{g}={valid_rates[g]:.1%}" for g in GENUS_ORDER)
        summary_rows.append(record)

    summary = pd.DataFrame(summary_rows)
    enrichment = pd.DataFrame(enrichment_rows)
    enrichment["FDR"] = bh_adjust(enrichment["fisher_p"].values)

    selected = enrichment.rename(columns={
        "tested_genus": "enriched_genus",
        "odds_ratio_corrected": "enriched_odds_ratio",
        "fold_enrichment_corrected": "enriched_fold_enrichment",
        "fisher_p": "enriched_fisher_p",
        "FDR": "enriched_FDR",
    })[[
        "GCF", "enriched_genus", "enriched_odds_ratio",
        "enriched_fold_enrichment", "enriched_fisher_p", "enriched_FDR"
    ]]
    summary = summary.merge(selected, on=["GCF", "enriched_genus"], how="left")

    summary = summary.sort_values(
        ["enriched_FDR", "max_rate_difference", "enriched_odds_ratio", "total_positive"],
        ascending=[True, False, False, False],
    )

    candidates = summary[
        (summary["total_positive"] >= 3)
        & (summary["enriched_FDR"] < 0.05)
        & (summary["max_rate_difference"] >= 0.30)
        & (summary["max_rate"] >= 0.30)
        & (summary["enriched_odds_ratio"] >= 5)
    ].copy()

    summary.to_csv(output_dir / "GCF_genus_statistics.tsv", sep="\t", index=False)
    enrichment.to_csv(output_dir / "GCF_genus_enrichment_long.tsv", sep="\t", index=False)
    candidates.to_csv(output_dir / "GCF_top_candidates.tsv", sep="\t", index=False)

    qc = pd.DataFrame({"sample": matrix.columns, "genus": groups.values})
    qc.to_csv(output_dir / "sample_mapping_qc.tsv", sep="\t", index=False)

    try:
        with pd.ExcelWriter(output_dir / "GCF_genus_analysis.xlsx", engine="openpyxl") as writer:
            summary.to_excel(writer, sheet_name="GCF_summary", index=False)
            enrichment.to_excel(writer, sheet_name="Genus_tests", index=False)
            candidates.to_excel(writer, sheet_name="Top_candidates", index=False)
            qc.to_excel(writer, sheet_name="Mapping_QC", index=False)
    except Exception as exc:
        print(f"Excel输出跳过: {exc}")

    try:
        import matplotlib.pyplot as plt

        plot_data = candidates.head(40).copy()
        if plot_data.empty:
            plot_data = summary[summary["total_positive"] >= 3].head(40).copy()
        rate_columns = [f"{g}_rate" for g in GENUS_ORDER]
        values = plot_data[rate_columns].to_numpy(dtype=float) * 100
        height = max(6, 0.30 * len(plot_data) + 2)
        fig, ax = plt.subplots(figsize=(9, height))
        image = ax.imshow(values, aspect="auto", cmap="YlOrRd", vmin=0, vmax=100)
        ax.set_xticks(range(len(GENUS_ORDER)), GENUS_ORDER, rotation=25, ha="right")
        ax.set_yticks(range(len(plot_data)), plot_data["GCF"])
        ax.set_xlabel("Genus")
        ax.set_ylabel("GCF")
        ax.set_title("Top GCF prevalence by genus (%)")
        colorbar = fig.colorbar(image, ax=ax, fraction=0.03, pad=0.02)
        colorbar.set_label("Positive genomes (%)")
        if len(plot_data) <= 30:
            for i in range(values.shape[0]):
                for j in range(values.shape[1]):
                    color = "white" if values[i, j] >= 55 else "black"
                    ax.text(j, i, f"{values[i, j]:.0f}", ha="center", va="center", fontsize=7, color=color)
        fig.tight_layout()
        fig.savefig(output_dir / "GCF_top_genus_heatmap.png", dpi=220, bbox_inches="tight")
        plt.close(fig)
    except Exception as exc:
        print(f"热图输出跳过: {exc}")

    print("=== INPUT QC ===")
    print(f"mapping sample column: {sample_column}")
    print(f"mapping genus column: {genus_column}")
    print(f"binary matrix: {matrix.shape[0]} GCF x {matrix.shape[1]} genomes")
    print("group counts: " + ", ".join(f"{g}={int(group_counts[g])}" for g in GENUS_ORDER))
    print(f"candidate GCF count: {len(candidates)}")

    target = summary[summary["GCF"] == "GCF2651"]
    print("=== GCF2651 ===")
    if target.empty:
        print("GCF2651 not found")
    else:
        columns = [
            "GCF", "BGC_class", "total_positive", "rate_profile", "enriched_genus",
            "max_rate_difference", "enriched_odds_ratio", "enriched_fisher_p",
            "enriched_FDR", "distribution_pattern",
        ]
        print(target[columns].to_string(index=False))

    print("=== TOP 15 ===")
    columns = [
        "GCF", "BGC_class", "total_positive", "rate_profile", "enriched_genus",
        "max_rate_difference", "enriched_odds_ratio", "enriched_FDR", "distribution_pattern",
    ]
    print(summary[columns].head(15).to_string(index=False))


if __name__ == "__main__":
    main()
