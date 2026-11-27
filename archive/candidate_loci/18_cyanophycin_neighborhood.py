#!/usr/bin/env python3
"""Cyanophycin (cphA + cphB) locus on real GFF coordinates.

Maps bacLIFE proteins onto pyrodigal GFF via DIAMOND, then draws operon
tracks and reports whether the pair is a physical module.
"""
from __future__ import annotations

import csv
import subprocess
from collections import defaultdict
from pathlib import Path

from Bio.Seq import Seq
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.gridspec import GridSpec
import numpy as np

ROOT = Path("/Users/hujiayu/Desktop/cursor/12_case_Colwellia")
BIN = Path("/Applications/TBtools-II.app/Contents/java/app/bin")
TB = ROOT / "result" / "08_TBtools"
OUT_FIG = ROOT / "figures" / "baclife_pub"
OUT_TAB = TB / "tables"
WORK = TB / "cyanophycin_locus"
WORK.mkdir(parents=True, exist_ok=True)
OUT_FIG.mkdir(parents=True, exist_ok=True)
OUT_TAB.mkdir(parents=True, exist_ok=True)

GENUS_COLOR = {
    "Cognaticolwellia": "#6B9BB8",
    "Colwellia": "#C97B7E",
    "Colwellia_A": "#7BAE8E",
    "Pseudocolwellia": "#9B8AB8",
}
INK = "#3A3A3A"
MUTED = "#7A7A7A"
PANEL = "#FCFBF8"
CPHA = "#C48A6A"
CPHB = "#6B8F71"
OTHER = "#D4CFC5"
HYP = "#E8E4DA"

FLANK_GENES = 6
WIN_BP = 12000


def setup_style():
    mpl.rcParams.update(
        {
            "figure.facecolor": "white",
            "axes.facecolor": PANEL,
            "savefig.facecolor": "white",
            "font.family": "sans-serif",
            "font.sans-serif": ["Helvetica Neue", "Arial", "DejaVu Sans"],
            "font.size": 9,
            "axes.titlesize": 10,
            "axes.titleweight": "medium",
            "axes.labelsize": 9,
            "axes.labelcolor": INK,
            "axes.edgecolor": INK,
            "axes.linewidth": 0.7,
            "xtick.color": INK,
            "ytick.color": INK,
            "legend.frameon": False,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )


def panel_label(ax, letter, x=-0.08, y=1.08):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=12, fontweight="bold",
            va="top", ha="right", color=INK)


def sample_from_fna(fna: str) -> str:
    name = Path(fna).name
    return name[: -len("_O.fna")] if name.endswith("_O.fna") else name.replace(".fna", "")


def load_meta():
    xmap = {}
    for row in csv.DictReader((ROOT / "06_table/baclife_x_to_genome.tsv").open(), delimiter="\t"):
        acc = row["genome"].split(".")[0]
        xmap[row["baclife_id"]] = {
            "accession": acc,
            "sample": sample_from_fna(row["fna"]),
            "species": row["gtdb_species_rename"],
        }
    traits = {}
    for row in csv.DictReader((ROOT / "result/03_属间比较统计表/followup_traits_per_genome.tsv").open(), delimiter="\t"):
        traits[row["sample"]] = row
    return xmap, traits


def parse_ids(path: Path) -> dict[str, list[int]]:
    out: dict[str, list[int]] = defaultdict(list)
    for line in path.read_text().splitlines():
        if "|" not in line:
            continue
        genome, no = line.strip().rsplit("|", 1)
        out[genome].append(int(no))
    return out


def load_prokka() -> dict[str, str]:
    ann = {}
    path = ROOT / "data/Shiny_app-clowellia/result/prokka_annotation.txt"
    with path.open() as fh:
        next(fh)
        for line in fh:
            parts = line.strip().split('" "')
            if len(parts) < 2:
                continue
            gid = parts[0].lstrip('"')
            desc = parts[1].rstrip('"')
            ann[gid] = desc
    return ann


def extract_proteins(wanted: set[str]) -> dict[str, str]:
    seqs = {}
    fa = ROOT / "data/Shiny_app-clowellia/input/combined_proteins.fasta"
    name = None
    chunks: list[str] = []
    with fa.open() as fh:
        for line in fh:
            if line.startswith(">"):
                if name in wanted:
                    seqs[name] = "".join(chunks)
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
        if name in wanted:
            seqs[name] = "".join(chunks)
    return seqs


def write_faa(path: Path, records: list[tuple[str, str]]) -> None:
    with path.open("w") as fh:
        for hid, seq in records:
            fh.write(f">{hid}\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i : i + 60] + "\n")


def load_gff(acc: str) -> list[dict]:
    rows = []
    path = ROOT / "data/07_gff" / f"{acc}.gff"
    if not path.exists():
        return rows
    for line in path.read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        cols = line.split("\t")
        if len(cols) < 9 or cols[2] != "CDS":
            continue
        attrs = dict(x.split("=", 1) for x in cols[8].strip().split(";") if "=" in x)
        gid = attrs.get("ID")
        if not gid:
            continue
        start, end = int(cols[3]), int(cols[4])
        strand = cols[6]
        rows.append({"chrom": cols[0], "id": gid, "start": start, "end": end, "strand": strand})
    return rows


def load_ffn_pep(acc: str) -> list[tuple[str, str]]:
    ffn = ROOT / "data/07_ffn" / f"{acc}.ffn"
    recs = []
    if not ffn.exists():
        return recs
    name = None
    chunks: list[str] = []
    with ffn.open() as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    nt = "".join(chunks)
                    aa = str(Seq(nt).translate(table=11, to_stop=False)).replace("*", "X")
                    recs.append((name, aa))
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
        if name:
            nt = "".join(chunks)
            aa = str(Seq(nt).translate(table=11, to_stop=False)).replace("*", "X")
            recs.append((name, aa))
    return recs


def diamond_map(query_faa: Path, subject_faa: Path, out: Path) -> list[dict]:
    db = subject_faa.with_suffix("")
    subprocess.run(
        [str(BIN / "diamond"), "makedb", "--in", str(subject_faa), "-d", str(db), "--quiet"],
        check=True,
    )
    subprocess.run(
        [
            str(BIN / "diamond"), "blastp",
            "-q", str(query_faa), "-d", str(db), "-o", str(out),
            "--outfmt", "6", "qseqid", "sseqid", "pident", "qcovhsp", "evalue", "bitscore",
            "--max-target-seqs", "1", "--evalue", "1e-5", "--threads", "2", "--quiet",
        ],
        check=True,
    )
    hits = []
    if not out.exists() or out.stat().st_size == 0:
        return hits
    for line in out.read_text().splitlines():
        q, s, pident, qcov, ev, bits = line.split("\t")
        hits.append({"q": q, "s": s, "pident": float(pident), "qcov": float(qcov), "evalue": float(ev)})
    return hits


def classify_label(desc: str) -> str:
    d = desc.lower()
    if "cyanophycin synthetase" in d:
        return "cphA"
    if "cyanophycinase" in d:
        return "cphB"
    if "hypothetical" in d:
        return "hyp"
    return "other"


def short_label(desc: str) -> str:
    d = desc
    if d.lower().startswith("hypothetical"):
        return "hyp."
    d = d.replace("Cyanophycin synthetase", "cphA").replace("Cyanophycinase", "cphB")
    return d[:18]


def main():
    setup_style()
    xmap, traits = load_meta()
    cphA = parse_ids(TB / "input/cluster_gene_ids/cphA.ids.txt")
    cphB = parse_ids(TB / "input/cluster_gene_ids/cphB.ids.txt")
    prokka = load_prokka()

    genomes = sorted(set(cphA) | set(cphB))
    wanted = set()
    loci = []
    for bac in genomes:
        meta = xmap.get(bac)
        if not meta:
            continue
        sample = meta["sample"]
        tr = traits.get(sample, {})
        a_nos = sorted(cphA.get(bac, []))
        b_nos = sorted(cphB.get(bac, []))
        locus = {
            "baclife_id": bac,
            "sample": sample,
            "accession": meta["accession"],
            "genus": tr.get("genus") or sample.split("_")[0],
            "env": tr.get("env", "unknown"),
            "a_nos": a_nos,
            "b_nos": b_nos,
            "n_cphA": len(a_nos),
            "n_cphB": len(b_nos),
        }
        if a_nos and b_nos:
            # closest pair
            best = min((abs(a - b), a, b) for a in a_nos for b in b_nos)
            locus["gene_gap"] = best[0]
            locus["a_no"] = best[1]
            locus["b_no"] = best[2]
        elif a_nos:
            locus["gene_gap"] = None
            locus["a_no"] = a_nos[0]
            locus["b_no"] = None
        else:
            locus["gene_gap"] = None
            locus["a_no"] = None
            locus["b_no"] = b_nos[0]
        for no in a_nos + b_nos:
            wanted.add(f"{bac}|{no:06d}")
            for off in range(-FLANK_GENES, FLANK_GENES + 1):
                wanted.add(f"{bac}|{no + off:06d}")
        loci.append(locus)

    seqs = extract_proteins(wanted)

    # Map each genome's cph proteins onto pyrodigal GFF
    for loc in loci:
        bac = loc["baclife_id"]
        acc = loc["accession"]
        qrecs = []
        if loc["a_no"] is not None:
            qid = f"{bac}|{loc['a_no']:06d}"
            if qid in seqs:
                qrecs.append((f"cphA|{qid}", seqs[qid]))
        if loc["b_no"] is not None:
            qid = f"{bac}|{loc['b_no']:06d}"
            if qid in seqs:
                qrecs.append((f"cphB|{qid}", seqs[qid]))
        loc["mapped"] = False
        if not qrecs:
            continue
        pep = load_ffn_pep(acc)
        gff = load_gff(acc)
        if not pep or not gff:
            continue
        gdir = WORK / acc
        gdir.mkdir(exist_ok=True)
        qfa = gdir / "query.faa"
        sfa = gdir / "subject.faa"
        write_faa(qfa, qrecs)
        write_faa(sfa, pep)
        hits = diamond_map(qfa, sfa, gdir / "map.tsv")
        gff_by_id = {r["id"]: r for r in gff}
        loc["hits"] = {}
        for h in hits:
            kind = h["q"].split("|", 1)[0]
            rec = gff_by_id.get(h["s"])
            if rec and h["pident"] >= 70 and h["qcov"] >= 70:
                loc["hits"][kind] = {**rec, **h}
        if "cphA" in loc["hits"] and "cphB" in loc["hits"]:
            ha, hb = loc["hits"]["cphA"], loc["hits"]["cphB"]
            loc["mapped"] = True
            loc["same_contig"] = ha["chrom"] == hb["chrom"]
            loc["a_strand"] = ha["strand"]
            loc["b_strand"] = hb["strand"]
            if loc["same_contig"]:
                a0, a1 = ha["start"], ha["end"]
                b0, b1 = hb["start"], hb["end"]
                if a1 < b0:
                    loc["bp_gap"] = b0 - a1
                    loc["order"] = "cphA-cphB"
                elif b1 < a0:
                    loc["bp_gap"] = a0 - b1
                    loc["order"] = "cphB-cphA"
                else:
                    loc["bp_gap"] = 0
                    loc["order"] = "overlap"
            else:
                loc["bp_gap"] = None
                loc["order"] = "split_contigs"
        elif "cphA" in loc["hits"] or "cphB" in loc["hits"]:
            loc["mapped"] = True
            loc["same_contig"] = False
            loc["bp_gap"] = None
            loc["order"] = "single"

        # neighborhood CDS on the contig of cphA (or cphB)
        anchor = loc["hits"].get("cphA") or loc["hits"].get("cphB")
        loc["track"] = []
        if not anchor:
            continue
        chrom = anchor["chrom"]
        core_start = min(r["start"] for r in loc["hits"].values())
        core_end = max(r["end"] for r in loc["hits"].values())
        win_s, win_e = core_start - WIN_BP, core_end + WIN_BP
        neigh_pep = [(r["id"], seq) for r, (_, seq) in [] ]
        # annotate window genes via diamond of window peps vs bacLIFE flank proteins
        window = [r for r in gff if r["chrom"] == chrom and r["end"] >= win_s and r["start"] <= win_e]
        pep_d = dict(pep)
        wfa = gdir / "window.faa"
        write_faa(wfa, [(r["id"], pep_d[r["id"]]) for r in window if r["id"] in pep_d])
        flank = []
        for off in range(-FLANK_GENES, FLANK_GENES + 1):
            for no in ([loc["a_no"]] if loc["a_no"] else []) + ([loc["b_no"]] if loc["b_no"] else []):
                gid = f"{bac}|{no + off:06d}"
                if gid in seqs:
                    desc = prokka.get(gid, "hypothetical protein")
                    flank.append((gid, seqs[gid], desc))
        # unique by gid
        seen = {}
        for gid, seq, desc in flank:
            seen[gid] = (seq, desc)
        bfa = gdir / "bac_flank.faa"
        write_faa(bfa, [(gid, seq) for gid, (seq, _) in seen.items()])
        desc_of = {gid: desc for gid, (seq, desc) in seen.items()}
        whits = diamond_map(wfa, bfa, gdir / "window_ann.tsv") if seen and window else []
        ann_by_sid = {}
        for h in whits:
            if h["pident"] >= 50:
                # subject is bacLIFE gid
                if h["q"] not in ann_by_sid or h["pident"] > ann_by_sid[h["q"]]["pident"]:
                    ann_by_sid[h["q"]] = h
        for r in window:
            desc = "hypothetical protein"
            if r["id"] in loc["hits"].get("cphA", {}) or (
                "cphA" in loc["hits"] and r["id"] == loc["hits"]["cphA"]["id"]
            ):
                desc = "Cyanophycin synthetase"
            elif "cphB" in loc["hits"] and r["id"] == loc["hits"]["cphB"]["id"]:
                desc = "Cyanophycinase"
            elif r["id"] in ann_by_sid:
                desc = desc_of.get(ann_by_sid[r["id"]]["s"], desc)
            loc["track"].append({**r, "desc": desc, "kind": classify_label(desc)})

    # summary table
    rows = [["sample", "genus", "env", "n_cphA", "n_cphB", "gene_gap", "mapped",
             "same_contig", "bp_gap", "order", "a_strand", "b_strand", "adjacent_cds", "adjacent_kb"]]
    stats = []
    for loc in loci:
        gene_gap = loc.get("gene_gap")
        adjacent_cds = gene_gap is not None and gene_gap <= 1
        bp = loc.get("bp_gap")
        adjacent_kb = bp is not None and bp <= 1500
        rec = {
            **{k: loc.get(k) for k in ("sample", "genus", "env", "n_cphA", "n_cphB", "gene_gap",
                                       "mapped", "same_contig", "bp_gap", "order", "a_strand", "b_strand")},
            "adjacent_cds": adjacent_cds,
            "adjacent_kb": adjacent_kb,
            "track": loc.get("track", []),
            "hits": loc.get("hits", {}),
        }
        stats.append(rec)
        rows.append([
            loc["sample"], loc["genus"], loc["env"], str(loc["n_cphA"]), str(loc["n_cphB"]),
            "" if gene_gap is None else str(gene_gap),
            str(loc.get("mapped", False)),
            str(loc.get("same_contig", "")),
            "" if bp is None else str(bp),
            str(loc.get("order", "")),
            str(loc.get("a_strand", "")),
            str(loc.get("b_strand", "")),
            str(adjacent_cds),
            str(adjacent_kb),
        ])
    (OUT_TAB / "cyanophycin_locus_stats.tsv").write_text("\n".join("\t".join(map(str, r)) for r in rows) + "\n")

    paired = [s for s in stats if s["n_cphA"] and s["n_cphB"]]
    n_pair = len(paired)
    n_adj_cds = sum(1 for s in paired if s["adjacent_cds"])
    n_mapped = sum(1 for s in paired if s["mapped"] and s.get("same_contig"))
    n_adj_kb = sum(1 for s in paired if s["adjacent_kb"])
    gaps = [s["bp_gap"] for s in paired if s.get("bp_gap") is not None]
    print(f"paired {n_pair}  adjacent_cds {n_adj_cds}  mapped_same_contig {n_mapped}  adjacent_<=1.5kb {n_adj_kb}")
    if gaps:
        print(f"bp_gap median {np.median(gaps):.0f}  max {max(gaps)}  min {min(gaps)}")
    for s in paired:
        print(f"  {s['genus'][:6]:6} {s['env'][:4]:4} gap_cds={s['gene_gap']} bp={s['bp_gap']} order={s['order']} {s['sample'][-22:]}")

    plot_figure(stats, paired)
    print("done")


def pick_tracks(paired: list[dict]) -> list[dict]:
    """Diverse representatives with mapped tracks."""
    want = []
    keys = [
        ("Colwellia", "cold"),
        ("Colwellia", "temperate"),
        ("Cognaticolwellia", "cold"),
        ("Cognaticolwellia", "temperate"),
        ("Colwellia_A", "cold"),
        ("Colwellia_A", "temperate"),
    ]
    used = set()
    for genus, env in keys:
        cands = [s for s in paired if s["genus"] == genus and s["env"] == env and s["track"]]
        # prefer 34H / PAMC / named strains
        cands.sort(key=lambda s: (0 if "BAA68134H" in s["sample"] or "PAMC20917" in s["sample"] or "NB0971" in s["sample"] else 1,
                                  0 if s["adjacent_kb"] else 1, s["sample"]))
        for c in cands[:2]:
            if c["sample"] not in used:
                want.append(c)
                used.add(c["sample"])
    if len(want) < 8:
        for s in paired:
            if s["sample"] not in used and s["track"]:
                want.append(s)
                used.add(s["sample"])
            if len(want) >= 10:
                break
    return want[:10]


def plot_figure(stats, paired):
    fig = plt.figure(figsize=(11.2, 8.8))
    gs = GridSpec(2, 2, height_ratios=[0.9, 1.35], width_ratios=[1.05, 1],
                  hspace=0.38, wspace=0.32, left=0.08, right=0.98, top=0.92, bottom=0.07)

    # A adjacency by genus
    ax = fig.add_subplot(gs[0, 0])
    genera = ["Colwellia", "Cognaticolwellia", "Colwellia_A"]
    xs = np.arange(len(genera))
    n_tot, n_adj, n_split = [], [], []
    for g in genera:
        sub = [s for s in paired if s["genus"] == g]
        n_tot.append(len(sub))
        n_adj.append(sum(1 for s in sub if s["adjacent_cds"]))
        n_split.append(sum(1 for s in sub if s["gene_gap"] is not None and s["gene_gap"] > 1))
    ax.bar(xs - 0.18, n_tot, 0.36, color="#E4DFD4", label="Paired (cphA+cphB)")
    ax.bar(xs + 0.18, n_adj, 0.36, color=CPHB, label="Adjacent CDS (gap ≤ 1)")
    for i, (t, a) in enumerate(zip(n_tot, n_adj)):
        if t:
            ax.text(i + 0.18, a + 0.15, f"{a}/{t}", ha="center", fontsize=7.5, color=INK)
    ax.set_xticks(xs)
    ax.set_xticklabels(["Colwellia", "Cognati.", "Colwellia_A"])
    ax.set_ylabel("Genomes")
    ax.set_title("cphA–cphB are neighbouring CDS when both present")
    ax.legend(loc="upper right", fontsize=7)
    panel_label(ax, "A")

    # B distance
    ax = fig.add_subplot(gs[0, 1])
    gaps = [s["bp_gap"] for s in paired if s.get("bp_gap") is not None]
    colors = [GENUS_COLOR.get(s["genus"], MUTED) for s in paired if s.get("bp_gap") is not None]
    genera_g = [s["genus"] for s in paired if s.get("bp_gap") is not None]
    yj = np.random.default_rng(1).uniform(-0.12, 0.12, len(gaps))
    ymap = {"Colwellia": 2, "Cognaticolwellia": 1, "Colwellia_A": 0}
    ys = [ymap.get(g, 1) + d for g, d in zip(genera_g, yj)]
    ax.scatter(gaps, ys, c=colors, s=28, alpha=0.85, linewidths=0, zorder=3)
    ax.axvline(1500, color="#C9C4BA", ls="--", lw=0.7)
    ax.set_yticks([0, 1, 2])
    ax.set_yticklabels(["Colwellia_A", "Cognati.", "Colwellia"])
    ax.set_xlabel("Intergenic distance (bp)")
    ax.set_title("Real coordinates: most pairs < 1.5 kb apart")
    if gaps:
        ax.set_xlim(min(-50, min(gaps) - 50), max(gaps) * 1.15 + 200)
    panel_label(ax, "B")

    # C operon tracks
    ax = fig.add_subplot(gs[1, :])
    tracks = pick_tracks(paired)
    if not tracks:
        ax.text(0.5, 0.5, "No mapped tracks", ha="center")
    else:
        for i, loc in enumerate(tracks):
            y = len(tracks) - i - 1
            cds = loc["track"]
            if not cds:
                continue
            x0 = min(g["start"] for g in cds)
            for g in cds:
                s = (g["start"] - x0) / 1000
                e = (g["end"] - x0) / 1000
                kind = g["kind"]
                col = CPHA if kind == "cphA" else CPHB if kind == "cphB" else HYP if kind == "hyp" else OTHER
                h = 0.38
                arrow_dx = (e - s) if g["strand"] == "+" else (s - e)
                ax.annotate(
                    "",
                    xy=(s + (e - s) if g["strand"] == "+" else s, y),
                    xytext=(s if g["strand"] == "+" else e, y),
                    arrowprops=dict(arrowstyle="-|>", color=col, lw=0,
                                    mutation_scale=9,
                                    facecolor=col, edgecolor=col),
                )
                ax.add_patch(mpatches.FancyBboxPatch(
                    (min(s, e), y - h / 2), abs(e - s), h,
                    boxstyle="round,pad=0.01,rounding_size=0.04",
                    facecolor=col, edgecolor="#B0A89C", linewidth=0.3,
                ))
                if kind in {"cphA", "cphB"}:
                    ax.text((s + e) / 2, y + 0.42, kind, ha="center", va="bottom", fontsize=6.5,
                            color=INK, fontstyle="italic")
            label = loc["sample"].replace("Colwellia_", "C.").replace("Cognaticolwellia_", "Cg.").replace("Pseudocolwellia_", "P.")
            label = f"{label}  ({loc['env']})"
            ax.text(-0.4, y, label, ha="right", va="center", fontsize=6.5, color=GENUS_COLOR.get(loc["genus"], INK))
        ax.set_yticks([])
        ax.set_xlabel("Position along contig (kb from locus start)")
        ax.set_title("Cyanophycin locus on real coordinates")
        ax.set_xlim(-18, 28)
        handles = [
            mpatches.Patch(color=CPHA, label="cphA synthetase"),
            mpatches.Patch(color=CPHB, label="cphB cyanophycinase"),
            mpatches.Patch(color=OTHER, label="other CDS"),
            mpatches.Patch(color=HYP, label="hypothetical"),
        ]
        ax.legend(handles=handles, loc="lower right", fontsize=7, ncol=4)
    panel_label(ax, "C", x=-0.02, y=1.05)

    fig.suptitle("Cyanophycin synthetase and cyanophycinase form a linked module", fontsize=11, color=INK)
    fig.savefig(OUT_FIG / "Fig7_cyanophycin_operon.pdf")
    fig.savefig(OUT_FIG / "Fig7_cyanophycin_operon.png", dpi=300)
    plt.close()
    print("wrote Fig7")


if __name__ == "__main__":
    main()
