# Fig. 2 reproducibility pack

Self-contained inputs, scripts, statistical tables, and PDFs for **Figure 2**
(genome similarity / accessory content / candidate pathways) of the Colwellia
complex manuscript.

Pack root: `Fig2_reproducibility/`  
Scripts in this pack resolve paths relative to this root (not the main project tree).

---

## Analysis definitions (do not mix)

| Set | Role | n families | Source labels |
| --- | --- | ---: | --- |
| **Primary** | Main Fig. 2a PCoA + PERMANOVA | **10,790** (present in 3–110 of 113 genomes) | **66 cold / 47 temperate** |
| **Sensitivity** | Stats table only | **27,557** (auxiliary, prevalence &lt;95%) | same 66/47 |

**Superseded (do not use for main text axes or n):**

- Old coords / variance with **53 cold / 60 temperate** and PCoA **20.8% / 11.6%**
  (`PCoA_axis_polarity_reference_53cold_60temperate_SUPERSEDED.tsv` in `input/`).
- That file is kept **only** to flip PC1/PC2 sign polarity to match the historical
  display orientation. Prevalence filter and axis % for the manuscript come from
  the current 10,790 / 66–47 run.

**Ellipse (panel a):** `level=0.95` → **95% data ellipse** (Gaussian contour on
points), not a CI for the genus centroid. Implemented in
`scripts/plot_fig2a_pcoa_nature.py`.

**Deprecated:** any `plot_fig2_nature.py` / 68% ellipse variant is **not** in this
pack and is not used for the deposited Fig. 2 PDFs.

---

## Folder layout

```
Fig2_reproducibility/
  README.md                 # this file
  VERSIONS.txt              # Python + package versions at pack creation
  MANIFEST.txt              # file list
  input/                    # all matrices / labels / tree / AAI
  scripts/                  # runnable copies (relative paths)
  stats/                    # PERMANOVA / PCoA / null tables
  figures/                  # panel PDFs + A4 compose
  deprecated_notes/         # notes only
```

### input/

| File | Used by |
| --- | --- |
| `MEGAMATRIX_renamed.txt` | fig2a, accessory variance |
| `Table_S1_113基因组主标签.tsv` | fig2a, accessory variance |
| `source_detail.tsv` | fig2a, fig2c, accessory variance |
| `02_Colwellia_g_90_5_drep_3.xlsx` | fig2a (OGT helper; optional for core PCoA) |
| `aai_summary.tsv` | fig2c (pairwise AAI; white circles = **block medians**) |
| `followup_traits_per_genome.tsv` | fig2c (genus / tip meta) |
| `manuscript_matrix113.tsv` | fig2c (18 marker columns) |
| `master113_verified.tsv` | fig2c (marker fallbacks) |
| `07_colwelliafaa.tre-b1000.figtree_increase.treefile` | fig2c (Fig.1 tip order + tree) |
| `PCoA_axis_polarity_reference_53cold_60temperate_SUPERSEDED.tsv` | polarity only |

### scripts/

1. `plot_fig2_accessory_variance.py` — Dice PCoA + sequential R² (**10,790 / 27,557**); `SEED=42`, `N_PERM=9999`
2. `plot_fig2a_pcoa_nature.py` — panel **a** (PCoA + densities + boxes + R² null histograms); ellipse **95%**; display null `N_NULL=999`, `SEED=42`
3. `plot_fig2c_aai_triangle_pav_draft.py` — panels **b/c** (tip-up AAI + 18-row PAV)
4. `compose_fig2_abc_A4.py` — A4 compose of a + (b/c)

Suggested order:

```bash
cd Fig2_reproducibility
python scripts/plot_fig2_accessory_variance.py   # stats (+ optional variance PDF)
python scripts/plot_fig2a_pcoa_nature.py          # Fig2_PCoA_style_Nature_preview.pdf
python scripts/plot_fig2c_aai_triangle_pav_draft.py
python scripts/compose_fig2_abc_A4.py             # Fig2_A4.pdf
```

`plot_fig2_accessory_variance.py` with 9,999 permutations is slow; archived TSVs in
`stats/` already match the manuscript numbers.

### stats/

| File | Content |
| --- | --- |
| `Fig2_accessory_Dice_66cold_47temperate.tsv` | **2 rows**: primary 10,790 + sensitivity 27,557 (R², PCoA %, P) |
| `Fig2_accessory_PCoA_coords_66cold_47temperate.tsv` | **113** genomes, PC1/PC2 (primary set) |
| `Fig2_PCoA_variance.tsv` | PCoA1/2 = **19.282 / 10.911** (primary); sensitivity axes also listed |
| `Fig2a_R2_null_distributions.tsv` | **999** null draws for panel-a histograms (`SEED=42`) |

**P-values:** genus-first source-after-genus uses **9,999 within-genus** permutations
in `plot_fig2_accessory_variance.py`. Its Monte Carlo **P = 0.0001** follows
\((0+1)/(9999+1)\). The archived marginal-genus distribution contains **999**
draws, none at least as large as the observed R², giving **P = 0.001** by the
same convention. Panel-a histograms show 999 null values for each term; the
source histogram is not the run used for its 9,999-permutation P value.
The plotting script now calculates genus P from its own null draws. Existing
PDF/PNG exports were not regenerated during the 14 November manuscript audit
and must be checked for the old genus P label before submission.

### figures/

| File | Description |
| --- | --- |
| `Fig2_PCoA_style_Nature_preview.pdf` | panel a source |
| `Fig2c_aai_triangle_pav_draft.pdf` | panels b+c source |
| `Fig2_A4.pdf` | composed A4 (a\|b/c) |
| `Fig2.pdf` / `Fig2_副本.pdf` | deposited manuscript copies |

---

## Key numbers (primary 10,790)

- PCoA1 / PCoA2: **19.282% / 10.911%**
- Genus marginal R²: **34.70%** of total SS
- Source after genus: **2.09%** of total SS (partial R² ≈ **3.21%** of residual after genus)
- Remaining (genus-first): **63.21%**
- Reverse order: source marginal **3.37%**, genus after source **33.42%**
- n cold / temperate: **66 / 47**

---

## Seeds and permutations

| Script | Seed | Permutations |
| --- | ---: | --- |
| `plot_fig2_accessory_variance.py` | 42 | **9,999** (source after genus, within genus) |
| `plot_fig2a_pcoa_nature.py` | 42 | **999** nulls per term; genus P calculated from these draws; source P = 0.0001 from the separate 9,999-run analysis |

---

## Provenance

Copied from project  
`/Users/hujiayu/Desktop/cursor/12_case_Colwellia`  
and figure copies under  
`/Users/hujiayu/Desktop/Deepwork/Colwellia/figurelast-new/`  
on 2026-11-04. Scripts in `scripts/` were path-rewritten for this pack; logic
matches the project copies used to produce the archived PDFs.
