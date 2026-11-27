# Reproducibility status and version decisions

This archive was assembled on 2026-11-20 against the v27 submission tables. The packaged originals have not been edited. It preserves recovered analysis sources and provides four portable checks; it does not claim a complete rerun of the study.

## Executed during packaging

The checks recompute table counts/Fisher probabilities/BH adjustments/project exclusions, three trait-permutation distributions with a Fitch–Sankoff cross-check, the three-genus MH/IPF statistics, and ANI clustering plus exact conditional candidate-concordance tests. The phyloglm BH values are checked from retained raw P values; phylogenetic regression itself is not refitted. FastANI and PopCOGenT outputs are used as inputs, so these checks do not validate the aligners or population inference by rerunning them.

`verification/run_summary.json` records the actual Python/NumPy versions and exit codes. `verification/syntax_checks.json` records Python AST parsing, R parsing and shell syntax checks. Parsing does not establish semantic correctness or recover missing inputs.

## Scope-specific analysis decisions

- S2a: BH across 13 testable main Fisher comparisons.
- S2b: BH across two genus-specific cphAB phylogenetic models.
- S2d: BH across eight comparisons (two genera × two ANI thresholds × retain/exclude mixed sea-ice clusters). The four FALSE rows are reported in Results. The historical 51-test sensitivity output has a different correction family; its q values are not replacements for S2d.
- S2f: BH across 15 testable comparisons; 30 rows include uninformative conditional tests.
- Missing BioProjects in two original records are blank; v27 uses NA. The portable concordance checker treats blank/NA as equivalent only when checking metadata identity. Historical model input values and numerical calculations are not changed.
- The Table 1/S1a source_detail subcategory discrepancy previously reported for polar_surface is not silently resolved here. The supplied tables remain byte-identical; checks compare the actual analysis fields (genus, cold/temperate and analysis project), not every descriptive source_detail string.
- Current spacer/flank: `orientation_aligned_genome_block_null_v2`, 999 replicates, seed 20261116, orientation-aligned 2-kb flanks, canonical 15-mers, a single locus-length-matched random block per genome per replicate reused across pairwise comparisons. The old random-window result is not the current null model.

## Historical execution details

- PopCOGenT commit: `7296af9957ac03959b70adf41463ffa1c20dd19a`. Recovered launch scripts and Linux environment snapshots are included. Third-party PopCOGenT source/binaries are not vendored. Some original run directory names preserve the former 65/48 environmental split; they are not the source of current environmental counts.
- AleRax: actual resume invocation uses eight MPI ranks and ten sampled reconciliations, with `--allow-missing --memory-savings --reuse-ccp`. Do not infer actual settings from the launcher defaults (100 samples) or config defaults (16 ranks). Of 9,926 selected families, 9,763 were reconciled; 163 missing gene trees are explicitly recorded.
- The 66/47 environmental update reran PastML MPPA/F81 and relabelled transfer summaries; it did not rerun AleRax. Distinguish full transfer records, >=0.5 displayed records, and tip-to-tip/inter-genus subsets.
- The original rerooting R script roots on an outgroup, then apportions root-edge length 90% to the outgroup side and 10% to the ingroup stem. This is a branch-length manipulation as well as rerooting. The retained tree, historical script and later topology-check note are separate evidence; this package does not infer evolutionary direction from that operation.
- `tree_and_domain_jobs.py` includes early exploratory tree work. For the cphAB sensitivity analysis, use `summarize_topology.py` and the retained `AU_existing_*`/`AU_sensitivity_*` inputs and IQ-TREE reports. The fixed-topology launcher is preserved as `.py.txt` because its initial process-management code is unsuitable as a portable entry point.
- Fig. 2's retained scripts/README include historical plotting P-floor/label settings. These should not override current manuscript permutation counts or final artwork. The main family-filter analysis and old panel scripts have different scopes; archived plots are not asserted to be the final figures.

## Remaining gaps before an end-to-end public release

1. Exact original whole-pipeline commands for genome annotation/family clustering, CompareM AAI and the full PhyloPhlAn marker-tree build were not recovered as a complete matched workflow in this collection. Tables record software/methods, and downstream matrices/trees are present. A software-version table is not a replacement for the original commands.
2. The original full gene-tree preparation scripts referred to by the reconciliation Snakefile, CCP caches, per-family reconciliations and complete transfer-edge inputs are not bundled. Launch and summary code alone cannot rerun reconciliation. Candidate-family percentiles still require the matching retained full/thresholded outputs; this bundle does not recreate those statistics.
3. Original assemblies, Prokka GFF/proteins, combined protein databases and Pfam/eggNOG databases are not bundled. Original assembly accession versions and processed sequence hashes must be matched before rerunning annotation/neighbourhood work. Downloading any current accession release is not guaranteed to reproduce old contig identifiers.
4. The final 19-strain OGT snapshot and plotting source were recovered, but a matched final bootstrap/permutation/stratified-OGT inference script was not located. The earlier species-proxy OGT script is deliberately not substituted for it.
5. Final figure PDFs include manual composition/annotation edits. Panel code is supplied as provenance, not a pixel-identical rendering pipeline.
6. The convenience requirements file is not a tested full environment. Use the retained S3 version table and PopCOGenT environment snapshots for historical provenance. Versions marked unrecorded remain unrecorded.
7. No public repository or DOI exists for this package yet. Author-owned code licensing and third-party/data reuse terms need to be specified if this local package is released publicly.

## New code versus recovered code

`archive/verification/` contains earlier independent verification scripts. The two `reproduce_*` portable copies change paths/output locations and execution wording only. `verify_ani_concordance.py` additionally points to current S1a and accepts the blank/NA metadata representation difference. Calculations and historical model inputs are retained. `verify_tables.py`, `run_checks.py` and `verify_integrity.py` were written for this packaging task. TSVs under `data/manuscript/` are new exports of the copied XLSX values; blank separator rows and trailing note-only rows are excluded, with notes stored separately. No manuscript statistic was changed.
