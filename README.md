# Colwellia MurNAc partition analysis

Code, curated inputs and verification scripts for a comparative genomic analysis of MurNAc recycling configurations, inferred gene exchange and population-level functional variation across 113 genomes of *Colwellia* sensu lato.

The analysis asks whether two alternative MurNAc recycling pathways form a complete metabolic partition, whether inferred gene exchange crosses that partition, and how carriage of selected functional loci varies among recently diverged populations.

## Habitat labels in the transfer table

In `data/reference/transfer_edges.tsv.gz`, `donor_habitat` and `recipient_habitat` use the same classifications as Figure 6. Terminal labels come from `data/manuscript/Table1.tsv` (66 cold and 47 temperate genomes). Internal labels come from `data/reference/reconciliation/pastml_ancestral_states.tsv`. Nodes assigned both states are labelled `ambiguous`. The table includes all 661,791 records before display filters.

The update from commit `87e7cd6` changed only the two habitat columns. The transfer endpoints, families and expected weights are unchanged. Aggregating by habitat and by genus and habitat reproduces the tables in `data/reference/reconciliation/current_summary/`.

## Repository layout

- `scripts/` — portable checks and analysis entry points (see below).
- `modules/gene_content/` — gene-content analysis module (Fig. 2), with input matrix and reference outputs.
- `archive/` — original analysis scripts grouped by topic (candidate loci, associations, populations, phylogeny, reconciliation, figures), retained unedited.
- `data/manuscript/` — Table 1 and supplementary tables S1–S3, including per-sheet TSV exports.
- `data/inputs/` — curated calls and validation inputs.
- `data/reference/` — retained reference outputs (reconciliation, ancestral-state reconstruction, ANI and population results).
- `data/derived/` — derived tables used by the scripts (e.g. per-family transfer weights).
- `docs/analysis_map.tsv` — analysis-to-code-to-input index.
- `docs/reproducibility_limits.md` — what is and is not reproducible from this package.
- `provenance/source_manifest.tsv` — local source path, purpose and SHA-256 for each original file.
- `verification/` — logs and outputs from checks executed during packaging.

## Requirements

Python 3.10 or newer with NumPy is sufficient for the portable checks:

```bash
pip install -r requirements-verification.txt
```

The full analysis additionally used R, HMMER, IQ-TREE, AleRax and PopCOGenT; versions are listed in `data/manuscript/S3a_Software_versions.tsv` and `requirements-analysis.txt`.

## Quick start

```bash
python3 scripts/run_checks.py
python3 scripts/verify_integrity.py
```

`run_checks.py` recomputes table counts, Fisher tests, BH corrections, trait-permutation distributions, Mantel–Haenszel statistics and ANI-based concordance checks from the packaged tables. `verify_integrity.py` checks frozen files against `SHA256SUMS`.

## Key analysis scripts

- `scripts/bootstrap_transfer_ci.py` — family bootstrap (20,000 replicates) for the proportion of expected transfer weight crossing the pathway boundary and for the rate ratio across it.
- `scripts/boundary_matching_audit.py` — locates branch events at the pathway boundary and compares focal families with matched background families. Reads the included `data/reference/transfer_edges.tsv.gz`.
- `scripts/family_set_permutation.py` — matched-background family-set permutation test (100,000 null sets) for the cross-boundary fraction and expected weight per opportunity, with BH correction across the four set-by-statistic comparisons. Reproduces q ≈ 0.062 for the MurNAc set and q ≈ 0.796 for cphAB; see `data/derived/family_set_permutation.json`.
- `scripts/spacer_flank_analysis.py` — spacer and flank analysis; requires the 34 carrier genome FASTA files named as in the locus table.

## Scope and limits

This package is a code and verification archive, not a one-command rerun from raw reads. Genome assemblies are identified by accession in Table 1 and are not redistributed. The full transfer record table (661,791 records) is included gzipped at `data/reference/transfer_edges.tsv.gz`; PopCOGenT run directories are not redistributed, but the population assignments and pairwise links used here are retained as reference tables. See `docs/reproducibility_limits.md` for the full list of scope decisions.

## Data availability

Genome accessions, sampling metadata and analysis projects are listed in Table 1. Curated feature calls, genomic coordinates, statistical outputs and software versions are in Tables S1–S3. All tables are provided both as workbooks and as TSV exports in `data/manuscript/`.

## Citation

If you use this code, please cite the associated paper. See `CITATION.cff`.

## License

MIT. See `LICENSE`.

## Contact

GitHub: [Hu-jiayu](https://github.com/Hu-jiayu)
