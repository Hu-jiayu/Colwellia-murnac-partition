# Historical sources — do not run as a batch

Files here retain their original bytes and paths, including exploratory branches. Use `../docs/analysis_map.tsv` to select the relevant source and `../provenance/source_manifest.tsv` to trace it. These sources may require external files, Linux/conda environments or old absolute paths.

`gene_trees/fixed_topology_tests.py.txt` is intentionally non-executable: it includes an old process-stopping block. Full and sensitivity gene-tree inputs/reports are preserved separately. Earlier exploratory gene-tree code is not the final fixed-topology analysis.

The safe portable verification entry point is `../scripts/run_checks.py`. It never executes this directory.
