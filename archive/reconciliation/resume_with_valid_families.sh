#!/usr/bin/env bash
set -euo pipefail

project_root="${1:-/home/hjy/projects/colwellia_reconciliation}"
source /home/hjy/anaconda3/etc/profile.d/conda.sh
cd "$project_root"
ulimit -n 4096 2>/dev/null || true

# Resume directly from the complete 9,763-family CCP cache. The 163 excluded
# families remain recorded in results/full_missing_gene_trees.tsv.
conda run --no-capture-output -n colwellia_recon \
  python scripts/run_full_alerax.py \
  --project-root "$project_root" \
  --ranks 8 \
  --gene-tree-samples 10 \
  --allow-missing \
  --memory-savings \
  --reuse-ccp

conda run --no-capture-output -n colwellia_recon \
  python scripts/summarize_reconciliation.py \
  --project-root "$project_root" \
  --label full

bash workflow/final_analysis.sh
bash workflow/collect_final_results.sh

echo "[$(date --iso-8601=seconds)] reconciliation, report, and manuscript bundle complete"
