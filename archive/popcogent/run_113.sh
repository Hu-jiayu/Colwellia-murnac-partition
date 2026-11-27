#!/usr/bin/env bash
set -euo pipefail
TASK_ROOT=/home/hjy/projects/colwellia_popcogent
OUTPUT_DIR="$TASK_ROOT/run_113_65cold48temperate_20261019"
PAIR_JOBS=2

# Prevent duplicate launches from simultaneously writing to the same result.
exec 9>"$TASK_ROOT/run_113.lock"
if ! flock -n 9; then
  printf '%s\n' 'This 113-genome run is already active.' >&2
  exit 1
fi
if [[ -e "$OUTPUT_DIR" ]]; then
  printf '%s\n' "Output already exists: $OUTPUT_DIR" 'Choose a new output directory; existing results are preserved.' >&2
  exit 1
fi

# Revalidate original files, accession mapping, and the current 65/48 master.
python3 "$TASK_ROOT/bin/prepare_113_inputs.py"
trap 'status=$?; printf "Run exit status: %s\n" "$status"; if [[ -d "$OUTPUT_DIR" ]]; then printf "%s\n" "$status" > "$OUTPUT_DIR/exit_status.txt"; fi' EXIT
"$TASK_ROOT/bin/popcogent-run" "$TASK_ROOT/input_113/genomes" "$OUTPUT_DIR" "$PAIR_JOBS" keep
cp "$TASK_ROOT/input_113/genome_metadata_and_checksums.tsv" "$OUTPUT_DIR/"
cp "$TASK_ROOT/input_113/preflight.json" "$OUTPUT_DIR/input_preflight.json"
printf '%s\n' "Completed all 6,328 pairwise comparisons and population clustering: $OUTPUT_DIR/results"
