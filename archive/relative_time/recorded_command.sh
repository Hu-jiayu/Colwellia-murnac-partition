#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")/.."
/home/hjy/projects/colwellia_reconciliation/software/lsd2_c61110f/src/lsd2 -i input/species_tree_113_lsd2.nwk -a -1 -z 0 -l -1 -b 0.027205 -D 1 -o raw/lsd2_relative
