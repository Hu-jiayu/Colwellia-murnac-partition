set -eu
source /home/hjy/anaconda3/etc/profile.d/conda.sh
conda activate colwellia_structure
run=/home/hjy/projects/colwellia_reconciliation/results/mechanism_20261017
cd "$run"
python - <<'PY'
import json,csv
from pathlib import Path
r=Path('.')
inv=json.loads((r/'results/input_annotation_inventory.json').read_text())
(r/'input/ppanggolin_fastas.tsv').write_text(''.join(x['tree_tip']+'\t'+x['fna']+'\n' for x in inv))
rows=list(csv.DictReader((r/'input/family_occupancy.tsv').open(),delimiter='\t'))
acc=[x['family'] for x in rows if int(x['n_genomes'])/113<0.95]
assert len(acc)==27557
(r/'input/manuscript_accessory_lt95_family_ids.txt').write_text('\n'.join(acc)+'\n')
PY
ppanggolin annotate --anno input/ppanggolin_annotations.tsv --fasta input/ppanggolin_fastas.tsv -o ppanggolin -c 8 -d > logs/ppanggolin_annotate.log 2>&1
ppanggolin cluster -p ppanggolin/pangenome.h5 --clusters input/ppanggolin_families.tsv -c 8 -d > logs/ppanggolin_cluster.log 2>&1
ppanggolin graph -p ppanggolin/pangenome.h5 -d > logs/ppanggolin_graph.log 2>&1
ppanggolin partition -p ppanggolin/pangenome.h5 -o ppanggolin_partition -c 8 --seed 42 -d > logs/ppanggolin_partition.log 2>&1
ppanggolin module -p ppanggolin/pangenome.h5 -d > logs/ppanggolin_module.log 2>&1
ppanggolin write_pangenome -p ppanggolin/pangenome.h5 -o ppanggolin_exports --stats --partitions --families_tsv --modules -d > logs/ppanggolin_export.log 2>&1
ppanggolin info -p ppanggolin/pangenome.h5 > results/ppanggolin_info.txt
date -Is
