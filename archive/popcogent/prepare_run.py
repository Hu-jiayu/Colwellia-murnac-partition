"""Stage an explicitly selected FASTA directory in a new output directory."""
from pathlib import Path
import csv
import hashlib
import json
import re
import shutil
import subprocess
import sys

input_dir, output_dir = map(Path, sys.argv[1:3])
files = sorted(p for p in input_dir.iterdir() if p.is_file() and p.suffix.lower() in ('.fna', '.fasta', '.fa'))
if len(files) < 2:
    raise SystemExit('At least two FASTA files are required.')
if output_dir.exists():
    raise SystemExit('Output already exists; choose a new output directory to preserve existing runs.')
names = [re.sub(r'[^A-Za-z0-9_]', '_', p.stem) for p in files]
if len(set(names)) != len(names):
    raise SystemExit('Input filenames become duplicated after identifier normalization.')
for subdir in ['inputs', 'alignments', 'results', 'logs', 'work']:
    (output_dir/subdir).mkdir(parents=True, exist_ok=True)
records = []
for source, name in zip(files, names):
    destination = output_dir/'inputs'/(name+'.fna')
    shutil.copy2(str(source), str(destination))
    records.append({'id':name,'source':str(source.resolve()),'staged':str(destination),
                    'sha256':hashlib.sha256(destination.read_bytes()).hexdigest(), 'bytes':source.stat().st_size})
with (output_dir/'input_manifest.tsv').open('w', newline='') as handle:
    writer = csv.DictWriter(handle, fieldnames=['id','source','staged','sha256','bytes'], delimiter='\t')
    writer.writeheader()
    writer.writerows(records)
metadata = {'n_genomes':len(files),'expected_pairs':len(files)*(len(files)-1)//2,
            'pair_jobs':int(sys.argv[3]),'alignment_retention':sys.argv[4],'seed':int(sys.argv[5]),
            'upstream_commit':subprocess.check_output(['git','-C','/home/hjy/tools/PopCOGenT','rev-parse','HEAD']).decode().strip()}
(output_dir/'run_config.json').write_text(json.dumps(metadata, indent=2)+'\n')
print(json.dumps(metadata, indent=2), flush=True)
