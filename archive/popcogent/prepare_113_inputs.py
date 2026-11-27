"""Join the current 65/48 master to verified genome paths; never infer labels."""
from collections import Counter
from pathlib import Path
import csv
import hashlib
import json

ROOT = Path('/home/hjy/projects/colwellia_popcogent')
MASTER = ROOT/'setup/S1_genome_master_65cold_48temperate.tsv'
INVENTORY = Path('/home/hjy/projects/colwellia_reconciliation/results/mechanism_20261017/results/input_annotation_inventory.json')
INPUT = ROOT/'input_113'

with MASTER.open(encoding='utf-8-sig', newline='') as handle:
    master = list(csv.DictReader(handle, delimiter='\t'))
assert len(master) == 113
assert len({r['tree_tip'] for r in master}) == 113
assert Counter(r['env_class_master'] for r in master) == {'cold':65, 'temperate':48}
expected_counts = {('Cognaticolwellia','cold'):20, ('Cognaticolwellia','temperate'):14,
                   ('Colwellia','cold'):27, ('Colwellia','temperate'):25,
                   ('Colwellia_A','cold'):16, ('Pseudocolwellia','cold'):2,
                   ('Pseudocolwellia','temperate'):9}
assert Counter((r['genus'],r['env_class_master']) for r in master) == expected_counts
inventory_rows = json.loads(INVENTORY.read_text())
inventory = {r['tree_tip']:r for r in inventory_rows}
assert len(inventory) == len(inventory_rows)
assert set(inventory) == {r['tree_tip'] for r in master}

records = []
for row in sorted(master, key=lambda r:r['tree_tip']):
    original = Path(inventory[row['tree_tip']]['fna']).resolve(strict=True)
    assert original.is_file() and original.stat().st_size > 0
    assert inventory[row['tree_tip']]['matrix_name'] == row['matrix_name']
    assert float(row['completeness']) >= 90
    assert float(row['contamination']) <= 5
    digest = hashlib.sha256()
    lengths = []
    current_length = None
    n_bases = 0
    with original.open('rb') as handle:
        for raw in handle:
            digest.update(raw)
            line = raw.strip()
            if not line:
                continue
            if line.startswith(b'>'):
                if current_length is not None:
                    assert current_length > 0, str(original)
                    lengths.append(current_length)
                current_length = 0
            else:
                assert current_length is not None, str(original)
                sequence = line.upper()
                assert set(sequence) <= set(b'ACGTRYSWKMBDHVN'), str(original)
                current_length += len(sequence)
                n_bases += sequence.count(b'N')
    assert current_length is not None and current_length > 0, str(original)
    lengths.append(current_length)
    records.append(dict(row, original_fna=str(original), sha256=digest.hexdigest(),
                        file_bytes=original.stat().st_size, contigs=len(lengths),
                        total_bp=sum(lengths), longest_contig_bp=max(lengths), ambiguous_N_bp=n_bases))

# Validate every source before creating links. Refuse unexpected existing inputs.
genome_dir = INPUT/'genomes'
genome_dir.mkdir(parents=True, exist_ok=True)
expected_names = {r['tree_tip']+'.fna' for r in records}
assert {p.name for p in genome_dir.iterdir()} <= expected_names
for row in records:
    link = genome_dir/(row['tree_tip']+'.fna')
    source = Path(row['original_fna'])
    if link.is_symlink() or link.exists():
        assert link.is_symlink() and link.resolve(strict=True) == source, str(link)
    else:
        link.symlink_to(source)
assert {p.name for p in genome_dir.iterdir()} == expected_names
with (INPUT/'genome_metadata_and_checksums.tsv').open('w', newline='') as handle:
    writer = csv.DictWriter(handle, fieldnames=list(records[0]), delimiter='\t')
    writer.writeheader()
    writer.writerows(records)
summary = {'status':'READY', 'genomes':113, 'expected_pairs':6328,
           'source_labels':{'cold':65, 'temperate':48},
           'genus_counts':dict(Counter(r['genus'] for r in records)),
           'total_input_bytes':sum(r['file_bytes'] for r in records),
           'total_sequence_bp':sum(r['total_bp'] for r in records),
           'contig_count_min':min(r['contigs'] for r in records),
           'contig_count_max':max(r['contigs'] for r in records),
           'master_sha256':hashlib.sha256(MASTER.read_bytes()).hexdigest(),
           'input_directory':str(genome_dir),
           'analysis_started':False,
           'note':'All genera are combined. Labels are metadata only and are not passed to PopCOGenT inference.'}
(INPUT/'preflight.json').write_text(json.dumps(summary, indent=2)+'\n')
print(json.dumps(summary, indent=2))
