"""Snapshot and validate the existing rooted tree; do not infer a new tree."""
from pathlib import Path
import csv
import hashlib
import json
import math
import re
import shutil
import statistics
import sys

RUN = Path(__file__).resolve().parents[1]
PROJECT = RUN.parents[1]
try:
    from Bio import Phylo
except ModuleNotFoundError:
    sys.path.insert(0, str(PROJECT / 'Figure-r' / '审阅与重组_20261011' / '_工作核查' / 'python_deps'))
    from Bio import Phylo


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def genus(name):
    return 'Colwellia_A' if name.startswith('Colwellia_A_') else name.split('_')[0]


def main():
    inputs = RUN / 'input'
    inputs.mkdir(parents=True, exist_ok=True)
    source_tree = RUN.parent / 'work' / 'species_tree_113_labeled.nwk'
    source_mapping = RUN.parent / 'work' / 'envclass_update_20261015' / 'genome_mapping.tsv'
    for source, target in [(source_tree, inputs / 'species_tree_113_original.nwk'),
                           (source_mapping, inputs / 'genome_mapping.tsv')]:
        if target.exists() and sha256(source) != sha256(target):
            raise ValueError(f'Input changed since snapshot: {source}')
        shutil.copy2(source, target)

    original = Phylo.read(source_tree, 'newick')
    text = source_tree.read_text(encoding='utf-8').strip()
    # A Newick root branch has no parent and is outside the ingroup crown.
    # Remove only that trailing field, preserving every other input byte.
    cleaned, changed = re.subn(r':[-+0-9.eE]+\s*;$', ';', text)
    expected = int(original.root.branch_length is not None)
    assert changed == expected
    tree_path = inputs / 'species_tree_113_lsd2.nwk'
    tree_path.write_text(cleaned + '\n', encoding='utf-8')
    tree = Phylo.read(tree_path, 'newick')
    assert tree.root.name == original.root.name == 'N0001'
    assert len(tree.get_terminals()) == 113
    assert len(tree.get_nonterminals()) == 112
    original_nodes = list(original.find_clades(order='preorder'))
    nodes = list(tree.find_clades(order='preorder'))
    assert len({n.name for n in nodes}) == len(nodes)
    for before, after in zip(original_nodes, nodes):
        assert before.name == after.name
        assert [c.name for c in before.clades] == [c.name for c in after.clades]
        if before is not original.root:
            assert before.branch_length == after.branch_length

    with source_mapping.open(encoding='utf-8-sig', newline='') as f:
        mapping = list(csv.DictReader(f, delimiter='\t'))
    by_tip = {row['tree_tip']: row for row in mapping}
    assert len(mapping) == len(by_tip) == 113
    assert set(by_tip) == {tip.name for tip in tree.get_terminals()}
    groups = {}
    for row in mapping:
        groups.setdefault(genus(row['matrix_name']), []).append(row['tree_tip'])
    assert set(groups) == {'Cognaticolwellia', 'Colwellia_A', 'Pseudocolwellia', 'Colwellia'}
    crowns = []
    for group, tips in groups.items():
        mrca = tree.common_ancestor(tips)
        assert {n.name for n in mrca.get_terminals()} == set(tips), f'{group} is not monophyletic'
        crowns.append({'genus': group, 'n_tips': len(tips), 'crown_node': mrca.name,
                       'monophyletic': True, 'tips': sorted(tips)})
    branch_lengths = [node.branch_length for node in nodes if node is not tree.root]
    assert all(v is not None and math.isfinite(v) and v >= 0 for v in branch_lengths)
    # Explicit variance offset avoids dependence on an unverified sequence length.
    # v_i = branch_i + b, with b set to the observed median of all 224 edges.
    median = statistics.median(branch_lengths)
    assert 0 < median < 1
    (inputs / 'variance_offset.txt').write_text(format(median, '.17g') + '\n', encoding='utf-8')
    metadata = {
        'source_tree': str(source_tree), 'source_mapping': str(source_mapping),
        'original_tree_sha256': sha256(source_tree), 'mapping_sha256': sha256(source_mapping),
        'prepared_tree_sha256': sha256(tree_path),
        'tips': 113, 'internal_nodes': 112, 'edges': len(branch_lengths),
        'root_node': tree.root.name,
        'removed_parentless_root_stem_length': original.root.branch_length,
        'topology_and_all_descendant_edge_lengths_preserved': True,
        'branch_length_min': min(branch_lengths), 'branch_length_median': median,
        'branch_length_max': max(branch_lengths), 'zero_length_input_edges': branch_lengths.count(0),
        'variance_mode': 1, 'explicit_variance_offset_b': median,
        'no_alignment_length_claimed': True,
        'date_root': -1, 'date_tips': 0, 'relative_age_transform': 'age = -date',
        'external_calibration_count': 0, 'crowns': crowns,
    }
    (inputs / 'input_QC.json').write_text(json.dumps(metadata, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    print(json.dumps({k: v for k, v in metadata.items() if k != 'crowns'}, ensure_ascii=False, indent=2))
    print(json.dumps([{k: v for k, v in row.items() if k != 'tips'} for row in crowns], ensure_ascii=False))


if __name__ == '__main__':
    main()
