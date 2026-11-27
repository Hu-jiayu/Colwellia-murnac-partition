"""Reject incomplete pairwise outputs and missing population assignments."""
from pathlib import Path
import csv
import itertools
import json
import math
import sys
import networkx as nx

root = Path(sys.argv[1])
config = json.loads((root/'run_config.json').read_text())
def rows(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter='\t'))
expected_ids = {r['id'] for r in rows(root/'input_manifest.tsv')}
pairwise = rows(root/'results/popcogent.length_bias.txt')
expected_pairs = {tuple(sorted(p)) for p in itertools.combinations(expected_ids, 2)}
observed_pairs = [tuple(sorted((r['Strain 1'], r['Strain 2']))) for r in pairwise]
assert len(observed_pairs) == config['expected_pairs']
assert set(observed_pairs) == expected_pairs
for row in pairwise:
    assert float(row['Alignment size']) > 0
    for field in ['Initial divergence','Observed SSD','SSD 95 CI low','SSD 95 CI high']:
        assert math.isfinite(float(row[field])), (field, row)
cluster_files = list((root/'results').glob('*.cluster.tab.txt'))
assert len(cluster_files) == 1
clusters = rows(cluster_files[0])
assert len(clusters) == len(expected_ids)
assert {r['Strain'] for r in clusters} == expected_ids
graphs = list((root/'results').glob('*.graphml'))
assert len(graphs) == 1
graph = nx.read_graphml(str(graphs[0]))
summary = {'status':'PASS','genomes':len(expected_ids),'validated_pairs':len(pairwise),
           'population_assignments':len(clusters),'network_nodes':graph.number_of_nodes(),
           'network_edges_including_self_loops':graph.number_of_edges(),
           'minimum_aligned_bp':min(float(r['Alignment size']) for r in pairwise),
           'scope':'Installation and output integrity check; not biological validation.'}
(root/'verification.json').write_text(json.dumps(summary, indent=2)+'\n')
print(json.dumps(summary, indent=2))
