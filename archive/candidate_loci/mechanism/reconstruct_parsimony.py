"""Binary Fitch/Sankoff: report ambiguity over ALL minimum-change histories.

No root-state prior, environmental groups, dated rates, or HGT assumptions.
"""
from pathlib import Path
import csv
import json
import sys

RUN = Path(__file__).resolve().parents[1]
PROJECT = RUN.parents[1]
try:
    from Bio import Phylo
except ImportError:
    sys.path.insert(0, str(PROJECT / 'Figure-r/审阅与重组_20261011/_工作核查/python_deps'))
    from Bio import Phylo

def read(name):
    with (RUN / 'input' / name).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))

def write(name, rows):
    path = RUN / 'results' / name
    path.parent.mkdir(exist_ok=True)
    with path.open('w', encoding='utf-8-sig', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)

def fitch_score(node, observed):
    if node.is_terminal():
        return {observed[node.name]}, 0
    assert len(node.clades) == 2
    left, a = fitch_score(node.clades[0], observed)
    right, b = fitch_score(node.clades[1], observed)
    intersection = left & right
    return (intersection, a+b) if intersection else (left | right, a+b+1)

def solve(root, observed):
    # Each cell: minimum changes, min gains, max gains, min losses, max losses,
    # and exact number of equally parsimonious reconstructions (Python int).
    dp = {}
    inf = 10**8
    for node in reversed(list(root.find_clades(order='preorder'))):
        dp[node] = {}
        for state in [0, 1]:
            if node.is_terminal():
                dp[node][state] = (0,0,0,0,0,1) if observed[node.name] == state else (inf,0,0,0,0,0)
                continue
            total = [0,0,0,0,0,1]
            for child in node.clades:
                options = []
                for child_state in [0,1]:
                    cell = dp[child][child_state]
                    gain, loss = int(state == 0 and child_state == 1), int(state == 1 and child_state == 0)
                    options.append((cell[0] + int(state != child_state),
                                    cell[1]+gain,cell[2]+gain,cell[3]+loss,cell[4]+loss,cell[5]))
                best = min(v[0] for v in options)
                optimal = [v for v in options if v[0] == best]
                total[0] += best
                total[1] += min(v[1] for v in optimal)
                total[2] += max(v[2] for v in optimal)
                total[3] += min(v[3] for v in optimal)
                total[4] += max(v[4] for v in optimal)
                total[5] *= sum(v[5] for v in optimal)
            dp[node][state] = tuple(total)
    optimum = min(dp[root][state][0] for state in [0,1])
    roots = [state for state in [0,1] if dp[root][state][0] == optimum]
    assert fitch_score(root, observed)[1] == optimum
    allowed = {root: set(roots)}
    edges = []
    for node in root.find_clades(order='preorder'):
        for child in node.clades:
            pairs = []
            for state in sorted(allowed[node]):
                best = min(dp[child][s][0] + int(s != state) for s in [0,1])
                pairs += [(state,s) for s in [0,1] if dp[child][s][0] + int(s != state) == best]
            allowed[child] = {s for _,s in pairs}
            kinds = {'gain' if a==0 and b==1 else 'loss' if a==1 and b==0 else 'unchanged' for a,b in pairs}
            edges.append({'parent_node': node.name, 'child_node': child.name,
                          'possible_parent_child_states': ';'.join(f'{a}>{b}' for a,b in pairs),
                          'possible_events': ';'.join(sorted(kinds)),
                          'change_required_in_every_optimal_history': 'unchanged' not in kinds,
                          'event_direction_unambiguous': len(kinds)==1 and 'unchanged' not in kinds})
    optimal_cells = [dp[root][s] for s in roots]
    result = {'minimum_changes': optimum, 'root_states': ';'.join(map(str, roots)),
              'gain_min_across_all_optimal_histories': min(v[1] for v in optimal_cells),
              'gain_max_across_all_optimal_histories': max(v[2] for v in optimal_cells),
              'loss_min_across_all_optimal_histories': min(v[3] for v in optimal_cells),
              'loss_max_across_all_optimal_histories': max(v[4] for v in optimal_cells),
              'n_optimal_state_assignments': sum(v[5] for v in optimal_cells)}
    return result, allowed, edges

def main():
    mapping = read('genome_mapping.tsv')
    by_name = {row['matrix_name']: row for row in mapping}
    assert len(mapping) == len(by_name) == 113
    genera = {r['tree_tip']: 'Colwellia_A' if r['matrix_name'].startswith('Colwellia_A_') else r['matrix_name'].split('_')[0] for r in mapping}
    mur = {r['genome']: r for r in read('murnac_per_genome.tsv')}
    cyan = {by_name[r['sample']]['tree_tip']: r for r in read('cyanophycin_presence.tsv')}
    tree = Phylo.read(RUN / 'input/species_tree.nwk', 'newick')
    tips = {t.name for t in tree.get_terminals()}
    assert tips == set(mur) == set(cyan) == set(genera)
    traits = {}
    for trait, column in [('MurQ','MurQ_cluster_001634'), ('AmgK','AmgK_cluster_002170'),
                          ('MurU','MurU_cluster_002149'), ('MupP','MupP_cluster_002550'),
                          ('MupP_AmgK_MurU_joint','selected_MupP_AmgK_MurU_joint')]:
        traits[trait] = {tip: int(mur[tip][column]) for tip in tips}
    traits['cyanophycin_selected_pair'] = {tip: int(cyan[tip]['cphA'].lower()=='true' and cyan[tip]['cyanophycinase'].lower()=='true') for tip in tips}
    assert sum(traits['cyanophycin_selected_pair'].values()) == 34
    assert all(traits['MurQ'][tip] == 1-traits['AmgK'][tip] for tip in tips)
    states = [{'tree_tip':tip,'genus':genera[tip],**{trait:values[tip] for trait,values in traits.items()}} for tip in sorted(tips)]
    write('target_gene_states_no_environment.tsv', states)
    summary, nodes, edges_all = [], [], []
    roots = [('all_113',tree.root)]
    for genus in ['Cognaticolwellia','Colwellia_A','Colwellia','Pseudocolwellia']:
        selected = {tip for tip in tips if genera[tip]==genus}
        mrca = tree.common_ancestor(selected)
        assert {n.name for n in mrca.get_terminals()} == selected
        roots.append((genus,mrca))
    for scope,root in roots:
        for trait, observed in traits.items():
            result, allowed, edge_rows = solve(root, observed)
            summary.append({'scope':scope, 'trait':trait, 'root_node':root.name,
                            'n_tips':len(root.get_terminals()),
                            'n_present':sum(observed[t.name] for t in root.get_terminals()), **result})
            nodes += [{'scope':scope,'trait':trait,'node_id':node.name,
                       'possible_states_in_all_optimal_histories':';'.join(map(str,sorted(values))),
                       'ambiguous':len(values)>1} for node,values in allowed.items()]
            edges_all += [{'scope':scope,'trait':trait,**row} for row in edge_rows]
    write('fitch_sankoff_summary.tsv', summary)
    write('fitch_all_optimal_node_states.tsv', nodes)
    write('fitch_all_optimal_edge_events.tsv', edges_all)
    (RUN / 'results/fitch_summary.json').write_text(json.dumps(summary, indent=2), encoding='utf-8')
    print(json.dumps([r for r in summary if r['trait'] in ['MurQ','AmgK','cyanophycin_selected_pair']],indent=2))

if __name__ == '__main__':
    main()
