"""Map LSD2 dates back to original nodes and export relative ages and QC."""
from pathlib import Path
import csv
import hashlib
import io
import json
import math
import re
import sys

RUN = Path(__file__).resolve().parents[1]
PROJECT = RUN.parents[1]
try:
    from Bio import Phylo
except ModuleNotFoundError:
    sys.path.insert(0, str(PROJECT / 'Figure-r' / '审阅与重组_20261011' / '_工作核查' / 'python_deps'))
    from Bio import Phylo


def signature(node):
    return frozenset(t.name for t in node.get_terminals())


def write_tsv(path, rows):
    with path.open('w', encoding='utf-8-sig', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    output = RUN / 'results'
    output.mkdir(exist_ok=True)
    inputs = json.loads((RUN / 'input' / 'input_QC.json').read_text(encoding='utf-8'))
    execution = json.loads((RUN / 'raw' / 'run_metadata.json').read_text(encoding='utf-8'))
    assert execution['exit_code'] == 0
    assert sha256(RUN / 'input' / 'species_tree_113_original.nwk') == inputs['original_tree_sha256']
    assert sha256(RUN / 'input' / 'species_tree_113_lsd2.nwk') == inputs['prepared_tree_sha256']
    assert sha256(RUN / 'input' / 'genome_mapping.tsv') == inputs['mapping_sha256']
    original = Phylo.read(RUN / 'input' / 'species_tree_113_lsd2.nwk', 'newick')
    # Bio.Phylo.NexusIO discards non-numeric internal labels. Read the Newick
    # tree statement directly to preserve labels, then map by descendant tips.
    nexus = (RUN / 'raw' / 'lsd2_relative.date.nexus').read_text()
    statements = re.findall(r'^tree\s+[^=]+?=\s*(.+;)', nexus, flags=re.M | re.I)
    assert len(statements) == 1
    tree = Phylo.read(io.StringIO(statements[0]), 'newick')
    before = {signature(n): n for n in original.find_clades()}
    after = {signature(n): n for n in tree.find_clades()}
    assert before.keys() == after.keys(), 'Topology or taxon set changed'
    restored_labels = []
    for tips, node in after.items():
        old = before[tips]
        if node.name != old.name:
            # LSD2 omits the root label in its output, but must preserve others.
            assert node is tree.root and node.name is None
            restored_labels.append({'original_label': old.name, 'reason': 'LSD2 omits root label; restored using full descendant-tip set'})
            node.name = old.name
    by_id = {n.name: n for n in tree.find_clades()}
    assert len(by_id) == 225
    ages = {}
    raw_dates = {}
    for node in tree.find_clades():
        match = re.search(r'\bdate\s*=\s*"?([-+0-9.eE]+)', node.comment or '')
        assert match, f'Missing date: {node.name}'
        date = float(match[1])
        age = -date
        if age == 0:
            age = 0.0
        assert math.isfinite(age) and 0 <= age <= 1
        raw_dates[node.name] = date
        ages[node.name] = age
    assert ages[tree.root.name] == 1
    assert all(ages[n.name] == 0 for n in tree.get_terminals())
    parents = {child.name: parent for parent in tree.find_clades() for child in parent.clades}
    raw_lengths = {n.name: n.branch_length for n in tree.find_clades()}
    max_rounding_difference = 0.0
    for node in tree.find_clades():
        if node is tree.root:
            node.branch_length = None
            continue
        delta = ages[parents[node.name].name] - ages[node.name]
        assert delta >= 0, f'Negative time edge: {node.name}'
        max_rounding_difference = max(max_rounding_difference, abs(delta - node.branch_length))
        # Reconstruct edges from reported dates for an exactly ultrametric export.
        node.branch_length = delta
    assert max_rounding_difference <= 1.1e-6

    with (RUN / 'input' / 'genome_mapping.tsv').open(encoding='utf-8-sig', newline='') as f:
        mapping = list(csv.DictReader(f, delimiter='\t'))
    tip_genus = {row['tree_tip']: ('Colwellia_A' if row['matrix_name'].startswith('Colwellia_A_') else row['matrix_name'].split('_')[0]) for row in mapping}
    nodes = []
    for node in tree.find_clades(order='preorder'):
        genera = sorted({tip_genus[t.name] for t in node.get_terminals()})
        parent = parents.get(node.name)
        source = before[signature(node)]
        row = {
            'node_id': node.name, 'node_type': 'tip' if node.is_terminal() else 'internal',
            'parent_node': parent.name if parent else '', 'n_descendant_tips': len(node.get_terminals()),
            'descendant_genera': ';'.join(genera), 'lsd2_date': raw_dates[node.name],
            'relative_age_root1_tip0': ages[node.name], 'elapsed_fraction_from_root': 1 - ages[node.name],
            'input_edge_length': source.branch_length if source is not original.root else '',
            'raw_lsd2_time_edge': raw_lengths[node.name] if parent else '',
            'exported_time_edge': node.branch_length if parent else '',
            'same_age_as_parent': bool(parent and ages[parent.name] == ages[node.name]),
        }
        nodes.append(row)
    internal = [r for r in nodes if r['node_type'] == 'internal']
    assert len(internal) == 112
    crowns = []
    for entry in inputs['crowns']:
        mrca = tree.common_ancestor(entry['tips'])
        assert mrca.name == entry['crown_node']
        assert signature(mrca) == frozenset(entry['tips'])
        parent = parents[mrca.name]
        crowns.append({
            'rank_older_to_younger': 0, 'genus': entry['genus'], 'n_tips': entry['n_tips'],
            'crown_node': mrca.name, 'relative_crown_age': ages[mrca.name],
            'percent_of_root_age': 100 * ages[mrca.name], 'monophyletic': True,
            'stem_node': parent.name, 'relative_stem_age': ages[parent.name],
        })
    crowns.sort(key=lambda r: -r['relative_crown_age'])
    for index, row in enumerate(crowns, start=1):
        row['rank_older_to_younger'] = index
    write_tsv(output / 'genus_crown_age_rank.tsv', crowns)
    write_tsv(output / 'internal_node_relative_ages.tsv', internal)
    write_tsv(output / 'all_node_relative_ages.tsv', nodes)
    write_tsv(output / 'zero_time_edges.tsv', [r for r in nodes if r['same_age_as_parent']])

    def newick(node, annotate=False):
        text = '(' + ','.join(newick(child, annotate) for child in node.clades) + ')' if node.clades else ''
        text += node.name
        if annotate:
            text += f'[&relative_age={ages[node.name]:.10g},height={ages[node.name]:.10g},date={raw_dates[node.name]:.10g}]'
        if node is not tree.root:
            text += f':{node.branch_length:.10g}'
        return text

    (output / 'relative_time_root1_tip0.nwk').write_text(newick(tree.root) + ';\n', encoding='utf-8')
    (output / 'relative_time_root1_tip0.nexus').write_text('#NEXUS\nBegin trees;\ntree relative_time = [&R] ' + newick(tree.root, True) + ';\nEnd;\n', encoding='utf-8')
    exported = Phylo.read(output / 'relative_time_root1_tip0.nwk', 'newick')
    assert {signature(n) for n in exported.find_clades()} == before.keys()
    depths = exported.depths()
    root_tip_distances = [depths[n] for n in exported.get_terminals()]
    assert all(abs(v - 1) < 1e-9 for v in root_tip_distances)
    assert all(n.branch_length is None or n.branch_length >= 0 for n in exported.find_clades())
    qc = {
        'status': 'PASS', 'software': execution['version'], 'exit_code': 0,
        'tips_preserved': len(tree.get_terminals()), 'internal_nodes_preserved': len(internal),
        'root_split_and_entire_topology_preserved': True, 'all_descendant_tip_sets_match': True,
        'all_internal_labels_restored_or_preserved': True, 'restored_labels': restored_labels,
        'root_relative_age': ages[tree.root.name], 'all_tips_relative_age': 0,
        'internal_age_min': min(r['relative_age_root1_tip0'] for r in internal),
        'internal_age_max': max(r['relative_age_root1_tip0'] for r in internal),
        'ancestors_not_younger_than_descendants': True,
        'zero_time_edges': sum(r['same_age_as_parent'] for r in nodes),
        'zero_time_internal_edges': sum(r['same_age_as_parent'] and r['node_type'] == 'internal' for r in nodes),
        'zero_time_terminal_edges': sum(r['same_age_as_parent'] and r['node_type'] == 'tip' for r in nodes),
        'negative_time_edges': 0,
        'maximum_date_vs_printed_edge_rounding_difference': max_rounding_difference,
        'exported_root_tip_distance_min': min(root_tip_distances),
        'exported_root_tip_distance_max': max(root_tip_distances),
        'date_annotations_have_about_6_significant_digits': True,
        'external_calibrations': 0, 'confidence_intervals_computed': False,
        'independent_repeat_run': False, 'genus_crowns': crowns,
        'input_tree_current_sha256': sha256(Path(inputs['source_tree'])) if Path(inputs['source_tree']).exists() else None,
    }
    if qc['input_tree_current_sha256'] is not None:
        assert qc['input_tree_current_sha256'] == inputs['original_tree_sha256']
    (output / 'QC_summary.json').write_text(json.dumps(qc, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    summary = (RUN / 'raw' / 'lsd2_relative').read_text()
    rate = float(re.search(r'rate ([0-9.eE+-]+),', summary)[1])
    objective = float(re.search(r'objective function ([0-9.eE+-]+)', summary)[1])
    rows_md = '\n'.join(f"| {r['rank_older_to_younger']} | {r['genus']} | {r['n_tips']} | {r['crown_node']} | {r['relative_crown_age']:.6f} | {r['percent_of_root_age']:.4f}% |" for r in crowns)
    order = ' → '.join(r['genus'] for r in crowns)
    report = f'''# LSD2 相对时间结果（2026-10-16）

现有已定根的 113 尖端树已完成相对时间估计。固定根年龄为 1、所有末端年龄为 0，未添加外部校准。四属冠节点的点估计顺序（较早至较晚）为：{order}。

| 顺序 | 属 | 基因组数 | 冠节点 | 相对冠年龄 | 根年龄比例 |
|---|---|---:|---|---:|---:|
{rows_md}

这些数是现有样本共同祖先的冠节点相对年龄，不是百万年，也不是属的命名时间或确定的起源时间。冠节点是该属全部已取样基因组的最近共同祖先；与姐妹群分离的干节点年龄另列于结果表中。不同属的样本数量和覆盖范围也会影响冠节点的位置和年龄。

## 方法与解释范围

使用 LSD2 v2.4.4（源码提交 `{execution['source_commit']}`）。保留原树根位置及全部拓扑，以原有替换枝长为输入。LSD2 的日期从根向末端递增，实际设定 `-a -1 -z 0`，输出统一转换为 `相对年龄 = −LSD2 日期`。根为 −1 是相对尺度归一化，不是化石、地质、采样日期或其他外部校准。

采用带祖先—后代时间约束的加权最小二乘，默认方差模式为 1，方差偏移量显式设为输入树 224 条枝长的中位数 `b = 0.027205`。该次拟合估计一个全局速率参数：{rate:.6f}（输入枝长单位/根至末端的一个相对时间单位），目标函数值 {objective:.6f}。没有指定速率分区。

本次点估计不是每条枝分别估计速率的松弛钟拟合。官方 `-q` 参数用于模拟置信区间时的对数正态速率扰动；本次没有运行 `-f`，也没有运行该模拟。LSD2 允许输入枝长偏离单一时钟的拟合，但不能据此宣称已经验证了松弛钟模型或排除了跨谱系速率差异。

枝长表示累积替换量，兼受时间与速率影响。因此应表述为“在本次 LSD2 模型和现有采样下，四属样本的冠节点相对年龄呈上述顺序”，不能仅凭枝长声称哪一属必然先起源。Cognaticolwellia 与 Pseudocolwellia 的估计只相差 0.014505 个根年龄单位；本次未计算置信区间、排序概率或速率模型敏感性，不能把点估计排序称为显著或稳健的时间先后。

## 输入和输出核查

- 原树文件：`系统发育调和/work/species_tree_113_labeled.nwk`；输入文件与属映射已留快照并记录 SHA-256。
- 四属基因组数分别为 Cognaticolwellia 34、Colwellia_A 16、Pseudocolwellia 11、Colwellia 52；均经 MRCA 和后代集合核验为单系。
- 只在计算副本去掉根 N0001 上方、没有父节点的枝长 0.08543。原始文件及根以下所有枝长保持原样。
- 使用 `-l -1`，实际处理日志显示折叠 0 条枝；全部 113 个末端和 112 个内部节点保留。原始参数摘要中短枝阈值仍显示 0.0005，这是该版本摘要的显示行为；实际处理阈值由命令和 stdout 的 `<= -1` 及完整节点核查确认。
- LSD2 输出省略根标签；根据完整后代集合恢复根名 N0001，其余标签逐一核验。
- 所有节点年龄在 [0, 1]；祖先年龄不小于后代；负时间枝为 0；有 10 条时间枝被约束为 0（8 条内枝、2 条末端枝），详见 `results/zero_time_edges.tsv`。这些节点可同时，不能强行给所有内部节点排出严格先后。
- LSD2 的日期注释和枝长分别约以 6 位有效数字输出。最终时间树根据已报告节点日期之差重建枝长，使每条根至末端路径精确为 1；与原输出枝长的最大舍入差为 {max_rounding_difference:.2g}。
- 没有提供或假称真实比对长度。软件摘要打印的 sequence length=1000 是程序内部默认值；本次显式固定 b、禁止折叠、最小时间枝为 0 且不计算模拟置信区间，源码确认该默认值不参与本次日期点估计。
- 首次命令因显式传入默认 `-v 1` 和 `-u 0` 而触发该版本要求 `-s` 的参数校验，未进入计算。移除这两个冗余默认选项后成功运行；原始校验日志保存在 `attempts/01_argument_validation/`。
- 本次只运行 LSD2；不重建物种树，不重跑 ANI、PastML、基因树或 AleRax。

## 文件

- `results/genus_crown_age_rank.tsv`：四属冠节点排序，附干节点信息。
- `results/internal_node_relative_ages.tsv`：112 个内部节点的年龄、父节点、所属属及后代数。
- `results/all_node_relative_ages.tsv`：225 个节点，包含末端。
- `results/relative_time_root1_tip0.nwk`：相对时间枝长树；每条根至末端路径长度为 1。
- `results/relative_time_root1_tip0.nexus`：带 relative_age、height、date 注释的相对时间树。
- `results/zero_time_edges.tsv` 和 `results/QC_summary.json`：零时间枝和一致性核查。
- `figures/four_genus_relative_chronogram.pdf`（另有 PNG、SVG）：保留属间拓扑、折叠属内分枝的相对时间示意图；圆点表示冠节点，三角形仅为属内拓扑的折叠显示。
- `figures/full_113_genome_relative_chronogram.pdf`（另有 PNG、SVG）：展开全部 113 个基因组末端的时间树；每个末端均标出树上编号和映射基因组名，分支按属着色。
- `results/genome_tip_label_map.tsv`：113 个树末端与基因组名称、属和环境标签的对应表。
- `raw/`：LSD2 原始输出、完整命令、版本、源码提交、help 和运行日志。
- `scripts/`：输入准备、VM 运行和结果整理脚本。

## 可用的英文方法描述

Relative node ages were estimated using LSD2 v2.4.4 on the existing rooted phylogeny of 113 genomes, retaining its root position and topology. No external temporal calibrations were supplied. The root and contemporaneous tips were assigned dates of −1 and 0, respectively, and estimated dates were negated to express ages on a scale with a root age of 1 and tip ages of 0. A temporally constrained weighted least-squares fit with a single global rate was used, with variance offset b fixed to the median input branch length (0.027205). Short-branch collapsing was disabled, and zero-length temporal branches were allowed. Genus crown ages were extracted at the most recent common ancestor of the sampled members of each genus. The resulting ages represent model-dependent point estimates in units of root age, rather than absolute dates; uncertainty in their ordering was not quantified.

## 来源

- LSD2 官方说明：https://github.com/tothuhien/lsd2/blob/{execution['source_commit']}/README.md
- 本次实际软件帮助：`raw/lsd2_help.txt`。
- 官方推荐引用：To T-H, Jung M, Lycett S, Gascuel O. Fast dating using least-squares criteria and algorithms. Systematic Biology. 2016;65(1):82–97。此处依据官方 README，未做额外文献评价。

## Material Passport

- Origin Skill: academic-research-suite / experiment-agent
- Origin Mode: run
- Origin Date: 2026-10-16
- Verification Status: UNVERIFIED（未独立重复计算；输入、拓扑、节点映射和时间约束的一致性检查通过）
- Version Label: lsd2_relative_time_v1
- Experiment ID: relative_time_lsd2_20261016
- Status: completed
- Type: analysis
- Exit Code: 0
- Working Directory (VM): {execution['working_directory']}
- LSD2 process duration: {execution['elapsed_seconds']:.6f} s；不含环境准备与结果整理。

实际命令：

```bash
{execution['command_shell']}
```
'''
    (RUN / '结果说明.md').write_text(report, encoding='utf-8')
    manifest = {str(p.relative_to(RUN)).replace('\\', '/'): sha256(p)
                for subdir in ['input', 'raw', 'results', 'figures', 'scripts', 'attempts']
                for p in sorted((RUN / subdir).rglob('*')) if p.is_file() and '__pycache__' not in p.parts}
    manifest['结果说明.md'] = sha256(RUN / '结果说明.md')
    (RUN / 'SHA256_manifest.json').write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    print(json.dumps(qc, ensure_ascii=False, indent=2))


if __name__ == '__main__':
    main()
