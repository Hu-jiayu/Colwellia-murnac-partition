"""Summarize immutable PopCOGenT outputs; preserve the original thresholds."""
from pathlib import Path
from collections import Counter, defaultdict
import csv, hashlib, itertools, json, math, statistics, shutil
import xml.etree.ElementTree as ET
ROOT=Path(__file__).resolve().parent
OUT=ROOT/'analysis'; OUT.mkdir(exist_ok=True)
CONTEXT=ROOT/'provenance/context_tables'; CONTEXT.mkdir(exist_ok=True)
GENERA=['Cognaticolwellia','Colwellia','Colwellia_A','Pseudocolwellia']
def rows(path):
    with path.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f,delimiter='\t'))
def write_table(name,data,fields=None):
    if fields is None:fields=list(data[0])
    for ext,sep,enc in [('.tsv','\t','utf-8'),('.csv',',','utf-8-sig')]:
        with (OUT/(name+ext)).open('w',encoding=enc,newline='') as f:
            w=csv.DictWriter(f,fieldnames=fields,delimiter=sep);w.writeheader();w.writerows(data)
for name in ['S7b_ANI95_members.tsv','S7c_ANI99_members.tsv','S3_34_cyanophycin_loci.tsv']:
    assert (CONTEXT/name).is_file(), 'Missing archived context table: '+name
metadata=rows(ROOT/'original/genome_metadata_and_checksums.tsv')
meta={r['tree_tip']:r for r in metadata}
assert len(meta)==len(metadata)==113
assert Counter(r['env_class_master'] for r in metadata)=={'cold':65,'temperate':48}
master={r['tree_tip']:r for r in rows(ROOT/'provenance/S1_genome_master_65cold_48temperate.tsv')}
assert set(master)==set(meta)
for a in meta:
    assert meta[a]['genus']==master[a]['genus']
    assert meta[a]['env_class_master']==master[a]['env_class_master']
carriers={r['tree_tip'] for r in rows(CONTEXT/'S3_34_cyanophycin_loci.tsv')}
ani95={r['tree_tip']:r['cluster_id'] for r in rows(CONTEXT/'S7b_ANI95_members.tsv')}
ani99={r['tree_tip']:r['cluster_id'] for r in rows(CONTEXT/'S7c_ANI99_members.tsv')}
assert set(ani95)==set(ani99)==set(meta)
assert len(carriers)==34
clusters=rows(next((ROOT/'original/results').glob('*.cluster.tab.txt')))
cluster_by_id={r['Strain']:r for r in clusters}
assert set(cluster_by_id)==set(meta) and len(clusters)==113
members=defaultdict(list)
for r in clusters:members[r['Cluster_ID']].append(r['Strain'])
ns={'g':'http://graphml.graphdrawing.org/xmlns'}
tree=ET.parse(next((ROOT/'original/results').glob('*.graphml')));graph=tree.getroot()
assert {n.attrib['id'] for n in graph.findall('.//g:node',ns)}==set(meta),'Unexpected clonal node collapse'
edges={};loops={}
for e in graph.findall('.//g:edge',ns):
    a,b=e.attrib['source'],e.attrib['target'];w=float(e.find('g:data',ns).text)
    if a==b:
        assert w==0;loops[a]=w
    else:
        key=tuple(sorted((a,b)));assert key not in edges;edges[key]=w
threshold_file=ROOT/'provenance/pairwise_upstream_threshold_audit.tsv'
assert hashlib.sha256(threshold_file.read_bytes()).hexdigest()=='177fc6217afd263801b878d243366c21637f5bfe959d46b0c3f00c57ca76e2d6'
thresholds={tuple(sorted((r['Strain 1'],r['Strain 2']))):r for r in rows(threshold_file)}
raw=rows(ROOT/'original/results/popcogent.length_bias.txt')
expected=set(itertools.combinations(sorted(meta),2))
assert len(raw)==6328 and set(thresholds)==expected
all_pairs=[];seen=set()
for r in raw:
    a,b=r['Strain 1'],r['Strain 2'];key=tuple(sorted((a,b)))
    assert key not in seen;seen.add(key)
    score,low,high=(float(r[k]) for k in ['Observed SSD','SSD 95 CI low','SSD 95 CI high'])
    aligned=int(r['Alignment size']);sa,sb=int(r['Genome 1 size']),int(r['Genome 2 size'])
    assert all(math.isfinite(x) for x in [score,low,high,float(r['Initial divergence'])])
    assert low<=high and aligned>0
    assert int(meta[a]['total_bp'])==sa and int(meta[b]['total_bp'])==sb
    cutoff=float(thresholds[key]['negative_selection_cutoff']);passed=low>cutoff
    assert passed==(thresholds[key]['passes_upstream_cutoff'].lower()=='true')
    assert passed==(key in edges)
    if passed:assert math.isclose(score,edges[key],rel_tol=1e-10)
    all_pairs.append(dict(r,genus_1=meta[a]['genus'],genus_2=meta[b]['genus'],source_1=meta[a]['env_class_master'],source_2=meta[b]['env_class_master'],within_genus=meta[a]['genus']==meta[b]['genus'],negative_selection_cutoff=cutoff,passes_upstream_cutoff=passed,SSD_lower_over_cutoff=low/cutoff,retained_alignment_over_genome1=aligned/sa,retained_alignment_over_genome2=aligned/sb,retained_alignment_over_larger_genome=aligned/max(sa,sb),same_ANI95_cluster=ani95[a]==ani95[b],same_ANI99_cluster=ani99[a]==ani99[b],popcogent_cluster_1=cluster_by_id[a]['Cluster_ID'],popcogent_cluster_2=cluster_by_id[b]['Cluster_ID'],cph_pair_carrier_1=a in carriers,cph_pair_carrier_2=b in carriers))
assert seen==expected
write_table('01_all_6328_pairs_annotated',all_pairs)
positive=[r for r in all_pairs if r['passes_upstream_cutoff']]
write_table('02_detected_nonself_edges',positive)
cross=[r for r in all_pairs if not r['within_genus']];within=[r for r in all_pairs if r['within_genus']]
write_table('03_cross_genus_top20_by_threshold_ratio',sorted(cross,key=lambda r:r['SSD_lower_over_cutoff'],reverse=True)[:20])
genus_pairs=[]
for i,g1 in enumerate(GENERA):
    for g2 in GENERA[i:]:
        subset=[r for r in all_pairs if sorted([r['genus_1'],r['genus_2']])==sorted([g1,g2])]
        coverage=[r['retained_alignment_over_larger_genome'] for r in subset]
        genus_pairs.append({'genus_1':g1,'genus_2':g2,'compared_pairs':len(subset),'detected_nonself_edges':sum(r['passes_upstream_cutoff'] for r in subset),'descriptive_edge_fraction':sum(r['passes_upstream_cutoff'] for r in subset)/len(subset),'retained_alignment_ratio_min':min(coverage),'retained_alignment_ratio_median':statistics.median(coverage),'retained_alignment_ratio_max':max(coverage),'retained_alignment_bp_median':statistics.median(int(r['Alignment size']) for r in subset),'initial_divergence_median':statistics.median(float(r['Initial divergence']) for r in subset),'max_SSD_lower_over_cutoff':max(r['SSD_lower_over_cutoff'] for r in subset)})
write_table('04_genus_pair_summary',genus_pairs)
adj={a:set() for a in meta}
for a,b in edges:adj[a].add(b);adj[b].add(a)
components=[];unseen=set(meta)
while unseen:
    todo=[min(unseen)];found=set()
    while todo:
        a=todo.pop()
        if a in found:continue
        found.add(a);todo.extend(adj[a]-found)
    unseen-=found;components.append(frozenset(found))
assert set(components)=={frozenset(v) for v in members.values()}
assert set(loops)=={a for a in meta if not adj[a]}
genome_out=[]
for a in sorted(meta):
    group=members[cluster_by_id[a]['Cluster_ID']]
    genome_out.append(dict(meta[a],**cluster_by_id[a],population_size=len(group),nonself_degree=len(adj[a]),singleton=len(group)==1,ANI95_cluster=ani95[a],ANI99_cluster=ani99[a],cyanophycin_pair=a in carriers))
write_table('05_113_genomes_population_and_metadata',genome_out)
population_out=[]
for cid,group in sorted(members.items(),key=lambda kv:tuple(int(x) for x in kv[0].split('.'))):
    genera=Counter(meta[a]['genus'] for a in group);sources=Counter(meta[a]['env_class_master'] for a in group)
    population_out.append({'Cluster_ID':cid,'n_genomes':len(group),'genera':';'.join(sorted(genera)),'n_genera':len(genera),'cold':sources['cold'],'temperate':sources['temperate'],'mixed_source':len(sources)>1,'cyanophycin_pair_carriers':sum(a in carriers for a in group),'ANI95_clusters':len({ani95[a] for a in group}),'genomes':';'.join(sorted(group))})
write_table('06_population_units',population_out)
genus_out=[]
for genus in GENERA:
    ids={a for a in meta if meta[a]['genus']==genus};cids={cluster_by_id[a]['Cluster_ID'] for a in ids};single=sum(not adj[a] for a in ids)
    genus_out.append({'genus':genus,'genomes':len(ids),'population_units':len(cids),'multigenome_population_units':sum(len(members[c])>1 for c in cids),'genomes_in_multigenome_units':len(ids)-single,'singleton_genomes':single,'detected_within_genus_edges':sum(a in ids and b in ids for a,b in edges),'within_genus_comparisons':len(ids)*(len(ids)-1)//2,'cold':sum(meta[a]['env_class_master']=='cold' for a in ids),'temperate':sum(meta[a]['env_class_master']=='temperate' for a in ids)})
write_table('07_genus_summary',genus_out)
# Annotate a separate copy of the network, excluding zero self loops.
tag='{'+ns['g']+'}'
node_fields={'genus':'string','source':'string','population':'string','population_size':'int','nonself_degree':'int','cyanophycin_pair':'boolean'}
for k,t in node_fields.items():graph.insert(0,ET.Element(tag+'key',{'id':'node_'+k,'for':'node','attr.name':k,'attr.type':t}))
for node in graph.findall('.//g:node',ns):
    a=node.attrib['id'];cid=cluster_by_id[a]['Cluster_ID']
    vals={'genus':meta[a]['genus'],'source':meta[a]['env_class_master'],'population':cid,'population_size':len(members[cid]),'nonself_degree':len(adj[a]),'cyanophycin_pair':str(a in carriers).lower()}
    for k,v in vals.items():ET.SubElement(node,tag+'data',{'key':'node_'+k}).text=str(v)
for parent in graph.findall('.//g:graph',ns):
    for e in list(parent.findall('g:edge',ns)):
        if e.attrib['source']==e.attrib['target']:parent.remove(e)
tree.write(OUT/'08_network_annotated_no_self_loops.graphml',encoding='utf-8',xml_declaration=True)
summary={'date':'2026-10-19','verification_status':'ANALYZED','scope':'Output integrity and cutoff/network agreement verified; alignments and bootstrap SSDs not independently rerun.','genomes':113,'cold':65,'temperate':48,'pairs':len(all_pairs),'within_genus_pairs':len(within),'cross_genus_pairs':len(cross),'raw_graph_edges':len(edges)+len(loops),'zero_weight_self_loops':len(loops),'detected_nonself_edges':len(positive),'detected_cross_genus_edges':sum(r['passes_upstream_cutoff'] for r in cross),'population_units':len(members),'multigenome_population_units':sum(len(v)>1 for v in members.values()),'singleton_units':len(loops),'genomes_in_multigenome_units':sum(len(v) for v in members.values() if len(v)>1),'population_size_distribution':dict(sorted(Counter(len(v) for v in members.values()).items())),'cross_genus_population_units':sum(r['n_genera']>1 for r in population_out),'mixed_cold_temperate_population_units':sum(r['mixed_source'] for r in population_out),'detected_cross_source_edges':sum(r['source_1']!=r['source_2'] for r in positive),'positive_edges_crossing_ANI95_clusters':sum(not r['same_ANI95_cluster'] for r in positive),'positive_edges_crossing_ANI99_clusters':sum(not r['same_ANI99_cluster'] for r in positive),'cross_genus_median_retained_alignment_ratio':statistics.median(r['retained_alignment_over_larger_genome'] for r in cross),'within_genus_median_retained_alignment_ratio':statistics.median(r['retained_alignment_over_larger_genome'] for r in within),'positive_edges_median_retained_alignment_ratio':statistics.median(r['retained_alignment_over_larger_genome'] for r in positive),'cross_genus_max_lower_over_cutoff':max(r['SSD_lower_over_cutoff'] for r in cross),'all_ratios_greater_than_one_count':sum(r['retained_alignment_over_larger_genome']>1 for r in all_pairs),'genus_summary':genus_out,'genus_pair_summary':genus_pairs,'important_method_notes':['71 zero-weight self loops are placeholders for isolates, not transfers.','Original headers say SSD 95 CI, but pinned implementation uses bootstrap percentiles 0.5 and 99.5 (nominal central 99%) with 200 resamples.','Original cutoff reproduced with statsmodels 0.8.0 exactly matches all 57 nonself graph edges.','Retained-alignment/genome-size ratios include upstream separator characters; they are not exact unique-base coverage fractions.','Pairs share genomes; descriptive fractions are not independent replicate tests or gene-flow rates.','Non-detection is not proof of absence of recent or historical exchange.','Source labels describe sampling provenance, not growth temperature.']}
(OUT/'summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
print(json.dumps(summary,ensure_ascii=False,indent=2))

