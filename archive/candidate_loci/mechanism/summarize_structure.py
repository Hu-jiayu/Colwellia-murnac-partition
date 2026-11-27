"""Describe partition, co-occurrence modules, and independently observed order."""
from pathlib import Path
from collections import defaultdict,Counter
import csv,json
R=Path(__file__).resolve().parents[1]
def read(p):return list(csv.DictReader(p.open(),delimiter='\t'))
def write(p,rows):
    with p.open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
genes=read(R/'input/gene_coordinates_families.tsv');bygene={x['gene']:x for x in genes};groups=defaultdict(list)
for x in genes:groups[x['tree_tip']].append(x)
tipgen={t:r[0]['genus'] for t,r in groups.items()};genera=sorted(set(tipgen.values()));ng=Counter(tipgen.values())
famgen=defaultdict(set)
for x in genes:famgen[x['family']].add(x['tree_tip'])
partition={}
for p in ['persistent','shell','cloud']:
    for family in (R/f'ppanggolin_exports/partitions/{p}.txt').read_text().split():partition[family]=p
assert set(partition)==set(famgen) and len(partition)==28898
subpart={}
for p in ['S1','S2','S3']:
    for family in (R/f'ppanggolin_exports/partitions/{p}.txt').read_text().split():subpart[family]=p
inventory=[]
for family,tips in sorted(famgen.items()):
    cnt=Counter(tipgen[t] for t in tips);dominant=max(genera,key=lambda g:cnt[g]);n=len(tips)
    x=dict(family=family,partition=partition[family],shell_subpartition=subpart.get(family,''),n_genomes=n,manuscript_accessory_lt95=n<=107,dominant_genus=dominant,dominant_genome_occurrence_fraction=cnt[dominant]/n)
    for g in genera:x[g+'_n']=cnt[g];x[g+'_prevalence']=cnt[g]/ng[g]
    inventory.append(x)
write(R/'results/family_partition_genus_inventory.tsv',inventory)
summary=[]
for scope in ['all_families','manuscript_accessory_lt95']:
    for p in ['persistent','shell','cloud']:
        rr=[x for x in inventory if x['partition']==p and (scope=='all_families' or x['manuscript_accessory_lt95'])]
        summary.append(dict(scope=scope,partition=p,n_families=len(rr),n_genus_concentrated_ge80pct=sum(x['dominant_genome_occurrence_fraction']>=.8 for x in rr)))
write(R/'results/partition_summary.tsv',summary)
modules=defaultdict(set)
for x in read(R/'ppanggolin_exports/functional_modules.tsv'):modules[x['module_id']].add(x['family_id'])
fammods=defaultdict(list)
for m,ff in modules.items():
    for f in ff:fammods[f].append(m)
mg=defaultdict(list)
for x in genes:
    for m in fammods[x['family']]:mg[(m,x['tree_tip'])].append(x)
module_detail=[]
for (m,t),rr in sorted(mg.items()):
    present={x['family'] for x in rr};bycontig=defaultdict(list)
    for x in rr:bycontig[x['contig']].append(x)
    longest=0
    for cr in bycontig.values():
        ordered=sorted(cr,key=lambda x:int(x['contig_gene_index']));run=[]
        for x in ordered:
            if run and int(x['contig_gene_index'])!=int(run[-1]['contig_gene_index'])+1:run=[]
            run.append(x);longest=max(longest,len({z['family'] for z in run}))
    module_detail.append(dict(module=m,tree_tip=t,genus=tipgen[t],n_module_families=len(modules[m]),n_present_families=len(present),completion=len(present)/len(modules[m]),n_host_contigs=len(bycontig),max_families_on_one_contig=max(len({x['family'] for x in cr}) for cr in bycontig.values()),longest_consecutive_distinct_module_families=longest,has_strict_3family_block=longest>=3))
write(R/'results/modules_physical_layout_per_genome.tsv',module_detail)
module_summary=[]
for m,ff in sorted(modules.items()):
    rr=[x for x in module_detail if x['module']==m]
    x=dict(module=m,n_families=len(ff),families=';'.join(sorted(ff)),n_genomes_any=len(rr),n_genomes_complete=sum(x['completion']==1 for x in rr),n_genomes_strict_3family_block=sum(x['has_strict_3family_block'] for x in rr))
    for g in genera:
        x[g+'_complete_n']=sum(z['genus']==g and z['completion']==1 for z in rr)
        x[g+'_strict_3family_block_n']=sum(z['genus']==g and z['has_strict_3family_block'] for z in rr)
    module_summary.append(x)
write(R/'results/modules_genus_and_physical_summary.tsv',module_summary)
coverage=[]
for label in ['all113','ANI95','ANI99']:
    out=R/'results' if label=='all113' else R/'results'/label
    blocks=read(out/'conserved_accessory_blocks_min3CDS.tsv');blockgenes=defaultdict(set)
    for b in blocks:blockgenes[b['tree_tip']].update(b['genes'].split(';'))
    if label=='all113':tt=set(groups)
    else:tt={x['tree_tip'] for x in read(R/f'input/{label}_existing_members.tsv') if x['is_quality_representative'].upper()=='TRUE'}
    for g in genera:
        tips={t for t in tt if tipgen[t]==g};acc=[x for x in genes if x['tree_tip'] in tips and len(famgen[x['family']])<=107]
        covered=set().union(*(blockgenes[t] for t in tips))
        coverage.append(dict(scope=label,genus=g,n_genomes=len(tips),n_genomes_with_blocks=sum(bool(blockgenes[t]) for t in tips),block_occurrences=sum(b['tree_tip'] in tips for b in blocks),accessory_CDS=len(acc),accessory_CDS_in_blocks=len(covered),fraction_accessory_CDS_in_blocks=len(covered)/len(acc)))
write(R/'results/block_coverage_by_genus_and_ANI.tsv',coverage)
target_fams={'MurQ':'cluster_001634','AmgK':'cluster_002170','MurU':'cluster_002149','MupP':'cluster_002550','cphA':'cluster_004592','cyanophycinase':'cluster_005148'}
write(R/'results/target_family_partitions.tsv',[dict(target=k,**next(x for x in inventory if x['family']==v),PPanGGOLiN_modules=';'.join(sorted(fammods[v]))) for k,v in target_fams.items()])
print(json.dumps(dict(partition_summary=summary,cooccurrence_modules=len(modules),modules_with_3family_blocks_anywhere=sum(x['n_genomes_strict_3family_block']>0 for x in module_summary),block_coverage=coverage),indent=2))
