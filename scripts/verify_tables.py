"""Check v27 data counts, Fisher tests, BH scopes and project sensitivity.
New packaging verification; does not refit phylogenetic regression or rerun annotation.
"""
from pathlib import Path
import csv,math,json,collections,hashlib
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'verification';OUT.mkdir(exist_ok=True)
def read(name):
 with (ROOT/'data/manuscript'/name).open() as f:return list(csv.DictReader(f,delimiter='\t'))
def close(a,b):return math.isclose(float(a),float(b),rel_tol=1e-8,abs_tol=1e-12)
def bh(rows,pcol,qcol,n):
 valid=[r for r in rows if r[pcol] not in ('','NA','nan')];assert len(valid)==n
 order=sorted(range(n),key=lambda i:float(valid[i][pcol]));best=1.
 for rank in range(n,0,-1):
  i=order[rank-1];best=min(best,float(valid[i][pcol])*n/rank)
  assert close(best,valid[i][qcol]),(pcol,i,best,valid[i][qcol])
 return n
def fisher(a,b,c,d):
 n=a+b+c+d;row=a+b;col=a+c
 def prob(x):return math.comb(col,x)*math.comb(n-col,row-x)/math.comb(n,row)
 observed=prob(a)
 return sum(prob(x) for x in range(max(0,row-(n-col)),min(row,col)+1) if prob(x)<=observed*(1+1e-12))
meta=read('S1a_Genome_matrix.tsv');assert len(meta)==113
assert len({r['accession'] for r in meta})==113
assert dict(collections.Counter(r['genus'] for r in meta))==dict(Cognaticolwellia=34,Colwellia=52,Colwellia_A=16,Pseudocolwellia=11)
assert collections.Counter(r['env_class_master'] for r in meta)=={'cold':66,'temperate':47}
sea=[r for r in meta if r['sea_ice_contrast']=='sea_ice'];assert len(sea)==26
assert sum(int(r['cyanophycin_pair']) for r in meta)==34
assert sum(int(r['IBP_direct_PF11999']) for r in meta)==25
assert sum(int(r['IBP_direct_copy_count']) for r in meta)==75
main=read('Table1.tsv');assert len(main)==113
byid={r['accession']:r for r in meta}
for r in main:
 m=byid[r['genome']]
 assert r['genus']==m['genus'] and r['env_class']==m['env_class_master']
 assert r['analysis_bioproject']==m['bioproject'],r['genome']
assert sum(r['OGT'] not in ('','NA') for r in main)==19
routes=read('S1b_MurNAc_calls.tsv');assert len(routes)==113
for r in routes:
 murq=int(r['MurQ_cluster_001634'])>0
 salvage=int(r['selected_MupP_AmgK_MurU_joint'])>0
 assert murq != salvage
 assert murq==(r['genus']=='Colwellia')
assert sum(int(r['selected_MupP_AmgK_MurU_joint'])>0 for r in routes)==61
ibp=read('S1e_IBP_families.tsv');assert len(ibp)==25
assert len([c for c in ibp[0] if c.startswith('cluster_')])==9
f=read('S2a_Fisher_tests.tsv')
for r in f:
 group=meta if r['genus']=='all113' else [x for x in meta if x['genus']==r['genus']]
 s=[x for x in group if x['sea_ice_contrast']=='sea_ice'];n=[x for x in group if x['sea_ice_contrast']=='non_sea_ice']
 a=sum(int(x[r['feature']]) for x in s);c=sum(int(x[r['feature']]) for x in n)
 assert [a,len(s),c,len(n)]==[int(r[k]) for k in ['sea_positive','sea_total','nonsea_positive','nonsea_total']]
 if r['status']=='TESTED':assert close(fisher(a,len(s)-a,c,len(n)-c),r['p'])
scopes={}
scopes['S2a_Fisher']=bh(f,'p','q_BH_testable',13)
scopes['S2b_phyloglm']=bh(read('S2b_Phylogenetic_models.tsv'),'p_wald','q_BH_two_phyloglm',2)
scopes['S2d_ANI']=bh(read('S2d_ANI_sensitivity.tsv'),'fisher_p','q_BH_eight_sensitivity_comparisons',8)
scopes['S2f_concordance']=bh(read('S2f_Candidate_concordance.tsv'),'p_one_sided','q_BH_testable',15)
project=read('S2c_Project_sensitivity.tsv')
for r in project:
 g=[x for x in meta if x['genus']==r['genus']];removed=[x for x in g if x['bioproject']==r['bioproject']];kept=[x for x in g if x['bioproject']!=r['bioproject']]
 s=[x for x in kept if x['sea_ice_contrast']=='sea_ice'];n=[x for x in kept if x['sea_ice_contrast']=='non_sea_ice']
 assert len(removed)==int(r['n_removed'])
 assert [sum(int(x['cyanophycin_pair']) for x in s),len(s),sum(int(x['cyanophycin_pair']) for x in n),len(n)]==[int(r[k]) for k in ['sea_pos','sea_n','non_pos','non_n']]
kept=[r for r in meta if r['bioproject']!='PRJNA420923'];s=[r for r in kept if r['sea_ice_contrast']=='sea_ice'];n=[r for r in kept if r['sea_ice_contrast']=='non_sea_ice']
assert [len(s),len(n),len(set(r['bioproject'] for r in s)),sum(int(r['cyanophycin_pair']) for r in s),sum(int(r['cyanophycin_pair']) for r in n)]==[6,86,5,4,12]
pop=[r for r in meta if int(r['population_size'])>1]
assert len(pop)==42 and len(set(r['display_population'] for r in pop))==14
# Every shipped original retains its original bytes.
with (ROOT/'provenance/source_manifest.tsv').open() as handle:
 sources=list(csv.DictReader(handle,delimiter='\t'))
for r in sources:assert hashlib.sha256((ROOT/r['package_path']).read_bytes()).hexdigest()==r['sha256'],r['package_path']
result={'status':'PASS','genomes':113,'sea_ice':26,'OGT_records':19,'route_configurations':[52,61],'cphAB':34,'IBP_genomes':25,'IBP_proteins':75,'IBP_families':9,'populations':14,'population_members':42,'BH_comparison_counts':scopes,'project_rows_checked':len(project),'after_PRJNA420923_exclusion':{'sea_ice':6,'other':86,'sea_ice_projects':5,'cphAB_sea_ice':4,'cphAB_other':12},'unchanged_source_files':len(sources),'limits':'No external annotation, phyloglm, PopCOGenT or reconciliation rerun.'}
(OUT/'table_checks.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
