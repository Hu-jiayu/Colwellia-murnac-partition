# Packaging adaptation 2026-11-20: relative paths, v27 S1a, missing-value equivalence for comparison.
# Historical model inputs remain unchanged; blank/NA is normalized only when comparing metadata.
from pathlib import Path
import csv, json, itertools, collections,math,re
import numpy as np

def fisher_exact(tab):
 a,b=tab[0];c,d=tab[1];n=a+b+c+d;row=a+b;col=a+c
 def prob(x):return math.comb(col,x)*math.comb(n-col,row-x)/math.comb(n,row)
 observed=prob(a)
 p=sum(prob(x) for x in range(max(0,row-(n-col)),min(row,col)+1) if prob(x)<=observed*(1+1e-12))
 return (a*d/(b*c) if b*c else float('inf')),p

def tree_paths(path):
 tokens=re.findall(r'[(),:;]|[^\s(),:;]+',path.read_text());pos=0;serial=0;paths={}
 def parse():
  nonlocal pos,serial
  serial+=1;node=serial;children=[];label='';length=0.
  if tokens[pos]=='(':
   pos+=1;children.append(parse())
   while tokens[pos]==',':pos+=1;children.append(parse())
   assert tokens[pos]==')';pos+=1
  if tokens[pos] not in [',',')',':',';']:label=tokens[pos];pos+=1
  if tokens[pos]==':':pos+=1;length=float(tokens[pos]);pos+=1
  return node,label,length,children
 def walk(record,anc,depth):
  node,label,length,children=record;depth+=length;anc=anc+[(node,depth)]
  if not children:paths[label]=anc
  for child in children:walk(child,anc,depth)
 walk(parse(),[],0.)
 def distance(a,b):
  shared=0.
  for x,y in zip(paths[a],paths[b]):
   if x[0]!=y[0]:break
   shared=x[1]
  return paths[a][-1][1]+paths[b][-1][1]-2*shared
 return distance

root=Path(__file__).resolve().parents[1]
base=root/'data/inputs'
study=base/'ani'
def read(path):return list(csv.DictReader(path.open(),delimiter='\t'))
matrix=read(root/'data/manuscript/S1a_Genome_matrix.tsv')
meta={x['accession']:x for x in matrix}
ani={}
with (base/'ani_result.txt').open() as f:
 for line in f:
  a,b,v,m,t=line.split();a=Path(a).name.removesuffix('.fna');b=Path(b).name.removesuffix('.fna')
  if a!=b: ani[a,b]=(float(v),float(m)/float(t))
members=[];summaries=[]
archived=read(study/'Table_S8g_seaice_ANI_derep.tsv')
for threshold,suffix in [(95,'d'),(99,'e')]:
 parent={a:a for a in meta}
 def find(a):
  while parent[a]!=a:
   parent[a]=parent[parent[a]];a=parent[a]
  return a
 for (a,b),(v,af) in ani.items():
  if a>=b or (b,a) not in ani: continue
  v2,af2=ani[b,a]
  if (v+v2)/2>=threshold and min(af,af2)>=.65:parent[find(a)]=find(b)
 groups=collections.defaultdict(list)
 for a in meta:groups[find(a)].append(a)
 old=read(study/f'Table_S7{suffix}_cluster_members_ANI{threshold}.tsv')
 oldgroups=collections.defaultdict(list)
 for row in old:oldgroups[row['cluster_id']].append(row['tree_tip'])
 assert {frozenset(x) for x in groups.values()}=={frozenset(x) for x in oldgroups.values()}
 reps={}
 for cid,ids in oldgroups.items():
  rep=sorted(ids,key=lambda a:(-float(meta[a]['completeness']),float(meta[a]['contamination']),a))[0]
  assert next(x['tree_tip'] for x in old if x['cluster_id']==cid and x['is_quality_representative']=='TRUE')==rep
  mixed=len({meta[a]['sea_ice_contrast'] for a in ids})>1
  reps[rep]=mixed
  for a in sorted(ids):members.append(dict(threshold=threshold,cluster_id=cid,accession=a,genus=meta[a]['genus'],sea_ice_contrast=meta[a]['sea_ice_contrast'],cyanophycin_pair=meta[a]['cyanophycin_pair'],is_quality_representative=a==rep,mixed_sea_ice_cluster=mixed))
 assert len(reps)=={95:76,99:104}[threshold]
 for oldrow in [x for x in archived if int(x['threshold'])==threshold]:
  subset=[meta[a] for a,mixed in reps.items() if meta[a]['genus']==oldrow['genus'] and not (oldrow['drop_mixed_contrast']=='TRUE' and mixed)]
  sea=[x for x in subset if x['sea_ice_contrast']=='sea_ice'];non=[x for x in subset if x['sea_ice_contrast']=='non_sea_ice']
  a=sum(int(x['cyanophycin_pair']) for x in sea);c=sum(int(x['cyanophycin_pair']) for x in non)
  counts=[a,len(sea),c,len(non)]
  assert counts==[int(oldrow[k]) for k in ['sea_pos','sea_n','non_pos','non_n']]
  odds,p=fisher_exact([[a,len(sea)-a],[c,len(non)-c]])
  assert np.isclose(p,float(oldrow['fisher_p']))
  assert np.isclose(odds,float(oldrow['sample_or']))
  summaries.append(oldrow)

validation=base/'validation'
data=read(validation/'master113_verified.tsv')
models=read(validation/'gene_flow_phylogenetic_distance_control.tsv')
features=list(dict.fromkeys(x['feature'] for x in models))
for row in data:
 for c in ['bioproject','ANI95_cluster',*features]:
  actual,expected=row[c],meta[row['accession']][c]
  assert actual==expected or (c=='bioproject' and actual in ('','NA') and expected in ('','NA')), (row['accession'],c,actual,expected)
idx={x['accession']:i for i,x in enumerate(data)}
pairs=[p for p in read(validation/'popcogent_pairs.tsv') if p['same_ANI95_cluster'].lower()=='true']
aa=np.array([idx[p['Strain 1']] for p in pairs]);bb=np.array([idx[p['Strain 2']] for p in pairs])
assert len(pairs)==86
tree_distance=tree_paths(validation/'species_tree.nwk')
edge=np.array([p['passes_upstream_cutoff'].lower()=='true' for p in pairs],float)
cl=[data[i]['ANI95_cluster'] for i in aa]
Z=np.array([[c==k for k in sorted(set(cl))] for c in cl],float)
dist=np.array([tree_distance(p['Strain 1'],p['Strain 2']) for p in pairs])
same=np.array([data[i]['bioproject']==data[j]['bioproject'] for i,j in zip(aa,bb)],float)
Z=np.column_stack([Z,dist,same]);resid=edge-Z@np.linalg.pinv(Z)@edge;den=resid@resid
for row in models:
 y=np.array([int(x[row['feature']]) for x in data]);blocks=collections.defaultdict(list)
 for i,x in enumerate(data):blocks[tuple(x[k] for k in row['restriction'].split('+'))].append(i)
 vary=[g for g in blocks.values() if len(set(y[g]))>1]
 choices=[list(itertools.combinations(g,int(y[g].sum()))) for g in vary]
 def stat(z):return float(resid@(z[aa]==z[bb]).astype(float)/den)
 obs=stat(y);null=[]
 for assignments in itertools.product(*choices):
  yp=y.copy()
  for g,chosen in zip(vary,assignments):yp[g]=0;yp[list(chosen)]=1
  null.append(stat(yp))
 assert len(null)==int(row['possible_assignments'])
 assert np.isclose(obs,float(row['observed']),atol=1e-9)
 if row['p_one_sided']:
  p=float(np.mean(np.array(null)>=obs-1e-10));assert np.isclose(p,float(row['p_one_sided']))
 else:assert len(np.unique(np.round(null,10)))==1

out=root/'verification'
out.mkdir(exist_ok=True)
with (out/'ANI_cluster_members_verified.tsv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(members[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(members)
print('VERIFIED: raw FastANI graph partitions, 76/104 representatives, all 8 archived sensitivity rows against current sea-ice calls.')
print('VERIFIED: all 30 model rows against matched inputs and exact label assignments; 15 testable comparisons.')
print('Focal results:',[(x['feature'],x['restriction'],x['p_one_sided'],x['q_BH_testable'],x['status']) for x in models if x['feature'] in ['IBP_direct_PF11999','cyanophycin_pair','nosZ_candidate_domain_supported']])
