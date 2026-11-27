from pathlib import Path
import pandas as pd,numpy as np,json,itertools
from scipy.stats import fisher_exact,hypergeom
from Bio import Phylo
R=Path('/home/hjy/projects/colwellia_reconciliation/results/function_validation_20261020')
d=pd.read_csv(R/'results/master113_verified.tsv',sep='\t',keep_default_na=False)
d['bioproject']=d['bioproject'].where(d['bioproject']!='','UNRESOLVED:'+d.accession)
d['seaice']=pd.to_numeric(d.seaice,errors='coerce')
primary=['IBP_direct_PF11999','cyanophycin_pair','BtuD_selected_domain_supported','CntI_selected_domain_supported']
extra=['BtuD_keyword_ABC_supported','CntI_keyword_EamA_supported','nifHDK_candidate','nasA_candidate_domain_supported','narGHI_candidate','napAB_candidate','nirBD_candidate','norBC_candidate','nirK_candidate_domain_supported','nirS_candidate_domain_supported','nosZ_candidate_domain_supported']
F=primary+extra
rng=np.random.default_rng(20261021)
def bh(ps):
 p=np.array(ps,float);q=np.full(len(p),np.nan);ok=np.isfinite(p);a=p[ok];ix=np.argsort(a)
 if len(ix):
  zz=np.minimum.accumulate((a[ix]*len(a)/np.arange(1,len(a)+1))[::-1])[::-1];v=np.empty(len(a));v[ix]=np.minimum(zz,1);q[ok]=v
 return q
def save(name,rows,p=None):
 o=pd.DataFrame(rows)
 if p:o['q_BH_testable']=bh(o[p])
 o.to_csv(R/'results'/name,sep='\t',index=False)
 return o
# Exact two-sided conditional test using convolution of hypergeometric probabilities.
rows=[]
for f in F:
 for strata in [['genus','bioproject'],['genus','ANI95_cluster'],['genus','bioproject','ANI95_cluster']]:
  distribution={0:1.};observed=0;expected=0.;nblocks=0;ng=0
  for _,s in d[d.seaice.notna()].groupby(strata):
   n=len(s);r=int(s.seaice.sum());c=int(s[f].sum());a=int(s.loc[s.seaice==1,f].sum())
   if not (0<r<n and 0<c<n):continue
   nblocks+=1;ng+=n;observed+=a;expected+=r*c/n
   lo=max(0,r+c-n);hi=min(r,c);new={}
   for k,v in distribution.items():
    for u in range(lo,hi+1):new[k+u]=new.get(k+u,0)+v*hypergeom.pmf(u,n,c,r)
   distribution=new
  p=sum(v for k,v in distribution.items() if abs(k-expected)>=abs(observed-expected)-1e-10) if nblocks else np.nan
  rows.append(dict(feature=f,strata='+'.join(strata),informative_strata=nblocks,informative_genomes=ng,observed_positive_seaice=observed,expected=expected,p_exact_two_sided=p,
    status='EXACT_CONDITIONAL' if nblocks else 'NOT_IDENTIFIABLE'))
save('seaice_exact_conditioned.tsv',rows,'p_exact_two_sided')
# Explicit continuous tree-distance adjustment for gene-flow comparisons.
tr=Phylo.read(R/'input/species_tree.nwk','newick');idx={a:i for i,a in enumerate(d.accession)}
p=pd.read_csv(R/'input/popcogent_pairs.tsv',sep='\t');p=p[p.same_ANI95_cluster.astype(str).str.lower()=='true'].copy()
aa=np.array([idx[x] for x in p['Strain 1']]);bb=np.array([idx[x] for x in p['Strain 2']])
edge=p.passes_upstream_cutoff.astype(str).str.lower().eq('true').to_numpy().astype(float)
distance=np.array([tr.distance(x,y) for x,y in zip(p['Strain 1'],p['Strain 2'])])
cluster=d.iloc[aa].ANI95_cluster.to_numpy()
Z=pd.get_dummies(cluster).to_numpy(float)
same_project=(d.iloc[aa].bioproject.to_numpy()==d.iloc[bb].bioproject.to_numpy()).astype(float)
Z=np.column_stack([Z,distance,same_project])
resid=edge-Z@np.linalg.pinv(Z)@edge;den=resid@resid
populations=[s.index.to_numpy() for _,s in d[d.population_size>1].groupby('display_population')]
rows=[]
for f in F:
 y=d[f].to_numpy(int)
 for restrictions in [['ANI95_cluster'],['ANI95_cluster','bioproject']]:
  blocks=[s.index.to_numpy() for _,s in d.groupby(restrictions)]
  vary=[g for g in blocks if len(set(y[g]))>1]
  # Exact binary permutations whenever the finite assignment space is small.
  choices=[[np.array(c,int) for c in itertools.combinations(g,int(y[g].sum()))] for g in vary]
  nspace=int(np.prod([len(c) for c in choices],dtype=object)) if choices else 1
  def stat(z):return float(resid@(z[aa]==z[bb]).astype(float)/den) if den>1e-12 else np.nan
  obs=stat(y);null=[]
  if nspace<=20000:
   for combinations in itertools.product(*choices):
    yp=y.copy()
    for g,c in zip(vary,combinations):yp[g]=0;yp[c]=1
    null.append(stat(yp))
   mode='EXACT_NODE_LABEL_ASSIGNMENTS'
  else:
   for _ in range(9999):
    yp=y.copy()
    for g in vary:yp[g]=rng.permutation(y[g])
    null.append(stat(yp))
   mode='9999_NODE_LABEL_PERMUTATIONS'
  null=np.array(null);nuniq=len(np.unique(np.round(null,10)));valid=nuniq>1 and den>1e-12
  pval=float(np.mean(null>=obs-1e-10)) if valid and nspace<=20000 else (1+sum(null>=obs-1e-10))/10000 if valid else np.nan
  rows.append(dict(feature=f,restriction='+'.join(restrictions),statistic='coefficient_edge_predicting_functional_concordance',
   adjustment='ANI95 group fixed effects + continuous species-tree distance + same BioProject',
   observed=obs,null_mean=null.mean(),effect_minus_null=obs-null.mean(),p_one_sided=pval,
   informative_exchange_blocks=len(vary),possible_assignments=nspace,unique_null_statistics=nuniq,
   method=mode,status='TESTED_EXPLORATORY' if valid else 'NO_CONDITIONAL_INFORMATION',pairs=len(p)))
o=save('gene_flow_phylogenetic_distance_control.tsv',rows,'p_one_sided')
# Secondary functional families are exploratory and retain candidate terminology.
rows=[];valid=d[d.seaice.notna()]
for f in extra:
 a=int(valid.loc[valid.seaice==1,f].sum());n1=int((valid.seaice==1).sum())
 c=int(valid.loc[valid.seaice==0,f].sum());n0=int((valid.seaice==0).sum())
 OR,pv=fisher_exact([[a,n1-a],[c,n0-c]]) if valid[f].nunique()>1 else (np.nan,np.nan)
 rows.append(dict(feature=f,sea_positive=a,sea_total=n1,nonsea_positive=c,nonsea_total=n0,OR=OR,p=pv))
save('seaice_extended_exploratory.tsv',rows,'p')
pop=[]
for (pid,n),s in d.groupby(['display_population','population_size']):
 if n>1:
  for f in F:pop.append(dict(population=pid,n=n,feature=f,positive=int(s[f].sum())))
save('population_all_validated_functions.tsv',pop)
# Exclude non-converged models from inferential summaries and BH correction.
for name in ['phylogenetic_seaice_association.tsv','phylogenetic_extended_association.tsv']:
 path=R/'results'/name
 if not path.exists():continue
 a=pd.read_csv(path,sep='\t')
 a['inferentially_eligible']=(a.convergence.astype(str).isin(['0','0.0']))&np.isfinite(a.p)
 a['p_for_inference']=a.p.where(a.inferentially_eligible)
 a['q_BH_within_model']=np.nan
 for mode in a.model.unique():
  ix=a.model==mode;a.loc[ix,'q_BH_within_model']=bh(a.loc[ix,'p_for_inference'])
 a.loc[a.p.notna()&~a.inferentially_eligible,'status']='NONCONVERGENCE_DO_NOT_INTERPRET_COEFFICIENT'
 a.to_csv(path,sep='\t',index=False)
print(o[['feature','restriction','observed','p_one_sided','status']].to_string(index=False))

