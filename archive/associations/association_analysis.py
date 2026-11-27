from pathlib import Path
import pandas as pd,numpy as np,json
from scipy.stats import fisher_exact,chi2
from Bio import Phylo
from itertools import combinations
R=Path('/home/hjy/projects/colwellia_reconciliation/results/function_validation_20261020')
rng=np.random.default_rng(20261020)
d=pd.read_csv(R/'results/master113_verified.tsv',sep='\t',keep_default_na=False)
d['bioproject']=d['bioproject'].where(d['bioproject']!='','UNRESOLVED:'+d.accession)
for col in ['seaice','completeness','contamination']:d[col]=pd.to_numeric(d[col],errors='coerce')
FEATURES=['IBP_direct_PF11999','cyanophycin_pair','BtuD_selected_domain_supported','CntI_selected_domain_supported']
def save(name,x):pd.DataFrame(x).to_csv(R/'results'/name,sep='\t',index=False)
def bh(ps):
    p=np.asarray(ps,float);out=np.full(len(p),np.nan);ok=np.isfinite(p)
    pv=p[ok];order=np.argsort(pv);q=np.minimum.accumulate((pv[order]*len(pv)/np.arange(1,len(pv)+1))[::-1])[::-1]
    inv=np.empty(len(pv));inv[order]=np.minimum(q,1);out[ok]=inv;return out
def frow(s,f):
    sea=s.seaice==1;non=s.seaice==0
    a=int(s.loc[sea,f].sum());b=int(sea.sum())-a;c=int(s.loc[non,f].sum());dd=int(non.sum())-c
    valid=sea.any() and non.any() and s[f].nunique()>1
    OR,p=fisher_exact([[a,b],[c,dd]]) if valid else (np.nan,np.nan)
    return {'n':len(s),'sea_positive':a,'sea_total':a+b,'nonsea_positive':c,'nonsea_total':c+dd,'odds_ratio':OR,'p':p,
            'status':'TESTED' if valid else 'NO_EXPOSURE_OR_OUTCOME_VARIATION'}
rows=[]
for genus in ['all113',*sorted(d.genus.unique())]:
    ss=d if genus=='all113' else d[d.genus==genus]
    ss=ss[ss.seaice.notna()]
    for f in FEATURES:
        rows.append(dict(genus=genus,feature=f,**frow(ss,f)))
out=pd.DataFrame(rows);out['q_BH_testable']=bh(out.p)
save('seaice_fisher_primary.tsv',out)
sens=[]
for condition in ['exclude_PRJNA420923','completeness_ge95_contamination_le5','ANI95_quality_representative','ANI99_quality_representative']:
    if condition.startswith('exclude'):ss=d[d.bioproject!='PRJNA420923']
    elif condition.startswith('completeness'):ss=d[(d.completeness>=95)&(d.contamination<=5)]
    else:
        key='ANI95_cluster' if 'ANI95' in condition else 'ANI99_cluster'
        ss=d.sort_values(['completeness','contamination','accession'],ascending=[False,True,True]).drop_duplicates(key)
    for genus in ['all113',*sorted(d.genus.unique())]:
        sub=ss if genus=='all113' else ss[ss.genus==genus]
        sub=sub[sub.seaice.notna()]
        for f in FEATURES:sens.append(dict(sensitivity=condition,genus=genus,feature=f,**frow(sub,f)))
sens=pd.DataFrame(sens);sens['q_BH_all_sensitivity_tests']=bh(sens.p);save('seaice_sensitivity.tsv',sens)
# Stratified conditional score. Exchangeability is limited to the recorded strata;
# the separate phylogenetic models evaluate remaining lineage structure.
strat=[]
valid=d[d.seaice.notna()].copy()
for strata in [['genus','bioproject'],['genus','ANI95_cluster'],['genus','bioproject','ANI95_cluster']]:
    for f in FEATURES:
        U=0.;V=0.;informative=0;ng=0
        for _,s in valid.groupby(strata,dropna=False):
            n=len(s);a=float(s.loc[s.seaice==1,f].sum());r=float(s.seaice.sum());c=float(s[f].sum())
            if n<=1:continue
            var=r*(n-r)*c*(n-c)/(n*n*(n-1))
            if var<=0:continue
            U+=a-r*c/n;V+=var;informative+=1;ng+=n
        strat.append({'strata':'+'.join(strata),'feature':f,'informative_strata':informative,'genomes_in_informative_strata':ng,
                      'score':U,'variance':V,'p':chi2.sf(U*U/V,1) if V>0 else np.nan,
                      'status':'CONDITIONAL_SCORE_SPARSE_CAUTION' if V>0 else 'NOT_IDENTIFIABLE_WITHIN_STRATA'})
st=pd.DataFrame(strat);st['q_BH']=bh(st.p);save('seaice_stratified_source_lineage.tsv',st)
project=[]
for (g,p),s in d.groupby(['genus','bioproject']):
    project.append(dict(genus=g,bioproject=p,n=len(s),seaice=int((s.seaice==1).sum()),nonseaice=int((s.seaice==0).sum()),
      unresolved=int(s.seaice.isna().sum()),**{f:int(s[f].sum()) for f in FEATURES}))
save('genus_project_habitat_design.tsv',project)
# Genome-level permutation, retaining all 113 genomes, rather than treating
# the 86 overlapping pairs as independent observations.
ids=list(d.accession);idx={x:i for i,x in enumerate(ids)}
pairs=pd.read_csv(R/'input/popcogent_pairs.tsv',sep='\t')
pairs=pairs[pairs.same_ANI95_cluster.astype(str).str.lower()=='true']
aa=np.array([idx[x] for x in pairs['Strain 1']]);bb=np.array([idx[x] for x in pairs['Strain 2']])
edge=pairs.passes_upstream_cutoff.astype(str).str.lower().eq('true').to_numpy()
groups=[s.index.to_numpy() for _,s in d[d.population_size>1].groupby('display_population')]
def metrics(y):
    ag=(y[aa]==y[bb]);pos=(y[aa]*y[bb])
    return np.array([ag[edge].mean()-ag[~edge].mean(),pos[edge].mean()-pos[~edge].mean(),
                     np.mean([len(set(y[g]))==1 for g in groups])])
perm=[]
for stratacols in [['ANI95_cluster'],['ANI95_cluster','bioproject']]:
    blocks=[s.index.to_numpy() for _,s in d.groupby(stratacols,dropna=False)]
    for f in FEATURES:
        y=d[f].to_numpy(int);obs=metrics(y)
        informative=[g for g in blocks if len(g)>1 and len(set(y[g]))>1]
        simulations=[]
        for rep in range(9999):
            yp=y.copy()
            for g in informative:yp[g]=rng.permutation(y[g])
            simulations.append(metrics(yp))
        null=np.array(simulations)
        for j,name in enumerate(['edge_concordance_difference','edge_both_positive_difference','population_fraction_uniform']):
            perm.append({'feature':f,'restriction':'+'.join(stratacols),'metric':name,'observed':obs[j],
              'null_mean':null[:,j].mean(),'effect_minus_null':obs[j]-null[:,j].mean(),
              'null_2_5':np.quantile(null[:,j],.025),'null_97_5':np.quantile(null[:,j],.975),
              'p_one_sided':(1+np.sum(null[:,j]>=obs[j]-1e-12))/10000 if informative else np.nan,
              'informative_exchange_blocks':len(informative),'unique_null_statistics':len(np.unique(np.round(null[:,j],10))),
              'status':'TESTED_EXPLORATORY' if informative and np.std(null[:,j])>1e-12 else 'NO_CONDITIONAL_INFORMATION',
              'edge_pairs':int(edge.sum()),'nonedge_pairs':int((~edge).sum()),'permutation_unit':'genome'})
perm=pd.DataFrame(perm)
perm.loc[perm.status=='NO_CONDITIONAL_INFORMATION','p_one_sided']=np.nan
perm['q_BH_testable']=bh(perm.p_one_sided)
save('gene_flow_genome_permutation.tsv',perm)
# Report prevalence of every nitrogen candidate class, without upgrading
# broad/propa­gated annotations to a complete biochemical pathway.
nitro=[c for c in d if any(x in c for x in ['nitrogenase','nitrate_','nitrite_','nitric_','nitrous_','ammonia_','ammonium_','glutamine_','glutamate_','urease_','CphZ_'])]
pres=[]
for g,ss in d.groupby('genus'):
    for f in FEATURES+nitro:pres.append({'genus':g,'feature':f,'positive':int(ss[f].sum()),'n':len(ss)})
save('all113_function_prevalence_by_genus.tsv',pres)
pop=[]
for (pid,n),ss in d.groupby(['display_population','population_size']):
    if n==1:continue
    for f in FEATURES:pop.append({'population':pid,'genus':ss.genus.iloc[0],'n':len(ss),'feature':f,'positive':int(ss[f].sum())})
save('population_functions_revised.tsv',pop)
(R/'results/association_summary.json').write_text(json.dumps({'genomes':len(d),'labels':dict(Counter(d.env_class_master)) if False else d.env_class_master.value_counts().to_dict(),
 'features':FEATURES,'permutations':9999,'seed':20261020,'conditional_pair_count':len(pairs),
 'method_note':'Exploratory, not preregistered; BH within the explicitly named families. Genome-level permutation preserves ANI95 and optionally BioProject; no claim that ANI95 perfectly removes all phylogeny.'},indent=2))
print(out.to_string(index=False))
print(perm[['feature','restriction','metric','effect_minus_null','p_one_sided','q_BH_testable','status']].to_string(index=False))
