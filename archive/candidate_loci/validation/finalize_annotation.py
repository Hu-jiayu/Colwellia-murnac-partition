from pathlib import Path
import pandas as pd,numpy as np,json,re,collections
R=Path('/home/hjy/projects/colwellia_reconciliation/results/function_validation_20261020')
d=pd.read_csv(R/'results/annotation_candidate_loci.tsv',sep='\t',keep_default_na=False)
master=pd.read_csv(R/'results/master113_verified.tsv',sep='\t',keep_default_na=False)
rows=[]
for p,mode in [(R/'domains/audit_candidates.domtbl','search'),(R/'domains/focal_full_pfam.domtbl','scan')]:
 for line in p.open():
  if line.startswith('#') or not line.strip():continue
  x=line.split()
  if mode=='search':gene,acc,name,mlen,plen=x[0],x[4],x[3],int(x[5]),int(x[2])
  else:gene,acc,name,mlen,plen=x[3],x[1],x[0],int(x[2]),int(x[5])
  rows.append(dict(gene=gene,domain=acc.split('.')[0],domain_name=name,model_length=mlen,protein_length=plen,
    i_E=float(x[12]),domain_score=float(x[13]),hmm_coverage=(int(x[16])-int(x[15])+1)/mlen,
    ali_from=int(x[17]),ali_to=int(x[18]),search_scope='169_candidate_profiles' if mode=='search' else 'full_Pfam_focal'))
hits=pd.DataFrame(rows);hits.to_csv(R/'results/expanded_direct_domain_hits.tsv',sep='\t',index=False)
good=hits[hits.hmm_coverage>=.6]
doms={g:set(s.domain) for g,s in good.groupby('gene')}
d['direct_domain_GA60']=d.gene.map(lambda g:';'.join(sorted(doms.get(g,set()))))
d['representative_annotation_only']=True
d['annotation_caution']='Substrate/pathway not established by generic domain'
def has(g,*domains):return bool(doms.get(g,set())&set(domains))
# Separate original broad labels from candidate functional assignments.
d['BtuD_keyword_ABC_supported']=d.apply(lambda r:'BtuD_annotation' in r.target_categories.split(';') and has(r.gene,'PF00005'),axis=1)
d['CntI_keyword_EamA_supported']=d.apply(lambda r:'CntI_annotation' in r.target_categories.split(';') and has(r.gene,'PF00892'),axis=1)
d['CntM_specific_keyword']=d['product'].str.contains(r'\bcntM\b|opine dehydrogenase',case=False,regex=True)
d['CntL_specific_keyword']=d['product'].str.contains(r'\bcntL\b|nicotianamine',case=False,regex=True)
rules={
 'nasA':('K00372',{'PF00384'}),
 'nifH':('K02588',{'PF00142'}),'nifD':('K02586',{'PF00148'}),'nifK':('K02591',{'PF00148'}),
 'narG':('K00370',{'PF00384'}),'narH':('K00371',{'PF12838','PF13237','PF13247'}),'narI':('K00374',{'PF02665'}),
 'napA':('K02567',{'PF00384'}),'napB':('K02568',{'PF03892'}),
 'nirB':('K00362',{'PF01077'}),'nirD':('K00363',{'PF13806'}),
 'nirK':('K00368',{'PF00394'}),'nirS':('K15864',{'PF02239'}),
 'norB':('K04561',{'PF00115'}),'norC':('K02305',{'PF00034','PF13442'}),
 'nosZ':('K00376',{'PF18764','PF18793'})
}
moduleloci=[]
for label,(ko,required) in rules.items():
 for r in d[d.representative_KO.str.split(';').apply(lambda x:ko in x)].to_dict('records'):
  supported=bool(doms.get(r['gene'],set())&required)
  if label=='nosZ':supported=required<=doms.get(r['gene'],set())
  if label=='nirK':supported=supported and has(r['gene'],'PF07731','PF07732')
  moduleloci.append(dict(gene=r['gene'],genome=r['tree_tip'],family=r['family'],component=label,KO=ko,
     KO_evidence='family representative, not independent per-protein substrate assignment',direct_domain_supported=supported,
     direct_domains=r['direct_domain_GA60'],product=r['product']))
ml=pd.DataFrame(moduleloci);ml.to_csv(R/'results/nitrogen_component_evidence.tsv',sep='\t',index=False)
for label in rules:
 positives=set(ml[(ml.component==label)&ml.direct_domain_supported].genome)
 master[label+'_candidate_domain_supported']=master.accession.isin(positives).astype(int)
modules={'nifHDK_candidate':['nifH','nifD','nifK'],'narGHI_candidate':['narG','narH','narI'],
 'napAB_candidate':['napA','napB'],'nirBD_candidate':['nirB','nirD'],'norBC_candidate':['norB','norC']}
for label,components in modules.items():
 master[label]=master[[c+'_candidate_domain_supported' for c in components]].all(axis=1).astype(int)
for name in ['BtuD_keyword_ABC_supported','CntI_keyword_EamA_supported','CntM_specific_keyword','CntL_specific_keyword']:
 positive=set(d.loc[d[name],'tree_tip'])
 master[name]=master.accession.isin(positive).astype(int)
# Correct category with overly broad regex (pseudopaline exporter/receptor was not CntM).
master['CntM_annotation']=master['CntM_specific_keyword']
master['CntL_annotation']=master['CntL_specific_keyword']
master['ammonia_oxidation_supported']=0
# Candidate assessment: explicit cross-annotation conflicts.
d.loc[d.target_categories.str.contains('ammonia_oxidation_annotation'),'annotation_caution']='Prokka ammonia-oxidation label conflicts with K00413/PF02167 respiratory-chain assignment; NOT evidence for ammonia oxidation'
d.loc[(d.representative_KO=='K02275')&d.target_categories.str.contains('nitrous_oxide'),'annotation_caution']='Prokka nitrous-oxide reductase label conflicts with cytochrome oxidase subunit II KO/domain; exclude from nosZ'
d.loc[d.BtuD_keyword_ABC_supported,'annotation_caution']='ABC ATPase supported; vitamin B12 substrate unresolved'
d.loc[d.CntI_keyword_EamA_supported,'annotation_caution']='EamA-family transporter supported; pseudopaline export unresolved'
d.to_csv(R/'results/all_candidate_annotation_reliability.tsv',sep='\t',index=False)
master.to_csv(R/'results/master113_verified.tsv',sep='\t',index=False)
# Coverage sensitivity, not a claim that any one filter validates ice-binding activity.
pf=pd.read_csv(R/'results/direct_domain_hits.tsv',sep='\t');pf=pf[pf.domain=='PF11999']
sens=[]
for cov in [0,.4,.6,.8]:
 s=pf[pf.hmm_coverage>=cov]
 for gen in ['all113',*sorted(master.genus.unique())]:
  sub=s if gen=='all113' else s[s.genus==gen]
  sens.append(dict(coverage=cov,genus=gen,genes=sub.gene.nunique(),genomes=sub.genome.nunique(),domains=len(sub)))
pd.DataFrame(sens).to_csv(R/'results/IBP_coverage_sensitivity.tsv',sep='\t',index=False)
# Full Pfam architecture and the conflict in the previously focal IBP family.
focal=pd.read_csv(R/'results/selected_locus_annotation_and_context.tsv',sep='\t',keep_default_na=False)
arch=[]
for r in focal.to_dict('records'):
 s=good[(good.gene==r['gene'])&(good.search_scope=='full_Pfam_focal')].sort_values('ali_from')
 arch.append(dict(gene=r['gene'],family=r['family'],genome=r['tree_tip'],product=r['product'],
  domains=';'.join(s.domain),architecture=';'.join('%s:%d-%d'%(x.domain,x.ali_from,x.ali_to) for x in s.itertuples())))
pd.DataFrame(arch).to_csv(R/'results/focal_full_pfam_architecture.tsv',sep='\t',index=False)
counts=[]
features=['IBP_direct_PF11999','BtuD_selected_domain_supported','BtuD_keyword_ABC_supported',
 'CntI_selected_domain_supported','CntI_keyword_EamA_supported','cyanophycin_pair',
 *modules,'nasA_candidate_domain_supported','nirK_candidate_domain_supported','nirS_candidate_domain_supported','nosZ_candidate_domain_supported',
 'ammonium_transport_annotation','glutamine_synthetase_annotation','glutamate_synthase_annotation','urease_annotation',
 'CntL_specific_keyword','CntM_specific_keyword']
for gen in ['all113',*sorted(master.genus.unique())]:
 s=master if gen=='all113' else master[master.genus==gen]
 for f in features:counts.append(dict(genus=gen,feature=f,positive=int(s[f].sum()),n=len(s)))
pd.DataFrame(counts).to_csv(R/'results/revised_function_prevalence.tsv',sep='\t',index=False)
print(pd.DataFrame(counts).query("genus=='all113'").to_string(index=False))
print(pd.DataFrame(arch).query("family=='cluster_003874'").groupby(['product','domains']).size())

