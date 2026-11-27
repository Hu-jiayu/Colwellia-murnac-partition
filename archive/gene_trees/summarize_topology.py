from pathlib import Path
import pandas as pd,numpy as np,json,re,copy,subprocess
from Bio import Phylo,SeqIO
R=Path('/home/hjy/projects/colwellia_reconciliation/results/function_validation_20261020')
mapping=pd.read_csv(R/'input/target_gene_id_mapping.tsv',sep='\t').set_index('baclife_gene_id')
species=Phylo.read(R/'input/species_tree.nwk','newick')
IQ='/home/hjy/anaconda3/envs/colwellia_recon/bin/iqtree'
# Sensitivity: exclude the longest terminal lineage in each cyanophycin family
# (union of the two taxa), then require 90% amino-acid occupancy.
drop=set();exclusions=[]
for fam in ['cluster_004592','cluster_005148']:
 gt=Phylo.read(R/'trees'/f'{fam}.treefile','newick')
 tip=max(gt.get_terminals(),key=lambda x:x.branch_length or 0)
 aid=mapping.loc[tip.name,'tree_tip'];drop.add(aid)
 exclusions.append(dict(family=fam,gene=tip.name,genome=aid,terminal_branch_length=tip.branch_length))
pd.DataFrame(exclusions).to_csv(R/'results/AU_sensitivity_excluded_taxa.tsv',sep='\t',index=False)
for fam in ['cluster_004592','cluster_005148']:
 src=R/'trees'/('AU_existing_'+fam);dest=R/'trees'/('AU_sensitivity_'+fam);dest.mkdir(exist_ok=True)
 seqs=[s for s in SeqIO.parse(src/'single_copy.faa','fasta') if s.id not in drop]
 wanted={s.id for s in seqs};keep=[i for i in range(len(seqs[0])) if sum(str(s.seq)[i]!='-' for s in seqs)/len(seqs)>=.9]
 with (dest/'single_copy.faa').open('w') as out:
  for s in seqs:out.write('>'+s.id+'\n'+''.join(str(s.seq)[i] for i in keep)+'\n')
 gene=Phylo.read(src/'gene_reference.nwk','newick');sp=copy.deepcopy(species)
 for tr in [gene,sp]:
  for tip in list(tr.get_terminals()):
   if tip.name not in wanted:tr.prune(tip)
  for node in tr.get_nonterminals():node.name=None;node.confidence=None
 Phylo.write(gene,dest/'gene_reference.nwk','newick');Phylo.write([gene,sp],dest/'candidate_trees.nwk','newick')
 states=json.loads((R/'results/topology_execution.json').read_text());model=next(x['model'] for x in states if x['family']==fam)
 cmd=[IQ,'-s',str(dest/'single_copy.faa'),'-m',model,'-te',str(dest/'gene_reference.nwk'),'-z',str(dest/'candidate_trees.nwk'),
  '-n','0','-zb','10000','-au','-nt','2','-seed','20261021','-pre',str(dest/'AU')]
 with (dest/'run.log').open('w') as out:p=subprocess.run(cmd,stdout=out,stderr=subprocess.STDOUT,timeout=3600)
 assert p.returncode==0
def extract(path):
 rows=[];flag=False
 for line in path.read_text().splitlines():
  if line.startswith('Tree ') and 'p-AU' in line:flag=True;continue
  if flag and re.match(r'^\s+[12]\s+-?\d',line):
   x=line.split();rows.append(dict(candidate=int(x[0]),logL=float(x[1]),deltaL=float(x[2]),p_KH=float(x[5]),p_SH=float(x[7]),p_AU=float(x[11])))
 return rows
out=[]
for mode in ['existing','sensitivity']:
 for path in sorted((R/'trees').glob('AU_'+mode+'_*/AU.iqtree')):
  fam=path.parent.name.split('cluster_')[1];seqs=list(SeqIO.parse(path.parent/'single_copy.faa','fasta'))
  for row in extract(path):out.append(dict(family='cluster_'+fam,analysis=mode,n_taxa=len(seqs),alignment_columns=len(seqs[0]),**row))
a=pd.DataFrame(out);a['q_BH_species_topology']=np.nan
for mode in a.analysis.unique():
 ix=a.index[(a.analysis==mode)&(a.candidate==2)];p=a.loc[ix,'p_AU'].to_numpy();order=np.argsort(p)
 q=np.empty(len(p));q[order]=np.minimum(1,np.minimum.accumulate((p[order]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1])
 a.loc[ix,'q_BH_species_topology']=q
a.to_csv(R/'results/AU_topology_test_summary.tsv',sep='\t',index=False)
split=pd.read_csv(R/'results/gene_tree_split_comparison.tsv',sep='\t')
summ=[]
for fam,s in split.groupby('family'):
 strong=s[s.supported_ge95]
 summ.append(dict(family=fam,n_single_copy_taxa=s.n_single_copy_taxa.iloc[0],tested_splits=len(s),
  supported_splits_ge95=len(strong),supported_incompatible_splits=int(strong.incompatible_with_species.sum())))
pd.DataFrame(summ).to_csv(R/'results/gene_tree_discordance_summary.tsv',sep='\t',index=False)
print(a[a.candidate==2].to_string(index=False))
print('Sensitivity excluded',drop)

