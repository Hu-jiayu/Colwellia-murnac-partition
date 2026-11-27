from pathlib import Path
import pandas as pd,numpy as np,json,itertools,subprocess,collections
from Bio import SeqIO
R=Path('/home/hjy/projects/colwellia_reconciliation/results/function_validation_20261020')
M=R.parent/'mechanism_20261017'
genes=pd.read_csv(M/'input/gene_coordinates_families.tsv',sep='\t',keep_default_na=False)
gm=genes.set_index('gene').to_dict('index')
for _,s in genes.groupby(['tree_tip','contig']):
 for i,r in enumerate(s.sort_values('start').itertuples()):gm[r.gene]['contig_CDS_rank']=i
# Spatial support for nitrogen component sets.
ml=pd.read_csv(R/'results/nitrogen_component_evidence.tsv',sep='\t')
ml=ml[ml.direct_domain_supported]
modules={'nifHDK':['nifH','nifD','nifK'],'narGHI':['narG','narH','narI'],'napAB':['napA','napB'],'nirBD':['nirB','nirD'],'norBC':['norB','norC']}
context=[]
for (gen),s in ml.groupby('genome'):
 for label,components in modules.items():
  choices=[list(s[s.component==c].gene) for c in components]
  if not all(choices):continue
  possibilities=[]
  for cs in itertools.product(*choices):
   rs=[gm[g] for g in cs];same=len({r['contig'] for r in rs})==1
   span=max(r['contig_CDS_rank'] for r in rs)-min(r['contig_CDS_rank'] for r in rs) if same else np.nan
   bp=max(r['end'] for r in rs)-min(r['start'] for r in rs)+1 if same else np.nan
   possibilities.append(dict(genome=gen,module=label,genes=';'.join(cs),same_contig=same,CDS_rank_span=span,span_bp=bp,
    all_same_strand=len({r['strand'] for r in rs})==1,co_localized_within_10CDS=same and span<=10))
  context.append(sorted(possibilities,key=lambda x:(not x['same_contig'],x['CDS_rank_span'] if x['same_contig'] else 1e9))[0])
pd.DataFrame(context).to_csv(R/'results/nitrogen_module_genomic_context.tsv',sep='\t',index=False)
# Detailed CDS comparisons for selected cross-genus candidates and near-relative controls.
p=pd.read_csv(R/'results/sequence_pair_comparisons.tsv',sep='\t')
cross=p[(p.genus1!=p.genus2)&p.family.isin(['cluster_004592','cluster_005148'])]
selected={}
for fam,ss in cross.groupby('family'):
 for r in ss.sort_values('AA_identity',ascending=False).head(2).itertuples():
  key=tuple(sorted([r.genome1,r.genome2]));selected[key]='cross_genus_high_AA_identity'
within=p[(p.family=='cluster_004592')&p.same_population]
for gen,ss in within.groupby('genus1'):
 r=ss.sort_values('species_patristic_distance',ascending=False).iloc[0]
 selected[tuple(sorted([r.genome1,r.genome2]))]='within_population_control'
ng=pd.read_csv(R/'results/focal_neighborhoods_with_GC.tsv',sep='\t',keep_default_na=False)
allcounts=genes.groupby(['tree_tip','family']).size().to_dict()
comp=[]
for pair,kind in selected.items():
 a,b=pair
 neighborhoods=[]
 for genome in pair:
  loci=ng[(ng.genome==genome)&(ng.focal_family=='cluster_004592')]
  mp={fam:s.iloc[0].gene for fam,s in loci.groupby('family') if len(s)==1 and allcounts.get((genome,fam))==1}
  neighborhoods.append(mp)
 for fam in set(neighborhoods[0])&set(neighborhoods[1]):
  comp.append(dict(genome1=a,genome2=b,comparison=kind,family=fam,gene1=neighborhoods[0][fam],gene2=neighborhoods[1][fam],
   role='cyanophycin_module' if fam in ['cluster_004592','cluster_005148'] else 'flanking_single_copy_family'))
needed={x[k] for x in comp for k in ['gene1','gene2']};seqs={}
for entry in json.loads((M/'results/input_annotation_inventory.json').read_text()):
 targets=[g for g in needed if gm[g]['tree_tip']==entry['tree_tip']]
 if not targets:continue
 genome={s.id:s.seq for s in SeqIO.parse(entry['fna'],'fasta')}
 for gene in targets:
  r=gm[gene];dna=genome[r['contig']][r['start']-1:r['end']]
  if r['strand']=='-':dna=dna.reverse_complement()
  seqs[gene]=str(dna)
dest=R/'sequences/paired_CDS_context';dest.mkdir(exist_ok=True)
for i,row in enumerate(comp):
 inp=dest/f'pair_{i:03d}.fna';out=dest/f'pair_{i:03d}.aligned.fna'
 inp.write_text('>'+row['gene1']+'\n'+seqs[row['gene1']]+'\n>'+row['gene2']+'\n'+seqs[row['gene2']]+'\n')
 with out.open('w') as handle:
  run=subprocess.run(['/home/hjy/anaconda3/envs/colwellia_recon/bin/mafft','--auto','--thread','1',str(inp)],stdout=handle,stderr=subprocess.DEVNULL)
 assert run.returncode==0
 ss=list(SeqIO.parse(out,'fasta'));x=np.array(list(str(ss[0].seq).upper()));y=np.array(list(str(ss[1].seq).upper()))
 valid=np.isin(x,list('ACGT'))&np.isin(y,list('ACGT'));n=int(valid.sum())
 row.update(aligned_valid_nt=n,CDS_identity=float(np.mean(x[valid]==y[valid])),aligned_fraction_shorter=n/min(len(seqs[row['gene1']]),len(seqs[row['gene2']])),
  aligned_fraction_longer=n/max(len(seqs[row['gene1']]),len(seqs[row['gene2']])))
pd.DataFrame(comp).to_csv(R/'results/selected_CDS_and_flanking_comparisons.tsv',sep='\t',index=False)
summary=[]
for (a,b),s in pd.DataFrame(comp).groupby(['genome1','genome2']):
 flank=s[s.role=='flanking_single_copy_family']
 summary.append(dict(genome1=a,genome2=b,comparison=s.comparison.iloc[0],
  cphA_identity=s.loc[s.family=='cluster_004592','CDS_identity'].iloc[0] if (s.family=='cluster_004592').any() else np.nan,
  cphB_identity=s.loc[s.family=='cluster_005148','CDS_identity'].iloc[0] if (s.family=='cluster_005148').any() else np.nan,
  n_flanking_families=len(flank),flanking_median_identity=flank.CDS_identity.median(),
  note='Post-hoc descriptive comparisons; conservation is not alone evidence for HGT'))
pd.DataFrame(summary).to_csv(R/'results/selected_CDS_context_summary.tsv',sep='\t',index=False)
print(pd.DataFrame(context).groupby('module')[['same_contig','co_localized_within_10CDS']].sum().to_string())
print(pd.DataFrame(summary).to_string(index=False))

