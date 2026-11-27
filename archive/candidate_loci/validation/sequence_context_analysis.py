from pathlib import Path
import pandas as pd,numpy as np,json,collections,itertools,copy,re
from Bio import Phylo,SeqIO
R=Path('/home/hjy/projects/colwellia_reconciliation/results/function_validation_20261020')
M=R.parent/'mechanism_20261017'
families=['cluster_003874','cluster_002403','cluster_009616','cluster_004592','cluster_005148']
master=pd.read_csv(R/'results/master113_verified.tsv',sep='\t',keep_default_na=False).set_index('accession')
genes=pd.read_csv(M/'input/gene_coordinates_families.tsv',sep='\t',keep_default_na=False)
gm=genes.set_index('gene').to_dict('index');bm=genes.set_index('baclife_gene_id').to_dict('index')
pairdf=pd.read_csv(R/'input/popcogent_pairs.tsv',sep='\t')
pairmap={tuple(sorted([x['Strain 1'],x['Strain 2']])):x for x in pairdf.to_dict('records')}
tree=Phylo.read(R/'input/species_tree.nwk','newick')
ids=list(master.index);dist={(a,b):tree.distance(a,b) for a,b in itertools.combinations(ids,2)}
dist={tuple(sorted(k)):v for k,v in dist.items()}
ctx=pd.read_csv(R/'results/selected_locus_annotation_and_context.tsv',sep='\t',keep_default_na=False).set_index('gene')
pairs=[];seqsummary=[];conflicts=[]
def splits(tr):
 taxa={x.name for x in tr.get_terminals()};out=set()
 for node in tr.get_nonterminals():
  a=frozenset(x.name for x in node.get_terminals());b=frozenset(taxa-a)
  if min(len(a),len(b))<2:continue
  out.add(min((a,b),key=lambda x:(len(x),sorted(x))))
 return taxa,out
def incompatible(a,b,taxa):return all([a&b,a&(taxa-b),(taxa-a)&b,(taxa-a)&(taxa-b)])
for fam in families:
 if fam=='cluster_003874':continue  # Mixed domain architectures and pervasive paralogy: use the direct PF11999-domain tree instead.
 seqs=list(SeqIO.parse(R/'trees'/f'{fam}.trim.faa','fasta'))
 counts=collections.Counter(bm[s.id]['tree_tip'] for s in seqs)
 single=[s for s in seqs if counts[bm[s.id]['tree_tip']]==1]
 local=[]
 for a,b in itertools.combinations(single,2):
  ga=bm[a.id];gb=bm[b.id];aa=ga['tree_tip'];bb=gb['tree_tip']
  x=np.array(list(str(a.seq)));y=np.array(list(str(b.seq)))
  valid=np.isin(x,list('ACDEFGHIKLMNPQRSTVWY'))&np.isin(y,list('ACDEFGHIKLMNPQRSTVWY'))
  n=int(valid.sum());mis=int((x[valid]!=y[valid]).sum())
  p=pairmap[tuple(sorted([aa,bb]))]
  ca=set(ctx.loc[ga['gene'],'nearby_families'].split(';'))-{fam}
  cb=set(ctx.loc[gb['gene'],'nearby_families'].split(';'))-{fam}
  row=dict(family=fam,genome1=aa,genome2=bb,gene1=a.id,gene2=b.id,
    genus1=master.loc[aa,'genus'],genus2=master.loc[bb,'genus'],aligned_valid_AA=n,AA_mismatches=mis,AA_identity=1-mis/n if n else np.nan,
    species_patristic_distance=dist[tuple(sorted([aa,bb]))],popcogent_initial_divergence=p['Initial divergence'],
    passes_upstream_cutoff=p['passes_upstream_cutoff'],same_ANI95=master.loc[aa,'ANI95_cluster']==master.loc[bb,'ANI95_cluster'],
    same_population=master.loc[aa,'population_size']>1 and master.loc[bb,'population_size']>1 and master.loc[aa,'display_population']==master.loc[bb,'display_population'],
    same_project=master.loc[aa,'bioproject']!='' and master.loc[aa,'bioproject']==master.loc[bb,'bioproject'],
    neighborhood_family_Jaccard=len(ca&cb)/len(ca|cb) if ca|cb else np.nan)
  pairs.append(row);local.append(row)
 z=pd.DataFrame(local)
 for label,mask in [('all',np.ones(len(z),bool)),('within_population',z.same_population.to_numpy()),('ANI95_nonedge',(z.same_ANI95&~z.passes_upstream_cutoff).to_numpy()),('between_genera',(z.genus1!=z.genus2).to_numpy())]:
  ss=z[mask]
  seqsummary.append(dict(family=fam,comparison=label,pairs=len(ss),single_copy_genomes=len(single),
    median_AA_identity=ss.AA_identity.median(),minimum_AA_identity=ss.AA_identity.min(),median_neighbor_Jaccard=ss.neighborhood_family_Jaccard.median(),
    median_species_distance=ss.species_patristic_distance.median(),unit_note='Descriptive only; overlapping pairs are not independent'))
 # Evaluate supported unrooted splits against species topology on exact single-copy set.
 selected={s.id for s in single}
 gt=Phylo.read(R/'trees'/f'{fam}.treefile','newick')
 for tip in list(gt.get_terminals()):
  if tip.name not in selected:gt.prune(tip)
 for tip in gt.get_terminals():tip.name=bm[tip.name]['tree_tip']
 st=copy.deepcopy(tree);wanted={t.name for t in gt.get_terminals()}
 for tip in list(st.get_terminals()):
  if tip.name not in wanted:st.prune(tip)
 taxa,sp=splits(st);seen=set()
 for node in gt.get_nonterminals():
  a=frozenset(t.name for t in node.get_terminals());b=frozenset(taxa-a)
  if min(len(a),len(b))<2:continue
  split=min((a,b),key=lambda x:(len(x),sorted(x)))
  if split in seen:continue
  seen.add(split);conf=node.confidence
  conflicts.append(dict(family=fam,n_single_copy_taxa=len(taxa),split=';'.join(sorted(split)),support=conf,
    supported_ge95=conf is not None and conf>=95,present_in_species_tree=split in sp,
    incompatible_with_species=any(incompatible(split,s,taxa) for s in sp)))
pd.DataFrame(pairs).to_csv(R/'results/sequence_pair_comparisons.tsv',sep='\t',index=False)
pd.DataFrame(seqsummary).to_csv(R/'results/sequence_diversity_summary.tsv',sep='\t',index=False)
pd.DataFrame(conflicts).to_csv(R/'results/gene_tree_split_comparison.tsv',sep='\t',index=False)
ev=pd.read_csv(R.parent/'summary_full/family_event_summary.tsv',sep='\t')
ev[ev.family.isin(families)].to_csv(R/'results/previous_AleRax_expected_events.tsv',sep='\t',index=False)
# Recover the actual CDS coordinates and local compositional context.
bycontig={k:s.sort_values('start') for k,s in genes.groupby(['tree_tip','contig'])}
neigh=[];focalgen=set(ctx.index)
for entry in json.loads((M/'results/input_annotation_inventory.json').read_text()):
 gen=entry['tree_tip'];genome={s.id:s.seq for s in SeqIO.parse(entry['fna'],'fasta')}
 for focal in genes[(genes.tree_tip==gen)&genes.gene.isin(focalgen)].to_dict('records'):
  gs=bycontig[(gen,focal['contig'])];ix=list(gs.gene).index(focal['gene']);local=gs.iloc[max(0,ix-5):ix+6]
  for pos,row in enumerate(local.to_dict('records')):
   dna=genome[row['contig']][row['start']-1:row['end']]
   if row['strand']=='-':dna=dna.reverse_complement()
   ss=str(dna)
   neigh.append(dict(focal_gene=focal['gene'],focal_family=focal['family'],gene=row['gene'],family=row['family'],
    genome=gen,genus=row['genus'],offset_CDS=pos+max(0,ix-5)-ix,start=row['start'],end=row['end'],
    strand=row['strand'],product=row['product'],CDS_gc=(ss.count('G')+ss.count('C'))/len(ss)))
n=pd.DataFrame(neigh);n.to_csv(R/'results/focal_neighborhoods_with_GC.tsv',sep='\t',index=False)
gcc=[]
for f,s in n.groupby('focal_gene'):
 focal=s[s.gene==f].iloc[0];others=s[s.gene!=f]
 gcc.append(dict(gene=f,genome=focal.genome,family=focal.focal_family,CDS_gc=focal.CDS_gc,
   neighbor_median_gc=others.CDS_gc.median(),difference_from_neighbor_median=focal.CDS_gc-others.CDS_gc.median(),n_neighbors=len(others)))
pd.DataFrame(gcc).to_csv(R/'results/focal_GC_context.tsv',sep='\t',index=False)
adj=[]
for gen in master.index:
 a=genes[(genes.tree_tip==gen)&(genes.family=='cluster_004592')]
 b=genes[(genes.tree_tip==gen)&(genes.family=='cluster_005148')]
 if a.empty or b.empty:continue
 for x,y in itertools.product(a.to_dict('records'),b.to_dict('records')):
  same=x['contig']==y['contig'];gs=bycontig[(gen,x['contig'])]
  gap=max(x['start'],y['start'])-min(x['end'],y['end'])-1 if same else np.nan
  steps=abs(list(gs.gene).index(x['gene'])-list(gs.gene).index(y['gene'])) if same else np.nan
  adj.append(dict(genome=gen,cphA=x['gene'],cphB=y['gene'],same_contig=same,same_strand=x['strand']==y['strand'],
    intervening_CDS=steps-1 if same else np.nan,intergenic_gap_bp=gap))
pd.DataFrame(adj).to_csv(R/'results/cyanophycin_pair_adjacency.tsv',sep='\t',index=False)
print(pd.DataFrame(seqsummary).to_string(index=False))
print('Cyanophycin adjacency',len(adj))

