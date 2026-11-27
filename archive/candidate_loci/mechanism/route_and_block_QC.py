from pathlib import Path
from collections import defaultdict
import csv,json,statistics
R=Path(__file__).resolve().parents[1]
def read(p):return list(csv.DictReader(p.open(),delimiter='\t'))
rows=read(R/'input/gene_coordinates_families.tsv');bygene={x['gene']:x for x in rows};groups=defaultdict(list)
for x in rows:groups[x['tree_tip']].append(x)
out=[]
for t,rr in groups.items():
    amg=[x for x in rr if x['family']=='cluster_002170'];mur=[x for x in rr if x['family']=='cluster_002149']
    for a in amg:
        same=[b for b in mur if b['contig']==a['contig']]
        assert same,(t,a)
        b=min(same,key=lambda b:abs(int(a['contig_gene_index'])-int(b['contig_gene_index'])))
        gap=abs(int(a['contig_gene_index'])-int(b['contig_gene_index']));assert gap==1,(t,gap)
        left,right=sorted([a,b],key=lambda x:int(x['start']))
        out.append(dict(tree_tip=t,genus=a['genus'],AmgK_gene=a['gene'],MurU_gene=b['gene'],contig=a['contig'],CDS_index_gap=gap,intergenic_bp=int(right['start'])-int(left['end'])-1,AmgK_start=a['start'],AmgK_end=a['end'],MurU_start=b['start'],MurU_end=b['end']))
assert len(out)==61
with (R/'results/AmgK_MurU_61_adjacency_QC.tsv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=list(out[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(out)
blocks=read(R/'results/conserved_accessory_blocks_min3CDS.tsv');maxgaps=[];spans=[]
for b in blocks:
    rr=[bygene[g] for g in b['genes'].split(';')]
    maxgaps.append(max(int(v['start'])-int(u['end'])-1 for u,v in zip(rr,rr[1:])))
    spans.append(int(b['end'])-int(b['start'])+1)
qc=dict(AmgK_MurU_pairs_verified=len(out),all_pairs_consecutive=True,blocks=len(blocks),median_block_span_bp=statistics.median(spans),max_block_span_bp=max(spans),blocks_with_any_intergenic_gap_gt2000bp=sum(x>2000 for x in maxgaps),block_gap_note='Consecutive CDS definition; no maximum intergenic distance filter was imposed.')
(R/'results/route_and_block_coordinate_QC.json').write_text(json.dumps(qc,indent=2));print(qc)
