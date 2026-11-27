"""Extend locus verification using the now recovered exact original ID map."""
from pathlib import Path
from collections import defaultdict
import json,csv
from Bio import SeqIO
R=Path(__file__).resolve().parents[1]
def read(p):return list(csv.DictReader(p.open(),delimiter='\t'))
coords=read(R/'input/gene_coordinates_families.tsv');targets=defaultdict(list)
for x in coords:
    if x['family'] in ['cluster_004592','cluster_005148']:targets[x['tree_tip']].append(x)
inv=json.loads((R/'results/input_annotation_inventory.json').read_text());out=[]
old27={x['matrix_name'] for x in read(R/'input/cyanophycin_27_verified_loci.tsv')}
for entry in inv:
    tip=entry['tree_tip']
    if tip not in targets:continue
    seqs=SeqIO.to_dict(SeqIO.parse(entry['fna'],'fasta'));proteins=SeqIO.to_dict(SeqIO.parse(entry['faa'],'fasta'))
    rr=sorted(targets[tip],key=lambda x:int(x['start']));assert len(rr)==2
    row=dict(tree_tip=tip,matrix_name=entry['matrix_name'],genus=rr[0]['genus'],previously_verified_27=entry['matrix_name'] in old27,same_contig=rr[0]['contig']==rr[1]['contig'],CDS_index_gap=abs(int(rr[0]['contig_gene_index'])-int(rr[1]['contig_gene_index'])),intergenic_bp=int(rr[1]['start'])-int(rr[0]['end'])-1)
    for x in rr:
        dna=seqs[x['contig']].seq[int(x['start'])-1:int(x['end'])]
        if x['strand']=='-':dna=dna.reverse_complement()
        translated=str(dna.translate(table=11,cds=True));expected=str(proteins[x['gene']].seq)
        tag='cphA' if x['family']=='cluster_004592' else 'cyanophycinase'
        row.update({tag+'_original_gene':x['gene'],tag+'_baclife_gene':x['baclife_gene_id'],tag+'_contig':x['contig'],tag+'_start':x['start'],tag+'_end':x['end'],tag+'_strand':x['strand'],tag+'_aa_length':len(translated),tag+'_original_protein_exact_match':translated==expected})
    assert row['same_contig'] and row['CDS_index_gap']==1 and row['cphA_original_protein_exact_match'] and row['cyanophycinase_original_protein_exact_match'],row
    out.append(row)
assert len(out)==34 and sum(x['previously_verified_27'] for x in out)==27
with (R/'results/cyanophycin_34_loci_sequence_verified.tsv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=list(out[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(out)
print('all 34/34 cphA/cyanophycinase pairs: same contig, consecutive CDS, exact protein translation; 7 newly resolved')
