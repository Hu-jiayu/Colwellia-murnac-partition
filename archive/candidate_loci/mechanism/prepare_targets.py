"""Extract only complete contigs hosting specified, traceable targets."""
from pathlib import Path
import csv,json,re
from collections import defaultdict
from Bio import SeqIO
R=Path(__file__).resolve().parents[1]
def read(p):return list(csv.DictReader(p.open(),delimiter='\t'))
def write(p,rows):
    with p.open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
inv=json.loads((R/'results/input_annotation_inventory.json').read_text())
coords=read(R/'input/gene_coordinates_families.tsv')
by_old={x['baclife_gene_id']:x for x in coords}
by_prefix={re.search(r'X\d{5}',x['gff']).group():x for x in inv}
targets=[];seqs={}
for x in inv:
    seqs[x['tree_tip']]={rec.id:rec for rec in SeqIO.parse(x['fna'],'fasta')}
def add(label,locus,x):
    targets.append(dict(module=label,locus=locus,tree_tip=x['tree_tip'],genus=x['genus'],contig=x['contig'],start=int(x['start']),end=int(x['end']),gene=x.get('gene',''),family=x.get('family',''),evidence='original_annotation'))
for x in coords:
    if x['family'] in {'cluster_001634','cluster_002170','cluster_002149'}:
        label={'cluster_001634':'MurQ','cluster_002170':'AmgK','cluster_002149':'MurU'}[x['family']]
        add(label,x['gene'],x)
cyan=read(R/'input/cyanophycin_27_verified_loci.tsv')
assert len(cyan)==27
for n,row in enumerate(cyan,1):
    a,b=[by_old[row[k]] for k in ['cphA_id_current_mapping','cphB_id_current_mapping']]
    assert a['tree_tip']==b['tree_tip'] and a['contig']==b['contig']
    for x in [a,b]:add('cyanophycin_verified_pair',f'cyan_{n:02d}',x)
new=read(R/'results/cyanophycin_34_loci_sequence_verified.tsv')
for row in new:
    if row['previously_verified_27']=='True':continue
    for key in ['cphA_baclife_gene','cyanophycinase_baclife_gene']:
        add('cyanophycin_additional7_verified_pair','new_'+row['tree_tip'],by_old[row[key]])
gcf=[]
for path in sorted((R/'input/01_GBK_regions').glob('*.gbk')):
    rec=SeqIO.read(path,'genbank');prefix=re.search(r'X\d{5}',path.name).group();entry=by_prefix[prefix]
    tip=entry['tree_tip'];s=str(rec.seq).upper();matches=[]
    for cid,full in seqs[tip].items():
        fs=str(full.seq).upper();start=fs.find(s)
        if start>=0:
            assert fs.find(s,start+1)<0
            matches.append((cid,start+1,start+len(s)))
    assert len(matches)==1,(path,matches)
    cid,start,end=matches[0]
    x=dict(tree_tip=tip,genus='Colwellia_A',contig=cid,start=start,end=end)
    add('GCF2651',path.stem,x);targets[-1]['evidence']='region_sequence_exact_unique_match'
    gcf.append(dict(region=path.name,tree_tip=tip,contig=cid,start=start,end=end,region_length=len(s),host_contig_length=len(seqs[tip][cid])))
assert len(gcf)==14
hosts=sorted({(x['tree_tip'],x['contig']) for x in targets})
hostids={host:f'host_{i:04d}' for i,host in enumerate(hosts,1)}
with (R/'input/target_complete_host_contigs.fna').open('w') as out:
    for (tip,cid),hid in hostids.items():
        out.write(f'>{hid}\n{str(seqs[tip][cid].seq)}\n')
for x in targets:
    x['genomad_sequence_id']=hostids[(x['tree_tip'],x['contig'])]
    x['host_contig_length']=len(seqs[x['tree_tip']][x['contig']])
    x['distance_to_nearest_contig_end']=min(x['start']-1,x['host_contig_length']-x['end'])
write(R/'input/target_loci_manifest.tsv',targets)
write(R/'results/GCF2651_host_contig_mapping.tsv',gcf)
qc=dict(target_gene_or_region_rows=len(targets),host_contigs=len(hosts),total_bp=sum(len(seqs[t][c]) for t,c in hosts),cyan_original_verified_loci=27,cyan_additional_verified_loci=7,GCF2651_regions=14)
(R/'results/target_contig_QC.json').write_text(json.dumps(qc,indent=2));print(qc)
