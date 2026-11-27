from pathlib import Path
import csv,json,re,hashlib,shutil
from collections import defaultdict,Counter
from Bio import SeqIO
R=Path('/home/hjy/projects/colwellia_reconciliation/results/function_validation_20261020')
M=R.parent/'mechanism_20261017'
B=Path('/home/hjy/document/bacLIFE-main-colwellia/intermediate_files')
W=Path('/home/hjy/projects/colwellia_reconciliation/work')
def read(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def write(name,rows,fields=None):
    with (R/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields or list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
genes=read(M/'input/gene_coordinates_families.tsv')
byold={x['baclife_gene_id']:x for x in genes}
bygene={x['gene']:x for x in genes}
assert len(genes)==len(byold)==len(bygene)==417440
families=defaultdict(list)
for g in genes:families[g['family']].append(g)
pfam=defaultdict(list)
for line in (B/'pfam_out/PFAM_annotation.txt').open():
    if line.startswith('#') or not line.strip():continue
    x=line.split()
    if x[0] in byold:pfam[byold[x[0]]['family']].append({'id':x[3].split('.')[0],'name':x[2],'evalue':float(x[4]),'query_gene':x[0]})
kegg=defaultdict(list)
with (B/'kegg_annotation/KEGG_annotation_clean.faa.finalkegg').open() as f:
    for x in csv.DictReader(f,delimiter=' ',skipinitialspace=True):
        if x['gene'] in byold:kegg[byold[x['gene']]['family']].append((x['keggid'],x['kegg_description']))
chosen={'IBP_selected':'cluster_003874','BtuD_selected':'cluster_002403','CntI_selected':'cluster_009616','cphA_selected':'cluster_004592','cphB_selected':'cluster_005148'}
ibp_families={fam for fam,hits in pfam.items() if any(x['id']=='PF11999' for x in hits)}
print('PF11999 representative-hit families:',sorted(ibp_families))
keywords={
 'IBP_keyword':r'ice.binding|antifreeze',
 'BtuD_annotation':r'\bbtuD\b|B12.*ATP.binding',
 'BtuC_annotation':r'\bbtuC\b|B12.*permease',
 'BtuF_annotation':r'\bbtuF\b|B12.binding',
 'BtuB_annotation':r'\bbtuB\b|B12.*(receptor|outer)',
 'CntI_annotation':r'\bcntI\b|pseudopaline exporter',
 'CntL_annotation':r'\bcntL\b|\bcntK\b|nicotianamine|staphylopine',
 'CntM_annotation':r'\bcntM\b|pseudopaline|staphylopine|opine dehydrogenase',
 'CntO_annotation':r'\bcntO\b|pseudopaline.*(receptor|import)',
 'cyanophycin_annotation':r'cyanophycin',
 'CphZ_IadA_IaaA_annotation':r'\bcphZ\b|\biadA\b|\biaaA\b|isoaspartyl.*(peptidase|dipeptidase)|aspartyl.*dipeptidase',
 'nitrogenase_annotation':r'nitrogenase|\bnif[HDK]\b',
 'nitrate_reductase_annotation':r'nitrate reductase|\b(narG|napA|nasA)\b',
 'nitrite_reductase_annotation':r'nitrite reductase|\b(nir[KSBD]|nrfA)\b',
 'nitric_oxide_reductase_annotation':r'nitric oxide reductase|\bnor[BC]\b',
 'nitrous_oxide_reductase_annotation':r'nitrous.oxide reductase|\bnosZ\b',
 'ammonia_oxidation_annotation':r'ammonia monooxygenase|hydroxylamine oxidoreductase|\bamo[ABC]\b',
 'ammonium_transport_annotation':r'ammonium transporter|\bamtB\b',
 'glutamine_synthetase_annotation':r'glutamine synthetase|\bglnA\b',
 'glutamate_synthase_annotation':r'glutamate synthase|\bglt[BD]\b',
 'urease_annotation':r'urease subunit|\bure[ABC]\b',
}
ko_groups={
 'nitrogenase_KO':{'K02586','K02588','K02591'},
 'nitrate_respiration_KO':{'K00370','K00371','K00374','K02567','K02568'},
 'nitrate_assimilation_KO':{'K00367','K10534'},
 'nitrite_denitrification_KO':{'K00368','K15864'},
 'nitrite_ammonification_KO':{'K00362','K00363','K03385','K15876'},
 'nitric_oxide_reduction_KO':{'K04561','K02305'},
 'nitrous_oxide_reduction_KO':{'K00376'},
 'ammonia_oxidation_KO':{'K10944','K10945','K10946','K10535'},
 'cyanophycin_KO':{'K03802','K13282'},
 'B12_transport_KO':{'K06073','K06074','K06858','K01990'},
}
records=[];target_ids=set()
for g in genes:
    label=g['product']
    matches=[key for key,pat in keywords.items() if re.search(pat,label,re.I)]
    for key,fam in chosen.items():
        if g['family']==fam:matches.append(key)
    if g['family'] in ibp_families:matches.append('PF11999_representative_family')
    kos={x[0] for x in kegg[g['family']]}
    matches.extend(key for key,values in ko_groups.items() if kos&values)
    if not matches:continue
    row=dict(g)
    row.update(target_categories=';'.join(matches),representative_pfam=';'.join(sorted({x['id'] for x in pfam[g['family']]})),
               representative_KO=';'.join(sorted(kos)),representative_KO_description=';'.join(sorted({x[1] for x in kegg[g['family']]})))
    records.append(row)
    if g['family'] in set(chosen.values())|ibp_families or any(k.startswith(('IBP','Btu','Cnt','cyanophycin','CphZ')) for k in matches):target_ids.add(g['gene'])
write('results/annotation_candidate_loci.tsv',records)
context=[]
contigs=defaultdict(list)
for g in genes:contigs[(g['tree_tip'],g['contig'])].append(g)
for gs in contigs.values():gs.sort(key=lambda g:int(g['start']))
for target in sorted(target_ids):
    g=bygene[target];gs=contigs[(g['tree_tip'],g['contig'])]
    index=next(i for i,x in enumerate(gs) if x['gene']==target)
    for i in range(max(0,index-5),min(len(gs),index+6)):
        row=dict(gs[i]);row.update(focal_gene=target,focal_family=g['family'],offset_CDS=i-index,
          relative_bp=int(gs[i]['start'])-int(g['start']),representative_KO=';'.join(sorted({x[0] for x in kegg[gs[i]['family']]})))
        context.append(row)
write('results/target_neighborhoods_5CDS.tsv',context)
inventory=json.loads((M/'results/input_annotation_inventory.json').read_text())
seqs={};seq_checks=[]
for entry in inventory:
    genome={x.id:x.seq for x in SeqIO.parse(entry['fna'],'fasta')}
    for protein in SeqIO.parse(entry['faa'],'fasta'):
        if protein.id not in target_ids:continue
        g=bygene[protein.id]
        dna=genome[g['contig']][int(g['start'])-1:int(g['end'])]
        if g['strand']=='-':dna=dna.reverse_complement()
        translated=str(dna.translate(table=11,to_stop=False)).rstrip('*')
        aa=str(protein.seq).rstrip('*')
        exact=translated==aa
        start_ok=len(aa)==len(translated) and aa[1:]==translated[1:] and aa[0]=='M'
        seq_checks.append({'gene':protein.id,'family':g['family'],'genome':g['tree_tip'],'protein_length':len(aa),
           'CDS_length':len(dna),'translation_exact':exact,'translation_start_adjusted':start_ok,
           'internal_stop':'*' in translated,'ambiguous_aa':'X' in aa,
           'distance_to_contig_edge':min(int(g['start'])-1,int(g['contig_length'])-int(g['end']))})
        seqs[protein.id]=aa
        (R/'sequences'/g['family']).mkdir(exist_ok=True)
write('results/target_translation_QC.tsv',seq_checks)
assert len(seqs)==len(target_ids)
with (R/'sequences/all_target_proteins.faa').open('w') as out:
    for gene,seq in sorted(seqs.items()):out.write('>'+gene+'\n'+seq+'\n')
for fam in set(chosen.values())|ibp_families:
    with (R/'sequences'/f'{fam}.faa').open('w') as out:
        for g in families[fam]:out.write('>'+g['gene']+'\n'+seqs[g['gene']]+'\n')
    for sub,exts in [('gene_tree_distributions_full',['.treefile','.iqtree','.fullrun.json']),('trimmed_alignments_full',['.trim.faa']),('mappings_full',['.mapping.tsv','.map','.tsv'])]:
        for p in (W/sub).glob(fam+'*'):
            if any(p.name.endswith(ext) for ext in exts):shutil.copy2(p,R/'trees'/p.name)
    for p in (R.parent/'alerax_full/reconciliations/summaries').glob(fam+'*'):shutil.copy2(p,R/'trees'/p.name)
shutil.copy2(M/'input/species_tree.nwk',R/'input/species_tree.nwk')
write('input/target_gene_id_mapping.tsv',[g for g in genes if g['family'] in set(chosen.values())|ibp_families])
shutil.copy2(B/'combined_proteins/combined_proteins.fasta.orig',R/'sequences/all113_proteins_original_ids.faa')
# Extract named HMMs without changing the original Pfam database.
needed={'PF11999','PF00005','PF00892','PF03575','PF18921','PF01061','PF01497'}
selected=[];block=[]
with (B/'PFAM/Pfam-A.hmm').open() as f, (R/'domains/target_profiles.hmm').open('w') as out:
    for line in f:
        block.append(line)
        if line.strip()=='//':
            text=''.join(block)
            m=re.search(r'^ACC\s+(PF\d+)',text,re.M)
            if m and m.group(1) in needed:
                out.write(text);selected.append(m.group(1))
                if m.group(1)=='PF11999':(R/'domains/PF11999.hmm').write_text(text)
            block=[]
summary={'genomes':len(inventory),'all_CDS':len(genes),'candidate_loci':len(records),'sequence_checked_loci':len(seqs),
         'translation_mismatches':sum(not (x['translation_exact'] or x['translation_start_adjusted']) for x in seq_checks),
         'PF11999_representative_families':sorted(ibp_families),'chosen':chosen,'profiles':selected,
         'candidate_category_counts':dict(Counter(k for r in records for k in r['target_categories'].split(';'))),
         'annotation_scope':'Prokka is per-protein. KO/Pfam from original pipeline are family-representative annotations; direct HMM searches are separate.',
         'sources':{str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in [M/'input/gene_coordinates_families.tsv',B/'pfam_out/PFAM_annotation.txt',B/'kegg_annotation/KEGG_annotation_clean.faa.finalkegg']}}
(R/'results/preparation_QC.json').write_text(json.dumps(summary,indent=2))
print(json.dumps(summary,indent=2))
