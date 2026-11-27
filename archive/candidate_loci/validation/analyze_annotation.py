from pathlib import Path
import csv,json,re,hashlib
from collections import defaultdict,Counter
from Bio import SeqIO
R=Path('/home/hjy/projects/colwellia_reconciliation/results/function_validation_20261020')
M=R.parent/'mechanism_20261017'
def read(p):
    with p.open(encoding='utf-8-sig') as f:return list(csv.DictReader(f,delimiter='\t'))
def write(name,rows,fields=None):
    with (R/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields or list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
genes=read(M/'input/gene_coordinates_families.tsv')
gg={r['gene']:r for r in genes}
targets=read(R/'results/annotation_candidate_loci.tsv')
bytarget={r['gene']:r for r in targets}
master=read(R/'input/master113_original.tsv');quality={r['genome']:r for r in read(R/'input/quality_metadata.tsv')}
doms=[]
for path in [R/'domains/PF11999_all113.domtbl',R/'domains/target_profiles.domtbl']:
    for line in path.open():
        if line.startswith('#') or not line.strip():continue
        x=line.split()
        if path.name=='target_profiles.domtbl' and x[4].startswith('PF11999'):continue
        doms.append({'gene':x[0],'protein_length':int(x[2]),'domain':x[4].split('.')[0],'domain_name':x[3],
                     'model_length':int(x[5]),'full_E':float(x[6]),'full_score':float(x[7]),'i_E':float(x[12]),
                     'domain_score':float(x[13]),'hmm_from':int(x[15]),'hmm_to':int(x[16]),
                     'ali_from':int(x[17]),'ali_to':int(x[18]),'hmm_coverage':(int(x[16])-int(x[15])+1)/int(x[5]),
                     'family':gg[x[0]]['family'],'genome':gg[x[0]]['tree_tip'],'genus':gg[x[0]]['genus'],
                     'prokka_product':gg[x[0]]['product'],'GA_pass':True})
write('results/direct_domain_hits.tsv',doms)
pfhits=[x for x in doms if x['domain']=='PF11999']
strict=[x for x in pfhits if x['hmm_coverage']>=.6]
strict_genes={x['gene'] for x in strict};strict_genomes={x['genome'] for x in strict}
bygene_domains=defaultdict(list)
for x in doms:bygene_domains[x['gene']].append(x)
contigs=defaultdict(list)
for r in genes:contigs[(r['tree_tip'],r['contig'])].append(r)
for gs in contigs.values():gs.sort(key=lambda g:int(g['start']))
audit=[]
focus={'cluster_003874':'IBP_selected','cluster_002403':'BtuD_selected','cluster_009616':'CntI_selected','cluster_004592':'cphA_selected','cluster_005148':'cphB_selected'}
expected={'cluster_003874':'PF11999','cluster_002403':'PF00005','cluster_009616':'PF00892','cluster_004592':'PF18921','cluster_005148':'PF03575'}
for g in genes:
    fam=g['family']
    if fam not in focus and g['gene'] not in strict_genes:continue
    gs=contigs[(g['tree_tip'],g['contig'])];ind=next(i for i,x in enumerate(gs) if x['gene']==g['gene'])
    neighbors=gs[max(0,ind-5):ind+6]
    products=';'.join(x['product'] for x in neighbors)
    near_genes=';'.join(x['gene'] for x in neighbors)
    hit=[x for x in bygene_domains[g['gene']] if x['domain']==expected.get(fam,'PF11999')]
    row={k:g[k] for k in ['gene','family','tree_tip','genus','contig','start','end','strand','product']}
    row.update(target=focus.get(fam,'IBP_direct_additional'),domain_hit=bool(hit),max_hmm_coverage=max((x['hmm_coverage'] for x in hit),default=0),
       expected_domain=expected.get(fam,'PF11999'),contig_edge_bp=min(int(g['start'])-1,int(g['contig_length'])-int(g['end'])),
       n_left_CDS=min(ind,5),n_right_CDS=min(len(gs)-ind-1,5),
       nearby_btuC=bool(re.search(r'\bbtuC\b|B12.*permease',products,re.I)),
       nearby_btuF=bool(re.search(r'\bbtuF\b|B12.binding',products,re.I)),
       nearby_cntLM=bool(re.search(r'\bcnt[LM]\b|nicotianamine|opine dehydrogenase',products,re.I)),
       nearby_mobile_keyword=bool(re.search(r'integrase|transposase|recombinase|conjugal|conjugative',products,re.I)),
       nearby_families=';'.join(x['family'] for x in neighbors),nearby_genes=near_genes,nearby_products=products)
    row['interpretation']='Domain-supported family; substrate specificity unresolved'
    if fam=='cluster_003874' or g['gene'] in strict_genes:row['interpretation']='PF11999-supported ice-binding candidate; biochemical function untested'
    elif fam in ['cluster_004592','cluster_005148']:row['interpretation']='Cyanophycin gene-family candidate with domain and adjacency evidence'
    audit.append(row)
write('results/selected_locus_annotation_and_context.tsv',audit)
bygenome=defaultdict(list)
for r in targets:bygenome[r['tree_tip']].append(r)
categories=sorted({c for x in targets for c in x['target_categories'].split(';')})
for r in master:
    aid=r['accession'];rr=bygenome[aid]
    r['IBP_direct_PF11999']=int(aid in strict_genomes)
    r['IBP_direct_any_GA']=int(any(x['genome']==aid for x in pfhits))
    r['IBP_direct_copy_count']=len({x['gene'] for x in strict if x['genome']==aid})
    for cat in categories:r[cat]=int(any(cat in x['target_categories'].split(';') for x in rr))
    local=[x for x in audit if x['tree_tip']==aid]
    r['BtuD_selected_domain_supported']=int(any(x['family']=='cluster_002403' and x['domain_hit'] and x['max_hmm_coverage']>=.6 for x in local))
    r['CntI_selected_domain_supported']=int(any(x['family']=='cluster_009616' and x['domain_hit'] and x['max_hmm_coverage']>=.6 for x in local))
    r['BtuD_selected_near_btuCF']=int(any(x['family']=='cluster_002403' and (x['nearby_btuC'] or x['nearby_btuF']) for x in local))
    r['CntI_selected_near_cntLM']=int(any(x['family']=='cluster_009616' and x['nearby_cntLM'] for x in local))
    r['completeness']=float(quality[aid]['completeness']);r['contamination']=float(quality[aid]['contamination'])
    r['seaice']=1 if r['sea_ice_contrast']=='sea_ice' else 0 if r['sea_ice_contrast']=='non_sea_ice' else ''
    r['major_project']=int(r['bioproject']=='PRJNA420923')
write('results/master113_verified.tsv',master)
changed=[{k:r[k] for k in ['accession','genus','IBP_PF11999_all','IBP_direct_PF11999','IBP_direct_copy_count','source_detail']} for r in master if int(r['IBP_PF11999_all'])!=r['IBP_direct_PF11999']]
write('results/IBP_definition_discrepancies.tsv',changed,['accession','genus','IBP_PF11999_all','IBP_direct_PF11999','IBP_direct_copy_count','source_detail'])
summaries=[]
for fam,label in focus.items():
    rr=[x for x in audit if x['family']==fam]
    summaries.append({'family':fam,'label':label,'genes':len(rr),'genomes':len({x['tree_tip'] for x in rr}),
        'domain_supported_genes':sum(x['domain_hit'] and x['max_hmm_coverage']>=.6 for x in rr),
        'near_btuCF':sum(x['nearby_btuC'] or x['nearby_btuF'] for x in rr),'near_cntLM':sum(x['nearby_cntLM'] for x in rr),
        'near_mobile_keyword':sum(x['nearby_mobile_keyword'] for x in rr),
        'product_counts':json.dumps(Counter(x['product'] for x in rr))})
write('results/selected_family_annotation_summary.tsv',summaries)
summary={'PF11999_GA_domains':len(pfhits),'PF11999_GA_genomes':len({x['genome'] for x in pfhits}),
         'PF11999_GA_and_60percent_genes':len(strict_genes),'PF11999_GA_and_60percent_genomes':len(strict_genomes),
         'families':dict(Counter(gg[x]['family'] for x in strict_genes)),
         'genus_positive_counts':dict(Counter(r['genus'] for r in master if r['IBP_direct_PF11999'])),
         'changed_genomes_vs_previous_PF11999_union':len(changed),'selected_families':summaries,
         'limitations':['No biochemical validation.','Prokka substrate assignments are hypotheses.','KO annotations propagated from family representatives.','No inferred absence of all alternative homologs from a selected family absence.']}
(R/'results/annotation_summary.json').write_text(json.dumps(summary,indent=2))
print(json.dumps(summary,indent=2))
# A domain-only alignment is appropriate for paralogous PF11999 architectures.
seqs={x.id:str(x.seq) for x in SeqIO.parse(R/'sequences/all113_proteins_original_ids.faa','fasta') if x.id in strict_genes}
domain_map=[]
with (R/'sequences/PF11999_direct_domains.faa').open('w') as out:
    for i,x in enumerate(strict,1):
        name='D%03d'%i
        out.write('>'+name+'\n'+seqs[x['gene']][x['ali_from']-1:x['ali_to']]+'\n')
        domain_map.append(dict(x,domain_tip=name))
write('results/PF11999_domain_tip_mapping.tsv',domain_map)
