from pathlib import Path
import pandas as pd,numpy as np,json,re,collections,hashlib,subprocess
from Bio import SeqIO
R=Path('/home/hjy/projects/colwellia_reconciliation/results/function_validation_20261020')
M=R.parent/'mechanism_20261017'
B=Path('/home/hjy/document/bacLIFE-main-colwellia/intermediate_files')
d=pd.read_csv(R/'results/annotation_candidate_loci.tsv',sep='\t',keep_default_na=False)
g=pd.read_csv(M/'input/gene_coordinates_families.tsv',sep='\t',keep_default_na=False)
gm=g.set_index('gene').to_dict('index')
ibp=pd.read_csv(R/'results/direct_domain_hits.tsv',sep='\t')
ibp=ibp[(ibp.domain=='PF11999')&(ibp.hmm_coverage>=.6)]
target=set(d.gene)|set(ibp.gene)
needed=set(k for s in d.representative_pfam for k in s.split(';') if k)
needed|={'PF11999','PF00005','PF00892','PF03575','PF18921'}
with (B/'PFAM/Pfam-A.hmm').open() as f,(R/'domains/audit_profiles.hmm').open('w') as out:
 block=[];selected=[]
 for line in f:
  block.append(line)
  if line.strip()=='//':
   text=''.join(block);acc=re.search(r'^ACC\s+(PF\d+)',text,re.M)
   if acc and acc.group(1) in needed:
    out.write(text);selected.append(acc.group(1))
   block=[]
checks=[];cds_records={};proteins={};gc_rows=[]
inventory=json.loads((M/'results/input_annotation_inventory.json').read_text())
with (R/'sequences/audit_candidates.faa').open('w') as ao,(R/'sequences/audit_candidates_cds.fna').open('w') as no:
 for entry in inventory:
  genome={x.id:x.seq for x in SeqIO.parse(entry['fna'],'fasta')}
  n=sum(len(x) for x in genome.values());gc=sum(str(x).count('G')+str(x).count('C') for x in genome.values())/n
  gc_rows.append({'genome':entry['tree_tip'],'genome_gc':gc,'assembly_length':n})
  for p in SeqIO.parse(entry['faa'],'fasta'):
   if p.id not in target:continue
   row=gm[p.id];dna=genome[row['contig']][int(row['start'])-1:int(row['end'])]
   if row['strand']=='-':dna=dna.reverse_complement()
   aa=str(p.seq).rstrip('*');tr=str(dna.translate(table=11)).rstrip('*')
   match=tr==aa or (len(tr)==len(aa) and tr[1:]==aa[1:] and aa[0]=='M')
   dna=str(dna);cdsgc=(dna.count('G')+dna.count('C'))/len(dna)
   checks.append(dict(gene=p.id,genome=row['tree_tip'],family=row['family'],length_aa=len(aa),length_CDS=len(dna),
      translation_pass=match,internal_stop='*' in tr,ambiguous_aa='X' in aa,CDS_gc=cdsgc,genome_gc=gc,gc_difference=cdsgc-gc))
   ao.write('>'+p.id+'\n'+aa+'\n');no.write('>'+p.id+'\n'+dna+'\n')
pd.DataFrame(checks).to_csv(R/'results/all_candidate_translation_QC.tsv',sep='\t',index=False)
pd.DataFrame(gc_rows).to_csv(R/'results/genome_GC.tsv',sep='\t',index=False)
info={'candidate_proteins':len(checks),'translation_failures':sum(not x['translation_pass'] for x in checks),'profiles':len(selected),'missing_profiles':sorted(needed-set(selected))}
(R/'results/additional_scan_preparation.json').write_text(json.dumps(info,indent=2))
print(info,flush=True)
cmd=['/home/hjy/anaconda3/envs/bacLIFE_environment/bin/hmmsearch','--cpu','2','--cut_ga','--domtblout',
 str(R/'domains/audit_candidates.domtbl'),str(R/'domains/audit_profiles.hmm'),str(R/'sequences/audit_candidates.faa')]
with (R/'logs/additional_hmmsearch.log').open('w') as out:
 p=subprocess.run(cmd,stdout=out,stderr=subprocess.STDOUT,timeout=7200)
assert p.returncode==0
print('DONE',flush=True)

