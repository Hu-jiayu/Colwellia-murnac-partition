from pathlib import Path
import subprocess,csv,json,re,copy,os,concurrent.futures
from collections import Counter
from Bio import Phylo,SeqIO
R=Path('/home/hjy/projects/colwellia_reconciliation/results/function_validation_20261020')
IQ='/home/hjy/anaconda3/envs/colwellia_recon/bin/iqtree'
MAFFT='/home/hjy/anaconda3/envs/colwellia_recon/bin/mafft'
def read(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def run(cmd,log):
    with log.open('w') as out:
        p=subprocess.run(cmd,stdout=out,stderr=subprocess.STDOUT,timeout=7200)
    if p.returncode:raise RuntimeError((cmd,p.returncode))
    return p.returncode
def domains():
    rows=read(R/'results/selected_locus_annotation_and_context.tsv')
    ids={x['gene'] for x in rows}
    with (R/'sequences/focal_direct_pfam.faa').open('w') as out:
        for seq in SeqIO.parse(R/'sequences/all113_proteins_original_ids.faa','fasta'):
            if seq.id in ids:SeqIO.write(seq,out,'fasta')
    run(['/home/hjy/anaconda3/envs/bacLIFE_environment/bin/hmmscan','--cpu','2','--cut_ga','--domtblout',
         str(R/'domains/focal_full_pfam.domtbl'),'/home/hjy/document/bacLIFE-main-colwellia/intermediate_files/PFAM/Pfam-A.hmm',
         str(R/'sequences/focal_direct_pfam.faa')],R/'logs/full_pfam_scan.log')
def trees():
    d=R/'trees/domain_tree';d.mkdir(exist_ok=True)
    alignment=d/'PF11999.aligned.faa'
    with alignment.open('w') as out, (d/'mafft.log').open('w') as err:
        p=subprocess.run([MAFFT,'--auto','--thread','2',str(R/'sequences/PF11999_direct_domains.faa')],stdout=out,stderr=err,timeout=3600)
        assert p.returncode==0
    seqs=list(SeqIO.parse(alignment,'fasta'))
    keep=[i for i in range(len(seqs[0])) if sum(str(s.seq)[i]!='-' for s in seqs)/len(seqs)>=.5]
    trimmed=d/'PF11999.trim.faa'
    with trimmed.open('w') as out:
        for seq in seqs:out.write('>'+seq.id+'\n'+''.join(str(seq.seq)[i] for i in keep)+'\n')
    run([IQ,'-s',str(trimmed),'-m','LG+G4','-bb','1000','-bnni','-nt','2','-seed','20261020','-pre',str(d/'PF11999')],
        d/'run.log')
    states=[]
    mapping={x['baclife_gene_id']:x for x in read(R/'input/target_gene_id_mapping.tsv')}
    species=Phylo.read(R/'input/species_tree.nwk','newick')
    for fam in ['cluster_003874','cluster_002403','cluster_009616','cluster_004592','cluster_005148']:
        source=R/'trees'/f'{fam}.trim.faa'
        allseq=list(SeqIO.parse(source,'fasta'))
        counts=Counter(mapping[x.id]['tree_tip'] for x in allseq)
        selected=[x for x in allseq if counts[mapping[x.id]['tree_tip']]==1]
        state={'family':fam,'all_sequences':len(allseq),'all_genomes':len(counts),
               'single_copy_genomes':len(selected),'excluded_multicopy_genomes':sum(v>1 for v in counts.values())}
        if len(selected)<4:
            state['status']='INSUFFICIENT_SINGLE_COPY_TAXA';states.append(state);continue
        dest=R/'trees'/('topology_'+fam);dest.mkdir(exist_ok=True)
        aln=dest/'single_copy.faa'
        with aln.open('w') as out:
            for x in selected:out.write('>'+mapping[x.id]['tree_tip']+'\n'+str(x.seq)+'\n')
        ids={mapping[x.id]['tree_tip'] for x in selected}
        sptree=copy.deepcopy(species)
        for tip in list(sptree.get_terminals()):
            if tip.name not in ids:sptree.prune(tip)
        for clade in sptree.get_nonterminals():clade.name=None;clade.confidence=None
        Phylo.write(sptree,dest/'species_pruned.nwk','newick')
        text=(R/'trees'/f'{fam}.iqtree').read_text()
        match=re.search(r'Best-fit model according to BIC:\s*(\S+)',text)
        model=match.group(1) if match else 'LG+G4'
        state['model']=model
        # Refit the unconstrained tree on the exact single-copy alignment.
        run([IQ,'-s',str(aln),'-m',model,'-nt','2','-seed','20261020','-pre',str(dest/'unconstrained')],dest/'unconstrained.run.log')
        # Fully resolved species topology: optimize branch lengths/model parameters.
        run([IQ,'-s',str(aln),'-m',model,'-te',str(dest/'species_pruned.nwk'),'-nt','2','-seed','20261020','-pre',str(dest/'species_constrained')],dest/'constrained.run.log')
        (dest/'candidate_trees.nwk').write_text((dest/'unconstrained.treefile').read_text()+(dest/'species_constrained.treefile').read_text())
        run([IQ,'-s',str(aln),'-m',model,'-z',str(dest/'candidate_trees.nwk'),'-n','0','-zb','10000','-au','-nt','2',
             '-seed','20261020','-pre',str(dest/'AU')],dest/'AU.run.log')
        state['status']='COMPLETED';states.append(state)
        (R/'results/topology_execution.json').write_text(json.dumps(states,indent=2))
    (R/'results/topology_execution.json').write_text(json.dumps(states,indent=2))
if __name__=='__main__':
    outcomes={}
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        jobs={key:pool.submit(fn) for key,fn in [('full_pfam_scan',domains),('gene_trees_and_AU',trees)]}
        for key,f in jobs.items():
            try:f.result();outcomes[key]='COMPLETED'
            except Exception as e:outcomes[key]=repr(e)
    (R/'results/tree_domain_job_status.json').write_text(json.dumps(outcomes,indent=2))
