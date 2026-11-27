# Packaging adaptation 2026-11-20: relative paths/output metadata only.
"""Explicit new Fitch permutation verification from archived tree and tip states.

No historical random stream is claimed. Each trait uses an independent
NumPy default_rng(42), 999 permutations over all 113 ingroup tips, and the
one-sided lower-tail Monte Carlo P value (1 + count(null <= observed))/1000.
"""
from pathlib import Path
import csv, hashlib, json, re, platform
import numpy as np

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
OUT=ROOT/'verification'
OUT.mkdir(exist_ok=True)
INPUT=ROOT/'modules/gene_content/input'
TREE=INPUT/'07_colwelliafaa.tre-b1000.figtree_increase.treefile'
MASTER=INPUT/'master113_verified.tsv'
LOCI=ROOT/'data/inputs/cyanophycin_34_loci_sequence_verified.tsv'

def read(path):
    with path.open(encoding='utf-8-sig') as f:
        return list(csv.DictReader(f,delimiter='\t'))

tokens=re.findall(r'[^\s(),:;]+|[(),:;]',TREE.read_text())
position=0
def parse():
    global position
    children=[]
    if tokens[position]=='(':
        position+=1
        children.append(parse())
        while tokens[position]==',':
            position+=1
            children.append(parse())
        assert tokens[position]==')'
        position+=1
    label=''
    if tokens[position] not in ',():;':
        label=tokens[position];position+=1
    if tokens[position]==':':
        position+=2
    return [label,children]
tree=parse()
assert tokens[position]==';'
master={r['accession']:r for r in read(MASTER)}
assert len(master)==113
removed=[]
def prune(node):
    if not node[1]:
        if node[0] in master:
            return node
        removed.append(node[0]);return None
    kids=[x for child in node[1] if (x:=prune(child)) is not None]
    if len(kids)==1:return kids[0]
    if not kids:return None
    assert len(kids)==2
    return [node[0],kids]
tree=prune(tree)
assert len(removed)==1 and 'GCF_003367475' in removed[0]
tips=[];ops=[]
def encode(node):
    if not node[1]:
        tips.append(node[0]);return len(tips)-1
    a,b=[encode(x) for x in node[1]]
    out=113+len(ops);ops.append((a,b,out));return out
root=encode(tree)
assert len(tips)==113 and set(tips)==set(master) and len(ops)==112
loc={r['tree_tip']:r for r in read(LOCI)}
assert len(loc)==34
traits={
    'cphAB_carriage':[int(master[t]['cyanophycin_pair']) for t in tips],
    'long_spacer_presence':[int(t in loc and 499<=int(loc[t]['intergenic_bp'])<=504) for t in tips],
    'sea_ice_status':[int(master[t]['seaice']) for t in tips],
}
assert [sum(x) for x in traits.values()]==[34,10,26]
output={'execution_status':'independent recomputation on 2026-11-16; not recovery of historical random stream',
        'inputs':{str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in [TREE,MASTER,LOCI]},
        'tip_order':tips,'removed_outgroup':removed,'null':'unrestricted permutation of observed states over 113 tips, retaining number of positives',
        'root_state':'unfixed','cost':'equal-cost unordered binary Fitch parsimony',
        'rng':'NumPy default_rng(42), restarted for each trait','replicates':999,
        'tail':'lower; null minimum-change score <= observed',
        'P_formula':'(b+1)/(999+1)',
        'long_spacer_definition':'1 for the ten 499–504 bp loci; 0 for all other tips, including noncarriers',
        'versions':{'python':platform.python_version(),'numpy':np.__version__},'traits':{}}
for label,values in traits.items():
    y=np.array(values,dtype=np.uint8)
    rng=np.random.default_rng(42)
    perm=np.vstack([y]+[rng.permutation(y) for _ in range(999)])
    states=np.zeros((225,1000),dtype=np.uint8)
    states[:113]=np.where(perm.T==0,1,2)
    scores=np.zeros(1000,dtype=int)
    for a,b,k in ops:
        overlap=states[a]&states[b]
        scores+=(overlap==0)
        states[k]=np.where(overlap!=0,overlap,states[a]|states[b])
    # Independent minimum-cost recursion checks every observed/null score.
    costs=np.zeros((225,2,1000),dtype=int)
    costs[:113,0]=np.where(perm.T==0,0,10000)
    costs[:113,1]=np.where(perm.T==1,0,10000)
    for a,b,k in ops:
        for state in [0,1]:
            costs[k,state]=np.minimum(costs[a,state],costs[a,1-state]+1)+np.minimum(costs[b,state],costs[b,1-state]+1)
    assert np.array_equal(scores,costs[root].min(axis=0))
    obs=int(scores[0]);null=scores[1:]
    hits=int(np.sum(null<=obs))
    output['traits'][label]={'n_tips':113,'n_positive':int(y.sum()),'observed_changes':obs,
        'null_mean':float(null.mean()),'null_minimum':int(null.min()),'null_maximum':int(null.max()),
        'b':hits,'P':(hits+1)/1000,'Sankoff_crosscheck':'all 1000 scores matched',
        'observed_states':y.tolist(),'null_scores':null.tolist()}
(OUT/'trait_permutations_recomputed.json').write_text(json.dumps(output,indent=2)+'\n')
print(json.dumps({k:{kk:vv for kk,vv in v.items() if kk not in ['observed_states','null_scores']} for k,v in output['traits'].items()},indent=2))
