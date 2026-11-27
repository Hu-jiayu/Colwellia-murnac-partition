# Packaging adaptation 2026-11-20: relative paths/output metadata only.
"""Recompute the three-genus cphAB association checks from archived counts.

This is a new verification run, not a recovered historical execution log.
The input is the packaged v27 Table S2a. No pseudocount or continuity correction
is used. The log-linear homogeneous-association model contains all two-way
interactions, [genus, habitat][genus, carriage][habitat, carriage].
"""
from pathlib import Path
import csv, hashlib, json, platform, math
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / 'verification'
OUT.mkdir(exist_ok=True)
INPUT = HERE.parent / 'data/manuscript/S2a_Fisher_tests.tsv'
GENERA = ['Cognaticolwellia', 'Colwellia', 'Colwellia_A']
with INPUT.open() as f:
    rows = [r for r in csv.DictReader(f, delimiter='\t')
            if r['feature'] == 'cyanophycin_pair' and r['genus'] in GENERA]
rows.sort(key=lambda r: GENERA.index(r['genus']))
assert len(rows) == 3
observed = np.empty((3,2,2), dtype=float)
for i,r in enumerate(rows):
    a,b = int(r['sea_positive']), int(r['sea_total'])-int(r['sea_positive'])
    c,d = int(r['nonsea_positive']), int(r['nonsea_total'])-int(r['nonsea_positive'])
    observed[i] = [[a,b],[c,d]]
assert observed.sum() == 102
totals = observed.sum(axis=(1,2))
mh = np.sum(observed[:,0,0]*observed[:,1,1]/totals) / np.sum(observed[:,0,1]*observed[:,1,0]/totals)
expected = np.full(observed.shape, observed.sum()/observed.size)
target_margins = {axis:observed.sum(axis=axis, keepdims=True) for axis in range(3)}
for iteration in range(1,100001):
    previous = expected.copy()
    for axis in range(3):
        expected *= target_margins[axis] / expected.sum(axis=axis, keepdims=True)
    if np.max(np.abs(expected-previous)) < 1e-12:
        break
else:
    raise RuntimeError('IPF did not converge')
margin_error = max(float(np.max(np.abs(expected.sum(axis=a,keepdims=True)-target_margins[a]))) for a in range(3))
assert margin_error < 1e-9
mask = observed>0
lr = float(2*np.sum(observed[mask]*np.log(observed[mask]/expected[mask])))
result = {
    'execution_status':'portable independent verification; historical execution log not claimed',
    'input':str(INPUT), 'input_sha256':hashlib.sha256(INPUT.read_bytes()).hexdigest(),
    'genus_order':GENERA,'habitat_order':['sea-ice-associated','other'],
    'carriage_order':['present','absent'],'observed_counts':observed.astype(int).tolist(),
    'n_genomes':int(observed.sum()),'mantel_haenszel_common_OR':float(mh),
    'null_model':'[genus habitat][genus carriage][habitat carriage]',
    'alternative_model':'saturated [genus habitat carriage]',
    'method':'iterative proportional fitting; no pseudocount or continuity correction',
    'expected_counts_under_null':expected.tolist(),'iterations':iteration,
    'maximum_margin_error':margin_error,'likelihood_ratio_G2':lr,'df':2,
    'P_chi_square_2df':math.exp(-lr/2),
    'interpretation':'No detected heterogeneity; not evidence of equal effects. Exploratory unadjusted asymptotic P value.',
    'versions':{'python':platform.python_version(),'numpy':np.__version__},
    'P_implementation':'For df = 2, the chi-square survival function is exp(-G2/2).'}
(OUT/'association_recomputed.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
