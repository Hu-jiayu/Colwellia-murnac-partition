#!/usr/bin/env python3
"""Reanalyse cphB-cphA spacers and orientation-aligned 2-kb flanks.

The genomic-window null uses one random, locus-length-matched block per genome
per replicate, reusing its two flanks across all 45 genome pairs. Thus each null
replicate reproduces the observed statistic and shared-genome dependence. This
is an exploratory genomic-location comparison, not a test of transfer or selection.
Run with --help for input/output paths. Standard-library Python only.
"""
import argparse
import bisect
import csv
import hashlib
import json
import random
import statistics
from collections import Counter
from itertools import combinations
from pathlib import Path

K = 15
FLANK = 2000
BASE = {'A': 0, 'C': 1, 'G': 2, 'T': 3}


def kmers(seq, k=K):
    """Canonical two-bit k-mers; reset on every non-ACGT character."""
    forward = reverse = valid = 0
    mask = (1 << (2 * k)) - 1
    shift = 2 * (k - 1)
    result = set()
    for char in seq.upper():
        code = BASE.get(char)
        if code is None:
            forward = reverse = valid = 0
            continue
        forward = ((forward << 2) | code) & mask
        reverse = (reverse >> 2) | ((3 - code) << shift)
        valid += 1
        if valid >= k:
            result.add(min(forward, reverse))
    return result


def revcomp(seq):
    return seq.upper().translate(str.maketrans('ACGT', 'TGCA'))[::-1]


def jaccard(a, b):
    if not a or not b:
        raise ValueError('Empty k-mer set: cannot score as absence of similarity')
    intersection = len(a & b)
    return intersection / (len(a) + len(b) - intersection)


def load_fasta(path):
    records = {}
    name = None
    chunks = []
    with path.open() as handle:
        for line in handle:
            if line.startswith('>'):
                if name is not None:
                    records[name] = ''.join(chunks).upper()
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line.strip())
    if name is not None:
        records[name] = ''.join(chunks).upper()
    return records


def oriented_flanks(sequence, lo, hi, strand):
    """0-based half-open locus; order flanks by cphA transcription direction."""
    if lo < FLANK or hi + FLANK > len(sequence):
        raise ValueError('Incomplete 2-kb flank; do not silently truncate')
    left, right = sequence[lo-FLANK:lo], sequence[hi:hi+FLANK]
    assert len(left) == len(right) == FLANK
    if strand == '+':
        return left, right
    if strand == '-':
        return revcomp(right), revcomp(left)
    raise ValueError('Unknown strand')


def write_tsv(path, rows):
    with path.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)


def sampling_intervals(contigs, span, excluded_contig, excluded_lo, excluded_hi):
    """Uniform over all starts whose full block avoids the observed locus+flanks."""
    intervals, cumulative = [], []
    total = 0
    for name, seq in contigs.items():
        stop = len(seq) - span + 1  # exclusive end of integer start range
        if stop <= 0:
            continue
        if name == excluded_contig:
            # [start, start+span) may end at excluded_lo or start at excluded_hi.
            candidates = [(0, min(stop, excluded_lo-span+1)),
                          (max(0, excluded_hi), stop)]
        else:
            candidates = [(0, stop)]
        for start, end in candidates:
            if end > start:
                intervals.append((name, start, end))
                total += end - start
                cumulative.append(total)
    if total == 0:
        raise ValueError('No eligible random genomic block')
    return intervals, cumulative


def sample_block(rng, intervals, cumulative):
    draw = rng.randrange(cumulative[-1])
    index = bisect.bisect_right(cumulative, draw)
    name, start, end = intervals[index]
    offset = draw - (cumulative[index-1] if index else 0)
    assert start + offset < end
    return name, start + offset


def pair_scores(sets, pairs):
    return [(jaccard(sets[i][0], sets[j][0]) +
             jaccard(sets[i][1], sets[j][1])) / 2 for i, j in pairs]


def validate_helpers():
    test = 'ACGTACGTTGCAATGCCGATGCGGCTTACGTAGTACCGAT'
    assert kmers(test) == kmers(revcomp(test))
    assert kmers(test+'NNR'+test) == kmers(test)
    seq = ('ACGTTGCA' * 600) + test + ('TATGCCGA' * 600)
    lo, hi = 2100, 6100
    a = oriented_flanks(seq, lo, hi, '+')
    b = oriented_flanks(revcomp(seq), len(seq)-hi, len(seq)-lo, '-')
    assert a == b, 'Locus orientation alignment failed'
    ranges, sums = sampling_intervals({'a': 'A'*100}, 10, 'a', 30, 60)
    allowed = {x for name, start, end in ranges for x in range(start, end)}
    expected = {x for x in range(91) if x+10 <= 30 or x >= 60}
    assert allowed == expected and sums[-1] == len(expected)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    project = Path('/Users/hujiayu/Desktop/cursor/12_case_Colwellia')
    parser.add_argument('--loci', type=Path, default=project/'Colwellia_8/机制深化_20261017/results/cyanophycin_34_loci_sequence_verified.tsv')
    parser.add_argument('--genomes', type=Path, default=project/'data/01Colwellia_113')
    parser.add_argument('--out', type=Path, default=Path(__file__).resolve().parents[1]/'outputs')
    parser.add_argument('--replicates', type=int, default=999)
    parser.add_argument('--seed', type=int, default=20261116)
    args = parser.parse_args()
    if args.replicates < 1:
        parser.error('--replicates must be positive')
    validate_helpers()
    args.out.mkdir(parents=True, exist_ok=True)
    with args.loci.open() as handle:
        loci = list(csv.DictReader(handle, delimiter='\t'))
    records, cache, hashes = [], {}, {}
    for row in loci:
        matrix, tip = row['matrix_name'], row['tree_tip']
        path = args.genomes / (matrix + '.fna')
        cache[matrix] = load_fasta(path)
        hashes[matrix] = hashlib.sha256(path.read_bytes()).hexdigest()
        assert row['cphA_contig'] == row['cyanophycinase_contig']
        assert row['cphA_strand'] == row['cyanophycinase_strand']
        contig = tip + '.c' + row['cphA_contig'].split('_')[-1]
        sequence = cache[matrix][contig]
        a0, a1 = int(row['cphA_start'])-1, int(row['cphA_end'])
        b0, b1 = int(row['cyanophycinase_start'])-1, int(row['cyanophycinase_end'])
        spacer = sequence[a1:b0] if a1 <= b0 else sequence[b1:a0]
        assert len(spacer) == int(row['intergenic_bp']), tip
        length = len(spacer)
        if 213 <= length <= 266:
            cls = 'short'
        elif length == 322:
            cls = 'intermediate'
        elif 499 <= length <= 504:
            cls = 'long'
        else:
            raise ValueError(f'Unexpected spacer length: {tip}, {length}')
        records.append(dict(tip=tip, matrix=matrix, genus=row['genus'], contig=contig,
                            lo=min(a0,b0), hi=max(a1,b1), strand=row['cphA_strand'],
                            spacer=spacer, class_=cls))
    assert len({r['tip'] for r in records}) == len(records) == 34
    spacer_rows = []
    for cls in ('short', 'long'):
        sub = [r for r in records if r['class_'] == cls]
        for a, b in combinations(sub, 2):
            ka, kb = kmers(a['spacer']), kmers(b['spacer'])
            overlap = len(ka & kb)
            spacer_rows.append(dict(class_=cls, tip1=a['tip'], tip2=b['tip'],
                genus1=a['genus'], genus2=b['genus'], same_genus=a['genus']==b['genus'],
                len1=len(a['spacer']), len2=len(b['spacer']), jaccard=jaccard(ka,kb),
                containment=overlap/min(len(ka),len(kb)), shared_of_larger=overlap/max(len(ka),len(kb))))
    long = sorted([r for r in records if r['class_']=='long'], key=lambda r: r['tip'])
    assert len(long) == 10
    pairs = list(combinations(range(len(long)), 2))
    observed_sets, samplers = [], []
    for r in long:
        sequence = cache[r['matrix']][r['contig']]
        flank_seqs = oriented_flanks(sequence, r['lo'], r['hi'], r['strand'])
        observed_sets.append(tuple(kmers(s) for s in flank_seqs))
        span = r['hi'] - r['lo'] + 2*FLANK
        samplers.append(sampling_intervals(cache[r['matrix']],span,r['contig'],r['lo']-FLANK,r['hi']+FLANK))
    observed = pair_scores(observed_sets, pairs)
    observed_median = statistics.median(observed)
    rng = random.Random(args.seed)
    null_rows, window_rows = [], []
    null_by_pair = [[] for _ in pairs]
    for rep in range(1,args.replicates+1):
        random_sets = []
        for r, sampler in zip(long,samplers):
            name, start = sample_block(rng,*sampler)
            span = r['hi']-r['lo']+2*FLANK
            lo,hi = start+FLANK,start+FLANK+r['hi']-r['lo']
            if name == r['contig']:
                assert start+span <= r['lo']-FLANK or start >= r['hi']+FLANK
            sequences = oriented_flanks(cache[r['matrix']][name],lo,hi,r['strand'])
            random_sets.append(tuple(kmers(s) for s in sequences))
            window_rows.append(dict(replicate=rep,tip=r['tip'],contig=name,block_start_0based=start,
                                    block_end_exclusive=start+span,strand=r['strand']))
        values = pair_scores(random_sets,pairs)
        for target,value in zip(null_by_pair,values):
            target.append(value)
        null_rows.append(dict(replicate=rep,median_pairwise_mean_flank_jaccard=statistics.median(values)))
        if rep % 100 == 0:
            print(f'Completed {rep}/{args.replicates} null replicates',flush=True)
    flank_rows = []
    for index,(i,j) in enumerate(pairs):
        flank_rows.append(dict(tip1=long[i]['tip'],tip2=long[j]['tip'],
            same_original_strand=long[i]['strand']==long[j]['strand'],
            upstream_jaccard=jaccard(observed_sets[i][0],observed_sets[j][0]),
            downstream_jaccard=jaccard(observed_sets[i][1],observed_sets[j][1]),
            mean_flank_jaccard=observed[index],random_pair_median=statistics.median(null_by_pair[index])))
    null_values=[r['median_pairwise_mean_flank_jaccard'] for r in null_rows]
    exceedances=sum(v>=observed_median for v in null_values)
    summary=dict(analysis_version='orientation_aligned_genome_block_null_v2',k=K,flank_bp=FLANK,
        seed=args.seed,null_replicates=args.replicates,null_statistic='median of 45 pairwise means of two corresponding flank Jaccards',
        null_sampling='one locus-length-matched block per genome per replicate, uniform over eligible starts, excluding observed locus and flanks; reused across all pairs',
        long_flank_pairs=len(pairs),long_flank_nonzero_pairs=sum(v>0 for v in observed),
        long_flank_observed_median=observed_median,long_flank_observed_min=min(observed),long_flank_observed_max=max(observed),
        null_median=statistics.median(null_values),null_max=max(null_values),n_null_ge=exceedances,
        P_background=(exceedances+1)/(args.replicates+1),
        random_pair_comparisons=args.replicates*len(pairs),random_genome_blocks=args.replicates*len(long),
        warning='Exploratory genomic-window randomisation; does not establish horizontal transfer, selection or population-independent replication.',
        loci_sha256=hashlib.sha256(args.loci.read_bytes()).hexdigest(),genome_sha256=hashes)
    for cls in ('short','long'):
        sub=[r for r in spacer_rows if r['class_']==cls]
        within=[r for r in sub if r['same_genus']]
        summary.update({f'spacer_{cls}_pairs':len(sub),f'spacer_{cls}_median_jaccard':statistics.median(r['jaccard'] for r in sub),
                        f'spacer_{cls}_within_genus_pairs':len(within),
                        f'spacer_{cls}_within_genus_median_jaccard':statistics.median(r['jaccard'] for r in within),
                        f'spacer_{cls}_within_genus_pair_counts':dict(Counter(r['genus1'] for r in within))})
    write_tsv(args.out/'spacer_15mer_jaccard.tsv',spacer_rows)
    write_tsv(args.out/'flank_background_comparisons.tsv',flank_rows)
    write_tsv(args.out/'flank_null_replicates.tsv',null_rows)
    write_tsv(args.out/'flank_random_windows.tsv',window_rows)
    (args.out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps({k:v for k,v in summary.items() if 'sha256' not in k},indent=2))


if __name__ == '__main__':
    main()
