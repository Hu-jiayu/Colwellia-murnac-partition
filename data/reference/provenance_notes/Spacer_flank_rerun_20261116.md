# Spacer and flank analysis correction — 2026-11-16

This is a new, corrected analysis. It supersedes the earlier rebuild and does not reproduce an archived original implementation.

## Corrections
The old implementation compared coordinate-left with coordinate-left regardless of locus direction. All 24 opposite-strand pairs were therefore zero, while all 21 same-strand pairs were positive. Canonical k-mers alone do not align the two flanks. The corrected implementation exchanges the sides and reverse-complements both sequences for negative-strand loci.

The previous summary.json reported P = 1.0, contrary to this note's former P = 0.0032 claim. Comparing a median over 45 double-flank scores against 315 individual random-window scores was not a matched null test. Neither value is retained as the manuscript result.

## Executed analysis
Spacers are extracted between the CDS coordinates. Canonical 15-mers omit every non-ACGT-containing word. The 34 spacers comprise 23 short (213–266 bp), one intermediate (322 bp), and ten long (499–504 bp) loci. The intermediate is not included in either within-class pair distribution.

All long-class loci have complete 2-kb flanks on both sides. Flanks are aligned to cphA coding direction before pair comparison. The observed statistic is the median over 45 pairs of the mean of the two corresponding flank Jaccards.

The null has 999 replicates with Python random.Random seed 20261116. Per replicate, each of the ten genomes supplies one random block matching its observed locus length plus 4 kb. Starts are sampled uniformly over all eligible positions across contigs. Blocks overlapping the observed locus or its two flanks are excluded. The same genome's sampled block is reused in every pair, retaining shared-genome dependence. Each replicate repeats the complete 45-pair statistic. P uses the upper tail with the plus-one correction. This tests the chosen genomic-window background; it is not a test of horizontal transfer or selection, and it does not match random windows for coding content or GC content.

## Current results
- Long-class spacers: 45 pairs, median Jaccard 0.4862385321 (48.6%).
- Short-class within-genus spacers: 126 pairs (105 Cognaticolwellia, 21 Colwellia), median 0.04680461045 (4.7%). Across all 253 short-class pairs, including between-genus comparisons, the median is 0.00495049505; these are different summaries.
- Long-class flanks: 45/45 nonzero pairs; median pairwise mean Jaccard 0.4876018055, range 0.1330960325–0.9589570256.
- Null: 999 replicate statistics, each 0.0; zero at or above the observation; P = 0.001. There are 9,990 sampled genome blocks and 44,955 derived pair comparisons, not 44,955 independent null replicates.
- The old seven/two/one subgroup similarity ranges were removed from the active Results because they were not established by this corrected analysis.

## Files and execution
Run `python3 scripts/09_spacer_flank_analysis.py` from this directory, or use --loci, --genomes and --out to set paths. Defaults are recorded by --help.

- outputs/spacer_15mer_jaccard.tsv: all short/long pair scores, with genus labels and within-genus indicator.
- outputs/flank_background_comparisons.tsv: 45 observed, correctly oriented pair scores plus pairwise background medians.
- outputs/flank_null_replicates.tsv: 999 full-statistic null replicates.
- outputs/flank_random_windows.tsv: coordinates for every sampled block (0-based, half-open).
- outputs/summary.json: exact summary statistics, parameters and input hashes.

## Verification
The implementation checks spacer lengths, same-contig and same-strand CDSs, complete flank lengths, unique genomes and expected length classes. Helper checks cover reverse-complement invariance and eligible-start boundaries. An independent string-based k-mer calculation verified all 45 observed scores; all 9,990 sampled blocks passed boundary, length and exclusion checks. First and last null replicates were independently reconstructed from saved coordinates, and P was recalculated from the saved null statistics.
