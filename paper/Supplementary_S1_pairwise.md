# Supplementary S1. Pairwise comparisons behind the rankings of §6.5

The omnibus Friedman test reported in §6.5 establishes that the five algorithms are not all equal under a given objective. It does not establish which pairs differ, and we do not use it as if it did (deviation D9). This supplement supplies that layer.

**Method.** For each of the three objectives handed to the optimiser, the five algorithms are compared in all ten pairs. The unit of pairing is the seed: in a given seed, all five algorithms start from the same random state, so a pair is the two final solutions obtained under identical conditions. Pairing is by explicit seed identity, not by row order, because the archived rows were written back in completion order and the algorithm blocks are permuted relative to each other.

The test is the two-sided Wilcoxon signed-rank test on the external criterion (A1-normalised IAE, lower is better), with twelve paired observations per comparison. Multiplicity is controlled within each objective by the Holm step-down procedure over the ten pairs, at family-wise α = 0.05. We treat each objective as its own family because the three columns answer three separate questions and are reported separately.

`median ratio` is the ratio of the two algorithms' median external IAE; a value above 1 means the first algorithm in the pair has the larger (worse) median. `seeds favouring` counts the seeds in which the named algorithm attains the lower IAE, out of twelve; with n = 12 the two-sided Wilcoxon test cannot return a p below 2/4096 ≈ 0.00049.


## Literal-form index

| pair | median ratio | seeds favouring | W | p (raw) | p (Holm) | significant |
|---|---|---|---|---|---|---|
| OCO vs GWO | 4.11 | GWO (12/12) | 0.0 | 0.0005 | 0.0049 | yes |
| GWO vs HHO | 0.27 | GWO (12/12) | 0.0 | 0.0005 | 0.0049 | yes |
| DE vs GWO | 3.73 | GWO (11/12) | 1.0 | 0.0010 | 0.0078 | yes |
| PSO vs GWO | 3.08 | GWO (11/12) | 5.0 | 0.0049 | 0.0342 | yes |
| OCO vs DE | 1.10 | DE (8/12) | 21.0 | 0.1763 | 1.0000 | no |
| OCO vs HHO | 1.11 | HHO (7/12) | 25.0 | 0.3013 | 1.0000 | no |
| PSO vs DE | 0.83 | tied (6/12) | 26.0 | 0.3394 | 1.0000 | no |
| OCO vs PSO | 1.34 | OCO (7/12) | 28.0 | 0.4238 | 1.0000 | no |
| PSO vs HHO | 0.83 | tied (6/12) | 31.0 | 0.5693 | 1.0000 | no |
| DE vs HHO | 1.01 | tied (6/12) | 33.0 | 1.0000 | 1.0000 | no |

4 of the 10 pairs survive Holm correction in this column.


## Normalised index

| pair | median ratio | seeds favouring | W | p (raw) | p (Holm) | significant |
|---|---|---|---|---|---|---|
| DE vs GWO | 1.60 | GWO (12/12) | 0.0 | 0.0005 | 0.0049 | yes |
| GWO vs HHO | 0.67 | GWO (12/12) | 0.0 | 0.0005 | 0.0049 | yes |
| OCO vs GWO | 1.58 | GWO (11/12) | 1.0 | 0.0010 | 0.0078 | yes |
| PSO vs GWO | 1.63 | GWO (11/12) | 6.0 | 0.0068 | 0.0479 | yes |
| PSO vs DE | 1.02 | PSO (8/12) | 24.0 | 0.2661 | 1.0000 | no |
| DE vs HHO | 1.07 | HHO (8/12) | 25.0 | 0.3013 | 1.0000 | no |
| OCO vs DE | 0.99 | OCO (7/12) | 29.0 | 0.4697 | 1.0000 | no |
| OCO vs PSO | 0.97 | tied (6/12) | 30.0 | 0.5186 | 1.0000 | no |
| PSO vs HHO | 1.10 | HHO (8/12) | 32.0 | 0.6221 | 1.0000 | no |
| OCO vs HHO | 1.06 | tied (6/12) | 33.0 | 0.6772 | 1.0000 | no |

4 of the 10 pairs survive Holm correction in this column.


## Constrained (A1)

| pair | median ratio | seeds favouring | W | p (raw) | p (Holm) | significant |
|---|---|---|---|---|---|---|
| OCO vs GWO | 0.66 | OCO (12/12) | 0.0 | 0.0005 | 0.0049 | yes |
| GWO vs HHO | 1.32 | HHO (11/12) | 2.0 | 0.0015 | 0.0132 | yes |
| OCO vs HHO | 0.87 | OCO (10/12) | 4.0 | 0.0034 | 0.0273 | yes |
| DE vs GWO | 0.79 | DE (11/12) | 4.0 | 0.0034 | 0.0273 | yes |
| OCO vs DE | 0.84 | OCO (10/12) | 5.0 | 0.0049 | 0.0293 | yes |
| PSO vs GWO | 0.86 | PSO (10/12) | 12.0 | 0.0342 | 0.1709 | no |
| OCO vs PSO | 0.77 | OCO (8/12) | 14.0 | 0.0522 | 0.2090 | no |
| PSO vs HHO | 1.13 | tied (6/12) | 33.0 | 0.6772 | 1.0000 | no |
| DE vs HHO | 1.04 | DE (7/12) | 33.0 | 0.6772 | 1.0000 | no |
| PSO vs DE | 1.09 | tied (6/12) | 34.0 | 0.7334 | 1.0000 | no |

5 of the 10 pairs survive Holm correction in this column.


## What this changes, and what it does not

**Under both weighted indices the separation is entirely one-sided.** GWO beats each of the other four after correction, in every pair and in 11 or 12 of the 12 seeds, while none of the 6 pairs among those four separate in either column. So the reversal reported in §6.5 does not rest on a graded ordering of five algorithms. It rests on one algorithm at one end and four that are statistically indistinguishable from each other at the other.

**Under the constrained objective the picture is less clean.** GWO is worse than OCO, HHO and DE after correction, but PSO against GWO does not separate (p = 0.034 raw, 0.171 corrected) and neither does OCO against PSO. The claim "OCO first, GWO last" under A1 therefore holds at both ends of the ordering and not across the middle.

Two consequences for how §6.5 should be read. The ranking statements there are orderings of medians; this supplement adds where those orderings are statistically separated and where they are not. And the absence of separation among four algorithms under the weighted index is itself informative: a study that read seed-level means under those objectives as "A outperforms B" would be reporting a difference this design cannot distinguish from noise.


Pairing and correction do not change any p in a direction that helps us: Holm can only inflate. What it removes are the pairs we had no business calling differences.


These tests concern the *external* criterion only. They say nothing about whether one optimiser searches better than another in general, which is a different question and not one our design answers (§8).
