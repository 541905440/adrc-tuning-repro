# Supplementary S5 — tables moved from the main text

Six tables of the main text are carried here instead, where the article keeps fourteen. Nothing
was recomputed and no number changed: each is the same table, moved because a 6000-word article
carries fourteen more comfortably than twenty, and because each of the six is quoted term by
term in the sentence that cites it. Table numbers here are S1–S6, cited from the main text at
§5.3, §5.5, §6.2, §6.3 and §6.4; Table S7 is a new supplementary table for the 2 × 2 follow-up
of §6.4 (S5.7), Table S8 re-scores the same 240 final solutions on three non-IAE error
criteria (S5.8), Table S9 is the leave-HHO-out budget sensitivity of §6.1 and D3 (S5.9), and Table
S10 is the pre-registered three-level factorial with a second objective re-optimised (S5.10).

---

## S5.1 The regression behind §5.3 (Table S1)

Two models of the same 200 Latin-hypercube points on the same objective, the first in
coefficient coordinates `(ln b11, ln b12, a1, a2, ln δ)` and the second in gain coordinates
`(ln g11, ln g12, a1, a2, ln δ)`. The main text quotes the four changes; the table is the pair
of specifications they come from, on both plants.

**Table S1.** Significance of the two nonlinearity parameters in coefficient and in gain
coordinates, and the variance the gain pair explains in each.

| plant | `|t|` of `a1`, coefficient → gain | `|t|` of `a2`, coefficient → gain | pair explained, `(b,b)` → `(g,g)` |
|---|---|---|
| A: `ωn`=1.73, `ζ`=0.58 | 4.11 → **0.25** | 5.15 → **0.37** | 17.9% → 36.2% |
| B: `ωn`=2.83, `ζ`=1.00 | 9.72 → **3.69** | 12.93 → **4.55** | 19.3% → **63.6%** |

Under the literal branch the same regression gives `a1` 7.0 → 7.3 and `a2` 11.1 → 6.6, so the
substitution removes half of one parameter's significance there and none of the other's; those
four values are read from panel (a) of Figure 4 rather than from this table, which reports the
continuous branch only.

Because `ln g = ln b + (a−1)·ln δ`, the coefficient-coordinate model omits the two interaction
terms `a1·ln δ` and `a2·ln δ`. Adding them, centred on the mean of `ln δ` so that the main effects
are read at that mean, leaves the contrast as it stands (`reg_interaction_check.py`,
`results/reg_interaction_check.json`):

| plant | coefficient coordinates, `|t|` `a1`/`a2` | gain coordinates, `|t|` `a1`/`a2` | R², base → with interactions |
|---|---|---|---|
| A | 4.33 / 5.35 | 0.36 / 0.34 | 0.359 → 0.390 (both coordinates) |
| B | 10.32 / 13.61 | 3.85 / 4.45 | 0.686 / 0.702 → 0.714 |

The uncentred interaction model reads its main effects at `δ = 1`, outside the sampled range
(`δ ∈ [0.01, 0.2]`), and its coefficient specification returns `|t|` 1.76 and 1.15 on A and 1.30
and 3.35 on B; centred and uncentred specifications have the same span and an identical R², so
this is a change of the point at which the main effect is read, not a loss of the effect.

Out of sample, the same 200 points were split into five folds, repeated 20 times with a fixed
partition shared by both coordinates and both specifications (`cv_coordinate_models.py`,
`results/coordinate_cv.json`). Pooled out-of-fold R² of `ln J`:

| plant | coefficients, base → + interactions | gains, base → + interactions |
|---|---|---|
| A | 0.300 → 0.320 | 0.315 → 0.320 |
| B | 0.665 → 0.686 | 0.682 → 0.686 |

The two coordinates predict equally: with the interaction terms the out-of-fold R² is identical
on each plant (0.320 on A, 0.686 on B), so the fall in `|t|` is a re-description of one fit
rather than a change of predictive content.

---

## S5.2 The pinned-breakpoint contrast, arm by arm (Table S2)

The arms below were run before the matched attainable set of S4.10 and do not hold the attainable
set fixed (S4.6 records that 97% and 88% of their gain-coordinate solutions lie outside the
coefficient box). They are retained for audit: the main text quotes none of them as a coordinate
effect, and the matched test of S4.10 reverses their sign. Ratios are differences of medians of
per-seed paired ratios over 60 pairs per arm, with the count of pairs that improved.

**Table S2.** The pinned-breakpoint contrast decomposed by arm (attainable sets not matched).

| arm | median Δlog₁₀ IAE | ratio | p | better / worse |
|---|---|---|---|---|
| **A**, `wide_fix` → `gdr2_fix`, `δ` fixed | −0.0154 | 1.036× | 2.4×10⁻⁸ | 54 / 6 |
| **A**, `δ` term (paired-median contrast, not additive) | −0.0072 | 1.017× | 1.2×10⁻² | 41 / 19 |
| **A**, total, widened → gain coordinate | −0.0213 | 1.050× | 1.9×10⁻⁸ | 55 / 5 |
| **B**, `wide_fix` → `gdr2_fix`, `δ` fixed | −0.0122 | 1.029× | 9.4×10⁻⁸ | 52 / 8 |
| **B**, `δ` term | −0.0095 | 1.022× | 2.3×10⁻³ | 39 / 21 |
| **B**, total | −0.0193 | 1.045× | 1.6×10⁻⁹ | 53 / 7 |

---

## S5.3 Which channel carries the widened-set total (Table S3)

One channel is freed at a time with the other held, on plant A. These shares partition the
widened-attainable-set total of Table S2 and are not a coordinate effect at fixed attainability
(S4.7, S4.8, S4.10).

**Table S3.** Share of the widened-attainable-set total obtained by freeing the control gain
alone, the derivative gain alone, and both.

| channel set free, plant A | median Δlog₁₀ IAE | ratio | p | share of the full effect |
|---|---|---|---|---|
| control gain `g11` only | −0.0218 | 1.052× | 6.9×10⁻⁹ | **103%** |
| derivative gain `g12` only | −0.0001 | 1.000× | 0.68 | **0%** |
| both (= gain coordinate) | −0.0213 | 1.050× | — | 100% |

The share above 100% is not an error: the control-gain arm reaches 0.0218 against the full
effect's 0.0213, a difference of one seed pairing, and is reported as it stands rather than
clipped (§10.1).

---

## S5.4 The pre-registered criteria and their verdicts (Table S4)

The thresholds were written into the analysis script before the runs. Three of the four
verdicts are quoted in the main text, H-A and H-D as failures and H-C as untestable; the
table is the register they sit in, unchanged and including the two that fail.

**Table S4.** The four pre-registered criteria, the observed values, and the verdict of each.

| id | criterion | observed | verdict |
|---|---|---|---|
| **H-A** | η²(Alg) > 0.10 | **0.0013** | **FAIL** |
| **H-B** | η²(Fit) > η²(Alg) | 0.977 > 0.0013 | **PASS** |
| **H-C** | η²(Fal) > 0.10 | — | **not testable (D2)** |
| **H-D** | Ση² < 0.60 | 0.979 (Alg + Fit) | **FAIL** |

---

## S5.5 Is the external criterion neutral (Table S5)

The 120 final solutions re-scored on a criterion neither fitness optimises, under three
variants of the held-out scenario. The main text quotes η²(Fit) = 0.970–0.972, η²(Alg) =
0.0019–0.0027, and the factor of 1.4 to 2.0 that the circularity bought the original criterion.
The literal-form cell of §6.5 lies outside this re-run; the 69× of Table 10 is the literal cell
against the A1 cell on the original criterion, both from that table, and the re-scoring here
changes only the A1 side, so it does not enter the 69×.

**Table S5.** Decomposition of the held-out criterion: nominal excitation, and a 20% gain error
in either direction between plant and model.

| criterion | η²(Alg) | η²(Fit) | η²(Alg×Fit) | residual | η²(Fit)/η²(Alg) |
|---|---|---|---|---|---|
| original (A1-normalised IAE) | 0.0013 | 0.977 | 0.0079 | 0.014 | 730 |
| held out, nominal plant | 0.0019 | 0.972 | 0.0088 | 0.018 | 520 |
| held out, plant gain +20% | 0.0019 | 0.970 | 0.0095 | 0.018 | 500 |
| held out, plant gain −20% | 0.0027 | 0.972 | 0.0065 | 0.019 | 360 |

---

## S5.6 The algorithm effect within each cell (Table S6)

The simple effects behind the pooled η²(Alg) = 0.0013 of §6.4, which is small because the cells
rank the five algorithms differently rather than because the algorithms are alike. The first
two rows are the cells of Table 8; the last two are the remaining cells of the 2 × 2 follow-up
(S5.7).

**Table S6.** Within-cell algorithm effect on the external criterion, and the spread of the
five algorithm medians in each cell.

| subsample | η²(Alg) (simple effect) | spread of algorithm medians |
|---|---|---|
| $J_{F0}$ cell, normalised ((W, P)) | 0.4157 | 1.63× |
| A1 cell ((I, C)) | 0.3733 | 1.52× |
| (W, C): weighted index, constrained dominance | 0.4565 | 2.03× |
| (I, P): normalised IAE only | 0.5764 | 1.87× |

---

## S5.7 Scoring expression against feasibility handling: a 2 × 2 on plant A (Table S7)

Table 8 changes two things between its cells: the expression minimised (the normalised
weighted index $J_{F0}$ against the normalised IAE) and the way feasibility enters (only a
penalty against Deb's constrained dominance rule). Factor Fit in Table 9 therefore mixes a
scoring effect with a feasibility-treatment effect. The 2 × 2 below separates them on plant A:
five algorithms, twelve seeds and 420 evaluations per run on the same nine-dimensional box as
§6, with log₁₀ of the external criterion (the A1-normalised IAE) as response. The two cells
already in Table 10 supply (W, P) and (I, C); the other two were run for this supplement (120
runs, 60 per cell). S is the scoring expression (I: normalised IAE only; W: component-normalised
index); F is the feasibility treatment (P: penalty only; C: Deb's constrained dominance rule
with the four constraints of Table 3).

**Table S7.** External criterion in the 2 × 2 scoring × feasibility design, plant A (60 runs per
cell). Here `C` denotes the constrained feasibility level (Deb dominance), not the 2000 N effort
clip of §4.2.

| cell | scoring | feasibility | median log₁₀ IAE | median IAE | feasible | within-cell η²(alg) |
|---|---|---|---:|---:|---:|---:|
| (W, P) | weighted index, normalised | penalty only | −2.233 | 0.00585 | 77% | 0.416 |
| (W, C) | weighted index, normalised | constrained dominance | −2.286 | 0.00518 | 100% | 0.457 |
| (I, P) | normalised IAE only | penalty only | −3.839 | 0.000145 | 0% | 0.576 |
| (I, C) | normalised IAE only | constrained dominance (A1) | −3.679 | 0.000209 | 100% | 0.373 |

ANOVA of log₁₀ IAE, balanced 2 × 2 × 5 with 12 seeds (n = 240; marginal SS from the full model,
residual df = 220):

| term | SS | df | MS | F | η² |
|---|---:|---:|---:|---:|---:|
| S (scoring expression) | 125.76 | 1 | 125.76 | 13 710 | 0.966 |
| F (feasibility treatment) | 0.0025 | 1 | 0.0025 | 0.28 | 0.00002 |
| S × F | 0.7094 | 1 | 0.7094 | 77.3 | 0.0054 |
| alg | 0.1652 | 4 | 0.0413 | 4.50 | 0.0013 |
| S × alg | 1.4543 | 4 | 0.3636 | 39.6 | 0.0112 |
| F × alg | 0.0622 | 4 | 0.0155 | 1.69 | 0.0005 |
| S × F × alg | 0.0459 | 4 | 0.0115 | 1.25 | 0.0004 |
| residual | 2.0180 | 220 | 0.00917 | — | 0.0155 |
| total | 130.22 | 239 | — | — | 1.000 |

On ranks the shares are η²(S) = 0.750, η²(F) = 0.0014, η²(S × F) = 0.037, η²(alg) = 0.0075,
η²(S × alg) = 0.086, η²(F × alg) = 0.002 and η²(S × F × alg) = 0.0048, with residual 0.111.
Within every cell the five algorithms differ (Friedman p = 2.3×10⁻⁴, 8.2×10⁻⁵, 5×10⁻⁶ and
1.9×10⁻⁴ for (W, P), (W, C), (I, P), (I, C)).

Read from Table S7: the scoring expression carries 97% of the variance; the feasibility
treatment carries none as a main effect, because it acts in opposite directions in the two
scoring cells. Under the weighted index the constrained dominance raises feasibility from 77%
to 100% and lowers the median IAE 1.13× (0.00585 to 0.00518); under IAE-only scoring it raises
feasibility from 0 to 100% at the cost of a 1.44× higher median IAE (0.000145 to 0.000209).
What the constraints change is the deliverability of a solution, not the ranking the score
induces. The 0.977 of Table 9 is therefore the scoring expression's share; the feasibility
treatment, which the phrase "fitness function" bundles with it, is not where that variance
lies.

### The 2 × 2 on a criterion no cell optimises

The same 240 final solutions were re-scored on the held-out criterion of §6.3
(`neutral_criterion.py`; 12 s horizon, two-step reference, reversed disturbance, and plant
gain 1.00, 1.20 and 0.80 in the three variants N0, N+, N−), none of which is the objective of
any cell, and the same balanced ANOVA was repeated (`analyze_stage12_heldout.py`,
`results/stage12_heldout.json`):

| variant | η²(S) | η²(F) | η²(S × F) | η²(alg) | η²(S × alg) | residual |
|---|---:|---:|---:|---:|---:|---:|
| N0 | 0.961 | 0.0000 | 0.0058 | 0.0015 | 0.0119 | 0.0189 |
| N+ (gain ×1.20) | 0.686 | 0.0016 | 0.0007 | 0.0078 | 0.0110 | 0.2846 |
| N− (gain ×0.80) | 0.841 | 0.0097 | 0.0002 | 0.0060 | 0.0352 | 0.0831 |

On ranks the scoring factor carries η²(S)=0.750, 0.725 and 0.720, the algorithm 0.0071,
0.0105 and 0.0100. The scoring expression keeps its share on a criterion it does not
optimise, the feasibility treatment stays at or below 0.010 and the algorithm at or below
0.008 in log-units; the drop of η²(S) under N+ and N− moves into the residual (plant
mismatch), not into feasibility.

---

## S5.8 Three non-IAE criteria on the same 240 final solutions (Table S8)

Both the external criterion of §6 and its held-out variants (S5.5) are `mean|e|/(r·T)`, the
same error functional the A1 cell minimises, so the scoring share of §6.3–§6.4 could in part
be that alignment rather than the scoring expression itself. The 240 final solutions of S5.7
were therefore re-scored without re-optimisation on three criteria that are not the IAE:

```
ITAE = mean(t·|e|) / (r·T²)      time-weighted L1
RMSE = sqrt(mean e²) / r         instantaneous L2
PEAK = max|ref − y| / r          L∞, t ≥ 1.2 s
```

PEAK is read from 1.2 s onward because at the step instant `e = r` for every controller, so
the instantaneous maximum is identical across all 240 runs; the later window starts 0.2 s
after the 1 s step. None of the 240 diverged (a diverged run would have been given the fixed
penalty 10³). The parameters are those archived by the runs themselves
(`analyze_stage12_noniae.py`, `results/stage12_noniae.json`), and the balanced 2 (S) × 2 (F)
ANOVA of S5.7 was repeated on log₁₀ of each criterion.

**Table S8.** The same 240 final solutions scored on three non-IAE criteria; ANOVA on log₁₀
(marginal SS from the full model, residual df = 220).

| criterion | η²(S) | F(S) | η²(F) | F(F) | η²(S×F) | η²(alg) | η²(S×alg) | η²(F×alg) | η²(S×F×alg) | residual |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| ITAE | 0.9504 | 8793 | 0.0001 | 1.37 | 0.0053 | 0.0030 | 0.0162 | 0.0008 | 0.0005 | 0.0238 |
| RMSE | 0.9696 | 17 221 | 0.0002 | 4.36 | 0.0070 | 0.0063 | 0.0040 | 0.0002 | 0.0002 | 0.0124 |
| PEAK | 0.9037 | 3036 | 0.0000 | 0.04 | 0.0018 | 0.0053 | 0.0219 | 0.0009 | 0.0009 | 0.0655 |

On ranks the same ordering holds: scoring carries η²(S) = 0.7500 in all three criteria,
feasibility 0.0003, 0.0167 and 0.0018, the algorithm 0.0097, 0.0385 and 0.0074, with S × alg
0.079, 0.012 and 0.084 and residual 0.129, 0.090 and 0.143.

Cell medians, descriptive:

| criterion | (W, P) | (W, C) | (I, P) | (I, C) |
|---|---:|---:|---:|---:|
| ITAE, ×10⁻³ | 1.177 | 0.998 | 0.0178 | 0.0250 |
| RMSE | 0.1794 | 0.1630 | 0.0277 | 0.0326 |
| PEAK | 0.8480 | 0.7646 | 0.00666 | 0.00937 |

The pattern of Table S7 does not depend on the IAE family: scoring carries 0.904–0.970 of the
variance, the feasibility treatment at most 0.0002 (F ≤ 4.4), the algorithm 0.0030–0.0063. The
two cells with the normalised-IAE objective stay below the weighted-index cells on every
criterion (5× or more on RMSE, 40× or more on ITAE and PEAK), under the same feasibility split
(0% against 100%, Table S7). The 0.977 of Table 9 is therefore not a property of sharing the
IAE form with the A1 criterion.

---

## S5.9 Leave-HHO-out sensitivity of the 2 × 2 ANOVA (Table S9)

HHO consumed 708–816 objective evaluations against 420 for OCO, PSO, DE and GWO (Table 8, D3).
The archives hold only terminal `J_ext` values, not budget-truncated trajectories, so a truncation
to 420 cannot be reconstructed offline. The available sensitivity is to drop HHO entirely and
repeat the log₁₀(`J_ext`) ANOVA of the 2 × 2 in §6.4 and S5.7 on the remaining four algorithms × 12 seeds × four cells
(n = 192). Effect coding is rebuilt with the last *present* algorithm as reference, so removing
HHO does not leave an empty reference column.

**Table S9.** The 2 × 2 factorial with and without HHO; marginal η² and F on log₁₀(`J_ext`).

| term | all five (n = 240) η² | all five F | without HHO (n = 192) η² | without HHO F |
|---|---:|---:|---:|---:|
| S (scoring: I vs W) | 0.96577 | 13 710.5 | 0.96120 | 9 666.9 |
| F (feasibility: C vs P) | 0.00002 | 0.28 | 0.00000 | 0.03 |
| Alg | 0.00127 | 4.50 | 0.00106 | 3.55 |
| S × F | 0.00545 | 77.3 | 0.00654 | 65.8 |
| S × Alg | 0.01117 | 39.6 | 0.01301 | 43.6 |
| F × Alg | 0.00048 | 1.69 | 0.00041 | 1.39 |
| S × F × Alg | 0.00035 | 1.25 | 0.00027 | 0.92 |
| residual | 0.01550 | — | 0.01750 | — |

The four cells' within-cell algorithm share (Table S6) changes as follows when HHO is removed:
(W, P) 0.4157 → 0.4214, (W, C) 0.4565 → 0.3932, (I, P) 0.5764 → 0.6566, (I, C) 0.3733 → 0.4024.
The scoring share moves by less than half a percentage point, the feasibility main effect stays
at zero, and the pooled algorithm share stays near 0.001. The unequal budget therefore does not
drive the headline attribution; three of the four within-cell shares stay in the 39–66% band,
and the 37–42% range quoted for the 120-run factorial from the four-algorithm cells remains
representative. Reproduce with `analyze_hho_budget.py` → `results/hho_budget_sensitivity.json`.
This is a deletion sensitivity, not an equal-budget re-run: the latter cannot be recovered from
the stored terminal values, and the deviation D3 stands.

---

## S5.10 A second reasonable scoring expression, re-optimised (Table S10)

This check was pre-registered in `results/stage14_prereg.md` before any run. It answers the seventh-round objection that Fit had only two levels, one of them a transplanted index that nobody in the corpus uses on a tracking task, and that the held-out checks re-scored archived finals without re-optimising. The new Fit level H minimises the normalised IAE of `neutral_criterion`'s N0 scenario, with the same four time-domain feasibility proxies applied to that scenario and Deb dominance. Plant, box, `fal` mode, seeds, algorithms and the 20 × 20 evaluation budget are exactly those of §6. One H/PSO seed diverges on the common criterion, so 179 of 180 runs enter the analysis. This is D16.

A first analysis used drop-one-term Type III sums of squares in a treatment-coded model with an interaction block. Those four terms sum to 0.257, not 1, because they do not partition the total sum of squares in this design. The resulting effect shares and the 45-fold ratio derived from them were wrong. They were recomputed before submission with the same Type I decomposition used in §6 and Table 9, entering blocks in the order Alg, Fit and Alg × Fit. The corrected terms sum to 1.000 exactly. This is D17, and every number in this section and in the main text uses the corrected decomposition.

**Table S10.** Three-level factorial with H re-optimised from scratch. Type I Alg → Fit → Alg × Fit on `log10(J_ext)`, n = 179. The rightmost columns give the same decomposition restricted to the two reasonable objectives A1 and H, n = 119 (descriptive, not a separately pre-registered test).

| term | three-level SS | three-level η² | three-level F | reasonable-only η² | reasonable-only F |
|---|---:|---:|---:|---:|---:|
| Alg | 0.06392 | 0.00074 | 2.41 | 0.41633 | 21.11 |
| Fit | 84.30320 | 0.97777 | 6345.91 | 0.02111 | 4.28 |
| Alg × Fit | 0.76371 | 0.00886 | 14.37 | 0.02522 | 1.28 |
| residual | 1.08934 | 0.01263 | — | 0.53734 | — |
| total | 86.22016 | 1.00000 | — | 1.00000 | — |

The displayed sums of squares are rounded to five decimals, so adding the four printed entries gives
86.22017; the unrounded values in `stage14_analysis.json` add to 86.22016474842735 and partition
the total exactly. Effect shares were computed from the unrounded values.

Degrees of freedom are 4, 2, 8 and 164 in the three-level model and 4, 1, 4 and 109 in the reasonable-only model. Mean square error is 0.006642 and 0.004359. The three pre-registered outcomes are reported as they came out. H1 passes on the pre-registered three-level design: Fit explains 0.97777 against 0.00074 for Alg. H2 passes: within-cell η²(Alg) is 0.4157 under F0, 0.3733 under A1 and 0.5186 under H. H3 passes: scoring the same 60 H finals on N0, N+ and N- without re-optimisation gives η²(Alg) 0.5266, 0.5438 and 0.4014, ratios of 1.02, 1.05 and 0.77 to the common-criterion value.

The descriptive reasonable-only contrast changes the reading. With F0 removed and A1 compared directly with H, Fit explains 0.02111 while Alg explains 0.41633, a reversal of the pooled attribution. The strong three-level Fit share therefore comes from including the transplanted index, not from a contrast between two defensible tracking objectives. The conditional algorithm effect stays large in both readings. Terminal medians on `J_ext` are 0.005849 for F0 (46 of 60 feasible), 0.000209 for A1 (60 of 60) and 0.000191 for H (4 of 60 under nominal constraints). H reaches a slightly lower nominal median error than A1 but violates the nominal feasibility proxies on 56 of 60 runs, because those proxies were imposed on the held-out scenario during optimisation. Fitness design here includes the choice of feasibility scenario, not only the error functional. The H cell is the only one of the three in which the optimisation objective is not the common external criterion. Reproduce with `analyze_stage14.py` → `results/stage14_analysis.json`.
