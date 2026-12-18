# Supplementary S3. Budget sensitivity, and the withdrawal of the pre-registered version

Companion to §6.6 of the main text.

---

## S3.1 Why the pre-registered analysis was withdrawn

The pre-registered budget-sensitivity test truncated the **internal** objective of each run
at 20, 50, 100, 200 and 400 evaluations and pooled both fitness cells into one η². The two
cells do not share a scale. The normalised $J_{F0}$ converges near 0.157 and the A1 scalar
near 2 × 10⁻⁴, four orders of magnitude apart, so the pooled η² measures the difference in
units rather than an effect of budget.

That analysis reported η²(Fit) = 1.000 at every truncation. The value is an artefact of
comparing newtons with a normalised IAE, and it is reported here rather than quietly
dropped, because it is the same class of mistake as §3.1 of the main text: a ratio of unlike
quantities read as a meaningful weight.

## S3.2 The valid version

The valid version truncates **within** a cell, where the scale is common, at 20, 50, 100,
200 and 400 evaluations. Each run consumed 420, so the last 20 are left unused.

| budget | η²(Alg), A1 cell | η²(Alg), $J_{F0}$ cell |
|---|---|---|
| 20 | 0.000 | 0.000 |
| 50 | 0.318 | 0.213 |
| 100 | **0.523** | **0.438** |
| 200 | 0.485 | 0.488 |
| 400 | 0.389 | 0.259 |

These are effects on the **optimiser's own objective**, on its raw value rather than its
logarithm, because the truncation is defined on that scale and it is the only quantity with
a recorded trajectory. On the *external* criterion and on log₁₀, the within-cell effect at
full budget is 0.42 ($J_{F0}$) and 0.37 (A1). The two scales are not interchangeable, and
neither set is comparable to the pooled value of §6.2 of the main text, which is taken over
both cells. They agree only that the effect inside a cell is well above 0.10.

## S3.3 What it establishes

First, the failure of H-A is not a large-budget artefact. At 400 evaluations the within-cell
algorithm effect is 0.39 (A1) and 0.26 ($J_{F0}$), both far above the 0.10 threshold. H-A
fails because the algorithm does not dominate a mixed sample, not because it has no effect,
and only the first reading appears in the table of §6.2.

Second, the effect peaks at intermediate budget, at 100 evaluations on the A1 cell (0.523) and 200
on the $J_{F0}$ cell (0.488), and declines at 400 (0.39 and 0.26). This is the signature of a problem
with a dominant basin: with more search
every algorithm drifts toward the same region, so differences shrink. It is consistent with
§6.4 and it is a property of the problem rather than of the algorithms.

Third, this analysis is post hoc. The pre-registered test was the invalid one, and the
substitute is labelled accordingly. It supports the conclusion but does not carry the weight
of a pre-registered result.
