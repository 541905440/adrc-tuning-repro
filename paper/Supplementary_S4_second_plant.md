# Supplementary S4. The second plant, and what the coordinate is worth

Companion to §5.3, §5.5 and §5.6 of the main text.

---

## S4.1 Why this plant, and what had to be re-established

A second plant is only informative if it changes the dynamics and nothing else that the
comparison depends on. Three quantities had to be held: the steady-state control
`u_ss = (a2p·ref − d)/b`, because the coefficient box is dimensioned in control units per unit
of error and would otherwise lose its meaning; the ratio `a2p/b`, which sets how large a
coefficient is needed; and the parameter boxes themselves, which were not touched at all.

| | Plant A | Plant B |
|---|---|---|
| `a1p`, `a2p`, `b` | 2, 3, 1/15 | 5.6569, 8, 0.2 |
| `ωn`, `ζ` | 1.732, 0.577 | 2.828, 1.000 |
| `u_ss` at the nominal reference | 0.375 | 0.375 |
| `a2p/b` | 45 | 40 |
| `T_s`, horizon | 1.25 × 10⁻⁴ s, 10 s | same |
| `umax` p90 over 200 LHS points | 1375 | 458 |
| median IAE over the 200 LHS draws, `mean|e|/(r·T)` | 1.10 × 10⁻³ | 1.23 × 10⁻³ |

Bandwidth rises 63% and the damping goes from under- to critically damped, which is a genuine
change of dynamics, while the two quantities the boxes depend on are held.

Two of the three scales are held, and the third is not. `umax` differs by 3.00 (1375 against
458) and so does `RMS(u)`, and `RMS(u)` is the term the weighted index penalises. Holding
`u_ss` keeps the coefficient box meaningful; it does not keep the effort price constant, since
the two are not proportional on these solutions (`RMS(u)/u_ss` is 13.9 on A and 4.7 on B).
What that costs, and what the alignment is worth, is measured in S4.9.

## S4.2 The regression, both plants

Same 200 Latin-hypercube draws for both, same seed. The draws were checked to be identical to
the ones behind §5.3 by comparing the decoded parameters elementwise: maximum deviation 0.
Only `J` was recomputed, since `J` is a property of a controller on a plant.

| | Plant A | Plant B |
|---|---|---|
| `\|t\|` of `a1`, coefficient coordinate | 4.11 | 9.72 |
| `\|t\|` of `a1`, gain coordinate | **0.25** | 3.69 |
| `\|t\|` of `a2`, coefficient coordinate | 5.15 | 12.93 |
| `\|t\|` of `a2`, gain coordinate | **0.37** | 4.55 |
| `R²`, full model, coefficient coordinate | 0.359 | 0.686 |
| `R²`, full model, gain coordinate | 0.376 | 0.702 |
| explained variance of the pair, `(b,b)` | 17.9% | 19.3% |
| explained variance of the pair, `(g,g)` | 36.2% | **63.6%** |
| `κ1` range over the draws | 1.00–13.29 | 1.00–13.29 |

The gain coordinate is the stronger description on both plants, and by a wider margin on B.
What differs is the residual: on A the shape parameters fall below any threshold, on B they do
not. The main text reports this as "mainly", not "entirely".

## S4.3 A negative result: the dwell test

The natural mechanism for the difference would be this: `κ = δ^(a−1)` linearises `fal` only
for `|e| ≤ δ`, whereas for `|e| > δ` the incremental gain is `a·|e|^(a−1)`, which still
contains `a` explicitly. A plant with a wider bandwidth might spend more of its transient
outside the linear region and retain more of the shape effect. This was tested rather than
asserted.

The `fal` input recorded is the control-law error `e1 = v1 − z1` (and `e2 = v2 − z2`), the signal
the control law's own `fal` acts on, as stored by the `keep_e` hook of `adrc_model.py`. It is not
the observer error `z1 − y_meas` on which the ESO's `fal` acts, an earlier draft labelled it that
way in error. `probe_dwell.py` is distributed in S7 with a stride 1/2/10 sensitivity; the same hook
reproduces the fractions below. Over the same 200 points, on both plants, the fraction of sampled steps with
`|e| ≤ δ` (the breakpoint `δ`, written `σ` in the model code and in S4.6), with `δ` taken from
that point's own value:

| | median | interquartile range |
|---|---|---|
| Plant A, `\|e1\|` | 1.000 | 1.000–1.000 |
| Plant B, `\|e1\|` | 1.000 | 1.000–1.000 |
| Plant A, `\|e2\|` | 1.000 | — |
| Plant B, `\|e2\|` | 1.000 | — |

The explanation fails as a statement about *time*: `fal` is inside its linear region at
essentially every sampled step on both plants, so the difference between them is not a
difference in dwell time. Sampling sensitivity removes the hook stride as an explanation. Over the
same 200 points with `keep_e_stride` set to 1 and the trace subsampled at 1, 2 and 10, the median
fraction is 1.000 for both `e1` and `e2` on both plants at every stride (S7.1), and the machine-readable
values are supplied there. It does not fail as a statement about *energy*. The transient that
does leave the band is short but carries a disproportionate share of the integrated error,
which is why the channel ablation of S4.5 is carried out in energy terms rather than in time.
The dwell statistic is kept here because it rules out the simplest reading first.

It is recorded by `probe_dwell.py` with a stride of 10 samples. Recording is passive: with and
without it the simulated `J` is identical.

## S4.4 The chattering threshold is not transferable

The A1 formulation bounds the total variation of the control signal, normalised by its own
steady-state value. That threshold is a relative quantity and cannot be carried between plants
whose control signals differ in size. Over the 200 points:

| | `tvu_rate` median | p90 | max | fraction passing at 0.125 |
|---|---|---|---|---|
| Plant A | 0.0130 | 0.1199 | 0.2417 | 90.5% |
| Plant B | 0.0042 | 0.0396 | 0.0851 | **100%** |

`b` is three times larger on B, so the control signal is about three times smaller (`umax`
p90 of 458 against 1375) and the total variation falls with it. At the threshold calibrated
for A, the chattering constraint would have been inoperative on B and the base layer would have
been feasible without exception, which would have removed the constraint from the comparison
rather than transferred it. The threshold was therefore set to B's own 90th percentile, 0.0396,
by the rule used for A. This is recorded as D12 in §10.1.

## S4.5 The channel ablation, and the five delivered gains

`fal` enters the closed loop twice. In the control law it multiplies the two coefficients
(`b11` on the position error, `b12` on the velocity error); in the extended state observer it
multiplies three gains. A single `a` therefore has more than one identity, and the
substitution of §5 replaces only the first.

Three ablations on the same 200 points separate the channels. Each is a structural
intervention on the simulator, not a reparameterisation, and each is checked to leave the
baseline unchanged when switched off.

| quantity | Plant A | Plant B |
|---|---|---|
| `max |ΔJ|`, control law linearised at constant gain (`b→g`, `a→1`) | 0.101 | 0.052 |
| the same, restricted to points whose error stays inside the band | **1.1 × 10⁻¹⁶** | **5.6 × 10⁻¹⁷** |
| correlation of `|ΔJ|` with the out-of-band share of the integrated error | **0.839** | **0.869** |
| out-of-band error energy, 90th percentile | 0.0045 | 0.0010 |
| `max |ΔJ|`, observer linearised with `b2`, `b3` multiplied by `δ^(a−1)` | **2.2 × 10⁻¹⁵** | **1.7 × 10⁻¹⁵** |
| `|ΔJ|` median, observer linearised without that compensation | 0.00198 | 0.00253 |

Three readings follow, in order of how much they depend on the fit.

The control law linearised at constant gain is a numerical identity wherever the error stays
in the band, at machine precision, on both plants. Where it is not, the departure is driven by
the out-of-band error, with a correlation of 0.84 and 0.87 against the share of the integrated
error that falls outside `δ`. That share is small in time and not small in energy: the median
point has none, the 90th percentile has 0.45% on A, and the largest departures in the table
come from those points.

The observer linearised with the channel gains compensated is a numerical identity at *every*
point, not only inside the band. The compensation is `κ1 = δ^(a1−1)` on the `z2` channel and
`κ2 = δ^(a2−1)` on the `z3` channel.

### Where the residual actually sits

The observer's delivered gains are `b1 = 3w0`, `b2 = 3w0²κ1` and `b3 = w0³κ2`. Only the last
two carry a `κ`, so an earlier draft of this supplement described the observer as having two
gains; that was wrong, and `b1` is the term that matters here. Given `(g11, g12)`, the searched
pair `(a1, a2)` can stand in for whatever the regression is missing, and `b1` is one of those
things, since `b1` is not recoverable from `(b2, b3)`.

The searched triple `(w0, a1, a2)` maps bijectively onto `(b1, b2, b3)`: `w0 = b1/3`,
`κ1 = b2/(3w0²)`, `κ2 = b3/w0³`. The search space therefore expresses every direction in
delivered-gain space, and the residual is not a direction it cannot reach but a channel it does
not parameterise.

That is measurable. Regressing `ln J` on 200 points and asking how much `a1, a2` add as a
block, given the gains already in the model:

| regressors already in the model | basis for the `a` block | A, ΔR² | B, ΔR² |
|---|---|---|---|
| `ln g11`, `ln g12`, `ln δ` | linear | 0.07% (p = 0.90) | 5.50% (p = 7 × 10⁻⁸) |
| | quadratic | 1.04% (p = 0.66) | 6.63% (p = 1.5 × 10⁻⁷) |
| | quintile dummies | 0.89% (p = 0.95) | 5.81% (p = 4 × 10⁻⁵) |
| the above plus `ln(3w0²κ1)`, `ln(w0³κ2)` | linear | 1.19% | 3.72% |
| | quadratic | 2.29% | 4.95% |
| | quintile dummies | 2.79% | 3.71% |
| the above plus `ln(3w0)` — all five delivered gains | linear | 1.26% (p = 0.14) | **1.63% (p = 3.6 × 10⁻³)** |
| | quadratic | 2.46% (p = 0.18) | **2.85% (p = 1.2 × 10⁻³)** |
| | quintile dummies | 3.31% (p = 0.25) | 1.63% (p = 0.20) |

Two things follow. The residual falls by about two thirds on B once `b1` is supplied, which is
why the earlier statement that the observer ablation was "1.28-fold against a 14-fold `|t|`
difference" does not appear in the main text: the mismatch was in the regression, not in the
data. And what remains is small but not zero — 1.2 to 2.9% depending on the basis, significant
under the linear basis on B and not under the most flexible one. The claim the main text makes
is bounded accordingly: the residual is located in the observer channel and largely absorbed
by giving that channel's gains, not closed.

Dropping `ln δ` from the regressor set leaves the conclusion where it is (A: 1.44 / 2.54 /
3.31%, none significant; B: 1.24 / 2.41 / 1.62%, significant under the two parametric bases),
so the residual is not an artefact of the breakpoint being in the model twice.

`β` values are not reported because the design matrix is ill-conditioned once all five gains
and `ln δ` are included together (condition number 507 against 394 for the pair alone); ΔR² is
the quantity used, since it does not depend on the conditioning. Both plants give the same
condition number, which is also the check that they were regressed on the same 200 points.

## S4.6 Is `δ` the mediator? A 2 × 2 with the breakpoint pinned

The account one would naturally write for §5.5 is causal in `δ`: under the coefficient
encoding `δ` sits near the bottom of its box because moving it moves the gain, and under the
gain encoding it is free and settles higher, so the improvement is "the release of `δ`". That
account is testable without new theory. Fix everything the gain coordinate is supposed to fix
except `δ`, and see whether the improvement survives.

Four arms, all on the A1 objective, five algorithms, 12 seeds, 420 evaluations, paired by
algorithm and seed:

| arm | searched variable | `δ` | note |
|---|---|---|---|
| `wide` | `b11, b12` | free | the coefficient encoding of §5.5 |
| `wide_fix` | `b11, b12` | pinned at `σ*` | `b` box widened to `[10, 12 560]`, so the attainable `g11` tops out at `12 560·σ*^(a1−1)` |
| `gdr2` | `g11, g12` | free | the gain encoding of §5.5 |
| `gdr2_fix` | `g11, g12` | pinned at `σ*` | same gain set, same `δ`, same objective |

The two arms do **not** share an attainable set. `gdr2` reaches `g11 = 315 493`, while `wide_fix` reaches `12 560·σ*^(a1−1)`, whose median over the paired runs is 44 437 on A and 69 484 on B, so 97% and 88% of the `gdr2_fix` solutions lie outside the `wide_fix` box at their own `a1`. A given `(g11, g12, a1, a2, δ)` still produces the same `J` pointwise where both arms reach it, which is what the paired comparison uses.

The bounding is nevertheless not what produces the effect. The 14 pairs (A) and 15 (B) in which `wide_fix` sits at its `b` ceiling improve 1.020× and 1.011×. The 46 and 45 that do not improve **1.046× on both plants**. Those are the pairs in which both arms reach the same solution, so the ceiling works against the result rather than for it. Restricting further to pairs in which the `gdr2_fix` solution also lies inside the `wide_fix` box leaves only 2 (A) and 5 (B), too few to estimate the effect alone (1.064× and 1.040×). The 1.036× and 1.029× therefore combine the coordinate with the wider gain space that arm admits. The split above shows the space is not what drives them, but it does not remove it. Both arms encode nine dimensions and each carries one dead coordinate, so "fewer dimensions" is not an explanation either.

| arm | median Δlog₁₀ IAE | ratio | p |
|---|---|---|---|
| A, `wide` → `gdr2` (total) | −0.0213 | 1.050× | 1.9 × 10⁻⁸ (55 / 5) |
| A, `wide_fix` → `gdr2_fix` (coordinate effect) | −0.0154 | **1.036×** | 2.4 × 10⁻⁸ (54 / 6) |
| A, `δ` term (paired-median contrast, not additive) | −0.0072 | 1.017× | 1.2 × 10⁻² (41 / 19) |
| A, `wide` → `wide_fix` | −0.0050 | 1.012× | 0.043 |
| A, `gdr2` → `gdr2_fix` | +0.0011 | 0.997× | 0.18 |
| B, `wide` → `gdr2` (total) | −0.0193 | 1.045× | 1.6 × 10⁻⁹ (53 / 7) |
| B, `wide_fix` → `gdr2_fix` | −0.0122 | **1.029×** | 9.4 × 10⁻⁸ (52 / 8) |
| B, `δ` term | −0.0095 | 1.022× | 2.3 × 10⁻³ (39 / 21) |
| B, `wide` → `wide_fix` | −0.0027 | 1.006× | 0.010 |
| B, `gdr2` → `gdr2_fix` | +0.0005 | 0.999× | 0.59 |

The coordinate contrast is 72% of the total on A and 63% on B by median log-ratio, and positive in
10 of 10 algorithm-by-plant pairs (1.015–1.074× on A, 1.011–1.068× on B). The `δ` rows are separate
paired-median contrasts, not an additive partition: each is the median of per-pair differences of
differences, so they cannot be summed with the coordinate contrast into the total (medians are not
additive) and no share is claimed for them. The two control arms move in opposite directions:
pinning `δ` in the coefficient encoding helps slightly, pinning it in the gain encoding costs
nothing measurable. `δ` is an interfering dimension in one coordinate and an inert one in the
other; it is not the channel through which the improvement arrives.

Note added with S4.10. These four arms do not hold the attainable set fixed, as the paragraph
above states. The later matched-set test (`gdr_box`, S4.10) puts the coefficient box on the gain
arm and reverses the sign: the coefficient box then wins 54 and 47 of 60 pairs. The 1.036× and
1.029× are therefore contrasts of attainable sets, not estimates of a coordinate effect, and the
main text reads them that way (§5.5). S4.7 and S4.8 inherit the same limitation: their dose and
channel arms move the reachable gain set with the coordinate, so their percentages partition the
widened attainable set, not a coordinate effect at fixed attainability.

## S4.7 The coupling dose: half the decoupling, less than half the effect

`b = m·κ^(−ρ)` and `g = m·κ^(1−ρ)`, so `ρ = 0` is the coefficient encoding, `ρ = 1` the gain
encoding, and the `m` box is solved so that the attainable gain rectangle is identical at every
`ρ`. The `(a1, a2, δ)` boxes, the `fal` branches and the objective are unchanged, so only the
coupling between `a` and the delivered gain varies.

Self-check first: at `ρ = 0` the script reproduces the `wide` layer and at `ρ = 1` the `gdr2`
layer, elementwise, for every algorithm and seed on both plants (A: 1.368810957138 × 10⁻⁴ and
1.370176635627 × 10⁻⁴; B: 1.428607069114 × 10⁻⁴ and 1.406538457318 × 10⁻⁴). The intermediate
dose uses the same objective and decoding path.

| | A, E(ρ) | share of E(1) | B, E(ρ) | share of E(1) |
|---|---|---|---|---|
| ρ = ½ | −0.0055 (1.013×, p = 0.18, 35 / 25) | **26%** | −0.0088 (1.020×, p = 8.4 × 10⁻⁶, 44 / 16) | **45%** |
| ρ = 1 | −0.0213 (1.050×) | 100% | −0.0193 (1.045×) | 100% |
| ρ = ½ vs ρ = 1 | p = 3.0 × 10⁻⁹, 4 / 56 | | p = 4.7 × 10⁻⁶, 9 / 51 | |

The monotonicity predicted beforehand holds. The proportionality predicted beforehand does not:
the pre-registered expectation was `E(½) ≈ ½·E(1)`, and A delivers 26% of it while B delivers
45%. Per algorithm the ratios are 0.20 / −0.23 / 0.43 / 0.21 / 0.14 on A and 0.56 / 0.09 /
0.79 / 0.38 / 0.19 on B, so the response is sublinear and the return is concentrated at full
decoupling. Feasibility is 100% in all three doses on both plants.

## S4.8 Which channel carries the effect

`ρ` above acts on both gains at once, so a 2 × 2 separates them: `(r1, r2) ∈ {0,1}²` says
whether `g11` and `g12` respectively are searched directly, with the `m` boxes again solved so
that the attainable gain rectangle is identical in all four cells. `(0,0)` is `wide` and
`(1,1)` is `gdr2`; the two intermediate cells were run on plant A only, 60 runs each, all
feasible.

| cell | median Δlog₁₀ IAE vs `wide` | ratio | p | better / worse | share of the `(1,1)` effect |
|---|---|---|---|---|---|
| `(1,0)`, `g11` only | −0.0218 | 1.052× | 6.9 × 10⁻⁹ | 55 / 5 | **103%** |
| `(0,1)`, `g12` only | −0.0001 | 1.000× | 0.68 | 33 / 27 | **0%** |
| `(1,1)`, both | −0.0213 | 1.050× | 1.9 × 10⁻⁸ | 55 / 5 | 100% |

`(1,0)` is statistically indistinguishable from `(1,1)` (paired difference +0.0001,
p = 0.15), while `(0,1)` is clearly worse than `(1,1)` (+0.0240, p = 3.9 × 10⁻⁹, 4 / 56). Per
algorithm, `(1,0)` is negative for all five (−0.0168, −0.0093, −0.0229, −0.0298, −0.0280) and
`(0,1)` for three of five (−0.0001, −0.0031, +0.0082, +0.0042, −0.0000).

The parameter landing points say the same thing. `g11` reaches a median of 2.96 × 10⁵ in
`(1,0)` and `(1,1)` against 1.07 × 10⁵ in `(0,1)` and 1.17 × 10⁵ in `(0,0)`, and `a1` rises to
0.611 only where `g11` is the coordinate that was changed. The rise in `a1` is therefore a
consequence of decoupling the control gain, not a route by which the improvement arrives, and
no separate experiment pinning `a1` was needed.

Boundary: 52% of the `(1,0)` solutions and 58% of the `(1,1)` solutions sit on the upper
bound of `g11`, so 1.052× and 1.050× are both lower bounds, as in §5.6.

## S4.9 The effort weight is part of the design, not a constant

D12 records that the chattering threshold had to be recalibrated for plant B because B's
control signal is three times smaller. The same argument applies one term over, to the effort
weight of the weighted index, and it was not applied there. This section reports the
consequence and its measurement.

### What the two plants differ in

`stage7_gdr_plant2.py` deliberately matched the steady-state control, `u_ss = 0.375` on both
plants, so that the coefficient box would keep its meaning on both (S4.1). The fitness,
however, does not punish `u_ss`. It punishes `RMS(u)`, and the two are not proportional on
these solutions, so the match does not carry over.

The objective throughout S4.9 is the tuning objective of §4.2,
`J = mean|e|/(r·T) + λ·RMS(u)/C` with `λ = 0.05` and `C = 2000 N`, not the printed index
`J_F0` of §3.1; `λ` is the weight the effort term carries in `J`, and `C` the clip it is
divided by.

```
u_ss = (a2p·ref − d)/b     →  (3×0.01 − 0.005)/0.0667 = 0.375
                               (8×0.01 − 0.005)/0.200  = 0.375
RMS(u) is a transient quantity and is not pinned by that construction.
```

Over the same 200 Latin-hypercube points (seed 2026, `T_s = 1.25 × 10⁻⁴ s`, 10 s horizon, no
divergent point on either plant):

| quantity | plant A | plant B | A / B |
|---|---|---|---|
| input gain `b` | 0.0667 | 0.200 | 0.333 |
| median `RMS(u)` | 5.205 | 1.753 | **2.97** |
| mean `RMS(u)` | 11.231 | 3.764 | 2.98 |
| median IAE, `mean|e|/(r·T)` | 1.097 × 10⁻³ | 1.232 × 10⁻³ | 0.89 |
| steady-state control `u_ss` | 0.375 | 0.375 | 1.00 |
| median `RMS(u)` / `u_ss` | 13.9 | 4.7 | 2.97 |

Accuracy is matched (IAE ratio 0.89) and the steady-state control is matched by construction,
so the 2.97-fold difference is transient effort, and it equals the ratio of `b` to two digits.
The index prices one unit of effort at `λ/b`: with `λ = 0.05` on both plants, one plant is
optimised at an effort price of 0.75 and the other at 0.25. The two runs do not minimise the
same objective.

### The test, and what was fixed before it ran

The proposition under test is narrow: if the effort weight has to scale with `b`, then
aligning it should make the two tuning landscapes agree, and misaligning it should make them
disagree.

Design: plant A's weight is held at 0.05 throughout, so that A is the fixed reference; only
`λ_B` is varied. The same 200 `theta` points are simulated once on each plant, and `J` is
recomputed for each `λ_B` from the stored `(IAE, RMS(u))` pair, so the scan costs no further
simulation. Agreement is measured as the Spearman rank correlation of `J_A(theta)` against
`J_B(theta)`, with 200 points this is resolved well.

Criteria written before the scan:

1. direction, up, `ρ(λ_B = 0.15) − ρ(λ_B = 0.05) ≥ +0.10`
2. direction, down, `ρ(λ_B = 0.0167) < ρ(λ_B = 0.05)`
3. the peak of `ρ(λ_B)` sits at `λ_B/λ_A = b_B/b_A = 3.00`, to within a factor of two

Criterion 2 is what separates a mechanism from a coincidence: if any change of `λ_B` improved
agreement, the proposition would be unfalsifiable.

### Result

| `λ_B` | `λ_B/λ_A` | ρ | top-ten overlap | same `argmin` |
|---|---|---|---|---|
| 0.0050 | 0.10 | 0.7513 | 2 | no |
| 0.0080 | 0.16 | 0.7590 | 2 | no |
| 0.0120 | 0.24 | 0.7713 | 3 | no |
| 0.0167 | 0.33 | 0.7837 | 3 | no |
| 0.0250 | 0.50 | 0.8040 | 4 | no |
| 0.0350 | 0.70 | 0.8289 | 6 | no |
| 0.0500 | 1.00 | 0.8612 | 6 | no |
| 0.0700 | 1.40 | 0.8965 | 7 | yes |
| 0.1000 | 2.00 | 0.9385 | 8 | yes |
| **0.1500** | **3.00** | **0.9677** | **9** | **yes** |
| 0.2200 | 4.40 | 0.9585 | 8 | yes |
| 0.3200 | 6.40 | 0.9211 | 6 | yes |
| 0.4500 | 9.00 | 0.8644 | 4 | yes |
| 0.6000 | 12.00 | 0.8066 | 3 | yes |

All three criteria pass, and the peak sits at 3.00, which is `b_B/b_A` to two digits. The
correlation rises to 0.9677 and falls away on both sides, so the alignment is a specific value
rather than a direction of change. The joint optimum also becomes the same run for the first
time at that weight: from `λ_B/λ_A = 1.40` upward the two plants agree on which parameter set
is best, while the top-ten sets only coincide at nine of ten.

A second, cheaper check points the other way and is worth recording. Setting `λ_B = 0` (the
effort term dropped, so that both plants are ranked on IAE alone) gives ρ = 0.7403, *below*
the value at `λ = 0.05` on both. The effort term therefore is not only a source of
incomparability: it also carries information the IAE alone does not, and deleting it makes the
two landscapes less alike rather than more. "Do not compare effort" is not a repair.

### What the residual is

At the aligned weight the correlation is 0.9677, not 1. The remaining 0.03 is not attributed
here. A candidate is that `a1` and `a2` differ between the plants, and the index arithmetic of
§3.1 is plant-specific, so part of the landscape shape is expected to differ on grounds that
have nothing to do with the effort term. Separating the two would need a plant with `b` held
equal and `a1`, `a2` varied, which was not run.

### Scope of the claim

The measurement establishes the direction and the size of the alignment on these two plants.
It does not establish an exponent. A penalty that is quadratic in `RMS(u)`, where the same
argument would give `λ ∝ b²` and a peak at 9, could not be tested with the data at hand: the
squared term is four orders of magnitude below the IAE term at these settings, so the simulated
scan does not reach the region where it would matter, and its outcome says nothing about the
proposition either way. The 2.97-versus-3.00 agreement is one point on a family, not the
family.

## S4.10 The matched attainable set: is the coordinate effect an attainable-set effect?

S4.6 records that the arms it compares do not share an attainable set: 97% and 88% of the
gain-coordinate solutions lie outside the coefficient box. §5.5 supplies the missing arm. `gdr_box`
repeats the gain-coordinate layer on the same nine-dimensional unit cube, the same gain box as
`gdr2` (`g11 ∈ [10, 315 493]`, `g12 ∈ [5×10⁻⁴, 100]`), the same five algorithms, twelve seeds and
420 evaluations, on both plants, but a candidate is feasible only when its decoded coefficients
`b11 = g11/κ1` and `b12 = g12/κ2` also lie in the widened coefficient box (`b11 ∈ [10, 12 560]`,
`b12 ∈ [0.05, 100]`). The relative violations are added to the constraint violation and enter the
same Deb rule as the four A1 constraints. The feasible set is then exactly the widened coefficient
box of the `wide` layer under the map from the unit cube to the controller: same controllers, same
attainable values of `J`, two coordinates.

`gdr_clip` repeats `gdr_box` on the same rectangle and decoding but enters the same coefficient box
by projecting the decoded `b11`, `b12` onto it, with no extra constraint and no penalty: every
evaluation lands in the box, as in `wide`, where the box is a variable bound. It therefore differs
from `wide` in the coordinate only, and from `gdr_box` in how the box is entered.

| plant | arm | n | median log₁₀ IAE | IQR | span of algorithm medians | η²(Alg) |
|---|---|---:|---:|---:|---:|---:|
| A | `wide` (coefficient coordinate) | 60 | −3.851 | 0.023 | 1.05× | 0.151 |
| A | `gdr_box` (gain coordinate, matched set) | 60 | −3.816 | 0.074 | 1.21× | 0.259 |
| A | `gdr2` (gain coordinate, unconstrained) | 60 | −3.874 | 0.010 | 1.02× | 0.074 |
| A | `gdr_clip` (gain coordinate, box projected) | 60 | −3.843 | 0.028 | 1.07× | 0.346 |
| B | `wide` | 60 | −3.830 | 0.034 | 1.12× | 0.469 |
| B | `gdr_box` | 60 | −3.797 | 0.091 | 1.34× | 0.462 |
| B | `gdr2` | 60 | −3.858 | 0.028 | 1.03× | 0.181 |
| B | `gdr_clip` | 60 | −3.833 | 0.026 | 1.07× | 0.135 |

All runs are feasible in every arm. Paired by algorithm and seed (60 pairs); the ratio is
`J(first arm) / J(second arm)`, so a value below 1 means the first arm attains the lower IAE:

| contrast | A median ratio | A p (Wilcoxon) | B median ratio | B p |
|---|---|---|---|---|
| `wide` / `gdr_box` (coefficient over matched gain) | **0.929** (54/60 favour the box) | 6.6×10⁻¹⁰ | **0.907** (47/60) | 9.8×10⁻⁸ |
| `wide` / `gdr2` (coefficient over unconstrained gain) | 1.050 | 1.9×10⁻⁸ | 1.045 | 1.6×10⁻⁹ |
| `gdr_box` / `gdr2` (matched over unconstrained gain) | 1.132 | 1.2×10⁻¹⁰ | 1.144 | 5.4×10⁻¹¹ |
| `wide` / `gdr_clip` (coefficient over projected gain) | **0.991** (38/60 favour the box) | 0.041 | 1.013 (22/60) | 0.050 |
| `gdr_box` / `gdr_clip` (Deb over projected, same coordinate) | 1.067 (51/60 favour the projection) | 6.9×10⁻⁹ | 1.094 (53/60) | 9.8×10⁻⁹ |

Read from the table: the unconstrained gain coordinate is 1.050× and 1.045× better than the
coefficient box, but it is also 1.132× and 1.144× better than the gain box held to the same
attainable set, which no coordinate can claim as a search effect. On the matched set the
coefficient box is 1.077× (A) and 1.103× (B) better than the gain coordinate only when the box
enters as a Deb constraint (`gdr_box`, 54 and 47 of 60 pairs). Under the same box as a projection
the two coordinates are within 1.3% of each other (0.991× and 1.013×, the sign reversing between
plants), and the gain coordinate is 1.067× and 1.094× better than its Deb-constrained version.
The 1.077× and 1.103× thus measure the constraint treatment, not the coordinate; the coordinate
changes the description of the landscape and, once the attainable set is fixed and entered alike,
not the tuning result.

The paired tests act on the 60 log-ratios `log10(J(first)/J(second))` (two-sided Wilcoxon
signed-rank). The 60 pairs are five algorithms × twelve seeds, hence not independent, and both
arms are post hoc. For `gdr_box` all twelve seed means favour the coefficient box on both plants
(p = 4.9×10⁻⁴), and by algorithm the box wins 5 of 5 on A and reaches p < 0.05 in 3 of 5 on B
(OCO p = 0.077, GWO p = 0.11). For `gdr_clip` the contrast is 0.991 on A (38/60, p = 0.041;
seed means 8/12, p = 0.11; no algorithm below 0.05, DE 0.052) and reverses on B to 1.013
(22/60, p = 0.050; seed means 5/12, p = 0.20; DE p = 0.012 favouring the gain coordinate),
with mean projected fractions 92.6% and 88.6% of evaluations. Against `gdr_box` the projection
arm wins 51 and 53 of 60 pairs (p = 6.9×10⁻⁹ and 9.8×10⁻⁹) and all twelve seed means on A. The
main text, Table 7 and §5.5 carry the same values.

The identical contrast on the two plants in Table 7, 1.42× with p = 1.6×10⁻¹¹ on each, is not a
copied cell: on A the paired ratio of medians is 1.4215 and on B 1.4221, and the two p values
are independent recomputations. They coincide because all 60 pairs favour the widened box on
both plants (60/0 with no ties on each) and scipy's `wilcoxon` uses the normal approximation
above 25 pairs, under which the two-sided p is a function of the sign counts alone; with
n = 60 and no zero differences it is 1.63×10⁻¹¹ on both.
## S4.11 Files

- `stage11_matched_set.py`, `analyze_stage11.py`: S4.10, from `stage11_matched_set.json`
- `stage13_gdr_clip.py`, `analyze_stage13.py`: S4.10 symmetric control (box as hard projection
  instead of a Deb constraint), from `stage13_matched_clip.json` and `stage13_analysis.json`
- `stage12_scoring_feasibility.py`, `analyze_stage12.py`: S5.7 and Table S7, from
  `stage12_scoring_feasibility.json` and `stage12_analysis.json`
- `analyze_stage12_heldout.py`: §6.4 and S5.7 held-out re-scoring of the 240 terminal solutions,
  from `stage12_heldout.json` (criterion in `neutral_criterion.py`)
- `analyze_stage12_noniae.py`: S5.8, ITAE, RMSE and peak error on the same 240 terminal solutions
  (no re-optimisation), from `stage12_noniae.json`; the parameters are the archived ones in
  `stage4_neutral.json` and `stage12_scoring_feasibility.json`
- `reg_interaction_check.py`: the interaction robustness check of §5.3 and S5.1
- `cv_coordinate_models.py`: the out-of-sample cross-validation of §5.3 and S5.1, from
  `coordinate_cv.json`
- `_probe_plant2.py`: plant selection and the threshold calibration (S4.1, S4.4), from
  `probe_plant2.json`
- `regression_two_plants.py`: S4.2, from `stage3_fal.json` and `probe_gdr_plant2.json`
- `probe_dwell.py`: S4.3, from `probe_dwell.json`
- `probe_channel.py`: S4.5 ablation table, from `probe_channel.json`
- `_diag_evidence.py`, `_diag_evidence2.py`: S4.5 block tests, from `_diag_evidence.json`
- `stage8_delta_mediation.py`, `analyze_stage8.py`, `analyze_stage8b.py`: S4.6, from
  `stage8_delta_mediation.json`
- `stage9_coupling_dose.py`, `analyze_stage9.py`: S4.7, from `stage9_coupling_dose.json`
- `stage10_channel_factorial.py`, `analyze_stage10.py`: S4.8, from
  `stage10_channel_factorial.json`
- `probe_lambda_normalization.py`: S4.9, from `probe_lambda_normalization.json`
- `analyze_two_plants.py`: the table of §5.6, from `stage6_gdr.json`, `stage6_gdr2.json` and
  `stage7_plant2.json`
- `stage7_gdr_plant2.py`: the three tuning layers on plant B
