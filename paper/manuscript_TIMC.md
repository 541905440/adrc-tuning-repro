# Reported coefficients, delivered gains and fitness functions in metaheuristic ADRC tuning

**Author names and affiliations**

[Author One]^1^, [Author Two]^2^

^1^ Department of Advanced Manufacturing, Yuncheng University, Yuncheng, Shanxi, China
^2^ ⟨affiliation 待填 / 若单作者请删除此行⟩

**Corresponding author**

[Corresponding author name], Department of Advanced Manufacturing, Yuncheng University,
Yuncheng 044000, Shanxi, China. Email: [email 待填]

**ORCID iD**

[0000-0000-0000-0000 待填]

---

## Abstract

Metaheuristic tuning of active disturbance rejection control (ADRC) is now a crowded field. A
survey of 74 papers finds that 33 mention only one optimiser, 34% of the abstracts claim one
optimiser beats another, and 8% mention a statistical test. Wherever a reported coefficient `b` is
read as the gain the loop applies, `fal(e,a,δ)` delivers `b·δ^(a−1)` near the origin, and `b` alone
leaves that gain undetermined without the pair `(a,δ)`.

A gain-decoupled reparameterisation searches `g = b·δ^(a−1)` in place of `b`. With the `fal` branch
continuous, it removes the apparent importance of the two nonlinearity parameters on the first plant
and raises what the gain pair explains from 17.9% to 36.2%. The separation is exact within the
linear band `|e| ≤ δ` in the control law, the observer channel lies outside it, and out of sample
the two coordinates predict equally. As a search coordinate it brings no gain: with the coefficient box enforced alike on both coordinates the median external IAE differs by under 1.3% (0.99-fold on A, 1.01-fold on B) and the sign reverses between plants. Widening the coefficient box lowers the median error 1.42-fold, a box-size effect.

A factorial decomposition of 120 runs attributes η²=0.977 of the variance to the fitness definition
and 0.0013 to the algorithm; inside a cell the algorithm accounts for 37–58%. A post hoc 2 × 2
follow-up attributes 0.966 to the scoring expression, 0.00002 to the feasibility treatment and
0.0054 to their interaction. A weighted index whose nominal 6:3:1 weights act as 28:<1:71 ranks a
controller that applies no control first; a constrained formulation removes it and tracks 69-fold
better.

**Keywords:** ADRC; metaheuristic optimisation; fitness function design; reparameterisation; variance decomposition; reproducibility

---

## 1. Introduction

Metaheuristic tuning of active disturbance rejection control (ADRC) has become a crowded field. ADRC
estimates the lumped disturbance with an extended state observer and cancels it in the control law;
its structure is fixed and an optimiser sets its nine parameters. In the 74 papers surveyed in §2,
three items are usually reported: a plant, a table of final objective values, and a claim that one
optimiser beats another. Three are usually missing: how the objective function was constructed, how
the controller's nonlinearity was implemented, and whether the reported difference survives a
statistical test.

Beneath those three omissions lies a fourth. The controller those papers tune receives feedback
gains that differ from the coefficients it reports: its nonlinear element `fal(e,a,δ)` is linear
near the origin and a power law away from it, its shape set by `a` and the width `δ`, so near the
origin it acts as a gain, `κ(a,δ) = δ^(a−1)`. The loop sees the product `b·κ`, and over this study's
box `κ` spans a factor of 25: a table of coefficients records gains that depend on `(a, δ)`, and two
tables under different `(a, δ)` describe different gains.

This paper changes the search variable from the reported coefficient to the delivered gain `g = b·κ`
and evaluates the change twice: as a reparameterisation for reading the landscape, and as a
coordinate for searching it. The two evaluations separate. As an interpretation it works only once
`fal` is continuous: the substitution then removes the apparent importance of the two nonlinearity
parameters on plant A and raises the variance the gain pair explains from 17.9% to 36.2%, whereas
under the literal branch `a1` stays significant (§5.4). As a search coordinate it brings no gain: with the coefficient box enforced alike on both coordinates the medians differ by under 1.3% and the sign reverses between plants, the 1.05-fold of an unconstrained gain box is its wider attainable set, and widening the coefficient box is a box-size effect (§5.5).

The score handed to the optimiser weighs as heavily. The weighted index of §3 is minimised by a
controller that applies no control, because its effort term dominates once the three physical
quantities share a scale; a constrained formulation removes that controller from the feasible set. A
factorial decomposition (§6) gives the scoring expression η²=0.966 of the variance, the feasibility
treatment 0.00002 and their interaction 0.0054, against 0.0013 for the algorithm; inside a cell the
algorithm accounts for 37–58%, the pooled value small because the two cells cancel, placing one
algorithm best and last at once while the constrained formulation tracks 69-fold better.



The scope is narrow: two second-order oscillators, one lightly and one critically damped, one
controller family (linear ADRC with a nonlinear `fal`), and one question (what a coefficient means).
Magnetic-levitation suspensions, PMSM drives and quadrotors lie outside the claim. What transfers is
the design: an external criterion, a matched attainable set, and the thresholds fixed in advance.

Even so the five algorithms differ under A1 (Friedman p<0.001), and a comparison built on coefficients reported without `a` and `δ` can carry the wrong sign.

---

## 2. Literature survey of metaheuristic ADRC tuning

### 2.1 Search protocol

Two formulations were tried on OpenAlex; a full-text `search=` returned 177 hits, of which 6 concern
ADRC. The title-and-abstract filter
`filter=title_and_abstract.search:"active disturbance rejection control"` returned 263 hits, 150
concerning ADRC; crossing with metaheuristic terms yielded **76** records, and dropping two false
positives (a VMD power-allocation study and a reference-governor design) left **74** papers, the
December 2026 snapshot; counts below use the second formulation.

### 2.2 Statistics of the surveyed papers

Extraction was at the abstract level, because several publishers, MDPI in particular, block
automated full-text access. The counts are therefore lower bounds (Table 1). Whether `b` is reported
with `(a, δ)` is not coded, so the survey cannot say how often the defect below occurs.

**Table 1.** What the 74 surveyed papers report, from abstract-level extraction. Counts are lower bounds and shares use 74 papers, except the citation row, scored on the 70 whose reference list is indexed. S2.5 carries the per-paper extraction, so each count is re-derivable; it does not code whether `(a, δ)` and `b` are reported together.

| Item | Count | Share |
|---|---|---|
| Abstract asserts "better than / outperforms" | 25 | 34% |
| Abstract mentions any statistical test | 6 | 8% |
| Both an assertion and a test | 1 | 1.4% |
| Cites a non-parametric-test methodology paper (Derrac, García, Wilcoxon, Friedman) | 0 of 70 | 0% |
| Reports an ablation of the fitness function | 0 | 0% |
| Reports the parameter search range | 1 | 1.4% |
| Reports a sensitivity analysis | 2 | 3% |
| **Mentions only one optimiser** | **33** | **45%** |

The 33 papers that mention only one optimiser are counted on that mention alone: the abstract does
not state the baseline, and comparison with a manually tuned controller fits the framing of this
corpus without being recorded in Table 1 — a legitimate claim, but a different one. The missing
statistic has been available for more than a decade (Derrac et al.^2^, García et al.^3^); across
the 70 papers whose reference list is indexed none cites either protocol, and four are unclassified
in Supplementary S2.

The distribution of optimisers suggests that reported superiority is partly a sampling effect: PSO
appears in 36 papers, RIME in 31, GA in 27 and GWO in 14, with eleven others in single digits. Two
of them,^4^ and^5^, both GWO studies claiming a win over a manually tuned baseline, were read in
full; with 15 families and no correction for multiple comparisons, some will appear to win.

### 2.3 Variance decomposition instead of another comparison

A 75th comparison adds little: what the corpus lacks is an estimate of the denominator. A factorial
decomposition supplies it as a number, the share of the external criterion's variance explained by
factor X. That needs a score whose terms are commensurate (§3) and a controller whose reported
coefficients mean what they say (§4–§5); §6 then supplies the decomposition and makes §5 measurable.

---

## 3. Weighted fitness function and its misalignment

An optimiser sees a score and a controller; the score comes first, because the index in use fails
first.

### 3.1 The weighted index

A line of work on active disturbance rejection control^1^ tunes controller parameters against a
weighted multi-objective index inherited from vibration-isolation practice^6^:

$$
J_{F0} = 0.6\,\overline{|a|} + 0.3\,\overline{|e|} + 0.1\,\overline{u}
$$

where `a` is the acceleration, `e` the tracking error and `u` the control effort, and the bar
denotes an RMS value over the run. The weights 6:3:1 encode a design intent: acceleration matters
most, tracking next, effort least. This suits a seat suspension, where the quantity minimised *is*
acceleration and the reference is zero.

When transplanted to a tracking task the same weights mean something else, because the three
quantities cease to be commensurate. On the plant of this study (`ÿ = −2ẏ − 3y + u + d`, reference
10 mm, disturbance 5 mm, `b = 1/15`, saturation ±2000 N), the RMS values at the median of the 96
feasible draws are in Table 2.

**Table 2.** Realised share of each term of the weighted index on plant A.

| quantity | RMS | nominal weight | contribution | realised share |
|---|---|---|---|---|
| RMS(acc) | 0.286 | 0.6 | 0.171 | **28.5%** |
| RMS(err) | 6.3 × 10⁻⁴ | 0.3 | 1.9 × 10⁻⁴ | **0.03%** |
| RMS(u) | 4.30 N | 0.1 | 0.430 | **71.5%** |

Across the 96 draws the realised shares stay between 28.0 and 28.6%, 0.002 and 0.13%, and 71.4 and
71.8%. The term with the *smallest* nominal weight therefore contributes about 71% of the index, the
one with the *largest* 28%, and the middle term essentially nothing: 6:3:1 is realised as roughly
28:<1:71. A weight multiplies a physical quantity, and the three differ by four orders of magnitude
in scale.

### 3.2 Consequence: no control ranked first

Set `u ≡ 0`. The controller applies zero effort, the plant responds to the disturbance alone, the
output stays away from the reference, and the steady-state error is 83.3%. Under $J_{F0}$ this
degenerate solution scores **0.00310**, because the effort term is exactly zero and the acceleration
term stays at the free-response level.

In contrast, 100 Latin-hypercube draws score between **0.226** (best) and **10.05** (worst), median
0.645, so the do-nothing controller beats **100 out of 100** of them: the best sampled controller is
worse by 73× and the worst by 3241×. In Figure 1(a) the star sits alone at the far left of the index
axis and above every sampled point on the steady-state-error axis (83.3% against a sampled maximum
of 33.1%), 42× above the 2% limit of A1.

The do-nothing 0.00310 consists *entirely* of tracking error (85%) and free-response acceleration
(15%), with zero effort (Figure 1(b)); every real controller must spend effort, the term that
dominates.

An index minimised by inaction gives first place to inaction, whatever its nominal weights;
normalising the components merely displaces the problem (§3.3).

The 100 draws are a weak opponent, because $J_{F0}$ is intended to be minimised. The optimisers were
therefore run against the literal formula with five algorithms, twelve seeds and 420 evaluations per
run: **none of the 60 runs beat `u ≡ 0`.** The best final index value reached by any optimiser on
any seed is **0.0453**, 14.6× *worse* than doing nothing; four algorithms (OCO, PSO, DE, HHO)
cluster at medians 0.0465–0.0487 and GWO has 0.0906. In Figure 1(a) the 60 final solutions sit just
left of the sampled controllers, 15–63× right of the star: optimisation moves closer to the trap
without entering it.

The reason is deterministic: reaching 0.00310 requires the effort term to vanish, which the
parametrisation rules out; whether a controller outside it could beat inaction remains open, and at
this budget optimisation stays above it.

### 3.3 Effect of component normalisation

A natural objection is that the problem is dimensional, so each term should be normalised by a
reference value. Doing so (dividing by 1, 0.01 and 0.45, respectively) converts the nominal 6:3:1
into an effective 0.6:30:0.22. The result is written $J_{F0}^{norm}$ below, the printed form
$J_{F0}^{lit}$. Error then dominates effort by a factor of 135, so the ranking is rewritten and the
defect displaced.

The do-nothing solution then scores 0.263 and still beats **all 100** sampled controllers (best
0.453); search does defeat it, with **58 of 60** optimised runs scoring below 0.263, so the trap
stops being the optimum. Yet this recovers the controller only in part: those runs reach a median
external IAE of **0.00585** with 46 of 60 feasible, whereas the constrained formulation of §3.4
reaches **0.00021** with 60 of 60 feasible, 28-fold against 69-fold for the literal form (§6.5). A
trap that survives 100 random draws and yields to 420 evaluations has merely been displaced.

The literal formula of §3.1 is therefore the reference form, as the literature prints it, and the
normalised variant a sensitivity check; §6's decomposition rests on the latter (D8; D-codes index
Table 14), so the literal form enters as a cell-level comparison outside factor B. No surveyed paper
reports the realised share.

### 3.4 Constrained formulation A1

The remedy is not another weighting but a statement of what the controller must achieve, following a
recent formulation^7^: "minimise IAE and ITAE subject to stability and sensitivity constraints".
Its frequency-domain constraints are unusable here: the analytically linearised discrete spectral
radius stays within 0.07% of unity at every operating point examined (1.000512 stable, 1.000686
divergent), a separation of 0.02% too narrow to threshold at a condition number of 5.5 × 10⁵. Four
time-domain feasibility proxies are therefore substituted (Table 3):

**Table 3.** The four time-domain constraints of the A1 formulation, and the role of each.

| constraint | threshold | role |
|---|---|---|
| steady-state error `\|y_end − r\|/r` | ≤ 2% | accuracy |
| overshoot `y_max/r − 1` | ≤ 20% | transient |
| total variation rate of `u` | ≤ 0.125 | the role played by M_s: sensitivity to high-frequency model error |
| saturation fraction | ≤ 5% | actuator realism |

The threshold for total variation was fixed at 0.125, between the 90th percentiles of a 60-point Latin-hypercube draw in the two `fal` modes (0.0923 literal, 0.1442 continuous); over the 200 points of S4.4 it is 0.1199 on plant A. Feasibility
uses Deb's constrained dominance rule^8^ with an additive form, `J + M(1 + cv) + 1` with `M = 10³`,
so any feasible solution outranks any infeasible one.

Under this formulation the do-nothing controller is **infeasible outright**, with 83.3% steady-state
error against the 2% bound: the repair removes the degenerate solution from the feasible set.
Constraining total variation in place of a frequency-domain margin is a change of substance (D1,
§10.1).

---

## 4. Influence of the fal definition on the tuning landscape

A score is computed on a controller whose nonlinear part is `fal`; this section checks its
definition before §5 checks the coefficients that multiply it.

### 4.1 Discontinuity of the transcribed linear branch

The nonlinear ADRC law uses

$$
fal(e, a, \delta) = \begin{cases}
|e|^a \operatorname{sgn}(e), & |e| > \delta \\
e/\delta^{\,a-1}, & |e| \le \delta
\end{cases}
$$

The function is linear for small errors and a power law for large ones, `a` setting the curvature of
the power branch and `δ` the width of the linear band. In the reference audited at full text^6^,
the linear branch is written as `e/δ^(a−1)`. The standard, continuous form is `e/δ^(1−a)`, and the
two agree only at `a = 1`. At the switch point `|e| = δ`, the transcribed branch equals `δ^(2−a)`
and the power branch `δ^a`, so their ratio is

$$
\frac{fal(\delta^-)}{fal(\delta^+)} = \frac{\delta^{\,2-a}}{\delta^{\,a}} = \delta^{\,2-2a}
$$

For `a = 0.3` and `δ = 0.011`, this ratio is `0.011^{1.4} ≈ 0.00181`, so the linear branch is
smaller by a factor of 552 and the function **jumps by 552×** across the switch. For `a = 0.75` the
ratio is 0.1049, a jump of 9.5×. For the standard form the ratio is exactly 1.000000, as it must be.

Since `δ < 1`, the sign of the exponent decides the direction. For the first exponent,
`a1 ∈ [0.3, 1]`, `δ^(a1−1) ≥ 1`, so the transcribed form divides by a number greater than one and
**attenuates** small errors, inverting the intent of `fal`, which is high gain near the origin; for
the second exponent, `a2 ∈ [1, 2]`, `δ^(a2−1) ≤ 1`, and the same transcription amplifies small
errors instead. The prevalence of the form remains open: one peer-reviewed tuning study uses it, and
any study that does inherits the distortion measured in §4.2.

According to Figure 2, the jump at `δ = 0.011` is visible at the switch. The discontinuity belongs
to the formula, since refining the step leaves it in place: reducing `Ts` by 16× recovered 4 of 12 unstable points sampled from the 29.

### 4.2 Effect of the fal definition on the landscape

Holding the same 200 Latin-hypercube points, seed, step size and integrator, switching only the
`fal` definition gives Table 4:

**Table 4.** Effect of the `fal` definition on the tuning landscape, same 200 points.

| statistic | literal `fal` | continuous `fal` | change |
|---|---|---|---|
| spread of `δ` across parameter bins | 251× | 1.16× | −99.5% |
| spread of `a2` | 394× | 1.71× | −99.6% |
| spread of `a1` | 3.52× | 1.38× | −61% |
| instability rate | 14.5% | **0.0%** | — |
| dynamic range of J | 6402× | 31× | — |

Each parameter is cut into quintiles and the spread is max/min of the bin medians (Figure 3);
quartile bins (about 43 points each) agree in direction and magnitude, deciles (about 20 points) are
unstable.

Under the literal `fal` the objective is dominated by whether a point happens to fall on the stable
side of the discontinuity. In the continuous mode, the dominant parameters become `a2 (+0.458)`,
`a1 (+0.415)`, `b11 (−0.301)` and `b12 (−0.293)`, so the gains reassert control, consistent with the
equivalent gain scaling as `δ^(a−1)`.

---

## 5. Gain-decoupled reparameterisation

With `fal` defined, the reported coefficient can be examined. The coefficient `b` and the gain the
loop receives differ by the slope of `fal` at the origin; §5.1 states the relation and §5.2–§5.6
test whether replacing one by the other earns its place.

### 5.1 Relationship between reported coefficients and delivered gains

The feedback law applies `fal` to the tracking error and its derivative. For `|e| ≤ δ` the function
returns `e/δ^(1−a)`, so the incremental gain it applies is

```
fal(e,a,δ)/e = δ^(a−1) ≡ κ(a,δ)
```

and for `|e| > δ` it is `|e|^(a−1)`, which at the switch equals `δ^(a−1)` as well (§4.1). In the
small-error region that governs the steady state, the feedback delivered is therefore

```
g11 = b11·κ(a1,δ),    g12 = b12·κ(a2,δ)
```

in place of the reported coefficients. Over the box of this study `κ1` ranges from 1 to 25.1 and
`κ2` from 0.01 to 1, so `b11 = 100` delivers a gain between 100 and 2512, set by the `a1` and `δ`
drawn alongside it. A reported coefficient is comparable only at a fixed `(a,δ)`, which every study
in §2 sets its own; a fixed step in `b11` is a gain step varying 25-fold.

Every comparison below uses one controller, the nonlinear ADRC of reference^6^, written out once
here. The tracking differentiator obeys `v̇1 = v2`, `v̇2 = fhan(v1 − r, v2, r, h0)`; the extended
state observer obeys `ż1 = z2 − β1 e`, `ż2 = z3 − β2 fal(e,a1,δ) + b0 u` and `ż3 = −β3 fal(e,a2,δ)`,
with `e = z1 − y`, `β1 = 3w0`, `β2 = 3w0²` and `β3 = w0³`; the feedback law is
`u0 = b11 fal(e1,a1,δ) + b12 fal(e2,a2,δ) + b13 e3` with `u = (u0 − z3)/b0`, `e1 = v1 − z1` and
`e2 = v2 − z2`, `e3` the filtered derivative of `e2` at time constant `max(h0, 1/w0)`. It runs at
`Ts = 1.25×10⁻⁴` s over 10 s, reference 10 mm at 1 s, disturbance 5 mm at 5 s, saturation ±2000.
Here `b0` is the nominal plant gain `bp`, so `g11` reaches the plant as `g11/bp` and `bp` cancels
it: `g11` is the loop gain. Nine parameters are searched over `r ∈ [10, 200]`, `h0 ∈ [0.001, 0.05]`,
`w0 ∈ [20, 200]`, `b11 ∈ [10, 500]`, `b12 ∈ [5, 100]`, `b13 ∈ [0, 50]`, `a1 ∈ [0.3, 1]`,
`a2 ∈ [1, 2]` and `δ ∈ [0.01, 0.2]`, each mapped linearly onto [0, 1] (S4.11); the plant is given in
§3.1. Here `r` is the speed factor of the tracking differentiator, `h0` its filter factor, `w0` the
observer bandwidth, `b13` the gain on the filtered error, and `β1`–`β3` follow from `w0`.

### 5.2 Gain-decoupled substitution

The coordinate replaces `(b11, b12)` by `(g11, g12)` and recovers the coefficients as `b11 = g11/κ1`
and `b12 = g12/κ2`; the seven remaining dimensions keep their bounds, and every algorithm receives
the same unit hypercube.

The bounds of the gain box need more care: a box bounding `b` over a whole `κ` range implies a
*range* of attainable gains, and reusing the coefficient's upper limit shrinks the space by the
factor `κ` absorbs (D11). The box below is the rectangular hull of the image of the widened
coefficient box: with `b11 ∈ [10, 12560]`, `b12 ∈ [0.05, 100]`, `κ1 ∈ [1, 25.12]` and
`κ2 ∈ [0.01, 1]`, gains span up to `g11 = 315 493` and `g12 = 100`. Because `κ1` and `κ2` share
`a1`, `a2` and `δ`, the exact attainable set is a curved subset of this rectangle, which §5.5 reads as gains under the four A1 constraints and pairs with two coefficient-box arms.

The substitution leaves the controller family and the global optimum unchanged wherever both boxes contain it; only the search geometry changes.

### 5.3 Effect of the substitution

According to Figure 4, the same 200 Latin-hypercube points are regressed on the same objective
twice, first on `ln b11`, `ln b12`, `a1`, `a2`, `ln δ`, then with the coefficients replaced by the
two gains.

In Table S1 the nonlinearity parameters lose most of their apparent importance: on A both fall below
any threshold, on B they stay above it, and the coordinate raises what the gain pair explains from
19.3% to 63.6%. Adding the two `a·ln δ` interaction terms implied by the identity leaves this
unchanged: on A the coefficient-coordinate `|t|` becomes 4.33 and 5.35 against 0.36 and 0.34 as
gains (S5). Out of sample they predict equally: over 20 repeats of five-fold cross-validation the
pooled out-of-fold R² of `ln J` is 0.300 against 0.315 on A, 0.665 against 0.682 on B (S5.1), so the
fall in `|t|` re-describes one fit and the gain pair adds no predictive power. Two ablations locate
where the nonlinearity acts on `J` (Table 5):

**Table 5.** Where the `fal` nonlinearity acts on `J`: two channel ablations.

| ablation | condition | effect on `J` |
|---|---|---|
| control law linearised (`b→g`, `a→1`) | error inside the band | `< 10⁻¹⁵` at every point |
| the same, error outside the band | as above | up to 0.10, `r = 0.84` with out-of-band error energy |
| observer linearised (`a→1`, `β2`, `β3` × `δ^(a−1)`) | all of it | `< 10⁻¹⁵` at every point |

`fal` enters twice: `a` scales a gain the coefficient carries and sets gains no searched variable
carries. The control channel absorbs its two gains exactly; the observer delivers three gains,
`3w0`, `3w0²κ1` and `w0³κ2`, onto which `(w0, a1, a2)` maps bijectively, so the substitution leaves
it untouched. The residual sits there: given `(g11, g12)`, the `a` block explains 0.07% of `ln J` on
A and 5.50% on B; adding the three observer gains brings A to 1.26% and B to 1.63% (S4.5). Folding
`a1, a2` into one equivalent bandwidth requires `3(a1−1) = 2(a2−1)`, a coordinate identity. Under
the literal branch the substitution halves `a2`'s significance, from 11.1 to 6.6, and leaves `a1`'s,
from 7.0 to 7.3, because there `a` also sets the jump `δ^(2−2a)` (§4.1).

Under the literal branch `b11` and `b12` explain 1.9% of the variance of `ln J` as coefficients and
28.7% as gains: the pair is unchanged, its description changes.

### 5.4 Order of the two repairs

The two defects interact in one direction: the coordinate decouples the gain completely only once
`fal` is continuous, and applied to the literal branch first it leaves `a1` as significant as
before, attributing to the shape parameter what the discontinuity causes.

### 5.5 Effect of the coordinate on the tuning result

Five arms are compared under one design: five algorithms, 12 seeds and 420 evaluations, with the encoding or the admissible box changing between arms (Table 6).

**Table 6.** Encodings of the same tuning problem on plant A. `vs original, paired` is the median of the 60 within-pair ratios; the ratio of marginal medians is 1.49×, 1.57×, 1.37× and 1.46× for the four rows below the first, and IQR is that of log₁₀ IAE.

| arm | searched variable | median log₁₀ IAE | vs original, paired | IQR width | span of algorithm medians | η²(A) |
|---|---|---|---|---|---|---|
| original A1 | `b11 ∈ [10, 500]` | −3.679 | — | 0.155 | 1.52× | 0.373 |
| widened coefficient box | `b11 ∈ [10, 12 560]` | −3.851 | **1.42×** | 0.023 | 1.05× | 0.151 |
| widened box read as gains, unconstrained | `g11 ∈ [10, 315 493]` | **−3.874** | **1.52×** | 0.010 | 1.02× | 0.074 |
| matched gain coordinate, box as constraints | `g11, g12`, with `b11, b12` in the widened box | −3.816 | 1.27× | 0.074 | 1.21× | 0.259 |
| matched gain coordinate, box as projection | `g11, g12`, `b11, b12` projected onto the widened box | −3.843 | **1.42×** | 0.028 | 1.07× | 0.346 |

According to Table 6, widening the coefficient box alone lowers the median tracking error 1.42-fold;
reading it as gains without restraint adds 1.05-fold, but that arm reaches gains the box cannot
deliver. The fourth arm enforces `b11 = g11/κ1 ∈ [10, 12 560]` and `b12 = g12/κ2 ∈ [0.05, 100]` through the feasibility rule, so its attainable set is the widened coefficient box; on it the box gives 0.93× on A and 0.91× on B (p = 6.6×10⁻¹⁰ and 9.8×10⁻⁸; wins 54 and 47 of 60 pairs). The box enters that arm as two Deb constraints and a penalty, the widened arm as bounds: constraint handling differs too. A fifth arm keeps the gain rectangle and decoding but projects the coefficients onto the box, with no penalty (S4.10). Under that symmetric enforcement the box gives 0.991 on A and 1.013 on B (p = 0.041 and 0.050), the sign reversing between plants, and the Deb arm is 1.067× and 1.094× worse than the projection arm in the same coordinate (p = 6.9×10⁻⁹ and 9.8×10⁻⁹). Both matched arms are post hoc; their 60 pairs are 5 algorithms × 12 seeds, not independent. The 1.08× of the Deb arm is withdrawn as a coordinate effect and attributed to the constraint treatment; the 1.05× and pinned-breakpoint contrasts of S4.6 measure attainable sets, not coordinates (97% and 88% of its gain-coordinate solutions lie outside the box).

Reading the widened box as gains also shifts the shape parameters: median `δ` from 0.017 to 0.117
and `a1` from 0.33 to 0.61, the latter only where the control gain is decoupled, so `a1` is a
consequence rather than a mediator (S4.6–S4.10).

### 5.6 Verification on a second plant

A second plant, with bandwidth up 1.6-fold and damping changed from under- to critical, repeats the
boxes with its chattering threshold recalibrated (D12, Table 7).

**Table 7.** The two plants, the three encoding layers and the two matched arms on each. IAE is
`mean|e|/r` over the run; p is the two-sided Wilcoxon signed-rank test on paired log-ratios.

| | Plant A | Plant B |
|---|---|---|
| `ωn` / `ζ` | 1.73 / 0.58 | 2.83 / 1.00 |
| input gain `b` | 0.0667 | 0.200 |
| median `RMS(u)` | 5.20 | 1.75 |
| median IAE, 200 LHS draws | 1.10×10⁻³ | 1.23×10⁻³ |
| steady-state control `u_ss` | 0.375 | 0.375 |
| median log₁₀ IAE, three layers / Deb / projected | −3.679 / −3.851 / −3.874 / **−3.816** / −3.843 | −3.674 / −3.830 / −3.858 / **−3.797** / −3.833 |
| paired ratio, box and unconstrained coordinate | 1.42× (p=1.6×10⁻¹¹) / 1.05× (p=1.9×10⁻⁸) | 1.42× (p=1.6×10⁻¹¹) / 1.045× (p=1.6×10⁻⁹) |
| paired ratio, coefficient over matched gain (Deb) | **0.93×** (p=6.6×10⁻¹⁰) | **0.91×** (p=9.8×10⁻⁸) |
| paired ratio, coefficient over matched gain (projected) | 0.991× (p=0.041) | 1.013× (p=0.050) |
| `δ` median, coefficient and gain | 0.017 / 0.117 | 0.014 / 0.096 |
| span of algorithm medians, three layers / Deb / projected | 1.52× / 1.05× / 1.02× / 1.21× / 1.07× | 1.49× / 1.12× / 1.03× / 1.34× / 1.07× |
| η²(A), three layers / Deb / projected | 0.373 / 0.151 / 0.074 / 0.259 / 0.346 | 0.396 / **0.469** / 0.181 / 0.462 / 0.135 |
| runs on the upper `b11` bound | 18 of 60, 20 of 60 | 16 of 60, 21 of 60 |

The plants also differ beyond their dynamics, though the A1 cell, which carries no effort term, is
exempt (D13). The weighted index punishes `RMS(u)` (median 5.20 on A, 1.75 on B), 2.97× against
`b_B/b_A` = 3.00, while accuracy matches (IAE ratio 0.89) and steady-state control is equal by
construction: one `λ` prices effort at `λ/b`. Setting `λ_B = 3λ_A` raises the rank correlation of
the landscapes from 0.8612 to 0.9677, peaking at 3.00·λ_A and decaying either side; without the
effort term ρ = 0.7403 (D13, S4.9).

According to Table 7, both plants order the three encoding layers alike and both boxes bind; the matched sets give 1.08-fold and 1.10-fold for the box under Deb constraints but 0.99× and 1.01× under projection, so the first is a constraint effect and neither coordinate is the better search space. η²(A) fails to replicate, rising at B's widened layer, so that claim rests on the span, monotone on both plants.

### 5.7 Model implementation and Simulink verification

Every comparison above rests on one implementation, so both plants and the controller were coded
twice: as the recursion of §5.1 and as a Simulink model (the controller a MATLAB Function block at
the same period, each plant its zero-order-hold discretisation, Figure 6). On 32 points spanning
both plants and both `fal` conventions the outputs agree to 2×10⁻¹⁰ and the IAE to 10⁻⁵ relative;
the model and build script are S6.

---

## 6. Variance decomposition

The score (§3) and the controller coordinate (§4–§5) can now be priced against the algorithm itself,
on one external criterion.

### 6.1 Factorial design

The design crosses the algorithm (A) with the fitness definition (B); `fal` (C) has a single level
(D2).

**Table 8.** Design of the 5 × 2 factorial.

| factor | levels | notes |
|---|---|---|
| A (algorithm) | OCO^9^, PSO^10^, DE^11^, GWO^12^, HHO^13^ | 5 |
| B (fitness, §3) | $J_{F0}^{norm}$ (**component-normalised**, §3.3, D7) / A1 (constrained, §3.4) | 2 |
| C (`fal`, §4) | continuous only | **1, see D2** |
| seeds | 12 | balanced |
| budget | 420 objective evaluations (pop 20 × 20 iterations, plus the 20-member initial population) | 420 for four algorithms, 708–816 for HHO (D3) |

Every run of Table 8 is scored by an **external criterion**, `J_ext = mean|e|/r` over the 10 s run —
the IAE term of A1 — with the four feasibility flags recorded beside it and no penalty gate: every
final solution, in both fitness cells, is re-evaluated under A1, which shares part of that
objective, and §6.3 measures the cost.

The 120 runs took 58 820 simulations and 196.7 min on 11 workers, without failure.

A cell-level run repeats the $J_{F0}$ cell with the **literal** formula of §3.1, same algorithms and
seeds (+60 runs, 29 410 simulations), outside factor B (D8), checking whether the effect of §3.2
survives the printed formula; it does, more sharply (§6.5).

η² is the sum of squares attributable to a factor over the total of the balanced design, with each
run's deviation from its own cell mean as the residual (110 df); it is repeated on the ranks, which
are insensitive to sentinel penalties.

### 6.2 Pre-registered criteria and the main decomposition

The thresholds were fixed in the analysis script before the runs and are reported unchanged (Table
S4); no externally dated registry exists, so this time order rests on the script history.

Against them, the decomposition on log₁₀ of the external IAE is plotted in Figure 5(a) and listed in
Table 9:

**Table 9.** Variance decomposition of the external criterion.

| term | SS | df | MS | F | p | η² | partial η² |
|---|---|---|---|---|---|---|---|
| **A** (algorithm) | 0.0854 | 4 | 0.0213 | 2.71 | 0.034 | **0.0013** | 0.090 |
| **B** (fitness) | 62.32 | 1 | 62.32 | 7916 | < 10⁻¹⁰⁰ | **0.9772** | 0.986 |
| **A × B** | 0.5016 | 4 | 0.1254 | 15.93 | 2.6 × 10⁻¹⁰ | 0.0079 | 0.367 |
| residual | 0.8659 | 110 | 0.00787 | — | — | 0.0136 | — |
| total | 63.77 | 119 | — | — | — | 1.0000 | — |

After rank transformation, η²(A)=0.0084, η²(B)=0.7501, η²(AB)=0.0926, residual 0.1489; the ordering
is unchanged.

### 6.3 Independence of the external criterion

The external criterion carries a circularity: the A1 fitness is the IAE under the four constraints,
and so is the criterion, so in that cell the quantity that scores each run is the one it was tuned
to minimise — item 2 of the checklist, broken here (D10).

To measure the cost, the 120 final solutions were re-scored on a criterion neither fitness optimises
(Table S5). The held-out scenario changes the excitation and, in two of three variants, the plant: a
two-step reference (0.01 at 1 s, 0.014 at 6 s), the disturbance moved to 4 s and reversed, and a 20%
gain error. All 120 reproduce their archived objectives exactly.

The decomposition barely changes: B keeps 97% of the variance and A stays below 0.3% in all three
variants, and the ordering survives, GWO being first in the $J_{F0}$ cell and last in A1 on the
held-out criterion too (§6.5). The circularity bought the original criterion a factor of 1.4 to 2.0
and nothing else.

### 6.4 Interpretation of hypothesis H-A

The small pooled η²(A)=0.0013 reflects the contrast between the two cells. Holding the fitness
fixed, the algorithm explains 37–58% of the variance **on the external criterion** within each cell
of Table S7 (Table S6): the between-fitness variance is about 730 times the algorithm's own share
and dominates the denominator. A × B carries six times the variance that A does (0.0079 against
0.0013, F(4,110)=15.9 against 2.7), and the cells disagree in direction rather than degree, so their
marginal means nearly cancel; the conditional effects are the estimand of interest.

Within the same design A and B are commensurable: 0.00134 against 0.977. **The algorithm matters,
and the gap between the two fitness definitions is about 730 times larger.** Factor B changes the
scoring expression and the feasibility treatment together, which a post hoc 2 × 2 follow-up on plant A (240 runs, Table S7) separates: scoring carries η²=0.966 (F=13 710), feasibility treatment 0.00002
(F=0.28), their interaction 0.0054 (F=77), the algorithm 0.0013. Feasibility is paid in the
deliverable, not the score: the unconstrained IAE cell has a median 1.44× lower but is infeasible
60/60; under weighted scoring constrained dominance raises feasibility 77%→100% and lowers the
median 1.13×. The 730-fold ratio belongs to the scoring expression. On ranks of the 2 × 2 the scoring factor carries 0.750 against 0.0075 for the algorithm. On the held-out criterion the same order holds: across the three variants scoring carries η²=0.69–0.96, feasibility at most 0.010 and the algorithm 0.0015–0.0078 (S5.7).

### 6.5 Ranking reversal

Factor B's 0.977 reaches the individual algorithms as a ranking reversal: five algorithms, 12 seeds
and 420 evaluations are fixed, only the objective changes, and every solution is scored on the same
external criterion (Table 10):

**Table 10.** External criterion by objective handed to the same optimiser.

| objective handed to the optimiser | median external IAE | feasible | best IAE |
|---|---|---|---|
| weighted index, **literal formula** | 0.01440 | **11/60** (18%) | 0.00184 |
| weighted index, normalised | 0.00585 | 46/60 (77%) | 0.00184 |
| **constrained formulation (A1)** | **0.00021** | **60/60** (100%) | 0.00016 |

According to Table 10, the best solution in each of the first two rows is PSO seed 11, but the two
are separate runs, one from each fitness expression, whose external IAE differs by 1.3×10⁻⁷
(0.0018398 and 0.0018400). The median controller under the constrained formulation tracks **69×**
better and is feasible 5.5 times as often. At equal 100% feasibility the scoring expression accounts
for 24.8× of that gap (weighted 0.00518 against 0.00021), the remainder from the literal weights and
penalty-only treatment. The normalised variant narrows the gap to 28× and stops there, the practical
size of factor B.

The within-seed mean rank of the external criterion (1 = best tracking) is in the blocked layout for
Friedman^14^ (Table 11); the last column repeats the A1 cell on the held-out criterion of §6.3:

**Table 11.** Within-seed mean ranks of the external criterion, three objectives.

| algorithm | weighted index (literal) | weighted index (normalised) | constrained (A1) | A1, held-out criterion |
|---|---|---|---|---|
| OCO | 3.67 | 3.33 | **1.67** | **1.75** |
| PSO | 3.50 | 3.42 | 2.83 | 2.75 |
| DE | 3.21 | 3.92 | 2.83 | 3.08 |
| GWO | **1.17** | **1.17** | 4.67 | 4.67 |
| HHO | 3.46 | 3.17 | 3.00 | 2.75 |
| Friedman *p* | 0.00035 | 0.00023 | 0.00019 | 0.0003 |

According to Table 11, GWO delivers the **best** under either weighted form and the **worst** under
A1, OCO last under the literal form and first in A1. A pairwise layer in S1 (Wilcoxon signed-rank
paired by seed, Holm within each column) separates GWO from all four opponents under both weighted
indices and no other pair; under A1 it separates OCO from HHO and DE and those two from GWO, while
no pair involving PSO separates.

**The two criteria reward opposite things**: tracking requires control effort, and effort is the
term the index punishes. Inside the normalised $J_{F0}$ cell the two evaluations of the *same* final
solutions read (Table 12):

**Table 12.** Index value and tracking rank of the same final solutions.

| algorithm | median $J_{F0}^{norm}$ of final solution | within-seed rank of its A1-IAE |
|---|---|---|
| OCO | 0.1565 | 3.33 |
| PSO | 0.1577 | 3.42 |
| DE | 0.1579 | 3.92 |
| HHO | 0.1580 | 3.17 |
| **GWO** | **0.2051** | **1.17** |

Four algorithms drive $J_{F0}$ down to ≈0.157 and track poorly, while GWO sits at 0.205, the worst
index value of the five, and tracks best. Since effort dominates $J_{F0}$ (§3.1, 71%), minimising it
and tracking well are opposite instructions here. The literal cell sharpens the structure: GWO at a
median $J_{F0}$ of 0.0906 against 0.047–0.049 and an IAE of 0.00405 against 0.0125–0.0166. With five
algorithms this is untested (ρ = −0.60, p=0.28) and driven largely by GWO, so it is reported as the
mechanism only.

Feasibility separates the cells cleanly: GWO is **1/12** feasible under the literal index, **0/12**
normalised and **12/12** under A1. Normalised, its solutions are mildly infeasible (violations
0.018–0.638) while tracking 16–28× better than inaction (IAE 0.0030–0.0051 against 0.0828), trading
a small violation for accuracy $J_{F0}$ neither rewards nor punishes; the literal cell is harsher,
49 of 60 infeasible, median violation 2.93.

### 6.6 Budget sensitivity and factor C

The pre-registered budget test pooled the internal objective across cells four orders of magnitude
apart, so its η²(B)=1.000 measures units. It is withdrawn for a post hoc within-cell truncation,
where the algorithm effect is 0.39 (A1) and 0.26 ($J_{F0}$) at 400 evaluations and peaks at 100
(0.52, 0.44): the failure of H-A has a source other than budget. C having one level, η²(C)=0; from
the paired design of §4.2 it is estimated at 0.105 on log₁₀ J, from 171 valid pairs (29 dropped
under the literal form, variance ratio 49.0×), on a different variance base and outside the ranking
of A and B (S3).

---

## 7. Time-domain comparison of the three controllers

The same three controllers, as these papers print a controller:

**Table 13.** The three controllers of §3.2 as this journal prints a controller: plant A,
10 mm reference step at 1 s, 0.005 disturbance at 5 s.

| controller | $J_{F0}$ | IAE | steady-state error | overshoot | settling (2%) | max \|u\| |
|---|---|---|---|---|---|---|
| $u \equiv 0$ (first under $J_{F0}$) | **0.00310** | 0.0828 | 83.3% | — | — | 0 |
| best under $J_{F0}$ (PSO, seed 6) | 0.0453 | 0.0169 | 12.0% | 4.0% | not in 10 s | 1.56 |
| constrained A1, median (GWO, seed 6) | 5.19 | **0.00021** | <0.01% | 3.9% | **1.17 s** | 1080 |

The index orders the three controllers exactly inversely to their tracking (Table 13, Figure 7): the
solution $J_{F0}$ ranks first applies no control at all, 83.3% short of the reference, the best of
the 60 runs under $J_{F0}$ is still 12% short at 10 s, and the median constrained solution settles
in 1.17 s with 3.9% overshoot but would rank last by $J_{F0}$, 5.19 against 0.00310.

---

## 8. Discussion

The time-domain table makes the decomposition concrete: a ranking carries meaning only relative to
an index, and a weighted sum with unexamined weights may rank how well each algorithm finds the
inaction attractor — four land at 3.17–3.92 on tracking, GWO with median 0.205 first.

The algorithm holds η²(A)=0.0013 of the pooled variance; 99.9% lies outside it, 97.7% in the fitness
definition alone. Algorithm research retains value, since η²(A) is 0.37–0.58 within a cell and OCO
leads under A1; a comparison on an unexamined index measures something else.

The constrained formulation is a different kind of object: feasibility is a predicate in place of a
penalty, so a degenerate solution stays outside the feasible set whatever its index value. It buys a
69-fold lower median tracking error and a feasible rate rising from 18% to 100% (§6.5), at the cost
of domain-specific thresholds.

---

## 9. Checklist of five items

The five items below follow from what the 74 papers omit and are applied here (§10 lists the
departures).

1. **Report the fitness function in executable form**, with the normalisation and units of each
   term, and the realised share of each term at one operating point.
2. **Score every run by a criterion independent of the objective being optimised.** If the
   objective is the criterion, the comparison is circular.
3. **Cross at least one non-algorithmic factor factorially**, whether fitness, implementation,
   step size or termination rule, and report its η² alongside the algorithm's.
4. **Test the ranking, not just the means**, with a paired non-parametric test (Wilcoxon^15^,
   Friedman^14^), a multiple-comparison correction and a rank-based effect size.
5. **Report the budget actually consumed**, per algorithm; if an algorithm's internal structure
   evaluates the objective a different number of times, this should be stated.

---

## 10. Limitations and deviations

Table 14 lists every departure from the pre-registration and from the checklist, with its effect on
the conclusions; item 1, the executable fitness, is applied in §3.1.

### 10.1 Deviations from pre-registration and from the checklist

**Table 14.** Deviations from pre-registration and from the checklist.

| id | deviation | effect on conclusions |
|---|---|---|
| **D1** | Frequency-domain constraints (stability margin, M_s) replaced by time-domain total variation | Changes the substance, motivated by the 0.02% spectral-radius separation (§3.4) |
| **D2** | Factor C has one level, not two | H-C not testable, η²(C)≡0 structural. Compensated by the paired design of §4.2, on a different variance base |
| **D3** | HHO consumed 708–816 evaluations against a nominal 420 | HHO ranks mid-field in all three cells (3.46 / 3.17 / 3.00), so the excess did not convert into an advantage. The budget was not equal, a failure of item 5 |
| **D4** | Rank transformation gives η²(AB)=0.0926 against 0.0079 untransformed | An interaction masked by sentinel values. Orderings unchanged |
| **D5** | H-D is entangled with H-B, since at η²(B)=0.98 the test "Ση²<0.60" cannot pass | A defect in the pre-registration itself |
| **D6** | The pre-registered budget test pooled two scales | Withdrawn (§6.6), replaced by a within-cell version that is post hoc |
| **D7** | An earlier main run used a component-normalised $J_{F0}$, which realises 0.6:30:0.22 | The decomposition therefore uses the normalised variant. The literal-form re-run (§3.1, §6.1) is its cell-level check, and it strengthens the headline claims, since the literal index is the harsher case |
| **D8** | The literal re-run covers only the $J_{F0}$ cell, so the decomposition rests on the normalised variant | η²(B)=0.977 quantifies normalised-weighted against constrained; S5.7 separates it into scoring (0.966), feasibility treatment (0.00002) and their interaction (0.0054). Folding the literal variant in would raise it, not lower it, and would mix two runs |
| **D9** | Pairwise tests sit in S1, against item 4 of the checklist | Delegated so that they cannot inflate the main text, and the ranking statements here stay ordinal |
| **D10** | The external criterion is the objective of the A1 cell, against item 2 of the checklist | On a held-out criterion the structure is unchanged, η²(B)=0.970–0.972 and η²(A)=0.0019–0.0027. The defect inflates the B/A ratio by 1.4 to 2.0 and leaves the conclusions unchanged |
| **D11** | The first end-to-end GDR run (60 runs) bounded `g11` by 12560, the coefficient's own limit, while the comparison layer could reach `g11 = 3.15 × 10⁵`. The gain box was therefore up to 25× smaller than the box it was compared against, and both layers saturated their respective bounds | The −0.084 dex gap of that run measures space, not geometry, and it is withdrawn. §5.5 uses a gain box aligned to the comparison layer's attainable set, `g11 ∈ [10, 315 493]` and `g12 ∈ [5 × 10⁻⁴, 100]`. Both runs are archived, so the error is reproducible |
| **D12** | The chattering threshold of the A1 constraint was carried from plant A to plant B unchanged | It cannot be carried: at 0.125 the constraint never binds on B, whose control signal is three times smaller, and the base layer would have been feasible without exception. It was recalibrated to B's own 90th percentile, 0.0396, by the rule used for A |
| **D13** | The effort weight `λ = 0.05` of the weighted index was carried to B unchanged, although the same 3-fold difference in control scale governs it | The identical error as D12, one term over, found only after the factorial: at `λ_B = λ_A` the two plants price effort at `λ/b`, which differs by 3. Aligning it raises the inter-plant rank correlation from 0.8612 to 0.9677 (§5.6). The within-plant comparisons of §5.2–§5.6, where `λ` is common to both arms of a pair, are unaffected, as is the A1 cell, which carries no effort term |
| **D14** | The matched-set arm (S4.10) and the 2 × 2 separation of factor B (S5.7) are post hoc, run after the factorial | Neither enters the pre-registered verdicts. Both narrow the reading of them: the 1.05× of §5.5 is the attainable set of an unconstrained gain box, and the 0.977 of Table 9 is the scoring expression rather than the feasibility treatment |
| **D15** | The matched-set arm (`gdr_box`, S4.10) enforced the coefficient box as two extra Deb constraints and a penalty, while `wide` enforced the same set as variable bounds | The arms differed in constraint handling as well as coordinate, and the 1.08×/1.10× attributed to the coefficient box is withdrawn. Under a hard projection of the same box the two coordinates differ by under 1.3% on either plant (0.99×, 1.01×), the sign reversing (S4.10) |

Ten of these (D6–D15) were found after the main results and are listed at the same prominence,
since reporting the analyses that worked is the practice this paper criticises; the post hoc arms
(S4.10, S5.7, §5.5) carry no multiplicity adjustment and are read as descriptive.

### 10.2 Scope

- Two plants, `ÿ = −a1pẏ − a2p y + b u + d`, with `(a1p, a2p, b) = (2, 3, 1/15)` for A and
  `(5.6569, 8, 0.2)` for B; the index arithmetic of §3.1 is plant-specific, so the numbers are not
  extrapolated.
- The `fal` result of §4.1 is a property of the formula and therefore general, while the *magnitude* of its landscape effect is plant- and step-size-specific.

---

## 11. Conclusion

The coefficients that metaheuristic ADRC tuning reports differ from the gains the controller
receives: `fal` applies an error-dependent gain `δ^(a−1)` near the origin, so `b` acts only through
the product `b·δ^(a−1)`, and over this study's box a fixed `b` spans a factor of 25 in delivered
gain. A table of coefficients produced under one `(a, δ)` therefore cannot be compared with one
produced under another. S2.5 holds the per-paper extraction but does not code whether the surveyed
papers report `(a, δ)` with `b`, so the defect's prevalence is left open.

The substitution is exact within the linear band `|e| ≤ δ`, on the control law and on the observer,
whose three delivered gains are carried bijectively by three searched parameters (§5.3). On 200
points it removes the significance of the two nonlinearity parameters on the first plant and raises
what the gain pair explains from 17.9% to 36.2%, to 63.6% on a second plant where they stay
significant (§5.6). It is worth an interpretation and no search gain: with the coefficient box enforced alike on both coordinates the medians differ by under 1.3% (0.99× and 1.01×), the 1.05-fold and pinned-breakpoint ratios having compared arms that did not share attainable gains (§5.5, S4.6).
What remains for practice is the box itself, a box-size effect rather than a coordinate gain:
widening it lowers the median tracking error 1.42-fold. Under the literal branch the jump of
`δ^(2−2a)` lies outside any gain reparameterisation, which fixes the order of the two repairs.

With both repairs the comparison acquires a definite meaning. The scoring expression accounts for η²=0.966 of the variance (0.96 on the nominal held-out variant), the feasibility treatment for 0.00002 with 0.0054 in their interaction, and the algorithm for 0.0013, a pooled figure that hides a
cancellation: inside a cell the algorithm accounts for 37–58%, the two fitness cells put GWO at
opposite ends, and the formulation that tracks 69-fold better while raising the feasible rate from
18% to 100% ranks it last.

What transfers is the design: an external criterion, a matched attainable set, and the thresholds
fixed in advance. None is an algorithm, and all three are reported less often.

---

## Statements and Declarations

### Ethical approval

Not applicable. This study involves no human participants, human data, or animal subjects.

### Consent to participate

Not applicable.

### Consent for publication

Not applicable.

### Declaration of conflicting interest

The author(s) declared no potential conflicts of interest with respect to the research,
authorship, and/or publication of this article.

### Funding

⟨待填：若确有基金，用 SAGE 句式 "The author(s) disclosed receipt of the following financial
support for the research, authorship, and/or publication of this article: <基金名> (<编号>)."
若确无基金，改为 "The author(s) received no financial support for the research, authorship,
and/or publication of this article."⟩

### Data availability

The simulation code, the Latin-hypercube parameter draws, the per-run result files and the
analysis scripts that regenerate every table and Figures 1-5, with the corpus records and the
manuscript files, are openly available at https://github.com/541905440/adrc-tuning-repro. The
Simulink model and the two Python modules it calls are included in Supplementary S6, and S4.11
lists the scripts behind the second-plant and post hoc analyses.

### Supplementary material

Supplementary S1 (pairwise comparisons with Holm correction behind the rankings of §6.5),
S2 (the 74-paper corpus by DOI, behind the counts of §2.2), S3 (budget sensitivity, behind
§6.6) and S4 (the second plant, the negative dwell test, the threshold recalibration, the
channel ablation and the five delivered gains, the pinned-`δ` mediation design, the coupling
dose, the two-channel factorial and the effort-weight alignment, behind §5.3, §5.5 and §5.6),
S5 (six tables moved from the main text plus the 2 × 2 table S7, behind §5.3, §5.5, §6.2,
§6.3 and §6.4), and S6 (the Simulink model, its build script, the alignment harness and the two
Python modules it calls, behind §5.7 and Figure 6) accompany this article.

### Author contributions

⟨待填：单作者时写 "The author conceived the study, designed the experiments, wrote the
analysis code, and wrote the manuscript."；多作者按 CRediT 逐项列⟩

## References

1. Han J. From PID to active disturbance rejection control. IEEE Trans Ind Electron. 2009;56(3):900-906.
2. Derrac J, García S, Molina D, Herrera F. A practical tutorial on the use of nonparametric statistical tests as a methodology for comparing evolutionary and swarm intelligence algorithms. Swarm Evol Comput. 2011;1(1):3-18.
3. García S, Molina D, Lozano M, Herrera F. A study on the use of non-parametric tests for analyzing the evolutionary algorithms' behaviour: a case study on the CEC'2005 Special Session on Real Parameter Optimization. J Heuristics. 2009;15(6):617-644.
4. Ren J, Chen Z, Yang Y, Sun M, Sun Q, Wang Z. Grey wolf optimization based active disturbance rejection control parameter tuning for ship course. Int J Control Autom Syst. 2022;20(3):842-856.
5. Gao B, Guan H, Shen W, Ye Y. Application of the gray wolf optimization algorithm in active disturbance rejection control parameter tuning of an electro-hydraulic servo unit. Machines. 2022;10(8):599.
6. Yang X, Guo B, Tao W, Huang W, Wu X, Zou L. Improved snake-optimizer-tuned active disturbance rejection control of MR seat suspension systems. J Low Freq Noise Vib Act Control. 2026;45(4):2738-2756.
7. Kim SM, Pak SH, Paek SY, Yu KC, Hwang MH, Kim JS. A rule of robust optimal parameter tuning of active disturbance rejection control based on second order plus dead time model approximation. J Ind Manag Optim. 2025;21(3):2130-2147.
8. Deb K. An efficient constraint handling method for genetic algorithms. Comput Methods Appl Mech Eng. 2000;186(2-4):311-338.
9. Farek L, Benaidja A. Octopus Camouflage Optimization: a population-state-aware metaheuristic. Knowl Based Syst. 2026;350:116583.
10. Kennedy J, Eberhart R. Particle swarm optimization. In: Proceedings of the IEEE International Conference on Neural Networks. Piscataway (NJ): IEEE; 1995. p. 1942-1948.
11. Storn R, Price K. Differential evolution - a simple and efficient heuristic for global optimization over continuous spaces. J Glob Optim. 1997;11:341-359.
12. Mirjalili S, Mirjalili SM, Lewis A. Grey wolf optimizer. Adv Eng Softw. 2014;69:46-61.
13. Heidari AA, Mirjalili S, Faris H, Aljarah I, Mafarja M, Chen H. Harris hawks optimization: algorithm and applications. Future Gener Comput Syst. 2019;97:849-872.
14. Friedman M. The use of ranks to avoid the assumption of normality implicit in the analysis of variance. J Am Stat Assoc. 1937;32(200):675-701.
15. Wilcoxon F. Individual comparisons by ranking methods. Biometrics Bull. 1945;1(6):80-83.

## Figure captions

**Figure 1.** A weighted multi-objective index ranks a failed controller first.
(a) Upper panel: 100 Latin-hypercube parameter draws, positioned by the weighted index
$J_{F0}$ (horizontal, log scale) and by steady-state error (vertical, log scale). The
dashed horizontal line is the 2% steady-state accuracy limit, the first of the four
feasibility constraints of the alternative objective A1 (§3.4), so the region above it is
inadmissible under that formulation while the region below it is admissible with respect to
accuracy alone. The open ring marks the sampled controller with the lowest index value
(0.226). Marker shape refers to the full A1 constraint set (steady-state error ≤ 2%,
overshoot ≤ 20%, control-variation rate ≤ 0.125, saturation fraction ≤ 5%): a filled dot
satisfies all four and a cross violates at least one, so a cross below the dashed line is a
controller that is accurate at steady state but fails a transient or effort limit. Four of
the 100 draws are crosses. The
do-nothing controller (`u ≡ 0`, star) has the lowest index value of all 101 candidates, by a
factor of 73 over the best sampled controller and 3241 over the worst, while its 83.3%
steady-state error exceeds every sampled point (maximum 33.1%) and violates the 2% limit by
a factor of 42. Lower strip, sharing the x axis: the final index value of all 60 optimised
runs under the literal formula of §3.1 (5 algorithms × 12 seeds, 420 closed-loop
simulations each). The strip makes the three populations directly comparable: do-nothing
at 0.0031, optimiser finals in a band at 0.045–0.195, best sampled controller at 0.226. Not
one of the 60 reaches the star; the closest is 14.6× above it. (b) Realised share of each
term in $J_{F0}$. The nominal weights are 6:3:1; on physical variables the realised shares
are 15:85:0 for the do-nothing solution and 28:<1:71 for every real controller. The term
with the smallest nominal weight contributes 71% of the index.

**Figure 2.** The transcribed `fal` definition is discontinuous at `|e| = δ`; the continuous form
joins exactly. Two cases are shown side by side, left `a = 0.30` and right `a = 0.75`, both with
`δ = 0.011`, plotting `|fal(e)|` against `|e|` on log–log axes. For `|e| > δ` the two definitions
coincide (both are `|e|^a`), so only the linear segment differs. At `|e| = δ` the continuous form
meets the power branch exactly (ratio 1.000000); the literal form `e/δ^(a−1)` falls below it by a
factor of 552 at `a = 0.30` and 9.5 at `a = 0.75`. The discontinuity is a property of the formula,
not of the discretisation, so refining the step size cannot remove it (§4.1).

**Figure 3.** Effect of the `fal` definition on the tuning landscape. Same 200 points, same seed,
same step size; only the definition changes. Bin medians with interquartile bands for four
parameters. Spread across quintile bins falls from 251× to 1.16× for `δ` and from 394× to 1.71×
for `a2`.

**Figure 4.** The nonlinearity parameters are important only in the coordinate that hides the
gain. Same 200 Latin-hypercube points and same objective, two regression specifications. (a)
Student $|t|$ of the nonlinearity terms in a model of $\ln J$ on $\ln b$, $\ln \delta$ and the two
shape parameters, for the literal `fal` branch (left pair) and the continuous one (right pair), in
$b$ coordinates (red) and $g$ coordinates (blue). Under the continuous branch the substitution
takes $a_1$ from 4.11 to 0.25 and $a_2$ from 5.15 to 0.37, both below the threshold marked by the
dashed line. Under the literal branch $a_1$ is unchanged, at 7.0 against 7.3, because there the
shape parameter also scales the jump of §4.1. (b) Variance of $\ln J$ explained by the coefficient
pair alone, $b_{11}$ and $b_{12}$ (red) against $g_{11}$ and $g_{12}$ (blue). The pair explains
1.9% of the variance as coefficients and 28.7% as gains under the literal branch, and 17.9%
against 36.2% under the continuous one.

**Figure 5.** Variance decomposition and its consequences: the scoring expression, not the
optimiser, sets the outcome. (a) Effect sizes: A (algorithm) 0.0013, B (fitness) 0.9772, C (`fal`
implementation) 0.1048, with C estimated from a paired parameter-space design on a different
variance base, hence hatched and not ranked. The 2 × 2 follow-up separates B into the scoring
expression (0.966), the feasibility treatment (0.00002) and their interaction (0.0054) (Table
S7). (b) Within-cell algorithm effect as a function of
budget. It is zero at the initial population, peaks near 100 evaluations (0.52 constrained / 0.44
weighted), and declines to 0.39 / 0.26 at 400 evaluations; it exceeds the 0.10 threshold at every
truncation beyond the initial population. A horizontal line at the pooled value of 0.0013 marks a
quantity that shares no denominator with the within-cell curves and is drawn only to show the gap.
(c) Within-seed mean rank of the external criterion (1 = best tracking) under three objectives
handed to the same optimisers. GWO is ranked first under both weighted indices (1.17 in each) and
last under the constrained formulation (4.67); the two weighted forms agree with each other and
disagree with A1. All three differences are significant (Friedman p = 0.00035, 0.00023, 0.00019).

**Figure 6.** The closed loop of §5.7 as a Simulink model. The controller is one MATLAB Function
block (`adrc_step`) evaluated at $T_s = 1.25\times10^{-4}$ s; each plant enters as its
zero-order-hold exact discretisation, so no numerical integrator sits inside the loop; the unit
delay on the actuator path carries the one-sample computational delay of the reference
implementation; the lower branch accumulates mean $|y - r|$. The model, its build script and the
alignment harness are Supplementary S6.

**Figure 7.** The three controllers of Table 13, plant A. (a) Output against a 10 mm reference
step at $t = 1$ s and a 0.005 disturbance at $t = 5$ s. The controller the weighted index ranks
first ($u \equiv 0$) is the disturbance response and nothing else; the best solution reached under
the same index never reaches the reference; the constrained solution settles in 1.17 s. (b)
Control effort on a symmetric logarithmic axis; the transient of the constrained solution reaches
1080, as given in Table 13.

---
