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

A survey of 74 metaheuristic ADRC papers reports little on objective design or statistical testing.
This audit, not a new optimiser, finds that fitness dominance depends on the contrast: the
transplanted index dominates, two reasonable objectives reverse. A 5 × 2 × 12 factorial scored
externally gives η² = 0.977 for fitness against 0.0013 for algorithm; cells cancel, unlike the
37–42% within-cell share. Re-optimising under a second objective keeps the pooled share at 0.978,
but Fit 0.021 against algorithm 0.416 on the two reasonable objectives; within-cell stays 37–52%.
H set feasibility on the held-out scenario, confounding the reversal. A 2 × 2 splits scoring (0.966), feasibility (0.00002) and interaction (0.0054); non-IAE
criteria confirm 0.90–0.97. A 6:3:1 index realising 28:<1:71 ranks no-control first; a constrained
form removes it and tracks 28-fold normalised and 69-fold literal, in-criterion. All results are
from one plant, a transplanted index and two reasonable objectives.

A second question tests a coordinate change. A reported coefficient `b` is not the gain the loop
applies, because `fal(e,a,δ)` multiplies its input by `δ^(a−1)` near the origin; searching the
delivered gain `g = b·δ^(a−1)` is an identity from that definition. With `fal` continuous the two
shape parameters' |t| fall below 2 on the first plant and the gain pair's explained variance rises
from 17.9% to 36.2%; the substitution is pointwise exact in the control law but predicts no better
out of sample. As a search coordinate it shows no
gain: with the gain arm's box hard-projected (bound in 92.6% and 88.6% of evaluations), median
relative IAE differs under 1.3% (0.99×, 1.01×), sign reversing; widening the box lowers it 1.42-fold,
a box-size effect. On a second, wider-bandwidth plant the coordinate and encoding comparisons repeat,
but the factorial does not.

**Keywords:** ADRC; metaheuristic optimisation; fitness function design; reparameterisation; variance decomposition; reproducibility

---

## 1. Introduction

Active disturbance rejection control (ADRC) estimates the lumped disturbance with an extended state
observer and cancels it in the control law; an optimiser sets its nine parameters. Of 74 papers
surveyed (Table 1), 33 name one optimiser, 25 (34%) assert a win, 6 (8%) report a statistical test,
and none of the 70 classifiable reference lists cites one of five named non-parametric methodology
anchors or reports an ablation of the objective. The 0 of 70 is an intersection with five specified
works, not a measurement of statistical practice generally; these are keyword matches, and whether
`b` is read as delivered gain is not coded.

This paper is a methodological audit, not a new optimiser or statistical method. Its finding is
conditional: the transplanted index makes fitness dominate, two reasonable objectives reverse it.
The weighted index of §3 is minimised by no control; a constrained formulation removes it. A
factorial (§6) gives scoring η²=0.966, feasibility 0.00002, interaction 0.0054 and algorithm 0.0013;
inside a cell the algorithm accounts for 37–42% (46–58% post hoc), the pooled value small because
cells cancel, while the constrained form tracks 69-fold better in-criterion (§6.5). Negative results
and deviations are reported (§10).

The audit also asks whether a reported coefficient is the gain the loop applies. The nonlinear
element `fal(e,a,δ)` is linear near
the origin and a power law away from it, so near the origin it acts as a gain `κ(a,δ) = δ^(a−1)`;
the loop sees `b·κ`, and over this study's box `κ1` spans a factor of 25 and `κ2` a factor of 100.
Searching the delivered gain `g = b·κ` in place of `b` is an identity derived from the `fal`
definition, not a proposed method, and the paper measures what it is worth. As an interpretation it
works only once `fal` is continuous: the two shape parameters' |t| fall below 2 on plant A, while the
gain pair's explained variance rises from 17.9% to 36.2% (§5.3, S5.1). As a search coordinate it shows no gain and predicts
no better out of sample: with the gain arm's box hard-projected (bound on 92.6% / 88.6% of
evaluations) the medians differ by under 1.3% (0.99× and 1.01×, p = 0.041 and 0.050 on pairs; seed
means p = 0.11 and 0.20) with the sign reversing, the 1.05-fold of an unconstrained gain box is its
wider attainable set, and widening the coefficient box is a box-size effect (§5.5).



The scope is two second-order oscillators, one controller family and two linked questions. Maglev, PMSM and
quadrotor plants lie outside it; what transfers is the design (external criterion, matched attainable
set, thresholds fixed in advance). The five algorithms differ under A1 (Friedman p<0.001), and a
ranking built on coefficients reported without `a` and `δ` can invert (§4.1).

---

## 2. Literature survey of metaheuristic ADRC tuning

### 2.1 Search protocol

Two formulations were tried on OpenAlex; a full-text `search=` returned 177 hits, 6 on ADRC. The
title-and-abstract filter
`filter=title_and_abstract.search:"active disturbance rejection control"` returned 263 hits, 150 on
ADRC; crossing with metaheuristic terms yielded **76**, and dropping two false positives (a VMD
power-allocation study, a reference-governor design) left **74** papers, the December 2026 snapshot;
counts use the second formulation.

### 2.2 Statistics of the surveyed papers

Extraction was at the abstract level, because several publishers, MDPI in particular, block
automated full-text access. The counts are therefore lower bounds (Table 1). Whether `b` is reported
with `(a, δ)` is not coded, so the survey cannot say how often the defect below occurs.

**Table 1.** What the 74 surveyed papers report, from abstract-level extraction. Counts are lower bounds and shares use 74 papers, except the citation row, scored on the 70 whose reference list is indexed. Five papers have no abstract in the snapshot and are coded from the title only; four of them fall in the single-optimiser row, which therefore overstates rather than bounds (29 of the 69 papers with an abstract, 42%). S2.5 carries the per-paper extraction, so each count is re-derivable; it does not code whether `(a, δ)` and `b` are reported together.

| Item | Count | Share |
|---|---|---|
| Abstract asserts "better than / outperforms" | 25 | 34% |
| Abstract mentions any statistical test | 6 | 8% |
| Both an assertion and a test | 1 | 1.4% |
| Cites one of five named non-parametric-test methodology anchors (Derrac, two García papers, Wilcoxon, Kruskal-Wallis; see S2.1) | 0 of 70 | 0% |
| Reports an ablation of the fitness function | 0 | 0% |
| Reports the parameter search range | 1 | 1.4% |
| Reports a sensitivity analysis | 2 | 3% |
| **Mentions only one optimiser** | **33** | **45%** |

The 33 papers that mention only one optimiser are counted on that mention alone: the abstract does
not state the baseline, and comparison with a manually tuned controller fits the corpus without
being recorded in Table 1 — a legitimate claim, but a different one. The missing statistic has been
available for more than a decade (Derrac et al.^2^, García et al.^3^); among the 70 indexed
reference lists none cites either protocol, and four are unclassified (S2).

The distribution of optimisers suggests that reported superiority is partly a sampling effect: PSO
appears in 36 papers, RIME in 31, GA in 27 and GWO in 14, with eleven others in single digits. Two
of them,^4^ and^5^, both GWO studies claiming a win over a manually tuned baseline, were read in
full; across 15 optimiser types with no correction for multiple comparisons, some will appear to win.

### 2.3 Variance decomposition instead of another comparison

A 75th comparison adds little: the corpus lacks an estimate of the denominator. A factorial
decomposition supplies it as a number, the share of the external criterion's variance explained by
factor X; that needs a score whose terms are commensurate (§3) and a controller whose coefficients
mean what they say (§4–§5), and §6 makes §5 measurable.

---

## 3. Weighted fitness function and its misalignment

A transplanted index can fail before the controller does. The several scores are distinct:

| term | meaning | where it appears |
|---|---|---|
| objective / fitness | quantity the optimiser minimises | `$J_{F0}$` (§3), A1 (§3.4), tuning objective `J` (§4.2) |
| index | a weighted objective, e.g. `J_F0` with 6:3:1 weights | §3.1–§3.3 |
| Fit (§6 factorial) | which objective, `J_F0^norm` (W) or IAE (I) | Table 8; A1 = I bundled with C |
| S (post hoc 2×2) | scoring expression, I vs W | §6.3, S5.7 |
| F (post hoc 2×2) | feasibility treatment, C (Deb) vs P (penalty) | §6.3, S5.7 |
| external criterion `J_ext` | `mean|e|/(r·T)`, used to score all runs alike | §6.1 |

Symbols reused with distinct meanings (defined at first use in each section):

| symbol | meanings |
|---|---|
| `r` | reference amplitude in `J_ext`; TD speed factor in `fhan`; correlation (`r = 0.84`, Table 5) |
| `b` | plant input gain (`b = 1/15`, §3.1); reported coefficient `b11, b12` |
| `a` | acceleration in `J_F0`; `fal` exponent `a1, a2` |
| `A1` / `a1` | the constraint set / the exponent, distinguished by case |
| `C` | the effort clip, 2000 N (§4.2, S4.9); the constrained feasibility level in the post hoc 2 × 2 (§6.4, S5.7), distinguished by context |
| `σ ≡ δ` | the `fal` breakpoint: `σ` in the model code (S4.3, S4.6), `δ` in this paper |
| `a1p`, `a2p` | plant coefficients of the second-order model (§3.1, §10.2), unlike the exponents `a1, a2` |

### 3.1 The weighted index

A weighted multi-objective index inherited from vibration-isolation practice^6^ has the form
(§2 found no surveyed ADRC paper using it on a tracking task, so this is a prospective test):

$$
J_{F0} = 0.6\,\overline{|a|} + 0.3\,\overline{|e|} + 0.1\,\overline{u}
$$

where `a` is the acceleration, `e` the tracking error and `u` the control effort, and the bar
denotes an RMS value over the run. The weights 6:3:1 encode a design intent: acceleration matters
most, tracking next, effort least. This suits a seat suspension, where the quantity minimised *is*
acceleration and the reference is zero.

When transplanted to a tracking task the same weights mean something else, because the three
quantities cease to be commensurate. On the plant of this study (`ÿ = −2ẏ − 3y + u/15 + d`, reference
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
in scale. The degeneracy itself is known; what is new here is the corpus gap and its measured
magnitude under real optimiser runs.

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
0.453); **58 of 60** optimised runs score below 0.263, so the trap stops being the optimum. Yet
this recovers the controller only in part: those runs reach a median external IAE of **0.00585**
with 46 of 60 feasible, whereas the constrained formulation of §3.4 reaches **0.00021** with 60 of
60 feasible — 28-fold against 69-fold for the literal form (§6.5). A trap that survives 100 random
draws and yields to 420 evaluations has merely been displaced.

The literal formula of §3.1 is the form printed in the source; the normalised variant is the Fit
level of §6's decomposition (D8; D-codes index Table 14), and the literal form enters as a cell-level
comparison outside factor Fit. No surveyed paper reports the realised share.

### 3.4 Constrained formulation A1

The remedy is not another weighting but a statement of what the controller must achieve, following a
recent formulation^7^: "minimise IAE and ITAE subject to stability and sensitivity constraints".
Its frequency-domain constraints are unusable here: the analytically linearised discrete spectral
radius stays within 0.07% of unity at every operating point examined (1.000512 stable, 1.000686
divergent), a separation of 0.02% too narrow to threshold at a condition number of 5.5 × 10⁵. Four
time-domain feasibility proxies are therefore substituted (Table 3):

**Table 3.** The four time-domain constraints of the A1 formulation, and the role of each. `M_s`
named in the third row is the peak of the sensitivity function, the frequency-domain quantity the
total-variation proxy replaces; it was not computed here (D1).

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

The nonlinear ADRC law uses the continuous `fal`

$$
fal(e, a, \delta) = \begin{cases}
|e|^a \operatorname{sgn}(e), & |e| > \delta \\
e/\delta^{\,1-a}, & |e| \le \delta
\end{cases}
$$

It is linear for small errors, a power law for large ones, and continuous at `|e| = δ`. The
reference audited at full text^6^ transcribes the small branch as `e/δ^(a−1)`, which agrees with
`e/δ^(1−a)` only at `a = 1`. Taken literally, that branch equals `δ^(2−a)` at the switch against
`δ^a` for the power branch, so their ratio is

$$
\frac{fal(\delta^-)}{fal(\delta^+)} = \frac{\delta^{\,2-a}}{\delta^{\,a}} = \delta^{\,2-2a}
$$

For `a = 0.3` and `δ = 0.011`, this ratio is `0.011^{1.4} ≈ 0.00181`, so the linear branch is
smaller by a factor of 552 and the function **jumps by 552×** across the switch. For `a = 0.75` the
ratio is 0.1049, a jump of 9.5×. For the standard form the ratio is exactly 1.000000, as it must be.

Since `δ < 1`, the exponent decides the direction: for `a1 ∈ [0.3, 1]`, `δ^(a1−1) ≥ 1`, so the
transcribed form divides by a number greater than one and **attenuates** small errors, inverting
the intent of `fal`, which is high gain near the origin; for `a2 ∈ [1, 2]`, `δ^(a2−1) ≤ 1`, and the
same transcription amplifies them instead. The prevalence of the form remains open: one
peer-reviewed tuning study uses it, and any study that does inherits the distortion measured in §4.2.

Figure 2 shows the jump at `δ = 0.011` at the switch. The discontinuity belongs
to the formula, since refining the step leaves it in place: reducing `Ts` by 16× recovered 4 of 12 unstable points sampled from the 29.

### 4.2 Effect of the fal definition on the landscape

Each draw is scored by the tuning objective
$$ J = \frac{\overline{|e|}}{r\,T} + \lambda\,\frac{\mathrm{RMS}(u)}{C}, \qquad \lambda = 0.05,\ C = 2000\ \mathrm{N}, $$
the IAE term of §6's criterion ($\overline{|e|}$ the mean absolute error, $T = 10$ s) plus a
normalised effort, not $J_{F0}$; §4.2–§5.4 and §5.6 use it, §5.5 optimises A1. Holding the same 200
Latin-hypercube points, seed, step size and integrator, switching only the `fal` definition gives
Table 4:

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
drawn alongside it. A reported coefficient is comparable only at a fixed `(a,δ)`; where each
study sets its own, a fixed step in `b11` is a gain step varying 25-fold.

Every comparison below uses one controller, the nonlinear ADRC of reference^6^. Its tracking
differentiator obeys `v̇1 = v2`, `v̇2 = fhan(v1 − r, v2, r, h0)`; its extended state observer `ż1 = z2 − β1 e`,
`ż2 = z3 − β2 fal(e,a1,δ) + b0 u`, `ż3 = −β3 fal(e,a2,δ)`, with `e = z1 − y`, `β1 = 3w0`, `β2 = 3w0²`
and `β3 = w0³`; its feedback law is `u0 = b11 fal(e1,a1,δ) + b12 fal(e2,a2,δ) + b13 e3`, `u = (u0 − z3)/b0`,
`e1 = v1 − z1`, `e2 = v2 − z2`, with `e3` the filtered derivative of `e2` at time constant `max(h0, 1/w0)`. It
runs at `Ts = 1.25×10⁻⁴` s over 10 s, reference 10 mm at 1 s, disturbance 5 mm at 5 s, saturation ±2000. As `b0`
is the nominal plant gain `bp`, `g11` reaches the plant as `g11/bp`: `g11` is the loop gain. Nine parameters are
searched over `r ∈ [10, 200]`, `h0 ∈ [0.001, 0.05]`, `w0 ∈ [20, 200]`, `b11 ∈ [10, 500]`, `b12 ∈ [5, 100]`,
`b13 ∈ [0, 50]`, `a1 ∈ [0.3, 1]`, `a2 ∈ [1, 2]` and `δ ∈ [0.01, 0.2]`, mapped linearly onto [0, 1] (S4.11);
the plant is in §3.1. Here `r` is the tracking-differentiator speed factor, `h0` its filter factor, `w0` the
observer bandwidth, and `b13` the gain on the filtered error. At each step the loop samples, advances the
plant with the previous control (one-sample delay), updates the observer and computes the next control;
`fhan` is the discrete time-optimal function, and S6 lists the recursion.

### 5.2 Gain-decoupled substitution

The coordinate replaces `(b11, b12)` by `(g11, g12)` and recovers the coefficients as `b11 = g11/κ1`
and `b12 = g12/κ2`; the seven remaining dimensions keep their bounds, and every algorithm receives
the same unit hypercube.

The bounds of the gain box need more care: bounding `b` over a whole `κ` range implies a *range* of
attainable gains, and reusing the coefficient's upper limit shrinks the space by the factor `κ`
absorbs (D11). The box below is the rectangular hull of the image of the widened coefficient box:
with `b11 ∈ [10, 12560]`, `b12 ∈ [0.05, 100]`, `κ1 ∈ [1, 25.12]` and `κ2 ∈ [0.01, 1]`, gains span
up to `g11 = 315 493` and `g12 = 100`. Since `κ1` and `κ2` share `a1`, `a2` and `δ`, the exact
attainable set is a curved subset of this rectangle (§5.5, S4.10).

The substitution leaves the controller family and the global optimum unchanged wherever both boxes contain it; only the search geometry changes.

### 5.3 Effect of the substitution

Figure 4 regresses the same 200 Latin-hypercube points on the same objective twice, first on
`ln b11`, `ln b12`, `a1`, `a2`, `ln δ`, then with the coefficients replaced by the
two gains.

In Table S1 the nonlinearity parameters lose most of their importance: on A both fall below 0.4,
on B they stay above it. The gain pair's explained variance rises from 17.9% to 36.2% on A, from
19.3% to 63.6% on B.
Adding the two `a·ln δ` interaction terms implied by the identity leaves this unchanged: on A the
coefficient-coordinate `|t|` becomes 4.33 and 5.35 against 0.36 and 0.34 as gains (S5). Out of
sample they predict equally: over 20 repeats of five-fold cross-validation, pooled out-of-fold R² of
`ln J` is 0.300 against 0.315 on A, 0.665 against 0.682 on B (S5.1), so the fall in `|t|`
re-describes one fit and the gain pair adds no predictive power. Two ablations locate where the
nonlinearity acts on `J` (Table 5):

**Table 5.** Where the `fal` nonlinearity acts on `J`: two channel ablations.

| ablation | condition | effect on `J` |
|---|---|---|
| control law linearised (`b→g`, `a→1`) | error inside the band | `< 10⁻¹⁵` at every point |
| the same, error outside the band | as above | up to 0.10, `r = 0.84` with out-of-band error energy |
| observer linearised (`a→1`, `β2`, `β3` × `δ^(a−1)`) | all of it | `< 10⁻¹⁵` at every point |

`fal` enters twice: `a` scales a gain the coefficient carries and sets gains no searched variable
carries. The control law absorbs its two gains pointwise exactly inside the band; the observer's
three, `3w0`, `3w0²κ1`, `w0³κ2`, map bijectively from `(w0, a1, a2)` at fixed `δ` (which sets `κ`). Given `(g11, g12)`
the `a` block still explains 0.07% of `ln J` on A and 5.50% on B; adding those three brings A to
1.26% and B to 1.63% (S4.5). Folding `a1, a2` into one bandwidth needs `3(a1−1) = 2(a2−1)`, a
coordinate identity. Under the literal branch the substitution cuts `a2`'s `|t|` from 11.1 to 6.6,
a 41% fall, and leaves `a1`'s, from 7.0 to 7.3, because there `a` also sets the jump `δ^(2−2a)`
(§4.1).

Under the literal branch `b11` and `b12` explain 1.9% of the variance of `ln J` as coefficients and
28.7% as gains: the pair is unchanged, its description changes.

### 5.4 Order of the two repairs

The two defects interact in one direction: the coordinate decouples the gain completely only once
`fal` is continuous, and applied to the literal branch first it leaves `a1` as significant as
before, attributing to the shape parameter what the discontinuity causes.

### 5.5 Effect of the coordinate on the tuning result

Five arms share one design — five algorithms, 12 seeds, 420 evaluations — with the encoding or the
admissible box changing between arms (Table 6).

**Table 6.** Encodings of one tuning problem on plant A. `wide` = widened coefficient box as bounds, `gdr2` = unconstrained gain coordinate; `Deb` enters the box as two feasibility constraints and a penalty, `projected` clips the decoded gains to it without penalty (§5.5); η²(Alg) defined §6.1. `vs original, paired` is the median of 60 within-pair ratios; marginal-median ratios are 1.49×, 1.57×, 1.37×, 1.46× for the four rows below the first, IQR of log₁₀ IAE.

| arm | searched variable | median log₁₀ IAE | vs original, paired | IQR width | span of algorithm medians | η²(Alg) |
|---|---|---|---|---|---|---|
| original A1 | `b11 ∈ [10, 500], b12 ∈ [5, 100]` | −3.679 | — | 0.155 | 1.52× | 0.373 |
| widened coefficient box | `b11 ∈ [10, 12 560], b12 ∈ [0.05, 100]` | −3.851 | **1.42×** | 0.023 | 1.05× | 0.151 |
| widened box read as gains, unconstrained | `g11 ∈ [10, 315 493], g12 ∈ [5×10⁻⁴, 100]` | **−3.874** | **1.52×** | 0.010 | 1.02× | 0.074 |
| matched gain coordinate, box as constraints | `g11, g12`, with `b11, b12` in the widened box | −3.816 | 1.27× | 0.074 | 1.21× | 0.259 |
| matched gain coordinate, box as projection | `g11, g12`, `b11, b12` projected onto the widened box | −3.843 | **1.42×** | 0.028 | 1.07× | 0.346 |

Table 6 shows that widening the coefficient box alone lowers the median tracking error 1.42-fold;
reading it as gains without restraint adds 1.05-fold, an arm reaching gains the box cannot deliver.
The fourth arm enforces `b11 = g11/κ1 ∈ [10, 12 560]` and `b12 = g12/κ2 ∈ [0.05, 100]` as
feasibility constraints, so its attainable set is the widened box; on it the box gives 0.93× on A
and 0.91× on B (p = 6.6×10⁻¹⁰ and 9.8×10⁻⁸; 54 and 47 wins of 60). The box enters that arm as two
Deb constraints and a penalty, the widened arm as bounds: constraint handling differs too. A fifth
arm keeps the gain rectangle and decoding but projects the coefficients onto the box without
penalty (S4.10); the projection binds on 92.6% (A) and 88.6% (B) of evaluations. Under that hard
projection the box gives 0.991 on A and 1.013 on B (p = 0.041 and 0.050 on 60 non-independent pairs;
seed means 8/12, p = 0.11 and 5/12, p = 0.20), the sign reversing, and the Deb arm is 1.067× and
1.094× worse than it in the same coordinate (p = 6.9×10⁻⁹ and 9.8×10⁻⁹). No advantage of either
coordinate is detected; the 1.08× of the Deb arm is attributed to the constraint treatment, and the
1.05× and pinned-breakpoint contrasts measure attainable sets, not coordinates (97% and 88% of
gain-coordinate solutions lie outside the box; S4.6). Both matched arms are post hoc.

Reading the widened box as gains also shifts the shape parameters: median `δ` from 0.017 to 0.117
and `a1` from 0.33 to 0.61, the latter only where the control gain is decoupled, so `a1` is a
consequence rather than a mediator (S4.6–S4.10).

### 5.6 Verification on a second plant

A second plant, with bandwidth up 1.6-fold and damping changed from under- to critical, repeats the
boxes with its chattering threshold recalibrated (D12, Table 7).

**Table 7.** Both plants, three encoding layers and two matched arms each. `wide` = widened box bounds, `gdr2` = unconstrained gain coordinate (S4.10); `Deb` = box as feasibility constraints plus penalty, `projected` = no-penalty clipping of decoded gains (§5.5); η²(Alg) defined §6.1. IAE is `mean|e|/(r·T)`; p is the two-sided Wilcoxon signed-rank test on paired log-ratios.

| | Plant A | Plant B |
|---|---|---|
| `ωn` / `ζ` | 1.73 / 0.58 | 2.83 / 1.00 |
| input gain `b` | 0.0667 | 0.200 |
| median `RMS(u)` | 5.20 | 1.75 |
| median IAE, 200 LHS draws | 1.10×10⁻³ | 1.23×10⁻³ |
| steady-state control `u_ss` | 0.375 | 0.375 |
| median log₁₀ IAE, three layers / Deb / projected | −3.679 / −3.851 / −3.874 / **−3.816** / −3.843 | −3.674 / −3.830 / −3.858 / **−3.797** / −3.833 |
| widened vs original coefficient box | 1.42× (p=1.6×10⁻¹¹) | 1.42× (p=1.6×10⁻¹¹) |
| unconstrained gain vs widened coefficient box | 1.05× (p=1.9×10⁻⁸) | 1.045× (p=1.6×10⁻⁹) |
| paired ratio, coefficient over matched gain (Deb) | **0.93×** (p=6.6×10⁻¹⁰) | **0.91×** (p=9.8×10⁻⁸) |
| paired ratio, coefficient over matched gain (projected) | 0.991× (p=0.041) | 1.013× (p=0.050) |
| `δ` median, coefficient and gain | 0.017 / 0.117 | 0.014 / 0.096 |
| span of algorithm medians, three layers / Deb / projected | 1.52× / 1.05× / 1.02× / 1.21× / 1.07× | 1.49× / 1.12× / 1.03× / 1.34× / 1.07× |
| η²(Alg), three layers / Deb / projected | 0.373 / 0.151 / 0.074 / 0.259 / 0.346 | 0.396 / **0.469** / 0.181 / 0.462 / 0.135 |
| runs near the top of a box: `wide` at `b11` / `gdr2` at `g11` | 18 / 20 of 60 | 16 / 21 of 60 |

The plants also differ beyond their dynamics, though the A1 cell, which carries no effort term, is
exempt (D13). The tuning objective of §4.2 punishes `RMS(u)` (median 5.20 on A, 1.75 on B), 2.97×
against `b_B/b_A` = 3.00, while accuracy matches (IAE ratio 0.89) and steady-state control is equal:
one `λ` prices effort at `λ/b`. Setting `λ_B = 3λ_A` raises the rank correlation of the landscapes
from 0.8612 to 0.9677, peaking at 3.00·λ_A; without the effort term ρ = 0.7403 (D13, S4.9).


Table 7 shows both plants ordering the three encoding layers alike. The matched sets give 1.08× and
1.10× for the box under Deb constraints but 0.99× and 1.01× under projection (seed means p = 0.11
and 0.20), so the first is a constraint effect and no coordinate advantage is detected. η²(Alg)
fails to replicate, rising at B's widened layer; the claim rests instead on the span, monotone on
both plants.

### 5.7 Model implementation and Simulink verification

Every comparison above rests on one implementation, so both plants and the controller were coded
twice: as the recursion of §5.1 and as a Simulink model (the controller a MATLAB Function block at
the same period, each plant its zero-order-hold discretisation, Figure 6). On 32 points spanning
both plants and both `fal` conventions the outputs agree to 2×10⁻¹⁰ (2.8×10⁻¹⁵ on plant 1) and
the IAE to 10⁻⁵ relative, with `max |Δu| = 2.1×10⁻⁵`; the model and build script are S6.

---

## 6. Variance decomposition

The score (§3) and the controller coordinate (§4–§5) can now be priced against the algorithm itself,
on one external criterion.

### 6.1 Factorial design

The design crosses the algorithm (Alg) with the fitness definition (Fit); `fal` (Fal) has a single
level (D2).

**Table 8.** Design of the 5 × 2 factorial.

| factor | levels | notes |
|---|---|---|
| Alg (algorithm) | OCO^9^, PSO^10^, DE^11^, GWO^12^, HHO^13^ | 5 |
| Fit (fitness, §3) | $J_{F0}^{norm}$ (**component-normalised**, §3.3, D7) / A1 (constrained, §3.4) | 2 |
| Fal (`fal`, §4) | continuous only | **1, see D2** |
| seeds | 12 | balanced |
| budget | 420 objective evaluations (pop 20 × 20 iterations, plus the 20-member initial population) | 420 for four algorithms, 708–816 for HHO (D3) |

Every run of Table 8 is scored by an **external criterion**, `J_ext = mean|e|/(r·T)` over the 10 s run —
the IAE term of A1 — with the four feasibility flags beside it and no penalty gate: every final
solution is re-evaluated under A1, which shares that objective, and §6.3 measures the cost.

The 120 runs took 58 820 simulations and 196.7 min on 11 workers.

A cell-level run repeats the $J_{F0}$ cell with the **literal** formula of §3.1, same algorithms and
seeds (+60 runs, 29 410 simulations), outside factor Fit (D8), checking whether the effect of §3.2
survives the printed formula; it does, more sharply (§6.5).

η² is the sum of squares attributable to a factor over the total of the balanced design, with each
run's deviation from its own cell mean as the residual (110 df); it is repeated on the ranks, which
are insensitive to sentinel penalties. The four hypotheses, fixed before the runs (Table S4), were
H-A, η²(Alg)>0.10; H-B, η²(Fit)>η²(Alg); H-C, η²(Fal)>0.10; H-D, Ση²<0.60.

### 6.2 Pre-registered criteria and the main decomposition

The thresholds were fixed in the analysis script before the runs and are reported unchanged (Table
S4); with no externally dated registry, this order rests on the script history.

Against them, the decomposition on log₁₀ of the external IAE is plotted in Figure 5(a) and listed in
Table 9:

**Table 9.** Variance decomposition of the external criterion. η² is the share of total SS (defined §6.1); partial η² is the share after removing other terms.

| term | SS | df | MS | F | p | η² | partial η² |
|---|---|---|---|---|---|---|---|
| **Alg** (algorithm) | 0.0854 | 4 | 0.0213 | 2.71 | 0.034 | **0.0013** | 0.090 |
| **Fit** (fitness) | 62.32 | 1 | 62.32 | 7916 | < 10⁻¹⁰⁰ | **0.9772** | 0.986 |
| **Alg × Fit** | 0.5016 | 4 | 0.1254 | 15.93 | 2.6 × 10⁻¹⁰ | 0.0079 | 0.367 |
| residual | 0.8659 | 110 | 0.00787 | — | — | 0.0136 | — |
| total | 63.77 | 119 | — | — | — | 1.0000 | — |

After rank transformation, η²(Alg)=0.0084, η²(Fit)=0.7501, η²(Alg×Fit)=0.0926, residual 0.1489;
the ordering is unchanged.

### 6.3 Independence of the external criterion

The external criterion carries a circularity: the A1 fitness is the IAE under the four constraints,
and so is the criterion, so in that cell the quantity that scores each run is the one it was tuned
to minimise — item 2 of the checklist, broken here (D10).

To measure the cost, the 120 final solutions were re-scored on a criterion neither fitness optimises
(Table S5). The held-out scenario changes the excitation and, in two of three variants, the plant: a
two-step reference (0.01 at 1 s, 0.014 at 6 s), the disturbance moved to 4 s and reversed, and a 20%
gain error. All 120 reproduce their archived objectives exactly.

Fit keeps 97% and Alg below 0.3% in all three variants; the ordering survives, and circularity
adds 1.4–2.0×. On three non-IAE criteria over the same 240 solutions, scoring is 0.90–0.97,
feasibility ≤0.0002 and algorithm 0.003–0.006 (S5.8).

### 6.4 Interpretation of hypothesis H-A

Pooled η²(Alg)=0.0013 reflects cell contrast. At fixed fitness the algorithm explains 37–42%
within a cell (Table S6), 46–58% in the 2 × 2 (S5.6). The cells disagree in direction and their
marginal means nearly cancel; conditional effects are the estimand.

Alg and Fit are commensurable here: 0.00134 against 0.977, a 730-fold pooled gap (360–520 held-out;
S5.5). Fit bundles scoring and feasibility; the 2 × 2 (Table S7) gives 0.966, 0.00002, 0.0054 and
0.0013 for scoring, feasibility, interaction and algorithm. Feasibility is paid in the deliverable:
the unconstrained cell's median is 1.44× lower but infeasible 60/60; constrained dominance raises
feasibility 77%→100% and lowers it 1.13×. The pooled ratio belongs to scoring; on ranks it is 0.750
against 0.0075 (S5.7).

A pre-registered follow-up re-optimises under a second objective (S5.10). With the transplanted
index in the design Fit still explains 0.978; using only the two reasonable objectives reverses the
attribution, Fit 0.021 against Alg 0.416. The earlier 45-fold was a decomposition error, corrected
as D17. Within-cell effects stay 37–52% and held-out ratios 0.77–1.05, so H2 and H3 pass. H applied
its feasibility proxies on the held-out scenario, and only 4 of 60 H finals meet nominal feasibility.

### 6.5 Ranking reversal

Factor Fit's 0.977 reaches the individual algorithms as a ranking reversal: five algorithms, 12 seeds
and 420 evaluations are fixed, only the objective changes, and every solution is scored on the same
external criterion (Table 10):

**Table 10.** External criterion by objective handed to the same optimiser.

| objective handed to the optimiser | median external IAE | feasible | best IAE |
|---|---|---|---|
| weighted index, **literal formula** | 0.01440 | **11/60** (18%) | 0.00184 |
| weighted index, normalised | 0.00585 | 46/60 (77%) | 0.00184 |
| **constrained formulation (A1)** | **0.00021** | **60/60** (100%) | 0.00016 |

The best solution in the first two rows is PSO seed 11 twice (IAE 0.0018398 / 0.0018400). The **69×**
is in-criterion: all arms are scored on `J_ext`, which A1 optimises directly, so it measures the
fitness choice, not a held-out result. The conditional path runs 24.8× from scoring at equal
feasibility, then 1.13× from feasibility handling and 2.46× from the weights; feasibility reverses
between scoring cells (S×F η²=0.0054), so these are not additive shares. The normalised variant
narrows the gap to 28×, the ratio on the normalised index rather than the literal one.

The within-seed mean rank of the external criterion (1 = best tracking) is in the blocked layout for
Friedman^14^ (Table 11); the last column repeats A1 on the held-out criterion of §6.3:

**Table 11.** Within-seed mean ranks of the external criterion, three objectives.

| algorithm | weighted index (literal) | weighted index (normalised) | constrained (A1) | A1, held-out criterion |
|---|---|---|---|---|
| OCO | 3.67 | 3.33 | **1.67** | **1.75** |
| PSO | 3.50 | 3.42 | 2.83 | 2.75 |
| DE | 3.21 | 3.92 | 2.83 | 3.08 |
| GWO | **1.17** | **1.17** | 4.67 | 4.67 |
| HHO | 3.46 | 3.17 | 3.00 | 2.75 |
| Friedman *p* | 0.00035 | 0.00023 | 0.00019 | 0.0003 |

In Table 11, GWO delivers the **best** under either weighted form and the **worst** under
A1, OCO last under the literal form and first in A1. A pairwise layer in S1 (Wilcoxon signed-rank
paired by seed, Holm within each column) separates GWO from its four opponents under both weighted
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
index value of the five, and tracks best: since effort dominates $J_{F0}$ (§3.1, 71%), minimising it
and tracking well are opposite instructions here. The literal cell sharpens the structure (GWO at
0.0906 against 0.047–0.049; IAE 0.00405 against 0.0125–0.0166), though with five algorithms this is
untested (ρ = −0.60, p=0.28) and driven largely by GWO, so it is reported as the mechanism only.

Feasibility separates the cells cleanly: GWO is **1/12** feasible under the literal index, **0/12**
normalised and **12/12** under A1. Normalised, its solutions are mildly infeasible (violations
0.018–0.638) yet track 16–28× better than inaction (IAE 0.0030–0.0051 against 0.0828); the literal
cell is harsher, 49 of 60 infeasible, median violation 2.93.

### 6.6 Budget sensitivity and factor Fal

The pre-registered budget test pooled the internal objective across cells orders of magnitude apart,
so its η²(Fit)=1.000 measures units; a post hoc within-cell truncation replaces it, the
algorithm effect 0.39 (A1) and 0.26 ($J_{F0}$) at 400 evaluations, peaking at 100 (0.52, A1) and
200 (0.49, $J_{F0}$): the failure of H-A has a source other than budget. Fal having one level, η²(Fal)=0; the paired design of
§4.2 estimates it at 0.105 on log₁₀ J from 171 valid pairs (29 dropped, variance ratio 49.0×), on a
different variance base (S3).

---

## 7. Time-domain comparison of the three controllers

The three controllers of Table 13 are compared in the time domain:

**Table 13.** The three controllers of §3.2 in the form this journal prints a controller: plant A,
10 mm reference step at 1 s, 0.005 disturbance at 5 s.

| controller | $J_{F0}$ | IAE | steady-state error | overshoot | settling (2%) | max \|u\| |
|---|---|---|---|---|---|---|
| $u \equiv 0$ (first under $J_{F0}$) | **0.00310** | 0.0828 | 83.3% | — | — | 0 |
| best under $J_{F0}$ (PSO, seed 6) | 0.0453 | 0.0169 | 12.0% | 4.0% | not in 10 s | 1.56 |
| constrained A1, median (GWO, seed 6) | 5.19 | **0.00021** | <0.01% | 3.9% | **1.17 s** | 1080 |

The index orders the three controllers inversely to their tracking (Table 13, Figure 7). The
$J_{F0}$ winner applies no control, 83.3% short of the reference; the best of 60 runs under $J_{F0}$
is still 12% short at 10 s. The median constrained solution settles in 1.17 s with 3.9% overshoot
but ranks last by $J_{F0}$, 5.19 against 0.00310.

---

## 8. Discussion

The time-domain table makes the decomposition concrete: a ranking carries meaning only relative to
an index, and a weighted sum with unexamined weights may rank how well each algorithm finds the
inaction attractor — four land at 3.17–3.92 on tracking, GWO with median 0.205 first.

η²(Alg)=0.0013 in this factorial; 99.9% lies outside it, 97.7% in fitness. Within a cell it is
0.37–0.58 and OCO leads under A1, so algorithm research retains value; a comparison on an
unexamined index measures something else.

The constrained formulation is a different kind of object: feasibility is a predicate in place of a
penalty, so a degenerate solution stays outside the feasible set whatever its index value. On the
criterion A1 itself optimises it buys a 69-fold lower median tracking error (in-criterion, §6.5)
and a feasible rate rising from 18% to 100%, at the cost of domain-specific thresholds.

---

## 9. Checklist of five items

The five items below follow from what the 74 papers omit and are applied here (§10 lists the
departures). They are evidenced here by one factorial on plant A, later separated into scoring and
feasibility levels and extended by one re-optimised objective; plant B repeats only the coordinate
and encoding checks, not the full list. The checklist as a whole
transfers established benchmarking practice to ADRC tuning; no new statistical method is claimed. Items 1, 2, 4, 5 adapt benchmark-testing advice^2,^3^, item 4
to S1. Item 3 applies the standard factorial / analysis-of-variance idea (Montgomery^16^) to the
fitness function; the application, not the method, is what this paper adds.

1. **Report the fitness function in executable form**, with normalisation and units of each term,
   and its realised share at one operating point.
2. **Score every run by a criterion independent of the objective being optimised.** If the
   objective is the criterion, the comparison is circular.
3. **Cross at least one non-algorithmic factor in a factorial design**, whether fitness, implementation,
   step size or termination rule, and report its η² alongside the algorithm's.
4. **Test the ranking, not just the means**, with a paired non-parametric test (Wilcoxon^15^,
   Friedman^14^), a multiple-comparison correction and a rank-based effect size.
5. **Report the budget actually consumed**, per algorithm; where an algorithm's internal structure
   evaluates the objective a different number of times, this should be stated.

---

## 10. Limitations and deviations

Table 14 lists every departure from the pre-registration and the checklist, with its effect on
the conclusions; item 1 is applied in §3.1.

### 10.1 Deviations from pre-registration and from the checklist

**Table 14.** Deviations from pre-registration and from the checklist.

| id | deviation | effect on conclusions |
|---|---|---|
| **D1** | Frequency-domain constraints (stability margin, M_s) replaced by time-domain total variation | Changes the substance, motivated by the 0.02% spectral-radius separation (§3.4) |
| **D2** | Factor Fal has one level, not two | H-C not testable, η²(Fal)≡0 structural. Compensated by the paired design of §4.2, on a different variance base |
| **D3** | HHO consumed 708–816 evaluations against a nominal 420 | HHO ranks mid-field in all three cells (3.46 / 3.17 / 3.00), so the excess did not convert into an advantage. A leave-HHO-out re-run (n=192) of the §6.4 2×2 (S5.7) keeps η²(S)=0.961 against 0.966 and η²(Alg)=0.0011 against 0.0013 (S5.9); the budget was not equal, a failure of item 5 |
| **D4** | Rank transformation gives η²(Alg×Fit)=0.0926 against 0.0079 untransformed | An interaction masked by sentinel values. Orderings unchanged |
| **D5** | H-D is entangled with H-B, since at η²(Fit)=0.98 the test "Ση²<0.60" cannot pass | A defect in the pre-registration itself |
| **D6** | The pre-registered budget test pooled two scales | Withdrawn (§6.6), replaced by a within-cell version that is post hoc |
| **D7** | An earlier main run used a component-normalised $J_{F0}$, which realises 0.6:30:0.22 | The decomposition therefore uses the normalised variant. The literal-form re-run (§3.1, §6.1) is its cell-level check, and it strengthens the headline claims, since the literal index is the harsher case |
| **D8** | The literal re-run covers only the $J_{F0}$ cell, so the decomposition rests on the normalised variant | η²(Fit)=0.977 quantifies normalised-weighted against constrained; S5.7 separates it into scoring (0.966), feasibility treatment (0.00002) and their interaction (0.0054). Folding the literal variant in would raise it, not lower it, and would mix two runs |
| **D9** | Pairwise tests sit in S1, against item 4 of the checklist | Delegated so that they cannot inflate the main text, and the ranking statements here stay ordinal |
| **D10** | The external criterion is the objective of the A1 cell, against item 2 of the checklist | On a held-out criterion the structure is unchanged, η²(Fit)=0.970–0.972 and η²(Alg)=0.0019–0.0027, and on three non-IAE criteria η²=0.90–0.97 and ≤0.0063 (S5.8). The defect inflates the Fit/Alg ratio by 1.4 to 2.0 and leaves the conclusions unchanged |
| **D11** | The first end-to-end gain-decoupled-reparameterisation run (60 runs) bounded `g11` by 12560, the coefficient's own limit, while the comparison layer could reach `g11 = 3.15 × 10⁵`. The gain box was therefore up to 25× smaller than the box it was compared against, and both layers saturated their respective bounds | The −0.084 dex gap of that run measures space, not geometry, and it is withdrawn. §5.5 uses a gain box aligned to the comparison layer's attainable set, `g11 ∈ [10, 315 493]` and `g12 ∈ [5 × 10⁻⁴, 100]`. Both runs are archived, so the error is reproducible |
| **D12** | The chattering threshold of the A1 constraint was carried from plant A to plant B unchanged | It cannot be carried: at 0.125 the constraint never binds on B, whose control signal is three times smaller, and the base layer would have been feasible without exception. It was recalibrated to B's own 90th percentile, 0.0396, by the rule used for A |
| **D13** | The effort weight `λ = 0.05` of the tuning objective J (§4.2) was carried to B unchanged, although the same 3-fold difference in control scale governs it | The identical error as D12, one term over, found only after the factorial: at `λ_B = λ_A` the two plants price effort at `λ/b`, which differs by 3. Aligning it raises the inter-plant rank correlation from 0.8612 to 0.9677 (§5.6). The within-plant comparisons of §5.2–§5.6, where `λ` is common to both arms of a pair, are unaffected, as is the A1 cell, which carries no effort term |
| **D14** | The matched-set arm (S4.10) and the 2 × 2 separation of factor Fit (S5.7) are post hoc, run after the factorial | Neither enters the pre-registered verdicts. Both narrow the reading of them: the 1.05× of §5.5 is the attainable set of an unconstrained gain box, and the 0.977 of Table 9 is the scoring expression rather than the feasibility treatment |
| **D15** | The matched-set arm (`gdr_box`, S4.10) enforced the coefficient box as two extra Deb constraints and a penalty, while `wide` enforced the same set as variable bounds | The arms differed in constraint handling as well as coordinate, and the 1.08×/1.10× attributed to the coefficient box is withdrawn. Under a hard projection of the same box the two coordinates differ by under 1.3% on either plant (0.99×, 1.01×), the sign reversing (S4.10) |
| **D16** | One pre-registered H/PSO seed (seed 2) diverges on the common criterion, leaving 179 of 180 runs in the re-optimised factorial | Type I ANOVA on the available runs, with no replacement or censoring. H1, H2 and H3 pass (S5.10) |
| **D17** | The first analysis of S5.10 used Type III drop-one-term sums of squares in a treatment-coded model with interaction, so the four effects summed to 0.257 rather than 1 | Recomputed with the Type I order Alg, Fit, interaction used in Table 9; the reported 45-fold ratio and H1 failure are withdrawn. The corrected shares are 0.978 for Fit and 0.00074 for Alg, and H1 passes (S5.10) |

Twelve of these (D6–D17) are listed at the same prominence; D6–D15 were found after the main
results, D16 is a pre-registered run loss and D17 is a corrected analysis error. Reporting the
analyses that worked is the practice this paper
criticises; the post hoc arms
(S4.10, S5.7, §5.5) carry no multiplicity adjustment and are read as descriptive.

### 10.2 Scope

- Two plants, `ÿ = −a1pẏ − a2p y + b u + d`, with `(a1p, a2p, b) = (2, 3, 1/15)` for A and
  `(5.6569, 8, 0.2)` for B; the index arithmetic of §3.1 is plant-specific, so the numbers are not
  extrapolated.
- The `fal` result of §4.1 is a property of the formula, hence general; the *magnitude* of its
  landscape effect is plant- and step-size-specific.

---

## 11. Conclusion

The coefficients metaheuristic ADRC tuning reports differ from the gains the controller receives:
near the origin `fal` applies `δ^(a−1)`, so `b` acts only through `b·δ^(a−1)`; over this study's box
a fixed `b` spans 25× in `κ1` and 100× in `κ2` of delivered gain. Coefficient tables from different
`(a, δ)` are therefore not comparable. S2.5 holds the per-paper extraction but does not code
whether papers report `(a, δ)` with `b`, so prevalence is left open.

The substitution is pointwise exact inside `|e| ≤ δ` in the control law; the observer's three gains
map bijectively from `(w0, a1, a2)` at fixed `δ`, with a small residual (§5.3). On 200 points the
two shape parameters lose significance on A, while the gain pair rises from 17.9% to 36.2% on A and
63.6% on B (§5.6). It is worth an
interpretation and no detected search gain: under the projected box the medians differ by under 1.3%
(0.99× and 1.01×; seed means p = 0.11 and 0.20), the 1.05-fold having compared arms that did not
share attainable gains (§5.5, S4.6). What remains for practice is the box itself, a box-size effect:
widening it lowers the median tracking error 1.42-fold. Under the literal branch the jump `δ^(2−2a)`
lies outside any gain reparameterisation, which fixes the order of the two repairs.

With both repairs the comparison has a definite meaning: scoring η²=0.966, feasibility 0.00002,
interaction 0.0054 and algorithm 0.0013. The pooled algorithm figure hides a cancellation; inside a
cell it is 37–42% (46–58% post hoc) and the cells put GWO at opposite ends. The formulation improving
in-criterion tracking 28–69-fold, with feasibility rising from 18% to 100%, ranks it last. Held-out
2×2 variants give η²(S)=0.961, 0.686 and 0.841; a separate 120-run Fit contrast gives 0.970–0.972.
A second re-optimised objective leaves the pooled share at 0.978, but the two reasonable objectives
alone reverse it, Fit 0.021 against Alg 0.416, while conditional effects remain 37–52% (S5.10, D17).
H set its feasibility proxies on the held-out scenario, so the reversal is also a scenario contrast.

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
S5 (ten tables, the six moved from the main text plus the 2 × 2 follow-up, the three non-IAE
criteria, the leave-HHO-out sensitivity and the re-optimised factorial, behind §5.3–§6.4), S6
(the Simulink model, its build script, the alignment harness and the two Python modules it calls,
behind §5.7 and Figure 6), and S7 (the scripts and machine-readable results reproducing the dwell
strides and the projection-bound rates, behind §4.3 and §5.5) accompany this article.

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
16. Montgomery DC. Design and Analysis of Experiments. 8th ed. Hoboken (NJ): John Wiley & Sons; 2013.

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
takes $a_1$ from 4.11 to 0.25 and $a_2$ from 5.15 to 0.37, both below the dashed line at
$|t| = 2$, the usual 95% reference for these degrees of freedom. $|t|$ is the regression statistic
of the term given the others in the model; larger values mean the term is less explainable by noise.
Under the literal branch $a_1$ is
unchanged, at 7.0 against 7.3, because there the
shape parameter also scales the jump of §4.1. (b) Variance of $\ln J$ explained by the coefficient
pair alone, $b_{11}$ and $b_{12}$ (red) against $g_{11}$ and $g_{12}$ (blue). The pair explains
1.9% of the variance as coefficients and 28.7% as gains under the literal branch, and 17.9%
against 36.2% under the continuous one.

**Figure 5.** Variance decomposition and its consequences: the scoring expression, not the
optimiser, sets the outcome. (a) Effect sizes: Alg (algorithm) 0.0013, Fit (fitness) 0.9772, Fal (`fal`
implementation) 0.1048, with Fal estimated from a paired parameter-space design on a different
variance base, hence hatched and not ranked. The 2 × 2 follow-up separates Fit into the scoring
expression (0.966), the feasibility treatment (0.00002) and their interaction (0.0054) (Table
S7). (b) Within-cell algorithm effect as a function of
budget, plotted as the raw internal objective's in-cell η². It is zero at the initial population,
peaks at 100 evaluations on A1 (0.52) and 200 on $J_{F0}$ (0.49), and declines to 0.39 / 0.26 at 400
evaluations; it exceeds the 0.10 threshold at every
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
