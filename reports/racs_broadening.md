# Testing the shape of the extra radio scatter at ACT positions

14 December 2026 · Z90 · [Protocol](../research/racs_broadening_plan.md) b06a338 · [Field-matched distances](racs_dispersion.md) · [Test of shared variance](racs_field_moment.md)

**Two ACT regions show a departure from the simplest additional-scatter model.** After allowing the distribution of other radio sources to have its observed heavy tails, adding the same Gaussian spread to every ACT event predicts too few small separations. A relative characteristic-function statistic quantifies the difference. Its southern and northern values are **0.251 [0.127, 0.376]** and **0.185 [0.036, 0.335]** against a prediction of zero.

These are tests of a population model after earlier inspection of this sky. A variable spread, a non-Gaussian change, source structure, or a mismatch in the base distribution between samples could each generate this signature. The fitted two-scale model is a mathematical description. Its coefficients cannot identify a fraction of variable AGN.

![Amplitude ratio at several log-ratio modes and signed distribution prediction errors after transferring the two models between ACT regions](../figures/racs_broadening.png)

In a and b, the dotted lines mark the two selected modes. Fit the single scale at 8 and the two-scale curve at 8 and 16. Bars enclose pointwise spatial intervals. Panels c and d show errors in the predicted fraction of event-control pairs above each threshold when the model parameters come from the other region. Only the target control-pair distribution is used to make these curves. Positive errors indicate overprediction. [PDF](../figures/racs_broadening.pdf)

## An empirical control for the baseline distribution

Use the same [Z89 radio-source cells](racs_dispersion.md) with at least one event E and two controls C. Let L be the natural log of the later divided by the earlier ASKAP flux. In each cell average $\exp[it(L_E-L_C)]$ over cross pairs and $\cos[t(L_C-L_{C'})]$ over distinct control pairs. Average across cells with weights proportional to event counts. Call these quantities Z and C respectively. Omit self-pairs to avoid a positive bias in the control term. As before, a common multiplicative field gain cancels at fixed sample membership.

Suppose a control has characteristic function $G_j(t)$ in cell j. Assume independent draws within cells and model the event distribution as the control distribution convolved with a common extra distribution with characteristic function H. The two expectations in cell j are then $|G_j(t)|^2 H(t)$ and $|G_j(t)|^2$. The ratio of the two population averages equals H. This permits a different and non-Gaussian baseline in each cell. If H varies with the cell, its effective weights can differ across t.

Set $R(t)=|Z(t)|/C(t)$. For a Gaussian extra term with any common mean, its population value is $\exp(-\sigma^2t^2/2)$. Consequently $R(16)=R(8)^4$. For a mixture with common mean and a distribution of variances V, the two quantities are $E[A^4]$ and $E[A]^4$ with $A=\exp(-32V)$. Their difference is nonnegative by convexity. We test the curvature $R(16)-R(8)^4$ in two regions. Positive values are compatible with many alternatives.

| Sample | Used events | R(8) | R(16) | Gaussian prediction for R(16) | Curvature with interval |
|---|---:|---:|---:|---:|---:|
| ACT south | 501 | 0.694 | 0.483 | 0.232 | 0.251 [0.127, 0.376] |
| ACT north | 348 | 0.690 | 0.412 | 0.227 | 0.185 [0.036, 0.335] |
| SPT comparison | 297 | 0.628 | 0.373 | 0.156 | 0.217 [0.053, 0.381] |

The two planned ACT lower envelopes exceed zero. Field and sky deletions use the same two-sided 0.0125 tails and nine partitions as Z89. Control means in the ACT tests and all deletions exceed 0.53 at both modes, safely above the 0.10 floor. Replacing modulus by the real part gives 0.254 and 0.185. Phase estimates at both modes have intervals containing zero. Applying the first-order jackknife bias subtraction gives 0.253–0.257 and 0.187–0.195 across partitions.

The bright subset alone gives 0.268 [0.135, 0.401] and 0.301 [0.134, 0.468]. The fainter subset is inconclusive, including a northern point estimate of −0.017. Tighter shape cuts retain positive intervals in both regions. Restricting both observations to inner fields gives intervals spanning zero. In cells with at least two events, the event-event cosine minus $C R^2$ is consistent with zero at both selected modes. This coherence test has wide intervals. SPT and ACT share many positions.

[Amplitudes](../results/racs_dispersion_shape_curve.csv) · [Estimates](../results/racs_dispersion_shape_main.csv) · [Spatial grids](../results/racs_dispersion_shape_grid.csv) · [Individual deletions](../results/racs_dispersion_shape_delete.csv) · [Pointwise errors](../results/racs_dispersion_shape_response.csv)

## Can the model predict the other region?

Fit a centered Gaussian of extra log scale s to R(8). Compare a mixture with added scale s on weight p and no extra scatter on weight $1-p$. For the latter, solve $(1-R(16))/(1-R(8))=1+a+a^2+a^3$ with $a=\exp(-32s^2)$, then $p=(1-R(8))/(1-a)$. Interior fits yield p of 0.534 in the south and 0.630 in the north, with log scales 0.163 and 0.145. The one-scale fits give 0.107 and 0.108.

For transfer, apply the frozen extra distribution to the target's measured control-control differences. For each distance x and scale s, integrate $|x+N(0,s^2)|$ analytically. Use the target event weights for its control ensemble. This is a conditional distribution prediction. The matches and controls are known. No individual event is being forecast in this test.

| Test region | Fit | Mean distance | Above 0.20 | Mean capped at 0.10 | Curve RMS error |
|---|---|---:|---:|---:|---:|
| South | Observed | 0.1102 | 16.66% | 0.0655 | — |
| South | Northern single | 0.1090 | 14.25% | 0.0710 | 3.82 pp |
| South | Northern two-scale | 0.1074 | 16.49% | 0.0658 | 1.15 pp |
| North | Observed | 0.1143 | 16.25% | 0.0666 | — |
| North | Southern single | 0.1114 | 14.89% | 0.0712 | 3.03 pp |
| North | Southern two-scale | 0.1099 | 17.85% | 0.0645 | 1.45 pp |

RMS averages squared probability errors equally at 16 correlated thresholds between 0.01 and 0.60, then takes the square root. This is descriptive. The mixture has larger errors in the overall mean in both regions, and a slightly larger error above 0.20 in the north. A single Gaussian forced to reproduce each region's own mean still misses the capped mean by +0.0058 and +0.0054. The transferred single Gaussian also overshoots the capped distance by 0.00552 [0.00075, 0.01030] and 0.00464 [0.00065, 0.00863]. The corresponding two-scale residuals span zero. Direct changes in absolute error for all three metrics have envelopes spanning zero. Absolute errors near zero are non-smooth, so those deletion intervals warrant caution.

Every paired regional refit omits the same RA sector from both training and test, on the seven grids used earlier. No deletion fit hit a parameter boundary. The control and event contributions within the target share some objects. [Predictions](../results/racs_dispersion_shape_profile.csv) · [Survival curves](../results/racs_dispersion_shape_survival.csv) · [Transfer errors](../results/racs_dispersion_shape_transfer.csv) · [Paired refits](../results/racs_dispersion_shape_paired.csv)

## How strong is the interpretation?

Keep the actual cell sizes and simulate a common Gaussian addition at the estimated R(8) scale. Draw both classes' baseline values either from each cell's own control list with replacement, or from a broad-tailed reference population with 92% log scale 0.035 and 8% log scale 0.20. The mean curvature ranges from 0.001 to 0.0021 in ACT. None of 3,999 simulations per region and baseline reaches its observed value. These plug-in checks do not account for every instrumental effect or selection into the sample.

A second simulation reveals a degeneracy. Assigning a wider spread independently by source gives mean curvature 0.251 and 0.184. Assigning the wider spread by field and then drawing independent changes within each field gives 0.245 and 0.181. Both cases can fit the statistic. This motivates [a separate test using disjoint groups of sources in the same field](racs_field_moment.md). [Simulation table](../results/racs_dispersion_shape_simulation.csv)

[Response](../src/actx/racs_broadening.py) · [Transfer](../src/actx/racs_broadening_transfer.py) · [Simulations](../src/actx/racs_broadening_sim.py) · [Analytic and numerical tests](../tests/test_racs_broadening.py). Follow [monitoring requirements](../research/storage.md).

~~~bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 160 -- bash scripts/reproduce.sh racs_broadening racs_broadening_transfer racs_broadening_sim racs_broadening_figures
~~~
