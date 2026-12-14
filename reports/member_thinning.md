# A stable galaxy-pair prediction can conceal a large loss of information

**Z35 · ACT+Planck and DESI DR1 · 14 December 2026.** If we randomly remove half the galaxies from a map model, how much of its prediction for a galaxy-pair statistic should disappear? **Only 3.3%** in the main calculation if the same half is used to measure the pairs. With the same average training loss, but independent halves for pairs and templates, the prediction falls by **43.2%**. The reason is that reusing an optical neighbor in the sky template boosts the signed prediction. This can almost cancel the change in the fitted profile.

[Methods](member_thinning_method.md) · [Initial hypotheses](../research/member_thinning_plan.md) · [Exploratory radius tests](member_support.md) · [Storage and reproduction](../research/storage.md)

## What changed?

We revisit the [compensated three-point statistic](pair_field.md) that compares microwave emission around luminous red galaxy positions with their pattern of near and far spectroscopic neighbors. Both optical legs subtract reference catalogs. The ordinary Compton y measurement is **17.10 ± 2.89** in units of $10^{-9}$ per expected anchor. All y values below use those units. The test of interest concerns the **prediction** of this statistic by a model of additive profiles centered on individual observed galaxies. At full sampling the [common-profile model](member_profile.md) predicts 4.59 ± 0.36. The large discrepancy between data and this restrictive model was already known. [Additional optical attributes](member_marks.md) improve its prediction.

Keep all observed microwave pixels fixed. Consider repeatedly retaining each observed real galaxy independently with probability p, weighting it by $1/p$ each time it appears. Keep randoms, regional cuts and normalizations fixed. Fit profiles in four redshift bins on geographically separated sky. We can calculate the exact expectation of the profile loss over the random catalogs and solve for its optimum. We then predict the expected pair statistic at that optimum. A second experiment fits each half separately.

![Identical and independent masks, and the change at half retention](../figures/thin_effects.png)

*Ordinary y. Left, predictions for 60′ model support. Shading shows individual 95% geographic intervals. Right, predictions relative to the corresponding full sample, with two alternative fitting radii. The net error accounts for covariance. Each point uses the full range of the pair measurement itself.*

### What cancels at half retention?

| Quantity | Ordinary y | With one CIB constraint |
|---|---:|---:|
| Full-sample prediction | 4.589 ± 0.357 | 4.743 ± 0.370 |
| Change from refitting the profiles alone | −1.981 ± 0.145 | −2.021 ± 0.148 |
| Extra change from reusing the neighbor | +1.877 ± 0.139 | +1.911 ± 0.143 |
| Extra change from reusing the anchor | −0.047 ± 0.038 | −0.040 ± 0.039 |
| **Net change** | **−0.152 ± 0.042** | **−0.150 ± 0.042** |
| Prediction with shared sampling | 4.437 ± 0.335 | 4.594 ± 0.349 |

The two y products are highly related. The [four specified comparisons](../results/thin_transfer_tests.csv) were two tests of the change and two of the repeated neighbor at full sampling. For the net change the paired two-sided Holm diagnostic is .00067 in each y product on native 6° cells. Across eight alternatives with 12°–36° groups, both products stay below .029. This is evidence of sensitivity of a fitted prediction to the presence of shared sources. The signed pair measurement on the actual sky stays unchanged **in expectation** for this intervention because its two optical endpoints must be distinct. A single half can fluctuate substantially.

The [full-sampling allocation](../results/thin_transfer_signal.csv) is revealing. In ordinary y, **3.405 ± 0.245** comes from terms in which a template source is also the real neighbor. The term for the anchor itself is −0.094 ± 0.069. All remaining terms sum to 1.277 ± 0.165. The central 3′ hole removes the innermost light of the anchor. A neighbor can land directly in a measured annulus. The repeated-neighbor contribution with the CIB constraint is 3.449 ± 0.250. Both neighbor diagnostics exceed 13 standard errors on the 6° grid. These small errors concern the constructed prediction. They cannot measure how much gas belongs to the galaxy or its host.

### Retaining a statistic versus predicting pixels

[Paired Fieller intervals](../results/thin_ratios.csv) for ordinary y put the repeated-neighbor share of the full **prediction** at 74.2% [69.7%, 79.3%]. This is 19.9% [14.7%, 29.6%] of the original **measurement**. At half retention the two repeated terms together offset 92.3% [88.9%, 96.2%] of the refitting loss. These are marginal 95% intervals for ratios with correlated numerator and denominator. We do not interpret them as independent tests.

| Fraction relative to the full sample | Retain 50% | Retain 20% |
|---|---:|---:|
| Predicted pair signal, same mask | 96.7% [95.2, 98.4] | 94.8% [92.2, 97.7] |
| Predicted pair signal, independent masks | 56.8% [55.8, 57.7] | 25.4% [24.6, 26.2] |
| Reduction in pixel loss | 59.5% [52.4, 64.2] | 28.0% [18.7, 34.2] |

The [pixel gain](../results/thin_transfer_pixel.csv) is small to start with, about 0.016% of held-out detrended map power. At half sampling it is 0.0095% at the average optimum. A stable prediction of the pair statistic under removal can therefore coexist with substantial degradation at the pixel level.

The direction is consistent for the full-length weighted and joint fits. The ordinary-y prediction declines by 0.227 ± 0.057 and 0.260 ± 0.070 respectively. The strict-coverage change for the unit-count model is −0.091 ± 0.071, and the change behind the additional 5′ ACT-cluster masks is −0.102 ± 0.043. In areas with at least three tiles the change is larger at −0.410 ± 0.086. These are related selections and descriptive comparisons. In particular they cannot identify a correction for the [DESI fiber assignment process](https://arxiv.org/abs/2411.12025).

## Would this happen for a perfectly additive sky?

Yes. Assign precisely the same profile to each observed source in a redshift bin, with known coefficients. Generate the responses under the actual sky mask and at the observed positions. Fit through 60′. The results below give the remaining signal after subtraction, $O-P$. There is **no special emission attached to pairs** anywhere in these synthetic skies.

| [Input law](../results/thin_inject_templates.csv) | Full input O | [Residual at half retention](../results/thin_inject_synthetic.csv) | Residual / O |
|---|---:|---:|---:|
| Compact disk to 1.6′ | 3.266 | 0.125 ± 0.024 | 3.84% |
| 4′ Gaussian | 11.837 | 0.300 ± 0.097 | 2.53% |
| Gaussian brighter at low redshift | 12.247 | 0.247 ± 0.128 | 2.02% |
| Gaussian brighter at high redshift | 10.851 | 0.350 ± 0.125 | 3.23% |
| Broad declining profile | 11.213 | 0.146 ± 0.086 | 1.30% |

The full-sampling fits recover the input signals to roundoff. The half-retention examples illustrate a bias that could look like a positive additional component. They do not establish its general sign. The [support scan](member_support.md) examines the issue with a larger family of skies and fitting radii.

## Direct tests on the footprint

For the 60′ unit-count model, the predicted ordinary-y change at half retention is −0.152. Evaluating 16 complementary pairs of masks at that fixed solution gives −0.153 ± 0.013. Training on each realized half gives −0.157 ± 0.013. The difference attributable to [mask-by-mask refitting](../results/thin_mc_refit.csv) is −0.0044 ± 0.0027. With 3.7′ support, the corresponding analytical, fixed and separately fitted changes are +0.234, +0.239 ± 0.010 and +0.239 ± 0.010. **The two supports give opposite signs even with individual refits.**

The errors here concern only random mask generation. For an individual half the empirical spread of the full-support prediction is 0.201, larger than the absolute expected change. The expected half-sample prediction with independent templates is 2.607. Integrating over the template draw gives 2.597 ± 0.008 with the realized optical masks, and using the next independent template gives 2.619 ± 0.015 from eight independent pairs. Taking the **opposite** half to generate the model instead gives 0.757 ± 0.017 against 0.778 expected. It suppresses every repeated identity.

![Paired simulation checks at fixed and separately trained coefficients](../figures/thin_simulation.png)

*Faint dots correspond to complementary-pair means, and markers and bars to their overall mean and individual 95% Monte Carlo t intervals. The axes use different scales. Left, the difference from the analytic prediction. Right, the additional effect of refitting each sample. Each comparison uses the same optical mask in the model and the pair operator.*

### A discrepancy worth checking

In the first 16 complementary pairs the fixed, shared prediction exceeded its analytic mean by 2.65 Monte Carlo standard errors on the thermal SZ deprojected temperature map T and 2.21 on the ordinary blackbody map B. The original [grid of 220 checks](../results/thin_mc_check.csv) had four nominal two-sided values below .05. These two departures occur twice each because the change from full sampling and the prediction share an error exactly. We retained the initial results and [specified two checks](../research/member_temp_audit.md) on 40 new independent mask pairs before generating them.

| [Error relative to the exact mean](../results/thin_audit_test.csv) in nK | First 16 | New 40 | Holm p on new draws | All 56 |
|---|---:|---:|---:|---:|
| T | +0.368 ± 0.139 | −0.088 ± 0.121 | .943 | +0.042 ± 0.099 |
| B | +0.355 ± 0.160 | −0.042 ± 0.130 | .943 | +0.072 ± 0.105 |

Neither deviation repeated. The average errors on the new draws have contributions of +0.028 and −0.116 nK for T from the optical quadratic and shared linear terms, and +0.055 and −0.097 for B. Both maps react very similarly to changing the [masks](../results/thin_audit_correlation.csv) with a correlation of 0.980 in the first 16 and 0.952 in the new 40. A [second way of summing the projection](../results/thin_audit_overlap.csv) gives agreement to within $1.1\times 10^{-16}$ for both fluctuating terms over four old draws. The evidence favors ordinary Monte Carlo variation over a reproducible temperature discrepancy. This audit concerns the numerical calculation alone. It cannot validate assumptions about foreground removal or tell us the physical source of any temperature pattern.

## Limits on interpretation

The estimator is sensitive to repeated catalog identities, the chosen fitting space and the overlap of training templates. We held fixed the optical weights, random normalizations, mask, global coverage decisions and underlying sky. A real survey may recompute several of these ingredients when it changes its target list. Actual [spectroscopic incompleteness](https://arxiv.org/abs/2411.12025) varies spatially and depends on nearby targets. The small response under additional independent removal gives no bound on selection bias in a parent catalog. It also gives no direct estimate of intergalactic pressure. It provides a controlled way to check a prediction that uses the same objects in a map template and an optical statistic.

The next methodological question is whether the repeated-source and training terms can be corrected together using just the retained sample when inclusion probabilities really are known.
