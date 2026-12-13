# When a redshift imbalance looks like a directional signal

**Z20–21b · Optical diagnostics for the ACT velocity analysis · 13 December 2026**

The [reciprocal temperature measurement](shell_motion.md) uses a signed density estimate. Its correlation with an unsigned estimate can let ordinary density-dependent temperature signals enter a velocity-weighted stack. This product changes sign when we exchange two tracer populations. Across four ACT-covered target samples, a radial abundance adjustment to just the signed field accounts for 49–69% of the original product.

**A distinct-source correction predicts much of the imbalance on separate sky in two of four cases.** One more case is imprecise. One fails, for high-redshift luminous red galaxies (LRGs) with emission-line galaxy (ELG) sources. Reassigning the LRG distances leaves about 88% of that residual in place. Matching each target's true angle to its distance appears unnecessary for most of the discrepancy. The failure is sensitive to geography and its origin is unresolved.

![Observed and predicted products in the north and the difference including template errors](../figures/shell_forecast.png)

Read each row as target ← source. High-z LRG and ELG measurements use $0.85<z<1.05$. Low-z LRG and CMASS measurements use $0.48<z<0.65$. Bars are pointwise 95% regional t intervals. Text errors are one standard error. All numbers in this report are dimensionless except for stated units.

## Why a two-source correction?

For each target, use the [Z19 outer angular coefficients](../research/shell_motion_plan.md). Sum the weighted angular contrasts at transverse lower edges 12, 24 and 42 to get a single weight W per source, evaluated at the source's absolute radial bin. W can be negative at large angular distance. Positive sign means a source lies in front of the target. Within a combination h of source class and absolute radial bin, let $L_{h,s}$ and $Q_{h,s}$ sum W and $W^2$ on side s. Use raw fields, before target projection or normalization. Suppress the target index.

$$
O=\sum_h(L_{h,+}-L_{h,-}), \qquad E=\sum_h(L_{h,+}+L_{h,-}).
$$

The product $OE$ is a difference of the two squared side sums. It contains a repeated-source term and ordered distinct-source pairs. Opposite-side products cancel. Define $P_{hk,s}=L_{h,s}L_{k,s}-1_{h=k}Q_{h,s}$. Suppose an external radial distribution gives imbalance $\mu_h$, and the mean squared-weight term on side s scales as $1+s\mu_h$. Suppose also that the mean of P scales as $(1+s\mu_h)(1+s\mu_k)$ with otherwise identical correlations on the two sides. Dividing the difference of each pair of means by its sum gives a prediction from quantities invariant under simultaneous sign reversal,

$$
\widehat{OE}=\sum_h\mu_h(Q_{h,+}+Q_{h,-})+
\sum_{hk}\frac{\mu_h+\mu_k}{1+\mu_h\mu_k}(P_{hk,+}+P_{hk,-}).
$$

At equal small imbalance the second factor is approximately $2\mu$. The forecast uses observed even products on the test sky. It predicts the **signed part** under the mean model. It does not predict the absolute clustering amplitude or require that every pair be independent. For instance, same-side source correlations can differ from opposite-side correlations. A change in clustering with side at fixed abundance can break the relation. The prediction is unbiased in the stated mean model for the numerator. A random denominator can introduce finite-sample bias.

For comparison we use half the linear numerator $(\mu_h+\mu_k)/2$ on same-side pairs. Separately we subtract $\sum_h\mu_h (L_{h,+}+L_{h,-})$ from O and multiply by E. This one-field procedure includes opposite-side products. We corrected an initial conflation of these alternatives [before measuring the new results](../research/shell_pair_forecast.md).

## What the ACT-covered spectroscopy shows

Pool numerators and divide by $d=\sqrt{\sum_i O_i^2\sum_i E_i^2}$ from the observed sample. Use this same normalization for the repeated-source term, different-source term and subtractions. For this exploratory area estimate $\mu_h$ from the source distribution in the same Galactic cap and observing class outside the target's 6° cell, using actual distances. Treat the shared training distribution as fixed here.

| Target ← source | Raw product | Repeated | Distinct | Removed by one-field adjustment | Pair model residual |
|---|---:|---:|---:|---:|---:|
| LRG ← ELG | −0.04383 ± 0.00699 | −0.00716 | −0.03667 | −0.02135 | −0.00248 ± 0.00727 |
| ELG ← LRG | +0.12031 ± 0.00956 | +0.01278 | +0.10752 | +0.07080 | −0.01298 ± 0.01028 |
| LRG ← CMASS | +0.05603 ± 0.00710 | +0.00744 | +0.04859 | +0.03221 | −0.00741 ± 0.00828 |
| CMASS ← LRG | −0.05443 ± 0.00828 | −0.00543 | −0.04901 | −0.03772 | +0.01722 ± 0.00850 |

![The raw product, its repeated and distinct terms and the effects of balancing the odd field](../figures/shell_imbalance.png)

The externally removed part has the predicted direction in all four samples. These signs were predicted from earlier results on substantially the same objects. Local balance replaces each external imbalance by $\mu=(m_+-m_-)/(m_++m_-)$ from the actual source counts, including angular reference objects at $R\ge70$. This makes the corrected O exactly mean-zero under within-stratum reassignment of a fixed number of signs. The product with E can still be nonzero in a clustered sample.

A second [conditional estimator](../research/shell_balance_plan.md) requires $m_+,m_-\ge2$ per contributing stratum. Weight each side mean by $H=2m_+m_-/(m_++m_-)$. In its squared weighted sum replace each within-stratum squared mean by $(L^2-Q)/[m(m-1)]$. Take the difference between sides and normalize by the sum of the two squared weighted sums before replacement. This reduces unequal sampling variance bias. All four ACT-area results are within 1.2 standard errors of zero (two-sided Holm p = 1 for each). The normalized scores in table order are −0.00413, −0.01242, −0.00566 and +0.01139. They have a different scale and estimand from the residual products. An absence of evidence on these scores cannot establish that the thermal or velocity signals are clean.

[Counts and support](../results/shell_balance_counts.csv) · [Products and geography](../results/shell_balance_values.csv) · [Paired fractions](../results/shell_balance_ratios.csv) · [Impact on temperatures](../results/shell_balance_sky.csv)

## A forecast trained below +18° declination

Use positive-weight targets above +25° declination, without ACT cuts, and the full source catalog of each containing region starting no lower than +24°. Check disjointness from both the training cells and the corresponding Z19 regions. Other optical studies have used this sky. Learn only the sign imbalance from below +18°. Keep cap, capped tile and assignment classes, pooling imaging systems for this template alone. Use four distance bins around midpoints of unit $h^{-1}$ Mpc intervals and $(n_+-n_-)/(n_++n_-+50)$. The maximum count-weighted fraction without a training match is 0.0018%. There is no saturated sign prediction on this northern sample.

Let A be the normalized product, R the normalized residual, and s the sign forecast. The planned criterion requires **both** $sA/2+R>0$ and $sA/2-R>0$. This tests for more than halving the signed effect, penalizing overcorrection. Take the larger one-sided p for each row, then use Holm over four. A separate two-sided family tests for nonzero residuals. Use regional t errors including the derivative of each prediction with respect to training-region weight and the change of the common normalization. Training and evaluation influences from the same coarsened sky region are added before squaring. Degrees of freedom are one fewer than the smaller number of nonempty training and evaluation regions. This linearization is approximate.

| Target ← source | Targets | Observed | Predicted | Residual | Halving p | Residual p |
|---|---:|---:|---:|---:|---:|---:|
| LRG ← ELG | 138,504 | −0.00560 ± 0.01062 | −0.03870 | +0.03311 ± 0.01075 | 0.970 | 0.0101 |
| ELG ← LRG | 153,109 | +0.14131 ± 0.01865 | +0.12960 | +0.01171 ± 0.01927 | 0.00875 | 1 |
| LRG ← CMASS | 106,839 | +0.06199 ± 0.00845 | +0.05715 | +0.00483 ± 0.01050 | 0.0191 | 1 |
| CMASS ← LRG | 200,793 | −0.05891 ± 0.00951 | −0.06485 | +0.00594 ± 0.00999 | 0.111 | 1 |

The last three raw signs pass the directional tests. The first has adjusted p = 0.300. Rows two and three meet the magnitude criterion at 6°. Each passes on eight of nine geographic groupings, reaching p = 0.0505 on the remaining one. CMASS targets are consistent with useful removal, with insufficient precision to demonstrate it here. Neither the half-linear nor one-field alternative meets the criterion on any row at 6°. Only the paired model was designated primary. For high-z LRGs, the measured raw denominator of a **fractional improvement** is close to zero. A claim about a percentage corrected would be misleading.

[Forecast support](../results/shell_forecast_support.csv) · [Estimates and error components](../results/shell_forecast_estimates.csv) · [Accuracy tests](../results/shell_forecast_accuracy.csv) · [Training and evaluation influences](../results/shell_forecast_regions.csv)

## The northern exception

For LRG ← ELG the repeated-source product is −0.00856 against −0.00849 predicted. The difference is −0.00007 ± 0.00087. The distinct-source product is +0.00297 against −0.03021 predicted, a difference of **+0.03318 ± 0.01042**. With alternate geographic groupings the full residual's adjusted p reaches 0.0987. At 6° its training-only error is 0.00193 versus 0.01058 for the evaluation area. This finding motivated a [post-selection diagnostic](../research/shell_condition_plan.md).

Permute LRG distances **within** region and observing class, leaving ELGs and LRG angles in place. Recompute transverse distances, angular references, signs, weights, template predictions and derivatives. Keep the actual sample denominator. We use 64 reassignments over the full target interval, and 32 within additional 50 $h^{-1}$ Mpc bins. This preserves the ELG sky, its clustering, angular selection and the regional LRG distance distribution. It disrupts fine matching of an LRG's distance to its angular position. This test is sensitive to ordinary structure and to selection.

| Area and reassignment | Actual residual | Mean reassigned | Actual minus reassigned |
|---|---:|---:|---:|
| North, full interval | +0.03311 ± 0.01075 | +0.02911 ± 0.00941 | +0.00400 ± 0.00626 |
| North, narrow bins | +0.03311 ± 0.01075 | +0.03654 ± 0.00778 | −0.00343 ± 0.00534 |
| ACT area, full interval | −0.00248 ± 0.00727 | +0.00002 ± 0.00623 | −0.00251 ± 0.00357 |

![The background persists through reassignment, with larger geographic uncertainty on several shifted grids](../figures/shell_condition.png)

The actual minus reassigned difference uses a paired error. The two adjusted p-values for background and excess in the full northern reassignment are 0.00479 and 0.525. The first reaches 0.104 under coarsening. Omitting one evaluation cell at a time while keeping the template fixed gives backgrounds from 0.02368 to 0.03375. Monte Carlo error on the mean is 0.00045. Only 0.41% of targets retain their own index on average, and the odd and even powers stay within 4% of observed. The positive background is present at both low and high tile multiplicity. The imaging N estimate exceeds S, but the samples have different coverage and a shared source field.

Using local count ratios on the two legs leaves +0.03416 ± 0.01155 for the true northern targets. Even the separate conditional contrast gives +0.03572 ± 0.01234, of which +0.03382 ± 0.01027 is present with reassigned distances. Thus a simple error in the **external** count template cannot be the sole reason for all three measurements. The ACT comparison uses a different template and target mask. The northern error can reflect redshift-dependent source clustering, imaging or spectroscopic selection, or a finite-volume fluctuation sampled through the radial window. The comparison does not identify the cause. See [DESI ELG spectroscopic tests](https://arxiv.org/abs/2405.16657) and [DR1 clustering systematics](https://arxiv.org/abs/2405.17208). Related [asymmetries of two-point correlations](https://arxiv.org/abs/1309.1321) also have geometrical and evolutionary contributions. Our product includes up to three galaxies. We make no relativistic dipole inference.

[Reassignment support](../results/shell_condition_support.csv) · [Paired results](../results/shell_condition_estimates.csv) · [Regions and deletions](../results/shell_condition_regions.csv)

## Controlled examples

![Rejection rates from conditional microwave injections and independent optical simulations](../figures/shell_simulation.png)

Left panel uses the [Z19 injection design](shell_motion.md). Right panel shows [1,024 independent synthetic surveys per scenario](../results/shell_poisson.csv), with 40 regions and 12 targets per region. Error bars show one binomial Monte Carlo standard error and the dashed line marks 5%. The optical example uses independent Poisson counts by side with total means (4, 10, 16) and imbalances (−0.52, −0.24, +0.08). Each weight is a sum of a common target component, a random component shared only by sources on the same side and independent scatter chosen to hold the single-source variance at one. This is a controlled moment model. It lacks the full angular geometry, shared source catalog, survey mask and sky covariance.

* Under sign-independent marks, the pair and one-field residual tests reject 5.57% and 5.66% of the time. With equal clustering law on both sides but additional same-side coherence they reject 5.57% and 27.44%. The half-linear approximation rejects 46.58% in the latter case.
* Underestimating the imbalance by 0.12 in every stratum causes 97.95% rejection for the pair prediction, 100% on its single term and 5.57% using local conditional balancing.
* Changing the shared amplitudes on the near side at fixed single-source variance gives 5.18% rejection on the single term and 68.75% on the distinct term. The conditional test rejects 68.07%. This illustrates how the northern pattern can arise with a correct count template. We chose the example to demonstrate the limitations of count balancing without fitting the sky.

Analytic Poisson expectations, direct pair enumeration, gradient checks and the signs of the injected effects are tested in the [simulator](../src/actx/shell_poisson.py), [pair model tests](../tests/test_shell_pair_model.py) and [native cross-checks](../tests/test_shell_condition.py). We preserved the northern failure and changes with geographic grouping. [Reproduction and storage](../research/storage.md) · [Research chronology](../research/log.md)
