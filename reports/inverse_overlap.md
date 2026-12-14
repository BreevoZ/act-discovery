# When the same mask is used for training and prediction

**Z36b · 14 December 2026 · Follow-up prompted by the [ACT mask corrections](inverse.md).** Accounting for which galaxies can enter each fit reduces the sampling error of a numerical bias check by factors of 42–102. The key is to verify that the sampling decisions that affect a particular sky patch are independent of those that enter its remote regression. A survey-wide centering term needs separate treatment.

[Design before the support audit](../research/inverse_overlap_plan.md) · [Inverse correction](inverse_method.md) · [Survey geometry](member_thinning_method.md)

## Does holding out a region suffice?

We measured the overlap of actual input identities, including any source that could affect a profile or pair through its angular footprint. For each patch reconstruct the full list selected by the [geometry code](../src/actx/thin_kernel.py) using the original patch origin and shape. The [sparse incidence product](../src/actx/inverse_overlap.py) counts shared real indices without testing fitted contributions or relying on cancellation. The same signs are used to generate pairs, templates and all training inputs in the numerical experiment. Random reference positions, geometry, weights and the actual microwave sky remain fixed, including the original eligibility decisions.

In the [216-area audit](../results/inverse_overlap.csv), each test patch g shares candidate identities with 2–11 patches including itself, with **none** of these in its own training set. Consider a second optical patch h, responsible for part of the global sky-mean subtraction. Of 46,656 ordered combinations,

* 5,345 have h disjoint from all training inputs for g.
* 41,311 have h sharing at least one source with those training inputs. In **every** such case h and g have no common source.

If any overlap remained unclassified the code would reject the shortcut. This separation refers solely to the artificial mask decisions. Galactic structure, true emission and instrumental noise are allowed to correlate across cells. Their sampling uncertainties are outside this test.

## Integrating the projection fluctuations

Write $\delta K_g=\widehat K^\star_g-K_g$ for the change in the fully corrected test projection on a particular half and $\delta u_g=\widehat u_g-u_g$ for the resulting change in its brightness fit. The bias check of interest is the expectation of $\sum_g \delta K_g\delta u_g$. This quantity is the cross term in the exact [remainder identity](inverse_method.md).

The raw projection in g has zero expected change and uses only the signs of sources in g. Its product with $\delta u_g$ therefore has zero mean. Each part of the centering is a product of the signed optical sum $T_h$ from h and a random-mean sky projection $J_g$ of the template in g. Include the survey normalizations in these definitions. For the first group of h above the whole corrected term, including any repeated-source adjustment, is independent of the remote fit. Its mean departure is zero.

For the second group let $F_g$ index the corresponding patches. No source can appear both in a pair in h and the template in g. No repeated-source adjustment is required in this term. The realized sky projection is independent of **both** the signed pair sum in h and the fitted coefficient in g. Its exact expectation is $J_g$. We may therefore use

$$
\mathrm E \sum_g\delta K_g\delta u_g
= -\mathrm E\sum_g \sum_{h\in F_g}
 (\widehat T_h-T_h)^\mathsf T J_g\,\delta u_g .
$$

Importantly, $\widehat T_h$ and $\delta u_g$ can still be dependent. The [implementation](../src/actx/inverse_local.py) retains their product. A [five-source counterexample](../tests/test_inverse_local.py) explicitly averages over all masks of two local sources at each combination of three remote signs. It reproduces both the conditional projection and its product with the fit change, including a nonzero centering contribution. The theorem requires integrable functions of the remote signs for each fitted coefficient, with any fallback based only on the corresponding remote inputs if a realization fails. Discarding trials selected by the success of all fits would not preserve the proof.

## A smaller numerical error

Use the same [16 independent complementary pairs](../results/inverse_local_masks.csv) as in the original experiment. Keep the inverse term unchanged. The extra averaging removes a fluctuation larger than the original estimated bias. In the ordinary-y 60′ fit, the cross term changes from −0.008554 ± 0.004222 to **+0.000066 ± 0.000037**, expressed in $10^{-9}$ of Compton y per expected anchor. The measured inverse contribution was +0.000293 ± 0.000483. Adding the terms gives +0.000359 ± 0.000494 with covariance included. This estimate now depends more on the matrix inverse than the survey-wide centering.

![Sampling error of four bias checks, and resulting bias estimates](../figures/inverse_local.png)

*Left, Monte Carlo standard errors expressed as a percentage of the magnitude of the complete-sample prediction on this sky. From left to right, direct deviations, subtraction of the linearized change, averaging away the test projection alone, and applying both steps. Uncertainties use the same masks. Right, estimates after both steps with Bonferroni intervals over four comparisons. The faint points are pair averages. [Vector figure](../figures/inverse_local.pdf).*

| [Check](../results/inverse_local_test.csv) | Relative mean bias | Four-comparison 95% interval | [Reduction in standard error](../results/inverse_local_terms.csv) |
|---|---:|---:|---:|
| Ordinary y, 60′ | +0.0078% | [−0.0227%, +0.0383%] | 42.5× |
| One CIB constraint, 60′ | +0.0099% | [−0.0185%, +0.0384%] | 46.3× |
| Ordinary y, 3.7′ | +0.0019% | [−0.0104%, +0.0142%] | 91.4× |
| One CIB constraint, 3.7′ | +0.0013% | [−0.0096%, +0.0122%] | 101.7× |

The last column is the observed ratio of Monte Carlo standard errors of the direct and twice-adjusted mean errors. It concerns validation when the original census is available. The estimated single-half RMSEs for the actual correction are unchanged. These ratios also have sampling uncertainty and will depend on the correlation of the maps and geometry with the mask fluctuations. This calculation followed the previous observation of a noisy cross term. The four narrow intervals use a Student approximation with only 15 degrees of freedom. They do not probe the effect of rare nearly singular matrices.

The precision gain supports the interpretation that almost all of the earlier negative cross term was random fluctuation. The [direct tests](inverse.md) have not met the specified 1% equivalence criterion. There is no inference here on how well independent sampling represents the actual observation process.
