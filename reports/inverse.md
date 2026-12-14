# Why correcting only the galaxy profiles can spoil a prediction

**Z36 · ACT+Planck and DESI DR1 · 14 December 2026.** A model using the same galaxies for map prediction and pair selection has two different sensitivities to missing sources. Correcting one alone can increase the error by **more than an order of magnitude**. Correct both together and the typical error falls in the two primary Compton y products. The advantage depends on the map and the assumed emission profile. A stringent direct test of 1% equivalence remains inconclusive.

[Derivation and counterexamples](inverse_method.md) · [Plan committed before testing](../research/inverse_plan.md) · [Preceding experiment](member_thinning.md) · [Data and safeguards](../research/storage.md)

## Experiment

The quantity to recover is a **prediction**, the contribution of an additive profile fit to a [galaxy–galaxy–microwave signal](pair_field.md). Use the observed DESI DR1 luminous red galaxy catalog as the complete reference for this experiment. In each of 16 independent draws, split 2,138,627 galaxies into complementary random halves. Work on each half in turn. Keep the ACT sky, redshifts, mask and random reference catalogs fixed. Take the same optical eligibility rules, coverage decisions and normalizations as in the original calculation. Fit profiles to pixels in separated training regions and score them in the test regions. The profile fit includes the overlap of sources.

Each surviving real source has twice its design weight in each role. In the regression, remove the extra weight where a template meets **itself** in the training matrix. In the pair prediction, do the same where the template galaxy is **one of the pair**. At half retention each of these operations subtracts half of the corresponding repeated contributions computed from the observed half alone. This corrects both sets of moments in expectation. The fitted prediction involves a matrix inverse. To test how this matters we repeated the actual training on each half, with no adjustment to match the known targets.

![Effect of correcting neither, one or both parts of the prediction](../figures/inverse_spread.png)

*Ordinary y. Faint points give the 32 half-sample prediction errors. Markers and bars show the mean with pointwise 95% Monte Carlo t intervals from 16 independent pairs. Right, the last two rows on an expanded scale. The signed discrepancy between the original observed sky and its additive model is a separate question.*

## One correction, two corrections

Use $10^{-9}$ in y per expected anchor as the unit. With all galaxies the 60′ profile model predicts **4.589** for ordinary y and the 3.7′ model **4.178**. The measured sky value is **17.100**. Both fits use the same signed angular filters in the pair measurement. We chose the two fitting supports after finding [a reversal](member_support.md) of the thinning response. Here is the error relative to each complete-catalog prediction, from [the realized fits](../results/inverse_bias.csv).

| What is corrected? | 60′ mean error | 60′ RMSE | 3.7′ mean error | 3.7′ RMSE |
|---|---:|---:|---:|---:|
| Neither | −0.157 ± 0.013 | 0.252 | +0.239 ± 0.010 | 0.307 |
| Training only | +3.308 ± 0.022 | 3.325 | +3.051 ± 0.017 | 3.067 |
| Projection only | −1.987 ± 0.013 | 1.991 | −1.617 ± 0.010 | 1.621 |
| **Both** | **−0.005 ± 0.021** | **0.214** | **+0.007 ± 0.017** | **0.188** |

The ± errors above concern simulation precision on this fixed sky. RMSE is the root mean squared error of applying the estimator to **one** half. The absolute reduction in mean bias does not directly give the reduction in RMSE. For example, at 60′ the standard deviation across individual halves actually rises from 0.201 to 0.218 when applying both corrections. The change in the prediction, paired by mask with the uncorrected method, is +0.153 ± 0.009 for the long fit and −0.231 ± 0.006 for the short one.

The direction of these changes is understandable from the [mean moments](../results/inverse_moments.csv). At 60′, correcting training alone restores brighter coefficients but still gives double weight to the repeated terms. The resulting expected-moment prediction of 7.900 overshoots. Correcting only the repeated terms leaves the profiles attenuated, yielding 2.607. Doing neither gives 4.437 by partial cancellation. The matched correction gives 4.589 at the mean moments by construction.

All [realized fits](../results/inverse_fits.csv) succeeded for all 127 distinct training sets. The smallest eigenvalue after rescaling the corrected training columns to unit diagonal was 0.212 for the 60′ fit and 0.850 for the shorter one. The corresponding worst condition numbers were 49.3 and 1.71. The [small-catalog examples](inverse_method.md) show how frequently this can fail for other geometries. Removing failed fits can create severe conditional bias. No failure was removed here.

## How accurately can we check the remaining bias?

![Simultaneous mean bias intervals and single-realization precision](../figures/inverse_precision.png)

*Left, two estimates of the relative bias after both corrections, expressed as percentages of the original profile prediction. Bars give 95% simultaneous t intervals with four-comparison Bonferroni adjustment within each method. Shading marks the prechosen 1% margin. Right, single-sample RMSE relative to applying neither correction. Intervals there are pointwise paired bootstrap percentiles, holding both halves together.*

| Product and support | [Direct mean error and interval](../results/inverse_tests.csv) | [With zero-mean subtraction](../results/inverse_control.csv) | [RMSE ratio and interval](../results/inverse_precision.csv) |
|---|---:|---:|---:|
| Ordinary y, 60′ | −0.10% [−1.39, +1.20] | −0.18% [−0.43, +0.07] | 0.849 [0.712, 0.943] |
| One CIB constraint, 60′ | −0.09% [−1.41, +1.23] | −0.18% [−0.42, +0.07] | 0.855 [0.714, 0.959] |
| Ordinary y, 3.7′ | +0.17% [−0.95, +1.30] | −0.06% [−0.19, +0.08] | 0.613 [0.466, 0.713] |
| One CIB constraint, 3.7′ | +0.22% [−0.88, +1.33] | −0.06% [−0.20, +0.07] | 0.615 [0.456, 0.721] |

All four direct point estimates are small. **None of the four direct intervals lies entirely within ±1%.** All four intervals after subtracting a known zero-mean term do. The latter [secondary test](inverse_method.md) uses the full catalog to measure a numerical error more precisely. The two results are consistent with a small bias. The primary criterion remains unmet.

In the 60′ ordinary-y fit the [nonlinear remainder](../results/inverse_remainder.csv) is −0.0083 ± 0.0040 in the original units of billionths. It splits into −0.0086 ± 0.0042 from the product of changes in projection and coefficients, and +0.0003 ± 0.0005 from the inverse term alone. The two-sided Holm value for the sum is .224 over the four secondary tests. The source of the largest fluctuation is worth examining because the test and training areas are widely separated. Optical centering can still couple them. A [follow-up using actual support overlap](inverse_overlap.md) isolates this coupling and greatly improves the precision of the bias calculation.

## Where accuracy worsens

The same correction can lose precision. For the 60′ fit on the ordinary blackbody and thermal SZ deprojected temperature maps, the RMSE ratios are 1.080 [1.018, 1.131] and 1.095 [1.058, 1.134]. In the noisiest individual half for the latter, the absolute prediction error reached 9.9 nK. The 60′ result from the additional y product with several spectral constraints has ratio 1.020 [0.939, 1.089].

The [additive synthetic skies](member_thinning.md) also give mixed results. For the 1.6′ disk injection the ratio for the 60′ fit is 0.758 [0.573, 0.936]. For the broad declining law it is **1.283 [1.200, 1.423]**. The latter's mean error shrinks from −0.187 to −0.054 but single-half dispersion rises from 0.330 to 0.486. The 3.7′ fit on the broad input improves substantially relative to its own complete-catalog value, but its limited range cannot represent the broad sky in the first place.

This is an experiment in robustness to additional random losses. The primary products use much of the same sky. The RMSE intervals come from just 16 independent pairs, are pointwise, and describe the measured mask distribution. Small Monte Carlo uncertainty in a prediction cannot establish the origin of the remaining ACT signal. Correlated losses, variable completeness and missing redshifts require additional information about joint selection. [Inverse inclusion weighting](https://arxiv.org/abs/1912.08803) cannot recover a configuration that the survey cannot observe.
