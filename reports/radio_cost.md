# How much control accuracy does it cost to match radio stacks?

14 December 2026 · Z70 · [Specification](../research/radio_cost_plan.md) at 1fc6e5d · [Input measurements](radio_blackbody.md) · [Geographic test](radio_declination.md)

A linear predictor that minimizes error at offsets misses the mean tSZ-deprojected 2.1′ aperture at bright NVSS components by about 1 μK. Matching this mean on the training sky costs little, **0.061 ± 0.007 μK in held-out control RMS**. But it shifts the faint stack in the wrong direction. Matching both endpoints costs **0.358 ± 0.093 μK** in control RMS. It reduces the observed mean errors in all six withheld comparisons. None of the six intervals fits within ±0.1 μK.

This is a test of predicting **another released map**. A closer prediction may reproduce a foreground or a selection effect. The fit has no physical unit-response constraint. It should not be substituted for a cleaned CMB estimate.

## A bound that can be measured

Following [Z69](radio_predict.md), predict the tSZ-deprojected T contrasts from the twelve inputs x consisting of six angular filters on the standard blackbody B and six on standard Compton Y (in units of 10⁻⁶). Work in μK and minimize mean squared error without an intercept at individual training controls. Use uncentered moments throughout this test, so the baseline slope w minimizes precisely the loss used for scoring.

For each output independently, define the positive definite control moment $C=\langle xx^\top\rangle$. Stack the means of the **paired** inputs at the faint (<5 mJy) and bright (≥50 mJy) sources into the two rows of M. Let r be the two observed mean T residuals at the same training positions. The calibration uses one common slope correction h for every flux bin. At fixed training moments it must satisfy $Mh=r$. Since the baseline residual is orthogonal to the controls' input columns, the exact minimum increase in control MSE is

$$ G=M C^{-1}M^\top,\qquad h=C^{-1}M^\top G^{-1}r,\qquad \Delta L=r^\top G^{-1}r.$$

For any feasible alternative $h+v$, $Mv=0$, so $v^\top C h=0$ and the loss increase has the extra term $v^\top C v$. The formula needs full row rank, which we check. Restricting the correction to a subset of coordinates uses those columns of M and the corresponding principal submatrix of C. A fraction f of h absorbs f of the residual with $f^2$ of the cost. The bound concerns linear prediction with training moments held fixed. It does not bound the realized test error. See [implementation](../src/actx/stack_cost.py) and [dense constrained solves, null directions, and counterexample](../tests/test_stack_cost.py).

[Partially constrained ILC](https://arxiv.org/abs/2012.04032) also exchanges variance for residual tolerance. Related methods use [large-scale structure tracers](https://arxiv.org/abs/2303.08121) or [data-driven spectral deprojection](https://arxiv.org/abs/2505.14644). The application here is an empirical stress test of linear prediction from public products under a catalog selection. The optimization itself is standard quadratic minimization.

## Why two constraints can be expensive

In each of 60 sky folds, hold out an entire 18° region. Use controls of the two endpoint samples on the remaining sky for the baseline, then paired measurements at those endpoints to estimate h. **No 5–50 mJy component or associated control enters either fit.** They supply 133,693 test components. The data were previously analyzed in Z69 and the new exercise is exploratory. Offsets near other sources can sample the same sky. An additional geographic buffer between the centers of 6° cells tests leakage across edges.

|Change to the slope|Median minimum training cost at 2.1′ (μK²)|Held-out RMS (μK)|Increase ± SE (μK)|
|---|---:|---:|---:|
|None|0|7.178|0|
|Match bright|0.847|7.238|0.061 ± 0.007|
|Halfway to matching both|1.314|7.269|0.091 ± 0.024|
|Match both|5.255|7.535|0.358 ± 0.093|
|Match both, only Y slopes change|12.196|7.977|0.799 ± 0.248|
|Match both, only B slopes change|25.127|8.736|1.559 ± 0.434|

In the full input space the median training row lengths in the control metric (square roots of the diagonal of G) are 0.1665 and 1.1536. Their median cosine is 0.885. The response to the bright correction projects onto the faint mean, which needs very little adjustment in the opposite direction. Empirically the faint residual increases from +0.027 to +0.163 μK with the bright constraint alone. The cost of the second constraint depends on the small remaining length of the faint row perpendicular to the bright row. [Training geometry](../results/radio_cost_geometry.csv) · [Cost by region](../results/radio_cost_cost.csv) · [Slopes](../results/radio_cost_weights.csv) · [Control scores](../results/radio_cost_loss.csv).

![Cost of matching radio stacks, transfer to intermediate flux and failure under a geographic split](../figures/radio_cost.png)

Panel a shows the median training RMS increment and the measured held-out increment. In b–c blue squares are the baseline and green circles match both training means. Vertical labels give NVSS flux in mJy. Shading marks ±0.10 μK. Green circles in b–c have the simultaneous intervals below. Other error bars illustrate 1.96 standard errors. [PDF](../figures/radio_cost.pdf).

## Withheld flux ranges

The outer contrast takes 2.5–3′ less 1–1.5′. The errors are observed T less predicted T, in μK. All predictions subtract the same mean over available controls as the measurements. The 2.1′ aperture is compensated against its adjacent equal-area ring.

|Flux (mJy)|n|2.1′ baseline|After calibration [interval]|Outer baseline|After calibration [interval]|
|---|---:|---:|---:|---:|---:|
|5–10|63,652|−0.143|−0.067 [−0.183, 0.049]|+0.192|+0.067 [−0.086, 0.221]|
|10–20|41,101|−0.284|−0.076 [−0.229, 0.077]|+0.329|+0.057 [−0.132, 0.247]|
|20–50|28,940|−0.552|−0.095 [−0.283, 0.093]|+0.646|+0.103 [−0.170, 0.377]|

Refit in every deletion of a 6° cell, then use each of the six coarser partitions in [Z69](radio_predict.md). The [intervals](../results/radio_cost_test.csv) envelope approximate 95% simultaneous Student intervals for six errors. A separate conservative check bounds the reduction in absolute bias by mapping simultaneous bounds on 12 before and after means through absolute value and subtraction. **Only 20–50 mJy at 2.1′ has a positive lower bound on improvement**, +0.045 μK. All of these approximations depend on sufficiently independent regions. The sign of the residual is shared by all three bins in each contrast. Agreement within errors permits additional flux dependence.

An 18° buffer gives −0.062, −0.067 and −0.084 μK at 2.1′. Restricting to the isolated subset gives −0.059, −0.003 and −0.041. Requiring 10′ clearance gives −0.082, −0.083 and −0.098. The two calibration samples themselves have near-zero pooled errors when training folds overlap. Those values are heavily influenced by the fitted constraints. If we instead fit in one declination half and test in the other, the errors at intermediate flux **reverse sign with direction**. The [decomposition](radio_declination.md) examines this failure and its uncertainty.

[All fits](../results/radio_cost_main.csv) · [Coarse partitions](../results/radio_cost_coarse.csv) · [Projection on the two training means](../results/radio_cost_mix.csv) · [Held-out sums](../results/radio_cost_block.csv) · [Implementation](../src/actx/radio_cost.py) · [Tests](../tests/test_radio_cost.py) · [Reproduction](radio_declination.md).
