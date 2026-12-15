# Reference amplitude largely removes the reversal of forecast errors between ACT regions

15 December 2026 · Z149 · [Plan](../research/lrg_amplitude_plan.md) 787d4e6 · [Code](../src/actx/lrg_amplitude.py) 412064e · [Plot](../src/actx/lrg_amplitude_figures.py) 1ae49f6

**Scaling by the ACT catalogue amplitude moves all four geographic forecasts in the predicted directions.** The largest absolute fractional error falls from 37.8% to 6.9%. Two limitations survive. The compatible-redshift forecast in region 2 is still too low. The separated-redshift forecast there fails the joint 20% precision criterion. The correction uses measurements that share microwave data with the target. It calibrates an estimator conditional on ACT detections.

![Different reference uncertainties, paired forecasts, geographic contrasts and calibrated residuals](../figures/lrg_amplitude.png)

[Vector](../figures/lrg_amplitude.pdf). In a and d, teal squares show region 1 and rust circles region 2. Panel a shows distributions across systems or sites. Panel b gives pointwise 95% Fieller intervals before (grey circles) and after (blue squares) calibration, with the precision goal shaded. In c squares are compatible, circles separated, with 1.96 times paired bootstrap standard errors. Panel d shows four of the eight simultaneous contrasts.

## What changes at given detection significance?

Keep the two disjoint sets of ACT clusters and all selections of the [geographic forecast](lrg_forecast.md). The compatible-redshift and separated-redshift events together sample 1,827 distinct clusters in region 1 and 1,324 in region 2. The reference measurement at 2.4′ in the [DR6 cluster catalogue](https://arxiv.org/html/2507.21459v3) gives significance q (fixed_SNR), uncertainty e (fixed_err_y_c) and amplitude A (fixed_y_c). Both e and A use units of $10^{-4}$. The maximum fractional discrepancy in $A=q e$ is $2.23\times10^{-16}$ or less across the 10,040 clusters.

|Cluster sample|Median q in 1 / 2|Median e in 1 / 2|Median A in 1 / 2|
|---|---:|---:|---:|
|Unique|5.44 / 5.12|0.0867 / 0.1203|0.4647 / 0.6202|
|Unique with q below 6|4.67 / 4.59|0.0871 / 0.1198|0.4000 / 0.5497|
|Unique with q at least 6|7.78 / 7.59|0.0859 / 0.1207|0.6733 / 0.9139|
|Count once per random event|5.44 / 5.12|0.0883 / 0.1210|0.4689 / 0.6198|

[Distributions](../results/lrg_amplitude_summary.csv). In both significance bins the median cluster amplitude is larger in the second region despite slightly lower median significance. This pattern is expected if a selection on significance gives different amplitudes in parts of the sky with different uncertainties. These medians describe the sampled clusters. They cannot separate noise, sky coverage and changes in the population.

## Paired forecasts on distant systems

Keep radius and significance bins, the redshift ordering and the separate denominators of the galaxy and random terms. Predict the aperture value F at each test site using a scale V and the circular means M at training randoms in the same bin b,

$$\widehat F_i(V)=V_i\frac{\sum_{j \in b_i} M_j}{\sum_{j\in b_i} V_j}.$$

Use V equal to 1, q, e or A. The training sites come exclusively from the other region. Integrate predictions with the actual local weight increments in the test region. With V equal to one this recovers Z148 exactly. A direct site calculation agrees within $4.4\times 10^{-18}$ in file units. [Identity and forecast audit](../results/lrg_amplitude_audit.csv).

All changes below use $10^{-9}$ in y. [Level estimates](../results/lrg_amplitude_levels.csv) use the same measured response before and after calibration. The observation less the calibrated forecast is the final error.

|Redshift group|Region|Measured|Before|After|Step with joint limits|Error with joint limits|
|---|---|---:|---:|---:|---:|---:|
|Compatible|1|4.290|5.509|4.352|−1.157 [−1.823, −0.491]|−0.062 [−0.332, 0.208]|
|Compatible|2|6.697|4.167|6.237|+2.070 [1.101, 3.040]|+0.460 [0.110, 0.810]|
|Separated|1|1.350|1.755|1.266|−0.489 [−0.774, −0.204]|+0.083 [−0.069, 0.236]|
|Separated|2|1.442|0.977|1.461|+0.484 [0.148, 0.820]|−0.019 [−0.215, 0.177]|

All four shifts have the expected signs on every grid with simultaneous 95% limits excluding zero. The compatible residual in region 2 has an adjusted tail estimate of 0.0045. Its positive lower limit persists on all grids. This is an example where an error can be detected even though the forecast satisfies a practical tolerance.

The [forecast to measured ratios](../results/lrg_amplitude_ratios.csv) after calibration are 101.4% and 93.1% for compatible sites and 93.8% and 101.3% for separated sites. A separate family jointly tests both margins of the interval 80%–120% for each of the four forecasts. Seven of eight lower limits exceed zero. For separated events in region 2 the upper accuracy margin has value 0.269 [−0.024, 0.563], adjusted tail estimate 0.0884. This margin passes on three of seven grids. The corresponding lower margin in region 1 passes on six. All four compatible margins pass in every configuration.

## Which input accounts for the regional difference?

Let S, Q, E and A label forecasts using the four respective choices of V. Divide the shift A minus S between two terms, each averaged over entering first and entering last. The significance term is $(Q-S+A-E)/2$ and the uncertainty term is $(E-S+A-Q)/2$. Define the regional error gap as the error in region 2 less that in region 1.

|Comparison|Compatible|Separated|
|---|---:|---:|
|Initial gap|3.749 ± 0.470|0.870 ± 0.205|
|Gap with q alone|3.946 ± 0.385|0.796 ± 0.155|
|Gap with e alone|0.646 ± 0.344|0.011 ± 0.174|
|Final gap with A|0.522 ± 0.176|−0.102 ± 0.091|
|Gap reduction from q|−0.036 ± 0.314|0.094 ± 0.123|
|Gap reduction from e|3.263 ± 0.321|0.879 ± 0.118|

[Paired estimates](../results/lrg_amplitude_effects.csv). In this particular model most of the reduction is allocated to the reference uncertainty. The test uses catalogue amplitude, angular position, detection significance and weight increments from the test region. Replacing the catalogue amplitude by an unrelated measurement or moving outside the ACT detections would be different tests.

## Verification and reproduction

From [Z148 inputs](lrg_forecast.md#reproduction) use the [monitored environment](../research/storage.md).

~~~bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 128 -- bash scripts/reproduce.sh \
    lrg_amplitude lrg_amplitude_figures
~~~

[Tests](../results/lrg_amplitude_test.csv) · [Covariance](../results/lrg_amplitude_cov.csv) · [Coverage](../results/lrg_amplitude_coverage.csv) · [Synthetic cases](../tests/test_lrg_amplitude.py). The 19,999 paired resamples in the two RA regions preserve all bins on the primary grid with 112 and 134 cells. The two 24° grids lose 6 and 7 draws. Critical values for the step and precision families are 2.774 and 2.766. The survey has already informed the choice of calibration. These intervals quantify variation under spatial resampling on this footprint.
