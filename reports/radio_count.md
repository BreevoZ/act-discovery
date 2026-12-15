# How far can a count covariance predict a radio cut?

14 December 2026 · Z64 · [Initial protocol](../research/radio_count_plan.md) at 2a6f312 · [Galaxy stress test](../research/radio_count_targets_plan.md) at a9b88d5 · [Derivation and reproduction](radio_uniform_method.md)

Let F be compensated ACT y at radius 2.1′ and N the number of radio catalog entries in a chosen region. The shift Δ is the mean of F conditional on N = 0 less the mean before applying the veto. A simple approximation is **Δ ≈ −Cov(N,F)**. The measured discrepancies for this approximation have magnitude below 0.2 × 10⁻⁹ in each of four planned comparisons on uniform sky. For the combined disk and annulus veto near ACT cluster centers the measured change differs from the approximation by **+15.4 ± 5.4** in the same units. The latter result depends on the rare tail of the count distribution and the strongest microwave peaks.

## What the approximation tests

If each catalog entry independently activates the veto with probability t, the survival probability at an aperture is (1 − t)ᴺ. The slope of the mean of F under this weighting at t = 0 is exactly −Cov(N,F). A homogeneous Poisson count and a mean field linear in that count guarantee this slope holds to t = 1. Correlated radio components, a nonuniform population or correlated backgrounds could invalidate it. We use the same map to calculate the slope and the full change. The comparison tests when higher-order terms matter. Its uncertainty uses their covariance.

All results in this report are in **10⁻⁹** unless otherwise specified. D applies to the disk and A to the surrounding ring of the [Z63 experiment](radio_uniform.md). On uniform sky, evaluate the slope and conditional means within the same area strata and average using initial area weights.

|Catalog and veto|Δ|−Cov(N,F)|Error, measured less linear|95% bootstrap interval on error|
|---|---:|---:|---:|---:|
|SUMSS D|+17.772|+17.905|−0.133 ± 0.114|[−0.359, +0.090]|
|SUMSS A|−11.175|−11.141|−0.034 ± 0.066|[−0.162, +0.097]|
|NVSS D|+26.070|+26.054|+0.016 ± 0.172|[−0.323, +0.358]|
|NVSS A|−18.544|−18.387|−0.156 ± 0.143|[−0.434, +0.120]|

[Paired tests](../results/radio_count_test.csv), [larger cells](../results/radio_count_coarse.csv), [scrambles and depth](../results/radio_count_check.csv). No planned comparison rejects the count approximation after Holm correction. The [mean ratio of count variance to mean](../results/radio_count_distribution.csv) varies from 0.998 to 1.015 for these four cuts. Dividing by this ratio within each stratum gives a prediction exact under an affine conditional field mean for any distribution of counts. The [adjusted errors](../results/radio_count_adjusted.csv) are also consistent with zero. Near-agreement does not establish Poisson statistics.

![Conditional response and model errors](../figures/radio_count.png)

Panel a compares the direct conditional response of the two surveys (points) with the forecast from the slope at zero (lines). Panel b compares two approximations at full strength. Panels c and d use cluster neighborhoods. Bars are 1.96 spatial errors.

The small errors are not simply a result of negligible multiplicity. For example, in the northern disk the change in normalization contributes +5.51 ± 0.12 to the linear error. Extra counts above one contribute −5.49 ± 0.23. The cancellation is visible in the [series and decomposition table](../results/radio_count_series.csv). The first-order term for the union is exactly the sum for D and A. The measured union changes differ from that sum by −0.07 ± 0.11 south and −0.20 ± 0.23 north. Other scales need separate checks, including the northern disk at 1.2′ with an uncorrected error of +0.145 ± 0.064.

## When the approximation fails

The [cluster stress test](../src/actx/radio_count_targets.py) uses 76,631 clear [Z60 galaxy anchors](radio_aperture.md) within 10′ of an ACT cluster. Use all anchors equally, regardless of their companion's redshift. Pool positions across the footprint. Group resampling by geographic cells of the cluster centers.

|Inside 10′|Measured change|Count approximation|Error|Holm p|
|---|---:|---:|---:|---:|
|D|−81.8 ± 7.3|−88.9 ± 7.5|+7.1 ± 3.2|0.067|
|A|−22.7 ± 4.5|−25.2 ± 4.5|+2.6 ± 1.6|0.195|
|Union|−98.8 ± 8.8|−114.2 ± 9.0|+15.4 ± 5.4|0.014|
|Union less D and A|+5.7 ± 3.4|0 by identity|+5.7 ± 3.4|0.195|

Only the union error passes the four-comparison test. The [95% bootstrap interval](../results/radio_count_peak_test.csv) is +4.7 to +25.8. All six [larger cell arrangements](../results/radio_count_peak_coarse.csv) also give positive intervals. The second-order estimate changes by +20.6 ± 6.7 and overshoots, leaving −5.3 ± 3.0. Dispersion adjustment leaves +11.1 ± 4.9. For 68,674 anchors retained after requiring sufficient local support, the linear error estimated within sky cells is +15.9 ± 5.8. Outside ACT neighborhoods, 968,295 eligible anchors yield a pooled union error of −0.39 ± 0.64. [All galaxy comparisons](../results/radio_count_galaxy.csv).

## Which positions matter?

* Of 76,631 anchors, 47,194, 22,569 and 5,652 have [zero, one and two detections](../results/radio_count_state.csv) within √2 × 2.1′. Their mean F is +76, +261 and +481. The remaining 1,216 anchors have three or more. Using the centered [exact partition](../results/radio_count_partition.csv), the last group contributes +24.4 ± 4.0 to the +15.4 error. Its subset of 267 anchors within 2.1′ of a cluster center contributes +32.1 ± 4.2. Contributions elsewhere cancel part of this. The partition depends on the stated centering and is descriptive.
* Removing any single cluster from 4,115 centers leaves the total error between +13.3 and +16.4. Omitting anchors of centers with ACT fixed-filter signal-to-noise above 12 gives +3.3 ± 4.5. Keeping only N ≤ 3 gives +4.5 ± 4.5. Further restricting to N ≤ 2 gives −8.1 ± 3.6. Count truncation directly changes the relation being tested. These results demonstrate sensitivity to the tail. They cannot show that the excluded sources are spurious. [Sensitivity checks](../results/radio_count_sensitivity.csv).
* Using [the angular control](radio_cluster.md) on 75,092 of these anchors, the joint error is +15.8 ± 5.5, of which +11.1 ± 5.1 remains for the azimuthally averaged map at fixed radius and +4.8 ± 2.3 for its residual. Eastern and western total errors on all original anchors are +9.5 ± 7.9 and +20.3 ± 7.5. The precision in the east alone is insufficient for a strong claim.

For routine estimation where the actual catalog and map are available, the direct conditional measurement remains simple. The count approximation explains why the geometry of the veto and the radio–map cross-correlation can set a substantial offset even at unselected positions. Its breakdown warns against extrapolating that explanation into a peak-selected sample without an explicit multiplicity check. The results concern galaxy positions near selected microwave peaks. They do not identify a new physical source population.
