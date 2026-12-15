# Opposite regional errors cancel in the prediction of the ACT alignment response

15 December 2026 · Z148 · [Protocol](../research/lrg_forecast_plan.md) 2a6556b · [Estimator](../src/actx/lrg_forecast.py) 95abbbb · [Figure source](../src/actx/lrg_forecast_figures.py) 3090d77

**The pooled prediction captures 101.5% of the response at separated redshifts. In the two disjoint test regions it captures 130.1% and 67.8%.** Compatible redshifts also give a large overprediction in region 1 and underprediction in region 2. Adding angle from the cluster centre raises the forecast in both regions and both redshift groups. The forecast of the compatible contribution passes a 20% pooled precision test on the primary grid only with limited stability. The corresponding prediction at separated redshifts fails.

![Actual and predicted changes by region, steps, errors and ratios with opposite signs](../figures/lrg_forecast.png)

[Vector figure](../figures/lrg_forecast.pdf). In a–b the square uses both radius and detection significance. Bars give 1.96 paired bootstrap errors. In c–d squares are compatible and circles separated. Panel c has joint 95% limits over eight terms. Panel d shows pointwise 95% Fieller intervals with the precision goal shaded. The pre-specified joint test of precision uses separate linear margins.

## What information crosses the sky split

Use the [Z147 angular sample](lrg_orbit.md) with at least eight valid directions. The first region has 112 spatial cells with centre RA from 90° inclusive to 270° exclusive. The second has 134 cells in the complement. The conservative separation bound from the [angular cell geometry](radio_transport.md) is 28.929°. There are no common ACT cluster IDs. Both regions were part of earlier analyses.

|Region|LRGs|Randoms|Compatible sites G / R|Separated sites G / R|
|---|---:|---:|---:|---:|
|1|632,643|3,684,890|2,077 / 864|1,665 / 9,326|
|2|496,772|3,698,641|930 / 531|702 / 5,652|

Use the opposite region's unweighted **random** means on circles around the clusters, separately for compatible pairs and each order of the separated pairs. A constant uses one mean per class. The radius model uses six equal-area bins within 2.1′. The significance model splits each bin at [ACT fixed_SNR](https://arxiv.org/html/2507.21459v3) of six. The smallest training count is 25. [Sample and bin counts](../results/lrg_forecast_support.csv).

In each test region apply those means to the actual completeness increments at each LRG and random event. Compare to the corresponding sum on the original directions. The target region supplies the angular and redshift distribution, its weights and, for the final model, a property measured from related microwave data. The forecast fit sees none of the target aperture values. Sum each population's numerators over both regions before dividing by its own total population, then subtract the random term. Thus the pooled estimates need not equal a single weighted average of the two regional differences.

## More accurate in the aggregate

All changes below are in $10^{-9}$ in y. Errors are observed minus predicted. Point estimates use the same population normalization at every step.

|Order|Region|Measured|Constant|Radius|Radius and significance|Final error ± SE|
|---|---|---:|---:|---:|---:|---:|
|Compatible|1|4.290|3.373|4.853|5.509|−1.219 ± 0.253|
|Compatible|2|6.697|2.642|3.926|4.167|+2.530 ± 0.364|
|Compatible|Pooled|5.350|3.050|4.445|4.918|+0.431 ± 0.212|
|Separated|1|1.350|1.196|1.586|1.755|−0.406 ± 0.126|
|Separated|2|1.442|0.733|0.975|0.977|+0.465 ± 0.155|
|Separated|Pooled|1.386|0.988|1.311|1.407|−0.021 ± 0.097|

[All components](../results/lrg_forecast_effects.csv). The errors at LRGs alone are −1.204 and +2.522 for compatible systems and −0.365 and +0.480 for separated systems. All four corresponding random errors have magnitude at most 0.041. [Ratios](../results/lrg_forecast_ratios.csv) for compatible redshifts with both predictors are 128.4% [117.0%, 141.1%] and 62.2% [57.2%, 68.1%]. For separated redshifts they are 130.1% [112.6%, 150.6%] and 67.8% [56.0%, 84.2%]. These intervals are pointwise.

|Pooled comparison|Compatible|Separated|
|---|---:|---:|
|Add radius|1.394 [1.050, 1.738]|0.323 [0.184, 0.462]|
|Add significance|0.474 [0.157, 0.790]|0.096 [−0.083, 0.275]|
|Radius error|0.905 [0.277, 1.533]|0.075 [−0.211, 0.361]|
|Final error|0.431 [−0.146, 1.009]|−0.021 [−0.285, 0.243]|

[Tests](../results/lrg_forecast_test.csv) · [Covariances](../results/lrg_forecast_cov.csv). The joint critical value is 2.730 for the eight contrasts. The two radius increments and the compatible significance increment have positive lower limits in every spatial configuration. The compatible radius error does so on four of seven grids.

For a forecast S and observation D the precision margins are $S-0.8D$ and $1.2D-S$. With the separate four-way critical value of 2.435 the compatible margins are 0.639 [0.178, 1.099] and 1.501 [0.880, 2.123]. Both pass on the primary grid, both together on just three grids. At separated redshifts we obtain 0.298 [0.072, 0.525] and 0.256 [−0.017, 0.529]. The second fails on every grid. The opposite regional errors further limit the value of a pooled precision statement.

## Reproduction

Use [the existing angular measurements](lrg_orbit.md#reproduction) and [Windows host guard](../research/storage.md). Resample 19,999 times within the two regions and refit both directions on every draw. The two 24° grids lose 9 and 5 draws for missing bins. All other grids keep every draw. [Support in resampling](../results/lrg_forecast_coverage.csv).

~~~bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 128 -- bash scripts/reproduce.sh \
    lrg_forecast lrg_forecast_figures
~~~

A separate individual-site calculation agrees with the regional forecasts within $2.7\times10^{-18}$ in file units. The pooled observed responses match Z147. [Tests](../tests/test_lrg_forecast.py) include asymmetric populations, changed held-out fields, loss of support and precision margins. Multiply y values in the CSV files by 1,000. This test motivates comparing the amplitude associated with a given significance across the two selected samples.
