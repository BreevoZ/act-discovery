# Where does the matched y and lensing difference come from?

14 December 2026 · Z137 · [Regional design](../research/tail_regions_plan.md) d757736 · [Estimator](../src/actx/tail_regions.py) bfcce7b · [Calibration plan](../research/tail_signs_plan.md) 7ca8fd7 · [Signed perturbations](../src/actx/tail_signs.py) de225d8

The [failure of a common response shape](tail_shape.md) is visible in the South Galactic Cap catalogue by itself. In the North Galactic Cap catalogue the two increments are close to proportional, with large uncertainty. **The direct comparison of the four increments across caps is inconclusive.** It is possible to measure the discrepancy precisely within one region yet lack precision to establish that it differs from the other region.

![Changes by field and right ascension at common depth shares, block influence and false rejection in simulations with proportional inputs](../figures/tail_regions.png)

[Vector figure](../figures/tail_regions.pdf) · [Code](../src/actx/tail_regions_figures.py) 5d0dc7f. Panels a and b use simultaneous 95% intervals for each row's six changes and second differences. In c the line gives the range of test statistics omitting one block at a time at fixed covariance. The red marker gives the unadjusted bootstrap threshold. Panel d shows rejection in synthetic data using the fitted means, observed residual magnitudes and independent random signs. Bars show 1.96 Monte Carlo errors.

## Comparing the regions

Use the original A sample on ACT lensing sky, retaining common strata with C=1,2,3. Middle RA, containing 180°, and outer RA, containing 0°, coincide with the north and south Galactic cap catalogues, respectively. A pooled shape rejection could arise if both regions have proportional increments individually, but with different slopes and different distributions over C. This exercise follows inspection of the regional estimates.

[Support](../results/tail_regions_support.csv). The original harmonic triplet weight shares at NTILE 1, 2 and ≥3 are 50.45%, 29.94%, 19.61% in middle RA and 67.90%, 27.21%, 4.88% in outer RA. Use the harmonic mean of regional masses for each tile class, normalized over the three classes, to impose common fractions of 58.02%, 30.92% and 11.06%. Redshift and local tile fraction remain controlled inside strata. Their distributions across regions can still differ.

|Region and weights|y from 1 to 2|y from 2 to 3|K from 1 to 2|K from 2 to 3|
|---|---:|---:|---:|---:|
|Middle, original|25.12|44.85|1.371|2.272|
|Outer, original|2.62|92.03|3.735|−0.404|
|Middle, matched|25.08 ± 11.93|42.51 ± 22.90|1.624 ± 0.827|2.349 ± 1.588|
|Outer, matched|0.94 ± 12.46|101.57 ± 15.98|4.005 ± 0.664|−0.663 ± 1.087|

[Estimates](../results/tail_regions_increments.csv) · [Covariances](../results/tail_regions_covariance.csv). Native compensated y at 2.1′ is in $10^{-9}$. Filtered ACT MV convergence K less controls is in $10^{-3}$. With matched coverage the outer-minus-middle difference in second differences is +83.20 ± 37.75 in y and −5.392 ± 2.527 in K. Their simultaneous intervals in the six-component family include zero.

## Six comparisons

For each region ask whether the four increments can arise from two collinear vectors, using the [projected test](tail_shape.md#testing-proportionality-without-a-denominator). Separately, for the four differences across regions use a joint quadratic form with four degrees of freedom under equality. Repeat after matching. Apply Holm adjustment to these six tests, then repeat the adjustment separately for the bootstrap diagnostic using the full quadratic form in the four measured components. Each draw resamples the two regions independently, pairs all data products and recomputes the coverage fractions.

|Test|Statistic|Adjusted asymptotic p or bound|Adjusted bootstrap|
|---|---:|---:|---:|
|Middle, original|0.003|1|1|
|Outer, original|21.05|0.000134|0.0040|
|Equality, original|7.97|0.278|0.284|
|Middle, matched|0.012|1|1|
|Outer, matched|25.69|0.000016|0.0003|
|Equality, matched|9.20|0.225|0.229|

[Results](../results/tail_regions_test.csv). Under the fitted resampling model the outer response alone suffices to reject a pure mixture explanation. The matched outer bootstrap value is at the Monte Carlo floor after adjustment, with zero exceedances in 19,999 draws. The smallest adjusted asymptotic p for equality on any of the seven grids is 0.067. The large outer statistic survives all 6° cell deletions at fixed covariance. On the shifted 24° grid the Holm-adjusted bootstrap values for outer RA are 0.183 and 0.146. All other grids give both below 0.027. [Draw counts](../results/tail_regions_coverage.csv) record one missing common tile share on each of the unshifted 18° and 24° grids, six on shifted 24°, none elsewhere.

[Secondary tests](../results/tail_regions_secondary.csv). At equal overall regional weight after matching, the shape statistic falls to 8.96 with an asymptotic bound of 0.011 and a full bootstrap result of 0.063. The original weighting gives 15.63 with this independent draw sequence. Within the outer region the sign pattern persists at NTILE 1 and 2 but the full bootstrap results are 0.067 and 0.101. These checks have limited precision.

## Calibration at observed block sizes

[Sign experiments](../results/tail_signs.csv) take each region's original, unadjusted mass per contributing block, denoted $w_i$ and normalized to one, and centered weighted increments $s_i$. Compute the closest pair of proportional vectors in the metric of the block covariance. Perturb this fitted mean by $\sum_i e_i s_i$, with one independent symmetric sign per block. Recenter and reestimate the covariance in every experiment. Repeat with $s_i/\sqrt{1-w_i}$, with zero means and with the observed means. Use 19,999 draws per setting. A 0.5° grid including the fitted orientation gives an upper bound on the continuous rejection rate. The reference test uses the chi-square threshold with two degrees of freedom.

At 6° the null rejection fractions are 1.64% in middle RA (62 contributing cells) and 1.58% in outer RA (102). At shifted 24° the latter rises to 5.07% for only 11 blocks. The former reaches 6.23% for seven blocks, or 9.36% after the leverage correction. Random draws with seven signs can revisit at most 128 configurations. These conditional simulations probe the influence of block sizes under symmetry. They omit coherent disturbances larger than the sampled regions and do not calibrate the entire survey.

## Reproduction

Use the [Z136 compact summary](tail_shape.md#reproduction), the existing Conda environment and [both Windows readers](../research/storage.md).

~~~bash
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh \
    tail_regions tail_signs tail_regions_figures
~~~

[Mixture tests](../tests/test_tail_regions.py) include a case where separate proportionalities give a nonproportional mixture. An incorrect threshold in the artificial depth example was replaced with its exact contrast before computing the measurements. [Calibration tests](../tests/test_tail_signs.py) compare covariance updates with direct recentering. All nine outputs replayed byte for byte. The offline suite passed 1,717 tests.
