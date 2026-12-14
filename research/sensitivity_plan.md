# Z37 · Could homogeneous incompleteness account for the excess?

**14 December 2026 · Exploratory follow-up to [Z35](../reports/member_thinning.md) and [Z36](inverse_plan.md).** Prior analyses give the observed moments and their response to further thinning. We have not yet evaluated a continuum of inverse corrections on the observed catalog. The ordinary-y three-point measurement exceeds its prediction by the common additive profile model. Test the sensitivity of this gap to one particular kind of missing population.

## A deliberately restrictive experiment

Suppose the observed sources were a uniform independent Bernoulli draw with probability p from a larger parent. The actual DESI selection is known to be more complicated. Study the estimating equations of Z36 *as if* this were the loss mechanism. Keep the observed angular mask, reference catalogs, eligible areas, geographic training sets, radial selection and optical normalization fixed. Give hypothetical parent galaxies p times the observed optical weight scale to keep the density contrast normalized in expectation. In the map model use the parent count maps multiplied by p. Fitting a free profile absorbs this common scale.

Write $t=1-p$ and let G, D, b, K and E denote the **observed** matrices in [the profile study](../reports/member_thinning_method.md). Within these conventions the corrected estimating equations give

$$
P(t)=\sum_g (K_g-tE_g)(G^{(g)}-tD^{(g)})^{-1} b^{(g)} .
$$

G and D are Gram matrices in training regions. E combines the two repeated real identities with the random-sky mean subtracted. The measurement O is unchanged under the stipulated weighting because both real endpoints must be distinct. Ask whether $O-P(t)$ can vanish. There is no inference here of p from DESI. These are plug-in corrections to the moments, with all the limitations of a fitted inverse.

## Numerical scope

1. Analyze the primary common count model with 60′ support and the two y fields. The principal sensitivity range is $.5\leq p\leq 1$, reaching the thinning rate of the earlier experiment. Keep the periodic 24° training exclusion, main footprint and broad signed optical statistic. Repeat the count model with 3.7′ support, weighted and joint profiles and a larger geographic separation. Use the strict, cluster-excluded and redshift selections for stress tests. Report signed predictions and the change relative to no correction. Do not add extra source marks estimated from the observed density in the principal analysis, since their values would also change with selection.
2. Determine the stability interval for the entire set of remote fits, using the largest generalized eigenvalue of D against G. Report the loss of positive definiteness and the upper limit from also including the measured sky field in the training Gram. Neither is a population bound on the true missing fraction. Also examine an extended domain where all training systems remain positive with a generalized eigenvalue floor of .10 relative to their original Grams. This choice allows up to tenfold directional amplification in the inverse. Also give a numerical stress test at a floor of .01. Cap either extension at t = .999999. Never evaluate a fit across a pole. Report if the main interval is unavailable. Show explicitly why merely requiring a finite inverse might be insufficient.
3. Use the spectral expansion to bound continuous extrema of the **measured** response. Check with direct geographically weighted fits and analytic geographic derivatives. Test on independent toy systems, including cancellations, an interior extremum and an unstable matrix. Report numerical tolerances and unresolved cases. Include the effect on held-out pixel prediction or the associated change in profile amplitudes as a secondary diagnostic.

## Error assessment

For the main model and both primary y products, compute geographic standard errors for the gap and the change relative to the original fit. Use 11 prechosen values $p=1,.95,\ldots,.5$. At the 6° resolution use marginal t intervals and two-sided simultaneous intervals covering both products and all grid values of the gap, with a Bonferroni calculation and a correlated Gaussian multiplier comparison. Repeat over coarser partitions. Treat changes at $p=.5$ as secondary paired contrasts. The continuous numerical envelope concerns the fixed empirical moments. Geographic inference on the grid is a separate question.

Recompute the geographic fits under deletion and the area bootstrap, checking the minimum gap over the whole interval. Record failed resamples. Report conservative bounds on numerical optimization uncertainty and the empirical frequencies of a crossing. These are sensitivity tests for a nonlinear maximum at a possibly nonunique location. They cannot supply an exact confidence set for a parent model. Include effects of uncertain training, shared sky and covariance between measured and predicted contributions. Only the same observed survey and the same hypotheses are at issue. No independent map validation is implied.

No additional downloads. Reuse area summaries and the [existing interlocks](storage.md). Retain unsuccessful directions and all earlier tests.
