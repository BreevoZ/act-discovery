# Z122 · A power comparison robust to angular band uncertainty

14 December 2026 after [Z118](../reports/act_filter_band.md), [Z119](../reports/act_filter_alias.md) and the [first methods draft](../reports/act_filter_paper.pdf) at 7744619. The shape of the high-multipole transfer can reverse the apparent gain of an estimator that preserves both a Gaussian and its derivative. Can we bound this loss for an entire class of signal profiles at **each** realized offset, while still improving on the local 2.1′ aperture?

## Family and guard

Use the [Z117 sample, mask correction, dual coefficients, local slope and weighting](act_filter_plan.md). If $A$ is the normalized 2.1′ disk minus ring and $X_j$ are the five dual coefficients, define
$$
h=(X_0+d X_1-A, X_2,X_3,X_4),\qquad F=A+h^\top c.
$$
With common c per region, map and training set, both F and A reject a constant, return one for the nominal centered 1.6′ Gaussian, and return d for its fixed-flux log width derivative. The old aperture is feasible. Also fit a free c with none of the new inequalities.

Restrict the additional radial transfer multiplying the nominal Gaussian to be nonincreasing, between zero and one, one through $0.8 L_*$ and zero beyond $1.1 L_*$. Use 17,000 for standard y and tSZ-deprojected temperature, 11,000 for single CIB removal and 4,000 for the triple product, informed by [strip spectra](../reports/act_filter_band.md#what-angular-scales-are-present). These are assumed families. The true response to a radio foreground may even contain negative lobes in multipole space.

Each allowed transfer is a nonnegative mixture of sharp edges L in the interval, up to irrelevant endpoint choices. Test each $B_{L,1}$ defined in [Z118](act_filter_band_plan.md). Require $A(B_{L,1})>0$ and
$$
|h(B_{L,1})^\top c|\le 0.05 A(B_{L,1})
$$
simultaneously for every edge and every native layout in the area including training and evaluation. This implies the same relative bound for mixtures by linearity even with varying position and nonnegative source amplitude. The guarantee concerns the response ratio to a centered injected signal. The absolute aperture response can change across the same family.

## Computation

Use geometry only for these inequalities, shared across folds and retained after each deletion. Approximate each response in scaled cutoff by piecewise polynomials on Chebyshev nodes. Constrain Bernstein coefficients of the two linear inequalities with a safety allowance, using positivity and the partition of unity. Bound interpolation error using the normal characteristic function for the Gaussian and the azimuthal integral for the Bessel factor. Check direct high-order quadrature, floating-point sensitivity, constraint residuals and optimality of the finite optimization. Keep any shrinkage needed to attain the 5% target explicit. Use mean square on 24′ references as the convex objective, with a cross-fitted comparison on the 12′ positions. No central source measurements.

Robust response constraints are established in [minimum variance beamforming](https://www.web.stanford.edu/~boyd/papers/rmvb.html), with astronomical template constraints in [Erler et al.](https://arxiv.org/abs/1809.06446) and polynomial bounds in [Allen & Kirby](https://arxiv.org/abs/2104.11819). Investigate the combination with the actual sampled aperture reference and an angular cutoff distribution. Do not assume priority.

## Decision rule

Let R be the held-out mean square of F divided by that of A. The main comparison is $R/0.95^2$, an upper bound on the power ratio calibrated by each filter's mean response to the **same** allowed population. Require all four outer upper limits below one on y and T in the north and south. Use the [seven spatial deletion grids, log ratio, refitting and Student tail 0.00625](act_filter_plan.md). Give the single and triple products as diagnostics. Examine variation by fold, the cost relative to the free fit, accuracy for sharp and tapered transfer, consequences of curvature near cancellation and failures outside the class including width changes. Keep the difference between individual-site mean square and uncertainty of a sky average explicit. All tests are conditional follow-ups on familiar sky.

Use the existing signed native coefficient checkpoint, only in-memory geometry and bounded numerical checks in the [guarded Conda environment](storage.md). No new astronomical downloads.
