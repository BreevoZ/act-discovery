# Z25e · Direct neighbor weights, nonlinear environment and normalization

The paired pooled versus area-adjusted X change motivates a closer check on what survives without the projections used in the motion score. This is a study of possible mechanisms in explored maps. Use original universes of galaxy labels and no new surveys.

## From graph labels back to individual neighbors

For center i and another galaxy j in a 6° area, let $K_{ij}$ be the original signed kernel *before* either graph correction and before control projection. It uses the same ≥3′ and ≥5 $h^{-1}$ Mpc exclusions. Retain the original fixed σ used for q in each area. Define

$$
S_i=\sum_j K_{ij}/\sigma,\quad
A_i=\sum_j |K_{ij}|/\sigma,\quad
D^0_i=\sum_j K_{ij}^2/\sigma^2,\quad
X^0_i=S_i^2-D^0_i .
$$

In the projected D and X the matrix entries can include information about other galaxy labels, and even redshift pairs removed before the last projection can influence a row. In the direct pair statistic, $D^0$ is simply a positive anisotropic weighted count, and $X^0$ is signed. Objects are still clustered, the normalization is data-derived, and the aperture association can be a consequence of selection. The specific galaxy at the center is the only one from which we measure sky.

Use the exact [Z25](velocity_square_plan.md) controls within each area. Compare the direct against the projected pair using the same area adjustment for the other column. For the direct pair also add S as a linear control. Compare residual variances, correlations, paired slopes in catalog units and per global RMS of the **partial** variable. Check the more demanding model with S and all four predictors, and one replacing projected D and X by their differences from the direct versions. Fit nuisance slopes separately by area and report conditioning. Show separate results with and without 20′ ACT cluster clearance on centers as in [Z25c](square_cluster_plan.md). Include strict and $|q|<3$ sensitivities.

## Which correlations survive finer adjustment?

Use continuous linear splines, with interior knots at empirical percentiles 5, 20, 40, 60, 80 and 95 in each selected area. Include S, then test $D^0$ given $X^0$ and the spline in A, and $X^0$ given splines in both A and $D^0$. Also test projected X given splines in D and A. Include projected D given X and the spline in A. Report the change in information and partial response for the same predictor orientation. A slope conditional on further density tracers can change its physical meaning. A residual association can be produced by nonlinearities, including interactions not in this basis.

For the ordinary center mask and all three surveys, two small apertures and y4 and cib4, put the two spline-adjusted **direct** terms in a two-sided family of 24 using Holm. Keep the corresponding 20′ clearance tests as a separate diagnostic family. Show B, T, B minus T, the low-bandwidth jointly constrained Compton map and the longer apertures descriptively. Use 6° grouped errors and the nine familiar partitions. Examine sign symmetry, drop-one behavior, survey masks and optical rank. Separately report the effect of multiplying each target by σ² or σ before combining areas, and dividing each area's residual to unit dispersion. Convert to a change per global RMS, and compare to the base fit with the covariance of both fitted normalization factors and denominators included. The physical scale of a unit change is unknown. Check synthetic exact recovery, numerically differentiate influences and verify the original estimates. Reject unstable fits and report them without relaxing numerical tolerances.

These measurements should guide the subsequent direct astronomical investigation of angular direction, radial distance and pressure. No bulk archive extraction, holdout use or public science downloads.
