# P · Can a common optical index predict both signals?

After O. Its pressure risks and the weaker lensing forecast, individual slopes, the distributions of mass and count, and regional controls have been inspected. These are adaptive tests of a particular predictive restriction. They do not replace the original predictions. [Optical selection and projection forecasts](https://arxiv.org/abs/2312.11789) and [mass variation at fixed optical richness](https://arxiv.org/abs/2012.08629) motivate caution about interpreting one tracer as truth. A scalar optical mass can be inadequate even if a single true halo mass controls the observable physics.

## Common-coefficient test

Use the high-redshift rows and two ACT outcomes of O. Remove an intercept and linear z slope within 0.05-wide redshift bins by i-band availability and a separate constant in the local 2° patches by i-band flag and redshift above 0.9, as in the foreground check. Do **not** control for the individual mass bins. Fit both log₁₀ optical mass and log₁₀ member count simultaneously, with a common pair of slopes across strata for each observable. Use the observed continuous logs, not the rank scores. Equal weights. Test whether a single linear combination of these logs suffices for the two best linear predictions. This restricts the two rows of the 2×2 matrix of partial regression slopes to be proportional. Estimate their full covariance from 6° geographic score sums. Inspect individual confidence sets, the mass and redshift dependence, masking, angular scale and the foreground checks before interpreting.

Let v be a unit vector **perpendicular** to a candidate combination. For each such v compute both projections of the fitted coefficient rows onto v. Compute their squared Mahalanobis distance to zero using the 2×2 projected covariance. Minimize over the circle with antipodal points identified, including directions with vanishing mass or count weight. Compare this minimum with χ² with **two** degrees of freedom. This is conservative asymptotically, because at any true common direction the minimized statistic cannot exceed the one calculated there. Also report the usual one-degree reference as a diagnostic. Never assume both slopes in the denominator are well separated from zero. Verify the geometry and null size in rank-one and rank-zero mocks with correlated noise and examine power against alternatives. Illustrate a failure of the physical interpretation with mock nonlinear maps generated from a single latent scalar and the real optical covariates. A difference of best linear predictors can arise through curvature without two independent physical parameters.

## A finite-population test of opposite ordering

On these same data compare lower mass proxy with larger member count (A) to higher proxy with smaller count (B). Use local area effects as above and adjust for redshift and i-band coverage, without other optical predictors. Use an indicator A and its slope for the A−B contrast. Predefine three cuts after seeing the optical counts.

| contrast | A | B |
|---|---|---|
| adjacent | M<1.4, N≥13 | M≥1.4, N≤12 |
| mass separated | M<1.3, N≥13 | M≥1.6, N≤12 |
| count separated | M<1.4, N≥15 | M≥1.4, N≤10 |

For each contrast test for opposite signs via a conjunction. For each of the two possible orderings take the worse of the two one-sided p-values, then double the smaller of these maxima. Use geographic t tails. Adjust these three p-values and the conservative common-index p-value together with Holm. Neither a significant contrast nor a nonzero determinant would by itself disprove a monotone dependence on a single physical mass. Different distributions of that mass and nonlinear scaling relations can cause either result. Inspect for grossly uneven representation and sparse strata.
