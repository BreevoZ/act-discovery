# Z119 extensions · Mean correction and actual off-source power

14 December 2026 after 9be8068. The [first-order model](act_filter_alias_plan.md) predicts the modeled row oscillation within 0.04% of the technical grid values for both triple tests. Its mean response is too large by about 0.00082 in both areas. The real background power as a function of subpixel phase has yet to be measured here.

## Conditioning and the mean of the solve

Study the second-order correction from the product of perturbations in G with the linearized fitted coefficients. Compare the leading reciprocal row and column harmonics to the exact numerical correction. Measure the range of spacings over which the first-order calculation works. Keep the same angular profile. Check the ACT row and column phases and a square grid for comparison. Track loss of positive definiteness and ill conditioning rather than silently discarding trials. These are diagnostic extensions.

## Does the predicted geometry matter on the released map?

On the actual [Z117 positions](../reports/act_filter.md), including real sky fluctuations, regress held-out squared response on the sine and cosine of the subpixel row phase at the first two harmonics with an intercept. Include the corresponding two column harmonics. Normalize by average held-out power. Use equal weights within an anchor and equal anchor weights. Refit the original filters and regressions in all spatial deletions. The two primary tests are the **second row cosine** in the fitted triple product, one in each area. A leading sinusoidal response of a filter on smooth inputs can give a positive second harmonic in variance through its square. Require positive lower spatial limits at 0.0125 per tail on the seven grids. The profile used for the phase prediction need not represent the sky background. Retain zero or negative effects, and compare actual phase variation with that in the normalized reference aperture, standard y, temperature and single CIB removal.

Additional checks include the phase distribution of the coordinates, subtracting per-fold means, shifting the reference distance to 24′ and requiring stronger mask clearance. If practical compare the same sky at shifted sampling phases on the smooth product using validated interpolation and synthetic modes. No use of new radio-center outcomes. No additional input files. Use the [Windows guard](storage.md).
