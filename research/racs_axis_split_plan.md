# Z107 · Cross-fitted prediction and subtraction of the local axial pattern

14 December 2026 after [Z106](../reports/racs_tile_axes.md) 836e530. High absolute coherence persists across tile labels. The earlier sample of 12,977 faint objects and its directions have already been examined. The new quantities are predictions from independent reference folds, cross-products with no common reference source, and the loss of a shared injected signal. This is a method experiment on previously explored data.

## Estimator

Use the [Z106](racs_tile_axes_plan.md) 10–15 mJy sample and every unordered pair 0.20° to below 1.20° apart. Denote the spin-2 unit vector of a fitted major axis by y. Assign sources to four random groups using seed 262077 after ordering by source ID. Estimate the local mean at a position for a given group from all sources in it with a Gaussian angular kernel, σ = 1°, truncated at 3σ. Use great-circle parallel transport for the templates and products. Keep estimates only with at least two reference sources. A template used for a pair must use neither endpoint's group.

For an evaluation pair i,j let A and B be distinct remaining groups. Compute the real part of the product of the complex conjugate of (yᵢ − mᵢᴬ) and the transported (yⱼ − mⱼᴮ). Average over both choices of endpoint assignment. When a pair shares an endpoint group, average over all available reference group pairs. Give each supported sky pair equal weight. Denote the mean by R and the raw correlation on identical support by C. Compare with subtracting the **same** reference group at both ends. Ordinary reuse can correlate two errors in the fitted local means. This approach prevents shared-source shot noise in that term. It cannot guarantee that independent sky measurements have independent errors.

## Primary method check

Can the split estimator reduce measured correlation in absolute value by more than 75%? Require positive lower limits on **both** C/4 − R and C/4 + R, with 0.0125 per Student tail, on all seven spatial partitions and tile deletions. Remove all endpoints and calibration data in the omitted group and recompute support. Inspect single-object prediction error, R itself, shape weighting, different angular scales, kernel widths, other seeds and brighter sources. Check the algorithm by direct pair and group enumeration and by synthetic random directions with identical positions and support. Retain any obvious cost of smoothing or instability.

## Falsification

A shared effect, including a genuine astronomical one, is at risk in this operation. Inject known spatially correlated spin fields with varying scales, test the quadratic response on actual positions and compare injection into targets alone to injection into templates too. Do not interpret attenuation as a cosmological null or claim an unbiased sky alignment. Compare independent surveys and examine links to ACT selection separately. [Storage interlocks](storage.md) and local data throughout.
