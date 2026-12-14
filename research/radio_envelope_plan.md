# Z67b · Full-count bounds under uncertain sky boundaries

14 December 2026 after d61f0c4. In Z67, the four-cell-equivalent projection lost many cells. A 9° shift of the simulated 18° noise pattern invalidated some simultaneous intervals. Use the same cell totals to protect inference on the original component mean against a finite list of plausible partitions. This is a methodological follow-up, informed by those results.

The error allocation is related to [Berger and Boos](https://doi.org/10.1080/01621459.1994.10476836). No priority claim.

## Fix the statistic and project out nuisance parameters

For each radial contrast use count vector m, total counts N, S the vector of cell temperature-difference sums, X = S/m^a, u = m^a and c = m^(1−a). The original estimate u′X/N is identical in all models. In each model let E X = θc and Var X = τ²(I + λ H H′), where H is the cell-by-parent indicator and λ = ρ/(1−ρ). Assume Gaussian errors within that model, with no restriction on covariance between different bin contrasts. The numerator variance is τ²(A+λ B), A = u′u, B = ‖H′u‖².

* Project X onto within-parent deviations orthogonal to both c and u. Its residual sum of squares divided by residual degrees of freedom estimates τ² independently of the numerator. At true λ this supplies a Student interval. Use half the per-pair error budget for a one-sided upper limit on ρ from the Z67 F pivot, and the other half for a two-sided Student interval. Substitute the upper limit in the width. There is no need for independence of the two pivots. Use 0.05/165 per pair. Check the derivation, including rank and high correlation behavior, against dense projections and simulations.
* Primary result takes the widest pair bounds over **all six Z66b grids** with a = 1/2. Also show individual-grid results, a broader family with a ∈ {1/4,1/2,3/4,1} and limits on the original single-grid contrasts. The widest interval contains any correctly specified candidate interval. The protection is conditional on at least one candidate error model being correct per contrast. It does not cover arbitrary spatial covariance.
* Test zero-mean independent, correlated, shifted or broader Gaussian skies and imposed errors outside the family, including skewness. Include injected depth of 1 and 2 μK and assess the cost of coverage. Weak lower limits are allowed. The previous q=4 shape evidence at bright NVSS may weaken. Expect little robust power in SUMSS. Report the results both ways and retain previous measurements.
* Keep local inputs, [disk interlocks](storage.md) and protected samples unchanged. This extension tests model sensitivity. It supplies no independent discovery significance for a radio profile feature.
