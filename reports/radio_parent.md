# A test for shared sky fluctuations with unequal numbers of radio components

14 December 2026 · Z67 · [Protocol](../research/radio_parent_plan.md) at 17566ad · [Full-count tests and reproduction](radio_envelope.md)

The [thermal-SZ-deprojected temperature profile](radio_shell.md) falls and rises around bright radio components in both surveys. How sensitive is the evidence to neighboring sky cells sharing a common error? The measured profiles do not require a large common error on one 18° partition. But they cannot rule out moderate correlations over all the angular contrasts. When we combine cells using counts alone to allow for an unknown common fraction, **bright NVSS retains evidence for a trough. SUMSS loses too much precision.**

The method is conditional on a geographic partition. Moving the true noise boundaries in simulations exposes a failure. The [follow-up](radio_envelope.md) includes the original component mean, sensitivity to uncertain boundaries and stress tests for correlations that extend across all the chosen partitions.

## What the sky can constrain

Use the 11 temperature bins, same 6° regions and 55 outward differences per sample as in [Z66b](radio_shape.md). For each difference let n denote the cell's number of components and S the paired sum. Assume that X = S/√n has mean θ√n. Within any 18° parent g with k cells, use a Gaussian error with covariance σ²[(1−ρ) I + ρ 11′], with distinct parents independent. Here ρ is the fraction of variance shared by all standardized cells in a parent. It may differ by radial contrast. Geographic assignments use the centers of the original 6° cells.

A direct check is possible because each parent contributes both a mean and internal deviations. A normalized mean (the sum divided by √k) has variance σ²[1+(k−1)ρ]. Orthogonal internal coordinates each have variance σ²(1−ρ). Under this model those two sets are independent. Transform the design vector √n the same way. Estimate its coefficient separately in each set of coordinates. Dividing the two residual mean squares after scaling by the corresponding variance factors gives an F statistic. The residual degrees of freedom equal the dimension of each subspace less the rank of its design. The statistic decreases with ρ, so inversion gives upper limits.

|Sample|Original cells|Parents|Median pointwise upper limit|Median simultaneous upper limit|Contrasts excluding 15%|Contrasts excluding 40%|
|---|---:|---:|---:|---:|---:|---:|
|NVSS <5 mJy|335|60|0.062|0.182|12/55|55/55|
|NVSS ≥50 mJy|326|57|0.079|0.212|9/55|55/55|
|SUMSS ≥50 mJy|106|24|0.145|0.448|0/55|55/55|

The first two limit columns give medians over the contrasts of one-sided 95% limits, with a Bonferroni budget of 0.05/165 for the simultaneous column. Negative formal upper limits are clipped at zero. The last columns use a separate Holm adjustment across all 165 tests for each proposed shared fraction. These procedures can yield different decisions. None rejects ρ = 0 toward positive correlation after adjustment. This is a model-specific statement. The [results by contrast](../results/radio_parent_coherence.csv) include other partitions and noise scalings.

The standardized bright NVSS residuals have empirical skewness between −0.26 and +0.18 across the 55 contrasts. Their root mean square in higher-count cells divided by that in lower-count cells ranges from 0.95 to 1.20. For SUMSS the ranges are −0.35 to +0.51 and 0.83 to 1.14. These are diagnostics using the measured mean. They cannot verify normality, constancy of θ or independence between parents.

## A reduction that removes ρ from the fit

For each eligible parent, choose nonnegative cell weights w of unit Euclidean length summing to √q. The variance of w′X is then σ²[1+(q−1)ρ] for **every** parent. In the main test set q = 4. Only parents with at least four occupied cells qualify. Regress these independent equal-variance projections on the loadings w′√n through the origin. A Student interval with the number of parents minus one degrees of freedom is exact under the working model without knowing ρ. As a separate check use parent signs with the same point estimate. Use the [simultaneous pair budget](radio_shape.md) for both analyses.

The [implementation](../src/actx/spatial_reduction.py) maximizes w′√n for fixed q using counts alone. Sort by decreasing √n and take the candidate active set of size k. Its fixed-sum centroid is the equal vector with entries √q/k. Add the centered loading vector in its own direction scaled to length √(1−q/k). This maximizes the dot product on that sphere by Cauchy–Schwarz. By rearrangement the support is a leading subset. If a negative component appears at the lower end, the constrained maximizer must lie on a face. Drop the last component and repeat. With at least q tied maxima one can use any q of them. [Tests](../tests/test_spatial_reduction.py) compare to constrained optimization and dense projection matrices.

|Paired sample|Parents used|Nonzero component weight|Effective count¹|Depth in μK|Simultaneous interval|
|---|---:|---:|---:|---:|---:|
|Bright NVSS|32|14,812 / 21,114|11,176|2.056|[0.723, 3.097]|
|Bright SUMSS|9|6,289 / 10,171|5,043|1.960|[0, 3.775]|
|Faint NVSS|32|115,159 / 176,605|88,068|0.142|[0, 0.527]|

¹ Reciprocal of squared component weights summed after normalizing to unit total. It measures weight concentration alone. A common mean is required to identify this weighted target with the full-count profile. The total variation distance between the fitted and original weights is 0.415 in bright NVSS and 0.482 in bright SUMSS. [Weights](../results/radio_parent_weights.csv) · [Parent projections](../results/radio_parent_balance.csv) · [Intervals](../results/radio_parent_pairs.csv).

![Coherence limits, coverage and power of the spatial reduction](../figures/radio_parent.png)

All panels except a use the bright NVSS exposure pattern. Dashed lines in a mark 0.15 and 0.40. The projection error bars in c are simultaneous bounds on the largest interior trough. Panel d uses the per-sample false-pair budget of 5/3 percent. [PDF](../figures/radio_parent.pdf).

The [parent sign lower bound](../results/radio_parent_main.csv) for bright NVSS is 0.737 μK. At bright SUMSS the sign bound is uninformative with nine parents. At bright NVSS the Student lower limit is 0.744 after the isolation, cluster and <500 mJy checks, 1.057 at the original positions alone and zero for the controls. Varying q from 1 to 6 over the tested choices or changing the grid retains a positive lower bound there. Changing the cell error scaling for totals from √n to n gives zero. Using the four largest cells equally instead of the optimized weights retains 11,029 components and an effective 10,967. The gain from optimization is small in these data.

## Deliberately breaking the assumptions

[Simulations](../src/actx/radio_parent_calibration.py) use the observed counts and covariance of the ten linearly independent coordinates formed by subtracting the first radial bin from the remaining ten. Those differences are statistically correlated. Generate 4,096 skies per design in three samples and nine models, 110,592 independent realizations in total. Use the same noise under a flat profile and with smooth troughs of depth 1 and 2 μK whose minimum is at 1.25′. The [recorded rates](../results/radio_parent_sim.csv) include binomial uncertainty and the [F check](../results/radio_parent_pivot.csv) uses the first pair.

* With correctly aligned Gaussian errors at 0%, 15%, 40% and 90% shared variance, a flat bright NVSS sky gave a false contrast in 0.59–0.76% of realizations after projection. Treating all 6° cells as independent at 40% gives **55.6%**. With 15% shared variance the projection detected a 2 μK injected trough in 84.9% of bright NVSS skies and only 11.5% for bright SUMSS.
* Keep 40% shared variance and move the simulated parent grid by 9°. Any false contrast rises to 6.25% in the projected bright NVSS test. Use a 24° grid offset by 12° for generation and it rises to **13.1%**. Centered lognormal noise with 15% shared variance gives 4.10%. These tests estimate failure for the deliberately chosen noise models. The rate for a spurious trough under a completely flat profile is much lower because the signs of the errors must also be arranged in a particular order.

[Prior work on unbalanced clusters](https://pmc.ncbi.nlm.nih.gov/articles/PMC5063032/) and [Gaussian model reductions for intraclass correlations](https://pmc.ncbi.nlm.nih.gov/articles/PMC2659342/) provides context. This is an application and validation of a spatial weighting construction. No general optimality beyond the stated constrained problem is implied.
