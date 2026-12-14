# Z64 · Beyond a linear response to source counts

14 December 2026 after fc2217d, before inspecting the count–field products of [Z63](radio_uniform_plan.md). We already know the raw survival changes on both skies. [Banerjee & Abel](https://arxiv.org/abs/2210.05140) connect neighbor and field statistics to all orders of point–field correlations. [Fabbian et al.](https://arxiv.org/abs/2011.08841) give an example of a different selection bias in masked CMB power spectra. Here ask whether conventional count–field covariance predicts a specific conditional stack, and measure its departures using the same cuts.

For a uniformly sampled eligible direction let N count entries in the tested region and F be the ACT aperture value. If each entry independently triggers a veto with probability t, the conditional survival weight is W(t) = (1−t)^N. Consider the ratio of the population sums, Δ(t) = E[W(t) F]/E[W(t)] − E[F]. This is the response in an ensemble sampling a position and thinned catalog together. It is not the expected ratio of a finite experiment that reuses a particular thinned catalog for all sky positions. Use the Z63 finite quadrature averages within each stratum, then area-weight as there.

Under a spatially homogeneous marked Poisson model with additive map contributions from the counted entries and a background whose mean is independent of N, Δ(t) = −t Cov(N,F) exactly. This follows from exponential reweighting of a Poisson count with conditional mean field affine in N. At t = 0 the first derivative is −Cov(N,F) even without that model. Denote a_k = E[choose(N,k)] and b_k = Cov(choose(N,k),F). For k ≥ 1 the ordinary Taylor coefficient is

    c_k = (−1)^k b_k − Σ_{j=1}^{k−1} (−1)^j a_j c_{k−j}.

Estimate c₁ through c₄ and compare the partial sums to the exact conditional mean at t = 0.25, 0.50, 0.75 and 1. Sum only after forming the within-stratum ratios. No assumption of convergence at t = 1. The field need not be due to the counted sources. Neighbors, radio components of one physical system, beam response, source masks, gradients and cluster or dust emission can all contribute.

## Planned checks

* At t = 1 in standard y at 2.1′, test Δ − c₁ against zero for D and A in each of south and north. Use 19,999 bootstrap samples, 99,999 two-sided sky sign flips and Holm for these four tests together. Use the same geographic cells, larger groupings and two scrambles as in Z63. The question concerns the linear count model, conditional on these catalog and map choices. A change with t is a reweighting of the same underlying sample.
* Inspect the joint veto. The union count is the sum of disjoint disk and ring counts, so c₁ is exactly additive. Compare this with additivity of the actual changes and of the nonlinear terms. Compare other radii, the other ACT products, the two independent quadrature scrambles and geographic depth bands. Inspect the contributions associated with counts of zero, one, two and more. No additional survey transfers.
* Test the formula on known Poisson, compound Poisson and independent foreground examples and compare to direct enumeration on a ring with explicit independent thinning. Check the exact algebra of the measured first term against the zero-count conditional mean. Treat this as an internal consistency and model test. Do not attribute the residual solely to clustering or treat a truncated series on the same data as an independent prediction.

## Distinguishing count variance and a nonlinear conditional mean

A more general null is E[F | N] = α + βN for any count distribution, β = Cov(N,F)/Var(N). It gives Δ(1) = c₁ E[N]/Var(N). Test whether this dispersion adjustment suffices, reporting this second four-test family separately. Restrict comparisons involving β to strata with positive variance and both zero and one occurrences in each scramble. Check the change in support. Also report the excess at N = 2 over linear extrapolation from counts 0 and 1. This restriction and the second family were added before any count products were evaluated for inference. Some estimates, especially those conditional on two hits at small radii, may be noisy. For the primary tests always retain Z63 support.

The correction can be generated mechanically by treating widely separated radio components as one source, by correlated emission, or by averaging over gradients within a geographic cell. Where useful, evaluate later with a catalog grouping check and controlled injections. An empirical improvement in the linear approximation does not identify which mechanism applies.
