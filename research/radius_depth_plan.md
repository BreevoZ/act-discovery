# Z30c · Balance the distances along the line of sight

13 December 2026. Exploratory after [the b analysis](radius_balance_plan.md), measured through 0f3db4a. Count matching reduced the broad excess between galaxies and synthetics. Galaxy centers still have smaller mean absolute line-of-sight separation by .54 to .65 pooled SD and smaller catalog weight by .19 SD. A different distribution of line-of-sight offsets is expected at real structures. The comparison concerns robustness of a descriptive association. It cannot identify a causal effect of the center.

## Matching designs

Use exactly the same inputs and the ten earlier designs as reference. Three additional comparisons use [overlap weighting](https://arxiv.org/abs/1404.1785) with continuous covariates. Fit a separate unpenalized logistic model to the real center indicator in each native area with either an area intercept or a separate intercept per environment stratum. Drop disjoint strata. With fitted probability p the weights are 1 − p for galaxies, p for synthetic centers. The finite fitted score equations require equal weight in each stratum and equal weighted totals of every included variable within each area.

1. **Depth alone** uses the area intercept and the three means of absolute line-of-sight separation divided by 24 (v). This tests what happens in the absence of count matching.
2. **Environment plus depth** adds the same v terms to the full Z30b environment indicators.
3. **Joint calibration** adds the three projected means (u), the square of centered mean u at 8, center z, central count, inner and two layer counts, center and mean inner neighbor weights, and an NTILE ≥3 indicator to the second model. Also include the squares of the centered v means. Count differences inside saturated count bins could lead to one-sided support. Use the finite overlap limit, discarding numerically negligible weights on both sides below $10^{-12}$ after checking the fitted score. Document lost areas or failures if finite precision prevents meeting balance.

Ignore directions constant within strata or redundant in the design. Work in centered coordinates. Solve each Newton step with a weighted stratum projection and check against a dense logistic fit in simulations. Verify final per-area mean gaps in the included variables to $10^{-6}$ and the stratum weight equality. Require ≥120 contributing positions on both sides. Retain per-area rank, effective sizes and score residuals. Refit the joint controls per side as before, without changing either map coverage or the optical definition. Check the previous environment overlap estimates against Z30b before using extensions.

## Estimands

Compare the mean alignment between populations in the two y maps with both radial filters. The primary exploratory comparison is the paired difference under joint calibration, plus its change relative to environment only on common areas. Use the two-sided regional t and Holm across eight, with the usual geographical checks. Also estimate the difference divided by the mean of both responses, retaining the full Fieller sets at 95% and with Bonferroni simultaneous coverage over the six joint-calibration ratios (two maps and redshift-compatible cluster counts by two filters). This signed normalization quantifies precision without deciding an equivalence margin from the result. Retain the control fields. A passing check cannot guarantee equality in unmeasured properties or joint distributions.

Use the existing guarded project prefix and local files. Keep only reusable contributions by area. No new data, sky products or transfers.
