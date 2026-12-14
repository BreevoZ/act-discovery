# Z35b · Where does the sign change come from?

**14 December 2026, after the first Z35 tables.** The directional tests in [Z35](member_thinning_plan.md) used the full 60′ support. The main change is small and negative in both y products after summing two much larger opposing terms. The exploratory 3.7′ variant gives a positive change. In the full model a known injection confined to the first 1.6′ gives a negative change, even though all its underlying emission is compact. Test whether truncation of the *fitting basis* can reverse this sign at fixed sky. Distinguish lack of support for the true profile from the effect of changing the projected source-density correlations.

## Algebra and tests

Write E for the two repeated-source contributions including mean removal and r for $1/p-1$. Let G, D and b in these expressions include the entire allowed training region for each test cell, and K and E only the test cell itself. For the prediction P, rearrangement gives

$$
P(p)-P(1)=r\sum_g (E_g-K_g G_g^{-1}D_g)(G_g+rD_g)^{-1}b_g.
$$

An exact balance $E_g=K_g G_g^{-1}D_g$ suffices for invariance to p on *any* map. Check this equation numerically and use it to locate angular scales responsible for change. Compare the exact limit as $p\to 0$ to a direct calculation where well conditioned. No physical measurement can be performed in an empty survey.

1. Truncate the fitted annuli at each of the 11 existing boundaries without changing input pixels, sky measurements, optical weights, cells or training masks. Track the half-retention change relative to full retention separately at each support. Base measurements use the two primary y products, with the other maps and samples as checks. Keep whole-area derivatives paired between choices. Study the continuous change in estimation induced by adding the outer templates, including the part due to altered inner coefficients. Quantify the contrast between 3.7′ and 60′ using geographic rebinning, an explicit deletion and actual regional retraining.
2. Repeat on fixed artificial skies. Include the 1.6′ top hat in every design containing it. Then use the response to every top hat at each of the four redshifts and across redshifts with equal amplitude. Nonnegative nonincreasing brightness profiles with this support are nonnegative sums of these generators. For profiles in the fitted span, determine if the sign of the residual can vary across that cone and whether that remains possible when the original measured response is positive. Report bounds with a stated normalization, including the effect of near-zero denominators. Identify examples and their dependence on angular support. Repeat the analysis with alternative mask or survey cases when assessing stability.
3. The support scan is exploratory. Report simultaneous uncertainty over the angular choices and y products alongside marginal errors. Keep the known short/full contrast distinct from a discovery test. Distinguish sampling variation in measured predictions from numerical and randomization errors. Compare repeated actual masks for short and full fits. Do not use the results to assign a physical sign to correction for DESI fiber assignment.

This stage reuses only checked regional summaries.
