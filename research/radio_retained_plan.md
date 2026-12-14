# Z120 extension · Finite groups conditioned on retaining an object

14 December 2026 after [the crossed-radius measurement](radio_scales_plan.md) at 0030b65. On common support the standard y difference between the disk-veto shifts at galaxies and references gives aperture P = −9.05 ± 1.72, veto V = −0.78 ± 1.17 and interaction I = −1.70 ± 1.90, in 10⁻⁹. The large difference in interaction measured at galaxies and references individually nearly cancels. A weak residual could reflect selection in small groups. Carry the conditional sampling calculation through before interpreting the paper.

## Conditional null

Each arm in every matched stratum has at least one object surviving the largest joint veto U. Even if its n locations were independent draws from the same sky population as the reference positions, this can change the expected shift. An arm of size one has zero change by construction on the retained sample. Survey random groups, often thousands of times larger, have almost no such restriction.

Condition on fixed stratum counts and the identities of retained strata. Take the sampling population for a given arm to be the empirical DESI reference distribution in that geographic and depth group. For any tested radio survival rule S with U contained in S, let u, s be their probabilities, μ the original field mean and Δ_U, Δ_S the respective shifts. For n independent draws with replacement keep samples containing at least one U. Conditional on this retention event, the expected change of the within-arm mean after S is
$$
(1-\beta_n)\Delta_S+(\beta_n-\alpha_n)\Delta_U,\qquad
\alpha_n=\frac{u(1-u)^{n-1}}{1-(1-u)^n},\qquad
\beta_n=\frac{u[(1-u)^n-(1-s)^n]}{(s-u)[1-(1-u)^n]} .
$$
For s = u use $(1-\alpha_n)\Delta_U$. Derive by removing the samples with no U from the contributions to each mean, handling empty S separately. Check the limits n = 1, large n and s = 1, and exact enumeration for small n. Average this conditional expectation using the observed arm sizes, stratum masses and geographical reference. Use only the actual microwave aperture of interest for each of the two conditional shifts. Repeat for the original varying support and common support. This is an iid empirical null. Real radio clustering, incomplete catalogs and galaxy environments are outside it.

## Direct controls without stratum retention

Use the 6° geographic and depth categories with enough radio survivors as the only strata to condition on a radio cut. Test (i) the original optical overlap weights computed before any radio selection, with survivors reweighted only within these large groups, (ii) all clear optical anchors, (iii) the latter excluding neighborhoods of 10′ around ACT centers. Use equal within-group position weighting for (ii) and (iii). Report excluded small groups and retained populations, explicitly tracking any redistribution of optical properties. Include a restriction to the matched fine strata having at least five objects per arm when feasible.

Primary diagnostic question is the magnitude and sign of the change to the aperture term P at common support. Evaluate this and the original 2.1′ disk-veto residual after finite-arm adjustment. No testing of new discovery p-values. Use paired deletions, retain both original and modified estimands and any failures, and report the limits of the null. No new raw sky measurements are required. Use the [guard](storage.md).
