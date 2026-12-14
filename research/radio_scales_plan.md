# Z120 · Cross the microwave aperture with the radio exclusion radius

14 December 2026 after 7744619. While preparing the [galaxy and survey randoms](../reports/radio_random.md) paper we need to distinguish two scales. At equal aperture radius and disk veto radius the galaxy-minus-random change is positive at 1.2′ and negative at 2.4′ on the earlier, separately matched samples. Either the microwave kernel or which radio neighbors we reject could drive the difference. The off-diagonal combinations have not been evaluated in this experiment. The endpoint trend is known, so all inferences are conditional on the prior investigation.

## Design

Reuse the matched DESI galaxies, [DESI LRG randoms and four microwave products](../reports/radio_veto_method.md). Keep exactly the Z60 strata with nonzero support **in both arms after the largest joint veto**, out to √2 × 2.4′. All smaller disk, annulus or joint vetoes retain that support. Use their original pre-veto overlap masses throughout and require joint random survivors in every matched sky and depth cell. Apply each of the three veto geometries at v = 1.2′, 2.1′ or 2.4′ and read the actual compensated sky values at aperture radii a = 1.2′, 2.1′ or 2.4′. Fix the galaxy strata, depth and geographical weights, position eligibility, product and code defining each profile. Only the selected objects change under a change in v. A change in a alone keeps even individual memberships identical.

Stream the original randoms in the same order and reuse all galaxy and radio data. Store only compact grouped sums with digests. Verify all equal-radius random sums against their Z61 checkpoints, along with main galaxy and paired residuals under their original support. Independently check the new rectangular grid on small batches. Repeat the comparison under separate per-veto support. Check survey random halves, weighting of the random reference, redshift environment, removal of galaxies near ACT clusters if feasible and changes of resolution. Keep both raw and standardized means. No new input data.

## Contrasts

Let X(a,v) be the change from no radio veto in a specified sample for a specified cut. For s = 1.2′ and l = 2.4′ decompose X(l,l) − X(s,s) into

* **Aperture** P = [X(l,s) − X(s,s) + X(l,l) − X(s,l)] / 2.
* **Veto** V = [X(s,l) − X(s,s) + X(l,l) − X(l,s)] / 2.
* **Interaction** I = X(l,l) − X(l,s) − X(s,l) + X(s,s), reported separately.

Use the standard y disk veto in the galaxy-minus-random sample for three primary, two-sided tests of P, V and I. Retain both paths. Hypothesis of particular interest is that at fixed membership the aperture scale affects the residual. Calculate the share of each effect only if a stable denominator warrants it. Do not infer a vanishing effect from an interval covering zero. Use [Z61](radio_random_plan.md) paired sky resampling with 19,999 bootstraps, 99,999 sign trials and Holm adjustment over the three tests. Repeat using the six larger spatial grids, pairing the same regions for all four terms. All other contrasts are exploratory. Separate angular associations from physical interpretation and from the radio cuts used by other analyses.

Use the [guard](storage.md) and local act-research environment. No replay directories. Archive the results and include the outcome in the local paper even if inconclusive.
