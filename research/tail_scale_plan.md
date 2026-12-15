# Z139 · Does a map difference change sign across physical angular filters?

15 December 2026 following [Z138](../reports/tail_window.md). The map with a single CIB constraint has a smaller broad-window increment than standard y at each of two steps in DESI completeness weight C. On the identical restricted set, the point estimates are larger at 2.1′. The overall weighting shift (using every C) in the four corresponding columns also suggests this. **This is a post hoc contrast**, selected with the numerical results in view. Establish which parts of the apparent scale dependence are resolved.

## Comparisons

Keep the primary bracket-safe joint sample, exact Z138 cuts, geographic strata and original per-object mass. Use D = constrained minus standard at both radii. The new variable is S = D at 2.1′ minus D with the broad filter. Both windows have unit total positive and negative lobe weights. They have different sign patterns, areas and harmonic support. The comparison has no implied conversion to gas parameters.

Take the following three observables on D and S, for both constrained maps.

1. Overall shift under localized completeness reweighting on the full bracket-safe sample.
2. The first adjacent increment C=2 less C=1.
3. The second adjacent increment C=3 less C=2 on the same three-class overlap.

Use a single simultaneous two-sided 95% max-|t| bootstrap family covering all 18 marginal contrasts. For each group of three report whether the simultaneous region requires opposite signs at the two scales, whether it resolves only their difference or neither. Use 19,999 paired draws in each spatial grid. Main grid 6°, preserve the previous two-region partition and denominators. Report both caps and tile splits as diagnostics, and omit individual 6° cells. Verify identities by two linear contrast paths. Inspect paired D statistics on nominal unit-weight means, second differences and early/late pairwise contributions. Do not change cuts or hypotheses in response to their signs.

## Limits and next checks

The larger window requires considerable extra source clearance. A generalization will require testing on a different set of sightlines. Fitted effective band edges differ by microwave product, so even a clear change in sign can contain transfer effects. A useful counterfactual will be to apply multiple **band-limited** or broad spectrally concentrated filters to the *same* sites. A second independent question is whether the shared y–lensing shape hypothesis fails when applying nearly the same spherical window to both observables. State any reconstruction and transfer limits upfront. No downloads or new sky arrays on disk for this step.
