# Z143 · Removing the neighbour, reference-tracer and local-mass conventions

15 December 2026. Follow-up to [the local-weight paper](../reports/completeness_paper.tex). No new downloads. This project has measured the effect in subsamples of both caps. The object here is external validity with respect to the selection and weighting conventions. There is no independent microwave sky. The redshift extensions are new for this test.

## Target sample

Use all positive-weight DR1 LRG clustering entries and LRG randoms of index 0 at 0.4 < z < 1.1 in both caps. Use the earlier declination and latitude selection, native footprint above 0.99 to 16 arcmin and clear source and inpaint caps to 3.7 arcmin. No requirement on neighbours, number of observed spectra per cell, NVSS clearance, or overlap with emission-line galaxies. Apply the same masks to randoms. The primary sample removes ACT cluster centres within 10 arcmin from both sides. Compare against the result with clusters retained.

Weight every initial site equally across the footprint within each population. Take the ratio of the two sums separately at galaxies and at randoms before subtracting. Recompute local means of C in each sample and each population, within the original 6 degree cell, exact tile count, tile fraction, cap and redshift tenths. The main statistic is the effect on galaxy less random compensated 2.1 arcmin standard y of switching from unit weights to each of two choices.

* Local C divided by its stratum mean.
* Direct use of the original catalogue WEIGHT with a single denominator for each population. No FKP factors and no additional rescaling between caps.

Show direct C without localization, WEIGHT/C and locally normalized WEIGHT separately. These comparisons can redistribute mass between different regions. Distinguish unweighted random offsets from changes in those offsets. Report initial and weighted levels with paired errors. Secondary changes include alternative microwave products, the retained-cluster version, an NVSS cut on both sides at 126 arcsec with all weights recomputed, and cap-specific effects. Report the contribution of C at least three through the pair identity of [Z134](../reports/radio_tail.md) on observed LRGs. Recover the earlier local measurement on its original positions, including R, as a mandatory consistency test.

## Predictions

In each of the extended range, the original central range 0.45 ≤ z < 1.05 and the disjoint union of both outer slices, predict **positive** random-subtracted changes with both primary weight choices. Test the six effects using joint two-sided 95% limits over all six. A sign passes only with a positive lower limit. The previous analysis motivates the central predictions. Neither outer slice alone is a primary test. Compare fractional changes relative to the initial levels with pointwise Fieller sets. Do not interpret a response as pressure recovered from missed targets.

Sample 6 degree cells within each of the two RA regions independently with replacement, 19,999 times, carrying the same multiplicities through all populations, denominators and samples. Estimate a maximum absolute standardized displacement within the declared family. Retain cells where only one population has mass. Repeat on the six coarser grids. If a draw lacks an entire population for an estimand, drop that draw across the family and report the count. Mark any grid with more than 1% loss unusable. Check individual cell omissions and compare each cap separately. Test the code against direct per-object calculations with deliberately unequal cell sizes and empty classes.

## Storage and validation

Use the existing radio aperture cache for the galaxies it covers. For new selections use the earlier mask routines, independently audit pixels and denominators, and compare the compact sums against the earlier Z131 measurements wherever the estimands coincide. The new random calculation needs magnitudes before local normalization and redshift information absent from the Z131 grouped sums. Read inputs in place, retain only aggregated sufficient statistics, validate existing summaries by digest and remeasure to check stability. Do not store another copy of any map or catalogue. Use the [guarded project environment](storage.md).
