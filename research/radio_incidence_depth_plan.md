# Z130c · The dependence on DESI coverage at fixed sky-cell mass

14 December 2026, after the [offset contrasts](../results/radio_incidence_offsets_profile.csv) at 8aa6b38. In the original sky weighting, using catalogue weights nearly removes the 126″ E−R deficit for NTILE ≥3 and leaves it sizable for NTILE ≤2. In A−R it appears to reduce the difference between these coverage classes. These observations motivate the following conditional check. The location and mass of sky cells differ between those comparisons.

## Contrasts and prior information

Use D at 126″ for the two 12′ longitude offsets with all endpoint masks. Keep 6° cells represented in *both* NTILE classes under the full-range paired design. Give each cell the harmonic mean of its two existing pre-radio masses. Hold the result fixed across all catalogue weighting choices. Within each spatial cell and class estimate the same local contrasts for A, E, R, A−R, E−R and A−E. Check that total counts and outcomes before the geography restriction reproduce the previous results. Keep the distinction between (1) the class difference with catalogue weights and (2) the change in class difference induced by those weights.

Form the deep minus shallow contrast B for each of A−R, E−R and A−E under unit weights and catalogue WEIGHT. Also test B(weighted)−B(unit) for these same outcomes. Give simultaneous 95% intervals for the resulting nine dependent tests with the previous 19,999 two-region draws at 6° and the six larger grid checks. Report the effect of dropping reference subtraction. Inspect one-cell deletions, differences by region and unchanged sky cells with equal weights. This description of the observed depth gradient does not make the assignment of NTILE random. The portions of a cell contributing at each depth need not be adjacent, and the depth cut can change the redshift distribution.

Use these results to design a separate test of [within-stratum completeness weights](../reports/completeness.md), including ACT microwave responses. A change with the full catalogue weight is neither a measurement of all missed targets nor proof of a correction. Follow the [disk safety procedure](storage.md).
