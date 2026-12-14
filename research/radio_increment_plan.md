# Z133 · Is the LRG weight effect a tail or a broad population response?

14 December 2026 following [the two-depth standardization](../reports/radio_redistribution.md). The latter leaves a regional difference in the response to local completeness. The response per unit mass redistributed is less stable. Test the dependence on survey coverage, redshift and the discrete weights themselves before extending to other samples.

## Fixed quantities

Use the same LRG positions A, group masses, strata h and sky blocks as in [Z131](radio_completeness_plan.md), before radio exclusion. Focus on the **direct change at galaxy positions** to study which galaxies gain and lose relative weight. Reproduce both regions' direct shifts from the saved results. Reference sites have assigned redshifts. No random-subtracted interpretation of this direct change is needed. Track the relative size of the reference contribution in Z132.

For integer C at position i and $p_{hj}=\Pr_h(C\ge j)$ in the observed sample,
$$
C_i/\bar C_h-1=\sum_{j=2}^\infty(1_{C_i\ge j}-p_{hj})/\bar C_h.
$$
For each increment j the mass transferred in a stratum is $p_{hj}(1-p_{hj})/\bar C_h$. Multiply by the upper minus lower mean field and average over strata with their original masses. The changes add to the direct effect. The sum of the transferred masses can exceed the original Q due to cancellation. Pool $j\ge4$ for inference, preserving separate contributions for description. Also report contributions specific to each C value centered on the stratum field mean. Check that these constructions and individual u recover the same full effect, and that the fixed-denominator expansion is distinct from clipping and renormalizing.

## Balance finer coverage

Form categories k from NTILE 1, 2, 3 or ≥4 crossed with seven bins in $\lfloor10z\rfloor$ from 4 to 10. For each category and region measure the initial support, the effect, Q and total mass moved by each increment. Standardize each region to the same distribution across k using their harmonic common initial mass. Also compare the response per unit moved, this time standardizing the k distribution with the harmonic common **moved** mass. Finally match moved masses separately within (k, j class) for j = 2, 3 and ≥4. The last estimand uses the sum across all increment transfers as denominator. As a robustness exercise also subdivide k by the number of positions in h, 1, 2–4, 5–19 and ≥20. Check support from cells, cap, mean and excess C, variable strata and changes in the alternative maps.

Use 19,999 joint two-region draws with 6° cells and the six alternative grids. Recompute both mass distributions and overlap in each draw. Categories absent on either side have zero harmonic mass by construction. Report support and withhold a grid with >1% losses from empty aggregate statistics. Use one family for the 2.1′ standard y direct shifts from the three increment classes and from each of the four NTILE classes pooled over the regions, plus the three regional outer minus middle standardized differences defined above (10 simultaneous intervals). No inference on an increment-specific mean for rare C. Record sensitivity to dropping influential cells and descriptive estimates for other apertures and maps. Treat all results as subsidiary tests on the same sky. Follow [the guarded protocol](storage.md).
