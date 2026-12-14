# Z136 · Do y and convergence have proportional responses at the same LRGs?

14 December 2026. The [external lensing prediction](../reports/tail_lensing.md) for the second difference at C=1,2,3 failed. Filtered Planck convergence on other sky has the larger change from one to two. ACT y at 2.1′ has the larger change from two to three. Many things differ between those experiments. Hold object positions, support and control eligibility fixed while comparing response shape. These are tests on reused sky.

## Matched data

Begin at the [Z134 sample](radio_tail_plan.md) before radio exclusion. Keep the **original initial mass per retained galaxy**. Within each retained population recompute h, the local C distribution, common triplets and their harmonic weights. No 300-object minimum. Preserve all initial sky cells in resampling, with zero contribution from any lacking a triplet. Test on two footprints.

* Primary, the ACT v1 mask above 0.99 at the center and four or more equal-declination comparisons at 18, 24, 36, 48 and 60 arcmin east and west in RA scaled by secant of declination. Compare the galaxy's compensated native y at 2.1′ to the [ACT MV lensing convergence](https://lambda.gsfc.nasa.gov/product/act/actadv_dr6_lensing_maps_info.html) minus those retained controls. Use 100/200/600/800 cosine filtering. Treat TT, polarization, curl, frequency difference, the longer angular-scale and the higher cutoff filters as checks. Also examine unshifted convergence and controls separately. Project onto both the previously used CIB-constrained y maps and tSZ-deprojected temperature. Compare zero-shift results on the entire original A sample against Z134.
* Secondary, require both ACT and Planck lensing masks and use the same valid displacements to compare both convergence fields and y. Keep [Planck's MV window](tail_lensing_plan.md) identical to ACT's low window, and inspect TT, PP and mean field as available. Masks on the controls here are lensing masks. Only the original galaxy sites carry microwave measurements.

## A single primary question

Let $a=(F_2-F_1,F_3-F_2)$ for y and $b=(K_2-K_1,K_3-K_2)$ for convergence, computed on strata h with C=1,2,3. Test whether the two vectors lie on a single line through the origin in expectation, allowing either sign. For any unit normal v to such a line the two projections must vanish. With the joint spatial covariance of all four increments, form
$$
Q(v)=(v^\top a,v^\top b)\,V(v)^{-1}\,(v^\top a,v^\top b)^\top ,
$$
where $V(v)$ is the two-by-two projected covariance. Minimize over all orientations. A conservative asymptotic 5% rejection requires the minimum to exceed the 95th percentile of chi-square with **two** degrees of freedom, since a true common direction would be included among those tested. This avoids dividing by noisy increments. If covariance is degenerate, withhold that comparison. Check the minimum numerically and against simulated proportional means with valid and weak first differences. Report a confidence set for orientations where useful. As a stricter check, use a joint bootstrap ellipsoid on four components. Characterize power before interpreting a failure to reject as evidence of similarity.

Resample the original cells within the two Z134 regions in 19,999 paired draws, recomputing the common-mass denominator and all fields on each draw. Use the other six grids and leave-one-cell-out checks. Include direct shifts, dominance of comparisons involving C≥3, effective support by cap and depth, and joint 95% limits on the two increments and curvature in each primary field (six simultaneous intervals). Secondary comparisons of orientations and maps are descriptive. Other sky properties and angular filtering can still account for differences. Put no map calibration, gas or bias interpretation on a shape rejection.

Use only the existing ACT release, in-memory archive members and Planck coefficients. Validate member and source hashes. Save compact, independently checkable cell summaries. No extraction, new sky download or replay directory. Preserve all [disk safeguards](storage.md) and reserved targets.
