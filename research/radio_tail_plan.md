# Z134 · Does the response survive removing rare large completeness weights?

14 December 2026 after [Z133](../reports/radio_increment.md). Using the stratum mean as baseline, C ≥3 has 5.22% of the initial galaxy mass and supplies 77.4% of the direct y shift. Changing the baseline can change an attribution to one set of galaxies. Test other definitions, **including direct exclusion**. Keep the same A, masses, h and maps. Use only galaxy positions unless specified.

## No arbitrary map zero

Let a and b denote two distinct integer C values in a stratum, with fractions $p_a,p_b$ and field means $F_a,F_b$. The contribution of their unordered comparison to the change in the stratum is
$$
p_a p_b\,\frac{b-a}{\bar C_h}(F_b-F_a),\quad b>a .
$$
Summing over pairs is the local change in the stacked mean. This makes no choice about whether to credit the high side or the low side of the contrast. Verify this formula against the observed response in each spatial cell. Pool the contributions by maximum weight b = 2, 3 and ≥4. Report joint covariance for the contribution involving any C ≥3 as a fraction of the total. Include the Z133 centered attribution and compare the absolute sizes, without treating any fraction as a missing-target estimate.

## Exclusions and common support

* Exclude C >2, then >3, then >4 and normalize C again in each h. Keep the original initial mass per **surviving** object and renormalize globally. Also show results giving each surviving stratum its full original mass, and direct clipping to each threshold on the whole sample. Record the numbers of surviving sites and strata. An empty stratum has no support for such a comparison.
* Test a linear conditional relation between y and C. Among strata having positions at C=1,2,3 use the same support for all three means, with stratum mass proportional to the initial per-object mass times the harmonic mean of the three counts. Compare $F_2-F_1$ and $F_3-F_2$ and their difference. Repeat descriptively in strata with all of 1,2,3,4 and with a common ≥4 class. Check density of support across tile count, cap and redshift. Interpret as a change of population with C. A nonlinear response may reflect redshift projection, halo demographics or assignment structure.
* Distinguish high C from **high microwave field** by winsorizing the field at fixed symmetric thresholds of 1, 2 and 5 in $10^{-6}$ in y at 2.1′. Count the affected sites and record the direct and large-C contributions. This is a sensitivity test on a noisy sky, with no claim that truncation recovers a physical signal.

## Statistical scope

Primary native y at 2.1′. Joint 95% intervals for three contributions by maximum b, three surviving-object responses and the three common-support contrasts for 1,2,3. Recompute all nine on 19,999 spatial bootstrap draws in each of the seven grids used in Z133 with common draws and regional counts held fixed. Record losses, withhold any grid with >1% lost. Compute descriptive pointwise ratio intervals including cross covariance and compare other aperture radii and maps. Keep existing [storage controls](storage.md).
