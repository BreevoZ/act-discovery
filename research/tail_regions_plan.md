# Z137 · Is the apparent shape difference caused by averaging two surveys?

14 December 2026 following [Z136](../reports/tail_shape.md). In the two region diagnostics the second differences (y in $10^{-9}$ and convergence in $10^{-3}$) were +19.73 and +0.90 in middle RA, +89.41 and −4.14 in outer RA. If the pressure field and convergence are proportional in each of two populations with different factors and different C trends, a pooled test can reject. Test how much evidence comes from each region. Treat these checks as selected after inspection of the regional changes.

## Observed and standardized populations

Keep the ACT lensing mask and primary fields from Z136. Use the compact sums already stored by DESI tile classes (1, 2, ≥3). All masses below refer to the harmonic common triplets at C=1,2,3. Evaluate the two increments in both fields and their four-dimensional covariance for each of the following groups.

* Compare the two regions individually, then rescale each to a common distribution over tile count by the harmonic mean of the two available masses in each class. Average the latter two regions with equal overall weight too.
* Obtain the unstandardized combined result independently from the six cells formed by crossing two caps and three depth bins. Check the original selection including zero-support spatial cells and keep standardization inside all spatial resamples.
* Show each region and tile class separately where supported. Assess if dominance of one region contradicts a model in which the **two increment vectors for a given field** are the same across regions. Use a joint four-component test of equal regional vectors (y first and second change then convergence first and second change). Test equality before and after standardizing. Show the differences in the two curvatures as well. Failure to reject equality cannot establish regional consistency of an effect.

## Inference

Use the Z136 projection statistic for proportionality in each of the two regions, with and without standardization. Add the two equality tests for a six-member Holm family. Use the projected chi-square upper p for shape with two degrees of freedom, four degrees for the equalities. Retain the more conservative full bootstrap ellipsoid diagnostic on all four measured components and apply Holm separately to these values. Compare 19,999 paired draws on each grid, with 99% support required per reported family. Single-bin estimates at sparse support are diagnostic only. Report effective support and sensitivity to omitting a single spatial block. Check the false positive rate in simulations using the measured covariance and block sizes as needed. A shape rejection in one group alone is insufficient to claim a group difference.

Keep prior results visible and follow [storage safeguards](storage.md). Further questions include using the same angular scales in the two map families, independent spectroscopic counts and potential contamination from radio or infrared emission.
