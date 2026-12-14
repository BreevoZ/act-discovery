# Z126 · Does a compact radio association account for the aperture effect?

14 December 2026. Follow-up to the [matched exclusions](../reports/radio_symmetric.md) with known estimates on an extensively examined sky. [Existing radio associations](../reports/companion_retention.md) motivate 10″ as a central scale. The [NVSS catalogue](https://heasarc.gsfc.nasa.gov/W3Browse/radio-catalog/nvss.html) has 45″ resolution and flux-dependent positional errors. Angular coincidence does not identify a physical host.

## Primary comparison

Keep both Z121 regions, eligibility, group weights and masks exactly as given in [that protocol](radio_symmetric_plan.md). For one population in one group outside the designated cluster cut let $m(r)$ be the mean of $Y=F_{2.4'}-F_{1.2'}$ among those with no NVSS component at or within $r$ arcseconds. Let $m(*)$ use that population before any additional radio cut. Average each term with the original pre-cluster galaxy masses. Subtract the survey random result from that for galaxies. Do not impose optical reciprocity on either side. For this paired operation evaluate

$$
P=\tfrac12[m(72)+m(144)]-m(*),\quad
C=m(10)-m(*),\quad H=\tfrac12[m(72)+m(144)]-m(10).
$$

P must recover the Z121 aperture effect, including its individual 6° block numerators. The remaining change H uses the same groups and weights. Test C, H and $D=C-H$ against zero on standard y in each region. Expect $C<0$ and hypothesize $D<0$, meaning a more negative contribution than the remaining step. Assess H in both directions. D avoids inference on a ratio with an uncertain denominator. With the already measured negative P, $D<0$ implies a central step more negative than half of P, even if the second step offsets part of it. Label opposite signs explicitly. A non-detection of H does not establish its absence.

Use the same 99,999 shared two-sided spatial sign trials as Z121, Holm adjustment over six tests and 19,999 joint block draws with separate normalizations. Use 6° blocks for the primary result. Repeat the full family on six coarser grids as sensitivity checks. These are conditional tests following the choice of question on the same sky. They assume approximate block independence and joint sign symmetry under the nulls. Western and whole-footprint estimates overlap.

## Diagnostics

* Reconstruct narrow separation intervals for survey randoms. Independently validate nearest distances, group allocation and the counts and sums out to 72″ using the Z121 products. Reuse the galaxy aperture data and random totals. Do not duplicate the maps or write individual site arrays. Follow the [storage procedure](storage.md).
* Trace cumulative cuts at 5, 10, 15, 20, 30, 45, 60, 72, 126 and 144 arcseconds. Include $F_{2.1'}$, the alternative y maps and tSZ-deprojected temperature. Compare the two populations separately. Report the number of affected positions, effective incidence at fixed mass and the hit minus survivor field contrast averaged by that incidence. Verify the resulting product against the step. Include groups with zero hits.
* Consider how leverage, reciprocal optical identification, sky selection, correlated environments and radio flux affect the result. These checks are exploratory. The sequential decomposition depends on the order of removal and can mix microwave signal, selection on local structure, map transfer and offsets between true and catalogued positions.
