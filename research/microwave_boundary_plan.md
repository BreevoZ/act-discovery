# Z53b · Where does the directional temperature signal reverse?

14 December 2026 after 5b4a08d. Large directional asymmetry appeared in B without a radio association. In NVSS the gradient zero is −0.05 ± 0.53″ on the sign favored by the counts, +13.18 ± 0.55″ on the other sign. In SUMSS the corresponding values are +0.85 ± 0.90″ and +9.78 ± 1.06″. Values are for the [previously declared estimator](microwave_orientation_plan.md) and vary by region. They motivate a genuinely different test. Recover the geographic transitions themselves using only temperature and native labels. Then compare them with previously estimated count boundaries.

## Independent measurement

Recompute unsigned west and north derivatives of all four weighted map means at d = 0 and +7.5″. Use the original FITS WCS, separate spherical angular distances, direct finite differences and arithmetic in double precision. Compare the archived aggregates on the full sample and verify the signed orientation tests by a second estimator at d = 0. Use only bounded local data and the [guard](storage.md). No full cutouts on disk.

## Boundary tests

Retain B. The negative difference of directed slopes implies a negative raw slope on average on the side with more 0 fields, positive on the side with more 2. Measure the regional step in the **raw** matching gradient, giving each native sign half weight on each side. Use angular coordinates of the half-step positions. At RA 10° predict higher west component on the increasing RA side. At the seam RA 180° predict higher west component on the decreasing RA side. Use ±20° in RA there. At Dec −5° use ±8° and predict higher north component on the lower side. Pool the radio coverage areas, retaining native survey definitions. Add restrictions by survey, reasonable radius changes and the perpendicular derivative as diagnostics. No selection on cell-level count asymmetry. Include misses, hits and the paired difference in a nine-test family with 6° clustering, plus a coarser check. Test finite windows only. No claim of a mathematical discontinuity.

## Predictive comparison

Use signed counts and gradients in coordinate strips. Estimate two RA cuts independently of the count cut positions by allowing both to vary on 1° grids around 10° and 180° (±40° each), and Dec in −30° to +10°. Fit separate raw means for both signs on both sides by least squares. Refit by excluding geographically held out data. Compare cross-validated squared prediction errors of a sign-only model, the fixed count sides, the estimated temperature sides and a smooth coordinate trend with comparable parameter count. Also compare radio hits, other components and simultaneous combinations of direction and sign. Use these as exploratory checks. Location reproducibility matters more than any optimized peak significance. A change coincident with count transitions can arise from selection, contaminants, processing or the kind of sources present.
