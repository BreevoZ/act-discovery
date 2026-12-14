# Z96 · A local comparison of the same radio color with different angular modes in ACT

14 December 2026. [Z95](../reports/racs_survivor_pivot.md) shows negative spectral slopes in standard and CIB-deprojected y, and a weaker slope in the triple-deprojection map. Their different angular support precludes a naive interpretation. Can a change of angular support alone explain the difference? Can the standard map's color dependence be described as a single centered unresolved source with a scale-independent response? These questions use the known slope results. This is an exploratory conditional experiment.

## Set the filters without measuring a new sky statistic

Use the [spatial concentration approach of Simons, Dahlen and Wieczorek](https://arxiv.org/abs/math/0408424). In a 9.6′ cap, form the normalized radial coordinate x = (1−cos θ)/(1−cos R). Search polynomials in x with a double zero at the outer boundary, removing the constant sky response exactly. Maximize the fraction of spherical-harmonic filter energy in each of three annuli, initially ℓ = 1–3300, 4200–9300, 10000–15000. Use the leading axisymmetric mode in each. Check conditioning and sensitivity to radial order and integration precision. Compute energy fractions, point response versus multipole cutoff and width, and discrete effects at displaced pixels. Adjust filters only if necessary from these simulations, before new sky measurements. Document failures. Normalize to a unit peak of the nominal 1.6′ FWHM Gaussian sampled at each actual center, with pixel area weights and exact compensation.

The [release](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) gives a nominal beam and approximate cutoffs. [Earlier in this project](log.md) the measured power falls strongly above 4000 in the triple and 11000 in the single CIB product. Each band is a diagnostic with finite leakage. Validate the ideal band comparisons before interpreting any difference. Physical radio or foreground response can vary with scale in a [needlet combination](https://arxiv.org/abs/2307.01258). A point response of the preserved component does not specify a radio calibration.

## Fixed sample and three comparisons

Use the [Z95 northern sample](racs_survivor_pivot_plan.md), the 1400 MHz conditioning model and A = ln(N/F)/ln(1400/887.5). Require 10′ mask clearance and at least two clear 12′ references at this same clearance, retaining the existing 16′ footprint requirements. Recheck each pixel against both mask rows, native units, sky directions and WCS. Read from existing maps. Use area-weighted source minus the average over valid references and report a slope per unit change in A with the same radio nuisance terms and within-cell intercepts as Z95.

1. Standard y minus triple in the low band.
2. Standard y minus CIB-deprojected y in the middle band.
3. Standard y in the middle band minus standard y in the low band, in units of equivalent nominal peak.

Use Student tails of 0.05/6 on either side and outer limits over all seven grids, jointly refitting the three comparisons. A rejection of a common mean slope only identifies a map or scale dependence under this filter definition. Even if none reject, report limits. Include the on and reference terms, all windows on all products, original brightness conditioning, alternate reference distance, subgroups and cluster exclusions, location offsets and simple injected point response tests. Do not fit a physical spectrum from just the differences. Keep [disk safeguards](storage.md) and reuse existing measurements. No large arrays on disk or changes to earlier signed inputs.
