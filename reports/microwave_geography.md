# Recovering mask count reversals from microwave temperature

14 December 2026 · Z53b · [Orientation result](microwave_orientation.md) · [Test plan](../research/microwave_boundary_plan.md) · [Corner and reproduction](microwave_corner.md)

**The raw temperature gradient in the released maps changes direction near all three boundaries of the mask count pattern.** These finite-window changes are measurable in exclusion disks without a 40″ radio entry. No prediction requires a preferred sky direction of astrophysical origin. Shared selection or image processing could readily induce both characteristics.

## Independent derivative checks

Use the identical [24,820 positions](microwave_shift.md) and the original [FITS images](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html). Start again from the mask and science WCS. With Astropy spherical distances and a larger pixel box, evaluate the weighted map mean at ±0.2″ and ±0.4″ about the center along each direction. For the west derivative divide the coordinate step by cos(Dec). Apply a fourth-order central finite difference to the normalized aperture means, first at d = 0 and then at +7.5″. The [largest absolute discrepancy](../results/microwave_finite_audit.csv) for a group mean is below 3.8 × 10⁻⁷ in T slope units, with 4,764 and 1,468 distinct groups across the two areas. A second implementation using grouped means instead of weighted arrays agrees on [the six main contrasts](../results/microwave_boundary_audit.csv) to within 2 × 10⁻⁹. This checks the measurement code, using the same input sky and radio flags.

## Direct comparisons across the boundaries

Use class B, where neither array index equals 1 modulo three. Pool the two radio areas. At the original half-step position compute the west slope near RA cuts or the north slope near a Dec cut. On each side average the gradient for sites in index class 0 with that for class 2, giving the classes equal weight irrespective of their relative abundance. Use the angular coordinates at the half step. Label the side predicted to favor class 2 as the positive side for the difference. Thus around RA 10° take higher RA minus lower RA. At RA 180° and Dec −5° reverse the order.

| Boundary | Half width | Miss | Hit | Miss minus hit |
|---|---:|---:|---:|---:|
| RA 10° | 20° | +8.56 ± 1.15 | −1.20 ± 1.26 | +9.76 ± 1.71 |
| RA 180° | 20° | +5.44 ± 1.67 | +2.55 ± 1.24 | +2.89 ± 2.46 |
| Dec −5° | 8° | +6.99 ± 1.40 | −0.95 ± 1.53 | +7.94 ± 2.26 |

Units are μK per arcminute, uncertainties from 6° geographic deletions. Use sign flips on [centered jackknife pseudovalues shifted to the point estimate](../results/microwave_boundary_scores.csv), with 99,999 draws. The [nine-test adjustment](../results/microwave_boundary_test.csv) gives probabilities of 0.00009, 0.0123 and 0.00009 for the miss comparisons. The corresponding paired probabilities are 0.00009, 0.741 and 0.00222. The seam has only 662 B misses over 38 regions. Neither this window nor the Dec window provides a southern survey replication on its own. At RA 10° the estimates are +10.83 ± 1.31 for NVSS and +3.77 ± 1.95 for SUMSS. With the half widths divided by two all three pooled miss estimates remain positive. The perpendicular differences in the original three windows are +1.20 ± 1.26, −1.61 ± 1.75 and +0.06 ± 1.85. [Alternate widths, block sizes, maps and coverage](../results/microwave_boundary_window.csv)

![Count dominance, temperature slopes and cross-validated losses by coordinate.](../figures/microwave_geography.png)

Panels a–d use [coordinate strips](../results/microwave_geography_strips.csv) of the 9,068 B misses. Blue measurements are unsigned gradients averaged equally across index classes, with one geographic SE. The ends of the wrapped RA plot are adjacent on the sky. The vertical lines show earlier count cuts. Panels e–f show held-out error reductions relative to the sign-only baseline, with 1.96 deletion SE. [PDF](../figures/microwave_geography.pdf)

## Fit new boundaries from the slope data

Use a constant mean slope for each combination of sign and side. Search the two boundaries in RA on 1° grids [−30°, 50°] and [140°, 220°], using a longitude chart starting at −60°. For Dec scan −30° through +10°. Select by minimum squared error. The search ranges were informed by the count measurements. The mean fit uses the individual T slopes and native signs, without a term for the counts themselves.

* Fitting all misses gives **RA 11° and 182°, Dec −6°**. Across the five training folds the fits range from 10° to 11°, 180° to 184°, and −6° to −5°. These ranges describe stability across highly overlapping training sets. They are not confidence intervals. The earlier [count fits](../results/lattice_steps.csv) gave 11.125° and −4.975° with a fixed seam.
* Hits give 7°, 209° and −13°. In the CIB-deprojected y map the no-match fit gives 11°, 146° and −5°. Several other map fits move far from the count boundaries or reach the edge of the search. [All cuts](../results/microwave_geography_cuts.csv) · [Profiled loss](../results/microwave_geography_profile.csv)

## Does the geographic rule predict unseen regions?

Partition the 6° cells into five folds by a fixed hash, retaining all fields of a cell together across radio regions. Train on four and predict every point in the fifth. Compare squared errors against a separate constant for each sign. Smooth adds sin(RA) and cos(RA), or a quadratic in Dec with both linear and quadratic terms. Fixed uses two sign-specific means on each side of the count rule. Fitted reselects cuts inside each training sample. Combined adds the smooth terms to the fixed rule.

| Reduction in mean squared T error on B misses | West | North |
|---|---:|---:|
| Smooth | 8.71 ± 1.67 | 5.96 ± 1.30 |
| Fixed sides | 12.74 ± 1.89 | 8.12 ± 1.58 |
| Fitted sides | 12.37 ± 2.00 | 7.87 ± 1.71 |
| Combined | 12.43 ± 1.95 | 8.87 ± 1.71 |

The fixed rule reduces the baseline error of 544.0 and 535.8 (μK/arcmin)² by **2.34% and 1.51%**. Relative to the smooth fit it saves 4.03 ± 0.90 and 2.15 ± 0.95. All five validation folds benefit from both fixed and refitted sides compared to signs alone. On B hits the fixed gains are only +0.13 ± 0.36 and −0.04 ± 0.31. Every T deletion reruns the complete prediction exercise including cut selection. [Prediction table](../results/microwave_geography_prediction.csv) · [Direct regression checks](../tests/test_microwave_geography.py)

The cuts help explain a small part of the variance in individual gradients. The comparison does not rule out more flexible continuous trends. Held-out fits limit overfitting of parameters, while data reuse in choosing the question remains. No unrelated ACT release or instrument was used to replicate this pattern. The [DR6 map paper](https://arxiv.org/html/2503.14451v1) describes multiple map products and filtering steps. The [ACT–DESI analysis](https://arxiv.org/html/2502.08850v2) discusses inadvertent removal of real sky contributions. These sources do not identify which step, if any, caused the particular three-pixel result.
