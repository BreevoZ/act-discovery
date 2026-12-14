# Z57b · Compare like directions and reject circular profiles using paired pixels

14 December 2026 after 0d4c749. The two-map model studied on four-way B corners [did not improve predictions on one-axis A fields](../results/microwave_axis_test.csv). This does not imply that A and B respond differently. Compare their actual directional moments with common support. The [first-order radial test](microwave_exterior_profile_plan.md) left uncertain departures at the innermost exterior radii. Test a radial explanation without estimating a derivative.

## Matched directions

Take the Z56 and Z57 eligible samples in the same 4–8′ exterior. Let each B field contribute both axes and each A field just its active axis. Stratify on the same 6° cell, orientation signs and active axis. Repeat with the corner radio indicator included. Within each stratum and group separately center the native sign s to z. Use c = cos(Dec) west and 1 north, normalize by W = Σ z s c. Compare

1. The 4–5′ signed amplitude of Δy = standard minus CIB-deprojected y.
2. The linear alignment from the transferred Δy plus T model in bits per unit of W. Use the eight slopes fitted in the opposite B sky and keep them fixed in test deletions. Use no class-specific intercept in the comparison because the conditional permutation removes it.

Weight stratum differences B − A by Wₐ Wᵦ / (Wₐ+Wᵦ) where both are positive. Report paired cell deletion errors, the role of radio matching and separate hit and miss results. Estimate each area separately, then pool with common geographic regions. Test three regions (two and pooled), two endpoints, with and without status matching as one 12-test exploratory family. Sign symmetry of regional contributions is only an approximation.

## Pixel pairs

In the mask WCS use the original common point C, the ordinary half-step matching location H, and a mirrored alternative 2C−H. All three correspond to integer or half-integer positions in the science images. Use only pixels verified on the same common 4–8′ support. About each trial center reflect the column or row, requiring both pixels in the same trial annulus. Regress differences in intensity on differences in the corresponding west or north component of the unit direction, with symmetric pixel area weights. An arbitrary circular profile at the trial point has **zero** response under west reflection, because it preserves the spherical radius. North reflection on CAR is approximate. Compute the deterministic response bound for unit Lipschitz constant using the absolute radial mismatch. Test with curved circular profiles and injected dipoles. Include shifted profiles to check the interpretation of a null.

This is a diagnostic using actual labels, never a hidden-label predictor. Focus on Δy for the inner 4–5′ ring around H. Test A and B separately, in each original area, for the two separate axes and combined projection, 12 comparisons. Give the comparison with C and 2C−H, other radii and perpendicular fits as checks. Actual sources can be displaced, intrinsically asymmetric or extended. A measured residual cannot be assigned to a particular mechanism. Ring supports can change with trial center. Report full symmetric support away from the inner edge as a sensitivity check. Keep all observations in the [project guard](storage.md).
