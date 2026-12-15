# Z141 · Use one native angular operator for microwave and lensing maps

15 December 2026 after the [projected test](../reports/tail_shape.md), [spatial sensitivity](../reports/tail_regions.md), [common y aperture](../reports/tail_window.md) and [spectral checks](../reports/tail_transfer.md).

## Question

On Z136 LRGs the two adjacent C increments of a small y aperture reject proportionality with ACT lensing filtered to 800. Additional source clearance and a broader y aperture weakened the evidence. Apply one real-space filter at the same galaxies to both sky products. Test whether the original result extends to the matched angular measurement. Treat this as an observed-map test with **no inference about the relative calibration of mass and pressure**.

## Measurement before new outcome access

Use Z138 bracket-safe A, with its C classes, per-object weights and ACT controls. Further require the ACT lensing mask above 0.99 throughout the 15′ cap. Use inclusive HEALPix clearance by extending the test of pixel centers by the maximum pixel radius, and check against actual CAR sample points. Recompute the overlap strata on this restriction. Keep the center-only lensing mask version as a sensitivity. Controls are for the earlier statistic and its selection. No additional displaced subtraction for the compensated matched measurement.

Synthesize the ACT DR6 v1 lensing alm at multipoles 2 through 3000, applying the nominal 1.6′ Gaussian beam. Evaluate both the resulting field and ACT–Planck DR6.02 y values on the identical native CAR pixels in every cap, with the same cosine-area weights, profile, centering and per-sign normalization as Z138. Use the broad filter fixed in [the design](tail_window_plan.md). Also multiply the alm by the ideal continuous $b_\ell$ and synthesize at the centers. Quantify the difference from the sampled response. Verify individual native synthesized values using the independent point transform and selected direct recursions, including coordinate wrap and mask clearance. Verify the earlier microwave and low-pass ACT measurements where samples overlap. Retain only compact summaries.

The [ACT archive](https://lambda.gsfc.nasa.gov/product/act/actadv_dr6_lensing_maps_info.html) explicitly warns that multipole support does not imply reliable reconstruction to the band edge. The concentration criterion concerns kernel energy, not power in the actual maps. ACT mask response, foregrounds, noise, lensed-CMB reconstruction, residual microwave beam and high-frequency response all remain potential systematics. We lack the separate 400 end-to-end simulations and cannot use the new numbers as calibrated physical mass estimates. This is distinct from a conventional [ACT and DESI angular power-spectrum measurement](https://arxiv.org/abs/2407.04606). No calibration of an absolute lensing amplitude is attempted.

## Inference

* Main question, on the fully cleared sample, is proportionality of the adjacent increments in standard y and ACT MV under the matched aperture. Use the Z136 minimum statistic, two-dimensional projected bound and four-component bootstrap check. Retain 19,999 paired draws and all seven grids. Report the angle and full covariance. A failure to reject is inconclusive unless weak direction information is ruled out.
* In the same sample test nonzero two-component increments for y, MV, polarization-only, temperature-only, curl and frequency difference. Jointly control this six-test family using Holm. Report overall local shifts and adjacent increments with uncertainties, including directions with poor signal. A statistically nonzero curl or frequency-difference response is a warning even if the inferred directions appear compatible.
* As diagnostics repeat for the other y maps, without smoothing MV, with the earlier low and main tapers, and with the analytic aperture on MV. For comparison reproduce the old high-pass y versus low-pass convergence statistic before and after full-cap masking. Report regions and a limited injection experiment for sensitivity to a fixed mismatch. Condition on the observed covariance and mark this as a power diagnostic.
* No new downloads. Work in the existing Conda environment under [the Windows disk guard](storage.md). Bound simultaneous in-memory arrays and keep temporary sky grids in memory. No changes to existing lensing caches or the reserved pairs.
