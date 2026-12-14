# An apparent temperature displacement at ACT source exclusions

14 December 2026 · Z51 · [Map diagnostics](microwave.md) · [Radio interaction](microwave_radio.md) · [Position protocol](../research/microwave_shift_plan.md) · [Validation protocol](../research/microwave_shift_validation.md) · [Mixture test](microwave_superposition.md)

**At single ACT source masks with no low-frequency radio match, the signed temperature gradient vanishes about six coordinate arcseconds away from the position used for cross-matching.** The direction reverses with the native pixel index modulo three. At radio detections the offset is consistent with zero. These results describe a feature in the interior of a science mask. A measurement of its center by itself cannot distinguish a displaced source from a processing residual. The [sensitivity to weighting](microwave_superposition.md) further limits the interpretation.

## Measuring the center without interpolating the image

We use the public [ACT DR6.02 needlet ILC maps](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) and the [Z50 selection](microwave.md). Take each isolated single subtraction disk S with complete inner coverage in the two [radio areas](radio.md). A hit means at least one NVSS or SUMSS catalog row within 40″ of the [half-step location](astrometry_method.md). A miss means none. No blank correction enters this calculation. Retain **B**, the fields where both zero-based mask indices have remainder 0 or 2 modulo three. Take s = +1 at 0 and −1 at 2 for each axis separately. Move the measurement center by sₓ d westward in right ascension and sᵧ d northward in declination. The physical distance moved west is smaller by approximately cos(Dec). The search runs from −15″ to +15″ in steps of 1.5″.

For each trial, form a normalized mean F of native image pixels with area weights and radial kernel

    W = max(1 − h / h_R, 0)⁴
    h = 4 sin²(θ/2).

Here θ is angular separation and h_R uses the outer kernel radius R. All supports at R = 1.5′, 2′ and 2.5′ lie within 3′ of the original position. Differentiate both numerator and denominator along orthonormal west and north directions. For each pixel, the derivative of W along a unit tangent e is 8 (1 − h/h_R)³ (e · pixel direction) / h_R inside the support per radian. A constant map gives zero slope even when the aperture is off grid. We report derivatives per physical arcminute. The [independent tests](../tests/test_microwave_shift.py) check geometry, derivatives and coverage.

For each axis take the difference in mean slopes for 0 minus 2, with weights n₀ n₂ / (n₀+n₂) within 6° sky cells, then average the two contrasts. Every reported center is the unique zero of the piecewise linear curve of this contrast, where such a zero exists. It need not maximize the stacked brightness. In particular the physical conversion factors, the two sign counts and the relative geographic weights can all differ.

## What moves together?

| No hit, B fields | NVSS | SUMSS |
|---|---:|---:|
| Sites before geographic balance | 6,457 | 2,611 |
| Cells supporting at least one contrast | 312 | 94 |
| T slope difference at 0″ | +7.44 ± 0.46 | +4.85 ± 0.68 |
| T slope difference at +3″ | +4.13 ± 0.45 | +2.14 ± 0.69 |
| T slope difference at +7.5″ | −0.95 ± 0.44 | −1.96 ± 0.69 |
| West zero at 2′ | 6.27 ± 0.57 | 4.06 ± 1.23 |
| North zero at 2′ | 7.05 ± 0.52 | 6.27 ± 0.99 |
| **Both axes at 2′** | **6.66 ± 0.39** | **5.35 ± 0.75** |
| Both axes at 1.5′ / 2.5′ | 6.80 / 6.49 | 5.54 / 5.17 |

T is the map with a thermal SZ spectral null. Slopes are in μK per arcminute for R = 2′. Zeros are in coordinate arcsec. Errors use deletion of each occupied geographic cell, refitting the complete curve. The two nonzero benchmarks come from illustrative five-node and two-node patterns per three pixels in the [count study](lattice_model.md). All six [slope tests](../results/microwave_shift_test.csv) have Holm-adjusted regional sign probabilities at most 0.0328 (99,999 signs). At zero shift, the rotated contrasts are −0.51 ± 0.48 and −0.75 ± 0.54. The surveys occupy separate sky areas but share ACT processing. Earlier work motivated the choice of statistics. Tests are exploratory and assume approximate geographic independence and, for the sign reference, symmetry of block contributions.

![Temperature slopes, zeros across maps and radio classes, compatibility under joint bands and a two-profile injection.](../figures/microwave_centers.png)

Panels a–b use pointwise 1.96 deletion SE. Colored points denote the same sky samples throughout those panels. Panel c uses simultaneous bootstrap bands. Panel d uses noiseless profiles at the NVSS-area positions. [PDF](../figures/microwave_centers.pdf) · [Curves and transverse checks](../results/microwave_shift_curves.csv) · [Regional contributions](../results/microwave_shift_blocks.csv) · [Root support](../results/microwave_shift_roots.csv)

## A false discrepancy caused by gridding the hypothesis

All 9,999 resamplings of sky cells have one 2′ temperature zero per survey. The 95% percentile intervals are [5.90, 7.45] and [3.89, 6.79]. The [difference between regions](../results/microwave_shift_transfer.csv) is +1.31 ± 0.84″ (bootstrap), with interval [−0.34, 2.96]. Can one shift describe both areas and all three kernel radii?

Take the maximum absolute bootstrap deviation divided by the original deletion SE over all shifts, directions and radii within one survey. Use the 97.5th percentile in each survey for nominal joint coverage of at least 95% under this calibration. The [original grid](../results/microwave_shift_bands.csv) has **no common allowed grid point**. Inverting the piecewise linear bands instead gives a common segment 6.1044–7.2573″. We then measured every [midpoint](../results/microwave_shift_midpoint.csv) on the original maps and recomputed the bands jointly with them. Maximum [interpolation error](../results/microwave_shift_refine.csv) is below 0.022 SE. The [common segment](../results/microwave_shift_intersection.csv) becomes **6.1044–7.2572″**. This result concerns the measured grid and its interpolation. No physical offset parameter is identified by these bands alone.

## Limits of transfer

* At the no-hit temperature zero, slopes for **radio hits** are −4.97 ± 0.52 and −4.39 ± 1.03 μK per arcminute. The hit zeros are +0.26 ± 0.56 and −1.94 ± 1.43″. A [joint bootstrap](../results/microwave_shift_cross.csv) uses the union of supporting regions and the same resampling for hits, misses, all displacements and all maps. Both hit residuals have adjusted centered-bootstrap probabilities 0.0008 among eight checks.
* Among misses the 2′ standard y zeros are 3.71 ± 1.19 and 1.87 ± 1.36″. For y with CIB deprojection they are 8.85 ± 1.15 and 8.22 ± 1.96″. Neither pair of residuals evaluated at the temperature zero passes the eight-fold adjustment. Triple deprojection gives no stable zero. At that reference the triple residual is −0.157 ± 0.045 for NVSS (adjusted 0.0054), +0.083 ± 0.070 for SUMSS, in 10⁻⁶ per arcminute. This does not replicate. Angular and spectral response differ between products.
* [Smooth image injections](../results/microwave_shift_injection.csv) on the actual pixel locations recover shifts between −7.5″ and +7.5″ to within 0.021″ for the 2′ kernel, including wider profiles. They sample Gaussian profiles at pixel centers without a full instrument or subtraction model. At NVSS sites a centered component with half the amplitude added to a 7.5″ displaced 1.6′ FWHM Gaussian moves the zero to 5.00″. Subtract a quarter of the amplitude instead and it moves to 9.89″. Subtract the full amplitude and the zero disappears from the scan.

The [superposition experiment](microwave_superposition.md) directly tests the sensitivity to a centered reference and contains the reproduction instructions for both analyses.
