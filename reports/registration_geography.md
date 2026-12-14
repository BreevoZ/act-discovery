# A northward displacement that depends on the comparison sample

14 December 2026 · Z45c–d · [Association experiment](astrometry.md) · [Geographic design](../research/registration_declination_plan.md) · [Shared positions](../research/registration_overlap_plan.md) · [Pixel phase](registration_phase.md)

The best position for matching ACT subtraction holes to eRASS1 X-ray sources changes with declination. **Fitting this dependence on one part of the western sky improves X-ray associations in other regions of the same survey. Applying those adjustments to the red galaxies does not improve associations.** On ACT inpainting holes the X-ray score gets worse. These results limit the use of a declination correction and leave its physical origin open.

![Declination dependence of the peak, comparison without ACT, and tests on withheld X-ray and optical data.](../figures/registration_geography.png)

Bars show 1.96 spatial standard errors. The horizontal coordinates in a and b have small offsets for legibility. Panel a uses all western single and adjacent-axis subtraction components in the main selection. Panel b is a separate check against red galaxies with a smaller declination range. In c the first three estimates use held-out regions, the final two use fixed predictions for a different mask. In d the comparison is conditional on a fixed western fit. Values near zero mean little change from the **uniform fitted displacement**.

## Prediction within one survey

The main ACT sample contains 16,735 western components, each either a single mandatory S disk or two neighbors one step apart along a coordinate axis. They are wholly on the footprint and clear of I. The [spatial fit](astrometry_method.md) maximizes excess matches to zero-extent eRASS1 MAIN entries using a 14″ Gaussian. Its [eight fitted northward displacements](../results/astrometry_mode.csv) span 11.15″ to 17.77″. The westward coordinate is in RA arcseconds. These bands had already been inspected.

For each held-out fifth of the 6° blocks, relearn the constant displacement on the other four fifths, then relearn eight separate displacements in 10° declination bands on that same training set. Apply both solutions to the omitted blocks. For training and evaluation in this cross-fit, use the smooth chord-distance kernel on the same lists of sources within 120″ of the original positions and controls. Repeat the calculation changing only one fitted coordinate at a time. Average changes over all fields. An improvement of one unit per thousand is one additional net Gaussian-weighted pair per thousand components.

| Held-out score change | Per thousand ± SE |
|---|---:|
| Both coordinates | +1.554 ± 0.292 |
| Row only | +1.420 ± 0.266 |
| Column only | +0.130 ± 0.102 |
| Both, single centers | +1.232 ± 0.311 |
| Both, adjacent centers | +3.286 ± 0.902 |

[Cross-fitted scores](../results/astrometry_cv.csv) · [Parameters in each fold](../results/astrometry_cv_fit.csv) · [Contributions of each region](../results/astrometry_cv_blocks.csv)

The estimate stays positive for a repeated split, a two-fold split, larger or translated spatial cells and 5° and 20° declination bins. The range of these six alternatives is +0.992 to +1.492. With the same field denominators, X-ray detections below 20 counts contribute +1.156 and those with at least 20 contribute +0.397. These are correlated checks. The score gain itself is small compared with the approximately 160 per thousand total on the training sky.

Differentiating each training score equation gives the displacement response to an upweighted block. Multiply the corresponding inverse negative Hessian by the block gradient, then contract with the evaluation gradients for the fold. Sum over all training uses of the block and include its direct held-out effect, accounting for the field denominator. The combined influences give SE 0.292. Treating fits as fixed gives 0.272. [Deleting the three most influential regions](../results/astrometry_cv_compare.csv) and refitting checks the linear approximation. The [tests](../tests/test_registration_crossfit.py) include finite differences. Spatial dependence extending across blocks and learning the family of predictions from the same data remain limitations.

## Transfer between populations

Fix the original eight X-ray fits and the corresponding uniform solution at 15.18″ in westward RA and 14.01″ north. Compare these with the [original 60″ truncated Gaussian score](astrometry.md) at the new positions. The fitted parameters remain fixed in target-sample errors. A separate reference uses two exact 15″ steps.

| Target | Fields | Change from uniform fit | Change from two half steps |
|---|---:|---:|---:|
| Eastern red galaxies | 12,733 | −0.113 ± 0.111 | −0.058 ± 0.133 |
| Western red galaxies | 16,735 | −0.014 ± 0.110 | +0.032 ± 0.125 |
| Eastern emission-line galaxies | 12,733 | −0.050 ± 0.076 | −0.094 ± 0.103 |
| Western emission-line galaxies | 16,735 | +0.200 ± 0.078 | +0.251 ± 0.095 |
| Western X-rays around single I | 695 | −7.029 ± 2.550 | −7.281 ± 2.457 |

All changes are per thousand. [Scores, controls and spatial checks](../results/astrometry_transfer.csv) · [Spatial bootstrap and two reference tests per sample](../results/astrometry_transfer_test.csv) · [Support by band](../results/astrometry_transfer_bins.csv)

The positive change for western emission-line galaxies occurs at a **negative** overall score of −1.39 per thousand. Its two-reference adjusted sign p is 0.013. That adjustment covers neither other samples nor earlier choices. In the eastern red galaxies the three populated bands south of −20° have exactly zero score for every position. A failure of transfer on the covered sky leaves the southern solution untested there.

**Common mask centers.** Of 1,312 single I disks on the footprint, 1,198 have a required S site at exactly the same pixel, but only 708 are identical to the center of a single S component. The S training set excludes overlap with I. Among the 695 western I centers, the 367 identical singles have a score change of −1.62 ± 3.55 per thousand relative to the uniform fit. The other 328 give −13.08 ± 3.60. Differences in the source population and in which centers and blends are included can matter even for masks on the same grid. The tests do not isolate which difference causes the loss. [Nearest sites](../results/astrometry_overlap.csv) · [Coverage](../results/astrometry_overlap_detail.csv) · [Subset results](../results/astrometry_overlap_transfer.csv)

## Can we see the same residual without ACT?

Independently take 487,652 western zero-extent X-ray detections in −60° ≤ Dec < 20°. Find [DESI DR1](https://data.desi.lbl.gov/public/dr1/survey/catalogs/dr1/LSS/iron/LSScats/v1.5/) spectra around these positions, without imposing the ACT masks, and subtract the average of eight apertures 2′ away. Offsets are X-ray minus galaxy in the local tangent plane. Tag proximity to an ACT site afterwards for separate checks.

Inside 15″ the corrected [eRASS1 MAIN](https://heasarc.gsfc.nasa.gov/W3Browse/erosita/erass1main.html) positions have 5,117 red-galaxy pairs against 1,811.25 expected. Their mean offset is −0.002 ± 0.175 arcsec west and −0.045 ± 0.155 north. The raw positions give −0.574 ± 0.292 and −0.405 ± 0.203. The supported 10° bands have corrected north offsets between −0.16 and +0.42 arcsec, with no comparable multi-arcsecond variation. This constrains a common X-ray error in the shared area. Redshift, angular selection and the mix of X-ray populations differ from the ACT associations. The four southern bands have **no** red-galaxy pairs in either actual or control apertures.

For emission-line galaxies inside 25″ the count is **5,621 against 6,438.125**. Such a deficit invalidates ordinary excess-normalized position estimates. The [support table](../results/astrometry_direct_support.csv) records those cases independently of [finite estimates](../results/astrometry_direct.csv). Fiber assignment, targeting, obscuration and physical populations are potential confounders. A causal explanation would require further checks.

[Reproduction for all seven stages](registration_phase.md#reproduction)
