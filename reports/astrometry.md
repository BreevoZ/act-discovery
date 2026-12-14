# A half-step translation improves ACT source associations on independent sky

14 December 2026 · Z45 · [Methods and diagnostics](astrometry_method.md) · [Mask reconstruction](exclusion.md)

**When using the centers of ACT DR6.02 subtraction holes as tracers of possible astronomical counterparts, moving half a pixel in both grid directions almost doubles the association score with DESI red galaxies on a separate part of the sky.** The fixed translation was motivated by X-ray data. Both axes contribute to the optical result. Declination-dependent residuals limit the precision of this rule.

Use the binary mask at its recorded position for actual pixel exclusion. For the specific association experiment here, calculate a position from the center of a simple component on the [native mask grid](exclusion_method.md), then apply

    RA_new  = (RA_mask − 15/3600 degrees) mod 360 degrees
    Dec_new =  Dec_mask + 15/3600 degrees.

The first term is a **coordinate** displacement. Its physical size on the sky is about 15 cos(Dec) arcsec west. The second is north. This is an empirical correction for the mean position of an association. It provides no evidence for moving the ACT science maps, changing any FITS header or moving the actual holes.

## A prediction on different sky with a different instrument

In the western Galactic hemisphere the excess of [eRASS1 X-ray detections](https://heasarc.gsfc.nasa.gov/W3Browse/erosita/erass1main.html) was displaced from simple ACT subtraction centers. In a 40″ aperture around 16,735 components we count 4,380 pairs against 332 from local controls. The mean residual was 11.38 ± 0.27 arcsec west on the sky and 12.92 ± 0.25 arcsec north. The westward term varies with declination. The search aperture can attenuate the inferred offset by losing more of the displaced tail.

Before matching the optical positions we [specified a two-axis shift](../research/registration_plan.md). We used 12,733 ACT components in the **eastern** Galactic hemisphere and [DESI DR1](https://data.desi.lbl.gov/public/dr1/survey/catalogs/dr1/LSS/iron/LSScats/v1.5/) luminous red galaxies at 0.4 < z < 1.1. Count each spectrum once with an angular weight of exp[−θ²/(2 × 14²)] inside 60″, θ in arcsec. Subtract the average from eight local controls, then average over all selected components. This score is sensitive to positional agreement and the abundance of associated objects. It has no probability interpretation. Use identical spectra, components and controls for the paired comparisons, moving the control pattern with each hypothesis.

|Reference position|Score per thousand components|Gain from using both steps|Paired 95% spatial bootstrap interval for gain|
|---|---:|---:|---:|
|Native|8.27|7.43 ± 1.01|5.46 to 9.42|
|North only|11.25|4.45 ± 0.78|2.94 to 5.99|
|West only|11.70|4.00 ± 0.69|2.65 to 5.37|
|Both|15.70|–|–|

The [primary contrasts](../results/astrometry_registration_test.csv) use 205 nominal 6° geographic cells. Each two-sided sign test reaches the simulation floor with zero exceedances in 199,999 draws. The plus-one p-values after Holm adjustment are 0.000015. These randomization tests assume joint block sign symmetry and the bootstrap assumes representative independent spatial units. We do not interpret the simulation floor as a measured tail probability. The [score ratio](../results/astrometry_ratio.csv) is 1.90 [1.63, 2.28]. Removing any one spatial block leaves an improvement of 7.10 to 7.61 per thousand. Increasing the block size to 12° gives 7.43 ± 1.47.

![X-ray and optical offsets, paired signal changes, and fitted displacement ellipses](../figures/astrometry_registration.png)

The upper panels show local-background-subtracted pairs per thousand components per 3″ × 3″ coordinate bin, smoothed with a 4.5″ Gaussian for display. The red cross is the geometric location and the white circle the fixed prediction. Color scales differ by panel. In c the green bars are paired 95% intervals, the orange bars show changes to the control term with 1.96 standard errors. Panel d gives local 95% two-coordinate ellipses from the smooth-kernel fits. Dotted lines cross at the fixed half steps.

## Attempts to explain the gain away

* **Background and selection.** The eastern change in the control term is +0.02 ± 0.20 per thousand. The on-position improvement is +7.45 ± 0.99. Galaxy survey weights give +6.14 ± 0.99. Keeping only apertures with a single spectrum gives +6.20 ± 0.94. All components enter the denominator even outside DESI coverage. Only 140 of 205 blocks have nonzero sums. Thus these amplitudes apply to the selected ACT footprint and the available optical coverage.
* **Kernel and morphology.** Gaussian widths of 9″ and 20″ give +6.47 ± 0.89 and +6.40 ± 0.93. Restricting to the 10,861 single centers gives +6.00 ± 1.06. Horizontally and vertically adjacent pairs give +15.53 ± 3.49 and +15.87 ± 3.45. Components represent holes in a processed image and can trace several measurements of one object.
* **Other tracers.** On the western sky the red-galaxy change is +7.53 ± 1.05. For DESI emission-line galaxies the changes are −0.01 ± 0.60 east and −0.57 ± 0.67 west. Their baseline score is slightly negative. Different populations, angular targeting, obscuration and environments preclude using these values as a universal chance distribution.
* **Sign and geometry.** Shifting by two half steps in the opposite directions gives an eastern score of 1.38 per thousand. A fixed physical westward 15″ instead of the RA coordinate step performs similarly in the eastern spectra. The X-ray sample prefers the coordinate rule by 3.50 ± 0.53 per thousand, increasing to 7.43 ± 0.91 south of −30°. [All optical variants](../results/astrometry_registration_scores.csv) and [paired controls](../results/astrometry_paired.csv) are retained.
* **Implementation.** Starting from the FITS world coordinate system, a separate [Astropy match](../results/astrometry_audit.csv) reproduces the four eastern scores for every component to within 1.3 × 10⁻¹⁰. This tests orientation, wrap, distances and the original search bounds. The same original masks are shared across the two checks.

## How precise is half a step?

A smooth displacement fit prefers 15.18 ± 0.25 arcsec in the westward RA coordinate and 14.01 ± 0.25 north in the X-ray sample. For the eastern red galaxies these become 15.47 ± 1.10 and 13.44 ± 1.00. The corresponding X-ray fit to 695 single inpainting holes gives 15.77 ± 0.49 and 14.72 ± 0.48. The inpaint and subtraction samples are separated by construction.

The mean X-ray residual inside 40″ after translation is +0.01 ± 0.20 arcsec west and −0.68 ± 0.25 north. **A single exact half step fails as a precision model.** In eight 10° declination bands the fitted northward translation ranges from 11.15 ± 0.45 to 17.77 ± 0.63 arcsec. The mean shift, geographic variation and transfer to other tracers are separate questions. [All fits](../results/astrometry_mode.csv) and [aperture residuals](../results/astrometry_residual.csv) are retained. See the [next tests](../research/registration_declination_plan.md).

## The original hypothesis was not supported

The [initial question](../research/exclusion_validation_plan.md) concerned positional scatter along the axis of neighboring exclusions. At the original 40″ aperture and native center the anisotropic narrowing estimate is **3.45 ± 12.73 arcsec²**, with 95% interval [−21.71, 27.72]. The result depends on aperture. After seeing the displacement, centering on two half steps gives an exploratory +15.79 ± 6.99 arcsec². Repositioning the aperture changes which X-ray sources contribute. This second measurement cannot replace the primary one.

![Narrowing versus search radius, simulations, and the difference across ACT flags](../figures/astrometry_diagnostics.png)

The two centering choices in panel a use the same X-ray catalog. Panel b shows how truncating positions to the lower grid site on both axes can produce an offset in a noisy two-measurement model. This is a possible mechanism. Panel c uses the native, unshifted S sites and the related ACT cluster processing flags. The [method notes](astrometry_method.md) give the simulations, controls, limitations and reproduction commands.
