# Z48 · Is the period visible in the external coordinates themselves?

14 December 2026 after e0eca35. [Z47](../reports/radio.md) detected a positive periodic response of **total** radio excess counts when grouped by ACT center, as well as higher rates per field in rarer classes. The radio displacement of class 0 relative to class 2 is small and positive. In a model where geometry simply redistributes the reported centers of a spatially uniform population, an external catalog should have much weaker or zero phase contrast once all positions are included. Geometry can also change whether a component is classified as a single disk. Test these alternatives before attributing any effect to a source population.

## Centered association test

For the primary radio samples and fixed two-half-step association center, use a **60″ spherical aperture** with eight controls at 10′. Define real-valued west and north coordinates in native mask pixels

    U = (21600 − 120 RA) mod 43200
    V = 7560 + 120 Dec.

RA and Dec are in degrees. For either continuous coordinate u form cos(2πu / 3), equal to the Z contrast at the half-step positions with integer class labels. The primary outcome is the mean of the two cosines in the net radio excess. Use the **observed external position**. For controls move the offset of each radio position from its control to the target with the local west and north basis, then evaluate the same phase. This accounts for the phase window of a finite aperture about a nonuniform set of centers. Estimate ratios after summing. Evaluate column and row separately, the oriented sine, other periods, narrower and wider apertures within extraction support and a 90″ coordinate square. Include simple neighbors, the entire simple sample and single I as separate tests. Repeat with X-rays for context.

A positive count contrast at the centers and independent positional errors predict an attenuated positive external cosine. If only centers move between classes, with complete capture of a uniform population, the **external** cosine should be zero. Compare with the estimated contrast if the phase of the assigned center and the phase of its error were independent, using the product of their complex means within declination bands. Keep the joint uncertainty. Include unshifted positions and the phase of controls before transport as diagnostics. Report both positive and negative results. Flux, morphology and selection of one versus multiple centers can condition on the noise and position.

## A check that bypasses the single-center definition

Use the two **original** S and I rasters at the radio positions themselves, without inversion, an association radius or selecting individual ACT components. Include radio rows at the same Galactic latitude cut and declination split as Z47 applied to the radio positions, within the native mask area. Use the nearest native mask pixel at each location. Compare the S failure flag at the center with its average over eight displacements in compass and diagonal directions by a fixed **36 pixel** change in each nonzero coordinate (18′ coordinate length). These moves preserve the radio coordinate modulo three. Use only rows whose nine tests all lie in F and outside I. Keep the longitude seam periodic. The primary estimate is the sum of this signed flag times the external two-cosine average divided by the sum of the signed flag. This measures excess radio incidence at all S holes. Include flooring, other multiples of three, incomplete boundaries, and I-inclusive variants to diagnose discretization and coverage. Report the external phase among the full eligible rows as a control for survey gridding.

These four tests (centered single S and direct S, each in NVSS and SUMSS) concern the same ACT and radio data as Z47. Report Holm-corrected two-sided signs across the four, 99,999 draws, plus 9,999 regional ratio bootstraps and geographic deletion errors, initially at 6°. Use sign patterns on regional numerators about zero. Also examine 12° and shifted grids. Corrected probabilities are conditional on earlier exploration. No change to the four Z47 results.

## Limits

Direct S coverage smears the pattern of the holes, though an associated external object near a center is usually well within its radius. Source blending, map filtering, confusion and an association probability which varies with true subpixel position can all violate the simple redistribution model. If there is evidence of external phase structure, check for *which* sources and sky coverage sensitivity in further tests. Keep radio and X-ray levels separate, preserve the WH24 reserve and use the [existing local inputs](storage.md).
