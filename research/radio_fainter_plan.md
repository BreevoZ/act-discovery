# Z75 · Localizing spectral selection and testing a fainter population

14 December 2026 after bbd9e16. The [Z74 comparison](radio_spectrum_plan.md) found a large difference in S clearance in both strips. The two paired y differences were negative but neither cleared simultaneous inference. An exploratory continuous-index test looked stronger, particularly in the north. We now fix a test in a **disjoint 1.4 GHz flux range**. We have seen the survey, parts of the same map, total matches, flux summaries and earlier single-catalog results. No spectral contrast in the fainter sample has yet been computed. No new data.

## Z75a · Fainter components

Use Z74's reciprocal nearest-neighbor joins, 15″ matching, isolation >90″ in both catalogs, footprint, two strips, anchor positions, clearances and controls. Change the lower-frequency flux ranges to 18 ≤ F1400 < 30 and 20 ≤ F843 < 500 mJy. This limits positive α and makes the leverage of steep spectra especially important. Use the **continuous** index clipped to [−1.6, 0.6], scaled by 0.5, with a shared log F1400 nuisance slope and a separate intercept per 18° RA sector and F1400 bin (edges 18, 21, 25, 30). Test slopes in

* S clearance at the source less nearby clearance 24′ away.
* Paired 2.1′ compensated standard y (10⁻⁶) after both masks, less the usual 12′ controls.

Expect negative slopes. Use one family of four two-sided comparisons in the two strips, with Student envelopes across the seven Z74 RA deletion schemes. The primary samples are selected by observed fluxes. There is no claim of complete or unbiased measurement of faint sources. Check balance, indices, flux and propagation errors, influence of outliers, displacement alone, match radius, rotation background, crowding, stronger mask cuts, compactness and nearby clusters. Compare steep sources only, alternate apertures and map products, and re-evaluate the continuous statistic on the earlier range as exploratory. Describe any lack of transport without changing the test.

## Z75b · Center or environment?

Independently of primary inference, decompose **every individual failure** of the S clearance into an association with a nearby [Z44 mask center](../reports/exclusion.md) and the remainder. At a failed position identify the nearest S disk within 40″ of the [half-step matching coordinates](../reports/radio.md). Allow all sites of the verified minimum solution. A match requires failure under the original mask. Verify that a matched site alone guarantees failure by geometry. Repeat this at eligible 24′ offsets using the identical counts and weights. Test native coordinates, 20″, 60″, 90″ and the required sites alone. Split nearest matches by the existing A/B class and mark multiple candidates. A coincidence with a mask center does not prove the origin of the source detection.

Apply the decomposition to Z74 flat-minus-steep and Z75a continuous contrasts. Negative central clearance slopes correspond to positive rejection slopes. Compare direct matched and remainder contributions with the sum, with full regional refits, allowing small or negative components. Include isolated disks and multi-disk systems in the totals. Also quantify the relationship to the inpainting mask. All center classifications, scales and subgroups here are diagnostic.
