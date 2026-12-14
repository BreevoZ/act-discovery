# The ACT source mask predicts structure in the processed microwave maps

14 December 2026 · Z50 · [Protocol](../research/lattice_microwave_plan.md) · [Radio interactions](microwave_radio.md) · [Adversarial tests](microwave_bounds.md) · [Coordinates](astrometry.md)

**A three-pixel pattern in the positions of ACT subtraction disks predicts both the mean of the microwave map and the direction of a residual inside the disks.** In tSZ-deprojected temperature, comparing two integer residue classes gives a parallel dipole difference of **+3.00 ± 0.25 μK**, with a perpendicular contrast of −0.18 ± 0.24 μK. The split is strongest at [holes without a low-frequency radio detection](microwave_radio.md). This is a diagnostic of the source-selected, processed maps. It should not be interpreted as a cosmic dipole, a source spectrum, or a direct measurement of a pointing error.

There is also an average radial change in **unmasked** pixels between 4–5′ and 7–8′. It depends on component separation. The evidence for different exterior gradients in the two classes is much weaker than that for the inner differences. A common change with distance can arise from true correlated sky signal, component leakage, filtering, selection, an imperfect source model or some combination. This analysis alone does not determine the bias in any particular cosmological measurement.

## Geometry, samples and measured quantities

Use the [LAMBDA ACT DR6.02 needlet ILC release](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html), together with the [mask inversion](exclusion_method.md). [Coulton et al.](https://arxiv.org/abs/2307.01258) describe the method. The [ACT–DESI analysis, section IV.2](https://arxiv.org/html/2502.08850v2) explains why fitting point sources can remove other sky contributions and uses a 3′ exclusion. Detection and subtraction use related microwave data. The holes cannot be treated as an externally selected, unbiased population.

Select fully covered single subtraction disks without inpainting overlap, |Galactic latitude| > 20°. For each native mask center (x, y), use the [two-half-step association location](astrometry.md). In the science image this is **(x + 0.5, y)** because its FITS reference row differs by half a pixel. All indices here start at zero. Use pixel centers in a spherical cap, with exact area weights proportional to cos(Dec) and longitude wrap. Every science pixel is halfway between two native mask rows. Require both neighbors to be in the footprint above 0.99 and clear of inpainting for all pixels through 3′. This leaves 25,088 of 25,100 fields. For exterior comparisons additionally require both neighbors at **every** pixel in the range 4–8′ to satisfy those conditions and to be clear of the subtraction mask. This leaves 19,774. [Selection counts](../results/microwave_sampling.csv)

* **Core.** Subtract the mean at 2–3′ from the mean inside 1′. These map values are in the vicinity of the subtraction and are used only for diagnostic purposes.
* **Exterior.** Subtract the mean at 7–8′ from that at 4–5′. This is a compensated difference. A positive value can arise because of a low reference annulus.
* **Map dipole.** Within 1.5′ subtract the aperture mean from each pixel. Multiply by twice the unit vector in the initial great-circle direction to the pixel and area-average. The coordinates increase west and north. Subtracting the local mean avoids leakage from a constant on the finite grid. This measure has the same units as the map.

For the two scalar class tests, A means x or y is 1 modulo three. B comprises all other sites. Measure A minus B in geographic cells of approximate width 6°, each weighted by nA nB / (nA + nB). For the parallel dipole compare west components at x mod 3 = 0 versus 2, then north components at y mod 3 = 0 versus 2. Use the same balance separately for each axis and take the mean of those two comparisons. Use native indices without reflecting geographic sectors. The perpendicular comparison rotates (west, north) into (north, −west). For a common exterior signal simply average all eligible fields with equal weight.

## Eight tests fixed at `f37a99a`

The table uses 10⁻⁶ for Compton-y and μK for the tSZ-deprojected temperature T. Uncertainties use geographic delete-one refits. Intervals are percentiles of 9,999 geographic bootstrap draws, without multiplicity adjustment. Reverse the sign of each cell's joint contribution with probability ½ for 99,999 randomizations, including both axes together, and adjust the eight two-sided probabilities by Holm. The smallest attainable raw probability is 0.00001. This calibration assumes approximate sign symmetry and independent regions. Posterior selection of the larger scientific question remains relevant.

| Statistic | Map | Regions | Value ± SE | 95% interval | Sign p | Holm p |
|---|---|---:|---:|---:|---:|---:|
| A−B core | y | 407 | −0.935 ± 0.051 | [−1.035, −0.833] | 0.00001 | 0.00008 |
| A−B core | T | 407 | −3.973 ± 0.435 | [−4.812, −3.135] | 0.00001 | 0.00008 |
| A−B exterior | y | 402 | +0.0506 ± 0.0247 | [0.0025, 0.0991] | 0.04226 | 0.08452 |
| A−B exterior | T | 402 | +0.501 ± 0.302 | [−0.088, 1.089] | 0.09771 | 0.09771 |
| Mean exterior | y | 414 | +0.1989 ± 0.0122 | [0.1754, 0.2227] | 0.00001 | 0.00008 |
| Mean exterior | T | 414 | +0.956 ± 0.142 | [0.676, 1.227] | 0.00001 | 0.00008 |
| Parallel dipole | y | 406 | −0.0987 ± 0.0271 | [−0.1524, −0.0451] | 0.00033 | 0.00099 |
| Parallel dipole | T | 406 | +3.000 ± 0.248 | [2.526, 3.478] | 0.00001 | 0.00008 |

[Primary estimates](../results/microwave_test.csv) · [Regional numerators and weights](../results/microwave_blocks.csv) · [Alternatives](../results/microwave_estimates.csv). The two core means are −2.880 and −1.945 in y, +23.96 and +27.94 in T. Both maps share input channels and are correlated. No probability combines the maps as independent experiments.

![Class profiles, axis-aligned temperature contrasts and sensitivity of the exterior gradient.](../figures/microwave_contrast.png)

Shading marks the two differenced radial bands in each panel. Error bars are 1.96 deletion SE and are strongly correlated between radii. Panels a and b use different coverage cuts. The [profile table](../results/microwave_profiles.csv) also gives the inner profile on the exterior selection. [PDF](../figures/microwave_contrast.pdf)

## Attempts to remove the pattern

**Directions and tails.** In T the two separate parallel contrasts are +2.62 ± 0.35 and +3.39 ± 0.30 μK. Cells of width 3°, 12° and 18° give averages between 3.00 and 3.04 μK. Taking Galactic longitude above and below 180° separately gives +2.37 ± 0.34 and +3.81 ± 0.37. Clipping each tail at the 1% quantile gives +2.89 ± 0.24. Heterogeneity is real enough to caution against using a universal correction.

**Displaced apertures.** Move each field by ±60 pixels along each native coordinate separately. This preserves all residue classes. Require the displaced core clear of S too and average the valid controls for each original field. With at least two controls per field, the displaced parallel T contrast is +0.091 ± 0.117 and the paired result +2.923 ± 0.268. The paired exterior mean is +0.190 ± 0.015 in y and +0.815 ± 0.176 in T. Partial shared sky and correlated backgrounds can remain. Results for one or four required controls are provided.

**Clusters.** Remove positions within 15′ of any of the 10,040 rows in the [ACT cluster catalog](https://lambda.gsfc.nasa.gov/product/act/actadv_dr6_szcluster_catalog_get.html). Among 21,198 remaining core fields the T dipole is +3.19 ± 0.27 and the core y contrast −0.929 ± 0.056. Among 16,800 exterior fields the mean y gradient falls to +0.161 ± 0.013. Apply this cut to the displaced controls at their own positions and subtract them on common support. The corresponding gradient is +0.150 ± 0.017. The [catalog selection](https://arxiv.org/html/2507.21459v3) also depends on radio emission. [Varying exclusion radius and threshold](../results/microwave_selection.csv)

**Scale dependence.** In standard y the average at 4–4.5′ is +0.068 and that at 7.5–8′ is −0.178. A negative outer reference accounts for much of the positive contrast. With a single CIB deprojection (1.4, 24 K) the mean exterior contrast is +0.237 ± 0.013. With the triple deprojection (1.7, 10.7 K) it is −0.057 ± 0.026. [LAMBDA](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) quotes an effective upper multipole around 4,000 with three deprojections, compared with about 17,000 for many less constrained products. This comparison changes angular response as well as foreground constraints. The core and direction results also change, including a reversal of the y parallel term in the single-deprojection map. A direct separation of astrophysical components would require matched angular transfer.

## Verification

An [independent pass](../src/actx/microwave_reference.py) used Astropy FITS WCS, a larger fixed search box, angular separation and position angle. All [2,135 checks](../results/microwave_reference.csv) agreed on coverage, including seam and latitude extremes. The largest dipole discrepancy was below 4 × 10⁻¹⁰ in the corresponding units. Independent group-by calculations of [all eight estimates](../results/microwave_reference_means.csv) agreed within 5 × 10⁻¹². A separate [full reconstruction](../src/actx/microwave_rebuild.py) compares all stored aggregates bit by bit to fresh in-memory reductions of the signed release files. See [reproduction steps](microwave_bounds.md) for the full chain.
