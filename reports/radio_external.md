# Where does the three-pixel pattern go?

14 December 2026 · Z48 · [Starting result](radio.md) · [External-position protocol](../research/lattice_external_plan.md) · [Follow-up decomposition](../research/lattice_transfer_plan.md) · [Component brightness](radio_flux.md)

**The three-pixel signal at ACT centers weakens considerably when measured at the actual radio positions.** No external-position test clears the adjustment across four comparisons. Even independent angular smearing of the observed ACT pattern predicts more structure than we measure. In two surveys the discrepancy includes a directional correlation between the class of a hole and where the radio object falls inside it. Detection, position estimation and the single-disk requirement all precede this measurement. We cannot isolate the cause.

## Measure a phase in sky coordinates

[The association study](radio.md) counts radio rows near individual ACT single-disk subtraction holes S, grouped by the two native integer indices x and y. It finds a surplus of matches per field in A (either index is 1 modulo 3) and a surplus of total matches per grid location in B (all other indices). The coordinates used for matching are x + ½ and y + ½. At these half steps the cosine of a cycle every three coordinate pixels has values (½, −1, ½) for the three possible residues. Measure this same cosine **at the external position** without assigning it a discrete label. For angles in degrees use

    u = (21600 − 120 RA) mod 43200
    v = 7560 + 120 Dec
    h = [cos(2πu/3) + cos(2πv/3)] / 2.

The coordinates increase west and north. A period is 90″ of coordinate, so the corresponding longitudinal distance on the sky depends on declination. There are two ways to count the excess.

1. **Single S.** Use all radio entries in a 60″ spherical aperture, counting on-target pairs with weight 1 and pairs at eight 10′ controls with weight −⅛. For each control, carry the west and north angular offset of its radio entry over to the target on the sphere before evaluating h. This preserves the phase window of an aperture with a systematically selected center. Check that transporting on-aperture positions reproduces the catalog positions to within a microarcsecond, then use the original coordinates there.
2. **Direct raster.** For each eligible radio entry evaluate the original binary S mask at the nearest pixel and subtract its mean on eight cardinal or diagonal displacements of 36 pixels in every nonzero coordinate. All have identical phase modulo three. Require the footprint above 0.99 and no inpainting I at all nine positions. Wrap the horizontal seam. Apply latitude and declination cuts to the radio row. This includes merged holes and uses no center reconstruction, counterpart aperture or choice of matching origin. Count each radio entry once with that signed mask weight.

Use the sum of weighted h divided by the sum of weights. The two approaches have different denominators. The first counts excess pairs about the [selected fields](radio.md), the second counts excess mask failures at radio positions. Catalog components can outnumber galaxies.

| Survey and sample | Eligible | Excess | Cosine ± SE | 95% interval | Sign p | Holm p |
|---|---:|---:|---:|---:|---:|---:|
| NVSS singles | 18,460 | 10,575.25 | +0.01074 ± 0.00490 | [0.00097, 0.02013] | 0.03010 | 0.1204 |
| SUMSS singles | 6,372 | 2,937.5 | −0.00864 ± 0.01058 | [−0.02928, 0.01147] | 0.41368 | 0.8274 |
| NVSS raster | 461,642 | 16,446.625 | +0.00762 ± 0.00479 | [−0.00194, 0.01712] | 0.11506 | 0.3452 |
| SUMSS raster | 67,606 | 4,828 | −0.00503 ± 0.00847 | [−0.02149, 0.01143] | 0.55738 | 0.8274 |

[Four tests](../results/radio_external_test.csv) · [Regional totals](../results/radio_external_blocks.csv) · [All variants](../results/radio_external.csv). We jackknife approximately equal-area 6° cells, bootstrap the ratios 9,999 times and randomly reverse signs of regional numerators 99,999 times. The latter treats the cells as independent with sign symmetry under the null. Geographic correlations and prior exploration limit calibration. The protocol at `0e94cbb` followed the inspection of radio counts and positional shifts. The two methods overlap substantially.

![Mean cosine, coordinate tests, parity decomposition and signed differences of class across the two surveys.](../figures/radio_external.png)

Bars show 1.96 geographic deletion SE. Panel a uses matched single S pairs except for the raster rows. Panel b separates west from north. Panel c tests two ways in which the measured displacement can depend on the ACT class. Panel d expresses class B fractions relative to 4/9 and their paired changes. [Vector figure](../figures/radio_external.pdf)

The NVSS single result comes almost entirely from north (+0.0218 versus −0.0003 west). It declines to +0.0041 when simple groups are included and +0.0001 for adjacent pairs alone. A 90″ coordinate square gives +0.0104. Keeping [controls at their sky positions](../results/radio_external_window.csv) gives +0.0110. Moving the direct controls by 18, 54 or 72 pixels gives +0.0073, +0.0055 or +0.0050. Among all eligible radio entries the [cosines](../results/radio_external_control.csv) are −0.00106 ± 0.00074 and −0.00182 ± 0.00194. Raster phase errors can be correlated across displaced tests. Aperture dilution, radio astrometric uncertainty and blending also limit any claim of a null.

## Class-dependent offsets

For each axis write c for the phase of the ACT matching center and d for the additional phase to the counterpart. Under independence the observed cosine has expectation equal to the real part of the product of the means of exp(ic) and exp(id). Estimate the product in 10° declination bands to allow for the geometry and varying offsets. Weight each by its net matches and average the axes. Recompute every term on deletion of a region. With signed weights, the covariance below denotes a difference of moments. The following identity is exact.

    product prediction − observed = −Cov(cos c, cos d) + Cov(sin c, sin d)
                                   = even term         + odd term.

| Survey | Matched ACT | Product | Observed | Even ± SE | Odd ± SE | Total gap ± SE |
|---|---:|---:|---:|---:|---:|---:|
| NVSS | 0.03760 | 0.02408 | 0.01074 | 0.00558 ± 0.00264 | 0.00776 ± 0.00348 | 0.01334 ± 0.00442 |
| SUMSS | 0.03130 | 0.01420 | −0.00864 | 0.00256 ± 0.00609 | 0.02029 ± 0.00689 | 0.02284 ± 0.00980 |
| eRASS1 | 0.03495 | 0.01973 | 0.01365 | 0.00358 ± 0.00587 | 0.00250 ± 0.00688 | 0.00608 ± 0.00947 |

The even term is sensitive to different angular spreads, the odd term to the direction of the offset. Neither term requires a physical change in position. The [direct moment calculation](../results/radio_external_model.csv) and [parity decomposition](../results/radio_parity.csv) agree to numerical precision. The latter omits completely empty geographic cells from its uncertainty calculation. For NVSS, dividing each declination band by both radio brightness and compactness leaves a gap of +0.0129. A SUMSS stratum reaches zero net weight upon deletion, so the corresponding test fails the support criterion. The signs in constructed even-only and odd-only examples are recovered in [unit tests](../tests/test_radio_flow.py). These follow-ups at `9a95391` use the same data again.

## An accounting identity for crossing a class boundary

Define the radio indices by flooring u and v to select the nearest half-step location. Split ties at integral coordinates (within 10⁻⁶ pixel) evenly per axis. Apply the same rule for A and B. For W = 5 in B and −4 in A, the mean of W equals nine times the excess of the B share over 4/9. The increase from the radio label to the ACT label equals nine times the A-to-B share less nine times the B-to-A share, with shares normalized to the **entire** excess. The [full table](../results/radio_flow.csv) includes alternate tie handling, 40″ apertures, displaced controls in their original sky coordinates and source subsets.

| Survey | Radio A, ACT B | Radio B, ACT A | Radio W | ACT W | Increase in B share, percentage points |
|---|---:|---:|---:|---:|---:|
| NVSS | 0.11983 | 0.09059 | 0.06485 | 0.32798 | 2.92 ± 0.52 |
| SUMSS | 0.13970 | 0.11655 | 0.01668 | 0.22502 | 2.31 ± 0.95 |

Both surveys show more B share for ACT than for the measured radio counterpart. Moving all tied positions to the low or high side changes the inferred increase to 2.89–2.95 and 2.18–2.45 percentage points respectively. This classification mismatch could arise from uncertainty in either measurement, anisotropic recovery of faint or multiple sources, selection of isolated holes or processing of pixel positions. External radio phases do not establish uniform underlying sources or prove migration from one class to another.

## Reproduction

Use [the guarded project setup](../research/storage.md), existing [radio pair inputs](radio_validation.md) and the eRASS1 pair cache. Run `radio_external radio_flow` in order and then the [brightness and figure stages](radio_flux.md). The direct [raster test](../tests/test_radio_external.py) exercises seam wrapping, footprints and phase-preserving displacements. An initial test used the wrong compass index for a diagonal. The fixture now verifies all nine slots.
