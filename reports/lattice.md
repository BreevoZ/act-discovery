# A three-pixel pattern predicts which ACT subtraction holes have counterparts

14 December 2026 · Z46 · [Independent radio tests](radio.md) · [Model and falsification](lattice_model.md) · [Discovery scan](registration_phase.md) · [Geometry](exclusion.md)

**The position of a source mask center modulo three predicts the abundance of associated objects.** The scarcely occupied classes of ACT DR6.02 subtraction holes have more X-ray counterparts per hole. Red-galaxy evidence on a separate area is weaker. The [subsequent radio tests](radio.md) were fixed before acquiring the two radio catalogs.

This is a property of the released ACT selection. It should matter when using holes as proxies for source positions or simulating source masks. A periodic pattern in the coordinates of a processed survey is poor evidence for a preferred angular scale of the universe. We have no direct measurement of how the input catalogs were discretized or of the fraction of false sources.

## Find it without reconstructing a catalog

Use the [ACT DR6.02 source-subtraction mask](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) before imposing a footprint. Use **zero-based array indices** x for column increasing westward and y for row increasing northward. Count failed-pixel islands with eight-neighbor connectivity. Work with two overlapping longitude charts, keeping each island in the chart containing its midpoint. A width and height test, reflection symmetry about the center column and one continuous run per row give 36,832 nearly isolated S islands. Six cross the seam. No disk fitting is required.

| Index remainder modulo 3 | 0 | 1 | 2 |
|---|---:|---:|---:|
| Center column | 14,142 | 8,566 | 14,124 |
| Center row | 14,549 | 7,933 | 14,350 |

[Original image counts](../results/lattice_raw.csv) · [Individual boxes](../results/lattice_boxes.csv) · [Image test](../src/actx/lattice_raw.py)

The [exact spherical inversion](exclusion_method.md) gives 36,678 isolated single S disks. Their corresponding **column** counts are 14,100, 8,500 and 14,078. The **row** counts are 14,496, 7,900 and 14,282. The earlier [period search](registration_phase.md#a-different-periodicity-in-the-integer-centers) first identified this period in 26,053 singles entirely on the footprint and free of any inpainting I overlap. The full-image check is a verification using different code on the same data.

![Directional reversals in coarse strips, native and aligned cell counts and residuals from a two-part fit.](../figures/lattice_geography.png)

Panels a and b show the fraction in remainder 0 less the fraction in remainder 2 with 1 SE from geographic deletions. RA is wrapped to ±180°. The two most abundant classes switch near RA +10° and Dec −5°. With a one-transition fit that maximizes the signed imbalance between complete triples, the estimates are +11.125° and −4.975°. Two spatial halves give +11.2° and +11.125°, −4.975° and −5.05°. These are fitted grid steps, far more precise numerically than the uncertainty on any physical boundary. One of four transverse subsamples favors +3.125° in RA. See [strip estimates](../results/lattice_stripes.csv) and [sample dependence](../results/lattice_steps.csv).

For display and modeling call the favored class 0. Exchange native classes 0 and 2 for columns at 10° ≤ RA < 180° on [0°,360°), and for rows at Dec < −5°. Class 1 stays fixed. The aligned 0,0 cell has 7,901 centers compared with 2,436 in 1,1. The original and aligned tables have the same 36,678 objects. Panel e shows the residuals of a [uniform plus separable model](lattice_model.md). These coarse orientations were chosen from histograms. The class A/B tests below are invariant to these exchanges.

## Counterparts at a fixed translation

Select exact single S disks inside the footprint and clear of I. Use the [fixed half steps](astrometry.md) when matching, while computing classes at the unchanged disk center. **A** contains sites where x or y has remainder 1. **B** contains the four remaining combinations. Estimate the difference within 6° sky cells containing both, weighting cell means by nA nB / (nA + nB). This is also the fixed-effect regression coefficient of a binary A indicator.

In the western X-ray discovery sky, use detections of zero extent in [eRASS1 MAIN](https://heasarc.gsfc.nasa.gov/W3Browse/erosita/erass1main.html) within 40″. Subtract the mean at eight displaced positions 10′ away. Among 14,092 matched fields, A gives 0.2931 and B 0.1711 excess pairs per field, a difference of +0.1220 ± 0.0072. The control difference is +0.00138 ± 0.00083. The class rule was chosen after seeing these X-ray data.

![Raw three-class X-ray counts and rates, with a separate DESI check and signed X-ray contrasts.](../figures/lattice_matches.png)

Panels a to c use all 14,112 western singles, including 20 outside common sky-cell support. Counts vary much more across the nine classes than does the number of excess counterparts. Mean offsets vary only weakly. The fitted westward RA shifts are 15.01 ± 0.40″ for A and 15.33 ± 0.48″ for B. The northward shifts are 14.36 ± 0.40″ and 13.96 ± 0.42″. [Position fits and moments](../results/lattice_positions.csv) · [Unpooled nine-cell rates](../results/lattice_rates.csv)

## Test on the other side of the Galaxy

Before splitting [DESI DR1](https://data.desi.lbl.gov/public/dr1/survey/catalogs/dr1/LSS/iron/LSScats/v1.5/) matches by residue, fix a single [eastern LRG test](../research/lattice_optical_plan.md). Use the 14″ Gaussian within 60″ and subtract the eight controls. We previously used these spectra to study the overall position and the one-pixel phase. They are disjoint from the X-ray discovery region.

| Score per thousand fields | A | B | Difference ± SE |
|---|---:|---:|---:|
| Red galaxies east, primary | 17.88 | 12.00 | +5.87 ± 2.98 |
| Red galaxies west | 16.53 | 7.56 | +8.97 ± 2.30 |
| Emission-line galaxies east | −0.24 | −1.28 | +1.03 ± 1.56 |
| Emission-line galaxies west | −0.50 | −1.95 | +1.45 ± 1.59 |

For the primary test there are 4,049 A and 6,794 B in 196 common cells. Only 133 cells have a nonzero net difference. The 9,999-draw spatial interval is [0.10, 11.75] per thousand. The two-sided 99,999-draw sign reference gives p = 0.04912, with Monte Carlo SE about 0.00068. The direct difference at the center contributes +4.67 per thousand and the background difference contributes another +1.20. With survey weights the difference is +4.40 ± 3.17. A 40″ count gives +4.11 ± 6.08. The primary result is marginal and the background contribution warrants caution. The western score supports the same sign on previously explored sky. The emission-line sample shows no persuasive difference.

[Prespecified test and diagnostics](../results/lattice_test.csv) · [Per-block scores](../results/lattice_blocks.csv) · [Weights, redshifts, placebos and cells](../results/lattice_contrast.csv)

Panels d and e show estimates with 1.96 spatial SE. Panel e uses the [signed modulation ratio](lattice_model.md#mark-the-pattern-with-an-external-observation). Faint and bright split the X-ray catalog below and at or above 20 counts. Regional bootstrap inference assumes representative spatial units. Random signs assume conditionally symmetric independent contributions. Neither method accounts for all earlier research choices or common instrumental effects.

[Reproduction and limits](lattice_model.md#reproduction)
