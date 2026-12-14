# Radio counterparts distinguish classes of ACT source masks

14 December 2026 · Z47 · [Frozen tests](../research/lattice_radio_plan.md) · [Radio table provenance](../research/radio_inputs.md) · [Positions and checks](radio_validation.md) · [Discovery](lattice.md)

**Knowing two integers from a released ACT source mask predicts the chance-subtracted number of associated radio detections.** Single holes in a sparsely populated set of grid classes have about 1.76 times the excess of 1.4 GHz components seen in the other classes, 0.747 versus 0.425. A separate southern survey at 843 MHz gives a ratio of about 1.79. The much more numerous holes in the denser classes also carry a positive **total** radio modulation. This combination suggests that using all holes as exchangeable tracers of astrophysical objects can introduce a strong selection effect.

The predictions and primary choices were committed at `8355fb4` before either radio catalog was downloaded. The analysis was motivated by [the integer pattern and western X-ray associations](lattice.md). The two radio surveys supply new measurements on separate sky from one another. Radio, X-ray and optical data can include some of the same physical objects.

## A rule that can be applied without the input source catalog

Use the [ACT DR6.02 NILC source-subtraction mask](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html). Select only [isolated single disks](exclusion_method.md) fully inside the footprint, without any inpainting overlap, at |Galactic latitude| > 20°. For the center of each disk, use zero-based array indices x and y **in the mask itself**.

```python
class_A = (x % 3 == 1) | (y % 3 == 1)
class_B = ~class_A  # for Boolean arrays
ra_match = ((21600 - x - 0.5) / 120) % 360
dec_match = (y + 0.5 - 7560) / 120
```

The last two lines give degrees and implement the previous [association correction](astrometry.md). Keep the original mask for its intended pixel exclusion. The two classes are a fixed property of the array indexing. An equivalent sky definition requires the exact WCS, including the half-row difference between mask and science products.

Count each radio component within 40″ of the matching position, subtracting the average of eight equal caps 10′ away. Include every catalog entry regardless of flux or shape. For [NVSS](https://heasarc.gsfc.nasa.gov/W3Browse/radio-catalog/nvss.html) use Dec ≥ −34.5° and for [SUMSS](https://heasarc.gsfc.nasa.gov/W3Browse/radio-catalog/sumss.html) use Dec < −35.5°, evaluated at the native center. This leaves a 1° gap. The catalogs differ in sensitivity and source definition. The two sky areas need not have the same underlying populations.

## First prediction · higher rate for A

Average the A and B means in geographic cells containing both classes. Use the same weights nA nB / (nA + nB) for both means. The first two columns below count fields entering this comparison. The intervals resample the common cells, preserving both classes together.

| Survey | A fields | B fields | A rate | B rate | A less B ± SE | 95% regional interval |
|---|---:|---:|---:|---:|---:|---:|
| NVSS | 7,006 | 11,434 | 0.747 | 0.425 | +0.3226 ± 0.0079 | [0.3073, 0.3383] |
| SUMSS | 2,426 | 3,930 | 0.606 | 0.339 | +0.2670 ± 0.0137 | [0.2402, 0.2940] |

The background differences themselves are −0.0009 ± 0.0008 and +0.0020 ± 0.0009. Requiring exactly one radio entry per aperture gives +0.315 and +0.262. With much smaller 1° local comparisons the estimates are +0.305 and +0.261. With 18′ controls they are +0.322 and +0.269. Thus neither the control term nor repeated counts in a few apertures can easily account for this contrast. [Sensitivity checks](../results/radio_sensitivity.csv)

![Field counts and association rates by aligned class, and the two signed tests in the two radio surveys.](../figures/radio_classes.png)

The plots align the two high-occupancy residues to expose their [geographic reversal](lattice.md). Class 1 stays fixed. The low occupancy 1,1 cell has 0.807 NVSS excess components per hole compared with 0.337 in 0,0. SUMSS gives 0.657 and 0.260. [Native rates](../results/radio_rates.csv) · [Aligned rates](../results/radio_aligned.csv). In c and f only the top estimate is a within-region rate contrast. All remaining rows are periodic responses. Primary bars are block bootstrap intervals and diagnostic bars are 1.96 SE.

## Second prediction · positive response of the count modulation

A source of uniformly distributed counterparts would contribute about as many **total excess pairs per residue combination** to A as to B even when many more holes fall in B. This provides a distinct null. Weight each B field by +5 and each A field by −4. Divide the signed total of the excess counts by the signed total of the fields. This tests whether a periodicity in the number of holes also occurs in the number of associated radio detections. It includes single-class geographic cells.

| Survey | All holes | Total on | Expected background | Signed excess / signed fields | Response ± SE | 95% regional interval |
|---|---:|---:|---:|---:|---:|---:|
| NVSS | 18,460 | 10,419 | 371.125 | 3,170.5 / 29,228 | +0.1085 ± 0.0134 | [0.0809, 0.1345] |
| SUMSS | 6,372 | 2,854 | 64.625 | 683.125 / 10,026 | +0.0681 ± 0.0216 | [0.0240, 0.1090] |

Both responses are positive and much smaller than the overall rates of 0.544 and 0.438. The adjusted sign probabilities are **0.00004** for each A vs B test, **0.00004** for the NVSS signed test and **0.00368** for the SUMSS signed test. Three reach the Monte Carlo resolution after adjustment. The latter probability corresponds to 367 exceedances before the plus-one correction. Holm covers the four prespecified two-sided tests together. It does not cover earlier discovery, shared systematics or the follow-up diagnostics. [All four results](../results/radio_test.csv) · [Regional contributions](../results/radio_blocks.csv)

## What should change in an analysis?

* **When constructing a source sample**, keep the morphology and integer class. A sparse class can provide many radio associations per selected field. The ratios refer to expected **excess counts**, with possible multiplicity and clustering. They are unsuitable as individual source probabilities.
* **When testing a mask simulation**, check both the 3 × 3 counts and their dependence on sky coordinates. For an association analysis also check the marks. Drawing uniform source positions can pass total area tests and fail these diagnostics. The [pixel calculation](lattice_model.md#why-the-raw-pixel-image-looks-different) explains why looking at the binary raster alone gives a weak, reversed modulation.
* **When discussing purity**, the signed response is descriptive. Physical populations, noise, threshold selection, source finding and quantized positions can all contribute. Evidence against a single response across all nine cells and the geographic exceptions are [reported separately](radio_validation.md). Nothing here determines the number of real mm sources, the fraction of spurious detections or a correction for CMB power spectra.

The [validation and reproduction notes](radio_validation.md) include a second match with independent celestial-coordinate calculations, flux and angular checks and earlier positional predictions.
