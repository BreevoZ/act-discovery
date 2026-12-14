# Predicting the position of an ACT source hole from the sky at one fixed point

14 December 2026 · Z55 · [Test design at f94330c](../research/microwave_label_plan.md) · [Assumptions and controls](microwave_label_checks.md) · [Why use a common corner?](microwave_corner.md)

**Even where the average directed gradient nearly cancels, individual gradients predict the choice between four adjacent mask centers.** For fields without a radio entry within 40″, a four-map model gets 50.5% and 47.8% right on two different test areas. A model using only the four local-grid class frequencies gets 38.5% on each. All four candidate labels use exactly the same patch of [ACT DR6.02 NILC sky](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html). This comparison is conditional on being given the shared corner of an eligible hole.

The most instructive follow-up is a **map difference**. The gradient of CIB-deprojected y minus standard y recovers 89% of the full model's log-score improvement in the no-match samples. In mock skies containing a simulated source in temperature alone, the other three maps can also improve its localization through correlated backgrounds. It would be unsafe to interpret score increments as emitted power in separate sky components.

![Accuracy, gain in log probability, predictors in radio misses, and simulated uniform positions.](../figures/microwave_label.png)

Colors identify the test area. Bars give 1.96 times the joint regional SE in panel b, 1.96 times the test-only SE in panel c and 1.96 times the standard deviation among 32 simulations in panel d. [PDF](../figures/microwave_label.pdf)

## The prediction task

Use the [single, isolated subtraction holes](exclusion_method.md) on the footprint, without overlapping inpainting, at |Galactic latitude| > 20°, passing the [3′ microwave aperture cuts](microwave.md). Keep [class B](radio.md). Both integer coordinates have remainder 0 or 2 modulo three. The four possible labels at each corner have native signs + for 0 and − for 2. For each axis, adding one to an index with remainder 2 makes the two candidates coincide. This gives a single location in the mask WCS. A field with corner (X, Y) has original coordinates drawn from {X−1, X} × {Y−1, Y} modulo longitude wrap.

At this one point evaluate geographic orientation, 40″ radio matches and the same [2′ compact aperture derivatives](microwave_shift.md) of four scalar images. The four classes are FF, FO, OF, OO according to whether the west then north sign is favored (F) or other (O) relative to the [count orientation](lattice.md). This orientation was inferred from earlier studies of these data. A miss means no component in the specified catalog at this radius. It does not establish a radio-quiet or false source.

Train separate conditional probability models in the [NVSS and SUMSS coverage areas](radio.md), split by match status. In each row below the entire other area supplies the training examples. The count baseline always picks FF. The temperature model T adds the west and north gradients of the tSZ-deprojected temperature image. The full model adds standard y, CIB-deprojected y and a triple-deprojected y. Each fit uses one pair of derivatives per map and one fitted slope per map shared by both axes. [Implementation](../src/actx/microwave_label.py) · [Coefficients](../results/microwave_label_coefficients.csv)

## Test on a separate part of the sky

The endpoint is the average increase in log₂ probability assigned to the observed class. Positive values favor the four maps. Geographic deletion errors refit the model after each removal.

| Test area | Match | Fields | Gain over counts, bits ± SE | Gain over T, bits ± SE | Correct, count → T → four |
|---|---|---:|---:|---:|---:|
| NVSS | Miss | 6,903 | 0.311 ± 0.014 | 0.072 ± 0.008 | 38.5 → 47.9 → 50.5% |
| SUMSS | Miss | 2,689 | 0.257 ± 0.012 | 0.063 ± 0.008 | 38.5 → 46.3 → 47.8% |
| NVSS | Hit | 4,543 | 0.208 ± 0.013 | 0.120 ± 0.012 | 28.4 → 36.9 → 43.0% |
| SUMSS | Hit | 1,254 | 0.165 ± 0.016 | 0.115 ± 0.015 | 27.9 → 35.3 → 40.0% |

[Eight comparisons](../results/microwave_label_test.csv) · [Region deletions](../results/microwave_label_deletions.csv) · [Proper scores and accuracy](../results/microwave_label_metrics.csv). All eight two-sided sign references reach the Monte Carlo floor, 0.00001 or 0.00008 after Holm adjustment. The two transfer directions reuse the same data. Earlier work on both areas motivated this question, the chosen maps, sky orientation and aperture. The probabilities only describe this exploratory family, and rely on approximate regional independence and symmetry.

**Calibration is imperfect.** In NVSS misses the full model assigns its top label 53.0% probability on average, about 2.5 percentage points above the observed accuracy. The 1,119 predictions between 62.5% and 75% confidence yield 63.4% correct against 68.1% predicted. In SUMSS hits just one prediction exceeds 75% confidence. Averaging recall equally over classes gives 46.4%, 40.6%, 42.6% and 39.3% in table order against 25% for the baseline. The Brier score also improves in each comparison. [Binned reliability](../results/microwave_label_confidence.csv) · [Confusion tables](../results/microwave_label_confusion.csv)

## Which maps help?

As an exploratory decomposition, refit all 16 subsets. Compare their held-out log scores, then consider fixed map differences. Values below are bits gained over counts.

| Test area | Match | Standard y | CIB-deprojected y | Their difference | T | Three y maps | All |
|---|---|---:|---:|---:|---:|---:|---:|
| NVSS | Miss | 0.041 | 0.024 | 0.277 | 0.238 | 0.299 | 0.311 |
| SUMSS | Miss | 0.033 | 0.017 | 0.228 | 0.195 | 0.243 | 0.257 |
| NVSS | Hit | 0.116 | 0.005 | 0.111 | 0.088 | 0.198 | 0.208 |
| SUMSS | Hit | 0.097 | 0.010 | 0.081 | 0.050 | 0.161 | 0.165 |

[All subsets](../results/microwave_label_subsets.csv) · [Contributions by order of entry](../results/microwave_label_increments.csv). For misses both training areas give negative coefficients for y and positive for CIB-deprojected y, consistent with a useful difference. Across all 24 orders, the average contribution from the triple-deprojected map is near zero. In NVSS misses dropping it actually improves the test score by 0.0042 ± 0.0017 bits at fixed fits. The [nominal high-multipole response](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) falls much earlier in this map. Differencing two versions of y should suppress a component with identical response in both. Foreground response, effective transfer, noise, filtering and subtraction can all change. This result cannot identify the spectral energy distribution of a residual.

[Rotations, displaced positions, geographic cross-fitting and injection tests](microwave_label_checks.md) delimit the result. All observed gradients here are **inside the intended source exclusions**. A use of this procedure is to test whether a simulation reproduces the relationship of the mask to the processed images. The result alone says nothing quantitative about leakage into unmasked CMB or gas measurements.
