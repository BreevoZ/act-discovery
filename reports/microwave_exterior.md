# Directional information outside the ACT source holes

14 December 2026 · Z56 · [Plan d221c35](../research/microwave_exterior_plan.md) · [Profile checks cb0dba5](../research/microwave_exterior_profile_plan.md) · [Methods and numerical checks](microwave_exterior_method.md) · [Inside the mask](microwave_label.md)

**There is a weak directional association on the retained sky, concentrated close to the holes.** On 12,043 fully covered fields a four-map model scores higher on the actual mask assignments than on locally shuffled labels in both sky areas. But the prespecified model **falls short of a consistent gain over class frequencies**. It loses slightly in one area and gains little in the other. Correct classifications are practically unchanged. The strong predictability inside a hole does not persist at the same level outside it.

We find a dipole at 4–5′ in the difference of two versions of the Compton-y map, with the same sign in both areas. Testing a simple explanation by an offset radial profile leaves no individually compelling residual after adjustment. This diagnostic cannot determine the bias to a galaxy stack or a CMB spectrum.

## What was withheld?

Take the [four-way prediction problem](microwave_label.md). We know the common corner of four possible source-mask centers but withhold which center is present. Given the sky around that one point, can we predict the actual label? Require all four placements to pass the strict geometry checks. Every fitted pixel at 4–8′ is clear of subtraction and inpainting in **both** neighboring mask rows. Every such pixel would remain outside any of the four disk placements. The estimator reads no excluded science pixel. There are 9,036 eligible fields in the NVSS area and 3,007 in the SUMSS area, with 8,456,978 pixel uses between them. Pixel counts need not be independent. [Selection and area audit](../results/microwave_exterior_coverage.csv)

Use all four [ACT DR6.02 needlet ILC maps](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html). Fit the two components of a dipole in each 1′ ring while projecting out a constant and radial slope. T is tSZ-deprojected temperature. Δy is standard y **minus** CIB-deprojected y throughout this report. The sign convention is fixed even when an unconstrained prediction model could absorb an overall sign reversal.

![Exterior transfer scores, associations relative to shuffled labels, and dipoles of the y difference compared with radial translations.](../figures/microwave_exterior.png)

Panel a compares the primary four-map predictor and three exploratory simplifications against the same counts model. Panel b measures alignment separately. Panels c and d compare the signed difference dipole to the profile prediction. Horizontal displacements in c and d separate points in the same bin. Whiskers show 1.96 geographic deletion SE, with training refits in a and fixed trained predictors in b. [PDF](../figures/microwave_exterior.pdf)

## How the predictor can beat shuffling and lose to counts

Train in one footprint, predict in the other. Compare average log₂ probability assigned to the true label, in thousandths of a bit per field. The gain is for the full model relative to the named alternative. For the last two columns we keep the trained model fixed. Reassign whole labels within observed 6° sky cells, orientation sectors and binary radio status at the common location.

| Test sky | Against | Gain ± joint SE | Mean on shuffles¹ | Observed − mean | Holm p² |
|---|---|---:|---:|---:|---:|
| NVSS | Counts | −1.24 ± 4.41 | −12.20 | +10.96 | 0.00020 |
| NVSS | T | −0.92 ± 4.11 | −11.55 | +10.63 | 0.00020 |
| SUMSS | Counts | +2.95 ± 2.66 | −4.22 | +7.17 | 0.00120 |
| SUMSS | T | +3.09 ± 2.63 | −4.08 | +7.18 | 0.00120 |

¹ Exact conditional expectation. ² Upper-tail probabilities from 19,999 shuffles for association, adjusted across four comparisons. These probabilities do **not** test whether the gain over the simple model is positive. The joint errors include geographic variation in training. [Test results](../results/microwave_exterior_test.csv) · [Deletions](../results/microwave_exterior_deletions.csv)

The shuffled score includes the cost of predicting a nonuniform distribution in the absence of the correct local alignment. In NVSS the association is smaller than this cost. Training there uses the smaller SUMSS sample. The 16 exterior slope coefficients can fit fluctuations in that sample. Label frequencies alone predict 34.66% and 35.68% correctly in NVSS and SUMSS. The full model gives 34.42% and 35.78%. Class-balanced accuracy rises from 25% only to 25.11% and 25.12%. [Metrics](../results/microwave_exterior_metrics.csv) · [Confidence](../results/microwave_exterior_confidence.csv) · [Confusion](../results/microwave_exterior_confusion.csv)

**Checks on the alignment.** For the comparison with counts, the excess above the shuffle mean is +10.96 ± 1.98 and +7.17 ± 2.34 in these same units at fixed fits. Retraining with 5–8′ pixels only gives +2.42 ± 1.64 and +2.33 ± 1.66. Using 8–12′ gives −1.71 ± 2.14 and −1.56 ± 1.34. On the same sites 4–8′ still gives +10.67 and +8.01. Perpendicular projections and positions displaced by 60 coordinate arcminutes show little alignment. It is stronger among fields without a radio match. [Checks](../results/microwave_exterior_checks.csv) · [Larger geographic deletions](../results/microwave_exterior_grids.csv)

**Exploratory simplification.** Dropping the lower-resolution triple-deprojected map increases the observed gains in both areas. Using only Δy and T gives +6.01 ± 2.14 and +4.75 ± 2.35 thousandths of a bit, with full retraining uncertainty. We chose these [smaller fits](../results/microwave_exterior_reduced.csv) after inspecting both regions. The uncertainties do not cover this model search. [Next test on other holes](../research/microwave_axis_plan.md).

## Could a slightly displaced radial profile produce the association?

The half-step matching position is offset from the common point by ±15 coordinate arcsec in each direction. A radial image profile centered at the matching position therefore predicts a dipole at the corner. Compare the two using locally balanced signs and the within-ring radial derivative. Positive means brighter in the assigned direction. Units are 10⁻⁹ in Δy.

| Radius | NVSS measured | Offset prediction | Residual ± SE | SUMSS measured | Offset prediction | Residual ± SE |
|---|---:|---:|---:|---:|---:|---:|
| 4–5′ | +32.7 ± 5.9 | +17.0 | +15.7 ± 7.7 | +22.3 ± 11.0 | +2.6 | +19.7 ± 13.0 |
| 5–6′ | −17.0 ± 5.1 | −9.7 | −7.4 ± 6.7 | −10.6 ± 9.3 | +1.5 | −12.1 ± 11.3 |
| 6–7′ | −7.1 ± 4.8 | −7.6 | +0.5 ± 6.1 | −8.6 ± 9.0 | −12.0 | +3.4 ± 10.3 |
| 7–8′ | −8.3 ± 4.5 | −8.0 | −0.3 ± 5.8 | −9.4 ± 8.8 | −11.2 | +1.8 ± 10.1 |

Only the first NVSS amplitude survives Holm adjustment across the [48 follow-up comparisons](../results/microwave_exterior_profile_test.csv), with p = 0.00048. The second gives 0.05264. All residuals give adjusted p ≥ 0.69. This does not validate an exact radial law. There are sizable uncertainties and the approximation ignores shape variation within a ring. The [split profiles](../results/microwave_exterior_profile.csv) give 4–5′ amplitudes of +44.7 ± 7.5 and +42.2 ± 12.9 among misses. The same comparison among hits gives +15.1 ± 9.5 and −20.6 ± 21.6. These subdivisions were explored in the same data.

The result concerns retained pixels in a **difference** of two ILC estimates. If they respond identically to thermal SZ, that contribution cancels. Selection on sky fluctuations, different filtering and noise, foreground emission and processing near fitted sources can all matter. A universal correction or a claim of detected gas would require additional evidence. [Estimator, assumptions and reproduction](microwave_exterior_method.md)
