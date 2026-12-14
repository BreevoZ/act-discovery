# An exterior predictor fails to transfer to one-axis ACT holes

14 December 2026 · Z57 · [Plan bb93dbe](../research/microwave_axis_plan.md) · [Paired checks f3b0c51](../research/microwave_reflection_plan.md) · [Reflection method](microwave_reflection.md)

**The directional model that looked promising outside one set of ACT masks loses to a counts-only prediction in both areas on a second population.** The losses are small and uncertain. In direct comparisons the differences between populations also fall short of convincing evidence after adjustment. This limits the interpretation of an exploratory improvement found after simplifying the [first exterior model](microwave_exterior.md).

## A test at distinct sites

In the released [ACT DR6.02 NILC masks](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html), the location of an isolated disk modulo three native pixels gives [information about its counterparts](radio.md). The earlier four-label classifier used B holes, where both coordinates have remainder 0 or 2. Here we use A holes with **exactly one** coordinate having remainder 1. The other coordinate, called active, can have either of the two signs s, positive at remainder 0 and negative at 2. We withhold this sign. The assignments along the two axes are pooled only after projecting onto the appropriate axis at each site.

The two candidates share a position at the active multiple of three, with half a pixel added on the fixed axis. As before, transform this coordinate into the science images with the half-row WCS correction. Require [common eligibility](microwave_label_checks.md) and entirely clear 4–8′ rings. Of 7,812 candidates, 7,359 pass the buffered geometry checks and 6,194 also have complete annuli. The hit fractions for a radio component within 40″ at these locations are 71.9% in NVSS and 59.1% in SUMSS, compared with 39.7% and 31.6% for B. [Coverage](../results/microwave_axis_coverage.csv)

A west-active site can have meridian pixels exactly on integer arcminute boundaries. Use lower-inclusive, upper-exclusive annuli, with a numerical tolerance of 10⁻⁹ arcmin in the pixel calculation. An [independent WCS implementation](../src/actx/microwave_axis_verify.py) evaluates meridian distances from the row difference. It gives identical ring sizes, coverage decisions and strict mask support in 371 sites, covering 1,484 rings. All regression coefficients agree to better than 3 × 10⁻⁹ in analysis units. [Audit](../results/microwave_axis_audit.csv)

## Lock the weights and test on the other sky

Train on B holes in the **other** geographic footprint, using standard minus CIB-deprojected y (Δy) and tSZ-deprojected temperature T, four radii each. Use the area-weighted [dipole amplitudes](microwave_exterior_method.md). Divide Δy by 2 × 10⁻⁶ and T by 20 μK. Compute the baseline class frequencies from A holes on that training sky separately by active axis, with the [fixed geographic orientation](lattice.md). Add the trained B linear predictor along the active axis to the two log frequencies with opposite signs, multiplying by the candidate native sign s and the west cosine factor where appropriate. Normalize across the two choices. We apply the B slopes without recalibration. [Slopes and priors](../results/microwave_axis_slopes.csv)

| Test area | Fields | Log gain, 10⁻³ bits ± SE | Holm p | Δy dipole at 4–5′, 10⁻⁹ ± SE | Holm p |
|---|---:|---:|---:|---:|---:|
| NVSS | 4,610 | −1.00 ± 2.22 | 0.115 | +10.6 ± 12.3 | 0.594 |
| SUMSS | 1,584 | −3.55 ± 2.63 | 0.734 | +7.4 ± 22.0 | 0.734 |

[Primary tests](../results/microwave_axis_test.csv) · [Predictions and geographic refits](../src/actx/microwave_axis.py). The log gain is transfer less baseline. The dipole projects the sign-centered amplitude along the active axis at the common position. Geographic deletions refit the training B slopes and A intercepts and remove test fields in the same region. The conclusions are similar with [12° and shifted 18° cells](../results/microwave_axis_grids.csv). [Deletion table](../results/microwave_axis_deletions.csv)

Upper-tail p values compare with 19,999 shuffles of whole labels within 6° sky cell, axis, both orientation signs and radio status. They measure alignment above chance with the actual conditional label frequencies. As in B, this can occur with a loss in absolute prediction. In NVSS the shuffle mean is −3.65 thousandths of a bit and the unadjusted p for the observed score is 0.0287. None of the four tests passes Holm adjustment. The A test used distinct holes, although the fields can share surrounding sky and earlier work examined other statistics of both samples. Spatial variation within strata could affect the calibration.

Accuracy changes from 52.67% to 52.60% in NVSS and from 55.62% to 52.78% in SUMSS. Class-balanced accuracy ends at 50.38% and 49.54%. Both Brier scores increase slightly. No clear recovery appears on splitting by axis or radio status. [Metrics](../results/microwave_axis_metrics.csv) · [Conditional checks](../results/microwave_axis_checks.csv)

![One-axis prediction, matched amplitude differences, and mirror pairs at three centers.](../figures/microwave_axis.png)

Whiskers give 1.96 regional SE. The first row of panel a includes training variation. Its other rows hold fits fixed. Panel b adds radio status in the second row and restricts to misses or hits in the last two rows. The bottom panels show [pair estimates](microwave_reflection.md) in the trial-centered ring on shared admissible sky. [PDF](../figures/microwave_axis.pdf)

## Can the two populations be distinguished?

A model failing to generalize does not imply different dipole strengths. Test that contrast explicitly. Compare A active axes with the same axes of B within common 6° cells, both geographic orientation signs and axis, then repeat matching also on radio status. Each B site can contribute both axes to the same deleted region. For either sample in a stratum define z as s minus its mean, and c as cos(Dec) for west or 1 for north. Normalize by W = Σ z s c. Use Σ z times the active-axis dipole divided by W. For the score comparison use Σ z c times the fitted linear projection divided by W and by ln(2). The latter measures alignment after centering the signs. It omits the normalization needed to score probabilities. Weight B minus A stratum contrasts by Wₐ Wᵦ/(Wₐ + Wᵦ), requiring both weights to be positive.

| Combined areas | Δy dipole B − A, 10⁻⁹ | Alignment B − A, 10⁻³ bits per W |
|---|---:|---:|
| Match sky and axis | +18.5 ± 11.0 | +4.86 ± 1.72 |
| Include radio status | +12.5 ± 12.4 | +3.15 ± 1.94 |

The [12 comparisons](../results/microwave_axis_matched_test.csv) cover both measures, both matching schemes and each area separately plus their union. The smallest adjusted sign probability is 0.057, for pooled alignment before matching on radio. Conditional on the trained slopes, regional errors and sign references ignore uncertainty in those slopes, including their dependence across transfer directions. Shared support and weights also change when matching on radio. The attenuation therefore gives no causal estimate of a radio selection effect. [Matching code](../src/actx/microwave_axis_match.py) · [All contrasts](../results/microwave_axis_matched.csv) · [Tests of circular profiles and reproduction](microwave_reflection.md)
