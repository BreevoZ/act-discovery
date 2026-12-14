# Radio pointing, microwave prediction and the cost of changing labels

14 December 2026 · Z82 · [Prediction protocol](../research/radio_act_phase_plan.md) at f49378c · [Inverse check and coupling](radio_act_inverse.md)

**Held-out ACT predictions move little under a fixed radio correction.** The change in mean log score is +0.000410 for the presence of a mask center and +0.000323 for actual rejection. Both intervals include zero. A separate effect is easier to see. At fixed observed spectral index, the chance of finding a mask center depends on position within the SUMSS pointing pattern. The estimated association halves under the same correction.

![Held-out log-score changes, cross-strip mean errors, residual spatial effects and changes to clearance at fixed sample membership](../figures/radio_act_phase.png)

Panel a shows paired gains with the two-test envelopes. Only S2 was primary. S1 uses overlapping sky. In b, S and N identify the **test** strip. In c, marks denote within-cell probability slopes relative to the signed template. Panel d shows the change in the bright flat-minus-steep contrast and the faint slope per +0.5 in spectral index. Both use source clearance less control clearance. Panels c and d have descriptive 95% spatial envelopes. pp denotes percentage points. [PDF](../figures/radio_act_phase.pdf)

## What changed

Use the 5,235 [brighter pairs](radio_spectrum.md) and 3,305 [fainter pairs](radio_fainter.md) with at least two eligible 24′ controls. These are reciprocally matched and isolated SUMSS and NVSS sources in two southern strips. The two labels are presence of a [translated source-mask disk center](radio_fainter.md) within 40″ and actual rejection by the [ACT DR6.02 source mask](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) at 3.7′ clearance. Center presence implies rejection in every case. Among 8,540 distinct pairs, 1,011 have a center and 1,810 are rejected. The geometric labels need not identify a physical counterpart.

[Radio comparison S2](racs_compare.md) gave a slope $g=-0.030846$ per deg² in log SUMSS/RACS flux against the [signed pointing variable Q](radio_parity.md). It uses separate declinations and no common SUMSS row. For an illustrative multiplicative correction $\exp(-gQ)$ to the 843 MHz flux the 843–1400 MHz index becomes $\alpha_g=\alpha+gQ/\ln(1400/843)$. Keep all cuts, positions, maps, controls and catalog fluxes unchanged. The original calibration and selection remain in the data. An object missed by the original catalog or either flux threshold cannot enter.

## Prediction on separate strips

Train the [specified logistic model](../src/actx/radio_act_phase.py) on each strip to predict the other, using log NVSS flux and a clipped spectral index with curvature, a hinge at −0.5 and interactions. Refit each raw and adjusted model independently at every paired RA deletion. The seven partitions use 6°, 12°, 18° and 24° widths, with half-width shifts for the last three. The numbers of occupied regions range from 8 to 29. Quote 6° jackknife errors and the outer limits of Student intervals with both tails at 0.0125. They approximate regional variability conditional on the external g and the two particular strips. They cannot sample the variance of selecting new strips.

|Held-out quantity|Center|Rejection|
|---|---:|---:|
|Raw negative log score per source|0.277206|0.468681|
|Gain with S2|+0.000410 ± 0.000315|+0.000323 ± 0.000247|
|Two-test envelope|[−0.000564, +0.001385]|[−0.000478, +0.001123]|
|Range of gains on deleting one region|+0.000177 to +0.000637|+0.000068 to +0.000513|
|Reduction in mean squared probability error|0.000095|0.000125|
|Mean absolute change in probability|0.549 pp|0.500 pp|
|Gain with reversed sign|−0.000825|−0.000521|
|Gain with overlapping S1 calibration|+0.000432|+0.000406|
|Gain on omitting the spectrum|−0.054813|−0.028697|

All S2 deletion gains are positive. Those training sets overlap heavily and the joint interval still permits losses. The spectral feature itself carries much more information. For centers, the gain is +0.000798 predicting south and +0.000072 predicting north. Predictions with the original index average 8.91% in the south and 15.74% in the north, versus observed 11.76% and 11.91%. For rejection the corresponding predictions are 18.53% and 24.93%, versus 21.29% and 21.11%. S2 changes all four mean predictions by at most 0.11 pp. A broad between-strip difference remains a candidate for separate study.

[Tests](../results/radio_act_phase_main.csv) · [Per-strip means](../results/radio_act_phase_summary.csv) · [Reliability bins](../results/radio_act_phase_bins.csv) · [Fitted coefficients](../results/radio_act_phase_model.csv) · [Deletions](../results/radio_act_phase_delete.csv) · [Grids](../results/radio_act_phase_grid.csv)

## Existing associations after the adjustment

The root mean square shift in α is 0.022–0.023 in each mask sample. **100 of 8,540** cross −0.5, with 55 lost and 45 added to the 1,545 originally flat. Rebuild the balanced bright comparison and the continuous faint comparison on the unchanged underlying objects. An originally supported cell can lose support when its last flat member changes label. We recompute the weights and refit the original contrasts first to check alignment. The microwave measurements use the original paired 12′ controls on survivors and the compensated 2.1′ filter.

|Sample|Adjusted clearance effect, pp|Change, pp|Adjusted y, ×10⁻⁶|Adjusted tSZ-deprojected T, μK|
|---|---:|---:|---:|---:|
|Bright south|−36.73 ± 3.40|−0.06 ± 0.53|−0.410 ± 0.182|+1.01 ± 1.58|
|Bright north|−27.95 ± 2.59|+0.18 ± 0.80|−0.426 ± 0.142|−0.34 ± 1.20|
|Faint south|−9.06 ± 1.59|−0.08 ± 0.11|−0.442 ± 0.084|−0.09 ± 0.67|
|Faint north|−9.06 ± 1.41|−0.07 ± 0.09|−0.191 ± 0.075|+0.27 ± 0.55|

The largest temperature shift is +0.831 ± 0.305 μK in the northern bright group, with descriptive envelope [+0.190, +1.472]. Here 27 of 2,098 survivor labels switch. Neither resulting temperature estimate is well determined and the change was one of many secondary comparisons. [Labels and support](../results/radio_act_phase_labels.csv) · [Changes with paired errors](../results/radio_act_phase_change.csv)

## A different question at fixed spectrum

Fit a within-cell linear probability model including Q, the even pointing term, log 1.4 GHz flux and its square. Cells have separate intercepts by strip, 18° RA and nine flux bins. Adding the five spectral terms produces a marked negative slope against Q. If high Q raises the reported α, then two sources of the same reported spectrum can have different intrinsic spectra. A negative slope is possible even with no direct dependence of the microwave survey on SUMSS pointings.

|Predictors beyond geometry and cells|Center slope per deg², pp|Rejection slope per deg², pp|
|---|---:|---:|
|NVSS only|−0.61 [−3.01, +1.78]|−1.33 [−4.52, +1.86]|
|Add raw index|−3.88 [−5.99, −1.78]|−4.25 [−7.39, −1.11]|
|Use S2 index|−1.94 [−4.11, +0.23]|−2.51 [−5.65, +0.62]|
|Use S1 index|−0.40 [−2.63, +1.83]|−1.14 [−4.27, +1.99]|
|Reverse S2|−5.81 [−7.87, −3.75]|−5.96 [−9.12, −2.81]|

These are descriptive 95% envelopes. The spectral association can induce geographic differences when conditioning, even if the average score barely changes. [Conditional fits](../results/radio_act_phase_conditional.csv) · [Source reconstruction](../src/actx/radio_act_phase_sample.py) · [Reclassification code](../src/actx/radio_act_relabel.py) · [Joint reproduction](radio_act_inverse.md)
