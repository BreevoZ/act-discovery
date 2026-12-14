# A radio-only correction for transferring ACT selection between strips

14 December 2026 · Z84 and Z84b · [Fixed cross-validation design](../research/radio_act_transfer_plan.md) at 870f433 · [Previous cross-strip test](radio_act_phase.md)

**Mean predictions move closer to the observed ACT rates in both directions.** In the southern strip the predicted fraction with a source-mask center within 40″ rises from 8.91% to 10.96% (observed 11.76%). In the northern strip the prediction falls from 15.74% to 12.88% (observed 11.91%). The correction uses radio data from outside the predicted sectors. Individual predictions also score better on average. **Both predeclared log-score intervals include zero**, and a separate check allows overshooting the correct mean.

![Declination differences in the two radio surveys, signed prediction errors and cross-validation gains](../figures/radio_act_transfer.png)

In a, SUMSS, peak and NVSS use RACS as denominator. The paired difference uses both partners at the same RACS positions. Panel b uses both endpoints on both test strips. Bars span seven deletion grids, with 95% descriptive radio intervals in a and the two-test critical value in b and c. Only total-flux log gains in c were primary. Teal circles denote center presence and orange squares actual rejection. The five folds in d share training data. [PDF](../figures/radio_act_transfer.pdf)

## An offset learned from radio data

We knew the [radio gradient](radio_gradient.md) and the [opposite signs of the mean prediction errors](radio_act_phase.md) in advance. Use the [RACS-selected S1 sample](racs_compare.md) with declinations −39.5° to −35.5° and −34.5° to −30.5°. Adjust for continuous log RACS flux and separate intercepts by 18° RA and RACS flux bin. The coefficient of the northern indicator estimates the shift Δ in log partner-to-RACS ratio. Of 5,163 SUMSS calibrators, 5,105 occupy 71 cells represented in both strips.

|Northern minus southern log ratio|Estimate ± 6° error|95% envelope|
|---|---:|---:|
|SUMSS integrated / RACS|−0.04406 ± 0.00736|[−0.06871, −0.01942]|
|SUMSS peak / RACS|−0.02847 ± 0.00770|[−0.05413, −0.00281]|
|SUMSS integrated / peak|−0.01560 ± 0.00252|[−0.02399, −0.00720]|
|NVSS integrated / RACS|+0.00250 ± 0.00804|[−0.02228, +0.02729]|
|SUMSS / NVSS on common RACS positions|−0.04775 ± 0.00917|[−0.07840, −0.01709]|

The first value is the sum of the next two before rounding. The change in fitted size contribution accounts for about 35% of the numerical offset. A compact-only restriction gives −0.04529. The full-sample total ratio would imply an index displacement of about +0.087 if due entirely to SUMSS. Gains, fitted size, spectral properties and selection can move together. The measurement alone cannot establish an instrumental origin.

Use 20 RA sectors, withholding every fifth sector and a 0.1° margin from radio calibration in turn. Calibrators never share an NVSS or SUMSS row with the held positions. The five training estimates range from −0.05039 to −0.03913. Add the corresponding Δ divided by $\ln(1400/843)$ to the test α in the north. Subtract it predicting the south. Train on the opposite strip with the raw index, using the previously specified logistic model unchanged. Leave flux and sample membership fixed.

[Source calibration](../src/actx/radio_act_transfer_data.py) · [Fit support and fold estimates](../results/radio_act_transfer_fits.csv) · [Regional uncertainty](../results/radio_act_transfer_radio.csv)

## Individual predictions

Use all 8,540 Z82 sources. The raw and S2 predictions reproduce their earlier pooled scores. In every deletion repeat both radio calibration and ACT training, removing that region from both and retaining a 0.1° buffer in the radio fit. The seven grids include regions occupied only by the calibration samples, giving 13–44 regions. Correlation with sky positions beyond these scales and the variance of a new strip remain outside this estimate. Use both tails at 0.0125.

|Statistic|Center|Rejection|
|---|---:|---:|
|Log gain per source|+0.00619 ± 0.00279|+0.00426 ± 0.00216|
|Spatial envelope|[−0.00420, +0.01659]|[−0.00326, +0.01179]|
|Largest SE across grids|0.00406|0.00294|
|Brier score reduction|0.00196|0.00177|
|Log gain, bright|0.00850|0.00547|
|Log gain, faint|0.00254|0.00234|
|Log gain, test south|0.00497|0.00329|
|Log gain, test north|0.00726|0.00511|
|Omit same RA fold from ACT training|0.00624|0.00438|
|Add the S2 pointing term in both strips|0.00689|0.00475|
|Reverse the offset|−0.01439|−0.00844|

All five fold means are positive for both outcomes. The gains share training data and cannot be treated as ten independent signs. Using only the peak, requiring brighter or more compact calibrators, shifting NVSS as well, or transferring the paired spectral shift preserves positive estimates and inconclusive full envelopes. The combined term was a diagnostic. No tuning on these scores.

[Predictor and score](../src/actx/radio_act_transfer.py) · [Summary](../results/radio_act_transfer_main.csv) · [All directions](../results/radio_act_transfer_mean.csv) · [Reliability bins](../results/radio_act_transfer_bins.csv) · [Grids](../results/radio_act_transfer_grid.csv) · [Paired deletions](../results/radio_act_transfer_delete.csv)

## Can the correction go too far?

The raw and shifted errors in mean rate are small enough that their signs are uncertain. A direct jackknife on the difference in absolute errors, recorded as absolute_gain, gives positive lower bounds throughout. Deleting one region at a time can leave the signs unchanged even when the true corrected mean is on the other side. We therefore added a **post hoc sensitivity check** that treats the cusp at zero explicitly.

For signed errors r and w in raw and shifted mean rates, multiply both by −1 in the south. Set $x=r-w$ and $z=r+w$. Then $|r|-|w|=\mathrm{sign}(xz)\min(|x|,|z|)$. Construct Student rectangles for x and z with eight simultaneous contrasts across both endpoints and both directions. Project each rectangle through that expression and take the outer limits across grids. Negative values allow the absolute error to grow.

|Test strip and label|Raw error, pp|Shifted error, pp|Drop in absolute error, pp|Projected interval, pp|
|---|---:|---:|---:|---:|
|South center|−2.85|−0.80|2.05|[−2.60, +3.89]|
|North center|+3.83|+0.97|2.86|[−3.17, +5.77]|
|South rejection|−2.76|−0.99|1.77|[−3.32, +3.32]|
|North rejection|+3.81|+1.15|2.66|[−5.09, +5.09]|

Errors shown as predicted minus observed in the table. The projection is conservative and also changes the multiplicity allowance. **The apparent reduction is not secure.** Neither a numerical improvement here nor the well-determined radio difference guarantees more accurate ACT predictions elsewhere. [Projection](../src/actx/radio_act_projection.py) · [Signed contrasts](../results/radio_act_transfer_projection.csv) · [Rectangle test](../tests/test_radio_act_projection.py)

## Reproduce

Use [guarded act-research](../research/storage.md) with Z80 and Z82 inputs already present.

~~~bash
python -I -S -B scripts/guarded.py --reserve-mib 144 -- bash scripts/reproduce.sh \
  radio_act_transfer radio_act_projection radio_act_transfer_figures
~~~

[Tests](../tests/test_radio_act_transfer.py) · [Figure](../src/actx/radio_act_transfer_figures.py). Three stages at 7dc8e68 reproduced ten table and figure hashes. The offline suite passed 1,341 tests.
