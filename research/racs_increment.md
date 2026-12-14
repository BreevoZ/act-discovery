# Regional ACT forecasts from repeated radio observations

14 December 2026 · Z87–88 · [Interpretation and tables](../reports/racs_increment.md) · [First plan](racs_increment_plan.md) · [Paired ablations](racs_ablation_plan.md)

## Construction

Start from the [Z85 sample](../reports/racs_epochs.md) with $20\le F<300$ mJy in either structure group. Use [RACS-low1](racs_inputs.md) as the anchor. Load the signed [older matches](../src/actx/racs_data.py) and [adjacent samples](../src/actx/racs_transfer_data.py) by low1 index. Check original identifier, both coordinates, low1 brightness, neighbor distance, and exclusive reciprocal identities. Require a reciprocal match to positive older integrated flux within 10″ with no other old entry within 90″. The 5″ variant changes only this match limit. Use the older catalogs only where their anchor declination windows apply. [Construction](../src/actx/racs_increment_sample.py).

Retain the [original ACT eligibility](racs_epochs_plan.md) including two or more 24′ controls. Predict the indicator at the source. Controls describe chance coincidence. Use the corresponding [SPT region and eligibility](../reports/racs_spt.md) without ACT requirements for the SPT task. No SPT source enters an ACT predictor. Hold the radio-only local offsets fixed including in the spatial deletions. The radio field contains neighbors in withheld regions as would a catalog supplied at prediction time. Sky folds protect label information but cannot establish survey independence.

## Learner

Use [Z82 ridge logistic regression](../src/actx/radio_act_phase.py), summed negative Bernoulli log likelihood plus half the squared coefficient norm excluding the intercept. No tuning using test labels. Define $g=\ln(F/80)$ and $d=(\mathrm{Dec}+40)/10$ with declination in degrees. Inputs include $g,g^2,d,d^2$, an indicator for low2 code M, and

- Each epoch's total to peak ratio centered at 1 divided by 0.06 and clipped to ±3, plus its square. Also the local noise centered at 0.3 mJy per beam, divided by 0.15 and clipped at ±3, and tile-center distance in degrees divided by two and limited to [0,4].
- Match distance in arcseconds divided by two. Low2 major and minor PSF axes centered on 15″ and 12″, divided by five. For each available older survey, angular discrepancy divided by 4″ and major-axis compact flag.
- Older log-ratio terms. SUMSS $H=\ln(S_{843}/F)$ divided by 0.20 and clipped to ±3. NVSS $A=\ln(S_{1400}/F)/\ln(1400/887.5)$ and the older pair $B=\ln(S_{1400}/S_{843})/\ln(1400/843)$ are each clipped at −1.8 and 0.9 and offset by +0.7. For each transformed value a add $a,a^2,h,ga,gh$, where $h=|a|$ for SUMSS and $h=\max(a-0.2,0)$ for the other two. B enters only with both older fluxes. B is constructed from H and A before clipping. Individual coefficients are not physical parameters.
- Add signed $U/0.10$ then $|U|/0.10$ as [defined in Z85](racs_epochs_plan.md). The raw check omits the local calibration, keeping clipping. The quadratic check includes $(U/0.10)^2$ in both nested predictors.

The label `older` in [the score table](../results/racs_increment_score.csv) already includes the geometric mean. `signed` adds the signed term and `magnitude` adds the absolute one. `kink` is the incremental gain of magnitude over signed, `joint` is magnitude over older, and `direction` is signed over older. See [coefficients](../results/racs_increment_model.csv).

In [Z88](../src/actx/racs_ablation.py), preserve both older compact flags and astrometry throughout the common-sky frequency experiment. `with_s` and `with_n` include only the respective older flux terms. `attenuate_s` is with_s minus kink, measuring the reduction **when NVSS and the older pair are added**. `attenuate_n` starts with NVSS. For single epochs, replace F in g, H and A but retain B. Shape proxies use measured peak and integrated fluxes. Removing the integrated brightness alone still preserves some information about that epoch. `first_only` further drops later morphology, beam, positional discrepancy, noise and field radius. Every variant conditions on the same match and flux cuts.

## Inference and verification

Train without fold $\lfloor\mathrm{RA}/18°\rfloor\bmod5$. Rotated folds start at 9°. The halves use 0–180° and 180–360°. The mean of paired log probability differences in nats is positive for improvement. Brier gain is the mean reduction in squared probability error. Delete each occupied RA region from both training and evaluation, refitting every fold. Use widths 6°, 12°, 18°, 24° at zero offset and half-width shifts for the last three. With K occupied regions, use $(K-1)$ times population variance of the estimates, Student $K-1$ quantile at 0.9875 and outer limits across grids. The two main Z87 comparisons and the two post hoc Z88 attenuation contrasts use separate two-test conventions. These approximate errors can miss long-range covariance and depend on partition and region occupancy. Supplementary Z87 variants use just the 6° grid. [Z87 deletions](../results/racs_increment_delete.csv) · [Z88 grids](../results/racs_increment_ablation_grid.csv) · [Tails](../results/racs_increment_ablation_tail.csv)

Use the existing protected environment and [monitors](storage.md) with all signed inputs in place.

~~~bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh racs_increment racs_ablation racs_increment_figures
python -I -S -B scripts/guarded.py --reserve-mib 64 -- python -m pytest -q tests/test_racs_increment.py tests/test_racs_ablation.py
~~~

[Z87 tests](../tests/test_racs_increment.py) include changing withheld and deleted outcomes, match identity across input segments, analytic log ratios and a simulated absolute-value signal. [Z88 tests](../tests/test_racs_ablation.py) check metadata removal, ratio replacements and signs of paired differences. The Z88 full forecasts must match the Z87 implementation. The [figure code](../src/actx/racs_increment_figures.py) checks that the per-bin gains sum to the overall change and that the two plotted losses reproduce the paired gain.
