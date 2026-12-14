# A mask forecast can improve even at displaced positions

14 December 2026 · Z116 · [Primary plan](../research/racs_affine_plan.md) e66dc19 · [Calibration follow-up](../research/racs_affine_calibration_plan.md) ab5853e

**Neither ACT region passes the planned test against a stationary noise ceiling.** Extrapolating from a low-frequency peak flux helps on sources with a usable single-component fit. The improvement is too small to pin down for the full population when every ambiguous fit is retained. Even among usable fits, the spatial lower limits fall below the ceiling.

There is also a pitfall with the displaced comparison. Using the same predictor at 24′ offsets produces a larger apparent benefit there than at the source. Fitting a separate intercept for each outcome on training data largely removes the displaced benefit. The difference matters when a negative control changes the event rate.

![Bounds across the full denominator, forecast and event contributions, calibration and paired refitted scores](../figures/racs_affine.png)

[Vector version](../figures/racs_affine.pdf). In a, the dashed line marks the stationary upper limit assuming effective true signal to noise 80. In b, each sum adds the same forecast term to the indicated event term. In c, the first three rows are on source and the last three use offsets. Panel d compares the realized test losses of separately trained models. Panels b–d use only single Gaussian matches. Intervals are spatial sensitivity estimates.

## Define the sample before seeing the first epoch

Select [RACS-low2](https://doi.org/10.1017/pasa.2026.10225) at 887.5 MHz with 40 ≤ total flux < 300 mJy, flags 0 or 1, codes S or M, −55° ≤ declination < −25° and |b| > 20°. Require a reciprocal [RACS-mid](https://arxiv.org/abs/2311.12369) source in the 25″ catalog at 1367.5 MHz within 6″, using corrected declinations and mid code S and flag 0. Both separations to the next neighbor must exceed 90″ in the ≥8 mJy projections. Of 33,319 starting positions, 12,434 pass low2 isolation and 10,355 pass all radio cuts to this point. Check the [ACT DR6.02 NILC](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) footprint within 16′ at low2 and at least two 24′ cardinal displacements as in [Z85](racs_epochs.md). Define Y by a [translated source-subtraction mask center](exclusion.md) within 40″ of low2. This is a geometric outcome.

|Region|In footprint|Y = 1|Single fit|Y = 1 among single fits|Ambiguous|Y = 1 among ambiguous|
|---|---:|---:|---:|---:|---:|---:|
|North, −40° to −25°|4,070|582|3,959|564|111|18|
|South, −55° to −40°|3,777|626|3,618|592|159|34|

Every position has a reciprocal [RACS-low1](https://arxiv.org/abs/2109.00956) entry within 10″. Missing predictor values arise from requiring exactly one Gaussian. Among usable entries, 3,871 and 3,597 lie within 3″. Eight RA shifts of ±0.25°, 0.5°, 1° and 2° give 0–2 eligible mid matches per shift before the footprint and 2–6 eligible low1 matches per shift after it. These checks do not cover correlated blends. The identifiers of 3,938 and 3,574 usable entries match the earlier [Z112](racs_peak.md) sample with unchanged labels. The selection rule changed, but the evaluation sky is largely shared.

[Input provenance for low2](../research/racs_second.md) · [Mid](../research/racs_mid_inputs.md) · [Low1](../research/racs_inputs.md) · [Flow](../results/racs_affine_flow.csv) · [Identities and quality](../results/racs_affine_sample.csv) · [Shifted counts](../results/racs_affine_shifts.csv)

## What can be concluded about all 7,847 positions?

With P measured numerically in mJy per beam and T in mJy, index 1 for low1 and 2 for mid, set $L=\ln(1367.5/887.5)$. Keep the [Z115](racs_prediction_noise.md) synthetic logit fixed on this sky.

$$
\eta=-2.511+1.200\ln(P_1/50)+3.167[\ln(P_2/P_1)/L+0.7],\qquad p=(1+e^{-\eta})^{-1}.
$$

Change $\ln P_1$ by $-w r$ at fixed $r=\mathrm{clip}[\ln(T_1/P_1)-0.034,-0.05,0.05]$. The derivative of log loss **improvement** at zero in thousandths of a nat per source is $G=1000\beta r(p-Y)$ with $\beta=1.2-3.167/L=-6.1254$. The unknown contribution of each ambiguous entry lies between −306.27 and +306.27 in the same units, assuming a well-defined latent predictor. With no such predictor the target itself needs redefining. We retain both endpoints.

If the true ratio offset is 0.034 in logs and the ratio errors are conditionally symmetric, clipping leaves the residual centered and cannot increase the positive part used in the [bound](racs_prediction_noise.md#a-bound-without-gaussian-amplitudes). This additionally needs a linearized, untruncated fit under stationary noise, conditional on the other measurements, source parameters and Y. At effective true peak signal to noise $\rho=(E[\rho_i^{-2}])^{-1/2}=80$, the upper limit is 1.889. The low1 peak divided by catalog RMS gives medians 202 and 205 among usable entries and effective proxies 158 and 134. These cannot establish the full-population true noise level.

|Quantity in 10⁻³ nat|North|South|
|---|---:|---:|
|Range of full-sample means before spatial uncertainty|[−6.09, 10.62]|[−10.48, 15.31]|
|Lower endpoint less 1.889, primary|−7.98 [−11.70, −4.26]|−12.37 [−19.81, −4.92]|
|Single fits alone|+2.33 [0.31, 4.35]|+2.52 [0.68, 4.36]|
|Take every nearest entry|+2.47 [0.46, 4.49]|+2.83 [1.25, 4.41]|
|Assume zero size offset, single fits|+1.93 [−0.37, 4.24]|+1.76 [−3.32, 6.83]|
|Realized gain at w = 0.5, single fits|+1.05 [0.03, 2.08]|+1.11 [0.19, 2.03]|

The full-sample lower endpoints are negative even in the limit of infinite signal to noise. This answers the primary question about the strength of the evidence. A negative worst case does not estimate the actual performance on ambiguous sources. On the usable sample, the size offset assumption, possible matching errors and conditioning on successful fitting all matter. The two ASKAP measurements entering the forecast can have related errors.

Delete each occupied RA region in turn. Multiply the population SD of the deletion estimates by the square root of the number of occupied regions minus one. Take outer Student limits with 0.0125 per tail over 6°, 12°, 18° and 24° grids, repeating the coarser three with half-step shifts. These intervals need sufficiently independent regions and tolerate neither arbitrary spatial dependence nor selection across all our investigations. Only the two primary comparisons were designated for the decision.

[Estimates](../results/racs_affine_main.csv) · [Partition estimates](../results/racs_affine_grid.csv) · [Deletions](../results/racs_affine_delete.csv) · [Noise and cut sensitivity](../results/racs_affine_sensitivity.csv)

## An offset control can change the sign of the comparison

Let the offset outcome be the mean of the eligible 24′ indicators per source, giving equal weight to each source. In the north and south the forecast-only terms $1000\beta E[rp]$ are +5.386 and +3.975. The event contributions $-1000\beta E[rY]$ are −3.057 and −1.452 on source and only −0.066 and −0.093 displaced. Moving the label leaves the entire forecast term intact. Its mean probability of 14.30% or 16.44% now faces an average event rate of 0.183% or 0.210%.

After observing this, fit one intercept separately per outcome using training positions only. Use five folds indexed by 18° RA sector modulo five. Repeat after every deletion. Optionally also fit the slope s on the original logit with penalty $(s-1)^2/2$ added to summed loss, replacing β by $s\beta$ in the derivative. The fitted displaced slopes average just 0.017 and 0.028.

|Derivative|North|South|
|---|---:|---:|
|Displaced, fixed|+5.320 [3.033, 7.608]|+3.881 [1.214, 6.549]|
|Center less displaced, fixed|−2.991 [−6.928, 0.946]|−1.359 [−4.136, 1.419]|
|Displaced, refit intercept|+0.088 [−0.072, 0.249]|−0.046 [−0.202, 0.109]|
|Center, refit intercept|+2.314 [0.340, 4.288]|+2.459 [0.519, 4.399]|
|Paired difference, refit intercept|+2.225 [0.251, 4.200]|+2.505 [0.537, 4.473]|
|Paired difference, refit slope too|+2.855 [1.131, 4.579]|+3.178 [0.827, 5.529]|

For fixed p the paired statistic cancels the common forecast term exactly. Allowing separate calibration changes the estimand. It permits a smaller gain at controls simply from an extreme base rate. This diagnostic does not validate an error model or change the primary result. [Calibration and finite steps](../results/racs_affine_calibration.csv) · [Grid results](../results/racs_affine_calibration_grid.csv)

## What does a trained model gain?

Use the [Z112 nine-term logistic design](racs_peak.md#paired-held-out-losses) with the same folds and deletions, refitting both models each time on usable matches. TT uses totals, PP uses peaks and PT uses the low1 peak and mid total. K is the difference between log total-to-peak ratios, used with its square and interactions. The 1.5 setting replaces the low1 peak by $P_1(P_1/T_1)^{1/2}$ in the PP model. Unlike the derivative calculation, this variant has no size offset subtraction or clipping of the log ratio.

|Test loss decrease, 10⁻³ nat per source|North|South|
|---|---:|---:|
|PP over TT|+3.83 [1.96, 5.70]|+3.90 [−0.35, 8.15]|
|TT with K over TT|+6.94 [1.64, 12.25]|+4.29 [−5.90, 14.47]|
|PT over TT|+3.63 [0.67, 6.59]|+5.10 [0.26, 9.93]|
|1.5 over PP|+1.29 [−0.36, 2.93]|+1.84 [−0.53, 4.22]|

Here the displaced comparison uses a binary target for **any** eligible offset being positive. Only 29 and 30 events remain. Intervals for both PP and K cross zero in both regions. The positive PT values are of interest given [the earlier decomposition](racs_peak_bands.md), but the additional gain beyond PP is unresolved. Prediction of mask geometry alone cannot identify a microwave spectrum, intrinsic source size or flux-fitting error.

[All contrasts](../results/racs_affine_cv_main.csv) · [Folds](../results/racs_affine_cv_fold.csv) · [Reliability](../results/racs_affine_cv_calibration.csv) · [Grids](../results/racs_affine_cv_grid.csv) · [Deletions](../results/racs_affine_cv_delete.csv)

## Reproduction

Use [the project environment and Windows guard](../research/storage.md) with the validated inputs above. The five stages reproduced all 16 tracked outputs byte for byte. A separate direct rebuild matched all 51,775 footprint decisions to the 53,301-byte checkpoint. All 1,538 tests passed.

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 188 -- bash scripts/reproduce.sh racs_affine_sample racs_affine racs_affine_forecast racs_affine_calibration racs_affine_figures
python -I -S -B scripts/guarded.py --reserve-mib 188 -- python -m actx.racs_affine_sample --rebuild
```

[Sample](../src/actx/racs_affine_sample.py) · [Bounds](../src/actx/racs_affine.py) · [Refits](../src/actx/racs_affine_forecast.py) · [Recalibration](../src/actx/racs_affine_calibration.py) · [Figure](../src/actx/racs_affine_figures.py)
