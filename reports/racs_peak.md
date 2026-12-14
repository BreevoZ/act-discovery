# Radio peak color improves forecasts of ACT source-mask positions

14 December 2026 · Z112 · [Prediction plan](../research/racs_peak_plan.md) 59fef2f · [Checks](../research/racs_peak_checks_plan.md) cf1ff5e

**In two ACT regions, adding the difference between peak and integrated spectral indices reduced held-out log loss by 2.42% and 1.52%.** There is a simpler practical option. Use the two peak measurements as the only predictors for the same selected objects. This improves on integrated fluxes in both regions, and the comparison with the larger model is inconclusive. All four measurements come from ASKAP catalogs at a common nominal 25″ resolution.

![Gains for three surveys, variation by ACT holdout, different baselines, selection and displaced positions](../figures/racs_peak.png)

[Vector figure](../figures/racs_peak.pdf) · [Estimates](../results/racs_peak_main.csv) · [Alternative designs](../results/racs_peak_checks_main.csv) · [Selection and geometry](../results/racs_peak_subsets_main.csv). Panel b uses the model colors in a and gives single test folds. In c–d the gain is from adding K to the baseline. Each interval spans seven spatial partitions. Only the two ACT circles for totals + K in a correspond to the primary tests.

## Question and data

Associations between radio structure, spectra and high-frequency selection have a long history. Examples include [Kimball & Ivezić](https://arxiv.org/abs/0806.0650), the [ACT 148 GHz catalog](https://arxiv.org/abs/1007.5256), [Sajina et al.](https://arxiv.org/abs/1101.4696) and [AT20G visibility measurements](https://arxiv.org/abs/1306.0990). Here we test how much predictive information two **peak** measurements add to their integrated counterparts in an existing low-frequency sample, keeping the sky, objects and functional form under direct control. We chose this question after seeing [differences in mid-band width](racs_repeat_act.md) among the resolved sources. No priority claim or fresh survey validation follows.

Use the [23,907 matched radio positions](racs_at20.md#a-denominator-set-by-askap), with both low2 codes and resolution flags. Require a single Gaussian at low1 with integrated to peak ratio below 1.12, isolated reciprocal two-epoch matches within 6″, geometric mean integrated 887.5 MHz flux F in [20, 300) mJy, and an isolated reciprocal 25″ [RACS-mid](../research/racs_mid_inputs.md) source within 10″. This selects a particular range of apparent sizes. All analyses, including peak-only fits, inherit selection using integrated measurements and the second low-frequency epoch.

Let $T_i$ be integrated flux density in mJy and $P_i$ the peak in mJy per beam. Index 1 denotes [RACS-low1](https://arxiv.org/abs/2109.00956), 2 denotes [RACS-mid](https://arxiv.org/abs/2311.12369). Define $L=\ln(1367.5/887.5)$, $\alpha_T=\ln(T_2/T_1)/L$, and $\alpha_P$ analogously. Here $\alpha_T$ uses low1 alone at 887.5 MHz. Earlier $A_m$ used F. For numerical ratios $R_i=T_i/P_i$ define

$$
K=\ln R_1-\ln R_2=L(\alpha_P-\alpha_T),\qquad V=(\ln R_1+\ln R_2)/2.
$$

Positive K means a flatter peak spectrum and relatively greater concentration at the upper frequency. The identity holds to $10^{-12}$ on the full sample. The observations need not peak at the same position or represent the same component. The low1 Gaussian and the mid source also have different fitting conventions.

* In the [ACT DR6.02](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) footprint, predict a [translated subtraction-mask center](exclusion.md) within 40″ at the low1 position. Keep the central indicator, with no subtraction of controls. The two regions are −40° to −25° (north) and −55° to −40° (south). This label measures geometry, with no flux or physical classification implied.
* The [two measured indices](../results/racs_peak_sample.csv) correlate at 0.982 and 0.983. Median K is 0.0122 and 0.0143, with SD 0.0331 and 0.0317. Relative to a flat boundary of −0.5, 107 and 214 objects move from steep to flat using peaks, 113 and 91 in the other direction.

## Paired held-out losses

Fit logistic regression in each region for all spectra together. For totals let $f=\ln(T_1/50)$, $c={\rm clip}(\alpha_T,-1.8,0.9)+0.7$ and $h=\max(c-0.2,0)$. Use $1,f,c,f^2,c^2,fc,h,fh,ch$. Add $k,k^2,kf,kc$ with $k={\rm clip}(K/0.05,-3,3)$. For the peak model substitute $P_1,\alpha_P$ in the original nine terms. Penalize with half the squared coefficient norm excluding intercept in the summed negative log likelihood. Fix all transformations without fitting test data.

Assign each 18° RA sector to its index modulo five. Predict each fold from the other four. Measure the decrease in mean log loss on the same objects, in **thousandths of a nat per source**. For each deletion omit the region from training and evaluation, refit and recompute the paired difference. Use jackknife SD from the occupied blocks at 6°, 12°, 18° and 24°, also shifting the last three grids by half a block. Take outer Student limits at 0.0125 per tail with block count minus one degrees of freedom. These are approximate intervals, sensitive to spatial structure, and do not cover all the exploratory work on this sky.

| Target | Events / objects | Totals loss, nat | Totals + K, nat | Gain for K | Gain for peaks alone |
|---|---:|---:|---:|---:|---:|
| ACT north | 945 / 9,549 | 0.21375 | 0.20857 | **5.18 [2.20, 8.15]** | 3.72 [1.99, 5.46] |
| ACT south | 981 / 8,665 | 0.24062 | 0.23697 | **3.65 [0.20, 7.10]** | 3.47 [1.53, 5.40] |
| SPT-SZ | 560 / 7,041 | 0.18901 | 0.18478 | 4.24 [0.68, 7.80] | 3.69 [1.84, 5.55] |
| AT20G | 430 / 23,907 | 0.05037 | 0.04970 | 0.67 [−0.18, 1.52] | 0.46 [0.13, 0.79] |

The planned ACT criterion passes. Refit the models separately for [SPT-SZ synchrotron sources](racs_spt.md) within 40″ and [AT20G sources](racs_at20.md) within 10″. Of their events 530 and 322 respectively also have an ACT event on ACT support. Of the 7,041 SPT positions 7,039 are on ACT support. The AT20G denominator includes all 5,693 positions outside that support. Compare the [overlap counts](../results/racs_peak_overlap.csv). The two additional outcomes provide different labels with extensive overlap. The AT20G gain from K is inconclusive.

## What drives the score?

1. [By model](../results/racs_peak_main.csv), adding K over an average-size model using V gives 4.26 [1.39, 7.13] and 2.88 [0.40, 5.36]. Using just the linear term k over totals yields 4.71 and 3.34, with [positive coefficients](../results/racs_peak_coefficients.csv) in every fold. But comparing totals + K to peaks gives only 1.45 [−0.77, 3.67] and 0.19 [−1.79, 2.16]. Model complexity alone cannot explain why peaks win against totals under the same nine terms.
2. [By object](../results/racs_peak_parts.csv), the total gains for K are 49.44 and 31.65 nats, of which 38.33 and 31.53 come from predicting positive events. Omit the ten largest absolute contributions without refitting and 50.72 and 27.95 remain. Of the original gains 40.44 and 16.58 come from objects on the same side of −0.5 under both indices. The 305 objects crossing the boundary in the south contribute nearly half its gain. These partitions overlap.
3. [By spectrum](../results/racs_peak_main.csv), flat sources by $\alpha_T$ give 17.70 [2.09, 33.31] and 4.67 [−6.31, 15.64], steep sources 2.91 [0.64, 5.18] and 3.42 [0.48, 6.35]. Brier improvements over all spectra are 1.51 [0.45, 2.57] and 0.78 [−0.30, 1.86] in thousandths. The southern Brier result is uncertain.
4. [By fold](../results/racs_peak_fold.csv), K improves log loss in every northern fold and four of five southern ones. In south fold 2 it overpredicts the overall event rate by 3.35 percentage points. [Calibration](../results/racs_peak_calibration.csv) also varies with score. For predicted probabilities between 0.20 and 0.40, the mean predictions of 0.291 and 0.292 fall short of observed rates of 0.342 and 0.336. These are comparisons of forecast quality. Using the probabilities as absolute selection probabilities would require further calibration.

## Attempts to falsify

* [Spatial holdout](../results/racs_peak_checks_grid.csv). Withhold contiguous 72° sectors instead. Gains for K are 5.08 [2.32, 7.84] and 4.31 [0.83, 7.78]. With ordinary folds and a more flexible cubic and hinge baseline they are 5.36 [2.33, 8.40] and 3.90 [0.44, 7.35].
* [Stronger radio controls](../src/actx/racs_peak_checks.py). Supply the signed and absolute locally centered change at 887.5 MHz and interactions to both models. Gains fall to 3.38 [1.05, 5.71] and 2.45 [−0.75, 5.66]. Also add low2 width, code, noise, separation, beam and field controls. Gains fall further to 2.28 [0.49, 4.06] and 1.80 [−1.25, 4.86]. Independent value over the richer models remains unclear in the south.
* [Radio restrictions](../results/racs_peak_cuts.csv). Remove the 19 and 13 objects with $|K|>0.15$ and refit. Gains are 4.93 and 3.52 with both lower limits positive. With low1 ratio below 1.07, clean mid matches (≤3″, flag 0 and S) or low1 peak to local noise ≥80, only the north consistently retains a positive lower limit. Removing SPT synchrotron and AT20G matches leaves 773 and 423 ACT events and gains of 4.58 [1.65, 7.52] and 0.54 [−0.94, 2.02]. This conditions on other outcomes and changes the population.
* [Geometry](../results/racs_peak_subsets_main.csv). At 20″ and 60″ the two regional gains for K remain positive with positive lower limits. Predict any match among the eligible displaced 24′ controls instead. The gains are 0.03 [−1.43, 1.49] and −0.39 [−1.84, 1.07], with only 47 and 61 events.

A spectrum measured from peaks could emphasize compact emission. A second explanation needs no spectral gradients. Even for identical true peak and integrated indices, errors in the integrated measurements enter $\alpha_T$ and K with opposite signs. Their combination can recover a less noisy predictor. Selection, noncontemporaneous flux changes and processing differences complicate that test. Next, [separate the bands and change the reference spectrum](../research/racs_peak_errors_plan.md).

## Reproduction

Use [the checked local inputs](../research/racs_mid_inputs.md), [existing ACT and SPT support](racs_mid_replication.md), [AT20G](../research/at20_inputs.md) and [the disk guards](../research/storage.md).

~~~bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh racs_peak_data racs_peak_forecast racs_peak_checks racs_peak_restrictions racs_peak_figures
~~~

[Measurements](../src/actx/racs_peak_data.py) 4c59512 · [Predictions](../src/actx/racs_peak_forecast.py) 1dfcc09 · [Checks](../src/actx/racs_peak_checks.py) b41cfb2 · [Subsets](../src/actx/racs_peak_restrictions.py) ef954d7 · [Figure](../src/actx/racs_peak_figures.py) 1c6764b. Tests cover [flux identities](../tests/test_racs_peak_data.py), [loss units and label isolation](../tests/test_racs_peak_forecast.py) and [matched controls](../tests/test_racs_peak_checks.py). Check held-out predictions from coefficients, the training gradients and a cold refit on the first deletion in each run. [Individual primary deletions](../results/racs_peak_delete.csv) and [spatial grids](../results/racs_peak_grid.csv) retain the dependence on sky.

All 26 outputs matched the originals byte for byte during replay. The suite passed 1,503 tests.
