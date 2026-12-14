# A northern size model overpredicts southern microwave associations

14 December 2026 · Z103 · [Test plan](../research/racs_width_transfer_plan.md) e766098 · [Northern model](racs_boundary.md)

**Both observed gains have the expected sign, but neither clears the predeclared uncertainty criterion.** For flat spectra the mean predicted association rates from the size model exceed the observed fractions by 7.53 percentage points for ACT south and 16.66 for SPT. Treating its outputs as calibrated probabilities in either region would miscount the number of matches. Both forecasts are for central matches, with no subtraction of displaced reference rates.

![Southern calibration in bins, log loss differences, model sensitivity and precision gains](../figures/racs_width_transfer.png)

[PDF](../figures/racs_width_transfer.pdf) · [Contrasts](../results/racs_boundary_transfer_main.csv) · [Absolute losses](../results/racs_boundary_transfer_risk.csv) · [Bin counts](../results/racs_boundary_transfer_calibration.csv)

## A sky split with fixed coefficients

Use the [Z101 radio pairs](racs_mid_replication.md) with the index Aₘ between 887.5 and [1367.5 MHz](https://arxiv.org/abs/2311.12369). Fit a ridge logistic regression on 9,549 sources of all spectra in the northern part of this study, −40° ≤ declination < −25°. The event is an [ACT DR6.02](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) subtraction-mask center within 40″. The measured geometry is a proxy for catalog selection. The [Z100 design](../src/actx/racs_boundary_forecast.py) loses its two NVSS-specific covariates and uses Aₘ in every spectral term. The baseline retains low-band brightness, nonlinear dependence on the measured index, two-epoch change, low1 shape, source code, separation, pointing offsets, beam and noise. The size model adds the continuous log ratio of low2 total to peak relative to the fitted signal-to-noise envelope, including its square and interactions. The envelope was calibrated outside the parent radio sample.

Apply each fitted model unchanged to 8,665 disjoint ACT sources in −55° to −40° and to 7,041 [SPT-SZ](https://arxiv.org/abs/2003.03431) positions in the southern inset. The latter event is a synchrotron source within 40″. Different survey depths, epochs, sky coverage and outcomes all matter. The two evaluations share 7,039 positions and many events as [Z102](racs_mid_odds.md) shows. The Z101 and Z102 associations were known at the design stage. The fitted models have no access to a southern event in training.

## Did the size term reduce loss?

Entries give the baseline less size-model negative log likelihood per object in thousandths of a nat. Positive values favor size. Flat means Aₘ ≥ −0.5.

| Test | Flat count and events | Flat loss | Flat gain | Steep gain | All spectra gain |
|---|---:|---:|---:|---:|---:|
| ACT south | 1,584 / 631 | 0.60733 → 0.58891 | +18.43 [−2.42, 39.27] | −2.28 [−16.47, 11.91] | +1.51 [−13.17, 16.18] |
| SPT | 1,281 / 407 | 0.61572 → 0.59855 | +17.18 [−17.16, 51.51] | −6.74 [−25.82, 12.35] | −2.39 [−22.64, 17.87] |

Delete the same right ascension region from training and test, refit and reevaluate, including the ranking at each budget. Use the outer limits over [seven grids](../results/racs_boundary_transfer_grid.csv) with Student tails 0.0125 for each of the two primary flat gains. Both lower limits had to be positive. All individual [deletions](../results/racs_boundary_transfer_delete.csv) keep the flat gains positive, from 13.38 to 23.11 and from 8.36 to 24.36. The ACT lower limit with unshifted 6° regions alone is +3.74. Larger coherent shifts across regions remain plausible. For the Brier score in thousandths, gains are +8.00 [−0.37, 16.38] and +7.25 [−7.53, 22.03]. The steep estimates are negative in every single deletion and their uncertainty intervals also span zero.

## How can the gains be misleading?

* The size model predicts 47.37% and 48.44% among flat sources, compared with 39.84% and 31.77% observed. Baselines are 47.95% and 49.15%. Regressing observed events on forecast log odds with a unit penalty on the slope gives intercept and slope (−0.40, 0.79) and (−0.89, 0.85). These local fits diagnose the error and never change the forecasts. The low-probability bins in the figure can be sparse.
* On common support the 752 flat objects with neither match contribute +22.98 nats to each total gain, out of +29.19 in ACT south and +22.00 in SPT including the separate positions. The 394 joint detections contribute +2.72 nats. Apparent improvement is concentrated among nondetections. This is an accounting identity conditional on observed events. It cannot identify what caused the changes. See [contributions](../results/racs_boundary_transfer_parts.csv).
* Just 63 flat ACT sources and two flat SPT sources have a low2 major beam axis ≤13″. Fits may extrapolate across beam regimes. The size contrast is +10.92 [−60.60, 82.44] and +1.57 [−104.66, 107.81] when both models include additional mid-band morphology, orientation, noise, beam and change terms. A linear size variant gives +13.52 [1.31, 25.74] in ACT and +10.89 [−11.94, 33.72] in SPT. These are secondary checks with no selection of a best variant.
* Replacing continuous size by the binary resolution flag gives +8.31 and +7.79. Adding the flag to the size model gives +1.20 and +0.80. All four ranges span zero. With |log ratio relative to envelope| < 0.08 the continuous size gains are still +15.99 and +13.86. At F ≥ 40 mJy they are +22.61 and +24.74, and below 40 mJy +15.10 and +7.62.
* For a [screening budget](../results/racs_boundary_transfer_budget.csv) of the top 20% by probability rounded down, the 316 ACT positions have 221 hits at baseline and 230 with size. The 256 SPT positions have 158 and 169. Precision gains are +2.85 [−6.79, 12.49] and +4.30 [−7.62, 16.22] pp. None of the four specified budget comparisons for size versus baseline excludes zero in either instrument.

The absolute association contrasts remain informative. A portable probability model will need better control of survey selection and calibration. A [measurement at 20 GHz](../research/racs_at20_plan.md) can test the angular interpretation separately.

## Reproduction

With the [Z101 inputs](racs_mid_replication.md#reproduction), [radio-only envelope](racs_boundary.md#reproduction) and [host disk protection](../research/storage.md), run

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 160 -- bash scripts/reproduce.sh racs_width_transfer racs_width_transfer_figures
```

[Estimator](../src/actx/racs_width_transfer.py) · [Tests](../tests/test_racs_width_transfer.py) · [Graphic](../src/actx/racs_width_transfer_figures.py)
