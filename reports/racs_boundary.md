# The continuous width predicts ACT selection in flat-spectrum sources

14 December 2026 · Z100 · [Protocol](../research/racs_boundary_plan.md) 5c31f44 · [Absolute differences](racs_resolution_cells.md) · [Shared odds and shared detections](racs_mid_odds.md)

**Among 1,359 flat-spectrum radio pairs, including a continuous measure of apparent size reduces held-out ACT log loss by 4.09%.** A binary resolution flag adds little once the continuous measure is included. The difference between using the continuous and the binary predictors alone is uncertain. The change in Brier score and the log gain for a more flexible baseline both have intervals containing zero. Large variations across choices of size and spectral measurements caution against interpreting the trend as intrinsic.

## Measure the radio boundary without microwave outcomes

![Withheld radio classification, descriptive positional matches and the uncertain jump at the nominal threshold](../figures/racs_boundary.png)

[Vector figure](../figures/racs_boundary.pdf) · [Envelope fits](../results/racs_boundary_model.csv) · [Out-of-field checks](../results/racs_boundary_validation.csv) · [Raw rates](../results/racs_boundary_bins.csv). Panel a shows the central part of the distribution on withheld fields. Panel b shows unadjusted excesses with at least ten positions per bin. Marker area increases with the square root of the bin count within each band. The horizontal axis is a signed log ratio.

Let R denote the integrated to peak flux ratio measured in [RACS-low2](https://doi.org/10.1017/pasa.2026.10225), with s equal to peak flux divided by local noise. Figure 5 of the catalog paper motivates a constant plus an inverse power. Use the [archived projection](../research/racs_second.md) and exclude every low2 ID in the [Z85](racs_epochs.md) broad candidate pool. There are 293,316 records and 76,208 excluded IDs. Sort the 267 field names and hold out every fifth field starting from the first. Fit to the binary flags in 173,107 sources on the remaining 213 fields. Minimize a smoothed classification loss using logit (R − E)/w and decreasing w from 0.01 to 0.00008.

$$
E(s) = 1.04420 + 0.04404(s/100)^{-0.69790},
\qquad m = \ln[R/E(s)].
$$

This empirical approximation disagrees with the published flag on **13 of 44,001** withheld sources and 7 of 9,370 [Z98](racs_resolved.md) positions. Every disagreement in Z98 has |m| < 0.00032. This satisfies the specified 1% acceptance threshold. Calibration tests concern the catalog decision alone. The model has learned a classification rule, with no information about true angular sizes on smaller scales.

## Selection and local steps

Return to Z98 in −40° to −25°. Use the NVSS index A, resolution flag, 40″ central matches and 24′ control subtraction. Regress excess incidence on m / 0.05 within [Z99c](racs_resolution_cells.md#direct-cell-comparison) cells separately by A ≥ −0.5 or A < −0.5. Also adjust for continuous log F and clipped index, signed and absolute clipped local change, first shape, both noise estimates, pair separation, second field radius and beam axes, and NVSS compact flag. The slope is an average linear projection. A rise of 0.05 log units means multiplying the ratio to the envelope by 1.051.

* For flat spectra, the increase is **+8.77 [2.42, 15.12] pp**. The 24′ control slope is +0.0002 [−0.0825, +0.0829] pp, with +7.27 [1.44, 13.10] pp for 20″ excess. The steep-group estimate is −0.51 [−1.09, +0.07] pp.
* In flat spectra, using the uncorrected log ratio gives +8.51. Clipping m to ±0.08 gives +14.34. Restricting to the central 1,316 cases gives +18.58. The mean trend levels off to the right of the threshold and the most extreme bins have few sources. Replacing this predictor by the first-epoch log ratio gives +12.12 [2.56, 21.67] pp. Using the older SUMSS–NVSS spectrum and earlier brightness gives +1.81 [−2.85, +6.47]. All numbers are per 0.05 in the relevant log measure.
* Adding local sky cells gives +5.25 [−2.56, +13.07]. Adding further controls including log signal-to-noise and its square, orientation and NVSS separation gives +3.99 [−20.30, +28.27]. Peak signal-to-noise is tightly related to the size measure at fixed measured integrated flux and noise. That fit has little independent variation to use.
* A global pair of lines with a jump at the flag estimates +13.97 [0.50, 27.45] pp in flat spectra. Such a global estimate may result from fitting two straight lines to a curved profile. Give each side its own slope within a local window, with code intercepts and quadratic log flux and clipped index plus their product. At |m| < 0.03 the jump estimate is **+7.05 [−17.63, +31.74]** pp. Excluding |m| < 0.001 gives +3.81 [−27.22, +34.83]. The six local half-widths from 0.0125 through 0.08 all admit zero. The catalog cutoff has no established physical discontinuity.

[Estimates](../results/racs_boundary_main.csv) · [Partitions](../results/racs_boundary_grid.csv) · [Individual deletions](../results/racs_boundary_delete.csv)

## Test spatial prediction

![Flat-group prediction by fold, main and sensitivity scores, and the additional value of size over flag](../figures/racs_boundary_forecast.png)

[PDF](../figures/racs_boundary_forecast.pdf) · [Loss by fold](../results/racs_boundary_forecast_fold.csv) · [Differences](../results/racs_boundary_forecast_main.csv) · [Grid estimates](../results/racs_boundary_forecast_grid.csv) · [Regional deletions](../results/racs_boundary_forecast_delete.csv)

Predict a central event, leaving out 18° sectors of right ascension grouped by their number modulo five. Train on all remaining spectra. The [logistic baseline](../src/actx/racs_boundary_forecast.py) includes log F, color, brightness and color curvature and interactions, a hinge at −0.5, signed and absolute change and interactions, first size, source code, radio noise and geometric information. Fixed scales and ridge weight one relative to summed loss apply to all nonconstant terms. Add the flag or continuous margin with color, hinge and brightness interactions. For continuous size, clip m/0.05 to ±3 and also add its square and its square times centered color. The joint model includes both sets.

| Prediction on flat objects | Log loss, nat | Brier score | Mean predicted rate |
|---|---:|---:|---:|
| Baseline | 0.58853 | 0.19941 | 37.19% |
| Add flag | 0.57373 | 0.19349 | 37.11% |
| Add continuous size | 0.56445 | 0.19061 | 37.05% |
| Add both | 0.56445 | 0.19060 | 37.08% |

There are 526 events among the 1,359 flat objects, or 38.71%. The continuous model improves log loss on every fold. Its mean gain is **+24.08 [4.08, 44.09] thousandths of a nat per flat object**. On steep objects the gain is +1.04 [−0.96, +3.05]. For all sources together it is +4.38 [0.82, 7.95]. The flat-group Brier improvement is +8.79 [−0.05, +17.64] thousandths. A contiguous 72° holdout gives a log gain of +24.67 [4.26, 45.09]. More polynomial terms and hinges for both the baseline and size give +23.11 [−0.56, +46.78].

In flat spectra the gain from adding the flag to the continuous model is −0.005 [−6.73, +6.73] thousandths of a nat. Including continuous size in the flag model gives +9.28 [−1.56, +20.12]. The continuous versus flag-only comparison gives +9.28 [−4.35, +22.91]. There is no clear ordering of these alternatives. A forecast can improve on average and remain poorly calibrated for some populations.

The main flat slope and flat log gain use 0.0125 in each Student tail across [seven regional grids](racs_survivor.md), taking the most extreme endpoints. Refits remove each region from training and evaluation together. The radio-only boundary and previous local reference measurements remain fixed. These estimates cannot fully account for sky correlation or having inspected the original mask data. Changing a radio measurement cut also changes the support. They motivate a test on a separate declination range.

## Reproduction

With [Z98 inputs](racs_resolved.md#audit-and-replay), [Windows protection](../research/storage.md) and the project Conda environment, run

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 176 -- bash scripts/reproduce.sh racs_boundary_radio racs_boundary racs_boundary_forecast racs_boundary_figures
```

[Envelope](../src/actx/racs_boundary_radio.py) · [Regressions](../src/actx/racs_boundary.py) · [Predictions](../src/actx/racs_boundary_forecast.py) · [Plots](../src/actx/racs_boundary_figures.py)
