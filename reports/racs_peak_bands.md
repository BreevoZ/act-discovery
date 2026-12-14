# Which radio peak helps predict an ACT mask center?

14 December 2026 · Z113 · [Band and earlier-survey plan](../research/racs_peak_errors_plan.md) 88ed844 · [Exploratory transfer plan](../research/racs_peak_transfer_plan.md) 24132b1 · [Sample and model definitions](racs_peak.md)

**Substituting peak for integrated flux at 887.5 MHz improves held-out forecasts in both ACT regions. The direct comparison with 1367.5 MHz is uncertain in the north.** The difference of peak and integrated spectra helps more with an integrated ASKAP baseline than with one from older telescopes on the same objects. This is consistent with a role for shared measurement errors. We cannot infer how much of the improvement has that origin.

![Band contributions, effect of the reference spectrum, surfaces for two peak weights, northern training and southern transfer](../figures/racs_peak_bands.png)

[PDF](../figures/racs_peak_bands.pdf) · [Contributions](../results/racs_peak_bands_main.csv) · [Earlier baselines](../results/racs_peak_legacy_main.csv) · [Score surfaces](../results/racs_peak_surface.csv) · [Transfer](../results/racs_peak_transfer_main.csv). In a the third row is the primary contrast. In b the bottom rows are *differences of gains from K*. In c–d the line marks zero improvement and the stars mark exploratory grid maxima. In e the shaded range corresponds to interpolation. In f the training and test samples are disjoint, with prior knowledge of summary results on the test sky.

## A comparison at each frequency

On the [Z112 sample](racs_peak.md#question-and-data) choose total (T) or peak (P) flux per beam at each of 887.5 MHz (low1) and 1367.5 MHz (mid), in that order. For example PT uses the peak at low1 and the integrated flux at mid. Keep a common nominal 25″ beam. Feed the lower-frequency measurement and derived spectral index to the same nine logistic columns, fitting a separate model for each choice. Keep selection fixed throughout. The older [ACT studies](https://arxiv.org/abs/1007.5256) and [20 GHz work](racs_at20.md) concern related source populations. Here the outcome is a [translated DR6.02 mask center](exclusion.md) within 40″ of low1. It is a derived geographic label.

Let M be the mean held-out log loss. Average the gain from a substitution over both orders,

$$
g_1=\tfrac12[M(TT)-M(PT)+M(TP)-M(PP)],\quad
g_2=\tfrac12[M(TT)-M(TP)+M(PT)-M(PP)].
$$

Their sum is the previously known TT to PP improvement. The planned comparison $g_2-g_1=M(PT)-M(TP)$ cancels both known endpoints. The interaction is the gain of making both substitutions less the sum of making each alone starting at TT. Units throughout are thousandths of a nat per source. All estimates use paired positions and models refit in five [sky folds](racs_peak.md#paired-held-out-losses) after each deletion. Intervals span seven [RA grid](../results/racs_peak_bands_grid.csv) Student intervals with 0.0125 per tail, approximate for a spatial sample. Check all identities at each [deletion](../results/racs_peak_bands_delete.csv).

| Sample | Low1 contribution | Mid contribution | Mid minus low1 | Interaction |
|---|---:|---:|---:|---:|
| ACT north | 3.12 [0.64, 5.60] | 0.60 [−1.60, 2.81] | **−2.52 [−7.00, 1.97]** | 0.95 [0.37, 1.53] |
| ACT south | 4.25 [2.28, 6.21] | −0.78 [−2.30, 0.75] | **−5.02 [−7.96, −2.09]** | 1.14 [0.28, 1.99] |
| SPT-SZ | 3.36 [1.45, 5.26] | 0.34 [−1.54, 2.21] | −3.02 [−6.30, 0.26] | 1.01 [0.15, 1.88] |
| AT20G | 0.35 [−0.05, 0.76] | 0.10 [−0.19, 0.40] | −0.25 [−0.88, 0.38] | 0.09 [−0.003, 0.19] |

**The criterion for a dominant band fails.** Although every regional deletion gives a negative point difference, only ACT south excludes zero. The Brier difference in thousandths is −0.63 [−1.68, 0.43] and −1.44 [−2.46, −0.43]. The interaction for Brier loss is uncertain in both regions. Positive interaction on the log scale means that substituting either band is more helpful if the other measurement is already a peak. It does not identify an interaction between emission processes. Low1 enters both flux scale and color, while mid enters color alone. The two survey pipelines and size cuts also differ.

## Changing the baseline telescopes

[SUMSS](https://heasarc.gsfc.nasa.gov/W3Browse/radio-catalog/sumss.html) and [NVSS](https://heasarc.gsfc.nasa.gov/W3Browse/radio-catalog/nvss.html) give earlier integrated measurements at 843 and 1400 MHz with different resolutions. Define an earlier model using 843 MHz flux and the 843–1400 MHz index. Add $K=\ln(T_1/P_1)-\ln(T_2/P_2)$ with the four terms of [Z112](racs_peak.md), including interactions with that model's flux and color. Also add K to TT and PP separately. All fits use exactly the same 5,832 objects, with 591 ACT events. They come from 6,129 eligible northern positions (617 events) in −40° to −30° declination, requiring isolated reciprocal [earlier matches](../research/radio_inputs.md) within 10″ in both catalogs.

| Baseline | Loss | With K | Gain × 1,000 |
|---|---:|---:|---:|
| Earlier | 0.2386 | 0.2382 | 0.41 [−3.34, 4.16] |
| TT | 0.2217 | 0.2172 | 4.52 [−0.42, 9.47] |
| PP | 0.2180 | 0.2176 | 0.45 [−2.53, 3.42] |
| TT and earlier | 0.2188 | 0.2152 | 3.60 [−1.14, 8.34] |
| PP and earlier | 0.2164 | 0.2155 | 0.83 [−2.55, 4.20] |

The **paired difference in gains** between TT and earlier is +4.11 [1.67, 6.56] and between TT and PP it is +4.08 [1.69, 6.46]. Even with individual intervals reaching zero, the paired differences are more precise because the same objects contribute to both. Tightening both radii to 5″ leaves 5,035 objects with 536 events. These contrasts become +2.94 [0.02, 5.87] and +3.31 [1.04, 5.57]. With both sets of fluxes use both bases, omit the redundant intercept, and interact K with the ASKAP terms. Adding the earlier data to TT reduces the incremental gain from K by 0.93 [0.12, 1.73] at 10″. [Support](../results/racs_peak_legacy_flow.csv) · [Fold losses](../results/racs_peak_legacy_fold.csv) · [Calibration](../results/racs_peak_legacy_calibration.csv).

In the 10″ sample K correlates with the integrated, peak and earlier indices at −0.261, −0.074 and −0.073. This first correlation includes an algebraic contribution because the integrated index enters K with a minus sign. An earlier spectrum avoids direct reuse but has different errors and is a weaker predictor of ACT. The 10″ TT model itself gains 16.85 [5.91, 27.80] over earlier data, before K. The [earlier surveys](racs_compare.md) are subject to calibration, resolution and time differences. The paired difference quantifies dependence on a chosen predictor set. It cannot isolate a causal mechanism.

## Can we improve on peaks alone?

Let the log input in band i be $\ln T_i-\lambda_i\ln(T_i/P_i)$. At λ = 0 it is log integrated flux, and at 1 it is log peak. Larger values continue past the peak in log space. They need not represent a physical measurement. On a diagnostic grid with both weights from −0.5 to 1.5 in steps of 0.25 the smallest test loss occurs at low1 weight 1.5 in all four samples. Mid weights are 0.75, 0.50, 1.00 and 1.50 for north, south, SPT and AT20G. These extrema are selected on evaluation data.

We then fixed a [transfer rule](../research/racs_peak_transfer_plan.md) using the full northern ACT sample alone for estimation. Fit 289 models on a grid from −0.5 to 3.5 in both weights at the same step. Average probabilities with weights proportional to $\exp(-J)$, J the summed **training** log loss plus half the sum of squared nonintercept coefficients. This smooth prediction rule has no posterior interpretation. Compare a restriction to [0, 1] in both bands, individual endpoints and [Z112 models](racs_peak.md). Apply without adjustment to the two southern outcomes, refitting the entire northern procedure after each shared RA deletion as in [Z103](racs_width_transfer.md). The transfer question was suggested by the results on all four samples and is exploratory.

* The [northern mixture](../results/racs_peak_transfer_weights.csv) has weight means 1.859 and 0.877. The inverse sum of squared weights is 7.97. At the highest weight (1.75, 0.75) the mass is 18.6%, and the outermost rows and columns have combined weight below $10^{-10}$. Across the [training deletions](../results/racs_peak_transfer_fits.csv), mean low1 weight is 1.63–2.07. These training weights describe an adaptive predictor. They are not fitted source compactness.
* Over TT the wide mixture gains 4.74 [1.08, 8.40] in ACT south and 2.60 [−2.18, 7.38] in SPT. For PP alone versus TT, the gains are 3.30 [1.07, 5.52] and 1.93 [−1.54, 5.40].
* **No clear transfer gain from extrapolation.** Against PP the wide mixture gains 1.44 [−0.34, 3.23] and 0.67 [−1.69, 3.03]. Against interpolation the gains are 1.05 [−0.56, 2.65] and 0.51 [−1.60, 2.62]. Brier gains over PP in thousandths are 0.68 [−0.24, 1.60] and 0.23 [−0.51, 0.98]. In SPT a gain of 9.76 nats on hits is offset by a loss of 5.01 nats on misses. [Contributions](../results/racs_peak_transfer_parts.csv)
* At the top tenth of predictions, the wide mixture finds 470 versus 466 ACT centers and 305 versus 303 SPT matches for PP. The changes in precision are +0.46 [−3.13, 4.06] and +0.28 [−3.13, 3.69] percentage points. Mean predictions are 12.28% against 11.32% observed for ACT south, and **12.43% against 7.95%** for SPT. Absolute calibration transfers poorly. [Risks](../results/racs_peak_transfer_risk.csv) · [By score](../results/racs_peak_transfer_calibration.csv) · [Grid limits](../results/racs_peak_transfer_grid.csv)

A weight above one could compensate for differential source structure, catalog conventions or correlated fitting errors. Next, derive a [noise-only benchmark](../research/racs_gaussian_errors_plan.md) and confront it with simulations.

## Reproduction

With [the checked samples](racs_peak.md#reproduction) and [active host safeguards](../research/storage.md), run

~~~bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 224 -- bash scripts/reproduce.sh racs_peak_bands racs_peak_surface racs_peak_legacy racs_peak_transfer racs_peak_band_figures
~~~

[Band refits](../src/actx/racs_peak_bands.py) 5027018 · [Surfaces](../src/actx/racs_peak_surface.py) 1f53418 · [Earlier measurements](../src/actx/racs_peak_legacy.py) 5dae0bc · [Transfer](../src/actx/racs_peak_transfer.py) 9ad0b32 · [Figures](../src/actx/racs_peak_band_figures.py) 3a01c6d. Tests cover [order and deletions](../tests/test_racs_peak_bands.py), [baseline isolation](../tests/test_racs_peak_legacy.py), and [transfer without test labels](../tests/test_racs_peak_transfer.py). Confirm all earlier endpoint intervals, recompute the training gradient, check against cold fits and store [the northern coefficients](../results/racs_peak_transfer_coeff.csv) in the same grid order as the weights followed by K and KV.

All 23 outputs matched the originals byte for byte. The suite passed 1,511 tests.
