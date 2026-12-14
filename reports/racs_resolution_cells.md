# Where is the resolution contrast in the ACT source mask?

14 December 2026 · Z99 and Z99c · [Weighting plan](../research/racs_resolution_balance_plan.md) · [Cell checks](../research/racs_resolution_cells_plan.md)

**The largest conditional difference is concentrated among flat-spectrum radio matches.** Within shared bins in radio flux, spectral index and source code, resolved objects have 46.96% excess matches to an ACT subtraction center, compared with 29.65% for unresolved objects in the flat group. The corresponding rates in the steep group are 4.86% and 3.98%. The difference of those two contrasts is **+16.43 [3.53, 29.34] percentage points**. The separation is much weaker when we use the colors of two older surveys. The choice of color can change both the objects in a bin and how they are weighted.

![ACT match differences with positive weights and across six spectral bands](../figures/racs_resolution_cells.png)

[Vector figure](../figures/racs_resolution_cells.pdf) · [Weights](../results/racs_resolution_balance_main.csv) · [Cells](../results/racs_resolution_cells_main.csv). In panel a, N denotes [NVSS](https://heasarc.gsfc.nasa.gov/W3Browse/radio-catalog/nvss.html). The older pair is [SUMSS](https://heasarc.gsfc.nasa.gov/W3Browse/radio-catalog/sumss.html) and NVSS. Panel c gives the separately standardized rates in each band. In panel d the last two rows use the same 5,849 eligible objects before stratification, with the main index and the older one respectively.

## Populations and interpretation

Use [Z98](racs_resolved.md) matches in −40° to −25° with a compact first fit, both ASKAP fluxes ≥15 mJy, 20 ≤ F < 300 mJy, and a reliable older match. The resolution flag in [RACS-low2](https://doi.org/10.1017/pasa.2026.10225) is the grouping variable. The primary measurement is the difference in incidence of an [ACT mask center](exclusion.md) within 40″ at the source and at nearby 24′ controls. We compare **flag 1 less flag 0** in percentage points. F is the geometric mean of two 887.5 MHz integrated fluxes. A = ln(N/F) / ln(1400/887.5). Flat includes inverted spectra and means A ≥ −0.5. Both times and beams differ between surveys. An angular resolution flag is an imperfect measure of intrinsic radio structure.

After finding an unexpected positive adjusted difference and different spectral slopes in [Z98b](racs_resolved_transfer.md), we asked whether extrapolation explained this. The three main logistic balance comparisons preceded inspection of the new weights. The flat-minus-steep test was specified after seeing the overall effect and the slope difference. This is an exploratory, selected result. All estimates use parts of the same sky.

## Nonnegative weights

Fit the probability of flag 1 by unpenalized logistic regression. Use the [overlap weights of Li, Morgan and Zaslavsky](https://arxiv.org/abs/1609.07494), 1 − p for flag 1 and p for flag 0, normalized to sum to one in each group. The intercept and slope score equations imply equal weighted means of the fitted functions. This leaves unfitted distributions free to differ and changes the target population with each specification. The resolution label is defined by measurements of the source. The comparisons have no causal interpretation.

All three primary models include sky position, second beam, code, first shape, field radii, two noise scales, match separations and the NVSS compact label. The [implementation](../src/actx/racs_resolution_balance.py) gives the polynomial, hinge and interaction terms. For example, the joint model also uses the measured color, F and signed and absolute locally adjusted ASKAP change. The first-only flux models retain sample membership and information such as second-epoch code, noise and position.

| Brightness and spectral inputs | Effective counts, 0 / 1 | Excess, 0 / 1 in % | Difference, pp |
|---|---:|---:|---:|
| Both ASKAP epochs and N | 3,432 / 3,535 | 8.28 / 11.15 | +2.87 [1.21, 4.53] |
| First ASKAP epoch and N | 3,519 / 3,630 | 8.26 / 10.79 | +2.53 [0.74, 4.32] |
| First ASKAP epoch only | 3,604 / 3,690 | 10.04 / 9.14 | −0.90 [−3.06, 1.25] |

Adding the NVSS spectral terms to the first-epoch comparison shifts the contrast by +3.43 [1.75, 5.12] pp. Both ASKAP epochs without the NVSS color give −0.01 [−2.45, 2.44] pp. In the joint fit the reference rate difference is −0.027 [−0.179, +0.125] pp. Using estimated peak fluxes instead of integrated flux for the brightness and color terms gives +1.88 [0.19, 3.57] pp. At 40–300 mJy the joint contrast is +5.14 [1.87, 8.40], at 20–40 mJy +1.53 [−1.30, 4.36]. The largest absolute standardized difference in the fitted variables after a regional deletion is below 6 × 10⁻¹⁰. See [support](../results/racs_resolution_balance_support.csv), [feature balance](../results/racs_resolution_balance_balance.csv), [grids](../results/racs_resolution_balance_grid.csv) and [refits](../results/racs_resolution_balance_delete.csv).

**One deliberate stress test failed.** Adding the defining second-epoch log flux ratio and inverse signal-to-noise ratio to the joint model yields [complete separation](../results/racs_resolution_balance_failure.csv) on all 9,370 sources. The unnormalized total overlap weight falls to about 10⁻⁶. We report no contrast with those covariates. Penalization could force nonzero weights while losing the original mean balance guarantee. A separate solver failure in the bright subsample came from a column that exactly duplicates log brightness there and is zero in the faint subset. We dropped this redundant hinge in the split samples and verified full rank.

## Direct cell comparison

Stratify by S/M, steps of 0.2 in ln(F/20 mJy) and steps of 0.10 in A starting at −0.5 in both directions. Within each cell containing both flags, take the difference in group means and weight by n₀ n₁ / (n₀ + n₁). This is also the within-cell least squares coefficient with just the flag and cell intercepts. Every within-group weight is nonnegative. Pooling all shared cells gives +2.67 [0.92, 4.42] pp. The original sample contains flat fractions of 19.62% in flag 0 and 9.80% in flag 1. Flat sources carry only 10.91% of total comparison weight.

| Spectral index | Retained 0 | Retained 1 | Shared cells | Difference, pp |
|---|---:|---:|---:|---:|
| A < −0.5 | 3,566 / 3,609 | 4,289 / 4,402 | 241 | +0.87 [−0.51, 2.26] |
| A ≥ −0.5 | 667 / 881 | 394 / 478 | 146 | +17.31 [5.08, 29.54] |

* The effective flat counts are 526 and 360. Weighted mean A is −0.173 and −0.172. The mean first flux ratio is 1.030 and 1.042. The mean absolute local change is 0.083 and 0.093. One should expect residual imbalance. Fitting independent overlap weights within each spectral group gives a flat contrast of +19.04 [10.89, 27.18] pp and a flat-minus-steep difference of +18.16 [9.03, 27.28] pp.
* Within the flat group the direct 24′ reference difference is +0.08 [−0.33, +0.49] pp. Reducing the radius to 20″ gives +17.50 [6.96, 28.04] pp. Halving both bin widths gives +16.27 [3.25, 29.29] pp. Adding spatial or first-shape cells gives +15.80 and +14.27 pp with intervals spanning zero. The two spectral bins above −0.5 give similar point differences of +17.11 and +17.59 pp, with wide uncertainty for A ≥ −0.2.
* With the earlier ASKAP flux and NVSS alone the flat contrast is +15.20 [5.53, 24.87] pp. On the sky shared with SUMSS, using A gives +14.44 [1.75, 27.14] pp. Using the 843–1400 MHz index and 843 MHz brightness gives +5.73 [−8.04, 19.51] pp. The lower value could reflect a less informative color, epoch variability, change in sample composition or bias from a shared flux measurement in the original predictors. These overlapping intervals alone cannot establish any difference between estimators.

[Support and residual differences](../results/racs_resolution_cells_support.csv) · [Grids](../results/racs_resolution_cells_grid.csv) · [Deletion results](../results/racs_resolution_cells_delete.csv) · [Fit status](../results/racs_resolution_cells_status.csv). Recompute all cell and logistic weights per deletion. The unit deleted is a right ascension region in a [Z98 grid](racs_resolved.md). Take the outer Student limits across the seven grids with 0.05/6 per tail for the three main overlap estimates and 0.0125 per tail for the overall and differential cell estimates. Extra checks use the same cutoffs descriptively. Two more flexible or narrower logistic variants use the 6° grid only. The jackknife conditions on the catalog definitions and estimated local epoch references. Sparse cells, residual geography and repeated choices are additional sources of uncertainty.

A practical next test is to predict detections outside the fitted regions, compare the continuous measurement to the flag and check independent frequencies. A variable radio core blended with weak lobes, a biased spectrum, or differences in source fitting could each produce a strong conditional association.

## Reproduction

Use the [Z98 inputs](racs_resolved.md#audit-and-replay), [Windows disk checks](../research/storage.md) and the project Conda environment.

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 144 -- bash scripts/reproduce.sh racs_resolution_balance racs_resolution_cells racs_resolution_figures
```

[Cell analysis](../src/actx/racs_resolution_cells.py) · [Estimator tests](../tests/test_racs_resolution_cells.py) · [Weight tests](../tests/test_racs_resolution_balance.py) · [Plot](../src/actx/racs_resolution_figures.py)
