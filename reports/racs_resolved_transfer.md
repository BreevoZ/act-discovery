# Does the radio spectral relation transfer to resolved sources?

14 December 2026 · Z98b · [Plan](../research/racs_resolved_transfer_plan.md) · [Sample](racs_resolved.md)

**Yes for the direction of the association. Its strength may differ.** In 3,892 additional unmasked positions, a flatter measured radio spectrum predicts more negative compensated y at fixed flux in either band. Training on the other resolution group gives almost the same mean squared error as training on this group. This does not establish equivalence. Selection into the mask varies much more strongly with the spectral index among flag-1 sources. That observation complicates any inference from the remaining sources.

![Radio color slopes and the change in squared prediction error](../figures/racs_resolved_transfer.png)

[Vector figure](../figures/racs_resolved_transfer.pdf) · [Statistics](../results/racs_resolved_transfer_main.csv) · [Grid checks](../results/racs_resolved_transfer_grid.csv) · [Deletions](../results/racs_resolved_transfer_delete.csv)

## Same conditioning within each group

Repeat [Z95](racs_survivor_pivot.md). Use the index A between the geometric mean ASKAP flux F at 887.5 MHz and NVSS flux N at 1400 MHz. Regress paired 2.1′ standard y on A. Use log flux, its square, and cell intercepts in the stated conditioning band. Adjust for signed and absolute local change, both radio size ratios, pair separation, two noise levels, field radius and NVSS compact flag within each group. For the mask test replace y with the excess incidence within 40″ of a translated mask center. Deletions are paired on the union of regions, including when one sample loses no rows.

| Outcome per unit A | Flux held fixed | Flag 0 | Flag 1 | Flag 1 less flag 0 |
|---|---|---:|---:|---:|
| Paired y in 10⁻⁶ | F | −0.957 | −1.193 [−1.613, −0.773] | −0.236 [−0.733, +0.261] |
| Paired y in 10⁻⁶ | N | −0.774 | −0.872 [−1.292, −0.452] | −0.098 [−0.551, +0.355] |
| Excess incidence in pp | F | +19.07 | +31.65 | +12.58 [+6.98, +18.18] |
| Excess incidence in pp | N | +18.30 | +28.59 | +10.28 [+2.51, +18.06] |

These are linear projections on different distributions. Changing the conditioning flux changes the estimand, cell assignments and sensitivity to noise. Nonlinearity in a *common* response could induce different slopes. Excluding second size and radio change gives excess slope differences of +13.67 and +11.21 pp per index. Paired y slope differences are then −0.308 and −0.132. With 24′ reference apertures, the y differences are −0.151 and +0.038. Both differences at each of 1.2′ and 2.4′ are also consistent with zero.

## Forecasts with held-out sky

Withhold 18° sectors of right ascension by sector number modulo five. Following the [prior forecast](racs_survivor_pivot.md), use all linear and quadratic terms in the listed log fluxes centered at 80 mJy, plus their product for joint models. Use ridge weight one on the nonconstant terms relative to summed loss. Fit separately to each flag, then predict the same withheld directions for both flags. Also train a pooled model without a flag. The table gives mean squared error of paired y in 10⁻¹².

| Test population | Mean | F alone | N alone | F, N within group | F, N other group | F, N pooled |
|---|---:|---:|---:|---:|---:|---:|
| Flag 0 | 4.5855 | 4.5359 | 4.4739 | 4.4108 | 4.4179 | 4.4084 |
| Flag 1 | 5.1508 | 5.0393 | 4.9940 | 4.9171 | 4.9161 | 4.9130 |
| Both | 4.8759 | 4.7945 | 4.7410 | 4.6709 | 4.6738 | 4.6676 |

* Within flag 1, the two-band gains over the single-band baselines are **+0.1222 [+0.0206, +0.2238]** and **+0.0768 [−0.0091, +0.1628]**, or 2.43% and 1.54%. With contiguous holdouts the gains are +0.1224 and +0.0785, again uncertain for the higher-frequency baseline. The alternative linear models give +0.1233 and +0.0766, both with positive lower limits. Results for the displaced controls are close to zero.
* The estimated advantage of group-specific training over using the opposite group for flag 1 is −0.0010 [−0.0572, +0.0553]. With all 7,577 survivors, training separately instead of pooling gives −0.0033 [−0.0185, +0.0119]. The [fold table](../results/racs_resolved_transfer_risk.csv) shows a caveat. Training on the opposite flag changes the average observed minus predicted y to −0.055 for flag 0 and +0.047 for flag 1, in millionths. Aggregate loss can obscure offsets.

The two survivor slope differences and the two within-flag-1 gains form separate families. Use outer limits over the seven [Z98 grids](racs_resolved.md) with 0.0125 in each Student tail, removing the same direction from fitting and evaluation and fully refitting. Other contrasts including the larger mask slopes are exploratory. Neither the spatial folds nor the new resolution group remove the effects of repeated use of a common release, correlated measurement error or mask selection. The level of prediction error remains high even with both frequencies.

Run the [Z98 commands](racs_resolved.md#audit-and-replay) to regenerate the [fits](../src/actx/racs_resolved_transfer.py) and both figures.
