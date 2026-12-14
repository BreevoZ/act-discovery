# Z115 numerical implementation · Radio proxy experiment

14 December 2026 after [the theory plan](racs_prediction_noise_plan.md) and 6c8944a. For the concentrated truncation example, a 1.12 ratio cut can violate the unconditional bound. These cases assess scale and sensitivity with a more realistic brightness distribution. They are synthetic conditional comparisons.

## Population and targets

Use Z112 ACT north with 9,549 selected positions and RA folds as fixed design points. Treat the two *peak* measurements of each position as latent fluxes, with no true total-to-peak difference. Take the mean of the five Z112 northern peak-only coefficient vectors and apply to the latent fluxes. Draw new Bernoulli outcomes with these probabilities, sharing the draw across cases. Also score predictions using the probabilities themselves as expected labels. No survey outcome enters the simulations except through that fixed prognostic relation and the prior summary comparisons.

Use joint Gaussian log errors for (peak, total) in each band using [Z114](../reports/racs_gaussian.md). Make draws independent between bands and positions. Share the underlying standard deviates across scenarios. Use 64 replicates and preserve small per-realization tables. Set b = 1 in both bands unless indicated.

* Constant true peak S/N 25 and 100, plus 25 with upper low1 ratio cut 1.12.
* Flux-dependent S/N set by reported low1 RMS and adopted mid RMS 0.25 mJy, also 0.15 and 0.5. Add restrictions on detected totals, holding the existing low2 flux fixed only to reproduce the geometric mean selection. Also test the apparent median shifts 0.034 and 0.022 in log ratio before selection.
* Replace low1 covariance by the proportional Gaussian maximizing the minimum-variance weight or by the q = 0.63 ring. Include an additional independent 0.022 SD Gaussian error in each log total and a separate apparent broadening with a loss in peak at fixed total.
* Adversarial measurement alternative. Add 0.8 U to low1 log peak and 1.8 U to its log total with U of SD 0.022, drawn independently of latent positions, radio brightness and synthetic events. The coefficients deliberately favor extrapolation to 1.8. This case tests identifiability outside the stationary model. It is not a fitted noise model or evidence for such a coupling in ASKAP.

## Checks

Use an affine logit with intercept, log low input and untruncated measured spectral index, and the nine-column forecast. Refit within five folds. Compare TT with added K, PP, and a fixed 1.5 low1 weight at unit mid weight. Check a fixed affine score against the unconditional derivative and finite-change budgets before selection. Estimate how changes in noise, selection and modeling affect held-out gains. For the transfer weighting simulation fit the earlier grid on the full synthetic north and compare mean λ at least as large as 1.85938 and related measures. Retain training scores separate from test-fold results. Use the same comparison even when an alternative noise model moves the result away from observed values.

The reported RMS may be affected by a detection or include a background contribution. Peak measurements inherit selection, structure and noise. Values of assumed noise and inflations are sensitivity parameters. No new data downloads. Follow [the active interlocks](storage.md).
