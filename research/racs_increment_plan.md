# Z87 · Predictive value of two radio epochs after an older measurement

14 December 2026. The [two-epoch association](../reports/racs_epochs.md), the [SPT cross-check](../reports/racs_spt.md), and the [pointing-dependent spectral comparison](../reports/racs_compare.md) are already known. This protocol precedes joining the older catalogs to these two-epoch ACT outcomes. It is hypothesis refinement on previously studied sky.

## Targets

Can a simple, fixed learner use **the size of the change** in addition to the sign, mean, structure and older radio observations on sky withheld from model fitting? If a flat spectrum or compact structure carries the whole association, the two-epoch gain could disappear. The older fluxes are independent measurements taken in different survey years and at different frequencies. They can carry source variability, beam and selection effects of their own.

Use all [Z85](racs_epochs_plan.md) ACT-support S and M objects, pooling $20\le F<300$ mJy. Predict the binary translated 40″ site indicator at the anchor. Match the low1 position to [SUMSS and NVSS](radio_inputs.md) using the signed Z80–81 joins, reciprocal nearest within 10″, neighbor distance >90″ in the older catalog, positive integrated flux. Fit separately

- south of −40°, with SUMSS 843 MHz. Use the log flux ratio to the RACS geometric mean F as a previous, almost same-frequency observation.
- from −40° to −25°, with NVSS 1400 MHz. Use the log flux ratio divided by $\ln(1400/887.5)$ as a noncontemporaneous spectral proxy.

Report the ratio, retention and microwave rates including unmatched cases. Examine the smaller common sample from −40° to −30° with both older observations, including an older spectral proxy independent of RACS. Do not use any ACT measurement to choose a radio match.

## Design and inference

Use the [Z82](radio_act_phase_plan.md) logistic ridge penalty on all terms except the intercept. Fixed scales. Baseline includes log F, its square, centered declination and square, RACS S/M label, both integrated/peak ratios and their squares, position discrepancy, noise in both observations, tile radii and low2 beam, older position discrepancy, older compact flag, the older proxy including a hinge and a quadratic, and interactions of log F with proxy and hinge. Include $U/0.1$ with $U$ from Z85. Add **one** coefficient for $|U|/0.1$. This tests a kink in a model linear in signed change. A sufficiently flexible function of signed change can represent exactly the same information. Also score a model omitting signed change and compare with adding both terms. Hold the unsupervised, leave-source-out radio field fixed. Test using the raw ratio in place of the local subtraction.

Predict each source once with all sources of the same $\lfloor\mathrm{RA}/18°\rfloor\bmod 5$ fold withheld. Use the mean paired Bernoulli log likelihood gain per source, positive favors the larger model. Refit both models in each fold after removing a whole RA region from training and evaluation. Repeat on the same seven grids as Z85. Use $(K-1)$ times the population variance of the K delete estimates, Student $K-1$ intervals with tail 0.0125 to allow two directions, and take the outer envelope. Call the incremental prediction replicated only if both lower bounds are positive. These are approximate spatial diagnostics. Report Brier improvement, gain by flux band and S/M, calibration and influence of large changes. Check rotated folds, disjoint halves of RA, closer matches and the both-catalog comparison. Use analogous SPT sync matching in its own region as a supplementary check. Do not treat shared objects as new independent evidence.

All inputs local. [Host checks](storage.md) apply. No new cache of source positions or large outer products.
