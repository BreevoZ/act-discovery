# Z116 · A low2 and mid selected ACT test of an affine forecast

14 December 2026 after [Z115](../reports/racs_prediction_noise.md) through 2f5019a. The older low1 selection on fitted width can break the centered-error assumption. Construct a denominator without using low1 properties, including its positions. Keep the geometry and results separate from prior [Z112](../reports/racs_peak.md) forecasts. Much of the sky will be familiar. This is a new design on existing public data.

## Denominator before the low1 match

Use 40 to below 300 mJy integrated low2 sources in −55° to −25° declination at absolute Galactic latitude greater than 20°, keeping both S and M codes and resolution flags 0 and 1. Match low2 and the 25″ mid source catalog directly using their corrected positions. Require isolated reciprocal neighbors within 6″, next neighbor distance greater than 90″ in both full ≥8 mJy projections, mid code S and flag 0. Use the [Z85 footprint and eligible offset requirements](../reports/racs_epochs.md) at low2 positions, keeping a separate ACT north and south. Label a translated ACT center within 40″ of low2. Use low2 as a reference even if the low1 projection has no usable object. Record attrition and overlaps.

Then look up the low1 counterpart within 10″, using the full projections, reciprocal and single Gaussian. Do not impose a low1 ratio, upper flux or S/N cut on the main comparison. Keep unmatched sources in bounds. Check angular shifts, separations, duplicates and ID consistency against earlier linked positions. Include stricter and broader match rules and compare to the preceding 1.12 cut. Low2 and mid observations share ASKAP with low1 and hence can still share instrument errors.

## Primary test

Freeze the approximate Z115 synthetic-population affine logit $-2.511+1.200\ln(P_1/50)+3.167(\alpha_P+0.7)$, where P uses low1 and mid peaks, and $\alpha_P=\ln(P_2/P_1)/\ln(1367.5/887.5)$. Do not refit on the new labels. Write β for its coefficient on log low1 peak at fixed mid peak and p for the probability. Define

$$
r={\rm clip}(\ln(T_1/P_1)-0.034,-0.05,0.05), \qquad G=\beta r(p-Y).
$$

Here the center is an assumed common size offset informed by the earlier sample. G is the local gain derivative for perturbing the log low1 input by minus r. Positive favors extrapolation. Before conditioning on the low1 match, a fixed offset plus centered symmetric linear noise in the log ratio leaves r centered. The clipped factor attenuates both signs without changing them, so the positive-part proof of [Z115](../reports/racs_prediction_noise.md) applies. It still assumes independent low1 measurement errors conditional on other predictors and outcome, a well sampled untruncated fit, known true noise level and a reference peak input consistent with the assumed source model.

Use $-0.05|\beta|$ for every missing G to bound the full-sample average below, with the opposite sign for the upper bound. The selected comparison is the lower endpoint *minus* the stationary gain ceiling at effective true S/N 80, where inverse squared S/N is averaged over the entire denominator. Require the lower spatial limit above zero for both regions under these assumptions. Use [the seven grids](racs_peak_plan.md), including all rows in each deletion, Student tails 0.0125 and outer limits. Report the observed S/N proxy, the required effective true S/N, and sensitivity to noise inflation. This is a conditional benchmark. Report failure regardless of complete-case results. If matching or ratio offsets can be wrong even among included sources, give sensitivity to that too.

Additional probes include different centers and clipping, stricter radio criteria, low2 resolution, ACT radii, positions shifted to eligible 24′ controls and offsets of the predictor. Compare the actual incremental held-out performance on this support. Avoid significance claims for variants, especially after choosing the center from prior data. No additional downloads. Check [host safeguards](storage.md) throughout.
