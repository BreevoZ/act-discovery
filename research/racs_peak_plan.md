# Z112 · Peak and integrated color in a common beam

14 December 2026 after [Z111](../reports/racs_anisotropy.md) 3f1c9b4. Mid total-to-peak ratio differs among the [resolved ACT matches](../reports/racs_repeat_act.md). Earlier experiments found a role for continuous radio size. The following is an out-of-region prediction experiment on previously examined catalogs. It cannot assess novelty on unexamined sky or identify a physical cause by itself.

## Hypothesis

On a common nominal 25″ beam, the difference of peak and integrated spectral indices could improve predictions of millimeter selection. More concentrated emission at higher frequency can produce a flatter peak spectrum at a given integrated spectrum. The same measurements can also change because of different catalog conventions, flux errors, smoothing and variability. An individual source with a flatter peak spectrum need not have a compact jet.

Use all [Z109 radio positions](racs_repeat_axes_plan.md) passing the established ACT support, separately north and south. There are 9,549 and 8,665 respectively. Keep the sample fixed even when changing predictors. Use 887.5 MHz RACS-low1 and 1367.5 MHz RACS-mid. Denote their integrated measurements by T₁,T₂ and reported peaks by P₁,P₂. Let Rᵢ = Tᵢ/Pᵢ and L = ln(1367.5/887.5). Verify the identity

$$
K=\ln R_1-\ln R_2=L(\alpha_P-\alpha_T)
$$

where α is computed between the two corresponding measurements. α_T here uses low1 alone at the lower frequency. Use the low1 Gaussian and the mid source as previously matched. The peaks can refer to different pixels in the two catalogs. Selection still uses the low2 measurements.

## Main prediction test

Predict the ACT DR6.02 center within 40″, using the same labels as [Z110](racs_repeat_act_plan.md). Perform five-fold cross-validation separately within each region using 18° sectors of right ascension modulo five. Fit all spectra together. Measure the held-out mean negative log likelihood per source over **all** spectra. The primary gain is the loss of a totals-only model less the loss after adding K. Require a positive lower limit in **both** regions at 0.0125 per Student tail across seven RA grids. Delete each region from training and evaluation, refit all folds and recompute the paired gains. Use the outer limits. Record every fold and evaluate model calibration.

Use a fixed logistic model with unit ridge penalty except on intercept, f = ln(T₁/50 mJy), c = clip(α_T, −1.8, 0.9) + 0.7 and h = max(c − 0.2, 0). Include intercept, f, c, f², c², fc, h, fh and ch. Add k = clip(K/0.05, −3, 3), k², kf and kc in the expanded model. No hyperparameter selection from these results.

## Alternatives and falsification

Evaluate peaks alone with the same basis, and the mean of the two log ratios in place of K and jointly with it. Fit a linear K variant. Examine Brier loss, spectra, calibration, performance in contiguous held-out regions, changes relative to the measured radio epoch difference and finer low2 width, SPT-SZ and AT20G. Check for leverage from outliers, shared sky, target geometry, differences in fitting, signal-to-noise and the low1 size cut. Test how shared measurement errors can create apparent conditional information in K. Distinguish prediction from an inference about intrinsic morphology or true spectra. Use [the disk interlocks](storage.md) and the existing data.
