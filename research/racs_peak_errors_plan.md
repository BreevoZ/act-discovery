# Z113 · Which measurement matters, and does K require a shared baseline?

14 December 2026 after [Z112](../reports/racs_peak.md) 1c6764b. The peak-only model improved on the integrated model in both ACT regions. We know the endpoint comparisons already. Freeze the following diagnostic contrasts before the two mixed models. Use the Z112 labels, samples, folds, log loss, full regional refits and seven outer spatial intervals throughout.

## Two independent input choices

For each band choose the numerical integrated (T) or peak (P) flux. For the ordered choices TT, PT, TP, PP feed the resulting low1 flux and two-band spectral index to the same nine logistic columns. Use the *same rows* and test folds. If M denotes held-out log loss, estimate the average gain from replacing the low1 measurement

$$
g_1=\{M(TT)-M(PT)+M(TP)-M(PP)\}/2
$$

and analogously $g_2$ for mid. Verify $g_1+g_2=M(TT)-M(PP)$ and $g_2-g_1=M(PT)-M(TP)$ under every deletion. Positive $g_2-g_1$ means mid matters more. Also report the gain from replacing both less the sum of isolated gains. Each attribution depends on the pairing of the other band and the scale of the prediction loss.

Use the difference $g_2-g_1$ as the new main contrast. Call a dominant band only if the same sign excludes zero in **both** ACT regions using Student limits with 0.0125 per tail. Retain Brier score and external catalogs as secondary. Inspect interpolation $\ln T_i-\lambda_i\ln R_i$ with $\lambda_i$ from −0.5 to 1.5 in steps of 0.25 on the two axes. Map held-out scores, without a test claim for the best point. If extrapolation looks useful, evaluate a separately fixed spatial transfer direction with no adjustment to test targets.

## Separate telescopes

Select the subset of the northern ACT sample with reciprocal isolated [SUMSS and NVSS matches](radio_inputs.md) within 10″, using the same definitions as [Z87](../reports/racs_increment.md). Compare on exactly this intersection. Add K with the same four terms to a model based on earlier integrated 843 MHz flux and the 843 to 1400 MHz spectral index, then to the usual ASKAP TT and PP models. Compare the three incremental log gains and their paired differences. Test sensitivity to a 5″ requirement and to combining the earlier and contemporary measurement bases. Record sample flow, changes in coverage and calibration. Additional checks are exploratory.

K could help at fixed contemporary integrated measurements from shared fitting errors alone. It could also predict ACT through flux, spectrum or structure associated with the source, observing geometry or correlated selection. Using other instruments for the baseline eliminates direct algebraic reuse of the four ASKAP numbers. It still conditions on selection and introduces differing beams, noise and time variation. Both successful and unsuccessful earlier-survey predictions need a measurement model. Develop and check that model in a further experiment. Keep [interlocks](storage.md) and all raw inputs intact.
