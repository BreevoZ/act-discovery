# Z88 · Cost and value of individual radio measurements

14 December 2026. [Z87](racs_increment_plan.md) estimates are known. They improve held-out log score in the south and are inconclusive in the north. Adding the older pair in their common sky yields a smaller gain, with both the sample and the predictors changing. The following comparison is a follow-up after looking at the data.

## A paired experiment on the same sky

Use exactly the 2,826 Z87 ACT objects matched to both older surveys. Keep its morphology, astrometry, noise, spatial folds, ridge and all deletion grids. For each combination of older flux information (neither, SUMSS, NVSS, both) compare the signed-change model with and without the absolute term. Retain both older position discrepancies and compact flags throughout to isolate flux information. Include the derived older spectral proxy B when both fluxes are used. Test attenuation of the gain between each single-archive and both-archive case on the very same held-out sources. Report the remaining absolute-change gain for both. Use the paired seven-grid deletion envelope with 0.0125 in each tail for the two attenuation contrasts. Identify changes in gain conditional on flatter and steeper B (split at −0.5). These groups are descriptive. A noisier slope on fewer objects can also account for the smaller estimate.

## Treat the second observation as missing

On the same rows, replace $F$ by either $F_1$ or $F_2$, including where it enters the older ratios. Compare with the combined predictor. Keep shape and position inputs from both epochs to isolate the contribution of the integrated flux. Also drop the second-epoch metadata in the early-only forecast for a practical benchmark. Use low1 positions for all, so the late-only forecast still has low1 astrometry. The eligible sample is selected from all four surveys. This compares information within the matched sample, without predicting outcomes for a genuinely absent or unidentified counterpart.

Apply the corresponding flux ablations to Z87 south with SUMSS and north with NVSS. Separate averaging the two ASKAP measurements from adding both change terms. Check the relative gain for objects with $|D|<0.20$ and $|D|\ge0.20$, and for the two older spectral strata on the overlap. Monitor out-of-sample calibration, losses from large changes, and both mean Brier improvement and paired log score. Use the same deletion rules. Additional contrasts are exploratory.

A superior forecast would establish value in the radio measurements under this learner and selection. It would not identify individual variable sources. No new observations, no access to reserved fields. [Host safeguard](storage.md) applies.
