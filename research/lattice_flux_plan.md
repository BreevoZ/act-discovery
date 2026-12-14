# Z49 · Which radio components carry the excess in the preferred ACT classes?

14 December 2026 following 8741254. The [Z47 flux diagnostics](../reports/radio_validation.md) suggest that sub-20 mJy NVSS entries contribute disproportionately to the signed periodic response. [Comparing independent classifications](lattice_transfer_plan.md) also suggests that the change of class itself depends on brightness. These estimates were seen before choosing the question. All inference is exploratory.

## A comparison of fluxes rather than holes

Use both radio samples from [the fixed study](lattice_radio_plan.md). The three-period ACT label is W = 5 for B and −4 for A. The corresponding external label uses the floor of the continuous native coordinates with equal splitting at integral ties, as in Z48b. Use 40″ apertures around two half steps and eight transported 10′ controls. Work with separate radio rows. Mark a row faint for integrated flux density below 20 mJy at the catalog frequency. Thresholds do not select the same physical sources in the two bands.

For a stratum let F and H be faint and brighter *excess counts*, each a sum with positive and negative weights across all ACT fields. Let X and Y sum a mark over the same entries with the same weights in F and H respectively. Estimate

    D = sum_s (X_s H_s − Y_s F_s) / sum_s (F_s H_s)

after excluding every product between entries belonging to the same ACT field. This difference of means targets the composition among **matched components**. It weights sky strata with opportunities for both types. Do not drop strata based on observed excess. Use all, including negative-control contributions, require a stable aggregate denominator, and show that denominator. With signed counts it is a ratio of background-subtracted pair products. This estimator does not assume one association per field. Cross-field pairs in clustered radio populations and repeated control entries can still bias it.

The initial comparison uses 6° cells as strata. Predict a positive D for W from the ACT center, and for the change W(ACT) − W(external), without requiring the external-phase term by itself to be zero. Include the external label as a third contrast and report all six tests together with conditional Holm sign probabilities and regional bootstrap estimates. Recalculate with smaller and larger cells, the 60″ cap, 7′ and 18′ controls, compactness (limiting major axis), catalog positional errors and angular separation. Use the reported RA uncertainties with their correct units. Keep all component results and weak denominators. Inspect counts by finer flux bins where possible. Check removal of multiple radio entries and chance alignments. The difference between estimates before and after restricting an offset is itself selected on an outcome.

## Validation

Check the pair algebra against explicit ordered pairs including negative controls and evaluate simulated fields with geographic trends, injected class transfers and visibility depending on flux. A robust flux contrast might be useful for modeling catalog selection. Source spectra, sensitivity, resolution, catalog morphology, extended emission, subpixel localization and radio positional precision may all affect it. Radio flux is not an ACT signal-to-noise measurement.

Use only the signed local inputs, preserve all earlier findings, the [disk safeguards](storage.md) and the WH24 reserve.
