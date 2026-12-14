# Z99 · Try to remove the unexpected resolution effect

14 December 2026 after [Z98](racs_resolved_plan.md) 4e894a2. The adjusted ACT site excess for the flag-1 group is +2.36 [+0.84, +3.89] pp. Before adding the NVSS/ASKAP spectral terms the estimate is near zero. At similar measured spectrum, is there more mask matching, or has the model manufactured this association?

## A discriminating comparison

Use the 9,370 objects with two radio epochs and NVSS. Compare the excess within 40″ of translated ACT subtraction centers versus the 24′ references. Use nonnegative [overlap weights](https://arxiv.org/abs/1609.07494). Predict the second-epoch resolution flag with unpenalized logistic regression. Weight each flag-1 source by one minus the probability, each flag-0 source by the probability. Normalize separately by class. Verify exact mean balance numerically for all fitted covariates. The target is an association on common support, with no causal interpretation. The rule depends on measured flux and noise.

Fit three primary balance models before seeing new estimates. Always include right ascension and declination, code, noise, beam, first-epoch morphology, position agreement and NVSS compact flag. Use nonlinear brightness and color terms, with interactions.

1. Two ASKAP fluxes and the NVSS spectrum, including the signed and absolute local change. Test whether greater flexibility and positive weights alone suffice.
2. Only first ASKAP and NVSS fluxes and their color. Omit all information about second-epoch brightness and its changes from the balance variables.
3. First ASKAP only, no NVSS brightness or color, still including the nominal compact flag as a diagnostic of source size.

Use 0.05/6 in each Student tail for the three associations, taking the outer limits on seven grids with full refits. Report paired changes but distinguish selection of the overlap population from differences in conditioning. Check coarse joint cells, discrete color intervals, sensitivity to high and low flux, peak ratios, older SUMSS–NVSS color on common sky and inclusion of the resolution-defining size as a deliberately difficult overlap check. Inspect model failure, negative controls and residual imbalances. Preserve weak or reversed results.

If a conditional association survives, evaluate a different hemisphere or instrument, examine how the angular resolution boundary contributes and test explanatory mechanisms. Reuse existing inputs and [host interlocks](storage.md).
