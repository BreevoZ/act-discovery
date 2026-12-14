# Z95 · Fixed brightness and radio color dependence of survivor y

14 December 2026. The [Z93](racs_survivor_spectrum_plan.md) paired standard y slope for NVSS–ASKAP color is −0.957 [−1.260, −0.654] in $10^{-6}$ per spectral-index unit at fixed ASKAP flux. At fixed F, this color is a transformed 1400 MHz brightness. Is there evidence of a dependence on both measurements, or does knowing one brightness suffice?

## Change the conditioning variable

Use the same 3,685 ACT survivors with NVSS matches from Z93 in −40° to −25°. Keep the 2.1′ paired y, spatial cells, radio-shape controls, code, older compact flag and signed and absolute ASKAP change as in Z93. Replace the geometric-mean ASKAP brightness in the log and quadratic and bin definitions with NVSS brightness. Use its own scale for extrapolation bins below 20 or above 300 mJy. Compare the color slope at fixed NVSS with fixed ASKAP by joint deletions on the seven grids. Also compare on the common 20–300 mJy range in both and when holding a geometric mean across bands fixed. As a cross-check enforce exact linear reparameterization with common intercepts and linear log brightness only. A spectral ratio shares measurement errors with the conditioning variables.

Repeat the comparison on older-only SUMSS and NVSS colors without ASKAP flux in the color, on the intersection with SUMSS at all three reference frequencies, and on the independent northern extension −30° to −25° without SUMSS. Inspect reference terms, cluster exclusion, mask clearance, brightness, spatial subsamples, spectra on both sides of the flat-spectrum cut, orientation and residual weighting, single ASKAP epochs and the other maps. The extension sky has contributed to the pooled result. No claim about fresh confirmation.

Use the same descriptive two-sided 0.0125 tails as Z93 for the two main conditioning choices. Treat extensions and threshold variants as diagnostic. Test out-of-direction prediction by one flux or both as a separate validation. Preserve any dependence on conditioning and absence of gain for a second band. [Host interlocks](storage.md) and local checkpoints only.
