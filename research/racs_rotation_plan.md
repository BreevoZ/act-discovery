# Z111b · Falsify the conditional shape trend with radio fit geometry

14 December 2026 after [Z111](racs_anisotropy_plan.md) 83f9b02. The joint primary criterion failed. For resolved steep spectra the partial slope in ACT is −0.61 pp per 0.02 in χ. It is small for code S and stronger for M, and its interval spans zero after matching on spatial cells, changing the size control to trace, or trimming extreme shapes. In flag 1 about one in ten signed inferred minor eigenvalues is negative. This is an exploratory attempt to explain an association already seen.

## Gaussian closure

Write T for the observed low2 trace, χ for the magnitude of the estimated source quadrupole divided by T, and b for the complex beam moment divided by T. For a Gaussian the predicted integrated to peak ratio Rg is the product of the fitted FWHM divided by the product of the beam FWHM. Quantify log(R/Rg) where R is the actual ratio. Compare S and M records and the slope after adding this residual and limiting it. Repeat with nonnegative signed eigenvalues, dropping high-leverage rows, and accounting for continuous association with the reported beam angle.

## Forward rotation

Hold the source trace and χ fixed, rotate the source in the beam frame by a uniform physical angle and keep the beam fixed. The multiplicative change in Rg is given by the square root of the ratio of 1 minus squared spin modulus after versus before. Hold log(R/Rg), integrated flux and noise fixed. Thus the peak, signal-to-noise and classification envelope all change. Verify the formula against explicit rotated covariance matrices. Analytically integrate over angle where possible, and verify against a grid. Evaluate the fraction of selected objects for which the envelope classification changes at any angle. Report the expected changes for a random angle. Restrict a sensitivity comparison to a label that is invariant over the entire rotation and nonnegative eigenvalues. This forward experiment describes a fixed elliptical fit. It cannot model detection, deblending, changing noise, spectral selection, different components or a physical source with a negative eigenvalue.

## Diagnostics

Audit stability in independent angular cuts on beam-relative direction. Check the extra grouping by low2 field, retaining a failure if the design is underdetermined. Drop regressors only when redundant after centering and document identifiability. Implement a direct reduced-matrix comparison within fitted cells and one independent way to assess the uncertainty. Give any contrary results the same status. No new inputs. Use the [existing host safeguards](storage.md).
