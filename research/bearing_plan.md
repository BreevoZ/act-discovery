# Z40 · Predict the mask-selection interaction by integrating over bearing

**14 December 2026, after the [crossed translation experiment](../reports/mask_translation.md).** Z39 identifies a depletion of the tagged contribution when the same translated mask selects apertures and identifies systems near source holes. Its sign, apparent localization at small line-of-sight separation and strength relative to the original effect can resemble physical association. A finite random-screen example produces that behavior by construction. Can we quantitatively predict it in these data without using the observed direction from each galaxy to each cluster?

## Geometric prediction

Keep every measured [Z39](mask_translation_plan.md) spectroscopic difference, radius, cluster redshift, projected separation, center eligibility, mean subtraction, reference normalization and composition adjustment. For an anchor a and contributing detection c at separation $\theta_{ac}$, calculate

$$
\bar J_{vac}=\int_0^{2\pi}\frac{d\phi}{2\pi}\,
J_v\big(\operatorname{destination}(a,\theta_{ac},\phi)\big).
$$

The function $J_v$ tests for a displaced source or inpainting exclusion at a science pixel center within 5′. Average over the actual small circle on the sphere. Insert this weight in place of the observed tag for a geometry-only prediction G. Use $J-\bar J$ for the residual. Because the sky integral is linear in a tag, this separation also holds after reference centering and at each resampling. This is conditional on the actual radial galaxy–cluster associations, including the inferred cluster positions in the radial kernels. It cannot predict the total signal or effects of missing detections.

An independent mask and isotropic systems would suggest that the bearing contains little information especially for displaced masks. A true association of source holes and detected systems, catalog incompleteness at holes and spatial variation in the instruments and tracer selections can all violate the uniform-bearing approximation. The same object appears around multiple anchors. No independent random bearings will be assumed for inference.

## Tests specified before measuring G

Use the 171 regions and full and zero-flag ACT compatible catalogs from Z39 with identical weights and shifts. Compare the original paired, displaced paired and crossed results, the interaction $D_0$, displaced mean $\bar D_T$ and extra interaction $D_0-\bar D_T$. Retain the full near-minus-far comparison. The local family is eight two-sided paired tests. For each of the two catalogs test the following residuals.

1. Displaced mean interaction.
2. Extra interaction.
3. Original aligned response $M_{00}$ within strata.
4. Difference in original and mean displaced **main-sample** aligned tagged contributions, before the strict cut.

Use Holm adjustment within this family. Report paired regional uncertainty, true deletion, resampling and sensitivity to larger sky regions, preserving all dependencies. Report a two-sided 95% ratio interval for predicted to observed displaced interaction. For a descriptive accuracy benchmark check inclusion within [0.8, 1.2], with no claim of equivalence when a test for zero residual fails. Include line-of-sight windows, incompatible detections and western comparisons with eRASS1 as exploratory checks. If a residual appears, investigate its dependence on separation and catalog selection in later work.

Prefer exact integration with independent pixel tests. Validate any accelerated integration by exhaustive direct geometry on small patches, including dense exclusion, wide source masks and map seams. Verify identity with the original detection tags and measured moments. Audit at least two different implementations on actual and simulated windows. Store only compact restartable regional sums. Follow the [dual readers and disk interlocks](storage.md). No additional science data transfers or replay trees.
