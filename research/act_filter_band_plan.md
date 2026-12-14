# Z118 · Do finite angular bands account for the apparent gain?

14 December 2026 after [Z117](../reports/act_filter.md) through 966aa8c. The nominal Gaussian matched-derivative filters reduce local background power in all four prespecified comparisons. The very smooth map with three deprojections also has an implausibly large apparent gain and a nearly singular matrix. [LAMBDA](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) gives approximate effective maximum multipoles of 17,000 for most products, 11,000 with two deprojections and 4,000 with three. A nominal injected Gaussian contains structure that may not be in the released maps. Keep the learned Z117 weights and compare after correcting for the response of both estimators to the same sky model. Stay off the central radio positions.

## Transfer sensitivity

In the local plane, let σ denote the nominal Gaussian width in radians and $q=\ell\sigma$. Replace the untruncated reference by
$$
B_{L,u}(r)=\int_0^{L\sigma} q\,e^{-u^2 q^2/2}\,J_0(qr/\sigma)\,dq .
$$
Here u is the beam width ratio, r is in radians, and the amplitude is in fixed nominal peak units at constant total flux. Calculate at native pixel centers. Include a check in the infinite limit, independent quadrature or explicit spherical sums and test that the band-limited derivative need no longer match. Also consider a rolloff over the final 20% of the band. Include the coarse 4,000 and intermediate 11,000 limits and perturbations of the nominal cut. Do not estimate a radio transfer from the background auto-spectrum.

The primary target is background power divided by squared mean response at u = 1 for a population of equal-amplitude, centered sources. Take the ratio of the Z117 local 2.1′-derivative filter to the original normalized 2.1′ disk and ring. Use a sharp 17,000 limit for y and tSZ-deprojected temperature, independently north and south. Use the same held-out test sites, weights, training, deletions and four-comparison intervals as [Z117](act_filter_plan.md), refitting after each spatial deletion. Require positive mean responses and all four upper limits below one. Also check CIB-deprojected y and the same quantity for three deprojections at 4,000. Flag near-zero responses, sign changes, derivative errors and differences between a common normalization and per-position normalization. This ratio measures scatter of individual background values, without accounting for covariance between sources. It need not give a gain of the same size for a stack.

## Inspect available angular structure

Use clean contiguous native pixel strips in each survey region, both along parallels and along meridians. Retain strips wholly in the footprint and clean in both rows of the source and inpaint masks. Use 512-pixel strips with a high-order cosine taper or concentrated spectral windows. Locate any steep fall in typical periodogram power near the nominal bands. Check window leakage, orientation, changes in strip length or taper and spectra of synthetic band-limited signals. Avoid interpreting a projected one-dimensional spectrum as a two-dimensional power spectrum. [Das, Hajian & Spergel](https://arxiv.org/abs/0809.1092) discuss spectral leakage in small CMB patches. No attempt here to reconstruct an absolute transfer function from noise or foreground power.

Use existing validated maps only, compact position coefficients, small quadrature grids and [the project disk interlocks](storage.md). No new data downloads.
