# Z117 · How much background can be removed at a fixed beam response?

14 December 2026 after [Z116](../reports/racs_affine.md) through 6180b86. This stage uses displaced positions only for fitting and comparisons. The [Z92 sample](../reports/racs_survivor.md) and old aperture results are familiar. Keep any new on-source analysis separate.

## Motivation and scope

[Scale-adaptive filters](https://arxiv.org/abs/astro-ph/0204149), the [Mexican hat wavelet family](https://arxiv.org/abs/astro-ph/0604376) and [constrained matched filtering](https://academic.oup.com/mnras/article/484/2/1988/5288000) already describe related optimization and template constraints. Here we aim to compare to a published-map aperture at the *same local gain and beam derivative*, including finite pixels, subpixel position, hard truncation and an empirical curve of background power against sensitivity to angular scale. Treat the [DR6.02 nominal smoothing](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) as an injection convention. The effective signal from an arbitrary radio spectrum can have a very different shape in a [needlet combination](https://arxiv.org/abs/2307.01258).

## Filters

At fixed total flux in the small-angle approximation, let $x=\theta^2/(2\sigma^2)$, nominal FWHM 1.6′, $B_u=u^{-2}\exp(-x/u^2)$, and $D=\partial B_u/\partial\ln u|_1=2(x-1)B_1$. On the native pixel centers inside 3.5′ use exact angular distances and area weights. Form five dual coefficients from regressors $B_1,D,L_j(2x) B_1$ for j = 2,3,4 with ordinary Laguerre polynomials and a fitted constant. An amplitude estimate has weights $(1,d,c_2,c_3,c_4)$ on the coefficients, so a constant has zero response and nominal B and D have responses 1 and d. Check these identities per location. Include normalized disk minus equal-area-ring apertures of 1.2′, 2.1′ and 2.4′ and verify the corresponding unnormalized signals against Z92.

Estimate second moments of the dual coefficients at the 24′ reference positions within training folds, independently by region and map. Use the inverse to minimize estimated mean square subject to each response constraint. Derive and check the parabolic cost as a function of d. Preserve conditioning diagnostics. Include a zero-derivative choice, a free derivative and the fixed-derivative matches. Stress with an area-weighted white background, smooth flux-conserving broadenings and small displacements. Compare the nominal response, first derivative and finite mismatches. These filters need not recover physical flux.

## Held-out test

Use Z92 3.7′ clearance, center and at least two 12′ controls valid, also requiring at least two valid 24′ controls. Keep all their qualifying references. Use five folds from the 18° RA sectors modulo five. Estimate each training moment by equal source weighting and equal weighting over usable 24′ offsets per source. Test on the 12′ offsets of the excluded sources with the same weighting convention. Compare mean squared amplitude about zero. Controls include any real emission passing the masks. This measures local background including confusion and sky tails, with no assumptions about its power spectrum.

The primary comparison is the **ratio** of held-out power with local d matched to the 2.1′ reference versus the actual 2.1′ measurement normalized to nominal peak response. Require upper limits below one on standard y and tSZ-deprojected temperature in both ACT regions. Use log ratios and paired spatial deletions, including complete retraining and reevaluation after each deletion. Use the [seven grids](racs_peak_plan.md), outer Student limits, tail probability 0.00625 for four comparisons. Give RMS and tail diagnostics, CIB-deprojected and more strongly constrained y as secondary checks. Probe 24′ vs 12′ reversal, tighter clearance, disjoint geographical training, cluster sensitivity and outlier dominance. Report any gain next to the matched and zero-derivative response errors. No claim of an independent sky or global error control.

Check independent WCS samples and synthetic inputs. Keep only small signed coefficient and geometry arrays. Repeat from native FITS in memory. Use existing input hashes, Conda and [host disk interlocks](storage.md), no downloads.

## Mask amendment before any power fit

At 19:06 UTC the raw extraction aborted on a bracketing mask row. A mask-only pass found 34 affected pixels among 11,664,733, affecting 25 of 56,305 offset sites. The innermost was 3.450927′ away. Native science pixels fall between the two mask rows, each 0.25′ off in declination. Use 3.45′ = 3.7′ − 0.25′ at every position to guarantee both rows remain inside the clearance circle. The widest old aperture extends only to 3.3942′. Preserve the original denominator, all comparison radii and thresholds. Keep the 3.5′ failure reproducible from the mask pass in the native extractor. No change on the basis of science measurements.
