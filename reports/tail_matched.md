# Applying a common angular operator to ACT lensing and microwave maps

15 December 2026 · Z141 · [Design](../research/tail_matched_plan.md) 4d22fe2 · [CAR synthesis](../src/actx/tail_matched_sky.py) dffdf7d · [Data](../src/actx/tail_matched_sums.py) 873daf6 · [Inference](../src/actx/tail_matched.py) 3fd6313

**The step comparison with one shared aperture is inconclusive.** At 260,847 positions, applying localized completeness weights shifts standard y by +11.47 ± 1.56 in $10^{-9}$ and ACT minimum-variance convergence by +1.229 ± 0.254 in $10^{-3}$. Yet isolating two successive changes from C=1 to 3 yields too little information to determine their relative shapes. The projected upper bound is 0.144. An injected discrepancy at the earlier amplitudes would be detected only 6.9% of the time in a conditional resampling experiment.

![Overall reweighting at fixed sites, matched convergence channels, weak constraints on increment direction and power for a synthetic disagreement](../figures/tail_matched.png)

[Vector figure](../figures/tail_matched.pdf) · [Code](../src/actx/tail_matched_figures.py) 6dcdb91. Panels a and b show overall shifts with 1.96 times geographic deletion errors. In c the two marginal 95% ellipses are for the separately scaled pairs of increments at the same positions. The full four-component covariance enters the actual test. Panel d uses fixed shifts in resampled summaries and shows 1.96 times the Monte Carlo error. Lines connect the tested amplitudes.

## What is matched

The earlier [2.1′ y and low-pass convergence](tail_shape.md) comparison used the same galaxies but very different angular operators. First [changing the y window and source selection](tail_window.md) weakened the rejection. Here we use the 15′-support compensated kernel K on both observed fields. It concentrates 99.974% of continuous kernel energy at multipoles 500 to 3,000. For the microwave input, take ACT–Planck DR6.02 at its nominal 1.6′ Gaussian beam. For convergence, multiply the released DR6 v1 coefficients for $2\leq L\leq3000$ by the 1.6′ Gaussian beam and synthesize at exactly the same sky coordinates. Apply the same native spherical distances, cosine area, per-sign normalization and pixel weights. The operator already has zero angular mean. The earlier displaced positions enter selection and the old low-pass reference only.

The [ACT archive](https://lambda.gsfc.nasa.gov/product/act/actadv_dr6_lensing_maps_info.html) recommends real-space mask checks, cautions against assuming accuracy across the whole supplied band and describes the transfer calibration possible with simulations. Here we have the released maps and no end-to-end lensing simulations. Applying identical weights to the arrays is feasible. Effective physical responses can differ through masking, reconstruction, mode selection, frequency combination and foregrounds. The following numbers characterize conditional differences of observed maps, with no deconvolution of the reconstruction response.

## Coverage and independent checks

* Start from 272,246 [bracket-safe LRGs](tail_window.md) with valid lensing centers and displaced controls. Require the HEALPix mask above 0.99 at all pixel centers inside 15′ plus the maximum HEALPix pixel radius, about 0.897′. A direct [coverage check](../results/tail_matched_mask.csv) on 350 galaxies found no invalid underlying mask value at any of the 812,734 contributing CAR pixels at the 285 accepted centers. One rejected cap would pass a discrete center-only scan of the contributing CAR pixels. The padded criterion is sufficient and deliberately conservative.
* This leaves 260,847 LRGs. The three-class overlap contains 81,239, 28,271 and 11,917 objects in C=1,2,3 across 5,391 common strata. The [support table](../results/tail_matched_support.csv) gives 162 active 6° cells, inverse concentration count 102.4. Overlap counts and weights are recomputed after the cut. Local means use the same cap, cell, exact tile count, exact tile completeness fraction and redshift-bin conditioning as [the original weighting experiment](radio_completeness.md).
* Eight [sky syntheses](../results/tail_matched_synthesis.csv) on 4,191 equatorial rings agree in double precision with arbitrary-position synthesis to better than $5.2\times10^{-11}$ at 256 sampled pixels per field. An independent associated-Legendre recursion agrees within $2.7\times10^{-13}$ at six MV pixels. Input arrays passed to the native aperture use the same binary32 layout as the microwave fields.
* Independently, synthesize MV convergence at the galaxy positions with the [scalar window](tail_window.md#why-the-window-matters) $b_\ell$ and nominal beam. The [RMS difference](../results/tail_matched_residual.csv) between discrete and continuous amplitudes is $1.109\times10^{-4}$ in convergence, 0.0333% of the observed RMS of 0.333. Their correlation is 0.99999994. This comparison includes reconstruction noise.

## Two adjacent increments

|Matched field|First change|Second change|Joint adjusted bootstrap p for zero|
|---|---:|---:|---:|
|Standard y|+19.78 ± 12.75|+57.69 ± 21.29|0.00030|
|Minimum variance|+6.25 ± 2.59|−1.95 ± 3.88|0.267|
|Polarization only|+6.47 ± 9.18|−6.12 ± 12.67|1|
|Temperature only|+5.99 ± 2.75|−0.96 ± 3.94|0.345|
|Curl|−0.33 ± 1.83|−2.24 ± 2.52|1|
|Frequency difference|−0.69 ± 1.13|+0.72 ± 1.66|1|

[Increment estimates](../results/tail_matched_increments.csv) · [Tests of no change](../results/tail_matched_null.csv) · [Grid coverage](../results/tail_matched_coverage.csv). Microwave estimates are in $10^{-9}$ and reconstruction estimates in $10^{-3}$. Errors are bootstrap standard deviations. The six tests each compare a pair with zero using its full covariance, with Holm adjustment. The curl and frequency-difference reconstructions show no statistically resolved response. The same holds for the adjacent MV pair at this precision.

The predeclared primary test is different. For the joint four-vector of standard y and MV changes, minimize the two-dimensional projected statistic [over every line direction](tail_shape.md#testing-proportionality-without-a-denominator). The [minimum](../results/tail_matched_test.csv) is 3.878, with two-dimensional asymptotic upper p bound 0.144, full centered bootstrap diagnostic 0.418 and 66.4° of the 180° range retained at a 95% projected threshold. The upper bound ranges from 0.120 to 0.199 over seven grids. It is 0.134 with only the center and control requirements for lensing, 0.144 with the analytic filter and 0.145 without nominal MV smoothing. Using the same broad filter with single or triple infrared constraints gives 0.140 and 0.116. With the Z136 statistic restricted to these same cleared sites the upper bound is 0.0117 and the full bootstrap check is 0.0623. Selection and filtering both matter. None of these secondary comparisons alone isolates a physical explanation.

## How much disagreement could pass unnoticed?

For a limited [sensitivity test](../results/tail_matched_injection.csv), take the observed 6° spatial bootstrap errors around the measured matched vector. Add the **numerical values** of the earlier unmatched vector $(9.22,78.19,3.04,0.38)$ in the above units to the same 1,999 errors. Repeat with common multipliers. Keep the matched covariance and thresholds fixed.

|Multiplier|Projected rejection rate|Full bootstrap rejection rate|
|---|---:|---:|
|0|0.05%|0%|
|0.5|1.1%|0.05%|
|1|6.9%|1.3%|
|2|36.8%|16.3%|
|4|96.8%|88.8%|

The Monte Carlo error of 6.9% is about 0.6 percentage points. This is conditional on observed spatial variance and a particular discrepancy. These amplitudes are in different filters in the original experiment. There is no model here predicting a physical transfer of those amplitudes. The new comparison can easily miss signals of that numerical size. The inconclusive shape comparison and a measurable [overall localized shift](../results/tail_matched_effects.csv) are consistent because the latter uses more objects and a different statistic. Next we [compare the pairwise contributions](../research/tail_composition_plan.md) using the entire clear sample.

## Reproduction

Run `tail_matched_sums tail_matched tail_matched_figures` with [the named driver](../scripts/reproduce.sh) and [host protection](../research/storage.md). A separate `--rebuild` on the sums module compares a new in-memory synthesis with the compact checkpoint. The two groups of four CAR fields are released after reduction. There are no on-disk synthesized sky maps.
