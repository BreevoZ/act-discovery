# A broad, compensated aperture isolates a small spectral dependence

15 December 2026 · Z138 · [Design](../research/tail_window_plan.md) 55dec59 and b79dcb3 · [Window](../src/actx/tail_window.py) 20347f4 · [Site selection](../src/actx/tail_window_sums.py) 22ad826 · [Tests](../src/actx/tail_window_test.py) 27fe815

**A single infrared constraint lowers both successive DESI completeness increments in the broad ACT y statistic.** Relative to the standard product, the measured steps change by −2.43 ± 0.86 and −2.94 ± 1.16 in $10^{-9}$. The two-dimensional paired test survives simultaneous correction across five comparisons. The difference in the *curvature* is unresolved. Nor do these data establish that the broad-window y increments are out of proportion to the low-pass lensing increments.

![Compensated spherical weight, harmonic response, observed increments after masking and paired infrared shifts](../figures/tail_window.png)

[Vector figure](../figures/tail_window.pdf) · [Code](../src/actx/tail_window_figures.py) e4c063d. The dashed boundary in b marks multipole 4,000. In c, “All” means the original ACT lensing selection. The remaining rows and panel d require additional source clearance. CIB indicates a constraint on one spectrum of cosmic infrared background emission. “+ 3” uses another spectrum and two spectral derivatives. Each pair of bars shares a simultaneous 95% interval construction with the difference of those two steps. The regional comparisons are descriptive.

## Why the window matters

At 2.1′, switching between [ACT–Planck DR6.02 products](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) changes both spectral mixing and the angular support of the output. The nominal Gaussian width is 1.6′ FWHM. We use trial maximum multipoles of 17,000, 11,000 and 4,000 motivated by [measured strip power in these files](act_filter_band.md). The middle value is specific to this file and test. The release lists the generic 11,000 limit for *two* constraints. None of these trial cutoffs is a measured transfer function for emission around galaxies. The single-constraint model uses $(\beta,T)=(1.4,24\,\mathrm{K})$, the three-constraint model $(1.7,10.7\,\mathrm{K})$. Their difference does not isolate the effect of adding derivative constraints.

Using the idea of [spherical concentration](https://arxiv.org/abs/math/0408424), let $x=\sin^2(\theta/2)/f$ and $f=\sin^2(15'/2)$, with $x$ equal to the fraction of the cap area enclosed. For $0\leq x\leq1$, form $K(x)$ from shifted Legendre polynomials $P_j(1-2x)$, $j=1,\ldots,16$. Removing the constant ensures exact compensation. Require $K(1)=K'(1)=0$, continue by zero and maximize
$$
\lambda = \frac{f\sum_{\ell=500}^{3000}(2\ell+1)b_\ell^2}{\int_0^1 K(x)^2\,dx},
\qquad b_\ell=\int_0^1 K(x)P_\ell(1-2fx)\,dx.
$$
We solve a symmetric eigenproblem in an orthonormal basis after projecting out the two linear constraints. Orient the central lobe positively and set $\int K_+ dx =1$ and $\int K_- dx=-1$ for the signed parts. To compute native weights, include the cosine latitude pixel area and normalize each sign again. The first zero is 4.505′. There is a second, much smaller positive lobe.

[Coefficients](../results/tail_window_coefficients.csv) · [Multipole response](../results/tail_window_multipoles.csv) · [Convergence](../results/tail_window_convergence.csv) · [Integration audit](../results/tail_window_integration.csv). The filter peaks at multipole 1,759. The maximum energy fraction is **99.9737%**, compared with 99.9754% at degree 24. The fraction above 4,000, including the tail to infinity by Parseval, is 0.0109%. Eight direct adaptive integrations through multipole 40,000 agree with the quadrature to $7.3\times10^{-11}$ in absolute response. The energy statement concerns the squared kernel, independent of sky power.

The [synthetic profiles](../results/tail_window_profiles.csv) have Gaussian harmonic weights, fixed total flux across cutoffs and unit untruncated peak within each width. For the 1.6′ example a sharp cutoff at 4,000 reduces the central value to 0.269, while the aperture response moves from 0.069993 to 0.070029 (+0.052%). A 20% half-cosine roll-off changes the response by −0.142%. Changes are smaller in absolute fractional value at 3′, 6′ and 10′. Both predeclared design targets pass.

On 64 [native lattices](../results/tail_window_native.csv) spanning four nominal declinations and 16 subpixel phases the largest point-profile sampling shift is 0.058%. To test direction dependence, project the complex field $[\cos\theta+i(E\cos\alpha+N\sin\alpha)]^\ell$ for eight azimuths and 31 multipoles. Here E and N are the east and north components of a unit sky direction in axes tangent at the aperture center. This is a rotated sectoral spherical harmonic, normalized to one at the center. The circular continuum integral therefore equals $b_\ell$. The worst [complex response error](../results/tail_window_directions.csv) on the sampled grid through 21,000 is 0.000502 in absolute units. This finite test cannot bound arbitrary pixel-scale structure.

## Selection and native validation

Start with [the identical-sightline comparison](tail_shape.md). Require 15′ clearance on both source and inpainting grids. The science pixels are offset by half a row. Also require both bracketing mask rows of each contributing pixel to be clear. The original 16′ footprint condition remains in force. Keep the previously fixed per-object weights. Use the same local strata of 6° cell, Galactic cap, integer tile count, exact tile completeness fraction and redshift bin. Require all C=1,2,3 classes and weight each stratum by the harmonic mean of its three counts times the common initial weight. Recompute those counts after each cut.

|Selection|Count|
|---|---:|
|Starting red galaxies|968,105|
|15′ clearance before lensing|478,813|
|ACT convergence and usable controls before extra clearance|575,662|
|Both lensing and 15′ clearance|276,195|
|Also require both bracketing rows|272,246|
|C=1, 2, 3 within 5,534 common strata|85,533 / 28,926 / 12,173|

[Retention](../results/tail_window_retention.csv) · [Support](../results/tail_window_support.csv) · [Checks](../results/tail_window_audit.csv). At 376 positions including mask edges and the longitude seam, an independent Astropy WCS and angular-separation calculation verified all four [native sums](../src/actx/tail_window_pixels.cpp). It agreed on pixel and failure counts exactly and on Compton-y to better than $10^{-16}$. The 50 direct lensing synthesis checks agreed to $7\times10^{-13}$. Original 2.1′ and lensing summaries on the earlier selection match Z136 throughout. Before the extra bracket cut, the largest fraction of absolute aperture weight touching a failed bracket was 0.0241%.

## Joint change and shape tests

We resample the same 108 and 130 geographic cells within the two regions, retaining zeros. Of these, 61 and 102 contribute three-class support. Compute the two successive changes $(m_2-m_1,m_3-m_2)$ for each field on every draw, accounting for the common mass normalization. Keep all maps paired. For changes of product, test whether the vector of two differences vanishes using its full covariance. For common direction with lensing minimize the [projected statistic](tail_shape.md#testing-proportionality-without-a-denominator), allowing arbitrary proportionality. The lensing statistic K retains the earlier 100–800 multipole passband and displaced controls. Its angular weighting remains different.

|Broad y field|First step|Second step|Second less first|
|---|---:|---:|---:|
|Standard|22.14 ± 12.81|59.73 ± 21.05|37.60 ± 29.66|
|One constraint|19.70 ± 12.74|56.79 ± 21.27|37.09 ± 29.76|
|Three constraints|29.45 ± 20.28|102.65 ± 30.46|73.21 ± 42.36|
|One less standard|−2.43 ± 0.86|−2.94 ± 1.16|−0.51 ± 1.68|
|Three less standard|7.31 ± 16.54|42.92 ± 22.82|35.61 ± 34.73|

[Changes](../results/tail_window_estimates.csv) in units of $10^{-9}$ with one bootstrap error. For comparison, K gives 3.00 ± 0.83 and −0.02 ± 1.26 in $10^{-3}$. The three simultaneous 95% intervals for one constraint less standard are [−4.38, −0.49], [−5.58, −0.31] and [−4.34, 3.33]. The small uncertainty of the paired shift reflects correlation of the maps. It does not require precise measurement of either absolute signal.

|Null hypothesis on bracket-safe galaxies|Q|Asymptotic p, Holm|Bootstrap p, Holm|
|---|---:|---:|---:|
|One constraint leaves both steps unchanged|23.76|0.000035|0.00025|
|Three constraints leave both steps unchanged|6.60|0.148|0.148|
|Standard and K proportional|4.33|0.230|0.725|
|One constraint and K proportional|4.22|0.230|0.725|
|Three constraints and K proportional|6.08|0.148|0.579|

[Five-test family](../results/tail_window_test.csv) · [Coverage](../results/tail_window_coverage.csv). Each asymptotic reference uses two degrees of freedom. For shapes the probabilities are conservative bounds under the working covariance model. Bootstrap checks use centered Mahalanobis distances in two dimensions for product differences and all four for shapes. No resampled distance in the first comparison equaled or exceeded the observation in 19,999 draws. The plus-one result is at the simulation floor. Over seven grids the adjusted bootstrap comparison ranges from 0.00025 to 0.01175. Coarse grids have [important calibration caveats](tail_regions.md). The adjustments cover only these five declared questions on each fixed grid.

## What changes the interpretation

[Secondary tests](../results/tail_window_secondary.csv) · [All local shifts and deletion errors](../results/tail_window_effects.csv). For the standard 2.1′ measurement and K, the unadjusted full bootstrap bound rises from 0.0032 on the original lensing sample to 0.06375 with the new clearance. Replacing the aperture then gives 0.363. The changes in both support and angular scale matter. Individual differences between narrow and broad increments are imprecise. Loss of a rejection does not establish equality. The broad single-CIB contrast persists without bracketing (Q = 24.96). In the South alone Q = 22.35 and in the North Q = 2.27. These separate tests do not establish a difference between caps.

On all 272,246 sites, including galaxies outside the three-class overlap, the [local completeness reweighting](radio_completeness.md) shifts standard y by +12.68 ± 1.32 at 2.1′ and +11.72 ± 1.53 with the broad aperture. The single-constraint shifts are +16.81 ± 1.72 and +11.03 ± 1.53. We will [test the sign change directly](../research/tail_scale_plan.md) with paired errors. This is an exploratory follow-up. Residual correlations with emission, a spatially variable map transfer or both could induce scale dependence. This test alone cannot identify a contaminant or calibrate a physical pressure.

## Reproduction

Under the [existing host interlocks](../research/storage.md), use named stages `tail_window tail_window_sums tail_window_test tail_window_figures` with [the project driver](../scripts/reproduce.sh). The second stage validates its small signed cache. Its `--rebuild` option repeats native pixel measurements and harmonic synthesis from existing inputs and compares every cached array. No additional sky data were downloaded.
