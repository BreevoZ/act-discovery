# A low-noise ACT filter can nearly erase its target

14 December 2026 · Z118 · [Band and power plan](../research/act_filter_band_plan.md) b1f00c1 · [Signed comparison](../research/act_filter_signed_plan.md) 1335e12 · [Pixel phase](../research/act_filter_phase_plan.md) 9c05b32

**All four primary background improvements survive response correction in a sharp 17,000 multipole model.** At a band edge of 4,000 the strongly constrained y product gives a counterexample. The fitted filter's raw power is about one thousandth of the aperture power. After calibration to a known input of equal total flux the ratio rises to **31 in the north and 25 in the south**, with considerable sensitivity to details of the transfer. A 20% rolloff reverses the sign of the modeled mean response.

These measurements combine actual ACT backgrounds and **synthetic** signal profiles. They expose a failure in comparing filters on a band-limited sky. They do not establish an error in the maps, and the response of actual radio sources is still unknown.

![Typical power in native strips, signed sensitivity versus band limit and modulation at the pixel period](../figures/act_filter_band.png)

[PDF](../figures/act_filter_band.pdf). Panel a gives the median and range over two regions and two strip directions for 512 pixels at taper exponent 8. Each curve has its own normalization. Panels b–c use northern positions and the same fits at every trial limit. Shading shows pointwise spatial intervals. Dots in b mark 17,000 for y and T and 11,000 for single CIB removal. Panel d averages over synthetic column phases and northern declinations. Its tapers apply in real space to the fit, distinct from the angular band rolloff in c.

## Responses to a common input

Keep the [Z117](act_filter.md) filtering of 28,273 held-out 12′ positions, fitted on 24′ offsets of other anchors in the same area. Use one normalized 2.1′ disk-minus-ring operator A and its fitted alternative M, with the same response to a nominal Gaussian and its log width derivative at each native position. Write $P_F$ for the mean square of F on held-out fields, $R_F$ for the mean output on an injected profile. Keep weights equal among 7,923 radio anchors and equal among the qualifying directions of each anchor. For a sharp upper multipole L, use the small-angle profile
$$
B_{L,u}(r)=\int_0^{L\sigma} q\,e^{-u^2q^2/2}J_0(qr/\sigma)\,dq,\qquad q=\ell\sigma.
$$
Here σ is the width of the nominal 1.6′ FWHM Gaussian in radians. Amplitude is fixed at the untruncated, u = 1 central value for a fixed total flux. The actual truncated central value at u = 1 is $1-\exp[-(L\sigma)^2/2]$. It is 0.9965 at L = 17,000, 0.9059 at 11,000 and 0.2684 at 4,000. The alternative band model multiplies the integrand by a half-cosine declining from 1 to 0 in the last 20% of the band.

For the primary comparison use
$$
C=\frac{P_M}{P_A}\left(\frac{R_A}{R_M}\right)^2 .
$$
This measures power calibrated to the average response of an equal-amplitude population. It omits covariance between sources. For a single-source interpretation compare the per-site normalization too. For numerical stability near zero use the signed diagnostic $S=(R_M/R_A)\sqrt{P_A/P_M}$, the sensitivity relative to A. Its square is $1/C$. A negative value signals that the nominally positive source would give a negative mean output. Our reference response remains positive.

|Region, layer, sharp L|Unscaled power ratio|Fitted / old response|Calibrated ratio C|Signed sensitivity S|
|---|---:|---:|---:|---:|
|North, y, 17,000|0.611|1.000 / 1.001|0.613 [0.585, 0.642]|1.277 [1.248, 1.307]|
|South, y, 17,000|0.633|1.000 / 1.001|0.634 [0.608, 0.662]|1.256 [1.229, 1.282]|
|North, T, 17,000|0.502|1.017 / 1.001|0.487 [0.468, 0.506]|1.434 [1.406, 1.461]|
|South, T, 17,000|0.491|1.019 / 1.001|0.475 [0.454, 0.496]|1.452 [1.420, 1.484]|
|North, CIB, 11,000|0.406|1.085 / 0.967|0.323 [0.307, 0.339]|1.760 [1.718, 1.803]|
|South, CIB, 11,000|0.411|1.078 / 0.967|0.332 [0.321, 0.342]|1.737 [1.709, 1.764]|
|North, triple, 4,000|0.00109|0.0033 / 0.560|31.03 [19.04, 50.56]|0.180 [0.135, 0.224]|
|South, triple, 4,000|0.00116|0.0038 / 0.560|25.22 [15.43, 41.23]|0.199 [0.151, 0.248]|

The four C intervals for y and T are primary. Use the [Z117 spatial procedure](act_filter.md#held-out-comparisons-and-falsification) with full refitting after each deletion, Student tail 0.00625 and intervals on log C or signed S. The uncertainty describes spatial variation conditional on the profile model. These intervals cannot protect against transfer error, rare outliers or exploratory selection across models. Use the signed interval when response uncertainty makes a log ratio unstable. [Band scan](../results/act_filter_band_main.csv) · [Deletion estimates](../results/act_filter_band_delete.csv) · [Signed comparison](../results/act_filter_signed.csv). The deletion table stores the 17,000 comparison for single CIB removal. The main and signed tables include its 11,000 comparison as well.

**Stress tests.** At 17,000 the local and common normalizations of C differ by less than 0.00002 in all four primary cases. Replacing the sharp edge by the 20% rolloff gives 0.606 and 0.628 for y and 0.451 and 0.438 for T. The matching of width derivatives is lost. The response-normalized slopes in T are −0.377 and −0.394 under the sharp edge, compared to −0.179 for the aperture. At 11,000 in the single CIB map even the signs differ. In the triple map, a rolloff to 4,000 gives S = −0.089 and −0.069. Some hard-edge local responses are so close to zero that individual calibration gives extreme ratios ranging from hundreds to tens of millions. These are instabilities.

## What angular scales are present?

The [ACT DR6.02 archive](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) describes effective upper limits near 17,000 for most maps, 11,000 for two deprojections and 4,000 for three. Following up on the [earlier single-CIB caution](racs_modes.md), inspect all four maps directly, including the specific single-CIB file with β = 1.4 and T = 24 K. The triple product uses β = 1.7 and T = 10.7 K and projects out first derivatives with respect to both parameters as well. These are different configurations.

Take 512 consecutive pixels on native parallels and meridians, centered on a grid of strips with 36-pixel spacing perpendicular to the strip. Require every pixel to pass both bracketing mask rows and |b| > 20°. Use 608 and 430 clean strips in the north and 749 and 418 in the south. Subtract the weighted mean, multiply by $\sin^8[\pi(j+1/2)/512]$, and form one-sided power per angular frequency with the local cosine factor along a parallel. In each 500-wide interval take the median of strip mean spectral densities. Divide by the average of those medians in the three intervals from 1,500 to 3,000.

* [Spectra](../results/act_filter_strips_main.csv) have abrupt falls on both axes. Across both regions, both directions, the exponent-4 comparison and 768-pixel comparison, the last bin reaching $10^{-4}$ of the reference level ends at 17,500 for y and T, 11,000 for the single CIB file and 4,000 or 4,500 for the triple file. [Threshold diagnostics](../results/act_filter_strips_tail.csv). This supports caution about treating the single CIB product as reaching 17,000.
* The finite window blurs the edge. With [sharp 1D simulations](../results/act_filter_strips_synthetic.csv), the first 500 above 4,000, 11,000 or 17,000 has relative power 0.065–0.073 at the main settings even with no input modes there. The next bin falls below $2\times10^{-30}$. This extreme suppression relies on the discrete simulation with a finite set of periodic modes. An off-bin sinusoid is checked separately. See [Das et al.](https://arxiv.org/abs/0809.1092) for spectral leakage in CMB analysis.
* These directional spectra describe power in the delivered products. Sky structure, weights, masks and noise affect them. They do not uniquely determine either a two-dimensional angular power spectrum or response to a particular foreground. A choice of sharp cutoff remains an approximation.

## Why does the response change sign across sites?

At 4,000 the sharp-edge model gives negative responses at 41.98% of northern and 41.31% of southern test positions by weight. Cross each fitted coefficient pair with every geometry. Weight the fits by their evaluation counts and the geometries by their original site weights, independently of fit. Decompose variance into the variance of row means, that of column means and the mean square left after both main effects. In the north the standard deviations from varying fit, varying position and their interaction are 0.000068, 0.011696 and 0.000066. In the south they are 0.000138, 0.011712 and 0.000029. Replacing d by a common mean barely moves them. [Crossed results](../results/act_filter_cross.csv).

Now hold the coefficients and d fixed. Average fitted coefficients by test count and take d = −0.162215334357. For 15 declination rows in each area and independent 32-point shifts within a row and column, evaluate synthetic profiles at exact spherical radii. Each shift grid is centered between ±0.5 pixels.

* The [factorial variance decomposition](../results/act_filter_phase.csv) assigns **99.63% and 99.91%** of the modeled triple response variance to subpixel phase in the row coordinate alone. The respective 16-point grids give 99.64% and 99.91%. RMS scatter is about 0.0117 with a mean below 0.004. This is modulation of the response on a technical grid, unrelated to the fraction of actual microwave sky variance explained.
* Keeping the same coefficients, introduce a half-cosine taper in the area weights over the last 0.5′ or 1′ within the cap. With the wider taper the SD drops to about 0.0072 in both regions, but the means move to −0.0058 and −0.0051. The area-white power changes by less than 0.1%. Simple smoothing at this step does not restore calibration. See [conditional means](../results/act_filter_phase_curve.csv).
* For the two main products with a 17,000 cutoff all modeled responses in the original technical grid stay positive. Their SD is at most 0.00053. The CIB-filter response at 11,000 has SD 0.0098–0.0104 but also a much larger positive mean. Phase sensitivity deserves special scrutiny near a cancellation.

## Reproduction

The [kernel](../src/actx/act_filter_band_kernel.py) uses 76-point Gauss–Legendre rules on each smooth interval and 32 Chebyshev coefficients in radius squared. [Precision](../results/act_filter_band_precision.csv) includes a 127-point comparison, the infinite-band Gaussian limit, width finite differences and a spherical sum with $\sqrt{\ell(\ell+1)}$ in the beam and $\ell+1/2$ in the band selection. Largest absolute discrepancy in the selected spherical checks is below $10^{-8}$ in nominal units.

Use the existing [Z117 coefficients](act_filter.md#reproduction) and [guarded project](../research/storage.md). Recompute the strip powers from validated maps and the remaining position geometry in memory. The six stages reproduced all 12 tracked outputs and 1,552 tests passed.

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh act_filter_band_kernel act_filter_band act_filter_strips act_filter_signed act_filter_phase act_filter_band_figures
```

[Power and response](../src/actx/act_filter_band.py) · [Strips](../src/actx/act_filter_strips.py) · [Signed ratios](../src/actx/act_filter_signed.py) · [Controlled layout](../src/actx/act_filter_phase.py) · [Figure](../src/actx/act_filter_band_figures.py)
