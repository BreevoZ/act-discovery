# Two radio frequencies predict which components survive ACT masking

14 December 2026 · Z74 · [Protocol fixed before matching](../research/radio_spectrum_plan.md) at fff5652 · [Fainter sample and disk deletion](radio_fainter.md) · [Local inputs](../research/radio_inputs.md)

**At similar 1.4 GHz flux, a flatter 843–1400 MHz spectrum predicts substantially less clearance from the ACT DR6.02 source mask.** Comparing flat with steep radio components and subtracting the same difference 24′ away, clearance falls by **36.7 percentage points in the southern strip and 28.1 points in the northern strip**. Matching only the components unresolved in both catalogs gives 36.2 and 31.5 points. Accounting for total flux alone misses a substantial selection effect.

Among the surviving components both mean Compton y differences are negative. Neither meets the six-test criterion and the two temperature estimates have opposite signs. Masking removes some of the objects of greatest interest. These survivor measurements cannot tell us their original microwave fluxes.

## What was known and what we test

[SUMSS II](https://academic.oup.com/mnras/article/342/4/1117/956974) already studied spectral indices in this overlap. High-frequency source selection and the curvature of radio spectra have been investigated by [AT20G](https://academic.oup.com/mnras/article/412/1/318/985254) and [ACT](https://academic.oup.com/mnras/article/439/2/1556/1007750). The association of flatter spectra with compact radio emission has [independent high-resolution support](https://arxiv.org/abs/1202.5406). We measure how much an observed low-frequency label changes the selection of an external sample by the specific [released NILC masks](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) and the microwave response at the positions still accessible. No claim of priority for the underlying spectral effect.

## Paired sample

Use integrated flux densities in mJy from [NVSS](https://heasarc.gsfc.nasa.gov/W3Browse/radio-catalog/nvss.html) at 1.4 GHz and [SUMSS](https://heasarc.gsfc.nasa.gov/W3Browse/radio-catalog/sumss.html) at 843 MHz. The [two ACT regions](radio_direct.md) give two pieces of the overlap. In the southern piece center all measurements at the SUMSS coordinates. In the northern piece use NVSS positions. These are two thin strips of southern sky.

1. Keep the original [16′ footprint](radio_scatter.md) and |Galactic latitude| > 20° cuts with 10 ≤ anchor flux < 500 mJy. Neither mask needs to pass yet.
2. Require the two positions to be each other's nearest neighbors on the sphere within 15″, using both full catalogs for both queries. Require isolation greater than 90″ in each object's own survey.
3. Keep $30\le F_{1400}<300$ and $20\le F_{843}<500$. Set $\alpha=\ln(F_{1400}/F_{843})/\ln(1400/843)$. Flat includes rising spectra and means α ≥ −0.5. Steep means α < −0.5. We estimate the effect of the **observed** label.

|Selection or statistic|South|North|
|---|---:|---:|
|Declination range, upper end excluded|−39.5° to −35.5°|−34.5° to −30.5°|
|Footprint anchors|10,257|9,081|
|Reciprocal within 15″|9,716|8,270|
|Also isolated|8,871|7,468|
|Also both flux cuts|2,421|2,818|
|Median separation|2.19″|2.33″|
|Median α|−0.882|−0.775|
|Flat fraction|12.56%|20.16%|
|Both unresolved proxies|1,271|1,618|
|Within one propagated error of split|190|410|

Rotate one **whole catalog** by ±0.5° and ±1° in RA. Transform the reverse query back too. The four rotations leave 2, 3, 0 and 0 accepted pairs in the south, 2, 3, 0 and 1 in the north, in order −0.5°, +0.5°, −1°, +1°. The average combined count of 2.75 is small compared with 5,239. This tests random alignment. It misses physical close pairs and different decompositions of the same extended object. Astropy distances agree to better than 2 × 10⁻¹⁰ arcsec and 279 independent nearest-neighbor scans agree. [Flow](../results/radio_spectrum_flow.csv) · [Audit](../results/radio_spectrum_audit.csv) · [Rotation counts](../results/radio_spectrum_rotations.csv)

## Selection and survivor measurements

Stratify by 18° RA sector and F1400 bin with edges 30, 45, 70, 100, 150, 220 and 300 mJy. Fit a common flat-minus-steep difference after subtracting each stratum's mean. Equivalently average the two class means on the same weights $n_f n_s/(n_f+n_s)$. Single-class strata provide no identifying weight. Flat minus steep mean 1.4 GHz flux on mask-test weights is +0.26 mJy in the south and −0.66 in the north. Corresponding mean differences in log flux are +0.008 and −0.006.

* For the subtraction mask S require 3.7′ clearance. Subtract the average pass indicator at 24′ along the four cardinal directions, requiring at least two controls in the original footprint and geographic sample. Count the local failures even when the component itself cannot be measured on the microwave map.
* For standard y (10⁻⁶) and tSZ-deprojected temperature (μK) take 2.1′ [compensated apertures](radio_direct.md). Subtract their average at 12′. Require 3.7′ clearance from both S and inpainting at the center and at least two control positions. Use the same rows for both maps.

|Strip and endpoint|N|Flat|Steep|Difference ± SE|Simultaneous interval|
|---|---:|---:|---:|---:|---:|
|South, S on less off (pp)|2,419|−45.97|−9.31|−36.67 ± 3.39|[−50.89, −22.44]|
|North, S on less off (pp)|2,816|−36.66|−8.53|−28.13 ± 2.37|[−37.87, −18.38]|
|South, paired y|1,805|−1.172|−0.753|−0.419 ± 0.184|[−1.131, 0.293]|
|North, paired y|2,098|−1.184|−0.808|−0.376 ± 0.151|[−0.870, 0.118]|
|South, paired T|1,805|−0.40|−1.37|+0.97 ± 1.59|[−3.96, 5.90]|
|North, paired T|2,098|−0.89|+0.28|−1.17 ± 1.22|[−6.95, 4.60]|

Class columns are balanced means. At the source itself, 44.26% versus 80.34% pass in the south and 53.22% versus 81.81% in the north. At the 24′ controls the class differences are only +0.58 ± 1.02 and −0.46 ± 0.92 points. Inpainting on less off differences are −4.14 ± 1.28 and −3.52 ± 0.74 points.

N counts eligible rows before common support. The mask fits use 304 flat and 2,072 steep components on common support in the south, 568 and 2,212 in the north. The microwave comparisons use only 133 and 1,459 in the south, 303 and 1,583 in the north. [Counts and effective sample sizes](../results/radio_spectrum_support.csv)

![Unadjusted binned mask and y profiles with adjusted flat-minus-steep differences](../figures/radio_spectrum.png)

Upper panels show [unadjusted means](../results/radio_fainter_bins.csv) against the median index of each bin with 6° regional SE. Dashed lines show the class boundary. The steepest bin extends below −1.2 and the last above zero. Lower panels compare flux- and sky-adjusted differences. Solid symbols use the main simultaneous intervals. Open symbols give diagnostic estimates ±1.96 SE on the 6° grid. “Adjusted” adds log flux, declination, the two resolution flags and angular separation. [PDF](../figures/radio_spectrum.pdf)

## Precision and attempts to break the comparison

Delete one RA region at a time and refit every slope and stratum intercept. Use 6° sectors for the displayed SE. Enclose Bonferroni Student intervals across the six primary contrasts and seven RA grids (6°, 12°, 18°, 24° plus half-sector translations of the three larger partitions). The reference degrees of freedom are the number of occupied regions minus one. There can be only seven regions and one provides up to 21.4% of the identifying variation. The intervals are approximate. Large-scale correlations, calibration patterns and the broader project search are outside this adjustment. [Tests](../results/radio_spectrum_test.csv) · [Seven grids](../results/radio_spectrum_grid.csv) · [Refits](../results/radio_spectrum_delete.csv)

|Variation|South S gap (pp)|North S gap (pp)|
|---|---:|---:|
|Match within 5″|−37.45|−29.53|
|No isolation cut|−36.66|−29.06|
|Unresolved in both|−36.24|−31.48|
|Excluding ACT clusters within 10′|−36.25|−27.99|
|Twice as many flux bins|−36.11|−27.93|
|Further covariate adjustment|−36.43|−28.31|
|At least two nominal errors from split|−47.21|−36.23|
|30–70 mJy|−30.36|−20.32|
|70–300 mJy|−49.96|−44.94|
|10′ clearance|−29.43|−15.82|

The match, crowding and brightness checks support a selection effect. Its magnitude depends on the flux range, clearance and index separation. A continuous-index diagnostic suggested a stronger microwave dependence and motivated a [test on fainter objects](radio_fainter.md). In the original binary comparison a 10′ clearance cuts the southern y difference to −0.035 ± 0.167. The 12′ control-only y differences in the main fit are +0.079 ± 0.090 and −0.094 ± 0.068. [All 31 settings](../results/radio_spectrum_main.csv) · [Exact choices](../src/actx/radio_spectrum_sample.py)

Nominal propagated errors use independent reported flux uncertainties added in quadrature after division by flux, then divided by ln(1400/843). Median errors are 0.096 and 0.099. The frequencies are close enough that a 5% relative flux scale error shifts α by about 0.096. Radio flux cuts exclude some index extremes. Observations at different epochs can reflect variability, and the SUMSS beam elongates toward the equator. The unresolved flags depend on the surveys' own deconvolution conventions. A deficit of steep or flat components in one strip alone would be unsafe to interpret as an astrophysical gradient. The [joint reproduction steps](radio_fainter.md#verification-and-reproduction) preserve both measurements and failures.
