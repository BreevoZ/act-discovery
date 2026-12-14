# How strictly bandlimited can the stored ACT samples be?

14 December 2026 · Z125 · [Original test](../research/act_filter_precision_band_plan.md) 11c06ce · [Modulation](../research/act_filter_precision_carrier_plan.md) dc3ba2e · [Withheld pixels](../research/act_filter_precision_local_plan.md) 6efe81f

**The proposed widespread signature in the smoothest y map failed two tests.** In the original probe only 15 of 2,205 clean strips rule out an exact cutoff at 4,000 followed by one rounding to binary32. With a second probe centered at order 5,400, none do. A different test on the original [interpolation pixels](act_filter_interpolation.md) does find a discrepancy at each of the largest errors. The two implied lower bounds on the additional term in y are $1.37\times10^{-12}$ and $1.47\times10^{-12}$ under the stated model.

![Moduli of two windows, counts by product, relative signal sizes and sensitivity to rounding allowances](../figures/act_filter_precision.png)

[Vector figure](../figures/act_filter_precision.pdf). Panel a shows the two ideal windows at positive frequencies, clipped below $10^{-15}$. In b labels give counts within the 512-pixel sample. The middle bar in each set doubles the assumed rounding radius for the original test. The last checks a set of carriers with different weights. In c only strips to the right of 1 exclude the model. In d solid and dashed lines allow different full-circle amplitudes. Zeros are omitted on the log scale.

These are simultaneous deterministic consistency tests. A positive result requires more than the stated polynomial and its single final rounding to explain the stored values. A zero can mean poor sensitivity. Neither result identifies the processing step or any physical signal responsible for extra structure. [NASA LAMBDA](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) describes approximate effective limits. There is no evidence here of an inconsistency with those release notes.

## Testing a finite strip with incomplete sky

Consider 511 consecutive samples starting at zero-based index one on a previously defined [512-pixel strip](act_filter_band.md#what-angular-scales-are-present). Use all strips passing both mask rows with Galactic latitude magnitude above 20°. Repeat on 767 of 768 points. Use native ACT DR6.02 maps, with no spectral inference near holes. Samples on meridians and parallels are equally spaced in a coordinate angle with step $h=\pi/21600$ up to the precision of the FITS coordinate description. A degree-L spherical polynomial on either complete circle is a trigonometric polynomial of degree at most L in that angle. The meridian restriction follows by substituting Cartesian sine and cosine components into a polynomial. On a parallel use the ordinary azimuthal dependence. Do not include the cosine of declination in the coordinate frequency. An azimuthal order alone does not specify the spherical multipole.

Suppose the exact trigonometric polynomial f is bounded in magnitude by B on the whole circle. Use B = 1 for dimensionless y and $10^6$ μK for temperature in the strip comparisons. These loose caps are conditional assumptions on an extension beyond the measured sky. With $f(t)=\sum_{|j|\le L}c_j e^{ijt}$, Parseval and Cauchy–Schwarz give $\sum |c_j|\le B\sqrt{2L+1}$. Let observed values be $z_i=f(t_0+ih)+r_i+\epsilon_i$ with arbitrary residual r and final rounding $|\epsilon_i|\le e_i$. For any weights w with response $W(\omega)=\sum_i w_i e^{i\omega i}$,
$$
 \|r\|_\infty\ \ge\
 \frac{\left|\sum_i w_i z_i\right|-\sum_i |w_i|e_i
       -B\sqrt{2L+1}\sup_{|\omega|\le Lh}|W(\omega)|}
      {\sum_i |w_i|}.
$$
This follows from the triangle inequality. Clip at zero. An upper enclosure on the response suffices. All these inequalities can hold simultaneously with overlapping data and arbitrary dependence. Counts summarize the chosen strips, without a sampling probability.

## A window that rejects low frequencies

Take $2m+1$ samples and $s^2=r_0/D\ge\sin^2(Lh/2)$, with $D=2^{24}$. Use the Laurent coefficients of the scaled Chebyshev polynomial
$$
 Q_m(\omega)=r_0^m T_m(2\sin^2(\omega/2)/s^2-1).
$$
In the allowed band its magnitude is at most $r_0^m$. Its maximum occurs at the coordinate Nyquist order 21,600. This is a modulation of a [Dolph–Chebyshev window](https://maths.ucd.ie/~plynch/Publications/Dolph.pdf), using $T_m(2x^2-1)=T_{2m}(x)$. See also [localized spectral analysis on the sphere](https://academic.oup.com/gji/article/162/3/655/2097585). Our use here is to supply an observable lower bound on the residual of a sampled model, including final storage precision.

* [Integer recurrence](../src/actx/act_filter_precision_kernel.py). Use $355/113>\pi$ and a lower rational truncation of cosine through degree 22. Round $s^2$ up on the specified grid. Evaluate $Q_0=1$, $Q_1=(D-r_0)-D\cos\omega$ and $Q_{k+1}=2Q_1 Q_k-r_0^2 Q_{k-1}$ on integer coefficients. All numbers are exact to this point.
* If q denotes those coefficients, take $p_i$ to be a nearest integer to $2^{96}q_i/\sum |q|$. Use p on the data. Bound the contribution of the ideal coefficients by $2^{96}r_0^m B\lceil\sqrt{2L+1}\rceil/\sum|q|$, and add $(2m+1)B/2$ for approximating them. Round the allowance outward. Repeat with 80 bits for all primary strips and distributed checks elsewhere.
* [Measurements](../src/actx/act_filter_precision_band.py). Scale the binary32 samples and half-ulp radii by $2^{150}$. This gives integers, including for subnormals. At a binade boundary use the larger of the two distances to neighboring representable numbers. Inspect headers and reject any unmodeled scaling. Record the integer costs and the digest of the big-endian pixel bytes for each [largest discrepancy](../results/act_filter_precision_cases.csv).
* [Independent route](../src/actx/act_filter_precision_audit.py). Read the original FITS bytes with a separate header parser, decode with the Python standard library and get the rounding radius from the bit length of each scaled value. Construct Q with explicit binomial coefficients for $T_{2m}$, checking the sine bound separately. Apply the full unrounded integer coefficients. All 2,205 decisions agree. [Comparison](../results/act_filter_precision_audit.csv) · [Per-strip file](../results/act_filter_precision_strips.csv).

## What was excluded?

The original predeclared test requires more than half of each of the four groups to exclude the model on triple y. Here are the counts by group in the 512-pixel design at each file's original modeled edge. The last column uses the maximum *of the lower bounds* and divides it by RMS in the associated group.

|Product|L|North parallels /608|North meridians /430|South parallels /749|South meridians /418|Largest relative lower bound|
|---|---:|---:|---:|---:|---:|---:|
|Triple y|4,000|3|5|6|1|$9.87\times10^{-9}$|
|Single CIB removal|11,000|262|193|298|160|$1.96\times10^{-7}$|
|Standard y|17,000|113|91|166|94|$1.40\times10^{-7}$|
|Temperature|17,000|1|0|1|0|$6.17\times10^{-9}$|

[All cutoffs](../results/act_filter_precision_band.csv) · [Rounding multipliers](../results/act_filter_precision_rounds.csv). At the original edge, 1 of 837 longer strips excludes the triple model, 323 the single, 145 standard y and 2 temperature. These samples differ in their mask support and locations. At 20,750 a positive bound survives in 115 longer strips for single CIB removal and 46 for standard y. All nominal 512-pixel exclusions disappear if an allowance of eight times the final half-ulp is substituted. The results do not preclude numerical errors from earlier stages. The integer inequalities apply to the actual values in the file, independent of the unknown original processing precision.

[Known modes](../results/act_filter_precision_kernel.csv) fit the rounding and truncation budgets for both numerical precisions at all 18 choices of edge and length. Injecting an alternating amplitude of $2^{-16}$ detects the perturbation in all seven examples per choice except at 21,250 for the shorter length. There the modeled leakage allowance alone exceeds the injected amplitude. The experiment explicitly has blind spots.

### Moving the probe away from Nyquist

The [follow-up](../research/act_filter_precision_carrier_plan.md) uses the same strips. Take absolute values of the alternating integer coefficients for an edge of 20,200. Modulate with $\exp(-iCjh)$ at sample j. For $C=5{,}400,7{,}200,\ldots,21{,}600$, a model frequency of magnitude at most $C-1{,}400$ moves into the previously bounded region. This follows because after modulation its distance from the taper's center is at least 1,400 in period 43,200, including wraparound. Equivalently the distance from the original window's zero-frequency origin is at most 20,200.

[Carrier calculation](../src/actx/act_filter_precision_carrier.py). Group by index modulo 24 and compute cosine and sine using integer square roots of scaled 2, 3 and 6. In units of $2^{-96}$ each coordinate error is below 2, hence the complex error below 3. Round the modulus downward by integer square root. Subtract the phase allowance of $3\times2^{-96}\sum|p_j z_j|$ before comparing to the model and input allowances. This puts numerical phase error on the observed data. The test of the model still uses the exact unit carrier. Repeat at 74 bits for phase and 80 for coefficients. No decision changes.

With $C=5{,}400$ and triple y, zero of 2,205 original and zero of 837 longer strips exclude the 4,000 model. Using every available carrier whose tested degree is at least the assumed degree also gives zero. For single CIB removal 1,526 original strips exclude at least one such larger model, 365 for standard y, 1 for temperature. Any rejection of a larger model implies rejection of the smaller one with the same amplitude cap. None of these exclusions survives increasing the final rounding radius by a factor of eight. The different product comparisons involve both different sky values and different rounding thresholds. [Carrier results](../results/act_filter_precision_carrier.csv) · [Joint](../results/act_filter_precision_wide.csv) · [Exact examples](../results/act_filter_precision_examples.csv) · [Sensitivity](../results/act_filter_precision_stress.csv).

## Why the local check differs

The Z124d interpolation test directly used a 25-point interval in a column through the native aperture. Its geometry, amplitude bound and frequency response differ from both strip tests. Return to precisely these pixels. The Lagrange prediction error from the nearest twelve remaining points on either side, multiplied by $\binom{24}{12}/2^{24}$, is the normalized central difference of order 24, up to sign. This follows by applying the binomial coefficients to a degree-23 interpolating polynomial. Repeated integration of the first difference and the [derivative bound](act_filter_interpolation.md#a-uniform-bound-under-a-band-assumption) give an allowance of $B(Lh/2)^{24}$ in the normalized difference. Use the original illustration $B=10^{-3}$, $\ell\le4{,}000$ and account for all 25 final rounding radii.

|Area|Uses|Positive|Fraction|Largest prediction error|Bound at this error|Strongest bound anywhere|
|---|---:|---:|---:|---:|---:|---:|
|North|1,426,889|224,562|15.74%|19.80|1.372|1.395|
|South|1,751,600|282,439|16.12%|20.43|1.474|1.474|

The last three columns are in $10^{-12}$ in y. The difference test bounds the maximum residual over a stencil. It cannot identify which pixel caused it. [Exact maximum checks](../results/act_filter_precision_holdout.csv) repeat the previous peaks to $4\times10^{-21}$ in y. Even under $B=1$, 56,880 northern and 67,295 southern pixel uses exclude the strict model. Each test allows one final rounding at every sample. With the smaller B and a 6,000 cutoff no test excludes the model. The weights in this local test vanish to very high order at low frequencies but spread widely around Nyquist. It can see discrepancies averaged away by the longer windows. [Local implementation](../src/actx/act_filter_precision_local.py) · [Alternative bandwidths and precision](../results/act_filter_precision_local.csv).

In the original interpolation experiment a maximum pixel error of order $10^{-9}$ would be needed to reduce the fitted phase variance share to one half. The present tests find lower limits around $10^{-12}$ on a different, albeit related, quantity. **A small lower limit does not prove the actual error is small.** The strongest empirical support for the measured phase fraction remains the [test on disjoint rows](act_filter_interpolation.md#a-measurable-challenge-to-the-band-assumption).

## Reproduction

Use the same [maps and masks](act_filter.md), [strip definitions](../src/actx/act_filter_strips.py), native layouts and [Windows guard](../research/storage.md). Each stage retains only summary tables or the figure. No additional image arrays on disk.

~~~bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 120 -- bash scripts/reproduce.sh \
    act_filter_precision_kernel act_filter_precision_band act_filter_precision_audit \
    act_filter_precision_carrier act_filter_precision_local act_filter_precision_figures
~~~

[Closed form tests](../tests/test_act_filter_precision_audit.py) · [Integer arithmetic](../tests/test_act_filter_precision_kernel.py) · [Input precision](../tests/test_act_filter_precision_band.py) · [Carrier precision](../tests/test_act_filter_precision_carrier.py) · [Binomial differences](../tests/test_act_filter_precision_local.py) · [Figure generation](../src/actx/act_filter_precision_figures.py).


All 12 result tables and two figures reproduced byte for byte through 1e55bef. The repository test suite passed 1,633 tests.
