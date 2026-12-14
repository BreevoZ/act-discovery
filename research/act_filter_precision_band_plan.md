# Z125 · Can the released samples be rounded values of a strictly bandlimited map?

14 December 2026. After [withheld native pixels](../results/act_filter_rowcheck_pixels.csv) at dd1680e, a sharp 4,000 model with peak $10^{-3}$ in y requires a nonzero residual on the stored triple-deprojection map. Numerical errors in the file might themselves be sufficient. Develop a test accounting for bounded low-degree leakage from a **finite** strip and final binary32 rounding, avoiding global inversion. The [release page](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) gives effective, approximate scales. This is a validation of idealizations in our own model. It is not a test of agreement with a claimed strict cutoff from the data providers.

## What to test

The fixed primary example is triple y at $L=4{,}000$ on the 512-pixel [Z118 strips](../reports/act_filter_band.md). Analyze meridians and parallels in both declination ranges separately. Use 511 samples centered at index 256, zero based, and $B=1$ in y as a deliberately loose uniform bound on the complete circles. Require a positive lower limit on the maximum residual **in more than half the strips in each of the four sets**, allowing rounding to nearest at all native pixels. Report both fractions and magnitudes, including the maxima without a population claim. The same observations motivated this calculation. Repeated or correlated strips do not supply independent trials.

Check all four map products at their modeled edges, 768-pixel strips, higher trial degrees approaching the native coordinate Nyquist degree 21,600, the temperature product with an explicit conservative scale in its native units, changes in numerical precision and larger rounding allowances. Compare the relative sizes to native RMS and the sensitivity of [the translation test](../results/act_filter_interpolation_main.csv). Check the mask support. Include known polynomial signals, rounded inputs, deliberate off-band terms and independent direct calculations. Failures to exclude strict models will be recorded.

## Witness on a real strip

Each parallel or meridian of a degree-L spherical polynomial is a trigonometric polynomial of degree at most L in coordinate angle. On a complete circle, $|f|\le B$ implies that the sum of absolute Fourier coefficients is at most $B\sqrt{2L+1}$ by Parseval and Cauchy–Schwarz. For positions with angular coordinate step $h=\pi/21600$ choose real weights with small frequency response over $[-Lh,Lh]$. For observed samples $x_j=f_j+r_j+\epsilon_j$ with final rounding bounded by $e_j$, use
$$
 \|r\|_\infty\ \ge\
 \frac{\left|\sum_j w_j x_j\right|-\sum_j |w_j|e_j
    -B\sqrt{2L+1}\sup_{|\omega|\le Lh}|W(\omega)|}
 {\sum_j|w_j|}.
$$
Do not apply a longitude spacing correction for physical arc length in this argument. It uses integer orders in longitude. For $2m+1$ sites use the coefficients of $T_m(2\sin^2(\omega/2)/s^2-1)$, with s at least $\sin(Lh/2)$. The response in the allowed band has magnitude at most one before normalization. Outside that band the polynomial grows and is largest at Nyquist. This is a modulated [Dolph–Chebyshev window](https://maths.ucd.ie/~plynch/Publications/Dolph.pdf). Compare also [localized spectral analysis on the sphere](https://academic.oup.com/gji/article/162/3/655/2097585). The goal is a finite deterministic inequality including sample precision, not a sky power estimate.

Use an upward rational enclosure for $s^2$, integer coefficient recurrence and dyadic rescaling with its error charged to the leakage allowance. Convert the FITS values and rounding intervals exactly to common integers for the inequality. Check for nonfinite values, scaling, underflow, and extreme exponents. Where possible preserve an independently verifiable example, avoiding large arrays. Distinguish a lower bound on the required residual at measured positions from a measured high-degree sky signal. Neither earlier processing precision, foreground response, pixel integration, nor the origin of any residual can be inferred from this test alone.

Use [project disk protections](storage.md), existing maps and the project environment. No new data.
