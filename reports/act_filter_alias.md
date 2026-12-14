# Moving a sampling grid changes a fitted ACT signal

14 December 2026 · Z119 · [Predicted amplitude](../research/act_filter_alias_plan.md) 9f8edc5 · [Power test](../research/act_filter_alias_power_plan.md) 63a8ba7 · [Same sky](../research/act_filter_translation_plan.md) 666ccf3

**Changing the subpixel row coordinate at fixed sky position accounts for 76.6% and 74.5% of the mean square of a particular fitted filter on the triple-deprojected ACT y map.** The reference disk and ring give 1.04% and 0.81%. These fractions describe the variation of a filter evaluated on eight translated grids. The map is the same in each trial. The result shows how strongly our measurement depends on the sampling lattice.

![Controlled response calculation, departure at larger spacings, actual displaced ACT powers and fixed-sky translations](../figures/act_filter_alias.png)

[Vector figure](../figures/act_filter_alias.pdf) · [Original filter](act_filter.md) · [Finite-band response](act_filter_band.md)

## A calculation before the sky comparison

For a sampled profile B on the fitted disk, let H be the six basis functions including a constant, W the pixel areas, $G=H^\top W H$, $b=H^\top W B$ and $v=(1,d,c_2,c_3,c_4,0)^\top$. The measured response is $v^\top G^{-1}b$. For this calculation use the fold-averaged coefficients and constant d from the [phase grid](act_filter_band.md#why-does-the-response-change-sign-across-sites). Let the row spacing on a plane be h and the column spacing $h\cos\delta$. For each product g in a sum, integrate
$$
g_j = 2\pi\int_0^R g(r) J_0(2\pi j r/h) r\,dr.
$$
Averaging the area-weighted sum over independent row and column shifts tiles the plane. Weighting by the first row cosine tiles it with the additional Fourier factor. Thus the mean is $g_0$ and the first cosine coefficient is $2g_1$. For the inverse problem write $c_0=G_0^{-1}b_0$ and expand to linear order. The predicted cosine coefficient of the response is
$$
A_1=2v^\top G_0^{-1}(b_1-G_1 c_0).
$$
The second term comes from the sampled **normalization matrix**. It matters even when the input is smooth. This is an application of Fourier sampling to a discrete fit. Related work includes [discrete mode fitting](https://academic.oup.com/mnras/article/354/1/199/962819) and [undersampled shape estimation](https://arxiv.org/abs/2010.04164).

|Region and triple filter, 4,000 model|Profile product|Normalization|Sum|Numerical coefficient|
|---|---:|---:|---:|---:|
|North|−0.000031|0.016514|0.016483|0.016489|
|South|−0.000032|0.016589|0.016557|0.016551|

The comparison is to a synthetic phase sweep at 15 declinations with 32 × 32 phases in each region. Both relative errors are below 0.04%, against a 10% criterion. The [other maps and tapers](../results/act_filter_alias_main.csv) include small signals for which relative errors can be large. The [Gaussian block](../results/act_filter_alias_terms.csv) alone contributes 0.016875 and 0.016922. For a polynomial term $t^m e^{-\alpha t}$ with $t=(r/\sigma)^2$, the infinite-plane transform at k is $\pi\sigma^2 m! L_m(q)e^{-q}/\alpha^{m+1}$, $q=(k\sigma)^2/(4\alpha)$. This follows by differentiating the Gaussian transform m times in α. Finite radius and the fitted constant introduce extra terms.

**Limits of linearization.** For a representative plane at 32.5° or 47.5° absolute declination, the calculated leading nonlinear mean correction is
$$
-2\sum_{j\in\{x,y\}}v^\top G_0^{-1}G_j G_0^{-1}(b_j-G_j c_0)
$$
with one fundamental cosine along each axis. At 0.5′ this gives −0.000807 and −0.000810 against numerical shifts −0.000816 and −0.000831. This compares 64 × 16 phases at fixed aspect ratio. At 0.65′ the first harmonic approximation errs by 21.5% and 12.0%. At 0.4′ the northern relative error is already large for a nearly vanishing coefficient. [Spacing scan](../results/act_filter_alias_spacing.csv).

For $G_0=LL^\top$, put $E=L^{-1}(G-G_0)L^{-\top}$, $q=L^{-1}(b-Gc_0)$, $m=L^{-1}v$. The exact change is $m^\top(I+E)^{-1}q$. The absolute linearization error is bounded by $\|m\|\|q\|\|E\|/(1+\lambda_{\min}(E))$ when the denominator is positive, using Euclidean and spectral norms. Including the quadratic term gives another factor $\|E\|$. This controls the expansion on each realized grid. It supplies no small-error guarantee near singularity.

## A second harmonic on the observed sky

A sinusoid in the signed output produces a cosine at twice its frequency in squared output. At the original 28,273 held-out offsets regress the square on an intercept, sine and cosine at the first two harmonics of row and column coordinate. Divide by the weighted mean square. Fit and delete spatial sectors as in [Z117](act_filter.md#held-out-comparisons-and-falsification) with tail probability 0.0125 for each of two main triple tests. Confidence limits measure sensitivity to partition and place, conditional on the investigation so far.

|Normalized coefficient of cos(4π row)|North|South|
|---|---:|---:|
|Fitted triple|0.695 [0.633, 0.757]|0.753 [0.700, 0.806]|
|Reference triple|−0.020 [−0.063, 0.023]|0.020 [−0.039, 0.079]|
|Fitted standard y|−0.020 [−0.054, 0.014]|0.037 [−0.009, 0.082]|
|Fitted temperature|−0.033 [−0.091, 0.025]|−0.015 [−0.068, 0.039]|
|Fitted single CIB|−0.025 [−0.071, 0.021]|0.028 [−0.014, 0.070]|

The mean coordinate cosine is −0.0029 and −0.0009. Centering per fold has little effect. Exchanging the training and test distances gives 0.746 and 0.769 for the fitted triple. This comparison mixes different positions on the sky. [Regression](../results/act_filter_alias_power_main.csv) · [Deletions](../results/act_filter_alias_power_delete.csv) · [Binned powers](../results/act_filter_alias_power_curve.csv)

## Translate the lattice and keep the sky fixed

Require 10′ mask clearance. Refit on this subset, keeping 2,406 and 2,419 anchors with 8,052 and 7,925 test sites. At each fixed direction i evaluate the same physical map on eight grids with relative row phases φ from −0.5 through 0.375 in 0.125 steps. Interpolate the map along each column with a 16-point Lagrange stencil. Check both mask rows for every contributing pixel. Recompute angular radii, area factors, disk normalization and derivative at each shifted geometry. Only the triple product enters.

For output $Y_{i\phi}$, define $P=E_{i,\phi}Y_{i\phi}^2$. Use each anchor once with equal weight across its valid directions and phases. The fraction associated with grid variation is
$$
f=1-E_i[(E_\phi Y_{i\phi})^2]/P .
$$
Orthogonality gives a first-cosine contribution $2E_i[(E_\phi Y_{i\phi}\cos(2\pi\phi))^2]/P$. The phase average preserves the mean response across this grid. The ratio of that modeled response to background RMS measures the effect of averaging.

|Filter and region|f with spatial limits|First cosine share|Second harmonic of power|Mean injected response|Response / RMS, before → after|
|---|---:|---:|---:|---:|---:|
|Fitted north|0.766 [0.733, 0.798]|0.646|0.708|0.00323|0.01063 → 0.02196|
|Fitted south|0.745 [0.718, 0.772]|0.625|0.736|0.00371|0.01307 → 0.02587|
|Disk north|0.0104 [0.0097, 0.0110]|0.0037|0.011|0.56047|0.06000 → 0.06031|
|Disk south|0.0081 [0.0076, 0.0085]|0.0026|0.009|0.56039|0.06677 → 0.06704|

[Full comparison](../results/act_filter_translate_main.csv) · [Shift curves](../results/act_filter_translate_curve.csv). Holding the derivative d fixed changes f by less than 0.00014 in either area. The 4,000 injection remains synthetic. Averaging improves this filter's response per unit background RMS but leaves it below the aperture. An angular transfer model is still needed. These fractions describe the output of our constructed estimator on this sample alone. They cannot be interpreted as the fraction of variance in the ACT map caused by pixels.

The [mode check](../results/act_filter_translate_modes.csv) gives a maximum sampled complex error of $4.28\times10^{-10}$ at 4,000. At 17,000 the error reaches 0.183, ruling out this interpolation for sharper maps. On the [actual images](../results/act_filter_translate_precision.csv), native recovery is within $6\times10^{-13}$, and the RMS change of coefficients under a shorter 12-point stencil is below $2.2\times10^{-8}$. The check tests sensitivity to interpolation, without establishing complete knowledge of modes beyond the nominal band.

## Reproduction

Use the [guard](../research/storage.md) with the [earlier stages](act_filter_band.md#reproduction). The six additional stages are

~~~bash
bash scripts/reproduce.sh act_filter_alias act_filter_alias_spacing act_filter_alias_power \
    act_filter_translate act_filter_translate_score act_filter_alias_figures
python -m actx.act_filter_translate --rebuild
~~~

All 12 tracked results repeated byte for byte. The native reconstruction reproduced the signed arrays. The full suite passed 1,562 tests. See [calculation](../src/actx/act_filter_alias.py), [power regression](../src/actx/act_filter_alias_power.py), [interpolation](../src/actx/act_filter_translate.py) and [translation statistics](../src/actx/act_filter_translate_score.py).
