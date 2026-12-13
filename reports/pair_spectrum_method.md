# From an exact survey statistic to spectral covariance

**Z32 and Z32b · 13 December 2026.** See the [measurements and cautions](pair_spectrum.md). This diagnostic measures statistical dependence between released map products. The maps are mixtures of sky and instrument terms. The ingredients in that mixture are not separately identified by the covariance.

## Transpose on the actual grid

Retain the selection, signs and units of [Z31](pair_field_method.md). For anchor a from catalog p, let $u_{aqi}$ be the near less far optical sums for neighbor list q at radius i. Define $h_{ai}=\sum_q C_{pq}u_{aqi}$ with the symmetric data and two-reference coefficient matrix, and let $R=(0,1/2,1/2)$. The total optical weight vector is $H=\sum_a q_a h_a$ using the positive anchor weight $q_a$. The denominator is $Z=\sum_a q_a R_p$. P is the trace matrix, half the projection away from a vector of ones.

Because all original coverage decisions are made before forming the weighted mean, the statistic can be written exactly as a dot product. The coefficient for an annulus with filter value $f_b$ and usable solid angle $A_{ajb}$ is

$$
w_{ajb}=\frac{q_a}{Z}
  \sum_i (h_{ai}-R_p H_i/Z)P_{ij}\frac{f_b}{A_{ajb}}.
$$

For each measured radius j, difference successive coefficients to obtain the weights of 5 nested disks and add the negative first coefficient at the common central hole. For each CAR row, compute the spherical spans of those disks using the same pixel-center convention as the forward code. Add a signed change at the entry and its negative at the exit of the span, including the cosine of declination and squared angular sampling. Take one row prefix and apply pixel validity to give an image W per region. In particular, a masked pixel contributes zero and no disk can spill beyond the chart. No interpolation of the original measurable quantity occurs.

For every product, sample and included region the dot product with its microwave patch must match the corresponding contribution evaluated in the catalog domain. The [audit](../results/pair_spectrum_audit.csv) includes zero displacement and Fourier reconstruction. The maximum direct error is $4.1\times 10^{-16}$ or smaller in working units. Uniform maps vanish. The [native routine](../src/actx/pair_adjoint.cpp), [wrapper](../src/actx/pair_adjoint.py) and [tests](../tests/test_pair_adjoint.py) include scalar products against independent brute-force integrations. The templates depend on the survey. They are transient. All partial summaries are written at most four regions at a time with input or code signatures and content hashes.

## Covariance prediction

Let $W_g(k)$ denote the unnormalized forward discrete transform of the template in chart g. A chart contains $N_g$ pixels including padding. Sum $|W_g(k)|^2/N_g$ over mode bin b to obtain $L_{gb}$. Count both signs of non-self-conjugate frequencies. The weights sum to the squared norm in pixel space. Each signed cross term is $\mathrm{Re}[W_g(k)^* F_g(k)]/N_g$. The sum over modes equals the actual map measurement by Parseval. We apodize outside the template and use the chart midpoint for the local angular scale. Multipole groups on these charts have window mixing and a flat-sky approximation. The margin in the primary survey transform is 1°.

In training chart r the [earlier calculation](../src/actx/ilc_cov.py) subtracts a fitted plane, applies a taper and divides each image by the Euclidean norm of the window. Its stored matrix $V_{rb}$ sums real map cross powers over b, dividing by the pixel count. With $p_{rb}$ the fraction of Fourier cells in the bin excluding DC, the model in a target patch uses

$$
M_{gb}=\frac{1}{\cos\delta_g}
\sum_{r\ {\rm retained}} a_{gr}\cos\delta_r
\frac{V_{rb}}{p_{rb}},\qquad
\Sigma=\sum_{gb} L_{gb} M_{gb}.
$$

Here a is proportional to the squared norm of the training taper on the allowed set and normalized to sum to one. The cosines account for different pixel areas at different latitudes. Use separate bins for modes with larger absolute north–south or east–west wave number. The full predictor stops at 17000. Depending on sample, 3.0–3.8% of unweighted template power is in the overflow bin. We keep the actual contribution of that bin and assign no prediction to it. The covariance approximation omits cross-patch terms, as well as spatial modulation beyond that captured by the training distribution. Training pixels for one target can appear in other target patches. This is a geographic exclusion per prediction.

For linear map contrast d and selector t for T, $g=d^t\Sigma t/(t^t\Sigma t)$. The primary statistic uses $(d-gt)^t x$ and the same linear combination of the paired Z31 influence vectors. A first-order check adds variation in the trained slope. Each training tile affects the denominator of every regression weight distribution in which it appears. Each target area affects the sum of template powers. We differentiate both effects and combine them in the same sky grouping as the measurements. See [implementation](../src/actx/pair_spectrum.py), [finite difference tests](../tests/test_pair_spectrum.py), [training support](../results/pair_spectrum_calibration.csv), [variance decomposition](../results/pair_spectrum_variance.csv), [predictions](../results/pair_spectrum_transfer.csv) and [joint errors](../results/pair_spectrum_residual.csv). This check fixes the shape of W and the overall optical centering inside the covariance model.

## Translations and scale-dependent fits

The [displacement engine](../src/actx/pair_displacement.py) correlates every template row with the corresponding row in a wider map. Padding is sufficient for the requested shifts. Longitude wraps on the actual CAR belt. Each map uses one mean measured on valid pixels of the extended chart. At zero displacement its contribution cancels because W is compensated. For shifted measurements, invalid pixels are given that mean, with a second version replacing nearby gaps by nearest valid values first. Retained weight uses the fraction of $\sum W^2$ at shifted valid or filled positions. This quantity ignores inter-region cross products. At each lag the patches move coherently, including overlapping pixels. Far displacements supply an empirical comparison, also with a square-root coverage normalization or a restriction to regions retaining 80% of template power at every far displacement. The restricted version uses contributions on the original scale.

The secondary projection applies $g_{gb}=d^t M_{gb}t/(t^t M_{gb}t)$ separately to each area's angular contributions. Errors for these linear combinations hold W's centering fixed and perturb the denominator. For the full-sky integral a [direct comparison](../results/pair_angle_regions.csv) with the original derivative shows the size of that approximation. No exact equality is required of errors. Contributions at individual angular scales can respond differently to that approximation. See [spectral analysis](../src/actx/pair_angle.py), [direct tests](../tests/test_pair_displacement.py), [contributions](../results/pair_angle_angular.csv), [bands](../results/pair_angle_bands.csv), [regressions](../results/pair_angle_cut.csv), [shift summaries](../results/pair_angle_shift.csv) and [displacement curves](../results/pair_angle_curve.csv). Only the far displacements and zero were specified for evaluation. Closer shifts visualize continuity.

## Simulated counterexample

A [controlled Gaussian example](../src/actx/pair_spectrum_simulation.py) creates periodic charts with specified temperature power, an independent field and either a constant, vanishing or angle-dependent transfer to Δ. The training calculation sees 48 separate apodized charts with a moving pattern of missing pixels. The survey side uses 32 random templates with the Z31 broad filter, each made from ten positions with random signed three-radius weights. Evaluate the exact linear covariance in individual modes and compare it with the prediction from training spectra. Draw 100,000 Gaussian pairs from the exact mean covariance. These last draws check propagation conditional on the trained slope. They do not replicate a full sky of clustered objects.

With the varying transfer, the true slope is −.12946, estimated as −.13453. Estimated temperature and Δ standard deviations are high by 16% and 18%. The residual standard deviation is high by .63%. For a signal present only in Δ with amplitude one residual standard deviation, the output mean is 1.004. Add a true association of minus one temperature standard deviation with the optical template and the residual mean becomes −1.724, close to the linear expectation of −1.728. The presence of a physical temperature association invalidates an interpretation as a cleaned y difference. The [injection table](../results/pair_angle_injection.csv) also shows a false change with temperature alone and near-zero learned slope with independent noise.

## Testing the angular resolution of this calibration

The [Z32b protocol](../research/pair_fine_plan.md) was written after the preceding answers. Use 8° charts at 4° steps, 50-wide multipole bins, no split by orientation and a 2° margin outside W. The [sums on finer charts](../src/actx/pair_fine.py) again retain the full response as well as its separate overflow bin. The [training code](../src/actx/pair_fine_cal.py) removes planes and tapers maps, with additional tests changing source exclusions and using adjacent differences. The latter add horizontal and vertical difference powers divided by the squared discrete gradient response

$$
4\left[\sin^2(\pi f_y)+\sin^2(\pi f_x)/\cos^2\delta\right],
$$

where frequencies are in cycles per pixel. Exclude unobserved forward neighbors and chart wrap from the differenced estimator. Window convolution means that dividing after tapering only approximates reversing the response. A proportional component injected into the two fields is recovered by both versions. Training charts overlap. The [chart windows](../results/pair_fine_charts.csv) and [coverage](../results/pair_fine_support.csv) should be interpreted geographically.

The common band is flat below 3000, with a half cosine falling to zero by 4000. The simpler inner band is 500–3500. Use the same location-dependent regression as above. No correction is made in the overflow. The comparison with wider bins adds up the covariance and density of adjacent bins in each training chart before division. This keeps the sky and calibration grid fixed. See [analysis](../src/actx/pair_fine_stats.py), [mode gains](../results/pair_fine_gain.csv), [full comparisons](../results/pair_fine_total.csv) and [regional sensitivity](../results/pair_fine_regions.csv). Forecast columns cover modes below 4000 only. The finer experiment was an attempt to explain an already observed discrepancy. Neither the frequency splits nor alternative methods here provide independent discoveries.
