# Can profiles centered on individual galaxies predict a three-point integral?

**Z33 · Methods and checks · 13 December 2026.** The [model check](member_profile.md) is motivated by the [Z31 simulation](pair_field_method.md). Measurements with a difference in catalog density on each leg can respond to a field produced entirely by individual galaxies. The difficult question is how well one can predict this effect in real data.

Simultaneous regression on maps of source positions has precedents in [astronomical deblending](https://arxiv.org/abs/0911.1592) and [multi-population stacking](https://arxiv.org/abs/1304.0446). [Neighboring halo contributions](https://arxiv.org/abs/1706.03753) affect thermal SZ profiles. Work on [thermal SZ in galaxy pairs](https://arxiv.org/abs/1709.10378) explicitly considers halo emission. Here the target of the prediction is an existing, spatially compensated spectroscopic three-point statistic. No map from a simulation is needed to construct the null model. The amplitude of the target measurement was known when we formulated the test. See the [protocol](../research/member_profile_plan.md).

## Single-source model

Use every DESI DR1 LRG in the two clustering catalogs with positive survey weight and $.40<z<1.10$. This includes sources outside the usable ACT footprint. Split into four redshift bins with boundaries .40, .575, .75, .925, 1.10. Use eleven angular rings with boundaries 0, .8, 1.6, 2.5, 3.7, 5.5, 8, 12, 18, 26, 40, 60 arcmin. At each pixel in an ACT patch form 44 columns $X_{pr}$, each equal to the number of observed sources in one redshift and distance bin relative to that pixel. The model assigns a constant observed surface brightness to each ring of each source and sums all overlapping sources. The fitted profiles already include smoothing in the data. There are no luminosities or fitted attributes of individual objects. In alternatives we weight each source by its survey weight, include both sets of columns, truncate the radial support, or merge bins.

The [sphere integrator](../src/actx/member_shells.cpp) works in horizontal stripes. It accumulates annulus counts by differences of nested disks, clipped to patch edges. A [separate tree](../src/actx/member_shells.py) queries the full input catalog in three dimensions and computes angular separations with the cross and dot products. Check stripe corners, a pixel with the largest local count and random pixels. Include longitude seams, sources across edges, different radii and redshift boundaries in the [tests](../tests/test_member_shells.py). All foreground and background positions are projected. Galaxy–sky registration is never adjusted to the pair measurement.

## Spatial transfer

A native patch covers the full support of the analysis for its anchors, even beyond the nominal geographic cell. Its central training pixels comprise valid pixels in this rectangle that belong to that cell. They are unique across training cells. Fit a plane in local CAR coordinates in each cell by solid-angle-weighted least squares. Apply the same residual projection to the columns and to a sky vector y. For each area h, $G_h$ and $b_h$ are the resulting weighted cross-products $X^t X$ and $X^t y$. If $A_{gh}$ indicates training areas at least 24° in right ascension from the center of area g, predict coefficients by

$$
G^{(g)}=\sum_h A_{gh}G_h,\qquad
\beta_g=(G^{(g)})^{-1}\sum_h A_{gh} b_h .
$$

Use column scaling for the solve. The profile prediction on the test patch is the original $X_g\beta_g$ without the local plane. With multiple maps we solve the same normal equations with different right-hand sides. This construction has two distinct tests.

1. **Pixel power.** Compare the held-out sky with the prediction after removing each local plane. Report the fraction of residualized sky power saved, $(2\sum_g \beta_g^t b_g-\sum_g \beta_g^t G_g\beta_g)/\sum_g y_g^t y_g$, using the same weighting. Negative values indicate increased error.
2. **The three-point statistic.** Form $K_g=W_g^t X_g$ using the exact [Z32 pixel coefficients](pair_spectrum_method.md), including the original random sky centering, normalization and masks. Measure $P=\sum_g K_g\beta_g$ and compare with the observed $O=\sum_g W_g^t y_g$. The test uses the full aperture, including its parts overlapping adjacent cells. Reusing a pixel in several aperture integrals is part of the statistic. Its emission enters the regression training sample at most once per fit.

If the sky exactly equals a single linear combination $X\beta$ on all the pixels, every full-rank training fit recovers the same coefficients. Consequently $P=O$ for any tracer clustering and any of the retained masks. In a general sky $O-P$ is still linear in the map for fixed catalogs, geometry and mask. Its weights annihilate the chosen profile columns. This holds even if the angular window is complicated. Bias from unobserved galaxies and dependence of amplitudes on local properties can still survive.

## Propagating training errors

Assign an area multiplicity $w_h$ to every role played by h. An area can train many other areas. Write $z_h=Z_h/Z$, with $Z_h$ its denominator contribution. Take the orthonormal two-column Q of the [trace contrast](../src/actx/radius_alignment.py), so the trace matrix equals $QQ^t/2$. Let $t_h$ be the area's signed optical numerator, $c=\sum_h t_h/Z$, and $e_h=(t_h/Z-z_h c)Q/2$. In addition to $K_g$ the [augmented transpose](../src/actx/member_operator.py) retains two random-mean template projections $J_g$, before multiplication by the optical mean. $J_g$ sums the random anchor sky filters on X times Q and divides by Z.

When changing area multiplicities, let $Z'=\sum_h w_h z_h$ and $e'=\sum_h w_h e_h/Z'$. Then $K'_g=w_g(K_g-e'J_g)/Z'$. Apply the same transformation to the measured sky contributions. Refit each $\beta_g$ using $A_{gh}w_h$. At unit weights the prediction derivative is

$$
\frac{\partial P}{\partial w_h}
=K_h\beta_h-z_hP-e_h\sum_g J_g\beta_g+
 \sum_g A_{gh}K_g(G^{(g)})^{-1}(b_h-G_h\beta_g).
$$

The last term accounts for reuse of the training data. The [inference code](../src/actx/member_fit.py) uses a corresponding expression for the error on the pixel loss. The observed derivative follows the first three terms, replacing predicted by actual sky responses. Sum the difference of observed and predicted derivatives within each geographic group, then compute the square root of the sum of squares times $n/(n-1)$ inside the root for n groups. The test includes areas influencing only training. Profile uncertainty, selection and spatial inhomogeneity are addressed only to the extent that the sampled areas represent them. Very long modes, dependence between nearby cells and measurement-dependent masks remain limitations.

## What can leave a residual?

Construct a count process in independent patches with a latent environment $s=\pm1$ of equal probability. Conditional on s draw independent observed and missing counts $n,m$ with Poisson means $\lambda=1+.65s$. Define $X=n-1$ and a centered pair statistic $P=n(n-1)-E(\lambda^2)$. Generate the map

$$
y=A X + B(m-1)+C(sn-.65)+D P+\epsilon
$$

with independent standard Gaussian noise. The fit trains on X alone. The unnormalized population response is $\mathrm{Cov}(P,y)$. The prediction is $\mathrm{Cov}(P,X)\mathrm{Cov}(X,y)/\mathrm{Var}(X)$. These are analytic through fourth factorial moments. Even with only independent sources, $B>0$ produces a negative residual of $-2B\rho^4/(1+\rho^2)$ where $\rho=.65$. Allowing $C>0$ while keeping $D=0$ produces a positive residual, $2C\rho(1-\rho^2)/(1+\rho^2)$. Thus a positive signal can survive a profile subtraction whenever the per-object amplitude depends on environment. That case requires no diffuse pair component.

The [simulation](../src/actx/member_simulation.py) uses 60 areas, 192 patches per area and 768 realizations with local training intercepts, the 24° exclusion and exact regression derivatives. The pair proxy in this demonstration is a factorial count within a patch. Its geometry and independent errors are simplifications. It is a check of the inference and interpretation under controlled alternatives. See [measured and analytic comparisons](../results/member_simulation.csv).

## Geometry and numerical validation

The [training and projection pass](../src/actx/member_projection.py) measured 90,242,279 distinct central pixels, with 88,754,708 after masking 5′ ACT disks. Across 14,952 pixel checks the integer counts agree exactly with the full tree, and the maximum absolute discrepancy in weighted counts is $3.6\times10^{-12}$. The largest local count found by summing shells was 1,892 within 60′. The maximum difference from the survey-domain measurement across the direct and two auxiliary projections was below $1.2\times10^{-15}$ in native units. See [area checks](../results/member_audit.csv).

The [validation](../src/actx/member_injection.py) compares seven deterministic random directional derivatives to complete nonlinear refits and injects independent arbitrary profile coefficients into the cross-products. A toy example with high-amplitude responses exposed truncation error in a single-step numerical derivative. The comparison now uses two symmetric finite differences and Richardson extrapolation, keeping the original acceptance tolerance. Direct checks include [synthetic profile fits](../tests/test_member_fit.py), random area weights, [normal equations](../tests/test_member_projection.py) and [refits](../tests/test_member_injection.py). All preserve the original data.

The largest absolute [injection](../results/member_injection.csv) response error was $4.2\times 10^{-15}$ or less. Numerical derivative discrepancies were below $5.0\times10^{-12}$. The largest scaled Gram condition numbers were 48 for the baseline and 2,033 for the combined unit and weight fit, rounded up. [Design checks](../results/member_design.csv) include the spectra and sample sizes. The numerical tests support the implementation for these data. They cannot verify sky calibration or the independence of regions.

The [nonlinear refits](../results/member_refits.csv) delete one of 216 areas in turn. They also draw multinomial weights for 216 areas 1,999 times with seed 567223. Every deletion leaves the main ordinary-y residual between 11.94 and 13.17 billionths. The primary two-sided regional t tests and Holm correction use a family of two at each grid. The multiple grids diagnose spatial dependence and are not separate confirmations. In the linear [simulation](../results/member_simulation.csv), regional intervals for the residual cover in 95.7% of 768 realizations. Treating the fit as fixed increases the typical standard error from .0189 to .0347 and covers in 100%. The error from treating training as fixed need not have the same sign in another design.

## Differences by source radius

For [a subsequent check](../research/member_profile_checks_plan.md), take the pooled regression and its exact area derivatives and contrast the first two fitted ring amplitudes. Average the four redshift bins without counts as weights. Seven map vectors include B, T, B−T, three y estimates and the one-constraint y minus ordinary y. Apply Holm across 28 redshift and map rows for the unit-count fit. The choice of comparison after inspecting profiles limits any interpretation of these probabilities. A joint fit with counts and weight sums has two useful descriptions, the predicted amplitude at weight one and the slope per unit weight.

Separately compute each [radial contribution](../results/member_terms.csv) to the predicted statistic with the original geographically trained profiles. Multiplying columns of both K and J by a ring indicator implements a partial prediction. Its training derivative uses the same full inverse Gram matrix as the total prediction, even when just one ring contributes directly. The [partition code](../src/actx/member_partition.py) sums the five pieces and checks both values and derivatives against the total. [Tests](../tests/test_member_partition.py) use an independent numerical refit for the 1.6′–3.7′ piece.

All CSV y responses use millionths and temperatures use µK. The main text and [figures](../src/actx/member_figures.py) multiply by 1,000 for billionths and nK respectively. The redshift code −1 is the unweighted average. Column bounds and angular bins appear in the [estimator](../src/actx/member_shells.py). The [pixel projections](../src/actx/member_projection.py) retain normal equations and signed template projections in 72 batches of three areas each. They allow exact refits of the stored models without writing estimated maps.
