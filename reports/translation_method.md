# Moving selection and tagging independently

**Z39 · 14 December 2026.** [Results](mask_translation.md) · [Design](../research/mask_translation_plan.md) · [Independent-mask exercise](../research/translation_control_plan.md)

## Construction

We start before the native source cuts, using [all 9,786,238 available anchors](../src/actx/translation_sources.py) across 216 regions and the original 16,485,385 neighbor objects including randoms. This reconstruction matches the 7,921,046 previously eligible anchors after applying the historical flags. The [periodic correction](periodic_caps.md) applies to all seven new positions. Each shift u adds 120 pixels per degree toward increasing right ascension, corresponding to **decreasing** map column. Native masks are periodic. The two bracketing mask rows above and below each science pixel must both be good.

At the native mask coordinates within 3.7′ we reject any center with an inpainted or subtracted-source pixel. Require the footprint above .99 throughout all translated apertures on the science lattice, including the center out to the maximum of the annuli. This also clears the native 9.5′ footprint requirement at zero shift, checked explicitly. Of the 8,080,634 centers with common footprint, each can pass or fail at different shifts. [C++ row integrals](../src/actx/mask_translation.cpp) determine the minimum usable fraction over the five bands at each of three radii, with the original cuts at .8 and .95. Only cells with at least 120 strict centers in **each list at every shift** enter. Apply the [western cut](coverage_method.md) before this occupancy check for the X-ray comparison. [Audit](../results/translation_audit.csv)

Use the same [within-stratum adjustment](coverage_method.md) for each shift. The composition weight uses fractions of random weight retained within native regions, bins of .05 in z and two tile-depth classes. Recalculate the weights with each new selection. For each shift v of the tags use the 5′ binary source proximity test at each detection, independent of u. The anchor apertures, spectroscopic neighbors, redshifts, radial weights and detections stay fixed. The original coverage rule cannot be applied to sky maps at displaced mask positions without exposing previously masked pixels. The measured outcomes here use catalog detections and galaxy positions.

## Interaction

Write $M_{uv}$ for the strict contribution less the composition contribution using the [Z31 broad detection statistic](pair_field_method.md). Keep only detections tagged at v and use selection at u. The [calculation](../src/actx/translation_model.py) recomputes both the normalization and the sky mean in every comparison. For a square matrix with s possible shifts, define

$$
D_u=M_{uu}-
\frac{\sum_{v\ne u} (M_{uv}+M_{vu})}{s-1}
+\frac{\sum_{i\ne u,j\ne u,i\ne j}M_{ij}}{(s-1)(s-2)}.
$$

It annihilates any row and column terms and returns $k_u$ in an additive model with excess $k_u$ on each diagonal. Let T contain only the q = s−1 displaced positions. The displaced mean has a simpler expression

$$
\bar D_T = \frac{1}{q}\sum_{i\in T}M_{ii} -
\frac{1}{q(q-1)}\sum_{i,j\in T,i\ne j} M_{ij}
=\binom q2^{-1}\sum_{i<j\in T}\frac{M_{ii}+M_{jj}-M_{ij}-M_{ji}}2.
$$

For any term with one index zero, the one negative occurrence cancels the q−1 positive occurrences. The $M_{00}$ term never enters. This also yields a sample covariance across shifts. By linearity in the tag, if $M_{uv}=\sum_c W_{uc}J_{vc}$ where $J_{vc}$ is the indicator and W includes the effect of reference centering on every detection, then $\bar D_T=\sum_c \widehat{\mathrm{Cov}}_{T}(W_{\cdot c},J_{\cdot c})$. This is a descriptive covariance over six positions. With only the two most distant displacements compared to the two nearest, the average D changes by +0.377 ± 0.338 per thousand.

For uncertainty combine estimates and [scores](../src/actx/translation_stats.py) at the level of the geographic region. The [bootstrap](../src/actx/translation_checks.py) uses identical region multiplicities across all shifts. Because each stratum belongs to just one region, the two reference totals stay equal within each region for the strict and composition designs. This permits a smaller sufficient statistic for the paired difference. We cross-check that reduction on positive random weights. The [derivative checks](../results/translation_derivative.csv) perturb all area weights jointly and agree to within $1.7\times10^{-10}$. Estimates using the historical cut agree with Z38 across 324 comparisons to within $4.9\times 10^{-12}$. Across the direct audit samples, mask-integral discrepancies are below $9\times10^{-15}$ and detection sums agree exactly. All 15 two-mask estimates average to the displaced statistic, including for the area scores.

## Random screens

These experiments were specified after the ACT result. In each independent area take n = 80 systems with signal $U_i=\mu+A_g+B_i$. Independent Gaussian area and system errors have standard deviations a = .55 and b = 1.6. A random permutation assigns K = 16 tagged locations and R = 20 retained locations, including H tagged. It makes no use of the signal. For each screen define $X_i=I_{\rm retained}/R-1/n$ and $Y_i=I_{\rm tagged}-K/n$. Use $\sum_i U_i X_{ui} I_{{\rm tagged},vi}$ as the within-area matrix.

The total effect averages to zero. The expected aligned effect is $\mu d$ with $d=H/R-K/n$, since this is the difference in tagged fractions. Independent screens give zero off diagonal. Copy one screen to all positions with probability $\rho$ in an area and draw independent ones otherwise. Then the expected off diagonal is $\rho\mu d$, the expected interaction is $(1-\rho)\mu d$, and the original minus displaced interaction still averages to zero. If the mean signal is present only for close spectroscopic neighbors the selection effect also appears only there.

[First simulation](../results/translation_screen.csv) · [Independent check](../results/translation_moments.csv)

| Choice | $\mu$ | H | $\rho$ | Expected interaction | Mean of 512 skies | Mean of 4,096 more |
|---|---:|---:|---:|---:|---:|---:|
| Equal retention | 1 | 4 | 0 | 0 | −.00009 | +.00002 |
| Lower retention | 1 | 1 | 0 | −.15 | −.14984 | −.15011 |
| Zero mean | 0 | 1 | 0 | 0 | −.00004 | −.00001 |
| Copied screens | 1 | 1 | .4 | −.09 | −.09021 | −.09026 |
| Higher retention | 1 | 7 | 0 | +.15 | +.15186 | +.15023 |

## Variance and the high first estimate

The last case in the first batch was unusually high. We kept that batch, derived the variance, checked the result by exhaustive enumeration at n = 4, and ran a second implementation. Let $C_i$ be the sample covariance of X and Y for system i across q independent displaced masks. Write V for the across-experiment covariance matrix of those $C_i$. For one screen the vectors X and Y have mean zero at each location. Expanding the sample covariance gives

$$
V_{ij}=\frac{\mathrm{Cov}(X_iY_i,X_jY_j)}q+
\frac{E[X_iX_j]E[Y_iY_j]+E[X_iY_j]E[Y_iX_j]}{q(q-1)}.
$$

The inner product of X and Y is exactly d for every draw. The sum of each vector is zero, so every off-diagonal second moment is minus the corresponding diagonal moment divided by n−1. Define $L=(1/R-1/n)K(1-K/n)+d^2$. It follows that

$$
\mathbf 1^\mathsf TV\mathbf 1=\frac{L}{(n-1)q(q-1)},\qquad
\mathrm{tr}(V)=\frac{\sum_i X_i^2Y_i^2-d^2/n}{q}+\frac{L}{nq(q-1)}.
$$

The variance of $\sum_i U_i C_i$ in one independent-screen area is
$V_* = a^2 d^2 + b^2 d^2/n + (\mu^2+a^2)\mathbf 1^\mathsf T V\mathbf 1 + b^2\mathrm{tr}(V)$.
Copying screens makes the interaction identically zero for those areas, giving variance $(1-\rho)(V_*+\rho\mu^2d^2)$. Divide by 96 for a sky and again by the number of skies for the Monte Carlo mean.

The initial high value lies 3.80 theoretical standard errors from expectation. The [independent implementation](../src/actx/translation_moments.py) permutes the joint class labels directly using Philox and computes the sample covariance system by system. The new high-retention mean is 1.33 standard errors high. All five simulated standard deviations agree with theory to within 2.7% in the second batch. The anomalous fluctuation did not persist. The [first implementation](../src/actx/translation_control.py) uses random ranks and full matrix products. Both exercises concern a controlled finite population. Neither calibrates uncertainties for the actual sky.
