# Opposite pressure and projected lensing contrasts at fixed optical member count

**Local working report V · 12 December 2026.** Exploratory evidence, with test families recorded as the work proceeded. All measurements below refer to the specified filtered maps and selected catalogs. Quoted errors are one geographic standard error unless an interval is indicated.

## Result in brief

When two WH24 systems have the same number of candidate members, does the higher optical mass identify the stronger ACT signal? In the main photometric sample the answer depends on the map. The higher-ranked position has a larger compact Compton-y signal by **$(5.27\pm0.77)\times10^{-8}$** and **smaller long-scale convergence by $(1.004\pm0.195)\times10^{-3}$**. Both use exactly the same comparisons. Dropping the count match nearly eliminates the lensing contrast. Matching the distribution of central stellar mass preserves the lensing difference and weakens the thermal one.

There is a spectroscopic counterpart. In the DESI footprint, high optical mass at the same count and balanced central stellar mass tracks **more** red galaxies at very small separations and **fewer** at 3–30 arcmin. The deficit extends to redshifts well away from the central spectrum. The galaxy fields linearly predict a negative ACT convergence difference on sky held out of that calibration. The overlap data are too noisy to determine what fraction of the measured ACT contrast the prediction accounts for. An attempt to locate the deficit in the frame of the photometric redshift error also fails its planned test.

The experiment concerns an optical ordering conditional on a second optical selection variable. It does **not** show that massive halos have less mass, that the sign reversal requires halo assembly bias, or that the entire pressure contrast comes from intracluster gas. A simple model with projected interlopers generates all the principal signs.

## Motivation and scope of novelty

Optical selection and projection in cluster lensing are well established, including [Wu et al.](https://academic.oup.com/mnras/article/515/3/4471/6648841) and the simulation study of [Nyarko Nde et al.](https://arxiv.org/abs/2510.00753). Central stellar mass at fixed redMaPPer richness has been used to study differences between mass and large-scale clustering by [Zu et al.](https://academic.oup.com/mnras/article/505/4/5117/6302384) and [Sunayama, More & Miyatake](https://arxiv.org/abs/2205.03277). Spectroscopic projection analyses include [Myles et al.](https://academic.oup.com/mnras/article/544/2/2080/8296954). Those results motivate care in interpreting a conditioned lensing signal. A central stellar mass split at fixed richness and a richness-derived mass ordering at fixed *raw count* are two distinct operations.

The candidate contribution is to **reverse the optical ordering while holding the count fixed**, test a common pair statistic in ACT pressure and convergence, then use central spectra and an out-of-area ACT calibration to resolve the signed contrast in both angle and redshift. An exact marginal balance construction treats the matched pairs as a directed graph. The literature search did not establish priority for this particular experiment or its implementation. No priority claim is made for entropy balancing, graph balancing, linear tracer prediction or projection bias.

[The earlier aperture work](apertures.md) establishes features of the optical selection against DESI spectra. Regressions in P–U suggested the present statistic. The analysis therefore reuses observed differences. A protocol committed before each follow-up constrains its degrees of freedom, but the reported Holm corrections cover the named families only. No global discovery probability is available.

## Data and measurement

- [Wen & Han 2024, WH24](https://iopscience.iop.org/article/10.3847/1538-4365/ad409d) and [Table 2](https://content.cld.iop.org/journals/0067-0049/272/2/39/revision1/apjsad409dt2_mrt.txt). Write $M$ for the catalog mass in units of $10^{14}\,M_\odot$, $m=\log_{10} M$, $N$ for the integer count of candidate members and $B$ for the log central stellar mass in solar units. $M$ is related to a stellar-mass richness with an aperture and background correction. $N$ and that richness are different quantities. The spectroscopic flag can include an adopted member redshift.
- [ACT+Planck DR6.02](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html). Measure $Y=10^6(G_{0.75'}-G_{3'})y$ with unit-integral Gaussian averages, subscripts giving dispersions, truncated at 5.5 dispersions. The main map deprojects a cosmic infrared background (CIB) spectrum with emissivity index 1.4 and temperature 24 K. Use the native pixel solid angles, a clear footprint to 17′ and the same sky positions in the two experiments. A single deprojection leaves other foreground spectra possible.
- [ACT DR6 lensing release](https://lambda.gsfc.nasa.gov/product/act/actadv_dr6_lensing_maps_info.html). Require the baseline mask at the center above 0.99, with the temperature, polarization, curl and frequency controls verified on these positions. For $K=10^3\kappa_{\rm long}$ multiply the released convergence harmonics by a 1.6′ FWHM Gaussian and a bandpass rising from 0 to 1 over multipoles 40–100 with a half cosine, flat to 350 and falling to 0 by 600. Evaluate at actual positions. The bandpass admits positive and negative real-space weights. This analysis supplies no absolute cross-spectrum transfer calibration or conversion to surface mass.
- [DESI DR1](https://data.desi.lbl.gov/doc/releases/dr1/) iron v1.5 LRG clustering catalogs, north and south, 2,138,627 redshifts at $0.4<z<1.1$, one random catalog per cap. Use WEIGHT without the FKP factor. Reserve about one third of the 14,349,309 randoms to measure coverage before estimating background with the rest. Require 0.6 and 0.7 of the nominal reserved density within 8′ and 30′. See [survey construction](https://arxiv.org/abs/2405.16593), [fiber assignment considerations](https://arxiv.org/abs/2411.12025) and the [input manifest](../data/sources.json).

## V1 · The role of the recorded count

[Design](../research/exact_count_plan.md) · [main measurements](../results/matched_primary.csv) · [map contrasts](../results/matched_contrasts.csv) · [diagnostics](../results/matched_checks.csv)

Choose $6\le N\le15$, $0.47\le M\le3$, except $M<1$ for the lower-redshift photometric cohort to preserve the pair study. Redshift intervals below are open on the left and closed on the right. Within each stratum $s$ of identical $N$, imaging flag, 0.02-wide catalog redshift bin and approximately 6° geographic cell, enumerate unordered pairs with unequal $m$. Orient $i$ above $j$ in $m$ and give each pair $w=2/n_s$, including ties in the original stratum size. A measured contrast is

$$
\widehat H_f=\frac{\sum_s(2/n_s)\sum_{i,j\in s:m_i>m_j}(f_i-f_j)}
                  {\sum_s(2/n_s)\#\{i,j\in s:m_i>m_j\}}.
$$

The coefficient of an object in the numerator is twice the difference in the numbers below and above it divided by $n_s$. Total absolute weight per endpoint is bounded before normalization. Reusing observed positions makes independent-pair errors inappropriate. We sum the centered numerator and denominator scores by geographic cell and use their empirical covariance with a $G/(G-1)$ correction and $G-1$ degrees of freedom. Correlations crossing those boundaries remain possible.

| Sample | Selected | In at least one pair | Pairs | Cells | Δm, dex | ΔY | ΔK | Adjusted p |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Photo 0.70–1.10 | 240,774 | 221,438 | 781,899 | 296 | 0.1246 | 0.0527 ± 0.0077 | −1.004 ± 0.195 | 9.77×10⁻⁷ |
| Spec 0.40–0.70 | 56,368 | 48,573 | 102,062 | 138 | 0.1209 | 0.0442 ± 0.0160 | −1.099 ± 0.443 | 0.0216 |
| Photo 0.40–0.70, M < 1 | 126,206 | 110,707 | 325,947 | 292 | 0.0932 | 0.0204 ± 0.0107 | −0.650 ± 0.276 | 0.0580 |
| Photo 1.10–1.35 | 37,994 | 30,494 | 65,903 | 267 | 0.1343 | 0.0791 ± 0.0217 | −0.742 ± 0.685 | 0.140 |

Use the larger of the two directional t tails for the conjunction of positive $Y$ and negative $K$, then Holm across four cohorts. The samples see much of the same sky. Only the last had no earlier dedicated individual measurements here. Its lensing contrast is weak. In the lower photo cohort the curl contrast has $t=+2.89$, an additional warning.

![Paired thermal and lensing measurements](../figures/rank_contrasts.png)

*The top group shows the four tests. Remaining rows show main-sample alternatives, with the last two using the V2 calibration. Points give differences of weighted averages. Bars show individual geographic standard errors. The two columns have different angular responses.*

### How the comparison can fail

Without count matching, ΔY grows to $0.1354\pm0.0068$ while ΔK becomes $-0.039\pm0.159$. The two estimands have different optical mass gaps and support. The signal at fixed count concerns a restricted comparison, and the change cannot be assigned a causal meaning. Requiring the two central masses to agree to within 0.05 dex gives $0.0047\pm0.0145$ and $-1.38\pm0.36$. The main ΔB is 0.142 dex and Δz is $0.000100\pm0.000018$ before calibration.

| Additional main check | ΔY | ΔK |
|---|---:|---:|
| Disjoint pairs, one seeded matching | 0.0485 ± 0.0108 | −0.913 ± 0.306 |
| Partners >1° apart | 0.0517 ± 0.0080 | −1.04 ± 0.20 |
| Redshift gap <0.002 | 0.0713 ± 0.0128 | −1.16 ± 0.34 |
| Optical mass gap ≥0.2 dex | 0.1536 ± 0.0174 | −1.85 ± 0.44 |
| Both source masks clear to 17′ | 0.0483 ± 0.0175 | −1.27 ± 0.44 |

Direct pair enumeration agrees with the rank implementation to $6\times10^{-14}$ in the estimates and $5\times10^{-16}$ in the geographic scores. Mean separation of partners is 179′. Grouping the cells to 24° gives $t=6.76,-4.65$. Geographic bootstrap 95% intervals are [0.0375, 0.0680] and [−1.39, −0.63]. With redshift gaps below 0.001 the lensing contrast is inconclusive. [Literal pairs](../results/matched_pairs.csv), [grids](../results/matched_grids.csv) and [resampling](../results/matched_resampling.csv) are overlapping checks.

Temperature-only and polarization-only reconstructions give ΔK of $-0.918\pm0.227$ and $-1.184\pm0.346$. Long curl and 150−90 frequency controls both have $|t|<0.3$. CIB-deprojected lensing gives $-1.071\pm0.215$ on restricted coverage. Thermal attribution is more fragile. The standard y map increases ΔY by $0.0114\pm0.0030$, and the tSZ-nulled temperature has a residual of $-0.173\pm0.067$ μK. Residual emission, beam effects and selection on unresolved sources could affect the pressure comparison.

## V2 · Which optical variable tracks which sky measurement?

[Design](../research/balance_plan.md) · [joint tests](../results/balance_primary.csv) · [weights](../results/balance_weights.csv) · [sensitivity](../results/balance_checks.csv)

Make two sets of comparisons, one ordering by $B$ and controlling $m$, the other reversing their roles. Hold the original strata fixed. Allow ties in the control variable. For each pair let $d$ contain high minus low differences in catalog redshift, the control and its linear spline terms, plus interactions of the linear control with count, redshift and imaging. The knots are 11.2, 11.4, 11.6 and 11.8 for $B$ and −0.20, −0.10, 0, 0.12 and 0.24 for $m$.

We choose $u\propto w\exp(\lambda^\top d)$ with $\sum u=1$ and $\sum ud=0$, a form of [entropy balancing](https://doi.org/10.1093/pan/mpr025) on signed pair differences. If $h$ is the difference in a measured quantity, write $H=\sum uh$. Perturbing the base weights of a sky cell changes the tilt as well as the estimator. Its score is the sum over its pairs of

$$
u(h-H-Dd),\qquad
D=\left[\sum u(h-H)d^\top\right]\left[\sum u\,dd^\top\right]^{-1}
$$

on the nonredundant columns. The covariance across the two orderings uses the same sky cells. The covariance implementation is checked against direct weight perturbations. In the main sample marginal cumulative distributions of the controlled variable differ by at most 0.00139 and 0.00460. No pair has weight above 0.00009, though some receive 22–24 times their initial relative weight.

| Ordering | ΔB, dex | Δm, dex | ΔY | ΔK |
|---|---:|---:|---:|---:|
| Higher central stellar mass, balanced m | 0.1653 | ≈0 | 0.0190 ± 0.0085 | +0.629 ± 0.215 |
| Higher optical mass, balanced B | ≈0 | 0.0957 | 0.0145 ± 0.0086 | −1.360 ± 0.231 |

The conjunction of positive $Y$ in the first row and negative $K$ in the second **fails** its Holm test, adjusted p = 0.0894. The two columns respond differently to the two orderings, with an adjusted p = 0.0378 for proportionality. This second test searches for a nonzero linear combination $v$ of ordering columns that makes both measured responses zero. With response matrix $A$ minimize $(Av)^\top\widehat{\mathrm{Var}}(Av)^{-1}Av$ over directions. For a rank-one population the minimum is bounded by the statistic in a true null direction, giving a conservative asymptotic two-degree reference. The [search](../src/actx/response_rank.py) brackets the minimum using a quadratic dual evaluated at box vertices. Here the lower bound is 10.71 and the unresolved interval is under $5\times10^{-8}$. Both tests use the same eight-test family across cohorts. No other cohort passes either test.

![Joint thermal and lensing contrasts with exact optical histogram checks](../figures/rank_balance.png)

*Left, geographic covariance ellipses using the 68% and 95% Gaussian two-dimensional reference. Blue and grey use the optical mass ordering. Red and green use the two reciprocal calibrations. Right, spline and increasingly local histogram controls, with one standard error. Red circles order by optical mass. Green squares order by central stellar mass. These estimates share data.*

The negative $m$ contrast has the same sign in all 25 main-sample variants in the [check suite](../results/balance_checks.csv), including polarization-only lensing, restricted CIB-deprojected lensing, added balance in the fitted optical radius or central z-band brightness and a comparison restricted to equal recorded $B$. The positive $B$ contrast in $K$ weakens when central z or W1 brightness is also balanced. The $B$ contrast in $Y$ is $-0.002\pm0.011$ at counts 6–7 and $0.049\pm0.013$ at counts ≥8. With strict source masks it is $-0.011\pm0.018$. The principal robust feature of the calibrated comparison is the **negative long-scale lensing order in optical mass**.

### V2b · Exact marginal balance as a circulation

A finite basis of splines may leave imbalance at specific recorded values. In a sensitivity calculation, give every possible level of the controlled variable its own indicator. Construct a directed graph with an edge from the lower-ranked endpoint's control level to the higher-ranked endpoint's level. Histogram balance requires equal incoming and outgoing weight at every vertex. Any positive edge must have a path back to its source, since a nonnegative finite circulation is a sum of cycles. Cross-component edges are forced to zero. Self-loops remain valid. The optimization on the remaining edges is related to [matrix balancing](https://arxiv.org/abs/2004.02837).

The [implementation](../src/actx/circulation.py) removes a redundant potential per strongly connected component. It optimizes a sparse entropy dual using the weighted graph Laplacian augmented by the redshift equation. A sky-weight perturbation requires a solve with the same Hessian. Fixed-support derivatives agree with selected refits within $3.2\times10^{-9}$ standard errors. Total variation below $7\times10^{-13}$ is attained in all 40 fits.

For $B$ and $m$ order, respectively, balancing overall recorded histograms costs 0.14% and 0.24% of the original comparison weight. It gives ΔK of +0.642 and −1.348. Balancing *within every count × imaging flag × 0.02 redshift bin* costs 11.80% and 9.83%, giving $+0.475\pm0.206$ and $-1.314\pm0.210$. This rules out some simple explanations based on residual marginal imbalance in the recorded control. The balance is across pairs, with little support for some levels. Selection or changes in true properties within a recorded level remain viable. See [estimates](../results/circulation_summary.csv), [support](../results/circulation_support.csv) and [finite differences](../results/circulation_refits.csv).

### V2c · Why the fitted orderings do not decompose the pressure contrast

The contrasts have different weights. A linear model sharing slopes across strata would still impose a closure relation. Let $X$ be the matrix of the two calibrated changes in $(B,m)$, $Y_c$ a response row and $D=Y_cX^{-1}$. Predict the changes in the two simpler redshift-balanced comparisons by multiplying their optical differences by $D$. Include $\delta D=(\delta Y_c-D\delta X)X^{-1}$ in the geographic scores.

For pressure the measured main changes are 0.0546 and 0.0526. Their linear predictions are 0.0370 and 0.0353. The residuals have correlation 0.932. Joint $\chi^2=12.39$ on two components, Holm-eight p = 0.0163. The long-scale lensing test gives 3.42. Adding quadratic terms from a joint within-stratum regression of the same data reduces the pressure statistic to 1.67. A temperature residual in the tSZ-nulled map also deviates nominally, so any inferred curvature is vulnerable to contamination. See [closure tests](../results/optical_closure.csv). These checks were suggested by the earlier results.

A counterexample illustrates why the signs alone do not establish assembly bias. Take independent standard normal variables $H,L,n,b,e$. Let a continuous count score $C=H+L+n$, central mark $B=H+b$, mass score $T=C+0.8B-0.7L+0.8e$, pressure $Y=H$ and projected lensing $K=H+2L$. Holding $C$ fixed induces negative covariance between halo and projected terms. The partial slopes of $K$ on $B,T$ are +0.704 and −0.749 while those of $Y$ are +0.259 and +0.150.

A [discrete example](../src/actx/projection_model.py) uses Poisson counts, positive stellar masses, a separate central, projected interlopers and nonlinear pressure. With the mean field stellar mass above the cut set to 60% of the mean satellite excess above the cut, synthetic $K$ changes from +0.353 without count matching to −0.164 with matching and −0.305 with $B$ additionally balanced. The reverse $B$ ordering gives +0.263. Equalizing field and satellite marks with no subtraction gives $+0.0072\pm0.0105$ in the calibrated $m$ contrast. Local background subtraction can restore the opposite signs. These are constructed, uncalibrated [counterexamples](../results/projection_grid.csv) with artificial units. They show non-identifiability even if each individual true halo contributes positive lensing and pressure.

## V3 · Where the galaxies are missing

[Design](../research/trace_plan.md) · [tests](../results/trace_primary.csv) · [all intervals](../results/trace_fields.csv) · [survey checks](../results/trace_checks.csv)

The comparison uses the entire DESI area passing the random-coverage guard. A WH24 spectroscopic system uses its catalog redshift as $z_s$. A photometric system needs exactly one DESI LRG within 1″ of the adopted center and uses its spectrum. Require $0.48\le z_s\le1.00$ and the same mass and count cuts, with catalog redshift 0.4–1.1. Photometric systems at lower redshifts can enter these galaxy counts without accessing reserved ACT outcomes. Keep catalog z for optical matching.

Use $u=|z_g-z_s|/(1+z_s)$, with $z_g$ the tracer redshift. For each position subtract the survey-weighted count of non-guard randoms scaled by the ratio of total galaxy to reference weights. At 8–30 arcmin we predicted a negative difference in the separated interval $0.01\le u<0.05$ and used a two-sided test near the spectrum, $u<0.01$. The eight tests include each in both populations and both forms of the optical mass ordering.

| Central reference | B balance | Δ weighted LRGs, near | Adjusted p | Δ weighted LRGs, separated | Adjusted p |
|---|---|---:|---:|---:|---:|
| WH24 spectrum | None | −0.155 ± 0.109 | 0.159 | −1.049 ± 0.182 | 7.47×10⁻⁸ |
| WH24 spectrum | Spline | −0.407 ± 0.111 | 0.00093 | −1.434 ± 0.204 | 9.57×10⁻¹¹ |
| DESI match to WH24 photo | None | −0.186 ± 0.106 | 0.157 | −1.434 ± 0.151 | 9.53×10⁻¹⁸ |
| DESI match to WH24 photo | Spline | −0.476 ± 0.123 | 0.00055 | −1.746 ± 0.215 | 1.08×10⁻¹³ |

There are 27,443 supported of 38,131 spectroscopic systems and 43,117 of 60,816 photometric systems in the mass comparisons. The calibrated separated deficits are 2.71% and 2.58% of the respective mean random counts. At 0.2–3 arcmin the near differences are strongly positive. Ordering by $B$ at balanced $m$ gives *positive* separated differences in the outer area. The sign can change with the optical ordering, even within the same integer count.

![Redshift and angular pattern of DESI galaxy counts](../figures/rank_tracers.png)

*Higher minus lower optical mass at balanced central stellar mass. Numbers give the difference as a percentage of the mean scaled random count, including unsupported systems in that reference. Light and dark colors encode geographic t statistics, clipped at ±8. Columns have different widths. At large offsets the survey redshift range cuts off one side for some objects. The primary bands combine several tiles of this plot.*

### Attempts to remove the spectroscopic contrast

- Independent spherical tree and great-circle checks reproduce all 245,760 bins around 1,024 sampled targets within $6.4\times10^{-12}$. Changing the tracer weights, balancing the central reference redshift or retaining close optical and spectroscopic redshift agreement preserves the main negative sign. Balancing the −0.00250 photometric-sample reference redshift offset gives $-1.735\pm0.217$.
- Subtract 30–60′ counts scaled by area, then remove the same normalized contrast in the remote $u\ge0.08$ interval. The remaining differences are $-1.97\pm0.36$ and $-1.70\pm0.29$ percentage points. Under stricter coverage the latter becomes $-0.85\pm0.46$. See [compensation](../results/trace_local.csv).
- **Optical partners within a degree weaken the effect.** For these pairs the calibrated changes are $-0.27\pm0.31$ and $-0.44\pm0.42$ compared with $-1.67\pm0.24$ and $-1.95\pm0.23$ beyond 1°. Angular × spectral window overlaps average 30% and 18% in the close subset. Optical mass gaps change little. Overlap and reduced tracer variance provide only partial explanations under a proportional model. Shifting the origin of one-degree matching regions substantially changes estimates. The [distance](../results/trace_distance.csv) and [block](../results/trace_blocks.csv) checks leave real coherent structure and local calibration or selection as live possibilities.

## V4 · Which angular scales contribute?

[Design](../research/scale_plan.md) · [12 tests](../results/scale_primary.csv) · [profiles](../results/scale_profiles.csv) · [source injections](../results/scale_inject.csv)

Resolve the convergence band into five overlapping cosine windows with corner multipoles (40,100,150,230), (150,230,350,600), (350,600,800,1000), (800,1000,1300,1500), (1300,1500,1900,2300). The first two sum to the original long window. The last two sum to the short window in the following test. Here a nominally centered unresolved source has response $\sum_L(2L+1)W_L B_L/(4\pi)$, using Gaussian beam $B_L$. Test for a negative contrast in $10^3(\kappa_{\rm long}-0.0651873\,\kappa_{\rm short})$, both with and without $B$ balance. In native y take the middle aperture, $10^6(G_{1.5'}-G_{3'})y$, minus 0.3021504 times $Y$. Test for a positive contrast without $B$ balance. Pool all three tests in four cohorts for Holm adjustment.

![Pressure and convergence as functions of angular radius](../figures/rank_scales.png)

*Main cohort. Annular averages use native pressure pixels or integrated Legendre windows in convergence. Bars are individual geographic errors. Centers are staggered within annuli. The long band imposes smoothness, strong correlation between annuli and possible ringing. It cannot directly resolve a cluster profile.*

In the main cohort the ordinary mass comparison gives $-0.976\pm0.203$ for the lensing test (adjusted p = 0.000013) and $+0.00773\pm0.00197$ for the thermal test (0.00054). With $B$ balance the lensing residual is $-1.276\pm0.243$. All three pass for lower-z photo, both lensing tests pass for lower-z spec and none passes for the highest-z cohort. In the main comparison the full convergence band remains negative at 4–8, 12–18 and 18–24′ under a 95% simultaneous score envelope over 13 annuli. The thermal residual weakens with strict point masks ($t=1.22$). A point with another shape or location may remain.

The main ratio of the two compensated pressure contrasts is 0.449 with [Fieller interval](../results/scale_ratio.csv) [0.382, 0.523]. Subpixel injections on the actual pixel geometry give at most 0.306 for nominal unresolved sources, including pixel averaging. A Gaussian broadening with dispersion 1.06′ [0.72, 1.47] or a fixed displacement of 1.12′ gives the central value. These are illustrative degeneracies. An effective harmonic truncation at 6000 would give 0.386. Broadening the convergence point model by 3′ or 6′ dispersion gives $t=-3.92$ and $-0.60$. This check constrains the centered instrumental response under stated assumptions.

### Is a geographic error estimate meaningful for such smooth fields?

Use the [exact signed weights](../src/actx/scale_cov.py) to express the mean and all geographic scores as a linear transformation of harmonic sums, including the derivative of the optical tilt. For an isotropic Gaussian input sky with spectrum $C_L$, the covariance is a Gram matrix of these windows weighted by $C_L$, mode multiplicity and the squared filter. Also test one spatially varying amplitude. Vary the spectrum from the release noise approximation to added signal, severe red noise, low-band power only and independent noise. Methods use the actual mask selection of the optical system positions and keep those fixed.

Write the resulting vector $(\widehat H,s_1,\ldots,s_G)=AZ$ for independent standard normals $Z$. The event $|t|>c$ is positivity of a quadratic form with matrix

$$A^\top{\rm diag}(1,-c^2G/(G-1),\dots,-c^2G/(G-1))A.$$

It has at most one positive eigenvalue. Divide the magnitudes of the negative eigenvalues by that positive eigenvalue to get $\eta_j$. Condition on all negative directions, then integrate the two-sided normal tail using [Craig's formula](https://www.ece.ualberta.ca/~chintha/resources/papers/1999/803580.pdf). The resulting model size is

$$
\frac{2}{\pi}\int_0^{\pi/2}\prod_j(1+\eta_j/\sin^2\theta)^{-1/2}\,d\theta .
$$

Checks include direct small-sample Legendre sums, known Student t distributions, Monte Carlo skies and CPU/GPU cross-checks. At nominal two-sided 5%, [exact model rejection rates](../results/scale_marginal.csv) span 4.71–5.29% across 72 cases. At nominal 1% they span 0.91–1.11%. Main predicted standard errors in $K$ are 0.180 for the forecast-noise model and 0.199 with added red power, compared with 0.195 empirically. This tests covariance for artificial skies independent of selection. Correlated catalog selection, non-Gaussian fields and reconstruction systematics require other checks.

## V5 · Can the spectroscopic sky predict the ACT ordering?

[Prediction plan](../research/tomography_plan.md) · [held-out tests](../results/tomo_primary.csv) · [prediction skill](../results/tomo_risk.csv) · [controls](../results/tomo_checks.csv)

Linear combinations of tracers are standard in [delensing](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.96.123511) and [ACT cross-correlation with LRGs](https://arxiv.org/abs/2407.04606) is established. Here the question is whether an empirical transfer from redshift slices to a filtered ACT sky measurement predicts the *conditional contrast* in a different part of the sky.

For redshift slice $b$ of width 0.1 from 0.4 to 1.1, form a spherical point field of weighted data minus randoms. Normalize each part by its own total weight in that slice and scale by the survey solid angle. Compute harmonics at the observed positions, then apply the same long-band filter and beam as in $K$. This yields seven masked tracer maps $X_b$. We avoid dividing by a noisy angular mask. This keeps boundary effects in the observable.

Use 23,163 HEALPix pixel centers (NSIDE 256) passing both coverage cuts to fit an ordinary least squares regression, subtracting the mean of each column and response in each 6° cell. For a target in a given cell use the fit that excluded its full 30° right ascension sector and a further 12° buffer on each side, defined by cell centers. Optical ranking and microwave pressure never enter the training features. The prediction for each position is $\widehat K_i=\sum_b X_{ib}\widehat\beta_b^{(-s_i)}$. A common offset cancels in each matched cell. Smoothing and sky correlations can cross the split.

Compute the high-minus-low $m$ contrast at balanced $B$. Include both the matching derivative and the change of every fitted slope induced by perturbing one sky cell. Writing $A_s,b_s$ for the normal equations of a held-out sector and $A_g,b_g$ for contributions of a training cell, the slope perturbation is $A_s^{-1}(b_g-A_g\widehat\beta_s)$ if the cell is included. Sum both effects in the same geographic score. [Direct refits](../results/tomo_derivatives.csv) check the implementation.

The within-cell squared error at uniform directions improves by $2.52\pm0.45$ percent relative to prediction by cell means, and by $2.14\pm0.57$ and $2.46\pm0.50$ percent at individual photo and spec targets. The predictor leaves most of the field variance unexplained. A mean over many signed comparisons can nevertheless have a measurable prediction.

| ACT coverage and DESI targets | Input N systems | Predicted ΔK | Observed ΔK | Paired residual | Adjusted p, prediction | Adjusted p, residual |
|---|---:|---:|---:|---:|---:|---:|
| V1 main photo within DESI | 33,125 | −0.548 ± 0.133 | −0.522 ± 0.711 | +0.026 ± 0.720 | 0.00013 | 0.971 |
| WH24 spec 0.4–1.10, ACT lensing mask | 24,024 | −0.699 ± 0.189 | −2.558 ± 0.961 | −1.860 ± 0.922 | 0.00048 | 0.092 |

Test negative predicted contrasts and two-sided residuals with Holm over four tests. The weak observed photo contrast leaves an unbounded ratio confidence set. The spec residual is large, and a restricted CIB-cleaned version gives $t=-2.79$. Failure to reject the two planned residual tests does not establish adequacy of this linear tracer model.

![ACT comparison and decomposition of the predicted contrast](../figures/rank_forecast.png)

*Blue denotes the photometric group, red the spectroscopic group. Left, overlap targets with actual ACT measurements. Middle and right, prediction alone over the larger DESI footprint with a central spectral reference. Contributions in either panel sum to its respective total. The final angular remainder has no redshift split.*

### V5b · Angular and redshift decomposition

The impulse response to a tracer at angle $\theta$ is the Legendre sum of the filter times beam times $(2L+1)/(4\pi)$. It changes sign near 27′ and 53′. Use a 65,537-point grid in squared chord separation, verify the interpolation against exact sums, accumulate weighted contributions out to 60′ and obtain the remainder by subtraction from the harmonic result. Retain the common training slopes, their derivatives and full covariance. This is a decomposition of a signed estimator. No assumption of positive contributions is justified.

The next table uses **all DESI coverage** with a spectral reference at 0.48–1.00, including positions outside the ACT evaluation mask. Photometric systems here require catalog z above 0.70 and a central match. Training remains on the ACT overlap. Each row gives an alternative contribution in units of $K$.

| Component | Photo, 40,933 | Spec, 38,131 |
|---|---:|---:|
| Whole prediction | −0.690 ± 0.153 | −0.825 ± 0.180 |
| Within 3′ | +0.223 ± 0.033 | +0.201 ± 0.036 |
| 8–30′ | −0.764 ± 0.128 | −0.801 ± 0.135 |
| Within 60′ and u < 0.01 | +0.026 ± 0.043 | +0.038 ± 0.037 |
| Within 60′ and 0.01 ≤ u < 0.05 | −0.607 ± 0.092 | −0.535 ± 0.087 |
| Last row divided by prediction, 95% Fieller set | 0.88 [0.66, 1.32] | 0.65 [0.49, 0.95] |

The small near-redshift result masks cancellation between the center and larger radii. The ratios quantify one interval's contribution to the signed *forecast* and can exceed unity. They cannot identify fractions of measured convergence, foreground matter, or cluster members. The separated bin also spans four times the redshift width of the near bin. See [all terms](../results/tomo_parts.csv) and [ratio inference](../results/tomo_ratios.csv).

### V5c · Falsification

Predictions stay negative in both populations with polarization-only, temperature-only and CIB-cleaned lensing, separate tracer halves, alternate tracer weights, higher coverage and a larger training buffer. Curl, frequency and split differences show no convincing predictions. A split-tracer covariance removing naive self-pair noise deepens the two predictions to −0.941 and −1.191 but lowers the calibration gain to 0.42%. These differences across methods preclude treating one version as an exact matter calibration.

[Longitude shifts](../results/tomo_shifts.csv) keeping the original comparison weights give central minus mean displaced predictions of $-0.611\pm0.141$ and $-0.631\pm0.191$, averaging eight shifts of at least 2°. After rematching on displaced coverage no predicted $|t|$ at one degree or more exceeds 1.7. These are correlated, partly overlapping tests. Some large shifts can approach the training area. [Reblocking to 24°](../results/tomo_blocks.csv) gives prediction errors 0.100 and 0.247. None of these checks removes selection from the original optical positions.

## V6 · A failed test of the redshift origin

[Protocol](../research/shifted_z_plan.md) · [planned tests](../results/zframe_primary.csv) · [sensitivities](../results/zframe_checks.csv) · [relative amplitudes](../results/zframe_ratio.csv)

If the separated deficit follows a displaced photometric window, it might be stronger in the direction of each catalog redshift error. For a photometric system with a unique central spectrum define

$$e=\ln[(1+z_{\rm WH})/(1+z_s)],\qquad v=\ln[(1+z_g)/(1+z_s)].$$

Require $0.51\le z_s\le0.95$ and $0.01\le |e|<0.04$. Within $0.015\le|v|<0.065$ divide background-subtracted counts on each side by the nominal expectation from the angular area and the weighted redshift distribution of the non-guard randoms. For densities $G_\pm$, form $\mathrm{sign}(e)(G_+-G_-)$ and $(G_++G_-)/2$. The first quantity measures the excess toward the reported redshift. In each V2 comparison match the sign of $e$ exactly and additionally balance $e,|e|,e^2,e|e|,e(z_{\rm WH}-0.7)$.

There are 26,956 candidates, 11,451 contributing endpoints and 10,136 pairs across 199 blocks. Positive $e$ carries 77% of weight. At 3–8′ and 8–30′ the oriented differences are $-0.0361\pm0.0292$ and $-0.0181\pm0.0119$. **Both adjusted one-sided p = 0.131.** The respective even differences are $-0.0397\pm0.0156$ and $-0.0180\pm0.0056$. Ratios of odd to even have wide 95% intervals [−0.66, 4.83] and [−0.32, 3.50]. The two imaging groups disagree in sign at 3–8′.

![Origin checks and survey controls for the oriented redshift difference](../figures/rank_direction.png)

*Circles are differences in background-subtracted density. Hollow squares give differences from the scaled randoms alone. The spectroscopic placebo always puts positive v behind the system. In the last two rows both reference redshifts lie in [0.51, 0.93]. The final row translates the origin to the reported redshift while retaining the orientation defined from the spectrum.*

The [two-frame profiles](../results/zframe_profiles.csv) recover the central overdensity as expected. With the origin at WH24 z it lies toward the spectrum. No single odd profile bin in the two outer target rings survives adjustment. These measurements do not identify the center of the selection window or the mechanism generating the deficit.

## Reproduction and open questions

After generating the earlier intermediates, the stages exact_count, balance, tracers, scales, tomography, zframe and plots in the [offline driver](../scripts/reproduce.sh) reproduce these tests. [Reproduction notes](../research/reproducibility.md) record the CPU reruns. The [chronology](../research/log.md) retains failed checks, adaptive choices, control indications and model dependence.

A next test should discriminate a true change in the distribution of matter from projected structures entering the optical count or local background estimate. Priorities are an external tracer selected differently from DESI LRGs, an empirically measured angular response to background structure and independent checks of the thermal side. Until such tests the strongest conclusion concerns the joint ordering of selected systems in public maps.

**Subsequent work.** The [Planck follow-up](planck.md) measures the ordering on a separate footprint, checks differences on the same targets and evaluates transfer of the V5 forecast.
