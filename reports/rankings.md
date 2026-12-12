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
