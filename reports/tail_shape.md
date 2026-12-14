# Matched ACT y and convergence change at different completeness weights

14 December 2026 · Z136 · [Design](../research/tail_shape_plan.md) e9faee1 · [Data](../src/actx/tail_shape_sums.py) 1419f07 · [Shape test](../src/actx/tail_rank.py) 510522f · [Inference](../src/actx/tail_shape.py) 5097676

**The two changes in mean y from completeness weights C=1 to 2 and 2 to 3 are +9.22 and +78.19 in units of $10^{-9}$. At exactly the same galaxies the corresponding ACT lensing changes are +3.04 and +0.38 in units of $10^{-3}$ in convergence.** A test allowing any constant ratio between the two response vectors gives a conservative asymptotic p bound of 0.00036. A stricter bootstrap diagnostic gives 0.0032. The difference depends on region, map and aperture. We cannot attribute it uniquely to the thermodynamics of the gas. Both observables are filtered, at very different angular scales.

![Common strata sorted by completeness with a large late y increment and an early lensing increment, confidence ellipses and test of a single line](../figures/tail_shape.png)

[Vector figure](../figures/tail_shape.pdf) · [Code](../src/actx/tail_shape_figures.py) 9ac41ee. Panels a and b use 1.96 deletion errors. Controls in b are the mean of displaced ACT MV convergence. Panel c divides each pair of increments by the scale in its label, preserving direction. The marginal 95% ellipses are for visualization. Panel d uses the full four-dimensional covariance and shows every possible line orientation once, with endpoints identified.

## A common sky test following a failed prediction

At [northern LRGs outside the ACT footprint](tail_lensing.md), the predicted positive second difference from ACT y was absent in Planck convergence. To eliminate a change of galaxies as a necessary explanation, take the original LRG [sample A](radio_completeness.md#holding-local-counts-fixed) and require the [ACT DR6 v1 lensing mask](https://lambda.gsfc.nasa.gov/product/act/actadv_dr6_lensing_maps_info.html) above 0.99 at a center and at least four of ten comparison positions. Use ±18′, 24′, 36′, 48′ and 60′ divided by cosine of declination in RA. Denote by K the central filtered convergence minus the mean at available controls. Use a half-cosine rise in multipole from 100 to 200 and a fall from 600 to 800. F is the original native compensated y at 2.1′, using a disk and an equal-area annulus around the galaxy. There is no NVSS veto.

For each surviving galaxy preserve its original initial mass, the ratio of the Z131 group mass to its initial count. Recompute local strata h and their observed distribution of C within the new footprint. As [previously](radio_tail.md#a-change-in-slope-on-fixed-support), use strata with all of C=1,2,3 and average their three means with the same weights, the initial per-galaxy mass times the harmonic mean of counts at these three values. Positions of larger C can enter a direct weight shift but have no role in these three class means.

[Support](../results/tail_shape_support.csv). Of 968,105 A galaxies, 575,662 pass the ACT lensing requirement. There are 9,657 common strata with 230,844, 69,155 and 26,295 galaxies at weights 1, 2 and 3. They span 164 contributing spatial cells and 116.3 effective cells. Requiring both ACT and Planck masks for centers and each available control retains 539,898 galaxies in all, with 9,332 common strata.

## Data

|Field|1 to 2, simultaneous 95%|2 to 3, simultaneous 95%|Second less first, simultaneous 95%|
|---|---:|---:|---:|
|y at 2.1′|9.22 [−14.26, 32.71]|78.19 [44.96, 111.42]|68.96 [20.34, 117.59]|
|ACT MV convergence|3.042 [1.662, 4.421]|0.381 [−1.682, 2.444]|−2.661 [−5.502, 0.181]|

[Tests](../results/tail_shape_tests.csv). Intervals jointly cover the six primary contrasts under geographic resampling. The three y means are 4.77, 13.99 and 92.18. The three K means are −1.523, 1.518 and 1.899. Both **overall** local shifts at all eligible A positions are positive, +10.86 ± 0.96 and +0.588 ± 0.080. A positive net change in each cannot establish that the relation to C has a common shape.

## Testing proportionality without a denominator

Define $a=(F_2-F_1,F_3-F_2)$ and $b=(K_2-K_1,K_3-K_2)$. If they are collinear, there exists an angle $\theta$ for which both population projections onto $v=(-\sin\theta,\cos\theta)$ vanish. Let $P$ have two rows $(v^\top,0,0)$ and $(0,0,v^\top)$, $x=(a^\top,b^\top)^\top$ and S its estimated covariance. Use
$$
Q(\theta)=(Px)^\top(PSP^\top)^{-1}Px, \qquad Q_*=\min_\theta Q(\theta).
$$
For any true common direction, $Q_*$ cannot exceed Q at that direction. With a joint central limit approximation and consistent S, the chi-square tail with two degrees of freedom at $Q_*$ is therefore an asymptotic upper bound on the null tail. This [projection argument](https://jeanmariedufour.github.io/Dufour_Taamouti_2005_Econometrica_Projections.pdf) tolerates poorly determined directions and a zero response in either field. The cost is reduced power. No positive sign, offset, or absolute calibration is fixed. An additive constant for each field cancels in the changes.

Using normals $(1,t)$ and $(t,1)$ for $|t|\le1$, Q is a quartic divided by a positive quartic in each chart. The numerator of its derivative has degree at most six. Check all admissible stationary points and both joins, with an independent angle scan and numerical minimization. Invert the quartic inequality for the [accepted angles](../results/tail_shape_sets.csv). For the primary comparison the set is empty at 95%. The [profile](../results/tail_shape_profile.csv) has $Q_*=15.87$ at 54.90°, above the threshold 5.99. Omitting any single cell and retaining the original covariance gives minima from 13.16 to 17.61.

For an additional check, take the empirical 95th percentile of $(x^*-x)^\top S^{-1}(x^*-x)$ from the same spatial bootstrap. For a fixed S this full quadratic form bounds every projected quadratic form on the same displacement. The critical value is 9.51. Of 19,999 draws, 63 reach or exceed 15.87, giving 0.0032 with a plus-one adjustment. This is a conservative bootstrap diagnostic under the working resampling model. It is subject to sample covariance error, finite block count and Monte Carlo variation.

## Precision and failure modes

[Grid and product comparisons](../results/tail_shape_rank.csv) · [Coverage](../results/tail_shape_coverage.csv). Resample 108 and 130 original sky cells independently within their two RA regions and retain empty cells, keeping all four components paired. Larger grids merge cells using their centres. Recompute the common denominator on every draw. The projected bound across seven grids ranges from 0.00036 to 0.0052 for the ACT masked data. The bootstrap check ranges from 0.0032 to 0.04975. The last value is too close to 0.05 to classify precisely with this many draws.

|Secondary change from the primary comparison|Minimum Q|Projected p bound|Four-dimensional bootstrap|
|---|---:|---:|---:|
|Aperture 1.2′|2.45|0.294|0.653|
|Aperture 2.4′|14.26|0.0008|0.0075|
|Single CIB constraint|12.70|0.0017|0.0135|
|CIB plus two derivatives|5.23|0.073|0.263|
|Temperature-only convergence|11.20|0.0037|0.024|
|Polarization-only convergence|17.08|0.0002|0.0019|
|Convergence to multipole 600|10.61|0.0050|0.033|
|Convergence to multipole 1,500|11.45|0.0033|0.022|
|ACT MV on joint mask|14.58|0.00068|0.0066|
|Planck MV on joint mask|9.23|0.0099|0.0575|
|ACT MV versus Planck MV on joint mask|0.53|0.768|0.971|

The y products have different [angular support](act_filter_band.md#what-angular-scales-are-present). A change after imposing spectral constraints cannot by itself identify foreground leakage. The [ACT lensing archive](https://lambda.gsfc.nasa.gov/product/act/actadv_dr6_lensing_maps_info.html) cautions about transfer calibration and mode reliability. We use filtered real-space values and no inferred mass or corrected cross power. The curl, frequency-difference and displaced-control fields show little evidence against proportionality to y. Weak signals in such checks can accommodate many directions. The direct shift on curl is +0.006 ± 0.057 and the frequency-difference shift −0.024 ± 0.035. These null statistics do not exclude leakage common to the lensing estimators.

[Regional estimates](../results/tail_shape_effects.csv). The two increments on outer RA are +2.62 and +92.03 in y and +3.735 and −0.404 in K. In middle RA they are +25.12 and +44.85 in y and +1.371 and +2.272 in K. A proportional response could hold in one region even if it fails in the other. The pooling weights can also combine two proportional relations with different amplitudes into a nonproportional one. The reported primary test addresses the combined sample. The regional findings and the other map comparisons use the same data and are secondary.

## Checks

[Simulation](../src/actx/tail_shape_simulation.py) · [Rates](../results/tail_shape_simulation.csv). Draw 20,000 Gaussian experiments for each setting. The within-field correlation of adjacent increments is −0.48, the cross-field factor +0.4, with unit marginal variance. Use the true covariance or an independent Wishart estimate with 234 or 20 degrees of freedom. For a computational upper bound on rejections minimize on a 0.5° grid including the generating orientation under the null. The maximum observed false rejection rate across the five proportional cases and three covariance settings is 2.39%. For the alternative (1,3) versus (2,0) rejection rates are 19.8–21.4%. For (1,6) versus (4,0) they are 91.8–93.0%. These are checks of the geometry and illustrative power under a Gaussian model. They do not simulate lensing reconstruction systematics, map correlations or survey selection.

The [map code](../src/actx/tail_shape_sums.py) streams the verified ACT archive in memory and uses existing Planck coefficients. A normalized associated-Legendre recurrence checks ten samples per field against the high-precision synthesis at [120 entries](../results/tail_shape_audit.csv), maximum absolute disagreement below $6.7\times10^{-13}$. The y reductions agree with Z134 on the original positions before lensing selections. [Map tests](../tests/test_tail_shape_sums.py), [projection and simulation tests](../tests/test_tail_shape_simulation.py) and [covariance tests](../tests/test_tail_shape.py) include poles, empty directions, weak signals, field rescaling and the singular value solution for independent equal errors. A selected hypothesis tested after many experiments on this sky has no project-wide false alarm calibration.

## Reproduction

Begin with the [Z134](radio_tail.md#reproduction) and [Z135](tail_lensing.md#reproduction) inputs and the [active host interlocks](../research/storage.md) in the project Conda environment.

~~~bash
python -I -S -B scripts/guarded.py --reserve-mib 256 -- bash scripts/reproduce.sh \
    tail_shape_sums tail_shape_simulation tail_shape tail_shape_figures
python -I -S -B scripts/guarded.py --reserve-mib 256 -- python -m actx.tail_shape_sums --rebuild
~~~

CSV units are dimensionless convergence, $10^{-6}$ in y and µK for temperature. The summary holds the paired denominators and numerators by cell, with rounding to eight decimals on the summed lensing numerators only.

All 11 outputs were byte-identical on replay. All matched summaries reproduced under a fresh in-memory synthesis. The offline suite passed 1,711 tests.
