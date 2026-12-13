# Does galaxy temperature follow the strength of a signed velocity estimate?

**Z18 · Exploratory analysis of ACT DR6.02 and DESI DR1 · 13 December 2026**

A simple foreground model in [Z17](velocity_shape.md) mimics the velocity-weighted profile by giving galaxies with opposite estimated directions different mean microwave signals. It makes a testable prediction. Within a direction and an observing stratum, changing the strength of the velocity proxy should have no effect. The ACT blackbody temperature at 1.5′ disagrees with that prediction on luminous red galaxies (LRGs). After matching the two signs in proxy magnitude, the response is **34.8 ± 10.6 nK per proxy unit**. It exceeds the response measured on displaced sky. On allowing the tested survey, redshift and neighbor trends at the galaxy level, we obtain **31.8 ± 11.1 nK**.

The temperature map with a thermal Sunyaev–Zel'dovich (SZ) constraint is inconclusive. A contaminant proportional to the signed proxy would survive all our adjustments. These are conditional tests on extensively explored data. The results do not isolate the kinematic SZ effect (kSZ), measure the gas fraction or establish a new physical discovery.

![Relative information and ACT slope in seven nested or alternative designs](../figures/magnitude_precision.png)

*Two ways of removing the same linear nuisance terms on the same galaxies. The individual-galaxy fit can use redshift and neighbor differences within each matched bin. Information on the left is the inverse variance for independent, equal-noise aperture measurements, relative to the initial bin match. Bars on the right use individual 95% t intervals from the real sky, grouped into 216 regions. All rows share data. [Vector figure](../figures/magnitude_precision.pdf).*

## A conditional prediction and its test

The [Z1 construction](../research/velocity_plan.md) uses a weighted, antisymmetric sum of the galaxy density surrounding each object to form a signed line-of-sight motion proxy q. An excess of nearer neighbors favors positive q. The primary filter combines 12, 24 and 48 $h^{-1}$ Mpc scales and removes angular and radial gradients on the selected pair graphs. It also removes local radial bin, angular gradient and survey-class means. The normalization is unit RMS in each approximately 6° area. We do not convert q to km/s. A unit is a change of one in this normalized proxy.

At each galaxy we take the disk mean less the equal-area annulus mean in the [ACT+Planck component maps](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html). B is the ordinary blackbody temperature, T the blackbody temperature with a thermal SZ constraint. They share microwave observations. The original selection requires the full 9.5′ footprint and 3.7′ source clearance. The strict check requires 9.5′ source clearance, especially relevant to the larger apertures. All temperature tables are in μK. The text gives nK per q unit unless otherwise indicated, with one standard error after ±.

The [Z18 protocol](../research/velocity_magnitude_plan.md) sets the four directional tests. There are 1,137,671 positive-weight LRGs at $0.4<z<1.1$. Drop one exact zero q. Define a stratum h by sky area, redshift bin of width 0.1, capped tile multiplicity, imaging region and a flag for assignment fraction ≥0.9. Split by absolute q in bins k of width 0.2. Retain bins with both signs. In a bin let $m_+,m_-$ be the counts, X half the difference in mean q (positive minus negative), and D half the difference in mean temperature. Use

$$
H_{hk}=\frac{4m_+m_-}{m_++m_-},\qquad
U_{hk}=X_{hk}-\frac{\sum_j H_{hj}X_{hj}}{\sum_j H_{hj}},\qquad
\hat\beta=\frac{\sum_{hk}H_{hk} U_{hk}D_{hk}}{\sum_{hk}H_{hk}U_{hk}^2}.
$$

The slope has unit response to a linear q term. It removes any additive constant per stratum and sign, and any common brightness function of stratum and magnitude bin. 1,099,208 galaxies have an opposite-sign match and 1,097,247 contribute to a slope across 5,560 strata. Squared weight is equivalent to 326,063 original unit-noise observations, 28.66% of the unadjusted q sum of squares. The largest region carries 1.48% of this information and the inverse concentration gives 135 effective regions. Galaxies with $|q|\ge2.5$ carry 18.4%.

| LRG endpoint | Estimate ± SE | One-sided p | Holm p |
|---|---:|---:|---:|
| B at 1.5′ | 34.84 ± 10.62 | 0.00060 | 0.00240 |
| B at 2.1′ | 25.77 ± 13.44 | 0.0282 | 0.0847 |
| T at 1.5′ | 30.71 ± 26.01 | 0.1195 | 0.2391 |
| T at 2.1′ | 3.58 ± 25.94 | 0.4452 | 0.4452 |

B minus T is 4.13 ± 23.17 at 1.5′ and 22.19 ± 22.39 at 2.1′. Neither passes a separate two-sided Holm correction. A common response of two noisy, correlated maps is weak evidence about spectral purity. The 1.5′ slope in the minimum-variance Compton map is −8.86 ± 2.99 in $10^{-9}y$ per q unit. A negative value can arise through blackbody response of that estimate. See the [Z2 transfer work](../research/ilc_transfer_plan.md) and [component separation paper](https://arxiv.org/html/2307.01258).

At 1.5′, original B gives 40.38 ± 6.12. Matching changes it by −5.54 ± 9.08. Projecting only sign in each h gives 36.37 ± 9.64. The average fitted sign intercept of the half-difference is 3.89 ± 9.71. Deleting each region changes the matched result to between 32.33 and 36.98. Varying magnitude bin widths to 0.1 and 0.4 gives 38.29 ± 11.22 and 33.41 ± 10.45. Dropping $|q|\ge2.5$ or $|q|\ge2$ gives 33.76 ± 11.81 and 29.39 ± 13.78. Finer redshift bins give 35.10 ± 11.73. Strict clearance gives 35.56 ± 12.39.

The low (0.40–0.70) and high (0.75–1.10) redshift intervals give 10.85 ± 18.46 and 52.61 ± 14.86. Their paired difference is 41.75 ± 23.88. A redshift trend is unresolved. The [other tracers](../results/velocity_magnitude_values.csv) give −1.71 ± 8.59 for DESI emission-line galaxies and 7.34 ± 19.39 for BOSS CMASS. They provide no confirmation of the LRG signal.

## Does the correlation follow galaxy positions?

![Matched compensated aperture profiles and the 32 displaced sky controls](../figures/magnitude_location.png)

*Left, individual 95% regional intervals with correlated apertures. Right, the central result, near and far aggregate controls and every displaced B measurement at 1.5′. East and west describe changes in right ascension (RA). The angular distance also depends on declination. [Vector figure](../figures/magnitude_location.pdf).*

For each [displacement](../research/magnitude_controls_plan.md), repeat all matching on valid center and displaced positions. The aggregates use a galaxy's average across its available near offsets (18–60′ in RA, at least 4 of 10) or far offsets (90–1800′, at least 6 of 22). Rematch on this overlap. Footprint and clearance apply to both. We verified agreement of the unshifted reference with both original temperature maps and two Compton products. An independent fit with explicit stratum intercepts matched the weighting formula on selected real regions.

| B comparison | Center | Displaced | Paired excess | Holm p |
|---|---:|---:|---:|---:|
| 1.5′ near | 35.23 | −4.25 ± 3.47 | 39.48 ± 11.26 | 0.00221 |
| 1.5′ far | 34.85 | 1.57 ± 2.67 | 33.28 ± 10.59 | 0.00666 |
| 2.1′ near | 25.89 | −8.58 ± 4.14 | 34.47 ± 14.05 | 0.0448 |
| 2.1′ far | 25.96 | 0.40 ± 3.38 | 25.56 ± 13.63 | 0.155 |

The one-sided family also includes the four [T contrasts](../results/magnitude_shift_profiles.csv), all adjusted p ≥ 0.658. A negative near control contributes to the apparent 2.1′ success. The 32 aggregate controls across two masks, four maps and two radii give minimum two-sided adjusted p = 0.141. For the 512 single-offset tests, the maximum |t| was 3.006, a 2.1′ CIB-deprojected Compton result at −48′. With 65,535 common random signs applied to centered area influences the approximate family p was 0.566 and the 95% threshold 3.751. These are tests of extended patterns. Selection and foregrounds associated with actual galaxies can also be localized.

## Why individual galaxies change the inference

The Z18 weights can still respond to redshift and observing conditions. For example, the matched slope of z itself is +0.000453 ± 0.000081, about 0.0027 of its population standard deviation. A globally linear brightness trend of about +77 μK per unit z would be needed to produce the central B response from this term alone. More concerning are local trends and interactions. The largest [optical imbalance](../results/magnitude_selection_marks.csv) out of 58 marks has t = 41.45. It is the **sign times the number of LRG neighbors** at 10–20′ and radial velocity differences of 750–1500 km/s, measured using $c|\Delta\log(1+z)|$. That interaction primarily measures the dependence of absolute proxy size on environment. This is unsurprising for a proxy made from neighbors. It illustrates how an environment-dependent sign asymmetry can enter even after matching.

We used two fits which take the same list of nuisances. Their [definitions](../research/magnitude_selection_plan.md) include linear redshift terms per h and sign, a local common linear trend in absolute q, and sign-specific gradients, survey weights, assignment, masks and neighbors per sky region. The neighbor basis measures projection, proximity and two radial windows in four annuli. All choices following the initial result are exploratory. Partial regression can change the estimand if the response varies with these properties.

1. In [the bin fit](../src/actx/magnitude_project.py), apply the signed bin half-difference to q and every nuisance column. Weight by $\sqrt H$, project out stratum intercepts and regress the transformed q on the transformed nuisance columns. Form aperture slopes using this residual. Any two galaxies with the same h, k and sign receive equal weights.
2. In [the galaxy fit](../src/actx/magnitude_galaxy.py), also allow weights with zero sums separately in each h, k and sign. This last space is orthogonal to the bin weights. The union of their two bases spans every allowed weight on matched support. Indeed, splitting weights into their bin-sign means and deviations leaves opposite bin masses for the means, and the constraints make those masses sum to zero across bins in each h. These are exactly the allowed bin contrasts. Let F project onto the resulting full space, X contain the added nuisances and r be the residual from projecting Fq on FX. The slope is $r^\top T/(r^\top r)$ for any aperture outcome T. It has minimum variance among linear weights annihilating the same columns with unit q response under independent, equal noise. This follows from Cauchy–Schwarz since every such weight must have dot product one with r. See [related work on regression weights](https://arxiv.org/abs/2104.06581).

For the same nuisance set let b be the unnormalized bin solution. Then $b^\top r=b^\top b$ and $r-b$ is the additional orthogonal information in galaxy space. It contains both galaxy deviations and a change in bin means. We checked this identity, the full nuisance removal and an injected linear signal in every area. Simple direct dummy regressions confirmed the projector in synthetic data. Orthogonality of weights does not make the measured components independent on clustered sky.

| Added columns | Bin information | Galaxy information | Bin B at 1.5′ | Galaxy B at 1.5′ |
|---|---:|---:|---:|---:|
| None | 100% | 101.0% | 34.84 ± 10.62 | 35.81 ± 10.68 |
| Redshift | 54.4% | 97.3% | 15.45 ± 13.79 | 33.69 ± 10.80 |
| Redshift and magnitude | 49.0% | 96.9% | 13.11 ± 14.37 | 34.01 ± 10.72 |
| All | 13.8% | 89.3% | 13.47 ± 28.15 | 31.79 ± 11.05 |

The redshift-only bin fit fell by 19.39 ± 10.16 from its baseline. Its individual counterpart fell by 2.12 ± 2.13. The [two galaxy-change tests](../research/magnitude_galaxy_plan.md) give Holm p = 0.642 for redshift and for all columns (−4.02 ± 4.28). The information predictions of >90% and >65% both succeeded. Comparing the two fitted *levels* on each nuisance set, bin minus galaxy gives −18.24 ± 9.75 for redshift and −18.33 ± 26.57 for all. The precision has clearly improved. The attenuation in the restricted fit is inconclusive.

With all columns the 1.5′ B slope is 32.53 ± 13.50 with stricter source clearance, or 31.79 ± 10.27 on the main mask with 18° errors. Several outcomes move in an unfavorable direction. The main T slope at 1.5′ changes by −21.77 ± 9.53 to 4.82 ± 26.26, with B minus T now 26.98 ± 23.89. At 2.1′ B gives 15.97 ± 13.94 and T −21.77 ± 26.17. These shifts were inspected among many correlated diagnostics. There is no independent spectral confirmation.

## How much residual smooth contamination could matter?

For any normalized weight a with zero sum within h, sort $x=|q|$ inside h. Let A denote cumulative weights through index j. Summation by parts gives the exact worst-case bias from an additive, common $L$-Lipschitz function of x per stratum,

$$L\sum_{hj}|A_{hj}|(x_{h,j+1}-x_{hj}).$$

Slopes of $-L\,\mathrm{sign}(A_{hj})$ attain it. We tested this construction including ties. The same argument on redshift within each h and sign allows distinct smooth functions there. The [initial estimator](../src/actx/magnitude.py) has coefficients 0.01771 for magnitude and 0.00889 for z. Sign demeaning alone gives 0.17269 and 0.00875. The initial central estimate could be explained in full by adversarial trends with slope at least 1.97 μK per magnitude unit or 3.92 μK per z unit acting alone. These bounds allow slopes to change direction many times in different strata. They are very different from a single global slope. With all galaxy-level controls the coefficients are 0.01929 and 0.00469. We have no independent empirical upper bounds on the nuisance slopes. A common additive even term and a sign-specific function of z leave out arbitrary sign-by-magnitude terms, including a foreground proportional to q itself.

## Conditional errors and limits

![Simulated probability of a false positive under coherent noise and real displaced-sky variance ratios](../figures/magnitude_calibration.png)

*Left, chance of at least one rejection in the family of four at nominal 5%, with approximate 95% Monte Carlo intervals. Right, the uncentered sum of squared regional numerator totals at 18° divided by the analogous sum at 6°. Each small dot is a displacement, diamonds are means across the 32 dependent positions. [Vector figure](../figures/magnitude_calibration.pdf).*

Use the area contributions to each numerator minus the fitted slope times local denominator, divided by full denominator. The standard error is their Euclidean norm times $\sqrt{n/(n-1)}$. Merge contributions before computing coarser errors. For B at 1.5′ the matched t ranges from 3.13 to 4.61 across groupings up to 36°. The independent random-sign upper tail with 216 regions is 0.000572. It can reach 0.0101 on the largest groups. Exact sign inference would need independent, sign-symmetric regional contributions at the null, an assumption here.

In 16,384 conditional [simulations](../src/actx/magnitude_simulation.py) per model the four-test false-positive rate at 6° is 4.13% for independent signs and 3.98% for independent Gaussian multipliers on the observed centered contributions. In the sign simulation, injecting 35 nK at 1.5′ and 25 nK at 2.1′ in both maps gives 85.5% probability of detecting B at 1.5′. Halving the injections drops this to 28.5%. For the Gaussian stress test we replace part of the variance by a common component within 18° groups, with empirical map covariance and heterogeneous amplitudes. With 15% coherent variance, 6° errors yield 13.0% false positives while matched 18° errors give 4.95%. The displaced-sky ratios average 1.09 for B at 1.5′ on the main mask and 0.99 with strict clearance. These controls neither estimate the exact covariance at galaxy positions nor simulate the full survey and true sky. The intervals also omit uncertainty from choosing this problem after earlier work on these observations.

**Subsequent checks.** The [regional error audit](regional_errors.md) finds a 6° displaced-only global p of .681 when re-estimating errors under joint sign symmetry. It also tests sensitivity of the central slope to sign bias. [Continuous joint balance](even_bound.md) provides another constraint on smooth magnitude effects in the same LRG sample.

## Reproduction and remaining questions

The [guarded stages](../research/storage.md) reuse the original input manifests, score arrays, LRG sky plate and mask offsets. No new survey transfer. [Measured support](../results/velocity_magnitude_support.csv), [area scores](../results/velocity_magnitude_regions.csv), [merged regions](../results/velocity_magnitude_geography.csv), [displacement maximum](../results/magnitude_shift_max.csv), [selection fits](../results/magnitude_selection_values.csv), [individual balance](../results/magnitude_galaxy_values.csv), [information](../results/magnitude_galaxy_support.csv) and [simulation results](../results/magnitude_simulation.csv) preserve the successful and failed checks. A useful next step is to test whether the signal survives predictions built from disjoint or distant galaxies. That would distinguish sensitivity to local neighbor configurations from response to a wider flow field. Spectral and selection ambiguities would still require attention.
