# What the spread of neighboring galaxy distances predicts in ACT

**Z26 · Conditional geometry in spectroscopy · 13 December 2026**

A red galaxy whose neighbors span a greater range in angular area has a slightly larger central thermal Sunyaev–Zel'dovich (SZ) signal in two surveys. We account for the measured number of neighbors from 3′ out to a projected radius of 12 comoving $h^{-1}$ Mpc, their mean area and mean absolute redshift-space distance, and other properties described below. **Counting the omitted neighbors inside 3′ largely removes the microwave association.** A matched test on displaced sky supports the same caution.

There is a second result. The shape of the distribution outside 3′ still distinguishes the sightlines of cataloged ACT clusters after exact adjustment for the two counts. That observation motivated a signed combination of three optical scores and a fixed test with X-ray clusters on a separate northern footprint. The predicted angular association passed in BOSS CMASS, missed in DESI LRG and weakened in CMASS under stricter controls. The results support an exploratory optical marker of cluster environments. They do not establish a new gas component, an unbiased cluster finder or a measurement of velocity dispersion.

## Why measure shape?

[Previous ACT–DESI work](https://arxiv.org/abs/2508.20904) relates galaxy environment and redshift spread to the thermal SZ signal. [Earlier analysis here](velocity_square.md) traced much of a squared optical motion association to individual neighbors. [A separate width test](width.md) split companions between two intervals of redshift separation and missed its angular X-ray prediction. Here the question is about *continuous second moments at given first moments*. The astronomical motivation is a compact halo superposed on a more extended population. Projection effects in cluster studies are known to bias [distance-based comparisons](https://arxiv.org/abs/1611.00366) and [clustering](https://arxiv.org/abs/2002.03867). We have used the overlapping maps and catalogs repeatedly. All test families below are local to their stated protocols. We have no independent discovery-level significance or evidence of historical priority.

## What is held fixed

The [first plan](../research/cylinder_shape_plan.md) preceded the new responses. Use the [spectroscopic samples](../results/velocity_selection.csv) in the recovered microwave footprint. Compute $\chi$ from redshift using the [original flat cosmology](../src/actx/linear.py). For a center at $\chi$, angular separation θ and radial difference Δχ define

$$
b=2\chi\sin(\theta/2),\quad a=2\chi\sin(3'/2),\quad
u=\frac{b^2-a^2}{12^2-a^2},\quad v=\frac{|\Delta\chi|}{24}
$$

in comoving $h^{-1}$ Mpc. Use $a\le b<12$ and $|\Delta\chi|<24$. The variable u is linear in solid angle. The variable v folds shifts due to distance, velocity and measurement. Search the entire positive-weight spectroscopic catalog of the same survey across area and microwave boundaries. Omit the center ID. Require 24 clearance from either radial limit, n ≥ 3, both marginal spreads positive and at least 120 surviving centers in the original 6° cell. Keep the Z1 footprint and source cuts. No completeness correction can be inferred from this search alone.

| Survey | z | Centers | Areas | Neighbors counted | Median n | Within 3′ of ACT | Also matched in z |
|---|---|---:|---:|---:|---:|---:|---:|
| DESI LRG | .40–1.10 | 924,193 | 216 | 9,946,725 | 9 | 9,433 | 4,030 |
| BOSS CMASS | .43–.70 | 252,184 | 164 | 2,672,817 | 9 | 3,954 | 2,383 |
| DESI ELG | .80–1.60 | 940,788 | 181 | 7,215,488 | 7 | 5,175 | 324 |

The [optical audit](../results/cylinder_design.csv) checked 300 centers with independent great-circle calculations. All counts agreed, with maximum absolute discrepancy below $3.6\times 10^{-14}$ across the numerical columns. A galaxy can contribute to many neighborhoods.

* **U** and **V** describe the excess of the sum of squared deviations of u and v respectively above their reference expectations given n and the corresponding sum. Divide by the exact reference standard deviation. Separate exponential tilts in u and v cancel on conditioning in a product model. The [derivation and falsification tests](slice_shape.md) show when this works.
* **J** equals $\sqrt{n-1}$ times the correlation between the two coordinates within the center. Positive J pairs smaller transverse separations preferentially with smaller radial separations. Recycling the same lists with different pairings changes J.
* Within every 6° area, project each score against the other two, exact n indicators, position, 50 $h^{-1}$ Mpc radial bins, observing classes, polynomials through total degree three in the two means and interactions through degree two with log n. The controls for the means are smooth regressions. The finite-sample reference normalization itself uses the exact sums. This distinction matters with real, highly structured neighborhoods.

![Mean of each score in fixed neighbor-count bands](../figures/cylinder_optical.png)

[Optical results](../results/cylinder_optical.csv) are far from independent tilted pairs. In the red surveys the mean J grows to about .68 at n ≥ 40 and mean V changes sign, reaching −.390 for LRG and −.556 for CMASS. These last bands have only 5,178 and 886 centers. ELG has no n ≥ 40. The plot connects descriptive means without uncertainty bars. [PDF](../figures/cylinder_optical.pdf).

## Sky measurement and inference

Use ordinary and cosmic infrared background (CIB) deprojected Compton y in [ACT+Planck DR6.02](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html). The primary measurement subtracts the equal-area surrounding annulus from the mean inside 2.1′. Other combinations, 1.5′ and [larger radii](../results/cylinder_profiles.csv) are diagnostics. Primary centers have 9.5′ footprint clearance and 3.7′ point-source and inpainting clearance, increased to 9.5′ in the strict selection. Use [ACT DR6 cluster positions](https://arxiv.org/abs/2507.21459) for binary incidence within 3′. A redshift match requires at least one candidate with $|\Delta z|<0.03(1+z_{\rm galaxy})$. Both ACT detection and the measured central signal can depend on the same sky and noise.

For a residual score r, sum $P_g=\sum r_i^2$ and $S_g=\sum r_i y_i$ within each native area g. The common slope is $\hat b=\sum S_g/\sum P_g$. For weighted sensitivity runs use weighted projections and weighted sums. Estimate the standard error from $u_g=(S_g-P_g\hat b)/\sum P_g$ as $\sqrt{G\sum_g u_g^2/(G-1)}$, using a t reference with G−1 degrees of freedom. Pair changes by differencing these contributions. For larger groupings add the contributions using the original cell centroids, with widths 12°, 18°, 24°, 36° and two offsets each. These changes leave the slopes fixed. They probe sensitivity to the assumed independence scale. Neither geographic t probabilities nor sign flips guarantee exact calibration with rare sky events, large structures and shared masks. See [regional errors](regional_errors.md).

![Conditional shape slopes in the two Compton maps and redshift-matched cluster incidence](../figures/cylinder_signals.png)

Native 95% t intervals without multiplicity adjustment. y units in this report are billionths ($10^{-9}$). The [tables](../results/cylinder_fits.csv) use millionths for Compton y, μK for temperature and fractions for incidence. All slopes below use one reference unit unless specified. [PDF](../figures/cylinder_signals.pdf).

| Sample and score | Ordinary y | CIB-deprojected y | Matched ACT per 1,000 |
|---|---:|---:|---:|
| LRG U | +5.54 ± 1.61 | +6.47 ± 1.86 | +.949 ± .107 |
| LRG V | −2.91 ± 1.29 | −3.97 ± 1.52 | −.608 ± .066 |
| LRG J | −.47 ± 1.61 | −.98 ± 1.76 | −.383 ± .079 |
| CMASS U | +11.52 ± 3.37 | +14.04 ± 3.60 | +2.221 ± .286 |
| CMASS V | −4.84 ± 2.20 | −6.92 ± 2.48 | −1.227 ± .190 |
| CMASS J | −4.95 ± 3.01 | −5.96 ± 3.31 | −.815 ± .200 |
| ELG U | +1.41 ± 1.51 | +2.27 ± 1.79 | +.016 ± .017 |
| ELG V | +.28 ± 1.54 | +.44 ± 1.88 | −.034 ± .019 |
| ELG J | −.51 ± 1.42 | −.45 ± 1.55 | +.014 ± .020 |

Errors are one standard error. The 18 two-sided tests across maps, shape and survey give four Holm-adjusted probabilities below .05. They are U in LRG (.0111 and .0102) and CMASS (.0118 and .00247). An area sign check on uncentered regional totals also passes for those four. Coarser partitions weaken this result. The number of partitions below .05 out of nine is 5 and 7 in LRG and 4 and 6 in CMASS. Adjusted probabilities reach .29. [Design diagnostics](../results/cylinder_geometry.csv) show U residual RMS of 1.114 and 1.103, giving ordinary y slopes +6.17 ± 1.79 and +12.71 ± 3.72 per empirical RMS. No individual sky area has over 1.7% of the U information in either red sample.

The ordinary blackbody temperature slopes on U are −16.97 ± 7.02 nK and −41.54 ± 15.08 nK. With the thermal SZ component nulled they become +.93 ± 16.40 and +14.95 ± 24.83 nK. The more constrained y combination gives +2.00 ± 2.03 and +7.19 ± 3.86. Differences in noise and effective response prevent interpreting a null map alone as proof of spectral origin. No ELG y contrast passed the family. ELG V at angular ACT matches lacking a compatible redshift has a marginal positive slope (+.134 ± .065 per 1,000) in a large diagnostic set.

## The missing core

The original scores deliberately omit the closest 3′ to moderate very close optical selection effects. The inner population can still correlate with the shape measured farther out. [Follow-up protocol](../research/cylinder_controls_plan.md), [paired fits](../results/cylinder_controls.csv).

| Ordinary y per U | DESI LRG | BOSS CMASS |
|---|---:|---:|
| Basic model | +5.54 ± 1.61 | +11.52 ± 3.37 |
| Higher-degree polynomials of the two means | +5.29 ± 1.62 | +11.43 ± 3.42 |
| Strict microwave mask | +4.46 ± 1.80 | +7.26 ± 3.70 |
| Remove centers within 20′ of ACT clusters | +1.92 ± 1.68 | +3.62 ± 3.52 |
| Add core count and square | +.88 ± 1.59 | +3.55 ± 3.44 |
| Also signed count and mean neighbor weight | +.91 ± 1.59 | +3.67 ± 3.44 |
| Exact joint (n, core count), signed count and weight | +.60 ± 1.56 | +1.86 ± 3.29 |
| No observed core neighbor | −.29 ± 1.84 | −.73 ± 3.62 |
| Joint counts and clear to 20′ | −1.61 ± 1.71 | −.94 ± 3.67 |

Core counts use the same absolute redshift cut. Signed imbalance is divided by $\sqrt n$ and included with its square. Averaging the reductions over all six orders of adding core terms, imbalance terms and mean neighbor weight assigns **+4.65 ± .28** and **+7.96 ± .71** of the loss to the core terms. The small signed contributions from the other two sets can be negative. The full change to joint counts is −4.93 ± .44 and −9.66 ± 1.21. A core count could track halo mass, miscentering, fiber collisions or foreground selection. Changes after adjustment have no causal interpretation.

For the cluster response, use a composite $H=(U-V-J)/\sqrt3$ fixed from the three signs in the red ACT surveys. Fit H as a single predictor with the same nuisance controls and no separate shape variables. The [X-ray plan](../research/cylinder_xray_plan.md) froze H before testing it in the north. In the full ACT samples the angular cluster slopes on H are +1.243 ± .106 and +2.325 ± .320 per 1,000. Exact joint adjustment leaves +.680 ± .090 and +.880 ± .258. Slopes requiring a redshift match are +.573 ± .060 and +.968 ± .185 after joint adjustment. In contrast, incidence **without** a compatible redshift changes by +.108 ± .071 and −.088 ± .168. Even for centers with no core neighbors the matched slopes are +.254 ± .048 and +.298 ± .111.

The 9,433 LRG and 3,954 CMASS angular matches involve 2,723 and 1,899 ACT detections, respectively. Some detections match as many as 18 or 11 galaxies. Erasing one system wherever it supplies the sole redshift match leaves the joint H slope between +.565 and +.581 per 1,000 in LRG and +.944 and +.991 in CMASS. Divide one unit per catalog system equally among its redshift-matched centers instead. The slopes relative to the mean of this new response are +16.0% and +9.7% per H. These ratios compare slopes to marginal means. The fitted linear probabilities need not lie inside the physical unit interval at every point.

![Change under optical controls with matched shifts shown below](../figures/cylinder_controls.png)

Top rows use central apertures or angular matches. Bottom rows refit each model on the common sky support of centers and usable displaced pairs. The cluster panel uses H and any match within 3′. Native 95% intervals. [PDF](../figures/cylinder_controls.pdf).

## Location and size

On the same galaxies compare the center to the average of opposite right ascension shifts from 18′ to 60′, requiring two usable pairs spanning at least a factor of two. [Local map validation](../results/cylinder_offset_checks.csv) covers 11,591,863 positions including centers. The [paired results](../results/cylinder_offset.csv) use 799,034 LRG and 213,846 CMASS centers. This selection itself changes the ordinary y slope on U by −1.427 ± .617 and +1.003 ± 1.346.

* At 6° all eight ordinary-mask central differences (two surveys, two maps, U and H) pass within their post-selection Holm family. None of the eight displaced means does. The ordinary U differences are +4.15 ± 1.74 and +11.61 ± 3.94. After joint adjustment these become −.75 ± 1.72 and +.81 ± 3.77. The strict-mask differences with basic controls are +3.23 ± 2.92 and +3.79 ± 7.10.
* H in CMASS gives +13.87 ± 3.20 and +16.82 ± 3.70 for the two central differences. Both pass in all nine partitions of this family, with a maximum adjusted p of .0216. H was chosen on related ACT cluster data. With joint counts the ordinary difference drops to +3.41 ± 3.27.
* **A control fails.** The angular ACT-cluster incidence at the displaced axes has slope −.195 ± .070 per 1,000 on CMASS U, Holm p = .0228 over four. Joint adjustment leaves −.178 ± .070. Offsets inside the optical aperture can be affected by the very distribution being tested. A deficit at intermediate radii is a candidate explanation, requiring a separate calculation. This challenges an interpretation of these comparisons as pure null displacements.

![Scale perturbations for the same centers at seven definitions](../figures/cylinder_scales.png)

[Native and common fits](../results/cylinder_scales.csv) and [independent geometry checks](../results/cylinder_scale_checks.csv). Hollow symbols repeat the original definition in each triplet. Radius and half-length are in comoving $h^{-1}$ Mpc. The lower response is angular ACT incidence. Each panel uses the same galaxies and normalizes by the empirical RMS of the current residual predictor. The core control always uses the original 3′ and 24 cuts, even when it overlaps the chosen neighborhood. Native 95% intervals. [PDF](../figures/cylinder_scales.pdf).

Changing the inner angle from 3′ to zero increases the ordinary y association per RMS of U from +9.55 to +32.13 in LRG and +21.64 to +49.00 in CMASS. Joint control leaves changes of only +.64 ± .22 and −.06 ± .38. For ACT angular incidence, increasing the hole from 3′ to 6′ reduces the H slope per RMS by .821 ± .085 and 1.292 ± .201 per 1,000. The joint fit still shows declines of .466 ± .083 and .743 ± .180. Concentration near small angular radii matters. The intersection selects richer neighborhoods and does not estimate the full original population.

## A separate northern prediction

The [X-ray protocol](../research/cylinder_xray_plan.md) preceded these measurements after we had seen the ACT cluster signs. Select declination above +25°, western Galactic longitude and absolute Galactic latitude above 20°. The original ACT centers end below +19.14°. Require radial clearance from z = .4 and .70 for LRG, .43 and .70 for CMASS. We checked disjoint galaxy IDs and disjoint matched X-ray systems between north and the ACT overlap. These are known catalogs and parts of this footprint entered [previous analyses](width.md).

Predict a positive H slope for any [eRASS1 cluster](https://arxiv.org/abs/2402.08452) within 3′ of each galaxy, regardless of redshift. The [optically confirmed sample](https://arxiv.org/abs/2402.08453) contains 12,247 systems. Optical identification induces dependencies even for this angular test. Variable X-ray sensitivity, holes and galaxy selection can dilute or bias the slopes.

| Sample | Centers | Areas with matches / all | Matches | Unique systems | H per 1,000 | One-sided Holm p |
|---|---:|---:|---:|---:|---:|---:|
| DESI LRG | 22,427 | 23 / 26 | 130 | 79 | +.400 ± .510 | .220 |
| BOSS CMASS | 59,095 | 29 / 33 | 394 | 210 | +1.040 ± .349 | .00543 |

[Counts](../results/cylinder_xray_counts.csv) and [all tests](../results/cylinder_xray.csv). The outcome is **galaxy-level incidence**. The CMASS sign sensitivity gives adjusted .00644, but rare-event scores can be asymmetric. Deleting one native area at a time gives +.860 to +1.146. Removing one X-ray system at a time gives +.894 to +1.112. The angular prediction passes in seven of nine geographic partitions. Two coarse versions with only four and three groups give .0571 and .0720. LRG has lower support. The one favorable three-group result in LRG cannot overturn the native failure. The two surveys can share structures.

![Northern X-ray slopes for the signed optical combination](../figures/cylinder_xray.png)

Shaded row is the original test. Plotted intervals are two-sided 95% without adjustment. The final row splits a unit of total angular incidence equally among each system's associated galaxies, changing the response scale. [PDF](../figures/cylinder_xray.pdf).

* In six secondary directional tests only CMASS U passed, +1.135 ± .405 with adjusted .0257. V and J individually missed. The composite result cannot validate all three component signs.
* Restricting the CMASS response to a best-redshift match gives +1.096 ± .321. Using the corrected photometric redshift gives +1.034 ± .330. With no compatible best redshift it is −.055 ± .163. The symmetric 1° displacement gives +.048 ± .151. None of the four designated control tests across surveys passes. Restricting to extent likelihood ≥10 gives +.377 ± .255. The 1.5′ LRG slope looks positive, but was a secondary aperture.
* Extra controls give CMASS +.592 ± .305, exact joint counts +.516 ± .296. One unit per system gives +.231 ± .177 for basic controls, joint +.153 ± .191. The LRG angular slope with one unit per system is negative (−.263 ± .331). With **no core** and standard extra controls the LRG angular slope becomes −.818 ± .376. This exploratory subgroup runs against a robust positive effect.
* On the lower-redshift western ACT overlap the X-ray slopes are +.442 ± .184 and +.531 ± .318. In the same redshift ranges using the full ACT footprint, ACT angular incidence gives +1.780 ± .209 and +2.325 ± .320. Selection, abundance and effective coverage differ. No direct mass or temperature ratio follows.

## Scope and reproduction

The combination of an angular spread, a radial spread and a pairing score has clear sensitivity to cluster environments. Its incremental predictive usefulness out of sample remains to be tested. A [simple mixture](slice_shape.md) reproduces the three signs, and a missing angular band can mimic an effect even after exact count adjustment. These findings motivate a direct radial test of the displaced control and a predictive comparison on geographic splits. They do not turn the post-selection diagnostics into new confirmations.

The [guarded replay guide](../research/storage.md) names the 11 stages. Using the validated compact checkpoints, all 18 tables and 12 graphics reproduced byte for byte on 13 December 2026. All 584 project tests passed. See [the log](../research/log.md), [implementation of the geometry](../src/actx/cylinder.py), [sky fits](../src/actx/cylinder_sky.py), [inference](../src/actx/cylinder_stats.py), [X-ray implementation](../src/actx/cylinder_xray.py) and [plot script](../src/actx/cylinder_figures.py).
