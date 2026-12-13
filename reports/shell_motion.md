# Does distant structure in a different galaxy catalog predict the ACT temperature?

**Z19–20 · 13 December 2026 · Exploratory reanalysis of ACT DR6.02, DESI DR1 and BOSS DR12**

At the locations of 528,778 luminous red galaxies (LRGs), a signed count of galaxies from a different survey sample predicts a **+23.2 ± 8.7 nK** change per RMS of that count in the 1.5′ ACT+Planck blackbody aperture. Exchanging the roles of target and density tracer gives **+17.1 ± 7.9 nK**. The sign is the one expected if foreground excesses trace motion toward us and electron scattering raises the observed temperature in that direction. The weighting deliberately excludes the inner 12 comoving $h^{-1}$ Mpc of the target's projected neighborhood.

There is an important limitation. After removing the component shared with the original same-sample [Z1 motion proxy](../research/velocity_plan.md), the first response becomes **+0.7 ± 8.6 nK**. Injecting a temperature proportional only to that older proxy produces a response much like the one we observe. This gives evidence of agreement between tracers with substantial shared information. Gas velocities, optical depth and the physical origin of this particular signal remain uncertain.

![Two compensated temperature profiles in the blackbody and thermal SZ deprojected maps](../figures/shell_profiles.png)

Points show the pooled slopes and pointwise two-sided 95% regional t intervals. Lines connect the measured radii. The maps, apertures, redshift ranges and tracer directions share sky. All ± errors in the text are one standard error. This work uses local catalog and map copies. The [second report](shell_selection.md) examines a failure of an optical prediction in disjoint northern sky.

## The question and its limits

Pairwise and velocity-weighted temperature measurements are well established. Existing analyses include [DESI DR1 LRG pairs with ACT and Planck](https://arxiv.org/abs/2511.23417), [DR2 luminous red galaxies](https://arxiv.org/abs/2604.19744), [DR2 emission-line and bright galaxies](https://arxiv.org/abs/2604.19745) and [galaxy–velocity spectra](https://arxiv.org/abs/2604.04867). A positive slope here would not establish priority for a kinematic SZ detection. We ask a narrower question about how far one can change the spectroscopic estimator while retaining the response. We combine compensated outer annuli, a fixed angular exclusion, exchange of tracer roles, and conditional selection tests. The [primary design](../research/shell_motion_plan.md) precedes observation of the new cross-tracer temperatures. The original same-sample results and maps were already known.

Use the [ACT DR6.02 component maps](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html). B is the ordinary blackbody map and T is blackbody with a thermal SZ constraint. Both contain much of the same microwave sky. Take the mean inside a disk minus the mean in its equal-area surrounding annulus. The full 9.5′ footprint is required. Ordinary source clearance is 3.7′ and strict clearance is 9.5′. Only the small apertures have the original ordinary clearance throughout. Map tables use μK for B and T. Temperature slopes here are in nK per unit RMS of the specified motion proxy.

A row below reads **target ← density tracer**. LRG and emission-line galaxy (ELG) catalogs are from DESI. CMASS is the BOSS high-mass sample. There are two target windows. Use positive catalog weights for membership, then unit counts, and the full density-tracer catalog in the same approximately 6° region. Require at least 100 targets and at least 300 sources of each type per region. No retained region failed the RMS check. The low-redshift LRG cut loses 51,690 of 272,826 candidates, so its coverage is appreciably different. There are 218 distinct regions in the union. The same sky and structures can enter multiple rows.

| Target ← tracer | Target z | Targets | Regions | Cosine with same-tracer estimate | B at 1.5′ | T at 1.5′ |
|---|---|---:|---:|---:|---:|---:|
| LRG ← ELG | 0.85–1.05 | 307,642 | 209 | 0.581 | 26.26 ± 11.64 | 24.85 ± 26.03 |
| ELG ← LRG | 0.85–1.05 | 390,491 | 206 | 0.607 | 7.21 ± 9.96 | 39.52 ± 23.70 |
| LRG ← CMASS | 0.48–0.65 | 221,136 | 152 | 0.740 | 19.04 ± 13.31 | 51.42 ± 37.56 |
| CMASS ← LRG | 0.48–0.65 | 222,913 | 156 | 0.709 | 34.44 ± 13.00 | 57.57 ± 30.38 |

[Coverage](../results/shell_support.csv) · [Alignment and dispersion](../results/shell_alignment.csv) · [All targets by region](../results/shell_regions.csv) · [Component profiles](../results/shell_profiles.csv)

## A count with an outer angular reference

For each target i use $R=2\chi_i\sin(\theta_{ij}/2)$ and $x=\chi_i-\chi_j$ in comoving $h^{-1}$ Mpc. Positive x denotes a source nearer than the target. Use distance edges 5, 12, 24, 42 and 70 on both R and $|x|$. For angular annulus a remove the fraction of sources in the annulus among all sources in its outer tail. Within each source observing class g define

$$u_{ija}=1_{R\in a}-1_{R\ge R_a}\frac{n_{iag}}{n_{i,\ge a,g}}.$$

Here $R_a$ is the lower edge. Empty tails contribute zero. The counts include sources beyond 70 and all source distances, including those later given zero radial weight. The full LRG, ELG_LOPnotqso and CMASS redshift intervals are 0.4–1.1, 0.8–1.6 and 0.43–0.70. Classes distinguish capped tile count, imaging system and assignment fraction above or below 0.9 in DESI. CMASS uses a single class.

Each u has zero angular sum. For two distinct annuli, the inner coefficient is constant wherever the outer coefficient is nonzero. Their dot product vanishes. If source distances are assigned uniformly at random within class, covariance of two weighted radial sums is the angular dot product times the finite-population covariance of the radial marks. The latter has divisor $n_g-1$. This gives an exact permutation noise calculation per target. We checked 5,040 assignments on a synthetic configuration. Conditional power of the observed raw sums relative to that noise is 3.46, 6.01, 6.21 and 6.74 in table order. A within-class radial permutation gives 1.034, 0.984, 1.002 and 0.990. The sky errors below allow dependence among targets.

For a radial bin k and midpoints $r_a,s_k$ use

$$O_i=\sum_{a,k}\frac{100\,s_k}{(r_a^2+s_k^2)^{3/2}}\sum_j u_{ija}1_{|x|\in k}\,\mathrm{sign}(x).$$

The nominal sum uses the three annuli starting at 12. An even companion E omits the sign. Project O in each region off the intercept, 50 $h^{-1}$ Mpc radial bins, position gradients and target classes, then divide by its regional RMS. This projection uses other targets. Only the **raw** sum has the literal separation property at every target. The constant 100 cancels on normalization. We make no conversion to physical velocity. See the [native computation](../src/actx/shell_motion.cpp), [reference implementation](../src/actx/shell_motion.py), [single-bin fits](../results/shell_grid.csv) and [angular support](../results/shell_shells.csv).

## Reciprocal temperature slopes

Pool LRG targets with equal weight per galaxy. Pool ELG and CMASS targets analogously. In both cases first combine contributions from the same region, including when the two redshift intervals share the sky. For a pooled sum of products $U=\sum_b U_b$ and count $N=\sum_b N_b$, use $\hat\beta=U/N$ and region influences $(U_b-\hat\beta N_b)/N$. The standard error is their Euclidean norm times $\sqrt{g/(g-1)}$ for g contributing regions. At 6° use the $t_{g-1}$ reference. Region boundaries and correlations beyond them affect the interpretation.

| Targets | Map | 1.5′ slope | One-sided p after Holm | Range deleting one 6° region | Strict slope |
|---|---|---:|---:|---:|---:|
| LRG | B | 23.24 ± 8.66 | 0.0157 | 21.28 to 25.49 | 19.33 ± 10.69 |
| LRG | T | 35.96 ± 20.80 | 0.0426 | 31.32 to 39.83 | 29.22 ± 24.01 |
| ELG + CMASS | B | 17.10 ± 7.85 | 0.0305 | 15.62 to 18.93 | 15.24 ± 9.47 |
| ELG + CMASS | T | 46.08 ± 19.44 | 0.0280 | 41.58 to 50.38 | 61.98 ± 22.05 |

All four pass the preselected positive tests. This explains why a plotted two-sided interval can cross zero. Strict slopes freeze the original optical weights after the tighter source mask. Only the last passes the same four-way test on that mask. Across [nine grids](../results/shell_sensitivity.csv) of 6° to 36° only LRG B always passes the adjusted t test (maximum p = 0.0378). Even there the regional sign version reaches 0.0511. The remaining three reach 0.1080 for t and 0.1274 for signs. The 6° test family excludes earlier and later research decisions. Nominal significances do not account for the full search.

![Alternative optical filters and center minus offset controls for both target pools](../figures/shell_controls.png)

The 95% intervals for the individual rows share data. The [paired reductions](../results/shell_profiles.csv) are appropriate for differences. Using raw outer counts gives LRG B +23.36 ± 8.92 and reverse B +17.21 ± 7.77. Permuting tracer distances once within class gives −0.50 ± 8.56 and −2.69 ± 7.69. Removing both even fields, motivated by the [optical warning](../research/shell_bias_plan.md), gives +23.92 ± 8.66 and +13.55 ± 7.87. The reverse change is −3.55 ± 1.21. Removing Z1 leaves +0.70 ± 8.59 and +13.50 ± 7.51. The corresponding T residuals are +2.62 ± 20.66 and +28.69 ± 19.83. Regressing out a real velocity component can discard physical signal.

### Where is the temperature association?

We froze optical weights and compared the center with displaced apertures meeting the same clearance, as specified in [Z19b](../research/shell_validation_plan.md). Near offsets span 18–60′ in right ascension, with at least 4 of 10 required. Far offsets span 90–1800′, with at least 6 of 22 required. Average the usable displacements for each target. Coordinate separation differs from angular distance. The intact LRG offsets were reused. The earlier truncated ELG product was preserved and bypassed. For ELG and CMASS we streamed sky strips by region, [validated centers](../results/shell_offset_validation.csv) against the reference measurements and saved only the scores.

| Targets | Map | Center minus near | Adjusted p | Center minus far | Adjusted p |
|---|---|---:|---:|---:|---:|
| LRG | B | 25.47 ± 9.01 | 0.0207 | 22.61 ± 8.77 | 0.0371 |
| LRG | T | 44.06 ± 23.32 | 0.0903 | 37.38 ± 21.27 | 0.0903 |
| ELG + CMASS | B | 14.91 ± 8.36 | 0.0903 | 16.94 ± 8.19 | 0.0798 |
| ELG + CMASS | T | 46.51 ± 20.88 | 0.0673 | 49.72 ± 19.51 | 0.0371 |

**Calibration update.** The [regional error audit](regional_errors.md) obtains a 6° global p of .677 for the displaced-only family after re-estimating errors under joint sign symmetry. It also checks the four central slopes with alternative groupings. The original reference results follow for comparison.

These are [paired positive contrasts](../results/shell_offset_profiles.csv) corrected together over eight. The shifted measurements alone give maximum $|t|=3.045$ over 512 combinations, [family p = 0.560](../results/shell_offset_max.csv) in 65,535 draws of common regional signs on centered influences. The 32 shifted aggregates have minimum adjusted two-sided p = 1. These checks disfavor some extended patterns. They allow foreground emission or survey selection tied to the actual targets. Shift ranks have no exchangeability guarantee.

### Spectral and tracer dependence

B minus T at 1.5′ gives −12.72 ± 19.48 and −28.98 ± 18.38 nK for LRG and reverse pools. In the ordinary Compton map the LRG result is −6.28 ± 2.57 in $10^{-9}y$ per RMS. It changes to −4.14 ± 2.96 with CIB deprojection and −1.15 ± 1.78 with the joint constraints and different angular transfer. Blackbody response in a Compton map complicates this comparison. See the [earlier transfer study](../research/ilc_transfer_plan.md) and [component separation analysis](https://arxiv.org/abs/2307.01258).

An exploratory contrast compares a DESI LRG source proxy with its alternative on **the same targets**. Its direction was selected after seeing the four fits. Pooling 1,142,182 measurements over 218 regions gives [LRG minus alternative](../results/shell_preference.csv) at 1.5′ of +10.81 ± 4.90 in B and +39.87 ± 13.32 in T. Adjusted two-sided p-values are 0.0849 and 0.0124 over two maps and two small apertures. The paired B−T contrast is −29.05 ± 12.37. Reducing each proxy to unit RMS leaves its noise fraction and velocity calibration unknown. A source preference cannot establish different gas contents at fixed targets.

The [Z20 local balance](shell_selection.md) subtracts the even contribution expected from sign-count imbalance and normalizes again. Pooled B and T become +22.39 ± 8.58 and +37.75 ± 20.67 for LRGs, +13.54 ± 7.87 and +44.97 ± 19.16 in reverse. Only LRG B and reverse T retain the four-way positive decision. The exploratory LRG preference becomes +8.67 ± 5.14 and +35.08 ± 13.29. At **fixed** original normalization the removed preference is +3.16 ± 1.30 and +8.83 ± 3.62, both two-sided Holm p = 0.0628. See [all corrections](../results/shell_balance_sky.csv).

## What could mimic the result?

The [conditional injection experiment](../src/actx/shell_injection.py) uses the actual optical cross-products. Add synthetic center signals to centered regional scores, multiplied by one random sign per sky region and draw shared by tracers, filters and maps. Recompute the errors and four positive Holm decisions. The following rates use 8,192 draws. The first two columns of probabilities refer to the nominal filter.

| Synthetic center signal | Any positive decision | All four positive | Any after removing both even fields | Any after removing Z1 |
|---|---:|---:|---:|---:|
| Noise only | 4.85% | 0.024% | 4.87% | 4.71% |
| Even tracer at its measured slope in each sample | 6.76% | 0.024% | 4.87% | 7.50% |
| Even tracer at 200 nK with sign selected per sample | 62.68% | 1.03% | 4.87% | 74.45% |
| Same with sign selected per region | 75.40% | 2.75% | 4.87% | 80.26% |
| 40 nK times Z1 alone | 84.86% | 6.21% | 83.76% | 4.71% |
| 40 nK times the external proxy | 100% | 39.54% | 99.99% | 99.98% |

The last two even-field examples choose the sign to make the measured optical overlap positive. They are deliberately unfavorable stress tests. The more modest first even injection takes its coefficient directly from each observed sample and map. These exercises illustrate algebraic vulnerabilities. The signs preserve regional correlations under a symmetric null but cannot generate new realizations of super-survey modes, a full map or calibration uncertainties. A center-only injection can have no displaced signal by construction. In particular, 40 nK times the original proxy gives expected nominal slopes 21.42 and 21.20 nK in the two pools. Shared response can reproduce the external result without any independent temperature component.

[Injection rates](../results/shell_injection.csv) · [Numerical controls](../results/shell_geography.csv) · [Storage and reproduction](../research/storage.md) · [Chronology](../research/log.md)
