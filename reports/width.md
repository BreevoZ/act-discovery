# How the width of a galaxy association relates to ACT pressure and cluster detections

**Working analysis · Z12 · 13 December 2026**

At a fixed number of measured neighbors, galaxies with a larger share of companions in the outer half of a narrow redshift window have higher central Compton y in two low-redshift samples. They are more often close to an ACT cluster. The latter association persists after adding two further exact counts from another survey. The pressure response becomes uncertain with these stronger controls.

An angular prediction for X-ray systems in another sky area **failed**. The positive comparisons use correlated galaxy samples and ACT data. The width includes physical separations along the line of sight and redshift errors as well as velocities. It cannot be directly translated into a velocity dispersion, mass or gas temperature.

## One companion at a time

[Earlier work](https://arxiv.org/html/2508.20904v1) finds broader small-scale redshift distributions and more neighbors around DESI galaxies selected for higher thermal Sunyaev–Zel’dovich (SZ) significance. The [preceding field test](companions.md) held projected counts fixed and examined the number of close-redshift companions. Here the center is a galaxy. We also hold its observed number of close-redshift companions fixed in three angular bins. This separates the **width** question from the total count of these companions.

For each pair use $u=c|\ln[(1+z_j)/(1+z_i)]|$. Define the core by $0\le u<750$ km/s and the wing by $750\le u<1500$ km/s. The entire interval defines close companions. The word *exchange* refers to a comparison between observations. A higher wing count $F$ by one at fixed total corresponds to one wing companion in place of one core companion. This has no causal interpretation.

Start with positive-weight spectra and [recovered ACT+Planck DR6.02 aperture data](../research/velocity_plan.md). Keep centers at least 6,000 km/s from each redshift boundary. Search the parent spectroscopic catalogs including outside the microwave footprint. Exclude only the center's own catalog ID. Require at least one close companion between 1.5′ and 5′.

1. Within each 6° cell absorb an exact intercept for the combination of total projected count between 1.5′ and 5′ and close counts in the three annuli defined by edges 1.5′, 2.5′, 3.5′ and 5′.
2. Adjust linearly for redshift and its square, survey weight, available DESI observing classes, radial distribution of projected neighbors, sum of close pair separations by annulus, summed weights, and additional projected and close counts interior and exterior to the search annulus through 20′. See the [protocol](../research/companion_width_plan.md) for details.
3. Regress the outcome K on the residual $R$ of F against these controls. The slope $\sum_iR_iK_i/\sum_iR_i^2$ describes a common linear response. The outcome is primarily the average y in a disk of radius 2.1′ minus the mean in the adjacent equal-area annulus. All positions have equal initial weight. The squared residual determines the leverage in the fit. A galaxy used as the center need not occupy a halo center.

## Pressure and spectral controls

![Width dependence of pressure by aperture, spectral constraints and masks](../figures/width_pressure.png)

*Left, using the same optical comparison at five disk radii. Small horizontal shifts make the symbols visible. Right, the main 2.1′ comparison, alternative cosmic infrared background (CIB) constraints, stricter source clearance, removing galaxies within 20′ of an ACT cluster, and a distant redshift window. Bars here and below give individual 95% t intervals. [Vector figure](../figures/width_pressure.pdf).*

| Sample | Eligible | In strata with varying F | Wing share | $10^9 b_y$ | Adjusted p |
|---|---:|---:|---:|---:|---:|
| BOSS CMASS, 0.43–0.70 | 83,799 | 71,888 | 21.6% | 60.3 ± 15.2 | 0.000315 |
| DESI LRG, 0.40–0.70 | 118,545 | 100,073 | 22.9% | 39.7 ± 11.1 | 0.000886 |
| DESI LRG, 0.75–1.10 | 180,865 | 157,001 | 24.0% | 18.0 ± 9.4 | 0.0568 |

The last column uses two-sided Holm correction for the three primary tests. The third result misses the threshold. Wing shares are among close center–companion incidences. A pair can be observed in either direction. The table gives standard errors from shared geographic regions, accounting for the regressions. The minimum t statistics for the two low-redshift results among the checked wider groupings were 3.28 and 2.97.

- **Angular selection.** With only 2.5–5′ companions the slopes in the same order are 66.6 ± 14.7, 28.2 ± 11.3 and 23.1 ± 7.8. With exactly one close companion they are 49.8 ± 17.8, 32.6 ± 17.4 and 18.5 ± 12.7. These are secondary comparisons. The negative ring can include companions and the angular distribution is controlled only approximately within the bins. The left panel does not directly measure a three-dimensional profile.
- **Bright regions.** Removing positions near ACT clusters shifts the slopes by −33.1 ± 13.5, −35.3 ± 8.0 and −17.0 ± 6.0, leaving 27.2 ± 16.0, 4.4 ± 12.9 and 1.0 ± 9.8. These changes use shared-cell errors. ACT uses related data for cluster selection. Clipping the aperture to ±5 millionths leaves 44.8 ± 13.8, 29.8 ± 10.7 and 14.1 ± 9.1.
- **Spectral cleaning.** Removing a CIB spectrum gives 54.8 ± 16.9, 38.9 ± 12.7 and 21.4 ± 11.0. Also removing two spectral derivatives changes the results relative to the baseline by −39.1 ± 14.8, −21.7 ± 11.7 and +8.6 ± 10.3. The triple constraint has [different bandwidth](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html). This sensitivity precludes a clean separation of gas and residual foregrounds on its own.
- **Control family.** No rejection among the six thermal-deprojected temperature and distant-window tests. For the latter, apply the exchange at 4,500–6,000 km/s with a split at 5,250. Neither long-range associations nor selection errors can be ruled out in general.

[Counts and conditioning](../results/width_counts.csv), [estimates](../results/width_values.csv), [geographic errors](../results/width_geography.csv), [paired differences](../results/width_differences.csv), [regional influences](../results/width_regions.csv).


## A test on separate sky

![Northern and original cluster incidence](../figures/width_catalogs.png)

*Left, eRASS1 in an area beyond all the original centers. Controls use two 1° shifts or the distant spectroscopic window. Right, measurements in the original microwave footprint. All use 3′ search radii. [Vector figure](../figures/width_catalogs.pdf).*

The [pre-specified prediction](../research/width_xray_plan.md) was more nearby [eRASS1 clusters](https://arxiv.org/abs/2402.08452) per wing exchange. Use the X-ray fitted positions in the public catalog of 12,247 systems. Count any angular match, regardless of the published redshift. Restrict to declinations above +25°, Galactic longitude above 180° and absolute Galactic latitude above 20°. All original centers have declination below +19.15°. The instrument is separate. The [optical identification](https://arxiv.org/abs/2402.08453) and survey selection still matter.

| Northern sample | Galaxies | Matched | Distinct X-ray systems | Cells | Change in incidence, percentage points | Adjusted p |
|---|---:|---:|---:|---:|---:|---:|
| CMASS | 19,617 | 202 | 90 | 32 | +0.248 ± 0.165 | 0.214 |
| DESI low | 5,752 | 45 | 23 | 21 | +0.046 ± 0.181 | 0.430 |
| DESI high | 9,932 | 31 | 22 | 25 | +0.110 ± 0.138 | 0.430 |

All three one-sided predictions failed after Holm adjustment. The small number of detections and cells limits power and the accuracy of t tails. Requiring the catalog best redshift to agree to within $0.03(1+z)$ gives +0.366 ± 0.163 and +0.378 ± 0.185 points in the first two samples. Only one galaxy passes this extra match at high redshift. Some catalog redshifts come from spectroscopic compilations. With corrected photometric redshifts the first two changes are +0.285 ± 0.147 and +0.378 ± 0.185. These diagnostics do not change the conclusion of the angular test.

On the original sky, the slope of a binary indicator for a nearby [ACT DR6 cluster](https://arxiv.org/abs/2507.21459) is +1.063 ± 0.165, +0.895 ± 0.104 and +0.355 ± 0.070 percentage points. With the same redshift tolerance these become +1.224 ± 0.155, +0.843 ± 0.099 and +0.289 ± 0.058. Cluster selection and y use related maps. Chance projections can matter in angular matches.

[Match counts](../results/width_xray_counts.csv), [estimates](../results/width_xray_values.csv), [geographic errors](../results/width_xray_geography.csv), [regional influences](../results/width_xray_regions.csv).

## What does a second spectroscopic survey add?

The [cross-survey experiment](../research/width_union_plan.md) addresses incomplete sampling. Let A supply the center and the original counts. Use the other survey B to measure **additional** companions. Use both orders, retaining centers at least 6,000 km/s inside 0.43–0.70. Keep the original A reference intervals. Use B in 0.43–0.70 and remove any B galaxy within 3″ of any A reference. This leaves 639,192 of 803,048 DESI spectra or 613,540 of 777,202 CMASS spectra. Require at least five original B objects at 10–20′ and fit that coverage count linearly. The [different selections](https://arxiv.org/abs/2405.16593) and [fiber assignment](https://arxiv.org/abs/2411.12025) make this an incomplete proxy for underlying richness.

For each A exchange, how many additional **close** companions $k_B$ do we find in the B-only sample at 1.5–5′? The first comparison holds the A counts fixed. The second adds an exact stratum for $N_B$, all B-only objects projected into the annulus. Parentheses give one-sided p values adjusted across these four tests.

| A → B | Eligible centers | Change in $k_B$ | With $N_B$ fixed |
|---|---:|---:|---:|
| CMASS → DESI | 68,262 | +0.0213 ± 0.0085 (0.0198) | +0.0103 ± 0.0061 (0.0923) |
| DESI → CMASS | 84,901 | +0.0224 ± 0.0050 (0.0000273) | +0.0042 ± 0.0037 (0.128) |

The first two positive associations survive widening duplicate removal to 10″ in magnitude (+0.0224, +0.0226). The projected counts themselves increase by +0.033 ± 0.017 and +0.044 ± 0.010. The corresponding distant counts change by −0.0024 ± 0.0025 and −0.0022 ± 0.0015. In an optical comparison above +25° the close-count changes are +0.0056 ± 0.0091 and +0.0158 ± 0.0067. Holding projected counts fixed there gives +0.0037 ± 0.0064 and +0.0056 ± 0.0049. There is little evidence here for a change in redshift composition once the extra projected count is known.

![Adding counts from the other survey to the optical strata](../figures/width_union.png)

*The highlighted row adds the number of B-only companions close in redshift. The bottom row additionally fixes the number projected. Matching changes the leverage and sometimes removes entire cells with no usable variation. [Vector figure](../figures/width_union.pdf).*

The separately planned test added **exact $k_B$** to the original A counts, including $k_B=0$. Four one-sided tests of residual association use a second Holm family.

| Centers | ACT incidence, percentage points | Adjusted p | $10^9 b_y$ | Adjusted p |
|---|---:|---:|---:|---:|
| CMASS | +0.611 ± 0.153 | 0.000146 | +44.9 ± 17.5 | 0.00554 |
| DESI | +0.636 ± 0.099 | $3.17\times10^{-9}$ | +39.0 ± 12.9 | 0.00287 |

Adding this one count changes the incidence slopes by −0.425 ± 0.096 and −0.330 ± 0.072 points, and the pressure slopes by −18.9 ± 8.3 and −9.1 ± 6.7 in the table units. These are paired differences with shared regional errors. Removing a CIB spectrum gives +22.9 ± 18.3 and +39.5 ± 13.9. With **both** $k_B$ and $N_B$ held fixed, the incidence changes are +0.606 ± 0.188 and +0.550 ± 0.111 points, while the baseline y responses are only +27.0 ± 20.3 and +21.1 ± 15.9. Selection of the ACT catalog, noise, fractional loss of sensitivity and remaining differences in galaxy properties are all relevant to this comparison.

[Counts](../results/width_union_counts.csv), [estimates](../results/width_union_values.csv), [paired differences](../results/width_union_differences.csv), [geographic errors](../results/width_union_geography.csv), [regional influences](../results/width_union_regions.csv).

## Two ways a physical interpretation can fail

**An imperfect second count.** Suppose $H$ is a hidden binary class with probability 0.35, $k_A=1$, $F_A$ is Bernoulli with probability $0.16+0.18H$, $k_B$ is binomial with three trials and probability $0.12+0.40H$, and the response is $H$ plus unit Gaussian noise. All three are independent within H. Exact enumeration gives a response slope of 0.2363 before conditioning on $k_B$ and **0.1395 after**. Only a perfectly informative count such as $3H$ drives it to zero in these examples. A residual slope can result entirely from unresolved differences between systems.

**A shared center.** At fixed positive $k_B$, one A exchange predicts +0.231 ± 0.011 and +0.226 ± 0.012 B wing companions. In the northern sample the slopes are +0.225 ± 0.019 and +0.248 ± 0.018. This agreement is striking, but both differences contain the velocity of the same central galaxy. Draw independent Gaussian velocities of width 600 km/s for the center and two companions. Require both absolute differences to be below 1,500 km/s. At a given central velocity the two wing indicators are independent. Averaging over that velocity gives a difference of **0.07108** in the B wing probability between A wing and core cases by Gaussian quadrature. Give each companion its own independent center and the result is zero. Simulations give 0.07019 ± 0.00056 and −0.00062 ± 0.00053.

These examples demonstrate non-uniqueness. Neither is calibrated to the surveys, so subtracting these numbers from the observations would be unjustified. They motivate a test using four distinct spectra with no preferred center.

## Reproduction

Use the [bounded stages](../research/storage.md) in order. [Simulation output](../results/width_union_simulation.csv) includes the seed, analytic targets and Monte Carlo errors for 1,024 realizations of 4,096 draws each. The [numerical implementation](../src/actx/width_union_stats.py) and [geographic regression](../src/actx/width_moments.py) accompany the tables. Catalog and map contrasts across these studies share galaxies, sky and prior choices. The p values describe the named families. They do not cover the whole research program.
