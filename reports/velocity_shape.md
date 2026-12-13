# Do velocity weights change the shape of the ACT temperature profile?

**Z17 · 13 December 2026 · Exploratory analysis of archival sky**

The temperature signal at DESI luminous red galaxies (LRGs) is difficult to explain as a single rescaling of the ordinary galaxy stack. Two foreground components with different selection effects could mimic much of it. Changing the length scale used to estimate motions changes the apparent profile, but our joint test does not resolve a shape difference. At this noise level the test could easily miss a 20% distortion. These data do not yield a calibrated optical depth or an independent discovery of the kinematic Sunyaev–Zel'dovich effect (kSZ).

![Signed temperature on two velocity scales and tests across possible relative amplitudes](../figures/velocity_shape.png)

*The points show two weighted averages of the same sky at the same galaxy positions. Bars are individual 95% regional t intervals. On the right, a ratio is compatible at 95% pointwise confidence wherever its curve is above the dashed line. The tests search all signed ratios, including the infinite limit. The graph shows the informative positive range. [Vector figure](../figures/velocity_shape.pdf).*

## Sky and measurements

The kSZ effect couples temperature to the electron momentum along the line of sight. A velocity estimate with a larger association with a halo's bulk flow can increase a stack's amplitude. A change of shape can also arise through nonlinear velocity correlations, differing galaxy populations, redshift-space distortions, or foregrounds. This distinction matters for interpreting [recent DESI and ACT results](https://arxiv.org/html/2604.19744v1) and [simulation tests of the bulk flow approximation](https://arxiv.org/html/2607.23339v1).

Use the [Z1 sample and construction](../research/velocity_plan.md). There are 1,137,671 DESI DR1 LRGs at $0.4<z<1.1$ in 216 regions of approximately 6° in the retained ACT footprint. For each galaxy the temperature is the disk mean less an equal-area surrounding annular mean in the [DR6.02 ACT+Planck component maps](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html). We use B, the ordinary blackbody temperature estimate, and T, the temperature estimate with the thermal SZ spectral response constrained to vanish. These maps share data. A strict mask retains 850,982 positions with 9.5′ instead of 3.7′ minimum source clearance. It better protects large apertures. It can also change the population.

The optical proxy $q_i$ sums an antisymmetric function of radial separations weighted by transverse distance. The algorithm removes graph gradients and projects out local position trends, 50 $h^{-1}$ Mpc radial bins and observing classes. It normalizes to unit RMS within each sky region. A positive value roughly favors a galaxy behind an excess of nearer galaxies. The primary choice combines Gaussian kernels at 12, 24 and 48 $h^{-1}$ Mpc. The separate 12 and 48 kernels provide the short and long comparisons. They overlap in the pairs they use. These are signed weights, with no conversion to km/s. We use $N^{-1}\sum_i q_i T_i$ and its B counterpart. The strict test retains the original scores.

## Joint tests without a distinguished aperture

Consider two rows of estimated signals $u,v$ with paired regional contributions. If one profile and two different gains explain both rows, there is an angle satisfying $u\cos\phi-v\sin\phi=0$ in expectation. For each angle, use the full covariance of this difference across all radii and maps. Compare its quadratic form Q to a Hotelling reference retaining the full number of coordinates. Maximize the p-value over the angle. This is conservative for a valid fixed-angle test, even with a weak denominator. The calibration with a finite number of heterogeneous regions is approximate.

We invert this test using a quadratic matrix pencil on two ratio charts. For a second calculation we flip signs of whole regional contributions. The resulting sign tail can jump as the assumed gain changes. We bound the maximum over every angle by adaptive subdivision, retaining a conservative upper endpoint if the search stops. This check requires joint sign symmetry of independent regions at the hypothesized gain. The [derivation and validation plan](../research/velocity_shape_checks.md) gives details and prior work on multivariate ratio inference. See [projection code](../src/actx/profile_ratio.py) and [sign test](../src/actx/profile_sign.py).

| LRG question | Q | Coordinates | Hotelling p | Holm p | Sign p, upper |
|---|---:|---:|---:|---:|---:|
| Short and long, B | 10.64 | 5 | 0.0682 | 0.205 | 0.07782 |
| Short and long, B and T jointly | 14.28 | 10 | 0.197 | 0.394 | 0.22744 |
| Primary signed and ordinary, B and T | 55.11 | 10 | 6.47 × 10⁻⁷ | 2.59 × 10⁻⁶ | 1/131,072 |
| Primary signed B minus T equals zero | 1.38 | 5 | 0.929 | 0.929 | 0.93042 |

The [four-question family](../research/velocity_shape_plan.md) was defined after earlier work on these samples, including inspection of the primary profiles. The third test checks an expected mismatch. The sign calculation includes 131,071 random draws and the observation. Its smallest possible p is a resolution floor. These apertures are strongly correlated. No per-radius fluctuation can be interpreted in isolation.

For B the short-to-long ratio minimizes Q at 0.942 and has a 95% compatibility set [0.744, 1.180]. For the joint B and T fit the set is [0.450, 1.678]. These are conditional tests of a single ratio, and a near-rejection can make such a set look misleadingly narrow. For B the stricter mask gives p = 0.0527. Varying the grouping of original regional contributions out to 36° yields p from 0.0094 to 0.218 on the original mask. The B comparison in 1,364,799 DESI ELGs and 300,706 CMASS galaxies gives p = 0.535 and 0.967. Their signed signals are weaker. Their joint ordinary-stack tests give p = 0.562 and 0.093.

## Distinguishing weak sensitivity from agreement

![Rejection frequencies for an imposed profile distortion and for a signed template versus the ordinary mean stack](../figures/velocity_shape_power.png)

*Left, Hotelling tests on independent sign perturbations of centered LRG contributions. The dashed line marks the nominal 5% level. Right, the continuous sign test on a second simulated contrast at different geographic resolutions. Bars use 1.96 Monte Carlo standard errors. A rate of 100% means all 512 trials rejected, with zero plug-in error. It does not guarantee perfect power. [Vector figure](../figures/velocity_shape_power.pdf).*

- With equal independent Gaussian regions, the B-only size at a common profile was 2.29%. Imposing a 20% suppression at 1.5′ tapered to zero at 6′ raised it to 2.39%. With empirical sign perturbations the numbers were 2.34% and 2.88%. Even a 75% central change gave only 7.71% rejection in the latter model. The free relative gain can absorb much of a smooth distortion. There were 2,048 replications per configuration.
- In a stress case with 30% of the noise variance shared by all regions in a 12° group, the common B test falsely rejected 16.6% of the time and the joint temperature test 33.8%. This deliberately injected alignment is not an estimate of actual sky correlations. It limits physical interpretation of the regional p-values.
- For the ordinary-stack comparison the ten-component sign test falls from 99.8% detection of an injected common blackbody template with 216 regions to 61.1% with 27. At 27 regions the sign and Hotelling rejection rates under a true scalar gain were 2.54% and 8.98%. On the real sky the sign p-values at the two 24° origins were 0.0673 and 0.1013, in contrast with the small 6° value. With only 16–18 regions at 36° we omitted the ten-component gain estimate because the joint 20-dimensional covariance is singular.
- At 1.5′ alone the two-map test recovers all 512 injections even with 16 regions. On the actual sky the 1.5′ and 2.1′ sign tests pass correction over all five radii with 6° regions. Requiring persistence across all nine geographic grids before Holm over radii gives 0.0682 and 0.240. The corresponding 1.5′ strict-mask p is 0.0960. The ordinary-stack mismatch is most visible on small apertures, and its strength depends on the error model.

## A foreground counterexample

![A two-component example compared with the primary signed measurements in both temperature maps](../figures/velocity_shape_mixture.png)

*Points are primary signed stacks with individual 95% intervals. Dashed lines are a counterexample calculated from the ordinary means at those same positions. Lines and points are correlated. [Vector figure](../figures/velocity_shape_mixture.pdf).*

Suppose two components have B and T responses $(-1,0)$ and $(0.4,1)$, respectively, with free compensated profiles. Let the signed-to-ordinary ratios of their weights be −0.18 and +0.11. Then the signed predictions from the ordinary means are

$$S_B=-0.18\,\bar B+0.116\,\bar T,\qquad S_T=0.11\,\bar T.$$

For either target gain g one realization assigns relative brightness $1+(g-\bar q)(\mathrm{sign}(q)-\overline{\mathrm{sign}(q)})/\mathrm{Cov}(q,\mathrm{sign}(q))$. Its mean is one and its q-weighted mean is g. All weights are positive. The component ranges on the original sample are 0.760–1.241 and 0.853–1.147. At 1.5′ the predictions are 39.1 and 34.7 nK against observed 40.4 and 44.4 nK.

We chose the coefficients after examining the data. They are illustrative and have no calibrated frequency interpretation. The counterexample uses compensated observables, with no requirement that two real sky fields produce these radial profiles. On the full sample, Q = 18.98 for ten components with 6° regions, near the pointwise cutoff 19.59. At 12° both origins give sign p below 0.04. The prediction for T runs low at large radii. On the strict mask Q = 4.21 at 6°. These numbers measure discrepancies for a constructed example. Their formal p-values are not valid model selection tests after fitting by inspection.

The example exposes a limitation of the simple proportionality null. It also makes a falsifiable prediction. A response that depends solely on the sign of q cannot explain systematic variation **within** either sign.

## Reproduction

[Regional profiles](../results/velocity_shape_profiles.csv), [tests](../results/velocity_shape_values.csv), [gain sets](../results/velocity_shape_gain.csv), [geographic checks](../results/velocity_shape_geography.csv), [sign bounds](../results/velocity_shape_signs.csv), [simulations](../results/velocity_shape_simulation.csv), [coarse-region calibration](../results/velocity_shape_coarse.csv), [individual apertures](../results/velocity_shape_radii.csv), [persistence](../results/velocity_shape_persistent.csv), [two-component residuals](../results/velocity_shape_counter.csv), [weights](../results/velocity_shape_tilt.csv) and [protected stages](../research/storage.md). All 510 matched prior responses and errors agreed within $5\times 10^{-13}$ in stored units. These are additional tests on existing ACT, Planck and spectroscopic data.
