# How much of the pressure between galaxy groups comes from other catalog entries?

**Working paper · Experiments I, J and K · 12 December 2026**

We developed compact filters for a scalar field on the sphere that reject independent circular profiles around each of two objects. Higher orders remove their dipoles and quadrupoles. A further version also rejects any circular signal at the midpoint. We applied these filters to Compton $y$ in ACT and Planck data and to a point process of optical groups. The principal result is a limitation on interpretation. A significant first-order pressure contrast becomes statistically inconclusive after allowing for the circular pressure expected from **other** catalog entries. Angular information alone has little power to distinguish a narrow bridge from the combined effects of an extra group, offsets and ellipticity in these data.

On 29,074 spectroscopically nearby pairs and 29,306 control pairs with common support, the order-one near-minus-control contrast is **$(3.96±1.46)×10^{-8}$ in Compton $y$**. A geographically cross-fitted catalog projection gives $(1.41±0.27)×10^{-8}$. Their paired difference, including training uncertainty, is $(2.55±1.43)×10^{-8}$ with nominal 95% interval $[-0.27,5.36]×10^{-8}$. A wide range of fractions is allowed. The order-three pressure test and all four specified midpoint-canceling tests are null. Interpreting this measurement as a detection of diffuse intergalactic gas would require evidence we do not have.

These results use overlapping sky, locally defined test families and exploratory choices specified in the [research record](../research/log.md). The mathematical construction and application together are candidates for a methods contribution. There is no assertion of priority. See also the [X-ray and cluster morphology study](findings.md).

## Background

The thermal Sunyaev–Zel'dovich effect integrates electron pressure along the line of sight. A peak in a pair stack can include the extended halos of the two selected groups, other halos or genuinely intergalactic plasma. [Tanimura et al.](https://arxiv.org/abs/1709.05024) and [de Graaff et al.](https://arxiv.org/abs/1709.10378) studied stacked galaxy pairs with Planck. [Isopi et al.](https://arxiv.org/abs/2410.14404) studied individual and stacked ACT-selected massive cluster pairs. Our sample is optically selected and the observable is a signed spatial contrast. Peak amplitudes from those studies are not directly comparable. [Lokken et al.](https://arxiv.org/abs/2107.05523) and [their subsequent ACT analysis](https://arxiv.org/abs/2409.04535) develop the complementary idea of stacking along large-scale structure orientations.

There are close precedents for canceling unwanted circular fields in **shear** measurements of filaments, including [Clampitt et al.](https://academic.oup.com/mnras/article/457/3/2391/2588926) and [Xia et al.](https://arxiv.org/abs/1909.05852). Compensated aperture multipoles have a long history, e.g. [Schneider & Bartelmann](https://academic.oup.com/mnras/article/286/3/696/985441). Redshift-weighted three-point statistics are discussed by [Linke et al.](https://arxiv.org/abs/1909.06190). Closely related stellar-mass studies compare real and projected pairs, e.g. [Yang et al.](https://arxiv.org/abs/2001.10943). The specific question here is how to cancel arbitrary low angular modes independently about two spherical centers in a **scalar** field, then reject any additional radial midpoint emission and measure the loss in sensitivity.

## A compact family of angular contrasts

Let the true angular separation be $d=2c$. Work in Cartesian coordinates on the unit sphere with the midpoint on the positive $Z$ axis and the pair along $X$. Let $u,v$ be the cosines of the angular distances to the two endpoints. On each side of the pair plane the change in area is proportional to $|Y|$ when going from solid angle to $du$ times $dv$. At fixed $u$, $v$ is affine in the cosine of the azimuth about the first center. Therefore a cosine mode of order $m$ is polynomial of degree $m$ in $v$. The sine modes cancel by reflection.

Define a potential $F=|Y|^{4p-1}G$ inside a midpoint cap, and take the filter proportional to $|Y|$ times the mixed derivative of order $p$ in each of $u$ and $v$. The Jacobian cancels in the integral. Integrating by parts $p$ times removes the polynomial through degree $p-1$ on every individual ring, with identical reasoning at the other endpoint. The power of $|Y|$ ensures all necessary boundary terms vanish, yet leaves finite response on the axis. Use the chord-squared cap coordinate $s=[2\sin(r/2)/h]^2$ for angular distance $r$ from the midpoint, $h=2\sin(H/2)$, $x=X/h$, $w=Y^2/h^2$, $\kappa=[h/(2\tan c)]^2$, and $G=(1-s)^{2p+3}$ inside $H=d$. The central-value-normalized weight can be evaluated as

$$
 K_p=\frac{\sqrt{w}}{C_p}(\partial_s^2-\kappa\partial_x^2)^p
 [w^{2p-1/2}G] .
$$

$C_p$ is the product of the first $2p$ positive half-integers. All derivatives are evaluated algebraically. Multiplying the potential by $x^2-w/(4p+1)$ produces a second family with zero response to any radial function at the midpoint. This follows from writing the modified potential as a derivative along $x$ at fixed $s$, which commutes with the original operator. The [full derivation](../research/two_centers.md), [midpoint extension](../research/midpoint_plan.md) and [implementation](../src/actx/two_center.py) give the boundary conditions and normalization.

![Six signed weights on spherical pair apertures](../figures/pair_filters.png)

**Figure 1.** Small-angle limits of the six filters, individually scaled to their peak absolute weight. Dots mark the two groups. Red regions enter positively. Blue regions enter negatively. The lower row is insensitive to circular emission at the midpoint.

Order one removes arbitrary round profiles. Order two also removes any dipole, including the leading effect of a displaced center. Order three additionally removes any quadrupole and the second-order term from translating a circular profile. These are continuum statements. An isotropic beam preserves the angular modes. Noncircular beams, spatially varying filtering, incomplete sky, unrelated foregrounds and higher-order distortions can violate the intended separation. The filters also discard much of the signal of interest. [Measured transfer functions](../results/sky_signatures.csv) for a narrow template below illustrate the cost.

## Sample, map and uncertainty

[Wen & Han (2024), Table 2](https://arxiv.org/html/2404.02002v1) supplies 1,581,179 systems from the DESI Legacy Imaging Surveys. Both endpoints must have the spectroscopic flag, $0.08≤z≤0.70$, separation 8–50 arcmin, and $1≤η=d/(θ_{500,a}+θ_{500,b})≤4$. Each angle uses the supplied physical radius at its own redshift, flat cosmology $H_0=70$ km/s/Mpc and $Ω_m=0.3$. Spectroscopic flags describe redshifts. Cluster identification relies on photometric membership with a wide slice and duplicate removal. Stellar-mass-based mass estimates are proxies. Pair selection is not independent of apparent neighbors. We use each unordered pair once and allow shared endpoints.

Use the [ACT DR6.02 NILC Compton-y product with modeled CIB deprojected](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html), target beam 1.6 arcmin FWHM. The wide mask must exceed 0.99 everywhere within $1.1d+1.5$ arcmin about the midpoint. The older [ACT component-separated maps](https://lambda.gsfc.nasa.gov/product/act/actadv_dr6_compton_maps_info.html) have different pixel centers. We respect each FITS header. Each pressure contrast is the positive-weight mean minus the absolute-negative-weight mean over native pixels with solid angle weighting. This normalization rejects constants exactly on a finite grid. Direct spherical tests, independent pixel quadrature and [mock skies](../results/bridge_pixels.csv) test the implementation.

The [I design](../research/bridge_plan.md) defines nearby as apparent $c_{light}|\log[(1+z_a)/(1+z_b)]|<1500$ km/s and control as 6000–12,000 km/s. Geometric mean mass in $10^{14}$ solar masses capped at three weights each pair. Match the two groups across bins of $η$, redshift, separation and geometric mean mass. A stratum with total weights $A,B$ contributes its difference of weighted means with weight $AB/(A+B)$. Of 58,384 eligible pairs, four near pairs get zero weight. The [balance table](../results/bridge_balance.csv) records remaining differences including the secondary member count. Uncertainties include recalculation of common weights. Main I tests use clustered sandwich errors in approximately equal-area 6° sky cells at pair midpoints, 215 occupied, Student reference with 214 degrees of freedom, Holm correction across $p=1,3$. Geographic bootstrap refits, 19,999 replicates, provide an alternative. Geographic errors allow repeated objects within a cell. Correlations across cells, survey depth gradients and long-wavelength fields may remain.

![ACT and model stacks of nearby minus control pairs](../figures/pair_sky.png)

**Figure 2.** Each pair is rotated with the higher proxy mass on the left. Panels a and b show ACT. Panel c is their difference. Panels d and e show the differences predicted from the endpoints alone and from all other catalog entries. Panel f subtracts both from c. Color scales differ, with an inverse-hyperbolic-sine stretch in a and b. For display, interpolate within $0.9d$ and remove a constant from $0.75$–$0.9d$. The first two panels use identical scales. These unsymmetrized maps show why a visible excess is ambiguous. Notice the endpoint residual and the concentration of the predicted third-group signal between the two positions. Statistical tests use the original native pixels.

## What survives the nulls?

All entries in the following table are near-minus-control contrasts in $10^{-8}$ Compton $y$. The [original estimates](../results/bridge_primary.csv) use the I sandwich calculation. [Prediction and residual](../results/sky_jack.csv) use geographic deletion with training refitted. Parenthesized values are within-family, two-sided Holm p-values. The second order was exploratory. The order columns measure different angular projections.

| Component | Order 1 | Order 2 | Order 3 |
| --- | ---: | ---: | ---: |
| ACT | 3.96 ± 1.46 (0.014) | 2.34 ± 0.96 | 0.94 ± 0.85 (0.272) |
| Catalog prediction | 1.41 ± 0.27 | 0.52 ± 0.17 | 0.18 ± 0.10 |
| Paired residual | 2.55 ± 1.43 (0.151) | 1.82 ± 0.97 | 0.76 ± 0.85 (0.373) |

For order one the observed nearby and control means are +3.42 and −0.54. The bootstrap interval on the difference is [1.11,6.81]. With [different map products](../results/bridge_maps.csv), the result is 4.00 ± 1.46 on ordinary DR6.02 and 3.31 ± 1.53 on the older ordinary map. The older deprojection including the CIB spectral-index derivative gives 2.35 ± 2.12. The map products share the sky and much of the data. The first-order odd control is 0.43 ± 1.34. The tSZ-nulled temperature result is 0.053 ± 0.166 µK, with an exploratory second order of 0.169 ± 0.081 µK. This is a foreground diagnostic, not a calibrated correction to $y$.

A seeded disjoint-endpoint selection gives 4.55 ± 1.71. The lowest velocity bin below 750 km/s gives 4.44 ± 1.52. Removing any third WH24 entry inside $0.25d$ of the midpoint gives 0.65 ± 2.08. This removes more than half the weighted pairs. Changes in sample and precision make a removal test alone insufficient. See [sensitivity](../results/bridge_sensitivity.csv) and [occupancy decomposition](../results/bridge_decomposition.csv).

![Matched ACT pressure and third point contrasts](../figures/pair_measurements.png)

**Figure 3.** Left, full-refit jackknife errors on all six pressure contrasts. Right, the two-center kernels summed over additional optical detections, scaled by 1,000. Error bars represent one standard error. The odd diagnostic is weighted by the signed transverse coordinate in aperture units, so its scale differs. The far-redshift diagnostic counts both photometric and spectroscopic entries more than 0.06 away in log-redshift from both endpoints.

### Conditional optical structure

Under uniform selection and isotropy, the conditional expectation of a mean-centered third field $g$ at two tracer positions has numerator $⟨δ_1 g⟩+⟨δ_2 g⟩+⟨δ_1δ_2 g⟩$ and denominator $1+⟨δ_1δ_2⟩$. The two-point contributions are radial around one endpoint each, hence drop out. The result is a weighted projection of the mixed three-point term in that ideal limit. Blending, environment-dependent completeness, correlations of the selection windows and survey gradients can violate the argument.

Protocol [J1](../research/third_plan.md) sums the unblurred $K_p$ with central weight one over additional spectroscopic groups within 1,500 apparent km/s of either endpoint. This gives effective count contrasts per thousand pairs of **23.86 ± 2.75** at order one and **6.22 ± 2.46** at order three, nominal Holm p-values $2.1×10^{-15}$ and 0.012. Wider pairs, $4≤η≤6$, give 46.63 ± 3.34 at first order. Changing to a single redshift window around the pair or using disjoint endpoints retains a positive contrast. The [90° rotation](../results/optical_three_point.csv) yields 25.03 ± 2.89, but loses the correct endpoint null. These tests motivated explicit rejection of round midpoint structure.

All four planned [K tests](../results/axis_contrasts.csv) at first and third order on optical groups and pressure are individually consistent with zero, minimum unadjusted p = 0.400. The exploratory second-order optical contrast is positive in the full sample and changes sign for closer pairs. The odd pressure diagnostic in that order is larger than the even measurement. These nulls are costly. For a beam-smoothed narrow bridge with intrinsic transverse dispersion $0.10d$, the mean transfer from peak to first-order contrast falls from 0.372 to 0.157 with the extra midpoint null, and from 0.110 to 0.041 at third order. The samples and assumptions differ between optical point sums and the pressure field.

### Whole-catalog prediction

Simultaneous stacking has been used for the [CIB](https://doi.org/10.1088/0004-637X/779/1/32) and for [group pressure estimates](https://arxiv.org/abs/1710.06856). Our [J2 test](../research/sky_model_plan.md) predicts the signed contrasts of all catalog entries in held-out regions. It does not assign an independent free pressure amplitude to each detected object. Fit three circular beam-convolved Gaussians in each of 40 bins of optical mass, redshift and redshift type. Intrinsic dispersions are 0.12, 0.34 and 0.90 times the catalog angular radius capped at 20 arcmin. Central amplitudes scale as mass times $0.3(1+z)^3+0.7$ within a bin. This scaling is a modeling assumption. Include all components together, with independent offsets in 2° CAR tiles and solid angle weights over 211,117,517 pixels. Use nonnegative coefficients for $y$, with signed fits as a check.

Six 60° right-ascension test regions exclude training tile centers within another 6° on either side. Minimum gap to a test aperture exceeds 4.21° in right ascension. Predictions reduce the [held-out map variance](../results/sky_validation.csv) by 0.89–2.00% relative to a per-tile constant, and negligibly in the tSZ-nulled map. Apply the native integrals to every source contribution, including those just outside the aperture. The [independent order of addition](../results/forward_check_spec.csv) verifies numerical equivalence to filtering a summed image. The model's mean contribution from the two actual endpoints is negligible. Of the $1.41×10^{-8}$ prediction, $0.81×10^{-8}$ comes from other spectroscopic entries close to an endpoint in redshift, $0.07×10^{-8}$ from compatible photometric entries and $0.53×10^{-8}$ from remaining projections. Signed fits, tying the redshift types and excluding the broad basis give [predictions](../results/sky_comparison_spec.csv) ranging from 1.24 to 1.41 in these units.

For uncertainty we refit both model and pair weighting while deleting each of 430 occupied sky cells in the union of the training and pair samples. Tiles and apertures are assigned by center. Errors are approximate, conditional on the model choices. The residual order-one adjusted p-value varies from 0.056 to 0.151 across the three sky grids. The [Fieller interval](../results/sky_ratio.csv) on the prediction-to-observation ratio is 0.19–1.24, despite the point ratio 0.36. This is a ratio of contrasts with a noisy denominator. Interpreting it as a gas fraction would be unjustified.

Within the matching strata, predicted and measured first-order contrasts have [regression slopes](../results/sky_calibration.csv) of 1.05 ± 0.07 near and 0.99 ± 0.08 in the controls. Using the control slope barely changes the residual. But a single region accounts for 58% of the near slope variance. [Removing the top 5%](../results/sky_leverage.csv) by absolute prediction lowers the slopes to 0.80 and 0.86. Average slope agreement leaves room for miscalibration by mass, redshift or environment.

## What could mimic a bridge?

![Endpoint perturbation and bridge template stress tests](../figures/pair_stress.png)

**Figure 4.** Left, coherent offset applied to both endpoints of near pairs only. Right, generalized least-squares fits to all six contrasts. Whiskers show one standard error conditional on the template family. Additional endpoint and midpoint components weaken the constraint. These were exploratory fits after inspection of the contrasts.

The [endpoint experiments](../results/endpoint_response.csv) perturb the trained mean profiles in 58,384 actual pair geometries. Shifting both groups inward by 0.15 times their own radius increases the near first-order mean by $4.29×10^{-8}$. Stretching each along the pair by $\exp(0.10)$ and compressing in the transverse direction by its reciprocal increases it by $3.76×10^{-8}$. Equal perturbations in both redshift groups largely cancel. The first-order shift response at order two and the first-order ellipticity response at order three are suppressed by over six orders of magnitude in the weighted means. The finite effects depend on the imposed shapes. The experiment does not establish that such deformations occur.

A [joint fit](../results/sky_shape.csv) to the residuals gives $χ^2=5.88$ for six degrees of freedom at zero. A Gaussian transverse profile of dispersion $0.10d$, uniform along the segment, with a common intrinsic peak for all near pairs and zero in controls, gives peak $y=(6.69±2.84)×10^{-8}$. Allowing linear offsets and stretches changes this to $(8.18±4.31)×10^{-8}$. Including a round midpoint source gives $(6.37±12.36)×10^{-8}$. A wider bridge is even harder to separate. These exploratory projections highlight the value of nulls and their limitations. Assembly effects, other unlisted halos, diffuse matter associated with listed halos and spatially varying contaminant spectra remain confounded.

## Audit trail

The [analysis log](../research/log.md), [input manifests](../data/acquisition.json), [runtime checks](../research/runtime.md) and [CPU reproduction](../research/reproducibility.md) track data and computations. The repository includes all code, result tables and figure generators. Run the offline stages listed in the [README](../README.md). No raw survey data are distributed here.

## Follow-up on optical selection

The [catalog audit and outer-aperture study](selection.md) locates a sharp window in the public WH24 pair counts and tests both the optical and pressure measurements with two excluded disks. It includes a farther control sample and an independent geometric audit. The main optical excess survives the specified exclusion test. The pressure outside the endpoint regions remains compatible with the catalog prediction.
