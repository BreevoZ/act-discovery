# How much redshift agreement is expected from two superposed pairs?

**Checkpoint of Z16a–e, 13 December 2026.** The telescope footprint here defines a sample of spectra. The primary sign statistic uses those spectra. The separate gas test uses ACT+Planck.

A model built from **independent galaxy pairs** predicts 56% of the centered redshift sign score on high-redshift luminous red galaxies in the ACT area. The 95% Fieller set is 45–74% conditional on that model. The remaining optical excess is stable to changing the grid and to several geographic checks there. Evidence for transfer to a separate northern area is sensitive to unusually deep patches. We find **no clear additional ACT pressure association**. This work does not establish a physical four-body effect or a new population of objects.

![Measured versus predicted terms for two redshift ranges and two sky areas](../figures/pair_projection_scores.png)

*Scores per 100 units of grid exposure, with individual regional t intervals. High and low refer to DESI DR1 luminous red galaxies at 0.75–1.10 and 0.40–0.70. The ACT area and northern area above +25° use disjoint positions. [Vector figure](../figures/pair_projection_scores.pdf).*

## Measurement and failures

Start with the [two disjoint comparisons](disjoint.md) in a quartet of spectra with all six angular distances in [1.5′,8′). The closest angular matching minimizes squared chord length. Each of two cross-comparisons uses every galaxy once and orients both differences from one angular pair to the other. Restrict the four spectra to one 6° sky cell. Use near and far absolute differences of 750–2,500 and 4,500–6,250 km/s in $c\ln(1+z)$. The redshift separations can include real distances, motions and measurement errors.

For a signed band matrix G on a 125 km/s grid, use half weight at both boundaries. For each galaxy subtract the full sample velocity histogram q from its unit bin vector e. The kernel $H_{ij}=(e_i-q)^T G (e_j-q)$ averages to zero against an independent endpoint drawn from that marginal. Sum products of H on the two disjoint edges. Normalize by W, the uncentered absolute grid exposure. A centered score is no longer a probability. For the pressure score, also center the product of e with the 2.1′ compensated aperture y and symmetrize over which endpoint carries the mark.

For each division of a quartet into two independent pairs, assume exchanges within each pair are equiprobable. If that division is the angular winner, two cross-products enter with a positive coefficient. For either other winner one cross-product enters negatively and the mean of the within-pair product vanishes. The resulting coefficient is $3p-1$ for angular win probability p including ties. Integrate the [measured pair distributions](../research/pair_projection_plan.md) in 13 half-arcminute bins against this angular weight. The primary reference uses survey random positions with local depth normalization. The [local version](../research/local_pair_plan.md) measures pairs on opposite sides of an 8′ gap within each cell and applies the prediction to the whole cell. It limits the bias from averaging different pair abundances over a large area.

This is related to [subtraction of disconnected galaxy correlations](https://arxiv.org/abs/2108.01670) and [pair distributions of galaxy marks](https://arxiv.org/abs/2604.00578). Imperfect angular reference, nonuniform selection, depth, heterogeneous marks, angular binning and dependence across subregions can all affect the residual. A physical connected correlation would require stronger assumptions. The [survey selection](https://arxiv.org/html/2405.16593v2) matters. All multiplicity adjustments are local to the recorded questions.

| Near sample | Spectra | Centered score | Local prediction | Residual ± regional SE |
|---|---:|---:|---:|---:|
| High, ACT | 576,659 | 0.05043 | 0.02832 | +0.02211 ± 0.00614 |
| High, north | 260,232 | 0.04828 | 0.02682 | +0.02146 ± 0.00905 |
| Low, ACT | 459,304 | 0.04897 | 0.02704 | +0.02192 ± 0.01129 |
| Low, north | 203,833 | 0.04801 | 0.02766 | +0.02035 ± 0.01312 |

The original high-redshift ACT-area residual after **pooled** pair modeling was 0.02275 ± 0.00610, adjusted p = 0.000983. Using the local fit gives adjusted p = 0.00158 in its separate family of four. With observed galaxy angles as the reference the local result falls to 0.01312 ± 0.00612. The local far residual is −0.00934 ± 0.00800. Far residuals in both low-redshift samples are positive. They argue for caution in attributing any near residual to a single bound system.

The [northern transfer](../research/pair_transfer_plan.md) passes its primary one-sided t test (p = 0.00964). Both lower-redshift forecasts fail Holm correction with p = 0.0534 and 0.0618. The following [post hoc leverage investigation](../research/regional_sign_plan.md) limits confidence in the northern result.

![Influence against tile depth and seven regional refits](../figures/pair_projection_leverage.png)

*Left, each point is a 6° region. Size increases with W. The vertical coordinate includes the first-order change in the fitted marginal. Right, individual 95% intervals using regional t errors and [inversion of sign flips](../src/actx/regional_sign.py). The latter approximates symmetric independent regional contributions. [Vector figure](../figures/pair_projection_leverage.pdf).*

- In the high-redshift ACT area the sign-inverted 95% interval is [0.0100,0.0344]. In the north it is [−0.0034,0.0370]. The northern one-sided sign p is 0.0402 in 6° groups and exceeds 0.05 in every coarser check. Effective support by inverse squared fractional weights is 17.5 out of 131 northern regions.
- Three adjacent cells spanning right ascension 216°–237.6° and declination 30°–36° supply 32% of W and 68% of the linearized northern excess. Removing the three leaves 0.0102 ± 0.0119. Removing all 14 regions with at least half the spectra having ≥3 DESI tiles gives −0.0128 ± 0.0125. These deep areas alone give +0.0347 ± 0.0100. Capping exposure and weighting inversely by the fourth power of local galaxy-to-random density both leave weak evidence. These changes alter the sample and cannot identify the cause of the concentration.
- The cells straddle the [imaging boundary](https://www.legacysurvey.org/dr9/files/). Quartets crossing PHOTSYS account for 1.63% of northern near exposure. This check does not exclude an effect within an imaging system.

## Simulation and ACT checks

![Changes in simulations and ACT aperture signals](../figures/pair_projection_calibration.png)

*Left, simulated mean residuals with 1.96 Monte Carlo standard errors. Right, centered ACT+Planck 2.1′ pressure scores before and after the local pair prediction, in billionths of Compton y with regional 95% intervals. [Vector figure](../figures/pair_projection_calibration.pdf).*

The local estimator reduced the simulated bias from varying pair fractions across regions from 0.01357 ± 0.00099 to 0.00100 ± 0.00097, retaining the injected four-member residual of about 0.0485. Some nominal 5% tests rejected 7.8% of 256 synthetic catalogs. The finite simulations are mechanism tests. The first, separate, 2,304-catalog calibration had a region-label bug, archived in commit 33ee0c4. The correction (0d2e015) verified every covariance against the direct regional sum and preserved every point estimate. The survey region labels were checked separately.

For the near band the pressure residual was +2.49 ± 5.35 billionths of y at high redshift and −0.38 ± 11.27 at low redshift. Neither far pressure residual was significant. Different CIB constraints in the pooled prediction did not resolve a signal. The [component maps](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) share inputs and differ in filtering. Optical evidence cannot on its own be taken as evidence of gas pressure.

## Does the northern result predict the ACT depth dependence?

**Both optical predictions fail.** We [fixed the rule](../research/pair_depth_plan.md) after seeing the north and before these fits on the ACT area. In each redshift sample, 61 of 216 cells had at least half of their galaxies covered by three or more tiles. At high redshift these cells supplied 48% of the spectra and 81% of near grid exposure. The corresponding figures at low redshift were 47% and 79%. We refitted the redshift and pressure marginals in every arm.

![Sign and pressure residuals by survey depth and with capped and density weights](../figures/pair_depth.png)

*Each point shows the near residual after subtracting the local two-pair estimate. Bars are individual 95% regional t intervals. Deep and other cells have disjoint positions in each sample. The remaining rows use overlapping data. The north supplied the split rule. There is no northern microwave measurement here. [Vector figure](../figures/pair_depth.pdf).*

| Deep minus other, ACT | Sign residual | One-sided adjusted p | Pressure residual in $10^{-9}y$ | Two-sided adjusted p |
|---|---:|---:|---:|---:|
| High | −0.00890 ± 0.01272 | 1 | +0.53 ± 12.60 | 0.966 |
| Low | −0.01337 ± 0.02627 | 1 | −41.39 ± 21.83 | 0.119 |

The uncertainties combine disjoint regional influences with Welch degrees of freedom. Holm correction is separate for sign and pressure. The low-redshift pressure contrast has t from −2.47 to −1.76 across the original and eight coarser geographic checks. We retain its planned result. Two diagnostic variations also deserve caution. The high-redshift **far** sign difference was −0.0451 ± 0.0217. Capping exposure changed the low-redshift near pressure residual by +8.26 ± 3.65 billionths of y. There were many diagnostics.

At high redshift the deep and remaining ACT-area optical residuals were +0.02040 ± 0.00716 and +0.02930 ± 0.01051. Capping near exposure at the regional 90th percentile or weighting by inverse fourth power of local galaxy-to-random density gave +0.02263 ± 0.00588 or +0.02284 ± 0.00673. Their paired changes were +0.00052 ± 0.00133 and +0.00073 ± 0.00411. The latter weighting increased the effective number of regions from 65.6 to 113.1. **The excess in the ACT footprint survives this check.** A concentration in deep regions like that seen in the north is a poor empirical description here. The samples differ in many respects beyond depth. None of these tests validates the independent-pair model as a complete physical null.

## Audit trail

- [Pooled results](../results/pair_projection_values.csv), [sensitivity](../results/pair_sensitivity_values.csv), [mocks](../results/pair_simulation.csv).
- [Local results](../results/local_pair_values.csv), [ratios](../results/local_pair_fraction.csv), [second simulations](../results/local_pair_simulation.csv).
- [Transfer tests](../results/pair_transfer_values.csv), [geographic errors](../results/pair_transfer_geography.csv), [inverted intervals](../results/regional_sign.csv), [depth](../results/north_leverage_depth.csv), [refits](../results/north_leverage_cuts.csv), [imaging](../results/north_leverage_photometry.csv).
- [ACT depth contrasts](../results/pair_depth_values.csv), [geography](../results/pair_depth_geography.csv), [exposures](../results/pair_depth_support.csv) and [scores](../results/pair_depth_regions.csv).
- [Research log](../research/log.md), [continuation](../research/CONTINUE.md), [protected operation](../research/storage.md).
