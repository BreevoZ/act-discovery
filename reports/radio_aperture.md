# The apparent ACT y response depends on where radio sources are excluded

14 December 2026 · Z60 · [Design before map extraction](../research/radio_aperture_plan.md) at `5dc94f0` · [Survey randoms](radio_random.md) · [Methods](radio_veto_method.md)

**At 2.1′, the mean compensated y of the galaxy sample is higher by (39.2 ± 2.0) × 10⁻⁹ when excluding NVSS detections from the central disk instead of its equal-area reference ring.** Applying the two vetoes changes the set of galaxies entering the measurement. An even larger difference occurs at [survey random positions](radio_random.md). The raw shift cannot be assigned solely to correction of emission associated with galaxies.

A second result concerns spectroscopic environment. At the same projected count of observed neighbors, the near-redshift group has (40.8 ± 4.7) × 10⁻⁹ higher compensated y than the projection group. This contrast persists under the radio cuts. How much the disk cut **changes the contrast itself** is uncertain.

## Same sky distribution, four samples

Start from [DESI DR1 LRGs](companion_mask.md) with 0.45 ≤ z < 1.05 and at least one observed neighbor in the 4′–7′ annulus. Measure the mean of the [ACT DR6.02 NILC y map](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) inside 2.1′ less the mean between 2.1′ and 2.1√2 arcmin. Start with clear ACT pixels around each position. Then apply four different selections using all components in [NVSS](https://heasarc.gsfc.nasa.gov/W3Browse/radio-catalog/nvss.html). References in the literature include [thermal SZ at DESI galaxies](https://arxiv.org/html/2502.08850v2) and [ACT DR6 and DESI DR1](https://arxiv.org/html/2609.08939v1). Their precise estimands and map choices differ from ours.

Near means at least one neighbor with absolute velocity difference ≤ 1,500 km/s. Projected means all have differences ≥ 5,000 km/s. Match the populations on geographic cell, redshift bin, imaging and survey depth, projected count and nearest angular bin. Fix the initial overlap weights for all cuts, retaining strata in which both arms have at least one joint survivor. Use G for near less projected and M for the equally weighted mean of the two arms.

|Reject radio detections in|Near count|Projected count|Near y|Projected y|G|M|
|---|---:|---:|---:|---:|---:|---:|
|Neither|368,660|324,432|54.57|13.76|40.81|34.16|
|Disk|294,258|263,851|72.76|38.80|33.96|55.78|
|Ring|302,218|267,619|36.94|−3.79|40.73|16.57|
|Either|242,115|218,471|55.43|21.79|33.65|38.61|

Values are in 10⁻⁹. Each mean has the same target distribution over [41,073 strata](../results/radio_aperture_sample.csv). Counts are unweighted.

![Galaxy populations before and after a radio cut, disk and annular means and checks](../figures/radio_aperture.png)

Panels a and b show means and changes, using ±1.96 spatial deletion errors. In c compare the gap under additional matching on inner counts, disjoint optical pairs, intermediate velocities replacing the near group, or excluding 10′ around ACT clusters. In d compare the two vetoes. No close ID excludes [mutual radio matches](companion_retention.md) within 10″. The shifted point uses eight displacements. Inside and outside refer to ACT cluster neighborhoods. [PDF](../figures/radio_aperture.pdf)

## Six planned comparisons

The [regional tests](../results/radio_aperture_test.csv) use 236 sky areas. Intervals are pointwise 95% block bootstrap intervals. Two-sided sign tests have Holm adjustment within this table. Use 10⁻⁹ for standard y and nK for tSZ-deprojected temperature T.

|Comparison|Estimate|Interval|Adjusted p|
|---|---:|---:|---:|
|Initial y gap G|+40.81|+31.73 to +49.86|0.00006|
|Change in y gap, disk veto|−6.85|−12.35 to −1.42|0.0756|
|Change in y gap, ring veto|−0.08|−5.12 to +4.94|1.00|
|Change in T gap, disk veto|+2.18|−41.93 to +45.72|1.00|
|Disk veto less ring veto, mean y|+39.20|+35.22 to +43.19|0.00006|
|Disk veto less ring veto, mean T|−19.69|−50.13 to +10.75|0.608|

The two smallest p-values reach the simulation floor. For the change in the y gap a pointwise interval excludes zero but the comparison misses the adjusted threshold. In [larger blocks](../results/radio_aperture_coarse.csv) the adjusted values for that change range from 0.059 to 0.140. The apparent suppression is sensitive to sample definition. Matching as well on observed counts inside 1′ and from 1′ to 2′ changes it to +2.9 ± 3.0.

## Falsification and interpretation

* **Which part moved?** Under disk selection, M increases by 21.61 ± 1.51. The disk itself changes by −0.13 ± 2.78, the reference ring by −21.75 ± 2.09. Selecting against sources in the ring gives a compensated change of −17.59 ± 1.20. The [full profile](../results/radio_aperture_profile.csv) includes those terms by map. The disk-veto enhancement at this radius is largely a consequence of the reference level.
* **Is it only local exposure?** Move each veto 12′ away while measuring at the same galaxies. Averaging the eight [controls](../results/radio_aperture_shift.csv), the exchange becomes −0.69 ± 0.68. The [paired change](../results/radio_aperture_paired.csv) is +39.90 ± 2.25. This disfavors an explanation involving only much larger sky scales.
* **Is the gap spectroscopically localized?** Using intermediate velocity differences in place of near gives +6.1 ± 5.9. One close neighbor gives +27.4 ± 5.3 versus projected, multiple give +70.9 ± 6.7. Matching additional inner angular counts gives +24.7 ± 6.5. Outside 10′ of cataloged ACT clusters the gap is +27.9 ± 4.5. See [all sensitivity estimates](../results/radio_aperture_check.csv). These are overlapping samples with changing support. The contrast cannot separate mass, gas and foreground effects.
* **Do other maps agree?** Single CIB deprojection gives an initial gap of +40.36 ± 5.30 and a disk-versus-ring mean difference of +33.54 ± 2.24. Triple deprojection gives +27.55 ± 5.66 and +13.45 ± 2.02. The three maps have different foreground and angular responses. Agreement in sign is not independent evidence.
* **Does the exchange reverse in clusters?** Inside 10′ of a cataloged ACT cluster, the mean exchange is −27.6 ± 12.0. Outside it is +46.4 ± 2.0. These exploratory, separately matched results use clusters selected with related microwave data. Centering, mass, masks and selection can all affect them. Test this pattern with other cluster positions before using it physically.

These comparisons do not establish that the emission difference is diffuse gas between galaxies, identify galaxy activity, or estimate a global correction to SZ maps. The [random-position measurement](radio_random.md) tests one important source of bias directly.
