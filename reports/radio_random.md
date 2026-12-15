# A radio cut can produce a Compton-y stack at random positions

14 December 2026 · Z61 · [Prediction before the random-position test](../research/radio_random_plan.md) at `c0187f2` · [Galaxy comparison](radio_aperture.md) · [Methods and reproduction](radio_veto_method.md)

**Requiring no NVSS source inside a 2.1′ disk raises the compensated ACT y signal at random positions by (24.2 ± 0.6) × 10⁻⁹.** At matched DESI luminous red galaxies the increase is (21.6 ± 1.5) × 10⁻⁹. Subtract the change at randoms and the residual is **(−2.6 ± 1.4) × 10⁻⁹**. At this radius the raw increase alone is weak evidence for a change in the intrinsic galaxy signal.

The reference positions have no requirement for an actual galaxy at the center. Radio selection can couple them to structure in the map. A mean consistent with zero **before** the radio cut can therefore coexist with a large signal **after** it. We recommend applying the same geometric radio selection at survey random positions and showing both the original and reference-subtracted changes.

## Measure the background after applying the cut

We compare the mean within 2.1′ to the mean from 2.1′ to √2 × 2.1′ on the [ACT plus Planck DR6.02 NILC maps](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html). Both areas must already be clear of ACT source masks. The additional veto uses an **external** [NVSS catalog](https://heasarc.gsfc.nasa.gov/W3Browse/radio-catalog/nvss.html). Reject positions with a radio detection inside the disk, inside the reference ring, or anywhere in the union. No veto means no additional NVSS cut.

Use 693,092 [matched galaxies](radio_aperture.md) and 6,862,618 [random positions](../results/radio_random_support.csv) at the main radius. Randoms come from both [DESI DR1 LRG random catalogs](https://data.desi.lbl.gov/public/dr1/survey/catalogs/dr1/LSS/iron/LSScats/v1.5/). All 388 geographic and depth groups retain weight. Use identical group weights across all four selections, estimating separate conditional means in each. All y values below are in **10⁻⁹**. Errors are one spatial deletion standard error, keeping the shared sky covariance.

|Additional veto|Galaxy mean|Random mean|Galaxy less random|Change in that difference|
|---|---:|---:|---:|---:|
|None|34.16 ± 2.56|≈0.00 ± 0.81|34.17 ± 2.65|–|
|Disk|55.78 ± 2.79|24.19 ± 1.05|31.58 ± 2.80|−2.58 ± 1.43|
|Ring|16.57 ± 2.78|−18.09 ± 0.97|34.66 ± 2.93|+0.49 ± 1.17|
|Both|38.61 ± 2.99|6.17 ± 1.20|32.44 ± 3.07|−1.73 ± 1.88|

![Application of the same radio cut to galaxy and random stacks, changes in the means, radius dependence and displaced tests](../figures/radio_random.png)

Panels a–c use the same symbols. Panel d compares the effect of the disk veto with that of the ring veto on randoms. Shift the **veto position** by 12′ for the last two points. Each interval shows ±1.96 spatial deletion errors. The two random halves share a map. [PDF](../figures/radio_random.pdf)

## Six planned tests

[Tests](../results/radio_random_test.csv) use two-sided regional sign reversals and Holm adjustment for six comparisons. The following are pointwise 95% paired bootstrap intervals in 10⁻⁹ for y and nK for temperature.

|Change|Estimate|Interval|Adjusted p|
|---|---:|---:|---:|
|Random y, disk veto|+24.20|+23.08 to +25.29|0.00006|
|Random y, ring veto|−18.08|−19.03 to −17.17|0.00006|
|Random y, joint veto|+6.17|+4.64 to +7.69|0.00006|
|Galaxy less random y, disk veto|−2.58|−5.35 to +0.23|0.147|
|Galaxy less random y, ring veto|+0.49|−1.79 to +2.74|0.670|
|Random tSZ-deprojected T, disk veto less ring veto|−46.09|−56.12 to −35.86|0.00006|

The four small adjusted values reach the resolution of the simulation. We specified the expected signs on randoms **after** seeing the galaxy results. The conditioning is new in this series, although the same maps and catalogs have supported earlier analyses. The two large adjusted values for the paired residuals do not establish equivalence. For example, a disk-veto decrease of 5 × 10⁻⁹ is still within the interval.

## Checks that change the interpretation

**It is a local effect.** On randoms the y difference between the disk and ring vetoes is +42.28 ± 0.73. Move the catalog queries 12′ west or east while keeping the measurement fixed and it becomes −0.12 ± 0.53 and +0.31 ± 0.67. Two seeded halves of the reference catalog give +42.04 ± 0.82 and +42.54 ± 0.85. Survey weighting gives +42.00 ± 0.83. [Larger sky blocks](../results/radio_random_coarse.csv) preserve the two opposite signs. The simple geographic and depth match does not match actual local source density.

**The reference ring matters.** On randoms, the disk veto raises mean y within the disk by 6.70 ± 1.67 while lowering the ring by 17.49 ± 1.40. At galaxies the disk changes by −0.14 ± 2.78 and the ring by −21.75 ± 2.09. Even after reference subtraction the individual [disk and ring terms](../results/radio_random_profile.csv) change by −6.84 ± 2.18 and −4.25 ± 1.63. Their difference is much smaller. A compensated statistic can conceal changes shared by both regions.

**The response depends on scale and map.** At 1.2′ the change for galaxies less randoms under the disk veto is +6.72 ± 1.20, compared with −3.42 ± 1.57 at 2.4′. The selected galaxies change with aperture. At 2.1′ the random joint-veto shift is +7.12 ± 0.84 in CIB-deprojected y and +22.07 ± 1.13 with triple deprojection. These products differ in angular transfer. Random temperature without an external cut is −52.9 ± 7.0 nK and single-deprojection y is −3.10 ± 0.91. These nonzero baselines warrant further checks of the ACT mask itself.

## Scope

[Radio-associated SZ measurements](https://arxiv.org/abs/1310.8281), [recent locally bright galaxy stacks](https://arxiv.org/html/2607.08721v1), [ACT and DESI DR1 optical-depth work](https://arxiv.org/html/2609.08939v1) and [mask correlations with cosmological fields](https://arxiv.org/abs/2109.13911) motivate this measurement. Our result quantifies an additive reference for specific cuts on these public maps. It does not give the bias of a single-frequency analysis, another galaxy sample or another pipeline. We have not established priority.

Radio emission, real hot gas, clustering, unrelated emission, source selection and map filtering can all contribute. Ordinary survey randoms probe a conditional mean over available sky. They do not restore an unobserved galaxy or remove effects specific to the selected galaxies. A common additive reference also cancels algebraically from the [balanced environmental gap](radio_aperture.md), which is a different estimand. The shift of the galaxy average relative to randoms and the change of that gap require separate tests.
