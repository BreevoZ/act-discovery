# A radio selection response on separate southern sky

14 December 2026 · Z63 · [Predictions](../research/radio_uniform_plan.md) at 2d62071 · [Counts and response model](radio_count.md) · [Full method](radio_uniform_method.md)

**Uniform sky positions show an increase in compensated ACT Compton y when positions near radio sources are discarded.** In southern sky never used for the [earlier DESI random test](radio_random.md), requiring no 843 MHz SUMSS source within 2.1′ raises the mean by **(17.77 ± 0.49) × 10⁻⁹**. Moving the veto to the adjacent approximately equal-area reference annulus lowers it by **(11.17 ± 0.35) × 10⁻⁹**. Requiring both regions clear produces a smaller increase of **(6.53 ± 0.47) × 10⁻⁹**.

These measurements use sky points without any galaxy requirement. A change after the radio cut can occur without an intrinsic galaxy signal at the center. The result generalizes the earlier finding beyond NVSS and the optical survey sampling. The radio instruments and sky areas differ. The ACT plus Planck map production and analysis code are shared.

## Primary test

Measure the average y in a 2.1′ disk minus the average in the ring out to 2.1√2 arcmin. The starting sky is masked according to the [ACT DR6.02 NILC release](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) as in [Z60](radio_veto_method.md). D drops centers with a catalog entry in the disk. A drops centers with an entry in the annulus. Union drops centers with a detection in either region. All results below are **changes relative to no additional radio cut**, in **10⁻⁹**, except where indicated.

|Region and radio sample|Eligible positions used|D|A|Union|D − A|
|---|---:|---:|---:|---:|---:|
|South, SUMSS|3,166,103|+17.77 ± 0.49|−11.17 ± 0.35|+6.53 ± 0.47|+28.95 ± 0.70|
|South, radio positions queried 12′ away¹|3,166,103|+0.20 ± 0.23|+0.15 ± 0.20|+0.33 ± 0.31|+0.05 ± 0.31|
|North, NVSS|3,490,520|+26.07 ± 0.53|−18.54 ± 0.48|+7.33 ± 0.70|+44.61 ± 0.72|
|North, radio positions queried 12′ away¹|3,490,520|+0.32 ± 0.33|+0.25 ± 0.33|+0.58 ± 0.49|+0.07 ± 0.46|

¹ Average of westward and eastward offsets. Use the same unshifted microwave aperture and coverage mask each time. [All conditional profiles](../results/radio_uniform_profile.csv).

The uncut means are −0.26 ± 0.74 and −1.99 ± 0.92. The [three predeclared southern changes](../results/radio_uniform_test.csv) all have the predicted signs. Their 95% block bootstrap intervals are [+16.82, +18.73], [−11.86, −10.51] and [+5.60, +7.43]. None of 99,999 sign trials is as extreme (Holm-adjusted floor 0.00003). The signs persist for [larger spatial groupings](../results/radio_uniform_coarse.csv). The primary results use 106 sky blocks. The millions of points are numerical integration sites, with many overlapping apertures.

![Angular veto on disjoint and common sky](../figures/radio_uniform.png)

Bars show 1.96 times the spatial delete-one error. The two independently scrambled southern sets estimate D as +18.13 and +17.42. Their paired difference is +0.71 ± 0.48. The northern union change differs more between scrambles (5.88 versus 8.78, difference −2.89 ± 1.19). This is a warning against interpreting sub-unit differences between quadrature estimates. Treat the two scrambles as observations of the same sky.

## Depth and the same-sky comparison

The [SUMSS catalog](https://heasarc.gsfc.nasa.gov/W3Browse/radio-catalog/sumss.html) has [different reported completeness limits](https://catalog.data.gov/dataset/sydney-university-molonglo-sky-survey-sumss-source-catalog) on either side of −50°. In the deeper southern band (Dec ≤ −50°), the D − A change is +33.44 ± 1.26, compared with +26.39 ± 0.86 between −50° and −39.5°. Requiring 20 mJy integrated flux or more for a source to trigger the veto gives +22.22 ± 0.80 and +20.24 ± 0.72. The depth split is also a geographic split.

Use exactly the same 561,615 centers at −39.5° ≤ Dec < −35.5° to compare the two catalogs. The [NVSS catalog](https://heasarc.gsfc.nasa.gov/W3Browse/radio-catalog/nvss.html) measures 1.4 GHz.

|Source threshold|SUMSS D − A|NVSS D − A|Paired SUMSS less NVSS|
|---|---:|---:|---:|
|Full tables|+26.97 ± 1.09|+43.56 ± 1.82|−16.59 ± 1.64|
|20 mJy in the respective catalog|+21.01 ± 0.81|+17.24 ± 0.77|+3.77 ± 0.56|

The ordering changes. In the full tables NVSS alone vetoes 55,240 disk positions, SUMSS alone 1,100. Above 20 mJy the corresponding counts are 402 and 9,118. [Joint event table](../results/radio_uniform_state.csv). These are position counts. Separate detections within a disk need not have the same counterpart. A common numerical threshold at different frequencies need not select the same objects. Resolution, completeness, component splitting and flux uncertainties also matter.

## What does not generalize?

* In the south at 1.2′ and 2.4′, the D changes are +12.03 ± 0.31 and +18.35 ± 0.54. The corresponding A changes are −1.63 ± 0.21 and −14.23 ± 0.45. The union response falls from +10.31 ± 0.36 to +4.17 ± 0.55.
* At 2.1′, the CIB-deprojected y product gives southern D and A changes of +15.92 ± 0.49 and −9.54 ± 0.36. The broader triple-deprojection product gives **+14.36 ± 0.52 and +2.60 ± 0.33**. Its annular change is positive in the north as well. A finite response kernel can reverse the annulus sign in the [Gaussian example](radio_veto_method.md). This does not identify the kernel of a particular contaminant.
* On tSZ-deprojected temperature the all-source D − A response is −5.5 ± 3.6 nK in the south versus −50.8 ± 5.7 nK in the north. At a 50 mJy threshold the signs are positive, +6.4 ± 2.0 and +4.4 ± 1.3 nK. This exploratory flux dependence warrants a direct stack at radio coordinates.

Consider matching the entire additional selection on control positions in any comparable stack. Measure it on the actual map, area and aperture in use. In particular, [near selected clusters](radio_cluster.md) a large change in the distribution of distances from the center can outweigh the positive disk response observed here. No universal correction, radio spectrum or gas pressure is inferred from this measurement.
