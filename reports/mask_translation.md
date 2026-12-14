# A redshift-localized loss that follows a displaced mask

**Z39 · ACT DR6 × DESI DR1, 14 December 2026.** The part of a spectroscopic galaxy-pair association carried by ACT clusters near source holes falls sharply with a stricter aperture cut. Moving those holes several degrees away from their true positions reproduces much of the fall. The effect still singles out line-of-sight neighbors and redshift-compatible clusters. **Both redshift checks can succeed in the presence of this selection effect.**

[Why test this](coverage_gate.md) · [Design before extraction](../research/mask_translation_plan.md) · [Estimator and validation](translation_method.md) · [Periodic pixel correction](periodic_caps.md)

## What moved

A galaxy and its neighbors can belong to a real cluster. A mask placed independently over the cluster can reduce the chance that the galaxy passes a coverage cut. If the same mask defines the subgroup of clusters being studied, this can look like the removal of systems physically associated with the sources that made the holes.

Use two copies of the [ACT DR6.02 source masks](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html). One selects acceptable apertures at real galaxies and random positions. The other identifies detections within 5′ of an excluded science pixel. At fixed galaxies and detections, translate each mask in right ascension through seven positions and analyze all 49 combinations. The statistic compares 95% to 80% coverage after accounting for changes in area, redshift and DESI tile depth. We keep 171 common sky regions. At zero shift there are 905,091 galaxies before tightening the cut and 247,864 afterward. [Sampling and retention](../results/translation_support.csv)

Each number below measures the **change in a signed contribution** per thousand expected anchors of the [three-point statistic](pair_field.md). It combines differences between galaxy and random counts, contrasts of radial bands at three radii and a comparison of close and distant spectroscopic neighbors. The numbers have no interpretation as cluster incidence or an individual probability.

![Two matrices for ACT detections. The seven aligned mask assignments are uniformly negative for compatible detections. The incompatible control lacks that pattern.](../figures/translation_matrix.png)

Each outlined square uses the same mask for selection and tagging. The dotted lines enclose the row and column containing the true positions. [All matrices and errors](../results/translation_matrix.csv)

## What survived displacement

For redshift-compatible ACT detections the unshifted change is **−1.373 ± 0.281**. The mean on the other six outlined squares is **−1.270 ± 0.168**. Their difference is −0.103 ± 0.273, using the covariance of the two measurements. The displaced-to-original ratio of 0.925 has a 95% interval of **0.638 to 1.491**. This is a comparison of measured amplitudes. We cannot identify a physical fraction from it or conclude that the amplitudes are equivalent. [Paired results](../results/translation_effects.csv) · [Fieller intervals](../results/translation_ratios.csv)

Excluding the entire central row and column, the mean of the other 30 crossed assignments is only −0.119 ± 0.097. The interaction between using the same holes for both tasks is **−1.151 ± 0.159**. All fifteen ways of comparing two of the six displaced masks yield negative point estimates, from −1.752 to −0.653. Omitting one displaced mask at a time gives means from −1.210 to −1.027. The measurements share the sky and many of the same objects. [Pairwise checks](../results/translation_displaced.csv)

The [eight specified comparisons](../results/translation_primary.csv) use paired native-area standard errors and two-sided Holm adjustment. Extra means original minus the mean at displaced positions. The interaction removes additive changes with either mask separately. The total uses all detections of the specified type regardless of mask tag. For the optical count only, units are signed excess neighbors per expected anchor.

| Comparison | Estimate | SE | Adjusted p |
|---|---:|---:|---:|
| Displaced interaction, ACT compatible | −1.151 | 0.159 | $9.75\times10^{-11}$ |
| Extra interaction, ACT compatible | +0.526 | 0.329 | .412 |
| Displaced interaction, clean ACT compatible | −1.104 | 0.148 | $3.99\times10^{-11}$ |
| Extra interaction, clean ACT compatible | +0.554 | 0.303 | .412 |
| Extra total, ACT compatible | −1.545 | 0.843 | .412 |
| Extra total, clean ACT compatible | −1.447 | 0.800 | .412 |
| Extra total, ACT incompatible | −0.248 | 2.113 | .907 |
| Extra optical excess at 12 comoving $h^{-1}$ Mpc | −0.0527 | 0.0363 | .412 |

The interaction at zero itself is −0.625 ± 0.321. Why is it less negative than the direct change of −1.373? Holding selection at zero and tagging with other masks already gives −0.754 ± 0.193. This common change matters. The extra total change has a 95% bootstrap interval of −3.214 to +0.132. Substantial loss specific to the true source locations remains possible. Separating this loss from survey and catalog effects needs more evidence.

## Where the displaced interaction occurs

![Comparison of original and displaced interactions by catalog, line-of-sight window and geographic block size.](../figures/translation_shifts.png)

Bars are pointwise 95% regional t intervals. Near and far here refer to the **galaxy pair**. The displaced interaction is −1.166 ± 0.158 at $|\Delta\chi|<24$ and −0.015 ± 0.076 at $84\le|\Delta\chi|<108$ comoving $h^{-1}$ Mpc. For ACT detections incompatible in redshift with the anchor, the near-minus-far interaction is −0.011 ± 0.224. A screen statistically independent of system strength can produce a change only where that strength has a nonzero mean, as the [finite example](translation_method.md#random-screens) demonstrates.

On 73 western regions, the displaced interaction is −1.713 ± 0.262 for ACT and −0.503 ± 0.138 for eRASS1 extended X-ray detections. At the true position the X-ray estimate is +0.257 ± 0.377. These comparisons are exploratory. The catalogs differ in selection, sky distribution, depth and abundance.

On the native grid the displaced ACT interaction has a deletion SE of 0.159 and a 4,999-resample bootstrap SE of 0.156. The percentile interval is [−1.466, −0.851]. Dropping the five most negative regional contributions together gives −0.913. Larger regions increase uncertainty. In the 36° grouping with just ten regions, its SE reaches 0.293 and the adjusted p reaches .0244. These scales probe sensitivity to shared structure. They do not account for all possible long modes. [Joint resamples](../results/translation_bootstrap.csv) · [Influential regions](../results/translation_influence.csv)

## Limits

The translations preserve declination, holes and their angular structure. They can retain survey gradients and correlations with the same large-scale structures. The [ACT cluster catalog](https://arxiv.org/html/2507.21459v1) is itself affected by foregrounds and detection cuts. Zero flags cannot undo earlier selection. Neither mask translation nor a label split reveals missing clusters. All results follow earlier inspection of related measurements on this sky. The adjusted p values apply to a local family of follow-ups.

The experiment identifies an ambiguity in using tagged detections to interpret the [original coverage trend](coverage_gate.md). It leaves the physical origin of the change for **all** clusters and the original Compton-y measurements open. A useful next check is to predict the tagged effect using actual mask geometry at fixed galaxy–cluster separation, without the observed bearing.
