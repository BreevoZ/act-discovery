# Which systems disappear when we demand cleaner ACT coverage?

**Z38 · ACT DR6.02, DESI DR1 LRGs and eRASS1 · 14 December 2026**

In the same 188 survey regions, raising the threshold for usable sky area from 80% to 95% reduced an ACT cluster count statistic for galaxy pairs by **24.3% [11.0%, 38.2%]**. Requiring high coverage around **subtracted sources** accounts for most of this change in a decomposition of the masks. The usable fraction itself gave a weak result as a linear control field. A null result for such a control can miss strong selection by a threshold.

The change is concentrated in the contribution of detections close to the source masks. **Sharing the same mask in the selection and in the definition of proximity could itself produce this pattern.** The total microwave change remains uncertain. These results do not identify the emission of the masked objects.

[Analysis plan](../research/coverage_gate_plan.md) · [Definitions, all eight tests and checks](coverage_method.md) · [Original evidence for sensitivity to sky cuts](pair_field.md)

## What changed?

The [pair statistic](pair_field_method.md) measures whether a radial contrast in the sky follows a scale chosen to weight neighboring galaxies. It subtracts associations at random centers and with random neighbors. The result here compares close pairs with distant pairs in redshift space. For cluster counts we use detections in the bands around the anchor. Compatibility means that the ACT redshift is within $.03(1+z)$ of the anchor at z. All count entries below are **signed, filtered responses per thousand expected anchors**, with one geographic standard error. They are different from rates of catalog membership.

Both samples require an initial exclusion around each center. The main analysis then required at least 80% usable area in **each of 15 bands**. The stricter sample requires 95% in each. The original and strict results here use exactly the same sky regions. The measured sky and full neighbor lists of any surviving anchor stay fixed. The three exclusions are defined by the [released footprint and masks for inpainted and subtracted sources](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html). [Thermal SZ stacking at LRGs](https://arxiv.org/abs/2502.08850) also uses source exclusions. In this experiment the apertures extend to much larger angular scales.

![Weights retained by each cut and changes across all orders of imposing them](../figures/coverage_gate.png)

*Left, fraction of real anchor weight retained by each 95% rule on the 80% sample. Right, effect of each rule when applied first, last and averaged over all six orders. On the final row the diamonds show the total changes. Intervals are pointwise 95% geographic t intervals. [Vector version](../figures/coverage_gate.pdf).*

* Tightening the footprint rule alone retains 99.5% of real weight. The inpainting rule alone retains 90.5%. Tightening only the subtraction rule leaves **29.3%**.
* All three together retain 276,217 of 1,000,084 actual positions on this common area. Of the summed catalog weight, **27.54%** remains for real centers and **27.77%** for survey randoms. The difference is −0.229 ± 0.088 percentage points. The [selection fractions](../results/coverage_retention.csv) are measured on the same sky.
* The order-averaged changes in compatible ACT counts are −0.101 ± 0.057 for the footprint, −0.410 ± 0.205 for inpainting and **−2.553 ± 0.826** for subtraction, adding to −3.064 ± 0.858. The subtraction rule accounts for a signed fraction .833 [.617, .960] of the change. Applied first its effect is −2.268, applied last −2.832. Each rule uses the union of its excluded pixels with the exclusions of earlier rules.
* In contrast, taking the **fractional area lost to subtraction** in each band as a sky field before the 80% cut gave a pair response of 0.182 ± 0.137 in thousandths. Estimated on the main sample this is 0.111 ± 0.126, and on the strict sample −0.092 ± 0.081. A linear contrast of fractions and a threshold on the worst of many bands probe different properties of a mask.

## Separating sample composition from local changes

The weighted mean redshift rises from .744 to .762 when the coverage cut is tightened. Angular area at fixed comoving size, microwave coverage and optical clustering all vary across the sample. Within each native region, group centers by redshift in bins of width .05 and whether they have three or more DESI tiles. Measure the proportion of random weight retained by the strict selection in each stratum. Reweight **every** main anchor, real and synthetic, by this proportion and repeat the calculation. It reproduces the change in the distribution of survey reference weight across these strata. The remaining difference includes changes in where the galaxies and comparison centers lie inside each stratum.

| Response | Main | Composition only | Strict | Strict less composition |
|---|---:|---:|---:|---:|
| Compatible ACT | 12.598 ± .930 | 11.288 ± 1.008 | 9.534 ± 1.183 | −1.754 ± .776 |
| Near source mask | 2.032 ± .322 | 1.545 ± .292 | .208 ± .204 | **−1.337 ± .278** |
| Away from source mask | 10.566 ± .825 | 9.743 ± .872 | 9.326 ± 1.128 | −.417 ± .703 |
| Incompatible ACT | 1.277 ± 1.293 | .989 ± 1.235 | .700 ± 2.034 | −.289 ± 1.782 |
| Ordinary y | 16.649 ± 2.919 | 13.764 ± 3.149 | 7.596 ± 5.309 | −6.168 ± 4.679 |
| CIB-constrained y | 16.666 ± 2.921 | 14.035 ± 3.126 | 7.080 ± 5.378 | −6.955 ± 4.801 |

The y units are billionths of Compton y. Near and away refer to the **detection position** relative to the nearest subtracted or inpainted pixel, split at 5′. Their contributions add to the compatible result. No ACT detection has been deleted from the reference catalog. Differences have paired errors. See [full estimates](../results/coverage_alignment.csv), [population weights](../results/coverage_support.csv) and [ratio uncertainty](../results/coverage_ratios.csv).

![Total paired change separated into composition and within-stratum terms for cluster counts and microwave response](../figures/coverage_composition.png)

*The two colored changes sum to the dark value in each row. Intervals are pointwise 95% t intervals. In the left panel the second and third rows also add to the first. Western results use 82 regions. [Vector version](../figures/coverage_composition.pdf).*

The compatible ACT sample near a source mask contributes 16.1% [11.7%, 20.6%] of the original signal and 2.2% [−2.3%, 6.1%] of the strict signal. The [same contrast](../results/coverage_components.csv) using the main sky mean throughout gives −1.331 ± .278 for strict less composition. Using finer .025 redshift bins gives −1.336 ± .278. Even forcing the distributions of the real and both random anchor weights separately to match their strict totals in the original strata gives −1.241 ± .272.

There is some change in spectroscopic neighborhoods as well. The excess weighted number of neighbors within 12 comoving $h^{-1}$ Mpc outside 3′ for close minus distant pairs is 3.484 ± .097 originally and 3.266 ± .103 after stricter coverage. The shift is −.218 ± .043. Composition accounts for −.143 ± .034, leaving −.074 ± .033 within strata. This comparison was descriptive.

## An X-ray check and an important geographic warning

In the western comparison area the strict-minus-composition change is −1.887 ± 1.197 for compatible ACT cluster counts and **+.389 ± .789** for compatible [eRASS1 X-ray detections](https://arxiv.org/abs/2402.08452). Components within 5′ of the source exclusions give −2.040 ± .464 and +.096 ± .210 respectively. The baseline X-ray contribution near the masks is only .367 ± .220, compared with 2.650 ± .556 for ACT. The X-ray sample has little sensitivity to losing a component as small as its own estimate. The surveys differ in selection, redshift coverage and noise. These estimates cannot establish different physics between the samples.

![Influence map and sensitivity to changing the size and origin of covariance regions](../figures/coverage_geography.png)

*The influence colors show the response to increasing each region's multiplicity by one, to first order. They refer to the within-stratum change in the compatible contribution near a source mask. Positive values move the estimate towards zero. Gray background is outside the selected regions. The two versions of each larger grid differ by half a cell in both coordinates. [Vector version](../figures/coverage_geography.pdf).*

The strongest of the eight follow-up tests has a native two-sided Holm p of .000024 for the compatible contribution near the source masks. The standard error rises from .278 to .495 with one grouping into 12 regions of width 36°. The adjusted p reaches **.165**. The [bootstrap and deletion diagnostics](coverage_method.md) point in the same direction as the estimate. The strength of the evidence is sensitive to the covariance approximation. Mask depth, foregrounds and galaxy and cluster selection can all be coherent on the sky.

To separate the geometric effect of requiring high coverage from a preferential association with real systems, the next test will displace the masks at fixed catalogs. It should retain the same-mask dependence in some comparisons and break it in others. The [ACT cluster finder](https://arxiv.org/html/2507.21459v1) itself treats bright and subtracted sources and assigns quality flags. Any comparison of masks at real and displaced positions must also consider how the catalog was selected.

## Subsequent checks on 14 December 2026

[An audit of the periodic aperture cut](periodic_caps.md) recovered 17 previously vetoed centers. Across 72 re-evaluated entries changes are smaller than 0.004 of an original standard error. The original values remain here for reproducibility. [Moving the source masks](mask_translation.md) also shows that a redshift-localized loss of the tagged cluster contribution can survive displacement of the masks.
