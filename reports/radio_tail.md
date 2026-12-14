# Completeness weights of three and above dominate a local y response

14 December 2026 · Z134 · [Plan](../research/radio_tail_plan.md) 0f66a5a · [Inference](../src/actx/radio_tail.py) eaa631f · [Plot](../src/actx/radio_tail_figures.py) a81ffff

**Excluding the 57,351 galaxies with completeness weight C≥3 and recomputing the response on the other 910,754 leaves +1.45 [0.43, 2.48], compared with +9.92 in the original sample.** Using joint spatial covariance, the remaining fraction has a point estimate of 14.7% and pointwise 95% limits of 7.4% and 21.5%. All y changes are in $10^{-9}$ at 2.1′, on the [Z131](radio_completeness.md) LRG sample A before radio exclusion. We measure changes at the galaxy positions. This comparison does not use the random catalogue.

![Pair contributions by maximum weight, direct changes after removal or clipping, common-support field levels and adjacent differences](../figures/radio_tail.png)

[Vector figure](../figures/radio_tail.pdf). Panel a uses simultaneous 95% intervals. Others show 1.96 deletion errors. Panel d uses strata with all three weights. The two adjacent contrasts share the C=2 level. Their difference is estimated jointly.

## Three ways of describing the tail

In stratum h let $p_a$ be the fraction of sites at C=a and $F_a$ their mean field. The local change equals
$$
\Delta_h F=\sum_{a<b}\frac{p_a p_b(b-a)}{\bar C_h}(F_b-F_a).
$$
To see this, take two independent draws with replacement from h. The expectation of the product of differences in C and F is twice their population covariance. The two orders cancel the factor of two. Dividing by the mean C gives the change in the stack. Every pair refers to classes in a stratum. Its locations need not be physically close, and no galaxy is matched to an unobserved neighbour.

Average with the original initial mass of each stratum. The summands are invariant to any additive constant in h. The mass coefficients sum to 12.49% as in [the step decomposition](radio_increment.md), since $b-a$ counts steps. The pair contributions with maximum C of 2, 3 and ≥4 sum to +1.17 [0.36, 1.98], +3.64 [2.69, 4.59] and +5.11 [3.83, 6.39]. The C=1 and C=3 comparison alone contributes +3.30. [All pair contributions](../results/radio_tail_pairs.csv).

* **Pair share.** Comparisons involving at least one C≥3 supply 88.2% [82.8%, 94.0%] of the shift.
* **Centered share.** Giving each site credit for its weight change times its difference from the local mean yields the earlier 77.4% [72.1%, 82.9%] at C≥3. This credits only that side of a pair.
* **Exclusion.** Retaining C≤2 and recomputing C divided by the new stratum mean gives 14.7% of the full shift. This changes the weighting and population. It need not exactly equal the complement of either share.

[Pointwise Fieller and bootstrap intervals](../results/radio_tail_ratios.csv). All three statements are conditional on the measured positions and stack. None estimates an error from missing targets. A successful correction to an incomplete sample could itself produce a large response.

## Exclusions compared with clipping

|Maximum C|Sites left|Strata left|Exclude, joint 95%|Restore strata|Clip without exclusion|
|---|---:|---:|---:|---:|---:|
|2|910,754|82,628|1.45 [0.43, 2.48]|1.50 ± 0.41|4.34 ± 0.43|
|3|951,063|83,056|5.26 [3.81, 6.71]|5.34 ± 0.56|7.55 ± 0.60|
|4|963,152|83,159|7.11 [5.48, 8.74]|7.14 ± 0.62|8.81 ± 0.67|

[Selection](../results/radio_tail_selection.csv). Exclusion keeps the original initial mass per object and divides by the sum of these masses at remaining positions. Restoration instead preserves the original total mass of each surviving stratum and divides by their combined mass. Both exclude strata with no remaining sites. Clipping keeps every site, changes the values and recomputes local means. A clipped C of two retains some weight on very crowded lines of sight.

## A change in slope on fixed support

Within each stratum with C=1,2,3 compare the means at those three values using exactly the same set of strata. The mass of h in this test is the original per-object mass times the harmonic mean of the three class counts. Normalize these masses over supported h. This gives 13,839 strata in 233 sky cells, with 388,823, 97,733 and 36,759 measured positions in the three classes. One-tile areas receive 59.1% of the weight and two-tile areas 28.3%. Outer RA receives 66.9%. [Coverage by tile and redshift](../results/radio_tail_support.csv).

|Contrast|Estimate ± bootstrap SE|Joint 95%|
|---|---:|---:|
|C=2 less 1|13.89 ± 7.48|−5.78 to 33.56|
|C=3 less 2|84.30 ± 11.24|54.76 to 113.84|
|Second increment less first|70.41 ± 15.93|28.55 to 112.26|

The common field means are +2.09, +15.98 and +100.28. Additionally requiring C=4 gives 5,186 strata with means +2.89, +19.49, +103.60 and +116.75. The last increment is +13.16 ± 24.80. If the last class pools all C≥4, the four means become +1.34, +18.18, +100.66 and +163.49. These contrasts test a linear relation at fixed catalogue conditions. They do not identify a threshold in the physical pressure of a halo. Real clustering, line-of-sight superposition, priorities and the algorithm that assigns missing-target weights can all enter. [DESI catalogue methods](https://arxiv.org/html/2405.16593v2) and [clustering by thermal SZ significance](https://arxiv.org/abs/2508.20904) give related motivation.

## Sensitivity

[Estimates and deletion ranges](../results/radio_tail_effects.csv). The second difference in middle and outer RA is +50.00 ± 25.15 and +80.52 ± 20.23. It is +60.53 ± 17.02 in the CIB-projected y product and +40.31 ± 18.55 with two further spectral derivatives. It is −64.82 ± 138.29 nK in tSZ-deprojected temperature. Varying the aperture to 1.2′ or 2.4′ gives +28.88 ± 21.42 or +62.03 ± 16.52 in the standard map. The products have different [angular responses](act_filter_band.md) and share sky.

Clamping individual compensated y measurements at ±5 in $10^{-6}$ changes 6,210 sites and gives a direct shift of +9.79, of which +8.62 involves C≥3. The second difference stays at +69.93 ± 15.66. At limits of ±2 and ±1 the affected numbers are 217,018 and 518,115. Corresponding shifts are +7.21 and +4.17 and second differences +52.77 and +32.06. These last limits truncate substantial noise.

[Joint tests](../results/radio_tail_test.csv) · [Draw support](../results/radio_tail_coverage.csv). The maximum standardized displacement over nine contrasts has a 95th percentile of 2.628 in 19,999 two-region draws on the 6° grid. All seven grids have positive joint lower limits for the curvature, pair contributions, exclusions and second increment. Six of seven include zero for the first increment. These are within-family measures on sky previously used to generate the question. Pointwise errors and intervals elsewhere have no such simultaneous interpretation.

## Reproduction

From the [Z133 inputs](radio_increment.md#checks-and-reproduction) with the [Windows guard](../research/storage.md) in the project environment,

~~~bash
python -I -S -B scripts/guarded.py --reserve-mib 128 -- bash scripts/reproduce.sh \
    radio_tail radio_tail_figures
~~~

The pair sum is checked against direct site-level weighting in each cell. All original and centered results at every radius in each region are checked against Z133. [Tests](../tests/test_radio_tail.py) cover arbitrary stratum offsets, explicit exclusions, pooled upper categories and quadratic fields. All nine outputs reproduced exactly and 1,694 tests passed. CSV units are $10^{-6}$ in y, µK for temperature, fractions for ratios.
