# A few clusters or a change of sample?

**Z42 · Western ACT DR6 and DESI DR1 · 14 December 2026.** The [4° discrepancy](sweep.md) occurs mostly because the *ordinary* sample has an unexpectedly large positive signed contribution near the displaced masks. Its strict counterpart is close to its angular prediction. Removing individual clusters or dropping the requirement that each displaced mask clears the sample leaves much of the discrepancy. We cannot give the selected axis or scale a physical interpretation.

[Detector protocol](../research/detector_plan.md) · [Footprint controls](../research/detector_footprint_plan.md) · [Direction check](../research/direction_plan.md)

## Which measurement is unusual?

The table compares the mean at ±4° in right ascension, an offset used **only** to tag clusters. Coverage at the real mask still selects the galaxy and random apertures. A tag indicates proximity within 5′ of excluded source or inpainting pixels. The angular average hides the bearing of each cluster at its measured separation from each aperture center. The signed response measures alignment with the optical near-minus-far signal over three radii. Units throughout are per thousand expected anchors, with the underlying tables per one. [Definition](circle_method.md) · [Profiles](../results/detector_profile.csv)

| Western, zero flags | Observed | Angular average | Residual ± SE |
|---|---:|---:|---:|
| Ordinary, 80% | +3.780 | +2.660 | +1.120 ± 0.338 |
| Ordinary reweighted to strict composition | +3.728 | +2.456 | +1.273 ± 0.318 |
| Strict, 95% | +1.435 | +1.657 | −0.222 ± 0.398 |
| Strict less reweighted | −2.293 | −0.799 | **−1.494 ± 0.296** |

![Western observed and angularly averaged signed responses, distinct mask contributions and changes under geographic support rules.](../figures/detector_attribution.png)

These are paired settings. Points and bars show estimates and pointwise 95% regional t intervals. Panel c gives the number of cells at right. The result combines a near-pair residual of −1.044 ± 0.249 with a far-pair one of +0.451 ± 0.166. Splitting by anchor, real galaxies contribute −1.421, random anchors −0.078 and subtraction of the mean field +0.005. This partition uses the anchor identity only. Random neighbors enter the galaxy term too. [Components](../results/detector_components.csv)

## Which pixels and detections?

Compute three nearby-pixel tags, one for each source mask and one for the union. Average each over its own arcs. The fraction of directions tagged by both is the sum for the individual masks less the union. Multiplying the two single probabilities would instead assume independence. [Separate pixel types](../results/detector_mask.csv)

| Tag set | Observed change | Predicted change | Paired residual ± SE |
|---|---:|---:|---:|
| Subtraction only | −2.046 | −0.744 | −1.302 ± 0.274 |
| Inpainting only | −0.091 | −0.021 | −0.070 ± 0.049 |
| Both | −0.157 | −0.034 | −0.123 ± 0.074 |

The subtraction-only term supplies 87% of the net discrepancy. A cluster can be close to both types through different pixels. This partition of the tags gives no classification of the underlying sources.

![Conditional contributions of the same ACT detections in opposite directions and effect of removing detections ranked by their individual contribution.](../figures/detector_leverage.png)

One detection can contribute to both signs, and to multiple geographic cells. Of 1,074 compatible zero-flag clusters contributing pairs in the 73 western cells, 308 appear in multiple cells. At ±4°, 140 are tagged only at the negative shift, 159 only at the positive shift, 45 at both and 730 at neither. The respective contributions to the average are −0.384, −0.410, −0.565 and −0.136. Even the last group enters through the angular prediction. The nearly zero cosine of the two vectors of signed contributions (+0.00034) hides a strong positive dot product on common hits and negative products on the two single-hit sets. [Overlaps](../results/detector_overlap.csv) · [Membership](../results/detector_survey.csv)

At fixed optical inputs, removing any one detection leaves −1.634 through −1.356. The largest ten by absolute contribution account for 50% of the sum of squares and only 16% of the net response. Removing them leaves −1.254. Removing instead the ten most negative contributors gives −0.815. The output records the much larger changes under more extensive deletion. Such outcome-based exclusions diagnose leverage. They do not estimate the change under a new independent catalog. [Influence](../results/detector_influence.csv) · [Deletion curves](../results/detector_deletion.csv)

## Changing who can enter

For selection A the strict count must reach 120 in **each** of the galaxy and two random lists in each area under every one of the original seven shifts. B imposes the count cut only at zero. Both use the common footprint across all shifts. C and CB keep the cells in A and B respectively, restoring ordinary footprint coverage at zero plus the native 9.5′ footprint check and original annulus requirements. D uses that restored footprint for the counts at zero too. Every version uses the [corrected periodic veto](periodic_caps.md).

| Rule | Areas | Real centers | Detections | Within-stratum residual ± SE |
|---|---:|---:|---:|---:|
| A | 73 | 460,208 | 1,074 | −1.494 ± 0.296 |
| B | 78 | 467,881 | 1,125 | −1.549 ± 0.303 |
| C | 73 | 493,381 | 1,106 | −1.319 ± 0.291 |
| CB | 78 | 501,237 | 1,157 | −1.370 ± 0.297 |
| D | 82 | 509,858 | 1,166 | −1.326 ± 0.294 |

[Membership](../results/detector_geometry.csv) · [Footprint results](../results/detector_footprint.csv) · [Paired changes](../results/detector_paired.csv)

Across 4,999 draws resampling the 82 areas once per draw for all comparisons, D less A gives +0.168 with 95% percentile interval [−0.080, +0.447]. For C less A the estimate is +0.175 ± 0.111 with a skewed bootstrap interval [+0.001, +0.416]. The pointwise t interval includes zero. The result persists without the translated footprint or its population requirement. It remains a test of one previously selected offset on overlapping data.

## Reconstructing the attribution

For a given selection let \(Z\) be the expected anchor weight, \(H\) the total optical vector after applying the filter contrast, \(L_c\) the vector of reference sky sums for detection \(c\), and \(X_c\) its optical–sky product summed over all pairs. Both \(L_c\) and \(X_c\) use either the actual tag or the angular fraction for each aperture. The latter can vary across apertures for the same detection. The contribution is

\[
   Y_c = \frac{X_c - (H/Z)\cdot L_c}{Z}.
\]

Take the differences of tags, optical windows and selections after applying their own optical inputs. Cluster removal leaves the optical sample intact, so the contribution sums exactly over occurrences of the catalog row. Derivatives for geographic errors also vary \(H\) and \(Z\). For regional deviations \(\delta\), use \(\delta(H/Z)=[\delta H-(H/Z)\delta Z]/Z\) in the numerator, and include the derivative of the outer denominator. All strength estimates share large parts of their errors. Nearby cells can remain correlated.

The [individual table](../results/detector_objects.csv) gives the zero-based ACT row, coordinates and catalog quantities, number of distinct cells and aperture pairs, even contributions, and binary tag combinations by side. Codes 0, 1, 2 and 3 denote neither, subtraction only, inpainting only and both. The strict_pairs field counts pairs while strict is a signed statistic. An initial table lost the count column through a duplicate key. Restoring it preserved every other value by column name and recovered 57,603 strict pairs. The [consistency check](../results/detector_check.csv) reconciles 54 estimates and their SEs with the old calculation to within 5 × 10⁻¹⁵. The per-cell extraction checks every union tag and both constituent tags against direct proximity, repeated detections across cells, untagged sums and all original union moments over the previous survey.

## Reproduction

Use [the protected setup](../research/storage.md) with the earlier translation and sweep checkpoints. The following stages need no new data.

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 352 -- bash scripts/reproduce.sh detector_extract detector_stats detector_footprint detector_figures
```
