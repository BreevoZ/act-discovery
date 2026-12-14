# How much of the loss follows from geometry?

**Z40 · ACT DR6, DESI DR1 and eRASS1 · 14 December 2026.** At a fixed galaxy–cluster separation, averaging over the possible directions of the cluster predicts **0.948** of the displaced-mask interaction in the [Z39 experiment](mask_translation.md). The 95% ratio interval, **[0.7995, 1.1659]**, narrowly misses the predefined ±20% accuracy target. It also predicts the concentration of the effect in close spectroscopic pairs. A separate residual in the western area proves sensitive to geographic grouping.

[Study design](../research/bearing_plan.md) · [Geometry and inference](circle_method.md) · [The western anomaly](circle_search.md)

## A prediction without the measured bearing

We have two uses for the same mask. The choice of acceptable galaxy and random apertures depends on what fraction of the aperture is free of holes. A catalog tag identifies clusters within 5′ of a hole. Real galaxies and nearby clusters are associated even when the mask is shifted several degrees. This creates opportunities for a cut to alter the signal carried by the tagged subgroup.

For each real or synthetic center draw a circle through one of its contributing cluster detections. Compute what fraction of that circumference would put the detection near a hole. Replace the binary tag with this fraction and repeat the entire comparison, with no fitted amplitude. The measured angle to the detection is needed to obtain its separation from the center. Its direction around the circle is hidden from the prediction.

![A small circle through a demonstration detection and paired measurements of the observed, predicted and residual changes in the three-point response.](../figures/circle_bearing.png)

In the example each square is a failed pixel. Each shaded disk contains detection positions that would inherit its tag. The measurement uses the union of the disks. The plot on the right shows the [ACT and X-ray results](../results/circle_fields.csv), with pointwise 95% regional t intervals. The lower four rows are displaced interactions. All rows except near and far use near less far. The sky is shared between measurements and predictions.

## Results

The statistic is the contribution of tagged detections to a [signed three-point alignment](pair_field_method.md), per thousand expected anchors. For each shift of the galaxy selection, the coverage comparison takes the 95% estimate less an 80% estimate reweighted to the stricter sample's reference exposure across geographic area, redshift and tile coverage. An aligned assignment uses the same mask for the cut and for the tag. The interaction subtracts changes attributable to either mask choice separately. The displaced interaction is the mean of six aligned responses less the mean of 30 crossed responses, all at nonzero shifts. Extra means original minus displaced.

| ACT compatible | Measured | Predicted | Paired residual ± SE |
|---|---:|---:|---:|
| Displaced interaction | −1.151 | −1.091 | −0.060 ± 0.107 |
| Extra interaction | +0.526 | +0.293 | +0.233 ± 0.301 |
| Original aligned change | −1.373 | −1.389 | +0.016 ± 0.238 |
| Original less displaced aligned contribution before tightening | +0.132 | +0.080 | +0.053 ± 0.270 |
| **Same comparisons with zero catalog flags** | | | |
| Displaced interaction | −1.104 | −1.049 | −0.055 ± 0.105 |
| Extra interaction | +0.554 | +0.305 | +0.248 ± 0.280 |
| Original aligned change | −1.263 | −1.328 | +0.064 ± 0.214 |
| Original less displaced aligned contribution before tightening | −0.145 | +0.041 | −0.187 ± 0.267 |

Rounding can affect the last digit. No residual in this [eight-test family](../results/circle_primary.csv) has a nominal two-sided p below .37 on the native grid. All Holm-adjusted p values equal one. This does not prove that the directions are random or that a particular error tolerance holds.

For example, the measured and predicted displaced interactions correlate at 0.742 in the regional errors. Their paired residual has a linearized SE of 0.107, a bootstrap SE of 0.108 and a deletion SE of 0.107. The [4,999-draw bootstrap](../results/circle_bootstrap.csv) gives a percentile interval of [−0.270, +0.148]. Deleting the five most negative residual influences jointly takes the result to +0.074. No individual area deletion takes it above zero. [Area scores](../results/circle_influence.csv)

![Contributions by angular interval to the ACT displaced interaction, and intervals for the predicted amplitude relative to measured by regional scale.](../figures/circle_accuracy.png)

The [five angular bins](../results/circle_angles.csv) add to the total. The first is an exact cancellation up to roundoff. Between 3′ and 5′ the detection weights in the broad filter are equal at all three radii, so the scale contrast removes them. The largest contribution is from 8′ to 12′, −0.545 measured and −0.474 predicted. The right panel shows the [95% Fieller sets](../results/circle_ratios.csv) with the accuracy band shaded. The bootstrap ratio interval [0.7984, 1.1640] tells the same story as the native analytic interval. Deleting one native area at a time gives ratios from 0.929 to 0.979. Changing the geographic grid puts some intervals within the band and others outside it. The analogous zero-flag ratio is 0.9505 [0.7963, 1.1731]. [Ratio refits](../results/circle_division.csv)

## What a redshift check can and cannot establish

For near spectroscopic neighbors the measured displaced interaction is −1.166 and the prediction is −1.110. The corresponding far values are −0.015 and −0.019. Incompatible ACT detections have −0.011 measured and −0.162 predicted, residual +0.151 ± 0.186. The conditional geometry therefore preserves a redshift-dependent signal, even without the measured bearings. It uses the real radial associations that distinguish these cases.

The eRASS1 comparison in the west has −0.503 measured and −0.291 predicted, residual −0.212 ± 0.101. A more conspicuous deviation in a western ACT control prompted a [full search audit](circle_search.md). It survives some individual checks, fails others and is strongly affected by a particular set of shifts and choice of geographic origin. We retain these tensions.

The comparison conditions on the observed catalog, including which systems were detected and their separations. Neither intrinsically missing systems nor sky values behind exclusions are recovered. A good match is possible with physical source association, selection effects that depend on radius, or cancellation between contributions. The result clarifies one specific mechanism for a loss of **tagged** signal. The effect of the coverage rule on all clusters and on Compton y still requires separate evidence.
