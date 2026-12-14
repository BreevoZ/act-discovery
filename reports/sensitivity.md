# How far can uniform incompleteness move the ACT prediction?

**Z37 · DESI DR1 luminous red galaxies and ACT DR6.02 · 14 December 2026.** Suppose half the galaxies are missing completely at random. Correcting for this in the profile model raises the predicted share of our primary pair measurement from **26.8% to 28.5%**. This is the largest share anywhere between zero and half missing for that model on these data. It leaves a large discrepancy. **Changing the sky coverage requirement has a much bigger effect.** The discrepancy becomes inconclusive with a stricter cut.

[Plan](../research/sensitivity_plan.md) · [Equations, numerical bounds and extreme cases](sensitivity_method.md) · [Experiment with known sampling probabilities](inverse.md)

## A conditional test of a simple explanation

The [ACT pair statistic](pair_field.md) tests how microwave structure follows the scale chosen for selecting spectroscopic neighbors. Both galaxy legs subtract synthetic reference samples. In the [common additive model](member_profile.md), each real galaxy puts a circular profile on the sky, with brightness depending on angular separation and redshift. Fit those profiles directly to pixels elsewhere on the footprint, then predict the pair statistic. The ordinary Compton y measurement is **17.100 ± 2.893** and the baseline prediction **4.589 ± 0.357**, in units of $10^{-9}$ of Compton y per expected anchor throughout.

Missing galaxy positions could in principle leave gaps in this model. We studied a deliberately narrow scenario. Assume the observed positions are independently retained with a common probability p, with survey weights, angular and radial eligibility, remote training, reference samples and microwave sky held fixed. Apply the [joint correction](inverse_method.md) at each assumed rate using the observed catalog. Real [DESI fiber allocation](https://arxiv.org/abs/2411.12025) depends on target proximity, and position-dependent completeness is informative on this very footprint. This exercise does not infer p or correct the actual fiber assignment.

![Two contributions to the correction and simultaneous errors on the remaining discrepancy](../figures/sensitivity_response.png)

*Left, effect of changing the training matrix, then removing the repeated-source excess using those new fits. Shading indicates individual 95% geographic intervals for ordinary y. Right, gaps on the two strongly related y maps. Symbols alternate for visibility. The shaded bands cover all 22 grid measurements under a joint geographic multiplier approximation. The dashed line shows the more conservative Bonferroni lower limit for ordinary y on this same grid. [Vector version](../figures/sensitivity_response.pdf).*

## Continuous range and regional uncertainty

At 50% assumed loss the training-only change is +3.155. Correcting for reuse of an optical endpoint as a template source subtracts 2.877. The total increase of **0.278 ± 0.066** accounts for just 2.2% of the initial 12.512 gap. For a y map with one cosmic infrared background (CIB) constraint the corresponding contributions are +3.172 and −2.899, with a net change of +0.273 ± 0.066. The measurement itself is unchanged under this assumed independent selection and fixed normalization, since the real optical endpoints are distinct.

| Ordinary y, main footprint | Prediction at no loss | [Range for 0–50% loss](../results/sensitivity_limits.csv) | [Gap at 50% loss](../results/sensitivity_track.csv) |
|---|---:|---:|---:|
| 60′ count profiles | 4.589 | 4.589–4.867 | 12.233 ± 2.855 |
| 3.7′ count profiles | 4.178 | 3.943–4.178 | 13.157 ± 2.859 |
| Only survey-weighted profiles | 7.602 | 7.602–8.008 | 9.092 ± 2.852 |
| Counts and weights | 7.745 | 7.745–8.201 | 8.899 ± 2.846 |
| 60′ counts trained at least 60° away in RA | 4.508 | 4.508–4.812 | 12.288 ± 2.855 |

These ranges describe the fitted point estimates over a continuum of assumed loss rates. They are computed by bounding the response between rates, including possible interior extrema. They are **not** confidence intervals. The ± entries are one geographic standard error at a fixed rate and include refitting uncertainty. At 50% loss the prediction in the main CIB-constrained product is 5.016 ± 0.407 with a remaining gap of 12.133 ± 2.862. The shorter fitting radius reverses the direction of the response, as in the [forward sampling experiment](member_support.md).

* On the [prespecified grid](../results/sensitivity_simultaneous.csv) from 0 to 50% in steps of 5%, the minimum 95% family lower limits for the primary 60′ fits are 6.430 in ordinary y and 6.314 with the CIB constraint. With Bonferroni these are 3.415 and 3.292. The latter method also gives a lower limit above 1.35 in each of eight coarser geographical partitions. The grids share data and the analysis follows previous tests on this sky.
* In 3,999 [bootstrap retrainings](../results/sensitivity_refits.csv) of the 6° cells, the central 95% of the **smallest gap** over the continuous range is [6.740, 17.836] for ordinary y and [6.559, 17.778] for the CIB-constrained map. For ordinary y the ranges after resampling 12° and 24° cells are [7.187, 17.113] and [6.189, 18.152]. No training matrix failed in these samples. In all 6,997 bootstrap and 316 geographic deletion refits, both measurements stayed above their predictions and the largest prediction was attained at the upper endpoint to numerical tolerance. These are stability checks. A count of zero crossings does not imply zero probability of a crossing in another survey.

## The important counterexample comes from changing the sample

![How the effect of assumed incompleteness changes with coverage and fitting support](../figures/sensitivity_coverage.png)

*Ordinary y with 50% assumed loss. Bars give pointwise 95% geographic t intervals. The two panels have different scales. Lower redshift is below .75. For the cluster-mask row the 5′ cut applies to the test measurement and projections. Training still uses the original pixel mask. [Vector version](../figures/sensitivity_coverage.pdf).*

The main cut requires 80% usable area in every measurement band. Raising this to 95% reduces the eligible real centers from 1,014,819 to 276,217. With the main 60′ correction at half retention the gap on this stricter selection is **3.233 ± 5.308** for ordinary y and **2.613 ± 5.374** with the CIB constraint. Both are compatible with zero. Two of the 84 corrected paths in the main range (six models, seven selections, two products) actually reach the point estimate of their target. Both occur in this CIB-constrained strict sample. The weighted and joint fits meet it at about 19.3% and 5.4% assumed loss respectively. Those crossings lie well within the uncertainty on the gap. Reading them as estimates of an actual loss rate would be unjustified.

On the [cluster-masked selection](pair_field.md) the ordinary-y gap at half retention is 7.156 ± 2.898, also appreciably smaller than the main estimate. Removing the same catalog-cluster pixels during profile training lowers the prediction from 4.452 to 3.039 and raises the gap to 8.569 ± 2.906. In contrast, the selection with three or more DESI tiles has a relatively large ordinary-y response to the correction (+0.702 ± 0.139), while still retaining a gap of 12.433 ± 4.432.

## Can the model ever reach the observed value?

In the common-profile fit on the main sample, even extending the mathematical calculation to the point where the measured training moments cease to be consistent with a sky covariance gives a maximum of **13.246** for ordinary y at a hypothetical retention of only 1.31%. This calculation is very unstable. Using the survey weights as profile amplitudes can give a crossing beyond 98% assumed loss. In the joint model a single patch can come to dominate. See the [numerical stress test and interpretation](sensitivity_method.md).

The main result concerns the limited movement of a particular prediction over a controlled range. There are already larger changes from [adding optical information](member_marks.md) and changing the sky selection. Unmodeled structure, different brightness laws, correlated or environment-dependent incompleteness, foregrounds and sensitivity to the angular mask are all possible. These tests do not establish a separate gas component. The dependence of the measurement itself on the coverage cut deserves a direct investigation.
