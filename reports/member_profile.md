# Can emission around individual galaxies explain the ACT pair signal?

**Z33 · 13 December 2026 · A model test on previously examined sky.** A common radial profile for each of four populations predicts **27%** of the broad [DESI–ACT three-point integral](pair_field.md) in the ordinary Compton y map. Giving the profiles an extra dependence on the survey weight raises this to **45%**. The difference between these predictions is measured much more precisely than the fraction itself. Sensitivity to cluster masking and the coverage cut prevents a strong claim about what remains.

## The model challenge

The original measurement asks whether microwave emission around a galaxy changes in concert with the radius chosen to count its neighbors. It compares galaxy and random catalogs on both legs, contrasts near and far redshifts and suppresses smooth angular trends. Still, the measured clustering can produce a three-point integral when the only light on the sky comes from individual galaxies.

We model that sky directly. Place a circular profile around every one of 2,138,627 DESI DR1 spectroscopic luminous red galaxies between redshifts .40 and 1.10. Fit their sum to the ACT+Planck maps simultaneously, with eleven free annular amplitudes up to 60′ in each redshift bin. The regression uses single-galaxy positions and map pixels. It has no access to the pair values. For each geographic test area, learn on 168–202 areas whose centers differ from its center by at least 24° in right ascension. Apply the **same** signed pair weights to the predicted and observed maps. The [plan](../research/member_profile_plan.md) preceded this fit. [Methods and controlled experiments](member_profile_method.md) explain the assumptions, analytic error propagation, unit checks and counterexamples.

### Primary comparisons

All values in this table are billionths of y per expected anchor, except the predicted share. Errors after ± are one regional standard error. Intervals are paired 95% Fieller sets. Each y map uses its own fitted coefficients.

| Map | Measured | Predicted | Measured − predicted | Predicted share |
|---|---:|---:|---:|---:|
| Ordinary | 17.10 ± 2.89 | 4.59 ± 0.36 | 12.51 ± 2.85 | 26.8% [19.8, 40.0] |
| One CIB constraint | 17.15 ± 2.90 | 4.74 ± 0.37 | 12.41 ± 2.85 | 27.7% [20.3, 41.3] |

The [two primary comparisons](../results/member_tests.csv) use 216 area contributions to the derivatives, including one area that participates in training only for the main sample. The two-sided t references give Holm values of .000035 for both differences. The maps share data. These comparisons test the stated model for an already known target. They provide no global discovery probability. Across the nine grids of 6° to 36°, including offsets, the largest within-grid adjusted value is .00076. Neighboring areas and long sky modes can still correlate. Exact [regional refits](../results/member_refits.csv) give a leave-one-area jackknife error of 2.85 and a 1,999-draw percentile interval of [6.97, 18.05] for the ordinary difference.

![Observed, predicted and residual responses in two y products](../figures/member_transfer.png)

*Pointwise 95% t intervals, with the error of the paired difference calculated directly. Both bottom rows use the same anchors. The bottom row excludes pixels within 5′ of ACT clusters. The 95% row changes eligibility, keeping at least 95% usable area in the required apertures.*

## What weakens the discrepancy?

**Changing the population model.** Restricting the fit to 3.7′ gives 4.18 ± 0.37 for ordinary y. Including every area in each fit gives 4.68 ± 0.36. Using a single redshift bin gives 4.81 ± 0.35. The large change comes from weighting the model galaxies by their DESI survey weights. This predicts 7.60 ± 0.41. Allowing both weighted and unweighted columns predicts 7.75 ± 0.42, a [paired increase](../results/member_change.csv) of 3.16 ± 0.21 over the baseline. The joint fit leaves 9.35 ± 2.84 unexplained in the primary sample. The observed pair weights and survey normalization are unchanged in all these comparisons.

The ordinary-y **pixel** improvement on held-out areas increases from (1.60 ± 0.26) to (5.44 ± 0.45) parts in ten thousand of residualized sky power. Predictions can matter substantially for a particular spatial integral while doing very little for the whole sky map. [Measured pixel losses](../results/member_pixel.csv) actually increase for both temperature products and the three-constraint y product. The latter maps share scale-dependent fluctuations studied [separately](pair_spectrum.md). Generalizing the fit to them requires caution.

![Dependence of the prediction on radial support, training separation and source weights](../figures/member_restrictions.png)

*Pointwise 95% t intervals. The in-sample fit uses all pixels for training and evaluation. The remaining rows exclude the local region. Angular separations in degrees refer to the minimum gap in right ascension.*

**Changing coverage.** Under the stricter 95% eligibility cut, the ordinary-y residual is 3.43 ± 5.31. The paired change relative to baseline is −9.09 ± 4.73. The original discrepancy depends in part on what sky enters the statistic. Dividing the main sample at redshift .75 gives residuals of 16.21 ± 4.05 and 8.97 ± 4.02. The difference is imprecise.

**Changing cluster treatment.** On fixed eligible centers, excising 5′ disks around ACT detections decreases the observed integral by 4.58 ± 0.64. The model prediction decreases by only 0.16 ± 0.03. The remaining masked discrepancy is 7.35 ± 2.89. Fitting on unmasked pixels outside the disks as well raises it to 8.71 ± 2.90. Alternatively, keeping the original training sky and including survey weights as a second profile gives 4.80 ± 2.90 on the masked test. This comparison depends on a cluster sample selected from related microwave data. It cannot isolate the contribution of physically bound gas.

## A spectral change hidden by radial compression

[Previous LRG measurements](https://arxiv.org/abs/2502.08850) investigated dust and CIB at galaxy centers. The [ACT DR6 and DESI DR1 analysis](https://arxiv.org/pdf/2609.08939#page=11) already found increases at small scales and decreases farther out with CIB deprojection. We ask how this behavior propagates into the signed three-point statistic. We specified this [diagnostic](../research/member_profile_checks_plan.md) **after** seeing the fitted profiles.

Average the four [pooled redshift profiles](../results/member_profile.csv) with equal weight. The innermost .8′ disk minus the next .8′–1.6′ annulus is −28.93 ± 3.28 in ordinary y and +30.20 ± 3.17 with one CIB constraint. The paired change is +59.13 ± 2.22 in billionths of y. The sign of the change agrees in all four [redshift bins](../results/member_central.csv). Fitting outside the 5′ cluster disks gives +59.88 ± 2.24. The [released maps](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) have nominal 1.6′ smoothing. The disk radius is smaller than the beam width. This is an observed map contrast, sensitive to spectral weights, point sources and angular filtering. It does not resolve the central pressure gradient.

![Central differences and radial contributions to the change in the three-point prediction](../figures/member_cancellation.png)

*Pointwise 95% intervals. The predicted change uses the remote fits. Radii refer to distances from any modeled source to a pixel. The 3′ central hole in the original statistic refers to distance from the anchor. A pixel near a different source may therefore contribute.*

With all eleven profile coefficients per redshift retained, the [central contribution](../results/member_partition.csv) to the change in the main prediction is +0.517 ± 0.030. Annuli at 1.6′–3.7′ contribute −0.408 ± 0.040. Everything beyond .8′ contributes −0.362 ± 0.042 in total. About 70% of the central contribution cancels in the point estimate. The net predicted change of +0.154 ± 0.043 is well within the uncertainty on the observed change of +0.050 ± 0.493. Agreement of two filtered totals is a weak test for local contamination.

## Interpretation

A spatial transfer test rejects the common-profile explanation for these two main pair measurements under the regional error model. The residual is compatible with several mechanisms, including missing tracer populations, variation of emission with local environment or halo occupancy, selection effects and sources associated with groups of galaxies. The controlled experiment gives a positive residual from environment-dependent individual emission alone. A detection of diffuse gas between galaxies would require further evidence.

A promising discriminator is [local spectroscopic completeness](completeness.md). It is possible to vary the emission model while holding both density legs fixed and to predict the pair response from source properties that were never fit to it. This would test the role of close companions versus survey effects. [Reproduction and storage](../research/storage.md) document the bounded stages. No new survey files are needed.
