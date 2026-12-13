# Local survey completeness predicts an ACT galaxy-pair measurement

**Z34 · 13 December 2026 · An exploratory result on the existing DESI–ACT footprint.** About nine tenths of the extra prediction gained by permitting a DESI survey-weight dependence can be traced to the local completeness factor. A count of close spectroscopic companions adds information beyond this factor. Together these two optical attributes raise the prediction of a broad signed pair response from **27% to 63%** of the ordinary y measurement. The uncertainty on the latter fraction is large. The remaining discrepancy is sensitive to coverage and cluster masking.

[Method and tests](member_marks_method.md) · [Selection counterexample](member_selection.md) · [Analysis plan](../research/member_marks_plan.md) · [Bounded reproduction](../research/storage.md)

## What was predicted?

The existing [three-point measurement](pair_field.md) compares near and far radial slices with compensated angular filters and differences between galaxy and reference catalogs on both legs. It tests whether microwave structure around an anchor tracks the scale selected for counting its neighbors. An earlier [geographic prediction](member_profile.md) from common single-galaxy profiles fell short. Permitting brighter or fainter emission at positions with different survey weights helped appreciably.

We leave both optical legs, all original pair weights and all map pixels unchanged. We use the positions of 2,138,627 DESI DR1 luminous red galaxies to predict the ACT+Planck sky. At each position add an observed-frame circular profile depending on redshift and selected optical attributes. Fit all overlapping contributions together by pixel regression on other regions at least 24° away in right ascension. Apply the original signed estimator to the resulting sky prediction in each test area. We know the original measurement. Its value does not enter the loss used to train the coefficients.

* **U measures local completeness.** Divide WEIGHT_COMP by its mean at fixed 6° cell, Galactic cap, NTILE, FRAC_TLOBS_TILES and redshift tenth, then subtract one. This isolates variation within 141,529 strata. A control shuffles these values within the strata once, using a fixed seed.
* **N counts close companions.** Count other observed LRGs within 3′ and less than 24 comoving $h^{-1}$ Mpc along the line of sight. Cap at three. A far control F uses 84–108, and H uses more distant redshifts. The original optical score begins at 3′. These counts use the same survey, and the same galaxies can appear at different centers.

The additional profiles use five rings through 18′ in four redshift bins. The original 44 count columns through 60′ remain in every model. The [maps](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) are ordinary Compton y and y cleaned with one CIB spectral constraint. They have substantial shared information.

## Primary comparisons

The [six specified comparisons](../results/member_mark_comparison.csv) use billionths of Compton y per expected anchor. Errors are paired geographic standard errors. The two-sided t diagnostics use Holm across all six within each grid.

| Difference | Ordinary y | One CIB constraint |
|---|---:|---:|
| Local U prediction − shuffled prediction | +2.620 ± 0.169 | +2.683 ± 0.171 |
| Prediction with U and N − prediction with U and F | +3.547 ± 0.306 | +3.541 ± 0.310 |
| Measurement − prediction with U and N | +6.339 ± 2.817 | +6.202 ± 2.822 |

The first two differences persist across all nine geographic partitions, including grids up to 36°. The smallest absolute t over both maps and all partitions is 12.86 for local completeness and 6.71 for the companion contrast. These measure differences between model predictions on the same sky. They do not measure significance of a new astrophysical component. The residuals have two-sided adjusted p values of **.0509** on the native grid, ranging from .028 to .082 on the alternatives. The observed statistic and some of the motivating diagnostics were known before this analysis. These probabilities are conditional.

In the [ordinary map](../results/member_mark_models.csv) the observed value is 17.10 ± 2.89, the common-profile prediction 4.59 ± 0.36 and the U and N prediction 10.76 ± 0.59. The [paired fraction](../results/member_share.csv) is 62.9%, with a 95% Fieller interval of 47.3% to 93.2%. With the CIB constraint the corresponding prediction is 10.95 ± 0.60 out of 17.15 ± 2.90, a share of 63.8% [47.9%, 94.5%]. These fractions concern one signed statistic. They cannot be interpreted as fractions of thermal energy.

![Prediction of the three-point response and of held-out pixels](../figures/member_mark_transfer.png)

*Individual 95% geographic t intervals. Markers in the shaded row refer to the U and N model. C is WEIGHT_COMP. “All counts” uses N, F and H, with U. The interaction term is U times N.*

The same attributes improve the [held-out pixel loss](../results/member_mark_pixel.csv). In ordinary y the U and N model saves (7.07 ± 0.55) parts in ten thousand of map power, compared with (1.60 ± 0.26) for common profiles. Using U instead of its shuffle improves this fraction by (3.27 ± 0.27) parts in ten thousand. With U already in place, using N instead of F improves the saved fraction by (2.36 ± 0.30) parts in ten thousand. Pixel gains are small in absolute terms. The sky contains many structures and noise sources unrelated to these tracer positions.

## Which part of the weight matters?

The [DESI DR1 catalog](https://arxiv.org/html/2405.16593v2) includes corrections for completeness, imaging and redshift success. We split the change in total weight exactly into four additive pieces. The local term restores each galaxy's actual completeness in place of the mean in its stratum. We first attribute the gain by fitting every subset sum and averaging marginal predictions over the 24 orders. As a check, we evaluate the four terms at one common fitted slope and remove their projection on the original count templates. Both methods add back to the same net change. The [derivation](member_marks_method.md) explains why their component allocations can differ.

![Two decompositions of the gain over unit source counts](../figures/member_mark_terms.png)

*The bottom point is the change in predicted response when a survey-weight profile is added to the model. Bars are pointwise 95% intervals.*

Allowing the extra short-range survey-weight profile changes the prediction by 2.984 ± 0.190 in ordinary y. The corresponding change with the original 60′, eleven-ring extra profile was 3.157 ± 0.205. The [allocation over orders](../results/member_mark_budget.csv) assigns 2.732 ± 0.175 to local completeness, a share of 91.6% [88.0%, 95.2%]. The common-slope method assigns 2.694 ± 0.172 or 90.3% [87.7%, 92.9%]. For held-out pixel power the share from averaging over orders is 90.1% [84.5%, 96.2%]. In the CIB-constrained y map these three fractions are 91.6%, 90.2% and 90.9%.

Large weights matter. Capping C at two before forming U lowers the prediction gain by 1.109 ± 0.090. The original U alone adds 2.623 ± 0.167. Its shuffled version adds 0.004 ± 0.018, with a slightly worse pixel loss than the baseline. The permutation preserves the observed distribution inside strata. The reported regional error conditions on one fixed permutation.

## Close companions, depth and masking

Given U, N adds 3.549 ± 0.295. F adds 0.002 ± 0.066 and H adds 0.034 ± 0.030. Replacing the close count by a binary indicator reduces the prediction by 1.466 ± 0.156. Even with N, F and H already included, U adds 2.321 ± 0.157. The adjusted allocation of the joint gain of 6.172 ± 0.352 in the U and N model is 41% to U and 59% to N. Including their product after fitting U and the three counts adds another 0.489 ± 0.085.

![Completeness and companion contrasts under alternate cuts and disk masks](../figures/member_mark_controls.png)

*Pointwise 95% intervals. The last three rows have matched anchor eligibility. “Mask in test” removes ACT cluster disks from test apertures only. “Mask in both” also removes them during training.*

**The depth effect is large.** In the [spectroscopic inventory](../results/member_marks.csv) mean close counts before capping range from .13 for sources with one tile to .67 for seven. Among anchors with at least three tiles the N versus F contrast rises to 6.826 ± 0.537, up 3.279 ± 0.349 relative to the full sample. The local versus shuffled contrast decreases by 0.336 ± 0.117. These [depth comparisons](../results/member_stability.csv) include differences in population, observing geometry and pair weights. F and H sample different abundance distributions. The angular interval under study is particularly vulnerable to [fiber assignment effects](https://arxiv.org/abs/2411.12025).

**The residual is fragile.** At 95% usable area the ordinary-y residual is −2.15 ± 5.29 and the prediction-to-measurement confidence set is unbounded. Among deep anchors the difference is 4.02 ± 4.35. The low- and high-redshift differences are 9.37 ± 4.03 and 3.42 ± 4.00. Their [paired contrast](../results/member_mark_sensitivity.csv) is imprecise.

On matched pre-mask and post-mask centers, removing pixels within 5′ of ACT cluster detections reduces the residual by 3.84 ± 0.59 to 2.24 ± 2.88. Removing those disks during training too raises the residual to 5.15 ± 2.89. The local-versus-shuffle and companion contrasts on that last sample remain positive, 1.40 ± 0.12 and 2.18 ± 0.21. These cuts condition on structures selected with related microwave data.

[Regional refits](../results/member_mark_refits.csv) give unadjusted 95% percentile intervals of [2.30, 2.94] and [2.94, 4.17] for the two ordinary-y prediction contrasts. The interval [1.00, 11.68] for the simple residual excludes zero before accounting for the six tests and variation in eligibility. A broad discrepancy after subtracting the selected models remains possible. Its amplitude cannot be estimated precisely with these controls.

## What this result establishes

Survey-weight information has a reproducible association with held-out microwave pixels and with the signed pair response. A second predictor built from very close companions captures additional variation. The large gain does not require treating a completeness weight as a physical gas parameter. The attributes can trace unseen emitters, halo mass, occupation and observation strategy. Earlier [projected mass and unrelated-redshift tests](completeness.md) already showed how angular selection can enter such associations.

A [selection-only calculation](member_selection.md) shows that withholding emitters at random can produce a positive or negative residual from equal-brightness sources. An optimal predictor from observed core counts alone can fail this pair test. The next question is how much simple incompleteness changes the specific ACT–DESI estimator with the actual holes, signed weights and repeated source identities. An additional randomized thinning of observed positions can address this conditional question. Extrapolating to the true parent population would require a separate model.
