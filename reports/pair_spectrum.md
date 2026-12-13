# A predicted common fluctuation in ACT maps at DESI galaxy pairs

**Z32 · 13 December 2026 · Exploratory diagnosis of the [Z31 result](pair_field.md).** Both the sample split and the discrepancy were seen before this analysis. The sign and approximate magnitude of their error correlation can be predicted using microwave maps at other sky positions. A substantial part of the low-redshift shift has the sign expected for a common fluctuation. A smaller discrepancy remains. The broad association in ordinary y is stable to this diagnostic.

## What is compared

We keep the symmetrized DESI DR1 LRG pair statistic, with a difference of near and far radial windows, along with its broad angular filter and the original 6° geographic blocks. The [measurement](pair_field.md) and [derivation](pair_field_method.md) define all cuts and units. Δ denotes y with a CIB spectrum and two derivatives deprojected less the ordinary y product. T denotes temperature with thermal SZ deprojected. B denotes the less constrained blackbody temperature. A different y map has only one CIB constraint. Each reported response is per expected anchor. We use billionths for y and nK for temperature. The signs of the one-constraint contrast here and in Z31 are opposite by definition.

**Dependencies matter.** The [ACT DR6.02 release information](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) specifies 1.6′ nominal smoothing, residual foreground concerns and a much lower effective upper multipole near 4000 for three constraints. The [component separation method](https://iris.uniroma1.it/bitstream/11573/1720276/1/Coulton_Atacama-cosmology-telescope_2024.pdf) uses multiple input channels. Final maps share sky, noise and filtering. A constraint that targets a spectral component cannot ensure that two products have independent errors. We ask whether their errors move together when the optical and microwave patterns are moved out of alignment.

## Predicting the shared variation

For each target patch, train a covariance model using map spectra with centers at least 20° away in right ascension. The primary fit uses 337–416 of 427 existing 4° charts. Every individual training map has weight below .0031. Combine these covariances with the actual power of that patch's optical template in two directions and multipole bins 500 wide. The predicted change in Δ per unit T is the **ratio of the summed covariance to the summed T variance**, before consulting the measured joint excursion. It has no coefficient fitted to Δ and T at the aligned positions. The [plan](../research/pair_adjoint_plan.md) specifies controls and qualifications. See the [implementation and calibration notes](pair_spectrum_method.md).

| Sample | Δ | T | Predicted correlation | Measured correlation | Predicted slope | Δ after regression |
|---|---:|---:|---:|---:|---:|---:|
| All | 19.17 ± 7.33 | −111.35 ± 48.24 | −.890 | −.926 | −.1214 | 5.65 ± 2.92 |
| Below .75 | 38.78 ± 10.68 | −228.74 ± 76.05 | −.911 | −.927 | −.1243 | 10.35 ± 4.03 |
| At least .75 | .53 ± 8.90 | 1.38 ± 60.95 | −.850 | −.867 | −.1159 | .69 ± 4.48 |

The measured correlations here are from paired regional influences and the quoted errors are one native regional standard error. For example, multiplying −.1243 by −228.74 predicts +28.43 in the low sample. The measured low slope would have been −.1301. Varying the exclusion to 60° gives a remainder of 10.36. Masking additional sources in training gives 10.56 and using 2° charts gives 9.47. Adding first-order changes in the calibration tile weights and area weights raises the main low-sample error from 4.03 to 4.04. Across nine regional partitions the fixed-slope error ranges from 3.32 to 4.39. Nominal ratios of estimate to error in this table have no correction for choosing this question after examining Z31.

**A failed amplitude prediction.** The primary covariance predicts low-sample T scatter of 99.98 nK and Δ scatter of 13.64, exceeding the regional estimates of 76.05 and 10.68. The predicted residual scatter is 5.63 versus 4.03 observed. These discrepancies matter for any inference based on theoretical error bars. The release does not guarantee stationarity of the map covariance. The projected spectra are binned and tapered, and the calculation neglects correlations between patches. Only the paired measurement propagates structural variations in the observed sample.

## An empirical check away from the pairs

![Measured y difference and temperature with one common shift in right ascension, and their profiles near the real sky](../figures/pair_displacement.png)

The left panel shows the 322 shifts by ±2° through ±6° in steps of 1.5′ on the right ascension coordinate. The optical weights stay fixed. The line uses the predicted slope and the diamond marks the original sky. The right panel also shows intermediate shifts for illustration. The shifted maps are tested with real mask holes and after using the nearest usable pixel within 12 pixels for small gaps.

In the low-redshift sample, coherent displacements give slopes of −.1231 and −.1284 and correlations of −.897 and −.920, respectively. The minimum retained squared template weight across shifts is 92.7% or 95.7%. Treating region shifts as independent gives slopes of −.1313 and −.1327 with Δ scatter of 11.19 and 11.13, compared with 8.90 and 9.35 for common shifts. In each treatment 6/322 shifted residuals are at least as far from the displaced mean as the original one. Adjacent displaced Δ values have correlations of .94–.95. **These counts are descriptive.** The shifts form two short arcs of a single sky. They alter source coverage and can retain associations with structure. They cannot supply 322 independent null draws.

Ordinary y paired with T has a much smaller predicted slope. The total changes from 17.10 ± 2.89 to 17.05 ± 2.89. The one-constraint change relative to ordinary y is +.11 ± .49 after the T regression. B less T is still negative at −52.57 ± 10.47 nK. Comparing temperature channels is useful, although differences of constrained products need not isolate a physical component.

## Angular resolution

With separate slopes for 500-wide bands and directions, and small gaps filled, the low-sample residual is 8.34 ± 3.67. Of that, 4.59 ± 1.60 comes from below 500 and 1.57 ± .59 from above 4000. At the high end the three-constraint term alone is .021 ± .055 and the ordinary term is −1.52 ± .60, illustrating the bandwidth issue. A [Gaussian calibration exercise](../results/pair_angle_injection.csv) also shows that coarse bands can overpredict large-scale scatter in a colored field.

We then specified a [finer check](../research/pair_fine_plan.md), using overlapping 8° training charts, bands of width 50, and twice the margin around the weighted patches. The primary common filter has full response up to 3000 and a half-cosine taper to zero by 4000. Below .75, **37.64 ± 10.64** in this filter becomes **6.17 ± 3.32** after remote, scale-dependent regression. This is a reduction of about 84% in the measured difference. The unfiltered full-band diagnostic with fine regression below 4000 gives 7.39 ± 3.56.

![Training slope and cumulative contributions in the low sample](../figures/pair_fine_gain.png)

| Change in calibration or measurement | Low-sample residual in the common filter |
|---|---:|
| Main fine model | 6.17 ± 3.32 |
| Training separation 60° | 6.15 ± 3.33 |
| Additional source masks in training | 7.19 ± 3.31 |
| Estimate slopes with angular differences | 6.13 ± 3.32 |
| Group the same training modes into 500-wide bands | 7.43 ± 3.52 |
| Leave target holes unfilled | 6.71 ± 3.52 |

Errors for the first row span 2.49–3.50 with the nine area definitions. In one coarse grid the largest individual region contributes .74 times the error. For the common filter the predicted standard deviations of Δ and its residual are now 11.34 and 3.14. These are closer to observed than the corresponding 14.15 and 5.56 forecast after grouping the same training modes into coarse bands. In the inner 500–3500 comparison the remainder is 3.64 ± 3.07. The fine common-band remainder at higher redshift is 1.96 ± 3.03. In the combined sample it is 4.01 ± 2.03.

![Effects on the constrained map comparison and on the ordinary y measurement](../figures/pair_fine_comparison.png)

At right the common filter gives an ordinary y response of 18.15 ± 2.79. It changes only to 17.77 ± 2.78 after the scale-dependent diagnostic. The one-constraint y response gives 18.40 ± 2.79 before and 18.00 ± 2.79 after. Horizontal intervals are nominal 95% Student intervals with fixed calibrations. Filtering itself changes the response and these intervals are highly correlated.

## Interpretation

The dependence of Δ on T transfers to positions away from the pairs. Its contribution predicted at the true positions is substantial, although the single-slope and angular analyses do leave positive residuals at low redshift. Given the differing bandwidths, spectral and geographic sensitivities, and the selection of this question from previous measurements, this provides **no compelling evidence of an additional physical component**. It would also be unsafe to assume the remaining term is zero. Any real pair association in T changes what is subtracted. The [injection test](pair_spectrum_method.md) shows that this can even reverse a signal. We retain the original pair estimates for physical model tests.

The [method and table index](pair_spectrum_method.md) gives the scatter assumptions and direct checks. The [storage guide](../research/storage.md) lists the bounded reproduction stages. An important remaining question is whether a map constructed from individual galaxy profiles predicts the ordinary signal.
