# Two low-frequency radio measurements predict more of the ACT y residual

14 December 2026 · Z95–95b · [Conditioning plan](../research/racs_survivor_pivot_plan.md) d6e7492 · [Forecast plan](../research/racs_survivor_predict_plan.md) a30ce47 · [Archive ratios](racs_survivor_spectrum.md)

**On 3,685 unmasked radio pairs, using both 887.5 and 1400 MHz reduces held-out squared error in compensated ACT y by 2.76% over 887.5 MHz alone and 1.41% over 1400 MHz alone.** The individual errors are large. Both frequencies together explain only 3.81% of the squared error relative to predicting the training mean. The smaller improvement is sensitive to the holdout scheme. Neither improvement transfers convincingly to displaced controls.

This experiment tests predictive information in a specific radio sample, a fixed angular filter and a released [ACT DR6.02 product](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html). Prior work already studies [millimeter emission at low-frequency radio sources](https://academic.oup.com/mnras/article/445/1/460/985009), [radio contamination in ACT galaxy stacks](https://arxiv.org/abs/2607.08721) and [multi-frequency separation with galaxy cross-correlations](https://arxiv.org/abs/2606.28099). We make no priority claim. These predictions give no calibration of the true pressure at the source.

![Conditioning on radio brightness in turn, slopes at reference and source positions, and held-out predictive improvement](../figures/racs_survivor_pivot.png)

[PDF](../figures/racs_survivor_pivot.pdf). In a and b the legend gives the frequency held fixed. In c and d it gives the one-frequency predictor being compared with the two-frequency predictor. The lower frequency is 887.5 MHz except for the older pair row at 843 MHz. Panels c and d report a reduction in mean squared error (MSE), first as a fraction of one-band MSE and then in squared y units.

## Changing the brightness held fixed

Use the [Z93](racs_survivor_spectrum.md) northern sample from −40° to −25° declination. F is the geometric mean ASKAP flux, N is [NVSS](https://heasarc.gsfc.nasa.gov/W3Browse/radio-catalog/nvss.html) flux and S is [SUMSS](https://heasarc.gsfc.nasa.gov/W3Browse/radio-catalog/sumss.html) flux. Fit a slope per unit increase in A = ln(N/F) / ln(1400/887.5), or in B = ln(N/S) / ln(1400/843) for the older pair. A larger index means a flatter or more inverted observed spectrum. The measurements were taken at different dates with different beams. The outcome is the 2.1′ disk-minus-annulus y at the source less the mean of up to four such contrasts at 12′, in 10⁻⁶.

|Radio sample|N sources|Index|Fixed lower band|Fixed 1400 MHz|
|---|---:|---|---:|---:|
|All retained matches|3,685|A|−0.957 [−1.260, −0.654]|−0.774 [−1.098, −0.451]|
|Also matched to SUMSS|2,297|A|−0.967 [−1.379, −0.555]|−0.744 [−1.112, −0.377]|
|Same objects, older pair|2,297|B|−0.784 [−1.273, −0.294]|−0.424 [−0.827, −0.021]|
|−30° to −25° extension|1,314|A|−0.962 [−1.504, −0.420]|−0.855 [−1.535, −0.176]|

For each conditioning flux use a linear and quadratic log term and interact its bin with radio code, 18° right ascension and 5° declination. Extend the Z92 brightness bins to cover flux below 20 and above 300 mJy in the archive catalogs. Keep the signed and absolute radio change and morphology, noise and compact flags from Z93. Refit after every deletion. Intervals take outer limits over the [seven grids](racs_survivor.md) with 0.0125 in each Student tail for the two main slopes. The smaller samples are diagnostics. They were included in the pooled study and cannot offer independent confirmation.

* The estimated change of slope is +0.183 [−0.100, +0.466] for all 3,685. Holding the geometric mean of F and N fixed gives −0.864 [−1.156, −0.572]. Keeping only 2,173 objects with both measurements between 20 and 300 mJy gives −0.734 at fixed N. Replacing F in the color by each ASKAP epoch alone gives −0.779 and −0.767.
* At fixed N the on-source slope is −0.824, the reference slope −0.050 [−0.195, +0.096]. Requiring 10′ clearance gives −0.719, excluding nearby clusters −0.730, fitting second-epoch field intercepts −0.780, and requiring |D| below 0.05 gives −0.891. With A below −0.5 the slope is −1.112 [−1.852, −0.373]. For 544 sources on the flatter side it is −0.361 [−2.163, +1.441]. The [Galactic north split](../results/racs_survivor_pivot_support.csv) is empty in this sky. Northern here refers to declination relative to −40°.
* With common intercepts defined by lower-band brightness and a single linear log flux term, the two fits are exact changes of coordinates. The fixed-N slope equals the fixed-F slope minus ln(1400/887.5) times the log F coefficient. Numerically −0.956 + 0.287 = −0.669, with an interval of [−1.636, +0.298] for that alternative. The shared intercepts still condition on F. This is a warning about model dependence. The identity holds separately in every refit.
* Regress the color on all nuisance terms and compute shares of its remaining sum of squares. The ten largest shares total 6.73% at fixed F and 5.60% at fixed N. Inverse sums of squared shares are 593 and 717. These quantify [concentration of predictor variation](../results/racs_survivor_pivot_influence.csv) separately from geographic covariance.

[All slope estimates](../results/racs_survivor_pivot_main.csv) · [Grids](../results/racs_survivor_pivot_grid.csv) · [Implementation](../src/actx/racs_survivor_pivot.py)

## Predicting new directions

Withhold the entire set of sectors with a common value of floor(RA / 18°) modulo five. Predict each held-out y directly. For each input use ln(flux / 80 mJy), including all terms through degree two and the product in the joint model. Penalize the sum of squared nonconstant coefficients with weight one relative to the unnormalized sum of squared residuals. The primary forecasters see only their listed fluxes. All rows are nevertheless preselected using the same catalog and mask requirements. These results test spatial transport on inspected maps and do not constitute a blind sample.

|Predictor|MSE, 10⁻¹²|Mean absolute error, 10⁻⁶|MSE reduction vs training mean|
|---|---:|---:|---:|
|Training mean|4.5855|1.6929|0|
|887.5 MHz|4.5359|1.6822|1.08%|
|1400 MHz|4.4739|1.6716|2.44%|
|Both|4.4108|1.6602|3.81%|

The two main differences in MSE are **+0.1251 [+0.0556, +0.1945]** and **+0.0630 [+0.0198, +0.1063]** in units of 10⁻¹², positive for improvement. Use the same spatial procedure as above, deleting each region from both training and test, with full refits. Each fold improves against both benchmarks. Only 53.1% and 51.6% of the individual squared errors decrease. Omitting the ten largest absolute changes in loss after prediction yields +0.1275 and +0.0674. Clamping each design column and prediction to its training range gives a two-band MSE of 4.4075. The direct augmented least squares implementation and a second implementation aggregating fold and region cross-products agree numerically.

### When does the gain weaken?

* Withhold 72° sectors instead. The improvements are +0.1224 [+0.0414, +0.2033] and +0.0552 [−0.0090, +0.1195]. With 10′ clearance the second improvement also has a lower endpoint just below zero. The common-sky older pair gives +0.0933 and +0.0332, both with intervals covering zero.
* Linear models give +0.1259 and +0.0646. Including shape and epoch predictors in all models gives +0.1214 and +0.0610. Removing the penalty or increasing it by 25 times leaves positive gains on the original folds.
* On source positions before reference subtraction the gains are +0.1224 and +0.0720. At the reference positions they are −0.0008 and −0.0002, both unresolved. CIB-deprojected y at 2.1′ gives +0.1078 and +0.0562. For the triple map and tSZ-deprojected temperature neither gain is resolved. The [map release](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) describes different small-scale cutoffs. Differences in sensitivity need to be tested with common angular filters before assigning any spectral origin.

[Forecast estimates](../results/racs_survivor_predict_main.csv) · [Folds and absolute errors](../results/racs_survivor_predict_risk.csv) · [Influence](../results/racs_survivor_predict_influence.csv) · [Partitions](../results/racs_survivor_predict_grid.csv) · [Deletions](../results/racs_survivor_predict_delete.csv) · [Implementation](../src/actx/racs_survivor_predict.py) · [Reproduce with Z94](racs_survivor_score.md#reproduce)
