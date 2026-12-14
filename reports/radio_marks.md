# Radio brightness lowers the forecast but leaves discrepancies in both regions

14 December 2026 · Z128 · [Plan](../research/radio_marks_plan.md) d8cdbe4 · [Marked bins](../src/actx/radio_marks_sums.py) 91d572b · [Estimation](../src/actx/radio_marks.py) 19f98a5 · [Support follow-up](../research/radio_marks_support_plan.md) 1d83436 · [Direct audit](../src/actx/radio_marks_shape.py) d25e52f

**Including the nearest radio component's flux density and a second-component flag lowers the predicted paired 2.1′ response by 0.89 at a 126″ exclusion. The revised prediction is +6.58. The observed value is +2.99.** The discrepancy remains negative on both sides of a sky gap larger than 28°. The same model predicts a change with aperture close to the measurement, with errors of opposite sign in its constituent steps. All y changes below use units $10^{-9}$.

![Four simultaneous tests, impact of each radio distance bin, alternative radio properties, and contributions to the aperture discrepancy](../figures/radio_marks.png)

[Vector figure](../figures/radio_marks.pdf) · [Source](../src/actx/radio_marks_figures.py) 8e8cfeb. Panel a uses joint 95% intervals on the four primary contrasts. Panel b attributes the change in the 126″ prediction to the fixed separation bins. Color highlights the first 15″. Panel c repeats the level test with other marks, using the marker key in a. In d a small residual aperture effect hides cancellation. Bars in c and d are 1.96 refitted bootstrap standard errors.

## A radio profile with two more measurements

Start with [Z127](radio_transport.md), fitting at survey randoms on the opposite region, then predicting the change at galaxies less the change at randoms in the test region. Both populations are outside 10′ of known ACT clusters in the same 394 sky and depth groups. Within each of the ten finite distance bins split into eight classes.

* Use integrated flux density at 1.4 GHz for the closest [NVSS](https://heasarc.gsfc.nasa.gov/W3Browse/radio-catalog/nvss.html) component. Bin boundaries are 5, 10 and 20 mJy, with equality in the upper class.
* Count all components within $144\sqrt2$ arcsec of the sightline. Split one from two or more. The open reference bin beyond 144″ remains a single class regardless of nearby components.

Estimate the mean change from the open bin in every training class. Divide each distance coefficient in the [original prediction](radio_transport.md#what-the-model-assumes) proportionally to the actual fraction of each subgroup among test positions in that bin. This is equivalent to refining the bins directly because the selection status is fixed inside the parent bin. The earlier distance estimator is recovered when all marks are collapsed.

The 80 classes in each training region have minimum counts 61 and 52. The corresponding galaxy counts are at least 87 and 65. There are 237,243 galaxy and 1,427,592 random positions within 144″ among the joint groups. Every training class is occupied in all 19,999 primary resamples for each of seven grids. [Support](../results/radio_marks_support.csv) · [Coverage](../results/radio_marks_coverage.csv).

## Two contrasts per veto

Keep $F_{2.1'}$ fixed, and define the model change to be the new forecast less the old forecast. The remaining error is the measured shift less the new forecast. Their sum recovers the original error exactly. Refit both predictions within each stratified two-region bootstrap draw using the same geographical blocks. Both use the same original data, so treating the forecasts as independent would give incorrect errors on the changes.

|Veto|Measured|Distance only|With marks|Model change ± SE|Simultaneous interval|Error ± SE|Simultaneous interval|
|---|---:|---:|---:|---:|---:|---:|---:|
|60″|+4.09|+7.05|+6.17|−0.88 ± 0.24|−1.45 to −0.31|−2.08 ± 0.71|−3.79 to −0.38|
|126″|+2.99|+7.47|+6.58|−0.89 ± 0.25|−1.48 to −0.30|−3.59 ± 1.05|−6.10 to −1.08|

[All tests](../results/radio_marks_test.csv). The 95% critical value is 2.387 over the four contrasts. Both remaining error intervals exclude zero in each spatial configuration. Neither primary error interval meets the previously set tolerance ±2. These checks use a model selected after inspecting the original discrepancy, and the estimates on the two regions are statistically coupled through training.

In the 126″ prediction the separate region errors are −3.45 ± 1.41 and −3.76 ± 1.67. The adjustment on adding the marks differs visibly between regions, −1.38 ± 0.40 and −0.27 ± 0.20. The pooled error for galaxies is −3.75 ± 1.09 and on randoms −0.16 ± 0.20. The latter is once again a cancellation between opposite signs, −2.23 and +2.50. The fitted prediction at one location depends on the other region's radio population, environment and ACT map properties.

## What changes the prediction?

[Model variants and other maps](../results/radio_marks_main.csv). With only the second-component flag the errors are −2.89 and −4.40. With only flux density they are −2.07 and −3.59. With both variables and an extra brightness split at 50 mJy they are −2.07 and −3.56. Adding distance boundaries at 2.5, 7.5, 90 and 108″ to the primary two-mark prediction gives −2.47 and −3.97. The direction of the residual is stable across these choices. The adjustments are not uniform in distance.

* The [contributions by distance](../results/radio_marks_shape_contribution.csv) to the 126″ prediction change are −0.184, −0.424 and −0.234 in the first three bins through 15″. The remaining terms approximately cancel. This attribution keeps the reference at >144″ fixed and the target counts unchanged. A second calculation [assigning explicit predicted means](../results/radio_marks_shape_agreement.csv) recovers every marked result checked, including the shifts relative to distance alone, to within $5\times10^{-11}$ in report units.
* For the [aperture effect](radio_central.md) the forecast changes from −7.47 to −8.42, close to the measured −8.83. Measured minus predicted is +1.54 ± 0.80 for the first 10″ and −1.96 ± 1.13 for what remains. The aggregate discrepancy is −0.42 ± 1.37. Opposing errors limit an inference based only on the pooled value.
* On the two alternative y products the 126″ errors are −2.43 ± 1.21 with CIB projection and −3.38 ± 1.17 with all three templates removed. On tSZ-deprojected temperature the corresponding estimate is +12.94 ± 9.96 nK. These products share data and have different angular transfer. They cannot separate physical components on their own.

## What went wrong with the extra resolution split?

The [NVSS field definition](https://heasarc.gsfc.nasa.gov/W3Browse/radio-catalog/nvss.html) defines an upper limit when the fitted major axis is not significantly resolved. Resolution depends on measurement uncertainty. See [Condon et al.](https://doi.org/10.1086/300337). In a supplementary run, splitting every class by the presence of this flag left 20 of 160 categories empty in each region. The original estimator rejected this comparison before resampling. Its coverage table records all proposed draws as unavailable.

In the [follow-up](../research/radio_marks_support_plan.md), all 20 categories are the resolved group with flux below 5 mJy. There are zero such cases on both sides, at both galaxies and randoms. All 116,608 galaxy and 705,960 reference positions in this faintest class have upper limits. Each of the missing combinations therefore has exactly zero target coefficient. Removing just those combinations leaves a 140-class calculation with complete observed support. Of 19,999 bootstrap refits, 63 have empty training categories and are omitted under the previous 1% limit. All deletion estimates exist. [Counts](../results/radio_marks_shape_categories.csv) · [Coverage](../results/radio_marks_shape_checks.csv)

The further 126″ prediction change is −0.07 ± 0.10 with simultaneous limits −0.32 to +0.18. This is conditional on selection and on the other two marks already used. Using the axis flag without either mark increases the discrepancy in absolute value. [Tests](../results/radio_marks_shape_projection.csv) · [Alternative outcomes](../results/radio_marks_shape_axes.csv). Differences in radio spectrum, resolution, flux-dependent completeness, source masks, unobserved galaxy populations and the relation between halo environment and radio activity remain possible. The prediction failure alone cannot identify an excess of thermal gas.

## Reproduction

Follow [Z127](radio_transport.md#reproduction) and the [host protection procedure](../research/storage.md). Recover all NVSS components out to the maximum joint radius. Resolve exact ties by catalogue order. Use separate declination scans and spherical angles to check 2,737 positions, including 1,062 with multiple components. Additional direct WCS and aperture calculations verify 966 positions. Across all joint groups the original counts agree exactly and the maximum difference in unnormalized sums is below $5.4\times10^{-11}$ in internal units. [Input audit](../results/radio_marks_audit.csv) · [Selection tests](../tests/test_radio_marks_sums.py) · [Prediction tests](../tests/test_radio_marks.py) · [Missing-category tests](../tests/test_radio_marks_shape.py)

~~~bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 256 -- bash scripts/reproduce.sh \
    radio_marks_sums radio_marks radio_marks_shape radio_marks_figures
python -I -S -B scripts/guarded.py --reserve-mib 256 -- python -m actx.radio_marks_sums --rebuild
~~~

All 13 result tables and figures repeated with matching hashes. A separate pass matched all 21 grouped archives. The complete suite passed 1,656 tests at 8e8cfeb.
