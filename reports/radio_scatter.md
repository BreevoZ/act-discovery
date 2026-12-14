# Local ACT aperture scatter predicts which NVSS components clear the source mask

14 December 2026 · Z72 and Z73a · [Primary protocol](../research/radio_scatter_plan.md) at d36b6ae · [Offset test](../research/radio_dilation_plan.md) at 2cd0abb · [Flux distributions](radio_dilation.md)

Within the same declination band, a 25% increase in local ACT temperature RMS is associated with **3.56 percentage points more source-mask clearance for bright NVSS components relative to the reference group**. The approximate simultaneous interval is 1.61 to 5.51 points. At 12′ or 24′ from the same components the differential slopes are close to zero. SUMSS gives an imprecise result. We find no conclusive evidence in the primary family for a change in mean Compton y or temperature among the retained bright components.

This is variation in the selection of radio positions by a public ACT mask. A single sample-averaged mask fraction can miss changes in the brightness distribution across the footprint. A [measurement of varying prediction errors](radio_declination.md) motivated this test. It does not establish their cause.

## Test and support

Use [NVSS and SUMSS](../research/radio_inputs.md) on their [Z65 disjoint sky regions](radio_direct.md). Bright is 50 ≤ F < 200 mJy, reference is 10 ≤ F < 20 mJy at each survey frequency. Require |Galactic latitude| > 20° and 16′ inside the ACT footprint. Count the proportion with 3.7′ clearance from the subtracted-source mask S. Require neither S nor inpainting clearance in the denominator. An individual exclusion can have several possible associations.

For the sky metric use [Z63](radio_uniform_method.md) equal-solid-angle positions, the first 2¹⁹ draws before selection of each of two independent Sobol scrambles per region. Apply the same geographic and footprint cuts, then 3.7′ clearance from S and inpainting. Exclude centers within 6′ of any full-catalog radio coordinate in the corresponding survey. The 2.1′ compensated aperture out to √2 times that radius cannot overlap a component's identical central measurement. There can still be overlap with its displaced controls and correlations on larger scales.

In each 6° cell take the square root of the mean squared compensated tSZ-deprojected temperature at these sites. The scatter includes sky signals and processing as well as instrumental noise. [ACT analyses discuss depth-dependent detection](https://doi.org/10.3847/1538-4357%2Facfe06). We have not equated this proxy to a source finder or inferred the threshold used by the [DR6.02 pipeline](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html).

|Support|NVSS|SUMSS|
|---|---:|---:|
|Cells retained|273|100|
|RMS sites retained|90,921|193,783|
|RMS 10th, 50th, 90th percentiles (μK)|12.40, 15.68, 18.86|12.67, 14.47, 15.81|
|Correlation of within-row log RMS between scrambles|0.772|0.639|
|Bright / reference before S and inpainting|28,456 / 66,706|13,135 / 24,349|
|Bright / reference in paired measurements|20,343 / 57,137|9,779 / 20,664|

Require at least 50 RMS sites in each half, ten bright and ten reference components per cell. [Flow](../results/radio_scatter_flow.csv) · [Metric by cell](../results/radio_scatter_exposure.csv). Both scrambles sample the same map. Their correlation measures agreement between site sets, with no claim of independent sky noise.

![Differences in source-mask clearance within declination rows and in two offset tests](../figures/radio_scatter.png)

Above, circle areas scale with the regression weights. The group gap is bright minus reference clearance. Center both axes within 6° declination rows using the same weights, on the log scale for the RMS. Below, pp denotes percentage points. “Less” subtracts the average at footprint-eligible displaced sites. Intervals use different scales for NVSS and SUMSS. [PDF](../figures/radio_scatter.pdf).

## What passed?

Fit one slope versus log(RMS) divided by log(1.25) and a separate intercept in every declination row. For a clearance difference, weight the cell by nm/(n+m) where n and m are its two counts. For [paired microwave means](radio_direct.md), require clearance from both masks at the component and at least two of its four 12′ offsets. Weight by the eligible component count. These are weighted projections. A 25% change exceeds much of the within-row scatter in SUMSS.

|Survey|Outcome|Mean|Slope ± SE|Approximate simultaneous interval|
|---|---|---:|---:|---:|
|NVSS|S pass gap (pp)|−14.26|+3.56 ± 0.60|[1.61, 5.51]|
|NVSS|Bright y (10⁻⁶)|−1.149|−0.103 ± 0.037|[−0.238, 0.033]|
|NVSS|Bright T (μK)|−1.292|+0.295 ± 0.283|[−0.487, 1.077]|
|SUMSS|S pass gap (pp)|−10.60|+3.17 ± 2.79|[−10.54, 16.88]|
|SUMSS|Bright y (10⁻⁶)|−0.791|−0.147 ± 0.130|[−0.999, 0.705]|
|SUMSS|Bright T (μK)|−1.189|−0.319 ± 0.912|[−5.072, 4.435]|

One [family of six](../results/radio_scatter_test.csv). Delete each cell in turn and refit all intercepts. Repeat for the six larger geographic partitions of [Z69](radio_predict.md). Envelope two-sided Student intervals with Bonferroni adjustment across the six tests, using the relevant number of regions less one degrees of freedom. The minimum region counts are 26 for NVSS and 10 for SUMSS. Correlation across remaining regions and errors in the RMS covariate can affect calibration. One coarse southern region can supply 55% of the variation used to fit the slope. Its large error limits the replication. [Deletion grids](../results/radio_scatter_grid.csv) · [Cell values and leverage](../results/radio_scatter_block.csv).

* On the same weights, the NVSS S pass rates are 72.21% and 86.47%, with slopes +7.74 and +4.18 points. The SUMSS values are 75.36% and 85.97%, slopes +9.14 and +5.98. The NVSS inpainting gap changes by +0.55 ± 0.18 points. Combined clearance gives +3.46 ± 0.59.
* The NVSS gap slope is +3.34 with a half-cell shift, +3.44 with equal cell weights, +3.68 deleting the greatest leverage cell, +3.77 after isolation and cluster cuts, and +3.52 with separate intercepts by row and 30° longitude interval. The two separate RMS halves give +3.08 and +3.24. Using all clear positions before the 6′ radio veto gives +3.73. In SUMSS equal cell weights give +10.08, adding longitude gives −0.94. Neither the size nor sign is stable there.
* The remaining bright NVSS sample gains 1.50 ± 0.53 mJy in mean flux per 25% RMS. The mean paired y slope is −0.095 ± 0.037 in 10⁻⁶ with separate intercepts by finer flux bin within each row. The reference group gives −0.029 ± 0.021 without this adjustment. The bright control-only y and T slopes are −0.023 ± 0.015 and +0.146 ± 0.109 μK respectively (y in 10⁻⁶). These are descriptive variations. [All outcomes](../results/radio_scatter_main.csv).


## Can a local change in available area explain it?

The [follow-up](../research/radio_dilation_plan.md) measures the same clearance at cardinal displacements from **every** eligible component, including those failing at the center. Require at least two controls satisfying the footprint and geography at each distance. Take their mean within a component and re-estimate the row slope of the bright-minus-reference difference after subtraction. Results are percentage points per 25% increase in RMS.

|Survey|Offset|At offsets|Center less offsets ± SE|Interval|
|---|---:|---:|---:|---:|
|NVSS|12′|−0.09|+3.65 ± 0.64|[1.69, 5.61]|
|NVSS|24′|−0.10|+3.66 ± 0.68|[1.79, 5.53]|
|SUMSS|12′|−1.12|+4.29 ± 2.74|[−10.27, 18.85]|
|SUMSS|24′|+0.72|+2.36 ± 3.19|[−8.70, 13.41]|

These four [paired differences](../results/radio_dilation_offset_test.csv) form their own approximate simultaneous family over [seven deletion grids](../results/radio_dilation_offset_grid.csv). Broad local coverage changes shared with these offsets do not explain the NVSS slope. A different coupling, for example a flux-dependent change in crowding on smaller scales, could matter. No correction for selection of this follow-up from previous analyses.

A displaced test can even erase the effect it is supposed to detect. For NVSS at **10′** clearance the mean gap at the center is −10.16 points and at 12′ it is −9.73. A [roughly 3′ exclusion](exclusion_method.md) near the component can enter both tests. The 24′ control instead gives −0.01 points. The corresponding on-minus-off slopes are +0.20 ± 0.57 and +1.66 ± 0.93. The difference between the displacements is much smaller under the main 3.7′ rule. [Detailed mask checks](../results/radio_dilation_offset.csv).

## Computation

Reused 695,468 existing 12′ mask records. Added only missing 12′ and new 24′ flags. Checked 896 map sites and 2,480 displaced positions against independent geometry, including failed centers. The largest tabulated map difference is below 6 × 10⁻¹³ in the stated units. [Site audit](../results/radio_scatter_audit.csv) · [Displacement audit](../results/radio_dilation_audit.csv) · [Flux distribution and reproduction commands](radio_dilation.md).
