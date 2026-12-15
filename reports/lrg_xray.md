# Three of four predictions fail for X-ray groups outside the ACT cluster exclusion

15 December 2026 · Z145 · [Design](../research/lrg_xray_plan.md) 6f982a4 · [Data](../src/actx/lrg_xray_sums.py) f9cb96e · [Inference](../src/actx/lrg_xray.py) 8698cad

**We cannot confirm the extra microwave contribution at separated redshifts around X-ray centres outside the 10 arcmin ACT cluster exclusion.** The estimated contribution to the LRG less random shift is +0.108 [−0.030, 0.245] in $10^{-9}$ in y. The probability change is +46.6 [−11.5, 104.8] per million initial sites. Only the alignment probability at compatible redshifts passes the pre-specified simultaneous threshold. Restoring ACT cluster neighbourhoods gives positive lower limits for all four comparisons. This second comparison has overlapping objects and sky with the [ACT measurements](lrg_alignment.md).

![Four eRASS1 sign tests and their counterparts after reinstating ACT cluster sightlines](../figures/lrg_xray.png)

[Vector](../figures/lrg_xray.pdf) · [Plot](../src/actx/lrg_xray_figures.py) c16afcb. Squares give the main comparisons and circles use the larger sample. For each sample the four bars have joint 95% limits. The two samples and the different quantities share noise.

## Selection

Use 12,247 [eRASS1 primary clusters and groups](https://erosita.mpe.mpg.de/dr1/AllSkySurveyData_dr1/Catalogues_dr1/BulbulE_DR1/erass1cl_primary_v3.2.html) with X-ray centroids and the adopted redshift BEST_Z. Positions with Galactic longitude above 180° in the [full LRG and random sample](lrg_parent.md) contribute to this comparison. Use the 2.1′ compensated y field, 16′ footprint and 3.7′ source and inpaint clearance. For the primary test exclude positions within 10′ of any ACT cluster. This removes the previously measured central ACT events. Both analyses use the same maps and spectroscopic survey.

Split the nearest X-ray centre matches at $|z-z_X|/(1+z_X)\le0.02$ and above 0.10, as for [ACT](lrg_alignment.md#a-probability-and-a-field). The former class is compatible, the latter separated. We count contributions within 2.1′. Recalculate the mean of WEIGHT_COMP within every included cap, sky, tile, tile-fraction and redshift stratum and divide each weight by its mean. The change in event probability is the sum of the weights gained or lost at the event positions, divided by the initial number of sites. The microwave contribution multiplies each gain or loss by the site's observed y before summation. Both use the difference between the galaxy and random rates.

|Selection|Sample|Total|Compatible|Intermediate|Cluster in front|Cluster behind|
|---|---|---:|---:|---:|---:|---:|
|Outside ACT|LRGs|537,467|142|101|588|25|
|Outside ACT|Randoms|3,237,889|108|469|3,588|212|
|Inclusive|LRGs|582,564|467|177|1,097|36|
|Inclusive|Randoms|3,481,892|211|868|6,100|328|

[Support by cap](../results/lrg_xray_support.csv). The separated sample overwhelmingly has X-ray groups in front. Scarce alignments, correlated sky and large weight changes at individual positions can all limit precision.

## Paired results

|Selection and class|Probability per million|Adjusted p|Change in y, $10^{-9}$|Adjusted p|
|---|---:|---:|---:|---:|
|Outside, compatible|44.8 [15.1, 74.5]|0.0018|0.067 [−0.004, 0.137]|0.0685|
|Outside, separated|46.6 [−11.5, 104.8]|0.1588|0.108 [−0.030, 0.245]|0.1759|
|Inclusive, compatible|196.0 [111.1, 281.0]|0.00005|1.635 [0.740, 2.530]|0.00015|
|Inclusive, separated|112.8 [36.6, 189.0]|0.00165|0.496 [0.132, 0.859]|0.00465|

[Tests](../results/lrg_xray_test.csv) · [Covariances](../results/lrg_xray_cov.csv) · [Coverage](../results/lrg_xray_coverage.csv). Resample 115 cells of 6° in two RA regions with replacement, retaining the four estimates jointly in 19,999 draws. The critical value for the largest absolute standardized error in the primary test is 2.476. On seven grids the numbers of positive joint lower limits are six for compatible probability, four for compatible y, two for separated probability and three for separated y. The inclusive sample has all lower limits above zero on each grid. Restoring sightlines can change both the number and the nature of the systems represented. Reporting the inclusive result as an independent confirmation would ignore that selection.

For separated pairs outside the mask the contribution to y is 0.103 ± 0.050 at LRGs and −0.005 ± 0.025 at randoms. At constant denominator restricting to the two explicit spectroscopic types gives 0.013 ± 0.030 for their difference. With only radio-clear events it is −0.005 ± 0.036. After local clipping of C at three it is 0.097 ± 0.043. On the original sample removing any one cell yields a difference between 0.074 and 0.122. This range measures the influence of a single deletion, with no implication for a confidence level. [Map, cap and sensitivity checks](../results/lrg_xray_effects.csv) give pointwise deletion errors.

## Reproduction

Follow the [host guard procedure](../research/storage.md) starting from the [Z143 inputs](lrg_parent.md#reproduction). Use RA_XFIT, DEC_XFIT and BEST_Z_TYPE from the [released data](https://arxiv.org/abs/2402.08452). The spectroscopic check uses spec_z_boot and cg_spec_z. Keep the remaining literature redshifts only in the main sample.

~~~bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh \
    lrg_xray_sums lrg_xray lrg_xray_figures
python -I -S -B scripts/guarded.py --reserve-mib 192 -- python -m actx.lrg_xray_sums --rebuild
~~~

[Audit](../results/lrg_xray_audit.csv) · [Weights and selection tests](../tests/test_lrg_xray_sums.py) · [Interval tests](../tests/test_lrg_xray.py). Independent local normalizations and group sums agree to $2.6\times10^{-12}$ in file units. Saved probabilities are fractions. Multiply by a million to obtain the displayed units. Multiply saved microwave measurements by 1,000.
