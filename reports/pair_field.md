# A spectroscopic pair signal in ACT after subtracting individual galaxy associations

**Z31 · DESI luminous red galaxies and ACT DR6.02 · 13 December 2026**

**The broad radial signal survives subtraction on both galaxy positions and falls sharply with separation along the line of sight.** The excess of a scale-matched over a mismatched filter, comparing nearby with distant galaxy pairs, is **+17.10 ± 2.89** in billionths of Compton y per expected anchor with our optical normalization. A CIB-deprojected y map gives +17.15 ± 2.90. The narrow edge comparison fails. An association at the scale of a selected aperture does not establish a pressure edge or emission from gas between galaxies.

The important caveats are quantitative. Ordinary neighbor associations account for about 43% of the broad near result at actual centers before subtracting synthetic centers. On a restricted common footprint, masking catalog clusters removes about 28% of the remaining near-minus-far contrast. Selecting higher map coverage substantially weakens the evidence. A low-redshift spectral diagnostic is anomalous. A [controlled example](pair_field_method.md) produces a nonzero three-point integral using only emission by individual neighbors whose number changes with environment.

## Measurement

The [initial design](../research/pair_field_plan.md) was committed in 8f46fe1 after [earlier searches](random_radius.md) in the same data. This is a different, linear statistic evaluated at all eligible positions. Its units and weights differ from those of optical spread residuals. Treat significances as conditional on this experiment, including its geographic covariance assumptions.

* Use [DESI DR1](https://arxiv.org/html/2405.16593v2#S7.SS2) LRGs and two random halves with the same total survey weights. At each center, sum the signed contributions from neighbors in annuli of radii 8, 12 and 16 comoving $h^{-1}$ Mpc, excluding 3′ around the center. A quadratic filter gives positive weight at both radial ends and negative weight in the middle. Compare with [ACT plus Planck DR6.02](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) edge and broad contrasts at the same three radii. The primary statistic favors the three matched combinations over the six others.
* Compute each optical sum using actual neighbors less the survey random expectation. Measure the result at both real and random centers. **Subtract the random-center estimate.** The two halves are interchanged to prevent the same random sample from entering both sides of a pair. Subtract the mean sky contrast at random centers and normalize by the predicted number of weighted centers. The [equations, simulations and interpretation](pair_field_method.md) explain why this targets a windowed galaxy–galaxy–sky moment.
* Near includes $|\Delta\chi|<24$, far uses $84\le|\Delta\chi|<108$ in the same comoving units. They have the same total line-of-sight extent. Keep a 108-unit redshift-space clearance. ACT center coverage uses the same Z28 footprint, source-hole and map-belt checks. Require at least 80% usable in every band. The native fits retain 215 of 216 areas with ≥120 anchors per list. Of 1,014,819 actual anchors, 115,562 have zero near neighbors at radius 8, and 10,902 have none even at 16. There are 3,317,272 and 3,323,277 random anchors.

## What remains after the subtraction?

Values below are mean alignments with one regional standard error. The table gives $10^9$ times the y statistic. The two families of sky products use the same data. The CIB constraint suppresses one assumed spectral shape for the cosmic infrared background.

| Pair window and statistic | Edge y | Edge CIB deprojected | Broad y | Broad CIB deprojected |
|---|---:|---:|---:|---:|
| Near at real centers | 8.11 ± 1.38 | 8.90 ± 1.47 | 30.18 ± 2.69 | 31.01 ± 2.71 |
| Near at random centers | 5.01 ± .56 | 5.42 ± .57 | 13.09 ± 1.03 | 13.54 ± 1.03 |
| Near after subtraction | 3.10 ± 1.41 | 3.49 ± 1.48 | 17.09 ± 2.44 | 17.48 ± 2.49 |
| Far after subtraction | −.01 ± 1.29 | 1.20 ± 1.36 | −.01 ± 1.71 | .33 ± 1.68 |
| Near less far | 3.11 ± 1.94 | 2.28 ± 2.05 | 17.10 ± 2.89 | 17.15 ± 2.90 |

![Survey subtraction, radial comparison and map selection sensitivities](../figures/pair_field.png)

The first four rows of the figure show the near subtraction and far comparison. Rows below the second horizontal rule are alternative estimates of near less far. Intervals are pointwise 95% t intervals. For the eight primary y tests, directional Holm adjusted p for both broad near measurements is $1.11\times10^{-10}$ or smaller and for near less far $3.74\times10^{-8}$ or smaller. Across all nine spatial partitions these stay below .000052. This does not account for previous research directions.

The two edge measurements in the near slice narrowly pass in native areas (adjusted .044 and .038), but miss under some coarser partitions. The paired near-minus-far edge tests miss at .110 and .133. In a descriptive [all-direction test](moving_direction.md), the least significant broad near-minus-far contrast has t of 2.95 and 3.03. The narrow ordinary and CIB-deprojected values are .36 and −.04. Using a plain count with the same squared kernel norm instead of the compensated optical filter gives a broad ordinary near-minus-far response of −2.72 ± 2.74.

### Line-of-sight localization

![Alignment per 24 comoving distance units in absolute radial separation](../figures/pair_field_radial.png)

The two narrowest bins are doubled in this figure for a common horizontal normalization. Without rescaling, the ordinary broad integral is +13.19 ± 1.80 from 0–12, +3.91 ± 1.35 from 12–24, +1.06 ± 2.10 from 24–48 and +.65 ± 1.86 from 48–72. The [signed fraction](../results/pair_field_fractions.csv) contributed by 0–12 to the near integral is .772 with a pointwise 95% Fieller set [.658,.911]. There is no assumption of a top-hat distribution of physical separations. Peculiar velocities change radial separations in redshift space.

The [ACT detection list](https://arxiv.org/abs/2507.21459) also has a broad signal in redshift-compatible pair counts. Its near estimate is 12.67 ± .84 and near less far is 12.53 ± .92, in counts per thousand under the same normalization. The narrow edge comparison gives 4.56 ± .59 for near less far. All four cluster tests pass the separate correction. About .743 [.708,.780] of the broad near term comes from the first 12. Catalog selection is related to the microwave data and the pair-count diagnostic does not constitute an independent confirmation.

## Attempts to falsify the result

**Survey reference and regional dependence.** The synthetic broad near term is .434 [.363,.521] of the term at real centers after neighbor subtraction. For near less far, swapping reference halves on anchor and neighbor produces 16.05 ± 3.21 and 18.15 ± 3.12. Their paired difference is −2.09 ± 2.56. Pooling the randoms instead changes the result by +.14 ± .35 relative to the main estimate. Omitting the random sky mean increases it by .56 ± .09. The corresponding usable-fraction check also moves. This makes centering consequential.

The [follow-up diagnostics](../research/pair_field_checks_plan.md) were specified after the primary fit. For the broad ordinary near-minus-far result the native standard errors are 2.89 from derivatives, 2.90 from exact group deletions and 2.93 from 9,999 bootstrap resamples of whole native regions. The bootstrap percentile interval is [11.27,22.72]. Across nine partitions the bootstrap standard errors range from 2.47 to 3.14. Removing simultaneously the five native areas with the highest positive first-order influence leaves 14.29. Removing the five most negative leaves 19.82. Dependence across areas could still affect this inference.

**Cluster disks.** Selection for at least 80% coverage after a 5′ ACT disk mask leaves 916,700 real centers. On these same positions, the ordinary broad near-minus-far result is 16.19 ± 2.99 before changing the sky pixels and 11.61 ± 2.94 afterward. The paired change is −4.58 ± .64, a loss of .283 [.189,.451] relative to the pre-mask value. The CIB-deprojected loss is .284 [.190,.453]. Pixel removal changes the usable fraction by design. The missing pixels, survival of extended or unresolved sources, the selected anchors and environmental clustering prevent interpretation of the difference as a fraction of gas inside clusters.

**Other coverage.** At 95% usable in every band, the ordinary broad contrast becomes 7.60 ± 5.31 on 276,217 actual centers in 188 areas. The paired change from the main design on common areas is −9.05 ± 4.75. The corresponding compatible ACT count change is −3.06 ± .86 per thousand. This is a material sensitivity. Restricting to centers with at least three DESI tiles gives 19.64 ± 4.49, a change of +2.02 ± 2.75 on common areas. These are different populations.

**Control outcomes.** None of the sixteen prespecified controls passes native two-sided Holm, including far y and the main usable-fraction tests. The incompatible ACT pair broad near alignment is +2.26 ± 1.04 per thousand (adjusted .461). With one 24° grouping the standard error falls to .63 and adjusted p reaches .023. Some incompatible pairs may still arise in correlated structures or due to redshift errors. This result also warns about dependence on angular selection and the choice of covariance regions.

## A discrepancy in constrained maps

For the broad near-minus-far contrast, ordinary minus the one-constraint y product is −.05 ± .49 in billionths. The more constrained map nulling a CIB model and two spectral derivatives gives **36.27 ± 7.85**, compared with 17.10 ± 2.89 in ordinary y. The [release documentation](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) describes both a common 1.6′ nominal Gaussian beam and different effective angular bandwidths. Its quoted cutoff is near multipole 4,000 with three constraints, compared with about 17,000 for most maps. A comparison mixes noise, spectral response and angular transfer.

![Regional influence on the difference between the more constrained and ordinary maps versus temperature after thermal SZ deprojection](../figures/pair_field_spectral.png)

Here each point is the first-order contribution of one area to the broad near-minus-far response. The temperature product has thermal SZ deprojected. The y difference and temperature have correlations of −.927 below redshift .75 and −.867 above. **Two anomalies with these errors are highly dependent.** The 16 exploratory paired spectral tests include four observables in the combined sample, two redshift subsets and their difference. Below .75, the y difference is +38.78 ± 10.68 (adjusted p .00497). Temperature after thermal SZ deprojection is −228.7 ± 76.0 nK (.0384). The y difference above .75 is +.53 ± 8.90. The paired high-minus-low change on common regions is −38.29 ± 13.02 (.0439). With coarser regions the low difference can reach .051 and the redshift change .158. The ordinary blackbody temperature less its thermal SZ deprojected counterpart gives −47.74 ± 10.42 nK over the combined sample (.00013). All of these comparisons use overlapping channels.

These diagnostics are a reason to measure map covariance independently of the fitted signal and try displacing the optical pattern over the microwave sky. They do not identify a new emitting component. The split was available in the main plan but the spectral family was chosen after seeing these fields. No additional detection is claimed.

## Reproduction and limits

The [catalog](../src/actx/pair_field_catalog.py) and [C++ search](../src/actx/pair_grid.cpp) process 16,485,385 positions. See [inputs and direct checks](../results/pair_field_catalog.csv), [field integration](../src/actx/pair_field.py), [survey inference](../src/actx/pair_field_stats.py) and [bounded replay](../research/storage.md). Fifteen preflight cases and 54 further [direct checks](../results/pair_field_audit.csv) gave maximum optical differences below $1.4\times10^{-12}$, disk-integral differences below $8\times10^{-16}$ and exact detection membership. The main result retains zero-neighbor anchors. All data and code stay in the project.

Use [sample sizes](../results/pair_field_support.csv), [response matrices](../results/pair_field_matrix.csv), [primary and control tests](../results/pair_field_tests.csv), [subtraction terms](../results/pair_field_components.csv), [additional cuts](../results/pair_field_sensitivity.csv), [resampling](../results/pair_field_resampling.csv) and [spectral comparisons](../results/pair_field_spectral.csv). CSV units are millionths in y, microkelvin in temperature, fractions for coverage and normalized counts for detections. Inference uses held-fixed catalog normalizations. Tests across filters, fields and directions are correlated. The dominant remaining physical question is how much of this result can be generated by linear emission profiles attached to a clustered tracer catalog.

## Subsequent checks on 14 December 2026

[An audit of the periodic aperture cut](periodic_caps.md) recovered 17 previously vetoed centers. Across 96 re-evaluated entries changes are smaller than 0.004 of an original standard error. The original values remain here for reproducibility. [Moving the source masks](mask_translation.md) also shows that a redshift-localized loss of the tagged cluster contribution can survive displacement of the masks.
