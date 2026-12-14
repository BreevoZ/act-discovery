# Does the western discrepancy recur when we move the mask?

**Z41 · ACT DR6 and DESI DR1 · 14 December 2026.** A surprising angular residual in the [earlier search](circle_search.md) is concentrated around two of six chosen displacements, ±4° in right ascension. The mean at 60 more distant test positions is consistent with zero. The difference between old and new positions looks large if we forget why the comparison was chosen. [Conditioning on that choice](sweep_selection.md) substantially changes the interpretation.

[Repeat design](../research/sweep_plan.md) · [Opposite shifts](../research/sweep_opposite_plan.md) · [Individual detections to check next](../research/detector_plan.md)

## Change only the cluster tag

Keep the galaxy and random apertures and the optical measurement fixed at the true mask position. A tag means that the ACT cluster center lies within 5′ of a failed source or inpainting pixel under the assigned mask. Hide the cluster's direction from each aperture center and use the [fraction of the possible circle](circle_method.md) that is tagged to predict the contribution to the [signed pair response](pair_field.md). The **angular residual** is observed less predicted. Values below are per thousand expected anchors, near less far in radial distance. The CSV files give values per one. A negative sign can come from several different signed weights.

The western measurement uses the same 73 geographic cells and redshift-compatible detections with zero catalog flags. “Total change” compares strict coverage (95%) with ordinary coverage (80%). “Within strata” first reweights the ordinary reference counts to the strict composition in sky cell, redshift and tile coverage. Both compare two angular residuals. The western sample has 238,060 candidate aperture–detection pairs with 57,603 under strict coverage. Both samples include random apertures. [Counts](../results/sweep_support.csv)

![Residuals across the original and newly placed masks, and dependence on offset from the original positions.](../figures/sweep_displacements.png)

[Estimates and regional errors](../results/sweep_design.csv) · [All displacements](../results/sweep_profile.csv)

| Tag positions | Number | Total change ± SE | Within strata ± SE |
|---|---:|---:|---:|
| Original ±2°, ±4°, ±6° | 6 | −0.521 ± 0.184 | −0.593 ± 0.173 |
| Adjacent, 3′ to 27′ away | 60 | −0.172 ± 0.105 | −0.220 ± 0.105 |
| Fresh, 33′ to 57′ away | 60 | +0.092 ± 0.078 | +0.048 ± 0.075 |
| All new positions around the six | 120 | −0.040 ± 0.065 | −0.086 ± 0.065 |
| Original less fresh | paired | −0.613 ± 0.197 | −0.642 ± 0.181 |

Every 6′ increment from 3′ to 57′ enters on both sides of each old position. Coverage stays fixed throughout. “Fresh” refers only to tag position. The same galaxies and clusters contribute across many positions. None of these standard errors count shifts as independent. In the [four local tests](../results/sweep_primary.csv) the fresh averages have Holm p .477 and .519. The old-minus-fresh comparisons have .00786 and .00286. Their paired 4,999-draw regional bootstrap intervals are [−1.011, −0.243] and [−1.005, −0.294]. The local adjustment does not cover the earlier search.

## The symmetric trough near four degrees

After seeing the curve, we [tested the average and half difference](../results/sweep_symmetry.csv) at each of 63 absolute displacements above 1°. We included both ACT lists, the original 80% sample and both changes, and three footprints. The complement contains the 98 other full-sample cells. It uses the full-area aperture definition in those cells. Its normalization and reference mean are estimated separately. The western definition also restricts individual apertures geographically.

![Opposite right ascension shifts and geographic dependence of the angular residual at four degrees.](../figures/sweep_opposite.png)

| Zero flags, mean at ±4° | 80% sample | Total change | Within strata |
|---|---:|---:|---:|
| Western | +1.120 ± 0.338 | −1.342 ± 0.309 | −1.494 ± 0.296 |
| Other 98 cells | +0.073 ± 0.243 | −0.108 ± 0.235 | −0.103 ± 0.201 |
| All 171 cells | +0.587 ± 0.213 | −0.752 ± 0.200 | −0.821 ± 0.188 |

The two western within-stratum estimates are −1.499 and −1.489, with regional score correlation −0.202. The adjacent opposite-shift mean at 237′ reaches −1.394. The 4° mean is −1.412 including flagged detections. [Deleting individual western cells](../results/sweep_cells.csv) puts the zero-flag mean between −1.574 and −1.385. Its absolute t ranges from 3.40 to 5.45 on [nine grids](../results/sweep_opposite.csv). Substantial concentration remains. The inverse sum of squared shares of the squared regional terms falls from 13.9 equivalent equal contributors to 1.8 at the shifted 36° grid.

For each contrast sum its additive regional contributions, holding optical inputs fixed, and divide by the square root of the sum of their squares. Under independent symmetric regional signs, 19,999 common sign patterns across all 171 cells preserve the overlaps and both directions. The [maximum absolute standardized sum](../results/sweep_joint.csv) over 2,268 contrasts is 4.195 at the western 4° mean, tail .00655. The mean squared standardized sum has tail .0023. The signs must be symmetric even conditional on their joint magnitudes and the fixed survey for this reference to apply. A zero ensemble mean alone would be insufficient. This additional search was chosen because of the feature and shares the same objects as Z40. It cannot assign a discovery probability to a 4° scale. In particular a fixed offset in right ascension represents different physical angles at different declinations.

## Falsification and validation

* Across the central ±60′ at 1′ intervals including zero, no comparable extreme appears. [Maxima across 726 tests per footprint](../results/sweep_shift.csv) give tails .450 west and .912 full.
* [Footprint clearance](../results/sweep_support.csv) flags a pair if a circle can be tagged by a failed footprint pixel at any integer column displacement from −834 through +834. This affects 4,269 of 501,625 compatible pairs and 2,127 of 238,060 western zero-flag pairs. Keeping the original denominators and dropping the affected contributions changes the western within-stratum old-minus-fresh estimate from −0.642 to −0.624.
* [Circle checks](../results/sweep_audit.csv) compare an independent direct integral to a rotating subset of packed positions and to the footprint calculation. Maximum absolute discrepancy 3.55 × 10⁻¹⁴. [All 72 historical estimates and errors](../results/sweep_checks.csv) agree within 5 × 10⁻¹⁵. Full and compressed estimates agree under random regional reweighting. Finite differences reproduce the scores within 9 × 10⁻¹⁴. [Deletion and score records](../results/sweep_leverage.csv)
* The original seven shifts entered the eligibility rule for geographic cells, including the requirement of at least 120 strict centers in each of the three lists for every shift. This source of dependence survives holding selection fixed. We also need to distinguish a few influential clusters from a shared spatial effect, and a strong ordinary-sample residual from a new loss under strict coverage.

## Reproduction

Follow the [Windows disk guard and environment instructions](../research/storage.md) using existing Z39 and Z40 inputs. Run just the seven named stages below with 192 MiB reserved, increasing the reservation if the prerequisites have to be rebuilt. Retain earlier masks and signed summaries. A run from cached regional sums verifies every original-shift aggregate before inference.

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh sweep_extract sweep_stats sweep_selection sweep_covariance sweep_figures sweep_opposite sweep_geography
```
