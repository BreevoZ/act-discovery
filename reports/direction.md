# Is there a 4° ring in the ACT mask discrepancy?

**Z43 · 14 December 2026.** We find a sharp **directional** feature on the western footprint. The angular residual at a 4° displacement along the right ascension axis ranks first in absolute value among 1,152 choices of radius and direction. Averaging over the other directions away from that axis leaves a result close to zero. A radial interpretation has little support.

[Design](../research/direction_plan.md) · [Footprint checks](../research/direction_clear_plan.md) · [Where the original signal came from](detector.md)

## A controlled change in orientation

Use the 82 western areas in [sample D](detector.md), with all optical and coverage selections at the original ACT mask. The response is the contribution of tagged ACT zero-flag detections to a signed galaxy-pair statistic. As before, take the strict response less a reweighted ordinary response matching the strict composition, at near less far optical separation. The **residual** subtracts the [predicted response averaging over bearings](circle_method.md). Numbers below are per thousand expected anchors and tables are per one.

Change the direction of the displacement applied to the mask that tags the cluster positions, using each sign separately and then taking their mean. An axis of 0° is increasing right ascension and 90° is north. We choose integer pixel translations by rounding the two components in the cylindrical map. At nominal radius $r$ degrees and direction $a$, the source pixels read at each location are offset by $\operatorname{round}[120r(-\cos a,\sin a)]$. The 5′ proximity and circle integrals are spherical at the *receiving* coordinates. The nominal shift is a map displacement. Its length on the sky varies with declination and direction.

![Western residuals standardized by additive regional magnitudes for 1,152 opposing shifts, all axes at four degrees, and the averages over axes.](../figures/direction_scan.png)

The open circle identifies the previously selected combination. Bars in the lower panels are one regional standard error. The shaded band spans ±7.5° around the right ascension axis. Adjacent directions, radii and the two signs share galaxies and clusters. [Every direction and sign](../results/direction_axes.csv) · [Radial means](../results/direction_radial.csv)

## How narrow is the trough?

At the selected map radius of 4°, the two sides give −1.385 and −1.267, with half difference +0.059 ± 0.329. Their mean is **−1.326 ± 0.294**. Rotating the axis by just +3.75° or −3.75° gives +0.532 ± 0.292 or +0.038 ± 0.325. This first step moves the center of a shifted hole by about 16′ along the map.

| Sample at 4° | Right ascension | Mean of 43 axes outside ±7.5° | Paired difference |
|---|---:|---:|---:|
| Ordinary | +1.006 | −0.047 | +1.053 ± 0.313 |
| Reweighted | +1.141 | −0.070 | +1.210 ± 0.282 |
| Strict | −0.186 | −0.073 | −0.112 ± 0.399 |
| Strict less reweighted | −1.326 | −0.003 | −1.323 ± 0.309 |

The mean across all 48 axes is −0.013 ± 0.045. Omitting the five nearest to right ascension gives −0.003 ± 0.049. The empirical SD over those 43 axes is 0.387. This describes the spread of measurements on the observed sky. The error on the mean is instead computed from joint area scores. [Design and shifts](../results/direction_profile.csv) · [Paired comparisons](../results/direction_checks.csv)

## Scope of the statistical check

For a given contrast let $q_g$ be the contribution from cell $g$ at fixed optical inputs. Hold its squared norm fixed under sign changes and use $U=\sum q_g / \sqrt{\sum q_g^2}$. Simultaneously flip entire rows of contributions, keeping shared sky cells paired across combinations. The chosen 4° mean is largest by absolute amplitude, absolute regional t and absolute U. The conditional reference has 19,999 draws. [Ranks](../results/direction_rank.csv) · [Search families](../results/direction_scan.csv)

| Search | Entries | Largest absolute U | Max tail | Mean square tail |
|---|---:|---:|---:|---:|
| Opposite means | 1,152 | 4.006 | .00790 | .164 |
| Means, half differences and individual directions | 4,608 | 4.006 | .02795 | .232 |
| Two radial averages at each of 24 radii | 48 | 2.354 | .4015 | .764 |

The reference is conditional on fixed optical inputs and independent symmetric regional signs. It does not include the adaptive choice of search and sample in [Z40](circle_search.md), [Z41](sweep.md) and [Z42](detector.md). The multiple grids and criteria use overlapping data. The [original direction](../results/direction_regions.csv) has absolute t between 2.68 and 4.52 on the nine geographic grids. Small effective counts, coherence across regions or asymmetry of the individual contributions could change the tails. No independent detection probability follows from them.

## How much survives footprint checks?

A pair contributes through its actual bearing and through a full circle of alternative bearings. We tested whether a failed footprint pixel lies within tagging distance anywhere on that circle after translation. Requiring clearance through a whole square of possible shifts discarded most pairs. We [added tests](../research/direction_clear_plan.md) using the two positions on one axis and using the set of all 96 positions at 4°. Both signs share a single clearance decision on each axis. The original optical terms and denominators stay fixed. Removed pairs then contribute exactly zero. The result describes how much of the original response survives.

![Number of surviving pairs at the right ascension axis and residuals under paired or common footprint rules, with paired changes.](../figures/direction_clear.png)

Bars are pointwise 95% regional t intervals, allowing for changes of optical inputs in regional errors. Cell counts in the table refer to contributing pairs, while optical inputs still use all 82 areas.

| Clearance | Cells with pairs | Pairs on right ascension axis | Residual ± SE | Change ± SE |
|---|---:|---:|---:|---:|
| Unrestricted | 82 | 256,631 | −1.326 ± 0.294 | — |
| Both directions on this axis | 80 | 253,056 | −1.351 ± 0.284 | −0.025 ± 0.045 |
| Both directions for every 4° axis | 58 | 160,437 | −0.914 ± 0.225 | +0.412 ± 0.200 |
| All pixel translations throughout a ±7° square | 46 | 70,649 | −0.357 ± 0.141 | +0.969 ± 0.279 |

The most local cut retains 98.6% of pairs. It makes little difference to the original discrepancy. With the broad square, the shift in response correlates at −0.880 with the original in regional scores. Averaging the other axes away from right ascension gives +0.047 ± 0.041, +0.062 ± 0.037 or −0.011 ± 0.015 under the three restrictions. [Axis-by-axis](../results/direction_clear.csv) · [Covariances](../results/direction_clear_focus.csv)

The [48-axis sign test](../results/direction_clear_scan.csv) gives a maximum tail of .00055 originally, .00020 for the paired condition, .00255 on the common 4° set and .314 for the square. The common 4° set also has a high mean square, conditional tail .00225. These are searches at **one already selected radius**. The larger area and search history matter. Changes under the most severe cuts combine geography and sensitivity to the selected catalog.

## What remains open

This test challenges a general 4° angular explanation. A chance association at selected locations, structure in survey coordinates or an instrumental effect are still possible. The checks do not identify which is responsible. They also say little about how often the actual source holes fall on specific galaxies. We next [inspect the native exclusions](../research/exclusion_geometry_plan.md), including their shapes, merging and centering, before testing such associations.

## Numerical checks and reproduction

Use the verified [Z42 samples](detector.md) under the [existing disk and environment safeguards](../research/storage.md). There are 2,305 displacements including zero for each of 256,631 pairs. The packed cap algorithm works on shifted copies of the pixel exclusions with a 5′ spherical margin. A rotating group of packed shifts is checked directly in each cell. The largest discrepancy from exhaustive arcs is 1.43 × 10⁻¹⁴ in probability. Sixty previous results and errors match within 5 × 10⁻¹⁵. Finite differences under regional reweighting agree to 8.61 × 10⁻¹⁴. In the paired check, no actual footprint hit cleared the angular condition, the stricter sets are nested, and all uncut contributions reconcile. [Validation](../results/direction_audit.csv) · [Geographic coverage](../results/direction_survey.csv)

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 288 -- bash scripts/reproduce.sh direction_extract direction_stats direction_clear direction_clear_stats direction_figures
```
