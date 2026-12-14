# The apparent ACT temperature displacement depends on which sign is common

14 December 2026 · Z53 · [Direction plan](../research/microwave_orientation_plan.md) · [Geographic prediction](microwave_geography.md) · [Common corner test](microwave_corner.md)

**A single offset near six arcseconds hides two different responses.** In each sky region, one sign of a three-pixel pattern in an ACT source mask occurs more often. For holes without a nearby low-frequency radio detection, the temperature gradient at the usual matching position is near zero for that sign. For the opposite sign it is large. Which side shows that gradient reverses across the sky. We can predict the sign of the gradient using the mask indices and two coarse sky cuts. This is a measurement inside a subtraction mask. It does not establish a shift in the positions of real sources.

## Which positions and which signs?

Use the [DR6.02 NILC](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) tSZ-deprojected temperature T and the [isolated single S disks](microwave.md). Field labels come from the zero-based mask indices. Select B, with both indices 0 or 2 modulo three. Define s = +1 for 0, −1 for 2 on each axis. A radio hit has at least one [NVSS or SUMSS](radio.md) row in a 40″ cap at the [half-step match](astrometry.md). A miss has none. Keep the two coverage regions separate.

Take the empirical [count orientation](lattice.md) at the midpoint of a 6° cell. On the west axis set o = −1 for 10° ≤ RA < 180°, +1 otherwise. On the north axis o = −1 for Dec < −5°, +1 otherwise. Call the sign s = o **favored**, even if the local sample happens to favor the other sign. No count or slope fitted within a test cell determines this label. The geographic rule came from previous inspection of counts, including these fields.

Start from the half-step position and move the measurement by s d on both coordinates, each with its own sign. Evaluate the signed response H = s G where G is the corresponding physical derivative of the [2′ normalized aperture mean](microwave_shift.md). Estimate H for the favored and other signs separately. Take a weighted average over cells containing both, weighting by n₀ n₂ / (n₀ + n₂). Do this separately on each axis and average. The **sum** of the two H estimates is precisely the earlier Z51 difference between unsigned slopes at 0 and 2. Their **difference** is sensitive to a gradient common to both signs. It equals the regional average of o times the sum of the two unsigned means. These two combinations can have very different zeros.

| B, no 40″ radio match | NVSS area | SUMSS area |
|---|---:|---:|
| Favored fraction, west / north | 61.5% / 63.3% | 61.1% / 62.3% |
| Favored directed slope at d = 0 | −0.03 ± 0.30 | +0.39 ± 0.41 |
| Other directed slope at d = 0 | +7.47 ± 0.35 | +4.46 ± 0.50 |
| Zero, favored | −0.05 ± 0.53″ | +0.85 ± 0.90″ |
| Zero, other | +13.18 ± 0.55″ | +9.78 ± 1.06″ |
| Paired difference of zeros | −13.23 ± 0.76″ | −8.93 ± 1.29″ |
| Zero of the sum | +6.66 ± 0.39″ | +5.35 ± 0.75″ |

All slopes are μK per physical arcminute and displacements coordinate arcseconds. Fractions refer to all B misses before matching by region. Zeros use piecewise linear interpolation on [the scan](../results/microwave_orientation_curves.csv). Uncertainties are 6° geographic deletion SE. Each calculation refits both curves on the same deletions. At the previous zero of their sum, the [differences](../results/microwave_orientation_transfer.csv) are still −7.59 ± 0.45 and −4.09 ± 0.60 μK per arcminute. The responses within each footprint cannot be described simply by changing the amplitude of a profile with the same center for both signs.

![Two different directed slope curves in each radio footprint and tests of controls and weighting.](../figures/microwave_orientation.png)

Panels a and b show the no-match temperature curves. In c, difference compares miss to hit using common cells. The lower three entries use the miss sample. Bars and shading show 1.96 geographic SE. Panel d decomposes the weighting effect described below. [PDF](../figures/microwave_orientation.pdf) · [Roots and support](../results/microwave_orientation_roots.csv) · [Regional contributions](../results/microwave_orientation_blocks.csv)

## Checks against sky gradients

| Favored minus other H at d = 0 | NVSS | SUMSS |
|---|---:|---:|
| Miss | −7.50 ± 0.46 | −4.08 ± 0.60 |
| Hit | −0.02 ± 0.43 | +1.60 ± 0.85 |
| Miss minus hit, paired | −7.25 ± 0.71 | −5.62 ± 1.01 |
| Miss, subtract A gradient | −5.53 ± 0.90 | −3.99 ± 1.12 |
| Miss, exclude cells straddling a cut | −7.87 ± 0.46 | −4.09 ± 0.60 |
| Miss, perpendicular | +0.00 ± 0.51 | −0.03 ± 0.70 |

Use regions containing all four sign × radio groups for the paired difference, with weight equal to the reciprocal of the sum of the four inverse counts. The first three rows across both regions make up the [six tests](../results/microwave_orientation_test.csv). Each miss or paired difference attains the Monte Carlo floor of 0.00006 after Holm adjustment (99,999 joint regional signs). Neither hit passes. Confidence intervals from 9,999 regional resamples are also tabulated. A denotes the five other index combinations. Subtracting its local mean derivative on each axis removes a gradient shared with A, and changes support and weights.

* In the independent **statistic** of the [1.5′ dipole](microwave.md) on the same maps, sites with at least two valid displaced cores give −7.54 ± 0.46 and −3.95 ± 0.57 μK. The average of the corresponding clean cores displaced by 30 coordinate arcminutes gives −0.13 ± 0.23 and −0.02 ± 0.33 μK. These use an angular moment instead of a derivative, so numerical agreement of the amplitudes is incidental.
* Grouping the same contributions in 12° and 18° clusters gives SE of 0.52 and 0.64 in NVSS, 0.62 and 0.53 in SUMSS. [Additional checks](../results/microwave_orientation_checks.csv) include 30° clustering, where a small number of surviving regions can make SE unreliable. [Separate sectors](../results/microwave_orientation_sectors.csv) generally agree on the sign among misses. The strengths vary. In NVSS the west comparison is −10.67 ± 0.99 and −5.62 ± 0.83 on opposite sides of the orientation rule.
* The other sign also has a larger positive slope in CIB-deprojected y at the origin, with differences −0.476 ± 0.064 and −0.306 ± 0.090 in 10⁻⁶ per arcminute. It has no stable crossing in ±15″ there. Standard y shows a different pattern and triple deprojection has weak localization. Map transfer, spectrum and source processing all matter.

## Why does pooling change the result?

For the [A-subtracted statistic](microwave_superposition.md), pooling changes the temperature zero by −2.31 ± 0.26 and −2.15 ± 0.50″. We can separate four contributions by evaluating the roots after each step. Temporarily remove A and trace the process through B fields.

| Change to the zero in arcsec | NVSS | SUMSS |
|---|---:|---:|
| Replace overlap weights by total B counts in the common cells | +0.03 | +0.03 |
| Within each such cell use actual sign counts | −1.57 | −1.05 |
| Include single-sign cells | −0.00 | −0.04 |
| Difference in the effect of A between pooled and local estimators | −0.77 | −1.09 |

Here the reference contribution is the difference between the pooled and local changes on reintroducing A. The [complete decomposition](../results/microwave_orientation_attribution.csv) gives uncertainties and results on fixed-displacement slopes. Order matters. The primary change within B is the uneven weight on signs with different directed response.

All these tests are exploratory. They reuse choices and data from earlier studies. Regional resampling assumes approximate geographic independence and sign tests also assume symmetric regional contributions. The relation between counts and gradients motivated the prediction. The next measurements [find boundaries using temperature](microwave_geography.md) and [collapse all four labels to a common location](microwave_corner.md#reproduction). Neither method identifies a location error in an astronomical catalog.
