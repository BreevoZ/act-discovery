# Do adjacent ACT mask centers bracket an astronomical counterpart?

14 December 2026 · Z45e · [Test design](../research/registration_phase_plan.md) · [Half-step registration](astrometry.md) · [Geographic checks](registration_geography.md)

**An independent X-ray measurement preferentially lies near an integer grid line along the axis separating two adjacent ACT subtraction centers.** The result holds for horizontal and vertical neighbors. It is consistent with two estimates of one position landing in adjacent bins. It does not identify individual duplicates or establish how the ACT source catalog was made. The original test of directional narrowing at the native center remains inconclusive.

## Absolute phase

Use measured eRASS1 positions in degrees. Let the two phases be 2π times −120 RA and 2π times +120 Dec. Thus cosine is +1 on the corresponding integer lines of the ACT source-mask grid and −1 halfway between lines. This tests **where external positions fall on the grid**, including when the exact physical separation of columns varies with latitude. It is separate from looking for favored remainders of integer mask centers.

Around the [two-axis translated position](astrometry.md), include all pairs within ±60″ in both coordinates. Treat the eight translated background controls identically. Subtract their average from both the summed cosines and the counts before dividing. Denote the difference of west and north cosines by C. Compare a horizontal pair with single centers reweighted to its 10° declination distribution. Repeat for vertical pairs using their own distribution. Compute

    H = C(horizontal) − C(matched singles for horizontal)
    V = C(matched singles for vertical) − C(vertical)
    contrast = (H + V) / 2.

Here each distribution uses field counts. The control position moves but the absolute sky coordinate phase of any object stays fixed. All ratios and matching weights are recalculated under regional resampling.

| Type | Fields | Excess pairs | West cosine | North cosine |
|---|---:|---:|---:|---:|
| Single | 14,112 | 3,181.625 | −0.039 | −0.040 |
| Horizontal pair | 1,489 | 689.625 | +0.169 | −0.095 |
| Vertical pair | 1,134 | 520.250 | −0.012 | +0.228 |

H is +0.263 ± 0.048 and V is +0.241 ± 0.047. Their mean is **+0.252 ± 0.031**, with regional 95% bootstrap interval [0.189, 0.312]. Replacing cosine by sine gives −0.003 ± 0.032. Raw X-ray coordinates give +0.227 ± 0.032 for the cosine contrast. The primary width spans four full grid intervals on each axis. Half-widths of 30″ and 45″ give +0.249 and +0.255. The contrast is +0.412 ± 0.052 for entries with ≥20 counts, +0.184 ± 0.037 below. The exact phase and orientation question was developed after inspecting positions. The reference tail of 0.00001 from 99,999 random signs on jackknife pseudovalues is conditional and omits the earlier search.

[Group numerators and means](../results/astrometry_phase_groups.csv) · [Tests and resampling support](../results/astrometry_phase_test.csv) · [Variations](../results/astrometry_phase.csv) · [Declination detail](../results/astrometry_phase_detail.csv)

The red galaxies are sparse for this test. The eastern excess is only 28.125 and 21.875 for horizontal and vertical pairs. In 398 of 9,999 bootstrap draws at least one required excess or normalization failed. The estimate +0.44 ± 0.48 is inconclusive, even before allowing for unstable ratios. Western red galaxies give +0.35 ± 0.26. The emission-line sample has negative excesses and cannot supply this ratio. Finite means with the background subtracted can lie outside the range of a raw cosine. Avoid interpreting such values as individual positions.

![The alignment signal, comparison of truncation and rounding, and a separate scan over periods in the ACT sites.](../figures/registration_phase.png)

## Try to reproduce the sign with a toy model

In [simulations](../src/actx/registration_synthetic.py) use the observed distribution of declinations, uniform phase and two noisy spherical localizations of a single object. Add an independent 4″ per-axis error for the comparison catalog. Each scenario has 130,000 draws before classification. Truncating both coordinates to the lower integer gives contrasts +0.378 for 6″ scatter and +0.152 for 10″. Rounding gives −0.384 and −0.158. Two positions uniform in assigned adjacent cells, with one providing the comparison, give −0.0001. Concentrating positions about the middle of each bin with a wrapped 6″ Gaussian gives +0.009. The [simulation table](../results/astrometry_phase_injection.csv) includes narrower apertures.

These examples show sign discrimination under particular assumptions. The model omits selection with signal-to-noise, multiple bands and epochs, correlated errors, false positives and physical clustering. The measured amplitude cannot be inverted into an astrometric error or a fraction of duplicate sources without modeling these effects.

## A different periodicity in the integer centers

For the 26,053 eligible single subtraction holes and 1,312 inpainting holes, sum the complex exponentials of 2π times the integer column or row divided by a trial period. For periods 2 through 32 use the magnitude divided by the root sum of squares of regional complex magnitudes as the search statistic. Rotate the sites of each spatial block by a common random integer shift, uniform over the least common multiple of the periods. Reuse each shift for both masks and all periods and draw independent shifts for the two axes. Compare with the maximum of all 124 tests in each of 4,999 draws. This reference assumes exchangeable grid origins between blocks and conditions on their within-block pattern. Boundary selection and genuine grid dependence limit a literal randomization interpretation.

The two largest normalized amplitudes are **13.98 in row and 13.76 in column**, both for subtraction holes at period **three**. Both exceed every simulated maximum. The raw complex magnitudes per hole are 0.1784 and 0.1523. For inpainting the largest statistic is 2.41 at column period eight, with adjusted tail 0.336. Panels c and d have different vertical scales. See [all trials](../results/astrometry_lattice.csv) and [the tests on the original binary image](../research/lattice_plan.md).

## Reproduction

Use the [disk interlocks](../research/storage.md) and the existing [Z45 signed inputs](astrometry_method.md). These bounded stages use the previously extracted associations and positional fits. The direct comparison initially makes its own sparse pair lists from archived inputs. Preserve the geographic diagnostics and failed normalizations.

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh registration_transfer registration_direct registration_crossfit registration_overlap registration_phase registration_synthetic registration_diagnostics
```
