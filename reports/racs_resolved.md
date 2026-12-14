# Does the RACS resolution flag predict ACT source selection?

14 December 2026 · Z98 · [Plan](../research/racs_resolved_plan.md) · [Color and prediction](racs_resolved_transfer.md)

**The sign was a surprise.** At comparable radio flux, spectral index and observing conditions, sources flagged as resolved have **2.36 percentage points more** excess matches to ACT source-mask centers [0.84, 3.89]. We had expected fewer. The contrast is close to zero at the step immediately before adding spectral information. In surviving positions, the difference in compensated y is +0.007 [−0.230, +0.245] in millionths. Both groups have negative adjusted means near −0.59. We cannot identify any change in thermal pressure from these comparisons.

![Selection changes with the adjustment and the paired map contrast stays near zero](../figures/racs_resolved.png)

[Vector figure](../figures/racs_resolved.pdf) · [Estimates](../results/racs_resolved_main.csv) · [Grid fits](../results/racs_resolved_grid.csv) · [Deletions](../results/racs_resolved_delete.csv)

## Two different populations

Start from the [two-epoch study](racs_epochs.md) of radio pairs at 887.5 MHz. [RACS-low1](https://arxiv.org/abs/2109.00956) has a common 25″ beam. We require one fitted Gaussian and a total to peak flux ratio below 1.12 in this first catalog. [RACS-low2](https://doi.org/10.1017/pasa.2026.10225) has finer, spatially variable resolution. Figure 5 in the release paper describes the signal-to-noise dependent flux ratio criterion used to identify resolved sources. The second catalog's resolution flag and its S or M source code provide distinct information. We use both codes within each flag. Resolution here describes a fit at the catalog beam scale. Compact cores and diffuse emission can coexist.

Use reciprocal radio matches within 6″, isolation beyond 90″ in both catalog subsets, |b| > 20°, −40° ≤ declination < −25°, both fluxes at least 15 mJy, and geometric mean F in [20, 300) mJy. Subtract the local median of the log second to first flux ratio, computed separately by flag and code using the [Z85 reference rule](racs_epochs.md). Require the [older radio match](racs_increment.md) to [NVSS](https://heasarc.gsfc.nasa.gov/W3Browse/radio-catalog/nvss.html) within 10″. Write N for that 1400 MHz flux and A = ln(N/F) / ln(1400/887.5).

| Quantity | Flag 0 | Flag 1 |
|---|---:|---:|
| Sample in ACT footprint | 4,490 | 4,880 |
| Code S / M | 2,159 / 2,331 | 1,305 / 3,575 |
| Median F, mJy | 32.67 | 44.00 |
| Median A | −0.840 | −0.890 |
| A ≥ −0.5 | 19.62% | 9.80% |
| Median first flux ratio | 1.030 | 1.041 |
| Median second flux ratio | 1.051 | 1.102 |
| Matched to a mask center | 404 | 526 |
| Excess over 24′ controls | 8.86 pp | 10.67 pp |
| Surviving map comparison | 3,685 | 3,892 |

[Selection counts](../results/racs_resolved_selection.csv) and [flow by group](../results/racs_resolved_flow.csv). Use the same [ACT DR6.02 maps and masks](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html), 16′ footprint criterion, and 40″ radius around [translated](astrometry.md) [geometric centers](exclusion.md) as Z85. Subtract the fraction of eligible 24′ references with matches. A mask center can represent a blend. The map experiment selects for ≥3.7′ clearance from both source masks at the object and at least two controls separated by 12′. Measure a 2.1′ disk mean less an adjacent equal-area annulus, then subtract the average control response as in [Z92](racs_survivor.md). None of the 930 central matches enters the survivor test.

## What changed the estimate?

| Successive controls | Excess match difference, pp | Paired y difference, 10⁻⁶ |
|---|---:|---:|
| None | +1.807 | +0.018 |
| Cells in sky, code and brightness | −0.802 | +0.161 |
| Log F and its square | −0.828 | +0.163 |
| Signed and absolute local change | −0.225 | +0.159 |
| Shape, position, noise, field radius, NVSS compactness | +0.036 | +0.095 |
| Spectral index terms | +2.331 | +0.009 |
| Second-epoch beam axes | +2.364 | +0.007 |

Use [Z92 cells](racs_survivor.md) with 18° in right ascension, 5° in declination and nine brightness intervals. Clip the log change to ±ln(1.5). Use the first-epoch flux ratio, ASKAP separation, two local noise estimates, second field radius and NVSS compact flag. Let x be A clipped to [−1.8, 0.9] plus 0.7. Add x, x² and max(x − 0.2, 0). Take outer limits across seven spatial jackknives in right ascension, with 0.0125 in each Student tail for the two main outcomes. For K regions the standard error is √(K−1) times the population standard deviation across K complete refits. The coarsest partitions have only eight regions. Spatial dependence beyond these partitions, model choice, previous use of these maps and the broader search can make those intervals optimistic. All other estimates are diagnostics.

* The step adding spectrum changes the match comparison by +2.294 [+1.100, +3.489] pp. The 24′ reference difference is −0.022 [−0.153, +0.109] pp. Restricting the match to 20″ gives +2.00 pp. Conditioning on field gives +2.45 pp, adding color bins gives +2.08 pp, excluding nearby clusters gives +2.15 pp and requiring radio isolation to 180″ gives +2.71 pp.
* With the older [SUMSS](https://heasarc.gsfc.nasa.gov/W3Browse/radio-catalog/sumss.html) to NVSS index on 5,849 overlap objects the contrast is +2.31 [−0.03, +4.66] pp. That fit retains the ASKAP brightness and change terms. Changing the denominator of A to the first ASKAP flux also keeps those terms.
* In the main [weight audit](../results/racs_resolved_support.csv), 4,475 and 4,674 objects occupy cells containing both classes. Negative weight mass is 1.11% and 1.23% after orienting each group to sum to one. Effective counts are 3,335 and 3,454. Adding the defining second flux ratio and its square gives +2.24 [−0.45, +4.94] pp with **14.95% and 24.29%** negative mass. This extrapolation motivates [positive weighting](../research/racs_resolution_balance_plan.md).
* The paired y differences at 1.2′ and 2.4′ are −0.100 and +0.028. At 2.1′ the 6′ and 10′ clearance cuts give −0.003 and +0.022. No equivalence margin was set. Conditioning on survival can remove sources with the strongest microwave emission and induce new correlations.

## Audit and replay

The first draft of the selection table had a median first-epoch ratio of zero. An ACT 6′ mask indicator overwrote a same-named radio column at the label join. Comparing with the radio table identified the collision in all 9,370 rows and none of the other 14 checked columns. Separate names, an explicit collision guard, equality assertions and a direct flux-ratio check preceded all Z98 fits. For the new signed checkpoint we verified the in-memory reconstruction and all ten data arrays before updating its code signature. The combined array digest remained `f6d9eea26fe295f8d3cf0c1fbe0fe48eae5319f13db749f7268037016fe9674d`. Existing flag-0 and prior project measurements were retained.

The new checkpoint is 2,311,908 bytes. The [map audit](../results/racs_resolved_audit.csv) checks 1,395 locations in 155 groups, including 1,180 usable locations. The largest discrepancy is 3.16 × 10⁻⁶ or smaller in the stored mixed map units, within the single-precision rounding allowance. The first flag-1 mask comparison in Z85 used different conditioning. These sources and positions are not blind replications.

With the [storage guards](../research/storage.md), local Z85, Z87 and Z92 inputs and project Conda environment, run

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh racs_resolved_data racs_resolved_rebuild racs_resolved racs_resolved_transfer racs_resolved_figures
```

[Measurements](../src/actx/racs_resolved_data.py) · [Estimator](../src/actx/racs_resolved.py) · [Figures](../src/actx/racs_resolved_figures.py)
