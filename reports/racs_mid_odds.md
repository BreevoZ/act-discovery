# Most of the absolute contrast can arise at a common odds ratio

14 December 2026 · Z102 · [Test plan](../research/racs_mid_odds_plan.md) · [Absolute contrasts](racs_mid_replication.md)

**The available data do not establish that resolution is a stronger relative predictor for flat-spectrum sources.** On the scale of percentage points the spectral contrast is large. A common within-cell odds ratio predicts much of it. In addition, the same sources account for nearly the entire southern difference in both instruments.

![Conditional odds ratios, absolute effects predicted from a common odds ratio, and central match contributions by instrument](../figures/racs_mid_odds.png)

[PDF](../figures/racs_mid_odds.pdf) · [Estimates](../results/racs_mid_odds_main.csv) · [Spatial grids](../results/racs_mid_odds_grid.csv) · [Deletions](../results/racs_mid_odds_delete.csv)

## One relative association

For [Z101](racs_mid_replication.md) use the original 40″ binary match at the object. The offset subtraction is omitted in this calculation because the likelihood requires integer counts. The nearby control differences were within 0.07 pp of zero in both southern surveys. The ratio of flag-1 odds to flag-0 odds can be the same in flat and steep populations even though their baseline event rates and [absolute changes](https://www.bmj.com/content/381/bmj-2022-073141.long) differ. A doubling of the odds moves a 2% probability to 3.9% and a 30% probability to 46.2%.

In each shared cell of measured radio brightness, index and code, condition on group sizes a, b and total hits m. If the common log odds ratio is β, the mass for k hits among b flag-1 objects is proportional to

$$
{b \choose k} {a \choose m-k} \exp(\beta k).
$$

The allowed range runs from max(0, m − a) through min(b, m). Sum exact conditional means and solve for equality with the total observed flag-1 hits. Fit separate β for each index class and compare them by subtraction. Use the same spatial deletions and envelope of Student limits as [Z101](racs_mid_replication.md), with 0.0125 in each tail for the two southern differences. Exponentiate the estimates and endpoints. The phrase *exact conditional* describes the likelihood calculation. Uncertainty intervals rely on the spatial approximation. This test was specified after seeing the absolute contrast.

| Measurement | Shared odds ratio | Steep | Flat | Flat OR / steep OR |
|---|---:|---:|---:|---:|
| ACT south | 2.13 [1.72, 2.64] | 1.88 | 2.64 | **1.40 [0.65, 3.04]** |
| SPT synchrotron | 2.16 [1.32, 3.55] | 1.97 | 2.40 | **1.22 [0.55, 2.69]** |
| ACT north | 2.23 [1.59, 3.13] | 1.94 | 2.59 | 1.33 [0.60, 2.97] |
| ACT north, original NVSS index | 1.58 [1.14, 2.18] | 1.22 | 2.35 | 1.93 [0.84, 4.44] |

The [Mantel–Haenszel alternative](https://www.stat.ethz.ch/R-manual/R-patched/RHOME/library/stats/html/mantelhaen.test.html) gives 1.45 [0.66, 3.18] and 1.25 [0.54, 2.88] for the first two interactions. Finer bins give 1.30 and 1.08. Using only the first ASKAP low-band flux gives 1.10 and 1.19. In the low-flux subset of ACT south the ratio is 2.75 [0.75, 10.18]. Even large relative differences remain possible. There are 194 informative cells of 327 in ACT south and 164 of 306 in SPT. See [margins](../results/racs_mid_odds_margins.csv).

## Translate the common fit to percentage points

For a group of cells, the [coarsened difference](racs_resolution_cells.md#direct-cell-comparison) in central event frequency equals

$$
\frac{\sum [k-bm/(a+b)]}{\sum ab/(a+b)}.
$$

Replace k in each numerator by the conditional mean given the common fitted β and the observed cell margins. Compute the difference of the flat and steep estimates. A fit to all cells reproduces their pooled weighted difference by construction. It does not automatically reproduce this difference between spectral groups. Repeat the complete fit and projection after each region deletion.

| Measurement | Observed, pp | Common fit, pp | Observed less common fit, pp |
|---|---:|---:|---:|
| ACT south | 16.74 | 12.07 | +4.67 [−6.28, +15.62] |
| SPT synchrotron | 15.36 | 13.10 | +2.25 [−6.80, +11.31] |
| ACT north | 18.59 | 15.04 | +3.55 [−6.46, +13.56] |
| ACT north, original NVSS index | 16.60 | 7.54 | +9.06 [−1.62, +19.73] |

Fitting β on the steep cells alone gives predicted differences 10.09 and 11.47 pp in the south. The original [NVSS result](racs_resolution_cells.md) has the largest unexplained residual. These are conditional checks of compatibility. They use event totals in the target cells and cannot demonstrate forecast performance. An unmodeled dependence on flux, epoch, noise, beam or geography can still generate different pooled odds.

## Most of the signal is shared

Among 7,039 common positions there are 817 ACT matches and 560 SPT synchrotron matches. There are 530 shared, 287 ACT-only and 30 SPT-only. Just two eligible SPT positions are outside the ACT south sample. See [event counts](../results/racs_mid_odds_shared.csv). Keep the identical cells, weights and deletions across the two central-event definitions.

* The absolute flat-minus-steep comparisons are +14.59 pp in ACT and +15.35 pp in SPT. Their paired difference is −0.75 [−9.85, +8.34] pp. Reintroducing both offset corrections gives −0.65 [−9.96, +8.67] pp.
* The event observed by **both** contributes +15.12 [5.38, 24.85] pp, the ACT-only event −0.52 [−9.07, +8.02] pp and the SPT-only event +0.23 [−3.20, +3.66] pp. The decomposition holds for every regional deletion, up to numerical precision.

The second survey establishes that this pattern is observable with a separate microwave catalog and data set. It does not double the number of independent objects. The more durable observation is a positive conditional association of the low2 flag with detection in the mid-index analysis. Whether it carries useful information beyond the measured size and radio spectrum requires predictions in held-out regions.

## Reproduction

With the [same inputs](racs_mid_replication.md#reproduction) and [storage interlocks](../research/storage.md), use

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 144 -- bash scripts/reproduce.sh racs_mid_odds racs_mid_odds_figures
```

[Likelihood and projections](../src/actx/racs_mid_odds.py) · [Enumeration, independent distribution and symmetry tests](../tests/test_racs_mid_odds.py) · [Plot](../src/actx/racs_mid_odds_figures.py)
