# The overall response to a single infrared constraint changes sign with aperture

15 December 2026 · Z139 · [Exploratory design](../research/tail_scale_plan.md) 825f51f · [Code](../src/actx/tail_scale.py) 0cceb6c

**At 272,246 DESI red galaxies the local completeness weighting increases the single-CIB minus standard ACT y signal by 4.13 at 2.1′, and decreases it by 0.69 at a larger angular scale**, in units of $10^{-9}$. A single family of simultaneous intervals resolves the opposite signs. It does not resolve a reversal in either adjacent step from C=1 to 2 or 2 to 3. We selected this follow-up after looking at the [two-window data](tail_window.md).

## Difference within the same galaxies and maps

For a compensated aperture W define $D_W=\Delta_C W(y_\mathrm{single}-y_\mathrm{standard})$, where $\Delta_C$ changes the local mean from the initial per-object weights to the same weights multiplied by $C_i/\overline{C}_h$. The mean of the DESI completeness weights C is taken within a cell, cap, redshift bin, tile count and exact tile-completeness fraction h. The initial mass per object is constant there. We keep the Z138 bracket-safe galaxies and every aperture paired. The product difference cancels any exactly common signal, including any common part of the noise. Changing windows need not cancel a scale-dependent response to the same emission.

The first filter uses a 2.1′ disk and the surrounding annulus. The broad kernel extends to 15′ and concentrates 99.974% of its energy at multipoles 500–3,000. Both have unit positive and negative lobe integrals in absolute value. Neither has a calibrated transfer to gas pressure here.

|Added constraint and observable|2.1′|Broad|Small less broad|
|---|---:|---:|---:|
|Single, overall|+4.13 [1.29, 6.98]|−0.69 [−0.96, −0.41]|+4.82 [1.97, 7.67]|
|Three, overall|−5.83 [−10.47, −1.18]|+0.42 [−4.37, 5.20]|−6.24 [−11.34, −1.14]|
|Single, step 1 to 2|+18.99 [−8.64, 46.62]|−2.43 [−4.91, 0.04]|+21.43 [−6.39, 49.25]|
|Single, step 2 to 3|+14.19 [−29.04, 57.43]|−2.94 [−6.30, 0.41]|+17.14 [−26.35, 60.62]|
|Three, step 1 to 2|+3.71 [−55.11, 62.53]|+7.31 [−40.57, 55.19]|−3.60 [−61.26, 54.06]|
|Three, step 2 to 3|−39.63 [−122.52, 43.26]|+42.92 [−24.08, 109.93]|−82.55 [−162.14, −2.97]|

[All 18 tests](../results/tail_scale_main.csv) · [Support](../results/tail_scale_support.csv) · [Paired covariance](../results/tail_scale_correlation.csv). Simultaneous 95% intervals use the maximum absolute standardized deviation over this table in each of 19,999 geographic draws. Step statistics take differences of ordinary class means on the common three-class overlap. They do not apply an extra reweighting on top of the step. Each row compares a constrained product with the standard. The one- and three-constraint products also use different spectra. The error correlation of the two windows is +0.019 for the single-constraint overall shift and +0.415 for the triple-constraint one.

For the single-constraint overall comparison, the signs survive all seven grids, the extra bracket-cut sensitivity and every single deletion at 6°. Across the seven grids the smallest lower bound at 2.1′ is +0.44 and the largest upper bound for the broad window is −0.25. On their separate diagnostic intervals both caps have positive scale differences, +3.19 [0.83, 5.56] in the North and +6.23 [1.40, 11.06] in the South. Only the South resolves both signs on its own. The scale difference in one-tile areas is +9.91 [3.41, 16.40], versus +2.06 [−2.54, 6.65] in two and +2.93 [0.01, 5.85] in three or more. These secondary intervals control comparisons within each subset. They provide no formal test across subsets. The triple-constraint late change loses its scale difference at one 18° grid.

[Secondary decomposition](../results/tail_scale_extra.csv). Pairwise terms involving C≥3 account for +2.68 of +4.13 at 2.1′ and −0.47 of −0.69 on the broader filter. Before localized reweighting the mean difference itself is +4.93 [−2.15, 12.01] and −1.88 [−2.65, −1.11] in the separate diagnostic family. Thus the large-scale offset is present even in the starting population.

## Falsification

These measurements compare maps derived from overlapping data and with different angular responses. A sign change across two filters does not identify the emitting population or establish that the CIB itself is responsible. The multiple-comparison correction is local to a hypothesis selected after exploring these data. A [frozen prediction](../research/tail_transfer_plan.md) will test both signs at other sightlines excluded by the ACT lensing comparison, along with a test of the relevant multipole ranges and radio proximity.

Under the [storage interlocks](../research/storage.md), run `tail_scale` in [the named stage driver](../scripts/reproduce.sh) after the Z138 stages. This uses the existing blocked sums alone.
