# Which galaxies carry the change in the ACT stack?

14 December 2026 · Z133 · [Design](../research/radio_increment_plan.md) 59fc42e · [Code](../src/actx/radio_increment.py) 5aedcfd · [Figure](../src/actx/radio_increment_figures.py) b0a27b3

The direct effect of local completeness weighting on the LRG stack declines from +19.68 in one-tile regions to +2.45 where at least four tiles overlap. Each estimate refers to an observed sample, with the same 2.1′ compensated aperture and units of $10^{-9}$ in Compton y. **5.22% of the original stack mass is at completeness weights C of three and above. This subset contributes 77.4% of the change when fields are centered on the local stratum mean.** Here we detail why this percentage depends on the baseline.

![Changes with tile coverage, mass redistributed, threshold increments and centered contributions at each C](../figures/radio_increment.png)

[Vector](../figures/radio_increment.pdf). Panels a and c have simultaneous 95% limits. In b, numbers label the DESI tile classes. Panel d shows 1.96 spatial deletion errors and displays the first eight integer weights. The remaining 43 positions have C from 9 to 11 and together supply +0.12. The lines in panel b connect estimates for the same region.

## A fixed sample and two kinds of contributions

Use [Z131](radio_completeness.md#holding-local-counts-fixed) and [Z132](radio_redistribution.md) with no radio exclusion. Focus on the direct local change at 968,105 LRGs in A. Each object has initial mass $w_i=W_g/n_{Ag}$ and new mass $w_i C_i/\bar C_h$. Normalize the original masses to sum to one. For the local mean of F use the **unweighted** mean within h since the $w_i$ are constant there. The galaxy change is +9.92, from which Z131 subtracted +0.43 at random positions to obtain +9.48 before rounding. The arithmetic below involves no random subtraction.

First, take indicators for reaching each level j of C. For $p_{hj}$ the fraction reaching j in the stratum,
$$
\frac{C_i}{\bar C_h}-1=\sum_{j\ge 2}\frac{1_{C_i\ge j}-p_{hj}}{\bar C_h}.
$$
The jth term transfers $p_{hj}(1-p_{hj})/\bar C_h$ of the stratum mass from the lower to the upper set. Its field contribution equals this fraction times the difference of the upper and lower means. An empty side transfers zero. The denominator is the full stratum average at every step. Averaging over strata gives the following decomposition.

|Step|Positions reaching threshold|Initial mass reaching threshold|Mass transferred|Contribution, joint 95%|
|---|---:|---:|---:|---:|
|j = 2|196,511|18.347%|8.457%|3.89 [2.81, 4.97]|
|j = 3|57,351|5.225%|2.822%|3.37 [2.65, 4.08]|
|j ≥4 together|17,042|1.537%|1.212%|2.66 [1.95, 3.37]|

The last row counts the union once but sums contributions over all levels. The total mass transferred by increments is 12.49% versus 11.43% after canceling gains and losses at the same position. Clipping C at three and recomputing the stratum mean gives +7.55 at galaxies. The sum of just the first two contributions in this table gives +7.26.

A second way to write the same change is
$$
\Delta F=\sum_c\sum_{i:C_i=c} w_i (C_i/\bar C_h-1)(F_i-\bar F_h).
$$
It credits objects by their actual weight and includes both sides of each contrast. C=1, C=2, C=3 and C≥4 contribute +1.76, +0.49, +3.04 and +4.63. Thus the high C≥3 share is $7.67/9.92$ using the displayed rounding. In the first calculation a C=4 site participates in every step through j=4. In the second it contributes only at c=4. Changing $\bar F_h$ to a different stratum constant leaves the total fixed but can change each share. [All levels, including rare C](../results/radio_increment_pieces.csv).

## Depth and geography

|Tiles|Count|Mean C|C≥4 share|Q|Unit field|Change, joint 95%|Clipped change|
|---|---:|---:|---:|---:|---:|---:|---:|
|1|245,553|1.629|4.62%|20.76%|16.51|19.68 [15.11, 24.24]|13.41|
|2|250,428|1.324|1.71%|16.11%|19.28|14.49 [9.66, 19.32]|11.65|
|3|179,766|1.146|0.53%|9.25%|23.21|7.34 [3.15, 11.54]|5.86|
|4 or more|292,358|1.051|0.12%|3.95%|24.15|2.45 [0.74, 4.17]|2.28|

[Support](../results/radio_increment_support.csv). Mean C, the C≥4 fraction and Q use the original stack masses. The four tile estimates remain individually positive on all seven spatial grids. Both regional sequences decrease with tile count. The joint intervals test each level against zero, leaving adjacent differences untested. Tile placement, within-group sample sizes and projected structure can all vary together.

Every A position in the middle RA region belongs to the North Galactic Cap catalogue and all of outer RA to the South Galactic Cap catalogue. This makes survey cap inseparable from RA in these data. The unbalanced direct changes in middle and outer RA are +5.48 and +16.35 respectively. Match the two regions using the harmonic mean of their masses in each of 28 categories made from the four tile classes and seven redshift bins in $\lfloor10z\rfloor$. Repeat for initial mass, net mass redistributed, and sum of step masses. In the last choice cross the 28 categories with the three step classes. A category with no common mass receives zero.

|Quantity matched|Middle|Outer|Outer less middle, joint 95%|
|---|---:|---:|---:|
|Initial|8.73|13.97|5.24 [0.92, 9.55]|
|Net moved|69.78|99.02|29.24 [−3.21, 61.69]|
|Steps moved|64.36|89.38|25.02 [−4.60, 54.65]|

[Overlap](../results/radio_increment_overlap.csv) · [Joint intervals](../results/radio_increment_test.csv). The last two rows are per unit transferred mass with their respective normalizations. All 28, 28 and 84 categories have common support on the observed sky. The per-mass comparisons are inconclusive. Additionally matching strata of size 1, 2–4, 5–19 and ≥20 yields +4.88 ± 1.64, +30.68 ± 12.32 and +26.88 ± 11.25 respectively.

For initial mass, the regional gap in the CIB-deprojected y product is +6.07 ± 1.79. With two additional spectral derivatives it is only +0.19 ± 1.78. In tSZ-deprojected temperature the gap is −18.77 ± 13.00 nK. [All aperture and map checks](../results/radio_increment_effects.csv). The last y product still has positive pooled step contributions of +2.94, +2.02 and +1.70. This distinction limits claims about why the regions differ. A paired test of map differences is required to quantify that sensitivity. Spectral projection changes angular response and noise.

## Checks and reproduction

The critical value for ten simultaneous statistics is 2.729 on the 6° grid, with the same two-region resampling as [Z132](radio_redistribution.md#uncertainty-and-other-checks). All 19,999 draws per grid supported the aggregate ratios. Common categories for steps can fall to 70 of 84 even in supported draws. [Coverage](../results/radio_increment_coverage.csv). The smallest lower limit across grids for the initial-mass gap is +0.15. Individual errors and deletion ranges are saved for the changes and individual C contributions. Intervals are conditional on a selected question on previously examined sky.

Reuse [Z131 inputs](radio_completeness.md#reproduction) and the [verified guards](../research/storage.md) with the project environment.

~~~bash
python -I -S -B scripts/guarded.py --reserve-mib 128 -- bash scripts/reproduce.sh \
    radio_increment radio_increment_figures
~~~

The estimator checks the increment sum against literal position weights, recomputes both regional shifts including clipping, and checks the moved-mass inequality. [Synthetic tests](../tests/test_radio_increment.py) cover group centering, cancellation, clipping, zero overlap and joint resampling targets. CSV units are $10^{-6}$ in y and µK. In the support table, totals including the clipped terms are divided by the weight column for the means displayed here. All eight outputs reproduced exactly and 1,691 tests passed.
