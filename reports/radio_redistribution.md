# Survey depth explains part of the regional difference in the ACT stack response

14 December 2026 · Z132 · [Analysis design](../research/radio_redistribution_plan.md) 3532297 · [Estimator](../src/actx/radio_redistribution.py) af1f7b3 · [Figure](../src/actx/radio_redistribution_figures.py) 527d495

The [LRG response to local completeness weighting](radio_completeness.md) is larger in the region containing RA 0° than in the one containing RA 180°. A larger fraction of the sample weight changes hands in the first region. Giving both regions the same share of shallow and deep observations reduces the difference in response from +11.43 to +6.95 in units of $10^{-9}$ in y. The latter is positive on all seven block grids. After that adjustment the regional difference **per unit redistributed** is sensitive to grid choice.

![Redistributed fractions and contributions to the LRG difference, comparisons with ELGs and sensitivity to block size](../figures/radio_redistribution.png)

[Vector figure](../figures/radio_redistribution.pdf). In panels a–c take the outer RA region less the middle, then NTILE ≤2 less NTILE ≥3 in common cells, then the RA difference balanced on these two depths. Panels a and b have individual bars of 1.96 deletion errors. Panels c and d show simultaneous 95% limits for the family on each grid. Panel d uses the reference-subtracted numerator.

## What a change in the stack measures

In the [paired design](radio_completeness.md#holding-local-counts-fixed), local completeness weighting preserves the total mass in every stratum. Write $Q=\langle |u-1|\rangle/2$ for the fraction of initial mass transferred. This equals both the total increase at sites gaining weight and the total decrease at sites losing weight. For $Q>0$, the direct response $\Delta F/Q$ is the difference in field between those two sets of sites, each weighted by the amount transferred. We used [this interpretation for lensing](completeness.md#comparing-sky-with-one-and-many-desi-tiles).

For each galaxy population T also compute $D=\Delta_T F-\Delta_R F$, with R the same LRG random reference used previously. Define $S^*=D/Q_T$. This statistic includes a reference adjustment with its own different weight distribution. For a comparison of two samples the exact difference is
$$
D_1-D_2=(Q_1-Q_2)(S^*_1+S^*_2)/2+(Q_1+Q_2)(S^*_1-S^*_2)/2.
$$
We refer to the two terms as amount and contrast. The decomposition is symmetric. They are correlated and neither term identifies a physical cause. For example, the locations where completeness weights vary can differ in halo masses, foregrounds, redshift or observing conditions.

## Comparing two regions with unequal coverage

The NTILE ≤2 fraction by original group mass is 72.43% in outer RA and 24.90% in middle RA. For each depth take the harmonic mean of the two regional masses, then rescale both regions to those same shares. Shallow now receives 52.28%. A separate test pairs shallow and deep groups within each of 156 cells (73 outer and 83 middle) also by harmonic mass. [Support](../results/radio_redistribution_support.csv).

|LRG arm|Q|Galaxy shift|Random shift|D|Direct per Q|S*|
|---|---:|---:|---:|---:|---:|---:|
|Outer|16.25%|16.35|0.10|16.25|100.61|100.01|
|Middle|8.12%|5.48|0.67|4.82|67.56|59.36|
|Shallow in shared cells|16.19%|15.29|0.89|14.40|94.44|88.97|
|Deep in shared cells|7.83%|5.61|0.28|5.33|71.69|68.11|
|Outer, balanced|14.16%|14.12|−0.22|14.34|99.67|101.22|
|Middle, balanced|11.33%|7.95|0.57|7.38|70.16|65.15|

[Arm levels and errors](../results/radio_redistribution_levels.csv). Use the native 2.1′ compensated y aperture, before any NVSS exclusion. All shifts and contrasts are in $10^{-9}$. Per Q refers to moving unit probability. Differences below use full precision.

|Comparison|Amount ± SE|Contrast ± SE|Difference in D, joint 95%|Difference in S*, joint 95%|
|---|---:|---:|---:|---:|
|Outer less middle|6.48 ± 0.65|4.95 ± 1.45|11.43 [7.47, 15.39]|40.65 [9.11, 72.18]|
|Shallow less deep|6.56 ± 0.92|2.50 ± 2.76|9.07 [2.90, 15.24]|20.86 [−40.30, 82.02]|
|Outer less middle, balanced|2.35 ± 0.29|4.60 ± 1.68|6.95 [2.40, 11.50]|36.06 [0.83, 71.30]|

[Components and deletion errors](../results/radio_redistribution_effects.csv) · [Joint tests](../results/radio_redistribution_test.csv). Multiplying the middle-region response by the ratio of Q values predicts +9.65 at outer RA, short by +6.60 ± 1.92. With depth balance, the error is +5.11 ± 1.87. For shallow sites in common cells the corresponding error from deep sites is +3.38 ± 3.73. We have little power to exclude proportionality in this last comparison.

## Uncertainty and other checks

On each grid use 19,999 independent draws of spatial blocks within each of the two regions, paired across tracers and their reference and recomputing the coverage adjustment. [All draws supported the ratios](../results/radio_redistribution_coverage.csv). The critical value for the largest standardized displacement in twelve statistics on the 6° grid is 2.663. Include both differences for all three comparisons at LRG and ELG. Estimates at ELG for the differences in D are +2.32, −3.12 and +3.23 respectively. All six primary ELG intervals include zero. The shared reference is a closer match for the LRG sample.

The smallest lower limits across grids on the three LRG differences in D are +6.58, +2.33 and +1.49. For the balanced RA difference in S* three of seven intervals include zero. The unbalanced difference stays positive. The grids are strongly dependent checks on a single footprint. The intervals do not account for selecting the research question after seeing other statistics on these data.

With local C clipped to three the balanced LRG gap in D is +5.51 ± 1.46. For untruncated C it is +8.21 ± 1.90 on the CIB-projected map and +3.26 ± 2.03 with two additional spectral derivatives. The temperature response on the tSZ-deprojected map differs across the balanced regions by −8.19 ± 15.05 nK. The corresponding gap in the 126″ NVSS hit response is +0.146 ± 0.047 percentage points. These are descriptive comparisons. The maps share sky and instruments. The two depth classes can still conceal differences in the number of tiles, redshift and available within-stratum comparisons.

## Reproduction

From the [Z131 summaries](radio_completeness.md#reproduction) in the project Conda environment with [both Windows readers](../research/storage.md) active,

~~~bash
python -I -S -B scripts/guarded.py --reserve-mib 96 -- bash scripts/reproduce.sh \
    radio_redistribution radio_redistribution_figures
~~~

All seven outputs replayed exactly and 1,687 offline tests passed. [Tests](../tests/test_radio_redistribution.py) include a sky with only a depth effect, zero motion and a direct ratio of sums. The stage verifies every unbalanced regional field response and the global Q values against the preceding analysis. CSV y and temperature units are $10^{-6}$ and µK, other probabilities and fractions are unscaled.
