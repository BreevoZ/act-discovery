# Checking the main numbers from a checkout

The [verification program](../src/actx/measurement_check.py) reads only the tracked CSV files. It uses NumPy, pandas and SciPy, without importing the survey readers or estimation modules. It recomputes statistics from the published sums and sector refits, holding the maps, selections, local normalizations and individual fits fixed. This checks the arithmetic and resampling conditional on those inputs. It does not validate the map calibration or supply a second observation of the sky.

## Run

Use the [project Conda environment](../README.md#environment) from the repository root. On the recovered host start [both Windows monitors](../research/storage.md) first.

~~~bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 64 -- python -m actx.measurement_check
~~~

On a separate native Linux system run `python -m actx.measurement_check` in the same environment. No survey files, internet connection, TeX installation or GPU are needed. The command raises an exception on discrepancies beyond the rounding tolerance. The [tests](../tests/test_measurement_check.py) include a corrupted sum, a common additive offset and a ratio with an unresolved denominator.

## Spectroscopic weights

[Paper](completeness_paper.pdf) · [Study](lrg_parent.md) · [Cell sums](../results/lrg_parent_cells.csv) · [Export code](../src/actx/lrg_cells.py)

One row represents a cell, redshift selection and population. The 246 original 6° cells have 112 mid-RA and 134 outer-RA centres. The cap and RA split coincide here. Each cell has both populations and three selections, including rows with zero support. The full sample spans $0.4<z<1.1$. The core covers $0.45\le z<1.05$, and the ends combine the remaining intervals. Keep the full sample separate. Local weights are renormalized within each selection.

| Columns | Interpretation |
|---|---|
| `cell`, `cap` | The cell number is 1,000 times the zero-based declination band plus the longitude index. The first band starts at the south pole and the first longitude bin starts at RA zero. The number of longitude bins is the nearest integer to $60\cos\delta$ at the band centre. |
| `sample`, `population` | Full, core or ends, each for LRGs and survey randoms |
| `n`, `high` | Number of positions and number with completeness factor $C\ge3$ |
| `equal_sum`, `local_sum` | Sums of aperture values $F$ and of $CF/\bar C_h$ with stratum $h$ defined in the paper. Both denominators are the summed count. |
| `catalogue_sum`, `catalogue_weight` | Sums of $wF$ and of the catalogue weight $w$ without the FKP factor |
| `pair12_sum` | The part of the local change numerator from comparing $C=1$ with $C=2$. In each stratum this is $(n_1\sum_{C=2}F-n_2\sum_{C=1}F)/\sum C$. |

The aperture sums in this file use $10^{-9}$ in Compton $y$. For each choice of weight, first divide the galaxy and random sums by their **own** denominators. Then subtract the means. The resulting levels are 20.50, 30.82 and 33.07. Before random subtraction, comparisons involving $C\ge3$ account for 87.8% of the local galaxy change. This is the fraction left after removing the 1 versus 2 term. It uses a different denominator from the relative increase in the stack.

For each of seven grids the program recomputes six changes, their full [covariance](../results/lrg_parent_cov.csv), spatial bootstrap errors, adjusted probabilities and [simultaneous intervals](../results/lrg_parent_test.csv). It checks the [jackknife errors](../results/lrg_parent_levels.csv) and [Fieller intervals](../results/lrg_parent_ratios.csv) on the primary grid. A bootstrap draw carries the same cell multiplicities through every numerator and denominator. The two regions are drawn separately. Reproducing the stored random stream requires the original 19,999 draws, seed 1436205 and alternating 500-draw batches. The catalogue change is $12.57\pm0.88$ with simultaneous 95% limits of 10.44 to 14.70. Its fractional increase is 61.3% with pointwise 95% limits of 49.6% to 76.4%.

The optional `lrg_cells` stage regenerates the small table from the four validated [Z143 summaries](../src/actx/lrg_parent_sums.py). It requires local measurement caches. Readers starting from a checkout should run only the verification program above.

## Radio exclusions

[Paper](radio_veto_paper.pdf) · [Study](radio_random.md) · [Matched cell totals](../results/radio_random_blocks.csv)

The 236 cells retain the matched mass after each exclusion. Compute disk minus annulus within each cell. Subtract the uncut integral from the cut integral before dividing the sum by the total mass. Galaxy and random terms share the same mass in this design. The measured changes under a 2.1′ NVSS disk cut are +21.61 at galaxies and +24.20 at randoms, in units of $10^{-9}$. Their paired difference is −2.58 using unrounded values.

The program checks 96 [aperture values and deletion errors](../results/radio_random_profile.csv) across four maps, then the deletion errors and percentile intervals of six comparisons on the [primary](../results/radio_random_test.csv) and [coarser](../results/radio_random_coarse.csv) grids. Here the bootstrap draws all cells together, with seed 417294. The 95% percentile interval for the paired difference runs from −5.35 to +0.23. The archive stores $y$ in $10^{-6}$ for these radio tables.

## Filter calibration

[Paper](act_filter_paper.pdf) · [Study](act_filter_band.md) · [Model responses](../results/act_filter_band_main.csv) · [Sector refits](../results/act_filter_band_delete.csv)

At a common response, the power ratio equals $P_{\rm raw}(R_{\rm aperture}/R_{\rm fit})^2$, where $P_{\rm raw}$ is the uncalibrated power ratio and $R$ denotes the model response. The program verifies all 376 calibration rows and reconstructs the interval envelopes from 796 sector deletions across eight map and region combinations. The interval calculation uses the log of the ratios and the most conservative Student limits across seven grids. The paper identifies the four primary comparisons.

For the three-constraint map, a signal model with cutoff $\ell=4000$ takes the northern ratio from 0.00109 to 31.03 and the southern one from 0.00116 to 25.22. A distinct experiment translates the grid. Subtracting the [power of the phase-averaged output](../results/act_filter_translate_main.csv) divided by the [mean power across eight phases](../results/act_filter_translate_curve.csv) from one gives 76.6% and 74.5%. This quantifies sensitivity on the measured background at these positions. The cutoff remains an assumption about a compact source.
