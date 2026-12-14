# The completeness trend in y fails to predict curvature in northern Planck lensing

14 December 2026 · Z135 · [Predictions](../research/tail_lensing_plan.md) 09ff23f · [Class sums](../src/actx/tail_contrasts.py) c72fcd5 · [Observations](../src/actx/tail_lensing_sums.py) bd63cdc · [Inference](../src/actx/tail_lensing.py) 5d56b1f

**Two of three directed predictions fail.** On an external footprint the [ACT y jump at completeness weight C=3](radio_tail.md) has no clear counterpart in Planck lensing. The second difference of convergence over C=1,2,3 has the opposite sign from that predicted. Comparisons involving C≥3 contribute more to the total response than those involving only C=1 and 2 under the primary test. The adjusted significance of that comparison weakens on larger blocks and a displaced sky control gives a comparable amplitude.

![Comparison of conditional y and convergence means on different sky, successive lensing increments and tests of the high-weight contribution](../figures/tail_lensing.png)

[Vector](../figures/tail_lensing.pdf) · [Code](../src/actx/tail_lensing_figures.py) cb8d000. Bars span 1.96 spatial errors. The first two panels use different samples, estimators and units. The labels MV and TT denote the minimum-variance and temperature-only reconstructions. Panel d uses different upper multipole limits. The full windows are described below.

## Northern sample

Use the [Planck PR4 lensing release](https://arxiv.org/abs/2206.07773) and the [earlier Z5a method](completeness.md#evidence-in-two-footprints). The positive-weight DESI DR1 LRGs have $0.4<z<1.1$ and $25^\circ<\delta<75^\circ$. Require a conservative minimum separation of 2.5° from the positive ACT v1 lensing mask. The ACT y sample ends at $\delta<23^\circ$. The same celestial positions cannot enter both measurements. Large-scale correlations and common survey effects remain possible. The earlier Planck analysis already used these positions for the total completeness response.

Subtract the mean of valid longitude controls at ±18′, 24′, 36′, 48′ and 60′ scaled by secant of declination from the central convergence. Apply the PR4 mask at each location and require a valid center and at least four valid controls. Retain 6° geographic cells with at least 300 eligible sites. The primary filter rises on a half cosine from multipole 100 to 200, is flat to 600, and falls to zero by 800. The longer angular window has knots 40/100/350/600 and the most conservative window 40/100/300/400.

[Support](../results/tail_lensing_support.csv) · [Cell sums](../results/tail_lensing_cells.csv). All 500,579 Z5a LRGs are on this northern footprint. There are 42,918 with C≥3. Uniform initial mass and the same strata by cell, survey cap, NTILE, tile fraction and redshift define the direct effect. For comparisons of C=1,2,3 take 8,040 strata with all three values. They contain 221,407, 74,836 and 28,215 sites in these classes. Each stratum contributes with the harmonic mean of its three counts, giving 112.4 effective geographic cells among 140.

## Primary tests

Let K be the filtered convergence after subtracting controls. Use units of $10^{-3}$. As in [Z134](radio_tail.md#three-ways-of-describing-the-tail), split the overall change from local completeness weighting into the C=1 versus 2 term S and all other unordered comparisons L. The previous total of +0.761 ± 0.112 equals S of +0.262 ± 0.063 plus L of +0.499 ± 0.088. The tested statistic is L−S.

|Predicted positive|Estimate ± SE|One-sided p|Holm p|Maximum sign p|
|---|---:|---:|---:|---:|
|$K_3-K_2$|+0.157 ± 1.194|0.448|0.896|0.637|
|$K_3-2K_2+K_1$|−3.532 ± 1.749|0.977|0.977|0.997|
|L−S|+0.237 ± 0.105|0.0126|0.0377|0.0249|

[All grids](../results/tail_lensing_test.csv). The first difference $K_2-K_1$ is +3.689 ± 0.865. The three means are −0.274, +3.415 and +3.572. The central curvature is negative after deleting any single cell, from −3.952 to −3.206. The requested alternative was positive. A post hoc test of negative curvature would have a different selection history.

Errors use centered influences of geographic cells for ratios of totals and the factor $\sqrt{m/(m-1)}$ for m cells. Directed p uses Student tails on m−1 degrees of freedom. Holm controls the specified three comparisons. A diagnostic multiplies the influence vectors by a common random sign at each cell for 65,536 draws, keeping the estimated errors fixed, and compares to the largest positive statistic. The sign approximation assumes adequate independence and symmetry. For L−S the Holm p stays below 0.05 at 12° and 24° on both origins but rises to 0.064–0.069 at 18° and 0.094–0.105 at 36°, where there are only 10–14 blocks.

## Falsification and alternatives

[Field checks](../results/tail_lensing_effects.csv). At $\delta>30^\circ$ the second difference is −3.34 ± 2.00. It is negative in all three tile bins. With the longer and most conservative windows it is −2.05 ± 1.06 and −1.51 ± 0.64. In the temperature-only reconstruction it is −4.56 ± 1.77, in polarization +3.33 ± 5.82. The mean field alone gives −0.072 ± 0.078 and the control average gives −0.58 ± 0.65. For 492,956 ELGs the MV second difference is −2.29 ± 1.54 and L−S is +0.639 ± 0.137. In that comparison C≥3 is more common, affecting 165,249 positions.

[Displaced sky](../results/tail_lensing_shift.csv). Shift the entire field sampling by ±5°, 10°, 15° and 20° in RA while holding optical labels fixed. For each comparison recompute both centered and displaced signals using a common mask per direction. At −15°, L−S for LRGs is +0.287 ± 0.123 at displaced sites versus +0.271 ± 0.112 at the same eligible original sites. Their difference is −0.016 ± 0.157 (original minus displaced). Even though no displaced statistic survives the two-sided maximum over 80 tests (minimum adjusted p 0.388), the positional specificity of the weak L−S result is unclear.

The measured second differences in y and convergence motivate a joint analysis on the same sightlines. The optical selection, field, angular filter, survey footprint and projected physics all change between these particular comparisons. A cross-sky difference by itself does not measure their separate contributions.

## Reproduction

Use the archived low-degree PR4 inputs, verified [Z5a summaries](../results/selection_cells.csv) and the [guarded environment](../research/storage.md).

~~~bash
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh \
    tail_lensing_sums tail_lensing tail_lensing_figures
python -I -S -B scripts/guarded.py --reserve-mib 192 -- python -m actx.tail_lensing_sums --rebuild
~~~

The [input comparison](../results/tail_lensing_audit.csv) covers 5,500 cell means and changes from Z5a and a separate pairing at 256 sites. Harmonic synthesis uses tolerance $10^{-10}$. The summed numerators are rounded once to eight decimal places for serialization. The 18 compact summaries total 3,296,436 bytes. A [synthetic test](../tests/test_tail_lensing.py) initially assigned six cells to an invalid polar geometry and failed before the new hypotheses were evaluated. The repaired fixture uses six valid equatorial cells. The estimator also verifies that regrouping on the original 6° grid retains all cell identities in the counts and errors. [Class sums](../tests/test_tail_contrasts.py) are checked against an explicit all-pairs enumeration. [Mask tests](../tests/test_tail_lensing_sums.py) include lost controls and equality of sums across tile classes. CSV convergence is dimensionless.

Eight outputs replayed byte for byte. Direct synthesis reproduced all 18 summaries to the stated rounding tolerance. The offline suite passed 1,700 tests.
