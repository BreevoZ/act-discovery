# Local DESI completeness weights raise the ACT y stack at luminous red galaxies

14 December 2026 · Z131 · [Design](../research/radio_completeness_plan.md) e2bfb7f · [Grouped measurements](../src/actx/radio_completeness_sums.py) 4d5ec2e · [Inference](../src/actx/radio_completeness.py) 6e6f94f

**The compensated 2.1′ signal at DESI luminous red galaxies less survey randoms increases from 21.37 ± 1.80 to 30.85 ± 2.03 when applying the local completeness weight.** The increase is +9.48 ± 0.79 in units of $10^{-9}$ in y. With joint spatial covariance the fractional change is **+44.4%** with pointwise 95% Fieller limits +35.5% to +55.6%. Conditional on surviving a 126″ NVSS veto the increment is +8.91 ± 0.84. The effect varies strongly across the sky. These measurements describe how the estimator responds to weights in the observed sample. The fractional change is not an estimate of a change in thermal pressure.

![Paired Compton-y levels with two weights, simultaneous tests, cross-region radio forecast and contribution from the mixture of hits and clear positions](../figures/radio_completeness.png)

[Vector figure](../figures/radio_completeness.pdf) · [Code](../src/actx/radio_completeness_figures.py) 1f87468. Panel b uses joint intervals over all eight tests, six displayed. The other bars are 1.96 spatial deletion errors. The veto interaction is the effect of weighting on the change induced by removing nearby radio sources. A large effect on the level of a stack can coexist with a small interaction.

## Holding local counts fixed

[DESI DR1 clustering catalogues](https://arxiv.org/html/2405.16593v2) include a completeness factor associated with competition for fibre assignment. The ratio in a crowded area can carry information on projected structure. The [ACT and Planck lensing analysis](completeness.md) detected a covariance between this weight and filtered convergence. In [Z130](radio_incidence.md) the ordinary catalogue weights changed a small-scale radio association. Here we ask whether changes in radio incidence predict the effect of the local completeness factor on y.

Use the full-range paired design from [Z129](radio_populations.md), including its unweighted sampling of individual positions within sky and depth groups. Select clear [ACT DR6.02](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) caps, outside 10′ from ACT cluster centres. Retain the 392 groups in 236 cells supporting both types of galaxies. For each 6° sky cell and binary depth class (NTILE below three or at least three) let $W_g$ denote the fixed harmonic mean of the counts in A and E, normalized over groups.

Within each tracer split further into strata h defined by catalogue cap, NTILE, exact FRAC_TLOBS_TILES and $\lfloor10z\rfloor$ within g. Write $C_i$ for WEIGHT_COMP and $u_i=C_i/\bar C_h$. Every stratum retains its initial mass, including singletons. For a field F the shift for type T is
$$
\Delta_T F=\sum_g \frac{W_g}{n_{Tg}}\sum_{i\in T,g}(u_i-1)F_i.
$$
Subtract $\Delta_R F$ for the same LRG randoms used previously. The R redshifts and weights are assigned catalogue values. They need not trace the local matter field like galaxy weights. For ELGs the LRG randoms provide only a shared reference. After requiring radio clearance, keep the u computed on the original strata, then normalize each of the two weights among survivors in g separately. Continue to average with the same $W_g$.

|Sample|Positions|Strata|Singletons|Sites in varying strata|C > 3|Weight moved|Effective count with u|
|---|---:|---:|---:|---:|---:|---:|---:|
|A, red galaxies|968,105|83,207|18,832|821,412|17,042|11.43%|833,402|
|E, emission-line galaxies|1,266,645|190,464|51,510|1,114,563|164,034|18.72%|960,308|
|R, LRG randoms|6,411,503|110,122|8,975|6,341,184|124,569|17.87%|4,411,076|

[Support](../results/radio_completeness_support.csv). Weight moved is the initial-mass average of $|u-1|/2$. The effective count is the inverse sum of squared normalized coefficients before allowing for spatial covariance. The redshift and mean C in the table file are simple sample means. The maximum local u values are 8.24, 8.91 and 13.80.

## Testing a radio explanation

F is the disk minus the adjacent equal-area annulus at 2.1′. Both use native pixel centres and spherical area factors. A hit means a [radio catalogue component](https://heasarc.gsfc.nasa.gov/W3Browse/radio-catalog/nvss.html) within 126″. Use the [80-class model](radio_marks.md) fitted to the unweighted training randoms in the opposite region. Reweighting changes the fractions of sites in radio distance, brightness and multiplicity classes. Dot those changes with the estimated fields, using zero in the open class beyond 144″. The same intercept can be added to every class within a group without changing the result. This empirical forecast allows for a different radio mixture. It cannot describe a dependence of the field on C at fixed radio class.

|Paired response|A−R ± SE|Simultaneous 95%|E−R ± SE|Simultaneous 95%|
|---|---:|---:|---:|---:|
|Hit probability, percentage points|+0.581 ± 0.029|+0.505 to +0.656|+0.339 ± 0.019|+0.290 to +0.389|
|Field change|+9.48 ± 0.79|+7.40 to +11.57|+1.07 ± 0.80|−1.06 to +3.19|
|Measured minus predicted|+10.93 ± 0.80|+8.80 to +13.06|+1.70 ± 0.80|−0.42 to +3.82|
|Veto interaction|−0.57 ± 0.45|−1.76 to +0.61|+0.93 ± 0.40|−0.13 to +1.99|

[Tests](../results/radio_completeness_test.csv) · [Radio probabilities](../results/radio_completeness_hit.csv) · [Fields](../results/radio_completeness_field.csv). Radio geometry predicts −1.45 ± 0.08 for A−R and −0.63 ± 0.05 for E−R. The two measured radio incidence changes are positive but the predicted y shifts are negative. The observed red-galaxy response is positive even after the veto. The primary ELG level, prediction error and interaction intervals all span zero. Some secondary grids put the lower limits for the last two just above zero. Treat them as inconclusive.

### Strength of the effect

|Sample less R|Initial|Local completeness|Change|After 126″ initial|After 126″ weighted|Change after cut|
|---|---:|---:|---:|---:|---:|---:|
|A|+21.37 ± 1.80|+30.85 ± 2.03|+9.48 ± 0.78|+24.31 ± 1.97|+33.21 ± 2.13|+8.91 ± 0.84|
|E|−7.46 ± 1.64|−6.40 ± 1.75|+1.07 ± 0.80|−8.48 ± 1.78|−6.49 ± 1.92|+1.99 ± 0.94|

[Measured levels](../results/radio_completeness_levels.csv) · [Ratio intervals](../results/radio_completeness_ratios.csv). The table uses joint single-cell deletions. These give 0.785 before rounding for the A−R change, compared with 0.786 from the main bootstrap. The ratio of change d to initial level x uses the pointwise set of r satisfying
$$
(d-rx)^2\le 1.96^2\,[V_{dd}+r^2 V_{xx}-2rV_{dx}].
$$
Here V comes from paired deletions in the two regions. The Fieller interval can be disjoint or unbounded. At A−R it is bounded both before the veto and after (+36.7%, +28.5% to +46.8%). Paired bootstrap percentiles give +35.6% to +55.8% before and +28.7% to +47.0% after. The ratio checks were [specified after seeing the changes](../research/radio_completeness_levels_plan.md). The E−R denominator is negative. A ratio of this level to an absolute thermal pressure is not supported.

### A decomposition requiring no radio forecast

In each group let p be the fraction with a hit and H and L the means at hits and clear positions, respectively. For the two weight definitions 0 and 1, take $\bar p=(p_0+p_1)/2$ and similarly for the means. With $\delta$ denoting 1 less 0,
$$
\delta F=\delta p(\bar H-\bar L)+\bar p\,\delta H+(1-\bar p)\,\delta L .
$$
An empty hit class has both p equal to zero, so its undefined mean can be assigned zero. The open class has support in every retained group. Average each term with the original masses before subtracting R.

|Contribution|A−R|E−R|
|---|---:|---:|
|Changed fraction of hits|−0.876 ± 0.058|−0.568 ± 0.039|
|Change within hits|+3.224 ± 0.411|−0.006 ± 0.339|
|Change within clear sites|+7.135 ± 0.673|+1.642 ± 0.780|

The three terms add to the total up to rounding. They have correlated errors. The first term has the same negative sign as the more detailed forecast but uses the actual hit and clear contrasts in the test population. Even after omitting every position within 144″ the A−R level change is +8.57 ± 0.82. Beyond that radius the specified model assigns a single class. Radio emission outside the veto radius or below catalogue limits can still contribute.

## Geography, clipping, and alternative maps

* In middle RA the A−R initial level is +21.90 ± 2.14, in outer RA +20.59 ± 3.21. Yet the respective changes under local C are **+4.82 ± 0.76 and +16.25 ± 1.29**. At NTILE ≤2 the pooled change is +16.53 ± 1.23, versus +3.88 ± 0.87 at NTILE ≥3. The unpaired changes are +9.92 ± 0.72 at A, +1.50 ± 0.74 at E and +0.43 ± 0.35 at R. These estimates motivate a test of how much weight changes hands in each region.
* Clipping C at 3 before local normalization gives +7.13 ± 0.65 for A−R. Local normalization of WEIGHT gives +9.48 ± 0.78, and WEIGHT divided by C then locally normalized gives +0.01 ± 0.03. These nonlinear substitutions are separate comparisons. Using WEIGHT with only the original group masses fixed gives +11.39 ± 0.90. This last design changes the mixture across strata as well.
* With CIB projection the A−R change is +12.09 ± 0.92. Including both spectral derivatives gives +7.54 ± 0.85. In tSZ-deprojected temperature it is +33.12 ± 6.23 nK. E−R gives +2.62 ± 0.85, +2.09 ± 0.97 and +38.91 ± 8.04 nK, respectively. The temperature response cautions against a purely thermal interpretation. A difference between these maps cannot on its own distinguish hot gas, halo selection, unrelated structure, angular filtering, radio emission and dust. Analyses of [photometric LRGs](https://arxiv.org/abs/2502.08850) and [spectroscopic DR1 samples](https://arxiv.org/abs/2609.08939) provide relevant tests of contamination. The present contrasts do not estimate a correction for either study.

## Statistical and computational checks

The joint critical value 2.650 uses the largest standardized displacement in each of 19,999 paired draws, sampling 6° cells independently in the two regions and refitting both radio profiles in every draw. All 238 cells are eligible for training. Regions with zero target mass in the held-out test remain in the training stack. Alternative grids combine cells using their centres. The A−R response interval stays positive with a lowest lower limit of +6.03 across all seven grids. These are conditional intervals for specified families of statistics on this sky, without a correction for selecting scientific questions over the project. Correlated structure across cells would affect calibration.

The initial resampling programme stopped on a missing training category before saving results. The [count audit and response](../research/radio_completeness_coverage_plan.md) c35ad1f identified five unsupported draws in the shifted 24° grid. With the previous ≤1% loss rule, 19,994 common draws remain there, all 19,999 elsewhere. [Coverage](../results/radio_completeness_coverage.csv). None of the primary training bins has fewer than 38 contributing blocks in either region. Repeating the affected grid with the [earlier seed](../results/radio_completeness_seed.csv) gives 19,999 valid draws and +6.02 to +12.95 for the A−R level change, compared with +6.03 to +12.93 at the specified seed.

The [direct audit](../src/actx/radio_completeness_levels.py) d839b35 assigns explicit predicted means from the training region to each class, and forms weighted sums at actual target positions using the grouped counts. It reproduces both the old veto shifts and the new [measured and predicted changes](../results/radio_completeness_agreement.csv) to within $5\times10^{-11}$ in report units. The [map audit](../results/radio_completeness_audit.csv) checks 1,248 positions by a separate pixel calculation. Its maximum absolute difference is below $2.3\times10^{-13}$ in stored units. Grouping only by the 126″ cut and sky, with no radio classes, recovers all weighted sums within $4.1\times10^{-10}$ in stored units.

## Reproduction

Start at the validated [Z130 inputs](radio_incidence.md#reproduction) in the existing environment. Use the [Windows guards](../research/storage.md).

```bash
python -I -S -B scripts/guarded.py --reserve-mib 320 -- bash scripts/reproduce.sh \
    radio_completeness_sums radio_completeness radio_completeness_levels radio_completeness_figures
python -I -S -B scripts/guarded.py --reserve-mib 320 -- python -m actx.radio_completeness_sums --rebuild
```

The y and temperature tables use $10^{-6}$ and µK respectively. Multiply by 1,000 for report units. Hit rates and ratios are fractions. [Grouping tests](../tests/test_radio_completeness_sums.py) cover exact tile fractions and singleton preservation. [Model tests](../tests/test_radio_completeness.py) include individual-object reweighting and a field generated entirely by the predicted mixture. [Ratio tests](../tests/test_radio_completeness_levels.py) include empty hit groups and unbounded intervals.

All 12 outputs reproduced byte for byte. Rebuilding from the catalogue selections and microwave inputs recovered every array in the four summaries. The offline suite at 1f87468 passed 1,684 tests.
