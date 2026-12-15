# Which class comparisons carry the matched shift?

15 December 2026 · Z142 · [Design](../research/tail_composition_plan.md) 574946d · [Code](../src/actx/tail_composition.py) 484adee

**Comparisons involving DESI completeness weights of three or more contribute 75.0% to the broad y change and 71.6% to the matched convergence change.** Only 19,801 of the 260,847 selected LRGs have weights this high. The estimates use the same galaxies, angular weights and sky cells. Their agreement in magnitude does not establish an invariant gas-to-mass ratio. We chose this analysis after examining [the component means](tail_matched.md).

## A full-sample comparison

Within group h, let $p_c$ denote the fraction of sites at C=c and $F_c$ their mean field. Split the [pair expansion](radio_tail.md) of the shift induced by local completeness weighting into
$$
A_h=\frac{p_1p_2}{\overline C_h}(F_2-F_1), \qquad
B_h=\sum_{b\ge3}\sum_{a<b}\frac{p_ap_b(b-a)}{\overline C_h}(F_b-F_a).
$$
Absent-class terms are zero. Average both with the same initial masses. Then $\Delta=A+B$. Strata may contribute even without common support at 1,2,3. For example, a stratum with C=1 and C=4 contributes to B and has no adjacent increment at fixed three-class support. The ratio $B/\Delta$ is signed and need not lie in [0,1]. Selection, masks and sky operators follow [the matched analysis](tail_matched.md). No independent sky has been added.

|Observable|Overall change, simultaneous 95%|Share involving C≥3, pointwise 95%|
|---|---:|---:|
|Standard y, 2.1′|12.88 [9.25, 16.51]|90.9% [80.7%, 101.6%]|
|Standard y, broad|11.47 [7.28, 15.67]|75.0% [63.8%, 86.7%]|
|Single CIB, broad|10.76 [6.59, 14.92]|75.5% [63.5%, 88.2%]|
|Three constraints, broad|11.65 [4.95, 18.36]|75.9% [60.7%, 94.4%]|
|Minimum variance|1.229 [0.544, 1.915]|71.6% [52.7%, 90.7%]|
|Temperature only|1.300 [0.546, 2.054]|65.8% [45.5%, 85.1%]|
|Polarization only|0.705 [−1.669, 3.079]|All real values|
|Curl|−0.016 [−0.545, 0.514]|All real values|
|Frequency difference|−0.050 [−0.317, 0.218]|All real values|

[Simultaneous tests](../results/tail_composition_total.csv) · [Fieller limits](../results/tail_composition_share.csv) · [Support](../results/tail_composition_support.csv). y in $10^{-9}$, broad ACT lensing reconstructions in $10^{-3}$. We jointly resample the two map products, both parts of the decomposition and the total denominator, within each cap. There are 19,999 draws per grid. For the nine overall changes we use the maximum absolute standardized deviation across fields on the 6° grid. The broad y and MV lower endpoints stay positive on every grid, with minima of 6.90 and 0.490. Polarization does not resolve the total matched shift. The last three denominators allow zero and we give no point interpretation of their ratios.

The [12 simultaneous component intervals](../results/tail_composition_terms.csv) give $B-A=5.73$ [1.65, 9.81] in broad y, and +0.531 [−0.150, 1.212] in matched convergence. B is positive in both, +8.60 [4.99, 12.21] and +0.880 [0.289, 1.472]. The pointwise MV share interval excludes 50% while its broader simultaneous comparison does not. Evidence that the high-weight terms dominate is stronger in the microwave measurement.

## Relative contributions and limits

Test proportionality of $(A,B)$ as in [the original rank test](tail_shape.md). These are different coordinates from the earlier adjacent steps. In particular B includes a contribution from the C=1 and 3 comparison.

|Fields|Minimum Q|Projected Holm p bound|Full bootstrap Holm check|
|---|---:|---:|---:|
|Broad y and matched convergence|0.109|1|1|
|2.1′ y and earlier convergence|12.233|0.0088|0.0736|
|2.1′ y and broad y|8.152|0.0509|0.261|
|Earlier and matched convergence|0.959|1|1|

[Tests and covariance](../results/tail_composition_test.csv). With the two broad measurements no incompatible composition is detected. The narrow y comparison with the earlier convergence to multipole 800 has different verdicts under the two calibrations and depends on the grid. Adjusted full-bootstrap bounds range from 0.034 to 0.348. The angular dependence and weighting method should remain explicit in any interpretation. No pair treatment recovers missing galaxy positions.

Run `tail_composition` after [Z141](tail_matched.md#reproduction) in the [guarded project environment](../research/storage.md). The calculation reads only the signed block checkpoint and reference tables.
