# Radio matches isolate the microwave pattern

14 December 2026 · Z50b–c · [Map measurements](microwave.md) · [Composition plan](../research/lattice_microwave_radio_plan.md) · [Interaction plan](../research/lattice_microwave_interaction.md) · [Sensitivity to label error](microwave_bounds.md)

**The temperature dipole relative to the three-pixel mask pattern is concentrated at holes without a nearby low-frequency radio entry.** The same split distinguishes a strong negative Compton-y core contrast from one near zero. The differences recur on separate northern and southern sky in the [NVSS and SUMSS samples](radio.md). These are tests of **map selection and processing**. A hole with no radio match may contain an emitter below the survey limit, an offset component, a galaxy with another spectrum, an unrelated detection or a selected noise fluctuation.

Both surveys were inspected before the interaction tests were chosen. Treat all probabilities here as exploratory. The directions are measured inside exclusion disks. There is no justification for treating the interior map as an uncontaminated measurement.

## Can the fraction of radio matches explain the difference?

For each eligible ACT single subtraction disk use a binary indicator for at least one catalog row within 40″ of the half-step matching location. For a geographic cell and each class let q be the match fraction and μ₊ and μ₋ the mean map statistics with and without a match. Use Δ to indicate the first class less the second, and an overbar for the equally weighted mean over those two classes. The following identity separates changes in the fractions from differences within them.

    Δμ = Δq (μ̄₊ − μ̄₋) + q̄ Δμ₊ + (1 − q̄) Δμ₋.

Require observations in all four subsets. Weight the two classes in each cell as in the [map test](microwave.md) using the full cell counts. Average the two directions only after taking their respective weighted means. This keeps support common between hit and miss for each direction. The first numerical column below is the total on this support. The last two columns are the conditional class differences before multiplying by fractions.

| Survey | Contrast | Total | From fractions | Within groups ± SE | Hit Δμ₊ | Miss Δμ₋ |
|---|---|---:|---:|---:|---:|---:|
| NVSS | Core y | −0.915 | −0.243 | −0.672 ± 0.065 | +0.082 | −1.713 |
| SUMSS | Core y | −0.913 | −0.235 | −0.678 ± 0.104 | +0.165 | −1.494 |
| NVSS | Parallel T | +3.363 | −0.264 | +3.627 ± 0.294 | +0.366 | +6.768 |
| SUMSS | Parallel T | +1.903 | −0.244 | +2.147 ± 0.478 | −0.515 | +3.829 |

Core y denotes A minus B in 10⁻⁶. Parallel T is the average west and north difference between 0 and 2 in μK. The mean of products is taken cell by cell. Multiplying the tabulated overall fractions and means need not recover the entries. [Decomposition](../results/microwave_composition.csv) · [Coverage](../results/microwave_design.csv). The control terms in this section refer to observed labels. No accidental matches have been subtracted.

In NVSS the individual core y means for A and B are −2.79 and −2.88 among hits and −2.91 and −1.20 among misses. In SUMSS they are −2.90 and −3.06, then −2.93 and −1.43. The striking departure is in the B holes without a match. Comparing the direction components in these same data offers a separate diagnostic. The change in the **incidence** of matches alone would give a small temperature term opposite in sign to the actual difference. The identity is descriptive and does not identify which class, if either, gives unbiased source positions.

![Core and parallel contrasts with and without a radio entry, then four-field estimates and falsification tests.](../figures/microwave_radio.png)

Panels a and b use the common-support calculation. Δ in black is miss less hit, with a paired uncertainty. The lower panels use four distinct fields per comparison. N and S denote NVSS and SUMSS. Whiskers are 1.96 geographic deletion SE. [PDF](../figures/microwave_radio.pdf)

## A local comparison of four distinct fields

The quantity of interest is the interaction I = Δμ₋ − Δμ₊. To correct accidental matches, let O = 1 for an empty central aperture and B₀ be the number empty among eight displaced apertures of the same radius. Define the two field weights

    m = O × 9/(1+B₀)
    h = 1 − m.

The use of [blank fractions](https://uhra.herts.ac.uk/id/eprint/7527/1/1811.07927v1.pdf#page=5) and the [Fattorini inverse probability estimator](https://onlinelibrary.wiley.com/doi/full/10.1111/insr.12539) have precedents. The specific construction tested here combines a field-level correction with a local interaction of signed marks. For a genuinely empty field with independent chance probability p in each of the nine apertures, the expected m is 1 − p⁹. Integrate the binomial generating function for the control blanks from zero to one and multiply by 9(1 − p). A field with a genuine in-aperture detection has O = 0. This targets membership in an association class at the given flux and position limits. The expression is not a posterior probability. Some h are negative.

Allow different p by field, even conditional on the microwave mark z, provided the same conditional probability applies to that field's on and control apertures. Interactions between fields can still bias products. Clustering, unresolved multiple sources, survey variation and a mismatch between central and displaced backgrounds are particular concerns.

For a class with n fields in one cell define U = Σm, V = Σh, X = Σmz and Y = Σhz. Use

    P = (UV − Σmh) / [n(n−1)]
    D = (XV − YU) / [n(n−1)].

The subtraction in P removes self-pairs, which need not vanish for signed weights. The same diagonal terms in D cancel. Use only cells with at least two fields per class, with no selection on the signed numbers of matches. With w = n₁n₂ / (n₁+n₂), define

    I = Σ w (D₁P₂ − D₂P₁) / Σ w P₁P₂.

Each summand combines **four different fields**. Under ordinary binary labels this weights the cell's interaction by opportunities for mixed pairs in both classes. Consequently some changes between the first and corrected results reflect a change of geographic weights. We preserve the ordinary binary four-field calculation to isolate this effect. For the parallel contrast form two independent denominators and account for their covariance across the same sky blocks.

## Measured interactions

| Survey | Contrast | Common support | Binary four-field | Corrected four-field | Corrected 95% interval |
|---|---|---:|---:|---:|---:|
| NVSS | Core y | −1.795 ± 0.142 | −1.907 ± 0.131 | −1.953 ± 0.132 | [−2.207, −1.693] |
| SUMSS | Core y | −1.658 ± 0.221 | −1.699 ± 0.224 | −1.756 ± 0.229 | [−2.208, −1.315] |
| NVSS | Parallel T | +6.402 ± 0.565 | +6.409 ± 0.563 | +6.535 ± 0.573 | [5.435, 7.672] |
| SUMSS | Parallel T | +4.344 ± 0.997 | +4.328 ± 0.980 | +4.322 ± 1.006 | [2.390, 6.296] |

The [eight-test family](../results/microwave_interaction_test.csv) uses the common-support and corrected columns. The largest adjusted sign probability is 0.00011 from 99,999 draws. Intervals use 9,999 geographic resamples. These tests were chosen after seeing the component estimates at `ae69504`. Selection among many related diagnostics, calibration of the sign reference, sky dependence and the use of both surveys throughout this study preclude a discovery significance from this table.

The [design table](../results/microwave_interaction_design.csv) records support. Two regions in the west-component estimate and one in the north-component estimate have negative signed weights for NVSS. They stay in the analysis. For the core comparison the descriptive effective region counts are 229 and 75. The [geographic totals](../results/microwave_interaction_blocks.csv) give the signed numerator for each group and their shared denominator by direction.

* Replacing 10′ controls by 7′ and 18′ gives +6.58 and +6.60 in NVSS temperature and +4.49 and +4.40 in SUMSS. Removing a 15′ neighborhood of every ACT cluster gives +6.77 ± 0.62 and +4.17 ± 0.99. With 25″ central apertures both shrink, to +5.40 and +3.60.
* Perpendicular corrected interactions are −0.43 ± 0.60 and −1.10 ± 0.78. Using presence at **any of eight displaced positions** as the label in the ordinary four-field comparison gives −0.35 ± 0.85 and +3.34 ± 2.02 in the parallel component, with limited precision in the south. The corresponding core interactions are −0.21 ± 0.16 and +0.27 ± 0.46. This control changes the frequency of matches.
* [Full diagnostics](../results/microwave_interaction.csv) include the paired radius scan, grid choice, alternative weights, exterior contrasts and other maps. The [simulation and relabeling audit](microwave_bounds.md) documents cases where chance correction is unreliable and the number of errors needed to defeat a sign **without** applying that correction.
