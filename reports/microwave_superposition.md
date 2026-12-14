# Why the apparent center changes with the estimator

14 December 2026 · Z52 · [Measured displacement](microwave_shift.md) · [Superposition plan](../research/microwave_superposition_plan.md) · [Local contrast plan](../research/microwave_balance_plan.md) · [Reference diagnostic](../research/microwave_reference_plan.md)

**When we subtract a reference population, geographic weighting moves the temperature zero by about two arcseconds in both sky areas.** A tempting physical interpretation is that one particular catalog grid caused an exact 7.5″ shift. A simple version fails an internal prediction in both regions. We can measure an image asymmetry precisely while remaining uncertain about what caused it.

## The main comparison

All rows use the 2′ normalized aperture gradient of the tSZ-deprojected temperature inside [isolated source subtraction disks](microwave.md) without an observed 40″ low-frequency radio counterpart. The entries are zero crossings in coordinate arcseconds with 6° geographic deletion standard errors. B means the four pairs with indices 0 or 2 modulo three. A means the other five pairs. Its center is (1,1) and its sides are the other four.

| Position response | NVSS area | SUMSS area |
|---|---:|---:|
| Pooled across B fields | 5.11 ± 0.40 | 4.29 ± 0.71 |
| Pooled with A reference | 6.02 ± 0.47 | 5.58 ± 0.92 |
| Within regions, B only | 6.66 ± 0.39 | 5.35 ± 0.75 |
| Within regions with A reference | 8.33 ± 0.50 | 7.73 ± 1.17 |
| Within regions with center only | 7.55 ± 0.50 | 6.54 ± 1.07 |
| Within regions with sides only | 8.55 ± 0.51 | 8.10 ± 1.22 |

The [paired changes](../results/microwave_balance_change.csv) from pooled to local after introducing A are +2.31 ± 0.26 and +2.15 ± 0.50″. These changes use the same image data, with the same cells deleted together. The local result with all A has [bootstrap intervals](../results/microwave_balance_roots.csv) [7.36, 9.29] and [5.44, 9.95] from 9,999 region draws. Grouping the 6° aggregates at their cell centers into 12°, 18° and 30° regions gives 7.80–8.53 and 7.26–7.50″. The local result is sensitive to which reference fields enter.

![Weighting dependence of temperature centers, reference counts, where the change comes from and simulation biases.](../figures/microwave_balance.png)

Whiskers in a–c give 1.96 deletion SE. B − A denotes a scaled subtraction. The last two rows of panel a change only the set used for A. Panel d gives 1.96 times the **scatter across skies** around the average error. The pooled comparison there uses the same reference without geographic balance. [PDF](../figures/microwave_balance.pdf)

## Two different ways to use a reference

For a given field evaluate G, the average of the west and north derivatives multiplied by their respective trial signs. For each B use its own signs. For each A **evaluate all four sign pairs** and average G. If positions are uniformly distributed over all nine residue pairs with the same conditional microwave image law in each, the sum over B minus 4/5 times the sum over A has expectation zero at every trial displacement. Thus under a strict mixture of such a population and an additional one occupying only B, the [pooled signed sum](../results/microwave_uniform_curves.csv) measures the latter's total response. Normalize by the [signed counts](../results/microwave_uniform_design.csv) 5,095.4 and 1,855.8 to measure a slope per net field.

The pooled temperature slopes at 7.5″ are −0.906 ± 0.291 and −0.949 ± 0.454 μK per arcminute. Holm probabilities are 0.0228 and 0.308 across the [twelve tests](../results/microwave_uniform_test.csv) (3″ and 7.5″, three maps and two footprints). The [joint maximum](../results/microwave_uniform_joint.csv) at 7.5″ gives 0.0054 and 0.0964 before any adjustment across offsets and regions. In NVSS, enforcing a zero at 7.5″ by [varying the factor](../results/microwave_uniform_scan.csv) would require [1.70 ± 0.30](../results/microwave_uniform_ratio.csv) in T as compared with the assumed 0.8. The y and CIB-deprojected y [zero crossings](../results/microwave_uniform_roots.csv) are less precise. [Regional contributions](../results/microwave_uniform_blocks.csv)

A common local gradient can contribute to this sum where the two signs occur with unequal frequency. For the **local** alternative take one geographic cell and one axis. For each sign, let n be its number of B fields minus α times the number of reference fields. Let y be the equivalent sum of the corresponding **unsigned component** of the gradient. For a reference field μᵢ₊ and μᵢ₋ are the two possible gradients averaged over either sign on the other axis. Use α = 2/5 for all A, 2 for the center alone and 1/2 for the sides alone. With N total fields in the cell and M references, compute

    D = (n₊ n₋ − α² M) / N
    V = [y₊ n₋ − y₋ n₊ − α² Σᵢ (μᵢ₊ − μᵢ₋)] / N.

Subtracting self-products compares distinct fields. This is a signed sum of pair differences. A common additive gradient at every trial in a cell cancels exactly if it enters both signs equally. Take ΣV / ΣD by axis, then the mean of axes. With zero subtraction and scaling by the number of B fields we verify the previous [regional estimator](microwave_shift.md). The local and pooled statistics differ in normalization as well as geographic weights. A local difference under equal sign counts is twice a pooled signed average.

At 7.5″ the [local T differences](../results/microwave_balance_test.csv) are +1.04 ± 0.62 and +0.23 ± 1.17 μK per arcminute. None of six tests passes Holm adjustment. This does not identify the true shift. The [curves](../results/microwave_balance_curves.csv) and [contributions](../results/microwave_balance_blocks.csv) preserve both signs. In NVSS, 19 west and 18 north weights out of 326 are negative. SUMSS has 11 and 9 out of 105. Omitting the self-product correction lowers the zeros by 0.08 and 0.11″. For radio hits the [denominator](../results/microwave_balance_design.csv) nearly cancels. NVSS has a west effective cell count (ΣD)²/ΣD² below one, SUMSS a negative west sum. We do not interpret a signed hit zero.

## The reference itself fails a count prediction

A strict uniform population plus a component confined to B predicts that **one fifth of A is central** at a given radio selection. The observed fractions among misses are 228/1,702 = 13.40 ± 0.80% and 134/944 = 14.19 ± 1.14%. Among hits they are 18.74 ± 0.54% and 17.76 ± 0.99%. We tested central fractions minus 0.2 and center-minus-side differences of the odd gradient response at +7.5″, four maps, both surveys and both hit states. Only the two miss count tests pass adjustment (0.00020 and 0.00038 among [20 comparisons](../results/microwave_exchange_test.csv)). These regional sign references are approximate, especially for asymmetric counts in sparse cells. The independent-site binomial comparison would give 1.1 × 10⁻¹² and 4.1 × 10⁻⁶ under a stronger assumption. We observed the count anomaly before specifying this diagnostic.

To distinguish count and gradient differences, keep both subclass counts in each cell fixed and reallocate the gradient sums in proportion to those counts. At fixed counts V is linear in these sums and D stays constant. Thus the new **curve** is the exact expectation under random assignment of labels. Take its zero. The numerical decomposition below follows the order of changing counts first, then changing the conditional image responses.

| Change of T zero when restricting A to its center | NVSS | SUMSS |
|---|---:|---:|
| Starting value | 8.329 | 7.729 |
| Change from the counts | −0.691 ± 0.130 | −0.945 ± 0.248 |
| Change from the gradients | −0.086 ± 0.118 | −0.243 ± 0.270 |
| Final value | 7.553 | 6.541 |

The [decomposition](../results/microwave_exchange_decomposition.csv) is exact for this sequence of changes. It uses the zero of the expected curve, which can differ from the mean of random zeros. As a direct check, remeasure individual T gradients at d = 7.5″ for misses and use 19,999 [within-region permutations](../results/microwave_exchange_permutation.csv) under the observed counts. Reuse each label across both axes. The gradient contribution to the change in slope gives two-sided probabilities 0.468 and 0.306 for central references, 0.531 and 0.369 for sides. These results allow modest differences. They show that changing the observed counts reproduces most of the sensitivity. [Exact enumeration tests](../tests/test_microwave_exchange.py) also verify that with independent central probability 1/5, before conditioning on the counts, both alternative numerators and denominators average back to the all-A estimator.

## A controlled failure

Use [1,024 simulated skies per condition](../results/microwave_balance_sim.csv) with 128 independent regions of 32 fields, one derivative direction and common random numbers across conditions. Give 60% of fields the additional B-only component and the rest uniform positions. In each region choose t = ±1, with equal probability. The positive-sign fraction in the additional component has expectation 0.5 + 0.3 t. Use the linear law

    slope(s, d) = −2 t + ε + λ s (δ − d).

Take independent Gaussian ε with SD 8 and λ uniform from 0.4 to 0.6, sharing ε and λ across counterfactual signs. The uniform contribution has δ = 0 and the additional one δ = 7.5″. This checks the estimator under controllable confounding. It does not attempt to simulate ACT foregrounds.

* With this coupling the mean recovered local shift is 7.512″ with scatter 0.594″. Nominal deletion-based 95% intervals cover in 94.9% of draws. Pooled subtraction gives 5.113″. The same coupling at true zero gives −0.007″ locally and −2.394″ pooled. Leaving self-products in gives 7.363″ in the shifted case.
* Halving the probability weight of the central class in the reference population before normalization moves the local mean to 7.164″. Multiplying λ only on the four side classes by 1.5 moves it to 9.239″ with 42.1% coverage. With only 7% additional fields, 626 of 1,024 local estimates meet denominator and finite-slope checks. Of those, 133 lie outside ±15″.
* Replace δ by zero and add a sign-dependent gradient equal to λ s × 7.5 in the additional population. This produces exactly the same observations by construction. No manipulation of these linear slopes can resolve that ambiguity. A stronger test needs independent information about shape, angular structure or positions.

## Reproduction and scope

Use the [project Conda environment and live Windows guard](../research/storage.md) after the [radio](radio.md) and [microwave](microwave.md) prerequisites. The final stage compares all six cached summaries exactly to fresh in-memory reductions. These stages use local data only.

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh \
    microwave_shift microwave_registration microwave_shift_validation microwave_shift_cross \
    microwave_uniform microwave_superposition microwave_balance microwave_balanced \
    microwave_balance_sim microwave_exchange microwave_center_figures microwave_center_rebuild
```

The [code for the matched pairs](../src/actx/microwave_balance_stats.py) includes cells with negative contributions. [Small enumerations](../tests/test_microwave_balance.py) verify the expression against all ordered distinct pairs. The exploratory tests assume approximate independence across regions and sign symmetry when using sign flips. Several analyses share sky, image products and hypotheses suggested by previous results. Changes in selection with radio detection, sky geometry, differing map transfer and a different mix of intrinsic profiles could all matter. We do not recommend applying these apparent shifts to a catalog.
