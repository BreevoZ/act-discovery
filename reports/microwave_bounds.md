# How many wrong radio labels would change a sign?

14 December 2026 · Z50c–e · [Findings](microwave_radio.md) · [Finite controls](../research/lattice_microwave_interaction.md) · [One-axis plan](../research/microwave_relabel_plan.md) · [Joint plan](../research/microwave_joint_plan.md)

**The observed core interaction is harder to reverse than either individual dipole component.** With the 40″ binary labels and fixed 6° regions, no placement of 394 false matches in NVSS or 128 in SUMSS reverses the negative core interaction. Temperature requires a joint calculation. With a common label for the two directions, the number of removals needed to reach a nonpositive mean is between 180 and 295 for NVSS and between 41 and 66 for SUMSS. These are sensitivity bounds on observed estimates. They say nothing directly about retention of significance, unmodeled sky selection or the true number of radio associations.

## Why we need a bound

The [four-field interaction](microwave_radio.md) can use binary labels or a field-level correction for accidental matches. We tested the latter on 1,000 simulated skies in each of six conditions, with 160 geographic cells. Each class normally has 18 fields per cell. A latent blank indicator varies in probability by class and cell. Marks include a geographic offset, a class difference of 0.55, a blank effect of one unit, Gaussian scatter and an optional interaction. In the first class the chance rate depends on the mark's noise. Unless specified otherwise the reference probability of a contaminant is 0.16 with local modulation. This is deliberately much higher than in the empirical checks. The [simulation](../src/actx/microwave_interaction_sim.py) uses seed 417235.

| Condition | Target | Binary | Global blank correction | Local corrected | SD | Local interval coverage |
|---|---:|---:|---:|---:|---:|---:|
| Low contamination, reference 0.02 | 0 | +0.005 | −0.015 | −0.003 | 0.064 | 94.9% |
| Geographic and mark variation | 0 | +0.007 | −0.123 | −0.002 | 0.079 | 95.5% |
| Injected interaction | −0.4 | −0.365 | −0.515 | −0.396 | 0.077 | 94.7% |
| Four fields per class | 0 | +0.013 | −0.116 | +0.001 | 0.230 | 94.8% |
| Dependent controls | 0 | +0.010 | −0.120 | −2.117 | 2.723 | 88.0% |
| Extra contamination at center | 0 | −0.249 | −0.401 | −0.304 | 0.084 | 4.2% |

[All simulations](../results/microwave_interaction_sim.csv) include truth labels and a version retaining same-field products. Coverage uses 1.96 times the regional deletion SE. In the sparse case keeping diagonal terms shifts the mean from +0.001 to −0.103. In the dependence test half the fields draw a single shared outcome for all eight controls. Eight local corrected trials lose support and the entries above use only the other 992. Retaining self-products in that case leaves only 125 valid trials. With an additional chance probability of 0.2 times a mark-dependent factor for the first class at central positions, even the binary interaction is biased. These are constructed counterexamples. The global correction uses one estimated control blank fraction per simulated sky and holds it fixed under deletion.

## What the observed controls tell us

Among the 18,452 NVSS core fields and 6,368 SUMSS core fields, the displaced positions have mean occupancies of 0.02005 and 0.01011 per aperture. No field has more than three of eight displaced apertures occupied in NVSS or more than two in SUMSS. The mean products over two distinct controls are 0.000370 ± 0.000029 and 0.000140 ± 0.000028. The squares of the marginal rates are 0.000402 and 0.000102. Dependence and field heterogeneity cannot be distinguished from these comparisons alone. [Histograms and pair angles](../results/microwave_occupancy.csv)

Let K be the count of occupied controls, O the indicator of a central blank and (x)ⱼ a falling factorial. Expand the inverse blank factor as

    mᵣ = O Σ_{j=0}^r (K)ⱼ / (8)ⱼ.

At order zero this is binary, at eight it is O × 9/(9−K). For i.i.d. backgrounds each term estimates the corresponding power of the contamination probability p before multiplication by O. For a true blank the expected product through order r is 1 − p^(r+1). The first-order version only requires a common mean and conditional independence of O from the average control occupancy. [Order one versus eight](../results/microwave_geometric.csv) changes the NVSS parallel temperature interaction by 0.0044 μK and SUMSS by 0.0006 μK. No approximation handles an arbitrary extra central population.

## Finite sensitivity without the blank model

Keep the **uncorrected** four-field ratio and recompute the counts after changing labels, including cells where a previously absent subset appears. Orient the statistic positive, so the core uses minus the original interaction. Consider removing recorded matches (hit becomes miss) and, separately, adding missed matches. The two operations below always use separate budgets.

| Sky | Statistic | Initial magnitude | First possible reversal by removal | By addition |
|---|---|---:|---:|---:|
| NVSS | Core y, 10⁻⁶ | 1.907 | 395 | 352 |
| SUMSS | Core y, 10⁻⁶ | 1.699 | 129 | 122 |
| NVSS | T west, μK | 6.465 | 164 | 156 |
| NVSS | T north, μK | 6.352 | 198 | 191 |
| SUMSS | T west, μK | 3.250 | 24 | 26 |
| SUMSS | T north, μK | 5.407 | 65 | 53 |

At fixed numbers of changes in each class in a cell, the signed numerator is linear in the sums of the relabeled marks. To minimize it, move the lowest marks in the first class and the highest in the second. This uses nonnegative **binary** pair probabilities. Swap both the mark sign and the label convention for the reverse operation. For each possible number of flips retain the smallest cell numerator. Discard choices dominated at lower cost. Let Vⱼ(k) be the least possible signed numerator over the first j cells with at most k flips. Starting with V₀(k)=0, compute

    Vⱼ(k) = min_{0≤i≤k} [Vⱼ₋₁(k−i) + cellⱼ(i)].

Retain the minimizing choices. The first budget reaching zero yields an exact threshold as long as the denominator remains positive. The least budget that can exhaust all support is the sum over currently informative cells of the smaller class-specific hit count (or blank count for additions). It exceeds all listed thresholds. The [thresholds and margins](../results/microwave_relabel.csv) include both neighboring scores and a direct refit. [Constructed sets](../results/microwave_witness.csv) contain ACT component indices only to verify the calculation. They do not flag sources suspected of contamination.

![Separate minimum signed numerators and bounds for a shared set of changes in the two directions.](../figures/microwave_bounds.png)

Top panels show [the full decline to zero](../results/microwave_envelope.csv). Dotted lines use the local blank correction's net excess of misses, rounded up. Dashed lines give the number of displaced matches expected at one position summed over **all** fields, also rounded up. These reference scales are 164 and 370 in NVSS, 36 and 65 in SUMSS. Both depend on background assumptions. Neither is a guaranteed error limit. [PDF](../figures/microwave_bounds.pdf)

Results depend on the design. With 3° geographic cells the core thresholds for removals fall to 263 and 83. With 25″ apertures they are 461 and 132 against estimated blank corrections of 77.2 and 15.6. With 60″ apertures they are 355 and 130 against 354.0 and 76.6. Extreme targeting can therefore matter at a scale close to the estimated chance correction in some designs. Higher noise in a measured mark can also lower the threshold.

## Shared-label dipole

Each field has just one label, even when it contributes to both axes. For fixed budget k we first let **each axis** choose its own worst solution with up to k removals. To minimize the full ratio N/D, minimize N − rD using the same programming recurrence, then update r to N/D at the minimizing assignment until the residual reaches numerical zero. This is [Dinkelbach's fractional programming approach](https://pubsonline.informs.org/doi/10.1287/mnsc.13.7.492). Separately minimize the denominator at each budget, require positivity and use that minimum to propagate the residual tolerance into a numerical lower bound. [Iteration records](../results/microwave_certificate.csv)

Averaging the two lower bounds relaxes the common-label constraint. It guarantees positivity through 179 changes in NVSS and 40 in SUMSS. For an upper bound on the minimum, [one feasible sequence](../results/microwave_greedy.csv) greedily chooses the next removal yielding the smallest common mean with all previous removals kept. The [joint bounds](../results/microwave_joint.csv) compare the two calculations and refit those assignments directly.

| Survey | Budget | Minimum mean dipole lies in, μK | Smallest magnitude of negative core, 10⁻⁶ |
|---|---:|---:|---:|
| NVSS | 164 | [0.431, 2.319] | 0.933 |
| SUMSS | 36 | [0.348, 1.618] | 1.088 |
| NVSS | 370 | [−4.724, −1.202] | 0.090 |
| SUMSS | 65 | [−1.998, 0.022] | 0.721 |

The two intervals at the estimated blank-correction budgets exclude zero. At 370 changes NVSS has a concrete counterexample. At 65 changes SUMSS remains unresolved. These statements apply only to deterministic relabelings of the observed sample in one direction at a time. They do not include uncertainty in the estimated number of accidents, unknown catalog incompleteness, shifting apertures, coordinate errors, shared sky fluctuations or recovery of the original microwave signal.

## Reproduction and failed checks

Use [the two Windows host readers and project Conda environment](../research/storage.md), [archived NILC images](../data/sources.json), [mask inversion](exclusion_method.md), [radio pair lists](radio_validation.md) and the ACT cluster catalog. Run named stages in order.

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh microwave_extract microwave_rebuild microwave microwave_reference microwave_selection microwave_counterparts microwave_interaction_sim microwave_sensitivity microwave_joint microwave_figures
```

The 10 stages through `7529c3c` rebuilt the five map summaries in memory from the FITS arrays, reproduced all 29 output hashes and passed 1,018 tests. A mismatched signature on an early 7′ check came from an integer instead of the original floating-point radius in the cache key. The caller now uses the original key. No cache was replaced. An early synthetic comparison mixed the ordinary common-support estimand and the binary four-field estimand due to their method names. The test now compares the same weights and passes. Tests cover [explicit four-field enumeration](../tests/test_microwave_interaction.py), [the simulator](../tests/test_microwave_interaction_sim.py), [exhaustive label flips](../tests/test_microwave_relabel.py) and [independent ratio minima and one-step updates](../tests/test_microwave_ratio.py).
