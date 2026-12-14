# Keeping the radio sample fixed when sky boundaries are uncertain

14 December 2026 · Z67b–c · [Gaussian protocol](../research/radio_envelope_plan.md) at c56097f · [Sign comparison](../research/radio_hull_plan.md) at 196e8a5 · [Source selection and profile](radio_shell.md) · [Regional model](radio_parent.md)

At the 21,114 eligible bright NVSS components the measured temperature trough has depth **1.796 μK**. Uncertainty about sky correlations matters. Allowing six possible geographic partitions gives bounds of **[0, 3.903]** under a conservative Gaussian construction and **[0.624, 2.947] μK** using parent signs. Both comparisons retain the original component weights. Low power can erase a lower bound in the first method. In the second, a smooth noise field spanning the tested partitions can produce severe undercoverage. A secure physical interpretation needs more information about map response and spatial noise.

These are sensitivity tests of the [observed shape](radio_shape.md). The Gaussian result preceded the sign comparison. The single-grid sign limits were already known. Treat both methods as exploratory. Neither supplies independent evidence from new skies.

![Full-sample intervals, power of two methods and continuous-noise failure](../figures/radio_envelope.png)

Panel b uses bins 0 and 5 relative to bin 1, in order of increasing radius from 0 to 3′ with bin width 0.5′. “Six” uses sky partitions of 12°, 18° and 24° with zero and half-width offsets. “Eight” adds both 30° grids. “Ten” adds both 36° grids. Panel c compares six-grid power. The sign simulations in panel d use Wilson intervals. G12 and G30 are continuous Gaussian patterns with angular scales 12° and 30°. “Any false contrast” and “false trough” are distinct outcomes. [Vector PDF](../figures/radio_envelope.pdf).

## Why the limits disagree

A union of intervals for the **same** contrast covers the true parameter whenever any one valid member does. So take the smallest lower and largest upper endpoint for each of the 165 radial pair comparisons, then propagate those limits to all triples as in [Z66b](radio_shape.md). The partition only has to be correct for one candidate model per contrast. This allows uncertainty about which of the tested partitions contains the dependence. It does not cover unrestricted covariance. The simulation methods and random seeds are preserved.

|Full sample and model|Depth in μK|Simultaneous limits in μK|
|---|---:|---:|
|Bright NVSS, 18° Gaussian at origin 0|1.796|[0.317, 3.275]|
|Bright NVSS, Gaussian six-grid union|1.796|[0, 3.903]|
|Bright NVSS, Gaussian union also varying count exponent|1.796|[0, 13.357]|
|Bright NVSS, six-grid sign union|1.796|[0.624, 2.947]|
|Bright NVSS, ten-grid sign union|1.796|[0.392, 3.127]|
|Bright SUMSS, six-grid Gaussian union|1.610|[0, 6.731]|
|Bright SUMSS, six-grid sign union|1.610|Unbounded above, lower limit 0|
|Faint NVSS, six-grid Gaussian union|0.123|[0, 0.729]|
|Faint NVSS, six-grid sign union|0.123|[0, 0.381]|

### Gaussian construction

Use the [shared noise model](radio_parent.md) on the full counts. Let m be cell counts, N their sum, S cell totals, X = S/mᵃ, u = mᵃ and c = m/u elementwise. Write H for the matrix with one indicator column per parent. Assume that X has expectation θc and covariance τ²(I + λHH′), where λ = ρ/(1−ρ). The original mean u′X/N has variance

    τ² [u′u + λ ‖H′u‖²] / N².

Project off the columns of H and the two vectors c and u. On that subspace the covariance is τ² times the identity and the residuals are uncorrelated with u′X. Normality makes them independent of that total. Use their residual mean square for τ². For known λ this gives an exact Student interval with the residual dimension as degrees of freedom.

Spend half the per-contrast budget of 0.05/165 on an upper bound for ρ from the [F test](radio_parent.md). Substitute this bound into the variance and spend the other half on the two-sided Student interval. Width increases with ρ. The union bound therefore handles dependence between the two steps. This is related to [Berger and Boos](https://doi.org/10.1080/01621459.1994.10476836). The procedure can be conservative twice over, before taking the union across grids.

Use a = 1/2 for the main analysis. The other exponents are 1/4, 3/4 and 1. The two 24° partitions remove the bright NVSS lower depth bound even with exponent 1/2. For the first two bins the inner excess is 1.439 μK. The largest half-width across the six models is 1.448 μK. [Individual models](../results/radio_envelope_grid.csv) · [Pairs](../results/radio_envelope_pairs.csv) · [Depth limits](../results/radio_envelope_main.csv) · [Code](../src/actx/radio_envelope.py).

### Sign construction

Aggregate the same totals and counts by parent. Apply [subset inversion](radio_shape.md) to the parent residuals S − θm, assuming joint invariance to independently reversing their signs. This uses symmetry of the aggregate errors, without estimating a variance fraction. All [individual grid bounds](../results/radio_hull_grid.csv) for the paired samples agreed with the earlier results to numerical tolerance. At the coarsest SUMSS grid only ten occupied parents remain. Even the smallest attainable tail probability exceeds the per-tail budget.

For bright NVSS the 0–0.5′ bin exceeds 0.5–1′ by 1.439 [0.624, 2.208] μK. The 2.5–3′ bin exceeds the latter by 1.846 [0.732, 3.063] μK. In the [six-grid result](../results/radio_hull_main.csv), changing the random seed gives a 0.610 μK lower bound. Targets alone give 0.778, controls alone 0 and the restricted set of 12,050 components gives 0.306. [Pair limits](../results/radio_hull_pairs.csv) · [Code](../src/actx/radio_hull.py).

## How much protection is usable?

The [Gaussian simulations](../results/radio_envelope_sim.csv) used 2,048 flat skies per sample and noise model with 1 and 2 μK troughs added to the same realizations. [Implementation](../src/actx/radio_envelope_calibration.py). The [sign simulations](../results/radio_hull_sim.csv) used 512 realizations per model for bright NVSS, 16,383 draws plus the identity, and the same profile. [Implementation](../src/actx/radio_hull_calibration.py). The different runs use independent seeds.

|Simulated bright NVSS sky|Gaussian six, recovery of 2 μK|Signs six, recovery of 2 μK|Signs 18°, any false contrast|Signs six, any false contrast|
|---|---:|---:|---:|---:|
|Independent Gaussian|41.4%|99.6%|0.2%|0%|
|15% shared in 18°|14.5%|89.8%|1.0%|0.8%|
|40% shared in 18°|2.5%|53.1%|1.2%|1.0%|
|40% shared in shifted 18°|2.1%|62.7%|14.1%|0.2%|
|40% shared in shifted 24°|0.05%|27.1%|20.9%|0.8%|
|40% shared in 36°|2.6%|45.7%|30.9%|16.6%|

For bright SUMSS the Gaussian six-grid analysis missed all 2 μK injections in the independent model. Even bright NVSS missed all of them after varying the count exponent as well. A zero lower bound carries little information on the presence of a weak trough in this setting.

The sign procedure improves coverage under shifts included in the tested set. For a harder failure test give 15% of the variance a continuous covariance proportional to exp[−(1−cos γ)/s²], where γ is cell-center separation and s is 12° or 30° in radians. The rest is independent. Across the six grids **19/512 and 260/512** flat skies respectively show at least one false pair, compared to a nominal per-sample budget of 1.67%. For the broader pattern **10/512** have a spurious trough. None of the candidate grids contains all of that dependence. These experiments demonstrate failure modes, without establishing that such an error field is actually present.

## Reproduction

Use [both Windows monitors](../research/storage.md), the dedicated environment and completed [shell and sign stages](radio_shape.md). One bounded run uses local summary tables. The statistical reductions need no map copies.

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 160 -- bash scripts/reproduce.sh radio_parent radio_parent_calibration radio_envelope radio_envelope_calibration radio_hull radio_hull_calibration radio_parent_figures
```

The [Gaussian tests](../tests/test_radio_envelope.py) check dense projections, independent residuals and exact agreement of the batched simulation decision with root inversion. The [sign tests](../tests/test_radio_hull.py) check the early stopping rule against the full order statistics and the smooth covariance across the RA seam.
