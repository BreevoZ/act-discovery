# Can changing variance across fields account for the radio result?

14 December 2026 · Z91 · [Protocol](../research/racs_field_moment_plan.md) 378c194 · [Shape and assumptions](racs_broadening.md)

**The primary ACT comparison is inconclusive in both regions.** The inferred shape of the excess radio scatter is compatible with a mixture of widths. Drawing one width per field and drawing independently per radio source make different predictions for two disjoint groups of objects in the same field. ACT's estimated pair product is between the two predictions. Its paired differences from either endpoint have spatial intervals spanning zero. Reweighting by participation in pairs changes the answer.

![Measured cross-cell moment compared with field and individual predictions, paired comparisons, sensitivity to weights and power in simulations](../figures/racs_field_moment.png)

Intervals span the field and RA deletion grids. Panel d reports the performance of a simulation-calibrated test under two specified families of variance distributions. The primary analysis in b instead uses spatial deletions. [PDF](../figures/racs_field_moment.pdf)

## A cross-cell statistic

Use the [field-matched sample](racs_dispersion.md). Let X in a cell be the average cosine of t times a log-ratio difference between an event and a control. Let C be the corresponding average for distinct controls. Each cell has fixed early and late fields, a code and a brightness band. Define r as the event-weighted mean X divided by the event-weighted mean C. This is the real transfer estimate in [the previous study](racs_broadening.md).

Pair distinct cells i and j from the same early and late fields. Cells in a pair never share a source. Weight by the product of their event counts. Form

$$Q(t)=\frac{\sum_{i<j}w_{ij}X_i(t) X_j(t)}{\sum_{i<j}w_{ij}C_i(t) C_j(t)}.$$

Suppose an event is drawn from its control distribution plus independent centered Gaussian noise with variance V, a random quantity independent of the control distribution and membership. For $A=\exp(-t^2V/2)$ we have $r(t)=E[A]$. If V is independently drawn per source, the expected product factorizes and the population prediction is $r(t)^2$. If the entire field pair shares V, the conditional draws still have independent signs and amplitudes, but the expectation involves $E[A^2]=r(\sqrt{2}t)$. No discrete mixture assumption is necessary. These predictions can fail if variance, offsets, detection, structure or baseline scatter covary across cells. Shared variance in this model is distinct from the common log-flux offset canceled in each cell.

## Results at the fixed mode

Choose $t=8\sqrt2$, so the field prediction uses mode 16. Use the same nine spatial deletions as in Z89, recomputing all products, denominators and both predictions. The two ACT comparisons of field minus measured form the main family with 0.0125 in each Student tail. In ACT all normalized denominators exceed 0.46, well above the chosen 0.05 floor.

| Sample | Field pairs represented | Cell pairs | Source prediction | Measured Q | Field prediction | Field − Q | Q − source |
|---|---:|---:|---:|---:|---:|---:|---:|
| ACT south | 54 | 1,124 | 0.3245 | 0.3788 | 0.4833 | 0.1046 [−0.0169, 0.2261] | 0.0543 [−0.0413, 0.1499] |
| ACT north | 58 | 525 | 0.3050 | 0.3509 | 0.4124 | 0.0615 [−0.0710, 0.1940] | 0.0460 [−0.0865, 0.1784] |
| SPT | 43 | 594 | 0.2290 | 0.2189 | 0.3710 | 0.1522 [0.0012, 0.3032] | −0.0101 [−0.1269, 0.1067] |

SPT is supplementary and shares positions with ACT. Its field contrast barely excludes zero and loses that limit under several restrictions. The ACT predictions are separated from one another by 0.159 [0.081, 0.237] and 0.107 [0.034, 0.181]. Uncertainty in Q prevents a precise estimate of the shared fraction even when the two endpoints differ.

[Cell counts and concentration](../results/racs_dispersion_field_support.csv) · [Paired estimates](../results/racs_dispersion_field_main.csv) · [Grids](../results/racs_dispersion_field_grid.csv) · [Deletions](../results/racs_dispersion_field_delete.csv)

## What changes the answer?

- The main Q uses 491 events in 338 southern cells and 342 in 250 northern cells. The individual predictions use all 501 and 348 matched events. The weight of an object in Q depends on other available cells in its field. The reciprocal squared concentration of the field weights gives effective field counts of only 27.3 and 24.4.
- In a planned sensitivity check, weight each first moment by the total weight of pairs in which its cell participates. This gives field minus Q of 0.118 [0.017, 0.219] and 0.115 [0.023, 0.207]. This couples the comparison to the same fields more tightly, changing both covariance and target population. Control denominators can still have different weights. This result is worth following up. It cannot replace the original primary test.
- Equalizing field weights gives 0.260 [0.0003, 0.520] and 0.140 [−0.084, 0.365]. Same-code comparisons, different-code comparisons and other modes do not exclude zero in ACT. Only 68 and 35 pairs share the same brightness band. Field composition remains a concern.

## Checking the sampling model

Keep actual cell counts. Start with the [heavy-tailed comparison distribution](racs_broadening.md). Set the variance law either to the two masses found in Z90 or to a continuous Gamma law with shape a and scale b. The latter has $r(t)=(1+bt^2/2)^{-a}$. Fit a and b to the same two moduli at 8 and 16. Simulate 1,999 sets per target and choice, with V drawn once per source, once per field, or once per field in a random half of fields and individually elsewhere. Each draw adds an independent Gaussian deviate of the selected variance. Check analytical moments and calibrate a model-specific upper rejection threshold at the 98.75th percentile of the all-field case.

Under fully independent source variances, detection probabilities in this model are 97% and 91% for southern ACT, but only 54% and 42% for northern ACT. Under the mixed case they fall to 34% and 29% in the south and 11% and 9% in the north. The all-field upper fractions at the observed deficits are 0.012 and 0.007 in the south and 0.140 and 0.113 in the north. Plug-in simulations treat the chosen distributions and parameters as true, a strong assumption. The regional result remains the principal uncertainty statement. [Simulation table](../results/racs_dispersion_field_simulation.csv)

[Implementation](../src/actx/racs_field_moment.py) · [Simulations](../src/actx/racs_field_moment_sim.py) · [Tests](../tests/test_racs_field_moment.py). A sparse complex average of single-source phases, corrected for the self-pair term, reproduces explicit pair sums at all six requested argument combinations. Follow [host protection](../research/storage.md).

~~~bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 160 -- bash scripts/reproduce.sh racs_field_moment racs_field_moment_sim racs_field_moment_figures
~~~
