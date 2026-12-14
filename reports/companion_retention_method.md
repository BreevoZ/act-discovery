# Selection at fixed optical support

[Results](companion_retention.md) · [Dependent follow-up design](../research/companion_retention_plan.md) · [Parent data and matching](companion_mask_method.md) · [Radio provenance](../research/radio_inputs.md)

## Assignments

[Requery](../src/actx/companion_retention_data.py) the nearest two NVSS components at positions with a known hit within 20″. Verify distances against the previously stored upward-rounded milliarcsecond distances. Reverse the search from the closest component into all eligible LRGs, including objects outside the target redshift interval or footprint. Resolve equal-distance ties by input row index. Displaced trials must beat even the nearest real object, with the hypothetical galaxy last in a tie. Repeated control associations are allowed. A single radio component cannot be a reciprocal central match to two LRGs. This rule gives unique component indices, without accounting for two lobes of the same source with different component indices.

The primary score U is one for a reciprocal match within 10″ at the center, zero otherwise, less the mean of eight analogous trial indicators at 12′. The score for flux uses the same rule with min(F,100 mJy) in place of each one. Keep the central, displaced and signed [means](../results/companion_retention_means.csv). For example, the central gap is +37.34 per 10,000 galaxies, and the trial gap is −0.18. Insertion into the real angular distribution can encounter a different level of competition than occurs for real hosts. The control trials also sample correlated structure.

Compute the angular distance from every anchor to the nearest of all ACT cluster positions, even flagged objects. No redshift matching enters this exclusion. Coarser cuts and an inside-only calculation are diagnostics.

## Weights and pairing

Start from the same [overlap design](../src/actx/companion_mask.py) as Z58. Stratum g has n and m original near and projected objects and mass h = nm / (n + m). In a particular arm, let N and K be the original and surviving counts. Discard the entire stratum if either arm has K = 0. On the remaining strata use identical h values for the all and retained calculations. Each [paired contribution](../src/actx/companion_retention.py) to the numerator of a change within an arm is

    h × [sum_kept U / K − sum_all U / N]
      = −(h / N) sum_lost U + h (1/K − 1/N) sum_kept U.

Subtract projected from near, then divide by the total shared h. For the survey-weight variant replace counts and sums by the corresponding weighted totals. Select by the **actual** central ACT veto. All trials of each surviving galaxy enter regardless of their own veto. This convention preserves the same U before and after selection. [Central-only and net comparisons](../results/companion_retention_survival.csv) test sensitivity to this choice. The common support contains 826,460 galaxies before the cut and 736,649 after. Reselecting with new overlap weights after the cut gives +36.68 net matches per 10,000 versus +36.47 keeping original h.

The [ratio table](../results/companion_retention_ratio.csv) compares kept to original contributions at fixed initial weights (survival) and reweighted clean means to original means (relative). Use on-center terms for retention fractions. A signed control-subtracted term can become negative. For example, a central S association cannot survive its own pixel veto, although displaced S associations still contribute to its control. A negative ratio of such scores has no interpretation as a survival probability.

The [block totals](../results/companion_retention_blocks.csv) store weighted sums for each arm. Normalize separately for each outcome and deletion. Use 19,999 block bootstrap resamples and 99,999 joint sign draws across the union of eligible regions, with zeros for missing numerators. Holm across the four outcomes at 6°. In [six coarser groupings](../results/companion_retention_coarse.csv), the two count contrasts retain adjusted p ≤ 0.00015 and neither change has adjusted p below 0.16. These checks retain the same matched strata. The usual limitations of spatial resampling, approximate independence and sign symmetry apply.

## Sensitivity and checks

[Variants](../src/actx/companion_retention_checks.py) include assignment radius, optional isolation, the major-axis upper-limit flag as an unresolved-source proxy, flux and six alternative [veto definitions](../results/companion_retention_veto.csv). The central S-only change is more pronounced relative to its error than the main aperture comparison. Treat all variants as descriptive after multiple choices. For [influence](../src/actx/companion_retention_tail.py), assign each NVSS component the sum of its contributions over actual and displaced occurrences, with the respective 1 and −1/8 factors. Keep even zero contributions where selection does not change weights. Omission sets only these terms to zero. It neither reruns nearest assignment nor modifies the sky.

The [independent audit](../src/actx/companion_retention_audit.py) checked the full assignment summary by a fresh build and compared [1,969 sampled associations](../results/companion_retention_audit.csv) with declination-strip searches. Include lost assignments, strong sources and close alternatives. All checked identities, competition decisions, rounded cluster distances within 20′ and radius tests agree. Synthetic tests cover [assignment](../tests/test_companion_retention_data.py), [strata](../tests/test_companion_retention.py), [flux bins and ratio errors](../tests/test_companion_retention_checks.py) and [multiple occurrences of one source](../tests/test_companion_retention_tail.py).

With the [storage interlock](../research/storage.md), unchanged environment, raw inputs and Z58 summaries present, reproduce from the repository root.

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 160 -- bash scripts/reproduce.sh \
  companion_mask companion_retention_data companion_retention companion_retention_checks \
  companion_retention_tail companion_retention_audit companion_retention_figures
```
