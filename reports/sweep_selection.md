# Comparing to an earlier extreme

**Z41b,c · 14 December 2026.** [The original search](circle_search.md) chose two unusual statistics on the same sky. Their discrepancies at new positions are much smaller. How much change should we have expected from the way we chose the originals? We use a conditional Gaussian calculation as a sensitivity test. The actual history of the work includes additional choices.

[Measurement](sweep.md) · [Selection protocol](../research/sweep_selection_plan.md) · [Covariance experiment](../research/sweep_covariance_plan.md)

## The support itself changes

Take \(z\) to be the earlier vector of 1,816 estimable residuals divided by their earlier standard errors. Denote a particular new contrast by \(D\), observed at \(d\). Assume a fixed jointly Gaussian law with variance \(\sigma^2\) for \(D\). Treat the estimates of all search denominators and covariances as constants. Under a null mean of zero for this target, conditioning on the nuisance vector \(z-\beta d\), with \(\beta=\operatorname{Cov}(z,D)/\sigma^2\), leaves a centered Gaussian for \(D\). This follows from zero covariance with the nuisance vector.

If index \(w\) won with sign \(s\), then for every \(i\) and both choices of sign,

\[
  s[z_w+(x-d)\beta_w]\ \ge\ \pm[z_i+(x-d)\beta_i].
\]

Intersect the half-lines in \(x\) and truncate the reference Gaussian to the intersection. Use twice the smaller conditional tail. This is an application of [Lee et al. on polyhedral selection](https://arxiv.org/abs/1311.6238) and [Lee and Taylor on marginal screening](https://arxiv.org/abs/1402.5596). In the application every covariance uses whole regional scores including changes in denominators, with shared geographic groups lined up across different sky cuts. Changing the grouping for the covariance keeps the original selection inequalities fixed.

![The observed difference under the marginal and truncated references, and false positive rates under simulated searches.](../figures/sweep_selection.png)

Condition on the native winner (1089) and the 36° unshifted winner (909) with their signs. At native covariance, also requiring 909 to win across grids gives the same bounds. Units are signed ACT response per thousand expected anchors. [All intervals, rules and covariance choices](../results/sweep_conditional.csv)

| Western zero flags | Observed | Admissible interval | Conditional null median | Ordinary normal p | Conditional p |
|---|---:|---:|---:|---:|---:|
| Total, old less fresh | −0.6134 | [−1.931, −0.6085] | −0.6479 | .00182 | .160 |
| Within, old less fresh | −0.6415 | (−∞, −0.6379] | −0.6705 | .000406 | .147 |
| Total, fresh | +0.0923 | [−0.0032, +0.0953] | +0.0378 | .235 | .0367 |
| Within, fresh | +0.0483 | [−0.1473, +0.0510] | −0.0211 | .517 | .0314 |

Under this model, conditioning nearly forces the large changes in the first two rows. Conditioning only on the coarse winner puts the within-stratum difference at p .0175 instead. Both fresh means lie close to a switch of the selected index. Their small conditional tails concern this boundary, with the fresh signs opposite to the original negative residuals. The within-stratum fresh p ranges from .0174 to .841 under the joint rule across nine covariance estimates. Each row conditions on a different nuisance statistic. They cannot be combined as independent evidence.

## Controlled null experiments

1. For each of 30,000 draws, select the largest absolute value among 64 standard normal variables with common correlation 0 or .4. Compare to the same element of an equally distributed field correlated 0 or .65 with the original. The ordinary difference test at nominal 5% rejects in 14.9% to 43.5% of cases. The conditional test rejects in 5.02% to 5.11%. Multiplying both fields by one shared \(\sqrt{3/\chi^2_5}\) preserves variance but invalidates Gaussian conditioning. Conditional rates rise to 6.74% to 7.53%. [Simulations](../results/sweep_simulation.csv)
2. Keep Gaussian fields with common correlation .4 and a known scale for the search. Replace the conditional reference parameters with estimates from an **independent** set of \(G\) equal Gaussian regions. Include 64 and 1,816 candidates, repeat correlations 0 and .65, and repeat or difference as target. In 12,000 draws per setting, replacing both parameters gives rejection rates 7.10% to 8.46% with seven regions and 5.18% to 5.57% with 73. Replacing only the SD gives 9.35% to 11.04% with seven. Monte Carlo errors are around 0.2 to 0.3 percentage points. [Paired comparisons](../results/sweep_covariance.csv)

The second experiment avoids building an entire sample covariance per draw. In an independent sample, the centered sum of squares for \(D\) is \(\sigma^2 V\) with \(V\sim\chi^2_{G-1}\). Conditional on the sample of target values the fitted slope error is an independent Gaussian residual vector divided by \(\sigma\sqrt V\). Hence use \(\hat\sigma=\sigma\sqrt{V/(G-1)}\) and \(\hat\beta=\beta+e/(\sigma\sqrt V)\) with \(e\) drawn using an independent copy of \(z-\beta D\), centered under the simulation law. The same \(V\) enters both estimates. The [tests](../tests/test_sweep_covariance.py) compare this construction with the direct covariance law.

In the survey the errors, correlations and rankings all depend on the same data. The simulation isolates a possible calibration failure even under simpler conditions. Neither the chosen Gaussian reference nor the additive sign diagnostic in the [opposite-shift comparison](sweep.md) accounts for the full adaptive analysis. We carry the 4° trough forward as an unresolved spatial diagnostic.
