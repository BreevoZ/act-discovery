# Radial separation and the strength of a synthetic-center comparison

**Z30c · Conditional sensitivity and precision · 13 December 2026**

Real luminous red galaxies (LRGs) have smaller radial separations to their neighbors than synthetic centers. That remained true after [matching the neighbor counts](radius_balance.md). Equalizing those mean distances alone leaves most of the broad real-minus-synthetic ACT excess. The smaller difference after matching counts persists even after balancing the radial means, their second moments and observational variables. Uncertainty in the y contrast still allows substantial differences. The compatible ACT cluster counts have considerably narrower relative intervals.

## What the weights enforce

The [protocol](../research/radius_depth_plan.md) followed inspection of the earlier results. It addresses a specific discrepancy in the optical samples. The microwave response, filters and controls are those of [Z30](random_radius.md). For each native area we use a stratified logistic model of the real-center indicator D with one intercept per retained stratum. Include an optical vector x and let p be the fitted probability. Following the [overlap weighting construction](https://arxiv.org/abs/1404.1785), weight a galaxy by $1-p$ and a random position by p. For each included column, including a stratum indicator, the weighted difference is the score

$$
\sum_{D=1}(1-p)x-\sum_{D=0}px=\sum_i (D_i-p_i)x_i.
$$

Solving for zero thus gives exact stratum mass balance and mean balance of the continuous columns **within an area**. It does not give multivariate distributional balance within each stratum. The microwave response is refitted separately by population, area and optical radius under the resulting weights.

The [algorithm](../src/actx/absorbed_logit.py) eliminates nuisance intercepts in each Newton step by subtracting stratum means under the current curvature $p(1-p)$. The residual design gives a small dense linear system. It checks the score, a line search, and residual imbalances directly. Some areas approach separation, with peak absolute linear predictor 143. The interpretation there is a numerical limit for the weights. Finite coefficient estimates would be inappropriate. We trimmed 23 weights below $10^{-12}$ over all fits of the full calibration, symmetrizing the remaining stratum totals. Both discrete checks and [independent dense fits](../tests/test_absorbed_logit.py) agree with the weight calculation. The maximum absolute mean difference in the full set of fitted optical columns was below $7.3\times10^{-11}$.

The line-of-sight depth variables are the three mean absolute radial separations divided by 24 comoving $h^{-1}$ Mpc. Each is computed using the neighbors for its optical radius. The four basic designs use an area intercept, depth alone, the [environment strata](radius_balance.md) alone, or those strata plus depth. The full calibration adds center redshift and catalog weight, observing multiplicity, three projected means, a squared deviation of the innermost projected mean, three squared deviations of the depth means, four raw counts and mean weight of the inner neighbors. The controls used to estimate optical residuals are separate from these balancing variables.

Of 122,770 original overlapping environment cells in 197 areas, 122,769 contribute to the full fit. We retain 603,327 galaxy and 2,213,071 random positions. Weight concentration gives effective sizes 532,417 and 1,287,215 before spatial dependence. The common means at the three radii are 6.177, 11.848 and 18.929 neighbors, with mean normalized absolute radial separations .409, .429 and .444.

## Contrasts and order dependence

Galaxy minus synthetic alignment in ordinary y, times $10^9$, with conditional area errors. Use the same 197 areas in every row below. The stand-alone depth fit in the [main table](../results/radius_depth_tests.csv) uses all 200.

| Balanced variables | Edge | Broad |
|---|---:|---:|
| Area | .446 ± .431 | 2.545 ± .749 |
| Area and depth | .405 ± .458 | 2.324 ± .748 |
| Environment | −.348 ± .496 | .404 ± .765 |
| Environment and depth | −.305 ± .525 | .431 ± .788 |
| Full calibration | −.253 ± .538 | .252 ± .802 |

The four residual y contrasts in the full fit and the four changes from environment each give Holm adjusted p of one. Both populations show broad alignment (4.841 ± .796 in galaxies, 4.589 ± .598 in randoms). No precision claim follows from a large p value. In the deprojected-temperature check, the edge difference remains +10.77 ± 4.58 nK. Residual foregrounds and selection deserve attention.

![Common areas and contributions of two changes of weighting](../figures/radius_depth.png)

The lower three rows give a descriptive [allocation](../results/radius_depth_changes.csv) added after inspecting the fits. With environment first its broad change is −2.141 ± .328. With depth first, adding environment gives −1.894 ± .340. Averaging the two orders yields −2.018 ± .331 from environment and −.097 ± .188 from depth. Their interaction is +.248 ± .096. Adding the remaining calibration contributes −.179 ± .142. The three changes add to −2.294 ± .461, using paired regional influences. CIB deprojection gives corresponding changes −2.026 ± .340, −.102 ± .188 and −.241 ± .144. In compatible ACT cluster pairs the environment contribution is −1.120 ± .087 per thousand and the depth contribution +.019 ± .029 per thousand. Environment includes redshift and central counts. No particular input variable can be assigned the whole change.

## What precision supports

Define the relative difference as $2(A_D-A_R)/(A_D+A_R)$ for population alignments $A_D,A_R$. Invert the two-sided area t test on difference less candidate ratio times midpoint, retaining unbounded sets when needed. Use pointwise 95% and simultaneous Bonferroni intervals over these six quantities in the full design. The tests condition on the areas and use estimated regional covariance. The symmetric ratio measures a difference relative to the shared signal and has no interpretation as a fraction of gas.

| Observable | Relative difference | Pointwise 95% | Simultaneous 95% |
|---|---:|---:|---:|
| Edge y | −14.0% | −87.4 to +41.0% | −123.9 to +59.3% |
| Edge CIB deprojected | −6.4% | −76.5 to +47.3% | −110.4 to +65.2% |
| Edge compatible pairs | +.1% | −15.2 to +14.7% | −21.0 to +19.7% |
| Broad y | +5.3% | −31.2 to +37.4% | −46.6 to +48.7% |
| Broad CIB deprojected | +2.3% | −34.8 to +34.5% | −50.5 to +45.8% |
| Broad compatible pairs | +2.1% | −4.5 to +8.7% | −6.8 to +11.0% |

![Fieller intervals for six normalized contrasts](../figures/radius_depth_sets.png)

Across the nine geographic error checks all six simultaneous sets remain bounded. Their envelope extends to −14.5% and +21.4% for broad compatible pairs and −56.0% and +54.4% for ordinary broad y. This envelope is a sensitivity summary without joint protection across geographical choices. It illustrates why even very precise mean balance does not show that pressure responses are identical.

The comparison relies on observed neighbor properties, catalog completeness and a repeatedly inspected sky. A real galaxy and a synthetic center can have very different true environments after matching. A direct connected correlation measurement would need a different estimator. See the [fit](../src/actx/radius_depth.py), [inference](../src/actx/radius_depth_stats.py), [change decomposition](../src/actx/radius_depth_changes.py), [support](../results/radius_depth_support.csv), [balance](../results/radius_depth_balance.csv), [relative sets](../results/radius_depth_relative.csv) and [bounded reproduction](../research/storage.md).
