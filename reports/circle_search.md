# How large a discrepancy can seven regions produce?

**Z40b–d · 14 December 2026.** This investigation followed examination of the [conditional predictions](circle_bearing.md). The most extreme fitted residual across seven western regions reaches $|t|=13.46$. On another grid with the same width and shifted origin the same residual gives $|t|=2.48$. Both use the same underlying signal.

## The initial scan

The [search](../research/bearing_residual_plan.md) contains all 1,912 residuals in the [field summaries](../results/circle_fields.csv), [angular intervals](../results/circle_angles.csv) and [shift matrices](../results/circle_matrix.csv), retaining repeated combinations. We omit 96 zero-variance entries in the 3′ to 5′ band, leaving 1,816. Dependence between entries is strong. Apply common mean-zero independent area signs and separately Gaussian multipliers to the regional score vectors, scaled to unit marginal variance. Use one draw per region for all terms, including the overlapping western subset. Compare both the largest absolute t and the average squared t against these linearized ensembles. Keep the ordinary marginal t calculations and Holm adjustment as separate checks.

On the [native grid](../results/circle_search.csv) the maximum absolute t is 3.435. This is the western clean ACT **within-stratum** change for selection at the true position and the mean of the six displaced tags. It is −0.593 ± 0.173 signed counts per thousand below its angular prediction. The maximum tails are .324 (Gaussian) and .215 (sign), and the minimum Holm-adjusted p is 1. Affected positions differ. Observed less predicted at −4° and +4° separately gives −1.499 and −1.489, compared with +0.196 and −0.280 at ±2° in the same order. [Individual shifts and omissions](../results/circle_shifts.csv)

## Why the largest ratio can be misleading

When [grouping the scores](../results/circle_family.csv) into 36° regions the maximum absolute t rises to 13.46. This one occurs for the **total coverage change** (strict less main, still using the tag), with the same original gate and displaced tags in clean western ACT. The key in the exported audit is 909. A nominal t test with six degrees of freedom gives $p=1.04\times10^{-5}$ and a minimum Holm-adjusted p of .0189 for that grouping. Some fixed-scale ensemble tail probabilities reach the Monte Carlo floor.

These references can fail with few groups. A sum of G signed fitted scores divided by their Euclidean norm is bounded by $\sqrt G$, even when a ratio involving a freshly estimated denominator could be much larger. Fixed-scale Gaussian multipliers have different tails again. The denominator of a fitted t can be unusually small if one grouping happens to give very similar normalized contributions. For key 909 even the true deletion SE follows the small fitted SE.

![Western scale estimates and how refitting the denominator alters the null threshold for a large search.](../figures/circle_extreme.png)

For the seven regions the measured change relative to prediction is −0.521 with SE 0.039 per thousand. Deleting any one region puts the estimate between −0.549 and −0.501. When moving the grid by 18° the SE grows to 0.210. At 6° it is 0.184. [Same entries across grids](../results/circle_sensitivity.csv) · [Deletion table](../results/circle_deletions.csv)

## Conditional signs

To [test the sensitivity](../research/bearing_sign_plan.md) of these large t values we hold the survey and optical terms fixed. Write $X_g$ for the weighted product with the bearing residual in region g, $L_g$ for its corresponding reference sum, H for the optical moment and Z for the reference denominator. Use the same trace contraction as in [Z31](pair_field_method.md). For any of the contrasts j,

$$
R_j = \sum_g a_{gj},\qquad a_{gj}=
\text{contrast}_j\left[\frac{X_g-H L_g/Z}{Z}\right].
$$

This allocates the entire angular residual to regions with their actual exposures. In contrast, the score for changes in region weight also includes the response of H and Z. The [additive calculation](../src/actx/bearing_sign.py) checks reconstruction of every R. A sign now reverses all $a_{gj}$ in its area. For key 909, six contributions are negative. Just 3.29 equally weighted regions would give the same concentration of squared terms, measured by $(\sum a_g^2)^2/\sum a_g^4$. The raw norm of the seven terms is 0.250 per thousand. The signed sum divided by that norm is −2.09. [Self-normalized tests](../results/circle_flips.csv)

The [further test](../research/bearing_student_plan.md) recomputes the score denominator for every sign assignment. The angular estimate and its geographic derivative are linear functions of the signs. Write $L^{(j)}_{hg}$ for the response to increasing region g's weight with only region h's bearing residual active. This matrix, distinct from the reference sum above, is obtained using a complex derivative of the full estimator. With sign vector e, evaluate

$$
t_j(e)=\frac{e^\mathsf T a_{\cdot j}}
{\sqrt{[G_j/(G_j-1)]\ e^\mathsf T L^{(j)} (L^{(j)})^\mathsf T e}}.
$$

Here $G_j$ counts only regions supporting the relevant footprint. [The implementation](../src/actx/bearing_student.py) compares signed combinations with direct differentiation and reconstructs the actual t values within $6\times10^{-14}$. A global sign reversal leaves the absolute statistics unchanged. At 36° the ten full areas give 512 patterns up to this symmetry and the seven western areas give 64 distinct patterns up to symmetry. At shifted 36° we use 16,384 patterns. The 24° results use 19,999 random sign draws each with the usual plus-one adjustment.

| Width and origin | Largest measured absolute t | Conditional median maximum | 95th percentile | Maximum tail | Mean square tail |
|---|---:|---:|---:|---:|---:|
| 24°, 0° | 4.85 | 4.68 | 6.80 | .416 | .251 |
| 24°, 12° | 6.40 | 6.23 | 8.99 | .426 | .090 |
| 36°, 0° | 13.46 | 7.71 | 13.18 | .031 | .242 |
| 36°, 18° | 7.45 | 5.39 | 8.10 | .076 | .373 |

[Conditional results](../results/circle_student.csv). The extreme is still unusual for that one grid. The largest t corresponds to a different entry on every other coarse grid. For key 909 the maximum-adjusted sign tail is at least .969 on the other three. The minimum over these four maximum tails would be .125 after a further Holm adjustment. That is only a sensitivity comparison after seeing the data. A different discrepancy reaches a self-normalized search tail of .036 at unshifted 24°, for **incompatible** ACT detections in the main displaced interaction. It does not persist in the refitted maximum comparison.

Central symmetry of each region and independence across regions are strong assumptions for sparse spatial data. Full enumeration calibrates a specified conditional experiment. It cannot guarantee that the specified experiment describes these data. The consistent negative residual at some displaced positions merits a new-position test. This analysis does not support an astronomical interpretation of the large t value.
