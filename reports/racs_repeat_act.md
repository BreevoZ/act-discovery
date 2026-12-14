# ACT matches do not show a clear excess of repeated radio directions

14 December 2026 · Z110 · [Analysis plan](../research/racs_repeat_act_plan.md) 19058c2

**We cannot resolve a difference in direction agreement between ACT matches and nonmatches.** In low2-resolved sources with flat measured spectra, the direct difference is +0.045 [−0.178, 0.268]. It becomes +0.041 [−0.142, 0.223] after correcting both observations for nearby direction patterns. This is consistent with differences of either sign. In other measurements, the ACT matches appear less elongated at 887.5 MHz and more concentrated at 1367.5 MHz. These secondary findings merit checks for selection and correlated errors.

![Cross-epoch alignment differences and two exploratory differences in shape](../figures/racs_repeat_act.png)

[PDF](../figures/racs_repeat_act.pdf) · [Estimates](../results/racs_repeat_act_main.csv) · [Effective sizes and balance](../results/racs_repeat_act_support.csv) · [Grid intervals](../results/racs_repeat_act_grid.csv) · [Primary deletions](../results/racs_repeat_act_delete.csv). All panels give differences within low2 flag 1. ACT total pools north and south with separate matching cells. Overlap of intervals has no special meaning for differences between bands or surveys.

## Question and selection

The [25″ and finer ASKAP catalogs](racs_repeat_axes.md) have repeatable directions in both resolved spectral groups, even allowing for local alignment among different sources. Meanwhile the resolved group is [more likely to coincide with an ACT mask center](racs_mid_replication.md) than the unresolved group at similar measured flux, spectral index and catalog code. Here we condition on that label and ask which sources within it preferentially match. We cannot infer a physical effect of changing the size of a source. Conditioning on noisy fitted properties can itself induce associations.

Start with 23,907 radio sources. F is the geometric mean of two 887.5 MHz integrated flux densities. Aₘ describes the slope between F and 1367.5 MHz. Flat means Aₘ ≥ −0.5, including inverted. Of 984 flat, resolved sources, 774 are in the [ACT north or south analysis geometry](racs_mid_replication.md#what-was-held-fixed). At 455 the low1 position is within 40″ of a [translated center](exclusion.md) of the [ACT DR6.02 subtraction mask](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html). At 319 it is not. This tests geometric proximity. Center matches alone cannot measure flux, spectrum, variability or even the exact counterpart.

Split by declination at −40°, by low2 S/M code, by 0.2 in ln(F/20 mJy) and by 0.1 in Aₘ starting at −0.5. Within cells compare ACT matches to nonmatches. Give each shared cell weight proportional to $n_0 n_1/(n_0+n_1)$. The **105** supported cells contain 226 matches and 253 nonmatches. Their effective sample sizes are 195 and 209. The largest individual weights are 0.89% and 0.85%. Matched minus unmatched mean log F is +0.00518 and mean Aₘ is +0.00195. The comparison loses 229 of 455 matches and 66 of 319 nonmatches. Its interpretation is limited to the shared portion.

## Agreement statistics

In a common tangent frame let $u_1,u_2$ be the [two unit axial vectors](racs_repeat_axes.md#measurements) with the low2 beam moment removed. The direct statistic at a source is the real part of $u_1^*u_2$. Split all radio sources into four groups as in [the spatial reference study](racs_axis_split.md), with seed 262077 and sorted low1 IDs. For a group g other than the target's, construct $m_e^g$ for epoch e by averaging parallel-transported unit vectors with a one-degree Gaussian cut at 3°. Keep groups with at least two reference objects. With r ≥ 2 eligible groups the local statistic is

$$
L = \frac{1}{r(r-1)}\sum_{g\ne h}\operatorname{Re}
  [(u_1-m_1^g)^*(u_2-m_2^h)].
$$

Using disjoint groups prevents any single object's two measured directions from contributing a shared reference term. It does not separate other common sky and processing effects. The references pool all radio classes, which may differ in their local patterns. L retains residual vector lengths and can exceed one in magnitude. All 23,907 sources have three eligible groups and the independently coded direct group sums agree with the fast implementation. Across the 984 radio-selected primary candidates the median reference count is 99 and the means are 0.20790 direct, 0.20849 disjoint and 0.22025 for a shared reference group. See [reference diagnostics](../results/racs_repeat_act_reference.csv).

Delete each occupied block of the full reference population on seven right ascension grids, low1 tiles and low2 fields. Remove its targets, recompute the reference sums, recheck eligibility, and rebuild the cell contrasts. Use the outer Student limits with 0.0125 per tail for the two primary comparisons. These are spatial approximations. We have explored earlier outcomes on these same sources. The test requires both estimates to exclude zero in the same direction.

| ACT statistic | Matches | Nonmatches | Difference | Outer interval |
|---|---:|---:|---:|---:|
| Direct agreement | 0.2269 | 0.1821 | +0.0448 | [−0.1781, 0.2677] |
| Local correction | 0.2227 | 0.1820 | +0.0406 | [−0.1421, 0.2234] |

Neither meets the criterion. The imaginary parts have differences of +0.0273 direct and −0.0272 locally corrected, both uncertain. Replacing the two unit vectors by their signed, unnormalized shape vectors gives a difference of −0.00110 [−0.00230, 0.00010]. Direction agreement and the magnitude of the two vectors measure different properties.


## Attempts to overturn the result

* Across [25 choices](../results/racs_repeat_act_variants.csv) all corrected direction intervals contain zero. Estimates include +0.0327 at 20″, +0.0326 at 60″, +0.0516 with untranslated centers, −0.0226 with finer radio bins, +0.1268 adding mid width, −0.0279 matching on low2 change and +0.0243 excluding AT20G. [Balance](../results/racs_repeat_act_balance.csv) changes with support. The first and second flux variants change the binning variables while keeping the original Aₘ flat sample.
* [Off positions](../results/racs_repeat_act_displaced.csv) are 24′ from each source as in Z101. Subtract the within-cell covariance of alignment with the off rate from the covariance with the central event, using the same central sum of squares as denominator. Four sources have nonzero off rates, summing to one. For the local statistic the adjusted point is +0.0419. This is a background diagnostic with very few events.
* The local contrast is +0.102 [−0.166, 0.370] in the north and −0.073 [−0.388, 0.242] in the south. On their own footprints [SPT-SZ synchrotron](https://arxiv.org/abs/2003.03431) gives +0.082 [−0.460, 0.625] and [AT20G](racs_at20.md) gives +0.149 [−0.177, 0.475]. In the shared southern region 112 of 115 SPT hits are also ACT hits in this group. Across the ACT footprint 131 of 134 AT20G hits are also ACT hits. See [overlap](../results/racs_repeat_act_overlap.csv). Treat these as correlated comparisons.
* For ACT steep spectra in flag 1 the local contrast is −0.047 [−0.168, 0.073]. In flag 0 it is +0.064 [−0.059, 0.186] for flat and −0.014 [−0.116, 0.088] for steep. None supports a strong claim about the conditional orientation distribution.

## Exploratory observations

With the primary weights the low2 beam-subtracted spin amplitude is **0.04754 in matches and 0.06700 in nonmatches**, a difference of −0.01946 [−0.03596, −0.00297]. Mid-band total to peak ratio is 1.03086 and 1.05376, a difference of −0.02290 [−0.04107, −0.00474]. The first-epoch ratio instead differs by +0.00643 [−0.00311, +0.01597]. The steep resolved group gives −0.00801 for amplitude and −0.00657 for mid ratio. For AT20G flat sources the corresponding values are just −0.00187 and −0.00172.

These are two properties found among many diagnostics. Adding low2 total to peak bins reduces the flat amplitude difference to −0.0100 [−0.0249, 0.0049]. Adding mid bins gives −0.0081 [−0.0283, 0.0121]. A lower apparent quadrupole might just reflect a smaller overall source. The noise-dependent resolution cut, shared flux measurements and loss of support are relevant. The remaining question is whether the **anisotropy** contributes at fixed apparent size and how a spectrum based on peaks differs from one based on integrated flux.

## Reproduction

Use the [Z109 inputs](racs_repeat_axes.md#reproduction) and [host safeguards](../research/storage.md).

~~~bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 176 -- bash scripts/reproduce.sh racs_repeat_center racs_repeat_act racs_repeat_controls racs_repeat_act_figures
~~~

[Local reference sums](../src/actx/racs_repeat_center.py) 7fd7680 · [ACT contrasts](../src/actx/racs_repeat_act.py) 3e5aa86 · [Controls](../src/actx/racs_repeat_controls.py) cb3ae5e · [Figures](../src/actx/racs_repeat_act_figures.py) 9291764. Tests cover [fold sums and deletions](../tests/test_racs_repeat_center.py), [shared-cell algebra](../tests/test_racs_repeat_act.py) and [displaced denominators](../tests/test_racs_repeat_controls.py). All 11 outputs matched their earlier file hashes and 1,490 tests passed.
