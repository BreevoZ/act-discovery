# Separating mask components and changes in anchor composition

**Z38 · 14 December 2026.** [Survey results](coverage_gate.md) and [prior specification](../research/coverage_gate_plan.md). This is a follow-up on the same observations after seeing the total coverage changes in Z31.

## Estimator and masks

Use the [broad near-minus-far statistic of Z31](pair_field_method.md), with the same reference split, spectroscopic clearance and weights. Write $w_a$ for an additional selection weight at center a. Write $\mathcal C=(I-\mathbf 1\mathbf 1^\mathsf T/3)/2$ for the alignment filter. For each anchor, fold the coefficient of its list in the survey subtraction into the optical vector $T_a$. With $N_i$ the vector of neighbor sums for list i, this is $N_D-(N_A+N_B)/2$ at a D anchor, $-(N_D-N_B)/2$ at A and $-(N_D-N_A)/2$ at B. The reference coefficient $r_a$ is 0, 1/2 and 1/2 on the same lists. For field vector $Y_a$, the estimate is

$$
Z=\sum_a r_a q_a w_a,\qquad \mu=\frac{1}{Z}\sum_a r_a q_a w_a Y_a,\qquad
P(w)=\frac{\sum_a q_a w_a T_a^\mathsf T\mathcal C(Y_a-\mu)}{Z}.
$$

Only an anchor gets the added selection weight. This leaves its neighbor list intact. The count-only optical comparisons replace the compensated neighbor kernel by a plain indicator of the same annulus. Sum the resulting signed near-minus-far vector over centers with $q_a w_a/Z$. There is then no sky vector or alignment matrix.

All candidates pass the central footprint (9.5′), source and inpainting (3.7′) clearance and the original spectral and map-belt cuts. For these candidates we measured the failed fraction in each band on the science lattice. The masks are offset by half a row relative to the sky. Use the union of the two bracketing rows for **each** failure indicator. F denotes failure of footprint value above .99, S and I failure of the subtracted-source and inpainting cuts respectively. Both latter masks have unscaled stored value 128 for a good pixel. The [code](../src/actx/coverage_gate.py) integrates intersections and unions at the actual pixel centers including spherical area weights, using [row prefixes](../src/actx/radius_cells.cpp). It checks identities against the original sky computation.

The selection on a subset U requires the 80% rule for all masks plus the 95% rule on the **union** of failures from U. The empty subset gives the main sample. Denote the response by $P_U$. For each permutation of F, S and I allocate to each mask m the increment $P_{U\cup\{m\}}-P_U$ where U contains the preceding masks. Every ordering sums to the same change. The [mean allocation](../src/actx/coverage_model.py) is a Shapley value. Here the players are requirements on the same data, with overlapping failed pixels. A large allocated effect can arise even for masks statistically independent of the underlying matter.

For the composition exercise, a stratum c consists of a native 6° area, $\lfloor20z\rfloor$ and the indicator for at least three DESI tiles. Main and strict weights are binary. Define

$$
f_c=\frac{Z_{\mathrm{strict},c}}{Z_{\mathrm{main},c}},\qquad
w_{a,\mathrm{compose}}=w_{a,\mathrm{main}} f_{c(a)} .
$$

Give zero weight to strata without main randoms. The composition effect is $P(\mathrm{compose})-P(\mathrm{main})$. The within-stratum term compares the strict estimate with the composition estimate. They sum to the total change. Membership, exposure, depth and sky effects need not be balanced inside a stratum. The composition approach standardizes to reference exposure without forcing observed galaxy densities to follow random densities. The variant labeled separate uses the retained fraction of each list in each stratum instead. It can remove some actual galaxy excess by construction.

### Catalog responses

Use the 10,040 redshift entries in the [ACT SZ catalog](https://arxiv.org/abs/2507.21459). In the west also use the 12,247 [eRASS1 main extended detections](https://erosita.mpe.mpg.de/dr1/AllSkySurveyData_dr1/Catalogues_dr1/BulbulE_DR1/erass1cl_primary_v3.2.html) at RA_XFIT and DEC_XFIT with BEST_Z. Tag a detection if at least one ACT science lattice pixel center within 5′ fails either S or I. Use what is available inside the map belt. Also record the compatible response from any detections for which this circle can extend outside the belt. This last response is zero for the full-area ACT comparison.

The eRASS1 check takes centers at Galactic longitude above 180° and absolute latitude above 20°. Both catalogs use the same western centers including the same 82 regions with at least 120 strict anchors per list. The cut retains 509,855 real centers before imposing stricter coverage and 143,007 afterward. This is a simple sky selection in the part of the survey with X-ray data. No X-ray completeness or joint catalog selection model enters the estimator. Existence of a compatible catalog entry is a projected count outcome. Associations do not require that one galaxy host that cluster.

## Uncertainty

Each stratum belongs to a single native cell. Its retention fraction stays fixed under any nonzero overall weight of that cell, and a cell with zero weight drops out. This makes it possible to recompute all these ratios from [regional sums](../src/actx/coverage_extract.py) for whole-area deletions or bootstrap multiplicities. The influence formula in [Z31](pair_field_method.md) applies directly. For the fixed-mean comparison use the main-sample mean throughout and vary it with the main reference terms. Combine the scores before estimating an error on a difference, decomposition or ratio. [Fraction intervals](../results/coverage_ratios.csv) invert a two-sided t test on the corresponding linear combination. Where the denominator is too uncertain the Fieller set can be unbounded. In particular neither the composition nor the S share of the ordinary-y change has a bounded 95% set.

These are the eight specified follow-ups with native geographic errors and two-sided Holm adjustment. The S field uses thousandths of excluded area response, count outcomes use thousandths of a weighted count, and y uses billionths. Within refers to strict less composition.

| Measurement | Contrast | Estimate | SE | t | Holm p |
|---|---|---:|---:|---:|---:|
| Subtraction mask S | Before 80% cut | .182 | .137 | 1.32 | .750 |
| Compatible ACT | Allocation to S | −2.553 | .826 | −3.09 | .0161 |
| Ordinary y | Within | −6.168 | 4.679 | −1.32 | .750 |
| CIB-constrained y | Within | −6.955 | 4.801 | −1.45 | .746 |
| Compatible ACT | Within | −1.754 | .776 | −2.26 | .150 |
| Incompatible ACT | Within | −.289 | 1.782 | −.16 | 1 |
| Compatible ACT near S or I | Within | −1.337 | .278 | −4.81 | .000024 |
| Compatible eRASS1, west | Within | +.389 | .789 | +.49 | 1 |

[All nine partitions](../results/coverage_primary.csv) use the same observed values and new groups of scores for each grid. The two effects below .05 in the table can both exceed .15 with coarser areas. The small number of large regions limits any independent interpretation of these comparisons. The adjustment covers this eight-test family on each grid separately. It cannot account for earlier selection of this problem after testing coverage in the same survey.

[Paired resampling](../results/coverage_bootstrap.csv) uses 4,999 multinomial draws over groups at each grid and repeats the cell deletions. For the near-mask ACT within-stratum change the native bootstrap SD is .282 and the central 95% is [−1.897, −.791]. With the unshifted 36° regions these are .484 and [−2.385, −.519]. The unadjusted percentile ranges do not correct for the eight comparisons or prove uniform coverage. The native jackknife SE is .278. With a single area removed this estimate ranges from −1.385 to −1.224. Removing all five native cells with the most negative [first-order contributions](../results/coverage_influence.csv) together leaves −.947. The primary allocation to S has a native jackknife SE of .828 and a bootstrap 95% range of [−4.103, −.936].

## Verification and reuse

* The extraction reproduces both main and strict anchor counts in all 216 original areas. The largest of the optical, sky and raw product differences per area and list from Z31 is below $1.5\times10^{-11}$ in the original stored units. The independent reduction agrees with 48 previously tabulated broad estimates for strict and strict less main and their errors to within $1.7\times10^{-13}$.
* [Checks in 54 patches](../results/coverage_audit.csv) used direct angular distances. The maximum integral error was below $5.5\times10^{-17}$ in the native disk sums. Detection counts matched exactly. Across all anchors the fractional-area identities held to $1.6\times10^{-14}$. No threshold ties occurred within $3\times10^{-12}$ of .05 lost area.
* [Directional differences](../results/coverage_derivative.csv) across the full calculation agree with the derivatives in the stored units to $7.2\times10^{-12}$ on sky outcomes and $1.9\times10^{-10}$ for optical counts. Tests cover [overlap and projection](../tests/test_coverage_gate.py), [the conversion of Z31 summaries](../tests/test_coverage_extract.py) and [the analytic identities](../tests/test_coverage_model.py).
* The [recorded reproduction commands](../research/storage.md) use signed area summaries and the original checkpoints. CSV units are millionths of y, microkelvin, fractions, and weighted counts. All component results and controls are retained. Large-scale selection, the spatial dependence of noise and reuse of both the masked sky and source labels remain open issues.
