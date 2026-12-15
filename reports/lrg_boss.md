# Close-pair weights in BOSS CMASS and the ACT aperture mean

Changing the weights at fixed CMASS positions raises the direct galaxy mean by $7.52 \times 10^{-9}$ on the standard ACT–Planck DR6.02 Compton $y$ map. The increase persists after excluding positional matches to DESI LRGs and subtracting two displaced measurements. The three [predicted signs](../research/lrg_boss_plan.md) pass their joint test. The survey selection and fibre correction differ from DESI. The microwave observations and much of the sky are shared.

## Two fibre assignments

[SDSS-III BOSS DR12](https://doi.org/10.1088/0067-0049/219/1/12) uses a 62″ minimum separation for fibres on a single tile. For an unresolved target the close-pair weight may upweight a neighbour in its target class and collision group. This group can be more complex than a pair. See [Reid et al. 2016](https://doi.org/10.1093/mnras/stv2382). DESI's completeness factor counts a different set of competing targets.

Use the North and South DR12v5 CMASS galaxy files, $0.43<z<0.70$, positive non-FKP weight. The initial 777,202 galaxies and their summed weights reproduce the [earlier optical selection](../results/conditional_sources.csv). Apply the [same sky and aperture cuts](lrg_parent.md) as in the DESI comparison, including the 10′ exclusion around all ACT DR6 catalogue clusters. The compensated aperture is a disk of radius 2.1′ minus a surrounding annulus with outer radius $\sqrt{2}$ times larger. We use native pixel centres and spherical area weights.

Let $C$ denote `WEIGHT_CP`. Within cap, 6° cell, BOSS sector and $\lfloor10z\rfloor$ divide $C$ by its local mean. For each selection $S$ recompute the local mean and evaluate

$$
 L(F)=\frac{1}{N_S}\sum_{i\in S}(C_i/\bar C_h-1)F_i .
$$

Each nonempty stratum has zero net change in weight. This removes arbitrary additive offsets common to the stratum. Angular structure within strata can remain. Compare with the **direct galaxy term** in DESI. No CMASS random catalogue is used.

## Test on new target positions

Of 272,632 accepted entries, 83,835 (30.75%) lie within 2″ of a DESI DR1 LRG in either cap. This search uses all 2,138,627 LRG entries, including objects outside the ACT selection. For the remaining sites also require valid apertures at two positions at the same declination, one to either side in right ascension at exactly 12′ great-circle separation. Require the same mask, sky and ACT cluster cuts at each position. This leaves 131,182 complete triplets.

| Fixed selection and measurement | N | Change | Simultaneous 95% interval | Minimum lower end over grids |
|---|---:|---:|---:|---:|
| CMASS centre | 272,632 | +7.52 | [6.03, 9.01] | 5.66 |
| Centre, no LRG within 2″ | 188,797 | +7.48 | [5.55, 9.41] | 5.16 |
| Displaced average, complete triplets | 131,182 | +0.82 | [−0.65, 2.29] | −0.99 |
| Centre minus displaced average | 131,182 | +5.67 | [2.72, 8.63] | 2.55 |

Units are $10^{-9}$. The intervals are simultaneous across four contrasts. On the complete triplets the direct central increase is 6.49. Subtracting the control from 7.48 would mix samples. The displaced average can include real correlated structure, and its interval permits a nonzero change. The last contrast is positive in both Galactic caps, 5.58 ± 1.51 north and 5.77 ± 1.99 south (one spatial deletion error).

Among 49,389 centres with **no DESI LRG within 7′**, the corresponding central estimate is 7.52 ± 1.32. This more severe restriction prevents the narrow central aperture from sharing sky pixels with an LRG aperture. It can select underdense regions or disjoint footprints. The two surveys still share map noise, filtering, foregrounds, calibration and large-scale structure. We specified no sign test for this subset.

## Which factor changes the mean?

Of 18,421 populated strata, the ones with varying $C$ contain 149,343 sites. There are 12,725 entries with $C>1$ and 1,256 with $C\ge3$. The sum of absolute weight changes divided by twice the original total is 4.08%. The equal mean of 34.23 increases to 41.75. Deleting any one of the 186 primary cells gives a change between 7.37 and 7.70.

| Local comparison at all accepted centres | Change | Deletion error |
|---|---:|---:|
| Close-pair factor | 7.52 | 0.62 |
| Cap the factor at two and renormalize | 6.00 | 0.51 |
| Omit sector from the normalization | 8.01 | 0.70 |
| Combined non-FKP weight | 7.82 | 0.74 |
| Combined weight with close-pair increment removed | 0.38 | 0.50 |
| Difference of the last two | 7.44 | 0.62 |

The combined weight is `WEIGHT_SYSTOT × (WEIGHT_CP + WEIGHT_NOZ − 1)`. Removing the increment uses `WEIGHT_SYSTOT × WEIGHT_NOZ`. The response to $C$ alone is 8.35 ± 0.72 and 3.67 ± 0.69 in the one- and three-constraint $y$ maps. The temperature map with thermal SZ removed gives −2.04 ± 5.67 nK. These exploratory diagnostics cannot establish a thermal origin. The different microwave products also have different angular responses.

The [test with both members observed](lrg_boss_pairs.md) imposes a known loss mechanism and varies which member of a pair is retained. It addresses recovery of a finite target mean separately from the measured change under the catalogue weights.

## Validation

Use [the guarded launcher](../research/storage.md) for stages `lrg_boss_sums lrg_boss`. The [measurement](../src/actx/lrg_boss_sums.py) checks spherical and Cartesian proximity searches, mask pixels including the CAR seam, and independent WCS aperture calculations at 384 pointings. The largest absolute difference is $2.28\times10^{-13}$ or less in the file units of micro-$y$ or microkelvin. The [inference](../src/actx/lrg_boss.py) keeps the entire triplet together, recomputes each denominator and checks the difference against independently aggregated centre and offset terms.

The 6° grid has 109 and 77 cells in the two right ascension regions. All seven grids support all 19,999 joint draws per grid. The critical maximum absolute standardized displacement on the primary grid was 2.389. Six coarsenings and shifts preserve the predicted signs, although the smallest grid has just 20 cells. These are stability checks on one sky. Rebuilding the summary from the survey files returned the same arrays. The seven tables reproduced exactly.

[Selection](../results/lrg_boss_selection.csv) · [Mask checks](../results/lrg_boss_masks.csv) · [Population and weight counts](../results/lrg_boss_support.csv) · [Point estimates](../results/lrg_boss_effects.csv) · [Tests](../results/lrg_boss_test.csv) · [Covariances](../results/lrg_boss_cov.csv) · [Resampling diagnostics](../results/lrg_boss_coverage.csv)
