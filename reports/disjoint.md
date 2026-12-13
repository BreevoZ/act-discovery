# Do two redshift differences point the same way?

**Methods and measurements · Z15a–b · 13 December 2026**

**The answer depends on the galaxies.** When we group four close sky positions into two angular pairs, two comparisons with separate endpoints across the split give the same redshift ordering about 52–54% of the time in three red-galaxy samples. This excess over 50% repeats in a separate northern area. For emission-line galaxies the main test fails. Agreement persists when the allowed redshift differences are increased severalfold. Two unrelated structures can give almost perfect agreement in a simulation.

No clear association appears between agreeing signs and mean ACT+Planck Compton y. These signs alone cannot identify a common halo, a merger, or a peculiar velocity.

## Why use four galaxies?

A pair of velocity differences sharing a galaxy has correlated errors. Selecting four spectra with a small joint spread can introduce another correlation. We remove both effects under particular assumptions. This statistic follows [our earlier quartet study](quartets.md), [the original idea](../research/disjoint_idea.md) and the protocols for the [ACT area](../research/disjoint_plan.md) and [northern transfer](../research/disjoint_north_plan.md). Its motivation overlaps [four-observation sign covariance](https://arxiv.org/abs/1602.04387), [symmetric rank covariances](https://arxiv.org/abs/1708.05653) and [galaxy pairs as tracers](https://arxiv.org/abs/1705.03464). It depends on actual redshift separations. We make no claim of priority.

Take four distinct spectra from one survey with all six angular separations between 1.5′ and 8′. Choose the split $ab|cd$ that minimizes the sum of the two squared sky chord lengths within pairs. Use $v=c\ln(1+z)$ and let $g(u)$ be the sign of $u$ when $L\le |u|<H$ and zero otherwise. Count two products,

$$s_1=g(v_a-v_c)g(v_b-v_d),\qquad s_2=g(v_a-v_d)g(v_b-v_c).$$

Each nonzero product is one term. We average over exact or numerical ties in angular matching. The two differences **in a term** have disjoint endpoints. Different terms can be highly correlated. The score $S=\sum s/\sum|s|$ is the agreement rate minus the disagreement rate. Each comparison points from one angular pair to the other, so flipping both directions leaves the score unchanged.

- Under exchangeability of any three velocities at fixed positions, swap the endpoints of an edge containing two of the three. This leaves the active band and the other edge unchanged and reverses the sign. This argument applies to each term separately.
- Alternatively, assume the four velocities are independent given the positions, with at least three symmetrically distributed around a common center. The scales and shapes can all differ. One edge per term then has a symmetric difference independent of the other edge. Its odd mark has mean zero. The fourth velocity can follow an arbitrary independent distribution.
- Both arguments concern the expected signed numerator in the **observed** population. Asymmetric survey cuts can invalidate the assumptions. So can dependence within redshift pairs. A projected pair of pairs is sufficient for a signal, even in the absence of any four-body effect. This is a test of restricted nulls.

Use all spectra passing the [Z1 selection](../research/velocity_plan.md) in the stated redshift ranges on the ACT footprint. The additional northern sample has declination above +25° and at least 300 candidate spectra per 6° region before forming terms. No cut on combined velocity spread, relative means of the edges, local occupancy or centroid clearance. We use redshift differences in km/s including motion, expansion and errors. The near window is 750–2,500 and the far window 4,500–6,250, both lower-inclusive and upper-exclusive. Near and far describe the **differences**, independent of the sample redshift range.

## Optical measurements

![Agreement in both intervals and change in excess counts](../figures/disjoint_agreement.png)

*Bars show individual 95% t intervals. Filled symbols use ACT sky, open symbols the northern area. Left, 100 S. Right, agreeing minus disagreeing terms per 1,000 spectra in the near window minus the same rate in the far window. [Vector figure](../figures/disjoint_agreement.pdf).*

| Sample and z | Near terms, ACT / north | Near 100 S, ACT | Near 100 S, north | Far 100 S, ACT | Far 100 S, north |
|---|---:|---:|---:|---:|---:|
| BOSS CMASS 0.43–0.70 | 15,079 / 19,527 | 6.19 ± 1.83 | 7.28 ± 1.42 | 7.76 ± 2.34 | 6.09 ± 2.06 |
| DESI LRG 0.40–0.70 | 48,178 / 13,461 | 5.07 ± 1.16 | 4.82 ± 1.22 | 8.14 ± 1.20 | 7.61 ± 2.72 |
| DESI LRG 0.75–1.10 | 136,843 / 43,346 | 4.99 ± 0.60 | 5.00 ± 1.01 | 4.68 ± 0.80 | 6.49 ± 1.57 |
| DESI ELG 0.80–1.60 | 1,024,589 / 206,968 | 0.08 ± 0.12 | 0.34 ± 0.22 | 0.45 ± 0.11 | 0.31 ± 0.28 |

Errors in text and tables are regional standard errors. On ACT sky three of four near predictions pass a one-sided Holm correction (adjusted p ≤ 0.00089). ELGs fail (p = 0.252). All four far scores are positive and pass the separate two-sided correction (p ≤ 0.00112). The north repeats all six red-galaxy directions (adjusted p ≤ 0.00621 across seven). The far ELG forecast fails (p = 0.1315). The near ELG score in the north is descriptive.

**An unsuccessful forecast.** None of the four near-minus-far S changes on ACT sky passes the correction for eight contrasts. The excess *count* per 1,000 spectra in the high-redshift luminous red galaxies does increase by 6.10 ± 1.91 (adjusted p = 0.0129). We froze a positive count prediction for the north. The measured change is +3.32 ± 2.45 (one-sided p = 0.0885, two-sided regional sign p = 0.204). Its difference from the first measurement is −2.78 ± 3.11. We cannot establish a discrepancy either. Uniform thinning by probability p scales the expected number of terms as $p^4$ and the number of spectra as p. Density, masks and completeness complicate comparisons of these rates.

**Checks.** Use the regional influence of each ratio, pooling terms by 6° centroid cells, and the full regional spectrum counts for exposure. Repeat errors with 12°, 18°, 24° and 36° cells at two offsets, inspect exact 6° deletions and use 65,535 randomized regional sign draws for selected two-sided diagnostics. Regional symmetry and independence are approximations. The smallest near t for a red sample across those groupings is 2.69 in the original area and 2.94 in the north. The smallest t for the high-redshift count change is 2.35 and 1.11 respectively. A single region accounts for 13.7% of northern high-redshift LRG near terms, and one spectrum participates in 843 of them. Results across samples and tests need not be independent. Multiplicity control is local to the stated questions, with no survey-wide discovery claim.

On ACT sky, removing members within 6,250 km/s of the redshift limits gives near scores of 6.25%, 5.61%, 5.51% and 0.05% in table order. Requiring all separations above 2.5′ reduces the three red scores to 2.71%, 2.71% and 3.08%. Weighting inversely by the square of the mean local projected count gives 6.90%, 4.90%, 5.12% and −0.03%. Unweighted, the two edges' mean velocities differ by at least 6,000 km/s in 16%, 32%, 32% and 83% of near terms. The tabulated contributions by mean gap are diagnostic only.

## Selection experiments and pressure

![Controlled examples and ACT Compton y difference](../figures/disjoint_pressure.png)

*Left, simulated 100 S in the near band, with 1.96 Monte Carlo standard errors. Orange shows three separate selections on the unequal-scatter case. Right, the near-window positive minus negative difference in the average of four compensated 2.1′ apertures. Error bars give individual 95% intervals. [Vector figure](../figures/disjoint_pressure.pdf).*

With a million generated sets per model, independent Gaussian scatter of 180, 260, 980 and 1,400 km/s gives S = 0.00091 ± 0.00193. Replacing the last member by a shifted exponential yields 0.00246 ± 0.00165. Applying a joint spread limit $R<2500$ km/s as defined in [Z13](quartets.md) to the unequal-scatter case gives **0.06178 ± 0.00198**. Requiring the means of the two edges to be within 1,000 km/s gives 0.5634. A common center uniform in ±6,000 km/s with all four observed velocities restricted to that same window gives 0.0439. These examples illustrate why plausible cuts can alter sign balance.

Two angular pairs with **independent** centers uniform in ±15,000 km/s and 330 km/s internal scatter give S = 0.9954 near and exactly 1 in the simulated far sample. Shuffling the velocities within each quartet leaves 0.00039 ± 0.00353 near and 0.00188 ± 0.00397 far. These experiments share random numbers between cases. They illustrate mechanisms, without calibrating their importance in survey data. A quantitative projection control would have to account for observed pair correlations, redshift distributions and angular masks.

For each term take the mean of its members' [DR6.02 ACT+Planck](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) disk-minus-equal-area-annulus y values. Positive minus negative terms give **+40.8 ± 50.1, −21.9 ± 24.2, +0.12 ± 9.22 and +0.42 ± 1.66** in billionths of y. All four Holm-adjusted p values are 1. Changing the cosmic infrared background constraint or adding its two spectral derivatives gives no decisive signal. These maps have different effective filtering. The four tests for an ACT cluster within 3′ of the angular centroid also fail (minimum adjusted p = 0.234). The alternative signed ratio $\sum sY/\sum s$ has an all-real Fieller set for near ELGs. Even an identified signed ratio need not be the mean of any subpopulation. We do not infer gas physics from these comparisons.

## Reproduction record

The [streaming search](../src/actx/disjoint.py) forms only edges in the chosen velocity and angular band and indexes their unnormalized spherical midpoints. For two eligible edges the midpoint displacement is an average of two shorter-than-limit chords. The search then checks distinct IDs and all six angles explicitly. [Guarded named stages](../research/storage.md) use the [local public inputs](../data/checksums.json).

- ACT area [counts](../results/disjoint_counts.csv), [estimates](../results/disjoint_values.csv), [regions](../results/disjoint_regions.csv), [larger cells](../results/disjoint_geography.csv), [Fieller sets](../results/disjoint_ratios.csv).
- North [counts](../results/disjoint_north_counts.csv), [estimates](../results/disjoint_north_values.csv), [regions](../results/disjoint_north_regions.csv), [larger cells](../results/disjoint_north_geography.csv), [area comparisons](../results/disjoint_north_comparison.csv).
- [Simulated cases](../results/disjoint_simulation.csv) and [generator](../src/actx/disjoint_simulation.py).
