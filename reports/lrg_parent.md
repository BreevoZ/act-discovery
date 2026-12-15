# Reweighting the full DESI LRG sample in ACT

15 December 2026 · Z143 · [Plan](../research/lrg_parent_plan.md) 3b30bb7 · [Selection and native map summaries](../src/actx/lrg_parent_sums.py) a76c3ca · [Paired estimates](../src/actx/lrg_parent.py) 62a7289

**Across 1,046,609 observed LRGs, the mean ACT–Planck compensated y stack less survey randoms changes from 20.50 to 30.82 using locally normalized completeness weights, and to 33.07 using the catalogue WEIGHT column.** The increases are 50.3% and 61.3% for this definition of the samples. Signs agree across the six primary comparisons on the default grid, including on additional low- and high-redshift positions pooled. On this smaller set one of the six coarser grids includes zero for the local effect. Amplitudes below are in $10^{-9}$ in Compton y.

![Paired levels and changes on the parent set, tests on different redshifts, effects by cap and sensitivity of the joint lower limit in the added slices](../figures/lrg_parent.png)

[Vector](../figures/lrg_parent.pdf) · [Plot](../src/actx/lrg_parent_figures.py) 4d87119. In a and c the bars span 1.96 paired geographic deletion errors. In b the 95% intervals are simultaneous over all six predictions, with lower endpoints for the two smaller-sample measurements shown across grids in d.

## Why change the design?

The [initial result](radio_completeness.md) came from a study of neighbours and radio selection. It required another observed LRG somewhere between 4′ and 7′ and imposed common coverage with ELGs. It fixed the relative weight of each sky and depth group. Here every usable galaxy starts with equal mass, across the whole footprint. No neighbour selection and no ELG cut. Repeat at survey randoms, with a distinct total normalization, and subtract the two means. Use the first LRG random catalogue per cap, previously used to define the [microwave reference](radio_veto_method.md). The central sample and the data products have extensive overlap with prior analyses. Tests on the newly added redshifts ask how well the signs transfer to other objects with the same survey processing.

Use positive-weight [DESI DR1](https://data.desi.lbl.gov/public/dr1/survey/catalogs/dr1/LSS/iron/LSScats/v1.5/) clustering rows at $0.4<z<1.1$, $-34.5^\circ\le\delta<23^\circ$ and $|b|>20^\circ$. Require [ACT–Planck DR6.02](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) footprint clearance through 16′, source and inpaint clearance through 3.7′ and separation greater than 10′ from every [ACT DR6 cluster](https://arxiv.org/abs/2507.21459). Use equal-area compensated aperture photometry at 2.1′. No radio veto for the primary measurement. A separate selection excludes NVSS entries within 126″.

For the local weight compute $u_i=C_i/\bar C_h$ inside each sample and population. Condition on cap, 6° cell, exact NTILE, exact FRAC_TLOBS_TILES and $\lfloor 10z\rfloor$. For the global catalogue weight take WEIGHT directly, with a single denominator per population across both caps. Omit FKP factors. The [catalogue construction](https://arxiv.org/html/2405.16593v2) assigns redshifts and associated weights to randoms using sampled data. With $F_i$ the aperture, $G$ galaxies and $R$ randoms, the measurement is

$$
M(w)=\frac{\sum_G w_i F_i}{\sum_G w_i} - \frac{\sum_R w_i F_i}{\sum_R w_i}.
$$

A change is $M(w)-M(1)$. Recompute every denominator in each resample. For the primary uncertainty analysis draw 112 middle-RA and 134 outer-RA spatial cells with replacement within region, 19,999 times. Carry the same multiplicities across redshift slices and every field, weight and population. Keep cells with population-specific zeros. No draw on any grid lost support. [Counts](../results/lrg_parent_support.csv) · [Coverage](../results/lrg_parent_coverage.csv).

## Six signs and three denominators

|Redshift|LRGs|Randoms|Equal mean|Local C change, joint 95%|Catalogue change, joint 95%|
|---|---:|---:|---:|---:|---:|
|Full range|1,046,609|6,896,420|20.50 ± 1.70|10.32 [8.42, 12.22]|12.57 [10.44, 14.70]|
|Central 0.45 ≤ z < 1.05|974,241|6,412,967|20.51 ± 1.79|10.42 [8.47, 12.37]|12.79 [10.58, 14.99]|
|Both ends|72,368|483,453|20.32 ± 6.78|6.89 [0.54, 13.25]|9.56 [1.33, 17.79]|

[Tests](../results/lrg_parent_test.csv) · [Joint covariance](../results/lrg_parent_cov.csv) · [Levels, paired deletion errors and omission ranges](../results/lrg_parent_levels.csv). The critical value for the largest absolute standardized displacement is 2.413. Local and catalogue estimates for the pooled ends give adjusted p values 0.0294 and 0.0171. Shifting the 18° grid gives −0.17 to 13.96 for the first, adjusted p 0.0573. On every grid both full estimates have positive lower endpoints, at least 7.23 and 9.06 respectively. The full-range estimate includes the others and recomputes local means across their boundaries.

The two ends differ in precision and count. The 48,554 objects below 0.45 give local and catalogue changes 8.82 ± 3.50 and 11.28 ± 4.20. The 23,814 at or above 1.05 give 3.00 ± 4.10 and 6.20 ± 5.24. The evidence in the union does not establish each sign separately. The difference in local changes between ends and centre is −3.53 [−10.91, 3.85] in a separate family of eight [sensitivity checks](../results/lrg_parent_sensitivity.csv).

Pointwise [Fieller intervals](../results/lrg_parent_ratios.csv) for the full changes relative to the equal mean are 40.5% to 62.7% for local C and 49.6% to 76.4% for WEIGHT. For both ends, the local ratio interval is 7.9% to 110.1%. The low-redshift slice by itself has a denominator near the uncertainty boundary and allows a local change above 1,700% at the upper limit. Quoting this slice as a precise percentage would be misleading.

## What contributes

* **Mass redistribution.** Local weighting moves 12.44% of the probability at galaxies. The raw galaxy response is 10.77 ± 0.74 and the change at randoms is 0.45 ± 0.34. Among the galaxies 61,886 have C≥3. [Pair comparisons](radio_tail.md) involving them supply 9.46 ± 0.66, 87.8% [82.6%, 93.2%] of the direct change. The other term uses coefficients $-n_2/\sum_h C_i$ at C=1, $n_1/\sum_h C_i$ at C=2 and zero elsewhere, with counts and sums taken inside each h. This isolates the low pair even in the presence of larger C.
* **Definition of the weight.** Applying WEIGHT directly gives a change 2.25 [1.42, 3.07] above local C, while WEIGHT locally normalized differs from local C by −0.01 [−0.09, 0.06]. Direct C without local normalization gives 12.91 ± 0.97. Applying just WEIGHT/C globally gives 0.91 ± 0.31. No linear factorization into independent contributions is implied. Restoring the old neighbour condition in the central redshift range alone raises the change by about 0.09, small relative to the change in estimand from adding ELG matching and group weights.
* **Geography.** In the North and South Galactic Cap catalogues, local shifts are 5.42 ± 0.77 and 16.30 ± 1.26. Global WEIGHT shifts are 7.19 ± 0.92 and 18.92 ± 1.35. No single 6° omission on the joint sample gives a shift below 10.14 for local C or 12.35 for WEIGHT. Changing the population of cells can matter much more than losing one.
* **Clusters.** Allowing ACT clusters back in yields local and catalogue changes 18.17 ± 1.00 and 22.07 ± 1.13. The extra local effect is 7.85 [6.40, 9.31]. Adding 82,806 galaxies near known clusters changes the local normalizations, galaxy denominator and survey reference. This comparison alone cannot isolate the contribution of their gas.
* **Radio and microwave products.** Excluding NVSS components and recomputing local means gives 9.34 ± 0.86, a difference of −0.98 [−2.23, 0.26]. Without radio exclusion, the single and triple infrared constraints give local shifts 13.04 ± 0.91 and 8.73 ± 0.89. A tSZ-deprojected temperature field gives 34.60 ± 6.35 nK. The corresponding global WEIGHT results are 14.90 ± 1.02, 9.59 ± 1.01 and 28.84 ± 6.93 nK. The same instrumental and foreground caveats as in [the manuscript](completeness_paper.pdf) apply.

## Reproduction

For an independent calculation from the [cell totals](../results/lrg_parent_cells.csv), see the [measurement checks](measurement_check.md). No survey data are required for that calculation. The following instructions describe the original measurement from survey inputs.

Use the existing [project environment and live Windows monitors](../research/storage.md). Prerequisites are those of [Z131](radio_completeness.md#reproduction). Reuse cached A apertures at 1,044,926 LRGs, plus existing packed masks for the central random sample. Independently evaluate galaxy mask membership before reuse. Only the outer random redshifts need additional mask scans. The analysis of new weights and samples requires re-reading random apertures because previous sky-group summaries lost object-level membership. Retain four small per-cap summaries only.

~~~bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 256 -- bash scripts/reproduce.sh \
    lrg_parent_sums lrg_parent lrg_parent_figures
python -I -S -B scripts/guarded.py --reserve-mib 256 -- python -m actx.lrg_parent_sums --rebuild
~~~

[Audit](../results/lrg_parent_audit.csv) · [Earlier design](../results/lrg_parent_agreement.csv) · [Unit tests](../tests/test_lrg_parent_sums.py) · [Inference tests](../tests/test_lrg_parent.py). Recovering the original 392-group estimator on 968,105 A and 6,411,503 R gives 21.368117 and +9.482463 in report units. Independent native sums at 636 positions agree to better than $3.2\times10^{-13}$ in file units. Multiply tabulated fields by 1,000 to obtain report units, fractions by 100 for percentages. Every draw shares populations, redshifts, modes and both sides of the subtraction. The reported limits apply to the stated comparisons within this evolving investigation.
