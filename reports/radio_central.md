# The aperture effect survives a ten-arcsecond radio exclusion

14 December 2026 · Z126 · [Protocol](../research/radio_central_plan.md) 0346f1b · [Sampling](../src/actx/radio_central_sums.py) c13c867 · [Estimation](../src/actx/radio_central.py) 202612e · [Figure](../src/actx/radio_central_figures.py) 8acb41a

**Just 1.48% of the galaxies have an NVSS entry within 10″.** Removing such centers at both galaxies and randoms changes the paired aperture contrast by −5.12 ± 0.37. Increasing the radio exclusion further gives another −3.71 ± 1.13. The two steps are distinguishable from zero under the primary analysis. Their difference is uncertain. The direction of that difference reverses on overlapping western sky after a second cluster exclusion. Values are in units of $10^{-9}$ in Compton y.

![Radio incidence, changes in the mean aperture contrast and comparison of two nested exclusions on three maps](../figures/radio_central.png)

[Vector figure](../figures/radio_central.pdf). All panels use logarithmic radio radius where applicable. Panels a, b and d use both populations outside 10′ of ACT clusters. In c the other series additionally restricts the area to western sky outside 10′ of catalogued X-ray systems. Panel b uses the difference in compensated means between microwave apertures 2.4′ and 1.2′. The raw responses in both populations reverse sign between 72″ and 126″ while their difference stays negative. Bars span 1.96 spatial errors. Curves connect correlated estimates at measured cuts.

## Holding the two populations fixed

Use the [groups and masks from Z121](radio_symmetric.md). For each of the two population means in a group, let $m(r)$ be the mean of $F_{2.4'}-F_{1.2'}$ after removing all positions with a [1.4 GHz NVSS](https://heasarc.gsfc.nasa.gov/W3Browse/radio-catalog/nvss.html) entry at distance ≤r arcsec. Let $m(*)$ use all eligible positions. With the same original galaxy mass for the group before cluster exclusion, average over groups and take galaxy minus survey random. Write $m$ for this paired operation too. Then the [aperture effect](radio_scales.md) splits exactly into
$$
P=C+H,\quad C=m(10)-m(*),\quad H=\tfrac12[m(72)+m(144)]-m(10).
$$
This order estimates how much of P remains when starting from the 10″-clean population. Changing the order would change the attribution. $D=C-H$ measures the difference in contributions without dividing by a noisy estimate of P.

|Region|Step|Estimate ± spatial error|95% block interval|Holm p|
|---|---|---:|---:|---:|
|ACT|C|−5.12 ± 0.37|−5.85 to −4.41|0.00006|
|ACT|H|−3.71 ± 1.13|−5.92 to −1.50|0.00420|
|ACT|D|−1.41 ± 1.11|−3.57 to +0.74|0.41136|
|West, ACT and X-ray|C|−5.33 ± 0.54|−6.40 to −4.29|0.00006|
|West, ACT and X-ray|H|−6.02 ± 1.60|−9.17 to −2.90|0.00128|
|West, ACT and X-ray|D|+0.69 ± 1.53|−2.26 to +3.70|0.65333|

[Block sums](../results/radio_central_blocks.csv) · [All tests](../results/radio_central_test.csv). Two-sided sign tests with 99,999 trials and Holm adjustment over these six hypotheses, 19,999 paired bootstrap draws over the union of cells with separate denominators. The 238 cells include all 112 western cells contributing to that comparison. Each side of the 10″ boundary is tested separately. The point estimates here are overlapping conditional analyses. Sign tests assume approximate cell independence and symmetry of the block numerators under the null.

In the six larger grids the adjusted p for C stays at or below 0.002. For H it reaches 0.05982 on the full area for 24° groupings with the half-width shift. In the west it reaches 0.01272. All pointwise bootstrap intervals for C and H end below zero. Restricting to the east with ACT exclusions only gives C = −4.92 ± 0.52 and H = −1.36 ± 1.65. The two steps do not have the same precision. Varying ACT clearance from 2.1′ to 20′ changes C across a short range, −5.16 to −5.06. Cut-dependent eligibility changes a few groups.

## How can so few galaxies matter?

For one population and group denote the removed fraction by p and the removed minus retained field contrast by d. The change in mean is exactly $-pd$. If p is zero take this product to be zero. With weights w summing to one, the average shift is $-\bar p\,d_{\rm hit}$, using $\bar p=\sum wp$ and $d_{\rm hit}=\sum wpd/\bar p$. This accounts for groups with no hits. The contrast weights of galaxies and survey randoms differ.

|Outside ACT clusters|Galaxies|Survey randoms|
|---|---:|---:|
|All eligible|968,161|6,411,958|
|Within 10″|14,285|7,329|
|Groups without a hit /394|13|27|
|Weighted percentage|1.475 ± 0.013|0.115 ± 0.002|
|Aperture contrast $d_{\rm hit}$|+376.5 ± 25.0|+374.4 ± 35.2|
|Change from 10″ removal|−5.56 ± 0.37|−0.43 ± 0.04|
|Change in $F_{2.1'}$ from 10″ removal|+4.52 ± 0.25|+0.36 ± 0.03|

[Support](../results/radio_central_support.csv) · [Cumulative cuts and conditional contrasts](../results/radio_central_trace.csv). Similar point estimates for the contrast per hit coexist with a large incidence ratio. This motivates testing whether nearby radio geometry predicts the paired difference on a separate portion of the sky. The radio sample can have different flux, morphology and environment distributions around galaxies. The two contrast estimates alone cannot show equivalence.

## Is a close angular association a galaxy identification?

The NVSS beam is 45″ across and positions have flux-dependent uncertainties. For an exploratory check, allow a hit in the 10″ cut on the galaxy side only if the radio component and galaxy are [reciprocal nearest neighbours](companion_retention.md), searching all 2,138,627 parent LRGs on the optical side. Retain the same random cut. The galaxy count removed falls from 14,285 to 13,888 and C becomes −4.96 ± 0.35. This asymmetric check retains possible blends, offsets and chance alignments. Excluding bright ACT sources before measurement changes the flux distribution substantially.

The two-scale separation is also product-dependent. C and H on the single-CIB map are −4.47 ± 0.43 and −1.96 ± 1.31. With both CIB derivatives also projected out, C reverses to +1.85 ± 0.19 while H is −1.48 ± 0.53. Their sum is small. The [angular responses](act_filter_band.md) differ greatly. These are not independent spectral measurements of radio flux. [All steps by product and cluster selection](../results/radio_central_parts.csv).

At 2.1′ aperture with a 126″ veto the residual +2.99 splits into +4.16 ± 0.25 and −1.17 ± 0.95. A 60″ veto at that same aperture gives +4.09 ± 0.58. The 60″ and aperture-matched rules have close counterparts in [Battaglia et al.](https://arxiv.org/abs/2607.08721) and [Moore et al.](https://arxiv.org/abs/2609.08939). Our sample, source masks, weights, reference means and exact filters differ. The calculation evaluates the reference for our selection.

## Reproduction

Run after [Z121](radio_symmetric.md#reproduction) and use [host disk protection](../research/storage.md). Recover just the 421,169 random positions within 72″ before the cluster and common group cuts. Check the entire set against the old difference of uncut and 72″-survivor sums in every cluster and depth group of every chunk. Counts match exactly. Maximum absolute discrepancy before normalization is $5.19\times10^{-11}$ or smaller. Independent sorted-declination scans check 960 positions with emphasis near each boundary, with maximum separation difference $1.66\times10^{-10}$ arcsec among hits. Independent WCS and mask checks at 640 sites differ by at most $2.28\times10^{-13}$ in the raw numerical units. Galaxy measurements reuse the stored upward-rounded milliarcsecond distances through 60″, then the existing 72″ hit mask. Every 6° block recovers the old P and 2.1′ numerators. [Audit table](../results/radio_central_audit.csv) · [Geometry tests](../tests/test_radio_central_sums.py) · [Estimator tests](../tests/test_radio_central.py).

~~~bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh \
    radio_central_sums radio_central radio_central_figures
python -I -S -B scripts/guarded.py --reserve-mib 192 -- python -m actx.radio_central_sums --rebuild
~~~

All eight result and figure files repeated with matching hashes. The reconstruction from the original maps and catalogues matched the stored summaries for every one of the 20 chunks. The repository suite passed 1,640 tests. Next [cross-region prediction](../research/radio_transport_plan.md).
