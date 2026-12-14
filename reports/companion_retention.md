# Which radio associations survive an ACT aperture cut?

14 December 2026 · Z59 · [Plan](../research/companion_retention_plan.md) at `f221820` · [Estimator and checks](companion_retention_method.md) · [Initial test](companion_mask.md)

**About 86% of central radio matches survive a clean ACT aperture cut in both galaxy samples. Their retained share of the 1.4 GHz flux is only 56% and 63%.** A small number of bright sources exert disproportionate influence. Enforcing unique optical assignments leaves a clear environmental difference in radio associations. The planned paired tests do not resolve a change in this difference under the aperture cut.

## A closer optical association

The [NVSS](https://heasarc.gsfc.nasa.gov/W3Browse/radio-catalog/nvss.html) catalog has a 45″ beam and positions with flux-dependent errors. In the [same DESI LRG sample](companion_mask_method.md) require a radio component within 10″ of the optical position. It and the galaxy must be each other's closest catalog neighbors against **all** eligible radio entries and 2,138,627 LRGs. This leaves [17,774 unique central components](../results/companion_retention_assign.csv) before matching on environment. Only 24 have a second radio component within 45″ of the galaxy. Extended lobes, blends and galaxies missing from the optical sample remain concerns. [Best et al.](https://arxiv.org/abs/astro-ph/0506268) and [the 2SLAQ analysis](https://academic.oup.com/mnras/article/381/1/211/997849) demonstrate the value of higher resolution and additional checks for identifying actual hosts.

Compare near galaxies, which have a close-redshift companion 4′–7′ away, to projected galaxies with no redshift neighbor inside the specified velocity gap in that annulus. Both have the same weighted distribution of projected count, nearest angular bin, redshift bin, survey depth class, imaging system and sky region. Subtract eight displaced controls from each central match, inserting the trial position into the optical catalog separately at each offset. Compare the same strata before and after rejecting apertures with any excluded ACT pixel center within 3.7′.

|Planned observable|Near|Projected|Gap|95% interval on gap|Holm p|
|---|---:|---:|---:|---:|---:|
|Net matches per 10,000 galaxies|160.92|123.40|+37.52|+31.70 to +43.34|0.00004|
|Change after the cut per 10,000|−6.10|−4.83|−1.28|−3.75 to +1.20|0.338|
|Change in capped flux per galaxy, μJy|−36.33|−28.82|−7.51|−18.06 to +3.14|0.338|
|Net matches per 10,000 outside 10′ of ACT clusters|157.73|122.38|+35.35|+29.17 to +41.46|0.00004|

[Primary results](../results/companion_retention_test.csv) give pointwise block bootstrap intervals and Holm adjustment within the four sign tests. The first and fourth are at the Monte Carlo floor. These are dependent follow-ups to Z58. The count and capped flux change tests compare the same [49,406 shared strata](../results/companion_retention_sample.csv) using the original masses. Cap each component at 100 mJy before averaging. Mean μJy per galaxy includes galaxies with no matched component. For the last row remove galaxies within 10′ of any of the 10,040 ACT cluster catalog entries and rematch. This checks for dependence on cataloged clusters. The catalog is incomplete, particularly for low halo masses.

![Reciprocal associations, retained fractions by observed flux, and leverage of the brightest sources](../figures/companion_retention.png)

Panel a shows net contrasts with alternative optical criteria. Disjoint retains a greedy subset of non-overlapping pairs. Inner match fixes the observed counts within 1′ and 1′–2′. Empty 2′ excludes galaxies with a neighbor inside 2′. Panels b–c show the survival of **central** matches without control subtraction, weighted at their initial values. Capped and full refer to weighting those matches by flux density. Bars in a–c are ±1.96 spatial deletion errors. In d, omit the indicated brightest radio components from the signed selection change, holding positions, masks, assignments and denominators fixed. [PDF](../figures/companion_retention.pdf)

## A small difference between populations can coexist with large flux losses

On the common support, the two samples start with [160.47 and 122.72](../results/companion_retention_selection.csv) net matches per 10,000. After the cut they have 154.37 and 117.90. Discarding galaxies alone decreases the gap by 5.01. Restoring unit total weight in each arm adds back 3.73. The same decomposition for capped flux is −14.35 plus 6.85 μJy per galaxy. The difference in match incidence remains apparent in the sample that actually enters a clean-aperture analysis.

|Quantity at the original center|Near retained|Projected retained|
|---|---:|---:|
|All eligible galaxies, weighted|89.39%|89.31%|
|Matched components, weighted|86.49%|86.34%|
|Component flux with 100 mJy cap|76.32%|76.77%|
|Component flux without cap|55.56%|63.28%|

These [survival fractions](../results/companion_retention_ratio.csv) use the same initial weights in numerator and denominator. They answer how much of the original total survives. They differ from comparing means per surviving galaxy. Under 5 mJy about 89% of matches survive, versus about 60% at 100–300 mJy in each class. At ≥300 mJy only [8 of 57 and 13 of 39](../results/companion_retention_bands.csv) survive in raw counts. Such a small bin does not support a firm conclusion about differential selection.

Without the cap, the estimated change in the near-minus-projected flux gap is −58.61 ± 26.58 μJy per galaxy. [One component](../results/companion_retention_largest.csv) at 4.075 Jy contributes −15.85 of this. Suppress the ten brightest components across both central and control matches and the [remaining change](../results/companion_retention_drop.csv) is −28.84. Suppress 100 and it is −7.20. The uncapped result was examined after seeing the primary tests.

## What does the comparison tell us about galaxies?

The optical environment selects galaxies with different rates of radio associations even [outside 20′ of known ACT clusters](../results/companion_retention_checks.csv), +32.6 ± 3.6 per 10,000. Requiring an isolated match without a second LRG within 45″ of the radio source or a second radio component within 45″ of the galaxy leaves [a difference](../results/companion_retention_definitions.csv) of +24.6 ± 2.8 per 10,000. Inside 10′ of an ACT cluster the estimate is larger but noisy. These samples can differ substantially in host luminosity, halo mass and satellite fraction. This analysis cannot identify an effect of galaxy interactions on radio activity.

The survival curve motivates direct microwave checks. The [millimeter spectra of radio sources](https://arxiv.org/abs/1310.8281) are diverse. Recent studies report [radio-associated changes in locally bright galaxy stacks](https://arxiv.org/html/2607.08721v1) and [selection effects for ACT and DESI DR1](https://arxiv.org/html/2609.08939v1). Flux removed at 1.4 GHz cannot be read as a corresponding level of contamination in a Compton-y map. Rejecting radio sources may also remove galaxies with more hot gas.
