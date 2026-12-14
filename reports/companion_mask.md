# Close-redshift companions predict radio coincidences more clearly than ACT mask loss

14 December 2026 · Z58 · [Protocol](../research/companion_mask_plan.md) at `eb119fe` · [Estimation, audit and replication](companion_mask_method.md)

**Among observed DESI luminous red galaxies with the same projected companion count, the sample with a neighbor close in redshift has about 55 additional NVSS positional associations per 10,000 galaxies.** On the same sample we find little evidence that ACT source masks remove more central pixels or compromise more apertures. There is a hint of extra coincidences with the centers of ACT subtraction disks. It weakens when adjacent sky regions can fluctuate together.

The [clustering of radio-bright LRGs](https://arxiv.org/abs/0810.1050) is well established. Our specific question concerns the relation of the spectroscopic environment to **the actual veto** in the [ACT DR6.02 NILC maps](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html), tested alongside local positional associations with the same conditioning. More radio coincidences need not produce an appreciable difference in the area removed by masking. The joint comparison and its use of geometry recovered from the public ACT masks are the motivation here. We have not established priority.

## One observation per galaxy

Select [DESI DR1 LRGs](https://arxiv.org/html/2405.16593v2) with 0.45 ≤ z < 1.05 and a well-covered sky patch. Start before any source rejection. Around each galaxy count all observed LRGs with 0.4 < z < 1.1 at separations of 4′ to 7′. Require at least one. The **near** sample has a neighbor with absolute log-redshift velocity difference ≤ 1,500 km/s. In the **projected** sample all the differences are ≥ 5,000 km/s. These are environment indicators on the sky and in redshift space. They cannot establish that an individual galaxy pair is bound.

The two samples have very different [angular neighborhoods](../results/companion_mask_optical.csv), averaging 11.65 and 7.46 other galaxies in the annulus. The raw gap in aperture losses favors higher loss around near galaxies by 38 per 10,000. Require the same annular count, redshift bin, angular proximity bin, imaging system, depth class and 6° sky cell, and average within-stratum differences with overlap weights. This keeps 444,621 near and 394,086 projected galaxies, counting each at most once as an anchor. The [balance table](../results/companion_mask_balance.csv) shows which differences remain.

## Four planned comparisons

All entries except p are per 10,000 galaxies. The [uncertainties](../results/companion_mask_test.csv) are pointwise spatial bootstrap intervals. The last column adjusts two-sided regional sign tests over these four comparisons.

|Observable|Near|Projected|Difference|95% interval|Holm p|
|---|---:|---:|---:|---:|---:|
|Central pixel lost|267.84|266.62|+1.22|−6.50 to +9.16|0.876|
|At least one lost pixel within 3.7′|1,112.30|1,119.33|−7.03|−24.41 to +10.25|0.876|
|Required subtraction center within 40″, less controls|6.84|3.98|+2.86|+0.62 to +5.16|0.046|
|NVSS within 20″, less controls|212.22|157.57|+54.65|+46.90 to +62.20|0.00004|

A lost pixel fails at least one of the subtraction (S) and inpainting (I) masks. The last two rows measure a binary match less the mean at eight positions 12′ away. The two kinds of outcome have different meanings. The native exclusion mask covers large unrelated areas. The [required S centers](exclusion_method.md) trace sites inferred under a particular disk model. For positional comparisons only, use the [empirical half-pixel correction](astrometry.md). The [NVSS](https://heasarc.gsfc.nasa.gov/W3Browse/radio-catalog/nvss.html) result reaches the simulation floor in 99,999 sign draws. Its p-value gives the resolution of that test.

![Matched and raw differences, radio overlap, regional sensitivity and selected radio checks](../figures/companion_mask.png)

**Figure.** In a, diamonds show the two unmatched samples and circles the common-support estimates with pointwise 95% bootstrap intervals. Superscript 1 marks the locally subtracted outcomes. In b, the first subdivision refers to any NVSS component within 20″ at the same position. The second uses the geometry of the S component. In c, stars shift the coarser grid by half a cell. In d, superscript 2 restricts the chosen galaxy pairs to disjoint vertices before matching. This does not enforce unique radio identifications. Panels b and d use ±1.96 spatial deletion errors. [PDF](../figures/companion_mask.pdf).

## Where the interpretation fails or survives

* **The ACT center association is fragile.** [Larger spatial groups](../results/companion_mask_coarse.csv) preserve every primary match and leave the estimate unchanged. All six alternative Holm values are above 0.05, from 0.077 to 0.373. The 99% primary interval also includes zero. The [decomposition](../results/companion_mask_components.csv) attributes +2.54 ± 0.77 of the +2.86 per 10,000 to joint S and NVSS coincidences and +0.32 ± 0.89 to the rest. This split was examined after the primary comparisons. Its parts share data, and the two catalogs can identify the same astronomical source.
* **Radio excess survives geographic changes and restrictions on pair reuse.** The [northern and southern Galactic caps](../results/companion_mask_split.csv) give +59.7 ± 5.2 and +48.1 ± 6.0 per 10,000. The deletion error rises at most to 4.90 in the coarser grids. In a [random greedy set of disjoint pairs](../results/companion_mask_check.csv) the gap is +50.4 ± 5.5. Changing the near limit to 500 km/s gives +63.0 ± 4.5. Replacing near by the intermediate class between 1,500 and 5,000 gives +4.9 ± 4.6.
* **Crowding still matters.** The [first 5″](../results/companion_mask_radial.csv) alone contribute +25.4 ± 2.4 to the difference. A tail continues beyond the 20″ criterion. Matching the inner two 1′ counts as well as the primary criteria reduces the 20″ estimate to +43.1 ± 4.4. With no other observed LRG inside 2′ it is +33.7 ± 6.5. Requiring the entire inner 4′ to be empty leaves just 17,607 matched galaxies and an inconclusive +22.2 ± 22.6. Inner counts can remove part of the environment itself. These restrictions change the population.
* **Multiple matches limit host identification.** Among the matched galaxies, 20,049 central NVSS matches involve only [18,826 distinct components](../results/companion_mask_reuse.csv). A compact companion, a lobe or an unrelated source can contribute. Local subtraction retains correlated foregrounds and can subtract extended clustering. Spectroscopic incompleteness, halo mass, optical luminosity, stellar mass and the central or satellite mix remain alternative explanations. We have no basis here to infer an effect of encounters on black-hole activity.

The practical implication is limited to these observed galaxies and this weighting. A null in the binary mask metrics does not establish that the retained microwave maps are unbiased. The next checks should count unique radio counterparts, separate plausible hosts from crowded projections, and test whether restricting the ACT analysis to clean apertures changes the radio contrast.
