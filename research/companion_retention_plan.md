# Z59 · Which radio associations survive the ACT veto?

14 December 2026 after b533387. This is a follow-up to [Z58](../reports/companion_mask.md) on the same galaxies and positions. The NVSS distance and mask indicators, reuse counts, distributions of nearest distances, raw subgroup and joint matches are known. The mutual assignment, flux splits for these galaxies, clean-sample conditioning and proximity to ACT cluster centroids have yet to be evaluated. This is dependent follow-up evidence.

## Tighten the identification rule

Cross-identifying optical and radio galaxies is sensitive to the coarse resolution of NVSS and to multiple lobes. See [Best et al.](https://arxiv.org/abs/astro-ph/0506268) and [the 2SLAQ matching procedure](https://academic.oup.com/mnras/article/381/1/211/997849). The rule here estimates the incidence of nearby radio components. It cannot certify radio hosts. No FIRST cutouts or optical host fits are available in this analysis.

Use the [same selection and matching](companion_mask_plan.md) before excluding contaminated apertures. For each galaxy keep its nearest [NVSS](https://heasarc.gsfc.nasa.gov/W3Browse/radio-catalog/nvss.html) component within **10″** only if that galaxy is the nearest of the full 2,138,627 DESI DR1 LRGs to that component. Break exact ties deterministically. Verify the central assignments are injective, including before overlap matching. At each 12′ offset, insert a single hypothetical galaxy at that position and apply the same nearest-neighbor rule against the entire catalog. Each offset trial is separate. Subtract the eight-control average as in Z58. Call this signed score U. Foreground density around inserted points can differ from that around real galaxies. Keep on and control terms separately.

## Specify four comparisons before the new calculations

In each case report near less projected with the same regional methods, 99,999 two-sided sign draws and Holm over these four.

1. U on the full original matched sample.
2. **Change** in the near-minus-projected U contrast from keeping only clear 3.7′ apertures. Within each original matched stratum require at least one survivor per arm. Apply the **original** overlap mass to both all-galaxy and surviving-arm differences on those strata. Use a paired contrast of the two differences, clean less all. This isolates within-stratum selection at a common target distribution. Condition the local subtraction on actual anchor survival. Do not require clean displaced positions. Explore this asymmetry using the central term alone.
3. The same change with each match indicator multiplied by the lesser of its integrated 1.4 GHz flux and 100 mJy, before local subtraction. The cap limits extreme objects. A 1.4 GHz flux statistic cannot be extrapolated directly to ACT bands.
4. U after removing anchors within 10′ of **any** of the 10,040 ACT cluster positions, independent of redshift or flags, and rematching. Cluster lists have their own selection effects and miss lower masses. This test checks dependence on known cluster neighborhoods.

Check chance competition, 5″ and 20″, catalog flux and morphology, angular crowding and duplicate assignment. Partition the selection change into the removed and normalization terms. Compare native pixel, S, I and aperture cuts, alternative weighting and coarser geographic deletions. Measure the association with S centers as a diagnostic. Keep the weighted number and distribution of lost galaxies separate from the lost flux. Record all outcomes including nulls and reversals. More restrictive cuts change the sample and can condition on consequences of environment.

Reuse the three Z58 positional summaries, optical table, ACT catalog and [local NVSS table](radio_inputs.md). No additional acquisitions, duplicate sky maps or full pair tables. Verify [host monitoring](storage.md) at each stage.
