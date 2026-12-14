# Comparing lost area and source coincidences at the same galaxies

Z58 · [Result](companion_mask.md) · [Protocol before evaluation](../research/companion_mask_plan.md) · [Input hashes](../data/checksums.json) and [radio provenance](../research/radio_inputs.md)

## Parent catalog and outcomes

[Read](../src/actx/companion_mask_data.py) 2,138,627 distinct positive-weight LRG spectra from the two [DESI DR1 clustering catalogs](https://data.desi.lbl.gov/public/dr1/survey/catalogs/dr1/LSS/iron/LSScats/v1.5/), using 0.4 < z < 1.1. Anchor galaxies require 0.45 ≤ z < 1.05, Dec ≥ −34.5°, |Galactic latitude| > 20° and the entire 16′ disk of ACT footprint pixels above 0.99. Dec < 23° is a redundant bounding cut from the map edge. Check the caps at native pixel centers with [periodic row counts](periodic_caps.md). Of 1,184,599 anchors, 7,010 have no observed neighbor at 4′ ≤ θ < 7′. The [remaining](../results/companion_mask_flow.csv) 485,912 near, 249,229 intermediate and 442,448 projected galaxies have a minimum

    v = 299792.458 km/s × |ln(1 + z_neighbor) − ln(1 + z_anchor)|

≤ 1,500, between 1,500 and 5,000, and ≥ 5,000 km/s respectively. Use the entire parent catalog to find angular and redshift neighbors, excluding self by file position. Record both minima, resolving any exact ties by row number. An observed close companion need not be the closest on the sky.

[Measure](../src/actx/companion_mask_outcomes.py) central and offset outcomes before fitting. For the S or I loss use nearest grid index in each coordinate or any native pixel center within 3.7′, including the boundary. For the two associations use an inclusive radius on great circles. All mandatory S sites from the [private-pixel construction](exclusion_method.md) are eligible, including merged components and overlaps with I. Associate at (+0.5 column, +0.5 row) on the S grid. Use all [NVSS](https://heasarc.gsfc.nasa.gov/W3Browse/radio-catalog/nvss.html) entries. Store the nearest distance within 60″ rounded **up** to milliarcseconds, so a ≤ test at any integer arcsecond is preserved. Set missing distances to 65,535. Every S-site association inside 60″ must fail the S central veto. All central failures must also fail the aperture test. These checks include the eight bearings at 12′ radius starting west and increasing through north. See [raw counts](../results/companion_mask_outcomes.csv) and [on, offset and overlap terms](../results/companion_mask_terms.csv).

## Comparison and uncertainty

[Match](../src/actx/companion_mask.py) within a 6° latitude strip and approximately equal longitudinal width on the sky. Use floor(20z), exact projected count, minimum angle ≥ 5.5′, PHOTSYS, and NTILE ≥ 3. Only the southern imaging system occurs in this footprint, including regions in the northern Galactic cap. Each row belongs to one of the two main classes or is left out. For each stratum with positive mass a and b in the two arms, apply

    h = a b / (a + b)
    row coefficient = h × row weight / mass in that arm
    contrast = sum of near contributions less sum of projected contributions, divided by sum(h)

Unit weights in the primary test. [51,944 strata](../results/companion_mask_support.csv) contribute, 37,975 lack overlap. The inverse squared normalized weights give effective counts 350,387 and 319,591 before geographic correlation. Within-arm-weighted means agree exactly up to rounding for the discrete matching variables. The average annular count in each arm is 9.37. The two mean redshifts differ by 0.000011. Residual differences include 0.037 more observed LRGs within the innermost arcminute in the near arm.

Use the same denominators and matched rows for all four comparisons. [Regional totals](../results/companion_mask_blocks.csv) suffice to delete or resample entire strata in 240 geographic blocks. Renormalize on every deletion. The standard error is the population standard deviation of leave-one estimates times the square root of the number of blocks minus one, i.e. √(B−1) times that deviation. Use 19,999 multinomial resamples of B blocks with replacement. For the sign test, flip the whole vector of differences of weighted sums per region with probability 1/2. Use ≥ in absolute value, p = (1 + exceedances) / 100,000, then Holm over four. [Shared routines and seeds](../src/actx/registration_stats.py) implement these steps. Sign symmetry is a working assumption about regional differences under the null. The sky locations and environment labels were never randomized.

## Stress tests

[Variations](../src/actx/companion_mask_checks.py) are exploratory. Separate two operations. First, [rematch](../results/companion_mask_check.csv) on other grids or with changed conditioning, altering the estimand. Second, keep every match fixed, assign entire 6° cells by their centers to [larger blocks](../results/companion_mask_coarse.csv) and recompute uncertainty. At 24° with a half-cell shift there are only 29 groups. Both resampling and sign calculations can be sensitive to dependence across cell boundaries.

* The survey check uses DESI WEIGHT without FKP for individual galaxies. It cannot generally undo [neighbor-level incompleteness](https://arxiv.org/html/2411.12025v1). Finer depth bins use NTILE capped at 4, then add FRAC_TLOBS_TILES ≥ 0.9. Fine angular matching splits the 3′ range into twelve bins. The joint check uses redshift bins of 0.025, finer depth and observed fraction, the first 1′ count, and the inner 4′ count in pairs up to 10.
* The disjoint sample greedily retains an anchor and its minimum-v neighbor only if both have yet to be used, in fixed pseudo-random order before matching. Other neighbors may remain shared. [Reuse counts](../results/companion_mask_reuse.csv) include 5,062 distinct chosen companions used by anchors from more than one block. No nearest S or NVSS component inside the primary radii occurs as a central match in different blocks.
* [Subsamples](../results/companion_mask_split.csv) repeat the matching separately. One and several compare exactly one or at least two close companions to projected anchors. Interior exclusions refer to observed galaxies and are especially sensitive to fiber assignment. [Profiles](../results/companion_mask_radial.csv) bin the nearest match in 5″ increments. [Components](../results/companion_mask_components.csv) partition S by the nearest required center, even where several sites could qualify. Merged here means more than one allowed site in a connected component under the disk model. A and B use the [integer classes](radio.md).

## Reproduction

[Check Windows storage](../research/storage.md) and the two live readers first. Use the existing environment, public catalogs, ACT masks, [exclusion reconstruction](exclusion_method.md) and local radio table. From the project root on this system, with those prerequisites in place, run

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 256 -- bash scripts/reproduce.sh \
  companion_mask_data companion_mask_outcomes companion_mask companion_mask_checks \
  companion_mask_audit companion_mask_figures
python -I -S -B scripts/guarded.py --reserve-mib 256 -- bash scripts/reproduce.sh companion_mask_rebuild
```

The [independent audit](../src/actx/companion_mask_audit.py) draws a mixture enriched in matches and seam positions. It checks 542 [galaxy environments](../results/companion_mask_audit.csv) and all 4,878 positions by WCSLIB pixel enumeration, separate offset calculations and declination-strip searches. All decisions and rounded distances agree. The rebuild compares all four compact summaries to fresh arrays by field and digest, one at a time in memory. Synthetic tests cover [selection](../tests/test_companion_mask_data.py), [outcomes](../tests/test_companion_mask_outcomes.py), [weights and errors](../tests/test_companion_mask.py) and [grouping](../tests/test_companion_mask_checks.py).
