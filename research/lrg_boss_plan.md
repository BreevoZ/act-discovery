# Z151 · Does the sign transfer to a different spectroscopic selection?

15 December 2026. The positive [DESI result](../reports/lrg_parent.md) and the projected cluster terms are known. Test the sign of the direct galaxy contribution on a second optical catalogue and a different fibre-assignment scheme. Earlier work used CMASS, including [apertures](../reports/velocity_square.md) on this same microwave sky. The planned comparison is the response to varying the **close-pair weight** on fixed BOSS sightlines. It does not reserve independent maps or an untouched survey. No claim about the magnitude of the response, the pressure at missing targets or the causal effect of fibre collisions.

## Inputs and scale

Use both SDSS-III BOSS DR12v5 CMASS catalogues already in the [manifest](../data/sources.json). Require $0.43<z<0.70$ and positive imaging and total non-FKP weights. Check the optical counts and summed weights against [the earlier sample](../results/conditional_sources.csv). For a close pair that lacks a second fibre, `WEIGHT_CP` can assign the missing target's weight to a nearby target of the same class. See [Reid et al. 2016, sections 4 and 6](https://arxiv.org/abs/1509.06529). Its meaning differs from DESI's completeness weight. In particular the BOSS single-tile collision scale is 62 arcsec.

Use the identical DR6.02 native 2.1′ disk minus annulus as in Z143. Require $-34.5^\circ\le\delta<23^\circ$, $|b|>20^\circ$, 16′ footprint and 3.7′ source and inpainting clearance, more than 10′ from all ACT DR6 catalogue centres. For a local comparison use two pointings at exactly 12′ separation from the original, one on either side in right ascension at fixed declination. Apply the same cuts to all three positions and keep complete triplets for this comparison. The symmetric offsets test variation on larger angular scales. They may themselves carry correlated signal.

For each population normalize $C=$ `WEIGHT_CP` to unit mean within cap × 6° sky cell × sector (`ISECT`) × $\lfloor10z\rfloor$. Refit the normalizations whenever the selection changes. A singleton receives unit weight. Measure the difference from equal weighting $L(F)=\sum_i(u_i-1)F_i/N$, with $u_i=C_i/\bar C_h$. Compare this to the direct galaxy term in Z143. There is no survey-random subtraction here. The control uses the same $u_i$ at every pointing in a triplet.

## Predictions and tests

Compute the following four changes together on the standard $y$ map.

1. All accepted CMASS centres.
2. Centres more than **2 arcsec** from every entry in both DESI DR1 LRG clustering catalogues, including objects outside the ACT selection.
3. The average of the two displaced measurements on complete triplets with the same 2 arcsec exclusion at the original centre.
4. On these triplets, the centre minus the displaced average, measured and normalized as one sample.

Predict positive effects in 1, 2 and 4. Require all three lower limits above zero for the joint prediction to pass. Include the control 3 in the same simultaneous two-sided 95% family. If it also excludes zero, discuss correlated structure or residual angular selection explicitly. An inconclusive result there cannot demonstrate equivalence.

Use 19,999 paired whole-cell bootstrap replicates (seed 1516205) within the two right ascension regions of Z143. Use the same maximum absolute standardized displacement construction and report the primary 6° grid and all six coarser or shifted grids. Preserve the same pointings, competing weight systems and denominators within a draw. Report missing denominators and decline a grid with more than 1% missing. Show one-cell deletion ranges on the primary grid.

## Checks outside the prediction family

Report cap results, the 2 arcsec excluded fraction and the strength of weight redistribution. As a stricter geometry check, also give the central change after requiring a separation exceeding **7 arcmin** to every DESI LRG entry. This exceeds twice the aperture's outer radius even allowing for half a native pixel diagonal. It changes the sample and can select very underdense sky. Apply no significance claim to this check. Distinguish distinct target positions, disjoint aperture pixels and genuinely independent observations.

Show diagnostic changes after clipping C at two, omitting sector from the local normalization, using the combined non-FKP weight $W=\mathtt{WEIGHT\_SYSTOT}(C+\mathtt{WEIGHT\_NOZ}-1)$ and removing the close-pair increment from W. Include the three alternative microwave maps as controls. These are exploratory, with no promotion to primary status.

Test constant offsets, pair geometry across longitude wrap, coincident centres, stratum preservation, signed linear combinations and resampled denominators. Cross-check masks and native apertures against direct pixel enumeration, and rebuild the cell sums from the existing survey inputs. Use [the disk guard](storage.md), avoid per-object exports and make no new downloads.
