# A third radio survey locates the repeating flux and position pattern

14 December 2026 · [Z80 plan](../research/racs_plan.md) at 98014d4 before individual RACS data · [Acquisition and hashes](../research/racs_inputs.md) · [Z81 transfer outside the fitted regions](racs_transfer.md)

**Two disjoint sky regions show lower SUMSS flux and a westward SUMSS displacement relative to RACS at high values of the signed pointing pattern.** Across the central 80% of the geometric variable, the flux ratio falls by **5.6%** and **3.0%**. The respective position differences are about 0.37″ and 0.36″. Both effects survive all six-test intervals. The estimates for NVSS relative to RACS are much smaller but their intervals miss the prespecified equivalence bounds.

This comparison localizes an observed survey dependence. Shared calibration inputs and a lack of repeated individual field images preclude attributing the full bias to one instrument or proposing an absolute correction. No fluxes, positions or ACT results have been changed.

## Motivation and selection

At fixed 1.4 GHz flux, [observed spectral labels strongly predict ACT mask survival](radio_spectrum.md). The same labels vary with [distance and phase relative to SUMSS pointings](radio_pointing.md). A signed geometric prediction from an exploratory scan [replicated on fainter sources](radio_parity.md). Even without matching objects, [relative survey counts](radio_mirror.md) changed in the predicted direction. Those results alone could not isolate which radio measurement carries the change.

Use the 887.5 MHz [RACS-low DR1 Stokes I catalog from CSIRO](https://doi.org/10.25919/8zyw-5w85) as a third observation. ASKAP used a different telescope, field layout and epoch. [Hale et al.](https://arxiv.org/abs/2109.00956) compared these measurements to existing surveys. [McConnell et al.](https://doi.org/10.1017/pasa.2020.41) used aggregate RACS/SUMSS and RACS/NVSS ratios as a function of position in the ASKAP field to improve the beam correction. This partly couples the calibrations. Our test is at a specified phase of the older survey's grid in sky coordinates.

1. In the [Gaussian component extract](../research/racs_inputs.md), select integrated RACS flux 40 to <300 mJy, |b| > 20°, a single fitted Gaussian and no other extracted component within 90″. The available list includes only components of at least 8 mJy. The reference coordinates and flux determine the sky region and bin.
2. Match separately to each [full partner catalog](../research/radio_inputs.md). Require mutual nearest neighbors on the sphere within 10″ and isolation >90″ in that partner's own list. The reverse match includes all reference entries in the extract, even those outside the bright selection. Require positive measured partner flux, without a further brightness or size cut. No ACT data enter any fit below.
3. A total of 6,461 RACS anchors pass the reference cuts in the overlap and 3,712 farther south. Of these, 6,410 and 3,679 pass with SUMSS. NVSS gives 6,281 in the same overlap. A [flow table](../results/racs_flow.csv) retains each step. Only 6,651 of 13,564 bright high-latitude overlap anchors meet the single-Gaussian condition. This selects a specific population.

## Observation-fixed geometry

Take $D(t)$ as squared angular distance in deg² from the reference position to the nearest [SUMSS design pointing](https://arxiv.org/pdf/astro-ph/9812083#page=15) after adding $3.75^\circ t$ to every design RA. $Q=[D(1/4)-D(-1/4)]/2$ changes sign on reflection about each lattice meridian. $D(0)$ is even. Alternating pointing rows reverse the local pattern. No geometry, sign or phase was tuned on RACS. Use the actual RACS position for both regressors.

Fit the natural log of the partner-to-RACS integrated flux ratio, and the westward partner displacement from RACS in arcseconds, on Q. Control for $D(0)$, linear and quadratic log RACS flux and intercepts for 18° RA × 0.5° declination cells. Refit all terms in each regional deletion. ± values use 6° blocks. Intervals take the full envelope over those blocks, and widths of 12°, 18° and 24° with and without a half-block shift. Within each partition use two-sided Student intervals with degrees of freedom equal to the occupied region count minus one and a six-comparison Bonferroni adjustment.

|Reference declination|Partner|Log flux slope|Interval|West slope in arcsec|Interval|
|---|---|---:|---:|---:|---:|
|−40° to −30°, S1|SUMSS|−0.0551 ± 0.0040|[−0.0697, −0.0405]|+0.349 ± 0.057|[+0.152, +0.545]|
|−48° to −40°, S2|SUMSS|−0.0308 ± 0.0051|[−0.0505, −0.0112]|+0.363 ± 0.068|[+0.132, +0.595]|
|−40° to −30°, N|NVSS|−0.0035 ± 0.0071|[−0.0320, +0.0250]|−0.033 ± 0.031|[−0.152, +0.086]|

Slopes per deg² of Q, declination upper bounds excluded. RACS and partner components can differ in spectrum and morphology. These are variations in measured ratios conditional on selection. For example, S1 has 10th and 90th Q percentiles of −0.524 and +0.523. Exponentiating the corresponding fitted change gives −5.61% [−7.04%, −4.15%]. In S2 it gives −2.97% [−4.82%, −1.09%]. Uncertainty in the empirical percentiles is not included.

The N equivalence requirements were intervals entirely within ±0.020 in log flux and ±0.15″ west per deg². Both fail, even though the west interval misses by only 0.002″. The northern displacements of the partners on the sky have slopes +0.104 ± 0.089, +0.107 ± 0.075 and −0.051 ± 0.043 arcsec per deg² for S1, S2 and N respectively. These were secondary.

![Survey and reference flux and astrometry compared across five preselected sets](../figures/racs_compare.png)

Panels a and b use deciles after removing nuisance terms from both axes, with a 6° error conditional on the fitted residuals. Fits use individual components. Panels c and d include [the later S3 and N2 checks](racs_transfer.md) under their separate four-test family. Gray bands show equivalence bounds for NVSS. [Vector figure](../figures/racs_compare.pdf).

## Attempts to remove the signal

- **Three-catalog comparison.** At the 6,240 common reference positions, the SUMSS and NVSS log flux slopes are −0.05479 and −0.00266. Their difference, using the same sky deletions, is −0.05213 ± 0.00665. The west difference is +0.3816 ± 0.0655″ per deg². Measuring it directly from NVSS to SUMSS gives the same slope to the precision shown. Subtraction in a common tangent plane is exact. The very small bearing change in the direct comparison is checked separately. The log ratio of the two partner fluxes cancels the RACS flux exactly. Reference flux cuts and nuisance adjustment still use RACS.
- **Size convention.** Replacing the SUMSS integrated value by the numerical peak in mJy/beam gives −0.05276 in S1 and −0.03151 in S2. The term from log total/peak alone is −0.00237 and +0.00066. Thus changes in the total/peak convention alone cannot reproduce the signed flux response. A peak ratio mixing units is only a diagnostic.
- **Position and survey geometry.** Matching within 3″ gives −0.0561 and −0.0332. With a 28″ upper cut on both fitted RACS axes and a compact partner they are −0.0543 and −0.0318. Including fits with more than one Gaussian gives −0.0552 and −0.0327, retaining the isolation cut. Within ASKAP tile by declination cells the coefficients are −0.0563 and −0.0309. Within SUMSS images they are −0.0578 and −0.0277.
- **Where can this fail?** Both RA halves show the two expected signs. Removing an individual pointing row yields −0.058 to −0.051 in S1 and −0.033 to −0.030 in S2. The single S2 sliver with 20 objects lacks a separate row estimate. S2 has only 212 objects at positive Galactic latitude. Its west estimate there is +0.095 ± 0.272″ per deg². The whole result cannot be described as precise in each hemisphere.

The joint behavior of flux, position and counts strengthens the case for a geometry-linked effect involving SUMSS. In particular it would be difficult for a scalar spectral difference alone to explain the astrometric pattern. The results still allow fitting or selection effects, incompletely modeled neighboring components, calibration transfer into RACS or other overlapping survey patterns.

[Join and checks](../src/actx/racs_data.py) · [Selection](../src/actx/racs_sample.py) · [Estimation](../src/actx/racs_compare.py) · [All slopes](../results/racs_compare_main.csv) · [Support](../results/racs_compare_support.csv) · [Grids](../results/racs_compare_grid.csv) · [Deletions](../results/racs_compare_delete.csv) · [Per row and degree](../results/racs_compare_rows.csv) · [Plot data](../results/racs_compare_bins.csv) · [Reproduction](racs_transfer.md#reproduction)
