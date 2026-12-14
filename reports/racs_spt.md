# The same two-epoch radio predictor selects earlier millimeter sources

14 December 2026 · Z86 · [External test fixed](../research/racs_spt_plan.md) at 72ef460 before catalog retrieval · [SPT version check](../research/spt_inputs.md) · [ACT test](racs_epochs.md)

**A pair of ASKAP measurements at 887.5 MHz carries information about millimeter detections made years earlier.** For a 0.10 increase in the absolute difference of locally calibrated log fluxes, the adjusted incidence of a South Pole Telescope synchrotron source rises by **22.32 [12.55, 32.10] percentage points** at 40–300 mJy and **9.04 [5.29, 12.80]** at 20–40 mJy. Both tests pass the specified criterion. The differences point in the same direction for sources that brightened and faded.

This rules out an explanation confined to the construction of a single ACT mask. It also shows that simultaneous brightening in the two observing bands is unnecessary for the association. The observations are consistent with a persistent difference between source populations. **An association with compact sources would also arise if propagation caused the observed radio variability.** We cannot tell intrinsic variability, scintillation and source-dependent measurement effects apart with these data.

![SPT synchrotron detections, classification alternatives, joint ACT and SPT probability slopes, and overlap of matched positions](../figures/racs_spt.png)

Panel a gives descriptive bins and binomial score intervals as in [Z85](racs_epochs.md). P in b is the published probability column. The bright and faint colors also apply in c. The horizontal intervals in b are seven-grid envelopes, those in c use 6° deletions. Panel d shows counts on joint support. [PDF](../figures/racs_spt.pdf)

## The external test

[Everett et al.](https://arxiv.org/abs/2003.03431) cataloged emissive sources in the SPT-SZ survey at 95, 150 and 220 GHz. The [public catalog](https://lambda.gsfc.nasa.gov/product/spt/spt_everett2020_ps_catalog_info.html) contains 4,845 sources meeting a 4.5σ threshold in at least one band. Its [2008–2011 observations](https://heasarc.gsfc.nasa.gov/W3Browse/catalog/sptszspsc.html) preceded [RACS-low1](https://arxiv.org/abs/2109.00956) and [low2](https://doi.org/10.1017/pasa.2026.10225). This tests a new instrument and epoch, with substantial overlap in sky and objects.

Use the [two radio samples](racs_epochs.md), their isolation and brightness limits and the same radio-only local subtraction separately by code S and M. Keep the geometric mean of the two integrated fluxes F. Take the signed local difference D and clip to ±ln 1.5. Fit its absolute value per 0.10 controlling for its signed value, log F and squared log F. The cells are 18° RA × 5° Dec × flux bin × radio structure. Faint edges are 20, 25, 30, 35, 40 mJy. Use 40, 55, 80, 120, 180 and 300 for the brighter objects.

Select by an inset in the [nominal survey](https://arxiv.org/abs/1409.0850) where 305° ≤ RA or RA <100°, −55° ≤ Dec < −41° and |b| >20°. Require two or more eligible controls in the same region among four cardinal points at 24′. This rectangle approximates coverage and cannot ensure identical sensitivity, especially at field edges. Use any **published synchrotron** entry within 40″ as response and subtract the control fraction. No external catalog flags, ACT selection or ACT positions enter this test. Compute both fits before introducing ACT in the overlap analysis.

|Measurement|40–300 mJy|20–40 mJy|
|---|---:|---:|
|Radio positions|1,838|2,661|
|SPT synchrotron entries within 40″|221|138|
|Sum of control fractions|1.5|1.5|
|Excess per 0.10, pp|22.32 ± 2.97|9.04 ± 1.35|
|Brighter second epoch arm|20.42 ± 3.40|9.99 ± 2.20|
|Fainter second epoch arm|24.22 ± 3.75|8.09 ± 1.06|
|Control-only slope|0.07 ± 0.08|0.05 ± 0.06|
|Published dust type|0.41 ± 0.32|−0.14 ± 0.10|
|All types|22.31 ± 2.97|8.89 ± 1.35|
|Use numeric P < 0.5|22.53 ± 2.94|8.60 ± 1.23|
|Published type, S/N ≥6 in at least one band|21.91 ± 2.72|5.92 ± 1.06|

Errors use the 27 occupied 6° regions. The primary envelopes use seven grids down to seven occupied regions and both tails at 0.0125. Deleting whole low2 fields gives 2.39 and 1.40 pp errors. The intervals condition on the radio calibration. Probabilities summarize selection at each position. Different SPT sources within a search radius can make both type indicators true.

[Sample and independent sky check](../src/actx/racs_spt_sample.py) · [Fits](../src/actx/racs_spt.py) · [Counts](../results/racs_spt_counts.csv) · [All tests](../results/racs_spt_main.csv) · [Deletions](../results/racs_spt_delete.csv) · [Regions](../results/racs_spt_grid.csv) · [Bins](../results/racs_spt_bins.csv)

## Limits and attempts to break the result

- Astropy finds the same nearest SPT identity on 54 independent full-list scans with maximum discrepancy below 10⁻⁹ arcsec. Across all positions the KD-tree distances agree with tangent-vector magnitudes. Restricting matches to 20″ gives 21.87 and 8.74 points. Enlarging to 60″ gives 22.25 and 9.03. Extra survey margins give 23.00 and 9.74. Controlling for fitted shapes, separation, local noise and position in the low2 field gives 22.24 and 9.11.
- A [114-entry discrepancy](../research/spt_inputs.md) between the release's classification and its probability column persists in both original and HEASARC files. Replacing the class by the numeric criterion loses three radio positions in each band. Both outcomes retain support. A restriction to P <0.1 gives 21.89 and 6.47. Few bright or faint objects match published dust sources (six and four). The weak dust result has little power.
- Test the overlap with ACT using identical eligible controls. At the 1,838 common bright positions, 214 match both surveys, seven SPT alone and 94 ACT alone. Of 2,659 common faint positions, the corresponding counts are 127, 11 and 85. In these two groups the slopes for matching both are 22.25 ± 2.92 and 8.54 ± 1.28 points. The ACT minus SPT differences are +1.12 ± 0.86 and +2.35 ± 1.03. The common objects account for most of the apparent agreement. **Do not combine these measurements as independent sky tests.**
- Among positions with no 40″ SPT synchrotron match the ACT point estimates are still positive at 4.84 ± 2.45 and 4.05 ± 1.20 points. With no ACT match the SPT estimates are 0.26 ± 0.53 and 0.73 ± 0.40. Those subsets condition on detections and can be severely biased. In particular, an absent entry does not mean zero flux. [Common support counts](../results/racs_spt_overlap.csv)

## Reproduction

Use [guarded act-research](../research/storage.md) with the existing [low1](../research/racs_inputs.md), [low2](../research/racs_second.md), [SPT](../research/spt_inputs.md) and [ACT](exclusion_method.md) inputs.

~~~bash
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh \
  racs_second racs_epochs_data racs_epochs_rebuild racs_epochs racs_epochs_checks \
  spt_inputs spt_release racs_spt racs_epochs_figures
~~~

Through 2422d47 the nine stages gave an exact in-memory rebuild of the ACT support flags and 26 matching table and figure hashes. The suite passed 1,353 tests. [Estimator checks](../tests/test_racs_epochs.py) · [Local calibration](../tests/test_racs_epochs_radio.py) · [SPT tests](../tests/test_racs_spt.py) · [Figures](../src/actx/racs_epochs_figures.py).

One diagnostic output used the same names for counts and interval endpoints. A separate first SPT invocation had an unqualified coordinate class and stopped before fitting. Both were corrected before saving their inference tables. A Z85 flow table overwrote its own S or M label with the count. The corrected flow at 0c70e3d retains both fields and all eleven inference tables from the two affected stages reproduced exactly.
