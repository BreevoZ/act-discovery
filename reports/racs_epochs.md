# Two measurements at 887.5 MHz identify strong ACT mask selection

14 December 2026 · Z85 · [Primary design](../research/racs_epochs_plan.md) b06d006 · [Second structure group](../research/racs_epochs_structure_plan.md) 30b4ca6 · [Field checks](../research/racs_epochs_checks_plan.md) 01e89e4 · [Older SPT data](racs_spt.md)

**At comparable geometric mean brightness, sources with larger differences between two ASKAP measurements are much more likely to sit near an ACT source-mask center.** This holds for sources that became brighter and for those that became fainter. In the two main samples, the fitted excess rises by **20.6 and 23.2 percentage points per 0.10 in absolute local log flux difference**. A disjoint radio structure group gives 23.3 and 18.7 points. The older [South Pole Telescope catalog](racs_spt.md) also contains this association.

For scale, among 3,928 bright pairs there is a mask center near **65 of 100** with absolute log difference ≥0.20, compared with **283 of 2,960** below 0.05. These are pooled descriptive bins selected for illustration after viewing the results. The formal estimates below account for brightness and locality. There are many more matches among quiet objects in absolute numbers. A variability proxy alone would miss most of the population.

![ACT center probability at two radio epochs, adjusted spatial slopes, positive and negative changes, and comparisons in common observing fields](../figures/racs_epochs.png)

Panel a pools sources by the signed local difference D without covariate adjustment. The outer bins are open-ended. Points are plotted at bin means with descriptive 95% binomial score intervals ignoring clustering. Panel b uses the brightness legend in a. In c each direction is measured per increase in the magnitude of the difference, on the bright sample only. In d bars are from field deletions on discrete matched comparisons. pp means percentage points. [PDF](../figures/racs_epochs.pdf) · [Bin counts and rates](../results/racs_epochs_bins.csv)

## What is being measured?

The [RACS-low1 catalog](https://arxiv.org/abs/2109.00956) has a common 25″ beam. [RACS-low2](https://doi.org/10.1017/pasa.2026.10225) has a finer spatial response that varies between fields. Both use 887.5 MHz. A point-like, variable radio core is a plausible tracer of bright microwave emission. Other explanations include [interstellar scintillation](https://academic.oup.com/mnras/article/478/2/1784/4992762), resolution changes, field calibration and selection on flux errors. Dedicated [multi-epoch radio measurements](https://arxiv.org/abs/2608.15711) can test physical change in ways that a difference of two catalogs cannot. Our target is the selection association. No individual source has been established to be intrinsically variable here.

1. Keep the [244,887 early](../research/racs_inputs.md) and [293,316 late](../research/racs_second.md) projected entries with integrated flux ≥8 mJy in the full matching trees. Use the low2 corrected declination and low1 sky positions as anchors. Require reciprocal nearest matches within 6″ and both nearest other neighbors beyond 90″. Isolation refers to the downloaded brightness ranges.
2. Keep −55° ≤ Dec < −25°, |Galactic latitude| >20°, and both flux densities ≥15 mJy. Low1 must have a single fitted Gaussian and total to peak below 1.12. Require low2 flag 0. Analyze low2 code S first, then code M separately. The brightness distribution of S was known to differ before either group was matched to ACT. M can contain more complex component assignments. Neither code guarantees physical compactness.
3. Set $F=\sqrt{F_1 F_2}$, $L=\ln(F_2/F_1)$. Subtract the median L among the nearest 50 other radio pairs from the same code with 20 ≤ F < 500 mJy within 5°, requiring at least 20. Denote the difference by D. Median radii range from 3.08° to 3.67° across the four bright fits, and median offsets from +0.0138 to +0.0198. An increase of 0.10 in D multiplies the ratio to its local reference by about 1.105.
4. Before applying either microwave source cut, require [ACT DR6.02 footprint](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) clearance to 16′ at the source and at least two of four 24′ cardinal controls in the same broad radio domain. Use the [minimum-cover source subtraction centers](exclusion.md) with a [half-pixel translation](astrometry.md). Subtract the fraction of controls within 40″ of a center from that same indicator at the anchor. A geometric center need not identify one physical source.
5. Split at −40° declination. Regress the difference on $|U|/0.10$, controlling for $U/0.10$, log F and its square. Here $U$ is D clipped at ±ln 1.5. Intercepts are separate for each 18° RA sector, 5° declination band and flux bin with edges 40, 55, 80, 120, 180 and 300 mJy. A linear probability slope summarizes variation on this sample. Extrapolation to the tails can yield impossible probabilities.

[Selection flow](../results/racs_epochs_flow.csv) · [Support and neighbors](../results/racs_epochs_counts.csv) · [Masks](../results/racs_epochs_locations.csv) · [Calibration](../src/actx/racs_epochs_radio.py)

## Estimates and validation

Use 6° regional jackknife errors. Refit after each deletion on grids of width 6°, 12°, 18° and 24° with half-period offsets for the last three. Quote the outer limits of Student intervals with both tails at 0.0125 within each two-test family. The four-test alternative uses 0.00625. The coarsest grids have as few as seven occupied regions and up to 41% of identifying information in one region. These are spatial uncertainty estimates, not exact sampling guarantees.

|Low2 structure and area|n|Center count|Excess slope, pp|Two-test envelope|Four-test envelope|
|---|---:|---:|---:|---:|---:|
|S south|748|100|20.63 ± 4.69|[6.36, 34.90]|[4.00, 37.25]|
|S north|566|62|23.25 ± 3.45|[11.24, 35.25]|[9.11, 37.38]|
|M south|1,499|265|23.30 ± 2.93|[13.27, 33.33]|[11.61, 34.98]|
|M north|1,115|161|18.69 ± 2.66|[9.11, 28.27]|[7.44, 29.94]|

Every lower bound exceeds zero. The two epochs differ in resolution and calibration and both groups share the same sky. Treat the four outcomes as related. In table order, slopes per 0.10 going toward positive D are 17.6, 20.3, 21.7 and 19.7 points. Toward more negative D they are 23.6, 26.2, 24.9 and 17.7. The slope at off-source controls alone ranges from −0.19 to +0.17. For actual 3.7′ source-mask rejection less control rejection, slopes are 22.2, 22.1, 21.2 and 16.9 points.

For 20–40 mJy, 6,162 disjoint fainter objects, slopes are 15.95, 13.18, 7.89 and 10.18 points. The negative-D arm for faint M in the north weakens to 3.59 ± 1.14 with envelope [−0.79, +7.96]. Large changes can be truncated by requiring at least 15 mJy at each epoch. Very large ratios and dropouts are excluded. Noise and decomposition affect the two groups differently.

[All estimates](../results/racs_epochs_main.csv) · [Spatial grids](../results/racs_epochs_grid.csv) · [Deletions](../results/racs_epochs_delete.csv) · [Support, clipping and rank](../results/racs_epochs_support.csv) · [Sample](../src/actx/racs_epochs_sample.py) · [Estimator](../src/actx/racs_epochs.py)

## Can survey geometry produce this?

The following include [post-result checks](../research/racs_epochs_checks_plan.md). They test particular failures.

- **Matching.** Across 160,969 geographic anchors, spherical distances agree with a separate tangent-vector calculation within 2 × 10⁻¹⁰ arcsec. Scanning 69 declination slices checks both nearest identities with Astropy. Rotating one whole catalog by ±0.5° and ±1° and repeating mutual, morphology and flux criteria leaves two bright matches summed over four rotations, versus 5,099 unshifted before local and ACT support cuts. This checks chance alignment. Physically associated components can survive. [Rotations](../results/racs_epochs_checks_rotation.csv)
- **ACT geometry.** [Direct enumeration](../src/actx/racs_epochs_data.py) reproduces every fast mask flag in 133 sets of nine positions, including the offset and RA-wrap checks. The 20″ and 60″ radii, unshifted and required centers, alternate epoch coordinates, peak fluxes, altered isolation, tighter positional agreement and the 12′ control all retain positive slopes. Adjusting for fitted shape and noise leaves 19.8, 23.7, 23.3 and 18.7 points. Subsets need not agree in precision. Above 80 mJy S north falls to 3.35 points.
- **Local calibration.** Recompute the radio median during each occupied RA, low1 field and low2 field deletion. At most eight additional targets lose support. Envelopes across these nine schemes become [6.26, 35.00], [11.19, 35.30], [13.11, 33.49], [8.78, 28.60] points. Computing medians from the same low2 field only, with a minimum of ten other sources, gives 21.4, 23.5, 23.3 and 18.3 points. [Refits](../results/racs_epochs_checks_grid.csv) · [Changed support](../results/racs_epochs_checks_delete.csv)
- **Field and flux.** With intercepts for low2 field and brightness bin plus shape, fit noise, separation and nearby radio scatter, estimates are 22.5, 24.1, 23.3 and 18.9 points. The surrounding scatter alone lacks a consistent positive association. Omitting |D| ≥0.20 gives 23.8, 19.7, 29.9, 18.1. Omitting |D| ≥0.10 weakens S north to 8.7 ± 7.2. [Field tests](../results/racs_epochs_checks_fields.csv)

## A discrete comparison with exact balance

Keep only |D| ≥0.10 and |D| <0.05. In each low2 field and F bin require both groups. Weight each cell by the product of group counts divided by their sum. These matched comparisons have less support than the regressions. Here we show **center probabilities themselves**, before control subtraction.

|Group|High and low counts supported|High|Low|Difference, pp|Less controls, pp|
|---|---:|---:|---:|---:|---:|
|S south|52 and 156|41.0%|3.2%|37.77 ± 6.80|37.48|
|S north|33 and 88|53.6%|7.2%|46.41 ± 8.99|46.74|
|M south|145 and 490|49.0%|10.3%|38.70 ± 5.85|38.84|
|M north|99 and 269|35.4%|7.2%|28.26 ± 5.56|28.41|

Field-deletion errors use whole low2 fields. If the center labels were exchangeable within each cell, the sum of high-D matches would follow the convolution of cell-wise hypergeometric distributions. Conditional upper-tail probabilities range from 2.35 × 10⁻²⁰ to 4.59 × 10⁻⁷. This calculation is exact under that additional randomization model. Spectral differences, subsample selection and correlated sky positions can violate exchangeability. Do not convert these diagnostic probabilities to discovery significances. [Counts and estimates](../results/racs_epochs_checks_tail.csv) · [Method](../src/actx/racs_epochs_checks.py) · [Enumeration test](../tests/test_racs_epochs_checks.py)

**What remains open.** An unresolved object can have a compact variable core or be subject to scintillation. Measurement errors, source multiplicity and the spectral distribution among objects that meet both survey cuts matter. A repeat observation association could simply add little beyond a measured radio spectrum. Test the incremental information, calibrated noise simulations and the surviving microwave maps separately. [Reproduction and implementation notes](racs_spt.md)
