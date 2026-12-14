# What a fixed-position predictor can learn

14 December 2026 · [Z55 results](microwave_label.md) · [Plan](../research/microwave_label_plan.md) · [Pixel extraction](../src/actx/microwave_label_pixel.py) · [Likelihood](../src/actx/microwave_label.py)

## Keeping the inputs fixed across four possible labels

All 15,389 [B corners](microwave_corner.md) are unique, including across areas. At each, center the 2′ aperture at **(X, Y − ½)** in the science image. Use only these coordinates to address pixels on the 0.5′ grid. All four reassignments give the identical angular location, hence identical geographic coordinates, aperture placement and radio cap. Recompute the gradients analytically and compare with the independent [WCS finite differences](../results/microwave_corner_pixel.csv). The maximum absolute difference is 7.87 × 10⁻⁷ in native analysis units of μK or 10⁻⁶ y per arcmin. The [saved radio candidates](../results/microwave_corner_assignment.csv) extend 120″ from each native mask center, enclosing the entire 40″ search disk at the corner. The subtraction mask supplies the target and certain eligibility checks only. The [input audit](../results/microwave_label_pixel.csv) counts all labels and exclusions.

A possible leak remains if one candidate would make a field ineligible. For a stricter check use a **5′ open cap** in the mask image. Require footprint > 0.99, no inpainting and no subtraction pixel outside the single known disk anywhere inside this cap. The farthest candidate center is within 0.708′ of the corner. Its disk radius is 2.97′ on the [reconstructed geometry](exclusion_method.md), and an extra 0.708′ includes eight-neighbor contacts. The half-step center for each possible label is within 0.354′, and another 0.25′ covers the bracketing of science pixels through 3′. Add a 0.02° buffer to the Galactic and radio area cuts at the corner. This leaves 14,389 fields. These checks address geometry only. Changing the actual detection and subtraction process could change the population.

## Probability and uncertainty

For field i in a given training set and candidate label k, the native sign pair (u, v) equals the aligned sign pair times the [orientation at this corner](lattice.md) on each axis. For each included map m compute

    Xᵢₖₘ = [u cos(Decᵢ) Gwest,ᵢₘ + v Gnorth,ᵢₘ] / scaleₘ
    log Pᵢₖ = bₖ + Σₘ βₘ Xᵢₖₘ − log Zᵢ.

Z normalizes over all four possibilities. Use 20 μK/arcmin for T and 2 × 10⁻⁶/arcmin for each y map. Hold bOO = 0. Minimize the sum of negative natural log probabilities plus ½ Σ β² with a damped Newton solver. No slopes are fitted for the count model. The intercepts then reproduce the observed training proportions exactly. The main score differences use base-two logs on the **other** area with no retuning. Because the baseline and alternatives restrict the probability law, a log gain need not be the mutual information.

Use the union of 6° regions in training and test. These areas share 22 occupied region indices among misses and 11 among hits, even with distinct sites and a gap along declination. Remove each region simultaneously from both sets, refitting if the training set changed. For a score Δ, with B leave-one scores d, form centered pseudovalues Δ + (B−1)(mean(d)−d). The SE is their sample SD divided by √B. Use 99,999 random sign reversals of complete pseudovalues and compare the absolute summed score. This is an approximate sign reference, especially if geographic heterogeneity produces correlated or asymmetric contributions. Holm adjustment applies to the eight primary tests only. The supplementary checks below generally use geographic test deletions conditional on the fits. They omit training variability. The [12° and shifted 18° refits](../results/microwave_label_grids.csv) include it. Even the largest SE there is 0.022 bits.

## Falsification checks

* [Alternative fits](../results/microwave_label_checks.csv). With the geometry restriction, gains over counts are 0.317 and 0.263 bits in NVSS and SUMSS misses, 0.205 and 0.176 in hits. Ignoring radio status altogether gives 0.253 and 0.213 on the full selection. Five-fold geographic cross-fitting **within** each area gives 0.323 and 0.265 in misses, 0.213 and 0.164 in hits.
* Replace each probability by its maximum with 0.01 and renormalize. The four gains over counts change by < 0.001 bits. Dropping large gradients using the training 98th percentile of the largest scaled vector norm across maps leaves every gain over counts above 0.15. Keeping only west slopes in SUMSS hits gives just 0.035 against 0.129 for north. The coordinate-projection factor matters more at southern declinations.
* Retrain with perpendicular (−north, west) or exchanged (north, west) components. The four gains over counts remain within ±0.005 bits for each transformation. Average gradients at clean apertures displaced ±30 **coordinate** arcmin on the two axes, requiring two or more complete 5′ caps. Transfer from these off-target fits gives −0.0024 and −0.0009 bits for misses, −0.0023 and +0.0003 for hits. Each of the four offsets is also reported separately. Requiring all four controls gives a loss of 0.012 bits for NVSS hits. Negative performance is possible due to fitting noise or changes in the population.
* Hold the fit fixed. In each test cell permute the entire four-map vector jointly across sites 999 times. Preserve geographic factors and label counts exactly. None of the [eight observed gains](../results/microwave_label_permutation.csv) was matched. A fixed directional predictor that has lost alignment is typically worse than the count model, so the permutation distribution is centered below zero. Spatial structure within a cell can violate exchangeability. [Checks and implementations](../src/actx/microwave_label_check.py)

## Counterexample with uniform source locations

Use the strict sample with two or more controls. Pick one clean displaced aperture per field at random, once. Keep its four measured gradients as the background. Use its declination for the injection operator and projection, retaining the original corner's orientation as the convention for naming labels. Draw a fresh independent location uniformly in a square extending ±30 coordinate arcsec about this control. The signs of the offset give the quadrant to predict. No actual on-target label is supplied to the simulation.

Linearly add to each gradient the spherical pixel response of a circular Gaussian with a 1.6′ nominal FWHM, using squared chord distance. This is equivalent to adding the profile to the map before taking these linear derivatives. [Tests with complete synthetic images](../tests/test_microwave_label_sim.py) include the longitude seam. Refit each model for each direction and condition. Use 32 draws sharing the same offsets across conditions and fixed backgrounds between draws. The scatter below describes variation with the injections alone. It cannot account for uncertainty in a model of the real source population.

| Residual peak | NVSS accuracy | SUMSS accuracy | NVSS gain over T, bits ± SD | SUMSS gain over T, bits ± SD |
|---|---:|---:|---:|---:|
| No source | 24.9% | 25.1% | −0.001 ± 0.001 | 0.000 ± 0.0004 |
| 30 μK in T only | 38.3% | 37.5% | 0.067 ± 0.006 | 0.064 ± 0.005 |
| 60 μK in T only | 52.0% | 49.7% | 0.213 ± 0.009 | 0.197 ± 0.008 |
| 60 μK in T plus y residuals | 47.5% | 45.5% | 0.110 ± 0.006 | 0.097 ± 0.006 |

[All simulation results](../results/microwave_label_simulation.csv) · [Source operator](../src/actx/microwave_label_sim.py). The last row adds (−4, −2, −1) × 10⁻⁶ at peak in the three y maps respectively. Reversing all four amplitudes and **refitting** still gives 47.4% and 45.5%. Putting a source at the same corner regardless of the true quadrant or shuffling source gradients across fields gives about 25%. These trial amplitudes are illustrative. They were chosen after seeing the real scores. There is no detection or source-fitting step in the simulation.

Even y maps with no injected source can help predict correlated temperature backgrounds. In the observed data a predictor using y differences **alone** also succeeds, which an independent T-only injection with quadrant-independent y would not explain in expectation. The results leave open source residuals, selection on a noisy sky, the angular and spectral response of the separation and subtraction, and combinations of these effects. They do not establish that the real positions are uniform.

## Reproduction

Follow the [host storage checks](../research/storage.md) and [earlier stages](microwave_corner.md#reproduction). The last stage reconstructs both pixel caches in memory and checks them against their stored arrays. All ingredients are already local.

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh \
    microwave_label_pixel microwave_label microwave_label_check microwave_label_sim \
    microwave_label_ablation microwave_label_figures microwave_label_rebuild
```
