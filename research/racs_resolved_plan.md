# Z98 · Does structure at an intermediate angular resolution change ACT selection and residuals?

14 December 2026. [Z85](../reports/racs_epochs.md) and [Z95](../reports/racs_survivor_pivot.md) isolate ASKAP pairs that look compact in both radio observations. An earlier Z85 sensitivity used the other resolution flag for mask matches. The profile and conditional comparison below are new to this project. A radio-only support check outside the original sample found about 8,800 additional first-epoch compact objects flagged resolved at the second epoch and matched to NVSS, before all flux and footprint cuts. We have not computed these new sample map statistics. Many sky locations have been used in previous studies.

## Motivation and choices

The [RACS-low1 release](https://arxiv.org/abs/2109.00956) has a common 25″ beam. The later [RACS-low2](https://doi.org/10.1017/pasa.2026.10225) has variable, generally finer resolution. Its flag reports whether integrated-to-peak flux ratio exceeds a signal-to-noise dependent envelope. A source with unresolved radio structure may be more likely to have a bright core at microwave frequencies even given flux and spectrum. An apparently extended source could be associated with a different halo environment. Calibration, source decomposition and angular-size measurement error can affect every comparison.

Follow the [Z85](racs_epochs_plan.md) S and M samples, both measurements at least 15 mJy, 20 ≤ F < 300 mJy and geometric mean F. Pool both codes while retaining separate intercepts. Require −40° ≤ declination < −25° and the [Z87 NVSS match](racs_increment.md). Add the disjoint group with flag 1 instead of 0 while retaining the cuts on first-epoch size, multiplicity and isolation in both catalogs. Use the same local log change procedure separately by flag and code. Check all prior mask and survivor counts for flag 0. For new measurements use the same mask positions, clearance, native aperture and reference requirements as in [Z92](racs_survivor_plan.md). Reuse existing flag 0 measurements. Keep the raw inputs unchanged.

## Main tests

Compare **flag 1 minus flag 0**. Fit separate intercepts for sky sector, declination, F bin and code as in Z92, and allow for log F and its square. Include the signed and absolute clipped radio change and the prior spectral, positioning, shape and noise information used in Z93, omitting the second-epoch size ratio that defines the flag. Also account for the second-epoch beam axes. Use these two primary comparisons with 0.0125 in each Student tail on the seven spatial grids.

1. Excess near the translated ACT source-mask center within 40″ at the radio position versus nearby 24′ footprint controls. Expect a decrease for flag 1.
2. Paired 2.1′ standard y among the survivors. A less negative mean for flag 1 would be consistent with reduced radio response. Direction less certain after strong selection.

Report marginal counts, same-position reference terms and stepwise adjustments. Check matched common support and weighting, narrower spatial or field conditioning, flux, code, orientation, isolation, flag versus continuous morphology, NVSS compactness, single-epoch versus two-epoch color, stricter clearance and cluster cuts. Inspect how much the flag changes the radio color slope or out-of-direction prediction error in both groups. Be explicit about changes in selection. A nonsignificant interaction does not prove transport. Other maps and apertures are diagnostic. [Windows disk protection](storage.md), existing local inputs and compact checkpoints only.
