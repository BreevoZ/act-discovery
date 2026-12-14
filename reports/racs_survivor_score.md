# Can a radio forecast of ACT mask matches improve a cut on bright sources?

14 December 2026 · Z94 · [Plan](../research/racs_survivor_score_plan.md) c55ac60 · [Selection model](racs_increment.md) · [Retained positions](racs_survivor.md)

**The ranking identifies a group with a more negative mean y. Its advantage over simply excluding equally many bright sources is unresolved.** This is a conditional measurement at selected radio positions in [ACT DR6.02](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html). It does not establish that one sample has less bias in a thermal gas measurement. Selecting different sources changes the galaxies as well as the microwave residuals.

## What changed at a 10% cut?

Use the 2.1′ standard y compensated aperture less the average at usable 12′ control positions. All entries are in 10⁻⁶ except the counts. Differences are calculated before rounding.

|Quantity|South|North|
|---|---:|---:|
|Surviving sources|4,191|3,685|
|Number excluded by each rule|416|366|
|Excluded by both rules|193|94|
|Mean before exclusions|−0.580|−0.624|
|Mean of those excluded by score|−1.212|−1.391|
|Mean retained by score|−0.510|−0.539|
|Mean retained by flux|−0.527|−0.563|
|Score cut less unfiltered|+0.070 [+0.018, +0.121]|+0.085 [+0.035, +0.135]|
|**Score cut less flux cut**|**+0.017 [−0.037, +0.070]**|**+0.025 [−0.026, +0.075]**|

![Remaining y, comparison with dropping the brightest sources and properties of the excluded groups](../figures/racs_survivor_score.png)

[PDF](../figures/racs_survivor_score.pdf) · [Score, flux, and distribution of y](../results/racs_survivor_score_risk.csv) · [Full comparisons](../results/racs_survivor_score_main.csv). The top panels show spatial intervals. The lower panels describe the dropped groups. The rule without a change term still has spectral, shape, and brightness information.

The northern score selects much fainter radio components than the flux rule, with mean ASKAP brightness 64.9 versus 123.8 mJy among those excluded. Their mean absolute log difference between radio epochs is 0.107 versus 0.030. The retained brightness is 41.3 versus 34.8 mJy. The standard deviation of individual retained y values is 2.101 versus 2.147, compared with 2.139 before cuts. Excluding different sources can yield similar retained means.

## Training directions and scoring directions

Use the [Z87](../research/racs_increment.md) regularized logistic model on the [two-epoch ASKAP sample](racs_epochs.md) matched within 10″ to SUMSS south of −40° or NVSS north of that limit. Use 20–300 mJy geometric mean ASKAP flux, with the upper limit excluded. The training pool includes removed sources and has 604 of 5,449 southern and 404 of 4,490 northern positions within 40″ of a translated ACT source-mask center. The center indicator is the only microwave training label. The model uses log flux and curvature, declination, code, shape proxies, noise, field geometry, archive match properties, historical spectral ratio terms and the signed and absolute ASKAP change. The sum of negative log probabilities has a penalty of half the squared length of all coefficients except the intercept.

1. Assign each 18° right ascension sector to its index modulo five. Exclude the entire test fold before each fit. No y or temperature values enter this ranking.
2. Within each fold, take only sources satisfying the [Z92](racs_survivor.md) masks and reference requirements. None have the positive training label. Exclude the top 10% rounded down according to the held-out score or to geometric mean flux. Break ties by first-epoch ID. Take the mean over all retained rows. The prediction scores among these survivors are rankings, with no interpretation as calibrated probabilities of an event already known to be absent.
3. Refit and rerank after deleting each right ascension region on all seven grids, preserving folds. Form the outer limits of the paired Student intervals with 0.0125 in each tail for the two regional comparisons. The radio-only local medians and catalog matches remain fixed. All results are follow-ups to previous work on this sky.

[Grid estimates](../results/racs_survivor_score_grid.csv) · [Deletion values](../results/racs_survivor_score_delete.csv)

## Falsification

* Relative to excluding the brightest sources, the shifts at 5% are +0.006 and +0.006. At 20% they are +0.019 and +0.074. All four intervals cover zero. At 10% the shift versus the model omitting both change terms is +0.006 in the south and −0.008 in the north. There is no evidence for an incremental benefit of measuring the epoch difference for this application.
* At 10% the difference in the mean at reference positions is +0.002 in each area. Excluding known cluster neighborhoods, using 24′ offsets, and requiring 6′ clearance give similar paired point estimates to the primary ones. With 2,297 components having both historical catalogs the score versus flux result is +0.013 [−0.055, +0.080].
* Using uncalibrated radio log ratios gives +0.019 and +0.024. Training outside entire first-epoch tiles or second-epoch fields, using the sorted field number modulo five, gives +0.001 or −0.001 in the south and +0.029 or +0.029 in the north. [New refits deleting one field or tile at a time](../results/racs_survivor_score_fields.csv) also do not resolve an advantage. Using different field folds changes the population ranked against each object.
* Different apertures and y products and thermal-SZ-deprojected temperature at 2.1′ show no clear superiority of the ranking. The [two-frequency forecast](racs_survivor_pivot.md) tests whether the radio fluxes can predict y directly, which is a different target.

## Reproduce

Use the existing [Z92 inputs](racs_survivor.md#reproduce) and [host safeguards](../research/storage.md). The shared figure stage requires the Z95 fits. See [classification](../src/actx/racs_survivor_score.py), [field tests](../src/actx/racs_survivor_score_fields.py) and [figures](../src/actx/racs_survivor_predict_figures.py).

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh racs_survivor_score racs_survivor_score_fields racs_survivor_pivot racs_survivor_predict racs_survivor_predict_figures
```
