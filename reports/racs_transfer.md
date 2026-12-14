# Does the signed survey term predict errors on reserved sky?

14 December 2026 · [Z81 plan](../research/racs_transfer_plan.md) at 115c2d9 · [Earlier comparison](racs_compare.md) · [Source data](../research/racs_inputs.md)

**A coefficient taken from a neighboring declination range reduces the mean squared residual by 1.34% in relative log flux and 3.31% in west position on the southern test strip.** Applying that coefficient to an invented pattern north of SUMSS instead makes the position residual worse. The transferred effect is small in the error budget of individual sources and large enough to affect a coherent average.

## Reserved comparisons

The earlier [RACS selection and analysis](racs_compare.md) reserved two declination ranges before examining any individual matches there. The [new geometry](../src/actx/racs_transfer_data.py) uses the same RACS-based anchors, reciprocal and isolation cuts, controls and regional refits. The three southern sets have disjoint reference rows. The boundary checks find no reused partner among new and adjacent old primary samples.

* **S3** has 2,442 SUMSS matches over −55° to −48°. Extend the original [published grid](https://arxiv.org/pdf/astro-ph/9812083#page=15) to fields 890–2713. The two added rows have centers −55°34′12″ and −53°35′24″. An adjacent 48-field row is too far away to set the nearest distance. Direct all-pointing checks for each of the three shifts agree within $4\times10^{-14}$ degrees on the checked sources.
* **N2** has 3,908 NVSS matches over −30° to −25°. Reflect declination through −30° to compute Q and $D(0)$, leaving the real positions, brightnesses and nuisance cells intact. This synthetic grid is a control for periodicity in the reference and the other radio survey.

|Test|Slope per deg²|6° SE|Simultaneous interval|
|---|---:|---:|---:|
|S3 log total flux ratio|−0.0318|0.0058|[−0.0499, −0.0138]|
|S3 west, arcsec|+0.578|0.076|[+0.328, +0.828]|
|N2 log total flux ratio|−0.0105|0.0061|[−0.0313, +0.0103]|
|N2 west, arcsec|−0.011|0.034|[−0.127, +0.105]|

These use a four-test two-sided Student adjustment in each of the seven regional partitions and the full interval envelope across partitions. The minimum number of populated regions is eight for S3 and twelve for N2. Both S3 predictions survive. For N2, the west interval lies inside the prespecified ±0.15″ range per deg². The flux interval exceeds the ±0.02 range. N2 is useful evidence against a comparable west effect there, with weaker conclusions for flux.

In S3, across Q from −0.502 to +0.478 deg² the fitted SUMSS/RACS flux ratio falls by 3.07% [1.34%, 4.77%]. Both sides of the [−50° change in survey sensitivity](https://arxiv.org/pdf/astro-ph/0303188) give the same sign. In the 1,710 more southern pairs the slopes are −0.0334 ± 0.0070 and +0.516 ± 0.097″ per deg². In the other 732 they are −0.0288 ± 0.0108 and +0.682 ± 0.119″. With both catalogs compact they are −0.0335 and +0.601″ in the full S3 region. Both halves in RA agree in sign. S3 has zero selected components at positive Galactic latitude. The requested hemispheric comparison is therefore unsupported there.

## A fixed coefficient on new sky

For each response, let $y$ and $q$ be residuals of the outcome and Q in the test strip after removing only nuisance terms. Compute the relative reduction in squared residuals

$$B=\frac{2\hat\beta_{\rm old}\sum qy-\hat\beta_{\rm old}^2\sum q^2}{\sum y^2}.$$

The correction is limited to the signed component. It uses the earlier strip coefficient without adjusting it on the new data. The baseline still uses nuisance regressions fitted in the target strip. These are tests of a transferable spatial term. They do not predict absolute flux or astrometry for an individual object.

|Training → test|Log flux MSE reduction, %|West MSE reduction, %|
|---|---:|---:|
|S2 → S3|+1.34 [+0.08, +2.60]|+3.31 [+1.49, +5.13]|
|S1 → S3|+0.62 [−1.25, +2.50]|+3.23 [+1.34, +5.13]|
|S2 → N2|−0.14 [−0.64, +0.35]|−4.56 [−8.74, −0.38]|
|S1 → N2|−0.89 [−1.85, +0.08]|−4.21 [−7.88, −0.53]|

Diagnostic 95% Student envelopes across the seven partitions, re-estimating the training coefficient and test nuisance terms after deleting the same RA blocks. No further adjustment across these comparisons. Holding the S2 coefficient fixed in the deletions gives S3 envelopes [+0.11, +2.57]% and [+1.40, +5.22]%. This leaves a large majority of the scatter unexplained. An error correction inferred from one latitude can hurt elsewhere. Measurements of the signed component alone cannot account for the [broad northward spectral trend](radio_gradient.md).

![Flux and position slopes per degree of declination and fixed-term transfers](../figures/racs_transfer.png)

Upper panels show separate 1° fits and 6° deletion errors. Lower panels use paired deletions and the interval rule above. [Vector figure](../figures/racs_transfer.pdf). [Selection counts](../results/racs_transfer_flow.csv) · [All estimates](../results/racs_transfer_main.csv) · [Grids](../results/racs_transfer_grid.csv) · [Deletions](../results/racs_transfer_delete.csv) · [Pointing rows](../results/racs_transfer_rows.csv) · [Partial bins](../results/racs_transfer_bins.csv) · [Transfer fits](../results/racs_transfer_risk.csv).

## Reproduction

Verify [Windows protection](../research/storage.md), [RACS](../research/racs_inputs.md) and the [two previous catalogs](../research/radio_inputs.md). With both monitors running, use the existing Conda environment. The second command below after setup rebuilds all four joins directly in memory and compares them to the signed checkpoints without duplication.

~~~bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh racs_inputs racs_data racs_compare racs_transfer_data racs_transfer racs_figures
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh racs_rebuild racs_transfer_rebuild
~~~

Through d189d26 all four fresh comparisons passed and 18 output digests matched. The suite passed 1,324 tests including [simulated shifts and equivalence](../tests/test_racs_compare.py), [selection and wrap](../tests/test_racs_data.py), [geometry](../tests/test_racs_transfer_data.py) and [loss and overcorrection](../tests/test_racs_transfer.py). [Transfer estimation](../src/actx/racs_transfer.py) · [Plots](../src/actx/racs_figures.py).
