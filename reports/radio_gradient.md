# Spectral labels vary across the NVSS and SUMSS overlap

14 December 2026 · [Z76 before fitting](../research/radio_gradient_plan.md) at f946d25 · [Z77 after Z76](../research/radio_mosaic_plan.md) at e84b0a3 · [Next, the original pointing grid](radio_pointing.md)

The [observed radio spectrum predicts ACT mask survival](radio_spectrum.md). Does the label carry the same meaning across the sky? **In the full high-latitude radio overlap, the fitted index rises by 0.106 per 5° northward.** Local jumps at the edges of the radio mosaic rows average only 0.002. The separate test on pairs outside the earlier ACT sample gives a similar point contrast with too little regional support for a firm conclusion.

## Same selection, different sky

Start from the [local HEASARC tables](../research/radio_inputs.md). A new [full two-way match](../src/actx/radio_gradient_data.py) gives 51,332 one-to-one pairs within 30″ with −40.05° ≤ NVSS declination < −29.95°. Every field used from the second pass over the files is joined by original row number with exact position and integrated-flux checks. Requiring ≤15″ matches, isolation >90″ in both full tables, $30\le F_{1400}<300$ and $20\le F_{843}<500$ mJy recovers all 5,239 original [Z74](radio_spectrum.md) pairs by both row IDs and all 3,306 [Z75](radio_fainter.md) pairs when the upper-frequency range is 18–30 mJy instead. No ACT source mask, cluster cut or microwave temperature enters this analysis.

Compare the southern strip at −39.5° to −35.5° with the northern strip at −34.5° to −30.5°, both upper ends excluded. As in Z74, locate each pair using the SUMSS position in the south and NVSS in the north. The exterior sample is the complement of the original footprint selection within |b| > 20°. The lower-latitude sample takes 12° < |b| ≤ 20° across both footprints.

At $k=\ln(1400/843)$ the integrated index is $\alpha=\ln(F_{1400}/F_{843})/k$. A useful exact decomposition is

$$\alpha=P-L,\qquad P=\ln(F_{1400}/p_{843})/k,\qquad L=\ln(F_{843}/p_{843})/k.$$

Here $p_{843}$ is the numerical peak in mJy/beam. The proxy $P$ mixes units and has no direct spectral interpretation. $L$ includes resolution, noise, blends and the catalog convention for fitted flux. This identity also holds for any of the linear contrasts below.

|Geography|South / north|Δα|ΔP|ΔL|Δ flat fraction, pp|
|---|---:|---:|---:|---:|---:|
|Exterior, primary|1,230 / 1,424|+0.094|+0.041|−0.053|+6.67|
|Original|2,421 / 2,818|+0.109|+0.044|−0.066|+7.76|
|Both high-latitude sets|3,651 / 4,242|+0.107|+0.044|−0.063|+7.68|
|Lower latitude|1,027 / 881|+0.048|−0.011|−0.059|+4.48|

North minus south, averaging over common 18° RA sectors crossed with 1.4 GHz bins at 30, 45, 70, 100, 150, 220 and 300 mJy. Weight each cell by $n_N n_S/(n_N+n_S)$. Flat means α ≥ −0.5. Pooled results recompute all weights. At face value 0.094 in α would require a 4.9% change in the flux ratio at fixed underlying spectrum. The observed distributions can change for other reasons.

The primary 6° RA deletion errors are 0.0266 and 2.31 percentage points (pp). For each of seven partitions (6°, 12°, 18°, 24°, plus half-width shifts for the last three), refit after removing each occupied region and form a two-sided Student interval with regions minus one degrees of freedom and a Bonferroni correction for two outcomes. Take the full envelope of intervals. Both include zero, **[−0.036, +0.225]** and **[−0.76, +14.10] pp**. These are spatial uncertainty diagnostics. They assume enough effectively independent regions and cannot bound a shared calibration error.

Only 32 of 52 exterior cells contain both strips, covering 1,104 and 1,355 pairs. The coarsest designs have as few as eight regions, one contributing up to 38% of the fit information. The unweighted exterior medians are −0.823 and −0.733. The index contrast is +0.083 within 5″, +0.072 for pairs compact in both catalogs and +0.123 at 18–30 mJy. It shrinks to +0.024 on requiring propagated index error below 0.1 and +0.040 after adding log flux, compactness, separation and absolute latitude. These adjustments can condition on survey performance itself. The exterior |b| ≥ 30° subset has 370 pairs but no common cells. The first attempt stopped on lack of support. The [support table](../results/radio_gradient_support.csv) retains this case and the empty lower-latitude intersection without assigning effects.

## Do abrupt image changes explain the trend?

Use NVSS coordinates throughout the full −40° to −30° overlap, including the gap between strips. There are 9,760 high-latitude pairs at 30–300 mJy. The 8,855 between −39.5° and −30.5° have a fitted +0.106 ± 0.014 change in α per 5° of declination, controlling for log flux and the same sector by flux cells. The unadjusted seven-grid 95% interval envelope is [+0.052, +0.161]. Even within exact SUMSS image by flux cells the slope is +0.091 ± 0.024 [+0.020, +0.163]. A 5° change is a slope unit, larger than typical within-image support. The split of this gradient between $P$ and $L$ depends on the controls. In the first fit the contributions are +0.039 and +0.067. Within an image they are +0.066 and +0.025.

Fit a separate intercept and slope on either side of each nominal mosaic boundary within 1.5°, retaining the common log flux and cell terms. Average jumps equally at −38° and −34°, deleting the same RA region for both. Repeat at nominal image centers −36° and −32°. All ± values below are one 6° regional error. No adjustment for exploratory comparisons.

|Quantity|Boundaries|Centers|
|---|---:|---:|
|Assigned SUMSS row, 4° units|+0.754 ± 0.016|0|
|Assigned NVSS field row, 4° units|+1.000|0|
|Fitted SUMSS major axis / nominal local beam|+0.0638 ± 0.0034|+0.0035 ± 0.0036|
|$P$|−0.0335 ± 0.0288|−0.0155 ± 0.0198|
|$L$|−0.0355 ± 0.0146|+0.0353 ± 0.0119|
|α|+0.0020 ± 0.0229|−0.0508 ± 0.0201|
|Equal 843 MHz peak and total numbers, pp|+3.69 ± 2.74|−11.11 ± 2.70|

The boundary α envelope spans [−0.067, +0.071]. Estimates at 1° and 0.75° half-width are +0.018 and +0.016. Removing entries reported in multiple mosaics gives −0.007. Abrupt geometry changes are measurable, yet this test finds no clear jump in the mean index. The apparently large change in equality at the nominal control centers persists in narrower windows (−17.2 and −14.1 pp). Sharp fitted steps can arise from smooth curvature or another grid. The centers are poor null locations for the flux convention.

Using SUMSS alone gives 17,332 isolated high-latitude components over −48° to −30° with peak 40–300 mJy/beam. With that peak replacing 1.4 GHz flux for adjustment, the analogous equality steps are +4.75 ± 2.37 and −10.74 ± 2.60 pp. At −46° and −42° the mean step is −3.09 ± 2.36 pp. Shared SUMSS entries limit independence in the overlap.

![Declination profiles, standardized contrasts and boundary checks](../figures/radio_gradient.png)

Panels a and b show unweighted half-degree means with 6° deletion errors and dashed lines at the nominal boundaries. Panel c uses the two-endpoint rule. Panel d shows unadjusted interval envelopes. [Vector plot](../figures/radio_gradient.pdf).

## Scope and audit

[SUMSS II](https://arxiv.org/pdf/astro-ph/0303188) describes variations in noise, resolution and flux measurement. [Klamer et al.](https://arxiv.org/abs/astro-ph/0606469) and [Murphy et al.](https://academic.oup.com/mnras/article/382/1/382/984626) discuss an earlier problem and its correction. No finding here establishes its recurrence. [NVSS surface-density variation](https://academic.oup.com/mnras/article/337/3/993/957538) and [RACS comparisons](https://www.cambridge.org/core/journals/publications-of-the-astronomical-society-of-australia/article/rapid-askap-continuum-survey-paper-ii-first-stokes-i-source-catalogue-data-release/98F4C2B8B8B9A5DEB9A10AD6BC29F1EA) also motivate caution. A difference in flux distributions, calibration or selection would all affect cross-region prediction. These measurements cannot establish intrinsic population evolution on the sky.

- [Join counts](../results/radio_gradient_flow.csv), [contrast code](../src/actx/radio_gradient.py), [all settings](../results/radio_gradient_main.csv), [intervals](../results/radio_gradient_test.csv), [grids](../results/radio_gradient_grid.csv), [refits](../results/radio_gradient_delete.csv), [profiles](../results/radio_gradient_curve.csv).
- [Image definitions](../src/actx/radio_mosaic_sample.py), [fits](../src/actx/radio_mosaic.py), [steps](../results/radio_mosaic_step.csv), [trends](../results/radio_mosaic_trend.csv), [assigned rows](../results/radio_mosaic_profile.csv). For safe bounded reproduction see [the combined instructions](radio_parity.md#bounded-reproduction).
