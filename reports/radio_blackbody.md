# Switching ACT blackbody maps reverses the mean aperture signal at bright NVSS positions

14 December 2026 · Z68 · [Plan](../research/radio_blackbody_plan.md) at f91765a · [Predicting the temperature change](radio_predict.md) · [Catalog provenance](../research/radio_inputs.md)

Hold the radio positions, matched control directions, masks and compensated filter fixed. At 16,048 bright NVSS components, the 2.1′ aperture changes from **+4.006 ± 0.087 μK** on the standard blackbody map to **−1.409 ± 0.154 μK** on the thermal-SZ-deprojected blackbody map. The paired difference is **−5.416 ± 0.148 μK**. In the faint class, this aperture changes very little. The two maps differ there too when we resolve the central arcminute.

These are mean filtered signals of components selected using radio flux and passing ACT masks. An intrinsically blackbody signal with identical effective transfer in the two products would cancel in the difference. Several terms may survive, including residual foregrounds, transfer differences and noise conditional on detection. This measurement alone cannot assign the difference to any one of them. The samples and the question were motivated by [earlier work on the deprojected map](radio_shell.md).

![Bright and faint NVSS profiles in two temperature maps, with flux and radius dependence](../figures/radio_blackbody.png)

The vertical line indicates 2.1′. Each profile uses its gray 4–5.5′ interval for the zero point. Profiles use different vertical scales. Shading and bars show 1.96 spatial standard errors, pointwise. The flux series stops at 500 mJy because higher bins have only 181 entries between them. All enter the bright result. [PDF](../figures/radio_blackbody.pdf) · [Profile measurements](../results/radio_blackbody_profile.csv).

## Paired test

Use B for standard temperature, T for tSZ-deprojected temperature and Y for standard Compton y multiplied by 10⁶. In both products a 2.1′ measurement takes the disk mean less the surrounding annulus out to 2.1√2 arcmin. The inner contrast takes the 0–0.5′ mean less 0.5–1′. The outer contrast takes 2.5–3′ less 1–1.5′. All three subtract the same statistic at control positions. The table gives temperatures in μK. The intervals apply to the change T − B in each row.

|NVSS (mJy)|Contrast|B|T|T − B ± SE|Sign interval|Gaussian interval|
|---|---|---:|---:|---:|---:|---:|
|≥50|2.1′|4.006|−1.409|−5.416 ± 0.148|[−5.917, −4.850]|[−6.255, −4.577]|
|≥50|Inner|4.832|1.478|−3.354 ± 0.140|[−3.733, −2.923]|[−3.941, −2.766]|
|≥50|Outer|−4.113|2.263|+6.376 ± 0.194|[5.658, 7.014]|[5.335, 7.418]|
|<5|2.1′|0.435|0.401|−0.034 ± 0.041|[−0.162, 0.109]|[−0.248, 0.180]|
|<5|Inner|0.884|1.171|+0.287 ± 0.039|[0.148, 0.440]|[0.036, 0.539]|
|<5|Outer|−0.340|−0.215|+0.124 ± 0.053|[−0.071, 0.288]|[−0.184, 0.433]|

Use 95% simultaneous intervals for the [six differences](../results/radio_blackbody_test.csv) within each procedure (two tails, Bonferroni). [Pairing within occupied 6° cells](../results/radio_blackbody_block.csv) supplies delete-one errors. Preserve the same component mean on six parent partitions, widths 12°, 18° and 24°, each at zero and half-width offsets. For each method take the outer envelope of its six [grid intervals](../results/radio_blackbody_grid.csv). The sign test inverts parent sign reversals at the candidate mean, including the identity in 524,288 draws per partition. This assumes joint sign invariance across parents under centering. The Gaussian construction allows a shared nonnegative correlation within a parent in errors scaled by the square root of the count. See [model and tests](radio_envelope.md) for the limitations of both. Smooth structure extending across all these boundaries can defeat both approaches. The two intervals reuse the same measurements.

## Where the contrast changes

* At ≥50 mJy, relative to the outer sky, the central 0–0.5′ mean is +13.83 ± 0.28 μK on B, −0.04 ± 0.41 on T. The 1–1.5′ mean drops from +3.86 ± 0.19 to −1.86 ± 0.25. At 2.5–3′ the order reverses (−0.25 to +0.40). A single multiplicative rescaling cannot describe these averages. Even the nearly vanishing 1.2′ signal in T (+0.08 ± 0.17) corresponds to a substantial change from B (+6.22 ± 0.09).
* In the 138,988 faint components, the 1.2′ aperture **increases** by 0.201 ± 0.049 μK. This is descriptive. The planned inner comparison also increases. Thus agreement at 2.1′ need not transfer to nearby radii.
* At bright positions the unpaired 2.1′ difference is −5.453 and the controls give −0.037 μK. Requiring all four controls gives a paired change of −5.514 ± 0.200 (9,010). Requiring 10′ source and inpainting clearance at both source and eligible offsets gives −5.248 ± 0.163 (12,627). Centers failing that stricter clearance give −5.649 ± 0.331 (2,863), with original controls. Restricting to flux below 500 mJy, no catalog neighbor within 3′ and no ACT cluster within 10′ gives −5.201 ± 0.186 (9,086). The faint inner change weakens to +0.184 ± 0.052 under this last restriction. See [all variants, individual terms and Y](../results/radio_blackbody_feature.csv).

## Measurements and checks

The [ACT DR6.02 needlet products](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) combine ACT and Planck. Use the [existing B header and byte range](../data/range_checksums.json), 4,800 rows of 43,200 pixels, full-map zero-based rows 5160 through 9959. The independent [WCS audit](../src/actx/radio_blackbody_audit.py) checked 425 positions including 115 targets and edges of the selected region. [Pixel coordinates matched](../results/radio_blackbody_audit.csv) and all 18 region means agreed within 4 × 10⁻¹³ in the scaled map units.

Use the [Z65](radio_direct.md) NVSS positions with |declination| < 19.5° at the component. Each accepted direction passes the geographic cut, 16′ footprint clearance and 6′ source and inpaint mask clearance. At least two of four directions 12′ away on the sphere must qualify. Use unit weight per component and average its valid controls. The [extractor](../src/actx/radio_blackbody_data.py) uses native pixel centers and spherical pixel areas. It keeps sums by sky cell, flux and selection, and uncentered second moments. No large cutout collection is needed. [Counts](../results/radio_blackbody_flow.csv) total 288,729 components and 995,136 control uses. No independence of nearby entries, components or maps is assumed in forming the means. The two earlier T and Y apertures agreed up to [rounding](../results/radio_blackbody_precision.csv) throughout. A second extraction reproduced the full checkpoint in memory. [Statistical implementation](../src/actx/radio_blackbody.py) · [Reproduction commands](radio_predict.md).
