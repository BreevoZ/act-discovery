# Radio brightness and the sign of compensated ACT temperature

14 December 2026 · Z65 · [Test specified](../research/radio_direct_plan.md) at ed75d7f · [Local catalog versions](../research/radio_inputs.md) · [Related selection experiment](radio_uniform.md)

In the [ACT DR6.02 thermal-SZ-deprojected temperature map](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html), the mean 2.1′ aperture signal at unmasked NVSS radio components changes from **+0.391 ± 0.038 μK below 5 mJy to −1.437 ± 0.123 μK at 50 mJy and above**. The difference is **+1.828 ± 0.129 μK**. Bright SUMSS components in a disjoint part of the southern sky also have a negative mean. At a smaller 1.2′ aperture both bright means are consistent with zero.

The measured quantity is a filtered temperature at selected radio positions. Several effects can contribute, including frequency mixing, the spatial response of the map, correlated sky structure and conditioning on ACT source detection. **A negative sign does not imply negative radio flux, a kinematic SZ detection or an intrinsically cold source.**

## Direct measurement

Subtract the mean temperature in an annulus from the mean in the inner disk. The annulus extends from R to √2 R. Subtract the same measurement averaged over up to four nearby control positions. Report μK at R = 2.1′ below.

|Integrated radio flux density|Components|At source|Control mean|Paired mean|95% block interval|
|---|---:|---:|---:|---:|---:|
|NVSS <5 mJy|195,242|+0.374 ± 0.031|−0.017 ± 0.021|+0.391 ± 0.038|[+0.317, +0.464]|
|NVSS ≥50 mJy|23,234|−1.442 ± 0.112|−0.005 ± 0.054|−1.437 ± 0.123|[−1.674, −1.196]|
|SUMSS ≥50 mJy|11,534|−1.278 ± 0.123|+0.109 ± 0.066|−1.387 ± 0.146|[−1.675, −1.105]|

The 95% interval on the NVSS difference is [+1.570, +2.076]. All [four tests](../results/radio_direct_test.csv) reach the adjusted simulation floor 0.00004. The flux cuts and directions came from a [prior random-position result](radio_uniform.md) using the same maps and catalogs. The p-values are internal diagnostics for that family. The evidence does not carry a blind discovery significance. The radio bands also differ, 1.4 GHz for [NVSS](https://heasarc.gsfc.nasa.gov/W3Browse/radio-catalog/nvss.html) and 843 MHz for [SUMSS](https://heasarc.gsfc.nasa.gov/W3Browse/radio-catalog/sumss.html). Do not translate a common numerical threshold into a common source population.

![Radio component retention, temperature and y against flux and aperture radius](../figures/radio_direct.png)

Each point in a–c is at the retained median flux in a catalog bin. Panels b and c show bins with more than 500 retained components. Errors show 1.96 spatial standard errors. The final panel offsets markers horizontally for visibility. [All bins and radii](../results/radio_direct_profile.csv) · [PDF](../figures/radio_direct.pdf).

* NVSS at 5–10 and 10–20 mJy gives +0.047 ± 0.059 and +0.024 ± 0.077 μK. In the 20–50 mJy bin NVSS gives −0.472 ± 0.097, SUMSS −0.336 ± 0.120. Below 20 mJy SUMSS gives +0.002 ± 0.107. There is no SUMSS counterpart to the <5 mJy test in this sample.
* At 1.2′, T at faint NVSS, bright NVSS and bright SUMSS is +1.167 ± 0.045, +0.148 ± 0.141 and +0.194 ± 0.200 μK. At 2.4′ the corresponding values are +0.248 ± 0.036, −1.166 ± 0.115 and −1.236 ± 0.142. A sign and amplitude inferred at one aperture can be misleading at another.
* At 2.1′ the standard y signal in the same three classes is −0.099 ± 0.005, −1.224 ± 0.019 and −0.899 ± 0.026, in 10⁻⁶. In CIB-deprojected y the means are −0.072, −1.262 and −0.926. The standard y result is negative on both sides of the T reversal.

## Which sources survive?

Use declination [−34.5°, +23°) for NVSS and [−63°, −35.5°) for SUMSS. Require |b| > 20°, 16′ inside usable ACT footprint F and 3.7′ clear with respect to each of the subtracted-source S and inpainting I masks. Apply the same selection at control sites displaced 12′ from the source along the four cardinal directions on the sphere. Require two or more eligible controls and weight each component equally. A control can have its own radio counterpart. Components of one galaxy can enter more than once.

|Catalog|Geographic|F|F and S|F and I|All masks|Paired|
|---|---:|---:|---:|---:|---:|---:|
|NVSS|748,844|478,616|413,290|473,580|411,599|409,056|
|SUMSS|88,645|70,060|56,800|69,102|56,552|56,129|
|NVSS ≥50 mJy|56,270|35,552|23,478|34,272|23,382|23,234|
|SUMSS ≥50 mJy|21,037|16,786|11,674|16,272|11,619|11,534|

Only 26 of 507 NVSS components ≥1 Jy within F enter the paired study. Thirty clear S and 339 clear I. The two tests in the [flow table](../results/radio_direct_flow.csv) are each conditional on F. Even 10′ clearance cannot recover the missing population. The [NILC method paper](https://arxiv.org/abs/2307.01258) describes how source subtraction, inpainting and constrained combinations enter the earlier maps. The [release](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) uses updated inputs. Conditioning on a lack of microwave detections can select particular spectra or noise realizations. The formal unit response to the blackbody spectrum and a thermal SZ null do not specify a radio or dust response.

## Stress tests

|Restriction or change|NVSS <5|NVSS ≥50|SUMSS ≥50|
|---|---:|---:|---:|
|All four controls|+0.379 ± 0.049|−1.456 ± 0.144|−1.428 ± 0.174|
|10′ S and I clearance at sources and controls|+0.381 ± 0.047|−1.254 ± 0.142|−1.438 ± 0.179|
|No other same-survey component within 6′|+0.374 ± 0.084|−1.273 ± 0.286|−1.210 ± 0.216|
|No neighbor within 3′, no ACT cluster within 10′, flux <500 mJy|+0.477 ± 0.044|−1.132 ± 0.157|−1.276 ± 0.177|
|Trim 0.5% each tail of paired T|+0.388 ± 0.037|−1.445 ± 0.117|−1.375 ± 0.145|
|Clip each paired difference to ±20 μK|+0.287 ± 0.028|−1.115 ± 0.093|−1.043 ± 0.122|

See [all sensitivity cuts](../results/radio_direct_check.csv), including separate Galactic caps, a morphology proxy from the major-axis flags, and mask edges. All selected faint NVSS sources fall in the compact proxy. The bright NVSS compact and remaining subsets give −1.198 ± 0.159 and −1.699 ± 0.182 μK respectively. Differences can reflect flux and selection. Sensitivity errors are conditional on observed cuts. Trimming changes the estimand.

## Reproducibility

[Extraction](../src/actx/radio_direct_data.py) uses the native WCS, pixel-center angular distances and pixel area weighting. Both offset and source use the identical map filter. Two independent mask rows bracket each selected pixel. An [audit](../src/actx/radio_direct_audit.py) checks catalog indices, masks for another 1,000 targets, 432 targeted components with 2,160 reference and target coordinates and 1,906 valid apertures using WCSLIB. The independent control coordinates agree within 2.1 × 10⁻¹⁰ arcsec. All map differences are within [stored precision](../results/radio_direct_precision.csv). [Audit results](../results/radio_direct_audit.csv). Both cached arrays also reproduced exactly from the raw inputs.

[Inference](../src/actx/radio_direct.py) assigns controls to the original target's 6° approximately equal-area sky cell. The four primary tests use a union of 418 cells, including zero mass where a sample is absent. Mean estimates, counts and deletion errors can also be reconstructed using just the [occupied cells](../results/radio_direct_block.csv). These errors differ slightly because the jackknife factor changes. Use 19,999 paired multinomial cell draws and 99,999 random block signs on numerator sums for each mean and on centered influences for the difference, followed by Holm adjustment. Spatially correlated signal across cells and skewness can affect this approximation. The largest individual cell carries 1.57% or less of any tested sample. All [six coarser grids](../results/radio_direct_coarse.csv) retain the signs, with as few as ten occupied SUMSS regions.

Using [the guarded environment](../research/storage.md), run the following from existing inputs.

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 256 -- bash scripts/reproduce.sh radio_direct_data radio_direct radio_direct_audit radio_direct_figures
python -I -S -B scripts/guarded.py --reserve-mib 96 -- bash scripts/reproduce.sh radio_direct_rebuild
```

The second call checks the full arrays without a second disk copy. The [next experiment](../research/radio_shell_plan.md) separates central and surrounding brightness relative to a wider background and tests whether beam scaling can account for the aperture dependence.
