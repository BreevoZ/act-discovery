# Spectral selection extends to fainter objects and is concentrated near ACT mask centers

14 December 2026 · Z75a–c · [Brighter sample](radio_spectrum.md) · [Faint protocol](../research/radio_fainter_plan.md) at ec4f32e · [Disk deletion protocol](../research/radio_overlap_plan.md) at babf027

**At 18–30 mJy, increasing the observed 843–1400 MHz index by 0.5 predicts about 9 percentage points less ACT source-mask clearance in each strip.** Both slopes pass the test specified after seeing stronger effects for brighter objects. Among the survivors, the standard Compton y slope is negative in both areas. Only the southern one passes the simultaneous criterion. The northern estimate weakens markedly in closer radio pairs.

A separate geometric test addresses where the information comes from. In the 30–300 mJy comparison, after removing all disks centered within 40″, residual flat-minus-steep **rejection** contrasts are +0.64 ± 2.31 and −1.44 ± 1.80 percentage points. Classifying every rejected position by only its nearest mask center gives an apparent deficit of roughly four points in the remaining rejections. Explicitly modeling shared coverage explains much of the difference.

## A new flux interval

Use the [Z74 reciprocal matches, footprint and map measurements](radio_spectrum.md). Keep 18 ≤ F1400 < 30 and 20 ≤ F843 < 500 mJy. There are 1,561 components in the south and 1,745 in the north. At the same 15″ match radius, four rigidly rotated comparisons give an average combined count of 3.75. [Rotations](../results/radio_fainter_rotations.csv)

Require at least two eligible offsets. With 24′ mask controls, median measured α is −0.864 and −0.737 and the median propagated errors are 0.127 and 0.142. Clip α to [−1.6, 0.6], affecting 19 and 9 entries. Use this continuous score divided by 0.5, with a nuisance slope for log F1400 and separate intercepts by 18° RA sector and flux interval (edges 18, 21, 25 and 30 mJy). The first two rows below measure center minus 24′ control clearance in percentage points (pp), the next two measure paired 2.1′ y with 12′ controls in 10⁻⁶. Use seven spatial partitions and a new four-test two-sided family as in the [specified analysis](../research/radio_fainter_plan.md).

|Strip|Outcome|N|Slope per Δα = 0.5 ± SE|Simultaneous interval|
|---|---|---:|---:|---:|
|South|S clearance (pp)|1,560|−8.98 ± 1.60|[−15.94, −2.02]|
|North|S clearance (pp)|1,745|−8.99 ± 1.41|[−13.26, −4.72]|
|South|Survivor y|1,303|−0.449 ± 0.085|[−0.799, −0.098]|
|North|Survivor y|1,463|−0.189 ± 0.076|[−0.466, 0.088]|

[Tests](../results/radio_fainter_test.csv) · [Estimation sample](../results/radio_fainter_support.csv) · [Grids](../results/radio_fainter_grid.csv) · [Deletions](../results/radio_fainter_delete.csv). SE use 6° RA regions. Coarsening leaves at least eight regions for these slopes. The intervals remain approximate. Flux ranges are disjoint but sky and instrument are shared. Prior maps and single-frequency analyses influenced this test. The brighter continuous-index fits in the table files are exploratory, with marker primary = 0. They give S slopes −19.54 and −16.82 pp, and y slopes −0.333 and −0.469.

![Binned trends and spatially adjusted slopes in the fainter component sample](../figures/radio_fainter.png)

Top panels show [unadjusted means](../results/radio_fainter_bins.csv) with regional SE. The dashed line marks the previous flat threshold. Primary inference uses the continuous score. Filled markers below use simultaneous intervals and open ones show diagnostics ±1.96 SE. [PDF](../figures/radio_fainter.pdf)

## What survives alternative selections?

* Control-only S slopes are +0.02 and +0.89 points. Tightening matching to 5″ gives −9.6 and −9.8 points in the paired contrast. Limiting to two unresolved flags gives −10.2 and −10.9. Restricting to α < −0.5 weakens the slopes to −2.9 ± 2.1 and −4.4 ± 2.0 points. A global slope averages over a visibly nonlinear response.
* The paired y result in the south is −0.442 with a 5″ match and −0.489 in the unresolved subset. In the north these are −0.037 and −0.102. Removing components near ACT clusters gives −0.416 and −0.216. Using 1.2′ apertures gives −0.554 and −0.474. For the CIB-deprojected y at 2.1′ the slopes are −0.444 and −0.152. For triple deprojection they are −0.210 and −0.098. The 2.1′ temperature slopes are −0.09 ± 0.66 and +0.32 ± 0.55 μK. [All checks](../results/radio_fainter_main.csv)
* The very short spectral lever arm and the dual flux cut are important. Large positive indices at the low end in 1.4 GHz flux are excluded. The southern result at F843 ≥ 25 mJy is −0.574 ± 0.117 and the northern one −0.105 ± 0.120. There is neither a universal calibration from α to microwave y nor a clean separation of radio emission, environment and selection. The y map can have negative response to foregrounds. We have no inference of negative thermal pressure.

## Where exactly is a rejection?

Reverse the sign for this section so that a **positive** contrast means more rejected positions. Use the [minimum disk representation](exclusion.md) of S. An association is the presence of a disk center within 40″ at the previously adopted [half-pixel correction](radio.md). Keep only the original native mask for rejection. Even with the translation the center pixel itself must be well inside the 3.7′ aperture. An associated position fails. The converse need not hold.

There are 386 and 440 such associations at the 30–300 mJy positions, including 104 and 130 with several possible centers. In the 18–30 mJy sample there are 82 and 103. The flat-minus-steep **matched** contrasts at 30–300 mJy are +40.97 and +32.15 pp. Splitting by the nearest A and B [lattice classes](lattice.md) gives +22.19 and +18.77 in the south and +16.62 and +15.53 in the north. This association includes multiple-disk components. A nearest label is sensitive to the center definition. The corresponding matched inpainting differences are +4.94 and +3.36 pp, with no centered inpainting hits in the faint 40″ comparison. [Mask positions](../results/radio_fainter_audit.csv) · [Partitions](../results/radio_fainter_sites.csv) · [Spatial checks](../results/radio_fainter_site_grid.csv)

## When a second disk would already have masked the position

Let D be any S rejection, M the presence of a match, and B rejection after deleting every matched disk for **this position only**. A position can satisfy both M and B. For the same binary or continuous contrast throughout,

$$D=M+B-MB,\qquad D-M=B-MB,\qquad D-B=M-MB.$$

Screen all minimum-cover centers within 3.7′ + 2.97′. Enumerate their failed native pixels and intersect each list with the measurement cap. Verify the spherical distances with both haversine and vector atan2. Only then assign the matching position. All 41,685 footprint-eligible center or offset tests agree with the earlier native-mask decision. Of 826 matched brighter component positions, **81 would still fail** if all the matching disks were removed. The corresponding count is 31 of 185 fainter positions. No masked temperature is imputed. [Code](../src/actx/radio_mask_overlap.py) · [Counts](../results/radio_fainter_cover.csv)

|Contrast in pp|All D|Matched M|Shared MB|Unique M − MB|Remaining B|
|---|---:|---:|---:|---:|---:|
|South 30–300, flat − steep|36.67|40.97|4.95|36.02|+0.64 ± 2.31|
|North 30–300, flat − steep|28.13|32.15|2.58|29.57|−1.44 ± 1.80|
|South 18–30, per Δα = 0.5|8.98|7.75|1.64|6.11|+2.87 ± 1.44|
|North 18–30, per Δα = 0.5|8.99|8.54|1.58|6.96|+2.03 ± 0.93|

All terms include the same offset subtraction. Check each identity on every regional deletion. A simple approximation weights the match by the fraction of its local controls that pass, leaving out a control when it is itself the query. The measured unique term minus this approximation gives −1.17 ± 1.59 and +0.70 ± 1.15 points in the brighter group, −0.33 ± 0.62 and −0.67 ± 0.62 in the fainter. Ordinary competition for coverage is a plausible explanation of the bright unmatched deficit. The fainter B slopes warrant scrutiny, although their maximum SE over spatial partitions reach 1.63 and 1.16 pp and the experiment is exploratory. [Terms](../results/radio_fainter_overlap.csv) · [Deletion grids](../results/radio_fainter_overlap_grid.csv)

![Contribution of shared ACT exclusions and remaining rejection under alternative matching rules](../figures/radio_mask_overlap.png)

“Other” denotes B including jointly rejected positions. The lower panels vary the deletion rule. “Island” removes the whole connected mask component of a match, including possibly unrelated sites. Bars show ±1.96 SE with 6° regions. [PDF](../figures/radio_mask_overlap.pdf)

At 120″ the remaining terms are −0.51 and −1.88 points in the brighter group and +2.52 and +1.41 in the fainter group. Removing entire connected components gives −4.34 and −3.29 for the brighter objects. This procedure can remove chance overlaps together with the associated disks. Using only required centers or excluding rows with any relevant disk in a component requiring optional sites changes little at 40″. The latter removes just 18 anchor records across the four fits. Inference is conditional on the grid, model and certified cover. Distinct disks need not identify different physical sources.

## Verification and reproduction

Follow the [storage procedure](../research/storage.md) and keep both readers active. Use the [verified radio tables](../research/radio_inputs.md), earlier Z65 and Z73 checkpoints and [Z44 files](exclusion_method.md). These eight stages cover Z74–75.

~~~bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh \
  radio_spectrum_data radio_spectrum radio_fainter radio_fainter_rotations \
  radio_spectral_sites radio_mask_overlap radio_spectral_bins radio_spectrum_figures
~~~

The optional radio_spectrum_rebuild stage checks both signed joins by re-reading the compressed catalogs. Each matched the stored array digest. A variable shadow in the first reporting loop stopped execution after saving the southern join. All 18 arrays of that preserved attempt match the corrected version. A diagnostic with separate resolution flags lost rank on deleting one northern sector because just one SUMSS resolved survivor remained in the whole faint northern sample. Both strips now use the joint unresolved indicator in that sensitivity fit. Primary definitions were unchanged. [Regression checks](../tests/test_stratified.py) · [Native overlap checks](../tests/test_radio_mask_overlap.py). The 27 table and figure hashes reproduced and 1,278 tests passed through d8fdc37.
