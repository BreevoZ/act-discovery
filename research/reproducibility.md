# Reproduction checks

## 12 December 2026 · first offline run

Snapshot 5f5b7c3, investigations A–H, inside the named act-research environment. An isolated copy under the ignored workspace path .local/replay01 reused the verified raw files and the environment. It started with empty directories for intermediate products, results and plots. The driver was run in sequence. The operating environment sent SIGTERM during three stages with no cgroup OOM kill reported. Resumed from the affected modules, including use of the keyed checkpoint mechanism. Compared the **entire directories** against a preserved copy of the tracked outputs with diff -qr. All 64 files in results/ and all 20 files in figures/ matched byte for byte. This checks deterministic regeneration on one system. It cannot detect shared modeling or coding errors and does not test independent installations or reacquisition.

For a repeatable comparison from a Git snapshot, export it into a fresh directory *under the workspace*, link only the named environment and raw input cache, preserve reference output directories separately and run the driver with the offline stage. Use the same packages, compiler, locale, seeds and fonts for byte-level comparisons. Check numerical values where library or hardware versions differ. Consult the ledger before any transfer. The additional model stages are verified separately as recorded below.

## 12 December 2026 · independent CPU path for the pair and whole-catalog analyses

Exported def0f10 via git archive into .local/replay02 with initially empty output directories and linked only the local named Conda environment and raw input cache. Ran `bash scripts/reproduce.sh tests bridges catalog_model` end to end. 54 tests passed. All 18 tables regenerated, 15 byte-identical. The other three compare the accelerated reference against the CPU version, with identical dimensions, labels and missing values. Maximum absolute numeric differences after CSV rounding were 1.01×10⁻⁹ or less for sky_columns.csv, 1.01×10⁻¹³ or less for sky_comparison_spec.csv and 1.05×10⁻¹⁷ or less for sky_jack.csv. All columns passed an elementwise comparison with rtol 5×10⁻⁷ and atol 5×10⁻¹⁰. The CPU path is practical here and avoids requiring a particular GPU. In this configuration fewer CPU–GPU transfers could improve the GPU implementation.

## 12 December 2026 · extended CPU validation through L3

For 58914f1, extended the CPU reproduction using the regenerated I–J2 inputs and tables from the preceding check, under .local/replay03. All 81 tests passed. Ran sky_calibration through pair_images, window, outer and their figure modules. For a replay omitting stages A–H, run `python -m actx.measure --sample` before window_impact, which also checks overlaps with the X-ray targets. That file was initially absent in this separate run. Regenerating it and continuing sufficed. The default full driver already makes it. All 12 pair and catalog figure files matched byte for byte. Of 38 tables, 32 also matched byte for byte. The other six passed the same checks as above. In addition to the previous three, maximum absolute differences were 1.01×10⁻¹⁵ for endpoint_response.csv, 1.62×10⁻¹⁵ for forward_check_spec.csv and 1.01×10⁻⁵⁶ for sky_calibration.csv. No claim of independent data or independent model validation.

## 12 December 2026 · studies M through P3

Snapshot b411f2e, isolated replay under .local/replay04. Started from the verified inputs and named Conda environment, with wide_spec.csv, sky_fit.npz and sky_gram/ from the earlier CPU replay for the J2 training products. Rebuilt all of tests, neighbors, radius, mark_maps, mark_tests, members, optical_index and angular. All 107 tests passed in 6.07 s. Of the 42 result tables regenerated, 34 matched byte for byte. The remaining eight had matching shapes, labels and missing values and all numeric columns passed elementwise tolerances as above. Maximum absolute difference 4.58×10⁻⁸ for index_coefficients.csv and ≤10⁻¹¹ for each of mark_cov, member_checks, member_risk_checks, neighbor_cov, neighbor_means, neighbor_native and neighbor_stats. No plots included in this replay. The run took a little over seven minutes.

## 12 December 2026 · complete CPU regeneration through the original S3

Snapshot 8f464a1 ran from an isolated Git archive under .local/replay05 with an empty derived-data directory and only the raw inputs and dedicated Conda environment linked. Ran the complete offline pipeline through joint_thresholds and the plots in that snapshot. 128 tests passed. Wall-clock period 19:38–20:29 UTC including eight resumptions after interruptions with SIGTERM in the earlier stages. Continued on CPU using matching parameters, keyed checkpoints and the same snapshot. There were no cgroup OOM events. The original scripts and stage transitions are retained in Git. No raw inputs were modified. This checks the completed results and restartability of intermediate steps, not an uninterrupted run.

All **32** figure files and **189 of 203** result files matched byte for byte. No missing or extra files. The remaining 14 tables are precisely the six and eight listed in the previous two sections. Rechecked shape, labels, non-numerical columns, NaNs, infinities and all numerical values with rtol=5×10⁻⁷ and atol=5×10⁻¹⁰. All passed. Largest absolute difference 4.58×10⁻⁸ in index_coefficients.csv. This independently exercises the CPU sky model where the original catalog pipeline used cuBLAS. Many later analyses share products of this model.


## 12 December 2026 · through exact-count comparisons V1

The 657b830 archive in .local/replay06 used linked intermediates and copied outputs from the full CPU replay through S3, plus the same verified environment and raw inputs. Ran tests (151 passed), projected, stages first_aperture, redistribution, constrained, transferred, spectral and exact_count, then regenerated edge_figures and aperture_figures. All 264 result tables and 46 figure files in this archive were accounted for. All additional tables and figures matched byte for byte. The overall elementwise checks including older outputs were as above, with the same 14 numerical differences. No interruptions in these stages. This concerns repeatability of the calculation on the same inputs.

## 12 December 2026 · V2 and V3

Archive 4c3efb9 under .local/replay07, extending the CPU replay with tests, balance and tracers. Reused only previous regenerated intermediates and outputs, the named local Conda environment and verified raw inputs. All 167 tests passed in 7.76 s, and all 26 additional tables matched byte for byte. 276 of 290 result files identical and all 46 figures identical including earlier stages. The same 14 numeric tables passed label, shape, missing value and tolerance checks as before. No resume required.

## 12 December 2026 · ACT scales, sky covariance and V5 forecast

Replayed archive 8204e67 under .local/replay08 extending replay07. Ran tests (177 passed in 8.83 s), scales and tomography through tomo_validate with the portable CPU path. All 19 additional result files were identical, including the V4b null simulation summaries whose reference used GPU for two of the cohorts. Of 309 total result files 295 were byte-identical, and all 46 earlier figure files also matched byte for byte. The previous 14 tables again agreed element by element within the recorded tolerances and labels, missing values and shapes agreed. No stage required resumption.

## 12 December 2026 · complete V5–V6 and graphics

Replayed 9c36458 under .local/replay09, extending replay08 with tests, tomo_project, tomo_parts, tomo_ratios, tomo_shifts, zframe and rank_figures. Used the regenerated CPU intermediates and local act-research environment. 183 tests passed in 7.96 s. 308/322 tables and 58/58 figure files were identical, including all new tables and figures. The same 14 tables listed above agree in dimensions, missingness, labels and numerical tolerances. No interruptions.

## 12 December 2026 · five spectroscopic surveys and Planck

Replayed fad0cc2 under .local/replay10 extending replay09 with tests, conditional and planck. 194 tests passed in 9.76 s. All new tables were identical. The accumulated results agree in 347/347 files, 333 byte-for-byte, the other 14 in the prior tolerances, and all 58 figure files are byte-identical. No resumption needed.

## 12 December 2026 · common-sky residual tests

Archive 090f769 in .local/replay11 extended replay10. Ran tests (206 passed in 9.64 s) and all eight new Planck modules from planck_gap through planck_response. The extra 18 tables all agree byte-for-byte, including both the sign and mode simulations. Of 365 accumulated tables 351 are identical, the prior 14 match in dimensions, labels, missingness and numerical tolerances. All 58 figures are identical. No interruptions.

## 12 December 2026 · mask and lag controls through X4

Replayed b2b22ae in .local/replay12 by extension of replay11. Ran 211 tests in 8.97 s, repeated planck_scan and planck_response after generalizing those routines, and ran planck_checks through planck_dual. All twelve additional tables are identical and the two amended methods reproduced their outputs. 363 of 377 accumulated tables are byte-identical and the 14 earlier tables match in dimensions, labels, missingness and numeric tolerances. 58 of 58 graphics unchanged. No interruptions.

## 12 December 2026 · cross-instrument transfer and graphics

Archive a4bda0d in .local/replay13, continuing from the independently regenerated inputs of replay12. Ran 215 tests (9.65 s), transfer_sky and planck_figures. The shell exited 143 in transfer_validate with no cgroup OOM event, then completed after restarting from that module, through the rest of the stage and figures. All new tables and six PDF/PNG pairs reproduced byte-for-byte. There are 376 byte-identical tables of 390 and all 70 graphics are byte-identical. The same 14 prior tables still agree in labels, shapes, missingness and numerical tolerances. All stages CPU-only in local act-research.
