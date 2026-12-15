# Disk-safe operation after WSL recovery

On this installation the project and the cold archive both consume Windows D. WSL's reported filesystem headroom does not measure usable host space. Keep the Windows recovery tools and the cold archive unchanged. Do not repeat maintenance, extraction of the full lensing archive, or creation of another replay tree. The project has an existing Conda prefix and all necessary public inputs.

## Two independent checks of Windows free space

The launcher imports the reviewed recovery interlock only after matching its pinned SHA-256 and configured 80 GiB warning and 50 GiB stop thresholds. Start both independent foreground Windows DriveInfo sessions from the project root in WSL with Windows interop. Use the command below in one shell and append `--spare` to the same command in another. Keep both attached. Each exits after 24 hours. Verify fresh measurements before running jobs. The local CSV files retain D, C, minimum free D, generation and accounting metadata in approximately one-minute windows, with immediate rows at status changes. Stop the readers with Ctrl+C after the last job exits.

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --watch
```

Run one bounded batch at a time in a separate shell, for example

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 32 -- python -I -S -B scripts/storage.py --record
python -I -S -B scripts/guarded.py --reserve-mib 128 -- bash scripts/reproduce.sh dipole_resume
```

Set the reservation above the estimated peak incremental disk use including temporary files, caches, logs and atomic staging files. It checks admission only. The pinned guard and the stream must both report D at or above 80 GiB plus that amount for a new batch, and C must have at least 8 GiB free. The pinned query repeats after each second of work. D below 80 GiB warns, D below 50 GiB or C below 8 GiB blocks. A hard capacity violation seen in a stream latches it until review. Repeated or missing frames cannot count toward revalidation. A new launch without a valid stream is denied with exit 75.

### Authorized recovery from reader loss

* Each attached supervisor requests a fresh line from its own Windows process every two seconds. It rejects data aged six seconds from request, malformed replies and a dead process. A closed request pipe ends the reader. A new generation must supply two measurements before serving healthy data. After a premature exit or timeout the supervisor independently probes D before retrying, with backoff and a limit of five failures in one minute. The two servers use different same-user Unix sockets. An available lower measurement or hard veto on either wins.
* A missing selected reader, a generation change or a failed independent probe causes the pinned monitor to stop the whole calculation group. No retry executes the command a second time. If both listeners disappear during work, the wrapper can own one temporary foreground reader for the rest of that batch. At admission restore attached monitoring separately. Do not detach workers, change process groups or start another batch while a job is paused.
* For a transient telemetry pause only, the 13 December user instruction authorizes the wrapper to request continuation from the pinned monitor. Require two distinct healthy requests from one generation **after** the stop. Each needs an independent successful D query, the original 80 GiB plus reservation and the C floor. A hard low reading, cancellation or more than 40 s without recovery disables automatic continuation. In that case stop work, report the last durable checkpoint and preserve the stopped group. Never send SIGCONT to the job. Follow the original recovery instructions for a manual request to the verified guard after the fault is resolved. No changes to Windows, WSL settings, the external interlock or Conda base.
* The Windows reader and one-shot probe are separate processes using the same host API. Protection is sampled. The monitor cannot prevent already submitted I/O, writes by other processes, WSL termination or loss of the guard process itself. Keep output units small. Foreground reader exits, restarts, pauses and completed checks are recorded in `.local/disk/events.log`. A killed supervisor may leave no last line. Check the live sockets before continuing. Test the recovery path with `python -I -S -B tests/live_guard.py` as a guarded command. This uses isolated sockets, a short-lived read-only PowerShell reader and a recording signal handler in the missing-session test. The automated offline suite covers synthetic threshold cases.

The WSL driver also checks the running wrapper. As conservative floors for bulk operations it requires 40 GiB reserved for a complete offline rerun (the cold archive alone represents 42,489,303,500 uncompressed bytes), and 47,684 MiB for a full fetch. A new full run may require substantially more. These floors do not authorize additional downloads. The transfer ledger includes past reservations and stays unchanged. Outside WSL the driver is unchanged except for new stages. The wrapper is specific to this Windows installation. For replication on another machine use the corresponding module invocations in the driver with storage checks appropriate to the real host.

## Accounting

The snapshot in `.local/disk/space.jsonl` measures all allocated project blocks with a sorted inode walk including hidden directories. Count hard-linked files once, charge the first path, never traverse symlinks. The compact summaries are separate from other velocity products. Existing replay01–22, including all files retained after cleanup, have a separate category. The tmp and cache trees include compiler, plotting and CUDA writes. The ledger, logical file lengths, original .gzpart input bytes, host archive totals and virtual disk length are additional diagnostics, never added to inode counts. Deleting Linux files does not guarantee that D space increases.

At 04:52 UTC on 13 December the project allocated 80,513,630,208 bytes including 47,188,578,304 raw, 9,070,419,968 prior replays, 14,381,101,056 other derived, 8,509,841,408 velocity and 8,134,656 new compact. The archive external to the project on D measured 21,911,591,851 bytes. The two remaining core and session backups on C totaled 1,927,499,776 bytes. No backup contents needed. The WSL image length was 263,572,160,512 bytes. D had 96,542,179,328 bytes free. The 48,812,006,195 charged download bytes leave 187,993,805 under the stricter internal limit. No new science downloads.

## Recovery products

The `dipole_resume` stage uses Z1 samples, the sky-shift flags, original aperture tables and scores, calibration, and 212 existing main charts. For a fresh build, after the velocity, blackbody and ILC stages first run the sky_shifts, gradients (main), and gradient_inject modules. Never overwrite a damaged sky cube with a new one. The two compact modules compute region sums in memory from intact checkpoints where present. Each small file has input signatures. A stale key or a corrupt array is an error. Investigate before ever replacing a checkpoint. Temporary and destination files are on the same filesystem and the containing directory is synced. Output tables are independent of the source choice apart from the source column of the provenance table. No second full-resolution chart or displacement cube is required.

## Reusing the recovered products

On this machine the following command reads compact checkpoints, verifies their signatures against the expected inputs, and regenerates the Z3b through Z6 summaries and illustrations. Use a fresh live reader and a healthy admission before executing. The reservation includes plotting, output staging, logs and cache overhead. A fresh end-to-end computation from raw files has different requirements.

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh dipole_resume dipole_diagnostics selection_planck selection_optical foreground_pairs random_lensing completeness_figures
```

Data dependencies include the original ACT lensing archive, N lensing and mark tables, X Planck products, and the existing public DESI and SDSS catalogs. See [the results note](../reports/completeness.md) and the corresponding protocols. On 13 December at 05:37 UTC this replay and the environment and test checks ended with 80,573,849,600 allocated bytes across the project, including 59,379,712 compact bytes. D was 96,545,341,440 bytes free. These values describe that run only. Check the active Windows readings and use the host accounting script for new work.

Further compact stages on retained checkpoints, also under the verified live Windows guard, are

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh depth_contrast weight_transfer cmass_prediction cmass_projection cmass_sky alias_slice alias_pairs cmass_figures thinning
```

These expect the Z6 products listed above. They reuse grouped catalog sums, ACT and PR4 inputs, the recovered Conda prefix and the local C++ compiler setup. The position and line calculations verify the original selections and manifests. Use the same file versions as the corresponding Git checkpoint. Never change the code to bypass a digest mismatch. The Z8–Z10 results are in [the foreground analysis](../reports/foreground.md).

After the Z8 grid and the verified Z11 regional summaries are in place, check the [conditional pressure and lensing results](../reports/companions.md) with

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 128 -- bash scripts/reproduce.sh coherence companion coherence_figures cluster_partition
```

These stages verify the stored checksums or create compact per-area summaries from the original CMASS and DESI catalogs, lensing archive, Planck products and DR6.02 maps. Z11 used about 34 MB of additional compact summaries in total. D had 96,544,542,720 bytes free and C had 113,433,165,824 free at 06:43:08 UTC.

The Z11c cluster partition adds 2.5 MB of compact products, including four bit maps in the order of the fixed grid. It requires the two existing DR6 and eRASS1 catalogs and reproduces the ten earlier full and strict mask scatter matrices before reduction on a fresh run.

For [redshift width, cluster incidence and extra companions](../reports/width.md) with the Z1 aperture tables, catalogs and Z12 summaries in place, use

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh companion_width width_xray width_union width_figures
```

The analysis stages validate the compact signatures before use and can construct missing Z12 summaries from the earlier inputs. They added less than 6 MiB of compact data. At 07:22 UTC the host D reading was 96,544,190,464 bytes free.

The [four-spectrum analysis](../reports/quartets.md) uses the Z1 tables, original masks, maps and spectroscopic catalogs. The damaged historical ELG cube is not used. With the host watcher verified, the guarded named stages are

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh quartet_data quartet quartet_simulation quartet_bound bound_simulation bound_coverage
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh quartet_exception exception_simulation elg_quartet_data elg_quartet quartet_figures
```

The quartet_data and elg_quartet_data stages validate small membership and aperture archives or build them in place from checked input files. Together these add 51,277,824 bytes to compact storage. Numerical tables, the native cache, tests, Git and illustrations also count in the project ledger. No sky-sized output arrays or new reproduction trees. Whole project 80,723,451,904 bytes at 08:03:50.

The [disjoint sign analysis](../reports/disjoint.md) uses archival Z1 spectra and apertures, six input spectroscopic catalogs and the ACT cluster catalog. With the live guard and all inputs present, use

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 128 -- bash scripts/reproduce.sh disjoint_data disjoint disjoint_north disjoint_simulation disjoint_figures
```

The signature-checked regional summaries add 2,179,072 allocated bytes. The northern and simulation stages need only in-memory intermediates. As of 08:22:39 UTC, D free 96,543,981,568 bytes and whole project 80,729,014,272 bytes.

For the ACT depth transfer after the local pair stages, use the following guarded command under the monitors. All eight new compact files together used 245,760 allocated bytes on this machine. The table stage verifies the original full-sample values, errors and t statistics before writing.

```bash
python -I -S -B scripts/guarded.py --reserve-mib 160 -- bash scripts/reproduce.sh pair_depth pair_depth_figure
```

With the original Z1 samples, score files, temperature and y aperture tables, Z2 blackbody apertures, manifests and matched earlier CSVs in place, the [Z17 profile tests](../reports/velocity_shape.md) run under the two readers with

```bash
python -I -S -B scripts/guarded.py --reserve-mib 160 -- bash scripts/reproduce.sh velocity_shape_data velocity_shape velocity_shape_signs velocity_shape_simulation velocity_shape_coarse velocity_shape_spectral velocity_shape_figures
```

The moments are stored separately by tracer and simulations by design in the compact velocity_shape directory. These used 2,281,472 additional allocated bytes before Git, tables and figures. Sign draws and sky arrays are processed in memory.

For [Z18](../reports/velocity_magnitude.md) also retain the valid Z1 offsky_lrg and mask_offsets_lrg archives plus the original DESI LRG catalogs. The driver verifies inputs and the compact cache signatures. With both readers attached and the project environment activated, run

```bash
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh velocity_magnitude_data velocity_magnitude magnitude_shift_data magnitude_shift magnitude_selection_data magnitude_selection magnitude_simulation magnitude_galaxy_data magnitude_galaxy_stats magnitude_figures
```

The measurements reuse the LRG plate in memory. The extra compact summaries occupy 10,878,976 allocated bytes. Each tracer, model group and mask uses existing data or a new atomic summary. No full-sky intermediates or displaced plates are produced. The simulation and offset sign tests process small batches in memory.

For [Z19](../reports/shell_motion.md) and [Z20–21b](../reports/shell_selection.md), retain the Z1 and Z2 catalog, proxy and map products, the full raw DESI and BOSS inputs and the intact LRG sky plate. With both readers running, use

```bash
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh shell_data shell_optics shell_sky shell_displaced shell_offset shell_sensitivity shell_balance_data shell_balance_optics shell_balance_sky shell_pair_data shell_pair_stats shell_condition_data shell_condition_stats shell_poisson shell_injection shell_figures
```

The cached replay validates and reuses region signatures. With the original inputs available, building new compact measurements streams map strips for ELG and CMASS and saves only the scores. Leave the old truncated ELG plate untouched. The extra shell_motion directory, including balance, pair forecast and target permutations, uses 68,562,944 allocated bytes. Native reassignment buffers are bounded by the in-memory number of candidates. The largest observed cell had 122,732,871. No output scales with the full list of galaxy triples. On 13 December at 17:13:35 UTC, the project used 80,854,061,056 bytes including 286,732,288 in compact summaries, 9,070,419,968 in prior replays, and 172,032 in temporary files. D and C had 96,548,880,384 and 119,418,847,232 bytes free. The transfer ledger remains 48,812,006,195.

For [Z22](../reports/patch_velocity.md), keep the Z1, Z2 and Z19 assets. With the foreground readers attached and environment active use

```bash
python -I -S -B scripts/guarded.py --reserve-mib 160 -- bash scripts/reproduce.sh patch_data patch_stats patch_simulation patch_figures
```

The 220 regional designs, combined moments and responses to continuous angular modes use 25,079,808 compact bytes. The calculations use the existing sky samples with no new map extracts. A cached replay checks every input signature and the baseline match. The 17:29:54 UTC project inventory recorded 80,881,754,112 allocated bytes with 96,548,880,384 free on D.

For [Z23](../reports/angular_pair.md) keep the Z1–2 LRG and velocity_shape assets. The graph fits operate within single sky areas and persist 36 signed batches of six regions plus a noise summary (13,905,920 bytes). With both foreground monitors and the project environment use

```bash
python -I -S -B scripts/guarded.py --reserve-mib 160 -- bash scripts/reproduce.sh angular_pair_data angular_pair_stats angular_pair_noise angular_pair_density angular_pair_figures
```

The 17:46:03 UTC project inventory gave 80,897,196,032 allocated bytes with 96,540,663,808 free on D.

For [Z24](../reports/even_bound.md) and its [regional](../reports/regional_errors.md) and [mask](../reports/mask_orientation.md) checks, retain Z1–2, the Z5 Planck shifts, Z18–19 displaced sky products, the Z23 region tables and the DR6.02 source, inpainting and footprint masks. After activating the project Conda environment and verifying both host readers use

```bash
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh even_bound_data even_bound_sky even_bound_stats even_offsets even_offset_stats even_sign even_sign_simulation even_curve even_bound_noise even_sign_transfer even_sign_central even_sign_direct even_gaussian even_strict even_sign_bias even_sky_checks even_mask even_mask_rotation even_mask_thin even_mask_stats even_figures
```

The final mask stages use even_mask_exact for the stable solver. A fresh run and a run resuming c9a13e0 use the same small-cell direct calculation. Earlier large cells from the interrupted sweep can be reused if their version, content and block identities pass. New mask bits, summaries, optical score arrays and small simulation checkpoints all live under the compact even_bound directory. The reproducibility run revalidates and reuses those units. It does not require a second survey or map copy.

For the [prospective error check](../reports/regional_floor.md) reuse the same assets with

```bash
python -I -S -B scripts/guarded.py --reserve-mib 128 -- bash scripts/reproduce.sh regional_trials regional_floor_figures
```

At 19:08:52 UTC the project used 80,980,312,064 allocated bytes. Compact velocity summaries were 400,433,152 bytes, 74,715,136 more than at 17:46:03. Windows D reported 96,499,593,216 free. The public science data ledger was unchanged at 48,812,006,195 bytes. No additional sky transfers or replay directories were used.

## Z25 · Label identity, regional gains, cluster and direct weights

Use the [Z25 report](../reports/velocity_square.md) and [gain derivation](../reports/square_gain.md). Keep the original Z1 catalogs, proxies, center aperture arrays, mask flags, the intact LRG displaced sky plate, ACT and eRASS1 catalogs and the original local component maps including the B range data. Leave the partial ELG cube untouched. Never create another sky cube. Check both foreground readers and activate the guarded project Conda environment as above. The commands below assume existing local science inputs. Split into named stages if interrupted.

```bash
python -I -S -B scripts/guarded.py --reserve-mib 448 -- bash scripts/reproduce.sh velocity_square_lrg velocity_square_sky_lrg velocity_square_stats_lrg velocity_square_cmass velocity_square_sky_cmass velocity_square_stats_cmass velocity_square_elg velocity_square_sky_elg velocity_square_stats_elg square_gain square_gain_mock square_cluster square_cluster_stats square_offset square_offset_stats square_local square_local_stats square_figures
```

The first three sample sequences retain only compact optical columns and regional moments. Maximum combined budget for dense edge matrices and row tiles is 7 GiB RAM in addition to other arrays and Python. There are no such matrices on disk. Gain tests use signed scores. Cluster fits retain Boolean membership and small sums. Offset stages stream ELG and CMASS in fresh per-area chunks if the derived checkpoints are missing, verify central values and write summaries only. The direct regressions are reduced by QR and verified against direct residuals. Signature or digest failures halt the batch. From the existing Z24 state to the end of Z25 the compact allocation grew from 400,433,152 to 656,027,648 bytes. The 448 MiB reservation covers that growth and room for tables, plots and staging in this configuration. Actual live readings govern admission. On 13 December all 18 stages replayed from validated local checkpoints with a 192 MiB reservation. All 25 tables and eight plot files matched the earlier checksums. Full tests passed, 540.

## Z26 · Spectroscopic distance shape

See the [ACT and X-ray analysis](../reports/cylinder_shape.md) and [conditional moments](../reports/slice_shape.md). Keep both host readers and use the activated, guarded Conda environment as above. Use the existing catalogs, ACT mask and aperture data and displaced LRG plate. The CMASS offset calculation uses verified local map strips if its regional summaries are missing. It leaves the partial ELG plate untouched. The following sequence assumes all original survey inputs, Z1 and mask products are available and have passed validation.

```bash
python -I -S -B scripts/guarded.py --reserve-mib 384 -- bash scripts/reproduce.sh slice_validate cylinder cylinder_sky cylinder_stats cylinder_xray cylinder_controls cylinder_offset cylinder_offset_stats cylinder_scales slice_falsification cylinder_figures
```

The native cylinder code uses a three-dimensional cell index in RAM. Only a nine-column optical summary for the unperturbed angles and the smaller regional sufficient statistics are checkpointed. The perturbations share center rows and return no new lists of pairs or per-center archives. Compact allocation grew from 656,027,648 to 867,753,984 bytes. In a repeat starting from the signature-checked checkpoints a 192 MiB reservation sufficed. All 30 output files reproduced bytewise. The full suite passed, 584 tests. Keep the external guard and stricter local floor in force. A fresh build of the earlier sky inputs would have different storage requirements.

## Z27 · Radial response and rotated controls

Use [the conditional calculation](../reports/radial_method.md) and [the measurement report](../reports/radial_response.md) with the original verified spectroscopy, Z26 summaries, ACT and eRASS1 catalogs and the source and footprint masks. Keep the same two live readers and guarded Conda configuration. With the previous inputs available, reproduce the following stages.

```bash
python -I -S -B scripts/guarded.py --reserve-mib 128 -- bash scripts/reproduce.sh slice_response slice_response_repeat cylinder_bands cylinder_band_stats cylinder_north_bands cylinder_bearing cylinder_bearing_stats bearing_masks bearing_mask_stats radial_figures
```

The rotation calculation evaluates all 48 directions within each area and stores only regional sums and audits. The compact tree grew to 879,005,696 bytes. No map copies, downloads or replay trees. A repeat from the verified summaries matched all 12 tables and eight plot files by SHA-256. The full test suite passed, 614 tests. The 128 MiB reservation applies to these stages with the existing inputs.

## Z28 · Moving optical boundaries and microwave annuli

[ACT experiment](../reports/moving_radius.md) and [directional method](../reports/moving_direction.md). Use the same guarded Conda environment, two attached host readers, original DR6.02 products, masks, B belt and verified Z26 optical inputs. This sequence uses the local map checksums even when starting from compact summaries.

```bash
python -I -S -B scripts/guarded.py --reserve-mib 128 -- bash scripts/reproduce.sh moving_radius moving_stats moving_mask moving_mask_stats moving_sign moving_sign_sim moving_figures
```

Use at most three concurrent area patches for the native and refined runs. The row prefixes, per-center profiles and pair indices stay in RAM. Every six native areas share an atomic compact checkpoint. The compact tree grew by 21,045,248 bytes from Z27 to 900,050,944. Repeating the seven stages from validated records reproduced all 11 tables and eight plot files bytewise. 661 tests passed at this checkpoint. No new sky products, replay trees or transfers.

## Z29 · Attribution of the optical radius response

[Layer decomposition](../reports/radius_layers.md). With the Z28 and previous inputs in place, use the same two host readers and verified Conda environment.

```bash
python -I -S -B scripts/guarded.py --reserve-mib 96 -- bash scripts/reproduce.sh radius_layer_sim radius_parts radius_layer_stats layer_figures
```

The calculation reconstructs disjoint optical layers from cumulative statistics in memory. It keeps the small matrix sums every six areas after checking the original estimates. Compact allocation at this checkpoint was 909,144,064 bytes (9,093,120 additional). Replaying from validated summaries gave five tables and six figure files bytewise. The full suite passed, 681 tests. No new science transfers or copies of maps.

## Z30a–b · Synthetic centers and balanced environments

[Random positions](../reports/random_radius.md) and [optical balance](../reports/radius_balance.md). Requires the earlier Z16 pilot coverage and Z28 LRG stages. Use both Windows readers and the existing project environment.

```bash
python -I -S -B scripts/guarded.py --reserve-mib 160 -- bash scripts/reproduce.sh random_centers_pilot random_centers_complement random_radius_pilot random_radius_stats_pilot random_radius_complement random_radius_stats_replication random_radius_figures radius_balance radius_balance_stats radius_balance_figures
```

The first two stages check both caps of realization 0. The complementary mask is bit packed. The next two measure and summarize the pilot. The complementary analysis uses the remainder, then combines the two at regional level. Balance refits using the combined sample and verifies the original galaxy matrices in each area. The new stages store only sufficient statistics in six-area batches. Replaying these ten stages from validated summaries gave all 13 tables and eight graphics bytewise. The full suite passed, 692 tests. Compact allocation 924,409,856 bytes (15,265,792 additional). No new public transfers, full sky or replay products.

## Z30c · Continuous optical calibration

After Z30b, use the existing project environment and Windows readers for the [depth analysis](../reports/radius_depth.md).

```bash
python -I -S -B scripts/guarded.py --reserve-mib 128 -- bash scripts/reproduce.sh radius_depth radius_depth_stats radius_depth_changes radius_depth_figures
```

These reuse the validated random masks and previous optical inputs. A fresh calculation checks prior environment responses before accepting each batch. Compact allocation 926,875,648 bytes (2,465,792 additional). All five tables and four graphics reproduced bytewise from the saved regional summaries. The 710 tests passed.

## Z31 · Pair-density field and ACT

[Estimator](../reports/pair_field_method.md) and [measurement](../reports/pair_field.md). Use both host readers and the existing project environment. Requires earlier Z1 centers, Z16 and Z30 random masks and Z28 maps.

```bash
python -I -S -B scripts/guarded.py --reserve-mib 224 -- bash scripts/reproduce.sh pair_field_catalog pair_field pair_field_simulation pair_field_stats pair_field_checks pair_field_figures
```

The preflight checks source hashes and reconstructs the angular and radial index (851,432,884 bytes in memory). A fresh measurement rebuilds the index for workers sharing input data, limits map operations to 12,000 anchors at a time and stores regional sums in four-area files with version and digest checks. No list of pairs or map copies. The 54 compact files allocated 52,428,800 bytes (compact total 979,304,448). Replay from the validated summaries gave 11 tables and six graphics bytewise. All 740 tests passed. No new public transfers.

## Z32 · Pixel transpose, transfer and displacements

[Measurement](../reports/pair_spectrum.md) and [method](../reports/pair_spectrum_method.md). Requires the Z31 primary summaries and Z2b calibration charts. Keep both Windows readers and the existing Conda project environment.

```bash
python -I -S -B scripts/guarded.py --reserve-mib 224 -- bash scripts/reproduce.sh pair_displacement pair_spectrum pair_angle pair_spectrum_simulation pair_fine pair_fine_cal pair_fine_stats pair_spectrum_figures
```

Template and map operations stay in memory in four-area batches on four workers. The two template runs saved 34,291,712 and 4,870,144 allocated bytes. Nine rows of overlapping 8° charts added 19,570,688 bytes. No uncompressed map or per-anchor product is written. The total compact allocation reached 1,038,036,992 bytes. All eight stages replayed from verified summaries with 17 tables and six graphics unchanged by hash. 776 tests passed. No science transfers.

## Z33 · Single-source profile transfer

[Measurement](../reports/member_profile.md) and [method](../reports/member_profile_method.md). Use the existing ACT maps, Z31 and Z32 inputs and the same two active Windows readers and project Conda environment.

```bash
python -I -S -B scripts/guarded.py --reserve-mib 160 -- bash scripts/reproduce.sh member_projection member_simulation member_stats member_injection member_partition member_figures
```

The first projection used three areas at a time, with 48-row strips of galaxy counts in memory. The 72 groups used 35,397,632 allocated bytes. No uncompressed map or large simulation files were saved. The compact tree reached 1,073,434,624 bytes. Verified all 12 tables and six graphics by SHA-256 and ran 803 tests. The public-input ledger remained 48,812,006,195 bytes.

## Z34 · Selection mark profiles and the missing-source experiment

[Results](../reports/member_marks.md), [method](../reports/member_marks_method.md), [calculation](../reports/member_selection.md). Keep both Windows readers and the dedicated project Conda prefix. Requires Z33 and its parent inputs.

```bash
python -I -S -B scripts/guarded.py --reserve-mib 352 -- bash scripts/reproduce.sh member_marks member_mark_projection member_selection member_mark_stats member_mark_validation member_share member_mark_figures
```

Compact additions were 158,961,664 allocated bytes using 72 groups of three patches. Each used 24-row stripes in memory, 284 model columns and triangular storage for the normal equations. Compact project total reached 1,232,396,288 bytes. Repeated all seven stages, including source checks, from the stored sky moments with 14 tables and eight figures identical by SHA-256. 814 tests. No bulk replay or science transfers.

## Z35 · Controlled retention, angular support and independent temperature audit

See [Z35](../reports/member_thinning.md), [Z35b](../reports/member_support.md) and [methods](../reports/member_thinning_method.md). Use the existing act-research interpreter with both Windows readers and intact Z33 and Z34 inputs. Run from the project root after sourcing the environment as above.

```bash
python -I -S -B scripts/guarded.py --reserve-mib 640 -- bash scripts/reproduce.sh thin_enumeration thin_pairs thin_mean thin_measure thin_inject thin_draw thin_mc thin_ratios thin_scan thin_retrain thin_figures
python -I -S -B scripts/guarded.py --reserve-mib 128 -- bash scripts/reproduce.sh thin_audit thin_audit_stats
```

The four additional directories in the profile tree are `thin_pairs` (208,613,376 bytes), `thin_mean` (78,745,600), `thin_draw` (110,891,008) and `thin_audit` (13,864,960). Values are allocated blocks in bytes. Total compact storage reached 1,644,511,232 bytes. The optical identities are retained in compact form. All mask draws are reproducible from seeds, with no per-mask sky images saved. Verified 31 tables and eight figures by SHA-256 across the 13 stages using the checked area records. 844 tests passed. No additional science inputs. Download ledger unchanged at 48,812,006,195 bytes.

## Z36 · Inverse weighting of the template moments

[Survey test](../reports/inverse.md) and [method](../reports/inverse_method.md). Requires the original Z35 survey and draw summaries and the ACT and DESI inputs for the first area pass. Use the two attached Windows monitors and active project environment as above.

```bash
python -I -S -B scripts/guarded.py --reserve-mib 256 -- bash scripts/reproduce.sh inverse_enumeration inverse_pairs inverse_mean inverse_stats inverse_control inverse_figures
```

The two compact directories `inverse_pairs` (10,117,120 bytes) and `inverse_mean` (10,031,104) add 20,148,224 allocated bytes. The 216 patch files in the first and 72 small batches of three in the second store signed contributions and their validation checks. The full array of optical contributions by source is used only in memory. Total compact storage 1,664,659,456 bytes. Verified all 15 local outputs by SHA-256 after rereading the checkpoints, and 857 tests passed. No new science transfers or copies of the maps.

## Z36b · Input overlap and integration of test masks

[Checks](../reports/inverse_overlap.md). Requires the Z36 compact records and mask tables. With both attached readers and the project Conda environment active, run

```bash
python -I -S -B scripts/guarded.py --reserve-mib 128 -- bash scripts/reproduce.sh inverse_overlap inverse_local inverse_local_figure
```

The candidate incidence matrix is sparse and computed in memory. Only four diagnostic tables and one PDF/PNG pair are stored. Six artifacts replayed by SHA-256. No additional compact directory or science transfers.

## Z37 · Sensitivity of profile fits to homogeneous incompleteness

[Analysis](../reports/sensitivity.md). After Z35, with fresh Windows telemetry in both readers and the intended environment, use

```bash
python -I -S -B scripts/guarded.py --reserve-mib 128 -- bash scripts/reproduce.sh sensitivity_stats sensitivity_refits sensitivity_extreme sensitivity_figures
```

The geographic fits and eigensystems are in memory. Eleven tables and three figures in two formats reproduced by hash. No new compact directory or science transfers. At 01:44 UTC the project allocated 82,319,171,584 bytes, compact data 1,664,659,456 bytes included. D had 96,431,906,816 bytes free.

## Z38 · Footprint and source mask selection

[Results](../reports/coverage_gate.md). After Z31 with the original maps and local eRASS1 and ACT catalogs, under the two verified readers in the project environment, use

```bash
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh coverage_extract coverage_stats coverage_checks coverage_figures
```

54 batches of four patches in compact/cylinder/pair_field/coverage add 18,804,736 allocated bytes including the directory. No new downloads or maps. With summaries available the four stages reproduce 16 tables and figures by SHA-256. At 02:02 UTC the project accounted for 82,340,630,528 bytes including 1,683,464,192 compact. D had 96,431,796,224 bytes free.

## Z39 · Displaced selection masks

[Results](../reports/mask_translation.md) and [seam audit](../reports/periodic_caps.md). After Z38 with both live readers and in the dedicated environment, use

```bash
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh translation_extract seam_impact translation_stats translation_checks translation_control translation_moments translation_figures
```

The 54 four-region batches in compact/cylinder/pair_field/translated occupy 19,247,104 allocated bytes including the directory. The seam audit rebuilds the affected three regions in memory. Keep the [certified prefix](translation_resume.json) intact. No new transfers or reproduction trees. At 02:32 UTC the project accounted for 82,363,699,200 bytes including compact 1,702,711,296. D had 96,431,783,936 bytes free.

## Z40 · Angular exposure at fixed separation

[Results](../reports/circle_bearing.md). After the Z39 summaries and input checks, under both readers in act-research, use

```bash
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh bearing_extract bearing_stats bearing_checks bearing_residual bearing_sign bearing_student bearing_figures
```

The 57 three-region angular archives in data/derived/velocity/compact/cylinder/pair_field/bearing allocate 53,469,184 bytes including the directory. These are separate from the earlier rotation study one level above. Temporary pairs and angular arcs remain in memory. No new science transfers. At 02:55 UTC the project allocated 82,421,366,784 bytes including compact 1,756,180,480. D had 96,431,783,936 bytes free.

### Z41 · Fixed gate with 247 tag displacements

[Guarded reproduction](../reports/sweep.md) uses 192 MiB above the warning threshold. The 57 three-cell archives under data/derived/velocity/compact/cylinder/pair_field/tag_sweep occupy 61,173,760 bytes including the directory. New tags and circles are evaluated in memory. At 03:16 UTC 14 December project allocation 82,487,173,120 bytes, D free 96,431,747,072 bytes, public ledger 48,812,006,195 bytes. Both Windows readers active. Keep the 24-hour foreground lifetime in mind and verify a healthy replacement before turning over the other reader.

### Z42 · ACT individual detections, geographic support and source masks

[Reproduction command](../reports/detector.md) uses 352 MiB above the warning threshold. The 72 three-cell signed summaries under data/derived/velocity/compact/cylinder/pair_field/detector use 60,186,624 bytes including the directory. No pair dumps. At 03:34 UTC December 14 project allocation 82,550,366,208 bytes, D free 96,431,136,768 bytes. No new public inputs.

### Z43 · Directional tags with conservative and local clearance

The [replay](../reports/direction.md) uses 288 MiB reserve. The 28 signed archives at data/derived/velocity/compact/cylinder/pair_field/direction use 68,190,208 bytes including the directory. Its sibling direction_clear uses 1,687,552 bytes. There are no pair or shifted-map files. At 03:51 UTC December 14 the project allocated 82,622,537,728 bytes and Windows D had 96,431,136,768 free. No changes to public data.

**14 December 2026 at 04:25 UTC, Z44.** Both readers live. The guarded eight-stage replay from signed geometry summaries, full test suite and storage record used a 192 MiB reservation. The two summaries total 11,044,004 logical bytes. Array images for incidence, overlap checks and simulations were in memory. The center and proof files are 260,204 bytes each. The ledger remains 48,812,006,195 bytes. Host D had 96,431,136,768 free bytes at the record, C had 122,794,536,960. Project allocated 82,641,297,408 bytes including environment, replays, Git, caches and raw data. The D archive and C recovery files are separate and unchanged. Allow for subsequent Git checkpoints. Renew the readers individually before their 24-hour expiry while no compute batch is running.

**14 December 2026 at 04:52 UTC, Z45.** The ten-stage astrometry audit used the live readers and a 192 MiB reservation. Four signed match files total 11,623,136 logical bytes. Reused the existing eRASS1, ACT and DESI inputs. No catalog duplication, no new sky products or public transfers. Host free D 96,430,878,720 bytes and C 122,825,277,440. Workspace allocation 82,657,239,040 bytes at the audit, including Git, summaries and all earlier assets. Unchanged ledger 48,812,006,195 bytes. Keep the two 24-hour reader lifetimes in view and roll them over separately outside compute batches.

**05:22 UTC, 14 December 2026.** Z45c–e seven-stage replay with 192 MiB reservation. Hashes matched all 22 outputs. Windows independent D free 96,430,850,048 B and C free 122,820,743,168 B. Allocated project 82,667,876,352 B counting hard links once. Ledger 48,812,006,195 B. Both Windows sensors running. Before their 24-hour limits rotate one at a time with writing paused, confirm fresh generations and revalidate.

**05:31 UTC, 14 December 2026.** [Z47 radio tables](radio_inputs.md) after 8355fb4. Local-only computation previously sufficed for the mask and X-ray work. Independent southern and northern radio measurements required two new files. The approved guarded acquisition used a 256 MiB reserve. Afterward the full ledger was 48,918,953,636 B, leaving 81,046,364 B within the stricter 49 GB science limit. Both checksums and gzip streams verified. Project allocation 82,776,109,056 B, including 47,295,533,056 B raw. D free 96,430,837,760 B and C free 122,814,611,456 B. Use these files offline for all further stages.

**05:42 UTC, 14 December 2026.** Eleven-stage Z46–47 cached replay at a 256 MiB reserve matched 44 artifacts. Tests 992 passed. Both monitors healthy. Project 82,791,694,336 allocated B, including 1,989,181,440 B compact and 47,295,533,056 B raw. The added radio lists cost 12,926,976 allocated B. C free 122,819,297,280 B, D free 96,430,837,760 B. Ledger 48,918,953,636 B. Retain both [compressed radio files](radio_inputs.md) offline.

**14 December 2026 06:05:32 UTC.** Replayed six radio follow-ups through 785f92c with a 192 MiB admission reservation. No new science transfers. Ledger 48,918,953,636 B. Project allocation 82,794,127,360 B, including raw 47,295,533,056 B, prior replays 9,070,419,968 B, temporary 196,608 B and Git 130,744,320 B. Recovery archive 21,911,591,851 B separate. Host D 96,430,837,760 B, C 122,806,857,728 B. Both original supervisors stayed active. All 21 hashes and 1,002 tests passed.

**14 December 2026 06:34:17 UTC.** The 10 bounded microwave stages through 7529c3c reused the original four FITS maps, three masks, radio associations and ACT clusters. All five native summaries (33,894,274 B total) exactly reconstructed in memory. No further science transfers, ledger 48,918,953,636 B. Host D 96,430,743,552 B and C 122,805,030,912 B. Project 82,833,178,624 B allocated, including compact 2,023,088,128 B, prior replays 9,070,419,968 B, Git 133,328,896 B, temporary 245,760 B. Both Windows readers active. Recheck used a 192 MiB reservation.

**14 December 2026 07:06:56 UTC.** Z51–52 through 34e9157. Six new aggregate caches total 52,139,048 B. In-memory reconstruction only. Twelve stages under a 192 MiB reservation. No new transfers. Ledger 48,918,953,636 B. Windows D 96,430,735,360 B free and C 122,800,721,920 B free. Project allocated 82,890,121,216 B, compact 2,075,250,688 B, prior replay trees 9,070,419,968 B, Git 135,491,584 B, tmp 245,760 B. Both readers operational.

**14 December 2026 07:37:27 UTC.** Z53–54 through 6b7204a. Two finite-gradient and two corner summaries total 6,726,412 B. Rechecked 10 stages with a 192 MiB reservation including four in-memory reconstructions. No new science data. Ledger 48,918,953,636 B. Both host streams active. D 96,430,714,880 B and C 122,563,391,488 B free. Project allocation 82,900,787,200 B including compact 2,081,996,800 B, replay trees 9,070,419,968 B, Git 137,547,776 B, tmp 245,760 B.

**14 December 2026 07:56:22 UTC.** Z55 through 30ff43e. Two corner and control caches 5,037,179 B combined. Seven bounded stages verified with a 192 MiB reservation. No science transfers. Ledger 48,918,953,636 B. Windows D free 96,430,678,016 B, C free 122,563,215,360 B. Project allocated 82,908,028,928 B including compact 2,087,043,072 B, replay trees 9,070,419,968 B, Git 139,214,848 B and tmp 245,760 B. Both direct Windows readers active.

**14 December 2026 08:14:14 UTC.** Z56 through 3d1fbea. Two exterior caches total 30,854,996 B, including the displaced-control reductions. Nine stages and two in-memory reconstructions with a 192 MiB reservation. Both readers healthy. Windows D 96,430,678,016 B free, C 122,664,546,304 B free. Project allocated 82,941,304,832 B including compact 2,117,906,432 B, replay trees 9,070,419,968 B, Git 140,632,064 B and tmp 245,760 B. No new science data. Ledger 48,918,953,636 B.

**14 December 2026 08:29:55 UTC.** Z57 through d485f54. Two A summaries 4,543,272 B and four reflected summaries 17,512,584 B. Ten bounded stages including six in-memory checks with a 192 MiB reservation. Both Windows readers active. Free D 96,430,678,016 B, C 122,659,770,368 B. Project allocated 82,965,282,816 B, compact 2,139,983,872 B, replays 9,070,419,968 B, Git 141,975,552 B and tmp 245,760 B. No input transfers. Ledger 48,918,953,636 B.

**14 December 2026 08:50:34 UTC.** Z58 through 2fb3293. Four compact summaries total 132,248,258 B. Six bounded stages reproduced with 192 MiB reserve after separate reconstructions in memory with 256 MiB. D free 96,430,673,920 B, C free 122,647,851,008 B. Both attached readers active. Project allocated 83,099,607,040 B, compact 2,272,243,712 B, replays 9,070,419,968 B, Git 143,482,880 B and tmp 245,760 B. No data transfer. Ledger 48,918,953,636 B.

**14 December 2026 09:02:52 UTC.** Z59 through ddcee9b. Added 11,826,908 B for sparse reciprocal associations and nearest cluster distances. Seven stages with 160 MiB reserve. Both host readers active. D free 96,430,673,920 B, C free 122,647,367,680 B. Project allocated 83,113,193,472 B, compact 2,284,072,960 B, replays 9,070,419,968 B, Git 144,691,200 B, tmp 245,760 B. No data transfers. Ledger 48,918,953,636 B.

**14 December 2026 09:27:40 UTC.** Z60–61 through 2e73322. ACT means 200,627,058 B, NVSS occupancy 40,753,862 B. Two random bitmaps and twenty regional sums together 7,753,081 B. Single batch reservations 64–384 MiB, full summary checks in memory. Both direct readers live. D free 96,430,673,920 B, C free 122,656,649,216 B, project allocated 83,367,034,880 B, compact 2,533,261,312 B, replays 9,070,419,968 B, Git 147,120,128 B, tmp 245,760 B. No additional transfers. Ledger 48,918,953,636 B.

**14 December 2026 09:48:20 UTC.** Z62 through 5bcf5aa. One compact ring file, 84,502,372 B, checked by in-memory regeneration. Admission reservations 32–224 MiB. Both Windows readers healthy. D free 96,430,673,920 B, C free 122,633,408,512 B, project allocated 83,454,742,528 B, compact 2,617,769,984 B, replays 9,070,419,968 B, Git 148,840,448 B, tmp 245,760 B. Ledger unchanged at 48,918,953,636 B.

**14 December 2026 10:10:38 UTC.** Through c31be91. Four bitmaps and 26 regional arrays in the uniform directory (15,985,156 B logical including directory). No raw duplicate or replay directory. Rebuilt summaries in memory. Reservations 16–192 MiB. D free 96,430,555,136 B, C free 122,617,528,320 B, allocated 83,474,341,888 B, compact 2,633,805,824 B, replays 9,070,419,968 B, Git 150,749,184 B, tmp 245,760 B. Both readers active. No transfer, ledger 48,918,953,636 B.

**14 December 2026 10:23:18 UTC.** Z65 through bec0b2b. New cached paired values 18,050,709 and 132,281,835 B. Full raw checks in memory. D free 96,430,555,136 B, C free 122,607,661,056 B, project allocated 83,626,266,624 B, compact 2,784,149,504 B, replays 9,070,419,968 B, Git 151,756,800 B, tmp 245,760 B. Both Windows readers healthy. No new transfers, ledger 48,918,953,636 B.

**14 December 2026 10:39:21 UTC.** Through be66216. New shell aggregates 1,538,430 + 6,046,230 B. Raw rebuild in memory and bounded calibration, 16–160 MiB batch reservations. D free 96,430,555,136 B, C free 122,605,428,736 B, project allocated 83,638,198,272 B, compact 2,791,743,488 B, replays 9,070,419,968 B, Git 153,767,936 B, tmp 245,760 B. Both Windows readers live. No transfer, ledger 48,918,953,636 B.

**14 December 2026 10:59:11 UTC.** Through d7778c0. All Z67 regional calculations, including 176,640 simulated skies across the three experiments, used existing local shell files. Compact allocation unchanged at 2,791,743,488 B. D free 96,430,522,368 B, C free 122,602,852,352 B, project 83,642,429,440 B, replays 9,070,419,968 B, Git 155,836,416 B, tmp 245,760 B. Both Windows readers live. No transfer, ledger 48,918,953,636 B.

**14 December 2026 11:12:45 UTC.** Through c96e6c2. One signed 46,394,028 B equatorial moment checkpoint, all Z68–69 outputs regenerated in place. Both Windows readers healthy. D free 96,430,501,888 B, C free 122,599,407,616 B, project 83,692,593,152 B, compact 2,838,142,976 B, Git 157,642,752 B, tmp 245,760 B. No new data or replay directories. Charged 48,918,953,636 B unchanged.

**14 December 2026 11:24:41 UTC.** Through 7242221. No raw or checkpoint growth in Z70–71. D free 96,430,501,888 B, C free 122,598,981,632 B, project 83,696,193,536 B, Git 159,219,712 B, tmp 245,760 B. Both host readers working. Transfer ledger still 48,918,953,636 B.

**14 December 2026 11:49:32 UTC.** Through 15b436a. Four new compact Z72–73 files total 8,068,194 B. D free 96,430,493,696 B, C free 122,590,343,168 B, project 83,707,719,680 B, compact 2,846,224,384 B, Git 161,271,808 B, tmp 245,760 B. Both readers attached. Transfer ledger unchanged at 48,918,953,636 B.

**14 December 2026 12:11:50 UTC.** Through d8fdc37. D free 96,430,481,408 B, C free 122,592,677,888 B, project 83,716,636,672 B, compact 2,849,718,272 B, Git 163,803,136 B, tmp 245,760 B. Signed joins 2,276,178 B and preserved first attempt 1,206,885 B. Both readers active, transfer ledger unchanged at 48,918,953,636 B.

**14 December 2026 12:37:40 UTC.** Through d4aec34. Both readers live. D free 96,430,440,448 B, C free 122,590,597,120 B, project 83,741,544,448 B, compact 2,868,469,760 B, Git 166,498,304 B, tmp 245,760 B, prior replays 9,070,419,968 B. New radio overlap checkpoint 18,747,738 B, fresh reconstruction checked in memory. No acquisition. Transfer ledger 48,918,953,636 B.

**14 December 2026 12:51:41 UTC.** Through b9e757a. D free 96,430,436,352 B, C free 122,581,598,208 B, project 83,743,322,112 B, Git 167,550,976 B, tmp 245,760 B. Both monitors active. No new science input during Z79, charged 48,918,953,636 B at that snapshot. A subsequent public TAP metadata connection timed out. The full 65,536 B reservation is retained.

**14 December 2026 12:58:46 UTC.** [RACS acquisition](racs_inputs.md) after 98014d4. Metadata and failed connection charged 75,845 B, public CSV inputs 23,837,169 B, new ledger 48,942,866,650 B. Original manifests unchanged. D free 96,430,161,920 B, C free 122,591,551,488 B, project 83,767,390,208 B, raw 47,319,396,352 B, Git 167,829,504 B, tmp 131,072 B, two active Windows readers. Offline combined checks find 244,887 unique archive keys and Gaussian IDs, no missing projected fields.

**14 December 2026 13:10:19 UTC.** Through d189d26. Four signed RACS joins total 29,192,218 B, verified with bounded in-memory rebuilds. D free 96,429,891,584 B, C free 122,579,587,072 B, project 83,799,629,824 B, raw 47,319,396,352 B, compact 2,897,674,240 B, Git 169,291,776 B, tmp 147,456 B. Both Windows readers attached. Ledger 48,942,866,650 B.

**14 December 2026 13:25:56 UTC.** Through 8b63b3d. D free 96,429,707,264 B, C free 122,581,946,368 B, project 83,802,578,944 B, compact 2,897,674,240 B, Git 170,868,736 B, tmp 221,184 B. Both readers rechecked against the separate D query and mounted drives. No acquisition. Ledger 48,942,866,650 B.

**14 December 2026 13:37:25 UTC.** Through 7dc8e68. D free 96,429,694,976 B, C free 122,570,940,416 B, project 83,804,196,864 B, Git 171,806,720 B, tmp 294,912 B. CASDA second-epoch metadata and counts charged 12,602 B including a full 8,192 B reservation for one rejected aggregate query. Ledger 48,942,879,252 B, headroom 57,120,748 B to the internal limit. No low2 source file yet.

**14 December 2026 13:40:21 UTC.** [Second RACS epoch](racs_second.md), 571 B schema test and 32,817,215 B science CSV. Ledger now 48,975,697,038 B, internal headroom 24,302,962 B. Six digests, 293,316 rows and 32 bands checked again offline. Both Windows readers attached. No full replay.

**14 December 2026 14:04:02 UTC.** Through 2422d47. [SPT](spt_inputs.md) science tables 540,234 and 1,374,610 B, release page 50,341 B. Ledger 48,977,662,223 B. D free 96,429,633,536 B, C free 122,563,723,264 B, project 83,845,021,696 B, raw 47,354,150,912 B, compact 2,900,193,280 B, Git 173,912,064 B, tmp 221,184 B. New calibrated-sample candidate mask support uses 2,517,370 B, verified with in-memory reconstruction.

**14 December 2026 14:05:39 UTC.** Idle rollover before the two 24-hour deadlines. Independent Windows probe and both active channels healthy before replacement. Stopped spare 1980 by terminal SIGINT at 14:04:48 and started 225249 at 14:04:52. Verified both channels advancing. Stopped primary 2147 by terminal SIGINT at 14:05:14 and started 225336 at 14:05:19. Each old PowerShell child closed on terminal interrupt and each old supervisor exited 0. At least one healthy channel remained throughout. Both new generations advanced and fresh direct Windows and mount checks agreed at D 96,429,633,536 B and C 122,560,319,488 B. Retain 80/50 GiB D and 8 GiB C thresholds. New staggered renewal due by 13:35 UTC **15 December** if still active.

## 14 December · Z87–88

Both streams advancing against an independent probe and mounts at 14:16 UTC. Snapshot 14:19:31 UTC after the 192 MiB reserved verification batch. D free 96,427,458,560 B, C free 122,543,960,064 B. Project allocated 83,847,417,856 B including Git 175,038,464, results 146,173,952, compact 2,900,193,280 and temporary 221,184. No new source cache or acquisition. Ledger 48,977,662,223 B. The two code paths reuse the epoch and older joins in memory.

## 14 December · Z89

Idle for the user's low-power request from 14:26:19 through 14:31:47 UTC after the previous calculation finished. Kept both attached readers, then verified advancing frames and independent D at 14:32 UTC. Guarded verification snapshot at 14:36:55 gives D 96,427,438,080 B, C 122,298,912,768 B, workspace 83,849,113,600 B, Git 176,017,408, results 146,538,496, compact 2,900,193,280 and temporary 294,912. Reused existing data. No change in the ledger.

## 14 December · Z90–91

12 and 7 matching artifacts under 160 MiB guard reservations, in-memory reuse of the same cells and counts. Three-minute low-power request honored at 14:45:36–14:48:49 UTC with computational tasks idle. Verified dual Windows frames, direct D and mounts at 14:49. Latest 14:51:17 snapshot gives D 96,427,438,080 B free, C 122,282,708,992 B free, total workspace 83,852,214,272 B, Git 177,610,752 B, results 147,488,768 B, compact 2,900,193,280 B and temporary 294,912 B. No new acquisition.

## 14 December · Z92–93

Dual Windows readers, independent D and mounts confirmed at 15:09 UTC. Rebuilt the 4,776,238 B signed aperture measurements in memory using 192 MiB guard reservation. At 15:11:23 UTC D free 96,427,438,080 B, C free 122,453,843,968 B. Project 83,860,496,384 B including compact 2,904,973,312 B, Git 179,425,280 B, results 148,676,608 B and temporary 294,912 B. No new acquisitions, ledger 48,977,662,223 B.

## 14 December · Z94–95

Both Windows streams confirmed advancing with independent host and mount checks at 15:18 UTC. Five guarded stages, 192 MiB reserved, all calculations from local data. Snapshot at 15:20:01 UTC gives D 96,427,438,080 B, C 122,424,594,432 B free. Workspace 83,862,134,784 B including compact 2,904,973,312 B, Git 180,449,280 B, results 148,889,600 B and temporary 294,912 B. Ledger unchanged at 48,977,662,223 B.

## 14 December · Z96

At 15:28 UTC independent Windows probe and both fresh advancing channels agree with D mount, C safe. Snapshot 15:31:12 UTC. D 96,426,557,440 B and C 122,394,767,360 B free. Workspace 83,866,329,088 B including Git 181,608,448 B, results 149,274,624 B, compact 2,907,295,744 B and temporary 294,912 B. Signed cap checkpoint 2,320,447 B. Guarded replay with 192 MiB reserved verified all cap moments by exact reconstruction in memory. No additional transfer or raw data.

## 14 December · Z97

Fresh independent Windows D and mounted drives against both readers at 15:38 UTC. Local 160 MiB guarded verification, reusing Z92 and Z96 and computing the profiles in memory. D free 96,426,549,248 B, C free 122,459,549,696 B at 15:40:52 UTC. Workspace 83,867,541,504 B including Git 182,456,320 B, results 149,422,080 B, compact 2,907,295,744 B, temporary 294,912 B. No additional download.

## 14 December · Radio resolution and prediction

The [Z98 replay](../reports/racs_resolved.md#audit-and-replay) uses a single new 2,311,908 B checkpoint. A join fix before any fits changed its version. Original file SHA-256 d836bb8069c82ddb59a6b3590d9c3cffb9bea87ed6fa1973a966c6b9dc4c05d5, replacement 8a2aa72cf364920283fd983b0b2baedae0a7623177da37d0801019370abaa3c4, all ten payload arrays recovered identically from raw inputs. The 192 MiB reservation included both studies and Z99 weighting, transient and permanent files, caches, tests and figures. At 15:58:10 UTC, allocated workspace 83,872,178,176 B, Windows D free 96,426,549,248 B and C free 122,420,510,720 B. Dual advances and direct Windows and mount probes confirmed at 15:58. Ledger 48,977,662,223 B unchanged.

## 14 December · Overlap checks and spectral intervals

[Z99 and Z99c](../reports/racs_resolution_cells.md#reproduction) added tables and one figure pair, no catalog, aperture or replay copy. A 144 MiB guarded batch reproduced 13 digests and ran the tests. At 16:04:05 UTC, 83,873,759,232 B allocated to project files, D free 96,426,549,248 B and C free 122,448,453,632 B. The transfer ledger remains 48,977,662,223 B.

## 14 December · RACS-mid transfer and conditional tests

[Transfer](racs_mid_inputs.md) under 128 and 144 MiB reservations. The existing partial CSV now contains 17,902 required rows from the original bounded response. **Retain this file** even though it ends with a partial row. It accounts for 2,574,906 logical bytes within the partial and temporary diagnostics. Total science and metadata ledger 48,993,417,625 B. Internal headroom 6,582,375 B. No additional map copy. [Replication](../reports/racs_mid_replication.md#reproduction) and [odds](../reports/racs_mid_odds.md#reproduction) ran with 160 and 144 MiB reservations. At 16:22:15 UTC, 83,892,776,960 B allocated in the workspace, D free 96,426,541,056 B, C free 122,297,483,264 B. Both readers and independent probe confirmed near 16:20 UTC.

## 14 December · Continuous size

The [Z100 commands](../reports/racs_boundary.md#reproduction) reuse the local projections and checkpoints. The 176 MiB reservation covers small transient files, tests, tables and two figure pairs. No transfer. At 16:31:03 UTC D free 96,426,541,056 B, C free 122,297,397,248 B, allocated project 83,895,902,208 B and ledger 48,993,417,625 B. Two advancing reader samples and direct independent probe agreed at 16:29. Preserve the required CSV partial from [Z101](racs_mid_inputs.md).

## 14 December · Transferred predictions and AT20G inputs

The [Z103 replay](../reports/racs_width_transfer.md#reproduction) used 160 MiB reserved with no new map copy. Separate guarded acquisition for [Z104](racs_at20_plan.md) added 267,507 and 288,961 B for the compressed HEASARC catalogs. Ledger 48,993,974,093 B with 6,025,907 B to the internal limit. Both Windows readers were verified advancing with agreement from an independent probe at 16:38 UTC. At 16:39:46 UTC, D free 96,426,541,056 B, C free 122,325,266,432 B and workspace allocated 83,897,991,168 B. Preserve the required [RACS-mid partial](racs_mid_inputs.md).

## 14 December · High-frequency overlap

[AT20G analysis](../reports/racs_at20.md#reproduction) repeated with 176 MiB reservation. Both readers, Windows probe and mounted volume agreed at 16:48 UTC. At 16:50:10 UTC, D free 96,480,923,648 B, C free 122,311,667,712 B, project allocated 83,901,022,208 B. The ledger remains 48,993,974,093 B. Reuse both compressed [inputs](at20_inputs.md) and retain the [RACS-mid partial](racs_mid_inputs.md).

## 14 December · Two-pair position study

[Z105](../reports/racs_pair_geometry.md#reproduction) ran under 176 MiB reservation, using existing local inputs, with no large intermediate or new transfer. Both Windows readers advanced and matched the independent probe at 16:57 UTC. At 17:02:51 UTC, D free 96,480,923,648 B, C free 122,321,362,944 B, workspace allocation 83,903,578,112 B, ledger 48,993,974,093 B.

## 14 December · Angular boundary tests

The [tile experiment](../reports/racs_tile_axes.md#reproduction) used a 160 MiB reservation with no saved pair catalog. At 17:13:08 UTC, project allocated 83,905,097,728 B, D free 96,480,923,648 B and C free 122,298,286,080 B. Ledger 48,993,974,093 B. Both Windows streams verified advancing with independent D agreement at 17:06 UTC.

## 14 December · Split references and additive sky tests

The [five stages](../reports/racs_axis_split.md#reproduction) reused existing files with a 208 MiB reservation. Held the sparse matrices and synthetic skies in memory. At 17:26:57 UTC, allocated 83,910,778,880 B, D free 96,480,923,648 B, C free 122,161,582,080 B and ledger 48,993,974,093 B. A subsequent public field description query cost 841 B. No source shapes fetched before specifying Z109.

## 14 December · Second epoch shapes

The [shape projection](racs_shape_input.md) used an additional 4,882,073 B after metadata. Ledger 48,998,857,007 B. [Reproduction](../reports/racs_repeat_axes.md#reproduction) used 176 MiB reserved. At 17:40:38 UTC, project allocated 83,917,668,352 B, D free 96,480,923,648 B, C free 121,956,057,088 B. Both streams subsequently agreed with a fresh independent D measurement. The shape stages use existing verified inputs offline.

## 14 December · ACT direction contrasts

[Replay and tests](../reports/racs_repeat_act.md#reproduction) reserved 176 MiB. At 17:49:14 UTC, allocated 83,919,429,632 B. D free 96,480,923,648 B, C free 121,938,055,168 B. Ledger unchanged at 48,998,857,007 B. Neighbor edges, weights and all omitted-region reference fits remained in memory.

## 14 December · Shape and radio resolution

[Five stages](../reports/racs_anisotropy.md#reproduction) and tests used a 180 MiB allocation request, keeping the rotation grid and all bootstrap samples in memory. Both streams advancing with independent D agreement at 18:00 UTC. At 18:02:17 UTC, project allocated 83,921,293,312 B, D free 96,480,923,648 B, C free 121,945,567,232 B, ledger 48,998,857,007 B.

## 14 December · Peak and total forecasts

[Five stages](../reports/racs_peak.md#reproduction) and suite used 192 MiB reservation for the combined replay. No new data, no per-object predictions or fold arrays persisted. Both readers checked at 18:09 UTC. At 18:15:08 UTC, project allocated 83,923,886,080 B, D free 96,480,923,648 B, C free 121,935,015,936 B, ledger 48,998,857,007 B.

## 14 December · Band contributions and transfer

[Five stages](../reports/racs_peak_bands.md#reproduction) with tests and digest checks reserved 224 MiB. The 289 training matrices and all refits stayed in memory with three workers. No new downloads. Both Windows streams and independent capacity agreed at 18:23 UTC. At 18:25:28 UTC, project allocated 83,926,446,080 B, D free 96,480,923,648 B, C free 121,700,356,096 B, ledger 48,998,857,007 B.

## 14 December · Noise and beam tests

[Five stages](../reports/racs_gaussian.md#reproduction) and full suite with a 164 MiB replay reservation. FFT grids and 43 × 43 cutouts generated in batches of 64 and retained only in memory. Two workers for independent noise cases. Both readers and direct probe agreed at 18:31 UTC. At 18:35:34 UTC, project allocated 83,928,969,216 B, D free 96,480,923,648 B, C free 121,701,482,496 B, ledger 48,998,857,007 B.

## 14 December · Simulation weights on CPU and CUDA

[Stages and checks](../reports/racs_prediction_noise.md#reproduction) with a 192 MiB reservation. The eight CPU and GPU checkpoint tables contain synthetic aggregates only. All compiler and driver caches stay under the workspace. CUDA cache allocation rose from 94,208 to 262,144 B. Both streams and probe agreed at 18:46 UTC. At 18:50:38 UTC, project allocated 83,932,090,368 B, D free 96,480,923,648 B, C free 121,705,398,272 B, ledger 48,998,857,007 B.

## 14 December · Low2 positions and affine scores

[Reproduction](../reports/racs_affine.md#reproduction) reserved 188 MiB including tests. The only new scientific cache is a 53,301 B signed coverage table. At 19:01:42 UTC, project allocated 83,934,490,624 B, D free 96,480,923,648 B, C free 121,704,771,584 B, ledger 48,998,857,007 B. Both streams and direct host query verified again at 19:02 UTC.

## 14 December · Native ACT dual coefficients

[Z117](../reports/act_filter.md#reproduction) used at most 192 MiB reserved. The signed offset coefficient checkpoint takes 18,021,198 B. No new map copies. Both host streams agreed with the probe at 19:10 and 19:20 UTC. At 19:16:03 UTC, project allocated 83,954,896,896 B, D free 96,480,923,648 B, C free 121,725,960,192 B, ledger 48,998,857,007 B.

## 14 December · Bounded angular band tests and repository checkpoint

[Z118](../reports/act_filter_band.md#reproduction) used ≤192 MiB reserved. Temporary moments stayed in memory. The requested Git snapshot through aec7164 advanced main by 755 commits, with an estimated thin pack of 67,413,933 B and a verified matching remote. At 19:36:06 UTC, project allocated 83,958,091,776 B, D free 96,481,112,064 B, C free 121,747,423,232 B, ledger 48,998,857,007 B.

### 14 December 2026, 19:50 UTC · Z119

Two live Windows readers and independent guard. No new public input. The new signed translation checkpoint occupies 21,858,550 B. Rebuilt from native rows with the same SHA-256 digest. The largest replay reservation was 192 MiB. Host free D 96,481,112,064 B and C 121,607,667,712 B. Workspace 83,982,618,624 B allocated, including .git, compact products, download cache and temporary space. Ledger 48,998,857,007 B. No changes to thresholds or exclusions.

### 14 December 2026, 20:14 UTC · Z120 and local TeX

The 20 additional random summaries total 7,138,248 B, one per existing chunk, containing the six missing radius combinations. Native verification makes no replay copy. The local TeX builder uses temporary directories inside .local/tmp and stages the validated PDF in reports. Host D free 96,481,112,064 B and C 121,554,554,880 B with 83,992,645,632 B allocated in the workspace. Full storage inventory includes Git, ignored products, environments and cache. Download ledger unchanged at 48,998,857,007 B.

### 14 December 2026, 20:20 UTC · Drafts

Combined PDFs in reports occupy 766,120 B at revisions 7744619 and 0ae08ca. Both repeated under 96 MiB reservation with temporary build files cleaned. Independent probe and both readers agreed on 96,481,107,968 B free on Windows D. No new raw inputs or distribution of the drafts.

For [Z121](../reports/radio_symmetric.md#reproduction) use radio_symmetric_sums, radio_symmetric, radio_symmetric_figures and radio_veto_paper with 192 MiB headroom under the active interlocks. The 20 new distance summaries total 9,655,304 bytes. The reconstruction uses memory, no second tree. At 20:31 UTC on 14 December 2026 the workspace used 84,005,818,368 allocated bytes. D and C had 96,481,107,968 and 121,554,382,848 B free. Download accounting unchanged at 48,998,857,007 B.

[Z122](../reports/act_filter_robust.md#reproduction) reran the named stages from Z117 and Z119 checkpoints with 160 MiB reservation. Continuous constraints are held in memory with no new image or persistent geometry files. At 20:52 UTC the workspace used 84,009,508,864 allocated bytes, including 218,165,248 Git and 1,216,512 bytes in temporary files. D and C had 96,481,107,968 and 121,521,975,296 free. The external ledger remains 48,998,857,007 B.

[Z123 and Z124](../reports/act_filter_tail.md#reproduction) repeated with 192 MiB reservation. Each transform accumulates angular pair moments in memory. No pair lists or full mode grids on disk. At 21:22:29 UTC on 14 December 2026 the workspace used 84,017,635,328 B including Git 222,236,672 B, temporary files 1,216,512 B, native code cache 1,630,208 B and all retained replay directories 9,070,419,968 B. Cold archive 21,911,591,851 B external. Host D free 96,481,107,968 B, C free 121,277,534,208 B. Download ledger 48,998,857,007 B unchanged.

[Row accuracy](../reports/act_filter_interpolation.md#reproduction) used a 128 MiB replay reservation including the PDF, tests and inventory. At 21:37:39 UTC on 14 December 2026, 84,019,085,312 B allocated in the project including Git 223,469,568 B, temporary files 1,216,512 B and reports 3,170,304 B. Windows D free 96,481,107,968 B, C 118,915,252,224 B. Data ledger 48,998,857,007 B. No additional input images or persistent arrays.

[Z125](../reports/act_filter_precision.md#reproduction) stores only numerical summaries and figures. At 21:51:23 UTC on 14 December 2026 the guarded inventory found 84,022,697,984 allocated bytes in the project including 225,816,576 Git, 1,216,512 temporary and 52,686,848 figures. D free 96,481,107,968 B, C 118,928,556,032 B. No change to the external data ledger of 48,998,857,007 B.

[Z126](../reports/radio_central.md#reproduction) rebuilt 20 chunks in memory, with 5,325,880 bytes of new summaries and no individual position copies. At 22:00:03 UTC on 14 December 2026 the guarded inventory recorded 84,030,615,552 allocated B in the project, including Git 227,102,720 B, temporary 1,216,512 B and compact data 2,971,799,552 B. D free 96,481,107,968 B, C 118,680,485,888 B. External data ledger still 48,998,857,007 B.

[Z127](../reports/radio_transport.md#reproduction) refits grouped tables in memory. At 22:09:07 UTC on 14 December 2026 the guarded inventory recorded 84,032,102,400 B allocated in the project, Git 228,093,952 B, temporary 1,216,512 B and compact data 2,971,799,552 B. D free 96,481,107,968 B, C 118,657,540,096 B. Data ledger unchanged at 48,998,857,007 B.

[Z128](../reports/radio_marks.md#reproduction) streams selected hits to 21 sparse group summaries occupying 12,907,964 file bytes, using 256 MiB guard headroom. At 22:20:49 UTC on 14 December 2026, before the manuscript edit, the project used 84,046,868,480 allocated bytes including Git 229,273,600 B, temporary 1,216,512 B and compact data 2,984,747,008 B. D free 96,481,107,968 B, C 118,548,398,080 B. Download ledger 48,998,857,007 B. Both [manuscripts](../reports/working_papers.md) rebuilt with 112 MiB reserved and no new data.

[Z129](../reports/radio_populations.md#reproduction) adds three sparse group summaries totaling 16,699,966 file bytes. The coincidence audit rereads only the close E sites for microwave values. A 320 MiB guarded replay and full in-memory summary check finished on 14 December 2026 at 22:40:23 UTC with 84,066,025,472 project bytes allocated, 231,071,744 Git, 1,216,512 temporary and 3,001,454,592 compact. D free 96,481,107,968 B, C 118,469,189,632 B. Ledger 48,998,857,007 B. No raw or reproduction tree additions.

[Z130](../reports/radio_incidence.md#reproduction) added 4,054,296 bytes of signed angular summaries and one native geometry helper, with 256 MiB reserved for replay. On 14 December 2026 at 22:54:29 UTC the inventory recorded 84,073,340,928 allocated bytes including 232,824,832 Git, 1,650,688 native, 1,216,512 temporary and 3,005,517,824 compact. D free 96,480,915,456 B, C 118,467,657,728 B. No science downloads. Ledger 48,998,857,007 B.

[Z131](../reports/radio_completeness.md#reproduction) adds four weighted summaries totaling 29,283,152 file bytes. Replayed with 320 MiB reserved. On 14 December 2026 at 23:08:48 UTC the inventory recorded 84,105,252,864 project bytes allocated, including 234,246,144 Git, 3,034,808,320 compact and 1,216,512 temporary. D free 96,480,776,192 B, C 118,473,359,360 B. Ledger 48,998,857,007 B. No new downloads.

**23:15 UTC, 14 Dec 2026.** Z132 reused the Z131 arrays. Seven output hashes repeated and 1,687 tests passed. Project allocation 84,106,383,360 B including working caches, history, all replay links and intermediates. D free 96,480,772,096 B, C 118,240,849,920 B. Both readers plus direct Windows probe and WSL volume checked at 23:13. Ledger 48,998,857,007 B unchanged.

**23:22 UTC, 14 Dec 2026.** Z133 reused native apertures with no new position files. Eight hashes reproduced. 1,691 tests. Project allocation 84,107,571,200 B at 23:21:50. Both reader channels revalidated against direct Windows and WSL reports at 23:22. D 96,480,772,096 B, C 118,237,093,888 B free. Data ledger 48,998,857,007 B.

**23:28 UTC, 14 Dec 2026.** Z134 used existing y apertures. Nine hashes repeated and 1,694 tests passed. Audit at 23:27:33 had D 96,480,759,808 B, C 118,234,693,632 B free. Total project allocation 84,108,820,480 B. Download ledger 48,998,857,007 B, no new data.

**23:37 UTC, 14 Dec 2026.** Z135 saved 3,296,436 B of compact summaries for two surveys, with no new sightline catalogues. Native resynthesis compared all 18 tables, eight outputs exactly reproduced and 1,700 tests passed. Audit at 23:36:39 had D 96,480,759,808 B, C 118,220,771,328 B free. Project 84,113,911,808 B, ledger 48,998,857,007 B.

**23:48 UTC, 14 Dec 2026.** Z136 streams checked ACT archive members in memory and records only 8,519,876 B of combined summaries. Eleven hashes checked, native synthesis repeated and 1,711 tests passed. Audit at 23:47:36 had D 96,480,739,328 B and C 118,228,127,744 B free. Project 84,124,913,664 B and ledger 48,998,857,007 B. Both reader streams confirmed against direct probe and mount at 23:45.

**23:55 UTC, 14 Dec 2026.** Z137 reused blocked statistics. Nine outputs replayed and suite passed. At 23:54:40 project allocation 84,126,142,464 B, D 96,480,739,328 B, C 118,228,287,488 B free. Readers and direct guard confirmed at 23:53. Ledger 48,998,857,007 B unchanged.

**00:09 UTC, 15 Dec 2026.** Z138 left a 3,783,006 B local checkpoint. Verified all 17 output hashes, independently rebuilt the cache from native sky and passed 1,728 tests. Both readers and direct probe checked at 00:06. Audit at 00:08:38 project allocation 84,132,499,456 B, D 96,480,739,328 B, C 118,144,008,192 B free. Ledger remains 48,998,857,007 B.

**00:12 UTC, 15 Dec 2026.** Z139 replayed all four output hashes and 13 recent tests. At 00:11:19 project allocation 84,133,150,720 B, D 96,480,739,328 B and C 118,149,488,640 B free. No data acquisition. Ledger 48,998,857,007 B.

**00:21 UTC, 15 Dec 2026.** Z140 retained 5,697,834 B of signed summaries. All 18 tracked hashes replayed, raw rebuild agreed, 1,737 tests passed. Readers and direct probe verified at 00:15. Audit at 00:20:59 project allocation 84,141,101,056 B, D 96,480,739,328 B, C 118,143,148,032 B free. Ledger constant 48,998,857,007 B.

**00:31 UTC, 15 Dec 2026.** Z141 retained 6,114,108 B of summaries with no synthesized skies on disk. Twelve output hashes reproduced and the eight native grids were rebuilt in memory. 1,743 tests passed. Audit at 00:30:46 project allocation 84,149,030,912 B, D 96,480,731,136 B, C 118,120,890,368 B free. Ledger constant 48,998,857,007 B.

**00:33 UTC, 15 Dec 2026.** Z142 reused summaries. All five tables reproduced and 51 tail tests passed. At 00:32:39 project allocation 84,149,698,560 B, D 96,480,731,136 B and C 118,148,333,568 B free. Verified advancing readers at 00:31. Ledger remains 48,998,857,007 B.

**00:48 UTC, 15 December 2026.** Three-paper replay and 1,752 tests with a 192 MiB reservation. D 96,480,215,040 B, C 118,233,186,304 B, allocated project 84,150,714,368 B. The third PDF is 642,496 B. No change to public input ledger or replay trees. The two live Windows streams and the direct D probe agreed at 00:45 UTC.

**00:58 UTC, 15 December 2026 · Z143.** D 96,426,418,176 B, C 118,219,304,960 B, allocated project 84,155,424,768 B. Four compact summaries total 2,939,368 B. Exact field rebuild, nine tables, both plot formats and 1,758 tests passed. No new input downloads. A 256 MiB reservation suffices for lrg_parent_sums, lrg_parent and lrg_parent_figures with Z131 inputs.

**01:08 UTC, 15 December 2026 · Z144.** D 96,426,409,984 B, C 118,213,890,048 B, project 84,162,932,736 B. Four compact alignment summaries, each smaller than 1.5 MB. Exact remeasurement, six tables, two plot formats, and 1,763 tests passed with a 192 MiB reservation. Reuse Z143 anchors and existing packed random masks. No ledger change.

**15 December 2026, 01:18:47 UTC · Z145 and paper revision.** D 96,426,381,312 B, C 118,218,964,992 B. Workspace 84,169,973,760 B including 14,381,101,056 B other derived, 3,076,059,136 B compact, 4,411,392 B reports, 1,216,512 B temp. Both host feeds and direct probe checked before the paper verification. Three manuscripts and suite replay used a 160 MiB reservation. No new input downloads.

**15 December 2026, 01:25:36 UTC · Z146.** Dual advancing feeds and independent meter verified 01:24 UTC. D 96,426,373,120 B, C 119,878,995,968 B. Workspace 84,171,665,408 B including 176,726,016 B results, 56,639,488 B figures, 1,216,512 B temp. A 112 MiB reservation covered the stage replay, consistency checks and tests. Only existing summaries read.

**15 December 2026, 01:34:31 UTC · Z147.** Dual feeds and independent probe checked at 01:32 UTC. D 96,426,364,928 B, C 119,089,328,128 B, project 84,181,028,864 B including 3,084,120,064 B compact, 56,897,536 B figures, 176,820,224 B results and 1,216,512 B temporary. A new 8,058,336 B compact summary integrates earlier angles and new measurements. Bounded reconstruction compares directly in memory. The named replay used a 192 MiB reservation. No new inputs.

**15 December 2026, 01:39:31 UTC · Z148.** D 96,426,360,832 B, C 119,108,259,840 B, project 84,182,392,832 B including 3,084,120,064 B compact, 177,045,504 B results, 57,073,664 B figures and 1,216,512 B temporary. The 128 MiB reservation covered both stages, checksums and tests. Existing angle summaries only.

**15 December 2026, 01:44:55 UTC · Z149.** D 96,426,352,640 B, C 119,115,456,512 B, project 84,183,781,376 B including 177,393,664 B results, 57,270,272 B figures and 1,216,512 B temporary. Two advancing channels and independent query rechecked at 01:40 UTC. The replay used 128 MiB reservation. Existing data only.

**15 December 2026, 03:16 UTC.** Z150 and Z151 plus the redshift sensitivity and illustrative field used existing survey files. The two new compact summaries were 3,008,312 and 432,506 bytes. Guarded source rebuilds compared in memory. The inventory after 1,808 tests recorded 84,189,855,744 allocated project bytes including repositories, previous replays, caches, temporary outputs and the project environment. Public ledger 48,998,857,007 B. No new data download or archive extraction. Windows D free 96,425,508,864 B. The 03:19 UTC independent probe and two advancing channels agreed.

**03:24 UTC.** The paired CMASS validation produced a 75,570 B cell cache. Guarded accounting after input rebuild recorded 84,190,519,296 allocated project bytes and 96,425,508,864 B free on Windows D. Download ledger unchanged.

**15 December 2026, 04:15:56 UTC · Presentation checks.** Both Windows streams advanced and agreed with the independent D query at 04:12 UTC. After the final builds and tests the [accounting script](../scripts/storage.py) measured D 96,424,964,096 B, C 118,810,189,824 B and 84,197,879,808 allocated project bytes. This was 7,360,512 B more than at 03:24 UTC. The totals include hidden and temporary files, tables, plots, Git objects, the environment, caches and replay trees. The cold archive on D was 21,911,591,851 B outside the checkout. The transfer ledger remained 48,998,857,007 B.

| Project component | Allocated bytes |
|---|---:|
| Raw inputs including retained partial transfers | 47,375,376,384 |
| Existing replays | 9,070,419,968 |
| Other derived inputs | 14,381,101,056 |
| Velocity data outside compact storage | 8,509,841,408 |
| Compact storage | 3,087,642,624 |
| Git | 260,333,568 |
| Results | 178,302,976 |
| Figures | 58,036,224 |
| Reports | 5,672,960 |
| Project temporary directory | 1,216,512 |
| Remaining environment, caches, logs and source files | 1,269,936,128 |

The largest reservation for the presentation build was 256 MiB. The [table-only verification](../reports/measurement_check.md) uses a 64 MiB reservation. A complete offline survey replay and bulk downloads remain outside the safe operating plan. Start new readers and verify them before future runs.
