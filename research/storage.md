# Disk-safe operation after WSL recovery

On this installation the project and the cold archive both consume Windows D. WSL's reported filesystem headroom does not measure usable host space. Keep the Windows recovery tools and the cold archive unchanged. Do not repeat maintenance, extraction of the full lensing archive, or creation of another replay tree. The project has an existing Conda prefix and all necessary public inputs.

## Two independent checks of Windows free space

The launcher imports the reviewed recovery interlock only after matching its pinned SHA-256 and configured 80 GiB warning and 50 GiB stop thresholds. It also needs a live socket from a foreground reader of Windows DriveInfo on D and C. Start that reader once, at the root, in an approved WSL execution session with Windows interop. In each shell source the project activation file first. The reader exits after 24 hours. Keep the session attached and verify the first measurement. The local CSV retains readings and minimum free D in approximately one-minute windows, with immediate rows at D status changes. Stop the reader with Ctrl+C only after the last job exits.

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --watch
```

Run one bounded batch at a time in a second shell, for example

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 32 -- python -I -S -B scripts/storage.py --record
python -I -S -B scripts/guarded.py --reserve-mib 128 -- bash scripts/reproduce.sh dipole_resume
```

Set the reservation above the estimated peak incremental disk use including all temporary, cache, log and atomic staging files. It is an admission check, not a quota. A new batch needs the lower of the two D readings to exceed or equal 80 GiB plus this amount, and at least 8 GiB free on C. The direct query repeats after each second of work. Missing or invalid readings, stale data (6 s), insufficient C, or D below 50 GiB fail closed. A new launch is denied with exit 75. During a job the recovery monitor sends SIGSTOP to the whole group. Completed atomic checkpoints remain usable. Do not detach descendants or restart paused work automatically. If it triggers, stop the investigation, keep the monitor in place and report the condition and last durable unit. It takes a healthy reading above the warning level and an explicit manual request to continue. Documents in the original recovery folder describe operating the interlock. No changes to Windows, WSL settings or Conda base are needed.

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
