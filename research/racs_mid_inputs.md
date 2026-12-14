# RACS-mid inputs and the interrupted first response

14 December 2026 · [Z101 plan](racs_mid_plan.md) 5c31f44 · [reader and hashes](../src/actx/racs_mid.py)

Use [CSIRO's AS110 release](https://doi.org/10.25919/p524-xb81) and the Stokes I 25″ source catalog of [Duchesne et al.](https://arxiv.org/abs/2311.12369) at 1367.5 MHz. Credit ASKAP, CSIRO and the catalog authors. [CASDA TAP](https://casda.csiro.au/casda_vo_tools/tap) lists the public table `AS110.racs_mid_25arcsec_sources_v01`. We chose this projection to compare with the first [RACS-low](racs_inputs.md) at matched nominal resolution. Fitted Gaussian and source fluxes are still different measures. The second [RACS-low2](racs_second.md) retains its own beam.

## Projection and integrity

Before new catalog source rows we queried table and column metadata, then obtained the sky totals in two ways. One request without explicit column aliases returned a query error. Successful queries follow.

~~~sql
SELECT COUNT(*) AS nrow, MIN(id) AS imin, MAX(id) AS imax, MIN(psf_maj) AS lo_psf, MAX(psf_maj) AS hi_psf FROM AS110.racs_mid_25arcsec_sources_v01 WHERE dec_corr >= -55.05 AND dec_corr < -24.95 AND total_flux >= 8

SELECT FLOOR(dec_corr) AS stripe, COUNT(*) AS nrow, MIN(id) AS imin, MAX(id) AS imax FROM AS110.racs_mid_25arcsec_sources_v01 WHERE dec_corr >= -55.05 AND dec_corr < -24.95 AND total_flux >= 8 GROUP BY FLOOR(dec_corr) ORDER BY stripe
~~~

The total is 169,167. Minimum and maximum ID are 1 and 2,154,542. Both extrema of major beam FWHM are 25″. Check every integer declination stripe for count and ID extrema. The [reader](../src/actx/racs_mid.py) contains the aggregate table and exact projection. With the declination limits and key split below, the main query is

~~~sql
SELECT id,ra,dec_corr,total_flux,peak_flux,flag,s_code FROM AS110.racs_mid_25arcsec_sources_v01 WHERE dec_corr >= -50 AND dec_corr < -45 AND total_flux >= 8 ORDER BY id
~~~

Use the synchronous endpoint with ADQL CSV output, identity encoding and one more than the expected count as MAXREC. Positions use corrected declination in degrees and J2000 right ascension. Integrated flux uses mJy, peak mJy per beam. Use flag 0 for unresolved, 1 for resolved, 2 for spurious, keeping source structure code separate. Use lower-inclusive, upper-exclusive declination bounds. No private position list is sent.

| Declination in degrees | Rows | Bytes | SHA-256 for complete files or records |
|---|---:|---:|---|
| −55.05 to −50, prefix | 17,902 | 2574890 | `ef802973d9f6d7a769ce16c822c7ade0b3b6ffa5b0eaa1171637cfe28ccdebe4` |
| −55.05 to −50, tail | 5469 | 477717 | `50886dac5cf1449653529af211f273bc6221ace5740fae81f1a3e8d6a13c92d5` |
| −50 to −45 | 25534 | 2221595 | `22a9db963295a7612bbf269ae23338d1716add4b21660c5fb7f8768c19d9d2ba` |
| −45 to −40 | 27646 | 2404971 | `812f33fe431c4c372bc7d8034c1cab8e89a5c1eabb62abf0583d68227540a4e6` |
| −40 to −35 | 28962 | 2517436 | `530931530afb871b2bb3fa38812f0bf8d49f9a26b396883c75fd004da0c0be06` |
| −35 to −30 | 30539 | 2661015 | `9746434d570c1122d572e423e9ee1a63901848453229600a2b31434886346653` |
| −30 to −24.95 | 33115 | 2893225 | `091a1d28c0d4ffd21dd4562a867fc8cdeb0afe2cc669cc6af9163299e18d86ed` |

## Recovering the exact selection

The first band exceeded a 2,574,906 B cap because numeric output used more precision than the earlier low2 catalog. This is a **bounded transfer failure**, with the full cap charged. The retained file `casda_racs_mid25_v01_0.csv.partial` has SHA-256 `1e3a317414f58caf6ad657e50080631dd2a0d574ab1c902e14b6df39b22e51da`. The last complete ID is 1,649,299. Its next 16 bytes are an incomplete row starting at 1,649,304. The initial manual transcription missed the first digest character. Verification stopped before another transfer. The corrected digest was read directly, and a length test added.

Verify the exact partial file and its complete-line prefix. Read the latter in memory only. Query the missing suffix with id > 1649299 on the same sky and verify that the first row has ID 1,649,304. The first prefix has extra fields, which are excluded from the shared projection. A fresh reproduction requests id ≤ 1649299 for that prefix using the original field order `id,ra,dec_corr,total_flux,peak_flux,noise,flag,s_code,e_total_flux_pybdsf,scan_start_mjd`. The hash is that of the complete CSV records and header. This fresh-prefix request has not been executed on this installation. A changed serialization at the archive requires review.

The original interrupted response plus six successful response files total 15,750,865 B, with 4,537 B more charged for all five metadata and aggregate responses. The acquisition ledger moved from 48,977,662,223 to **48,993,417,625 B**, leaving 6,582,375 B below the 49 GB internal limit. Do not recreate these data on this installation. An offline verification uses the existing [host interlocks](storage.md).

~~~bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 144 -- bash scripts/reproduce.sh racs_mid
~~~

For a separate installation with adequate transfer allowance and disk safeguards, the acquisition module is `python -m actx.racs_mid --acquire`, invoked through the same guarded launcher with 144 MiB reserved. Local checksums pin what was received. The archive supplied no independent file digest for the ADQL selection. Existing downloads are verified, and unexpected partial or corrupted files stop the run.

[Tests](../tests/test_racs_mid.py) · [Matching](../src/actx/racs_mid_sample.py) · [Sky audits](../results/racs_mid_audit.csv) · [Missing objects by selection](../results/racs_mid_flow.csv)
