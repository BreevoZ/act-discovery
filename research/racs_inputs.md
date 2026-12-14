# RACS-low DR1 Gaussian components for Z80

14 December 2026 after [the comparison plan](racs_plan.md) at 98014d4. ASKAP Project AS110, [Stokes I Source Catalogue Data Release 1, CSIRO](https://doi.org/10.25919/8zyw-5w85). See [the Australian data registry](https://researchdata.edu.au/askap-project-as110-release-1/1742496), [Hale et al.](https://arxiv.org/abs/2109.00956) for the 887.5 MHz, common 25″ catalog and [McConnell et al.](https://doi.org/10.1017/pasa.2020.41) for calibration. We use a subset of this public catalog. Cite the original providers when using these measurements.

## Projection and audit

The [CSIRO CASDA public TAP service](https://casda.csiro.au/casda_vo_tools/tap) lists two revisions of this Galactic-cut table. Use the later named revision. Endpoint for these six GET requests was [TAP sync](https://casda.csiro.au/casda_vo_tools/tap/sync). Only a generic declination and flux selection was sent. The [reader](../src/actx/racs_inputs.py) specifies the exact projection, MAXREC one above the expected row count, CSV output with headers, ADQL and ascending ID order.

~~~sql
SELECT id,gaussian_id,n_gaus,ra,dec,total_flux_gaussian,peak_flux,maj_axis,min_axis,pa,noise,s_code,separation_tile_centre
FROM AS110.racs_dr1_gaussians_galacticcut_v2021_08_v02
WHERE dec >= -55.05 AND dec < -24.95 AND total_flux_gaussian >= 8
ORDER BY id
~~~

Split this query by substituting the bounds in the table below. Lower endpoints included, upper excluded. Coordinates and PA in degrees, fitted axes in arcsec, integrated flux in mJy, peak and noise in mJy/beam, distance to tile center in degrees. The metadata fields come from TAP_SCHEMA.columns. Preserve the Gaussian ID, primary key and fit multiplicity.

|Part|Declination, degrees|Entries|Bytes|SHA-256 of raw CSV|
|---|---|---:|---:|---|
|0|-55.05 to -50|31,565|3,072,804|`d22c24e0a60eba225e7abd618f87eff2e5ad3572a4970cca6a0e8b87cb40e906`|
|1|-50 to -45|35,762|3,482,454|`3c4faa29613b3091efc26b5b1f118dde54fcd56e50a0eb6e2ebbc29a265a1ac6`|
|2|-45 to -40|38,850|3,781,584|`d10a41c02868fc9fb63814de54f572c9884ec56a9b4f675384b1bf9509b20a9f`|
|3|-40 to -35|42,715|4,155,405|`c0738703b6a8722360a1eed13fb29240f37d6e7543c7df9c24e7d860382351ae`|
|4|-35 to -30|46,043|4,478,223|`0f84afd5db615218a6d634e892a716521b7accda6377f3e4aba29f5327637fd3`|
|5|-30 to -24.95|49,952|4,866,699|`342219913408e3023ded3196743923d59dfd8df89b9d7a141fb6615624672cdd`|

Before querying any individual objects, two independent aggregate requests gave 244,887 entries and IDs 10,243 to 2,462,693. The second query below is also pinned numerically as STRIPES in the reader.

~~~sql
SELECT COUNT(*) AS nrow, MIN(id) AS imin, MAX(id) AS imax FROM AS110.racs_dr1_gaussians_galacticcut_v2021_08_v02 WHERE dec >= -55.05 AND dec < -24.95 AND total_flux_gaussian >= 8

SELECT FLOOR(dec) AS stripe, COUNT(*) AS nrow, MIN(id) AS imin, MAX(id) AS imax FROM AS110.racs_dr1_gaussians_galacticcut_v2021_08_v02 WHERE dec >= -55.05 AND dec < -24.95 AND total_flux_gaussian >= 8 GROUP BY FLOOR(dec) ORDER BY stripe
~~~

The checksums fix the first responses locally. They have no separate upstream signature. Each file passed the requested column order, sort, length, declination and flux cuts and the aggregate checks in every degree band. The six files together have unique primary keys. Further use requires the exact initial length and SHA-256. A change in TAP serialization can cause an integrity failure even if the underlying data are unchanged. Review any such failure separately.

## Accounting and use

The initial CDS metadata connection timed out, with the full 65,536 B reservation retained. Successful table metadata and count responses from CSIRO used another 10,309 B. The six component responses were acquired 12:57:23–12:57:52 UTC. They total 23,837,169 B, with transfer receipts in the existing ledger. Its total rose from 48,918,953,636 to 48,942,866,650 B. Headroom is 57,133,350 B under the stricter internal 49 GB cap. The project retains an additional 1 GB allowance for overhead. Leave partial files, receipts, input tables and old signature manifests intact.

Use the existing [host monitors and Conda environment](storage.md). Offline verification is sufficient here.

~~~bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 128 -- bash scripts/reproduce.sh racs_inputs
~~~

On a separate fresh installation, after confirming the full storage and transfer budgets and setting up the same environment, the bounded retrieval command is `python -I -S -B scripts/guarded.py --reserve-mib 160 -- python -B -m actx.racs_inputs --acquire`. The reader will reuse existing originals. Existing mismatches and unfinished parts stop transfer. It does not run any remote code. [Reader tests](../tests/test_racs_inputs.py).
