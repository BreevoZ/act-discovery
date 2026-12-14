# RACS-low2 input and integrity checks

14 December 2026 · Z85 · [Protocol](racs_epochs_plan.md) b06d006 before any low2 object values. The public [CSIRO CASDA TAP service](https://casda.csiro.au/casda_vo_tools/tap) lists two revisions of the AS110 RACS-low2 Stokes I table. Use AS110.racs_low2_v02. See [Duchesne et al.](https://doi.org/10.1017/pasa.2026.10225) for the March–June 2022 observations, beam, flux scale, detection, resolution and source definitions. Credit ASKAP, CSIRO and the original authors. This comparison also uses [RACS-low1](racs_inputs.md) from the same archive. The two surveys share a telescope, and their beams and catalog construction differ.

## Queries and response checks

The [reader](../src/actx/racs_second.py) submits only broad declination and flux selections to the public sync endpoint. The archive table and column metadata fix units and field semantics. No user locations or private target list enter the HTTP query. Use ADQL with CSV serialization, ordered by primary key. For each band set MAXREC to one more than the expected count. The two successful aggregate queries before any source inspection were

~~~sql
SELECT COUNT(*) AS nrow, MIN(id) AS imin, MAX(id) AS imax FROM AS110.racs_low2_v02 WHERE dec_corr >= -55.05 AND dec_corr < -24.95 AND total_flux >= 8

SELECT FLOOR(dec_corr) AS stripe, COUNT(*) AS nrow, MIN(id) AS imin, MAX(id) AS imax FROM AS110.racs_low2_v02 WHERE dec_corr >= -55.05 AND dec_corr < -24.95 AND total_flux >= 8 GROUP BY FLOOR(dec_corr) ORDER BY stripe
~~~

The six non-overlapping parts replace the limits of this full query. Coordinates and tile distance are degrees, flux and errors mJy, peak and noise mJy/beam, fitted deconvolved and PSF axes arcsec. For position use dec_corr, retaining the original declination. The flow check distinguishes PyBDSF source structure s_code from the archive's resolution flag.

~~~sql
SELECT id,field_id,ra,dec_corr,total_flux,peak_flux,e_total_flux,e_total_flux_pybdsf,noise,psf_maj,psf_min,tile_sep,dc_maj_axis,s_code,flag,dec FROM AS110.racs_low2_v02 WHERE dec_corr >= -55.05 AND dec_corr < -24.95 AND total_flux >= 8 ORDER BY id
~~~

|Part|Dec range|Entries|Bytes|SHA-256|
|---:|---|---:|---:|---|
|0|-55.05 to -50|39207|4383091|`3fdf1e2c8349af644d61c14cea4f65291d3e7f8888170d738f0eee645b9f0a6c`|
|1|-50 to -45|43177|4828416|`39b19c24dbde5763994b4b972a4c7b47385d1aec8b61e279a332076f7230a57c`|
|2|-45 to -40|47344|5298174|`d037f8caa438e60e88495b20098f5bae23e98bc6797e4328c9e8183aed2a3df1`|
|3|-40 to -35|51485|5761938|`dac94053ac2517c3067f051e220c7fa0018bff3a1feaf09084b0dab2f7730453`|
|4|-35 to -30|53824|6023520|`881d32ae5c1cf8838967abb78218b8d804cceeedcf05cced0a788cdb5fafa9fe`|
|5|-30 to -24.95|58279|6522076|`858a61761646efa1d52615a26ab1b57f7867c6179d186994993152c7a55fb3b1`|

Check all 32 declination floors for counts, minimum and maximum id. Independently verify 293,316 unique rows, ids from 29,161 through 5,324,477. No missing projected fields. There are 267 distinct field IDs. Structure S and flag 0 hold jointly on 45,532 rows. Checksums record the original responses locally. The archive supplies no independent checksum for this projection. A CSV serialization change could invalidate the exact hashes and needs review. Keep partial files on failure.

## Transfer record

The initial metadata and count queries cost 12,602 B including an 8,192 B reservation for an aggregate SQL error. Using the alias in ORDER BY succeeded. A four-row column check after b06d006 cost 571 B. Six guarded CSV requests between 13:39:37 and 13:40:21 UTC cost 32,817,215 B. The ledger increased from 48,942,866,650 to 48,975,697,038 B, leaving 24,302,962 B below 49 GB with the additional 1 GB margin intact. All six hashes and range checks passed in an offline reread. See [tests](../tests/test_racs_second.py).

Use [guarded act-research](storage.md) and the existing data. The following step is offline.

~~~bash
python -I -S -B scripts/guarded.py --reserve-mib 64 -- bash scripts/reproduce.sh racs_second
~~~

On a fresh installation with sufficient transfer budget and host headroom, the bounded acquisition command is `python -I -S -B scripts/guarded.py --reserve-mib 160 -- python -B -m actx.racs_second --acquire`. The current installation needs no further copy. Do not edit the original survey manifests or the existing raw inputs.
