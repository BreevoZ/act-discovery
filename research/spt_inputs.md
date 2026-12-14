# A classification mismatch in two copies of the SPT-SZ point-source catalog

14 December 2026 · [Z86 protocol](racs_spt_plan.md) at 72ef460 before catalog retrieval · [Everett et al.](https://arxiv.org/abs/2003.03431) · [SPT release](https://pole.uchicago.edu/public/data/everett20/) · [NASA archive](https://lambda.gsfc.nasa.gov/product/spt/spt_everett2020_ps_catalog_info.html)

**114 of 4,845 entries (2.35%)** have published type sync but tabulated probability of a 150–220 GHz spectral index above 1.51 exceeding 0.5. The [catalog documentation](https://heasarc.gsfc.nasa.gov/W3Browse/catalog/sptszspsc.html) and [article](https://lss.fnal.gov/archive/2020/pub/fermilab-pub-20-312-ae.pdf#page=17) describe the 0.5 probability split. The effect is one-sided. All 865 dust entries have probability above 0.5. There are no ties. The 114 exceptions range from 0.500772 through 0.644238, so ordinary six-place rounding around the threshold cannot explain them. The numeric rule gives 3,866 synchrotron entries, compared with 3,980 in the class column.

## Check at the original release

Match on exact unique source names. The 2020 v3 ASCII release and the HEASARC conversion agree for **every** source name, probability and type. All nine further numerical checks (position, best spectral index between 150 and 220 GHz, detection significances and raw fluxes in all three bands) also agree exactly. This localizes the inconsistency to the published columns or their interpretation, upstream of the HEASARC conversion. We have no basis for changing either column. Use the published type for the specified test, preserve a numeric alternative, and measure the consequence. The two representations share one observation.

[Per-column agreement](../results/spt_release_agreement.csv) · [Counts and ranges](../results/spt_release_diagnostic.csv) · [Affected identifiers and quantities](../results/spt_release_mismatch.csv) · [Cross-check](../src/actx/spt_release.py) · [Test](../tests/test_spt_release.py)

## Provenance

Two HEAD requests returned no body. The two GET requests used If-Match, no redirects, raw lengths bounded by the response sizes and an existing locked transfer ledger. File checksums record the original local downloads. Require the same bytes before reuse.

|Source|Size, B|ETag|SHA-256|
|---|---:|---|---|
|[HEASARC gzip](https://heasarc.gsfc.nasa.gov/FTP/heasarc/dbase/tdat_files/heasarc_sptszspsc.tdat.gz)|540,234|`"83e4a-5d74fb469775a"`|`8d20781597b89780464489a0f048831b1b829bcc2df4b5596804497dae2a9c37`|
|[LAMBDA v3](https://lambda.gsfc.nasa.gov/data/suborbital/SPT/everett_2020/Everett20_SPT-SZ_PS_catalog_v3.dat)|1,374,610|`"14f992-5a34572fff040"`|`ccf4a5c9887d0286b51840471edcf0f5aaab66c3890da134a599b071861aaec4`|

The gzip expands to 1,279,095 B in memory. Its header gives 34 fields. The v3 TSV has 32 columns plus a header row. Preserve version and units. An additional 50,341 B for the NASA release page identified the correct v3 file. Total ledger increased from 48,975,697,038 to 48,977,662,223 B. There are 22,337,777 B left under the internal 49 GB ceiling. No remote matching, uploading or full survey map transfer.

Use the installed guarded [act-research environment](storage.md). Both already present.

~~~bash
python -I -S -B scripts/guarded.py --reserve-mib 64 -- bash scripts/reproduce.sh spt_inputs spt_release
~~~

On a fresh installation with separate budget, use the same guard with 192 MiB and commands `python -B -m actx.spt_inputs --acquire` then `python -B -m actx.spt_release --acquire` as two separate batches. [HEASARC reader](../src/actx/spt_inputs.py). Never replace existing originals or partial files.
