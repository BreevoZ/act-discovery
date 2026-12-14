# AT20G inputs and two inconsistent declinations

14 December 2026 · [Z104 protocol](racs_at20_plan.md) e766098 · [Reader](../src/actx/at20_inputs.py) 9558c56 · [Tests](../tests/test_at20_inputs.py)

The [AT20G survey](https://arxiv.org/abs/0911.0002) from 2004–08 includes 5,890 sources in the southern hemisphere. The [HEASARC description](https://heasarc.gsfc.nasa.gov/W3Browse/radio-catalog/at20g.html) gives a nominal threshold of 40 mJy, and south of −15° estimates 79% completeness above 50 and 91% above 100 mJy per beam. Our conditional counts of matches at given integrated flux thresholds need not have those completeness fractions. The [6 km visibility study](https://academic.oup.com/mnras/article/434/2/956/1077761) uses long and short baseline amplitudes at 20 GHz. The ratio 0.86 corresponds to roughly 0.15″ for a Gaussian model. Different source structures can give the same ratio.

## Pinned public files

At 16:34 UTC obtained these two [HEASARC database exports](https://heasarc.gsfc.nasa.gov/FTP/heasarc/dbase/tdat_files/) in the guarded project environment. The object-level hypotheses were committed before either file was read. No radio positions were sent to a query service. Paths are relative to `data/raw`. The linked files are the source endpoints. SHA-256 values here are locally measured on first retrieval. ETags and content lengths were checked in the HTTP response, with identity encoding and no redirects. The first retrieval also checked the gzip CRC. These checks cannot authenticate the scientific correctness of an archive row.

| Input | Compressed bytes | ETag without quotes | SHA-256 |
|---|---:|---|---|
| [heasarc_at20g.tdat.gz](https://heasarc.gsfc.nasa.gov/FTP/heasarc/dbase/tdat_files/heasarc_at20g.tdat.gz) | 267,507 | `414f3-5b081e1f4de1a` | `ad926cd457bb0790e29ae1e1b75beb8cefbfd5fae1a0c84383fb3e03d58c0205` |
| [heasarc_at20gharc.tdat.gz](https://heasarc.gsfc.nasa.gov/FTP/heasarc/dbase/tdat_files/heasarc_at20gharc.tdat.gz) | 288,961 | `468c1-5b081e1e0bdcd` | `9675ce39225d71bda15f8f2e9781bb28b6e74192bb2f63b04900846e3ee4f252` |

The ledger charged 556,468 B in total. Parse in memory with strict record widths. Keep the original bytes intact. The local offline stage checks file size, SHA-256 and gzip integrity and recomputes both the [audit](../results/at20_inputs_audit.csv) and the [list of discrepancies](../results/at20_inputs_flags.csv).

## Use identity before position

Every main name occurs exactly once in each table. Their 5,890 right ascensions agree. Truncating the coordinates to the sexagesimal precision in the J names checks the main table independently of the join. All main positions agree with these boxes to serialization accuracy.

| Source | Main declination | High-resolution table declination |
|---|---:|---:|
| AT20G J195345-413800 | −41.633389° | +19.896019° |
| AT20G J222918-405132 | −40.859000° | +22.488503° |

Each anomalous value numerically equals right ascension in degrees divided by 15 to within 10⁻⁸. The corresponding Galactic coordinates also differ. The origin of the discrepancy is undetermined. Use the main sky positions and a unique name join for the visibility data. Eleven separate records flagged as extended have an empty 20 GHz flux field in the main table and a numeric value in the visibility table. All other 20 GHz flux densities agree. Count main catalog membership independently of flux availability. For brightness tests use the high-resolution table for all sources. Also suppress matches with any of these 13 names as a diagnostic.

## What counts as compact?

The [AT20GHARC fields](https://heasarc.gsfc.nasa.gov/W3Browse/all/at20gharc.html) give up to eight bias-corrected ratios in ascending order. Missing visibility data for 351 objects agree exactly with flag n. Among 5,539 measured objects, 11,608 values include 32 negative values in 25 sources. Noise can also put ratios above one. Keep the reported values without truncation. Compute comparisons in integer hundredths, including equality. The predeclared mean gives 4,419 compact sources. Taking the lowest value gives 4,259, reproducing the count in Table 4 of [Chhetri et al.](https://academic.oup.com/mnras/article/434/2/956/1077761). Taking the largest gives 4,539. A single low measurement can reflect either angular structure or noise. Coverage over hour angle varies. These classifications are proxies for small-scale emission.

## Reproduction

Read the [storage instructions](storage.md) first. Both files are present in this installation. The following requires no download.

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 80 -- bash scripts/reproduce.sh at20_inputs
```

In a fresh, guarded installation with a sufficient download allowance and an initialized data directory, the retrieval entry point is `python -m actx.at20_inputs --acquire` inside the same launcher with 192 MiB reserved. It reuses validated files, pins responses, records transfers before streaming, requires matching range headers for a partial file and checks both digests before analysis.
