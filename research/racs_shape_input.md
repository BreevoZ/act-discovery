# RACS-low2 shape inputs

14 December 2026 · [Z109 design](racs_repeat_axes_plan.md) 1dec4c5 before acquisition of shape records · [First projection](racs_second.md) · [Reader](../src/actx/racs_shape_input.py) · [Tests](../tests/test_racs_shape_input.py)

Use CSIRO's [CASDA TAP](https://casda.csiro.au/casda_vo_tools/tap) and the public AS110 RACS-low2 v02 Stokes I source catalog. Credit ASKAP, CSIRO and [Duchesne et al.](https://doi.org/10.1017/pasa.2026.10225). Only supplement fields absent from the existing local projection. Catalog angles are in degrees east of north. Axes and beam are in arcseconds. The structure code represents the original PyBDSF classification and can predate regrouping.

## Selection and queries

An 841 B field description request identified the fitted axes, PA and PSF angle. The 23,907 radio-selected objects already studied all have low2 integrated flux from 15.9 to 360.9 mJy. Use only public sky limits and a broad 15 to below 500 mJy flux interval. The first request returns the PSF lookup table. The second shows the first of six disjoint bands using the original edges −55.05, −50, −45, −40, −35, −30 and −24.95 degrees. Request ADQL CSV with identity encoding and MAXREC one larger than expected.

~~~sql
SELECT field_id,psf_maj,psf_min,psf_pa,COUNT(*) AS nrow FROM AS110.racs_low2_v02 WHERE dec_corr >= -55.05 AND dec_corr < -24.95 AND total_flux >= 15 AND total_flux < 500 GROUP BY field_id,psf_maj,psf_min,psf_pa ORDER BY field_id,psf_maj,psf_min,psf_pa

SELECT id,maj_axis,min_axis,pa FROM AS110.racs_low2_v02 WHERE dec_corr >= -55.05 AND dec_corr < -50 AND total_flux >= 15 AND total_flux < 500 ORDER BY id
~~~

The PSF lookup matches every field and size combination and count in the earlier projection, with a unique angle for each key. Some fields appear with several PSF sizes. Verify every ID against the earlier sorted array. Require finite values, positive ordered sizes, one source per ID and one PSF per three-column key. These are original CSV byte hashes for local reproducibility. A serialization change at the archive would need separate checks.

| Part | Rows | Bytes | SHA-256 |
|---|---:|---:|---|
| PSF | 272 | 9254 | `e559ee31cc1ed33216a670737ddee076cd9638c77222f66a079c43ee9310f836` |
| 0 | 22292 | 650816 | `7e28b7ca81eca5bbf2473179c9a2153caea17e449b90706058583319134bbee9` |
| 1 | 24562 | 719157 | `81cc22723d6addfdbc68bc371b5e10977cafa700a3ca9c60aaefdc74db3f3775` |
| 2 | 26921 | 789613 | `442d355ea53ab7d05436a3389ea112ba96da96d0a4d0d1240bd180ce0ddcc825` |
| 3 | 28766 | 843237 | `500a60dffd31a16f28c81f7a18636807ab159d37b1b8c71d7ff81a4f1b2e4cf3` |
| 4 | 30491 | 895900 | `54661cf3a671361ac089e146fda56ac199354290a4aa2b95fe09cbe09e6db19d` |
| 5 | 33125 | 974096 | `1c73ae1da1fa14b2a4c5b45d7964b582f783e094a1f98efcb46773a6f2d7cc79` |

The seven files total 4,882,073 B, excluding metadata. The ledger moved from 48,993,974,093 to 48,998,857,007 B, with 1,142,993 B remaining below the 49 GB working limit and the additional 1 GB margin intact. Keep the earlier data, including the [interrupted mid band](racs_mid_inputs.md). No files in the raw directory are tracked in this step.

Use [the guarded environment](storage.md). The default step is offline.

~~~bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 64 -- bash scripts/reproduce.sh racs_shape_input
~~~

On another installation with sufficient download budget, compatible guards and the original projection, run `python -I -S -B scripts/guarded.py --reserve-mib 144 -- python -B -m actx.racs_shape_input --acquire`. Never replace existing verified copies. A partial response is retained for review.
