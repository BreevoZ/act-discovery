# Z104 · Identify the high-frequency component behind the low-frequency size association

14 December 2026 after [common odds](../reports/racs_mid_odds.md) and [held-out width models](racs_boundary_plan.md) e3b6589. No individual AT20G rows have been read for this study. The low2 label describes angular structure around a ten arcsecond beam. A high-frequency compact component could still dominate at millimeter wavelengths. Conversely selection in a shallow, resolved or noisy survey can disguise a lack of relation.

## External anchor

Use the published [AT20G survey](https://arxiv.org/abs/0911.0002) at 20 GHz from 2004–08, [HEASARC](https://heasarc.gsfc.nasa.gov/W3Browse/radio-catalog/at20g.html), and the [Chhetri et al. catalog](https://academic.oup.com/mnras/article/434/2/956/1077761) of 6 km visibilities, [HEASARC](https://heasarc.gsfc.nasa.gov/W3Browse/all/at20gharc.html). Keep the main sample for detection and the visibility table for angular tests. The 40 mJy selection is incomplete. Inspect source names, position errors, coordinate matches, numeric limits and missingness. Where archives permit, use all-sky compressed files under the project ledger with [disk safeguards](storage.md). Do not send target positions to a service.

## Predictions

Use the full [Z101](racs_mid_plan.md) radio selection and corrected mid matches before imposing any ACT or SPT condition. Select 20 ≤ F < 300 mJy. Require agreement within 10″ between the low1 and AT20G positions and a unique reciprocal ID. Check associations with 5″ and 20″ limits, shifts and ambiguous cases. Compare low2 flag 1 and 0, conditional on F, Aₘ and code as in [Z99c](racs_resolution_cells_plan.md). Flat spectra have Aₘ ≥ −0.5. Main outcomes in that group are

1. A match to the main AT20G catalog. We expect a higher rate in flag 1.
2. A match with evidence of a compact sub-arcsecond high-frequency component. Use the source mean of all reported valid bias-corrected visibilities, threshold ≥0.86. Count missing high-resolution data as no **documented** compact match in this endpoint. Bound the uncertainty from missing visibilities by assigning them adversarially between flags. Also check the fraction using individual measurements above threshold, the lowest measurement and the published classifications where reported.

Apply complete region deletions on the [Z101 grids](racs_mid_plan.md) with 0.0125 Student tails. Also give the common conditional odds ratio, the steep comparison and instrument overlap as diagnostics. Examine the role of 20 GHz brightness thresholds of 50 and 100 mJy, upper-band slopes, beam, noise and size. Among microwave and 20 GHz detections, inspect whether the extra incidence reflects documented high-frequency cores or more diffuse sources. Check unmatched sources at ACT and SPT directly. Avoid inferring intrinsic luminosity from flux-selected measurements. Limited support and different epochs must be reported. If access or support fails, retain diagnostics and proceed with the available microwave data.
