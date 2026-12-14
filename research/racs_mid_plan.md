# Z101 · Transfer to a common-beam spectrum, independent sky and a second millimeter instrument

14 December 2026. Before RACS-mid source measurements. [Z99](../reports/racs_resolution_cells.md) finds a much larger positive ACT center contrast for flat than steep NVSS–ASKAP spectra, with substantial weakening under a switch to older radio catalogs. [Z86](../reports/racs_spt.md) previously established the geometry and synchrotron catalog test for the southern region. Earlier local tests have used both instruments and portions of these skies for other questions.

## Design and prediction

Use [RACS-mid](https://arxiv.org/abs/2311.12369) at 1367.5 MHz from [CSIRO CASDA](https://casda.csiro.au/casda_vo_tools/tap). Select the 25″ catalog to match the first ASKAP beam. The higher radio band is close to NVSS and obtained with a different instrument from NVSS. Use positions and integrated flux at corrected declination in [−55.05°, −24.95°) for all sources ≥8 mJy. Two successful aggregate queries gave 169,167 rows, primary keys between 1 and 2,154,542 and a 25″ beam. Six guarded projections of broad sky strips with separate hashes, no target list. Keep total project ledger below 49 GB and [host guards](storage.md) active.

Use the original [ASKAP pair](racs_epochs_plan.md) cuts on both resolution classes as in [Z98](racs_resolved_plan.md) without requiring any previous survey. 20 ≤ geometric mean F < 300 mJy. Match the low1 location to the nearest RACS-mid source within 10″, require reciprocity and no other mid neighbor within 90″ in the projected catalog. Exclude spurious mid flags. Use Aₘ = ln(M/F) / ln(1367.5/887.5) where M is integrated mid flux. Retain both source codes. Flat is Aₘ ≥ −0.5 as in Z99. The target is the difference in ACT or SPT 40″ excess matches comparing flag 1 with flag 0 in the **low2** catalog. We predict a larger difference under a flatter measured spectrum. We may see attenuation if NVSS variability or its larger beam drives the previous result.

Apply [Z99c](racs_resolution_cells_plan.md) main bins, matching brightness, index and S/M code. The primary tests are the flat-minus-steep difference in excess for

* ACT **south** (−55° to −40°), a separate sky region from Z99, using the Z85 footprint and control cuts.
* [SPT-SZ](https://arxiv.org/abs/2003.03431) published synchrotron matches using the Z86 inset, without ACT footprint or detection selection.

These overlap substantially in sources. Use joint spatial deletions within each comparison and the seven grids with 0.0125 Student tails. Consider a result replicated across both only when both lower limits are positive. An interval covering zero does not establish equality. Examine the ACT northern overlap on common support with NVSS for a paired change in flat and differential effects. Check first-epoch flux alone with mid, the two brightness regimes, finer or shifted cells, controls, matching radii, mid neighbors, flags and missingness. Quantify lost support by number, flag, brightness and events. Keep positive and negative results. Use discrepancies to diagnose epoch, beam, brightness scale and spectral conditioning.
