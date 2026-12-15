# Z140 · Transfer the sign prediction to galaxies outside the lensing comparison

15 December 2026 after [Z139](../reports/tail_scale.md). The overall local completeness-weight response of single-CIB minus standard y changes sign between 2.1′ and the 15′-support concentrated filter on the bracket-safe ACT lensing sample. There is a weaker indication of this in the first and second adjacent steps. This sequence was exploratory. Test a sharp prediction for the **overall shift** at other sightlines.

## Population and frozen predictions

Start from the same A sites, overlap weights per object and 15′ source clearance with every mask bracket passing. Partition once by the Z136 ACT lensing requirement, including center and at least four available controls. The full complement of passing this requirement is the prediction set. Allow shared cells and normalize integer completeness weight C within each local stratum separately inside each subset. Check for overlap of sky areas by separately restricting to 6° cells with no paired source-cleared sites, and then to centers with no paired site within 30′. The latter have geometrically disjoint 15′ angular support from the comparison sample. Shared microwave observations, optical tiling and prior use of A in other contexts remain. These are separate sightlines for the broad-window test, **not** an independent survey or an entirely blind galaxy sample. Do not use WH24 pairs.

For $D_W = \Delta_C[W(y_\mathrm{single}-y_\mathrm{standard})]$, predict on the full complement
1. $D_{2.1}>0$.
2. $D_\mathrm{broad}<0$.

Require both of the first two simultaneous two-sided 95% intervals to have those signs. Include $D_{2.1}-D_\mathrm{broad}$ in the same family. Run 19,999 geographic bootstrap draws, retaining the two fixed regions and zero cells. Keep the main 6° grid and report all larger grids. Reproducing only the ordering, or only one sign, is a failed joint prediction. Compare the two populations directly using paired geographic resampling. Treat a difference as secondary. Reproduce the discovery values from Z139 before applying the comparison. Retain cap summaries, deletion extrema, counts, cell overlap and whole-A estimates.

## Instrument and contaminant checks

* Keep $W_\mathrm{broad}$ fixed as previously specified. Add a mid-scale window of the same functional form, same 15′ support, degree 16 and compensation, maximizing energy between 3,500 and 7,000. This tests the higher frequencies within both products' apparent passbands. Test the energy within that interval, leakage above 11,000, beam truncation and native sampling as in Z138. Compare $D_\mathrm{mid}$ to $D_\mathrm{broad}$ and zero. If signs resolve in opposite directions, the pattern can occur between two concentrated windows, subject to their leakage. The narrow 2.1′ filter has significant response above 11,000. Include a second design centered on 11,500–16,500, degree 36 with the same support and edge constraints, to expose the high-frequency contribution. Retain diagnostics regardless of concentration.
* At each site retain an indicator of the 126″ NVSS veto used earlier. Estimate all three shifts after the veto by recreating strata among survivors. Show the differences from the original responses, paired within the same blocks. This probes the role of proximity to a radio catalogue detection, without assuming full removal of contamination. These tests and narrower windows are secondary. Keep all four maps and unit, localized reweighting and discrete-step summaries available for diagnosis.
* Report results in their native normalization. Positive and negative lobes each integrate to one in magnitude. Equal integrated lobe weights do not imply equal calibration to extended emission. Model the response to positive Gaussian components with widths 1.6′, 3′, 6′ and 10′. Combined products have scale-dependent foreground mixing and needlet weights. Avoid assigning the shift to a single emission mechanism from these comparisons.

## Computation

Read only existing data and verify raw checksums. Keep compact summaries. No galaxy-level output or full filtered maps. Respect [the host interlocks](storage.md). The [Z138 kernel](tail_window_plan.md) implementation is locked for the primary test. Use a separate evaluated polynomial for later designs, checking it against independent WCS and angular distances at sampled positions. Compare reproduced discovery values and the two-half union before drawing inferences. A subsequent stage can test agreement in angular weighting with convergence on the original lensing set.
