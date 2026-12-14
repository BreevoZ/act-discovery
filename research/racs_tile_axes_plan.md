# Z106 · Do nearby radio axes align preferentially within the same ASKAP tile?

14 December 2026 after [Z105](../reports/racs_pair_geometry.md) bcc8e99. Near the 385 documented compact matches to AT20G, the average cosine of twice the angle difference with the ten nearest other radio sources is 0.337. This is a diagnostic found after the null direction test. The public RACS-low1 data are already local. We have not measured alignment in the following disjoint faint sample or stratified by crossing tile labels.

## Question

Nearby true galaxy orientations might be correlated. A survey can also correlate apparent shapes within a common observation, particularly for weakly elongated objects. We predict higher alignment for a target and neighbors carrying the **same low1 tile label** than for comparably distant neighbors on the other side of a boundary. A discontinuity in the survey label would provide evidence of a survey contribution. This cannot identify a unique instrumental cause. Overlapping mosaics may share data, and label changes need not follow a regular grid.

## Primary comparison

Use [RACS-low1](racs_inputs.md) in −55° ≤ declination < −25°, absolute Galactic latitude >20°, one fitted Gaussian, total to peak below 1.12, no other entry in the local ≥8 mJy projection within 90″, low1 integrated flux **10 to below 15 mJy**. Both members must meet these cuts. This excludes every [Z104](../reports/racs_at20.md) radio object, including the local calibration pool for Z105. No radio spectrum, low2, AT20G, ACT or SPT condition. Tile is the prefix of the Gaussian identifier before its final underscore. Count duplicate identities, check isolation, and compare with [published RACS catalog procedures](https://arxiv.org/abs/2109.00956).

Take each target as origin and parallel transport every neighboring axial angle using the great circle. Form directed pairs 0.20° ≤ separation < 1.20°. Bin separation in 0.10° steps. In each target and bin with both labels, subtract the mean cosine of twice the relative angle for neighbors with different tile label from the mean for neighbors with the same label. Give all supported bins of a target equal weight, then average equally over supported targets. Repeat after deleting each occupied sky region on the seven [Z101 grids](racs_mid_plan.md). Remove both endpoints in that region and rebuild all support and averages. Also delete one low1 tile at a time with the same rule. Require positive lower limits for **both** the outer spatial 95% Student interval and the tile interval for this single primary test.

## Diagnostics and attempts to falsify

* Verify spherical geometry and signs on synthetic and direct cases. Count anchors, pairs, tiles and boundary support. Quantify residual displacements in separation, brightness, radio size, noise, orientation and distance to the tile center.
* Repeat the comparison with narrower and broader radial bins, balancing axial bearing, controls on other neighbor features, isolation and angular scale changes. Check the sine component, which should average to zero under reflection symmetry. Examine shape-weighted alignment and preferred global axes.
* Shift the tile pattern or permute axes locally to assess unrelated direction patterns. Test recovery in synthetic skies and compare single-field and neighboring-field estimates. Assess whether a few fields dominate. Inspect other flux ranges, more elongated or resolved objects, both Galactic hemispheres, near and far objects and the low1/low2 match pool. Strong agreement only in this faint subset would limit generality.
* Compare with prior work on [FIRST](https://arxiv.org/abs/1708.00301), [LoTSS](https://arxiv.org/abs/2008.10947) and relevant RACS studies before any novelty claim. Pursue implications for ACT radio selection and for correction or validation on held-out sources, separately from the primary test.

Use the [host interlocks](storage.md). Existing data only. Build pairs in memory with no large stored intermediate.
