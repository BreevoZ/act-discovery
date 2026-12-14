# Z75c · What would remain after removing local disks from the mask model?

14 December 2026 after 70ee476. [Z75b](radio_fainter_plan.md) gave a larger spectral difference in centered S matches than in all failures in the 30–300 mJy group. The difference taken up by **unmatched failures** is −4.30 and −4.02 percentage points. If ordinary background masks reject 10% of positions, a 40-point increase in matched rejection alone can remove 4 points from the unmatched category. Does the observed remainder actually follow this pattern? This is a diagnostic using the same positions.

## Exact deletion experiment

Use the [verified minimum cover](../reports/exclusion.md) and the same [Z74](radio_spectrum_plan.md) binary and [Z75](radio_fainter_plan.md) continuous designs. For each anchor and its eligible 24′ offsets, enumerate every S disk whose **failed pixels** intersect the original 3.7′ clearance cap. Store the sparse incidences temporarily. Validate that their union equals the original flags everywhere. Check direct spherical distances against separate geometry near the angular boundaries and across the longitude seam. Use the translated coordinates only for deciding which sites are associated, keeping native disk pixels for overlap.

For each position calculate M, an associated center within 40″, and B, a hit from a remaining disk after dropping all such centers. Allow both to occur. Let D mean at least one failure. Estimate contrasts for each of the following terms on the same rows, weights, offsets and regional refits.

* D = M + B − M B.
* The mutually exclusive remainder D − M = B − M B. If B has zero contrast but overlap grows with M, an apparent deficit of unmatched failures can result even at constant B.
* The unique contribution of local centers D − B = M − M B. Compare with M times the fraction clear at the other positions as a check on the simple chance-coverage calculation. Use other offsets for a displaced position and all valid offsets for the anchor.

Repeat with a larger radius (60″, 90″, 120″), the native origin, retaining nonrequired disks, and dropping the whole connected mask region of each associated center. Quantify sensitivity to ambiguous components. A whole region can include an unrelated object. A single physical object can contribute several disks. In crowded regions, a disk can be redundant for rejection even when required for the pixel image. Model deletion is local to each queried aperture. No change to an ACT file or reconstruction of the sky behind a hole. These are exploratory diagnostics. No independent physical source identities or causal claim.
