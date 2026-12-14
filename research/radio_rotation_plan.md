# Z62b · Angular controls around the same halo

14 December 2026 after cf771f3. [Z62](radio_cluster_plan.md) finds a smaller disk-versus-ring response inside 10′ of X-ray centers. The X-only subset is consistent with the field response. With **all** 11,182 clear LRG anchors near X-ray centers that have ACT counterparts, the unadjusted contrast is −120 ± 24 in units of 10⁻⁹. The corresponding result on 41,842 anchors in western ACT neighborhoods is −65 ± 12. These discoveries motivate an angular control. We have looked at the matched ACT sign across the full footprint. East is geographically separate from the western raw-sample investigation, but the data have already entered prior exploratory analyses.

## Ring design

Start with **all Z60 anchors** in 10′ of the nearest ACT center or, in the west only, nearest eRASS1 center. This includes the intermediate group and requires a nonempty 4–7′ neighbor annulus as before. Impose no companion matching or veto-survival strata. Use unit weights. Keep cluster associations determined by angle alone. Label ACT east by anchor Galactic longitude ≤180°. Center the controls on the associated cluster. At precisely the same cluster-centric separation generate 16 positions in directions rotated relative to the original direction by (k + 1/2) × 22.5° for k from 0 to 15. Use exact spherical geometry. Reapply the Z60 sky limits and clearance checks at each rotated position. Keep anchors with at least 8 valid rotations. Never relocate an ACT cluster after rotating the galaxy. Keep target labels unchanged at footprint boundaries.

At each original and rotated position measure the ACT aperture F and NVSS veto survival V using the [same maps and cuts](radio_aperture_plan.md). Denote original values by subscript 0 and averages over eligible rotations by ⟨ ⟩. Over anchors i form four ratios for each veto V, then take the disk-veto ratio less the annulus-veto ratio in each row.

|Quantity|Numerator summed over i|Denominator summed over i|
|---|---|---|
|O, galaxies|V₀ F₀|V₀|
|B, same veto, rotated maps|V₀ ⟨F⟩|V₀|
|H, coincident measurements at rotated sites|⟨V F⟩|⟨V⟩|
|U, independent angles at fixed anchor|⟨V⟩ ⟨F⟩|⟨V⟩|

Thus O − B isolates the extra response at the galaxy angle, and H − U isolates the within-ring covariance response. The latter has an exact zero contribution from any constant across the valid angles of a given ring. Angular overlap can reduce sensitivity close to the cluster. Even the opposite side can lie inside the original aperture. B and U retain structure common across angles, including any central radio or dust source. They cannot by themselves establish an uncontaminated thermal signal.

## Primary comparison and attempts to falsify it

Use ordinary y at 2.1′ for the **eastern ACT sample**. Test O < 0, B < 0, O − B > 0 and H − U > 0 with two-sided block inference. All four signs are predictions. Draw 19,999 paired bootstrap samples and 99,999 two-sided sign trials on centered block influences of the ratios. Adjust across these four tests by Holm. The resampling unit is a 6° cell of the **cluster center** to keep all galaxies in the neighborhood together. Check cell size and origin, individual center leverage and stricter masks. Test constant and azimuthally varying injections on arbitrary masks.

Report the west ACT and west X-ray splits as diagnostics, repeat for the other maps and apertures, and compare core versus outskirts, full azimuthal coverage, opposite-side controls, rotation subsets, and redshift compatibility. Quantify changes of the distribution of distances. Check agreement with Z62 all-row numbers using identical conditions. Use the [Z61 survey random result](../reports/radio_random.md) as context only. It has different sky and sample weights.

Use local inputs and [bounded batches](storage.md). Save compact ring measurements and validity bits for reanalysis. Never persist cutout images. Reload raw inputs to validate geometry, sky cuts and representative map and radio values, and compare all ring summaries upon regeneration.
