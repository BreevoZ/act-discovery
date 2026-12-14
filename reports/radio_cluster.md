# Why the ACT radio-cut response can change sign near clusters

14 December 2026 · Z62 · [X-ray protocol](../research/radio_cluster_plan.md) at 0424b07 · [Angular predictions](../research/radio_rotation_plan.md) at 69ac419 · [Transfer checks](../research/radio_transfer_plan.md) at 8edb720 · [Methods](radio_rotation_method.md)

**A veto based on nearby radio sources changes which parts of galaxy clusters enter a stack.** In a sample of 75,092 eligible DESI luminous red galaxies (LRGs) within 10′ of ACT cluster positions, the compensated Compton-y mean is **61.8 ± 8.7 lower** after a disk veto than after a ring veto. All y differences here are in **10⁻⁹**. Keeping the actual vetoes and averaging the map in angle around each cluster gives **−101.1 ± 7.4**. The remaining angular difference is **+39.4 ± 4.8**, close to what we measure at rotated positions with no requirement for a galaxy. This cancellation matters when interpreting stack changes as evidence for gas or radio emission.

## Definitions and scope

Use the 2.1′ [ACT DR6.02 compensated aperture](radio_veto_method.md). The field F is the average y in a disk less that in the adjacent approximately equal-area annulus. Both are clear of the ACT source masks. D drops positions with an [NVSS](../research/radio_inputs.md) detection in that disk. A instead drops positions with a detection in the annulus. **Exchange** means mean F after D less mean F after A. It can have a different sign from the change produced by either cut alone. In particular, switching cuts changes membership. The two retained sets need not be nested.

Start from [Z60](radio_aperture.md) clear anchors at 0.45 ≤ z < 1.05 with at least one LRG neighbor in 4–7′. A cluster neighborhood is a projected distance of at most 10′ to the nearest catalog center regardless of redshift. It includes chance alignments. We use two populations. The matched test requires support for both redshift environments. The larger angular test uses all eligible anchors irrespective of companion velocity, including those at intermediate velocity. Their estimands differ.

## Does the matched reversal replicate on X-ray centers?

Use common western sky, Galactic longitude above 180°, with the existing |b| > 20° limit. Compare [12,247 eRASS1 primary clusters and groups](https://erosita.mpe.mpg.de/dr1/AllSkySurveyData_dr1/Catalogues_dr1/BulbulE_DR1/erass1cl_primary_v3.2.html) with [10,040 ACT DR6 clusters](https://arxiv.org/html/2507.21459v3). An X-ray center with no ACT centroid within 5′ is called X only. This is an angular criterion. Cross-matched objects can differ in mass, redshift, profile, radio activity, detectability and noise from the remainder. Catalog holes and depth variation are possible. We make no completeness correction.

|Western region|All eligible|Matched before radio cuts¹|Exchange, matched|Exchange, all eligible|
|---|---:|---:|---:|---:|
|Outside X|512,350|339,101|+38.7 ± 2.8|+43.1 ± 1.9|
|Inside X|28,994|4,721|−5.0 ± 16.2|−13.3 ± 12.1|
|X only|17,812|1,992|+30.9 ± 22.2|+52.9 ± 10.9|
|X with ACT|11,182|781|−38.5 ± 21.9|−120.0 ± 23.6|
|Outside ACT|499,502|329,828|+45.0 ± 2.9|+48.8 ± 1.9|
|Inside ACT|41,842|9,265|−21.1 ± 18.4|−65.3 ± 11.7|

¹ Counts before the radio cuts on their common support. Matching is repeated within each region. Subset counts after matching need not add to the parent count. See [counts](../results/radio_cluster_sample.csv), [matched profiles](../results/radio_cluster_map.csv) and [unit-weight profiles](../results/radio_cluster_all.csv). Bars below show ±1.96 spatial standard errors, with no multiple-comparison adjustment to the bars.

![Galaxy population and disk versus annulus cuts](../figures/radio_cluster.png)

Of [four planned X-ray tests](../results/radio_cluster_test.csv), the inside-minus-outside exchange is **−43.7 ± 16.1** (95% paired bootstrap −75.6 to −15.1, four-test Holm p = 0.0071 under the block sign approximation). Inside alone is consistent with zero. The X-only exchange relative to outside is −7.9 ± 22.4. With the additional requirement that the LRG also be outside ACT neighborhoods, the matched exchange itself is +37.3 ± 22.4. All six [larger block variants](../results/radio_cluster_coarse.csv) keep the inside-minus-outside 95% interval negative. [Radius and redshift restrictions](../results/radio_cluster_check.csv) reveal poor support, down to 26 galaxies in the redshift-compatible X sample. A negative exchange for the general X-ray population is **not established**.

## Change the angle, preserve the distance

For each anchor use 16 [rotations around the same center](../src/actx/radio_rotation_data.py), requiring 8 or more valid angles. The map and veto can be moved separately. Each anchor has unit total weight over valid controls.

* **O** uses the galaxy and its actual vetoes. **B** keeps those vetoes and replaces only F by its average around the cluster at this anchor's radius. This preserves a dependence on cluster properties, distance and even the angular mix of available controls. O − B measures the extra response at the original angle.
* **H** uses the rotated map and rotated veto at the same angle. **U** averages them over independent angle draws on that ring. H − U retains only within-ring covariance. Any map value common to all angles at that radius cancels in H − U. See the [exact identities](radio_rotation_method.md).

|Region, unit-weight anchors|O|B|O − B|H − U|
|---|---:|---:|---:|---:|
|ACT east, 34,032|−52.0 ± 12.7|−96.8 ± 10.5|+44.8 ± 7.2|+38.2 ± 3.1|
|ACT west, 41,060|−69.8 ± 11.9|−104.7 ± 10.4|+34.9 ± 6.3|+35.2 ± 2.8|
|X with ACT, 10,980|−124.7 ± 24.1|−141.4 ± 21.3|+16.7 ± 13.2|+32.1 ± 6.5|
|X only, 17,466|+50.8 ± 10.6|+1.8 ± 3.5|+49.0 ± 10.4|+43.9 ± 4.2|

[Full table](../results/radio_rotation_main.csv). All four [eastern predictions](../results/radio_rotation_test.csv) have the specified signs. Eastern 95% bootstrap intervals in column order are [−76.8, −27.1], [−117.7, −76.9], [+30.8, +58.9] and [+32.2, +44.5]. All four sign tests hit the simulation floor (adjusted 0.00004). This is a follow-up in existing data. These small nominal values depend on the spatial resampling assumptions and the four-test family. The original matched measurement already included east. Eight clusters have anchors on both sides of the longitude boundary.

![Angular control and prediction across separate cluster sets](../figures/radio_rotation.png)

In the east the mean changes from +159.9 to +83.3 after D, to +135.3 after A and to +60.5 after both. Just 2,514 of 34,032 galaxies are within 2.1′ of an ACT center. This group's share of the retained sample falls from 6.88% under A to 5.20% under D. With the actual denominators it [contributes](../results/radio_rotation_radial.csv) −90.9 ± 9.7 to the total O of −52.0. The other galaxies contribute +38.9 ± 7.1. The analogous core contribution to B is −91.4 ± 9.9. Weight changes between radii and changes of the mix within each radius both enter these terms.

## How much transfers?

Use [radial profiles estimated across the sky split](../results/radio_rotation_training.csv), removing shared centers from training. Use the **evaluation** region's actual galaxy distances and vetoes. Fit to the mean over rotated sites in **training**. Panels b and c plot the evaluation profile and disk-minus-annulus population fractions at distance-bin midpoints. Fractions are per bin of unequal width. Bars in a and d are ±1.96 spatial errors.

|Evaluation region|Two-bin prediction|Twelve-bin prediction|Twelve bins and ACT signal-to-noise|Measured B|
|---|---:|---:|---:|---:|
|East|−69.1 ± 7.1|−79.9 ± 8.5|−85.2 ± 9.7|−96.8 ± 10.5|
|West|−77.3 ± 7.4|−93.8 ± 8.5|−108.7 ± 10.4|−104.7 ± 10.4|

The [paired residual B minus prediction](../results/radio_rotation_transfer.csv) using twelve bins is −16.8 ± 6.1 in the east and −10.9 ± 6.3 in the west. Including the fixed-filter ACT signal-to-noise gives −11.6 ± 5.0 and +4.0 ± 5.0. This extra dependence does not transfer uniformly. Even with flagged centers removed, the latter pair is −13.7 ± 4.8 and +3.3 ± 4.8. Detection significance depends on the microwave sky itself. Any claim about the uncontaminated gas profile would require additional assumptions.

## Attempts to break the interpretation

1. **Change angular support.** On the 23,698 eastern anchors with all 16 angles clear, O is −92.0 ± 18.2, more negative than in the main sample. B moves with it to −134.5 ± 14.7. O − B remains +42.6 ± 9.3. Using opposite-half controls gives +44.7 ± 8.1. Farther than 5′, B is −0.2 ± 1.8. [Coverage and redshift checks](../results/radio_rotation_check.csv) and [larger sky cells](../results/radio_rotation_coarse.csv).
2. **Make the two angles distinct.** In the pooled ACT sample the [paired difference](../results/radio_rotation_angles.csv) (O − B) − (H − U) is +2.8 ± 4.5. Forcing the map and veto directions used in U to differ gives +0.01 ± 4.50. Taking even directions for one and odd for the other, then reversing, gives −0.5 ± 4.6. Overlapping apertures and correlated structure remain. A small difference cannot establish statistical independence or equivalence.
3. **Change the maps and scale.** In the east, B on the CIB-deprojected y map is −96.5 ± 10.5. With the broader triple-deprojection product it is −48.3 ± 7.8. On tSZ-deprojected temperature it is +13 ± 25 nK, with O − B of −31 ± 56 nK. The standard y exchange is −19.5 ± 6.8 at 1.2′ and −65.1 ± 15.1 at 2.4′. These are correlated diagnostics with different transfer and noise properties.

An elevated y stack after a radio cut in typical LRG fields and a diminished one near ACT clusters can coexist. Even [survey randoms](radio_random.md) respond positively to D. The evidence favors a strong role for changing the distribution of sampled radii near microwave peaks, alongside a positive angular response. The rotated positions can include the same gas, galaxies, radio sources and noise, particularly in the core. Neither component is an experimental separation of photons. Use the conditional random test and the same-center angular check together when the target lies near a selected peak. Keep the absolute changes, full selection rule and changes in radial composition visible.
