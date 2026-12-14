# Z39 · Move a sky selection rule and a cluster tag separately

**14 December 2026.** [Z38](../reports/coverage_gate.md) found a large drop in the contribution of ACT detections near a source mask, even after matching the geographic, redshift and tile composition. A basic alternative explanation is that the mask enters **twice**. When the cluster tag requires a nearby hole, imposing a severe restriction on holes can reduce the measured contribution even if the mask is independent of galaxies and clusters. A linear control using the usable area gave little evidence of this issue.

## New control

Translate the pair of [DR6.02 source masks](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) along right ascension without interpolating pixels. At sky location $(\alpha,\delta)$ query a mask at $(\alpha+u,\delta)$ for $u=-6,-4,-2,0,2,4,6$ degrees. All separations exceed a typical aperture diameter. This preserves the native mask shapes and declination dependence. It can change noise, dust, source density, lensing and the association with true objects. Offsets have a fixed finite extent and share the same sky. They do not form an ensemble of independent null surveys.

Start from DESI DR1 data and the same split random catalog **before** the 3.7′ source veto. Use the original radial and belt clearance and 216 candidate native areas. Require the original footprint to be good across the full aperture at every translation, including its center and the two rows bracketing science pixels. Restrict to cells where each of the three lists has 120 or more strict centers at every offset. The common area will differ from Z38. Check the unshifted results against the original data before imposing any new cuts. Keep optical pairs, detection positions and redshifts fixed. No inpainting or measurement of the sky behind masks.

For each translated pair of masks apply the original 3.7′ veto at native mask coordinates, then require 80% or 95% usable area in every band. Also form the [Z38 composition prediction](../reports/coverage_method.md) within 6° region, .05 in z and NTILE below three or at least three. Main eligibility and composition must be recomputed separately under every translation. Do not apply the unshifted source veto when evaluating the other offsets.

For the detections use the same 5′ tag and the same [broad near-minus-far operator](../reports/pair_field_method.md). Change the mask defining the tag by v in the same set of translations, independently of u. Keep both aligned and crossed assignments. Use ACT compatible and incompatible counts. Also repeat for the **clean** ACT subset with catalog flags equal to zero. The [cluster finder](https://arxiv.org/html/2507.21459v1) makes its own decisions about bright and subtracted sources. The full local catalog has 10,040 detections including 8,943 with flags equal to zero. Include an eRASS1 comparison where supported by the same western cut as in Z38.

## Crossed contrasts

For each u and v, let $M_{uv}$ be the within-stratum change (strict less composition) in the contribution of detections near the mask used for tagging. Recompute each sky mean and denominator. Define

$$
D_u=M_{uu}
-\operatorname{mean}_{v\ne u} M_{uv}
-\operatorname{mean}_{i\ne u} M_{iu}
+\operatorname{mean}_{i\ne u,\,j\ne u,\,i\ne j} M_{ij}.
$$

The last term excludes all aligned assignments. In a model $M_{uv}=a_u+b_v+k_u\,1_{u=v}$ the statistic returns $k_u$. This removes arbitrary effects additive in the gate and tag indices, without specifying the size of a typical geometric effect. The primary comparison for extra coupling is $D_0$ minus the mean of $D_u$ over nonzero u. Also report the direct change on the aligned assignments and the same strict less composition shift for **all** detections regardless of tag, at zero and averaged over the translations. Explore how much the original detection tag already changes the main contribution relative to displaced tags. Include retention and the 12 comoving $h^{-1}$ Mpc excess weighted optical neighbor count. Preserve both earlier optical windows.

Use a two-sided Holm family of eight new comparisons. For compatible ACT detections in the full and clean lists, test three comparisons each. These are the mean $D_u$ over **nonzero** shifts, the additional coupling at zero and the change for all compatible detections at zero relative to its displaced mean. Include the latter comparison on incompatible ACT detections (all flags) and the analogous comparison for optical excess at radius 12. Western and X-ray results, individual shifts, assigned amplitudes and decompositions are descriptive. Do not treat a failure to detect a difference as evidence of equivalence.

Use the same grouped sky scores as Z38 with shared inputs across offsets, paired bootstrap and deletion checks and larger grids. In addition, isolate the sensitivity to the spatial baseline by comparing the nearest two with the most distant two nonzero offsets. Validate against direct integrations and a model where aligned and crossed effects are known. Report both the geometry of the control and any failure to isolate true association. Declination, angularly varying survey selection, correlation of neighboring shifts, reuse of clusters and proximity-dependent detection can all matter. A real-versus-displaced excess would not have a unique physical explanation.

Follow the [project disk and Conda safeguards](storage.md), no new data downloads. Store signed regional moments only. Keep all candidate tables, mask strips and detection pair lists in memory.
