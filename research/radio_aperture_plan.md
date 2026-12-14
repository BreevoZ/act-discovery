# Z60 · When a radio veto changes an ACT aperture measurement

14 December 2026 after 1e13d9d. [Spectroscopic environment](../reports/companion_mask.md) and [reciprocal radio matches](../reports/companion_retention.md) differ even outside ACT cluster neighborhoods. The planned aperture retention tests concern 1.4 GHz flux and counts. Now measure the released microwave fields themselves.

## Why exchange the veto between disk and annulus?

[Gralla et al.](https://arxiv.org/abs/1310.8281) measured microwave emission and SZ signal at low-frequency radio positions. [ACT and DESI LRG measurements](https://arxiv.org/html/2502.08850v2) motivate foreground checks. Recent work reports [radio effects and excess y at locally bright galaxies](https://arxiv.org/html/2607.08721v1), and a [radio cut at the aperture scale in DESI DR1](https://arxiv.org/html/2609.08939v1) including 2.1′ for LRGs. We ask whether that class of cut changes **an environmental contrast** and whether excluding radio detections in an equal-area reference annulus has the same effect as excluding them in the disk. Neither operation removes only photons. Both alter which galaxies enter.

Under a model of unrelated uniformly distributed point contaminants, positive microwave intensity in the disk raises a disk-minus-ring measurement, while the same intensity in the ring lowers it. The difference between the two selection changes is particularly sensitive to this positional effect. The argument is only a limiting model. It can fail for correlated objects, finite beam, real hot-gas signals, asymmetric filtering or an extended source. There is no fixed sign prediction for residuals in the NILC y map. Use tSZ-deprojected temperature as a companion diagnostic. Its components include CMB, residual foregrounds and noise.

## Fixed design

* Start from the [Z58 optical catalog and near and projected labels](companion_mask_plan.md) with clear 3.7′ apertures in the ACT [DR6.02 NILC masks](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html). Rematch at the original 6° resolution, redshift width 0.05, exact 4′–7′ count, angle, depth and imaging splits. Use unit weights. Call the resulting stratum masses h.
* Use native pixel centers, periodic longitude and solid-angle weights. Check both mask rows bracketing every science pixel. For a radius R = 2.1′ measure **mean inside R less mean between R and √2 R**. Keep both means. No division by a model for beam or transfer. Express standard and CIB-deprojected y in millionths, T in μK. Use the broad triple-deprojection product only diagnostically because of its different angular response.
* A disk cut D rejects a galaxy if any NVSS entry is at θ ≤ R. An annulus cut A rejects one if any entry is at R < θ ≤ √2 R. A galaxy can fail both. Include the entire [NVSS](radio_inputs.md) table without flux or assignment cuts. The spherical solid angles differ only at order R² in relative terms. For each stratum require at least one **joint survivor** in each arm. Within those strata apply h to all, D survivors, A survivors and joint survivors separately. Use the [paired standardization](../reports/companion_retention_method.md).
* Let G be the near-minus-projected difference and M the equal-arm mean. For averages and gaps use the same normalized h. Use 19,999 regional bootstrap samples, 99,999 two-sided regional sign draws and Holm over **six** comparisons on the common support, all for the compensated measurement.
    1. G on all, standard y.
    2. G(D) − G(all), standard y.
    3. G(A) − G(all), standard y.
    4. G(D) − G(all), T.
    5. M(D) − M(A), standard y.
    6. M(D) − M(A), T.

Record the remaining map comparisons, arm-specific responses, joint cut, clearances, contributions of disk and reference pixels, 1.2′ and 2.4′ apertures, and dependence on larger sky groups. Test sensitivity to shifting the radio pattern away from the anchor, source brightness, cluster proximity, optical association and depth. Verify the pixel procedure independently and test simple injected signals. Treat this as a dependent investigation of these existing data. Do not convert any empirical response to a gas pressure, radio spectrum or causal effect without additional identification.

Follow [host storage safeguards](storage.md). Reuse public inputs locally. Retain small signed aperture and proximity arrays, never cutout stacks, full pair lists or duplicate maps.
