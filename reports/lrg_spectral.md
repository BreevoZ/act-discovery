# Directional residuals in the ACT component maps

The [circular control](lrg_orbit.md) holds each site's angular distance from its assigned cluster fixed. In the product with three infrared constraints, galaxies separated from that cluster in redshift gave a negative residual. This [follow-up](../research/lrg_spectral_plan.md) asks whether it differs from the standard map and whether a common, broader aperture changes the comparison.

**The primary grid resolves neither difference.** The triple-constraint value alone excludes zero on two of the seven spatial partitions. No paired map contrast excludes zero on any of them. Much of the apparent attenuation with a broader filter occurs before changing the filter, when we restrict the sightlines to those supporting the wider aperture.

## What is being measured?

All terms refer to the sample including cluster neighbourhoods. Start from the original directions and 16 rotated positions per event within 2.1′ of a cluster. A site needs at least eight usable directions. For each redshift order subtract the mean aperture on its circle from the actual aperture. Centre this difference on its unweighted mean at random events of the same order. Sum with the local weight change, using the full 1,129,415 galaxies and 7,383,531 survey randoms as denominators and subtracting the latter population. Combine the two separated orders only after this operation. The [definition of separation](lrg_alignment.md) is $|z-z_{\rm cl}|>0.10(1+z_{\rm cl})$.

This is one part of the weighting effect. The [change in radial distribution](lrg_orbit.md) survives even when the directional term is small. A null direction contrast would be consistent with gas pressure distributed symmetrically about a foreground cluster.

## Same aperture, different products

The first family combines three $y$ products, two differences and a temperature map with thermal SZ deprojected for each of two redshift groups. Units are $10^{-9}$ for $y$ and nK for temperature.

| Separated events, original aperture | Contribution | Simultaneous 95% interval |
|---|---:|---:|
| Standard $y$ | +0.012 | [−0.072, +0.096] |
| One infrared constraint | −0.014 | [−0.109, +0.080] |
| Three constraints | −0.070 | [−0.158, +0.018] |
| One minus standard | −0.026 | [−0.099, +0.046] |
| Three minus standard | −0.082 | [−0.205, +0.042] |
| Temperature, nK | −0.195 | [−1.044, +0.654] |

At the primary 6° spacing, the triple-constraint estimate has a bootstrap standard error of 0.0314 and a maximum-statistic tail fraction of 0.218. The two smaller errors on the half-shifted 18° and 24° partitions are 0.0212 and 0.0239. Their upper limits are −0.0105 and −0.0022. Both unshifted partitions include zero. The direction was selected after inspecting the maps and the spatial partitions share data.

## Changing angular response

Use [the compact 15′ filter](tail_window.md) only on sites and directions that also pass the wider mask. In total 12,535 of 28,345 original inner sites survive the wider test with eight or more valid rotations. These counts include intermediate redshifts. Within the separated sample, the usable counts fall from 2,367 to 1,088 galaxies and from 14,978 to 6,722 randoms.

| Three constraints minus standard, separated events | Contribution | Simultaneous 95% interval |
|---|---:|---:|
| Narrow, matched directions | −0.013 | [−0.102, +0.076] |
| Broad, matched directions | +0.007 | [−0.035, +0.048] |
| Broad minus narrow | +0.020 | [−0.061, +0.101] |

These intervals cover the second family of twelve two-product contrasts across windows and redshift groups. On the same sites the correlation between the standard and triple terms changes from −0.059 to +0.727. Their separate errors cannot be combined in quadrature.

The native difference of −0.0819 becomes −0.0129 under the site restriction while retaining the native directions. Limiting the directions to the common set gives −0.0132. The paired differences lost to sites and directions are −0.0690 ± 0.0328 and +0.0003 ± 0.0030, respectively (one bootstrap standard deviation). Requiring all 16 native directions gives −0.0577 ± 0.0395, while excluding NVSS entries within 126″ of the original site gives −0.0186 ± 0.0301 (spatial deletion errors). Neither selection identifies a source population. Spectral constraints can also change the angular response, as the [DR6.02 release](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) describes.

## Validation and reproduction

The [wider measurement](../src/actx/lrg_spectral_sums.py) checks the earlier rotation counts, rebuilds the 13,455 narrow angles needed where the available set changes, and compares sky apertures against independent pixel calculations. The [paired estimator](../src/actx/lrg_spectral.py) reproduces 39 native values and errors. Each of seven grids retained all 19,999 paired spatial draws. Both families use maxima of absolute standardized displacements. The limits apply within each family. They do not correct for the earlier exploratory search.

Use the [guarded launcher](../research/storage.md) with stages `lrg_spectral_sums lrg_spectral` following `lrg_orbit_sums`. A full rebuild from local survey maps returned the same arrays. Replaying the two stages reproduced all nine output tables byte for byte.

- [Selection audit](../results/lrg_spectral_audit.csv), [pixel checks](../results/lrg_spectral_pixels.csv), [population counts](../results/lrg_spectral_support.csv)
- [Spatial estimates](../results/lrg_spectral_effects.csv), [joint tests](../results/lrg_spectral_test.csv), [bootstrap support](../results/lrg_spectral_coverage.csv)
- [Joint covariance](../results/lrg_spectral_cov.csv), [map correlations](../results/lrg_spectral_map_cov.csv), [loss decomposition](../results/lrg_spectral_loss.csv)
