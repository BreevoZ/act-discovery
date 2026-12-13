# Z29 · Which information moves the apparent edge?

13 December 2026. [Z28](../reports/moving_radius.md), f1150a4, finds a local and a broad increase in association at matching optical and microwave radii. The local response fell when the controls included all three sets of neighbor counts and first moments. The known 12 versus 16 contrast in ordinary y is +2.560 ± .620 billionths in DESI LRG and +2.255 ± .877 in BOSS CMASS for the edge filter, +4.344 ± .842 and +5.523 ± 1.182 for the broad filter. What part of this effect could be encoded in the coarser optical information?

## Partition the original score

Retain all three choices of radius and the identical primary 80% centers. Denote the three disjoint projected layers by the outer radii 8, 12 and 16, beginning at the central angular hole. In each layer use an area coordinate x running from zero to one. Condition on its count and sum. Reuse the [independent exponential tilt benchmark](../reports/slice_shape.md) separately for each such layer. For an enclosing aperture i, map x to $u_i=l_{ij}+w_{ij}x$ with the appropriate shift and fractional area. At fixed layer counts and first moments the only part of $\sum u_i^2$ left undetermined is a sum of within-layer second moments with coefficients $w_{ij}^2$.

Define the coarse term P of the original standardized dispersion U by replacing each within-layer sum of squared deviations with its **exact conditional expectation** in the reference model. Its raw value uses only counts and sums at the three nested radii, and the known geometry. The complementary terms $W_{ij}$ are $w_{ij}^2$ times each centered within-layer second moment, divided by the original conditional standard deviation in i. Set these terms to zero when the layer has zero or one member. Then
$$U_i=P_i+\sum_{j\le i}W_{ij}.$$
Under the ideal conditional model, raw P and W are orthogonal in expectation. The identity itself is exact for the observed data even when the model fails. Check the variance budget, covariance and reference allocation. Validate against direct angular lists, including empty and singleton layers, and against simulations using independent positions and clustered violations.

Apply the original linear residual operator for U to every part, with identical selection and nuisance variables. V and J in this operator contain additional information, so the adjusted P term cannot be implemented with layer counts and first moments alone. Report a decomposition with only marginal optical controls (Z28 joint nuisance space without V and J) as a sensitivity. Repeat with Z28's common space, and attribute the resulting change between designs to P and W separately. Check the recovered total optical and image measurements against Z28 region by region.

## Fixed comparison

The smallest aperture is just one layer and gives P = 0 identically. Focus on the other two for attribution. For either sky filter C, and $F=P,W$ or the full U after projection, estimate
$$
A(F)=\frac{1}{2N}\sum (F_{12}-F_{16})(C_{12}-C_{16}).
$$
W denotes the sum over contributing layers. Keep an all-three comparison and all pair contrasts as diagnostics.

Predict **positive A(P)** and **A(P) greater than A(W)** for the joint model. Test these two directional comparisons in both red surveys and in ordinary and CIB-deprojected y, one-sided Holm over eight within the primary edge filter. Repeat separately for the broad filter. The outer-pair choice follows the earlier observed responses. Compare all nine geographic partitions, and one-region deletions. Keep the full 3 by 3 cross moments, absolute contributions from individual layers, normalizations and paired errors. Examine A(W) two-sided across both filters, maps and surveys (eight tests) and compare its conditional and empirical variance. Assess the same quantities in matched ACT cluster and spectroscopic counts. Check unmatched ACT counts, thermal SZ deprojected temperature and valid area, using two-sided Holm over twelve for both terms P and W and surveys within filter. Keep broad failure, uncertainty and interpretation conditional on the reference. No inference of a new gas phase or unique cause.

This is an exploratory analysis of previously measured maps. Use verified project data and Conda, all earlier host interlocks, regional summaries only. Preserve the masks, earlier files, user material and random catalogs for subsequent disconnected-correlation tests.
