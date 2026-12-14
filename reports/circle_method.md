# Conditional angular exposure on a spherical map

**Z40 · 14 December 2026.** [Main result](circle_bearing.md) · [Study plan](../research/bearing_plan.md) · [Scale safeguards](circle_search.md)

## Conditional measurement

Keep the [Z39 eligibility, position shifts and coverage rules](translation_method.md) and all [Z31 survey weights and filters](pair_field_method.md). At each eligible real or random anchor a, pair it with each detection c in the union of the angular bands of nonzero response, from 3′ to the outer 16 comoving $h^{-1}$ Mpc chord. Keep the angle $\theta_{ac}$ and redshifts fixed. For a direction $\phi$ measured west towards north, let $x_a(\theta,\phi)$ be the destination along a great circle. Write $J_v(x)$ for the indicator that somewhere within 5′ there is an ACT science pixel center that fails either source cut when the masks are sampled v degrees to the east. The new response uses

$$
B_{vac}=\frac1{2\pi}\int_0^{2\pi} J_v[x_a(\theta_{ac},\phi)]\,d\phi.
$$

For a vector of broad catalog band weights $K_{ac}$, use $\sum_c K_{ac}B_{vac}$ as the predicted sky vector. Use $\sum_c K_{ac}(J_v(x_c)-B_{vac})$ for the residual. The linearity of both the reference average and pair alignment in the sky vector gives exact addition of the two contributions, including after any reweighting of geographic areas. Composing this operation with the [two uses of the mask](mask_translation.md) predicts the part of the interaction obtained by averaging over directions at fixed radius.

The arc fraction is related to the exposure underlying [Ripley's isotropic edge correction](https://rdrr.io/cran/spatstat.core/man/edge.Ripley.html). We use the fraction itself as the prediction of a binary tag. No inverse weighting by an arbitrarily small arc fraction is required. The concern about masks tracing large-scale structure also appears in [CMB power spectrum](https://arxiv.org/abs/2011.08841) and [lensing reconstruction](https://arxiv.org/abs/2109.13911) studies. These are different observables. We make no priority claim for angular averaging. A previous [rotation study](../research/bearing_mask_plan.md) here addressed whether translated pairs of apertures were eligible. This analysis integrates one detection tag at a time conditional on its own anchor separation, retaining the full crossed comparison.

The model requires the bearing of an observed detection to be effectively uniform relative to the holes, conditional on all terms used in the prediction, for the residual expectation to vanish by construction. It can fail because of physical association, gradients, cuts on the catalog itself, angular correlations of the mask and repeated systems. Some violations can cancel in the statistic. We assess residuals on the actual geographic sample without treating repeated circles as independent observations.

## Computing the union of arcs

For a failed science pixel p at distance d and bearing $\beta$ from a, the half opening $\omega$ of its contribution to the circle is

$$
\sin^2(\omega/2)=
\frac{\sin^2(h/2)-\sin^2[(d-\theta)/2]}
     {\sin(d)\sin(\theta)},\qquad h=5'.
$$

Skip disjoint circles, handle $d+\theta\le h$ as full coverage and separately handle coincidence. Split intervals wrapping the angular seam. Merge overlapping intervals before computing their total length. This integrates exactly in spherical geometry up to floating point for the specified **pixel-center** definition. It makes no subpixel reconstruction of a true point source.

The [compiled implementation](../src/actx/bearing_caps.cpp) exploits a property of the lattice to avoid forming arcs for all failed pixels in a large hole. A failed pixel with all four cardinal neighbors also failed cannot expose the outer boundary of a 5′ dilation on the 0.5′ lattice. To see this, choose the neighbor in the direction nearest a given azimuth. A neighbor at separation l covers a point at radius h when the cosine of the angular mismatch exceeds $\tan(l/2)/\tan h$. On this belt $l\le0.5'$ and at least one cardinal direction is within slightly more than 45° in bearing. The right side is below .051 while the available cosine exceeds .70. Thus every exposed point is on a cap of an edge pixel. The code limits candidates further with conservative bounds on spherical distance in small rectangular bins.

Retaining only edges can leave false gaps **inside** extended holes. Each open arc between retained intervals has constant status since no exposed boundary crosses it. Test one midpoint. Rounding to the nearest map column and row gives a pixel well inside the 5′ cap. If there is any failed pixel in the cap while that rounded pixel is good, step toward the rounded column at the initial latitude and then toward the rounded latitude. The longitude step reduces distance. On the second segment the spherical dot product stays above the smaller endpoint value. This path would contain a failed edge pixel in the cap, contradicting membership in a gap. Thus the rounded pixel suffices for classifying a gap. We keep padded strips, wrap longitude through the original map and use only available science rows near the belt edge.

## Validation

* Synthetic [single-disk, dense, sparse and mixed edge tests](../tests/test_bearing_caps.py) include high latitudes, a circle entirely inside an excluded area and directions on the angular seam.
* [The extractor](../src/actx/bearing_extract.py) checks 5,558,163 ACT and 1,987,885 eRASS1 separations for all seven mask shifts. All **52,822,336** actual-bearing tags match the separate pixel proximity calculation. These totals include all candidate pairs among anchors accepted by at least one main choice in the common regions, including X-ray candidates outside the final western analysis. They count repeated detections. A [slow reference](../src/actx/bearing_caps.py) forms arcs for **every** failed pixel in range using independent tangent vectors and compares 500 actual circles at all seven displacements. Maximum absolute discrepancy in coverage is $2.66\times10^{-14}$ or less. [Per-region audit](../results/circle_audit.csv)
* We rebuild the actual tag moments in every cell and check against Z39, including all crossed positions. The largest absolute product-sum discrepancy is below $10^{-12}$. [The five separation bins](../results/circle_angles.csv) use a smaller basis consisting of original tag, average displaced tag and aligned tag at each selection. This suffices for all nine reported projections. The sum reproduces the main [full matrices](../results/circle_matrix.csv) after projection to below $7\times10^{-18}$ for the estimates and $8\times10^{-19}$ for the scores. [Checks](../results/circle_references.csv)
* [Joint refits](../src/actx/bearing_checks.py) retain reference centering and all area weights. Analytic derivatives agree with fourth-order finite differences under 12 perturbations of area weights to below $9\times10^{-14}$. The [native and merged region analyses](../results/circle_primary.csv) use the [Z31 score and variance](pair_field_method.md). The conditional sign diagnostic in the [exploratory search](circle_search.md) instead holds the optical survey fixed. Agreement of these calculations is not validation of the missing-catalog model.
