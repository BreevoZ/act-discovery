# W3c · Match the angular response of different tracer pairs

Written at 22:32 UTC after the U-centered annular test. DESI and eBOSS differ in the correlation of redshift responses. Small rings give estimates above one. Survey-dependent angular sampling can make this happen. Pairs within the **same ring around a third point** can have arbitrarily small separations, including scales affected by spectroscopic targeting. Directly test a common angular contrast of marked galaxy pairs, dropping all pairs below 3′. Investigate how much of the annular result can be due to the angular kernels.

## Related work

- [Angled cuts in DESI](https://arxiv.org/abs/2406.04804), the [DR1 fiber assignment analysis](https://arxiv.org/html/2411.12025v2) and [eBOSS pair corrections](https://academic.oup.com/mnras/article/498/1/128/5891251) motivate a cut on the separation of the *actual galaxies*. A 3′ cut is a specific control, with no guarantee that all remaining mark selection effects vanish.
- See [Storey-Fisher & Hogg](https://arxiv.org/abs/2011.01836) for projections of two-point statistics onto a basis, [Székely & Rizzo](https://arxiv.org/abs/1310.2926) and [Zhang](https://arxiv.org/abs/2608.01364) for U-centering on complete pair graphs. Related approaches include fixed effects, angular pair weighting and quadratic estimators. We test the combination below for conditional redshift marks. We do not assert priority for any of the linear algebra.

## Primary design

Same two sets of angular positions, masks, linear marks X and redshift weights per region as [W3b2](spectral_kernel_plan.md), including the 2″ ELG removal and number of optical targets with both ring counts at least ten. Compare the three pair types separately in each geographic cell. Use unordered distinct pairs within each tracer and all combinations across tracers, with $\theta\ge 3'$ in every case. An edge $ij$ carries $s_{ij}=\sum_a w_a X_{ia}X_{ja}$ with $w_a$ the normalized local target distribution over the anchors. Let Z be the indicator for the pair's separation bin. Use 1′ bins from 3′ to 30′, 3′ bins from 30′ to 60′, 5′ bins to 120′ and one long remainder. B has a 1 at each endpoint of each allowed pair, two disjoint vertex sets for the cross-catalog case. Project out all endpoint effects.

$$M=I-B(B^\top B)^+ B^\top,\qquad
 G=Z^\top M Z,\qquad
 h=M Z G^+ g,\qquad
 T=h^\top s.$$

This yields a compensated two-point statistic. The target g is a positive unit mass on 3–30′ minus a unit mass on 60–120′, each band uniform in solid angle. Each bin has **the same signed total weight** in all three catalogs. This requires g estimable on the local graph, with a zero sum. Check $G G^+g=g$, $B^\top h=0$ and inspect conditioning. If unsupported, report losses and compare only on the common supported regions. Every excluded pair gets exactly zero weight, even after fitting. Do not U-center first and cut afterwards. The weights are the minimum Euclidean norm among solutions of these constraints, with $\|h\|^2=g^\top G^+g$. Compute through the vertex counts per bin and small projected Gram matrices, without storing the allowed pairs. For the vertex normal equations precondition with the inverse on the complete graph and iterate over the sparse excluded pairs.

If the conditional mean of an edge product is an arbitrary additive endpoint term plus a piecewise constant function of separation, this estimates the g-weighted contrast in the latter exactly. The zero-mean random labeling null and projected variance formulas still apply. Within-tracer h uses unordered pairs, hence its symmetric matrix has entries $h_{ij}/2$. Validate through explicit small examples, constant shifts, finite permutation enumeration, projected angular signals and dense constrained solutions. Preserve all overlaps in regional inference.

## Tests

A spatially constant proportional response to a single field implies a vanishing determinant of the three mean compensated statistics. Test each survey, two-sided, Holm over two. As in W3b this is an illustrative model on marked observables. A compensated contrast is not necessarily positive semidefinite. Ratios or a normalized cross statistic above one do not violate probability bounds. Look also at 3–8′, 8–15′, 15–30′, 30–60′ vs the same 60–120′ and at possible scale variation. Compare actual W3b2 window weights as a function of separation, their differing responses to common smooth angular signals, restricted pair windows and angular coverage changes. This design does not remove radial selection effects, sub-bin differences or guarantee the same observed population in different areas. If interesting trends remain, test against different regions, marks and distance calibration. Avoid converting observed mark responses to absolute matter biases.

## W3d · Are spatial variations in the catalog mix enough?

22:39 UTC after the W3c selection of small vs middle scales on DESI and small vs far on eBOSS. The eBOSS difference is largest among cells with a high fraction of directions with at least ten ELGs but fewer than ten LRGs in the W3b2 aperture. A candidate explanation is that the eBOSS LRG catalog combines differently selected galaxy populations. The [eBOSS survey construction](https://arxiv.org/abs/2007.09000) and [mock catalogs](https://academic.oup.com/mnras/article/503/1/1149/6149160) discuss this. In the local full file the northern cap has 88,952 CMASS galaxies outside the eBOSS footprint and 59,289 inside it, both with mean z about 0.655. The 107,500 other northern red galaxies have mean z 0.749. A change in angular mix can create a correlated redshift pattern even on a sky otherwise devoid of structure. In DESI a difference between 3–8′ and 8–15′ could have instrumental or physical causes. See the [DESI ELG × LRG analysis](https://arxiv.org/abs/2512.04362) for evidence of scale-dependent astrophysics. These data have now suggested the comparisons.

Fix the observed class of each galaxy and permute marks within cell × class, with all anchors traveling together. For eBOSS distinguish CMASS outside eBOSS, CMASS inside and the eBOSS-only red selection. For ELGs use the survey chunk. Also use only the inside/outside distinction as a narrower test. For DESI use NTILE (capped at four) × PHOTSYS for each color. Measure with the original W3c angular pairs. Report exact conditional expectations given class, the differences from those expectations, and power after subtracting the class means. Let $\mu_{c,a}$ be a class mean of a mark at anchor a, and $v_{c,a}$ its population variance in one region. For distinct endpoints i,j the permutation expectation of their product is
$$
\mu_{c_i,a}\mu_{c_j,a} -
 1_{\mathrm{same\ tracer},c_i=c_j}\frac{v_{c_i,a}}{n_{c_i}-1}.
$$
Only classes with at least two members require the correction. For the class residuals the permutation expectation omits the first term. Check the formula against explicit enumeration, keep the original geographic covariance across the comparisons, and repeat with direct survey restrictions. Re-estimate the radial weights for any restricted sample. A conditional mean difference can reflect clustering as well as selection. Do not call it a known instrumental correction.

The DESI comparison will also merit a direct narrow-redshift pair test and an investigation of angular coverage and weighting. The eBOSS comparison could require a more homogeneous sample to be interpretable. Reserve those outcomes for a subsequent diagnostic.
