# Which neighbor distances move the microwave profile?

**Z29 · Nested projected areas · 13 December 2026**

A high dispersion of the positions of neighboring galaxies can mean that one part of the field contains more objects than another, or that their arrangement *within* each part is unusual. In the [ACT experiment with a movable optical radius](moving_radius.md), most of the measured 12 versus 16 radius association can be recovered using **the numbers and mean positions in three layers**. This accounts for almost all the change when we control the optical geometry at several radii together. It places a useful limit on what we have learned about finer structure from this particular statistic.

The evidence is strongest in DESI luminous red galaxies (LRG). In BOSS CMASS the narrow-filter comparison misses the planned correction and a small contribution of within-layer variation appears for a wider radial filter. Both samples violate the simplest conditional model. The following is a linear allocation of an association. Its components can have opposite signs and do not estimate the fractions of gas in separate physical phases.

## Exact decomposition

Use [the same centers, filters and error conventions](moving_radius.md), 639,514 DESI LRG and 179,076 BOSS CMASS galaxies. This [follow-up plan](../research/radius_layers_plan.md) was written after looking at the microwave matrix, including the pair comparison below. It addresses the loss of the main signal upon simultaneous optical control at 8, 12 and 16 comoving $h^{-1}$ Mpc.

Take the three disjoint layers from the 3′ angular hole to 8, then 8 to 12 and 12 to 16. Projected separation is $b=2\chi\sin(\theta/2)$ for center distance $\chi$ and angular separation $\theta$. The width $d_j$ of layer j is the difference in squared projected boundaries. Let $x\in[0,1]$ be the local linear coordinate in $b^2$. Its cumulative counterpart $u_i$ for radius i obeys $u_i=l_{ij}+w_{ij}x$ with $w_{ij}=d_j/(\sum_{k\le i}d_k)$ and $l_{ij}=(\sum_{k<j}d_k)/(\sum_{k\le i}d_k)$.

Let $n_j,\bar x_j,D_j$ be the local count, mean and sum of squared deviations, and $\bar u_i,D_i^*$ the cumulative mean and sum of squared deviations. A simple allocation gives
$$
D_i^*=\sum_{j\le i}\left[n_j(l_{ij}+w_{ij}\bar x_j-\bar u_i)^2+w_{ij}^2 D_j\right].
$$
The first term is the spread between layer means. Positions within one layer contribute with the **square of its fractional area**, so information on small-scale spread can be heavily suppressed in a cumulative score.

Use the [exact finite-count moments](slice_shape.md) under independent draws with common exponential tilt in each layer. Denote by $\mu_j,V_j$ the reference mean and variance of $D_j$ given $n_j$ and the sum of x. They are both zero for empty or singleton layers. For the cumulative list write $\mu_i^*,\sigma_i^*$ for the original reference mean and standard deviation given its count and sum. Define
$$
P_i=\frac{\sum_{j\le i}[n_j(l_{ij}+w_{ij}\bar x_j-\bar u_i)^2+w_{ij}^2\mu_j]-\mu_i^*}{\sigma_i^*},
\qquad W_{ij}=\frac{w_{ij}^2(D_j-\mu_j)}{\sigma_i^*}.
$$
Then $U_i=P_i+W_i$, with $W_i=\sum_{j\le i}W_{ij}$. This is an exact identity for any list. P can be computed from counts, sums and geometry alone. It vanishes identically at 8, where there is only one layer. The model for $W$ predicts zero conditional mean and
$$
E_{\rm ref}(W_i^2\mid \{n_j,\bar x_j\})=\sum_{j\le i}w_{ij}^4 V_j/(\sigma_i^*)^2 .
$$
These predictions rely on independent conditional lists. They do not follow from the algebra. In particular, a large P term can reflect how the original score weights information, even if a purpose-built within-layer statistic is useful.

## Validation and optical departures

The [implementation](../src/actx/radius_layers.py) recovers layer counts, sums and squared deviations by differencing cumulative first and second moments in absolute area from the hole and translating to x. It checks the reconstructed spread and score before enforcing the exact inner identity. Direct lists at 103 LRG and 80 CMASS centers agree in count and have absolute differences below $1.1\times10^{-13}$ in sums and centered sums of squares. [All regional sums](../src/actx/radius_parts.py) reconstruct both original microwave matrices and optical powers for the joint and common control spaces.

[Simulation](../src/actx/radius_layer_sim.py) with [65,536 trials in each of nine cases](../results/radius_layer_sim.csv). Counts of (4,0,1), (5,4,6) and (20,3,37) per layer test the empty and singleton conventions and a range of widths. Change center distances and use uniform, independently tilted or correlated uniform positions. For the latter, select 70% of positions in each layer in expectation around one uniform center with independent Gaussian jitter of .045 in x, wrapped at the bounds. Individual margins remain uniform. Among the independent cases the largest nonconstant deviation for mean W, cross moment PW, the variance identity and cross-layer terms is 2.30 estimated Monte Carlo errors or less. With correlated positions the outer variance gaps are +.00563, +.03336 and +.32975. The maximum absolute direct-list discrepancy is below $7.2\times10^{-14}$.

![Raw optical moments of the two components and discrepancies in within-layer variation](../figures/layer_optical.png)

[PDF](../figures/layer_optical.pdf). The left stacks show separate uncentered second moments, omitting the cross term $2E[PW]$. The right shows measured minus predicted $E[W^2]$ with 1.96 regional standard errors. The scales differ across panels. [Optical measurements](../results/radius_layer_optical.csv).

| Sample | Radius | Mean P² | Mean W² | Predicted W² | Difference | Mean PW |
|---|---:|---:|---:|---:|---:|---:|
| LRG | 8 | 0 | 1.2054 | 1 | +.2054 ± .0052 | 0 |
| LRG | 12 | 1.2908 | .08304 | .07272 | +.01032 ± .00039 | .00601 |
| LRG | 16 | 1.5845 | .02038 | .01833 | +.00205 ± .00013 | .00013 |
| CMASS | 8 | 0 | 1.2375 | 1 | +.2375 ± .0065 | 0 |
| CMASS | 12 | 1.3259 | .08168 | .07139 | +.01030 ± .00069 | .00700 |
| CMASS | 16 | 1.6126 | .01952 | .01769 | +.00183 ± .00019 | .00095 |

Even mean W fails to vanish in the first layer (+.0681 ± .0018 and +.0997 ± .0038). Real clustering, survey geometry and incomplete targeting all depart from a product model. The reference remains useful as a defined partition, with **no guarantee of independence between the two empirical terms**.

## Contribution to two outer radii

Apply the same linear residual projection to each term separately. Our primary joint projection includes both count indicators and smooth mean and location terms as in [Z28](moving_radius.md), plus line-of-sight spread V and the pairing statistic J. Those last two need individual neighbor information, so we explicitly check a version omitting both. For adjusted F equal to P, W or U, the paired contrast with sky filter C is
$$
 A(F)=\frac{1}{2N}\sum_i (F_{12,i}-F_{16,i})(C_{12,i}-C_{16,i}).
$$
Its value for U equals the sum for P and W. For five successive band means in projected area fraction at 0, .2, .6, .8, 1 and 1.2 use local $C=f_4-(f_3+f_5)/2$ or broad $C=(f_1+f_4)/2-(2f_2+f_3)/3$. The same centers contribute to every comparison. Keep the [DR6.02 Compton maps](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html), masks and separations fixed.

[Cross moments](../results/radius_layer_matrix.csv) and [paired estimates](../results/radius_layer_contrasts.csv). Entries below are billionths of ordinary y ± one standard error using centered 6° area contributions, finite-group correction and t reference. Tables store millionths. One-sided Holm tests cover positive P and P greater than W in both samples and in ordinary and cosmic infrared background (CIB) deprojected y, separately by filter.

| Sample and filter | Total | Coarse P | Within W | Adjusted p for P | Adjusted p for P > W |
|---|---:|---:|---:|---:|---:|
| LRG local | +2.560 ± .620 | +2.509 ± .614 | +.051 ± .100 | .000189 | .000280 |
| CMASS local | +2.255 ± .877 | +1.901 ± .885 | +.354 ± .171 | .0580 | .0796 |
| LRG broad | +4.344 ± .842 | +4.308 ± .843 | +.036 ± .125 | .000003 | .000005 |
| CMASS broad | +5.523 ± 1.182 | +4.986 ± 1.181 | +.537 ± .187 | .000061 | .000159 |

Both predictions pass in both LRG maps and filters under all nine earlier partitions. Both CMASS local predictions miss at native grouping in both maps. CMASS broad passes in both maps on all divisions. For W alone, two-sided Holm over eight comparisons across surveys, filters and maps gives adjusted .0371 for CMASS broad ordinary and .0579 for its CIB-deprojected counterpart. Only the former passes, and only in three of nine geographic divisions. For the CMASS local W term, +.320 of the +.354 comes from the individual layer between 8 and 12, a descriptive observation among many possible components.

No two-sided control test passes its family of 12 comparisons per filter at 6°. These compare P and W in both samples against unmatched ACT counts, thermal SZ deprojected temperature and usable area. One exception under regrouping is W for LRG local unmatched counts, +.202 ± .052 per 1,000 in the 36° partition with offset 18° (adjusted .0149). This sensitivity matters given the [earlier negative control](radial_response.md).

![Optical allocation of changes in the local and broad filters](../figures/layer_attribution.png)

[PDF](../figures/layer_attribution.pdf). Pointwise 95% intervals. The last row is the paired change from joint to simultaneous control of all three radii. Under that change, ordinary local A in LRG falls by 2.581 ± .621. The contribution of P changes by −2.624 ± .620, that of W by +.043 ± .035. In CMASS the changes are −1.762 ± .888 and −.031 ± .084. For the broad filter the corresponding changes in P are −4.503 ± .858 and −4.978 ± 1.153. Omitting V and J in the original model leaves local P of +2.546 ± .613 and +1.997 ± .886. Thus the use of V and J alone does not account for the observed dominance of the coarse term.

## Signed shares and limitations

![Fieller sets for the coarse contribution to optical, matched ACT catalog and Compton comparisons](../figures/layer_shares.png)

[PDF](../figures/layer_shares.pdf). Each estimate divides A(P) by the paired total A(U), with the [95% Fieller set](../results/radius_layer_shares.csv) found by inverting tests of the difference at each candidate ratio. Left and right axes have different ranges. Negative contributions allow ratios above unity. These sets are pointwise and depend on the regional reference. In LRG the ordinary local ratio is .980 (.895–1.068), and the broad ratio .992 (.931–1.053). In CMASS the local ratio is poorly constrained at .843 (.269–.992) and the broad ratio .903 (.799–.970). An interval excluding 1 here need not imply a passing test after multiplicity.

In matched [ACT catalog](https://arxiv.org/abs/2507.21459) pairs the coarse term supplies .936 and .947 of the corresponding local response. The within-layer parts are still +.189 ± .032 and +.266 ± .080 pairs per 1,000. A small residual relative to the full association can coexist with useful fine-scale information. We have learned about the chosen cumulative statistic on a reused sky. The results do not imply that a projected measurement is caused by the center, or that pressure from the surrounding spectroscopic neighbors would vanish around a point picked without requiring a central galaxy. This motivates an explicit test with random central positions.

See [bounded reproduction](../research/storage.md), [regional attribution](../src/actx/radius_layer_stats.py) and [figure code](../src/actx/layer_figures.py).
