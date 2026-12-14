# Two sets of reference sources prevent a spurious radio-axis correlation

14 December 2026 · Z107–108 · [Prediction protocol](../research/racs_axis_split_plan.md) e67b4d1 · [Noise and harmonic protocol](../research/racs_axis_window_plan.md) 39af638

**In 74,089 pairs of weakly elongated RACS-low1 fits, using disjoint local reference sets takes the measured orientation correlation from 0.46077 to 0.00868.** The remaining value is 1.88% of the original. Using the same references at both ends leaves 0.07162. For a sky of independent random orientations, the latter operation alone predicts a false positive of 0.11261. We identify the term responsible, eliminate it for independent per-source noise, and measure the substantial price in sensitivity to broad sky modes. The residual on the real catalog is still positive and spatially variable.

![Predicted directions on the southern cap and residuals after each method](../figures/racs_axis_split.png)

[Map in PDF](../figures/racs_axis_split.pdf) · [Out-of-group predictions](../results/racs_tile_split_positions.csv) · [Prediction errors](../results/racs_tile_split_prediction.csv). The equal-area south polar map uses equatorial position angles of predictions, transported to centers of 3° in right ascension by 2° in declination cells with at least three targets. Color gives the length of the mean predicted spin vector. Each segment shows an axial direction with no preferred end. Gaps include the Galactic cut. The north arrow refers to the zero right ascension meridian. The figure is a map of a catalog pattern inferred from other sources. Physical orientations are unknown.

## The issue

The [faint source study](racs_tile_axes.md) showed that different nearby sources prefer similar directions, even across a catalog tile boundary. Nearby galaxies could also have correlated shapes. A local mean built from measured shapes may fit either effect. In addition, if nearby targets share the same noisy references, both residuals contain the same signed reference error. That extra product can be positive even if the sky has no alignment.

Several ingredients have well-established precedents. [Chon et al.](https://arxiv.org/abs/astro-ph/0303414) develop spherical spin correlations. [Elsner, Leistedt and Peiris](https://arxiv.org/abs/1609.03577) study lost power in projection of contaminants. [PSF systematics studies](https://arxiv.org/abs/2212.03257) analyze additive errors in shape correlations. [Quadratic estimators](https://arxiv.org/abs/2012.09389) describe mode response in a survey window. The combination evaluated here is a direction statistic on an irregular radio catalog with per-pair fold exclusions, a zero-diagonal construction, an observed common-reference contrast and the corresponding spherical response on the actual catalog positions. We have not established priority for this combination.

## How to split the references

Use all [12,977 objects at 10–15 mJy](racs_tile_axes.md#disjoint-faint-sample-and-matched-geometry). Write the low1 orientation as the complex number $y_i=\exp(2i\theta_i)$, with θ measured east from north. The factor two makes a half-turn immaterial. Let $T_{ij}$ parallel transport a spin-2 quantity from position j to i on the short great circle. Split IDs sorted numerically into four random groups with seed 262077. Define a linear reference for group g at i,

$$
m_i^g = \sum_{k\in g} W_{ik}^g T_{ik}y_k,\qquad
W_{ik}^g \propto \exp[-\beta_{ik}^2/(2\sigma^2)]
\mathbf{1}(\beta_{ik}<3\sigma).
$$

Normalize the real weights separately at every target and for every reference group. Use σ = 1°. Single-object predictions average the estimates from eligible groups other than the source's own. Across 12,977 sources, squared error relative to a zero complex vector falls 44.26%. The four held-out groups each give positive improvements. These predictions can follow a direction shared by a large region.

For each unordered pair at 0.2° to below 1.2°, exclude the group of **each** endpoint. Retain reference groups that have at least two neighbors at both positions. Require at least two such groups. Of 74,121 pairs, 74,089 remain, representing 12,974 objects. In 18,350 pairs there are three eligible groups. In the others there are two. Use equal weights over the retained pairs. For r eligible groups define

$$
X_{ij}^{gh}=\mathrm{Re}\left[(y_i-m_i^g)^* T_{ij}(y_j-m_j^h)\right].
$$

The split statistic averages over all r(r−1) ordered choices with g ≠ h. The shared statistic averages over g = h. The pooled one averages over all r² choices. It is identical to using the same average of group templates at each endpoint. For an individual pair, pooled less split is (shared less split)/r. The uncorrected statistic uses the same endpoints with no templates. [Explicit enumeration tests](../tests/test_racs_axis_split.py) check the efficient implementation.

## What changed?

| Statistic | Mean | Outer interval |
|---|---:|---:|
| Original C | 0.46077 | [0.40978, 0.51176] |
| Shared reference group | 0.07162 | [0.06241, 0.08084] |
| Pooled reference groups | 0.03759 | [0.03156, 0.04361] |
| Disjoint groups R | 0.00868 | [0.00459, 0.01277] |
| Shared less disjoint | +0.06294 | [0.05506, 0.07083] |
| C/4 − R | +0.10651 | [0.09335, 0.11968] |
| C/4 + R | +0.12387 | [0.10942, 0.13833] |

Both predeclared margins clear zero, so the reduction in absolute correlation exceeds 75% by the stated criterion. Rebuild the templates, eligibility and pairs on deleting each right ascension region and each low1 tile. Take the outer Student limits across all eight partitions with 0.0125 in each tail for the two margins. Nearby objects and common catalog effects limit what a spatial approximation can establish. The ratio 1.88% is descriptive. The real catalog had already been studied before the method was specified.

[Estimates](../results/racs_tile_split_main.csv) · [Grids](../results/racs_tile_split_grid.csv) · [Deletions](../results/racs_tile_split_delete.csv) · [Variants](../results/racs_tile_split_points.csv) · [Angular scales](../results/racs_tile_split_scale.csv)

* The residual is 0.02226 at 0.2°–0.4°, falling to 0.00170 at 1.0°–1.2°. Its average varies from 0.00815 to 0.01049 with five other seeds. With 0.5° smoothing, the value is −0.00127 on only 63,100 pairs. With 2° smoothing, it is +0.03946. The sensitivity to the chosen scale is substantial.
* Weighting each complex vector by (major² − minor²)/(major² + minor²) gives a raw mean 0.002713 and disjoint residual 0.000077. At 30–100 mJy the corresponding unweighted numbers are 0.32145 and 0.01887. At 100–300 mJy a shared template gives 0.28897, higher than the raw 0.21171. The disjoint residual there is 0.03203.


## An exact check of reference noise

![Measured and predicted signals after reference subtraction](../figures/racs_axis_window.png)

[PDF](../figures/racs_axis_window.pdf) · [Matrices](../results/racs_tile_window_matrices.csv) · [Simulation summaries](../results/racs_tile_window_noise.csv) · [All multipoles](../results/racs_tile_window_response.csv) · [Direct harmonics](../results/racs_tile_window_harmonic.csv)

For a fixed catalog and rule, represent the estimator by $y^\dagger H y$. Put each eligible edge with i < j into $P_{gh}$, with weight equal to its transport phase divided by both the number of retained edges and the number of permitted group choices for this edge. Form the Hermitian part of

$$
\sum_{g,h}(I-M_g)^\dagger P_{gh}(I-M_h),
$$

where $M_g$ sends the source vector to the group-g reference map at the source positions. Use the identity on both sides for the raw statistic. The sparse implementation reproduces all four data values. For independent uniform unit complex vectors,

$$
E[y^\dagger H y]=\mathrm{tr}(H),\quad
\mathrm{Var}(y^\dagger H y)=\sum_{i\ne j}|H_{ij}|^2 .
$$

The diagonal term is constant in these trials. The phases cancel in off-diagonal products only for reversed edges. Excluding both endpoints and using disjoint reference groups makes every diagonal entry zero, even before averaging across the sky. All 12,977 diagonal entries are nonzero for shared or pooled groups.

| Statistic | Analytic mean | Mean over 768 skies | Analytic SD | Simulated SD |
|---|---:|---:|---:|---:|
| Raw | 0 | 0.000052 | 0.002598 | 0.002534 |
| Disjoint | 0 | −0.000001 | 0.002014 | 0.001937 |
| Shared | 0.112606 | 0.112634 | 0.003846 | 0.003780 |
| Pooled | 0.051652 | 0.051663 | 0.002670 | 0.002588 |

The disjoint statistic rejects arbitrary *diagonal* noise covariance in expectation. Spatially correlated noise survives. The real shared statistic is smaller than its pure noise expectation. Subtracting that full expectation would assume unit noise variance in addition to the coherent signal, which is unjustified for a unit vector. The measured shared-minus-disjoint contrast also responds to sky structure in the references.

## A cost for true sky correlations

For an isotropic additive spin-2 field at multipole ℓ with unit local mean square, use $E[y_i^*y_j]=T_{ij}^*d^\ell_{22}(\beta_{ij})$. Thus the expected contribution to the statistic is

$$
W_\ell=\sum_{ij}\mathrm{Re}[H_{ij} T_{ij}^*]\,
\cos^4(\beta_{ij}/2)\,P_{\ell-2}^{(0,4)}(\cos\beta_{ij}).
$$

Compute the Jacobi polynomial by recurrence. The greatest separation of a nonzero matrix entry is bounded by 7.2° from the two 3° reference radii and the pair cut. Interpolate the rotation element linearly at step 0.0001°. Its second derivative in radians is bounded by ℓ² since a rotation generator at ℓ has operator norm ℓ. The interpolation error is bounded by $\sum_{ij}|H_{ij}|\ell^2\Delta^2/8$ for step Δ in radians. Across the four windows this is at most 1.04 × 10⁻⁶ up to ℓ = 1,000, apart from floating point error.

| ℓ | Raw | Disjoint | Interpretation |
|---:|---:|---:|---|
| 2 | 0.999888 | 0.000008 | Almost all lost |
| 20 | 0.976915 | 0.005068 | 0.52% retained relative to raw |
| 60 | 0.808741 | 0.154653 | 19.12% retained |
| 120 | 0.376640 | 0.308791 | 81.99% retained |
| 240 | −0.158684 | −0.160379 | Signed response reverses relative to low ℓ |

Recompute the pair estimator directly on all 889 real E harmonic modes across these five multipoles at the exact catalog positions, summing modes to unit local mean-square power per multipole. DUCC's colatitude basis gives $Q-iU$ for the position-angle convention used here. The maximum local normalization discrepancy is 4.10 × 10⁻¹². The largest departure from the analytic window is 3.54 × 10⁻⁹. For three modes per multipole, also inject ±0.4 times each mode into the measured vectors. Remove the linear terms by averaging the signs, subtract the measured statistic, and divide by 0.4². Agreement with direct evaluation is within 3.44 × 10⁻¹⁴.

Holding the reference map fixed during injection recovers the raw response even for the disjoint estimator. **Tests adding signal to targets alone would miss the loss of broad modes.** Both targets and references see a genuine common sky field. Windows can cross zero and are signed. Avoid pointwise inversion. These results calibrate a linear additive field with fixed selection, weights and positions. Real radio fits change with blending and beam response. Their angles are normalized, nonlinear measurements. This calculation neither rules out intrinsic alignment nor calibrates shear. A separate epoch offers a way to ask which single-source features recur in the presence of the local pattern.

## Reproduction

Use [Z106 radio inputs](racs_tile_axes.md#reproduction) and [the disk guards](../research/storage.md). Run locally in the repository root.

~~~bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 208 -- bash scripts/reproduce.sh racs_axis_split racs_axis_split_regions racs_axis_window racs_axis_sky racs_axis_split_figures
~~~

[Estimator](../src/actx/racs_axis_split.py) 8a2323e · [Spatial errors](../src/actx/racs_axis_split_regions.py) dbb5184 · [Sparse windows](../src/actx/racs_axis_window.py) 6248b47 · [Direct skies](../src/actx/racs_axis_sky.py) ab15f59 · [Figures](../src/actx/racs_axis_split_figures.py) 35f9d1e · [Matrix tests](../tests/test_racs_axis_window.py) · [Sky tests](../tests/test_racs_axis_sky.py). The guarded replay reproduced all 15 file hashes and 1,478 tests passed.
