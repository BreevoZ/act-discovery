# Which neighbors carry the ACT correlation with a squared motion estimate?

**Z25 · Exploratory analysis, 13 December 2026**

In two red galaxy samples a large squared motion proxy is associated with higher compensated Compton y. Most of the **unadjusted covariance** with that square comes from products of two different neighbors. But the distinct-neighbor signal depends on how we control the contribution from each single neighbor. A separate adjustment in every sky area removes the nominal significance of all four primary LRG cross terms at a loss of only 4.69% of partial information. The same-neighbor association survives, including with a direct count that needs no motion reconstruction. Its amplitude is sensitive to rich environments and a small number of cluster sightlines.

The test therefore does not establish a relation between gas pressure and coherent motion. A new question from the direct weights is whether galaxies with a more **concentrated distribution of neighbor weights** have higher Compton signal at the same summed absolute weight.

## What this adds to earlier analyses

[ACT and DESI pressure measurements](https://arxiv.org/abs/2502.08850) discuss the importance of dust. [DESI galaxies split by ACT y](https://arxiv.org/abs/2508.20904) already show differences in clustering, neighbor numbers and line-of-sight dispersion, including below a cluster selection threshold. A [projected galaxy–galaxy–temperature skew spectrum](https://arxiv.org/abs/2611.03580) explicitly includes the same-galaxy term. There is ample precedent for the environmental association. Here we ask which **spectroscopic labels** contribute to a squared, signed, projected optical statistic measured against the sky at a third galaxy, and which conclusions depend on regional averaging. The hypothesis arose from an [even trend in previously examined ACT data](even_bound.md). No independent detection, priority claim or absolute velocity estimate is implied.

The [optical protocol](../research/velocity_square_plan.md) preceded the new sky measurements. [Regional response](../research/square_gain_plan.md), [cluster sensitivity](../research/square_cluster_plan.md), [displacement](../research/square_offset_plan.md) and [direct kernel](../research/square_local_plan.md) checks were added in sequence. Adjustments for multiplicity below cover their named families only. The overlapping samples, shared data in the map combinations and highly correlated apertures limit what replication means here.

## A split with an exact meaning

The [Z1 galaxies](../results/velocity_selection.csv) have spectra in the [ACT+Planck DR6.02 footprint](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html). Use disk mean minus equal-area annular mean at 1.5′, 2.1′, 3′, 4.5′ and 6′. Every center has footprint clearance to 9.5′ and point-source and inpainting clearance to 3.7′, or to 9.5′ in the strict selection. The first two apertures are the primary measurements. The tabulated results use micro-y or μK and the discussion here generally uses **billionths of y** and nK.

Within each approximately 6° area, the original raw signed differences are row sums of an antisymmetric matrix W including graph corrections to the radial and angular weights. Its direct kernel uses a combination of 12, 24 and 48 $h^{-1}$ Mpc filters, with minimum angular separation 3′ and absolute radial difference 5 $h^{-1}$ Mpc. Apply the original radial, class and position projection M and divide by projected RMS σ. Let $U=MW/\sigma$, $q_i=\sum_j U_{ij}$ and $a_i=U_{ii}$. Even if W has zero diagonal U can involve the center label. The exact split is

$$
D_i=\sum_{j\ne i} U_{ij}^2,\qquad
X_i=\sum_{j\ne i}\sum_{k\ne i,j} U_{ij}U_{ik}=(q_i-a_i)^2-D_i,\qquad
P_i=2q_i a_i-a_i^2,\qquad q_i^2=D_i+X_i+P_i.
$$

Hold U fixed. Assign each tracer independently to one of two halves with equal probability. For each row omit its own label, form the sum on each half and double each sum. Their product has conditional expectation X. No diagonal neighbor can contribute. The graph, observed selection and normalizations themselves use all galaxies. This accounting does not remove clustering or convert the terms to separate connected correlation functions.

| Sample | z | Centers | Areas | ΣD / Σq² | ΣX / Σq² | ΣP / Σq² |
|---|---|---:|---:|---:|---:|---:|
| DESI LRG | .4–1.1 | 1,137,671 | 216 | 21.803% | 77.646% | 0.551% |
| BOSS CMASS | .43–.70 | 300,706 | 164 | 21.624% | 77.645% | 0.731% |
| DESI ELG | .8–1.6 | 1,364,799 | 208 | 45.422% | 54.116% | 0.462% |

The [matrix implementation](../src/actx/velocity_square.py) reconstructed all old q values to within 3.1 × 10⁻¹³. Each observed sum of squares equals the catalog size to numerical precision. Sixteen fair splits tested the identity using weights 1, q, |q| and q², retaining the shared tracer variation within each area. The largest absolute discrepancy was 1.89 estimated Monte Carlo standard errors across 12 checks ([LRG](../results/velocity_square_lrg_split.csv), [CMASS](../results/velocity_square_cmass_split.csv), [ELG](../results/velocity_square_elg_split.csv)). Independent dense calculations and exact small-case enumeration are in [the tests](../tests/test_velocity_square.py).

## Why a covariance contribution and a fitted coefficient differ

The [map comparison](../src/actx/velocity_square_stats.py) removes area-specific 50 $h^{-1}$ Mpc distance bins, position and class terms, q, and means by sign crossed with class and 0.1 redshift intervals. The single zero q in LRG has its own sign. Write R for the resulting residual operator. Each contribution to the slope of y on q² uses the numerator from one residual component and the **same denominator** $\|R q^2\|^2$.

| Sample, ordinary y 1.5′ | Total ± SE | Repeated D | Distinct X | Center P |
|---|---:|---:|---:|---:|
| [LRG](../results/velocity_square_lrg_fits.csv) | +6.632 ± 1.069 | +0.691 | +5.885 | +0.056 |
| [CMASS](../results/velocity_square_cmass_fits.csv) | +6.335 ± 2.162 | +1.135 | +5.097 | +0.103 |
| [ELG](../results/velocity_square_elg_fits.csv) | −0.614 ± 1.025 | −0.304 | −0.306 | −0.003 |

Rounding aside, the columns sum exactly. Relative scale matters. In [LRG](../results/velocity_square_lrg_geometry.csv), residual D and X have RMS 0.122 and 1.667 and correlation .301. A model with y determined by D alone still gives a large X covariance. Fit y jointly against both, then change the nuisance slope of the other term from common to area specific. Each adjusted coefficient uses its own denominator.

![Repeated and distinct neighbors in three surveys](../figures/square_fits.png)

Pointwise 95% t intervals based on 6° area influences. The horizontal scales differ. The area-adjusted D and X are two separate fits. [PDF](../figures/square_fits.pdf)

| Ordinary y 1.5′ | D, pooled | D, area-adjusted | X, pooled | X, area-adjusted |
|---|---:|---:|---:|---:|
| LRG | +122.4 ± 15.9 | +128.1 ± 16.2 | +3.542 ± 1.158 | +2.120 ± 1.186 |
| CMASS | +258.1 ± 34.6 | +261.7 ± 35.2 | −0.696 ± 2.300 | −2.037 ± 2.300 |
| ELG | −13.95 ± 6.96 | −12.91 ± 6.99 | −0.002 ± 1.064 | −0.193 ± 1.064 |

The primary family for each sample includes D and X crossed with ordinary y and CIB-deprojected y at 1.5′ and 2.1′. With pooled coefficients, the four LRG X tests have two-sided Holm p from .0100 to .0232. They still pass if we only change the error grouping across the nine grids. With area adjustment none passes (native .302 to .572). The four D results remain positive in both red catalogs across all nine. The ELG associations miss throughout the principal comparisons. Catalog dispersions, density, redshift and selection differ substantially.

[The regional calculation](square_gain.md) isolates the discrepancy. At LRG 1.5′ one optical interaction moves the estimate by +1.422 ± 0.250 going from local to pooled. The difference is strongly aligned with how the score was normalized. This is evidence for sensitivity to spatial variation in the regression response. Identifying the source of that variation would require a physical and selection model.

## Rare cluster directions and displaced sky

For this check both slopes are adjusted by area. Project the target and the map on the same controls including the other optical term. Sum the product of the residuals in subsets and divide by the **full target exposure**. This preserves additivity even for the area influences and every deletion. The raw sky version is also available in the [partition table](../results/square_cluster_partition.csv). The fractions are shares of regressions and may be negative or exceed one. Fieller confidence sets account for the noisy total. Many are unbounded for ELG.

* Within 5′ of any [DR6 cluster](https://arxiv.org/abs/2507.21459), 2.16% of LRGs account for 34.9% [27.4%,45.4%] of the original ordinary 1.5′ y association with D. For CMASS 2.87% of galaxies account for 43.9% [33.5%,57.7%]. Through 20′ the shares reach 44.5% and 48.9%. Restricting to a cluster with $|\Delta z|\le .02(1+z_{\rm galaxy})$ within 20′ gives 30.3% and 38.3%. The broad redshift window admits projections.
* [Refitting](../results/square_cluster_fits.csv) after removing centers within 20′ gives +89.82 ± 17.74 for LRG and +169.21 ± 37.23 for CMASS. The changes are −38.28 ± 8.95 and −92.45 ± 25.88 respectively. The four D results in both red samples pass the native Holm family of 24. No X or ELG result passes. Several CMASS results would miss on larger grids. The microwave-selected mask can remove both physical signal and upward fluctuations.
* In the nominal western [eRASS1](https://arxiv.org/abs/2402.08452) area at Galactic latitude magnitude above 20°, LRG gives +179.8 ± 25.1, +152.6 ± 27.3 after removing centers within 20′ of the X-ray catalog and +96.6 ± 31.6 with both masks. CMASS gives +272.5 ± 51.4, +238.2 ± 47.0 and +202.8 ± 51.6. These are secondary contrasts on a changing population. Incompleteness, other halos and the neighbors used to form D remain.
* The 3.35% of LRGs with absolute compensated $10^6 y$ above four supply 42.4% of the D association. At CMASS the corresponding 2.53% supply 46.3%. Symmetric clipping at two gives +74.15 ± 11.72 and +135.60 ± 24.67. The top 1% of LRG D carry 21.3% of optical exposure but only 6.3% [−4.5%,15.6%] of the fitted effect. Splitting by sign of q gives similar contributions within each red sample.

![Cluster partition and paired shifted-sky slopes](../figures/square_centers.png)

Left, ordinary y 1.5′ with 95% Fieller intervals, excluding ELG because of its weak denominator. Right, same-sample central and displaced D slopes with pointwise 95% t intervals. The 20′ cut in the lower part of the right panel applies to both members of every accepted offset pair and to the center. [PDF](../figures/square_centers.pdf)

[Paired displacements](../results/square_offset_fits.csv) used [77,923,081 valid map positions including centers](../results/square_offset_checks.csv). Short shifts use both signs of 18, 24, 36, 48 and 60 arcminutes in RA, with at least two valid pairs spanning a factor of two. RA shifts correspond to different physical distances at different declinations and redshifts. Follow [the stated family](../research/square_offset_plan.md) of 48 center-minus-symmetric contrasts at 6°. Without a cluster cut, all eight D contrasts across the two red samples pass. Ordinary 1.5′ LRG gives +124.66 ± 17.89, CMASS +236.46 ± 40.27. None of the 48 separate shift-only tests passes (minimum Holm .126). With 20′ clearance on both center and comparison, the eligible red samples fall from 984,639 and 255,147 to 440,362 and 99,459. The 1.5′ contrasts become +77.73 ± 30.10 and +184.69 ± 71.68. Neither passes. One cluster-cleared measurement passes, ordinary y 2.1′ CMASS (+190.88 ± 55.29, adjusted .0283, sharp sign check .0403). Its adjusted p ranges from .00048 to 1 under alternative geographic groupings. There is insufficient evidence for robust localization of the remaining association under this mask.

## Direct optical neighbors

Use $S=\sum K_{ij}/\sigma$ and $A=\sum |K_{ij}|/\sigma$ for the pre-projection signed and absolute counts. Define the direct statistic $D^0=\sum K_{ij}^2/\sigma^2$ and $X^0=S^2-D^0$. The filters K here contain no graph corrections. The old q still appears in the nuisance adjustment, and σ is still the area normalization. [Implementation](../src/actx/square_local.py), [geometry](../results/square_local_geometry.csv), [all fits](../results/square_local_fits.csv).

For LRG at 1.5′ the projected and direct D residuals correlate .924 after their respective adjustments. With a linear S control the direct D slope is +15.26 ± 1.73 per residual RMS, projected D +14.72 ± 1.75. The paired difference is +0.54 ± 0.73. The analogous direct X response is −0.41 ± 1.91 and projected X +3.29 ± 1.84 (change −3.70 ± 1.42). This latter contrast is a secondary finding chosen after seeing the main estimates. Including all four columns leaves just 7.6% and 6.5% of the main nuisance-residual direct and projected D information respectively. Neither contribution is isolated with good precision.

Add a six-knot linear spline in A per area. For D⁰ adjust for S, X⁰ and the spline. For X⁰ adjust for S, the A spline and a spline in D⁰. The table gives changes for a one RMS increment of the residual variable in the relevant sample. The transformations affect the estimand. In particular, holding $X^0$ fixed while changing $D^0$ also changes $S^2$.

| Ordinary y 1.5′ | Direct D⁰, splines | Direct X⁰, splines | D⁰, clear 20′ | X⁰, clear 20′ |
|---|---:|---:|---:|---:|
| LRG | +14.40 ± 1.81 | +0.38 ± 1.83 | +8.76 ± 2.15 | −2.46 ± 2.05 |
| CMASS | +26.48 ± 3.57 | −1.50 ± 2.95 | +11.39 ± 3.42 | −6.12 ± 3.23 |
| ELG | −2.41 ± 1.64 | −1.44 ± 1.56 | −2.82 ± 1.90 | −1.91 ± 1.80 |

![Direct and projected weights with extra controls](../figures/square_direct.png)

The direct fits include S in addition to Z25 nuisance controls. Each panel shows 95% t intervals using derivatives of both the fitted response and the residual normalization. [PDF](../figures/square_direct.pdf)

The primary Holm family of 24 is calculated on the unstandardized slopes with random denominators. All eight direct D⁰ tests for red samples pass across all nine grids (largest adjusted p .00681). All primary X⁰ tests and ELG tests miss at the native grouping. Clearing cluster centers to 20′ gives the same pattern on the initial grid in its separate diagnostic family but weak geographic stability. Two coarser grid choices even give significant **negative** X⁰ coefficients for cluster-cleared CMASS at 1.5′, one on CIB-deprojected y (24° shifted) and one on ordinary y (36° shifted). Their native results miss. Using [unit dispersion in each area](../results/square_local_scales.csv) increases the LRG full-sample D⁰ effect to +18.15 ± 1.91 at 1.5′, a paired change of +3.75 ± 0.82. Density, survey completeness and edges can affect this comparison.

At the same LRG positions and spline adjustment the CIB-deprojected map gives +13.06 ± 1.97. The jointly constrained lower-bandwidth map gives +6.68 ± 1.17, with a different angular response. Plain blackbody B gives −46.1 ± 6.4 nK, thermal-deprojected T gives −15.0 ± 15.9 nK and B minus T gives −31.1 ± 14.0 nK. These signs are consistent with a thermal contribution. Shared channels, different transfer functions and foreground decorrelation prevent a component identification. See [spectral caveats](../research/ilc_transfer_plan.md).

## Interpretation and reproducibility

The squared signed statistic can correlate with the microwave sky through a simple spectroscopic neighbor weight. The distinct-neighbor term is harder to interpret and the absence of a stable detection does not exclude coherent motions. The repeated contribution can arise through satellites, nearby clusters, correlated dust or other selection effects. At fixed A, $D^0/A^2$ is a sum of squared weight fractions. It can increase with a closer or better aligned neighbor, a change in sampling density or a chance angular projection. Direct tests of this interpretation should separate concentration from $S^2$, counts, redshift and halo geometry.

All estimates with ± give one standard error. Errors use area influences with the finite group factor, allowing arbitrary covariance within each designated region. Regional t approximations and sign checks respectively need sufficiently regular area totals and independent sign symmetry under a sharp null. Real sky correlations, non-Gaussianity and prior searches can invalidate these approximations. The [regional audit](regional_errors.md) discusses additional pitfalls. The [storage and reproduction guide](../research/storage.md) lists the protected Z25 stages and cache boundaries.
