# A microwave profile that follows the radius used to select galaxy neighbors

**Z28 · Three nested spectroscopic environments on ACT+Planck maps · 13 December 2026**

At fixed galaxy centers, the association of a spectroscopic measure of neighbor spread with a localized excess in Compton y strengthens on average when both measurements use the **same chosen radius**. We can move that radius from 8 to 12 to 16 comoving $h^{-1}$ Mpc. In DESI luminous red galaxies (LRG) the response matrix also passes a test against a common shape of varying amplitude under our primary regional error model. In BOSS CMASS only the mean comparison passes. The stronger comparison on a broader radial measure passes for both.

Three checks limit the interpretation. Controlling for all three sets of optical counts and means together removes most of the local edge association. Masking known ACT clusters leaves a smaller positive edge signal in LRG with a 5′ mask, and little in CMASS. Requiring 95% usable sky in every annulus leaves much less information and no clear local detection. **Selection of an optical statistic can imprint a preferred scale in a cross-profile.** This analysis does not establish a physical gas boundary, a universal pressure profile, a new gas component or a particular contaminant in someone else's stack.

## Context and sequence

The risk of induced radial features from [optical selection](https://arxiv.org/abs/1702.01682) and [projection](https://arxiv.org/abs/1905.07557) is known. [Thermal Sunyaev–Zel'dovich pressure measurements around clusters](https://arxiv.org/abs/2310.00059) and [ACT–DESI stacks around photometric LRGs](https://arxiv.org/abs/2502.08850) motivate testing for such effects in microwave work. Here the conditioning variables are measured spectroscopically. We vary an analyst-defined radius around the same galaxies and compare every choice of measurement scale with every choice of optical scale. The [previous annulus calculation](radial_response.md) suggested this design when the response of separate ACT detections also changed sign across a fixed annulus.

* The [measurement protocol](../research/moving_radius_plan.md) preceded these matrices, after checking geometric support. The earlier catalog profile at 12 and central microwave results across definitions were known.
* [Pixel refinement and cluster exclusion](../research/moving_checks_plan.md) followed the original matrices. A further [sign test](../research/moving_direction_plan.md) challenges the regional error reference. The two red surveys can share sky, structure and individual galaxies. The maps use many of the same data. These comparisons cannot serve as independent discovery trials. All corrections here cover the stated families only.

## Identical centers for all nine entries

Use the [Z26 optical coordinates and reference](cylinder_shape.md). If $\chi$ is the center distance and $\theta$ the separation, use $b=2\chi\sin(\theta/2)$, $a=2\chi\sin(3'/2)$,
$$
u_R=\frac{b^2-a^2}{R^2-a^2},\qquad R\in\{8,12,16\}.
$$
Projected area here is proportional to solid angle. Count other spectra in $0\le u_R<1$, $|\Delta\chi|<24$ in the full catalog of the same survey. Recompute the [conditional excess dispersion U](slice_shape.md) of the area coordinate given n and its sum at each radius. Denote its adjusted residual by $r_R$. The primary **joint** model projects out indicators for the joint central (<3′) and annular counts, smooth terms in both mean coordinates and log n, the front–back count and its square after scaling, mean weight, observing classes, distance bins, sky position, line-of-sight spread V and correlation J. Project separately by radius in each original 6° area. Positive residuals mean greater spread in the area coordinate than expected by these measures.

We use the previous redshift limits (.40–1.10 and .43–.70), radial-edge clearance and central source cuts. Require three or more spectra and positive spread along both axes at all three radii. Require 1′ clearance over the largest filter from the edge of our common map belt. Compute means in five bands with endpoints **0, .2, .6, .8, 1, 1.2** in u. The ACT+Planck [DR6.02 maps](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) have 0.5′ CAR pixels. Use true pixel-center angles and solid angle weighting proportional to the cosine of declination. Keep both bracketing mask rows above .99 in the footprint and clear of point-source and inpainting holes. Every one of the 15 bands needs at least 80% usable area. Keep 6° cells with at least 120 remaining galaxies.

| Sample | Original | All optical radii | Map belt | Coverage | Retained | Areas |
|---|---:|---:|---:|---:|---:|---:|
| LRG | 924,193 | 666,344 | 666,340 | 639,907 | 639,514 | 200 |
| CMASS | 252,184 | 186,179 | 186,179 | 179,392 | 179,076 | 161 |

[Design and support](../results/moving_design.csv). For ordered radii the joint residual RMS values are 1.056, 1.097 and 1.095 in LRG and 1.033, 1.057 and 1.041 in CMASS. A galaxy carries unit weight. Multiple centers can use the same neighbors or sky.

For the five band means $f_k$ use a local **edge** filter $C=f_4-(f_3+f_5)/2$, and a **broad** comparison $C=(f_1+f_4)/2-(2f_2+f_3)/3$. The first compares the band just inside R with the adjacent equal areas, the second compares both ends to the middle. On complete coverage the local filter cancels a constant and a linear trend in u in the continuum. Masks and pixels can break the latter property. Measure analogous counts per .2 in u for the spectra and the [ACT DR6 cluster catalog](https://arxiv.org/abs/2507.21459), dividing the wider second bin count by two. Use $|\Delta z|<0.03(1+z_{\rm center})$ for matched cluster pairs. These counts cover full annuli, without excluding masked pixels from the catalog.

## Signal and statistical question

$$
B_{ij}=\frac{1}{N}\sum_{\text{centers}}r_{R_i} C_{R_j},\qquad
A=\frac{1}{3}\sum_i B_{ii}-\frac{1}{6}\sum_{i\ne j}B_{ij}.
$$

B is a cross moment with fixed reference units for the residuals. It has no fitted slope denominator. A cancels any additive row and column effects. It equals the mean over the three unordered pairs of radii of $\langle(r_a-r_b)(C_a-C_b)\rangle/2$. All nine entries use the same centers. An apparent alignment could still occur if a fixed radial shape changes only in amplitude. The [directional test](moving_direction.md) requires positivity for **all zero-sum scale contrasts** and would exclude that separable model for the aggregate expectation. The test has limited power and relies on the error model.

![Matched and mismatched measurement radii in spectroscopy, ACT detections and Compton y](../figures/moving_matrix.png)

[PDF](../figures/moving_matrix.pdf). Local edge matrices. Columns use the measurement radius and rows the optical radius, in comoving $h^{-1}$ Mpc. Dark frames denote matching radii. Each cell gives the cross moment ± one regional standard error. Color scales differ between the three observables. Some off-diagonal entries are as large as individual diagonal entries. The claim concerns paired contrasts. [Matrices](../results/moving_matrix.csv), [all five constituent bands](../results/moving_bands.csv) and [native group numerators](../results/moving_areas.csv).

For a regional numerator $S_g$ and center count $N_g$ use contributions $(S_g-N_g B)/N$ and their paired combinations, with G/(G−1) correction for G groups and a t reference with G−1 degrees of freedom. Eight one-sided tests cover two maps, two surveys and mean and all-directions predictions. Reapply the same family separately to the broad comparison. [Table](../results/moving_alignment.csv). Compton y is dimensionless. Below all y quantities are in **billionths**, and the tables store millionths.

| Local edge | Ordinary A | Adjusted p | All directions p | CIB-deprojected A | Adjusted p | All directions p |
|---|---:|---:|---:|---:|---:|---:|
| LRG | +2.076 ± .410 | .00000332 | .0162 | +2.353 ± .455 | .00000231 | .0162 |
| CMASS | +1.699 ± .665 | .0172 | .177 | +1.964 ± .708 | .0162 | .177 |

All p columns use Holm. Under the same t reference, all six passing comparisons remain below .05 when recomputed over each of our eight additional partitions (12° to 36°, two offsets). The result is weaker under some [sign comparisons](moving_direction.md). The **broad** A values are +6.162 ± .813 and +6.234 ± .822 in LRG, +6.237 ± 1.181 and +6.481 ± 1.189 in CMASS in the same map order. Both broad tests for each survey and map pass in all nine groupings, maximum adjusted p about .0084.

### Are other fields consistent?

* For the original spectra the local A is +.8965 ± .0150 LRG and +.7896 ± .0065 CMASS. This large benchmark uses the list itself. For matched cluster counts it is +2.208 ± .158 and +3.791 ± .343 per 1,000. Both matched predictions pass in each survey with Holm over four. Catalog detections can depend on the microwaves being measured.
* Six two-sided local controls cover unmatched ACT counts, thermal SZ deprojected temperature and usable pixel area. None passes. CMASS unmatched counts give −1.503 ± .774 per 1,000 (adjusted .324), in the context of earlier [directional failures](radial_response.md). Area fraction shifts are +.002 ± .015 and +.036 ± .030 per 1,000.
* In ordinary blackbody temperature minus the thermal SZ deprojected version the means A are −13.06 ± 2.68 and −8.54 ± 4.48 nK. The more constrained Compton map gives +2.53 ± .73 and +2.22 ± 1.37 in billionths. Ordinary minus CIB-deprojected y gives −.276 ± .205 and −.265 ± .285. These are checks within related data with different noise and spectral responses. Agreement alone cannot rule out all dust, radio sources or selection effects.

## Numerical and selection challenges

![Masked, refined and alternative projections on two filters in each red survey](../figures/moving_robustness.png)

[PDF](../figures/moving_robustness.pdf). Pointwise 95% t intervals. The 5′ and 10′ sample rows change the galaxy selection only. The next row in each pair also removes the affected pixels and renormalizes the band means. These masks remove angular neighborhoods of any cataloged ACT cluster irrespective of its redshift. [Fits and paired changes](../results/moving_mask_fits.csv), [mask support](../results/moving_mask_support.csv).

**Pixel accuracy.** Integrate disk spans by differences of [CAR row prefixes](../src/actx/radius_cells.cpp), forming [annuli by subtraction](../src/actx/radius_cells.py). The [audit](../results/moving_pixels.csv) used direct spherical separation checks on the natural sky and finer integration on 23,616 centers. Maximum area error relative to the continuum was 8.14% in a single native band. Repeating integration over the entire potential sample with 4 by 4 subpixels, with brightness and flags fixed within each pixel, changes LRG eligibility for 249 losses and 367 gains before area cuts. CMASS has 44 losses and 71 gains. Retained totals become 639,633 and 179,103. The ordinary local A changes by −.044 ± .057 and +.044 ± .057 at fixed eligibility, and −.041 ± .058 and +.049 ± .058 with new eligibility. The comparisons quantify pixel integration effects at the existing map resolution.

**Projection.** With the main optical adjustment (no extra core count and ancillary terms) ordinary local A is +2.216 ± .433 and +1.905 ± .727. The common nuisance space projects every U on all three sets of joint optical controls, including V and J at each radius. This leaves residual RMS (.999, .338, .220) in LRG and (.912, .304, .196) in CMASS and saturates 3 and 15 areas. A falls to +.346 ± .225 and +.452 ± .330. To assess the change in scale, divide each residual column by its empirical RMS. Include the uncertainty of this normalization and the pairing of the fits. For LRG the normalized A moves from +1.909 ± .378 to −.053 ± .342, a change of −1.962 ± .431. CMASS moves from +1.619 ± .638 to +.784 ± .534, a change of −.835 ± .746. A common projection can remove information about the radial pattern encoded in nested neighbor counts and first moments.

**Coverage.** At 95% usable area the two samples shrink to 165,967 and 29,858 centers. The ordinary local result is +.606 ± .943 and +2.139 ± 1.498. Neither map passes the local family here. A positive point estimate with a wider interval is an inconclusive stability check.

**Cluster exclusion.** First decompose the measured signal. At fixed ordinary eligibility, subtract the common mean over valid area from 0 to 1.2 in u for each center, map and scale. Split each band's numerator into pixels inside and outside catalog disks of 5′. Keep the original valid area denominator. The two filtered results sum exactly. The inside contributions to ordinary local A are +.681 ± .114 and +.794 ± .177. This split includes an estimated background common to both parts.

Next [actually remove pixels](../src/actx/moving_mask.py). For each disk size require the original 80% total area criterion in every band after exclusion and refit on retained centers. Ordinary local results follow. The rightmost column compares measurements on identical centers, with a paired uncertainty.

| Sample | Radius | Retained | Selection only | Masked | Masked minus selection only |
|---|---:|---:|---:|---:|---:|
| LRG | 5′ | 574,599 | +2.073 ± .430 | +1.453 ± .412 | −.620 ± .115 |
| LRG | 10′ | 392,263 | +1.498 ± .532 | +1.226 ± .539 | −.271 ± .102 |
| CMASS | 5′ | 156,969 | +.953 ± .679 | −.027 ± .671 | −.979 ± .184 |
| CMASS | 10′ | 90,366 | +.269 ± .817 | −.313 ± .825 | −.582 ± .220 |

The eight two-sided pixel changes across both y maps pass Holm at 6°. For the remaining local A the eight corresponding one-sided tests give adjusted .00181 and .00120 at 5′ in LRG (ordinary and CIB-deprojected), passing in every grouping. At 10′ in LRG the values are .0600 and .0199, passing 6 and 8 out of 9 groupings. CMASS passes none. The broad result in LRG is still +3.645 ± .963 in ordinary y with the 10′ mask (adjusted .000509), while in CMASS it is +1.950 ± 1.559 (.162). A further requirement that the entire largest measured aperture be at least 5′ from any detection reduces the samples to 217,094 and 26,868. Ordinary local A is +.932 ± .724 and −.998 ± 1.496, and broad A is +2.158 ± 1.195 and +2.052 ± 2.485. We cannot isolate a reliable association away from detected environments. No cut here removes all unresolved halos, extended emission or catalog selection.

## What remains open

The choice of optical radius appears in the distribution of ACT detections and in microwave maps. The statistical strength depends on the radial observable and on what optical information is controlled. A useful next step is to decompose the optical dispersion into the part fixed by shell counts and means, and the part requiring variation *within* shells. A further question is how much of this cross-moment one could predict from the ordinary pressure association of individual neighbors. Neither a well-determined pressure discontinuity nor an independent discovery is established.

[Guarded reproduction](../research/storage.md) covers the local [galaxy inputs](../src/actx/radius_lists.py), [regional integration](../src/actx/moving_radius.py), [fits](../src/actx/moving_stats.py), [paired exclusion changes](../src/actx/moving_mask_stats.py), [rank analysis](moving_direction.md) and [figures](../src/actx/moving_figures.py).
