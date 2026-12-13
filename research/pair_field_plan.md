# Z31 · A line-of-sight test of galaxy–galaxy–pressure correlations

13 December 2026 after 209ba37. [Z30](../reports/random_radius.md) reproduced the microwave signature of several optical apertures around synthetic positions. It selected centers with multiple neighbors. Such conditioning, nonlinear spread scores and regressions need not distinguish ordinary neighbor–sky associations from correlations involving the center density. This experiment changes the estimand. Use a linear, compensated count at **every** eligible position and estimate a projected three-point integral with explicit survey subtraction on both galaxy legs.

## Question and prior art

Does a comoving optical scale picked around a spectroscopic LRG track an excess in the Compton-y profile after subtracting both single-density terms? Is that association stronger for galaxies near one another in redshift space? The sky, optical scales and filtered profile methodology have been heavily explored in this project. The particular combinations below have not yet been measured. This is a prospective choice of contrasts on reused data, without a claim to independent confirmation or priority.

Prior work includes [difference estimators for N-point statistics](https://arxiv.org/abs/astro-ph/9704241), [excess mass around galaxy pairs](https://arxiv.org/abs/1301.1863), [pair redshift weighting](https://arxiv.org/abs/1909.06190), [pair-based thermal SZ measurements](https://arxiv.org/abs/1709.05024), [ACT thermal measurements at DESI LRGs](https://arxiv.org/abs/2502.08850), and a recent [galaxy–galaxy–temperature skewed bispectrum](https://arxiv.org/abs/2611.03580) using unWISE and Planck. That work also distinguishes repeated galaxies from emission at one member of a genuine pair. Our specific target is scale alignment of a compensated count with a radial sky contrast, resolved in spectroscopic separation on ACT component maps. Pair-associated emission can come from either galaxy or its halo even if a correlation is connected. This is not an estimator of a gas filament or diffusion length.

## Sample

* Use the two caps of the existing [DESI DR1 LRG data and random realization 0](https://arxiv.org/html/2405.16593v2#S7.SS2), positive catalog WEIGHT without FKP, $0.40<z<1.10$. Preserve spectra outside ACT for the neighbor leg. Split the randoms into two halves by independent pseudorandom labels (seed 713046, NGC then SGC on full rows). Scale each half to the positive data weight in both caps combined before any center selection. Keep the survey normalizations fixed in the conditional regional uncertainty. Test sensitivity to using the halves separately and to including same-half products.
* Use the existing Z1 actual LRG center list and the equivalent Z30 mask on randoms. Use all 216 original 6° areas as candidates. Use the previous belt-edge clearance, require at least 108 comoving $h^{-1}$ Mpc radial clearance and 80% usable area in each of the [15 bands](moving_radius_plan.md). Require ≥120 usable anchors per list (D, A and B) per retained area. No neighbor, central count or environment requirement. Keep empty neighborhoods. No per-center normalization using actual neighbor count.
* Use the same excluded inner 3′ on both optical and sky legs. This also excludes self-pairs and implements the [DR1 small-angle mitigation](https://data.desi.lbl.gov/doc/releases/dr1/vac/full-shape-bao-clustering/) for the galaxy pair. It cannot guarantee that [fiber incompleteness](https://arxiv.org/abs/2411.12025) or other angular systematics vanish in a higher-order statistic.

## Optical kernel and sky

Use the center's comoving distance $\chi$, $b=2\chi\sin(\theta/2)$ and $a=2\chi\sin(1.5')$. For $R_i=8,12,16$ comoving $h^{-1}$ Mpc and $a\le b<R_i$, set

$$
u_i=(b^2-a^2)/(R_i^2-a^2),\qquad
K_i(b)=\frac{12\sqrt5}{\sqrt{R_i^2-a^2}}(6u_i^2-6u_i+1).
$$

Set the kernel to zero elsewhere. It integrates to zero against a constant and a linear function of u, and has fixed squared integral $144\pi$ under the projected area measure $2\pi b\,db$. This assigns extra weight near the projected ends and negative weight toward the middle. Include a count control replacing the normalized polynomial by 1. Keep a grid of absolute radial offsets in the same units, [0,12), [12,24), [24,48), [48,72) and [84,108). The primary near window combines the first two. The last window is the equal-length far comparison. The distance for defining the angular scale remains that of the anchor.

Use the same microwave edge and broad contrasts at each radius as in Z28. Keep B, y, thermal SZ deprojected temperature, CIB deprojected y, the more constrained y product, usable fraction and redshift-compatible and remaining ACT detection counts. Subtract the mean filtered value at the eligible survey randoms. Also tabulate the result without this subtraction. A constant additive offset to a filtered field must cancel algebraically.

## Statistic

Let $N^Q_{ai}$ be the sum of $q_b K_i(b)$ over eligible neighbors b of list Q in the radial window at anchor a. Use positive weights q scaled as above. Lists D, A and B denote real galaxies and the two random portions. Define $Y_{aj}$ as the filtered field and $\bar Y_j$ its weighted mean over random anchors. Define $M^{PQ}_{ij}=\sum_{a\in P}q_a N^Q_{ai}(Y_{aj}-\bar Y_j)$ and Z as half the total weight of the two random anchor lists. The primary matrix is

$$
B=\frac{M^{DD}-\tfrac12(M^{DA}+M^{DB}+M^{AD}+M^{BD})+\tfrac12(M^{AB}+M^{BA})}{Z}.
$$

Under a known selection function with independent Poisson samples and a zero-mean sky, this targets a window integral of the two tracer fluctuations times sky fluctuation. It is normalized per expected anchor. Finite randoms, shared redshifts, conditioning on estimated selection and sky means, source masks and radial integral constraints can generate biases. Preserve all components, including data and synthetic anchors using just the neighbor subtraction, to quantify the ordinary neighbor term. Use cross-half products so identical points cannot appear on both random legs. Compare the result using both orientations separately and the full half-averaged product.

The primary contrast is the [diagonal mean less off-diagonal mean](../reports/moving_radius.md) of B. Predict positive near alignment and a positive near-minus-far difference. The primary Holm family contains those two comparisons for two filters and two y products (ordinary and CIB deprojected), eight one-sided tests. Use a separate four-test one-sided family for compatible ACT cluster counts. Use two-sided controls for far y (four), and near and near-minus-far temperature after thermal SZ deprojection, usable area and incompatible detection counts (12), together 16. Keep the full matrices and all signed results. Keep the all-direction intersection test, count filter, resolved radial windows and the following additional variants descriptive.

* Require 95% usable pixels. Separately, for the main threshold, excise 5′ around detected clusters from the maps and apply the original 80% rule again. Compare measurements on exactly those anchors with and without pixel excision. Keep the catalog diagnostic unchanged on identical anchors.
* Compare low and high anchor redshift at .75 and require NTILE ≥3 at anchors. For extra variants use the compensated kernel in near and far windows. Survey geometry and density differences change signal amplitudes. A zero far comparison is a check of plausibility with limited power.
* Use centered regional influence terms including the random sky mean and anchor denominator. Check analytic derivatives against finite changes, leave-one-area differences and the nine covariance partitions. Report possible strong influence, negative results and failures. Hold the global scalings fixed. These are conditional errors. Neither the data nor the map products are independent replications.
* Check discrete weighted pair sums independently against spherical all-row membership. Simulate the estimator on simple fields with an ordinary two-point response, an added three-point response and violated selection assumptions. Include explicit shot and coverage tests.

## Resources

Use local validated inputs and existing guarded Conda and host safeguards. Use bounded spatial searches in memory and small groups of native areas, retaining only their aggregate matrices and diagnostics. Avoid storing individual edges, full sky reconstructions, bulk replay or another set of band maps. No new public transfers. Preserve the WH24 reserve.
