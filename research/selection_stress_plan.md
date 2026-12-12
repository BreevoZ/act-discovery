# W4c · An exact test against nonseparable class selection

After W4b, 12 December 2026. The W4b high-z DESI emission-line result favors an anisotropic template but catalogs can be biased by the interaction of sky selection and redshift. The [dual-graph method](dual_graph_plan.md) removes both single-end terms. It is not protected against arbitrary joint effects. Can a selection effect counterfeit a velocity-like signal? What is the price of explicit protection? This complements [shuffled randoms and removing angular modes](https://arxiv.org/abs/2110.10184), [constrained Mantel permutations](https://besjournals.onlinelibrary.wiley.com/doi/10.1111/2041-210X.13141), W3d and usual survey weighting.

## A class restriction at fixed physical response

Give each direction a class s. Keep both W4b pair cuts and all angular and radial constraints, also require h to sum to zero over all edges joining each distinct pair of classes. The within-class sums then vanish by vertex balance. This removes any bias in the **mean under uniform assignment within each class**, whatever the distributions of redshifts between classes. The possible radial assignments include the edges excluded on the angular side. It does not remove signal due to spatial correlation inside classes, and it can remove real large-scale signal. There is no sharp test of cosmology by permutation. Check changes in the scores with geographic errors and calculate the cost in unconstrained permutation variance. Do not reuse the unrestricted covariance as a formula for the class-conditioned null.

For efficiency, form the matrix C of between-class indicators on accepted angular pairs only and let M remove the angular incidence columns B. After forming $G=Z^\top M Z$ as in W3f, use the additional Schur complement
$$
A=Z^\top MC,\quad R=C^\top MC-A^\top G^+A.
$$
For a target g, set $a=G^+g$, $b=-R^+A^\top a$. Use $h'=M[Z(a-G^+Ab)+Cb]$. Verify all response and balance constraints. Compare this with subtracting the conditional mean without changing the weights.

## Injection at exactly fixed angles and redshifts

Use a seed-fixed random-catalog sample from DESI LRG at 0.4–0.8 with the same per-cell sizes as W4b, where available. Include the as-supplied random assignments. For a stress test give each angular position a binary class $s_i=\pm1$ from alternating declination strips of width 1.5°. Let $m=\min(n_+,n_-)$ and $M=N-m$. For each set of redshifts generate m uniformly random disjoint pairs. Send one item to each class, randomly permute within the assigned classes and send unpaired items to the majority class. Given a pair (i,j), choose i for class + with probability
$$
\{1+\epsilon(t_i-t_j)\}/2,\qquad
t_i=\cos[2\pi\ln(1+z_i)/0.05].
$$
The period deliberately produces negative radial correlation near the center of the first distant window. This is a constructed stress test and does not estimate actual survey errors. Use common random numbers at ε=0, 0.15 and 0.30 and unit weights. Measure the original and protected statistics and compare with the analytic response. Use the same W4b projection coefficients without refitting. Check small samples with independent exact powers and enumeration.

To see the response, let $Z_{ij}^s=s_i s_j$ on the **complete** graph and let P remove complete-graph incidence columns. After conditioning on the assigned classes and averaging permutations within them, the only remaining direction in the centered binary edge space is $P Z^s$ with squared norm $8m(m-1)M(M-1)/[(N-1)(N-2)]$. For the classes assigned to a given spectral edge, constant and additive expectation terms drop out against l. The order ε² term occurs only if both items are in distinct random pairs, with probability $4m(m-1)/[N(N-1)]$. Averaging $(t_i-t_k)(t_j-t_l)$ over distinct remaining partners k and l gives coefficient $(N-1)/(N-3)$ on $t_i t_j$, up to single-end terms. Hence, for $m\ge2$,
$$
E T=\epsilon^2\frac{(N-1)(N-2)}{4M(M-1)}
\langle h,Z^s\rangle\langle l,t_i t_j\rangle.
$$
The expression is exact, including arbitrary hard cuts on either graph. At $m<2$ all class means are zero by incidence. The protected method gives zero for any assignment mechanism exchangeable within the classes.

## Actual selections

Apply the measurement separately to the W4b DESI LRG and ELG samples. Use the catalog NTILE (capped at 4) and PHOTSYS together, then include a split at tile observation fraction 0.9, and compare to the artificial declination strip partition. Use unit weights first. Retain the W4b forecast coefficients and A normalization, check agreement of the unrestricted statistic with the earlier scores. These are nuisance checks. No assumption that these classes exhaust all selection. Use the public random catalogs already in the local acquisition ledger. Do not interpret evidence against exchangeability as a detection of motion.

