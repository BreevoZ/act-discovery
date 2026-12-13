# Z10 · How much does the foreground estimate depend on tracer density?

13 December 2026, 06:17 UTC. Start after 3c1590a. All full-catalog Z8–9 outcomes known. No thinned or individual-reference quadratic moments yet.

## Exact path on a fixed catalog

A foreground template measured on sparse spectra is noisy. [Counts and lensing in cells](https://arxiv.org/abs/1710.05162) need an explicit model of galaxy stochasticity. [Halo exclusion](https://arxiv.org/abs/1305.2917) and observing decisions can make the variance different from a Poisson calculation. Instead of assuming a generative model, first compute the exact response to *further* independent thinning conditional on the measured catalog. This is related algebraically to [regularization under dropout](https://arxiv.org/abs/1307.1493). Here the dropped object is a single spectrum, possibly contributing to many different, mutually overlapping angular windows. It is essential to preserve that identity.

Use the center-only Z8c design. Let $X_j$ be the $N\times 4$ count feature contributed by CMASS spectrum j, with its survey weight, the common spherical-area outer subtraction and the mean within each exact assignment stratum removed. One object can affect many nearby rows, including multiple rows in one stratum. Let

$$
X=\sum_j X_j,\quad G=X^\mathsf{T}X,\quad D=\sum_j X_j^\mathsf{T}X_j,\quad
u=X^\mathsf{T}m,\qquad v=X^\mathsf{T}K .
$$

Keep samples, strata and coverage fixed at their full-catalog definitions. Independently retain each CMASS object with probability p and scale retained weights by $1/p$. Then $X_p$ is unbiased for X and

$$
E[X_p^\mathsf{T}X_p]=G+(p^{-1}-1)D\equiv G_p.
$$

The weighted least squares fit of m minimizing expected squared error over the random thinning, evaluated in expectation against K, gives

$$
A_p=u^\mathsf{T}G_p^{-1}v/N.
$$

This equation does not move the expectation of a random inverse inside the inverse. A distinct estimator refits after every actual thinning. Compare the two below. At $p=1$ this recovers the center-only projection exactly. A path proportional to p corresponds to domination by the same-spectrum term along the relevant directions. Real clustering of two different foreground objects can modify it. The half-density result need not be midway between the full value and zero.

## Protocol

1. Z8c eligible DESI ELG and LRG at high redshift and overlapping LRG control, ACT and exterior Planck. Same centers, masks, strata and nominal optical coverage. Calculate D with exact accounting for repeated contributions and stratum mean subtraction. Check independent brute-force per-reference calculations, exact full-sample Z8c recovery, positive semidefiniteness of D and G and numerical rank. Distinguish the exact D from simply squaring all galaxy–reference pairs. Check eigenvalues of D relative to G. Save compact, signed and hashed region summaries. No dense object by reference table or per-object archive.
2. Record $A_p$ at p = 1, 3/4, 1/2, 1/4 and 1/8, the slope as p approaches one, and the change in projection on halving the catalog. Quote regional intervals with all matrix terms varied jointly, and exact delete-one checks. A descriptive family tests $2A_{1/2}-A_1=0$ two-sided in the two separated samples and both MV footprints, Holm across four. The point is to test linear scaling, given the already detected positive full-sample result. Also measure ACT polarization, nulls and Planck mean field, sensitivity to excluding the inner 5′ and to the single 0–10′ aperture. Report the same-spectrum fraction of variance along the mark fit, $b^\mathsf{T}Db/(b^\mathsf{T}Gb)$ at $b=G^{-1}u$.
3. Falsify the implementation with 32 complementary Bernoulli half-splits, seed 891720, always splitting the same CMASS ID across all appearances, roles and footprints. On each arm double the retained weights. Average the two arms for each split. Compare the pair-averaged Gram matrices to $G+D$ and the symmetric cross matrices between arms to $G-D$. Compare measured projections after re-fitting each arm with $A_{1/2}$. Distinguish scatter over random assignments conditional on the one survey from regional errors. Run simulations and an independent exact calculation for very small catalogs.
4. Inspect $G-D$, the two-different-spectra term, as a stress test of an interpretation involving a common latent intensity. A finite number of spectra, exclusion, group weighting or non-Poisson clustering can make it indefinite. Only quote a putative infinite-density extrapolation when the entire matrix and all leave-one versions are positive definite and the smallest eigenvalue relative to G exceeds 0.05. This is a sensitivity diagnostic. For the scalar aperture enforce the same rule. No cosmological bound follows even in a well-conditioned case. Retain failures. In particular, actual independent thinning of a real survey never probes p > 1.

The formula is conditional on current targets, reference spectra, masks, tracer choices and angular kernels. It does not calibrate missing objects due to nonrandom fiber assignment. All tests follow the Z8 results and are local comparisons. Later work can introduce complementary foreground samples.
