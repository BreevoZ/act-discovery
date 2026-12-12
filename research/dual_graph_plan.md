# W3f · Match both separation windows and exclude close redshifts exactly

## Why there is a second graph

After W3e at 22:51 UTC, 12 December. Conditioning on measured angular samples makes the probability of each redshift band relevant to a nominally distant control. If the close fraction rises, other fractions must sum to a smaller number. Ordinary centering of a remote band also places nonzero weights on close pairs. Can we build a null in which a close pair has no direct weight, no additive contribution from a single galaxy enters on either axis, and a known angular and radial response is maintained?

This is related to [Mantel statistics for space-time clustering](https://pmc.ncbi.nlm.nih.gov/articles/PMC4157666/), [U-centering](https://arxiv.org/abs/1310.2926), [the projection interpretation and permutation formulas](https://arxiv.org/abs/2608.01364), [joint marks in galaxy clustering](https://arxiv.org/abs/2604.00578), [removing angular modes](https://arxiv.org/abs/2110.10184) and [projected two-point estimation](https://arxiv.org/abs/2011.01836). Here the novel candidate is the *joint* application of constrained graph weights on observed directions and on observed spectra, including independent hard pair exclusions and a calibrated local angular–redshift interaction response. A priority claim would require a more extensive literature search.

### Method

Keep the two W3c spectroscopic samples, the 2″ ELG duplicate exclusion, spectral weights and region masses and the [W3c angular graphs](edge_projection_plan.md). In a region with N angles and N spectra of a single tracer, index unordered potential pairs by edge e. In the two-tracer version use the rectangular pair set. The measured assignment is the identity. A permutation of the spectra relative to angles is denoted $\pi$, acting on all pairs and preserving single-galaxy identity. In the rectangular case the two permutations are independent.

Let h be the minimum-norm W3c angular coefficient vector. Its incident weights sum to zero at each galaxy. Its signed total across each angular bin equals the specified angular contrast $g_\theta$. It is zero on excluded angular pairs. On the *spectra*, construct an analogous vector l for bins in $\delta=|\Delta\ln(1+z)|$. It sums to zero on edges incident on each galaxy and has signed bin totals $g_z$. If a separation range is excluded, every one of its edges gets zero weight. Use the minimum of $\sum_e l_e^2/W_e$ with $W_{ij}=u_i u_j$ from W3e, excluding zero weights. Also run with all W equal to one. Given radial bin design Z and endpoint incidence B on allowed pairs, solve

$$
U=(B^\top W B)^+ B^\top W Z,\quad
G=Z^\top W(Z-BU),\quad l=W(Z-BU)G^+g_z.
$$

Here W in a matrix formula is diagonal. Work with sorted one-dimensional redshift ranges to avoid forming the dense graph. If the contrast is not estimable do not impute it. Both h and l can be viewed as vectors on all edges, with zeros on excluded pairs.

Set $D=N(N-3)/2$ for unordered pairs and $D=(N_r-1)(N_e-1)$ for rectangular pairs. Estimate $T=D\sum_e h_e l_{\pi(e)}$ evaluated on the actual assignment. Under independent uniform vertex permutations,

$$
\mathbb E T=0,\qquad \mathrm{Var}\ T=D\|h\|^2\|l\|^2.
$$

Two such estimates on the same graph have assignment covariance $D\langle h,h'\rangle\langle l,l'\rangle$. This uses the full unrestricted D, including vertices incident only on zero-weight edges. For example, on the complete unordered graph with no row sums, a product of two assigned radial edges has expectation proportional to 1 for equal edges, $-1/(N-2)$ for distinct edges sharing one vertex, and $2/[(N-2)(N-3)]$ for disjoint edges. Contracting with centered angular weights gives the identity.

For a local calibration, tilt the permutation law by an exponential factor $\exp[\epsilon\sum_e A_e L_{\pi(e)}]$. A and L can be arbitrary symmetric off-diagonal edge fields, or arbitrary rectangular fields. By the covariance identity and orthogonality to endpoint and constant components,
$$
\left.\partial_\epsilon \mathbb E_\epsilon T\right|_0
=\langle h,A\rangle\langle l,L\rangle .
$$
Thus for A and L constant inside the declared bins on the two axes the derivative is the product of the two targeted contrasts. For any perturbation supported only on excluded edges of one axis the derivative is zero. This includes a signal based only on close redshift neighbors in the distant test. There is no claim of immunity to strong nonlinear clustering, other spectra in the same environment, angular selection correlated with depth, redshift-dependent membership or finite changes in the sampling law.

### Experiments

- Main distant control on the actual sky with no weight below $\delta=0.015$, positive unit mass in 0.015–0.035 and negative unit mass in 0.05–0.08, additional bins 0.035–0.05 and ≥0.08 with zero net weight. Compare the two angular ranges used for each survey in W3e with the same 60–120′ reference. Test whether any of the three interactions is nonzero, two-sided Holm over 2 surveys × 2 scales × 3 tracer combinations. The expectation is tentative. A nonzero result could reflect physical large-scale correlations, selection or nonlinear conditioning. Use the balanced weights first.
- For comparison apply the method on the full distinct redshift graph targeting [0, 0.01) vs [0.025, 0.05), and [0, 0.002) vs [0.025, 0.05). Use bins [0, 0.002), [0.002, 0.01), [0.01, 0.025), [0.025, 0.05), [0.05, infinity). For the broad first band use a mass split of 0.2 and 0.8 proportional to width. Investigate effects of pair weighting and the selected W3e scale trends. This tests a local log-linear response on a fixed galaxy sample. It has no direct conversion to a density amplitude or matter cross-correlation.
- Enumerate small problems including forbidden edges, zero individual weights, cross samples, derivatives, endpoint sums and exact permutation covariance. Exercise assignments on larger synthetic skies. Retain all controls. Use regional scores for inference on the real surveys. Explore a subsequent ACT application by replacing the angular bins with a sky-measurement basis and projecting out nuisance terms.
