# W3b2 · Conditional covariance of two redshift marks with known angular geometry

## Motivation and scope

At 22:26 UTC on 12 December, after [the split-catalog experiment](tracer_ratio_plan.md) and before applying this estimator. Splitting each catalog prevents literal self-pairs but does not generally remove bias in a ratio of weighted sums. The same varying angular depth, or unequal probabilities of the two radial intervals, can induce bias in both halves. Try a linear response with **all** local angular samples in the denominator, and an exactly centered sum over distinct pairs. The estimand changes from the fraction of weighted A+R in A to a density of weighted spectral marks per observed galaxy. It need not be proportional to the physical density of any galaxy population.

The statistical device is U-centering. Credit [Székely & Rizzo](https://arxiv.org/abs/1310.2926) for this centering and [Zhang](https://arxiv.org/abs/2608.01364) for its projection and exact permutation variance interpretation. We are testing an application to overlapping astronomical windows with irregular tracer sampling, multiple spectroscopic anchors, calibrated optical comparisons and cross-population marks. The projection and its permutation formula have prior art. The approach also relates to [random labeling tests in marked point processes](https://link.springer.com/article/10.1007/s13253-024-00605-1). Evaluate its usefulness empirically and search for closer precedents.

## Design

Use the two W3a surveys, HEALPix directions with NSIDE 256, the same exact radial overlap weights and 2″ exclusion of ELG counterparts of red objects. Remove the excluded ELG positions from the geometry. Within the redshift limits keep all other angular samples including marks with zero weight due to absent support in the opposite catalog. The marked redshift and weight travel together under within-cell permutation. In one geographic region, for each tracer and anchor, let $p=\sum wA/\sum w(A+R)$, $b=\sum w(A+R)/N$, $x=w[A-p(A+R)]/b$, where N is the total number of positions of this tracer. Thus $\sum x=0$. In each aperture use all eligible angles, including outside A or R. The matrix P has one row per direction and an entry $1/k$ for each of the k angles in its ring, zero elsewhere. The response is $P x$. Require $k\ge10$ for both tracers, in each direction separately. Work in the 8–30′ ring initially. Use other minimum counts and rings as checks. Require eight eligible directions for a regional sky covariance and both radial intervals to be possible. For the optical measurements apply the same minimum k to both tracers before fitting the W3a tilt. Center each sky response on its angular mean on the common directions. For regional covariance give the anchors weights proportional to the number of eligible optical targets before the tilt, independent of the ordering. Use these same counts as geographic weights. The mask and anchors are fixed under the joint mark permutation.

Write $H=(I-\mathbf1\mathbf1^\top/m)/m$ on m common sky directions. $Q_{rs}=P_r^\top H P_s$ has zero row and column sums. For a within-tracer Q of order N with diagonal d, apply U-centering to its off-diagonal part
$$
(\mathcal U Q)_{ij}=Q_{ij}+\frac{d_i+d_j}{N-2}-\frac{\mathrm{tr}(Q)}{(N-1)(N-2)},\quad i\ne j,\qquad (\mathcal U Q)_{ii}=0 .
$$
It still annihilates constants. Estimate $K_{tt}=x_t^\top(\mathcal U Q_{tt})x_t$ and $K_{re}=x_r^\top Q_{re} x_e$. Use
$$
 K_{tt}=x^\top Q x-\frac{N}{N-2}\sum_i d_i x_i^2+
 \frac{\mathrm{tr}(Q)}{(N-1)(N-2)}\sum_i x_i^2
$$
to avoid enumerating galaxy pairs. The two marks use separate galaxy catalogs. The projection removes repeated indices and all additive endpoint effects. Every element of K has exactly zero expectation under independent uniform permutations of mark vectors among positions within each cell and tracer. This is an artificial null. Physical clustering, nonseparable angular incompleteness, variation of response with position, differing pair-separation windows and correlations of weights and density can all create nonzero values. The estimator can be indefinite.

## Uncertainty and tests

Let $X_t$ have one column per anchor, and $D$ be the diagonal of anchor weights within a cell. Under the assignment null the variance of the within-tracer sum is
$$
2\|\mathcal U Q\|_F^2\|\mathcal U (X D X^\top)\|_F^2/[N(N-3)] .
$$
The independent-tracer cross variance is $\|Q_{re}\|_F^2\|X_r D X_e^\top\|_F^2/[(N_r-1)(N_e-1)]$. For the optical contrasts, form $F_{ga}$ by summing signed fitted endpoint weights times the optical aperture membership matrix over endpoints at anchor a. The assignment variance of the sum of $F_{ga}X_{ga}$ is $\mathrm{tr}(F^\top C F X^\top X)/(N-1)$ with $C=I-\mathbf1\mathbf1^\top/N$. Allow joint permutations across anchors, preserve every geometric overlap and sum independent regional variances with the correct normalizations. Validate with enumeration on small cases, simulation on public sky geometry and direct pair and window calculations. Use geographic scores including the derivative of calibration and matching for the **empirical** covariance, not an assignment p-value for the physical question.

Report the W3b1 coherence, determinant and proportionality diagnostics for this new observable. Estimate both residuals for transfer of sky response to the optical contrasts and use Holm across two surveys × two residuals. Assess effects of sampling, self terms, heteroskedastic noise, angular resolution, differing angular windows and depth. An unexplained discrepancy need not be astrophysical. Compare the change to the split-fraction result. This is a method investigation motivated by an earlier inconclusive comparison. Any inference from the same spectra or optical samples is exploratory.
