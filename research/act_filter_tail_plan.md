# Z124 · From a finite grid of weight spectra to infinitely many broad angular bands

14 December 2026 after [Z123](act_filter_stack_plan.md) including the [deletion tests](../results/act_filter_stack_delete.csv) cfa6432. Spatially correlated mark power in each of five broad bands from 32 to 1,023 gives a conservative variance ratio below one for the four primary y and T comparisons. Gaps at other scales, sharp peaks and bands beyond the computed grid require further work. Keep the same observed filters, original equal total weight per anchor and the full 5% response allowance. Treat this as a mathematical follow-up on fixed measurements. No inference to other skies is intended.

## Question

Does the constrained estimator beat the reference in conditional variance calibrated to mean response for **every** nonnegative mixture of independent marks and unit-variance top hats with constant angular power $C_\ell$ over the integer interval $[a,b)$, for every $a\ge32$, $b\ge2a$, with no upper limit? Require the bound with the full response allowance to hold for each main map and region. Also inspect low multipoles, failures for narrow intervals and the distinction between bounds on mixtures and on individual multipoles. Limit any primary infinite-spectrum claim to the full frozen designs. Leave astronomical weights, coherent foregrounds, intrinsic scatter and contamination from neighboring sources outside this conditional benchmark.

## Candidate reduction

For weighted held-out amplitudes $a_i=w_i A_i$, $v_i=w_i V_i$, let $H_{ij}=0.95^2 a_i a_j-v_i v_j$, $D=\mathrm{tr}(H)$. Let $Q_N$ sum the corresponding angular variance difference from l = 0 through N−1 with multiplicity $2l+1$. Then
$$
 Q_N=N^2D+\sum_{i\ne j} H_{ij} K_N(\theta_{ij}),\qquad
 K_N(\theta)=\sum_{l=0}^{N-1}(2l+1)P_l(\cos\theta).
$$
Use $K_N=P'_N+P'_{N-1}$ and seek a uniform bound $|K_N|\le\sqrt{6N}/\sin^{3/2}\theta$. Establish it with the Legendre differential equation for $\sqrt{\sin\theta}\,P_l(\cos\theta)$, its amplitude and derivative at the equator and a separate trivial bound near the poles. Check against [standard recurrences](https://dlmf.nist.gov/18.9), [classical inequalities](https://dlmf.nist.gov/18.14) and related [large sieve work](https://arxiv.org/abs/1909.01670). State explicitly the assumptions on duplicates and antipodal points.

With $T=\sum_{i\ne j}|H_{ij}|/\sin^{3/2}\theta_{ij}$, the difference $Q_b-Q_a$ is at least $(b^2-a^2)D-\sqrt{6}(\sqrt a+\sqrt b)T$. Thus with D positive only finitely many bands need checking. Calculate the off-diagonal statistic in bounded memory. If the direct test is expensive, improve the tail estimate or bound a subset with a coarse computation and monotonicity. For all remaining intervals compare cumulative sums with the reference via running extrema. Validate against enumeration, independent angular calculations and changes in transform precision. Test adversarial small examples, tight pairs and measurement sensitivity. Do not characterize a floating-point computation as machine-verified interval arithmetic.

Use the [existing Windows interlocks](storage.md), Conda and prior sky measurements. Check memory estimates before increasing harmonic order. No disk-based large transform arrays or additional input data.
