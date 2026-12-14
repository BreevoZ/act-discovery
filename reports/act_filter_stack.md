# Correlated weights in stacks of ACT background measurements

14 December 2026 · Z123 · [Original plan](../research/act_filter_stack_plan.md) 85b672a · [One-sided follow-up](../research/act_filter_stack_signal_plan.md) 29c1238 · [Unbounded bands](act_filter_tail.md)

**The filter reduces the variance of a signed stack on these backgrounds even if the marks are spatially correlated in any mixture of five specified angular bands.** With the full allowance for a change in mean response, the worst variance ratios for standard y and tSZ-deprojected temperature T range from 0.634 to 0.720. Concentrate the mark power in a single degree, or extend to the largest angular scales, and the conclusions are more fragile.

![Two examples of narrow-band sensitivity, a scan of octave-wide spectra and the successive bounds for higher mark multipoles](../figures/act_filter_stack.png)

[Vector figure](../figures/act_filter_stack.pdf). In a each point puts the entire spatial variance of the marks at one multipole. The upper curve allows 5% response loss. The lower uses the achieved bound at the actual test positions. In b the symbols give the maximum calibrated variance ratio over degrees 32–1,023 and the lines span the same maxima on deleting one region and refitting. This calculation uses equal amplitudes and the nominal sharp cutoff. In c the upper edge is twice the lower one and is excluded. In d the last two columns are separate, more conservative bounds for upper edges of at least 14,336. The curves in c and d use the full 5% allowance. The colors and line styles match between these panels.

## Conditional variance

A smaller [individual background power](act_filter_robust.md) need not reduce the variance of a stack. As motivation, [Schaan et al.](https://arxiv.org/abs/2009.05557) used a velocity-weighted stack on ACT data. We ask a limited mathematical question about signed weights. Hold the processed ACT and Planck maps, sample, masks and filters fixed. Use the 13,481 northern and 14,792 southern directions at 12′ from [radio anchors](act_filter.md), keeping the 24′ training sample separate. For each anchor divide its equal weight evenly over usable directions. Write these base weights as $w_i$. Use the frozen cross-fitted [aperture A and constrained filter V](act_filter_robust.md#filters-data-and-question) and let $x_i=w_i X_i$ for $X=A,V$.

Let the marks $m_i$ have zero mean, variance one, and be independent of the measured backgrounds. Conditional on the observations, the variance of $\sum_i m_i x_i$ is $x^\top\operatorname{Cov}(m)x$. We allow independent marks with variance contribution $D_X=\sum_i x_i^2$ and [isotropic positive definite correlations on the sphere](https://arxiv.org/abs/1111.7077). Single degree $\ell$ has correlation $P_\ell(\mathbf n_i\cdot\mathbf n_j)$ and contributes
$$
 J_{X\ell}=\frac{4\pi}{2\ell+1}\sum_{k=-\ell}^{\ell}
 \left|\sum_i x_i Y_{\ell k}^*(\mathbf n_i)\right|^2.
$$
This is the addition theorem for the actual directions, including the diagonal and every off-diagonal pair. Compare [angular spectra of discrete observations](https://arxiv.org/abs/2408.16903). The target here is the conditional quadratic form. Subtracting shot noise or undoing a sky window would change it. For constant angular power $C_\ell$ on integer degrees $[a,b)$ the contributions have weights $(2\ell+1)/(b^2-a^2)$.

In the signal experiment at each i inject a centered input in that measurement only, of amplitude $g_i m_i$ with $g_i\ge0$, at least one positive. Write $R_{Xi}$ for its unit response. The expected stack signal is $\sum_i w_i g_i R_{Xi}$ from $E m_i^2=1$. Calibrate by this mean response. If its ratio for V to A is at least r, then the ratio of calibrated background variances is bounded by $J_V/(r^2 J_A)$. For every positive mixture of components this last bound is an average of the component bounds with weights proportional to their reference variance contributions. The largest component bound is attainable as a bound. Use $r=0.95$ first.

## Prespecified components and spatial challenges

Each row takes the worst case separately. The numbers are **variance** ratios. The band lower edges are 32, 64, 128, 256 and 512, with the upper edge twice the lower. Include the independent component throughout. The last column gives the maximum after removing one region, refitting on the remaining folds and recomputing the sphere sums. Geometry constraints remain fixed.

|Sky|Map|Independent|Worst of six|Lower edge|Largest after deletion|
|---|---|---:|---:|---:|---:|
|North|y|0.67844|0.68000|128|0.68850|
|North|T|0.64501|0.67143|64|0.69751|
|South|y|0.69588|0.71967|128|0.77109|
|South|T|0.63418|0.63438|32|0.67468|
|North|Single CIB removal|0.82152|0.82302|128|0.82982|
|South|Single CIB removal|0.82286|0.85787|32|0.87289|
|North|Triple removal|1.00145|1.00161|256|1.00200|
|South|Triple removal|1.00162|1.00197|32|1.00266|

[Full comparisons](../results/act_filter_stack_main.csv) · [Components and covariance](../results/act_filter_stack_components.csv) · [Deletion grid](../results/act_filter_stack_grid.csv) · [Individual refits](../results/act_filter_stack_delete.csv).

The primary comparisons are the first four. With one shared mark evaluated at each anchor and the mean of its usable outputs, their six-component ceilings are 0.67184, 0.67246, 0.72808 and 0.64482. With normalized square roots of the base weights the independent ratio reproduces the individual power comparison. Both changes are diagnostics. Deleting right ascension regions of width 6°, 12°, 18° and 24° with half-width shifts above 6° gives 95 northern and 104 southern deletions per layer. Across 796 refits, the largest absolute change in the first six bounds from refitting instead of using the original coefficients at 6° is 0.00122 or less. Overlapping deletion ranges have no interpretation as a new independent sample.

## What breaks at narrow bandwidth

In the [single-degree windows](../results/act_filter_stack_window.csv) restricted to 32–1,023, the original 5% allowance fails to prove improvement at 65 and 66 for northern T and 45 and 109 for southern y. The longest contiguous intervals with a failing bound have three and two degrees respectively. Let $e=\max(0,\max_\ell(J_{V\ell}-0.95^2J_{A\ell}))$ and $s=0.95^2 D_A-D_V$. For $s>0$ an independent variance fraction above $e/(e+s)$ suffices uniformly over the other degrees. The two thresholds are 0.08460 and 0.13213. [Ranges and thresholds](../results/act_filter_stack_range.csv).

The [one-sided calculation](../src/actx/act_filter_stack_signal.py) was proposed after these failures. Bound the least response ratio with the [Bernstein representation](act_filter_robust.md) at three times the original segment count, decreasing V and increasing A by the error allowances. A feasible upper comparison uses 241 actual edges between $0.8L_*$ and $1.1L_*$ with opposite numerical allowances. Positive mixtures cannot decrease a minimum ratio below the least pure component ratio.

* For freely varying nonnegative amplitudes and local transfers, minimize over one site and one sharp edge.
* For equal amplitudes and local transfers minimize the ratio of sums. Solve $\sum_i w_i\min_L [R_{Vi}(L)-tR_{Ai}(L)]=0$. Each site chooses its own edge at a trial t. Set the next t equal to the ratio for this choice until the residual vanishes.
* For equal amplitudes and a common transfer, sum the two response curves with base weights, then minimize their ratio.

For the main maps all response brackets are narrower than $1.2\times10^{-5}$. The table gives lower ends to the displayed precision. The fourth numeric column uses the first. The last two columns use a feasible common $L_*=17{,}000$ and equal amplitudes after each deletion. Each maximum runs from 32 through 1,023.

|Sky and map|Free amplitudes|Equal, local|Equal, common|Peak bound|Peak after deletion, nominal edge|Reversals|
|---|---:|---:|---:|---:|---:|---:|
|North y|0.997205|0.998609|0.998620|0.881357|0.937384|0/95|
|North T|0.996825|0.997915|0.997921|0.946268|1.004731|2/95|
|South y|0.997408|0.998638|0.998644|0.956031|1.058617|14/104|
|South T|0.997873|0.998592|0.998598|0.763144|0.874899|0/104|

[Response brackets](../results/act_filter_stack_signal.csv) · [Nominal examples](../results/act_filter_stack_loss.csv) · [Deletions](../results/act_filter_stack_removed.csv).

A looser bound crossing one does not establish a reversal. The last two columns give examples of actual reversals in the model. Even on the full footprint, a signed coherent monopole gives a ratio of 26.76 in northern y, because the reference mean nearly cancels. Degree 3 in southern y gives 1.108 and degree 11 in southern T gives 1.354. These examples justify keeping the low-degree restriction explicit. None is a measurement of velocities. Real marks could correlate with foregrounds, several sources could illuminate the same aperture, and an estimator normalized by the marks in each realization has a different sampling distribution. Neither intrinsic signal variance nor changing the microwave sky is covered.

## Validation and replay

The [harmonic implementation](../src/actx/act_filter_stack_kernel.py) checks the coherent monopole, cross-covariance, [direct Legendre sums](../results/act_filter_stack_direct.csv) on 191 actual sites per region and map, and [synthetic configurations](../results/act_filter_stack_audit.csv) including duplicates. The maximum sampled discrepancy is below $1.1\times10^{-12}$ in units of the larger diagonal variance. The [main](../src/actx/act_filter_stack.py) and [deletion](../src/actx/act_filter_stack_delete.py) stages use the archived coefficients and reproduce the original solutions before any removal. The [next report](act_filter_tail.md#reproduction) gives the guarded commands, including the independent pair transform and figure.
