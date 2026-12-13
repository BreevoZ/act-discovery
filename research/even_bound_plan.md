# Z24 · Bounded sensitivity to arbitrary smooth even contamination

After b31fa88. The [specific even function](../reports/angular_pair.md) in Z23 contributes +8.95 nK with sign controls if its amplitude is −0.5 μK. The actual amplitude and functional form are unknown. The [Z18 sign matching](../reports/velocity_magnitude.md) uses fixed bins with both signs. With continuous data an unconstrained even nuisance can mimic any values at observed magnitudes. We want a sensitivity analysis without a bin grid or an assumed common dependence on environment. This is conditional method development on the already explored Z1 sample.

An optical preflight of the primary LRG sample found 7,402 nonempty Z18 strata (sky block, observing class, 0.1 redshift) after dropping the exact zero q. Median size 49, maximum 2,341. No exact ties in proxy magnitude within a stratum. The data and sky control in [Z23](angular_pair_plan.md) stay fixed. Inspiration includes [generalized optimal matching](https://arxiv.org/abs/1606.05188), [smoothness-based estimation](https://www.princeton.edu/~mkolesar/papers/cate.pdf) and the [one-dimensional transport identity](https://epubs.siam.org/doi/10.1137/1118101). No priority claim.

## Two restrictions with different geometries

Let A be the Z23 angular incidence with weights H, $r=A^\top f$ the score on galaxies and $D=r^\top q$ the response. Require all Z23 sign and radial constraints $Z^\top r=0$. Within each stratum h, sort by $m=|q|$ and let $u_{hj}$ be the cumulative sum of r up to j. The last sum is zero. For arbitrary functions $b_h(m)$ sharing a Lipschitz bound L, summation by parts gives the **sharp** maximum bias of the normalized slope,

$$
L\,U,\qquad U=\frac{\sum_{hj}|u_{hj}|(m_{h,j+1}-m_{hj})}{\sum D}.
$$

Construct extremizing piecewise-linear functions on the observed intervals and check attainment. The additive sign intercepts within each h remain free. If the angular field separately obeys the Z23 smoothness bound K, add $K\sum_e |f_e|\theta_e/\sum D$. The angular term is an upper bound. A discontinuity, dependence on other individual attributes, a sign by magnitude interaction or arbitrary additional noise can evade the model. Neither bound is a prior on physical brightness.

## Controlled reweighting

With C the cumulative operator within these sorted groups and $\Delta$ the diagonal matrix of nonnegative magnitude gaps excluding final positions, minimize

$$
f^\top H^{-1} f+\|r\|^2+\lambda (Cr)^\top\Delta(Cr)
$$

for unit total response and the Z23 restrictions. The new term controls an upper bound on U by Cauchy–Schwarz and corresponds to independent stratum random walks with increment variance proportional to magnitude gap. U itself must be measured. Verify a direct constrained edge solution on toy graphs, immunity to endpoint and input ordering, exact sign nulls, and recovery of the already measured Z23 sign solution at zero penalty. Use matrix-free sparse operations per region and an independent check of the normal equations and cost identity. Keep sufficient statistics in compact batches.

Run $\lambda=0,1,16,256,4096$ using the primary angular graph. Choose the **smallest U** among these settings retaining at least 60% of the Z23 sign proxy information $(\sum D)^2/\sum\|r\|^2$. Tie goes to the smaller penalty. Lock this choice using optical data alone. If the gain in U is less than a factor of two, record failure of the design goal. Keep strict clearance and the 6.1–10′ graph at the same penalty as diagnostics. Record angular sensitivity, information, region concentration and actual gain on $|q|$, $\min(q^2,9)$, $\mathrm{sign}(q)$, q, and continuous waves. Check robustness to removing the most extreme 1% of $|q|$ by the fixed cut 3. A separate even function shared globally has a smaller sharp bound using one combined ordering. Distinguish that bound from varying the foreground independently in 7,402 strata.

## Conditional outcomes

1. Fit four positive slopes on B and T at 1.5′ and 2.1′ with the chosen penalty. Use one-sided regional t and Holm across four, centered common signs for sensitivity, recalculation with 12°–36° regions and paired differences from the zero penalty. Expect B strongest at 1.5′ given Z18 and Z23. Retain all penalty results and the three Compton diagnostics as exploratory. Include B minus T. None of these tests is independent of Z23 or the earlier search.
2. Give the minimum Lipschitz constant needed to explain the observed positive slope purely by such even contamination. Use simultaneous one-sided lower bounds from Bonferroni t over four, assuming regional errors adequately capture remaining noise. Check if the 1.5′ B result survives an illustrative 100 nK per unit magnitude bound with the angular term held at zero, and report its tradeoff with angular contamination. Give both stratum-specific and common-curve thresholds. Interpret conditioning carefully. Estimate actual mean even trends separately to compare scales. A small fitted common curve cannot bound fine-scale stratum variation.
3. Simulate independent noise, shared patch errors, sign-only sky, smooth even contamination and stratum random walks with the fixed observed designs. Assess error estimates and simultaneous bound performance. Attack the selected design with another method's extremizer. Report losses for a true linear q signal. If positive, compare with displaced sky on common support using existing plates, under a separate recorded protocol.

No new science transfers, independent velocity calibration, new per-target survey inputs or changes to legacy and held-out products.
