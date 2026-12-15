# Two redshift orderings have different alignment rates and similar changes within the errors

15 December 2026 · Z146 · [Plan](../research/lrg_relative_plan.md) a27efb9 · [Inference](../src/actx/lrg_relative.py) 6de5d1a · [Plot](../src/actx/lrg_relative_figures.py) 63ce1fe

With either weighting, the excess relative to chance is higher when the cluster lies in front. Both orders gain weight. **We cannot resolve a difference in those gains.** Per 100 chance alignments the additional gains differ by 5.35 [−3.26, 13.97] in a joint nine-way comparison. At the same time, multiplying the absolute changes in alignment probability by the central mean signal from randoms underpredicts the microwave response by $0.459\ [0.175,0.743]\times10^{-9}$ in y.

![Relative incidence at separated redshifts before and after weighting and residuals from the corresponding random-event means](../figures/lrg_relative.png)

[Vector figure](../figures/lrg_relative.pdf). Simultaneous intervals in a–b form one family and d another. Panel c uses pointwise 1.96 times spatial deletion errors on the pooled ratio. The last rows in a–b are differences. In d they are sums.

## Additional probability per chance alignment

Use the [full ACT alignment population](lrg_alignment.md), nearest centre within 2.1′ and $|z_g-z_c|/(1+z_c)>0.10$. In the first order $z_c<z_g$. For each order and either unit or locally normalized completeness weights, let $P_G$ and $P_R$ be the population fractions of LRGs and random sites in that event. The relative excess $X=P_G/P_R-1$ uses each sample's own denominators and the random probability at the **same weighting**. A positive raw fractional excess is a comparison with these particular survey randoms. Their redshifts and weights are assigned, not independent galaxy observations. See the [DESI catalogue construction](https://arxiv.org/html/2405.16593v2).

|Cluster order|Equal excess (%)|Weighted excess (%)|Change (points)|
|---|---:|---:|---:|
|In front|7.47 [−0.90, 15.83]|22.02 [11.52, 32.53]|14.56 [9.73, 19.38]|
|Behind|−9.38 [−20.63, 1.87]|−0.17 [−14.07, 13.72]|9.20 [2.18, 16.23]|
|Front less behind|16.84 [3.61, 30.07]|22.20 [5.14, 39.25]|5.35 [−3.26, 13.97]|

The unweighted random event rates are 1,502.8 and 548.1 per million sites. Weighting adds 218.8 and 50.4 events per million after random subtraction. The nine-way adjusted tail estimate for the contrast of **changes** is 0.418. Each order separately increases on all seven grids. Both contrasts of **levels** have positive lower limits on every grid. Neither of these facts establishes that weighting explains the different levels. Intrinsic associations at wrong catalogue redshifts, magnification, optical incompleteness and survey or cluster selection remain potential contributions. [Cluster magnification work using background BOSS galaxies](https://arxiv.org/abs/1410.6050) illustrates why projected redshift asymmetries require a specific selection model.

The pooled fractional change falls from 13.11 ± 1.50 to 2.30 ± 0.45 and 0.27 ± 0.24 points going from 0–2.1′ to 2.1–5′ and 5–10′. For the central comparison, capping the completeness weight at three gives changes of 10.63 ± 1.47 and 4.98 ± 1.77 points in the two orders. Restricting to spectroscopic cluster redshifts gives 15.16 ± 2.06 and 16.08 ± 5.70. The corresponding pooled central values in the two [eRASS1 samples](lrg_xray.md) are 3.96 ± 1.98 points outside ACT neighbourhoods and 6.07 ± 1.70 including them. These pointwise summaries leave the primary X-ray test failure intact.

## Test of incidence alone

For each order let $\mu$ be the unweighted random mean y on the event. Predict its contribution by $A=\mu\Delta(P_G-P_R)$ and calculate $B$ directly by subtracting $\mu$ from every y in the event before summing the weight increments. Thus $B$ is insensitive to a common additive zero. The two reference values are 3.636 and 2.815 in $10^{-6}$. Refit them in every draw, keeping the original local normalization prescription. The results below use $10^{-9}$.

|Cluster order|Measured|Predicted|Residual|
|---|---:|---:|---:|
|In front|1.158|0.796 [0.539, 1.052]|0.362 [0.105, 0.619]|
|Behind|0.239|0.142 [0.034, 0.250]|0.097 [−0.017, 0.211]|
|Sum|1.397|0.938 [0.657, 1.218]|0.459 [0.175, 0.743]|

The adjusted tail estimates for the three residuals are 0.0024, 0.1252 and 0.0006. The two positive lower limits survive all grids. The sum uses two distinct order-specific means. Combining the orders before estimating the mean gives a different residual of 0.477 ± 0.111. The retained residual can arise because the weighted sample contains a different distribution of radial offsets, systems or directions within a system. Attributing it to the gas associated with a particular galaxy would require much more information.

## Audit and reproduction

Use the [Z144](lrg_alignment.md#reproduction) and [Z145](lrg_xray.md#reproduction) sums under the [live Windows guard](../research/storage.md). The two joint 95% families each use 19,999 draws and 246 primary 6° blocks resampled inside the two RA regions. All draws had nonzero denominators on every grid. There is no adjustment across exploratory families or earlier hypotheses.

~~~bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 112 -- bash scripts/reproduce.sh \
    lrg_relative lrg_relative_figures
~~~

[Tests](../results/lrg_relative_test.csv) · [Coverage](../results/lrg_relative_coverage.csv) · [Covariances](../results/lrg_relative_cov.csv) · [Pointwise estimates](../results/lrg_relative_effects.csv) · [Synthetic tests](../tests/test_lrg_relative.py). The raw probability and y contributions and deletion errors reproduce both earlier calculations by angular interval. The test suite checks unequal reference rates, movement of the random denominator, additive offsets and loss of support. Saved X uses fractions. Multiply changes by 100 for percentage points and y sums by 1,000 for the displayed scale.
