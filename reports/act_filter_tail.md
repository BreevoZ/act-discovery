# Bounding the variance of an ACT stack over infinitely many angular bands

14 December 2026 · Z124 · [Question](../research/act_filter_tail_plan.md) b7ad972 · [Sharp bound](../research/act_filter_tail_sharp_plan.md) fa4ea74 · [Data and figure](act_filter_stack.md)

**For these four fixed measurements, every allowed band of mark power has a calibrated background variance ratio below 0.729.** This includes arbitrarily high degrees. The result concerns the mean response to isolated modeled injections and the conditional background variance under specified random weights. The calculated maxima are for a bound with a full 5% calibration penalty, even when actual fits lose far less.

## Domain and result

Assume the [conditional experiment](act_filter_stack.md#conditional-variance) with an independent component and any nonnegative mixture of marks with constant angular power $C_\ell$ on each integer band $[a,b)$, $a\ge32$, $b\ge2a$. These conditions concern the **spatial correlations of the weights**. They place no new requirement on the pixel resolution of the ACT maps. The variance of each pure component is linear in the angular power, with weights proportional to $2\ell+1$. A uniform upper bound on a ratio for each component also bounds the ratio for any mixture with positive reference variance. Countable mixtures follow by limits of sums of nonnegative terms.

The worst bands below use **inclusive** last degrees. The uncertainty columns deliberately move every computed spectral value in the adverse or favorable direction by $10^{-7}$ times its own independent variance. These are numerical challenges, without a sampling interpretation. The last two columns give the sufficient upper edge for the analytic remainder and the number of degrees calculated.

|Sky and map|Independent|Worst band|Bound|Lower stress|Upper stress|Sufficient|Calculated|
|---|---:|---:|---:|---:|---:|---:|---:|
|North y|0.678436|45–90|0.71763516|0.71763499|0.71763532|58,256|65,536|
|North T|0.645010|37–73|0.69973987|0.69973972|0.69974002|45,522|65,536|
|South y|0.695885|167–333|0.72839529|0.72839514|0.72839543|74,413|196,608|
|South T|0.634185|193–386|0.64308670|0.64308657|0.64308683|184,652|196,608|

[Final numerical comparison](../results/act_filter_tail_sharp.csv) · [Summaries in 1,024-degree blocks](../results/act_filter_tail_trace.csv) · [Single-degree sensitivity](act_filter_stack.md#what-breaks-at-narrow-bandwidth).

The largest bound is a reduction of 27.16% in variance, about 14.65% in standard deviation. Sharpening the response alone, replacing 0.95 by the [one-sided lower limit](../results/act_filter_stack_signal.csv) for arbitrary nonnegative amplitudes, multiplies each bound by $(0.95/r)^2$. A real survey might have large-scale or anisotropic mark power, correlated source terms or a different signal spectrum. In particular, allowing the band $[2,4)$ gives a bound of 1.21830 in southern y and a ratio of 1.10218 even with the nominal cutoff and equal amplitudes, from the [two degrees](../results/act_filter_stack_window.csv). The [lower-edge scan](../results/act_filter_tail_range.csv) and [deletion examples](../results/act_filter_stack_removed.csv) are exploratory. The unbounded calculation uses full designs only.

## Why a finite test suffices

Write $a_i=w_i A_i$, $v_i=w_i V_i$ for the observed outputs with base weights included. For a trial variance bound q let $\mu=0.95^2$ and
$$
 H_{ij}=q\mu a_i a_j-v_i v_j,\quad D_q=\mathrm{tr}\, H,\quad
 T_q=\sum_{i\ne j}\frac{|H_{ij}|}{\sin^{3/2}\theta_{ij}},
$$
where $\theta_{ij}$ is angular separation. Require $D_q>0$ and distinct, nonantipodal sites. Coincident measurements with the same mark must first be combined for the angular part. A separate diagonal remains necessary if their independent marks are distinct. No such cases were present.

Let
$$
 K_N(\theta)=\sum_{\ell<N}(2\ell+1)P_\ell(\cos\theta)
 =P'_N(\cos\theta)+P'_{N-1}(\cos\theta)
$$
for positive N, with derivatives in the argument. The second equality telescopes the [Legendre recurrence](https://dlmf.nist.gov/18.9). We use
$$
 |K_N(\theta)|\le \min\left\{N^2,\sqrt{6N}\,\sin^{-3/2}\theta\right\}.
$$
The first term follows from $|P_\ell|\le1$ and suffices when $N\sin\theta<1$. To prove the other, set $s=\sin\theta$, $u=\sqrt{s}P_\ell(\cos\theta)$ and $p=(\ell+1/2)^2+1/(4s^2)$. Here primes on u and p denote angular derivatives. The Legendre equation gives $u''+pu=0$. Thus $(u^2+u'^2/p)'=-p'u'^2/p^2$, so the maximum is at the equator. For $b_m={2m\choose m}/4^m$, the recurrence $b_m/b_{m-1}=(2m-1)/(2m)$ gives $b_m^2\le1/(2m+1)$ by induction. At the equator the maximum is $P_\ell(0)^2$ for even $\ell$ and $\ell^2P_{\ell-1}(0)^2/(\ell^2+\ell+1/2)$ for odd $\ell$. Both are at most $1/(\ell+1)$. Use $s^{3/2}P'_\ell=(\cot\theta)u/2-u'$ and Cauchy–Schwarz to obtain
$$
 s^3|P'_\ell|^2 \le
 \frac{(\ell+1/2)^2+(1+\cos^2\theta)/(4s^2)}{\ell+1}.
$$
For $Ns\ge1$ the right side is at most $3N/2$ for both $\ell=N$ and $N-1$. Summing proves the claim. See [classical inequalities](https://dlmf.nist.gov/18.14) and related [concentration bounds for spherical harmonics](https://arxiv.org/abs/1909.01670). The constant need not be optimal.

Define $Q_N=\sum_{\ell<N}(2\ell+1)(q\mu J_{A\ell}-J_{V\ell})$, using the [mark variances](act_filter_stack.md#conditional-variance). Diagonal pairs give exactly $N^2 D_q$. The off-diagonal sum has magnitude at most $\sqrt{6N}\, T_q$. For $a\le b/2$ this implies
$$
 Q_b-Q_a \ge \tfrac34 b^2 D_q-\sqrt{6b}(1+1/\sqrt2)T_q.
$$
Positivity proves the ratio is below q and also forces positive reference power. Hence it suffices to extend the finite calculation to the first integer strictly exceeding $[\sqrt6(1+1/\sqrt2)T_q/(0.75D_q)]^{2/3}$. The same argument works with $a\le c b$ for any fixed $c<1$, replacing 0.75 by $1-c^2$ and $1/\sqrt2$ by $\sqrt c$.

The [pair implementation](../src/actx/act_filter_tail.py) uses both chord lengths for stability, $\sin\theta=\|\mathbf n_i-\mathbf n_j\|\|\mathbf n_i+\mathbf n_j\|/2$. Count 90,861,940 and 109,394,236 unordered pairs respectively, doubling their contributions. The smallest sines are $6.32\times10^{-5}$ and $4.69\times10^{-5}$. For $q=1$ the [cutoffs](../results/act_filter_tail_budget.csv) are 10,469–13,785, or 10,482–13,803 with $T$ enlarged and D reduced by 0.1% each. Reference cross products on 307 sites per region check the pair sum. A separate [kernel check](../results/act_filter_tail_kernel.csv) compares derivative evaluations to direct sums near both poles and across the sphere.

## Finding the largest ratio

For any trial t form $p(n)=\sum_{\ell<n}(2\ell+1)(J_{V\ell}-t\mu J_{A\ell})$. Compute
$$
 \max_b\left[p(b)-\min_{32\le a\le\lfloor b/2\rfloor}p(a)\right].
$$
A running minimum gives linear cost per trial. For positive denominators a positive result implies an available ratio greater than t. Update t to the ratio of the maximizing interval and repeat. In exact arithmetic after the first step every positive residual strictly increases the ratio among finitely many candidates. At zero the optimum has been reached. We check against explicit summation through edge 600. [Search code](../src/actx/act_filter_tail_bands.py).

Through edge 14,336 this covers 50,936,769 intervals per comparison. The initial [high-degree bounds](../results/act_filter_tail_main.csv) at this point already give 0.896–0.988. To locate the overall maximum, take q equal to the finite maximum less 0.0005. With $T_A$ defined by replacing $|H_{ij}|$ by $|a_i a_j|$, use $T_q\le T_1+(1-q)\mu T_A$, reducing D and enlarging T by 0.1% as above. This gives the sufficient cutoffs in the table. Extending the search to 65,536 and 196,608 examines the equivalent of 1,071,711,169 and 9,657,582,529 intervals per map. The same four finite extrema remain, all strictly above the analytic remainder limits even after the unfavorable numerical comparison for that assertion.

## Two transforms and an independent high-degree check

The [pair accumulator](../src/actx/angular_moments.cpp) groups off-diagonal terms by separation angle for four fields at once. Compute Chebyshev moments of the signed pair measures on R equal subintervals of $[0,\pi]$. Diagonal terms enter exactly. A cosine transform within each cell gives weights at p Chebyshev roots reproducing the action on every polynomial of degree below p. The Legendre generating function factors as
$$
 (1-2z\cos\theta+z^2)^{-1/2}=
 (1-ze^{i\theta})^{-1/2}(1-ze^{-i\theta})^{-1/2}.
$$
Comparing coefficients,
$$
 P_\ell(\cos\theta)=\sum_{j=0}^{\ell} b_j b_{\ell-j}
 \cos[(\ell-2j)\theta].
$$
The coefficients are nonnegative and sum to one at zero angle. The p-th angular derivative is bounded in magnitude by $\ell^p$. On width h the monic polynomial with the interpolation roots has maximum magnitude $2(h/4)^p$. The interpolation error is at most $2(\ell h/4)^p/p!$ per pair. Multiply by $(\sum |x_i|)^2-D_X$ to obtain an absolute variance bound in exact arithmetic.

1. [Recurrence](../src/actx/act_filter_tail_transform.py). Use 11,260 cells, 20 nodes per cell and the three-term Legendre recurrence at each node. Change the step parameter from 4 to 5.5 and order to 24. Through degree 14,335 the maximum change in units of $D_X$ is below $10^{-11}$ and the discrepancies from direct spherical harmonic sums through 1,023 are below $1.9\times10^{-11}$. [Comparisons](../results/act_filter_tail_check.csv) · [Degree sums](../results/act_filter_tail_degrees.csv).
2. [Fourier moments](../src/actx/act_filter_tail_sharp.py). For each relative node position $\xi$ the nodes lie at $(j+\xi)\pi/R$. Zero pad the R cell weights to length $2R$. Multiply the Fourier coefficient of index k by $\exp(-i\pi k\xi/R)$, take the real part and sum over nodes. The identity above gives the [Legendre sums](../src/actx/pair_fourier.cpp) by a triangular multiply. Use 18 nodes with R equal to the degree count, then 22 with five-sixths as many cells, rounded up. This last multiply has quadratic work but needs linear storage. For a different approach to transforming values on a grid see [Hale and Townsend](https://arxiv.org/abs/1505.00354).
3. The highest series ends at 196,607. Changing the Fourier grid and order changes any degree by less than $1.7\times10^{-13} D_X$. Agreement with the shorter recurrence is within $1.9\times10^{-11} D_X$. The interpolation allowance on the main grid is below $3.7\times10^{-14} D_X$. [Four exact angular inputs](../results/act_filter_tail_modes.csv) tested at all degrees agree with a separate Legendre recurrence to within $3\times10^{-11}$ in absolute value. The uniform $10^{-7}D_X$ test is much larger than these discrepancies. We use floating point throughout. The estimates and checks do not constitute an interval arithmetic proof.

## Alternative remainder by averaging endpoints

An intermediate check uses the monotonicity of $C_n^X=\sum_{\ell<n}(2\ell+1)J_{X\ell}$. For $b\ge B=14{,}336$ set $h=\lceil\delta b\rceil$ and average over integers $0\le j<h$, taking $C_n^X=0$ when $n<0$. Upper bound the numerator by averaging $C^V_{b+j}-C^V_{a-j}$ and lower bound the reference by averaging $C^A_{b-j}-C^A_{a+j}$. For the reference diagonal the maximum loss divided by $b^2 D_A$ is $(1+c)\delta$ with $c=1/2$. For V the increase divided by $b^2 D_V$ is at most $(1+c)\delta+\delta^2/3+\delta/(6B)$, keeping the mean square of j in case of clipping at zero.

For nonnegative consecutive endpoints $r\le n\le t$ within $[u b,v b]$, write $x=\cos\theta$. The telescoping sum
$$
 (1-x)\sum_{n=r}^t K_n =
 r P_{r-1} +\sum_{j=r}^{t-1}P_j - t P_t
$$
omits the first term at zero. The equator bound gives $|P_j|\le1/\sqrt{(j+1)\sin\theta}$. The middle sum after multiplying by $\sqrt{\sin\theta}$ is bounded by $2(\sqrt t-\sqrt r)$ by comparison to the integral. Thus the absolute averaged kernel divided by $b^2$ is bounded by
$$
 \min\left(v^2,\frac{\sqrt{6v}}{(B\sin\theta)^{3/2}},
 \frac{3\sqrt v-\sqrt u}{\delta B^{5/2}(1-x)\sqrt{\sin\theta}}\right).
$$
Sum this against absolute pair weights with 131,072 angular cells enlarged by $10^{-11}$ radians on each side. Use the least sine and $1-x$ in each, the respective endpoint ranges $[1-\delta,1],[0,c+\delta]$ for A and $[1,1+\delta],[0,c]$ for V. Add 0.1% to the off-diagonal terms and renormalize the fractional errors by $1-c^2$. The best of the [tested widths](../results/act_filter_tail_smoothing.csv) gives [ceilings](../results/act_filter_tail_smooth.csv) of 0.88360, 0.84171, 0.94001 and 0.86389 in table order. Coarsening by four cells always weakens these bounds. This [check](../src/actx/act_filter_tail_smooth.py) is independent of the longest transform and unnecessary for the final tighter comparison.

## Reproduction

Use the [Z122 coefficients and native arrays](act_filter_robust.md#reproduction) and [live host protection](../research/storage.md). The local compiler only builds the two project C++ libraries on demand, with OpenMP. Pair lists, intermediate mode arrays and polynomial quadratures stay in memory. Run the stages as one bounded batch.

~~~bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh \
    act_filter_stack_kernel act_filter_stack act_filter_stack_delete act_filter_stack_signal \
    act_filter_tail act_filter_tail_transform act_filter_tail_bands act_filter_tail_smooth \
    act_filter_tail_sharp act_filter_stack_figures
~~~

[Figure source](../src/actx/act_filter_stack_figures.py) · [Plan for the conditional comparison](../research/act_filter_stack_plan.md) · [Plan for the calibration check](../research/act_filter_stack_signal_plan.md).

All 24 results and figures reproduced byte for byte on a second run of these ten stages. All 1,613 tests passed at e9133d3.
