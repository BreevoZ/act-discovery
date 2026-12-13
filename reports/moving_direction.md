# Testing a moving radius against a single radial shape

**Z28 · Directional comparisons and failure of their error models · 13 December 2026**

A positive mean preference for the same optical and measurement radius can arise from varying the amplitude of a fixed profile. [The microwave analysis](moving_radius.md) gives a three by three matrix B, with rows for the radius defining spectroscopic spread and columns for the radius of an image filter. We want to reject all matrices of the form
$$
 B_{ij}=l_i+r_j+u_i w_j .
$$
This null refers to the expected **aggregate** cross moment. There can be non-separable structure for many reasons, including heterogeneity of the sample. A single test cannot identify the physical mechanism.

## Why all directions?

Let Q have orthonormal columns $(1,-1,0)^T/\sqrt2$ and $(1,1,-2)^T/\sqrt6$. For $D=Q^TBQ$, the mean excess in same-radius pairs is $\mathrm{tr}(D)/2$. With $B=u u^T$ this is positive for any nonconstant u, so the mean alone does not answer our question. Every member of the null gives D of rank at most one. There is then a nonzero direction v with $Dv=0$. A **sufficient** condition for excluding the family is that $v^TDv$ is positive for all unit v. Only the symmetric part matters. An invertible D may fail this condition, for example if opposite directions of change appear in its eigenmodes. We make no exhaustive claim about nonseparability based on a failure to reject.

This gives an [intersection–union test](https://www.public.asu.edu/~rlberge1/papers/statsci96.pdf). For any null parameter there is some fixed direction with zero mean. Rejection requires rejection for that direction, even though it is unknown. If a one-sided probability is valid for each fixed direction under its null, the supremum over directions is conservative for the union null, independent of their correlations. This argument does **not** license quoting the most significant direction. It requires a valid reference for each true null direction.

### Studentized direction search

The [primary protocol](../research/moving_radius_plan.md) uses the same regional t approximation as [Z26](cylinder_shape.md). Write $U_g=(S_g-N_g B)/N$ for an area influence. In either chart $v=(1,x)$ or $(x,1)$ with $-1\le x\le1$ form
$$
n(x)=v^TDv,\qquad
p(x)=\frac{G}{G-1}\sum_g(v^TQ^TU_gQv)^2.
$$
The t ratio $n/\sqrt p$ is invariant to rescaling v. It has quadratic numerator and quartic squared denominator. Check the denominator minimum in each chart. Evaluate endpoints, origin and real roots of $2n'p-np'=0$. Its fifth-degree term cancels. Use the smallest signed t, setting p-value to one if uncertainty is indeterminate anywhere. [Implementation](../src/actx/radius_alignment.py) and [independent numerical checks](../tests/test_radius_alignment.py). This is a search over contrast coefficients between the three radii. It has no angular direction on the sky.

For the primary local edge filter the eigenvalues of the symmetric part, in billionths of y, are (1.537, 2.615) in ordinary LRG, (1.741, 2.964) in CIB-deprojected LRG, (1.138, 2.261) and (1.511, 2.417) in CMASS. All leave-one-area minima remain positive, but uncertainty is large. Minimum directional t values are 2.813, 2.711, 1.142 and 1.357. The adjusted directional p values are .0162, .0162, .177 and .177. In the [alignment table](../results/moving_alignment.csv), all-direction values and errors refer to the most adverse t direction, while low and high are extrema of the smaller eigenvalue on deletion. The residual scores and controls use the original normalizations. Small eigenvalues are descriptive and can be biased by noise.

## A sign test on a circle

As an [additional diagnostic](../research/moving_direction_plan.md), use the **uncentered** contributions $S_g$. Put $v=(\cos t,\sin t)$, $D_g=Q^TS_g Q$, and
$$
X_g(t)=v^TD_gv=a_g+b_g\cos(2t)+c_g\sin(2t),
$$
where $a_g$ is half the trace, $b_g$ half the diagonal difference and $c_g$ the average of the off-diagonals. For a sign arrangement, let J be the indices with negative signs. Its sum is at least as large as the observed sum precisely when
$$
 -\sum_{g\in J}X_g(t)\ge0.
$$
For fixed t this ranking is unchanged by a common positive denominator such as the root sum of squares of the original group totals. The inequality is $a+b\cos(2t)+c\sin(2t)\ge0$ for three constants. It defines the full circle, the empty set or a closed arc centered at $\mathrm{atan2}(c,b)$ with half-width $\arccos(-a/\sqrt{b^2+c^2})$. A tangent point can count. Work in the doubled angle and count intervals crossing the seam. Sweep sorted starts and ends, adding starts before removing coincident ends. Maximum simultaneous coverage divided by the number of arrangements is the exact supremum for those draws, up to floating-point margins. Complexity after sign sums is $O(M\log M)$ for M arrangements.

Use the [identity with uniform independent random transformations](https://arxiv.org/abs/1411.7565), 65,535 draws plus identity, or all signs for at most 16 areas. [Implementation](../src/actx/radius_sign.py), [tests](../tests/test_radius_sign.py) and [sky application](../src/actx/moving_sign.py). Reuse draws for every direction, map and filter in one grouping. A 257-angle grid missed the supremum by up to .0004883. Removing both floating-point margins left the global counts unchanged on these data. A p-value of 1/65,536 is a resolution limit.

![Edge associations and sign probabilities across all zero-sum contrast directions](../figures/moving_direction.png)

[PDF](../figures/moving_direction.pdf). Pointwise mean ± one regional standard error and one-sided sign probability at one-degree intervals from [the circle table](../results/moving_circle.csv). Dots in the lower panels indicate the maxima from the continuous sweep. Dashed line at .05 before family adjustment. The endpoints represent the same quadratic contrast.

For the local edge the [sign probabilities](../results/moving_sign.csv) for all directions after Holm are .0184 for both LRG maps and .178 for both CMASS maps. Both LRG comparisons pass at five percent in 8/9 partitions and reach .0560 in the remaining one. The CMASS mean comparison passes in 7/9, reaching .0723, while LRG passes in all nine. Mean and all-directions matched ACT count comparisons pass in all nine divisions in both samples. These are sensitivity checks on the same measurements.

**Assumptions.** A rank-one aggregate only ensures that a null direction exists. Sign validity at that direction requires invariance to the individual regional signs. A sufficient model is independent symmetric contributions around zero. For a nonpositive shift in *each* group, every exceedance inequality is only easier to satisfy than under centered symmetric noise, so this extension is conservative. Arbitrary means of mixed signs averaging to zero do not enjoy that guarantee. The [previous regional work](regional_errors.md) also shows how null distributions can be distorted. The t argument uses a different approximation. Agreement cannot ensure that either applies.

## Falsification with real weights and artificial sky signals

[Simulation](../src/actx/moving_sign_sim.py), [measurements](../results/moving_sign_sim.csv). Use center shares $w_g=N_g/N$ from each survey at the three unshifted groupings of 6°, 18° and 36°. Generate symmetric two-by-two group matrices with independent mean-zero Gaussian errors of variance $w_g$ on the diagonal and $w_g/2$ off it, except as specified below. For each case, use 2,048 independent trials with 1,024 sign arrangements including identity per simulated sky. A nominal pointwise five-percent test here has no family adjustment. At five percent its binomial Monte Carlo error is about .48 percentage points.

![All-directions rejection rates on six artificial sky models](../figures/moving_calibration.png)

[PDF](../figures/moving_calibration.pdf). Vertical scales differ. Bars use one Monte Carlo error. The dashed reference applies to the first four models.

* At zero mean the sign test rejects in at most .15% of trials across either survey and all groupings. The union is highly conservative there. With mean $\mathrm{diag}(20w_g,0)$ the sign rate is 3.17–5.27% and the t rate 3.17–6.84%.
* Pair successive group indices and give the second diagonal error correlation .6 within each pair while keeping the same one-dimensional margins. The sign rate becomes 7.42–9.96% and t reaches 11.77%. This is a constructed correlation model for neighboring indices, without a fitted physical correlation scale.
* Replace that second error with $\sqrt{w_g}(.03-H_g)/\sqrt{.03\cdot .97}$ for independent Bernoulli(.03) events. Its expectation is exactly zero. Both methods reject too often, from about 12% to 68% depending on grouping. Most small surveys miss all rare negative events. No empirical calibration for this sky is claimed.
* For the final two cases the aggregate mean is $4I$. One assigns each area expectation $4w_g I$. The other alternates single-coordinate responses between groups and distributes each total of four in proportion to the weights on its half. At native grouping both have sign power near 95%. Thus different local rank-one models can produce an apparently strong rejection of a single common shape. This is a valid rejection of the aggregate model with no guarantee of multiple physical components within any group.

The algebra of the search is exact in ideal arithmetic. The statistical model is the limiting assumption. These checks are exploratory in view of the prior ACT and optical results.
