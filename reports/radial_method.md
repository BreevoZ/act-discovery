# How a distance statistic responds to a thin ring

**Z27a · Conditional moments · 13 December 2026**

The [Z26 distance shape](slice_shape.md) asks whether neighbors at fixed average projected area are concentrated around this average or spread out. If the same neighbors also enter a radial profile, the statistic itself gives the profile structure. This note gives the response in a finite count model. It is useful for diagnosing a [failed ACT displacement control](cylinder_shape.md). It does not assume that a separate cluster catalog is a random subset of the galaxy positions.

## The experiment on a slice

Take n independent draws $x_i$ on $[0,1]$ with a common unknown exponential tilt for this center. Condition on their sum s. Use area fraction $x=u$ for projected radii and let

$$
A=\sum_i x_i(1-x_i),\qquad
U=\frac{\bar A_s-A}{\sigma_s},\qquad \bar A_s=E[A\mid s],\qquad
\sigma_s^2=\mathrm{Var}(A\mid s).
$$

This is exactly the earlier U because the sum of squared deviations at fixed s equals $s-s^2/n-A$. Let $N_q$ count entries above q. For $N_{[a,b)}$ take the difference of tails. We want **both** the expected count and its covariance with U. Since U has conditional variance one, this covariance is also the conditional least-squares slope.

Write $f_k$ for the sum density of k uniform variates. In this note $F_j$ is the jth primitive from zero of $f_{n-1}$ (the remaining n−1 entries). Set the first coordinate to x and the residual sum to $t=s-x$. The uniform slice gives a first-coordinate density $f_{n-1}(t)/f_n(s)$. Consequently

$$
E[N_q\mid s]=n\,\frac{F_1(s-q)-F_1(s-1)}{f_n(s)} .
$$

The contribution from the other coordinates to the unnormalized expected A at fixed t is $(n-1-2t)F_1(t)+2F_2(t)$ by [the earlier identity](slice_shape.md). Write $P(t)=\bar A_s-(s-t)(1-s+t)$. The integral for the cross moment has integrand

$$
P(t)f_{n-1}(t)-(n-1-2t)F_1(t)-2F_2(t).
$$

Its primitive is short because $P'(t)+n-1-2t=n-2s$ is constant. Thus

$$
B(t)=P(t)F_1(t)-(n-2s)F_2(t)-2F_3(t),\qquad
E[U N_q\mid s]=\frac{n[B(s-q)-B(s-1)]}{f_n(s)\sigma_s}.
$$

The sign is for increasing dispersion. The integral must vanish at q = 0 since n is fixed. In [the implementation](../src/actx/slice_response.cpp) this identity provides $\bar A_s$ from the primitive differences at the two endpoints. For $s>n/2$ reflect the list and subtract the reflected count from n, reversing the sign of its covariance. Evaluate the primitives with the nonnegative recurrence, using extended precision.

## The elementary limit and exact constraints

If $0<s\le1$, the upper bounds on coordinates are inactive. For $q<s$ put $r=q/s$. The probability that the first coordinate exceeds q is $p=(1-r)^{n-1}$. Given that event the list is $q e_1+(s-q)Y$ for Y uniform on the unit simplex. Subtracting the unconditional second moment and dividing by the conditional standard deviation gives

$$
E[U N_q\mid s]=\tfrac12\sqrt{(n-1)(n+2)(n+3)}\,p\,r\{(n+2)r-2\}.
$$

For $q\ge s$ both moments are zero. This limit avoids small densities. Even a single threshold can give opposite signs depending on its location.

Integrating $N_q$ from zero to one recovers s. Weighting by $2q$ recovers $\sum_i x_i^2$. If $K(q)=E[U N_q\mid s]$, then

$$
K(0)=K(1)=0,\qquad
\int_0^1 K(q)\,dq=0,\qquad
\int_0^1 2qK(q)\,dq=\sigma_s.
$$

These facts constrain the entire response. They do not impose the precise sign of any single finite annulus for all s. A different, simpler constraint applies to the empirical regressions with exact count controls. On dividing the ten bins into six middle and four edge bins, the mean slopes M and E across the respective bins obey $6M+4E=0$ for the original neighbors. The middle-minus-edge slope is therefore exactly $2.5M$. Treating these as independent optical discoveries would be circular.

## Numerical challenges

The [registered calculation](../research/radial_response_plan.md) and [tests](../tests/test_slice_response.py) check tails, reflection, sums, quadrature of the moment constraints, knots and large n. An independent [rational implementation](../src/actx/slice_response.py) translates the first coordinate by q before imposing upper bounds by inclusion and exclusion. A violation in that coordinate changes its translation to one. With j other violations and first translation a, let $r=s-a-j$ and weight each positive residual sum by $(-1)^{j+e}{n-1\choose j}r^{n-1}$, where e records a first-coordinate violation. The expected sum of squares on that translated simplex is $a^2+j+2r(a+j)/n+2r^2/(n+1)$. Normalize only after signed summation.

In [1,153 comparisons](../results/slice_response_exact.csv) up to n = 512, maximum absolute discrepancies were $7.11\times 10^{-15}$ for the count and $1.39\times10^{-13}$ for its covariance. Among [300 simulation checks](../results/slice_response_monte.csv) with 131,072 draws on each of 15 slices, four cells were constant. Three other checks exceeded three estimated Monte Carlo standard errors. We kept those results and ran a [separate sampler and integral](../src/actx/slice_response_repeat.py). For the repeat, accept n−2 uniforms according to the length of the remaining two-coordinate section and draw uniformly along it. A further check integrates the conditional single-coordinate distribution using library splines and exact moments of the remaining list.

| n, s | Bin | Quantity | First deviation | Fresh deviation |
|---|---|---|---:|---:|
| 4, 2.625 | 0–.1 | Count | −3.39 | −1.58 |
| 4, 2.625 | 0–.1 | Covariance | −3.08 | −1.61 |
| 12, 6 | .2–.3 | Count | +.94 | +2.43 |
| 12, 6 | .2–.3 | Covariance | +3.64 | −.31 |

Deviations in each experiment's own Monte Carlo standard errors. [Fresh experiment](../results/slice_response_repeat.csv) with 2,097,152 draws per implicated slice. Because the slices were chosen for initial deviations, retain the first results and avoid interpreting the repeat as an unconditional tail test.

For actual spectra the ideal model fails quantitatively. It is still useful as a geometric benchmark. The [measurements and rotated controls](radial_response.md) use geographic contributions, without treating the entries of a list or positions with neighbors in common as independent experiments.
