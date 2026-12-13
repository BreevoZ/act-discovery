# A prospective error check for regional sky comparisons

**Z24g · Mathematical details and validation · 13 December 2026**

[The calibration audit](regional_errors.md) found that a widely repeated local check in this project can flag displaced sky in almost every sign realization. Here we ask a different question. Before opening a temperature plate, how much of the risk can be predicted from the optical exposures, group count and number of coordinates? The [plan](../research/regional_floor_plan.md) follows the observed failure. The formulas below apply to the specific fixed-error sign calculation in this repository.

For a benchmark using the 16-region ACT weights and the 160 observed control definitions, **at least 81.65%** of joint null datasets must flag the original nominal 5% sign test under independent Gaussian columns and a fully enumerated reference. With cross-column correlation the estimated lower bound is **about 42.65%** with the fitted correlation template. At 511 random signs the corresponding bounds are 80.53% and 41.88% to the precision reported here. These are model-based estimates of rigorous lower bounds, rounded to the nearest displayed precision. They do not give the false alarm probability on the real ACT sky.

![Theoretical lower bounds for independent controls and family rejection with alternative regional variance models](../figures/regional_floor.png)

*Left, hypothetical independent columns on the five actual footprints, using optical weights except for the equal-weight reference on the same active cells. At right, direct 5% Bonferroni tests using Student tails and tails computed from the optical model. Whiskers are approximately 95% Monte Carlo intervals over 16,384 independent trials each. The first two groups have independent columns. Other groups have the measured correlation template. The last three deliberately violate the assumed variance model. [Vector figure](../figures/regional_floor.pdf).*

## Predictions and attempts to break them

The [computed floors](../results/regional_floor.csv) separate concentration, unequal group count and correlation. Use the 36° partition of the Z24 shifted aperture controls, with 15 or 16 active groups. The nominal family threshold is 5%. With the simple ceiling 3.873 the equal-exposure calculation on each active set gives 21.85%. Allowing the true optical exposure changes this to 69.20% for independent columns. The tighter cutoff 3.59592 takes that to 81.65%. For the correlated model the second-moment argument gives 25.65% using the order-two bound alone and 42.65% separating the quadratic component. Empirical exposure alone is enough to cause substantial distortion in this model.

For the same Z24 exposures and 18° rather than 36° regions, the independent and correlated lower bounds with the tighter cutoff fall to 11.50% and 5.80%. At 6° these are 2.07% and 1.08%. A floor below 5% leaves open any larger error. The bisection results in the table allow a reference tail between zero and .05. At a finite sample of 511 reference signs the .05 row pays a large binomial penalty. A smaller reference tail at a slightly higher cutoff yields a stronger lower bound, which is why all rows are retained.

For an independent check, [new draws](../results/regional_trials.csv) give 69.34% above the simple ceiling and 81.52% above the tighter cutoff in the independent 36° exposure model. The corresponding values for the correlated model are 60.10% and 71.47%. These experiments count datasets in a region where a fully enumerated reference would necessarily reject. Many other datasets may also reject, as [the simulations of the full algorithm](regional_errors.md) illustrate.

The integral can be used to choose marginal cutoffs if the group variance law is known. Bonferroni with these cutoffs controls a family of marginal nulls irrespective of cross-column dependence under that law. For Z24 the mean cutoff rises from 4.67 to 6.64 with the actual exposures and only from 4.65 to 4.67 with the balanced partition. The [simulation code](../src/actx/regional_trials.py) uses the same random stream across these comparisons. Within a single model the 16,384 draws are independent.

| 16-group simulation | Student Bonferroni | Exposure-model Bonferroni |
|---|---:|---:|
| Equal, independent columns | 5.04% | 5.04% |
| Survey exposures, independent columns | 34.99% | 5.02% |
| Survey exposures, correlated columns | 30.78% | 4.88% |
| Balanced exposures, correlated columns | 4.50% | 4.39% |
| Variance proportional to $d^{1/2}$ | 15.58% | 1.32% |
| Variance proportional to $d^{3/2}$ | 36.96% | 6.86% |
| Additional coherent sky | 82.94% | 30.23% |

In the last row add $d_i U$ with U one independent standard normal vector with the same cross-column correlation. This doubles variance of each summed score without changing the residual vector. The nominal correction fails badly. In the misspecified rows the columns named lower and upper in the trial table are benchmarks under the assumed variance law only. They do not bound the misspecified experiments.

The most useful application is to identify a dangerous combination of sky partition and test multiplicity before using a particular method. The model sensitivity discourages retroactively replacing sky probabilities with these integral values.

## What can be calculated from exposure alone

Let $d_i>0$ be relative exposures of G active regions with $\sum d_i=1$. Work in units of the standard deviation of the total score and suppose $Y_i=\sqrt{d_i}Z_i$ with Z independent standard normals. Write $B=\sum Y$, $u=Y-dB$ and

$$
T=\frac{B}{\sqrt{G/(G-1)}\,\|u\|}.
$$

If each galaxy contributes independent noise and the weight sum of squares tracks optical exposure, this is a plausible benchmark. It is restrictive even for independent regions. In particular, exposure in a score fit can reflect penalties as well as noise. Unequal-variance results for an [unweighted t of group means](https://www.princeton.edu/~umueller/tstat.pdf) need not apply to a pooled ratio that subtracts $d_iB$ in each group.

The numerator is standard normal and independent of u because $\mathrm{Cov}(Y,B)=d$. The covariance of u is $C=\mathrm{diag}(d)-dd^\top$. For $c>0$, set $k(\phi)=c^2G/[(G-1)\sin^2\phi]$. Conditioning on u, using [Craig's Gaussian tail representation](https://www.ece.ualberta.ca/~chintha/resources/papers/1999/803580.pdf) and integrating the Gaussian quadratic form gives

$$
p_d(c)=\Pr(|T|>c)
=\frac{2}{\pi}\int_0^{\pi/2}
\det(I+k(\phi)C)^{-1/2}\,d\phi .
$$

This special case of a [quadratic-form probability](https://academic.oup.com/biomet/article-abstract/48/3-4/419/315926) has an inexpensive determinant. Each integrand takes linear time in G. The rank-one update gives

$$
\det(I+k C)=\prod_i(1+k d_i)\sum_i\frac{d_i}{1+k d_i}
=\sum_{r=0}^{G-1}(r+1)k^r e_{r+1}(d),
$$

where $e_r$ is the elementary symmetric polynomial. With two exposure coordinates fixed in sum, every such polynomial depends on their product with a nonnegative coefficient. A transfer from a smaller to a larger coordinate reduces the product. At every positive cutoff the tail therefore **increases with concentration** in the sense of majorization. The active set must stay fixed. The equal-exposure t tail is the smallest possible tail in this model.

There is also a simple lower bound using only $N_{\rm eff}=1/\sum_i d_i^2$. Apply arithmetic–geometric mean to the $G-1$ nontrivial eigenvalues of $I+kC$, using $\mathrm{tr}(C)=1-1/N_{\rm eff}$. With $\overline F_\nu$ the survival function of Student t,

$$
p_d(c)\ \ge\
2\,\overline F_{G-1}\left(c\sqrt{\frac{G}{G-1}(1-1/N_{\rm eff})}\right)
\ \ge\ 2\,\overline F_{G-1}(c).
$$

We leave the degrees of freedom unchanged. The full eigenvalue spectrum matters beyond this bound. The same single-column probabilities hold if the vector Z has a uniform direction and any almost surely positive radial scale, since T is homogeneous. The dependence analysis below makes additional joint Gaussian assumptions.

## How high can the fixed reference go?

The observed statistic is compared with a distribution of $|\epsilon^\top u|/\{\sqrt{G/(G-1)}\|u\|\}$, for a vector of independent fair signs. Its deterministic ceiling is $\sqrt{G-1}$. For a family with M independent columns, at the largest such ceiling c the probability of **at least one observation above it** is $1-\prod_j[1-p_{d_j}(c)]$. All such cases necessarily trigger the old nominal 5% test given enough draws. This is a lower bound on false rejections.

To tighten it, seek a smaller c for which the **reference** still has at most 5% mass above c, for any measured vectors. Normalize each residual vector to unit norm. Take $x=c\sqrt{G/(G-1)}$. We implemented three elementary bounds for the probability that a fair sign sum S with unit coefficient norm exceeds x in absolute value. [Rademacher tail inequalities](https://doi.org/10.1214/EJP.v17-2026) give background. Use zero above the ceiling and otherwise take the smallest upper bound, clipped at one.

1. Since $\log\cosh(t\sqrt z)$ is concave in nonnegative z, the moment generating function is bounded by $\cosh(t/\sqrt G)^G$. Chernoff optimization with $w=x/\sqrt G$ gives $2\exp\{-G[(1+w)\log(1+w)+(1-w)\log(1-w)]/2\}$.
2. If two sign vectors lie in the positive cap, their sum has norm $2\sqrt{G-D}$ for Hamming distance D and projection greater than $2x$. Thus $D<G-x^2$. Use the conservative integer upper bound $D_0=\lfloor G-x^2\rfloor$. [Kleitman's diameter theorem](https://arxiv.org/abs/1812.05989) limits the size of this cap when $D_0=2r+b<G$ and $b\in\{0,1\}$ to $(1+b)\sum_{i=0}^r {G-b\choose i}$. Double for both signs, divide by $2^G$.
3. For $h=\max(0,x-3/x)$ bound the two-sided tail by $2\,E[(N-h)_+^3]/(x-h)^3$ for N standard normal. Indeed, for a function f with convex second derivative the average of $f(s\pm\sqrt z)$ is convex in z. Its derivative is half the average of the second derivative on that interval, nondecreasing with the interval length. Replacing each sign increment by a Gaussian with the same variance increases the expectation by Jensen's inequality on its squared magnitude. Apply this to $f(s)=(s-h)_+^3$. For stable upper evaluation, bound the normal density at $h+y$ by its log tangent $\varphi(h)\exp(a^2/2-(h+a)y)$ at $y=a$. Take $a=8/(\sqrt{h^2+16}+h)$, giving the bound $12\varphi(h)\exp(a^2/2)/[(h+a)^4(x-h)^3]$.

Sum the per-column minima by the union bound, giving $Q(c)$. This step allows arbitrary dependence between the reference columns. Find c by bisection for each desired reference tail. If the observed maximum is strictly larger than c, the tie-inclusive reference p is at most $Q(c)$. For B independent draws using a plus-one correction, the conditional probability of rejection at α is then at least

$$
\Pr\{\mathrm{Binomial}(B,Q(c))\le\lfloor\alpha(B+1)\rfloor-1\}.
$$

Multiply the observed exceedance probability or its lower bound by this factor. The strongest of several valid lower bounds is also valid. None of these steps claims to know the exact conditional probability of a multiplier rejection.

## Correlated control columns

Suppose the rows of Z are independent, each with standard normal margins and common cross-column correlation R. Let $I_j$ indicate $|T_j|>c$, $p_j=E I_j$, $v_j=p_j(1-p_j)$. Each centered indicator is even under a joint reversal of that column. Its multivariate Hermite expansion starts at order two. For a pair of columns, a degree-r term contracts by $R_{ij}^r$. Cauchy–Schwarz gives the [Gaussian correlation bound](https://doi.org/10.1214/19-ECP241)

$$
E[I_i I_j]\le p_i p_j + R_{ij}^2\sqrt{v_i v_j}.
$$

We can separate the second-order component explicitly. Set $H_j=E[(ZZ^\top-I)I_j]$ using the column's own white Gaussian vector Z. Then $A_{ij}=\mathrm{tr}(H_i H_j)/2$ is the second-order Gram matrix. Bounding the remaining even terms from order four gives

$$
E[I_i I_j]\le p_i p_j + R_{ij}^2 A_{ij}
+ R_{ij}^4\sqrt{(v_i-A_{ii})(v_j-A_{jj})}.
$$

To evaluate H, let $a_i=\sqrt{d_i}$ and $P=I-aa^\top$. In white coordinates the squared residual norm has matrix $P\,\mathrm{diag}(d)P$. Its null eigenvector is a, and its nonzero eigenvalues equal those of C. In this eigenbasis the event is symmetric under flipping each coordinate, so H is diagonal there. On a positive residual eigenvalue λ the diagonal entry is $2\lambda\,\partial p_d/\partial\lambda$. This follows by differentiating in the variance of the corresponding Gaussian. Insert $-k\lambda/(1+k\lambda)$ as a multiplier in the same tail integral. On the numerator direction a the entry is the negative sum of the others, because scaling the entire vector leaves the event unchanged. Rotate back to common group coordinates. Zero-exposure groups are filled with zero in H.

Let M bound $E[I_i I_j]$ entrywise with the stated expressions also capped at $\min(p_i,p_j)$, and put $M_{ii}=p_i$. For the event that any column exceeds c, Cauchy–Schwarz applied to the count yields the lower bound

$$
\max\left\{\max_j p_j,\frac{(\sum_j p_j)^2}{\sum_{ij}M_{ij}}\right\}.
$$

We use the same 160-column template estimated from raw Z24 scores as in the previous simulations, without treating it as known true sky covariance. Tests sharing an area and groups sharing foregrounds are distinct issues. This model addresses the first only.

## Implementation checks

The [numerical core](../src/actx/regional_floor.py) uses Gauss–Legendre integration, a rank-one determinant formula and an independent spectral calculation. The [tests](../tests/test_regional_floor.py) compare the balanced case to Student probabilities, move weight between unequal areas, verify H by finite directional variance perturbations and bound pair exceedances in Gaussian draws. They also enumerate signs on small arbitrary vectors and check the reference inequalities. Computed probabilities use floating-point quadrature. The analytic inequalities hold in exact arithmetic. We have no interval-arithmetic certificate for numerical error.

See the [guarded instructions](../research/storage.md) to reproduce this stage from the survey summaries.
