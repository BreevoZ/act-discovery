# Dispersion on a bounded slice and pairing at fixed margins

**Z26a,g · Methods and checks · 13 December 2026**

[The sky study](cylinder_shape.md) asks about the shape of the neighborhood of a spectroscopic galaxy, after accounting for the number of neighbors and how far they are from the center. This note derives the finite-count reference scores, documents numerical accuracy and gives counterexamples to their interpretation. Conditional inference for a [truncated exponential family](https://scholarsmine.mst.edu/math_stat_facwork/1501/), [uniform-sum distributions](https://onlinelibrary.wiley.com/doi/10.1155/2017/3571419) and random permutation statistics provide important antecedents. The application and computational implementation are the focus. We make no claim of priority for the formulas.

## Three questions

For each of n neighbors in an annular cylinder, let u be projected **area fraction** and v the absolute **redshift-space distance fraction**, both between zero and one. A reference ensemble draws pairs independently from a density proportional to $\exp(\alpha u+\beta v)$, with different unknown slopes allowed for every center. Given n and each marginal sum, the exponential factor is constant. The two coordinate lists are independent uniform points on their respective hyperplane slices. For each list define

$$
D=\sum_{i=1}^n (x_i-\bar x)^2,\qquad
Z(x)=\frac{D-\mathbb E(D\mid s)}{\sqrt{\mathrm{Var}(D\mid s)}},\qquad s=\sum_i x_i.
$$

Use $U=Z(u)$, $V=Z(v)$ and $J=\sqrt{n-1}\,\mathrm{corr}(u,v)$. U asks if both near and far transverse distances are overrepresented for the mean area. V does the analogous job along the line of sight after folding the redshift difference. J asks how the two lists are paired. A large J puts relatively small area with relatively small absolute redshift offset. The sign of the velocity difference never appears in these three variables.

![Three constructed neighborhoods with the same two means and eight neighbors](../figures/slice_examples.png)

Each panel has both means exactly 0.5. The small ticks mark the lists. The second panel increases spread along u only. The third changes pairing at fixed lists. [Vector figure](../figures/slice_examples.pdf).

**Pairing.** Center each list and divide by its Euclidean norm, giving a and b. For any exchangeable random pairing π, conditional on the lists, $\mathbb E[b_{\pi(i)}^2]=1/n$ and $\mathbb E[b_{\pi(i)}b_{\pi(j)}]=-1/[n(n-1)]$ for distinct indices. Expanding the square of $\sum_i a_i b_{\pi(i)}$ gives variance $1/(n-1)$. Hence J has conditional mean zero and variance one. It is orthogonal to every function of the two unordered lists that has finite variance. Under the product reference U and V are also uncorrelated. These results concern an ensemble conditional on the sums. They alone say nothing about joint Gaussianity or the independence of two galaxy centers that share neighbors.

## Exact conditional moments

Let $f=f_n$ be the density of the sum of n independent uniforms on the unit interval. Write $F_1$ for its integral from zero, then $F_k$ for the integral of $F_{k-1}$ from zero. Suppress conditioning on s, set $d=n-2s$, and define

$$
A=\sum_i x_i(1-x_i),\qquad C=\sum_i x_i(1-x_i)(1-2x_i).
$$

The following identity follows by integrating the divergence of the vector with components $x_i(1-x_i)h(x)$ against the delta function of $s-\sum_i x_i$. Boundary flux is zero on each face of the cube. The derivative hitting the delta function yields the derivative in s.

$$
\frac{d}{ds}\{f\mathbb E[Ah]\}
=d f\mathbb E[h]+f\mathbb E\!\left[\sum_i x_i(1-x_i)\partial_i h\right].
$$

For $h=1$ the right side is $d f$. Applying the same integration directly to the vector with components $x_i(1-x_i)(1-2x_i)$ gives $(f\mathbb E C)'=nf-6f\mathbb E A$. For $h=A$ we get $(f\mathbb E A^2)'=d f\mathbb E A+f\mathbb E C$. Integrating from zero gives

$$
\begin{aligned}
f\mathbb E A &= d F_1+2F_2,\\
f\mathbb E C &= nF_1-6(dF_2+4F_3),\\
f\mathbb E A^2 &= (d^2+n)F_2-24F_4 .
\end{aligned}
$$

Now $D=s-s^2/n-A$. Its variance equals that of A. Reflection $x\mapsto1-x$ preserves D, so evaluate on $0<s\le n/2$. For $s\le1$ the simplex has no active upper bounds. Uniform Dirichlet moments yield

$$
\mathbb E D=\frac{s^2(n-1)}{n(n+1)},\qquad
\mathrm{Var}(D)=\frac{4(n-1)s^4}{(n+1)^2(n+2)(n+3)} .
$$

The software accepts $2\le n\le512$ and nondegenerate interior sums. The sky analysis requires at least three neighbors and positive spread in both lists.

## Avoiding cancellation

A direct alternating sum over cube violations can lose precision. A nonnegative expression for the primitives is

$$
F_k(s)=\sum_{j=0}^{\lfloor s\rfloor}{j+k-1\choose k-1}\,f_{n+k}(s-j).
$$

Indeed, taking k primitives convolves with k positive half-line indicators. Divide every half-line into translates of the unit interval, then collect k-tuples of translates whose nonnegative integer offsets sum to j. Evaluate all required densities together using the uniform B-spline recurrence

$$
f_m(x)=\{x f_{m-1}(x)+(m-x) f_{m-1}(x-1)\}/(m-1)
$$

with unit-box base and zero density outside support. This requires a single short row of knots per worker. There is still subtraction in the variance. [Native code](../src/actx/slice_shape.cpp) uses long double arithmetic with [input and output guards](../src/actx/slice_shape.py).

The [separate rational calculation](../src/actx/slice_validate.py) uses inclusion and exclusion on translated simplices. At order j write $x=(s-j)P+e$, where P is uniform Dirichlet and e has j entries equal to one. Expand the first two moments of $\sum x_i^2$ before combining the signed simplex volumes. In [147 cases](../results/slice_rational.csv) through n = 512, including knots, tails and reflection, the largest relative variance discrepancy was $1.39\times10^{-12}$. [All permutations](../results/slice_permutation.csv) through n = 8 for one random pair of lists at each n verify the pairing identities.

[Null simulations](../results/slice_null.csv) use 65,536 independent lists at each combination of n in {3,5,10,24,60} with uniform, fixed tilt, randomly varying tilt or fixed near-middle sums. The largest absolute mean over 60 reported components was 2.43 Monte Carlo standard errors. Neither the area score nor the radial score should be converted to a normal p-value for an individual galaxy. At n = 3 even the maximum possible |J| is only $\sqrt2$.

## Specific ways the model fails

The [mock protocol](../research/cylinder_failure_plan.md) and [implementation](../src/actx/slice_falsification.py) use 96 independent areas with 2,048 mock centers each. The response consists of known optical and area nuisance terms plus Gaussian noise. We also add a hidden binary attribute D₀, a standardized core count or a fixed linear combination $0.21U-0.13V-0.07J$. Differencing the injection from its own noisy baseline recovers all three slopes within $10^{-9}$ in each area. Joint control exactly absorbs the direct core term. The [optical table](../results/slice_design.csv) and [response table](../results/slice_falsification.csv) retain every component.

| Draw mechanism | U slope | V slope | J slope |
|---|---:|---:|---:|
| Separate exponential tilts depending on D₀ | +.0005 | −.0042 | +.0014 |
| Change spread in area only | +.4081 | −.0006 | +.0012 |
| Remove intermediate areas in one group | +.4288 | +.0006 | −.0032 |
| Couple uniform marginal quantiles | +.0037 | −.0046 | +.3874 |
| Field plus concentrated population | +.1262 | −.2355 | −.1015 |

Slopes for a response containing D₀ after joint controls and adjustment for the other two shape variables. Standard errors range from roughly .002 to .003. If the response instead contains **only the core count** in addition to baseline, changing area spread yields +.2023 ± .0022 on U with the main controls and +.0011 ± .0017 after joint adjustment. Yet changing the selection of angular separations alone can produce a large U response to a correlated contaminant even with the joint controls.

The final row mixes a uniform background with a population having u equal to the fourth power of a uniform draw, and v the absolute value of a Gaussian truncated at one. For D₀ = +1 the mixing fraction and radial scale are .55 and .45. For D₀ = −1 they are .25 and .10. This simple change reproduces the signs associated with ACT clusters. In fact mean J remains **positive** in both groups (+.395 and +.702). A negative partial association with J need not imply intrinsically negative pairings. The toy distributions were proposed after seeing the catalog signs. They contain no calibrated relation between mass, velocity and gas.

[Independent noise calibration](../results/slice_calibration.csv) draws 2,048 fresh Gaussian responses for each realized mock design and model via the exact regional residual Gram matrices. Individual 5% rejection fractions range from 4.05% to 5.76%. The family rejection fractions for Holm over U, V and J range from 4.25% to 5.42%. These narrow checks omit skewed cluster counts, correlated sky, overlapping cylinders, systematic errors, the many preceding analyses and uncertainty about the statistical model. See [geographic uncertainty](regional_errors.md) and [the actual measurements](cylinder_shape.md).
