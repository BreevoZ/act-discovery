# How far past the peak can a noise correction go?

14 December 2026 · Z114 · [Noise and fit plan](../research/racs_gaussian_errors_plan.md) f01cb70 · [Unrestricted spectrum extension](../research/racs_gaussian_envelope_plan.md) bdc6457

**For an elliptical Gaussian source with freely fitted shape, a Gaussian noise covariance limits the variance-minimizing weight of the log peak to 1.10355. A stationary spectrum concentrated on a ring permits much larger weights.** We derive sharp joint limits on this weight and the scatter of the fitted flux ratio for *all* stationary power spectra in the continuum model. The limits give a way to test a noise-only explanation when both quantities are known. They also expose the risk of interpreting fitted weights from coarsely sampled images.

[Radio peak weighting in ACT forecasts](racs_peak_bands.md) motivated this work. The forecast uses a different objective and a selected population. The number 1.86 from that experiment is useful for scale. It is **not** a measurement of the minimum-variance flux weight. This study establishes an analytical result and tests it on synthetic images.

![Gaussian covariance limit and its sampling failures, feasible covariance region, ceiling and full image refits](../figures/racs_gaussian.png)

[PDF](../figures/racs_gaussian.pdf) · [Sampling audit](../results/racs_gaussian_sampling.csv) · [Discrete optimization](../results/racs_gaussian_hull.csv) · [Normalized ceilings](../results/racs_gaussian_ceiling.csv) · [Simulations](../results/racs_gaussian_refits.csv). In a, b is a squared angular scale ratio. In b and c, errors are multiplied by true peak signal to noise. In d, compare the fitted weight to its linear approximation using the *same noise draws* at each signal level. A first iteration failure is included after recovery.

## Set-up

[Condon (1997)](https://adsabs.harvard.edu/pdf/1997PASP..109..166C) treats Gaussian source fits. [Refregier & Brown (1998)](https://arxiv.org/abs/astro-ph/9803279) derive general correlated-noise propagation for shape parameters. [Hancock et al.](https://arxiv.org/abs/1801.05548) discuss correlated noise in source finding. Our specific question is what pairs of log-ratio variance and optimal weight are attainable when the noise spectrum is unknown. The following derivation specializes the linear covariance calculation and optimizes over spectra. We make no claim of priority.

Take an isolated image with model $A\exp[-x^T S^{-1}x/2]$ for positive definite two-dimensional shape matrix S, plus additive mean-zero stationary noise of pixel RMS σ. Center coordinates on the true source. Fit the amplitude, center and all three independent shape parameters by ordinary unweighted least squares. Use the infinite, well sampled limit, known zero background and the leading term in $\sigma/A$. No flux threshold, constrained deconvolution, masking or centroid prior enters.

Denote the errors in log peak and log integrated flux, **both multiplied by $A/\sigma$**, by P and T. A fixed beam area drops out. Define $R=T-P$, $v={\rm Var}(R)$ and $h={\rm Cov}(P,R)$. The normalized error of the weighted log measurement is $P+(1-\lambda)R$. For $v>0$ its variance is

$$
{\rm Var}(P)-h^2/v+v(\lambda-\lambda_*)^2,\qquad
\lambda_*=1+h/v.
$$

If $v=0$ all weights give the same error. For an unresolved source the two numerical fluxes can estimate the same quantity in appropriate beam units. For a resolved object the noiseless values differ. Combining them without a size correction changes the estimand. Minimizing variance does not remove this bias.

## Linear filters

Whiten the coordinate by S, writing $z=S^{-1/2}x$ and $u=|z|^2/2$. The two radial derivatives of the normalized model are $e^{-u}(1,u)$ for log peak and log Gaussian area. Odd centroid derivatives and the two quadrupoles are orthogonal to this pair under ordinary least squares. This concerns the normal matrix and holds even for anisotropic noise. The reduced normal matrix is

$$
\pi\begin{pmatrix}1&1/2\\1/2&1/2\end{pmatrix}.
$$

Multiplication by its inverse gives the two spatial influence kernels for P and T,

$$
{2\over\pi} e^{-u}(1-u), \qquad {2\over\pi}e^{-u}u.
$$

Apply them to the noise divided by σ in whitened coordinates. In angular Fourier convention $\exp(i k^T x)$ put $q=k^T S k$. The real responses are

$$
p(q)=2q e^{-q/2},\qquad t(q)=(4-2q)e^{-q/2}.
$$

For example the response of the peak to a constant offset is zero and that of the total is four. Fitting the background would change the calculation on a finite patch. With known position and shape, the ordinary amplitude response is the arithmetic mean $(p+t)/2=2e^{-q/2}$. In a general stationary field the normalized covariance matrix of (P,T) is the average of $(p,t)^T(p,t)$ over the power spectrum divided by total power. Gaussian noise amplitudes are unnecessary for this second-moment statement.

## Gaussian covariance

Suppose the noise correlation is $\exp[-x^T C^{-1}x/2]$. Let $b_i$ be the two eigenvalues of $S^{-1/2} C S^{-1/2}$, $a_i=1/(b_i+2)$, $m=(a_1+a_2)/2$ and $u_2=(a_1^2+a_2^2)/2$. In the eigenbasis the Fourier coordinates have Gaussian power density with independent variances $1/b_i$. The common factor $e^{-q}$ in products of responses tilts this density to variances $a_i$ with total mass $D=\sqrt{\prod_i b_i/(b_i+2)}$. The tilted mean and variance of q are $2m$ and $4u_2$. Hence

$$
{\rm Cov}(P,T)_{\rm matrix}=16D
\begin{pmatrix}
m^2+u_2 & m(1-m)-u_2\\
m(1-m)-u_2 &(1-m)^2+u_2
\end{pmatrix}.
$$

Take $x=1-2m$ between 0 and 1. Because $u_2\ge m^2$,

$$
\frac12\le\lambda_*=\frac12+\frac{x}{2(x^2+4u_2)}
\le\frac12+\frac{x}{2[x^2+(1-x)^2]}
\le\frac{3+\sqrt 2}{4}=1.10355339\ldots
$$

The last maximum occurs at $x=1/\sqrt2$. For $C=bS$, the weight is $(b^2+b+2)/(b^2+4)$, giving 0.8 at b = 1, 1 at b = 2 and the maximum at $b=2+\sqrt8$. For a nonnegative sum of such covariances, possibly with different orientations and scales, both v and h add with the component powers. The optimal λ is an average of component weights with mass proportional to power times v. The same bound holds. [Proportional case](../results/racs_gaussian_proportional.csv) · [1,024 anisotropic mixtures](../results/racs_gaussian_mixtures.csv)

## All stationary spectra

A Gaussian random field can have a non-Gaussian covariance shape. Concentrate all power at fixed q. For $q\ne1$ the ratio has nonzero response, and $\lambda_*=(1-q/2)/(1-q)$ makes the linear error vanish. At $q=0.63$ this gives **1.85135**. With 10% of power instead placed in the b = 1 covariance the optimum drops to 1.61996 and the minimum normalized variance becomes 0.36209. Exactly at q = 1 the responses agree and λ is unidentified. Approaching that point can give huge weights with poor numerical conditioning. This is a counterexample to a universal bound on λ alone. [Mode and mixture sweep](../results/racs_gaussian_modes.csv)

**A sharp joint bound survives.** Set $s=1-q\le1$. A spectrum gives a convex combination of pairs

$$
v(s)=16s^2 e^{s-1},\qquad h(s)=8s(1-s)e^{s-1}.
$$

For a nonconstant mixture this follows by integrating the power in Fourier lines. Conversely a pair of conjugate modes, or an angular distribution at a fixed q, realizes each point. Mixtures of independent fields realize their convex hull. A random constant component is allowed at q = 0. Excluding that component gives the same limiting bound using arbitrarily small q.

* The maximum v is 16. The branch $0\le s\le1$ spans [0,16] and has nonnegative h. It bounds all the negative s points from above. On a regular branch the slope $h'/v'=(1-s-s^2)/[2s(s+2)]$ has negative derivative in s since the numerator of that derivative after clearing positive factors is $-(s^2+2s+2)$. Thus the positive branch is concave as a function of v and gives the exact upper boundary.
* For $-2\le s<0$, v decreases with s and the curve is convex in v. The points with $s<-2$ have larger h at the same v since $h/v=(1/s-1)/2$. The lower boundary follows the convex branch from zero to the unique tangent toward (16,0), then follows that chord. Indeed the tangent value at 16 increases strictly along the convex branch as v increases, from negative infinity to positive infinity. The contact equation is $1-s-s^2+s^2e^{s-1}=0$, giving $s=-1.701784$, $(v,h)=(3.108558,-2.467602)$. The lower curve and chord are feasible and lie below all single modes.
* At $v>0$ divide the two boundaries by v and add one for the attainable range of $\lambda_*$. On the upper branch $\lambda_*=(1+1/s)/2$. Hence for **any** optimal weight $w\ge1$,

$$
v\le 16(2w-1)^{-2}\exp[(2w-1)^{-1}-1].
$$

At 1.85938, the normalized RMS $\sqrt v$ cannot exceed 1.07254. In log units at true peak signal to noise 100 this is 0.01073. This ceiling concerns noise in a **single fitted ratio**. Scatter among different objects includes physical extent, gradients, source extraction, observation conditions and selection. It cannot be inserted here without modeling those effects.

## Trying to break the derivation

1. **Independent transforms.** For 20 combinations of source shape, rotation and noise kernel, integrate the Fourier response numerically with 128 angular and 48 radial nodes. The largest absolute covariance discrepancy is $5.14\times10^{-13}$ or less. Separately invert the full six-parameter pixel normal matrix and apply the finite lag covariance by nonperiodic convolution. At 111 pixels per side with spacing 0.25, the worst absolute error in an entry is $3.38\times10^{-14}$ or less. [Cases](../results/racs_gaussian_sampling.csv)
2. **Finite images.** With 13 pixels at spacing 1.6, three of 20 cases exceed the Gaussian covariance upper bound, and 17 fall outside even the general stationary continuum region. For example a circular source with image SD 1 and $b=2+\sqrt8$ gives 1.367. With a truncated window of 17 pixels at spacing 0.375, seven exceed the Gaussian covariance bound and all remain inside the broader region. The fine grids have no such violations at absolute tolerance $10^{-9}$. [Failures](../results/racs_gaussian_violations.csv)
3. **Optimization over power.** Use 65,537 q values on [0,4] and compute the convex hull of the pairs from the two Fourier responses. At 169 fixed v values the greatest difference from the continuous lower and upper boundaries is below $9.8\times10^{-7}$. In 16,384 further spectra combining eight independently weighted modes, all pairs lie inside. Very near q = 1 computing v by subtraction of variances and covariances loses up to $3.7\times10^{-5}$ in relative accuracy in these trials. Use the squared difference of the responses. [Hull](../results/racs_gaussian_hull.csv) · [Spectra](../results/racs_gaussian_spectra.csv)
4. **Nonlinear image fits.** Generate 4,096 independent noise realizations per case with deterministic seeds. Use the same draws for linear propagation and unconstrained six-parameter fits at each true signal to noise. Take 43 × 43 cutouts, a subpixel offset (0.25, −0.37) and source SD 3 pixels, or 3.5 and 2.2 for the rotated example. For Gaussian covariances draw stationary Gaussian fields on an 88 × 88 Fourier grid, normalized to unit expected pixel variance, and crop. For the ring sum 16 pairs of sine and cosine waves of independent Gaussian amplitudes at equal angular steps. The mixture combines the ring with 10% matched covariance power. Compute discrete predictions from the *actual* Fourier grid and harmonics. Fit from the truth to test the local solution, with shifted starts for [64 draws per case and signal level](../results/racs_gaussian_starts.csv). The latter change fitted log fluxes by less than $1.5\times10^{-10}$. This tests local fits, leaving detection, blending and catastrophic initialization outside the model.

| Noise case | Linear prediction | Linear draws | S/N 25 | S/N 100 | S/N 400 |
|---|---:|---:|---:|---:|---:|
| b = 1 | 0.8000 | 0.7859 | 0.7784 | 0.7858 | 0.7860 |
| Gaussian limit | 1.1036 | 1.1019 | 1.0852 | 1.1010 | 1.1018 |
| Rotated ellipses | 0.8477 | 0.8525 | 0.8459 | 0.8521 | 0.8525 |
| Ring | 1.8514 | 1.8514 | 1.8048 | 1.8485 | 1.8511 |
| Mixture | 1.6200 | 1.6063 | 1.5573 | 1.6030 | 1.6060 |

The largest paired nonlinear shift is 0.0491 at 25 and below 0.00035 at 400. Sampling variation remains even as signal to noise increases because the same finite realizations are reused. The [table](../results/racs_gaussian_refits.csv) uses zero in the S/N field to identify the linear draws. Its weight standard errors use the empirical SD of the product of centered R with the fitted, centered weighted error divided by v and by the square root of the number of draws. The zero first-order residual of the ring does not survive the nonlinear fit. At 25 the minimum normalized variance for the ring is 0.0951.

**Convergence audit.** One of 61,440 fits failed the initial 24-step iteration limit. Draw 3209 for the Gaussian limit at 25 [converged at step 29](../results/racs_gaussian_retry.csv). An independent trust-region solution differs by at most $4.4\times10^{-8}$ per parameter. Its inclusion changes 1.0862 to 1.0852 in the table above. The original fit summary is preserved. Figure d uses the recovered fit and compares like with like.

## Reproduction

Use [the disk interlocks](../research/storage.md) and [prior transfer fit table](../results/racs_peak_transfer_fits.csv), used only for the numerical reference in the ceiling table.

~~~bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 164 -- bash scripts/reproduce.sh racs_gaussian racs_gaussian_refit racs_gaussian_retry racs_gaussian_envelope racs_gaussian_figures
~~~

[Filters](../src/actx/racs_gaussian.py) d2cc2d6 · [Refits](../src/actx/racs_gaussian_refit.py) 9dbda5c · [Retry](../src/actx/racs_gaussian_retry.py) a65ebb1 · [Envelope](../src/actx/racs_gaussian_envelope.py) 660d507 · [Figure](../src/actx/racs_gaussian_figures.py) 2fae7c4. Tests compare [full covariance and Fourier modes](../tests/test_racs_gaussian.py), [Jacobian, small perturbations and an independent solver](../tests/test_racs_gaussian_refit.py) and [extremizers and hull](../tests/test_racs_gaussian_envelope.py).

All 13 outputs reproduced byte for byte. The suite passed 1,522 tests. Next [test the link to prediction](../research/racs_prediction_noise_plan.md).
