# Incomplete sampling can reverse a projected pair residual

**Z34b · An analytic counterexample.** A positive excess after a tracer-based sky prediction can occur when all emitters have the same luminosity and the catalog is a simple random subsample. The sign depends on the third central moment of the source density. A model that already predicts the best possible mean sky from observed core counts can still leave a positive residual. This note derives an example for [the ACT analysis](member_marks.md). It does not calibrate the size or sign of a real foreground.

## Counting in two disjoint regions

Let a resolution element have a nonnegative latent intensity $\lambda$ with mean one, variance $v$ and third central moment $t$. Take the following Poisson draws independently given $\lambda$.

| Count | Mean | Role |
|---|---:|---|
| $n$ | $p\lambda$ | Observed sources in the core |
| $m$ | $(1-p)\lambda$ | Unobserved sources in the core |
| $b$ | $\lambda$ | External annulus in the same radial slice |
| $f$ | 1 | Distant annulus with no shared density variation |

This is random thinning of the core population. Every core source has brightness one. Let $y=n+m+\epsilon$, with additive independent noise of zero mean and unit variance. Form a compensated statistic $P=(n/p-1)(b-f)$. Each core count and annular count in the product comes from a distinct source. The target is $\mathrm{Cov}(P,y)$. The fitted map is linear in $n$ with a free intercept. This example changes the kernel of the earlier [single-patch experiment](member_profile_method.md) and allows the parent intensity to be asymmetric.

Set $q=1-p$ and $\delta=\lambda-1$. Conditional on the intensity, $E[P\mid\lambda]=\delta^2$, $E[nP\mid\lambda]=(\lambda+p\lambda\delta)\delta$ and $E[mP\mid\lambda]=q\lambda\delta^2$. Hence

$$
\mathrm{Cov}(P,n)=v+pt,\quad
\mathrm{Cov}(P,m)=qt,\quad
\mathrm{Var}(n)=p(1+pv),\quad
\mathrm{Cov}(n,m)=pqv .
$$

The **total** covariance is $v+t$, independent of p. The regression slope is $1+qv/(1+pv)$. Subtracting its prediction gives

$$
R=\mathrm{Cov}(P,y)-\mathrm{Cov}(P,\widehat y)
=\frac{(1-p)(t-v^2)}{1+pv}.
$$

The sign switches at $t=v^2$. This boundary uses unit mean. For the same modeled variance, higher density tails can therefore change even the qualitative conclusion about a common profile. For two sampling fractions $p_1,p_2<1$ the ratio of nonzero residuals is the ratio of $(1-p)/(1+pv)$ at these fractions. The cancellation of $t$ in that ratio is a testable restriction of this model.

## An optimal prediction can leave a residual

For a gamma intensity with shape $1/v$ and scale $v$, the posterior mean is $(n+1/v)/(p+1/v)$. Thus $E[y\mid n]=n+q(n+1/v)/(p+1/v)$ is already the linear fit. No other regressor constructed solely from $n$ can improve the population squared-error prediction. Yet $t=2v^2$ yields $R=qv^2/(1+pv)>0$ whenever $0<p<1$ and $v>0$. The reason is that $P$ also sees $b$. At given $n$, the unobserved core and the external annulus still covary through the uncertain intensity.

More generally for predictors $X$ and the conditional mean fit, $E[y-E(y\mid X)\mid X]=0$ implies

$$
\mathrm{Cov}\{P,y-E(y\mid X)\}=E\{\mathrm{Cov}(P,y\mid X)\}.
$$

This identifies what remains after optimal mean prediction. A higher-order association alone cannot distinguish dependent missingness, shared structure and emission unique to a pair.

## Independent sampling check

The [experiment specification](../research/member_selection_plan.md) preceded the simulation. At $v=.64$ we use two-point laws with probabilities .50 or .10 for the high state, and the gamma law above. The first law takes values .2 and 1.8. The second has states $1-.8/3$ and $1+2.4$. All have equal mean and variance. The [code](../src/actx/member_selection.py) first computes population normal equations by summing conditional first and second moments. It cross-checks the sum over observed counts with truncations at 110 and 160. It separately simulates 384 realizations for every choice of law and sampling probability. Each realization has 48 independent areas with 384 elements each. Remove area means, fit on three of four equal groups of areas, rotate the held-out group and average its estimator. All errors below are Monte Carlo errors on means.

| Law | $t$ | Predicted R at 45% | Simulated at 45% | Predicted R at 85% | Simulated at 85% |
|---|---:|---:|---:|---:|---:|
| Symmetric | 0 | −.17491 | −.17601 ± .00160 | −.03979 | −.04083 ± .00089 |
| Rare high state | 1.36533 | +.40812 | +.40854 ± .00218 | +.09285 | +.09310 ± .00131 |
| Gamma | .81920 | +.17491 | +.17126 ± .00227 | +.03979 | +.04096 ± .00126 |

![Selection alone changes the sign of the residual](../figures/member_selection.png)

*Lines show analytic values and points show independent simulation means with individual 95% Monte Carlo bars, sometimes smaller than the symbols. The vertical offsets at right separate the three different density distributions.*

Across all 57 residual comparisons with full core emission, the largest difference between an empirical mean and its population prediction is 1.69 Monte Carlo errors. Limiting emission to observed sources gives a population residual of zero in every case. Full sampling and allowing the exact missing count at **every** position both give zero. The analytical statements apply at the population optimum. The fitted held-out error need not exactly equal that optimum in finite samples.

## What a completeness proxy can miss

The remaining [simulation rows](../results/member_selection.csv) give the following predictors, in addition to the intercept and $n$.

* The close indicator column is $n\min(\max(n-1,0),3)$. The far column uses $n$ times an independent capped Poisson count of mean one.
* The proxy is $\mathbf{1}_{n>0}(m+j)$, with unrelated projected count $j$ of Poisson mean .8. It is what one would get by distributing missing counts and unrelated objects among observed members. The joint model combines it with the close column.
* The column labeled “known if seen” is $\mathbf{1}_{n>0}m$. Even knowing the missing count wherever at least one target survives leaves unrepresented sky where all targets are missing.

In the rare-state model at 45% sampling, the analytic residual changes from .408 to .330 with the close column, .379 with the proxy, and .100 using both. In the gamma model the close column adds no population prediction on its own. With the proxy it lowers the residual from .168 to −.003. Apparent gains from local indicators may depend strongly on what other information is already supplied. The [tests](../tests/test_member_selection.py) cover the sign, zero limits, conditional prediction and a separate finite simulation.

## Scope

This identity applies to the specified count process and a scalar regression with an intercept. The survey uses a signed multi-radius statistic, galaxy and random weights, masks, measurement errors and several kinds of density variation. The [DESI assignment analyses](https://arxiv.org/abs/2411.12025) show why real completeness can depart from independent thinning. Model tests on real ACT pixels must address angular geometry, reuse of positions on multiple legs and observed catalog depth. The derivation is an explanatory counterexample. No claim of priority for general results on stochastic bias or conditional covariance is intended.
