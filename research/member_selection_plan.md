# Z34b · Selection alone can change the sign of the transfer error

**During the marked-map calculation, before fitting the new measurements.** The previous controlled example used the same counts twice. A useful closer match to the survey has a *disjoint* second count. Keep the missing-source explanation at fixed source brightness. Analytic predictions precede the Monte Carlo check.

Use a nonnegative local intensity λ with mean one, variance v and third central moment t. Independently conditional on λ, draw observed central counts n ~ Poisson(pλ), missing counts m ~ Poisson((1−p)λ), external annular counts b ~ Poisson(λ), and a far annulus f ~ Poisson(1). Use P = (n/p − 1)(b − f). Regress y = n + m + ε on n and an intercept. The observed response is Cov(P,y), predicted response is the same covariance with the fitted sky. With q = 1−p the candidate discrepancy is

$$
\mathrm{Cov}(P,m)-\frac{\mathrm{Cov}(P,n)\mathrm{Cov}(n,m)}{\mathrm{Var}(n)}
=q t-\frac{(v+p t)q v}{1+p v}
=\frac{q(t-v^2)}{1+p v}.
$$

* Use v = .64, p = .45 or .85. Compare an equally weighted two-point λ with a rare high state of probability .10 at the same v, and Gamma(shape = 1/v, scale = v). Include full observation and observed-only emission as controls. In the Gamma model the conditional mean of m given n is affine, so adding *any* functions of n cannot improve population pixel prediction. A positive residual in P should persist.
* As diagnostics include a noisy completeness proxy equal to (m + j) when n > 0 and zero otherwise, with independent j ~ Poisson(.8). It can be represented by sharing the missing proxy over all observed members. Conditioning and normalization here are schematic. Use n times the truncated number of companions, and n times a truncated independent far count as control. Check the ideal case when m is known, including n = 0. Include the effect of omitting empty observed cells in the completeness proxy.
* Evaluate the population coefficients by summing low-dimensional exact conditional moments with tail checks. Verify by independent draws, include noise and spatial fitting. Distinguish errors due to fitting, a mismatch in the emission model, and missing sources. This is a counterexample with simplified sampling. There is no identification of p with a DESI catalog weight, and no estimate of an ACT bias from this toy model.
