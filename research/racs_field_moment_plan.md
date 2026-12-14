# Z91 · Distinguishing a changing population from a shared field variance

14 December 2026. [Z90](racs_broadening_plan.md) revealed curvature in both ACT regions. Drawing a broadening scale per source or per field can reproduce that one-source statistic. The earlier event-event coherence estimates within individual cells are imprecise. Before viewing products **between distinct cells** of a field, specify a second-moment test.

## Why this might work

For each Z89 cell j let $X_j(t)$ be the real part of its event-control characteristic function of radio log-ratio differences and $C_j(t)$ the control-control cosine for distinct controls. Consider an independent centered Gaussian addition for each event with conditional variance V. The mean transfer function at t is $r(t)=E\exp(-Vt^2/2)$. Assume the variance law is independent of the base distribution, cell membership, counts and location. Group distinct cells within an identical pair of low1 and low2 fields. The cells share no sources. Define

$$ Q(t)=\frac{\sum w_{ij}X_i(t)X_j(t)}{\sum w_{ij} C_i(t) C_j(t)},\qquad w_{ij}=n_{Ei} n_{Ej},\quad i<j. $$

In population, if V is drawn independently for each source then $Q(t)=r(t)^2$. If V is shared across the entire field pair, conditional independence of Gaussian draws gives $Q(t)=E\exp(-Vt^2)=r(\sqrt{2}t)$. The variance distribution can be continuous. A common additive offset in L has already canceled inside each distance. A field-dependent mean shift specific to event sources, or structure, noise or selection that correlate with the variance, can break these predictions.

## Test

Take $t=8\sqrt2$ so that the second moment uses the already measured one-source mode 16. Estimate $r(t)$ by the ratio of event-weighted means of X and C over all supported cells. Use real parts here. For southern and northern ACT, test $r(16)-Q(t)$ with two tails at 0.0125 and all nine field and sky deletions from Z89. Recompute all ratios and products in each deletion. Require both lower envelopes above zero to claim repeatable evidence against the pure common-field variance prediction in this model. Require the weighted means of each denominator above 0.05 in every deletion. Also show $Q(t)-r(t)^2$, and the separation between the two predictions. Do not interpret a non-detection as equivalence. With a small or uncertain separation avoid a precise fractional decomposition.

Check equal field weights, weighting the first moments by cross-cell participation, other frequencies, SPT, same structure code, different brightness and same brightness groups, and cells with multiple event labels. Simulate pure-source, pure-field and partial sharing under [Z90](racs_broadening_plan.md) parameters and actual cell counts to measure estimator bias and power. Check a continuously mixed scale model when possible. A preference for one endpoint could also reflect changes within fields, morphology or a multi-component population. Preserve inconclusive findings and weaknesses of the assumptions. [Host checks](storage.md), local catalogs, no reserve access.
