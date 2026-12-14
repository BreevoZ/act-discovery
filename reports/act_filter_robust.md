# A continuous response bound for ACT aperture alternatives

14 December 2026 · Z122 · [Plan](../research/act_filter_robust_plan.md) a8360c6 · [Working paper, Sections 6–9](act_filter_paper.pdf) · [Signal loss](act_filter_band.md) · [Pixel phase](act_filter_alias.md)

**On standard y and tSZ-deprojected temperature, the conservative spatial upper limits for mean-response-calibrated background power range from 0.661 to 0.730 times the aperture power.** At every observed layout we allow at most 5% change from the response of that aperture over a continuous range of angular transfer functions. For triple-deprojected y the upper limits are 1.002 in both samples. The constraints remove the previous near-cancellation. This map offers little gain under these conditions.

![Maximum change in response, conservative power limit, effect of eight sampling shifts and calibration as the source broadens](../figures/act_filter_robust.png)

[Vector figure](../figures/act_filter_robust.pdf). Shading in a is the cutoff range in the northern temperature test. In b a point is the measured raw power ratio and a tick is the spatial upper limit with the full response allowance. In c the positions stay fixed while the sampling grid moves. Panel d changes the input source on the northern grid, holding each angular edge fixed.

## Filters, data and question

Reuse the [56,305 displaced positions](act_filter.md), 28,032 at 24′ for training and 28,273 at 12′ for testing. No central object values. The uncentered mean square on the observed maps includes foregrounds, noise and any residual sky structure. Every source has equal weight and its usable offsets share that weight equally. Fit on four of five groups of right ascension sectors at a time and test on the fifth. This is a follow-up to a known failure on the same sky.

Let X denote the five [dual coordinates](../src/actx/act_filter_native.py), numbered from zero, A the 2.1′ disk minus equal-area ring normalized to unit Gaussian response, and d its response to a log width change at fixed total flux. On each layout take
$$
 h=(X_0+dX_1-A,X_2,X_3,X_4)^\top,\qquad V=A+\gamma^\top h .
$$
Every h vanishes on a constant, the nominal 1.6′ Gaussian and its derivative. Fit common $\gamma$ by minimization of the training mean square. This family allows explicit use of A and shares the last three weights across local slopes. The free solution retains the nominal identities and differs from the earlier [Z117](act_filter.md) estimator M. Also compare a simpler estimator scaled along the free direction toward $\gamma=0$ until feasible.

## Continuous constraint and power comparison

Multiply the nominal Gaussian in harmonic space by a radial nonincreasing function, equal to one through $0.8L_*$, between zero and one out to $1.1L_*$, then zero. Use $L_* = 17{,}000$ for y and T, 11,000 for the single CIB product and 4,000 for the triple product based on [measured strip spectra](act_filter_band.md#what-angular-scales-are-present). The transfer function equals the integral from 0 to 1 of indicators that it exceeds a given level. Every such level set is an initial interval. Thus its effect is a nonnegative mixture of the [sharp profiles](act_filter_band.md#responses-to-a-common-input) $B_{L,1}$ over the allowed range. This step needs no assumption of a smooth rolloff.

Impose
$$
 |\gamma^\top h(B_{L,1})|\le 0.05 A(B_{L,1}),\qquad A(B_{L,1})>0
$$
for every cutoff and native layout in a region. The constraints use the geometry of training and test sites, held fixed even when deleting observations. Test sky values enter only the evaluation. After mixing profiles the same inequalities hold, including for a population with site-dependent transfers and nonnegative amplitudes with positive sum. For a common calibration by mean response the resulting power ratio is at most $U=R/0.95^2$ with $R=P_V/P_A$. This compares **individual background power**. Error bars on an actual stack depend also on correlations.

|Area, product|Free R|Scaled R|Constrained R|U|Spatial upper U|Calibrated at sharp edge|Twice the width|
|---|---:|---:|---:|---:|---:|---:|---:|
|North, y|0.610|0.610|0.610|0.676|0.709|0.612|0.816|
|South, y|0.632|0.632|0.632|0.700|0.730|0.633|0.859|
|North, T|0.502|0.687|0.581|0.644|0.665|0.584|1.070|
|South, T|0.491|0.687|0.573|0.635|0.661|0.575|1.073|
|North, single|0.406|0.754|0.741|0.822|0.830|0.683|0.890|
|South, single|0.411|0.756|0.742|0.822|0.829|0.686|0.906|
|North, triple|0.00107|0.909|0.904|1.001|1.002|0.999|0.999|
|South, triple|0.00116|0.909|0.904|1.002|1.002|1.000|0.999|

[Main](../results/act_filter_robust_main.csv) · [Folds](../results/act_filter_robust_fold.csv) · [Grids](../results/act_filter_robust_grid.csv) · [Deleted estimates](../results/act_filter_robust_delete.csv). The first four tests use the [Z117 spatial procedure](act_filter.md#held-out-comparisons-and-falsification) with a full refit per deletion and Student tail 0.00625 on log power. No individual anchor carries as much as 0.4% of the constrained power. Removing the largest 1% jointly in either estimator changes the four R by less than 0.002. The interval construction conditions on these sky regions and model choices. It is sensitive to dependence between sectors and to the number of sectors, as few as eight in the north.

## Numerical protection over all L

Use 12 Chebyshev nodes per equal piece in $x=L\sigma$ with 3, 2 and 1 pieces respectively. Convert the degree-11 polynomial on each piece to Bernstein form. These basis functions are nonnegative and sum to one. Each pair of signed constraints on the control coefficients is sufficient throughout a piece. Use 0.0499 for those inequalities and reserve the difference for numerical errors. This combines ideas from [robust minimum variance beamforming](https://www.web.stanford.edu/~boyd/papers/rmvb.html), [constrained astronomical matched filters](https://arxiv.org/abs/1809.06446) and [Bernstein bounds](https://arxiv.org/abs/2104.11819). The contribution evaluated here is their joint use with relative response on native pixels, a moving angular edge and a matched derivative.

* [Approximation](../src/actx/act_filter_envelope.py). In scaled radius $\rho$, the derivative of the sharp profile with respect to x is $x E\cos(x(Z+\rho\cos\theta))$ with standard normal Z and independent uniform angle. For $H_j=E[(|Z|+\rho_{\max})^j]$ the 12th derivative is bounded by $x_{\max}H_{11}+11H_{10}$. Multiply by $2(\Delta x/4)^{12}/12!$ to bound the Chebyshev error. The resulting worst error is $1.57\times10^{-12}$ per pixel or less.
* With 32 terms in squared radius, the signed-radius polynomial is the even interpolant on 64 roots. For fixed x each 64th radial derivative is bounded by $x^{64}$ using the angular representation of $J_0$. At the 76-point positive quadrature rule the Taylor error bound uses $H_m^{1/m}\leq \rho_{\max}+\sqrt m$ at $m=152$ and exactness through degree 151. [Errors](../results/act_filter_envelope_checks.csv) include generous interpolation amplification factors. The extra $10^{-9}$ numerical allowance is empirical, with two independent-resolution numerical comparisons below $1.3\times10^{-14}$ on 125,334 evaluations in total. This calculation uses floating point, without interval arithmetic.
* At each layout, propagate the error via absolute sums of pixel weights. With largest component errors $e_A,e_h$, minimum reference coefficient $a_0>0.270$, and maximum contrast fraction s across all control coefficients, bound the relative error by $s+(|\gamma|^\top e_h+s e_A)/(a_0-e_A)$. [Geometry](../results/act_filter_envelope_geometry.csv). All 4,020 fits including deletions stay below 0.049901. The four coefficients vary by area, product and fold. The admissible set depends only on layouts.
* [Quadratic solve](../src/actx/act_filter_program.py). Complete the square and whiten with Cholesky. Fit by projection, adding violated inequalities and checking a dual bound even with zero multipliers for the omitted rows. A final relative contraction of less than $10^{-12}$ covers residual violations. [Finite solution checks](../results/act_filter_robust_solver.csv). The computed gaps are below $2\times10^{-14}$ in units of training aperture power. The simultaneous cuts speed the calculation. Tests compare separate programs and closed-form examples.
* [Continuum cost check](../src/actx/act_filter_robust_gap.py), added after the first fits. The feasible power is an upper bound on the continuous optimum. For a lower bound take a relaxation to 37 actual cutoffs including endpoints. Since A is feasible, any optimum lies in a known ellipsoid of power at most the aperture's. Bound each coefficient by its maximum on that ellipsoid and use this to relax 0.05 for numerical errors. The largest change is below $9.4\times10^{-6}$. The relaxed dual bound then gives an upper bound on the gap. In [all 4,020 fits](../results/act_filter_robust_gap.csv) the excess training power relative to this lower bound is at most 0.256%, and at most 0.037% for T. [Original folds](../results/act_filter_robust_gap_fold.csv). This only bounds optimization cost within the specified family.

## Where the guarantee stops

1. Apply the Z122 coefficients without retraining on the [fixed-sky translations](act_filter_alias.md) of the triple map, including new sampling grids outside the original constraint set. Grid shifts account for 0.976% and 0.779% of the measured power, versus 76.56% and 74.43% for the current free solution. The largest fractional difference from aperture response for the 4,000 model stays below 0.05 in all eight phases. [Position test](../results/act_filter_robust_phase.csv).
2. The [signal stress tests](../results/act_filter_robust_signal.csv) include the full-sphere profiles at each nominal band edge, broadened profiles, direction-averaged displacements, sharp limits outside the fitting intervals, tapers and two deliberately misspecified transfers. At 20% additional width, 18.9% of northern T test weight exceeds the response tolerance. At double width T loses the power advantage. At a direction-averaged displacement of 0.75′ the worst northern T error is 7.13%. A notch from 0.55 to 0.65 times the nominal edge makes every northern T position fail. The high-pass case can drive **A** through zero, making fractional errors and calibration ratios unstable.
3. The original 1.6′ Gaussian, any sharp cutoff, and the leading-order derivative identity are model checks. None calibrates the actual spectra of radio sources, diffuse gas, or foreground residuals of a needlet combination. Both regions share sky processing. The method does not guarantee a gain in density- or velocity-weighted stacks.

## Reproduction

Use [Z117](act_filter.md) native coefficients and [Z119](act_filter_alias.md) translation arrays. Check [host disk protection](../research/storage.md) first.

~~~bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 160 -- bash scripts/reproduce.sh \
    act_filter_envelope act_filter_robust act_filter_robust_signal act_filter_robust_gap \
    act_filter_robust_figures act_filter_paper
~~~

[Testing and jackknife](../src/actx/act_filter_robust.py) · [Signal tests](../src/actx/act_filter_robust_signal.py) · [Figure](../src/actx/act_filter_robust_figures.py). Use the same native signatures. No extra image data or persistent geometry arrays. The 14 tracked results including the PDF reproduced byte for byte. The full suite passed 1,592 tests.
