# When can fitting noise improve a forecast of ACT selection?

14 December 2026 · Z115 · [Theory and simulation plan](../research/racs_prediction_noise_plan.md) 13ee7b0 · [Cases fixed before simulation](../research/racs_noise_population_plan.md) 7f858cd

**Noise can give both a large peak weight and a gain in the quality of the forecast.** In a deliberately coupled error model, 2 of 64 simulated skies reached all three northern reference values without any true difference between peak and integrated flux. A simple stationary model at the reported low-band RMS reached none of the three thresholds. The synthetic cases are sensitivity checks. They do not rank explanations by plausibility or identify the actual measurement errors.

We also obtain a bound on the improvement in logistic log loss caused by stationary image noise alone for a fixed affine logit. It is distribution-free within the linearized fit model. A cut on source size can invalidate it.

![Affine score bounds, coupled measurement counterexample, log gains and distribution of fitted weights](../figures/racs_prediction_noise.png)

[PDF](../figures/racs_prediction_noise.pdf) · [Derivative limits](../results/racs_gaussian_certificate.csv) · [Held-out scores](../results/racs_noise_cv_summary.csv) · [Fitted weight distribution](../results/racs_noise_weights_summary.csv) · [Paired counts](../results/racs_noise_joint.csv). Panel a uses the derivative of improvement divided by squared log-flux coefficient times inverse squared signal to noise. Dashed lines in b–d are the historical northern ACT values. In c–d the marks are medians with the 5th and 95th percentiles of synthetic sky realizations. No spatial confidence or significance level is associated with those lines.

## Link between log loss and the noise covariance

Use the [Z114 linearized fit](racs_gaussian.md). Write P and T for log peak and integrated **errors** normalized to unit pixel noise relative to the peak. Let $R=T-P$, $Z_w=P+(1-w)R$ and ρ be true peak signal to noise. Hold fixed a logit of the form $\eta=\eta_0+\beta Z_w/\rho$. Here $\eta_0$ includes the noiseless input from the band being varied. For example a coefficient of the measured spectral index contributes to β even if the low-band amplitude coefficient is zero. Assume the errors are centered conditional on all true fluxes, the outcome Y, sky and other predictors including any errors in those other bands. Amplitude, noise distribution and sensitivity may vary between positions.

For Gaussian errors $Z_{\lambda_*}$ is independent of R where $\lambda_*=1+{\rm Cov}(P,R)/{\rm Var}(R)$. With constant joint errors independent of both the true flux and outcome, R then adds no information to this combination. Moving away from the optimum adds independent noise. With heteroscedastic errors, R can itself indicate the level of uncertainty. The independence statement need not survive marginalizing over positions. A weaker result continues to hold for a fixed affine score.

For $p(\eta)=1/(1+\exp(-\eta))$, write the mean log loss as $L(w)=E[\log(1+\exp\eta)-Y\eta]$. The improvement derivative is

$$
-L'(w)=\frac{\beta}{\rho}E[(p(\eta)-Y)R].
$$

All expectations in the derivation condition on the variables above. If the errors are jointly Gaussian, [Gaussian integration by parts](https://homepage.stat.uiowa.edu/~luke/classes/193/notes-week11.pdf) gives

$$
-L'(w)=\frac{\beta^2}{\rho^2}
 {\rm Cov}(Z_w,R)\,E[p(\eta)(1-p(\eta))].
$$

The sign is that of $\lambda_*-w$ when the prefactor and ratio variance are positive. This holds even if the affine logit is badly calibrated. The finite change from a to b with b > a favors b precisely when the midpoint is below $\lambda_*$ since the conditional expectation of convex log loss increases with Gaussian variance. The [105 quadrature checks](../results/racs_gaussian_derivative.csv) use five covariances, three logit configurations and seven starting weights. The largest difference from centered finite differences is $5.45\times10^{-11}$ or less.

## A bound without Gaussian amplitudes

For $w\ge1$, set $c=2w-1$ and define

$$
s_*={2\over 2c-1+\sqrt{4c^2+1}},\qquad
M(w)=8s_*(1-cs_*)e^{s_*-1}.
$$

Then, for arbitrary centered stationary noise in the same continuous image model,

$$
-L'(w)\ \le\ {\beta^2\over4\rho^2} M(w).
$$

**Proof.** Subtract $p(\eta_0)-Y$ inside the first expectation because R is centered. The derivative of p lies between 0 and 1/4, so the bound follows if $E[(Z_wR)_+]\le M(w)$. For any $\tau>0$ the positive part is bounded pointwise by $(\sqrt\tau Z_w+R/\sqrt\tau)^2/4$. This second moment can be averaged over the power spectrum. With the [single-mode responses](racs_gaussian.md#linear-filters) at $s=1-q\le1$, their product for Z and R is $8s(1-cs)e^{s-1}$, maximal at $s_*$. Choose $\tau=2s_* /(1-cs_*)$. The majorizing square at any mode becomes

$$
\tau[1-(c-2/\tau)s]^2 e^{s-1}.
$$

Since $c-2/\tau=1/(2+s_*)$, this too is maximal at $s_*$ and equals the product there. A ring of power at that mode attains the positive-part bound. For the logistic derivative the constant is sharp asymptotically at $\eta_0=0$ and large ρ. The argument needs centered R, an affine response, the assumed linear flux errors and stationary image covariance. The outcome and all other predictors may influence the conditional error scale.

For a finite step integrate the upper bound. For normal errors one may instead use the length of the step times the bound evaluated at its midpoint, by differentiating the expected log loss in the Gaussian variance and using curvature at most 1/4. For example increasing w from 1 to 1.5 gives upper bounds 0.09486 and 0.08795 times $(\beta/\rho)^2$ respectively. These bounds concern one frozen score. Flexible functions, re-estimation, dependent bands, shifts in apparent area, selection and nonstationary artifacts require separate analysis.

### Negative controls

* Uncorrelated errors need not be independent. Mix q = 0.5 and 1.5 Gaussian ring fields by selecting *one* distribution at random with weight 0.52463 on the first, to give zero covariance between P and R. At w = 1, β = −6, baseline logit zero and ρ = 25, a single Gaussian with that covariance gives zero slope. The mixture gives +0.000172, inside the bound.
* Let the Gaussian covariance be twice the image matrix in squared width, so P and R are independent. Set Y incidence 0.02 and keep only observations with $R/\rho<\ln(1.12)$. At ρ = 25, 92.17% survive. The conditional mean unscaled ratio error becomes −0.01270. With the same logit the gain derivative rises from zero to **0.03656**, greater than the unselected limit of 0.01856. This is a deliberately adverse calibration example. [Counterexamples](../results/racs_gaussian_failures.csv)

## A controlled forecast problem

Use the [9,549 positions in ACT north](racs_peak.md). Freeze their two numerical peak measurements as **proxies** for the latent fluxes at 887.5 and 1367.5 MHz. Give peak and integrated measurements equal truth in each band. Average the [five peak-only coefficient vectors](../results/racs_peak_coefficients.csv) before applying the logistic function to these noiseless fluxes. The resulting mean probability is 9.894%. Generate fresh Bernoulli labels. The real population enters through brightnesses, coordinates, reported background levels, prior selection and that fitted probability model. There are no new ACT detections in this exercise.

For each of 64 draws share the simulated events and underlying standard normals across 13 cases. Use independent b = 1 Gaussian image errors between bands at first. The local case uses the reported low1 RMS and an **assumed** 0.25 mJy RMS at mid, scaled by the respective proxy flux. At fixed signal to noise take both bands to have that value. For the selected case require observed low1 total ≥15 mJy, mid total ≥8 mJy, low1 total to peak below 1.12 and geometric mean of low1 total with the original low2 flux in [20,300) mJy. The shifted case applies those cuts after adding constants 0.034 and 0.022 to each band's log total. It cannot regenerate sources missing from the starting sample.

First fix an affine logit fit to the latent probabilities. Changing the low peak weight from 1 to 1.5 at unit mid weight gives a change in expected log loss, expressed as a gain in thousandths of a nat, of −0.150 ± 0.004 for local noise, −0.105 ± 0.006 for the maximum-weight Gaussian covariance and +0.080 ± 0.003 for ring noise at q = 0.63 in low1. The local gain bound for joint Gaussian errors is +0.434. Uncertainties here are standard errors of Monte Carlo means conditional on the fixed sample. [Individual trials](../results/racs_noise_population.csv)

Then refit in the [Z112 folds](racs_peak.md#paired-held-out-losses) and evaluate on the excluded objects. Fit on the same Bernoulli draws for each model. Score both the new labels and their generating probabilities. Predictors are TT (integrated fluxes), PP (peaks), TT with $K=\ln(T_1/P_1)-\ln(T_2/P_2)$, and extrapolation with weights (1.5,1). The affine version uses unclipped spectral index and a single linear K term. The flexible version repeats all nine base columns and four K additions. Separately, fit the [289-model weighting rule](racs_peak_bands.md#can-we-improve-on-peaks-alone) on each full simulated sample. These training weights are not test scores.

| Synthetic case | SD of K | Log gain for K | Log gain for PP | Mean low weight | Both K and weight at reference |
|---|---:|---:|---:|---:|---:|
| Local RMS | 0.0273 | 0.54 | 0.80 | 0.825 | 0/64 |
| Mid RMS 0.50 mJy | 0.0428 | 1.67 | 1.86 | 0.827 | 0/64 |
| S/N 25 | 0.0974 | 10.08 | 10.35 | 0.796 | 0/64 |
| S/N 25 plus size cut | 0.0926 | 9.45 | 9.63 | 0.797 | 0/64 |
| Local with selection | 0.0263 | 0.55 | 0.78 | 0.824 | 0/64 |
| Maximum Gaussian | 0.0350 | 1.77 | 2.08 | 1.127 | 0/64 |
| Ring | 0.0227 | 0.87 | 1.07 | 1.850 | 0/64 |
| Extra error in totals | 0.0414 | 3.36 | 3.70 | 0.941 | 0/64 |
| Broadened | 0.0332 | 0.25 | −0.28 | 0.427 | 0/64 |
| Coupled error | 0.0351 | 3.89 | 3.81 | 1.482 | 2/64 |
| **ACT north reference** | **0.0331** | **5.18** | **3.72** | **1.859** | |

The table uses flexible models, Bernoulli test labels and mean gains over TT in thousandths. For the maximum Gaussian and ring rows only low1 covariance changes. For extra error add independent 0.022 SD centered Gaussians to both log totals. For broadening subtract independent absolute draws of this size from each log peak. For the coupled case add $0.8U$ to the low1 log peak and $1.8U$ to the low1 log total, U an independent mean-zero Gaussian with SD 0.022. These changes are in addition to local noise. That coupling was **chosen to favor an extrapolated weight**. The common signal is a hypothetical measurement error. It was never measured in the survey.

* The local model gives a central 90% range of −0.20 to 1.49 for the K gain. At S/N 25 all draws exceed the historical K gain, but the simulated SD of K is about three times the observed value. Using a narrow ring instead gives 33 of 64 weights at least as high as observed, yet no K gain as large.
* The coupled case gives 7 draws above the K reference and 38 above the PP reference. Both draws with high enough low1 weight also pass both score thresholds. This demonstrates nonuniqueness among the selected diagnostic summaries. Only 64 simulations per alternative were made, the comparisons share random numbers, and the alternatives were informed by observed summaries. The fractions are not tail probabilities for the survey.
* Scoring the latent probabilities gives mean K gains of 0.57 and 3.92 in the local and coupled cases for the flexible model, 0.33 and 1.85 with the affine design. The extra gain of K over PP is −0.21 and +0.11 for the flexible version. Model choice matters. See [all cases](../results/racs_noise_cv.csv) and [weight quantiles](../results/racs_noise_weights_summary.csv).

## Reproduction

Use the [existing radio measurements](racs_peak.md#reproduction), [transfer results](racs_peak_bands.md#reproduction), [host interlocks](../research/storage.md) and the project environment. The portable CPU route is

~~~bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh racs_prediction_noise racs_noise_population racs_noise_forecast racs_noise_weights racs_noise_figures
~~~

The recorded accelerated replay uses the first three stages, then the following after setting the read-only NVRTC library path as in [runtime](../research/runtime.md). Use only under approved GPU execution.

~~~bash
python -I -S -B scripts/guarded.py --reserve-mib 192 -- python -m actx.racs_noise_weights --block 0
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh racs_noise_gpu racs_noise_figures
~~~

[Analytic checks](../src/actx/racs_prediction_noise.py) 6c8944a · [Simulated input](../src/actx/racs_noise_population.py) 6b1ec9e · [Prediction](../src/actx/racs_noise_forecast.py) d9b7c3c · [CPU grid](../src/actx/racs_noise_weights.py) d355563 · [CUDA](../src/actx/racs_noise_gpu.py) c3d994e · [Weights](../results/racs_noise_weights_summary.csv) d98cf8a · [Figure](../src/actx/racs_noise_figures.py) 2f5019a. Eight checkpoints, each with eight realizations of all cases. The first retains the CPU result. Differences in reduction order across platforms can affect the last digits. Tests include [truncation](../tests/test_racs_prediction_noise.py), [covariance](../tests/test_racs_noise_population.py), [score bases](../tests/test_racs_noise_forecast.py), [order of fitting](../tests/test_racs_noise_weights.py) and [batched Newton solves](../tests/test_racs_noise_gpu.py).

All 18 outputs reproduced byte for byte in the accelerated replay. The suite passed 1,532 tests. Next [control selection on first-epoch size](../research/racs_affine_plan.md).
