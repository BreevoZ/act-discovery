# Can smooth foreground trends mimic the signed temperature signal?

**Z24a–b · DESI DR1 luminous red galaxies and ACT DR6.02 · 13 December 2026**

A foreground can follow the **magnitude** of a galaxy motion estimate, even when its sign is irrelevant. Unequal magnitudes on the two sides can then mimic motion. We can reduce the largest possible response to any such smooth trend **21.2-fold** while retaining 68% of the original equal-noise information. The small-aperture blackbody slope moves by only **1.84 ± 7.30 nK** per unit proxy. This limits a possible explanation in a specific class. The thermal SZ deprojected map remains inconclusive. The localization checks also fall short, and the estimator becomes **more** vulnerable to fine angular structure.

![Foreground sensitivity falls steeply as information is given up. Paired signed estimates change little compared with the errors.](../figures/even_balance.png)

*Left, maximum bias for separate continuous trends of slope at most 100 nK per unit of proxy magnitude in 7,402 strata. Right, pointwise regional intervals for plain blackbody B, thermal SZ deprojected T and B minus T. [Vector figure](../figures/even_balance.pdf).*

## The actual measurement

Use the [ACT+Planck DR6.02 NILC products](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html), measuring the average inside a disk less that inside an adjacent equal-area annulus. For 1,137,671 DESI DR1 LRGs with $0.4<z<1.1$ the [neighbor proxy](../research/velocity_plan.md) q is positive for an excess of nearer neighbors and standardized to unit RMS in each of 216 sky regions. Its physical velocity calibration is unknown. A positive slope would be consistent in sign with a kinematic Sunyaev–Zel'dovich contribution. Many other responses are possible. We drop one exact zero and use the [Z23 graph](angular_pair.md) with 3,865,354 pairs at 4.5–8′ separation and a comoving radial difference of at least 250 $h^{-1}$ Mpc. The same objects, aperture plates, nuisance choices and many outcome patterns have already been examined.

The [design](../research/even_bound_plan.md) was recorded after Z23. The new part is the simultaneous control of a foreground that varies smoothly with $|q|$ and a field that varies smoothly on the sky, with angular neighbors supplying the comparison. The matching and smoothness ideas have antecedents in [optimal matching](https://arxiv.org/abs/1606.05188), [inference under smoothness restrictions](https://www.princeton.edu/~mkolesar/papers/cate.pdf), and the [one-dimensional transport identity](https://epubs.siam.org/doi/10.1137/1118101). [Z18](velocity_magnitude.md) already uses the sharp one-dimensional bias calculation for a different estimator. We make no priority claim.

### Two distinct bounds

For an oriented pair incidence A let f be edge scores, $r=A^\top f$ the net galaxy weights, and $D=\sum r^\top q>0$ the total response, summing over areas. The estimated slope for map Y is $\sum r^\top Y/D$. Require $Z^\top r=0$, for the Z23 controls by 6° region. They include 50 $h^{-1}$ Mpc radial bins, sky coordinates, survey class and a free mean for **each sign** in each stratum h of region, 0.1 redshift interval and class. Arbitrary sign steps can be lost, even if they carry real physics. We seek a within-sign slope.

In each h, order the magnitudes $m=|q|$. With $u_{hj}$ the cumulative weight through j and $\delta_{hj}=m_{h,j+1}-m_{hj}$, omit the final zero sum. For a trend $b_h$ satisfying $|b_h(x)-b_h(y)|\le L|x-y|$,

$$
\frac{\sum r^\top b}{D}=-\frac{\sum_{hj} u_{hj}\,[b_h(m_{h,j+1})-b_h(m_{hj})]}{D},
\qquad
U=\frac{\sum_{hj}\delta_{hj}|u_{hj}|}{D}.
$$

The largest possible bias is $LU$. Choosing slope $-L\,\mathrm{sign}(u_{hj})$ in each interval attains it. One common curve instead gives a smaller bound by sorting all galaxies together. The *separate* angular contribution of a residual sky field changing by at most K per arcminute on every edge is bounded by $KV$, where $V=\sum_e |f_e|\theta_e/D$. Triangle inequality can overstate that term. All constraints refer to filtered, measured fields. Neither L nor K has been independently bounded on this sky.

### Computational method

Set $H_{ee}=2(5'/\theta_e)^2/(d_i+d_j)$ for edge endpoints with degrees $d_i,d_j$. Let C form all the within-stratum cumulative sums and $\Delta$ hold the gaps. Minimize, with unit total response and the stated controls,

$$
f^\top H^{-1} f+r^\top r+\lambda (Cr)^\top\Delta(Cr).
$$

This additional variance term corresponds to independent stratum walks with increment variance proportional to the magnitude gap. It controls a Cauchy–Schwarz bound on U. We always evaluate U itself. In a single area let $P=A^\top H A$, $W=P(I+P)^{-1}$, $M=W-WZ(Z^\top WZ)^+ Z^\top W$ and $J=(\lambda\Delta)^{1/2} C$. Solve

$$
(I+JMJ^\top)t=JMq,\qquad r=M(q-J^\top t).
$$

These unnormalized scores have total cost D. Divide once after pooling the regions. The [implementation](../src/actx/even_bound.py) applies M by sparse solves and projects onto the controlled subspace. A tridiagonal difference operator preconditions the cumulative variables. [Direct tests](../tests/test_even_bound.py) check a dense edge solution, ties, relabeling and span restrictions. In the [optical preflight](../results/even_bound_design.csv) zero penalty recovers Z23. We fix the smallest U that keeps at least 60% of $D^2/\sum r^\top r$ before fitting sky slopes.

| Penalty | Information retained | U by stratum | U common | V in arcmin | Response at magnitudes ≥ 3 |
|---:|---:|---:|---:|---:|---:|
| 0 | 100% | .17538 | .00635 | 5.60 | 22.6% |
| 1 | 94.3% | .05465 | .00103 | 5.83 | 18.3% |
| 16 | 84.8% | .02090 | .00040 | 6.21 | 14.1% |
| **256** | **68.1%** | **.00827** | **.00019** | **7.08** | **9.5%** |
| 4096 | 41.0% | .00335 | .00010 | 9.10 | 5.7% |

The 240,474 equal-noise equivalents at λ = 256 have different leverage on the population than the 353,151 at λ = 0. The [angular wave diagnostic](../results/even_bound_wave.csv) finds 23% higher RMS gain to a 7.5′ wave and 33% higher gain to a 60′ wave. The estimator cannot protect against arbitrary compact sources, sign by magnitude interactions, other galaxy attributes or discontinuities.

## Results and sensitivity

[Four one-sided tests](../results/even_bound_threshold.csv) use the same regional t method as Z23. The variance of a slope is estimated from squared regional scores centered by each area's exposure times the pooled estimate, divided by $D^2$ with finite-count correction $G/(G-1)$ for G active areas. Contrasts retain paired contributions. The Holm adjustments apply to the four specified temperatures on a given grid. They do not account for previous exploration. The [regional sign audit](regional_errors.md) evaluates other error assumptions.

| Temperature and radius | Slope in nK ± SE | Holm p | Holm p allowing L = 100 nK | Simultaneous lower bound in nK before bias |
|---|---:|---:|---:|---:|
| B 1.5′ | 31.11 ± 12.11 | .0217 | .0262 | 3.78 |
| B 2.1′ | 21.27 ± 14.90 | .232 | .257 | −12.35 |
| T 1.5′ | 12.85 ± 31.17 | .681 | .700 | −57.52 |
| T 2.1′ | −11.78 ± 30.23 | .681 | .700 | −80.01 |

At 1.5′, explaining the entire B point estimate by this class of even trends alone needs $L\ge3.76$ μK per unit of magnitude. Applying the same sensitivity calculation to the one-sided simultaneous 95% Bonferroni lower limit gives 0.458 μK, or 19.58 μK for a single curve. This calculation needs reliable regional error estimates and no further biases. In nK units, a combined sensitivity line for the lower limit is

$$
0.008268 L + 7.078 K = 3.784.
$$

Already at L = 100 nK the remaining margin permits only 0.418 nK per arcminute of spatial variation. For that L with K = 0, two of nine sky partitions miss the .05 cutoff, including one very close to it (.050006). Recombining regions probes uncertainty under larger-scale dependence. It does not correct every source of dependence.

[Diagnostic fits](../results/even_bound_estimates.csv) using 9.5′ source clearance, a 6.1–10′ edge interval and a restriction to $|q|<3$ give B slopes 40.48 ± 13.98, 35.7 ± 12.0 and 31.0 ± 12.3 nK respectively. T remains uncertain. On the primary sample B minus T gives 18.3 ± 28.3 nK. The minimum-variance, CIB-constrained and triple Compton maps give −8.52 ± 3.62, −8.4 ± 4.1 and −2.2 ± 2.8 in $10^{-9}y$ per unit q. [Blackbody leakage](../research/ilc_transfer_plan.md) and the reduced bandwidth of the triple map limit interpretation.

### Are even trends visible?

![Fitted even components in temperature and Compton maps](../figures/even_curves.png)

*Common piecewise-linear component relative to zero, with regional pointwise 95% intervals. Positions are offset slightly for readability. The blackbody and Compton trends are measured on overlapping sky and share noise and foregrounds. [Vector figure](../figures/even_curves.pdf).*

Yes. The [curve fit](../src/actx/even_curve.py) is a separate least-squares diagnostic on the galaxy sample with the same nuisance span, a common signed slope and a common continuous spline in magnitude. Use the fixed knots in the figure with a constant extension beyond 4. The [fitted change](../results/even_curve_terms.csv) between magnitudes 0 and 1.5 at 1.5′ is **−106 ± 30 nK in B**, −12 ± 82 nK in T and **+38.1 ± 8.8 in $10^{-9}y$** in the standard Compton map. The CIB-constrained and triple estimates are +35.2 ± 10.2 and +4.8 ± 5.8 in the same units. Large proxy magnitudes may also trace rich environments. A fitted curve has no causal interpretation.

With each of the 43 groups of 18° withheld in turn, the [projected B contamination](../results/even_curve_bias.csv) from that common spline is +0.483 ± 0.124 nK for Z23 and −0.00044 ± 0.00056 nK for Z24. Training groups contribute to multiple fits and their influences are added before forming errors. The predicted changes are small even at zero penalty. This leaves open separate variations of the foreground in individual strata.

### Deliberate attacks on the estimator

[Ten simulations](../results/even_bound_noise.csv) use 16,384 draws each, the observed weights, the measured covariance of the two radii and two temperatures in each region, and independent Gaussian errors between regions. In most cases 25% of the variance is common within 7.5′ patches. Other cases include independent sites or random walks in magnitude with standard deviation 2 μK per square root unit. These error models are illustrative.

* The Z23 injection $-0.5\,\mu{\rm K}\min(q^2,9)$ produces +8.95 nK before and +0.008 nK after reweighting. A 50 nK sign step has zero gain in either fit.
* Use a separate trend in every stratum with L = 100 nK maximizing the original fit. The old bias is 17.54 nK and the new bias is 0.20 nK. The chance of any positive test passing rises to 42.8% in the old design without allowance for bias. Subtracting the stated bound reduces it to 4.0%. Attacking the new design directly gives it 0.827 nK bias as predicted, and a 4.2% family rejection rate after accounting for the bound.
* For a true 40 nK slope, B at 1.5′ has 96.7% power before reweighting and 88.5% after. This is conditional on the injected linear signal, fitting choices and simulated covariance.

### Are the slopes localized to the galaxy positions?

The [offset plan](../research/even_controls_plan.md) uses paired sky at opposite offsets in right ascension. Near offsets are 18, 24, 36, 48 and 60 arcmin in RA, of which at least two pairs spanning a factor of two must pass. Far offsets run from 90 to 1800 arcmin in RA with at least three passing pairs. Physical angular distances depend on declination. Refit the graph on each [common support](../results/even_offsets_support.csv), then use identical weights for the center and predictions. For a smooth foreground along RA, fitting the intercept of the pair means against squared offset exactly predicts the center through cubic order. Weights can be negative. The two extreme valid radii alone give squared weight sum at most $17/9$, so minimum-norm interpolation cannot exceed that limit.

For ordinary clearance and B at 1.5′, [center minus displaced predictions](../results/even_offsets_values.csv) give +38.32 ± 15.89 nK for the near mean, +41.11 ± 16.79 for the near interpolant (984,638 targets), and +30.11 ± 12.13 for the far mean (1,095,877 targets). All 12 positive tests across these three predictions and four temperature measurements miss the Holm threshold. Their smallest adjusted p is .08294. Signal dilution, residual sky and statistical fluctuation are possible. Stronger selection on offset eligibility changes even the central estimates, as the [mask experiment](mask_orientation.md) shows.

The apparent coarse-grid anomaly among 160 displaced-only controls is especially sensitive to an invalid small-sample calibration. See the [full error audit](regional_errors.md) before interpreting the original multiplier probabilities.

## Reproduction

Use the [guarded Z24 sequence](../research/storage.md). The [regional weights and cost summaries](../results/even_bound_regions.csv), [scores](../results/even_bound_scores.csv), [design checks](../results/even_bound_support.csv), [fit code](../src/actx/even_bound_stats.py), [simulator](../src/actx/even_bound_noise.py) and [offset builder](../src/actx/even_offsets.py) are kept with the study. All new stages use existing public inputs. Temperature entries in tables are in μK, Compton entries in $10^{-6}y$ unless otherwise specified.
