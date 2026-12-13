# Why a displaced ACT control can look significant on almost every randomized sky

**Z24c–e · Regional uncertainty audit · 13 December 2026**

In the largest test here, we can reverse the sign of every region's data in every possible combination. **Every one of 65,536 distinct absolute maxima would trigger the old 5% alert.** The reason is a hard upper limit in the reference distribution combined with noisy errors, many controls and few regions. This is an exact statement about one coarse partition of the original Z1 measurements. The results on the native large sample are much less affected.

The [Z24 temperature study](even_bound.md) prompted this audit. One strict, displaced, CIB-deprojected Compton measurement at 1.5′ reached $|t|=5.986$ when grouped at 36°. An original [fixed multiplier test](../results/even_offsets_max.csv) gave a family probability of about 0.000061. Under a sharp joint sign-symmetry null, recalculating the error for every sign pattern gives **.1364** instead. This result gives no compelling evidence for displaced gas or foreground structure. It also does not establish that the sky is clean.

![The false alert rate approaches unity for the original multiplier in the smallest partition. A mathematical floor appears even with equal Gaussian regions.](../figures/even_calibration.png)

*Left, 2,048 null realizations of the 160 ACT controls at fixed regional amplitudes, by grid. Right, a lower bound on false rejection from the support of the original reference under independent normal draws with equal exposures. [Vector figure](../figures/even_calibration.pdf).*

## What was being tested?

The [first protocol](../research/even_calibration_plan.md) addresses a joint global null across 160 displaced controls. There are 20 displacements or predictions, two radii and four maps. All are measured at the original galaxies' redshifts, with sky positions shifted in right ascension. The [second protocol](../research/even_transfer_plan.md) uses prior control sets and central estimates. The [Gaussian](../research/even_gaussian_plan.md) and [sign-bias](../research/even_sensitivity_plan.md) experiments test assumptions of the calibration. The programs and results of the earlier checks remain available.

This is an audit of the fixed-error algorithm in this repository. It has no direct implication for other ACT measurements or every use of wild bootstrapping. Relevant background includes [randomization under approximate symmetry](https://home.uchicago.edu/amshaikh/webfiles/weakrand.pdf), [few-cluster inference](https://arxiv.org/abs/2102.09058), [cluster leverage](https://journals.sagepub.com/doi/abs/10.1177/1536867X231212433) and [survey covariance validation](https://academic.oup.com/mnras/article/396/1/19/1239854). We do not claim invention of sign randomization, re-estimating a standard error, or finite support of a distribution of sign sums.

For one control with G active groups, let $y_g$ and $d_g$ be the regional score and exposure divided by total exposure. Thus $\sum d_g=1$. Let $b=\sum y_g$, $u_g=y_g-d_g b$, and $s^2=G\|u\|^2/(G-1)$. We wish to compare $|b/s|$ to a reference, simultaneously for many controls. The same sign acts on every control in a region. Missing groups have zero score and exposure.

* **Fixed error.** The [original method](../src/actx/shift_stream.py) perturbs centered influences and uses $|\epsilon^\top u|/s$. For any signs the reference is bounded by $\sqrt{G-1}$, by Cauchy–Schwarz. This also holds for the maximum with G replaced by the largest active group count. The observed statistic has no such upper bound. More multiplier draws cannot fix that mismatch.
* **Refitted error.** Under the joint sharp null assume the raw vectors are invariant under independent flips of whole groups, conditional on the fixed design. Form $b_\epsilon=\epsilon^\top y$ and $s_\epsilon^2=G\|\epsilon\odot y-d b_\epsilon\|^2/(G-1)$. Compare to the maximum of $|b_\epsilon|/s_\epsilon$.
* **Raw score.** Use $R_\epsilon=|b_\epsilon|/\|y\|$ in both observed and randomized samples. This is bounded on both sides of the comparison. For equal exposures and the same group count the refitted absolute t is $R_\epsilon\sqrt{(G-1)/(G-R_\epsilon^2)}$, increasing in R. Unequal exposure breaks this equivalence.

Use ties inclusively. Enumerate up to 18 groups (modulo a common reversal for absolute maxima). Otherwise include the identity with random draws. This tests a global null under sign invariance. It gives no general strong error guarantee for arbitrary mixtures of nonzero and null columns. Physical sky can be asymmetric, continuous across regions or contaminated by a common mode. Sharp sign tests and a zero population mean are different hypotheses.

## The actual conditional experiment

On the [nine grids](../results/even_sign_grids.csv) the refitted family probability ranges from .0698 to .521 for the displaced Z24 family. At 6° it is .210 from 65,535 signs plus the identity. At 36° the fixed reference has 95th percentile 2.61 while the exact refitted value is 6.77. A raw-score p of .044 at one 18° grouping rises to .397 if selecting across the nine grids. [Per-control results](../results/even_sign_family.csv) show the changing identity of the maximum.

We take each original absolute group vector up to a shared sign, repeatedly assign signs to generate data under that conditional null and then recompute the original test. The [size experiment](../results/even_sign_simulation.csv) gives the following rates of at least one rejection at 5%. Its refitted and raw columns check implementation and finite draw effects within an assumed symmetry model. They cannot verify the model itself.

| Groups | Fixed | Refit | Raw score | Bonferroni t |
|---:|---:|---:|---:|---:|
| 216 | 8.98% | 4.83% | 4.83% | 4.98% |
| 43 | 42.38% | 4.35% | 4.69% | 8.94% |
| 16 | 99.56% | 4.83% | 5.42% | 34.96% |

At G = 16, 59.56% of the absolute maxima are above even the *highest possible* fixed reference. A further problem is that its typical critical value lies well below that ceiling.

## Transfer to previous ACT and Planck controls

The [combined audit](../results/even_sign_transfer.csv) reconstructs 2,736 shifted-only tests across five families. The maps, samples and offset choices differ. Several share galaxies and ACT data. We compute the maximum separately for each family and the same three geographic scales. For 36° an [independent enumeration](../src/actx/even_sign_direct.py) explicitly constructs every signed regional residual, separately from the faster quadratic calculation. Both agree. The [enumeration table](../results/even_sign_direct.csv) records the range over the entire conditional orbit.

| Case | Tests | 6° fixed p | 6° refit p | 36° sign vectors after reversal | 36° minimum maximum | Ceiling | 36° refit p |
|---|---:|---:|---:|---:|---:|---:|---:|
| Z1 ACT | 1,536 | .550 | .722 | 65,536 | **4.224** | **3.873** | .125 |
| Z5 Planck | 16 | .607 | .649 | 512 | 1.793 | 3.000 | .627 |
| Z18 ACT | 512 | .566 | .681 | 32,768 | 3.212 | 3.873 | .283 |
| Z19 ACT | 512 | .560 | .677 | 65,536 | 3.313 | 3.873 | .324 |
| Z24 ACT | 160 | .137 | .212 | 32,768 | 2.520 | 3.873 | .136 |

Z24's new 6° Monte Carlo p differs slightly from the preceding .210 because of a different stream. All five original fixed-error 36° p values hit 1/16,384. With Z1 there are 17 groups in the union of samples and at most 16 active for any one measurement. Its **smallest** possible maximum exceeds the largest allowed reference by 0.351. This conclusion holds for the measured absolute vectors, irrespective of which of the 17 signs are positive. It is a failure under an explicit null model, with no need for a rare random draw to see it. We retain the original tables to make the distinction auditable.

![Full ranges of sign maxima on each family and sensitivity of the central blackbody p value to sign imbalance](../figures/even_sensitivity.png)

*Left, the line spans the whole absolute sign orbit. A value above one exceeds the largest possible fixed-error reference. Right, six-degree central measurement, with nuisance slopes L in nK per magnitude and K in nK per arcminute. The horizontal dashed line marks .05. [Vector figure](../figures/even_sensitivity.pdf).*

## How general is the effect?

With G equal groups and p mutually independent standard normal columns, each ordinary t has $G-1$ degrees of freedom. If any column exceeds the fixed error ceiling in absolute value, rejection is inevitable at conventional levels with enough draws. Hence the [minimum family rejection probability](../results/even_gaussian_floor.csv) is

$$
1-[1-2\,\Pr(t_{G-1}>\sqrt{G-1})]^p.
$$

At G = 16 and p = 160 this alone is **21.37%**. The actual errors are larger. [Fresh simulation](../results/even_gaussian_simulation.csv) uses 1,536 datasets and 511 new signs per dataset. For independent normal columns at G = 16 the fixed method rejects 8.5%, 27.9% and 78.5% for 1, 16 and 160 tests. At p = 160 the last rate is 78.5 ± 1.0% versus 4.4 ± 0.5% with refitting (Monte Carlo SE). Under the same null, increasing G to 43 and 216 gives 23.4% and 7.2% fixed. Holding columns independent and replacing equal exposures with the empirical values in 16 groups raises fixed rejection to 99.74% and Bonferroni t to 35.2%. Refitting yields 5.0%. This demonstrates failure without any real foreground.

Correlating columns using the observed raw score template, the 16-group empirical exposure simulation gives 98.1% fixed and 5.3% refitted. We also [repartition](../results/even_gaussian_grids.csv) the 216 cells by recursive geographic bisection balancing mean optical exposure across controls. Median effective groups $1/\sum d_g^2$ rise from 7.62 to 15.86. Fixed rejection is still 64.5%. Bonferroni t falls from 30.1% to 4.4%. The [actual family](../results/even_gaussian_controls.csv) has refitted p = .227 on this balanced grid, with observed maximum 3.73.

**When refitting fails.** With centered squares of correlated Gaussians the refitted test rejects 83.7% even though population means vanish. With a common Gaussian perturbation of one nominal standard error in the pooled estimate, refitted rejection is 28.2%. Oracle whitening with the true rank-one covariance restores 4.6%. Assuming half or 1.5 times the correct shared amplitude gives 16.9% or 0.9%. These are deliberate counterexamples to relying on the sign test without a model. No estimate of this common mode in the ACT sky is supplied.

We checked for warning signs in the [observed 6° controls](../results/even_sky_checks.csv). Eighteen joint checks combine sign balance, tail sign, cubic asymmetry and angular correlation diagnostics, using common signs across outcomes. Minimum raw p is .0509 and minimum Holm p .916. These tests have limited power. A lack of rejection cannot demonstrate the assumed independence or symmetry, particularly for the central measurements.

## What survives in the central measurements?

We [revisit four positive tests per family](../results/even_sign_central.csv), with individual one-sided sign tests and Holm within each family. The selection of these families and repeated reuse of the sky preclude a global discovery claim. Here are the main B results at 1.5′. For Z19 the first row uses LRG targets with external tracers and the second reverses the target roles.

| Study | nK per proxy unit | 6° refit p | 6° raw p | Largest refit p on 9 grids | Largest raw p |
|---|---:|---:|---:|---:|---:|
| Z18 matched | 34.84 | .0021 | .0018 | .0269 | .0433 |
| Z19 red | 23.24 | .0179 | .0180 | .0491 | .0553 |
| Z19 reverse | 17.10 | .0322 | .0325 | .145 | .133 |
| Z23 radial | 38.16 | .000061 | .000061 | .0074 | .0084 |
| Z23 sign | 29.27 | .0085 | .0079 | .0265 | .0359 |
| Z24 | 31.11 | .0242 | .0230 | .0597 | .0603 |

For T in the radial Z23 case the largest adjusted refit p is .0405. The Z23 sign fit has refit p = .466 at 6°. Z24's largest refit p changes from .0597 to .0296 when comparing the two [16-group partitions](../results/even_gaussian_central.csv). The automated partition used exposures alone, but this choice was investigated after seeing sensitivity to the original grouping.

### Sensitivity to imperfect sign symmetry

For a single coordinate, condition on **all** noise magnitudes and the design. In a fixed ordering of groups, suppose the conditional probability of the next positive noise sign given all earlier signs is bounded by $\pi=\Gamma/(1+\Gamma)$. There is no claim that this assumption holds. Inspired by [sensitivity analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC3416023/) and [signed ranks](https://arxiv.org/abs/1904.08895), Γ describes regional sign odds here. It is unrelated to a randomized treatment assignment.

Let $X_g=Y_g-D_g\beta_0-C_g$ for unscaled scores Y, exposures D, a common null upper slope $\beta_0$ and regional upper bounds C on additive bias. For Z24, C sums the stratum transport and angular edge bounds in each region, scaled by L and K. Test with independent *comparison* signs of probability π,

$$
p_\Gamma(X)=\Pr_\pi\left(\sum_g \epsilon_g |X_g|\ge\sum_g X_g\right).
$$

For every fixed comparison vector, $x-\epsilon |x|$ is nondecreasing in x. Thus $p_\Gamma$ decreases coordinatewise. Under the composite null the inputs are bounded above by the noise in every region. Couple the true noise signs and the comparison signs sequentially with the same uniforms. Conditional on the magnitudes, the comparison signs dominate and their own inclusive upper tail is super-uniform. This justifies conservatism under the stated sign cap, even with nonpositive shifts. It does not establish the cap for any particular grouping. The sign assumption need not transfer to a different partition. Using only a bound on the **total** contaminant would also be insufficient.

The [probability evaluator](../src/actx/sign_limit.py) counts negative sign subsets of total absolute weight at most the observed negative mass. At up to 26 groups it uses exact comparisons of binary input values and counts by cardinality. For larger grids directed rounding of signed inputs, the monotonicity above and [integer-weight convolution](../src/actx/sign_limit.cpp) give two probability estimates bracketing the discretization error, with floating-point padding. The resolution is refined near .05. These are numerical bounds under a statistical model.

[Holm upper endpoints](../results/even_sign_bias.csv) for the Z24 B measurement at 6° give .02228 at Γ = 1, .04550 at 1.05 and .08479 at 1.10. The latter allows a positive conditional probability as high as 52.38%. For L = 100 nK, K = 0 and Γ = 1.05 the upper endpoint is .05410. With Γ = 1, L = 100 nK and K = 0.5 nK per arcminute it is .05761. Even mild departures matter. The Z18 B result tolerates Γ = 1.20 at 6° with zero bias (.04941). This comparison is conditional on different estimands and nuisance restrictions.

## Reuse and limits

See the [guarded sequence](../research/storage.md), [central testing](../src/actx/even_sign_central.py), [sign orbits](../src/actx/even_sign.py), [control reconstruction](../src/actx/even_sign_transfer.py) and [Gaussian model](../src/actx/even_gaussian.py). Preserve the older native tests as a historical record. For a new simultaneous sky test check the attainable support, actual leverage and power under failures of sign symmetry. A new set of independent sky or instrument splits would be particularly valuable. Calibrating a conditional orbit on data from the same experiment cannot supply that independence.

A [prospective calculation with known group exposure](regional_floor.md) shows how much of the calibration problem can be predicted from the footprint and weighting under explicit noise assumptions.
