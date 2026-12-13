# A test with galaxies close on the sky and far apart in distance

**Z23 · ACT DR6.02 and DESI DR1 · 13 December 2026**

Can the correlation of microwave temperature with estimated galaxy motion survive a comparison restricted to neighbors a few arcminutes apart? At 1.5′ aperture radius we find **38.16 ± 6.68 nK per motion proxy unit** in the ordinary blackbody map. After allowing separate mean signals for the two estimated directions in each survey and redshift stratum the slope is **29.27 ± 10.45 nK**. The thermal SZ deprojected map supports the first result and is inconclusive on the second. We cannot attribute the association uniquely to ionized gas moving with galaxies.

The geometry introduces a statistical trap. These 3.87 million pairs contain only 1.11 million distinct galaxies. Treating the pairs as independent loses more than 40% of the expected standard error under simple galaxy noise. On the actual graph with simulated correlated sky, this gives **25.5%** probability of at least one false rejection across four nominally protected tests. An analysis using sky regions gives **4.2%** in the same experiment.

![Ordinary and thermal SZ deprojected sky response for eight graph choices and a density split](../figures/angular_pair_scores.png)

*Intervals are pointwise 95% t intervals from sky regions. The highlighted row uses 4.5–8′ pairs separated in radial distance by at least 250 comoving $h^{-1}$ Mpc. Orange also fits separate means by proxy sign. The bottom rows use disjoint groups of regions on the same primary graph. The panels have different horizontal scales. [Vector figure](../figures/angular_pair_scores.pdf).*

## What the comparison measures

The [Z1 observable](../research/velocity_plan.md) uses a signed, filtered neighbor count q at each luminous red galaxy (LRG) in $0.4<z<1.1$. Positive q indicates an excess of nearer neighbors. Its RMS is one per roughly 6° region. The response to the kinematic Sunyaev–Zel'dovich (kSZ) effect could be positive, but no velocity calibration is assumed. Measure a disk mean less an equal-area outer annulus mean on the [ACT+Planck maps](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html). B denotes blackbody temperature, T its thermal SZ deprojected counterpart. The two use shared observations. Temperatures in tables are μK and text uses nK per q unit with one standard error.

[Infall measurements](https://arxiv.org/abs/2511.23417) and [pairwise methods](https://arxiv.org/abs/2307.11894) target a mean velocity difference of physically related objects. We use the temperature difference between two widely separated galaxies to test the slope against **two separately assigned proxies**. The role of the second galaxy is to supply a comparison line of sight with similar angular position. Pairing bounds exposure to foreground gradients on the filtered sky. We make no assumption of independent velocities. The [plan](../research/angular_pair_plan.md) follows [Z18](velocity_magnitude.md) and [Z22](patch_velocity.md) on these same targets. This is a conditional method test after considerable exploration. There is no global discovery significance or priority claim.

Among 1,137,671 LRGs, exclude one exact zero q. Within each region form unordered pairs with great-circle separation $4.5\le\theta<8$ arcmin and $|\Delta\chi|\ge250$ comoving $h^{-1}$ Mpc. At 1.5′ the disks and outer annuli have disjoint ideal support within each pair. Beams, interpolation, sky correlations and reuse across pairs still matter. [Graph counts](../results/angular_pair_support.csv) give 1,109,099 contributing sites on 3,865,354 edges, mean separation 6.40′ and mean radial gap 554. The largest degree is 46, mean among active sites 6.97. The normalized pair product $2\sum q_i q_j/\sum(q_i^2+q_j^2)$ is 0.00018. Small measured cross-product does not ensure independence.

## A controlled trade between angular reach and repeated measurements

Use an oriented incidence matrix A with a +1 and −1 on each row. Define $h_e=2(5'/\theta_e)^2/(d_i+d_j)$ from endpoint degrees, $H=\mathrm{diag}(h)$ and $L=A^\top H A$. Fit an edge score a with unit response to q, zero response to nuisance matrix Z, and a penalty on the total weight on any galaxy. Within each 6° region, Z includes an intercept, radial bins of width 50 comoving $h^{-1}$ Mpc, position trends and survey classes. The second fit also includes mean terms for each combination of sign, 0.1 redshift interval and survey class as in Z18.

$$
\min_a\,a^\top H^{-1}a+\eta\|A^\top a\|^2,\qquad
a^\top A q=1,\qquad a^\top A Z=0 .
$$

The second term is proportional to variance under independent, equal-noise apertures. The first discourages large weights on long edges and at crowded sites. Set $\eta=1$. Applying the inverse quadratic form to the incidence matrix gives $HA(I+\eta L)^{-1}$, so the result can be computed using vertex solves. For $W=L(I+\eta L)^{-1}$, form

$$
v=q-Z(Z^\top WZ)^+ Z^\top Wq,\quad
f=HA(I+\eta L)^{-1}v,\quad r=A^\top f,\quad D=r^\top q .
$$

The total unnormalized cost is $\sum D$. Pool over regions before normalizing to obtain $a=f/\sum D$ and slope $\sum r^\top T/\sum D$ for a chosen temperature vector T. Projection and normalization remove the nuisance span even with disconnected graphs. [Tests](../tests/test_angular_pair.py) compare to direct edge solves, swap orientation, and cover empty graphs, isolated sites, redundant controls and longitude wrap. The [region summaries](../results/angular_pair_regions.csv) allow independent reconstruction of the main estimates. Columns mean_theta and mean_gap there store sums to be divided by the pair count. The largest region supplies 1.38% of radial exposure or 1.34% with sign. At equal independent noise, $(\sum D)^2/\sum r^\top r$ is equivalent to 921,904 or 353,151 original unit-noise measurements.

## Four planned tests and paired diagnostics

Use centered influence $g_b=(r_b^\top T_b-D_b\hat\beta)/\sum D$ for each of $m=216$ regions, with variance $m\sum_b g_b^2/(m-1)$ and a t reference on $m-1$ degrees of freedom. Use identical regions for paired differences. We also recombine the influences geographically and use 65,535 common random sign vectors on centered, scaled influences on the main grid. The latter is an approximate noise check. The implied exchangeability can fail for spatially correlated or asymmetric errors.

| 1.5′ controls | Map | Slope ± SE | Holm p | Regional signs, Holm p | Largest Holm t p across 9 grids |
|---|---|---:|---:|---:|---:|
| Radial and survey | B | 38.16 ± 6.68 | 7.34 × 10⁻⁸ | 0.000061 | 0.000022 |
| Radial and survey | T | 40.80 ± 16.78 | 0.0159 | 0.0141 | 0.0366 |
| Also sign | B | 29.27 ± 10.45 | 0.00836 | 0.00714 | 0.00836 |
| Also sign | T | 2.44 ± 26.82 | 0.464 | 0.465 | 0.468 |

[Slopes and paired differences](../results/angular_pair_estimates.csv) use a one-sided correction for these four positive responses. Larger grids run through 36° including shifts in grid origin. Relative to the original unpaired B, the radial change is −2.22 ± 2.97. Fitting sign as well changes the radial slope by −8.89 ± 8.14 for B and −38.35 ± 20.42 for T. The latter has unadjusted two-sided p = 0.062. The T change from the original unpaired value is −41.91 ± 21.18 (p = 0.049 unadjusted among many contrasts). With sign controls B minus T is 26.83 ± 24.21. Differences in information, noise and the redistribution of weight across galaxy populations could all matter. In the simulations below even a common 40 nK slope gives only 45% power for T with sign controls.

B with sign controls reaches 36.32 ± 11.25 when the aperture pairs can overlap (2.5–4.5′), compared with 32.94 ± 10.80 at 6.1–10′ and 35.39 ± 10.68 at 8–12′. Increasing clearance around known sources from 3.7′ to 9.5′ yields 28.80 ± 12.58. A radial gap of 450 yields 35.05 ± 11.41. Changing $\eta$ to 0 and 4 gives 27.66 ± 11.31 and 30.97 ± 9.97. T remains unresolved in the sign fits. The [density split](../results/angular_pair_density.csv) uses the target-weighted median regional degree 6.54 including isolated vertices. This diagnostic implementation was chosen after the main result. Dense minus sparse in B is 6.57 ± 13.40 with the radial controls, 6.75 ± 20.95 with sign. Regional density confounds environment and survey geometry. The test has limited power for both.

The larger 2.1′ aperture on the primary graph gives B at 34.29 ± 8.04 and 18.18 ± 12.92. Geometric overlap is possible here. At 1.5′ the minimum-variance Compton map gives −9.17 ± 2.00 and −9.21 ± 3.06 in $10^{-9}y$ per unit q. With the CIB constraint we see −7.12 ± 2.32 and −8.53 ± 3.60. The more constrained, limited-bandwidth triple map yields −1.70 ± 1.42 and −0.87 ± 2.36. Blackbody leakage into Compton estimates complicates interpretation as electron pressure. See the [transfer analysis](../research/ilc_transfer_plan.md).

## Which angular foregrounds could remain?

![Bound versus information and relative response to angular waves](../figures/angular_pair_locality.png)

*The left panel labels the four angular ranges and includes the other four variants. The right panel compares the primary range with the earlier patch estimator. [Vector figure](../figures/angular_pair_locality.pdf).*

For a post-aperture angular residual c satisfying $|c_i-c_j|\le K\theta_e$ on each chosen edge,

$$
|\Delta\beta| \le K\frac{\sum_e |f_e|\theta_e}{\sum D}
\le K\frac{\sqrt{(\sum_e f_e^2/h_e)(\sum_e h_e\theta_e^2)}}{\sum D}.
$$

This uses a [smoothness restriction](https://www.princeton.edu/~mkolesar/papers/cate.pdf) on the residual, with no independently measured bound on K. The first factors are 3.49′ and 5.60′. Accounting for the full B point estimates by such a field would require at least 10.93 and 5.22 nK per arcmin, respectively. These are necessary conditions using noisy point estimates. An individual galaxy foreground or short-distance jumps can escape them.

[Wave responses](../results/angular_pair_wave.csv) use the 32 Z22 directions and both quadratures of a continuous plane wave on the sphere. At minimum wavelength 60′ the radial and sign fits have respectively 0.16 and 0.36 times the original full LRG RMS gain. At 15′ the ratios reach 0.94 and 1.54. At 7.5′ they are 1.14 and 1.95. Short modes, especially in the sign-controlled fit, remain a serious weakness. These are finite-direction diagnostics of filtered sky, with no measurement of the actual contaminant amplitude.

## Why the pair count is misleading

![Naive and calibrated noise estimates and four-test family rejection rates](../figures/angular_pair_noise.png)

*Under the null, compare Gaussian errors with known covariance to estimates based on regions, independent galaxies and independent edges. Right bars give approximate 95% Monte Carlo error for 16,384 draws per scenario. [Vector figure](../figures/angular_pair_noise.pdf).*

For unit independent noise on **galaxies**, the correct numerator variance is $\sum_i r_i^2$. Ignoring the correlation of different edges sharing an endpoint gives $2\sum_e f_e^2$. The square root of the ratio (naive over correct) is 0.589 or 0.592. A separate calculation using individual residuals on the actual sky gives naive B standard errors of 3.72 and 6.03 nK, compared with 6.68 and 10.45 from regions.

For the [Gaussian simulations](../results/angular_pair_noise.csv), use observed B and T covariance per region and the joint score Gram matrices from the actual graph. Either assign independent draws at each site or place 25% of that variance in common 7.5′ patches. Summing weights per patch before applying the covariance gives the exact conditional score covariance. Draw the four scores together in each independent region, using the same random stream for different injections. Without a signal the family rejection rates using regions are 4.27% and 4.15%, compared with 24.83% and 25.49% for the independent-edge approximation. Galaxy-only errors happen to be close here. The simulated correlation lengths and Gaussian tails cover a limited noise model. Real sky can violate regional independence.

[Deterministic responses](../results/angular_pair_injections.csv) give exactly unit gain on q. A signal of $50\,\mathrm{nK}\,\mathrm{sign}(q)$ gives 38.11 nK with radial controls, essentially the observed B value, and zero with the sign controls. With the 25% shared-noise model and $25\,\mathrm{nK}\,q + 20\,\mathrm{nK}\,\mathrm{sign}(q)$, the sign estimates target 25 nK, with Holm power 69% on B and 23% on T. A pure 40 nK slope has 98% and 45% power.

An even function poses a more subtle problem. A deliberately strong foreground of $-0.5\,\mu\mathrm K\,\min(q^2,9)$ gives **+6.34 and +8.95 nK** on the two observed designs despite no physical odd response. Any positive test passes in 13.31% of the regional simulations with that foreground. These are genuine slope projections under conditional imbalance. No estimate of the actual foreground amplitude follows. Simultaneous control of magnitude, sign and angular gradients is a useful next test.

## Subsequent checks

[Z24](even_bound.md) tests the joint angular and continuous magnitude restriction on these galaxies. The [regional audit](regional_errors.md) checks the four positive tests with signs on raw scores, recomputing standard errors under the sharp sign-symmetric null. The original centered-sign checks above are approximate, particularly with few groups.

## Reuse

See the [guarded stages](../research/storage.md), [solver](../src/actx/angular_pair.py), [region builder](../src/actx/angular_pair_data.py), [inference](../src/actx/angular_pair_stats.py), [noise experiments](../src/actx/angular_pair_noise.py) and [density contrast](../src/actx/angular_pair_density.py). The data stage reuses existing aperture plates, checks original sky scores and stores only compact numerical summaries. The original fit agrees with the earlier table for B, T and B minus T at both radii. All angular graph variants use the original proxy normalization.
