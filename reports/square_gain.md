# How a regional optical projection affects a galaxy–microwave measurement

**Z25b, 13 December 2026.** In [the label experiment](velocity_square.md) the pooled coefficient of the distinct-neighbor variable X passes four LRG Compton tests. All four miss with separate adjustments for the repeated-neighbor variable D in each area. Both adjust for the same sky position, radial distance, observing class, sign and linear score. A change in precision alone would be a poor explanation. At 1.5′ and in billionths of y the two results are 3.542 ± 1.158 and 2.120 ± 1.186. Their **paired difference is 1.422 ± 0.250**, substantially more precise than either estimate alone.

This follow-up was chosen after seeing both estimates. [Protocol](../research/square_gain_plan.md), [algebra and optimizer](../src/actx/square_gain.py), [individual-region table](../results/square_gain_regions.csv). The idea that pooled slopes can mix different kinds of variation has a large statistical literature, including [random-slope specifications](https://www.tandfonline.com/doi/abs/10.1080/00273171.2023.2174490). The calculation here isolates the one additional measurement in a given spectroscopic design and asks how large a change in local galaxy response can reproduce the ACT coefficients.

## The part of X that can come from arbitrary gains on D

Let $X_g,D_g$ denote the two optical vectors in area g after the ordinary nuisance adjustment. Write

$$
w_g=D_g^\top D_g,\qquad s_g=\frac{D_g^\top X_g}{w_g},\qquad
r_g=X_g-s_gD_g,\qquad W=\sum_g w_g.
$$

With $\bar s=\sum w_gs_g/W$ and $h_g=s_g-\bar s$, define $H=\sum w_gh_g^2$ and $I=\sum r_g^\top r_g$. The vector $r_g$ is orthogonal to $D_g$ in each area. The residual of X after adjusting for **one** common D column is $r_g+h_gD_g$. Consequently, for an aperture vector y,

$$
\widehat x_{\rm local}=\frac{\sum r_g^\top y_g}{I},\quad
\widehat x_{\rm pool}=\frac{I\widehat x_{\rm local}+\sum h_gD_g^\top y_g}{I+H}.
$$

Adding the single optical regressor $h_gD_g$ to the pooled model gives exactly the local result. This follows from the two orthogonal components above. Any other extra D profiles have no effect on that point estimate once this regressor is included. The vector of area-specific nuisance coefficients need never be estimated. The construction assumes positive D information and positive I and H. At H = 0 the two approaches already coincide. The code verifies the equality and its area influences and compares to a direct fit with all area interactions on synthetic data.

Another expression uses $a_g=D_g^\top y_g/w_g-s_g\widehat x_{\rm local}$, the D coefficient after the common estimated X effect has been removed. Then

$$
\widehat x_{\rm pool}-\widehat x_{\rm local}
=\frac{\sum w_gh_ga_g}{I+H}.
$$

A variation in the actual X response across areas can contribute too. Even without any systematic D variation this is a noisy estimated contrast. The estimator comparison alone cannot identify a cause.

![Normalization and the aperture response versus the optical coupling](../figures/square_gain.png)

Each LRG area has one point with size proportional to $w_g$. Dark points show weighted means in seven equal-count groups of areas. The dashed vertical line marks $\bar s$. The fitted line in the second panel uses all areas and their optical weights. Its slope times the weighted standard deviation of s gives 0.08558 micro-y per unit D. Multiplication by $\sqrt{WH}/(I+H)=0.016615$ gives the observed shift. [PDF](../figures/square_gain.pdf)

## How much of the observed result moves?

In the LRG sample H contributes just 4.690% of pooled partial information under equal independent noise. The two terms in the pooled numerator, divided by the pooled denominator, give +2.020 and +1.521 in billionths of y at 1.5′. Removing the second and changing the normalization moves the estimate down by 40%. The [paired tests](../results/square_gain_paired.csv) include both denominator derivatives. Each area's weight is perturbed simultaneously in both models. Error bars are one regional standard error. Leave-one ranges refit both models.

| Survey | Map | Radius | Pool minus local | Holm 12 |
|---|---|---:|---:|---:|
| LRG | y | 1.5′ | +1.422 ± 0.250 | 4.19 × 10⁻⁷ |
| LRG | y | 2.1′ | +1.752 ± 0.242 | <10⁻⁹ |
| LRG | CIB deprojected | 1.5′ | +1.466 ± 0.299 | 0.000017 |
| LRG | CIB deprojected | 2.1′ | +1.630 ± 0.268 | <10⁻⁶ |
| CMASS | y | 1.5′ | +1.340 ± 0.379 | .00389 |
| CMASS | y | 2.1′ | +1.671 ± 0.469 | .00389 |
| CMASS | CIB deprojected | 1.5′ | +1.040 ± 0.420 | .0712 |
| CMASS | CIB deprojected | 2.1′ | +1.567 ± 0.525 | .0198 |
| ELG | y | 1.5′ | +0.192 ± 0.109 | .299 |
| ELG | y | 2.1′ | +0.206 ± 0.135 | .299 |
| ELG | CIB deprojected | 1.5′ | +0.237 ± 0.132 | .299 |
| ELG | CIB deprojected | 2.1′ | +0.171 ± 0.139 | .299 |

For the 1.5′ LRG y contrast the deletion range is +1.356 to +1.466. Its adjusted p spans about 4 × 10⁻⁷ to .00195 over nine geographic groupings. Within the original grid the change remains +1.333 ± 0.290 on the strict sky and +0.900 ± 0.183 with two additional crowding controls. The [geometry](../results/square_gain_support.csv) and [optical profiles](../results/square_gain_profiles.csv) point to normalization as a practical sensitivity. The area RMS σ of the projected score before normalization correlates .921 with s under the D weights. Including a D times σ² coefficient yields 2.126 ± 1.179 for X. This interaction permits a common response to an unnormalized D as well as the standardized one. Interactions with σ, inverse mean D, or inverse population dispersion of D give 2.082, 2.084 and 2.111 respectively. The similar answers are expected from their alignment. These alternatives use the same galaxies and sky.

## How much variation in D alone could reproduce the result?

Suppose a noiseless signal is $y_g=\delta_gD_g$ and the weighted RMS dispersion of the gains is at most R. The local X estimate is exactly zero. Cauchy–Schwarz bounds the absolute pooled coefficient by $R\sqrt{WH}/(I+H)$. Equality holds for variation proportional to h. Matching both pooled coefficients fixes the weighted mean gain to $\sum D_g^\top y_g/W$ and the covariance with s to $(I+H)\widehat x_{\rm pool}/W$. No measured sky profile or catalog physics constrains the gains in this exercise.

At LRG 1.5′ the mean gain must be 0.1370 micro-y and the minimum dispersion 0.2132. To impose nonnegativity as well, normalize weights to sum to one, divide the gain by its fixed positive mean and minimize the mean square of these relative gains. Their weighted mean must be one and their weighted mean times s must equal $\sum X_g^\top y_g/\sum D_g^\top y_g$. This target must be in the convex hull of s. With two equality constraints the optimum is the positive part of an affine function of s, by the quadratic stationarity and complementary slackness conditions. The code removes inactive areas, checks both constraints and tests against a generic constrained optimizer. A boundary target requires all weight on tied extremal areas.

A nonnegative witness exists. Its minimum coefficient of variation is 1.702, its peak is 8.60 times the mean and only 116 of 216 areas have nonzero gains. Matching the entire measured X coefficient solely through this mechanism requires a considerable variation. It matches **two pooled numbers only**. It predicts zero for the local X statistic and does not reproduce the rest of the sky. The calculation gives no lower limit on the true gain dispersion in noisy data. Rows in the witness table with a nonpositive measured D score have no positive-mean construction. Other maps, especially the blackbody map with its opposite thermal response, need not have nonnegative D slopes in the first place.

## Falsification with actual survey geometry

[Injection code](../src/actx/square_gain_mock.py) and [all draws summarized](../results/square_gain_mock.csv). With iid Gaussian aperture error of standard deviation 2 micro-y, generate independent regional noises along D and r, then reconstruct the X score from the two projections. Eight designs use 8,192 trials each on each survey. For an area D coefficient with mean 0.12 micro-y and 50% weighted fractional RMS, choose an aligned nonnegative gain proportional to the positive part of a linear function of s. Under independent centered random lognormal gains use a log scatter of 0.5. The table gives two-sided single-test 5% rejection rates under a physical model with zero X term. The largest binomial standard error here is 0.43 percentage points.

| Design | LRG pooled | LRG local | CMASS pooled | CMASS local | ELG pooled | ELG local |
|---|---:|---:|---:|---:|---:|---:|
| Independent random D gains | 5.09% | 5.19% | 4.94% | 5.03% | 4.65% | 4.70% |
| Aligned nonnegative D gains | 13.50% | 5.04% | 6.41% | 5.30% | 18.26% | 5.14% |

The aligned signal gives a **nonzero pooled linear projection**. In that model a rejection can be correct for the pooled estimand and still mislead if interpreted as evidence for an independent X mechanism. These simulations quantify the difference under controlled examples. They do not calibrate real ACT noise. Regional sensitivity, conditional sign tests, cluster masks and direct-kernel alternatives are in [the companion report](velocity_square.md).
