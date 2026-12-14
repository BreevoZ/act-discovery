# Bounding an inverse profile prediction between assumed sampling rates

**Z37 and Z37b · 14 December 2026.** See [the survey findings](sensitivity.md), the [original specification](../research/sensitivity_plan.md) and the [post hoc extension to the stability boundary](../research/sensitivity_limit_plan.md).

## Assumed parent catalog

Use the observed [ACT and DESI moments](member_thinning_method.md), geographic separation in right ascension, fixed random catalogs and frozen eligibility. The [joint correction](inverse_method.md) follows the principle of inverse inclusion for **distinct** sources in a product. In the sensitivity model with retention p we put the optical weight of a hypothetical parent galaxy on the scale p times its observed survey weight. This keeps the expected density scale fixed in an experiment with inverse sampling weights. Use p times the parent template counts in the map model. Fitting free coefficients absorbs this template convention. The profile per original, unscaled parent source would have brightness p times the fitted coefficient.

Consequently every participating galaxy in the observed, inverse-weighted estimating equation has per-appearance weight scale one. A repeated appearance requires multiplication by p. The optical measurement O has distinct endpoints so has no extra terms. With $t=1-p$, the Gram, right side and projection to use in predicting the pair measurement are

$$
G_t=G-tD,\qquad b_t=b,\qquad K_t=K-tE.
$$

All quantities on the right are formed from the observed catalog. D is the sum of single-galaxy Grams after plane removal and E combines the two repeated endpoint projections, including their global random-mean correction. This is algebraically a continuation of the forward calculation to negative regularization. Statistical meaning comes from the sampling convention and [inverse moment argument](inverse_method.md). The equations are evaluated on one realization. Even under the assumed mechanism the prediction need not be unbiased. The calculation also has no information on the joint inclusion probabilities relevant for actual [DESI fiber assignment](https://arxiv.org/abs/2411.12025).

## A rational curve with many potential poles

Index by j the groups of test areas using the same remote training set. Add G, D and b over its training areas and sum K and E over the test areas in this group. Distinct groups can share training regions. For one optical selection and one map write

$$
P(t)=\sum_j(K_j-t E_j)(G_j-t D_j)^{-1} b_j .
$$

All original training matrices here are positive definite. Factor $G_j=L_j L_j^\mathsf T$ and diagonalize $L_j^{-1}D_j L_j^{-\mathsf T}=U_j\Lambda_j U_j^\mathsf T$. Then $V_j=L_j^{-\mathsf T}U_j$ has unit Gram in the original training metric. Let i run over every eigenvalue of each group, with $k_i,e_i$ the corresponding coordinates of $K_j V_j,E_j V_j$ and $d_i$ those of $V_j^\mathsf T b_j$. We obtain

$$
P(t)=P(0)+\sum_i\gamma_i \frac{t}{1-t\lambda_i},\quad
P(0)=\sum_i k_i d_i,\quad
\gamma_i=(k_i\lambda_i-e_i)d_i .
$$

The eigenvalues are nonnegative because D is positive semidefinite. The coefficients $\gamma_i$ may have either sign. Interior extrema are possible, and coarse grid values alone cannot bound the response. The trained Grams are all positive definite for $0\le t<1/\lambda_{\max}$. The maximum amplification of an inverse eigenvalue **in this metric** is $1/(1-t\lambda_{\max})$. It is separate from the condition number after normalizing individual columns to unit diagonal. See [eigenvalues](../results/sensitivity_spectrum.csv) and [column scaling and held-out gains](../results/sensitivity_pixel.csv).

### Numerical envelope

For $l\le t\le h$ inside the stable interval, each derivative term $\gamma_i/(1-t\lambda_i)^2$ is monotone with known direction. Sum the individual lower and upper bounds. If the resulting interval excludes a change of sign, use the endpoints for the extrema. Otherwise let S be the linear interpolation of P between l and h. A direct subtraction gives the identity

$$
P(t)-S(t)=(t-l)(t-h)
\sum_i\frac{\gamma_i\lambda_i}
{(1-l\lambda_i)(1-h\lambda_i)(1-t\lambda_i)} .
$$

Bound the sum by evaluating each signed term at its own extremal endpoint. The prefactor is in $[-(h-l)^2/4,0]$. Combine this with the range of the line S. The [algorithm](../src/actx/sensitivity_spectrum.py) bisects any unresolved interval whose bounds can still change the best attainable minimum or maximum beyond the requested tolerance. In [the tables](../results/sensitivity_limits.csv) the minimum and maximum are attained on the evaluated path. Lower and upper bound the continuous extrema. Abscissas give particular near-optimal locations, with no uniqueness assumption.

All calculations use double precision. The interval inequalities are analytic, with no directed floating-point rounding. The numerical stopping tolerances are $2\times10^{-10}$ in the table units (millionths of Compton y per expected anchor) for the central fits and $2\times10^{-8}$ for bootstrap fits. In units of $10^{-9}$ of y these are $2\times10^{-7}$ and $2\times10^{-5}$ respectively. Numerical checks against direct solves on the original grid have maximum error below $2\times10^{-17}$ in stored units. [Synthetic tests](../tests/test_sensitivity_spectrum.py) include a curve with an interior maximum, multiple training groups, constant curves, and rejection of matrices with inadmissible signs.

## Errors from sky geography

For each trial t on the grid, use $G-tD$ in place of G throughout the training derivatives of [Z35](member_thinning_method.md). The held-out projection derivative is the derivative for K less t times that for E, using those same training equations. Vary each optical mean term and denominator coherently. Compute the change relative to the original prediction by differencing scores before evaluating its error. [Directional finite differences](../results/sensitivity_derivative.csv) of the entire weighted fit, including both survey means, match the analytic derivatives of the observation to $9\times10^{-13}$ and of the prediction to $1.4\times10^{-12}$ or better. The held-out gain is the predicted reduction in pixel loss divided by residual sky power, using the corresponding corrected Gram and original right side and power.

Use 216 native 6° regions for the main scores and combine them into [eight additional partitions](../results/sensitivity_grid.csv). For each partition, sum the scores within groups. With n groups and centered contributions u, the variance estimate is $n\sum u_i^2/(n-1)$. Use Student reference with $n-1$ degrees of freedom. The 22 simultaneous measurements are the two y gaps on the 11 grid probabilities in the common 60′ model. Use both a Bonferroni limit and a common Gaussian multiplier for each geographic group over 39,999 realizations. Use the 95th percentile of the maximum absolute standardized shift. The two products are highly correlated. The minimum lower limit from this calculation is a statement about the **grid** under the score model.

For the [refit check](../src/actx/sensitivity_refits.py) recompute the entire set of moments including survey normalizations and remote training sets with cell weights of zero or one for deletion or multinomial multiplicities for resampling. Recompute the numerical envelope in every such fit. The [table](../results/sensitivity_refits.csv) gives quantiles and ranges of realized values, summaries of failures, the largest unresolved numerical tolerance and the number of crossings. For deletion the reported standard error includes the usual jackknife scaling. In that table the zero or end peak counts refer to the chosen near-optimal witnesses, so they need not exclude a nearly flat segment at an endpoint.

All geographic methods approximate independence of sufficiently large areas. Long-wavelength modes, foreground removal and spatially varying selection can breach it. Neighboring masks and pixels can be shared. Repeating a calculation with nested partitions cannot remove a common bias. The transfer models and the parent signal were developed in this survey, with no independent discovery data for the overall research sequence.

## What happens beyond the main range?

In Z37 we also followed the curves up to maximum inverse amplifications of ten and one hundred. For the ordinary 60′ count fit these correspond to 88.864% and 97.750% assumed loss. The corresponding maximum predictions are 6.213 and 9.690 in units of $10^{-9}$ of y. In both main y products, all six model paths stay below the observed value through the latter stress limit.

### Extending to the sky covariance boundary

For one map let C be its training power after removing planes. For a true collection of template and sky vectors, the augmented Gram must be positive semidefinite, so its Schur complement must satisfy

$$
G-tD-bb^\mathsf T/C \succeq 0 .
$$

Apply the same generalized eigensystem to $G-bb^\mathsf T/C$ against D in each training set. The earliest [failure threshold](../results/sensitivity_edge.csv) defines the end of this extreme test for this map. We check each map separately. This is a consistency criterion on *estimated* training moments. It is neither a necessary condition for noisy moment estimates under a valid inclusion probability nor a sufficient condition for admissibility of every individual spatial patch. A nonpositive held-out Gram can even give formal gains larger than one. Real pixel fits cannot explain more than 100% of the loss.

![Computed predictions through the stability boundary for three profile models](../figures/sensitivity_limit.png)

*The abscissa shows the largest inverse amplification in the original training metric, on a logarithmic scale. The curves stop at each model and map's augmented training boundary. Solid symbols show the path maxima, hollow symbols the first observed crossings. Curves for different designs at a common amplification generally correspond to different missing fractions. The right-hand shaded range was added after inspecting the first stress results. [Vector figure](../figures/sensitivity_limit.pdf).*

For a crossing the [implementation](../src/actx/sensitivity_extreme.py) traverses the intervals in order of increasing loss, excluding an interval only if its upper bound is too low. Refine the first unresolved region to a width of at most $2\times10^{-10}$ in t and use a bracketed root solver if the endpoint signs permit. A tangent without a computed witness would be marked unresolved. The [test](../tests/test_sensitivity_extreme.py) includes a function with two crossings. All main-selection cases resolve. At the specific maxima, endpoints and crossings, the largest difference from direct matrix solutions is below $4.9\times10^{-12}$ in the stored units.


| Main selection, ordinary y | Largest prediction through boundary | Retention at that peak | Retention at first crossing | Largest scaled condition number at crossing |
|---|---:|---:|---:|---:|
| 60′ count model | 13.246 | 1.306% | none | — |
| 3.7′ count model | 14.323 | 0.789% | none | — |
| Survey weight | 19.424 | 0.617% | 0.859% | 1,785 |
| Counts and survey weight | 52.275 | 1.593% | 1.594% | 2,370,654 |
| 60° separation in RA | 12.086 | 4.040% | none | — |
| 5′ cluster mask in training | 9.499 | 1.416% | none | — |

The target is 17.100, with the same $10^{-9}$ scaling as in [the main text](sensitivity.md). For the CIB-constrained map (target 17.150), the two weighted designs and the 3.7′ count design can reach the target at 0.982%, 1.603% and 0.898% retention respectively. The 60′ common model reaches just 14.770. These peaks and crossings are conditional on the survey moments, with no error analysis accompanying the extension to these ill-conditioned fits.

For [specific cases](../results/sensitivity_extreme.csv) we also measured the contribution of the largest absolute signed term by test area and by training set. At the joint ordinary-y boundary, **one geographic cell contributes 37.14 out of 52.27**. The largest Euclidean norm of the coefficient vectors, multiplied by p to get the parent scale, is 990.4 here versus 52.9 already at the first crossing. The positive-definiteness condition alone allows a highly concentrated, poorly conditioned solution.

For a fit $\beta_g$ evaluated in held-out area g, use

$$
H(M)=\frac{\sum_g \beta_g^\mathsf{T}(2b_g-M_g\beta_g)}{\sum_g C_g}.
$$

The formal corrected loss reduction uses $M_g=G_g-tD_g$. Using the original $M_g=G_g$ instead applies the fitted coefficients unchanged to the observed pixels. The two refer to different template populations. This latter check illustrates how unstable the fitted coefficients become, without judging the unknown parent population. At the peak of the common ordinary-y path the former gain is +1.28%, the latter −67.1%. At the boundary of that same path the formal gain is 22.65 **times** the measured sky power. The scaled training condition number exceeds 360,000. At the first joint crossing the two gains are +50.6% and −715.8%. Neither equality of a single statistic nor mutual consistency of each remote training Gram ensures a useful sky reconstruction.

The [sampled paths](../results/sensitivity_path.csv) only serve to plot the response. Use the optimization tables for limits, including the narrow peaks. Reproduction commands are in the [storage notes](../research/storage.md). All calculations reuse the compact project moments.
