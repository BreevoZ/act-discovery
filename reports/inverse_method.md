# Correcting a profile regression and a three-point prediction together

**Z36 · Derivation and implementation · 14 December 2026.** [Study design](../research/inverse_plan.md) and [experiment](inverse.md). The target is the prediction from the observed DESI catalog on the measured ACT sky, before additional random losses. We use the survey, weight, photometry, profile and geographic definitions of [Z35](member_thinning_method.md) throughout.

## Why a single correction can be worse

Consider a model that predicts a microwave sky by adding an angular profile at each galaxy's position. Fit the brightness coefficients in distant sky regions. Then measure a compensated galaxy-pair statistic on the modeled map. The **same catalog** enters the training inputs, the test-patch source maps and the two optical legs of the statistic. Randomly retaining only part of the catalog changes all four appearances.

Use G for the training Gram matrix, b for the training sky products and K for the projection of the survey operator onto the test-patch profile basis. Let D be the training matrix restricted to a single real identity on both sides, summed over identities. Let E be the test projection restricted to a template source equal to a real endpoint, summed over the two possible roles. These two events are mutually exclusive because the two optical endpoints are separated by at least 3′. Include plane removal in G, D and b and the full random-sky mean in K and E.

Suppress the geographic labels. Each patch contributes $K G^{-1} b$ to the desired total. At half retention, weight each real appearance twice. For each patch, the [exact calculation](member_thinning_method.md) gives

$$
\mathrm E\widehat G=G+D,\quad \mathrm E\widehat b=b,\quad
\mathrm E\widehat K=K+E.
$$

Thus the predictions **evaluated at the mean moments** are

| Correction applied | Prediction |
|---|---|
| Neither | $(K+E)(G+D)^{-1}b$ |
| Only on the training side | $(K+E)G^{-1}b$ |
| Only on the test side | $K(G+D)^{-1}b$ |
| Both | $K G^{-1} b$ |

The first expression admits partial cancellation. Comparing the second and third to the fourth is important even when the first and fourth are numerically close. Next ask whether these corrections can be computed in a single realization, when only retained sources are available.

## Counting distinct identities

For any product with a set U of distinct real identities, the appropriate multiplier is

$$
\frac{\mathbf 1\{\text{all of }U\text{ retained}\}}{\pi_U},
\qquad \pi_U=\Pr(\text{all of }U\text{ retained}).
$$

The expectation is 1 as long as $\pi_U>0$. The empty set has multiplier 1. Fixed random catalogs can be included in the products at no sampling cost. Under independent Bernoulli sampling $\pi_U=\prod_{i\in U}p_i$. Counting each appearance of the same galaxy separately in this probability is incorrect. For common retention probability p a product with one repeated real identity has been upweighted by an extra $1/p$, which is removed by multiplying it by p. Hence for this survey operator the corrections are

$$
G^\star=\widehat G-(1-p)\widehat D,\quad
K^\star=\widehat K-(1-p)\widehat E,\quad
b^\star=\widehat b.
$$

Both hatted repeated terms use the **retained** sample, with its usual $1/p$ weight per appearance. For instance $\widehat D=\sum_{i\text{ retained}} X_i^t\Pi X_i/p^2$ for the plane-residualized Gram. With unequal independent probabilities use $1-p_i$ on each repeated term separately. For correlated sampling, estimating G requires joint inclusion up to order two and estimating K up to order three. The two optical endpoints alone need up to order two. If the probability vanishes, no such design-based multiplier exists for that term. The centering used here obeys the same algebra because the random denominator and the eligibility weights are external constants. A normalization obtained from the new real data could introduce additional ratio errors.

There is a well-developed precedent in [pairwise inverse inclusion for galaxy clustering](https://arxiv.org/abs/1703.02070) and a [more general probability-weighting formulation](https://arxiv.org/abs/1912.08803). Indefiniteness after correcting regression moments is also a known issue in [regression with missing inputs](https://arxiv.org/abs/1109.3714). Here the missing entity is a whole source, with a column footprint on many pixels. We apply one sampling model to both the profile regression and its optical test operator, and measure their interaction in a geographic prediction. This specific application is the methodological proposal. Actual [DESI fiber allocation](https://arxiv.org/abs/2411.12025) can correlate retention among nearby targets and is outside the independent design.

## When unbiased moments fail to deliver a good fit

The [exhaustive calculation](../src/actx/inverse_enumeration.py) uses 12 geometries with seven real sources, 19 pixels, five template columns, three nuisance plane columns, and a fixed random reference. Signed weights and source profiles are generated with continuous random coefficients to stress the algebra. These examples need not resemble a real survey. Each includes one unrelated pixel field and one true linear combination. For each design we integrate all masks of positive probability and compare the corrected matrices with their census values before inverting. The [table](../results/inverse_enumeration.csv) also gives the prediction averaged over only those realizations with a positive corrected Gram. This last operation conditions on the sample and generally changes the estimand.

| Design | Maximum error in mean corrected G | Maximum error in mean corrected K | Mean probability of a negative eigenvalue |
|---|---:|---:|---:|
| Every source included | 0 | 0 | 0 |
| Independent half sampling | $8.6\times10^{-14}$ or less | $2.6\times10^{-13}$ or less | .740 |
| Independent probabilities from .2 to .8 | $1.2\times10^{-13}$ or less | $6.9\times10^{-13}$ or less | .622 |
| Shared high or low probability, using marginal corrections | 29.6 | 240.1 | .592 |
| Exactly one observed | 94.5 | 301.3 | 0 |

Errors are maximum absolute differences in arbitrary units across the matrix and the 12 geometries. Numerical positivity uses a minimum eigenvalue above $10^{-9}$. For half sampling, an empty sample occurs with probability 1/128. In the first geometry the full value 44.97 is exactly recovered at the corrected **mean moments**, while averaging the predictions from only the positive definite realizations gives −270.82.

In the correlated example a fair coin globally chooses .22 or .78, followed by independent retention at that rate. Every source still has marginal chance .5. Two distinct sources have joint chance .3284, and three distinct sources have chance .2426. Using the correct joint probabilities restores both means in this example to within $6.3\times10^{-13}$. In the one-source case the zero-probability pairs and triples are omitted even by this construction. All seven eligible fits can be positive definite while the projections are biased.

## Retained sources in the actual survey

The [mask pairs from Z35](member_thinning_method.md) use signs $s_i=\pm1$, with zero for random positions. The design weight of a real galaxy in half q is $1+q s_i$ for $q\in\{-1,+1\}$. All 16 pairs are independent. The optical measurement and initial projections use the normalizations, masks and local support of the original catalog. Recompute the remote training on each half. In the 3.7′ model start with a 16-column design, and use 44 columns through 60′. Keep the physical measurement unchanged. Predictions target those of each corresponding model using the complete observed catalog. Only the compact disk injection is in the span of **both** model spaces.

In the numerical experiment we have both halves and the original data. We can perform the calculations for both halves at once and take advantage of linearity. The unsplit data serve for verification and for computing exact complementary sums. The fitted moments themselves can be evaluated from surviving identities alone given the external survey metadata.

1. Start with the earlier masked [sums](../src/actx/thin_draw.py). Use the responses of the full and signed templates to form each retained sky, multiplying the contributions from both optical endpoints by their own design weights. The new calculation checks the original uncorrected predictions and observed measurements on all 32 realizations.
2. Subtract the contribution $(1-p)\widehat D$. At half sampling this is twice the sum of the individual self Grams over retained real galaxies. Evaluate it as D plus q times the sign-weighted self Grams. Include nonzero off-diagonal contributions between rings from the plane projector. A [test](../tests/test_inverse_mean.py) computes literal selected-only products.
3. For $(1-p)\widehat E$, the template's inverse weight cancels $1-p$ at half sampling. For a pair with a repeated identity, the remaining factor is simply the product of the two optical weights. Each repeated anchor uses its corresponding real and random neighbors. Each repeated real neighbor uses either a real or a random anchor. The [local spherical integral](../src/actx/inverse_kernel.cpp) uses the same reviewed annulus boundaries and angular geometry as Z35. The [reference tests](../tests/test_inverse_kernel.py) remove sources entirely, double each remaining real weight and sum every eligible pair with direct angular distances and individual pixel weights. These tests check the retained sample alone, including the real endpoint identities and their survey mean coefficients.
4. For the centering correction sum the original optical coefficients of both roles by real source j over the entire survey, denoted by $t_{0j}$. Also sum the coefficients for real-real pairs multiplied by the sign of the **other** endpoint, denoted by $t_{1j}$. The repeated correction to the mean uses
$$
(1+q s_j)(t_{0j}+q t_{1j})
$$
on j's random-mean projection, with the two original survey denominators. Every excluded j drops out. Global consistency follows because multiplying $t_{1j}$ by $s_j$ and summing over j must give twice the quadratic optical fluctuation, as each real-real pair provides two contributions. We check this both across the survey and in individual [optical patches](../src/actx/inverse_pairs.py). The [mean calculation](../src/actx/inverse_mean.py) uses the actual sky patch for each selected source and can therefore include contributions from optical cells elsewhere. It checks the recombined projections, mean and self Gram against the unsplit integral.

Across [216 regions](../results/inverse_area.csv) the maximum discrepancy from the original unnormalized repeated projections is $6.59\times10^{-11}$ or less. The normalized quadratic optical identity checks reach $1.05\times10^{-17}$ per region and $3.21\times10^{-16}$ for the full catalog. The corresponding projection, mean and self Gram maximum discrepancies are below $7.7\times10^{-16}$, $8.7\times10^{-23}$ and $1.6\times10^{-14}$ respectively. The [realization table](../results/inverse_masks.csv) is in millionths for y and microkelvin for temperature. The tests use the existing [bounded reproduction procedure](../research/storage.md).

## Precision and falsification

For each of the [four methods](../src/actx/inverse_effect.py) check every distinct remote matrix. Require positive diagonals and a minimum eigenvalue above $10^{-9}$ after rescaling to unit diagonal. Log the [status](../results/inverse_fits.csv) of every fit, including any failure. There is no ridge penalty. In the statistics use one independent sampling unit per complementary pair, so a reported mean is based on 16 values, each the average of two realizations. Use the dispersion across pair averages divided by four for the Monte Carlo standard error. In the four primary comparisons, calculate two-sided Student intervals with 15 degrees of freedom using the $1-.025/4$ quantile for simultaneous 95% coverage under that approximation. Declare equivalence at 1% only for intervals strictly inside $\pm .01$ times the absolute census prediction. Use separate two-sided t diagnostics with Holm adjustment for departures from zero. These observational tests are conditional on this particular map and catalog.

Assess single-half accuracy by root mean squared error (RMSE), taking the square root **after** averaging the squared deviation from the prediction on the original survey over all 32 realizations. In each [paired comparison](../results/inverse_precision.csv) resample 16 whole mask pairs with replacement 19,999 times with seed 613139. Preserve the two methods and halves together. Give pointwise percentile intervals for the ratio of RMSEs and a paired error on the change in mean squared error. In the [bias table](../results/inverse_bias.csv) the field `half_std` is the descriptive sample standard deviation over halves. The two halves in each pair are dependent.

### A zero-mean check independent of the size of the first-order variation

Write $(G,K,b)$ for the design mean moments of any method in the table above. Let $u=G^{-1}b$, and let $\delta G,\delta K,\delta b$ be departures in one realization, giving $\widehat u$ after solving. Subtract the linear part in the moments,
$$
L=\delta K\,u+K G^{-1}(\delta b-\delta G\,u).
$$

Its design expectation is zero. The identity
$$
(G+\delta G)(\widehat u-u)=\delta b-\delta G\,u
$$
gives the exact remainder
$$
(K+\delta K)\widehat u-Ku-L
=\underbrace{\delta K(\widehat u-u)}_{\text{cross}}
+\underbrace{[-K G^{-1}\delta G(\widehat u-u)]}_{\text{inverse}}.
$$

Tabulate the second term with its minus sign. This includes all orders and requires no series convergence. Verify the sum [per realization](../results/inverse_pieces.csv). Add the deterministic difference between $Ku$ and the census prediction to get a control-adjusted mean error. This last difference vanishes for the doubly corrected procedure. The [secondary checks](../results/inverse_control.csv) use the same simultaneous margin and assumptions as the direct ones. They use exact expectations from the known census, solely to measure performance. A survey lacking the census could not observe these validation terms.

A nonzero probability of an empty sample exists even in this design. The zero expectation of L concerns the entire design, and can fail when conditioning on successful fits. The estimates for the full-scale experiment describe the sampled regime, with no guarantee against rare singular realizations, extreme tails or poor coverage under departures from the working t approximation. They also do not include geographic uncertainties or actual uncertainties in survey selection probabilities.
