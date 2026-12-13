# How survey and companion information enters a transferred prediction

**Z34 · Methods and numerical validation · 13 December 2026.** See the [measurement](member_marks.md) and [selection counterexample](member_selection.md). The [Z33 method](member_profile_method.md) defines the baseline design, the projections into the pair statistic and the training derivatives. This note specifies what changed. The [initial plan](../research/member_marks_plan.md) was filed before fitting the new features. We added a comparison with the deep sample after inspecting the optical inventory. [Fraction and depth diagnostics](../research/member_share_plan.md) followed the measured responses.

## Optical attributes

The [catalog code](../src/actx/member_marks.py) verifies raw row identity, coordinates, redshift and weight. Start with every observed positive-weight DR1 LRG in both clustering catalogs between redshifts .4 and 1.1. Use the three DESI factors C, I and Z for completeness, imaging and redshift success and define $R=W/(CIZ)$, where W is WEIGHT without FKP. R agrees to within $10^{-12}$ at fixed Galactic cap and integer NTILE. The [DESI DR1 catalog description](https://arxiv.org/html/2405.16593v2) explains how the underlying corrections differ. No flux normalization is implied.

Define strata h by the original 6° cell, cap, NTILE, exact FRAC_TLOBS_TILES and $\lfloor10z\rfloor$. Unlike the earlier [lensing experiment](completeness.md), use all modeled sources, including those outside the ACT footprint. For $c_h=$ mean C in h, use $U=C/c_h-1$. Shuffle U within strata with seed 804983, preserving identities and sky positions. Capping uses $\min(C,2)$ in both numerator and denominator. The [inventory](../results/member_marks.csv) gives 141,529 strata, 23,932 singletons and 1,888,666 rows in strata with varying C. The largest absolute stratum sum of U was below $1.8\times10^{-13}$. Across all sources 6.73% had C above two. The correlation of U and its permutation was .00044.

For each LRG, count other observed LRGs within 3′ using three disjoint comoving line-of-sight ranges.

| Symbol | Range in $h^{-1}$ Mpc | Fraction with any | Mean before cap | Fraction above three |
|---|---|---:|---:|---:|
| N | $0\leq \lvert\Delta\chi\rvert<24$ | .2557 | .3702 | .0090 |
| F | $84\leq \lvert\Delta\chi\rvert<108$ | .0749 | .0875 | .0004 |
| H | $\lvert\Delta\chi\rvert\geq 108$ | .7725 | 1.9052 | .1651 |

Use counts capped at three. A separate binary attribute indicates at least one close neighbor. The interaction is the product $U\times N$. Exclude the same row by identity. Include each unordered pair in both members' counts. Check 520 sources, including maxima and boundaries, against an independent declination search with haversine distances. The 3′ cut corresponds to .05°. The [DR1 fiber-assignment study](https://arxiv.org/html/2411.12025v1) and [angular truncation work](https://arxiv.org/abs/2406.04804) motivate caution at precisely these separations. The measured counts can respond strongly to observational depth. Among all modeled sources 30,882 are within 24 and 161,673 within 108 comoving $h^{-1}$ Mpc of a redshift boundary. Their means are tabulated separately. All remain in the regression templates.

The same central galaxy cannot enter its own N count, and the original optical annulus begins at 3′. A near pair for one source can contribute to the original annulus for a third. Neither close companions nor the completeness mark constitute external or independent data. The marks use the actual optical catalog throughout. Area perturbations change training and test contributions with maps, marks, optical coordinates, mask definitions and global survey density scaling held fixed.

## Prediction and weighting

Use the Z33 count templates X with 44 columns. For each additional attribute construct columns M for the same four redshift bins and the radii [0, .8, 1.6, 3.7, 8, 18] arcmin. Each column sums the attribute among all galaxies with the pixel in that annulus. Include X in every fit. Replacing the attribute by itself plus a constant leaves the fitted sky unchanged because the five annuli are unions of baseline rings. Adding W or $W-1$ therefore gives the same prediction. Also compare the full 60′ Z33 weight template in the text.

The [projection](../src/actx/member_mark_projection.py) evaluates 284 candidate columns in stripes covering 24 rows of a CAR patch at a time. Cross-products use valid pixels assigned uniquely to their native 6° cell. The signed test projections use all pixels in every original aperture. Template columns, sky values and slopes share the same training mask. Model coefficients for a given test area use the native cells at least 24° away in right ascension. The alternative training mask excludes ACT cluster disks of radius 5′. The held-out pixel loss for that mask is evaluated outside disks as well. Loss is the fraction of detrended unmodeled map power saved. All candidate models use the same pair estimator, including the original survey weights and random mean. Nothing in the training loss targets the value of that estimator.

### Two allocations of the survey-weight prediction

The following ordered decomposition is exact.

$$
W-1=D+I'+Z'+L,\qquad
D=Rc_h-1,\quad I'=Rc_h(I-1),\quad Z'=Rc_h I(Z-1),\quad L=RIZ(C-c_h).
$$

The [source and regression keys](../src/actx/member_mark_fit.py) use D, I, Z and L for these four additive terms. D includes both the mean of C in the stratum and R. L is correlated at .994 with U. It restores local completeness after the other factors. The order in which the product was expanded matters. We consider two allocations for this *fixed* decomposition.

1. **Average marginal prediction (Shapley).** For a subset S of the four additive terms, fit one shared profile multiplying their sum, along with X. The empty subset gives just X. Let $P(S)$ be the resulting scalar prediction. For each term, average the difference $P(S\cup\{j\})-P(S)$ over the 24 orders, with S the terms preceding j. These contributions telescope to the full gain over X. Apply the same linear combination to the held-out improvement and to the derivatives of both statistics. This requires 16 models. Each model gives one profile to its selected sum.
2. **Shared slope and orthogonalization.** Fit the full weight model once. At each training set, after detrending, let $G=X^t X$ and $D_j=(X^t X)^{-1}X^t M_j$ with solid-angle weighting implicit. Here $M_j$ refers to any of the four columns of attributes expanded over redshift and radius. Write $K_X$ and $K_j$ for the signed projections of the original columns on the test sky. With the common weight coefficient vector $\theta$, the contribution of component j to the increment is
$$
(K_j-K_X D_j)\theta.
$$
Sum over test areas. The normal equations imply that the original fitted X coefficients change by $-\sum_j D_j\theta$. Thus these contributions also add to the full increment. This allocation keeps each slope at the joint value. For U and N we use the same identity with separate slopes for the two attributes. The unadjusted terms $K_j\theta$ alone double count the part also captured by the original design.

Neither allocation has a causal interpretation. Their agreement can be checked despite their different treatment of the profile refit. The [budget table](../results/member_mark_budget.csv) reports the terms “orders”, “partial”, “direct” and “total” for the average, adjusted, unadjusted and total increments.

## Checks and interpretation of errors

[Value and derivative calculations](../src/actx/member_mark_stats.py) use the [Z33 equations](member_profile_method.md) with the relevant combined design. In the second allocation a change in training-region weight h also changes $D_j$. For a training cell the derivative is $G^{-1}(X_h^t M_{hj}-X_h^t X_h D_j)$. It is zero for a held-out cell. We propagate this term along with the shared slopes, both angular centering directions and the changing denominator. We verify the sum identity for every derivative as well as each estimate. The [fraction calculations](../src/actx/member_share.py) use paired 95% Fieller sets, with unbounded sets left intact.

* At 29,144 [independently queried pixels](../results/member_mark_audit.csv), all integer marks matched exactly and the largest absolute discrepancy of an attribute sum was $2.0\times10^{-14}$. Recombining the new basis into the original counts and survey weights changed signed projections by at most $5.6\times10^{-17}$ and weighted cross-products by at most $5.7\times10^{-13}$. The previous baseline measurements, errors and predictions are recovered.
* Forty-two original and thirteen disk-excluded [fits](../results/member_mark_design.csv) had scaled Gram condition numbers below 264. [Diagnostic profile coefficients](../results/member_mark_coefficient.csv) are pooled across all areas. Their errors use regional derivatives. Individual amplitudes should be interpreted with beam and covariate correlations in mind.
* [Injections](../results/member_mark_injection.csv) into eight designs reproduced arbitrary profile signals within $4.4\times10^{-15}$ for responses and $3.9\times10^{-12}$ for coefficients. Numerical derivatives agree within $5.7\times10^{-12}$, including the separate shared-slope check. [Synthetic checks](../tests/test_member_mark_fit.py) also recompute partial projections after independent changes in training-area weights.
* [Direct refits](../src/actx/member_mark_validation.py) rotate through all 216 single-area deletions and 1,499 multinomial area bootstraps, re-estimating profiles for four models in each draw. Native error estimates use all 216 contributions, even if only a training contribution exists. Larger and offset grids combine these derivatives before computing the geographic error. The primary questions have two measures each, ordinary y and one-constraint y. Apply Holm across six tests on each grid. Nominal p values condition on the explored statistic, chosen questions, sampled sky, one fixed shuffle, and the geographic error model. A change in grouping does not create independent data.

The CSV response units are millionths for y and µK for temperature. Multiply response and error by $10^3$ for the billionths and nK in the text. In addition to the standard cases, “deep” restricts anchors to at least three tiles, “select5” preserves the pre-mask response at the same eligible centers as “mask5”, and “outside” equal to one changes the training mask. The terms “UF” and “UN” denote additive fits with U and a count. “UNx” adds their interaction. All original masks, maps and signed kernels remain as documented in [Z31](pair_field_method.md).
