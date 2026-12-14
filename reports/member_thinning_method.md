# When a galaxy enters the same prediction twice

**Z35, Z35b and Z35c · Methods, assumptions and checks · 14 December 2026.** See the [results](member_thinning.md), [thinning design](../research/member_thinning_plan.md) and [follow-up on angular support](../research/member_support_plan.md). This investigation is conditional on a catalog already observed under the DESI selection function and a known ACT measurement.

## Scope and precedents

In clustering, contributions from identical points can be computed explicitly, as in [Tessore and Hall](https://arxiv.org/abs/2507.03749). The cross spectrum of optical positions and a map that includes them can itself contain information about the sources through the shared identities, as in the [H I work of Wolz, Blake and Wyithe](https://arxiv.org/abs/1703.08268). The training calculation here is related to [regularization by random feature removal](https://proceedings.neurips.cc/paper_files/paper/2013/hash/38db3aed920cf82ab059bfccbd02be6a-Abstract.html). [Simultaneous stacking](https://arxiv.org/abs/1304.0446) also uses population maps to account for blends and correlations. The proposed combination is an exact source-level calculation for a fitted prediction of a survey-normalized three-point statistic, including masked angular profiles, distant training cells, optical centering and dependence between the training and test summaries. We have not established a priority claim.

The sky, optical catalogs and original survey statistic are specified in [Z31](pair_field_method.md), [Z32](pair_spectrum_method.md) and [Z33](member_profile_method.md). Start with the same DESI DR1 luminous red galaxies, both fixed random halves, broad trace filter, compensated near-minus-far combination, positive weights, valid apertures, geographic splits, holes and masks. No further position, beam or frequency tuning was performed. The catalog norms and original eligibility are frozen, including the original coverage and redshift cuts. Thin only the **real** positions. A real source i has mark $l_i=I_i/p$ for independent Bernoulli indicators with mean p. The same mark follows it through every cell in which it appears. The five measured microwave fields are held fixed. With $r=1/p-1$, we have $\mathrm{E}l_i=1$, $\mathrm{E}l_i^2=1+r$.

## Training objective

On a training cell let $X_i$ have one column per redshift and angular annulus, with support on the pixels in that annulus of source i. Add the corresponding survey-weighted columns for the joint fit. Let $\Pi$ be the solid-angle-weighted residual projection off the three plane directions. Thus for area weights W and plane columns C,

$$
\Pi=W-WC(C^t WC)^+ C^t W.
$$

Write $X=\sum_i X_i$, $X_p=\sum_i l_i X_i$. The loss in a cell for sky y has exact mean

$$
\mathrm{E}[(y-X_p\beta)^t\Pi(y-X_p\beta)]
=y^t\Pi y-2\beta^t b+\beta^t(G+rD)\beta,
$$

where $b=X^t\Pi y$, $G=X^t\Pi X$ and $D=\sum_i X_i^t\Pi X_i$. D is a sum of positive semidefinite matrices. Its annulus block for one source would be diagonal in a single count basis **before** fitting the plane. The plane correction couples rings. For the weighted and unweighted terms of the same source we include all cross-products. A single source inclusion affects many pixels, which is why independent pixel or independent feature noise would give a different regularizer.

For a test patch g add these matrices over training cells at least 24° away in RA using the original cell centers. In the following equations the superscript g on a training quantity means this sum. The predicted coefficient is $\beta_{g,p}=(G^{(g)}+rD^{(g)})^{-1}b^{(g)}$. The expected held-out loss uses the local G, D and b with this coefficient. This calculation optimizes the loss averaged over masks. Realized, separately trained fits are checked below.

## Two repeated identities

In the original optical operator every term involves at most two real endpoints, and they are distinct by the 3′ inner cut. The random-sky mean is linear in a microwave field at random anchors. Its signed optical multiplier is another sum over those same pairs. The measurement on an unchanged microwave field thus stays fixed in expectation. But when predicting the field from a catalog, there is another real position, that of the template source. If it equals the real anchor, collect the contribution in A. If it equals the real neighbor, collect it in B. It cannot equal both.

Let K be the full centered aperture projection onto the template columns. For a fixed coefficient at test area g, including the average optimum, the expectation of its projected prediction is

$$
P(p)=\sum_g [K_g+r(A_g+B_g)]\beta_{g,p}.
$$

All original terms with distinct identities retain multiplier 1. Each repeated term acquires $1+r$. In a control in which the optical measurements and templates use independent draws, every term has mean multiplier 1, so only the coefficients change. At half retention the complementary template draw excludes every retained endpoint. The expected projection then becomes $K-A-B$. The complement is an additional diagnostic. The distinct remainder includes the random-catalog terms and the full signed centering. None of these partitions is a fraction of physical gas emission.

### Centering couples sky and optical cells

For each role let $T_{hj}$ be the two-vector of optical coefficients in area h contributed by a repeated real identity j. This includes the signed optical polynomial, angular and redshift windows, real or random anchor weight, and projection onto $Q/2$, with $QQ^t/2$ the [trace contraction](pair_field_method.md). Let $J_{gj}$ be the random-mean survey projection of that individual source template in the test patch g along Q, including division by the original denominator Z. Let $R_g$ be the repeated contribution before subtracting the mean, already normalized by Z. For either role define

$$
H_{gh}=\sum_j (T_{hj}/Z)^t J_{gj}, \qquad
E_g=R_g-\sum_h H_{gh}.
$$

Here E denotes either A or B. Even when the corresponding real anchor appears only once, its template can contribute to the random-mean sky in other cells. Source identifiers are global. There are at most nine contributing optical cells per test cell. With area weights w, $z_h=Z_h/Z$ and $s=\sum_h w_h z_h$,

$$
E_g(w)=\frac{w_g}{s}\left[R_g-\frac1s\sum_h w_h H_{gh}\right].
$$

The derivative of $\sum_g E_g(w)\beta_{g,p}(w)$ with respect to $w_l$ at unit weights, writing $v_g=E_g\beta_{g,p}$, is

$$
v_l-z_l\sum_g v_g-\sum_g H_{gl}\beta_{g,p}
+z_l\sum_{gh}H_{gh}\beta_{g,p}
+\sum_g E_g\,\partial_l\beta_{g,p}.
$$

The coefficient derivative is as in [Z33](member_profile_method.md), replacing G by $G+rD$ everywhere. The ordinary K term uses the Z33 centering derivative. [Direct perturbed fits](../results/thin_transfer_derivative.csv) agree with the analytic changes to $1.6\times10^{-11}$ in the stored units or better. The signed mean corrections are individually tiny here. We kept them throughout.

### Numerical checks

* The [exact enumeration](../results/thin_enumeration.csv) integrates every one of the 128 masks on seven sources, for each of eight geometries and seven retention fractions. It checks G, b, K, the measurement, average prediction and independent-mask control separately.
* The [native implementation](../src/actx/thin_kernel.cpp) computes intersections of angular disks and source annuli with integer pixel boundaries on the sphere. It uses a prefix sum confined to each aperture and a sorted radial search, keeping no list of all pairs. A [separate direct calculation](../src/actx/thin_kernel.py) uses angles from cross and dot products and sums individual pixels. During development a small toy chart failed the aperture coverage check. After enlarging it, the independent check caught a missing factor four in converting the squared sine of the half-angle into the squared chord of the 3′ hole. We corrected the new implementation before measuring real endpoints and added a [boundary test](../tests/test_thin_kernel.py) at 2.999′ and 3.001′.
* Across [216 geographic cells](../results/thin_transfer_geometry.csv), 8,589 individual anchor checks against the full optical grid have maximum error $2.2\times10^{-14}$. For 20 real-data direct aperture tests on both data and random anchors, maximum discrepancies are below $2.5\times10^{-12}$ in the repeated projections. Summing the recovered identities matches the previous optical totals in every area and selection to within $1.9\times10^{-11}$. This tests 78,929,658 near and 72,926,919 far ordered incidences with a **real neighbor** in the main sample, including random anchors. The same galaxy can occur in many incidences.
* The [sky-mean stage](../src/actx/thin_mean.py) integrates 21 survey projections, and six pixel-weighted plane columns for the two training masks. It reproduces previous projections to $2.3\times10^{-16}$ on the six Z33 selections and plane products to $1.6\times10^{-14}$. It checks the deep selection against Z34. An independent [dense pixel test](../tests/test_thin_mean.py) forms the full detrending projector and verifies individual-source Gram terms. Multiple ordered intersections are tested against a literal sum with shuffled IDs, gaps and empty cells.

## Actual complementary masks

For each of 16 draws a random sign $s_i$ is shared by all occurrences of real galaxy i. The two realizations use $1+s_i$ and $1-s_i$ with zero mark for the omitted half. Random objects have sign zero. The [sign generator](../src/actx/thin_colors.py) uses NumPy's default PCG64 generator initialized with 706553. It generates one array of signed bytes of shape 2,138,627 by 16 in sorted catalog order.

The optical product expands exactly as
$$
(1\pm s_i)(1\pm s_j)=1\pm(s_i+s_j)+s_i s_j.
$$
The response splits into a baseline, an anchor fluctuation, a neighbor fluctuation and their product. Project each onto the original sky, the full template field and the signed templates. Recompute each optical center over the survey and apply it to that realization's random sky mean. [Direct angular tests](../tests/test_thin_colors.py) check the full split and its complement at individual anchors. The [mask evaluation](../src/actx/thin_draw.py) handles four signs at a time. It compares baseline projections, moments and signed optical fluctuations against the earlier computations. An initial check mistakenly required even the signed template fields to agree across independent groups of masks. This rejected the first batch before any archive was created. We narrowed the equality to the genuinely fixed fields, retained the tolerances and added a [corruption test](../tests/test_thin_draw.py).

Let $S=\sum_i s_i X_i$ for that draw. Normal equations for $X\pm S$ are computed from $X^t\Pi X$, $S^t\Pi S$, $S^t\Pi X$, and the two right sides. Synthetic sky right sides use the same cross-products. Perform one evaluation at the fixed optimum of the average loss and another [fitting each half](../src/actx/thin_mc.py) using only that half's columns. Ordinary and CIB-cleaned y share extensive map information. For the synthetic skies we use the same masks and actual positions.

* For the shared and complementary cases, the product of the optical part odd in the marks and the signed template directly measures the repeated terms in expectation. Averaging the two complements cancels the odd contributions. The reference with independent templates uses the exact conditional mean template X. A second reference pairs each even-numbered draw with the next independent template draw, beginning with zero. This yields eight independent comparisons.
* The Monte Carlo sampling units are independent **pairs** of complementary masks. Errors on their mean are the empirical standard deviation of those pair means divided by the square root of their number. The spread of a single half is also reported separately. For the difference in fitted predictions, subtract within each realization before averaging. The [draw table](../results/thin_mc_draws.csv) and [exact comparisons](../results/thin_mc_check.csv) include fields with very different amplitudes. The many resulting t statistics are numerical diagnostics.

## Angular support and radial profile tests

In this section E denotes the sum $A+B$. At fixed training geography,

$$
\beta_{g,1}-\beta_{g,p}=r(G^{(g)})^{-1}D^{(g)}\beta_{g,p}
$$

and therefore

$$
P(p)-P(1)=r\sum_g
\left[E_g-K_g(G^{(g)})^{-1}D^{(g)}\right]\beta_{g,p}.
$$

If the expression in brackets vanished cell by cell, the prediction would be unchanged at every retention rate for every sky. A small measured change alone cannot establish that equality. Invertible D also gives the formal limit $\sum_g E_g(D^{(g)})^{-1}b^{(g)}$ as p tends to zero. This limit of expectations has no finite-sample observing interpretation. The [numerical diagnostics](../results/thin_scan_limits.csv) check the balance relation and the limiting calculation. The reported relative norm is the square root of the sum of squared bracket terms in the inverse training Gram metric divided by the corresponding norm of E.

When moving from the inner design I to the full design with extra rings U, write $L=K+rE$ for the test projection and $M=G+rD$ for the training Gram. The prediction increment is
$$
\sum_g (L_{g,U}-L_{g,I}(M^{(g)}_{II})^{-1}M^{(g)}_{IU})\beta_{g,p,U}.
$$
The first term is the direct projection of the extra rings in the full fit. The second accounts for changes in the inner slopes. Sum these terms before comparing the two retention probabilities. [Ring contributions](../results/thin_scan_parts.csv) give the sum by radius and redshift.

### Bounds for nonnegative, nonincreasing profiles

Work with the 11 radial bins of the preceding analysis. The response to a fixed additive sky is linear in its brightness coefficients for any training support. A nonnegative nonincreasing profile is a nonnegative sum of disks ending on the ring boundaries, with amplitudes given by successive brightness differences and zero brightness after the last ring. This statement allows a flat disk. The [initial injections](../results/thin_inject_templates.csv) have an amplitude scale of 0.1 in millionths of y. They include a 1.6′ disk, a Gaussian with standard deviation 4′ sampled at bin midpoints, two redshift dependences multiplying this Gaussian by [2, 1.5, .4, .1] or the reverse, and a broad shape $1/(1+(\theta/6')^2)$ evaluated at the midpoints and cut off after 60′. These are illustrative observed-frame brightness laws, including the assumed beam response in the input profile itself. No halo physics is inferred from them.

For the bounds, use disks through the fitted radius only. Each generator has central brightness 0.1 in the same units. In the common model it applies to every redshift, so a convex combination has this central brightness in each redshift bin. In the separate model each disk illuminates only one bin, so the central brightness **summed** over bins is 0.1. The two sets have different absolute normalizations. Their fractional bounds are insensitive to an overall scaling when the signal threshold is also scaled.

Write O for the full input measurement, H for the residual after thinning to half. At full retention these in-span injections must give zero residual. For the positive-response diagnostic intersect the simplex of nonnegative disk coefficients summing to 1 with $O\ge\min(0.001,\max(O)/2)$ if the maximum is positive. One thousandth in the stored units corresponds to $10^{-9}$ in y. The vertices are retained original generators or two-generator mixtures with O exactly on the boundary. A nonconstant linear functional and any linear fraction with positive denominator attain their extrema at such vertices. For the fraction, the value in a mixture is a convex average weighted by contributions to the denominator of its feasible vertices. [Examples](../results/thin_scan_examples.csv) give the disk radii, redshift index starting at zero, and weights of each extremum. Bin −1 denotes common brightness. We also [flag](../results/thin_scan_bounds.csv) divergent limits as O approaches zero from above by intersecting the simplex with $O=0$ and checking the sign of H there. These are deterministic restrictions at the measured positions under the specific family of synthetic maps. They are silent about unconstrained diffuse emission or other, unobserved positions.

## Inference

For a fixed catalog the conditional expectation calculation has no Monte Carlo error. For geographic variability sum the full area derivatives within each group of the relevant grid. The standard error is $\sqrt{n\sum_i u_i^2/(n-1)}$ for n groups. Use two-sided Student diagnostics with $n-1$ degrees of freedom. Apply Holm to the four planned contrasts within each partition. Evaluating alternative grids measures dependence on geographic grouping, with no assumption of independent replications. [Refits](../results/thin_scan_refits.csv) delete one group at a time and independently resample area multiplicities for the 6°, offset 12° and unshifted 24° partitions. The results include 1,499 bootstrap realizations at native resolution and 699 for each larger grid. Each refit updates both the optical and random sky means, denominators and remote training.

The later radius scan is exploratory. [Simultaneous bands](../results/thin_scan_simultaneous.csv) use a shared standard normal multiplier for every score in a geographic group, with 39,999 trials. In each trial take the maximum absolute standardized perturbation across the specified family. Use its 95th percentile for the critical value. We report separate families for both y products across all 11 supports, for the 1.6′ disk across those supports and for all in-span disk generators with either common or single-bin brightness (330 entries). The table includes an alternative Bonferroni interval based on marginal t diagnostics. These bands cover the named scans under the geographic approximation. They do not account for the selection of the parent statistic or the earlier research sequence. Adjacent cells can share sky and survey structure. Data processing choices, foreground response, beam calibration, true incompleteness and modes larger than the observed footprint are outside these errors.

### Independent check prompted by temperature

The first 16 draws gave two moderately large deviations at fixed coefficients. The [Z35c protocol](../research/member_temp_audit.md) defines two subsequent checks on 40 further independent draw pairs, generated with seed 139754. The [second reduction](../src/actx/thin_audit.py) dispenses with the signed source maps and their training moments. If the centered survey operator on a sky patch is $W_0 \pm L + C$ where L is linear and C quadratic in source signs, the average of the two projections of $X\pm S$ at fixed coefficients uses

$$
W_0X+CX+LS.
$$

To evaluate LS, sum L's exact angular weights over each individual source ring, multiply that integral by the source sign and sum by redshift. Calculate CX directly on the unthinned columns. The mean subtraction for both L and C still uses the full-survey optical coefficients. Four earlier mask pairs are also evaluated in the new code to [compare both terms](../results/thin_audit_overlap.csv) with the earlier method. Exclude them from the new checks. Report [residuals](../results/thin_audit_pairs.csv) relative to each term's expectation, [correlations](../results/thin_audit_correlation.csv) of predictions across the same masks and [two-sided t checks](../results/thin_audit_test.csv) on the new mean errors with Holm correction for T and B at 60′. The pooled rows, marked by seed zero, combine the first 16 and new 40 draws with equal weights. They are descriptive because the original discrepancy led to the follow-up.

## Reproduction

See [the bounded reproduction commands and disk accounting](../research/storage.md). The first pass needs the original local sky and optical inputs, Z33 and Z34 projections and their prerequisites. The scripts check signatures on the intermediate summaries and refuse stale inputs. All tabulated temperatures are in microkelvin and y contributions in millionths per expected anchor. Multiply by 1,000 for nK or billionths of y. The pixel gains and ratios are dimensionless. The figure stage reads the numerical tables. A development run of the plotting code tried to change a read-only array during recentering. The calculation now uses a separate array. This affected only plot generation.
