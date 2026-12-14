# Nearest radio distance overpredicts the paired shift in ACT y

14 December 2026 · Z127 · [Test design](../research/radio_transport_plan.md) 4808786 · [Prediction](../src/actx/radio_transport.py) 17d9545 · [Audit plan](../research/radio_transport_audit_plan.md) 1301871 · [Independent calculation](../src/actx/radio_transport_audit.py) b03fd8d

**A model trained on survey randoms on the opposite side of a gap of at least 28.9° predicts a paired change of +7.47 for a 2.1′ aperture and NVSS disk veto. The measured change is +2.99.** The discrepancy is −4.48 with a simultaneous interval of −7.07 to −1.89. The prediction also overshoots for a 1′ veto. The model is less clearly wrong about how the effect changes with microwave aperture. All y values in this report use units of $10^{-9}$.

![Signals binned by NVSS distance, cross-region predictions, simultaneous discrepancy intervals and residuals by region and population](../figures/radio_transport.png)

[Figure](../figures/radio_transport.pdf) · [Source](../src/actx/radio_transport_figures.py) ff22dc2. In a, bin widths are unequal and the coordinates label their inclusive upper edges. Each point is relative to the same population beyond 144″ in each matched group, pooled by observed bin counts. These are descriptive profiles. In b and d bars denote 1.96 spatial bootstrap errors. Panel c uses simultaneous intervals over five paired tests. Shading denotes the ±2 target. In d the two regions have opposite errors at survey randoms, but both paired errors are negative. Differences in performance on the two populations matter for transfer.

## What the model assumes

Use all clear [DESI LRG anchors and survey randoms](radio_symmetric.md) outside 10′ of ACT clusters, aggregated by sky and depth with pre-exclusion galaxy masses. The [central-cut experiment](radio_central.md) found almost the same aperture contrast per hit within 10″ for both populations despite very different hit incidence. Does conditioning on distance alone predict the paired shift?

Take $b$ to be the nearest NVSS separation bin with upper edges 5, 10, 15, 20, 30, 45, 60, 72, 126 and 144 arcseconds and an extra open bin $o$. Suppose the mean field in each bin is $a_{it}+f_b$ in group i and population t. Each group and population has its own intercept. The common profile f absorbs source transfer, environmental effects and selection conditional on the radio catalogue. It could fail if these change with location or galaxy population. It is a conditional mean model with no assumed radial light distribution or Poisson source law.

Split the sky using right ascension of the 6° cell center. Region 1 covers $90^\circ\le\alpha<270^\circ$ and region 2 the complement. For each pair of cells across the split, subtract from the center separation the sum of the maximum path lengths to a point in each cell, bounded by half its longitude span plus 3° in declination. The smallest resulting lower bound is 28.929°. Both samples are parts of the previously examined sky. Geographic transfer on this footprint is a test of a fitted model, without independent discovery status.

|Validation region|Cells|Depth groups|Pre-exclusion mass|Galaxies|Randoms|
|---|---:|---:|---:|---:|---:|
|1|108|191|587,994|536,582|3,148,933|
|2|130|203|456,787|431,579|3,263,025|

[Support](../results/radio_transport_support.csv). Fit using only random positions in the opposite region. With $S_{ib}$ the sum of the field at these randoms in group i and bin b and $n_{ib}$ their count, estimate
$$
\widehat f_b=\frac{\sum_i (S_{ib}-n_{ib}S_{io}/n_{io})}{\sum_i n_{ib}},\qquad
\widehat f_o=0.
$$
Every group includes survivors in the open bin. The two smallest training counts are 926 and 934 randoms in the first bin of each region. A group can have zero entries there. The calculation fits the two fields $F_{2.1'}$ and $Y=F_{2.4'}-F_{1.2'}$ separately. [Training profiles](../results/radio_transport_profile.csv)

For a test group let $p_{tb}$ be its empirical bin fractions, $s_b$ the retained-bin indicator and $u_t=\sum_b p_{tb}s_b$. Use the known position counts in the test group. Predict
$$
\widehat\Delta_t=\sum_b p_{tb}\left(\frac{s_b}{u_t}-1\right)\widehat f_b.
$$
The weights sum to zero so the intercept cancels. Average predictions with the same weights as the measured changes, taking changes at galaxies less those at randoms. Neither galaxy microwave values nor validation random microwave values enter the fitted profile used on that region. Both sky regions supply predictions for the other, so the errors are correlated.

## Predictions and failures

For Y use the change C after removing hits at 10″, the remaining step H on expanding the cut, and their sum P, the mean of the changes at veto radii 72″ and 144″. For the level X keep the aperture at 2.1′, using 60″ and 126″ vetoes. These two radii occur in [ACT work with locally bright galaxies](https://arxiv.org/abs/2607.08721) and [DESI and ACT stacks](https://arxiv.org/abs/2609.08939). Population, filters and weights here are study-specific. We test our own nearest-distance model.

|Quantity|Measured|Predicted ± SE|Error ± SE|Simultaneous 95% limits|
|---|---:|---:|---:|---:|
|C|−5.12|−5.50 ± 0.63|+0.37 ± 0.72|−1.42 to +2.16|
|H|−3.71|−1.98 ± 0.13|−1.73 ± 1.13|−4.55 to +1.08|
|P|−8.83|−7.47 ± 0.65|−1.36 ± 1.32|−4.65 to +1.93|
|X at 60″|+4.09|+7.05 ± 0.46|−2.96 ± 0.71|−4.72 to −1.19|
|X at 126″|+2.99|+7.47 ± 0.46|−4.48 ± 1.04|−7.07 to −1.89|

[Five tests](../results/radio_transport_test.csv) · [Refit covariance](../results/radio_transport_cov.csv). Errors are measured minus predicted and computed before rounding. Resample cells separately in the two regions with the same number per region, 19,999 times. Refit both models every time. Use the 95th percentile of the maximum absolute deviation from the observed errors divided by their corresponding bootstrap standard errors. The multiplier is 2.4996. P is linearly dependent on C and H. The largest absolute discrepancy in the internal precision criterion was set to 2 before fitting, about one quarter of the previous P. None of the five primary intervals is fully inside this tolerance. The two level intervals exclude zero on all seven grids.

At 126″ the galaxy prediction exceeds the measurement by 6.93 in region 1 and 1.72 in region 2. At survey randoms it overshoots by 2.10 and undershoots by 2.31, almost cancelling on pooling. Paired errors in the two regions are **−4.82 ± 1.38 and −4.03 ± 1.67**. This is why the small pooled random discrepancy of −0.18 ± 0.20 offers limited reassurance about generalization. The two folds also share information through training.

[All outcomes](../results/radio_transport_main.csv). Reducing the finite bins to upper edges 10, 60, 72, 126 and 144″ gives paired level errors −2.55 and −4.07. Fitting the full profile separately by the two depth groups gives −2.95 and −4.49. For the single-CIB y map the fine-profile errors are −2.23 ± 0.78 and −3.39 ± 1.21. With three CIB templates they are −1.58 ± 0.80 and −3.84 ± 1.17. The latter product also shows a P discrepancy of −2.43 ± 0.69. The products share sky and have different [angular and spectral responses](act_filter_band.md). These checks do not identify which physical component generates a departure.

## Could another approximation give a different answer?

Estimate a single removed minus survivor difference from opposite-sky randoms for each individual veto. Weight each training group's difference by its removed count and predict minus that value times each test group's removed fraction. This approximation predicts +3.38 at 126″, close to the observed +2.99. It predicts +0.23 for P, missing the measured value by −9.06 ± 1.28. Each cut now has its own two-bin response. In contrast, the fine-distance model uses one fitted relation for the different cuts of each field.

[Distance contributions](../results/radio_transport_allocation.csv). Take the residual field after subtracting the measured open-bin mean of each group and population and the predicted profile. The contribution from a bin is its mean residual times its signed coefficient in the shift. Empty bins contribute zero. Of the −4.48 discrepancy at 126″ only about −0.40 is assigned to the two innermost bins together. Subtracting the whole-group residual mean as a further constant leaves a similar inner sum but assigns −0.84 to the open bin. The full change is invariant. The allocations are reference-dependent. The [observed profiles](../results/radio_transport_observed.csv) show a change at galaxies from −418 ± 20 in the first 5″ to −183 ± 25 at 5–10″. Flux-dependent position errors, multiple entries, unmodelled separation variation within bins, local redshift and halo environments all remain possible. Next [test flux and multiplicity](../research/radio_marks_plan.md).

## Independent calculation of fit uncertainty

A [second implementation](../src/actx/radio_transport_audit.py) builds literal uncut and kept means at the held-out sites from predicted sums. The five paired measured changes, predictions and discrepancies agree with the coefficient calculation to better than $3\times10^{-14}$ in report units for all 238 single-cell deletions and for the full data. Both methods use the same grouped inputs.

To check uncertainty, write $T$ for a pooled error and W for the total mass. A cell k contributes a derivative with respect to its resampling weight from two roles. For evaluation the derivative is $(r_k-w_kT)/W$, with weighted error numerator $r_k$ at fixed profile. Its role in training adds
$$
-\frac{1}{W}\sum_b A_{\mathrm{opp},b}\,
\frac{U_{kb}-N_{kb}\widehat f_b}{N_b}.
$$
Here $A_{\mathrm{opp},b}$ sums the mass-weighted galaxy minus random coefficients in the opposite region. $U_{kb}$ is the random bin sum in k after subtracting the corresponding group open-bin mean per entry, $N_{kb}$ the count and $N_b$ its training-region total. Apply the same linear combinations for C, H and P. Adding both pieces before computing the variance preserves their covariance. Center the derivative contributions within regions and multiply by $\sqrt{n/(n-1)}$ for n cells per region. Perturbing each weight by ±0.001 and refitting gives derivative differences below $1.2\times10^{-10}$ in report units.

[Derivative audit](../results/radio_transport_audit.csv). The two contributions to C have separate standard deviations 0.37 and 0.62, with combined 0.71. Omitting fit uncertainty would materially narrow the interval. For the 126″ discrepancy the standard deviations are 0.96 and 0.45 with combined 1.04. With 99,999 shared random signs on the centered influences the joint critical value is 2.491. This is a linearized check on the same blocks. Independence of large regions and adequacy of the block scale remain approximations.

## Reproduction

After [Z126](radio_central.md#reproduction) use the [host guard](../research/storage.md). The estimator works on group summaries. [Recovery and leakage tests](../tests/test_radio_transport.py) · [Derivative tests](../tests/test_radio_transport_audit.py).

~~~bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 160 -- bash scripts/reproduce.sh \
    radio_transport radio_transport_audit radio_transport_figures
~~~

An initial nine-cell simulation with one depth per cell produced a bootstrap draw with a missing training stratum. The calculation stopped. The synthetic recovery test now supplies both depths per cell and a separate test checks the rejection of empty support. All actual training bins were populated in every requested fit. All ten tables and figures reproduced with matching hashes and the full suite passed 1,648 tests.
