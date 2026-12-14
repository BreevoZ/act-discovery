# Predicting the flux distribution that clears an ACT source mask

14 December 2026 · Z73b–d · [Design](../research/radio_dilation_plan.md) at 2cd0abb · [Radio component and control measurements](radio_scatter.md)

A higher local RMS in the public ACT temperature product predicts a **relative excess of bright NVSS components** among those clearing the subtracted-source mask S. Knowing this RMS gives a small improvement in predicting the flux distribution in other regions, even with a separate normalization in every sky cell. In a quadratic model, an increase of 25% in RMS moves the flux scale of relative clearance up by a factor of **1.38** (approximate interval 1.22 to 1.56). A linear dependence on RMS falls inside that interval.

**The simple shift gives poor absolute predictions at the bright end.** In the 300–500 mJy bin it forecasts 44.4% clearance against 37.3% observed. A cubic fits better. SUMSS results allow a wide range of RMS dependence. The numbers describe these external catalogs and a particular measurement of a [released ACT mask](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html). They cannot calibrate a true ACT detection threshold.

## Remove local coverage as a normalization

In the [Z72 cells](radio_scatter.md) take every footprint-eligible external radio component with 10 ≤ F < 500 mJy in its own survey. The response $s_i$ equals one for a component with 3.7′ clearance from S, regardless of the inpainting cut. In each cell $c$ of declination row $r$ let $k_c=\sum s_i$. With $u_i=\ln(F_i/50)$, $x_c=\ln(\mathrm{RMS}_c/15)$, mJy and μK, set

$$h_i=a_r u_i-\kappa u_i^2/2+b x_c u_i,\qquad
 m_i=k_c\exp(h_i)\Big/\sum_{j\in c}\exp(h_j).$$

Maximize $\sum_i s_i \ln(m_i)$ up to fixed terms. This is the profiled Poisson log score. An arbitrary cell factor cancels, so only contrasts of the flux distribution within a cell provide information. It does not require a common coverage fraction or a model for the counts of radio sources. Correlated binary outcomes need a separate error calculation. Even a perfect description of the normalized distribution would specify no overall pass rate in a new cell.

Translating $u$ to $u-\beta x$ in the quadratic changes its linear coefficient by $\kappa\beta x$. The constant is absorbed in the cell normalization. This motivates the exponent $\beta=b/\kappa$. If the curvature vanishes the exponent loses its interpretation. Invert the linear test of $b-\beta\kappa$ with the paired regional deletion covariance, allowing disconnected or unbounded sets. Union the results over seven partitions with two-sided Student quantiles adjusted for two main exponents. Errors beside the coefficients are from 6° deletions. All intervals are approximate, conditional on the model family and estimated RMS.

|Survey|Cells|Candidates|Passes|b|κ|β and interval|
|---|---:|---:|---:|---:|---:|---:|
|NVSS|273|149,561|121,429|0.178 ± 0.020|0.124 ± 0.005|1.43 [0.88, 2.00]|
|SUMSS|100|61,408|49,941|0.234 ± 0.080|0.080 ± 0.006|2.93 [−1.08, 6.23]|

The small formal error for b in SUMSS on 6° regions understates how much uncertainty is allowed when deleting much larger contiguous patches. [Fit summary](../results/radio_dilation_summary.csv) · [Coefficient table](../results/radio_dilation_coef.csv) · [All grids](../results/radio_dilation_grid.csv) · [Refits](../results/radio_dilation_delete.csv).

* In NVSS, β is 1.80 using 10–200 mJy, 1.51 using 20–500, 1.54 after neighbor and cluster cuts, 1.44 on shifted cells, 1.27–1.28 on separate scatter halves and 1.42 requiring both masks. The variation with flux bounds already cautions against exact scaling.
* At 12′ and 24′, the NVSS interaction coefficients are −0.0053 and −0.0001. Both curvature estimates are small enough for the exponent confidence sets to contain the whole real line. A numerical ratio in such a fit has no useful significance.
* A cubic or quartic in log flux gives b near 0.177 in NVSS, but changes the **local** curvature. A ratio b/κ in these extended rows is only a derivative at the pivot. A single global translation of a cubic generally needs further interactions.

![Radio pass fraction residuals, exponent and score changes on omitted regions](../figures/radio_dilation.png)

Panels a and b plot held-out residuals in percentage points. Bars are 1.96 regional SE for fixed predictions, for visual diagnosis. Panel c gives the two main intervals and three NVSS sensitivity fits using only 6° deletions. In d circles show NVSS, squares SUMSS. Top row intervals adjust for two tests, the rest show marginal 95% comparisons. [PDF](../figures/radio_dilation.pdf)

## Test on other sky

Withhold one 18° region, train on the remainder, then predict the composition in each withheld cell using **only the external fluxes, the RMS and its total number of passes**, together with the sky row. Use 39 folds for NVSS, 21 for SUMSS. Every singly held-out row was represented in training. The gain is a difference in log score in nats per thousand passes. Delete each entire region and rerun validation, including training, on the rest to estimate its uncertainty. Reuse the same training fit for both directions of a double holdout. Test these two primary gains jointly with Bonferroni intervals.

|Change|NVSS gain ± SE|SUMSS gain ± SE|
|---|---:|---:|
|Add RMS to quadratic|+0.119 ± 0.042|+0.037 ± 0.042|
|Add RMS to cubic|+0.117 ± 0.042|+0.036 ± 0.041|
|Cubic versus quadratic with RMS|+0.179 ± 0.038|+0.092 ± 0.038|
|Quartic versus cubic with RMS|+0.007 ± 0.009|+0.002 ± 0.008|
|Extra RMS terms versus quartic with RMS|+0.041 ± 0.027|−0.028 ± 0.017|

For the quadratic, RMS helps in 26/39 NVSS and 13/21 SUMSS regions. The respective adjusted intervals are [0.020, 0.218] and [−0.064, 0.138]. These small average gains mostly establish the presence of information, with limited utility per component. Adding $xu^2,xu^3,x^2u$ gives no clear further improvement. A cubic alone on top of the primary model reduces the error in the highest bin from +7.15 to +2.00 points in NVSS, and from +4.64 to +1.08 in SUMSS. Counts there are 1,927 and 1,051. Neither a blind confirmation nor a test of predicting an unknown total has been attempted.

[Gain](../results/radio_dilation_cv_gain.csv) · [Models](../results/radio_dilation_cv_score.csv) · [Region contributions](../results/radio_dilation_cv_fold.csv) · [Validation bins](../results/radio_dilation_cv_bins.csv) · [Training bins](../results/radio_dilation_bins.csv).

## Feasible predictions given the total

The fitted intensities can exceed unity. This happens for 48 components in two SUMSS validation cells in the main model (maximum 1.079) and none in NVSS. As a diagnostic after seeing this issue, constrain each validation cell to feasible intensities by finding $q_i=\min(1,\lambda m_i)$ with $\sum q_i=k_c$. Set saturated entries to one, remove their mass and proportionally rescale the rest until feasible. This is a capped [information projection](https://python.quantecon.org/information_projections.html) with the familiar [take-all construction](https://cran.r-project.org/web/packages/sps/vignettes/take-all.html).

For any feasible labels s, the log-score change obeys

$$\sum_i s_i\ln(q_i/m_i)-D(q\Vert m)
=\sum_i(s_i-q_i)\left[\ln(q_i/m_i)-\ln\lambda\right]\geq0.$$

Use $D(q\Vert m)=\sum_i q_i\ln(q_i/m_i)$ for equal totals. Both factors on the right are nonpositive on capped entries, and the second vanishes elsewhere. An all-clear or all-failed cell is trivial. The projection moves 1.89 expected passes and improves the main SUMSS score by 0.00761 nats per thousand, against 0.00818 without RMS. Thus respecting the cap hardly changes the comparison. [Capacity check](../results/radio_dilation_bounded.csv) · [Adjusted bins](../results/radio_dilation_bounded_bins.csv).

## Limits and reproduction

The follow-up depends on the chosen footprint, flux ranges, local sky metric and earlier use of these maps. Both the source detection environments and scatter estimates can depend on foregrounds. There is no separation into contributions from sky, algorithm and hardware. Radio spectrum, angular extent, high-frequency variability and source blending all limit a conversion to intrinsic completeness. A useful next test is whether a second radio frequency improves prediction at fixed 1.4 GHz flux.

The [solver](../src/actx/flux_tilt.py) uses up to 24 Gaussian nodes for each cell's empirical log-flux distribution. Reorthogonalized Lanczos builds the rule on its distinct values. For all 40 fits the maximum discrepancy from direct sums is below 3 × 10⁻¹² in individual cell score and 7 × 10⁻¹¹ in gradient components. Validation also compares direct and integrated held-out scores. [Numerical checks](../results/radio_dilation_numerics.csv) · [Solver tests](../tests/test_flux_tilt.py).

Follow the [host space checks](../research/storage.md) with both readers running. Use the [Z63 sites](radio_uniform.md), [Z65 component data](radio_direct.md) and the same verified input files. In the project environment, the combined Z72–73 stages are

~~~bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh \
  radio_scatter_data radio_scatter radio_dilation_data radio_dilation_offsets \
  radio_dilation radio_dilation_cv radio_dilation_bound radio_scatter_figures
~~~

Optional stages `radio_scatter_rebuild` and `radio_dilation_rebuild` rerun extraction against the signed checkpoints in memory. These comparisons passed. A first displacement run stopped at a four-column layout check before writing its checkpoint. The extractor pads a partial batch, trims the extra entries and checks the true flags. No full map copies or new downloads. Replaying the eight stages reproduced the 27 file hashes. The suite passed 1,252 tests through 15b436a.
