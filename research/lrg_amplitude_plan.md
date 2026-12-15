# Z149 · Can the ACT reference amplitude explain the reversal of transfer errors?

15 December 2026. The [Z148](../reports/lrg_forecast.md) prediction is too high in region 1 and too low in region 2 in both redshift groups. The discrepancy at compatible redshifts is especially clear. The [ACT DR6 catalogue](https://arxiv.org/html/2507.21459v3) reports fixed_SNR, fixed_y_c and fixed_err_y_c at reference scale 2.4′. At fixed detection significance the corresponding microwave amplitude can vary with uncertainty. These data are microwave selected, so a numerical calibration using these quantities cannot independently confirm a gas signal.

## Freeze the prediction before using these amplitude columns here

Keep the Z148 cells, held-out folds, all site cuts, denominators and six radial bins each split by significance at six. In a training region fit a ratio of sums over equally weighted random positions within each bin b and redshift order. For each test site predict

$$\widehat F_i(V)=V_i\frac{\sum_{j\in R_{\rm train},b_i}M_j}
                                      {\sum_{j\in R_{\rm train},b_i}V_j}.$$

Use four V choices. A constant reproduces S in Z148. Continuous significance q, the reference uncertainty e and the reference amplitude A give three forecasts Q, E and A. Check units, positivity and $A\simeq qe$ directly. Keep the measured amplitude for the final forecast and report any inconsistency. Report the distribution of these quantities by sky region, weighted both by unique clusters and by random event counts. Predict changes using the **held-out** weight increments. The aperture F in the evaluation field stays unseen by that region's profile fit. The amplitude itself shares data and noise with F.

## Main challenges

Expect the amplitude normalization to move the forecast down in region 1 and up in region 2. Use one two-sided joint 95% family over the four signed shifts A minus S and four errors observed minus A (two regions by two redshift groups). Require the shift to exclude zero in the predicted direction in every case for full success. Retain any wrong signs, overshoots and failures. Test precision in a second joint family of eight limits as in Z148. For each region and redshift class the forecast A must exceed 80% and fall below 120% of the measured response with both signed margins strictly positive.

Quantify the two sources of change using the average over adding q first or second, and similarly for e. The two terms $\tfrac12(Q-S+A-E)$ and $\tfrac12(E-S+A-Q)$ sum to A minus S. Test their signs descriptively and show how the difference between regional errors changes after each calibration. The allocation is a model comparison and does not ascribe physical causality to catalogue noise or survey depth.

Use paired stratified spatial draws with opposite-region refitting and 19,999 iterations per grid on the seven Z148 grids. The 6° result is primary. Keep the paired 1% loss ceiling for invalid draws. Check a direct sum on held-out sites, exact recovery of the old S model and observed results, and synthetic amplitude changes, missing bins and leakage. Preserve the [storage interlocks](storage.md), including all temporary storage. Only existing files. Follow with paired-map angular tests.
