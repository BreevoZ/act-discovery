# Z127 · Can the nearest radio component predict the paired selection effect?

14 December 2026. Follow-up after [Z126](../reports/radio_central.md) through 8acb41a. The conditional aperture contrast is similar for galaxy and random hits at 10″, while their incidence differs greatly. The measured change at 2.1′ is a separate test. [Battaglia et al.](https://arxiv.org/abs/2607.08721) and [Moore et al.](https://arxiv.org/abs/2609.08939) motivate a 60″ radius alongside the 126″ aperture. Their estimators and galaxy populations differ.

## Hypothesis

On the [Z121 full area](radio_symmetric_plan.md) outside ACT 10′, suppose the conditional expectation of $F$ at either population in a group is a population- and group-specific constant plus a shared function of binned nearest NVSS separation. The empirical transfer function can absorb map filtering, radio environments and correlated sources. It has no unique physical interpretation. Use bins with upper edges 5, 10, 15, 20, 30, 45, 60, 72, 126 and 144 arcseconds and a last open bin. Let $n_{tb}$ be counts in a group for population $t$ and distance bin $b$, $p_{tb}$ their fractions, $u_t$ the fraction surviving a specified cut, $s_b$ the indicator of survival. Predict the shift in that group by

$$
\widehat\Delta_t = \sum_b p_{tb}(s_b/u_t-1)\widehat f_b .
$$

Coefficients sum to zero. Set the last bin to zero. Estimate the others from survey randoms **in the other sky region only**, using the sum over training groups of their bin field sum minus their bin count times that group's last-bin mean. Divide by the total training random count in the bin. No galaxy microwave values or validation random microwave values are used in this fit. Apply to both populations at once. Keep the original Z121 group masses and subtract the reference prediction. This predicts a difference in shifts. Offsets and differences between populations that are constant in separation cancel exactly.

## Validation

Split the same 238 cells by central right ascension in $[90^\circ,270^\circ)$ versus the complement. The two groups have 108 and 130 cells, respectively, with a large gap in coverage. Verify the geographical separation. Each predicts the other. Pool the held-out numerators. All these maps and the aggregate outcomes have been seen. This is a transfer test on the same survey. It is not independent discovery data.

Prespecify five checks of **measured minus predicted paired change** on standard y. Use C, H and P from Z126 and the two changes in $F_{2.1'}$ at vetoes 60″ and 126″. Expect small C misfit. Assess whether the remainder still indicates a dependence on galaxy selection beyond nearest distance. Include the total despite its linear dependence on C and H. Use 19,999 spatial bootstrap draws with complete refitting of both sides per draw, common draws for all terms, preserving the two region sizes by resampling separately. Calculate a simultaneous 95% interval using the 95th percentile of the maximum absolute bootstrap displacement in units of the marginal bootstrap standard error. Check results at the six larger grids from Z121 and by deleting each primary block with refits. Report raw prediction errors at both populations and in each fold. Treat inference as approximate given block dependence, estimated calibration, prior inspection and small numbers at large scales.

As an internal diagnostic ask whether the simultaneous interval for a discrepancy lies wholly inside ±2 in units $10^{-9}$ in y. This is roughly a quarter of the observed P and much less than either population's 126″ level change. It is a chosen scale for this analysis. An interval containing zero alone will not establish transfer within this tolerance. Compare alternative products, coarser bins, estimates by depth, the single incidence jump approximation and changes in local radio environment as secondary checks. Account for the fact that two large errors can cancel. Preserve counterexamples and avoid a physical attribution from a small discrepancy. Use the Z126 compact inputs and [storage guard](storage.md).
