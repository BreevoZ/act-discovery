# Z123b · Separate an overly conservative limit from a true reversal

14 December 2026. In [Z123](act_filter_stack_plan.md) through db27e40 the worst broad-band spatial weight mixtures pass the previously specified fixed-sky test. Single-degree spectra from 32 to 1,023 can give conservative upper limits above one. The four flagged cases are T in the north at 65 and 66 and y in the south at 45 and 109. The response stress tables suggest a much smaller downside than the full two-sided 5% penalty. This is a follow-up on known outcomes. Keep the original criterion visible.

## Combining two positive mixtures

Keep the fits and maps fixed. For an independent mean-zero, variance-one mark field with isotropic angular covariance, the conditional background variance is a nonnegative combination of the [single-multipole variances](../results/act_filter_stack_window.csv) and the independent diagonal. The signal model is still a separate centered injection per measurement. It can have nonnegative amplitude varying over sites, multiplied by the corresponding mark. Then the expected response is its positive-amplitude average over sites. A sharp cutoff, or a mixture of sharp cutoffs, can likewise vary by site.

Replace the 0.95 lower bound by the one-sided realized ratio bound from the [Bernstein construction](../reports/act_filter_robust.md). Compute three cases.

1. Arbitrary nonnegative amplitudes, at least one positive. Use the most adverse ratio across sites and cutoffs.
2. Equal amplitudes before marking, arbitrary cutoffs per site. The ratio of averages exceeds t if the sum of the per-site minima of V minus t times A is positive. Find the extremal value by this root, bracketing it with control coefficients from one side and actual model evaluations from the other.
3. Equal amplitudes and one common transfer. Take the minimum ratio after summing site responses, with the same interpolation checks.

Include error budgets, approximation slack and feasible adversaries. Check that each tightening is justified and compare to sharp nominal cutoffs. Report spatial sensitivity on the four primary map and region pairs. If single-multipole gains fail under deletion, distinguish full-design statements from inference to a different sky. Check low degrees including the coherent monopole for actual reversals. The regularity of a velocity field and effects of map noise or coherent intrinsic signals are outside this experiment. Reuse all native positions. Follow the [Windows interlocks](storage.md).
