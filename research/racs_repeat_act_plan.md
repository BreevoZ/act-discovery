# Z110 · Are ACT matches concentrated in the reproducible radio shapes?

14 December 2026 after [Z109](../reports/racs_repeat_axes.md) through b3d51fc. Overall alignment and the microwave matches have been examined separately, including an AT20G position analysis. This is a prospective specification of new contrasts on an already studied sample. It is not an independent blind survey.

## Hypotheses

Low2 flag 1 predicts more ACT and SPT matches at matched 887.5 MHz brightness and 887.5–1367.5 MHz spectrum, most clearly on the flatter side in absolute percentage points. The label also marks more objects with a persistent radio direction. These two properties need not occur in the same objects. A compact core could produce microwave emission with little coherent low-frequency structure, or a stable elongated component could be associated with the same emission. Test both directions.

## Primary

Use the [Z109](racs_repeat_axes_plan.md) radio sample within the [Z101](racs_mid_plan.md) ACT north or south geometry. Select **low2 flag 1, Aₘ ≥ −0.5**. Compare ACT mask centers within 40″ with no center there. A mask center is a geometric label, not a flux estimate. Use the same coarsening as Z101 with separate north and south cells, S/M code, natural log F in 0.20 bins from 20 mJy and Aₘ in 0.10 bins from −0.5. Give each shared cell mass n₀n₁/(n₀+n₁). Compare the weighted mean among matches minus the weighted mean among nonmatches. Record raw and effective sizes, and the balance of measured radio properties.

1. Use the real part of the same-object spin product $u_1^*u_2$ in the common frame.
2. Use a local correction to this product. Start with all 23,907 radio sources as references, assigned to four groups as in [Z107](racs_axis_split_plan.md) by low1 ID with seed 262077. Estimate the local mean direction vector for each epoch in each group by transport, with a Gaussian of width 1° truncated at 3°. Exclude the target group. Require at least two neighbors per reference group and at least two groups. Average the real part of $(u_1-m_1^g)^*(u_2-m_2^h)$ over all ordered distinct eligible g and h. Residual vectors retain their amplitudes. This prevents a common calibrator object from appearing in both factors. Use the same supported targets for both comparisons.

Require both contrasts to exclude zero in the same direction at 0.0125 per Student tail, across all seven RA partitions, low1 tiles and low2 fields. Rebuild all affected references, support and weights on deleting objects in the omitted region. Use the outer interval. If one fails, retain the full result. Neighborhood correction can remove sky signal and depends on the suitability of the reference population.

## Controls and other outcomes

Check imaginary and amplitude-weighted moments, elongations, uncorrected low2 directions, coherence with the beam, measured radio change, separate regions, steep sources, flag 0, bin sensitivity, additional matching by radio size and change, and displaced positions. Compare SPT-SZ synchrotron and AT20G separately. Quantify central label overlap. Association within flag is susceptible to conditioning on noisy size and selection. Avoid claiming that the flag causes detection or that the presence of a radio axis establishes a jet. Maintain [host monitoring and bounded stages](storage.md).
