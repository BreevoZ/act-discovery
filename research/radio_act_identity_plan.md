# Z83b · How independent is the spectral substitution?

Informed check after 70984dc, 14 December 2026. At 5,245 identical positions the ACT center-equivalent slopes from the two labels differ by roughly −0.058, close to a previous SUMSS/RACS contrast. This comparison is coupled by construction. Quantify the coupling before interpreting agreement.

After the same cell, flux and even-geometry controls let $W=\ln(F_{1400}/F_{843})$, $V=\ln(F_{1400}/F_R)$, $a$ be the Q slope of an outcome on its own, $b_W,b_V$ the corresponding slopes of W and V, and $h_W,h_V$ the slopes on W or V after additionally controlling Q. If labels enter linearly then $g_W=a/h_W-b_W$ zeros the Q slope conditional on $W+g_W Q$ when identified, and similarly for V. Therefore

$$g_W-g_V=(b_V-b_W)+a(1/h_W-1/h_V).$$

The first term is exactly the Q coefficient of the log SUMSS/RACS flux ratio. If a vanishes the ACT response cancels completely even when the radio slope is unrelated to a gain. Measure that term and the remainder for the linear estimates and compare them with the [nonlinear roots](radio_act_inverse_plan.md) on these same triples. Use identical paired deletions for both labels in each of the seven spatial grids. Verify the linear identity numerically at every deletion and report any missing roots. Use 95% descriptive Student envelopes. Agreement will not count as an additional independent detection.
