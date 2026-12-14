# Z82 · Does a radio phase correction improve prediction of ACT masking?

14 December 2026 after 243d1e7. [Z74](../reports/radio_spectrum.md) and [Z75](../reports/radio_fainter.md) measured mask and microwave associations in two strips. [Z80](../reports/racs_compare.md) located a repeating spectral and astrometric shift relative to RACS. We know both ingredients. We have not tested the signed radio pattern against the corresponding ACT mask outcomes or the value of an external calibration for predicting them.

## Fixed transformation

Let $k=\ln(1400/843)$, $Q$ the [Z78 signed variable](radio_parity_plan.md) at the original anchor, and $g$ the measured slope in the log SUMSS/RACS integrated flux ratio. An illustrative corrected SUMSS flux is $F_{843}\exp(-gQ)$. This gives $\alpha_g=\alpha+gQ/k$. Use the **S2** slope from −48° to −40°, $g=-0.030846$ per deg² rounded before use. That declination range is disjoint from both ACT samples. S1 gave a stronger estimate (−0.055126) in overlapping declinations. Use S1 and opposite-sign S2, double S2 and no adjustment as checks. Neither proximity in radio frequency nor shared angular structure guarantees that g is an absolute gain error.

Use exactly the [original and faint pairs](radio_spectrum_plan.md) with valid 24′ controls (at least two positions). Keep 18 ≤ F1400 < 300 mJy, 20 ≤ F843 < 500 mJy, isolation >90″ and reciprocal matches within 15″. Keep membership and every ACT coordinate unchanged. This assesses a change to a predictor on the selected sample, leaving flux-limit selection itself uncorrected.

## Two predictive tests

Fit a binary logistic model on the southern strip, score it in the northern strip, then reverse. Use the two responses separately.

1. Presence of a translated ACT S mask center within 40″ at the source, as defined in [Z75b](radio_overlap_plan.md). This is a candidate association that strongly contributed to spectral selection.
2. Rejection by the actual S mask using 3.7′ clearance at the source, including coincident coverage from other holes.

For each of raw α and adjusted α independently fit the same eight terms. These are intercept, $u=\ln(F_{1400}/50)$, $u^2$, $v=\operatorname{clip}(\alpha,-1.6,0.6)+0.7$, $v^2$, $uv$, $(v-0.2)_+$ and $u(v-0.2)_+$. Penalize half the sum of squared non-intercept coefficients once in the total negative log likelihood. Use no mask-derived predictor, sky label or test-set normalization. Primary statistic per response is the total gain in Bernoulli log probability on held-out objects divided by their pooled number. Positive means better. Use paired RA deletions across both strips, refitting training models at every deletion, the same seven spatial grids and a two-sided Student family of two. The external g is frozen. A separate check can include variation in its training-region fit. Preserve negative or inconclusive results and both directions.

## Attribution and robustness

- Report change in Brier score, probability differences and normalized means for each direction and flux group. Include a model trained without spectral information for scale. Inspect calibration and sensitivity to the sign and scale of g. Fit on withheld RA sectors as a diagnostic if needed.
- Quantify which components cross the flat/steep boundary and repeat Z74 balanced differences and Z75 continuous effects using the new α. Compare center-minus-offset mask clearance, survivor y and temperature. Use paired deletions of the two analyses to quantify changes. Check flux-only Q dependence and Q slopes conditioning additionally on the spectral label. For the centered mask probability, a positive bias in α at high Q predicts a negative residual at a fixed observed label. Distinguish geometric dependence from the change in the predictive score.
- Check row identity, matching-induced bias, label counts and support. The trials concern one fixed radio correction. They do not exclude effects from declination dependence, missing objects or other survey systematics. No refitting of public mask geometry or changes to raw fluxes. Reuse project data under the [host safeguards](storage.md).
