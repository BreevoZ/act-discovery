# Z78 · Is the radio spectral index asymmetric in east and west across survey pointings?

14 December 2026 after 32721e9. The [Z77c phase scan](radio_pointing_plan.md) is a discovery measurement. In the 30–300 mJy, |b| > 20° radio overlap, the fitted index slope versus distance squared is +0.089 when the entire SUMSS pointing design is moved east by a quarter of its RA period and −0.101 when moved west by the same amount. The peak proxy moves similarly. In contrast the equality rate of peak and total flux and the uncertainty proxy have extrema close to zero or half a period. The published [SUMSS pointing design](https://arxiv.org/pdf/astro-ph/9812083#page=15) and post-survey [catalog notes](https://academic.oup.com/mnras/article/382/1/382/984626) motivate checking spatial calibration. No claim as to the responsible catalog or physical cause.

## Fixed parity test

At the NVSS position let D(t) be squared great-circle distance in deg² to the nearest SUMSS design pointing after adding t periods of 3.75° to every pointing's RA. Let

$$Q=[D(1/4)-D(-1/4)]/2.$$

At fixed declination, reflecting RA about a meridian through a grid column changes Q to −Q and preserves D(0). Test α and the proxy ln(F1400 / peak843)/ln(1400/843) versus Q, adjusting for D(0), log F1400, its square and 18° RA × 0.5° Dec intercepts. Estimate effects per unit Q. Use the [Z76 reciprocal pairs](radio_gradient_plan.md) after the original 15″, 90″ and dual flux cuts, −40° ≤ NVSS Dec < −30°. No ACT mask or footprint selection.

* Replication A uses 18 ≤ F1400 < 30 mJy, |b| > 20°. The unshifted distance result on these sources was seen, but the odd response and rotated-grid slopes were not.
* Replication B uses 30 ≤ F1400 < 300 mJy, 12° < |b| ≤ 20°. The spectral mean in two strips was examined. No observation in these two sets is in the Z77c bright overlap discovery set.
* Expect a positive slope. Use two-sided Bonferroni Student intervals across the two outcomes in the two replication sets, with envelopes over the seven RA partitions. These are replications on separate rows, with possible shared regional systematics. Include the discovery sample and a fainter lower-latitude check as diagnostics. Retain both total and peak results even if one fails.

## Challenges and interpretation

* Report the exact contribution from integrated / peak, flat fraction, peak error, position residuals and fitted shapes. Compare compact, brighter and close matches, less restricted low-frequency flux, clipped indices, finer spatial intercepts, separate RA blocks and hemispheres. Report individual pointing rows and dependence on scale. Test sensitivity to the projected grid and position of the other survey.
* Check odd and even geometry under exact reflection and a one-period shift. Include within-mosaic adjustment, a simple sky trend and dependence on possible astrometric miscentering. A measurement tied to the grid can be a selection effect, a gain error, array or fitting response, or a chance alignment. Do not identify the effect as a sensitivity correction without separate tests. Do not alter catalog fluxes.
* If supported, look for a predicted **deficit** on the high-Q side in the independently defined number density above a SUMSS peak threshold and a weaker or absent effect in NVSS counts. Check ACT masks and microwave signal as external outcomes with no physical reason to follow this radio phase. Test proposed corrections by prediction on held-out sky. These would be follow-up diagnostics with a separate design. Reuse local data under the [storage rules](storage.md).
