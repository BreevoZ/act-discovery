# A wrap error in the original central aperture cut

**Correction note · 14 December 2026.** Comparison of [seven independent mask integrations](mask_translation.md) with the previous unshifted veto stopped at a disagreement after the first 64 areas. The mismatch is real. A small number of otherwise eligible anchors near right ascension 180° were dropped by the historical algorithm.

## Cause

Consider a half-open integer row segment $[l,e)$ of a circular cap on a periodic map with N columns. For a prefix of failed pixel counts P the exact row count is

$$
P(e\bmod N)-P(l\bmod N)+\big[\lfloor e/N\rfloor-\lfloor l/N\rfloor\big]P(N).
$$

The [original calculation](../src/actx/cap_mask.py) assumed a single crossing for a negative left endpoint or an upper endpoint at or above N. A very narrow segment can start at N and end above N. Both endpoints then belong to the next turn and the period difference vanishes. Adding the entire row of failures incorrectly vetoes that center. This can occur within one pixel of the seam, even for a large cap, at a latitude near the top or bottom of the cap.

For new cap queries use [periodic_caps](../src/actx/periodic_caps.py) or independently integrated patches with periodic input. The original module is left intact to reproduce historical selection and preserve provenance of signed inputs. Other historical analyses using this veto have **not** all been re-evaluated.

## Audit on the spectroscopic pair sample

[The independent check](../src/actx/translation_seam.py) selects all 388 candidate anchors in the affected subpixel strip, covering the 9.5′ footprint and both 3.7′ source cuts. It checks historical flags, compares with an explicit nonperiodic cutout spanning the seam, and verifies the exact condition for the old and new results to disagree. New integrals also use a full patch around the shifted apertures. Only three native regions change. [Recovered centers](../results/seam_centers.csv) comprise three real galaxies and 11 and three randoms in the two disjoint halves. All 17 pass main coverage and two pass strict coverage, one galaxy and one random.

[Recomputing the affected regions](../src/actx/seam_impact.py) and propagating their contributions through the same global fits gives the following checks.

* Across [96 Z31 entries](../results/seam_pair.csv), the largest shift in units of the original standard error is 0.00239 or less. In billionths of Compton y, the main broad alignment changes from 17.100136 to 17.101996, compared with a standard error of 2.893. The strict estimate changes from 7.596153 to 7.597490.
* Across [72 primary Z38 entries](../results/seam_coverage.csv) including the geographic sensitivity checks, the largest shift is 0.00346 standard errors. No decision at adjusted p below .05 changes.

These results bound the measured impact on those tables only. Historical results remain in place and reproduce the earlier definitions. [Z39](mask_translation.md) includes an explicit historical arm reproducing all corresponding earlier summaries and uses the corrected seam for new estimates. Its first 16 batches had already passed an all-centers identity test under the original implementation. The [version pair](../research/translation_resume.json) is restricted to those batches. Rebuilding from scratch produces current-version files. Loading the earlier prefix still requires rechecking its summary identities.
