# Does matching the surroundings change the apparent excess at galaxy centers?

**Z30b · An exploratory comparison using DESI LRGs and ACT · 13 December 2026**

A broad microwave feature tied to the size of a spectroscopic aperture is stronger at galaxy centers than at catalog randoms in the [initial comparison](random_radius.md). **Most of that difference disappears when we match neighbor counts.** The change itself is well measured. The remaining difference has a wide uncertainty. This is a statement about which positions carry the signal and how they are weighted. It puts no direct constraint on a galaxy's own thermal energy.

## Holding the distribution of counts fixed

The original [moving-radius test](moving_radius.md) measures how the residual optical spread at one aperture covaries with an ACT ring contrast at another. Its mean alignment is the mean diagonal minus the mean off-diagonal of the resulting three-by-three matrix. The conditioning fields include real LRG counts around both kinds of centers. Regressing out counts at each radius does **not** guarantee that the residual covariance is the same for different counts, or that the two populations have the same distribution of counts.

For the [comparison specified after looking at the main results](../research/radius_balance_plan.md), we pool the two parts of the random catalog before fitting the optical controls. This admits 1,111 more synthetic positions and slightly changes the random coefficients. Within each native area the original galaxy totals, residual powers and all 144 matrix entries per area were recovered numerically. Neither sample uses center weights from the catalog in the primary analysis.

In each stratum with d galaxies and r synthetic centers, each galaxy receives $r/(d+r)$ and each synthetic center $d/(d+r)$. Both thus contribute $dr/(d+r)$. This is [overlap weighting](https://arxiv.org/abs/1404.1785) with fully discrete probabilities. Each design drops strata absent on either side and areas with fewer than 120 retained objects on either side. We refit the original joint regression per area, side and radius with the new weights. The response retains the original optical units.

* **Area** matches only native 6° areas. **Environment** further matches four redshift intervals, the number in the central 3′ within the radial window (0, 1, ≥2), the count outside that hole to radius 8 (3 through 11 or ≥12) and two more counts in 8–12 and 12–16 (0–2, 3–5, 6–9 or ≥10). Distances are comoving $h^{-1}$ Mpc.
* **Fine** further splits on the innermost mean of the squared projected distance coordinate u and a threshold of three DESI tiles. The separate empty-core check keeps only zero central count, excluding self at a real center.
* **Matched numbers** draws the smaller stratum size on both sides without replacement, then refits on equal counts. **Within** uses the usual sample covariance of raw optical spread and sky contrast in each cell with at least two per side. Weight the two sample covariances by the same harmonic weight. This directly handles sample-size bias under independent sampling within a stratum. The adjustment changes and the data still share structures. Direct sums over unordered differences check the covariance implementation.

![Remaining optical differences under three choices of strata](../figures/radius_balance.png)

The environment fit retains 603,336 galaxies and 2,213,080 synthetic centers in 122,770 strata across 197 areas. Effective sample sizes based on weight concentration are 563,372 and 1,645,836. Spatial correlations reduce available information further. The standardized central count difference falls from .482 to .015, and that at radius 8 falls from .379 to .010. A substantial mismatch remains. Mean line-of-sight separation at the three radii is .54 to .65 pooled SD smaller at galaxy centers. Fine matching reduces the mean projected discrepancy at 8 from .182 to .035 in magnitude but leaves the line-of-sight imbalance. Catalog weights also differ by .19–.20 SD. We cannot attribute the matched result to equality of physical environments. [The continuous balance follow-up](radius_depth.md) matches line-of-sight means and quantifies how much room remains for a difference.

## Paired changes

Units are $10^{-9}$ in y with one regional standard error. Area only uses the same 197 regions as environment for the change. Other rows use their indicated support. Correct both signs with Holm for environment differences and changes together across the two filters and maps.

| Galaxy less synthetic | Areas | Edge y | Edge CIB deprojected | Broad y | Broad CIB deprojected |
|---|---:|---:|---:|---:|---:|
| Area only | 197 | .446 ± .431 | .633 ± .479 | 2.545 ± .749 | 2.480 ± .762 |
| Environment | 197 | −.348 ± .496 | −.087 ± .561 | .404 ± .765 | .326 ± .785 |
| Environment minus area | 197 | −.793 ± .221 | −.720 ± .242 | −2.141 ± .328 | −2.154 ± .338 |
| Fine | 194 | −.254 ± .523 | .307 ± .579 | .335 ± .816 | .359 ± .842 |
| Empty radial core | 196 | −.223 ± .588 | .299 ± .684 | .965 ± .907 | .949 ± .939 |
| Matched numbers | 197 | −.462 ± .552 | −.382 ± .626 | −.042 ± .929 | −.165 ± .933 |
| Within environment | 191 | −.129 ± .556 | .198 ± .611 | .289 ± .808 | .253 ± .829 |
| Within fine | 182 | .103 ± .696 | .461 ± .750 | 1.009 ± .891 | 1.022 ± .900 |

![Paired differences and shifts with pointwise 95% regional intervals](../figures/radius_contrasts.png)

The ordinary broad alignment in the environment comparison is 4.980 ± .788 at galaxies and 4.576 ± .549 at synthetic positions. All four residual contrasts have adjusted p of one. The ordinary broad difference still allows about −1.10 to +1.91 at pointwise 95%. These estimates provide no equivalence guarantee. In contrast, the broad *changes* give adjusted p below $9\times10^{-9}$ and remain below .016 in all nine partitions. Their deletion ranges are [−2.214, −2.012] and [−2.238, −2.023]. Narrow changes pass in the native analysis (adjusted p .00249, .0163), but reach .095 and .183 under alternative partitions.

### Falsifiers and caution

1. **Degrees of freedom.** At radius 16 the weighted environment models use 6.96% and 1.78% of the nominal rows as fitted rank for galaxies and randoms. Residual RMS values are 1.076 and 1.087. Equalizing the sample sizes at 563,680 each makes the rank fractions 6.86% and 6.66%. It gives a slightly negative broad difference with large uncertainty. The within-cell covariance check retains the attenuation.
2. **Other fields.** The compatible ACT cluster pair broad difference, in counts times 1,000, changes from 1.131 ± .124 to −.020 ± .107. Both sides still show a strong response. Incompatible pairs change by −.278 ± .132. The edge temperature difference in the thermal SZ deprojected product is +10.59 ± 4.36 nK in environment. Its broad change is +15.30 ± 6.44 nK. These exploratory controls warrant caution about the interpretation of small residuals. No additional discoveries are claimed from these many diagnostics.
3. **Coverage.** The synthetic usable-area association motivated a 95% requirement in every band. With area weights only, the ordinary synthetic edge and broad alignments remain 1.557 ± .391 and 3.485 ± .733. Usable-area alignments fall to (−1.06 ± .84) and (−1.16 ± .90) times $10^{-5}$. The real-minus-synthetic broad difference is already .292 ± 1.424 before count matching and −.083 ± 1.457 after. At 99.9%, only 27,709 galaxies and 96,139 synthetic centers remain in 81 areas. Fitted rank reaches 41% of galaxies at radius 16. The synthetic broad result, 2.059 ± 2.568, is uninformative. The compatible pair difference there is +.739 ± .313 in counts times 1,000. Coverage and support matter and this test does not dismiss masking bias.

Matching changes the estimand. The matched counts can be part of a genuine signal, including higher-order associations, and [nested layers](radius_layers.md) already carry much of the information. Removing an apparent central excess by changing their distribution cannot establish an absence of such physics. The same data motivated the analysis. Interest lies in the failure of a simple central interpretation.

See [implementation](../src/actx/radius_balance.py), [regional inference](../src/actx/radius_balance_stats.py), [support and rank](../results/radius_balance_support.csv), [mean balance](../results/radius_balance_balance.csv), [all conditional tests](../results/radius_balance_tests.csv) and [bounded reproduction](../research/storage.md). The nine area choices are covariance sensitivities. The tables contain y in millionths and temperature in microkelvin. Use the paired regional errors or the reported changes for contrasts.
