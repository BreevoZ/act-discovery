# Geographic transfer of radio-stack calibration

14 December 2026 · Z71 · [Plan](../research/radio_declination_plan.md) at 0cf8c3a after observing directional errors in [Z70](radio_cost.md). Exploratory, reusing the same observations.

When we fit at negative declinations and predict at positive declinations, the average error in the 5–50 mJy group at 2.1′ is **−0.224 ± 0.054 μK**. With training and evaluation reversed, it is **+0.117 ± 0.054 μK**. The small-cell difference looks pronounced. Accounting for the specified comparisons and repeating the errors at coarser scales leaves an interval including zero. A single universal calibration has yet to be demonstrated.

## What changes between the two predictions?

Use the [paired ACT contrasts](radio_blackbody.md). N and S designate the positive and negative halves of |Dec| < 19.5°, both using NVSS. There are 78,291 and 55,402 components in the intermediate range. Fit control moments using only offsets associated with the faint and bright training groups (<5 and ≥50 mJy), then match the two training means. Use the **same 12 slopes per contrast** on every component in a test side. There is no fit to any intermediate position. This split is geographically disjoint by component. The offset footprints can overlap near the boundary.

With paired mean inputs x and target t in each test half, write $w_N,w_S$ for slopes learned in each training half. Bars average the two sides with equal weight. The difference between cross-prediction errors satisfies the identity

$$ (t_N-x_N w_S)-(t_S-x_S w_N)
 = \underbrace{(t_N-t_S)-(x_N-x_S)\bar w}_{\text{shared slope}}
 + \bar x (w_N-w_S). $$

To split the last term, let $w_{ij}$ denote a fit to control second moments from side i and endpoint means from side j. The control contribution uses $\bar x(w_{NN}+w_{NS}-w_{SN}-w_{SS})/2$. The endpoint term uses the remaining difference. This averages both possible orders of replacing the inputs to the fit. These are algebraic contributions. Sky and selection differences can affect all of them.

|Contribution|2.1′ (μK)|Approximate interval|Outer (μK)|Approximate interval|
|---|---:|---:|---:|---:|
|Difference with common slopes|−0.211|[−0.429, 0.006]|+0.250|[0.001, 0.499]|
|Control moments|+0.003|[−0.014, 0.020]|−0.006|[−0.027, 0.016]|
|Training endpoint means|−0.134|[−0.373, 0.106]|+0.157|[−0.137, 0.451]|
|Total|−0.341|[−0.717, 0.034]|+0.401|[−0.077, 0.880]|

Use [six larger partitions](../results/radio_declination_coarse.csv) plus 6° cells from the [previous test](radio_cost.md). Refit all four combinations after each deletion. Envelope approximate simultaneous 95% Student intervals for eight comparisons. Only the outer contrast with a common slope excludes zero, by **0.00145 μK** at the lower limit. This is particularly sensitive to assumptions about spatial dependence. All six separate-bin transfer differences have intervals spanning zero when assessed as their own family. [Tests and all limits](../results/radio_declination_test.csv).

![Contributions to north minus south, shared-slope robustness and changing error bars](../figures/radio_declination.png)

Panels a–b use simultaneous intervals. Panels c–d use 1.96 standard errors, pointwise. Blue diamonds give the compensated 2.1′ result and green circles the 2.5–3′ less 1–1.5′ result. The RA split in c replaces declination with a different test axis. [PDF](../figures/radio_declination.pdf).

## What survives closer matching?

* At 2.1′ the [control RMS](../results/radio_declination_control.csv) in T is 14.25 versus 17.61 μK. The [intermediate sky stacks](../results/radio_declination_stack.csv) have T means of −0.233 and +0.063 μK, B of +1.090 and +1.323 μK, and y of −0.327 and −0.380 in units of 10⁻⁶. Switching only the control sample changes the fitted prediction difference very little after enforcing the endpoint means. With unconstrained regression, the control contribution instead measures −0.086 ± 0.018 μK.
* Use the **same** averaged calibrated slope on both samples. The 2.1′ difference is −0.211 ± 0.050 μK. Matching the three flux shares to their two-side average gives −0.211. For common right ascension coverage, bin the 6° cell centers into 30° intervals. Within each interval with intermediate counts n and m, multiply all observations in the first side by m/(n+m) and the second by n/(n+m). Apply these factors in training and evaluation, recomputing them in each deletion. The difference is −0.204 ± 0.061.
* [NVSS depth changes near −10°](https://www.aanda.org/articles/aa/pdf/2013/07/aa21215-13.pdf#page=9) and [faint density variations](https://academic.oup.com/mnras/article/329/2/L37/997189) motivate restricting both training and evaluation to |Dec| < 6°, or dropping the 5–10 mJy bin in evaluation. The respective differences are −0.200 ± 0.090 and −0.237 ± 0.073 μK. Restricting the test set to isolated components gives −0.172 ± 0.066. Increasing mask clearance to 10′ gives −0.241 ± 0.055. Splitting by right ascension instead (0–180° first, cell centers) gives +0.056 ± 0.048.
* Using the training groups and intermediate validation groups on the **same** side gives −0.108 in N and −0.027 μK in S. Their difference is −0.081 ± 0.068. The calibration may depend on region. Survey selection, spatially varying noise, effective frequency weights and astrophysical populations may all matter. These data cannot distinguish them by declination alone.

[All regional fits](../results/radio_declination_main.csv) · [Implementation](../src/actx/radio_declination.py) · [Reversal and matching tests](../tests/test_radio_declination.py). The code recovers the earlier disjoint-sky estimates, standard errors and deletion extrema and checks both accounting identities after every deletion.

## Reproduce Z70–71

Use the same validated local [summary and environment as Z69](radio_predict.md) with both [Windows readers](../research/storage.md) active. No new sky data or additional archives are needed.

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 128 -- bash scripts/reproduce.sh radio_cost radio_declination radio_cost_figures
```
