# Where the negative radio aperture temperature comes from

14 December 2026 · Z66 · [Analysis plan](../research/radio_shell_plan.md) at de6af80 · [Direct stack](radio_direct.md) · [Simultaneous shape bounds](radio_shape.md)

At bright radio components that survive the ACT masks, a 2.1′ disk is cooler than sky 4–5.5′ away in the thermal-SZ-deprojected blackbody product. The standard reference annulus alone cannot explain the [negative compensated temperature](radio_direct.md). The most negative half-arcminute bin is displaced from the center in **both** radio surveys. The 1.2′ aperture largely cancels the signal because its disk and ring are both cool.

## Separate disk and ring

Move the mask clearance to 6′ for both components and controls. This leaves 370,781 NVSS and 49,662 SUMSS components over all flux densities. The table shows three previously specified samples. In each row use identical positions and average over available control directions as in [Z65](radio_direct.md). Values are paired temperature differences in **μK**. Each of the first two columns of temperatures uses 4–5.5′ as its local reference.

|Catalog and flux (mJy)|n|Disk (0–2.1′)|Ring (2.1–2.97′)|Disk − ring|0–1.2′ less 1.2–2.1′|
|---|---:|---:|---:|---:|---:|
|NVSS <5|176,605|+0.387 ± 0.063|−0.009 ± 0.051|+0.396 ± 0.040|+1.240 ± 0.054|
|NVSS ≥50|21,114|−1.045 ± 0.198|+0.352 ± 0.151|−1.398 ± 0.130|−0.416 ± 0.166|
|SUMSS ≥50|10,171|−1.603 ± 0.282|−0.148 ± 0.220|−1.454 ± 0.153|−0.191 ± 0.236|

The [planned family](../results/radio_shell_test.csv) uses the disk, ring and last column. The central disk differences and the last contrast for faint NVSS reach the Holm floor of 0.00009. Neither the positive bright NVSS ring (adjusted p = 0.081) nor its core-to-middle contrast (0.064) passes. The disk-minus-ring column is an algebraic check with its own paired uncertainty. [All contrasts](../results/radio_shell_contrast.csv) · [Block sums](../results/radio_shell_block.csv) · [Coarser grids](../results/radio_shell_coarse.csv).

![Temperature and Compton y in native annuli and a point response test](../figures/radio_shell.png)

Shading and bars show 1.96 spatial standard errors, pointwise. “Faint” and “Bright” in c denote NVSS, “South” denotes bright SUMSS. The vertical dashed marks show 2.1′ in a–b and the nominal beam width in d. The gray outer interval contributes to the common background in every bin. [Figure PDF](../figures/radio_shell.pdf).

* In the NVSS bright class the 0–0.5′ bin is +0.04 ± 0.34 μK relative to the outer sky. At 1–1.5′ it is −1.76 ± 0.21. For SUMSS these bins give −0.61 ± 0.47 and −2.22 ± 0.30. The central bin has the most negative standard y in both, −4.57 ± 0.06 and −3.39 ± 0.08 in 10⁻⁶. The minimum location in T was found by inspecting these profiles. The [shape analysis](radio_shape.md) accounts for searching all radial pairs.
* In the two bright classes the inner 1.2′ gives −1.33 and −1.73 μK against the outer sky. Its usual equal-area reference (1.2–1.70′) gives −1.47 and −1.96. The difference is +0.14 and +0.23. A nearly zero difference at this radius therefore hides a larger signal.
* Faint NVSS gives +2.42 ± 0.10 μK within 0.5′ and +0.23 ± 0.07 at 1–1.5′. Again the middle of the y profile is negative (−0.49 ± 0.01 in 10⁻⁶ at r < 0.5′). See [target and controls](../results/radio_shell_profile.csv) and [local differences](../results/radio_shell_far.csv). A wider reference can still contain radiation or a map response associated with the sample.

## Can one rescale by the nominal beam?

The [DR6.02 NILC description](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) gives a 1.6′ Gaussian smoothing. As a deliberately simple model, let G be a circular Gaussian centered on the catalog coordinate. For each source compute the ratio K of its compensated response at 1.2′ and 2.1′ using the **actual** native pixel centers and areas. Take the mean of the paired difference F(1.2′) − K F(2.1′), preserving its spatial covariance. This would vanish for a centered Gaussian signal of arbitrary amplitude with conditionally mean-zero errors and identical subtraction of any constant background. K averages 1.946–1.950 across the three samples.

|Sample|Actual 1.2′ T|Prediction from 2.1′|T residual (μK)|y residual (10⁻⁶)|CIB-deprojected y residual (10⁻⁶)|
|---|---:|---:|---:|---:|---:|
|NVSS <5|+1.176|+0.773|+0.404 ± 0.074|−0.104 ± 0.012|−0.024 ± 0.012|
|NVSS ≥50|+0.139|−2.725|+2.864 ± 0.234|+0.219 ± 0.035|+0.429 ± 0.039|
|SUMSS ≥50|+0.231|−2.821|+3.052 ± 0.299|+0.080 ± 0.050|+0.296 ± 0.051|

In this second family of nine, the SUMSS standard y contrast (adjusted p = 0.113) and faint NVSS CIB-deprojected y contrast (0.090) are inconclusive. The other seven reach the adjusted floor. The [width scan](../results/radio_shell_beam.csv) includes the broader triple-deprojection product as a diagnostic only. Even at a trial 3′ width the bright T residuals are +1.13 ± 0.14 and +1.26 ± 0.20 μK. The bright T discrepancy persists after removing neighbors within 3′, ACT centers within 10′ and components at or above 500 mJy. At the nominal width it becomes +2.23 ± 0.30 and +2.90 ± 0.40 μK.

These are tests of a centered source approximation for a **conditional stack**. The release beam specifies smoothing for a preserved component. An unconstrained spectrum can enter a needlet combination with different weights at different scales and locations. [Coulton et al.](https://arxiv.org/abs/2307.01258) describe the underlying method. Offsets, extended or clustered objects, residual foregrounds, selection on detection, correlated noise and processing can all affect the stack. We have neither identified a unique mechanism nor measured a correction to the instrument beam.

## Checks and reproduction

Use the same [sky cells and resampling scheme](radio_direct.md) as Z65, with two distinct families. Errors in the test tables use the union of cells. Single-sample profile errors use occupied cells. The [extractor](../src/actx/radio_shell_data.py) accumulated areas in fine bins before forming overlapping radial intervals. It confirmed the earlier compensated [measurements](../results/radio_shell_precision.csv) at 1,869,358 valid sites up to rounding. The [analysis](../src/actx/radio_shell.py) compared 20 map and sample means and errors to the earlier 6′ clearance check. The [independent WCS check](../src/actx/radio_shell_audit.py) agreed at [480 positions](../results/radio_shell_audit.csv) to 5.2 × 10⁻¹³ in map units and 5.1 × 10⁻¹¹ for the ratios. Full summaries reproduced in memory. [Run commands and inference details](radio_shape.md).
