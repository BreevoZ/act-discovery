# Individual directions recur among mildly extended low-frequency radio sources

14 December 2026 · Z109 · [Plan](../research/racs_repeat_axes_plan.md) 1dec4c5 · [New catalog columns and hashes](../research/racs_shape_input.md) 83e8b4e

**The two ASKAP measurements agree in direction more often for the same source than for nearby objects of the same catalog class.** For sources classed as resolved at the second epoch, the excess alignment is 0.221 [0.116, 0.327] for flat spectra and 0.329 [0.280, 0.377] for steep spectra. The comparison uses objects whose first measurement looks nearly round at 25″ resolution. The recurrence is of interest because [the microwave association with the resolved label](racs_mid_replication.md) is strong among the flat sources. We have yet to establish which of them carry the direction signal.

![Alignment with the PSF, same and neighboring source products, and local swaps](../figures/racs_repeat_axes.png)

[PDF](../figures/racs_repeat_axes.pdf) · [Shape audit](../results/racs_repeat_geometry.csv) · [Contrasts](../results/racs_repeat_main.csv) · [Variants](../results/racs_repeat_variants.csv). Panel a uses all the sources in each group. Panels b and c use the same angular pairs and spatial deletion intervals. Panel d uses separate sources for every pair and shows the central 95% of a local exchange distribution in gray.

## Measurements

Start from the [23,907 radio-selected objects](racs_at20.md). In particular, require a single low1 Gaussian with integrated to peak ratio below 1.12, isolated at both low frequencies in the projected catalogs, mutual low-epoch separation ≤6″ and an isolated 25″ RACS-mid match. The geometric mean F of the two integrated 887.5 MHz fluxes is in [20, 300) mJy. Define Aₘ as log(mid flux/F) divided by log(1367.5/887.5), with flat meaning Aₘ ≥ −0.5. The quantities here are measured at different epochs. Use the existing sample before any selection on ACT or SPT. Flag 1 denotes low2 resolved and 0 unresolved. Keep the low2 classification S or M separate. As [Duchesne et al.](https://doi.org/10.1017/pasa.2026.10225) explain, the original PyBDSF code can predate regrouping. Both epochs are ASKAP surveys. The low1 catalog measures Gaussians and the low2 catalog measures sources.

With major and minor FWHM a and b and PA θ east of north, define

$$
P=(a^2-b^2)e^{2i\theta},\qquad t=a^2+b^2,\qquad
e_1=P_1/t_1,\quad e_2=(P_2-P_{\rm PSF})/t_2 .
$$

The nominal [low1 PSF](https://arxiv.org/abs/2109.00956) is circular. For a Gaussian image the angular covariance adds under convolution, hence the subtraction before forming a direction. Normalize by the **observed** trace, which remains well behaved for an unresolved source. Preserve signed moments. The statistic is a proxy for a repeated axis, especially for complex sources. Transport $e_2$ along the great circle to low1. Put $u=e/|e|$ with exact zeros left at zero (16 low1, no low2). The approach is related to comparing position angles of [radio and optical detections](https://academic.oup.com/mnras/article/488/4/5420/5542241). Here the two measurements are at the same frequency, and we control for the [strong local direction field](racs_axis_split.md).

## Is the beam convention credible?

* Before subtraction, the average cosine of twice the angle between fit and beam is 0.823 for resolved flat and 0.769 for resolved steep sources. After subtraction it is −0.005 and −0.024. The median ratio of the beam anisotropy to the fitted trace is 0.097 and 0.095, large compared with median corrected vector lengths of 0.039 and 0.052.
* Recover the larger eigenvalue as $(t_2-t_{\rm PSF}+|P_2-P_{\rm PSF}|)/2$. Take the square root of its positive part for this diagnostic only. For positive low2 catalog deconvolved major axes in the two resolved groups, median absolute differences are 0.034″ and 0.031″. Conjugating the beam spin gives 1.77″ and 1.48″. Adding the beam spin gives 2.47″ and 2.21″.
* There are 71 and 553 catalog zeros even among resolved sources. These account for all discrepancies larger than 1″ there. Censoring and the finite precision of the inputs matter. We retain these rows in the primary measurement. Additional comparisons omit them or require agreement better than 0.1″ at both ends.

## A paired difference

Use each unordered pair of distinct sources in the same flag, band and S/M code with separation in [0.05°, 2°). Let T transport from j to i. For each epoch define $d_k=u_{ki}-T u_{kj}$. Estimate $D=\langle d_1^*d_2\rangle/2$ with equal weight per pair. Its real part is exactly the difference between the average of the two same-object and two cross-object alignments. An orientation field common to the two positions after transport cancels in each difference. A direction changing rapidly on the scale of a pair can remain.

| Flag | Spectrum | Sources used / eligible | Pairs | Same | Nearby | Excess and outer interval |
|---|---|---:|---:|---:|---:|---|
| 1 | Flat | 782 / 984 | 979 | 0.19871 | −0.02277 | **0.22148 [0.11563, 0.32733]** |
| 1 | Steep | 9,934 / 9,940 | 76,344 | 0.34438 | 0.01558 | **0.32880 [0.28030, 0.37731]** |
| 0 | Flat | 2,681 / 2,795 | 5,487 | 0.01474 | −0.03193 | 0.04668 [0.01428, 0.07907] |
| 0 | Steep | 10,187 / 10,188 | 67,274 | 0.01136 | −0.03514 | 0.04650 [0.02935, 0.06366] |

Both primary lower limits are positive. Omit every pair touching a deleted region, counting an internal pair once. Take Student limits with 0.0125 per tail across the seven sky partitions and deletions by low1 tile and low2 field. Use the lowest lower and largest upper among the nine partitions. The intervals are spatial approximations with no claim of coverage for all the variants. [Partitions](../results/racs_repeat_grids.csv) · [Primary deletions](../results/racs_repeat_delete.csv).

The statistical units are clustered. Endpoint mass is proportional to pair count. In the resolved flat class its inverse sum of squares is 587.5, the largest weight being 0.41%. The M code contributes 926 pairs with excess 0.228. The 53 S pairs give 0.114 [−0.186, 0.414]. Extending the result to all single-component objects would be unwarranted. In the unresolved steep group, the small positive excess relies in part on a **negative** neighbor term, −0.035 [−0.053, −0.017]. This could reflect variations in imaging, selection or source properties across the sky.


## Falsification checks

1. **Exchange the second epoch.** Form disjoint pairs by accepting the nearest remaining eligible edge first, using only geometry and sample labels. Exchange the two low2 vectors in a pair with transport to the new position. This exactly negates both parts of D and exchanges the same and nearby terms. Under conditional exchangeability the null SD for the real mean is the square root of the sum of squared pair contributions divided by pair count. The simulated SD must agree to 5%. With 329 flat and 4,719 steep disjoint resolved pairs, the observed excesses are 0.211 and 0.354. None of 16,383 independent sign assignments per group attains an absolute value this large. The plus-one rank is 1/16,384 in each group. These ranks are conditional on the exchange model. The probability of a physical interpretation is a different question.
2. **Improve the match.** Also require the same tile, same field and an absolute log F difference below 0.25. The disjoint resolved samples fall to 106 and 3,436 pairs, with excesses 0.320 and 0.336. Both rank first again. A further cut below 1° leaves 32 disjoint flat pairs with 378 exceedances. Exchangeability within pairs may fail for source-specific instrumental effects and spatial residuals. [Swap trials](../results/racs_repeat_exchange.csv)
3. **Check dependence on the beam.** Leaving the low2 beam in gives resolved excesses of 0.102 and 0.175. With the correction and both deconvolutions within 0.1″ of their catalog major axes they are 0.217 and 0.339. Replacing the unit orientations by both measured vectors e gives 0.000883 [0.000600, 0.001165] and 0.001365 [0.001199, 0.001530]. This amplitude-sensitive version does not rely on assigning a direction to an almost circular fit.
4. **Check scale and handedness.** At separations below 1° the excesses are 0.197 and 0.324. At 2°–4° they are 0.253 and 0.336. The imaginary parts on primary support are −0.030 [−0.088, 0.028] and −0.005 [−0.019, 0.009]. The raw steep value −0.034 includes a nearby term of −0.029. There is little evidence here for object-specific rotation. In an [angle stress test](../results/racs_repeat_angles.csv), imposing a systematic ±1° on the fitted low2 PA **before** beam correction gives real excesses of 0.213–0.234 and 0.327–0.330. Individual corrected angles can shift by much more. These shifts are hypothetical.

The data support some stable object-specific information in the measured axis. They do not yield the fraction of extended objects, separate intrinsic structure from repeated source-dependent processing, or identify a jet. The next question is whether microwave-selected objects carry the same degree of recurrence at comparable measured spectrum, flux and radio label.

## Reproduction

Under the [storage controls](../research/storage.md), using [existing radio inputs](racs_at20.md#reproduction) and [verified shape files](../research/racs_shape_input.md), run

~~~bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 176 -- bash scripts/reproduce.sh racs_shape_input racs_repeat_sample racs_repeat_axes racs_repeat_exchange racs_repeat_figures
~~~

[Moments](../src/actx/racs_repeat_sample.py) 859fd68 · [Pairs](../src/actx/racs_repeat_axes.py) 592f570 · [Local exchanges](../src/actx/racs_repeat_exchange.py) f799ca9 · [Figures](../src/actx/racs_repeat_figures.py) b3d51fc. Tests cover [Gaussian addition](../tests/test_racs_repeat_sample.py), [frame rotations and exact deletions](../tests/test_racs_repeat_axes.py) and [disjoint swaps](../tests/test_racs_repeat_exchange.py). All nine outputs matched their original hashes during replay. The full suite passed 1,485 tests.
