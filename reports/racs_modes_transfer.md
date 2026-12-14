# What can a local point-source prediction rule out?

14 December 2026 · Z97 · [Projection plan](../research/racs_mode_transfer_plan.md) 139de59 · [Ratio plan](../research/racs_mode_ratio_plan.md) bddb4eb · [Angular filters](racs_modes.md)

**The standard y color slope measured in a 2.1′ aperture is −0.719. A centered point model using only the measured middle angular band predicts −0.736.** The numerical agreement conceals substantial uncertainty. The spatial interval for the ratio is **[0.27, 2.43]**. For the mean response of the same sources the interval is narrower at **[0.73, 1.68]**. All six planned residual tests are inconclusive. The data still put limits on a large mismatch in standard y.

These are comparisons of two filters of the same maps. They cannot identify the physical emission or validate the beam in the presence of multiple components. A point-like negative y response could come from a residual foreground. It would not by itself imply negative pressure.

![Observed and projected mean and color slope as a function of aperture and the uncertainty of their difference and ratio](../figures/racs_modes_transfer.png)

[Vector figure](../figures/racs_modes_transfer.pdf). Y refers to standard y. CIB null denotes y with the single cosmic infrared background deprojection. Slopes are per spectral-index unit in every panel. The bars on direct and projected values do not encode their covariance. The lower panels use it explicitly. The two temperature ratios have no finite endpoints.

## Two measurements per location

Use the [Z96 sample](racs_modes.md) with 2,607 ASKAP sources matched to NVSS, and the same 12′ references at 10′ mask clearance. Compare a measured native-pixel disk-minus-annulus aperture O with P, the measurement of the middle band ℓ = 4,200–9,300 multiplied by its local conversion factor. For each source and reference separately, inject a centered Gaussian of unit peak and FWHM 1.6′, the nominal [ACT DR6.02 smoothing](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html). Compute its aperture gain at the exact subpixel position. The [middle-band filter](../research/racs_modes.md) gives unit peak for that template. For an arbitrary trial profile divide its aperture gain by its middle-band response to get the conversion factor.

The average factor for 2.1′ is 0.20588, ranging from 0.19103 to 0.22093 over 18,316 locations. In a flat continuous image with u = 4 ln(2) (R / FWHM)², the response to a unit Gaussian is (1−exp(−u))²/u, here 0.20586. The sampled means at 1.2′ and 2.4′ are 0.40115 and 0.15966, compared with 0.39994 and 0.15967 analytically. Check all [injected shapes](../results/racs_modes_transfer_gain.csv), including shifted sources. An initial array indexing error swapped source and reference axes, stopping the first attempt before fitting. Explicit two-step indexing and [tests](../tests/test_racs_mode_transfer.py) now verify separate axes, exact cancellation for a local template of arbitrary amplitude, and independent mean deletions.

Remove the mean of usable reference positions from O and P separately. Take the unweighted mean over objects, or the linear coefficient of radio index A at fixed 1400 MHz as in [Z95](racs_survivor_pivot.md). Report the difference O−P. A signal can be present at both source and reference, with no assumption that every reference is blank.

## Primary results

The outcome is in 10⁻⁶ for y and μK for tSZ-deprojected temperature. A slopes are per unit change in the observed 887.5 to 1400 MHz index. Refit the slopes, means and residuals together in every deletion. Take the outer limits of seven spatial Student intervals with 0.05/12 in each tail for six outcomes. These estimates are conditional on an already studied sample.

|Product and metric|Observed O|Projected P|Difference with spatial interval|O/P with Fieller set|
|---|---:|---:|---:|---:|
|Standard y, A slope|−0.719|−0.736|+0.016 [−0.619, +0.651]|0.98 [0.27, 2.43]|
|CIB-deprojected y, A slope|−0.729|−0.663|−0.065 [−0.881, +0.750]|1.10 [0.16, 5.98]|
|Temperature, A slope|−0.363|+0.648|−1.011 [−7.380, +5.358]|All real numbers|
|Standard y, mean|−0.631|−0.558|−0.073 [−0.315, +0.169]|1.13 [0.73, 1.68]|
|CIB-deprojected y, mean|−0.598|−0.472|−0.126 [−0.395, +0.142]|1.27 [0.75, 2.22]|
|Temperature, mean|−0.425|+0.712|−1.137 [−2.544, +0.270]|All real numbers|

For each spatial partition reconstruct the covariance using twice the covariance equal to the variance of O plus the variance of P minus the variance of O−P. Recheck the last term against the saved residual deletions. For a trial ratio r accept values with (O−rP)² no greater than the squared critical value times the estimated variance of O−rP. Solve the quadratic inequality on the entire real line and take the union over angular grids. This [Fieller procedure](https://arxiv.org/abs/0711.0198) allows disjoint or unbounded sets. Treating P as known would miss a major uncertainty. The approximation here is in the spatial variance and Student reference, even though the quadratic inversion is exact.

[Estimates and checks](../results/racs_modes_transfer_main.csv) · [Grid results](../results/racs_modes_transfer_grid.csv) · [Deletions](../results/racs_modes_transfer_delete.csv) · [Ratio sets](../results/racs_modes_ratio_sets.csv) · [Covariance](../results/racs_modes_ratio_grid.csv)

## Sensitivities and a conditional bound

At 1.2′ and 2.4′ the standard y color residuals are −0.158 and −0.015. At 2.1′ they are −0.120 with 24′ references, +0.091 without known cluster regions and −0.119 at fixed 887.5 MHz. The main color residual at the sources alone is −0.075 and at references −0.091. For a 0.3′ template offset the paired result is +0.074 for a west shift and +0.075 for a north shift. With a 3′ centered Gaussian the color residual becomes +2.30 [+0.66, +3.94] and the mean residual +1.66 [+0.97, +2.34]. Scans over width are descriptive. A 3′ trial has a mean conversion factor 4.11 times the nominal one, and the ratio exceeds 3.62 even when bounding the two gains separately over the observed locations. See [response benchmarks](../results/racs_modes_ratio_benchmark.csv).

Suppose two aggregate contributions to the projected response P have the same sign, one with O/P = 1, one with O/P ≥ 3. If the second accounts for fraction f of P, the total ratio must be at least 1+2f. Thus the upper endpoints for standard y allow this second term to contribute **at most 34% of the projected mean and 72% of the projected color slope**. If the first ratio can be as low as zero, the limits weaken to 56% and 81%. [Other thresholds](../results/racs_modes_ratio_bounds.csv) show the dependence on these assumptions.

These are bounds on *weighted map responses*. They do not bound the fraction of resolved radio galaxies, the fraction of flux from halos or a physical source width. In particular, radio and thermal signals can have opposite signs, signed regression weights can cancel, and a centered injection cannot constrain the spatial profile of the environment. The same-sign assumptions are substantial. [Different samples and filters](radio_shell.md) have rejected the simple point-source model.

## Reproduce

Use [guarded execution](../research/storage.md) after the [Z92](racs_survivor.md#reproduce) and [Z96](../research/racs_modes.md#reproduction) signed measurements. All injections run in memory.

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 160 -- bash scripts/reproduce.sh racs_mode_transfer racs_mode_ratio racs_mode_transfer_figures
```

[Projection](../src/actx/racs_mode_transfer.py) · [Ratios](../src/actx/racs_mode_ratio.py) · [Quadratic checks](../tests/test_racs_mode_ratio.py) · [Figure](../src/actx/racs_mode_transfer_figures.py)
