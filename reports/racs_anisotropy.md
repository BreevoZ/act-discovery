# Is radio anisotropy informative at a fixed apparent area?

14 December 2026 · Z111–111b · [Conditional test](../research/racs_anisotropy_plan.md) 627ac6e · [Forward rotation checks](../research/racs_rotation_plan.md) b8d1a87

**The two-group test failed.** In the resolved steep-spectrum sample, an increase of 0.02 in the beam-corrected shape amplitude is associated with 0.61 percentage points fewer excess ACT matches at comparable apparent size, brightness and spectral index. The flat-spectrum estimate is larger but uncertain. Restricting to nonnegative inferred shapes whose resolved label survives every beam-relative angle leaves the steep estimate negative with an interval that includes zero. The data do not establish an intrinsic effect of shape.

![Conditional slopes, discrepancies from Gaussian area and the orientation sensitivity of the catalog flag](../figures/racs_anisotropy.png)

[Vector figure](../figures/racs_anisotropy.pdf) · [Main and alternative analyses](../results/racs_anisotropy_main.csv) · [Support](../results/racs_anisotropy_support.csv) · [Rotation checks](../results/racs_anisotropy_geometry.csv). Panels a and b have **different horizontal scales**. The shaded row is primary. The lower panels separate the original S and M source codes. A rotation changes the model classification for a fraction of orientations between zero and one. Panel d compares the percentage of sources that can change class with the expected percentage for one uniformly drawn orientation per source.

## What is being held fixed?

Radio morphology and spectrum have long been related in surveys, including the [NVSS and FIRST comparison](https://arxiv.org/abs/0806.0650) and [TGSS and NVSS spectra](https://arxiv.org/abs/1711.11367). Here the immediate motivation is [Z110](racs_repeat_act.md). Given low2 flag 1, ACT matches had lower apparent anisotropy than nonmatches in cells of radio flux and color. Does this persist when overall apparent area is similar? We use the same catalogs, so this is further investigation of an exploratory association.

Use the [isolated ASKAP sample](racs_repeat_axes.md#measurements) and the same [ACT DR6.02](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) sky support as Z110. F denotes geometric mean integrated flux of the two 887.5 MHz measurements, Aₘ the spectral index from F to the mid-band total at 1367.5 MHz. Flat means Aₘ ≥ −0.5. Use the 40″ match indicator at the low1 position minus the average at eligible 24′ displacements, multiplied by 100. A match is proximity to the translated center of an ACT source subtraction mask. Separate spectral groups and use flag 1 for both primary tests.

* R is the low2 integrated to peak ratio. Let s be its peak signal-to-noise. The [empirical resolution envelope](racs_boundary.md) E(s), fitted outside the broad original comparison pool, defines $m=\ln[R/E(s)]$. It predicts the [published low2 flag](https://doi.org/10.1017/pasa.2026.10225) incorrectly for 28 of 23,907 objects, all within 0.00034 of the boundary in m. Use actual flags for membership. [Audit](../results/racs_anisotropy_audit.csv)
* Let χ be the magnitude of the low2 quadrupole after subtracting the PSF quadrupole, divided by the observed trace, as in [Z109](racs_repeat_axes.md#measurements). For a source with axes a,b the numerator before subtraction has magnitude a² − b². This proxy is sensitive to asymmetric structure, Gaussian fit error and beam mismatch. χ and m have correlations 0.637 and 0.749 across all radio-selected resolved flat and steep objects.
* Use fixed effects for every combination of sides of −40° declination, low2 S/M code and bins of 0.2 in ln(F/20 mJy), 0.1 in Aₘ from −0.5 and 0.025 in m from zero. Regress the within-cell response on χ/0.02, continuous m, ln F, Aₘ, signed and absolute local log flux change, log low2 noise, log beam axes and low2 field radius. The coefficient represents a partial slope in pp averaged across sources. Apparent size is a measured ratio with errors correlated with the predictor. The selection itself can generate conditional correlations.

## Results

| ACT resolved | N | Used | Shared cells | Effective information count | Slope per 0.02 | Outer interval, pp |
|---|---:|---:|---:|---:|---:|---:|
| Flat | 774 | 458 | 160 | 112.5 | −3.883 | [−11.681, +3.915] |
| Steep | 7,406 | 6,637 | 1,152 | 1,355.3 | −0.613 | [−1.044, −0.183] |

Singletons carry zero weight. For residualized predictor x, the information fractions are $x_i^2/\sum_j x_j^2$. The table gives the inverse sum of squared fractions. The maximum fractions are 3.08% and 0.55%. The RMS residual χ among used rows is 0.0256 and 0.0240. The full normalized designs have condition numbers 2.05 and 1.86. [Highest information fractions](../results/racs_anisotropy_influence.csv)

Recompute on removing each region on seven right ascension grids, low1 tiles and low2 fields. Take the outer Student limits with 0.0125 per tail. For every deletion subtract the scatter of removed rows after original centering. If a cell has r rows left and the deleted centered rows sum to vector s, subtract a further $ss^\top/r$ for that cell when r > 0. This restores the reduced-data centering. Direct least squares with independent cell centering checks the full fits and the largest deletion in each partition. The largest tested deletion discrepancy is below 5 × 10⁻¹⁴ pp. [Grids](../results/racs_anisotropy_grid.csv) · [Deletions](../results/racs_anisotropy_delete.csv)

The two central-event slopes are −3.931 and −0.629 pp. Off positions give −0.048 and −0.016 pp. The flat estimates after individual block deletions are all negative, but the full uncertainty clearly spans zero. [Spatial bootstraps](../results/racs_anisotropy_bootstrap.csv) using 1,999 refits each for unshifted 12° and 18° sky blocks and low2 fields give the same distinction. Each resamples whole groups with replacement, then recomputes the cell means and coefficients on the duplicated sample. All 97.5% percentile ranges include zero for flat spectra and exclude zero for steep spectra. The 18° grid has only 11 occupied groups per band. Neither method rules out shared survey errors or accounts for all earlier analyses.

## What can rotation alone do?

For one Gaussian with integrated to peak ratio $R_g$, use the product of observed FWHM divided by the product of the beam FWHM. This is the square root of the ratio of covariance determinants. In the resolved ACT sample, none of the 122 flat and 2,036 steep S sources has $|\ln(R/R_g)|>0.01$. The corresponding M counts are 332 of 652 and 2,595 of 5,370. S/M denotes the original source finder code. M measurements can depart substantially from a Gaussian. We examine this discrepancy explicitly.

Hold the inferred source's trace and spin modulus χ fixed. Let B be the complex beam quadrupole divided by fitted trace. Let q be the signed source spin in the same frame with |q| = χ. A hypothetical source PA φ relative to the beam gives an adjusted ratio

$$
R'(\phi)=R\sqrt{\frac{1-\chi^2-|B|^2-2\chi|B|\cos(2\phi)}
                                  {1-|q+B|^2}}.
$$

This uses the determinant law at fixed trace. Hold the observed departure from the Gaussian law, integrated flux and local noise fixed. Then $s'=S/R'$ where S is total flux divided by noise. The boundary occurs at $R'=E(S/R')$. There is a single positive crossing since the envelope is a positive constant plus a power of the ratio with exponent in (0, 1). Solve by bisection. For a uniform physical angle, the probability of exceeding the boundary is the fraction with $\cos(2\phi)$ below the corresponding limit c, or $1-\arccos(c)/\pi$ for c between −1 and 1. Handle circular and always-selected cases separately. The maximum deviation from the 1,024-angle midpoint check across **all** 23,907 sources is 0.00048805, within half an angular step in probability. Direct matrix rotations check the determinant relation.

A negative smaller eigenvalue of the inferred source invalidates a literal physical rotation. Separate the 677 flat and 6,671 steep resolved ACT sources with both eigenvalues nonnegative. For **79 of 677** and **433 of 6,671**, some rotation would change the model class. A random orientation is expected to change it relative to the original model label in 4.64% and 2.60% of cases. Requiring the actual catalog classification to be preserved at all orientations leaves 598 and 6,237 sources. Model and catalog labels differ for a few sources near the boundary. The calculation conditions on measured noisy shapes. A repeat survey could give different rates. They omit deblending, re-detection and changes in fit uncertainty or component assignment. [Probabilities and discrepancies](../results/racs_anisotropy_rotation.csv)

## Sensitivity of the steep result

* With no control the steep estimate is −1.255 pp, after just the flux, spectral, code and declination cells −0.406 pp, with continuous controls added −0.639 pp. The main analysis further bins in m. For flat spectra the same sequence is −6.62, −4.28, −4.61 before the less precise primary −3.88 pp.
* For steep spectra, dropping the 20 largest absolute coefficient weights gives −0.593 [−1.064, −0.121]. Adding signed and absolute log departure from the Gaussian relation gives −0.659 [−1.241, −0.077]. Holding the label invariant over all orientations gives −0.684 [−1.224, −0.144]. Further requiring nonnegative eigenvalues gives **−0.799 [−1.734, +0.135]**. Trimming to χ < 0.12 and |m| < 0.08 gives −0.560 [−1.319, +0.198].
* The estimate using the **uncorrected** spin amplitude is −0.096 [−0.490, +0.298]. Using the signed trace instead of m for matching gives −0.626 [−1.261, +0.008]. In the M code alone the primary procedure gives −0.707 [−1.212, −0.203], in S alone −0.045 [−1.392, +1.301]. This does not establish a difference between codes.
* Extra matching by field initially failed because the two beam controls had zero within-cell variation. That failure remains in the support table. A rank-revealing projection checks that dropping both columns retains the complete column space. Only 839 steep sources and 27 flat sources then contribute. The steep estimate is −1.134 [−2.751, +0.484]. The flat estimate is too uncertain to interpret. Fitting local RA and declination cells instead yields −0.567 [−1.753, +0.620] for steep spectra.
* The steep ACT north and south estimates are −0.589 and −0.580. The south interval spans zero. [SPT-SZ synchrotron](racs_spt.md) gives −1.200 [−2.218, −0.182] on its footprint and [AT20G](racs_at20.md) −0.082 [−0.172, +0.008] across the radio sample. ACT shares 77 of the 86 steep resolved SPT events on their common footprint. With flag 0 the steep ACT estimate is −0.346 [−0.968, +0.276].

The estimated signs persist across several specifications but those fits share most of their measurements. The data do not distinguish physical elongation, radio fit quality, the changing mix of components and selection on measured brightness. Peak and integrated measurements on the common 25″ beam offer another test of the information carried by radio size.

## Reproduction

Use the [previous data](racs_repeat_act.md#reproduction), [low2 boundary model](racs_boundary.md#reproduction) and [host safeguards](../research/storage.md).

~~~bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 180 -- bash scripts/reproduce.sh racs_anisotropy racs_rotation racs_rotation_checks racs_rotation_bootstrap racs_anisotropy_figures
~~~

[Exact within-cell calculations](../src/actx/within_project.py) 52985ab · [Anisotropy](../src/actx/racs_anisotropy.py) 83f9b02 · [Rotation law](../src/actx/racs_rotation.py) 0418695 · [Variants](../src/actx/racs_rotation_checks.py) f0d2f02 · [Block resampling](../src/actx/racs_rotation_bootstrap.py) 60a189b · [Figure](../src/actx/racs_anisotropy_figures.py) 3f1c9b4. [Deletion tests](../tests/test_within_project.py), [cell tests](../tests/test_racs_anisotropy.py), [matrix rotations](../tests/test_racs_rotation.py), [rank test](../tests/test_racs_rotation_checks.py) and [bootstrap check](../tests/test_racs_rotation_bootstrap.py). Eleven output hashes matched on replay, and 1,498 tests passed.
