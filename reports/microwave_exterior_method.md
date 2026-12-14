# Measuring exterior dipoles on common support

14 December 2026 · [Z56 results](microwave_exterior.md) · [Fixed-position gradients](microwave_label_checks.md) · [Processing tests planned before exterior extraction](../research/microwave_exterior_plan.md)

## Geometry and pixel validation

Start from the 14,389 B sites with all four candidate positions admissible. Use the mask corner (X, Y), equivalent to (X, Y−½) in the science maps. A science pixel center at radius ≥ 4′ is separated from all the candidate mask centers even after bracketing it in declination. Each candidate lies within √2 × 0.5′ of the corner. Each bracketing row moves the center by 0.25′. Their sum plus the conservative 3′ disk radius is 3.9572′ rounded up. We also check the two actual mask values in each row and require footprint > 0.99. A single failed science pixel invalidates the whole ring.

For radii r in [j, j+1) arcmin, use the [area-weighted regression](../src/actx/microwave_exterior_pixel.py)

    I = a + b (r − j − ½) + Awest ewest + Anorth enorth + residual.

The e are physical unit vector components on the initial great-circle bearing to each pixel. Weights are cos(pixel Dec). Compute the spherical distances directly on the periodic CAR grid. The singular values of the four-term Gram matrix are checked in each ring. The squared chord law, local direction and radius treatment avoid small-angle planarity errors. The primary predictors use only A. The coefficient b enters the profile check.

[Independent checks](../src/actx/microwave_exterior_verify.py) pull coordinates from FITS WCS, use celestial position angles and angular separation, transform back through the mask WCS to find bracketing rows and use a square-root weighted least-squares solve. These cover 2,896 selected rings including 753 with incomplete coverage or exclusions. Target checks include longitude and latitude extremes and subsamples of accepted and rejected sites. All coverage decisions agree. The minimum measured angular separation to any trial disk center for a bracketing row was 3.121′. Maximum coefficient discrepancies were below 5.1 × 10⁻⁹ in the numerical units used for the regressions. [Audit](../results/microwave_exterior_audit.csv) · [Synthetic tests](../tests/test_microwave_exterior_pixel.py)

## Scoring and the permutation distribution

The [four-label probability model](microwave_label_checks.md#probability-and-uncertainty) uses the candidate native signs u, v to project each ring dipole as u cos(Dec) Awest + v Anorth. Divide by 20 μK for T and 2 × 10⁻⁶ for the y maps. Share one slope between axes per map and bin. Train on all complete B sites in the other footprint. There is no radio input to the fit. [Coefficients](../results/microwave_exterior_coefficients.csv) · [Transfer code](../src/actx/microwave_exterior.py)

For a fixed model comparison let qᵢ(k) be the log₂ probability difference for candidate k at test field i. Within one stratum of n fields, form the n × n array M with entry Mᵢⱼ = qᵢ(labelⱼ), allowing duplicate columns. A shuffled total selects one entry from each row and column by uniform permutation. Its exact mean is the sum of row means. Subtract the row and column means and add back the grand mean to get R. The total's variance for n > 1 is Σ R²/(n−1). Singleton contributions are constant. Sum means and variances across strata and rescale by total sample size for averages. [Small exact enumerations](../tests/test_microwave_exterior.py) and Monte Carlo checks verify this calculation.

The alignment term is the observed log gain minus that shuffle expectation. This cancels label-independent normalizations in the difference and tests the directional relationship. It can be positive with a negative total gain. Shuffles are valid only to the extent that labels are exchangeable in a stratum. Sites can share sky, and scan noise, depths and source populations vary. Geographic deletion errors allow dependence within a cell and assume approximate independence across cells. The sky split and radii arose from earlier work on both areas.

For [sensitivity checks](../src/actx/microwave_exterior_check.py), interpolate log probabilities between the count and map fits and renormalize. Choose the mixing fraction in [0, 1] by minimizing log loss on five geographic folds **within training**. Applying this shrinkage to the primary map model with fractions 0.683 and 0.815 gives gains over counts of 0.0020 and 0.0033 bits. The supplementary table uses fixed-fit SE. The [reduced comparisons](../src/actx/microwave_exterior_reduced.py) also refit after every geographic deletion. For displaced checks average the valid dipoles among four locations moved by ±120 native pixels, requiring at least two valid full sets of rings. For the largest-amplitude cut discard fields above the training 98th percentile of the peak scaled dipole norm over maps and rings.

## Translation prediction

Let s be the observed native sign, z its deviation from the mean of that sign within the exact permutation stratum, c the west projection factor cos(Dec) or 1 for north, A the corresponding measured dipole amplitude, and b the radial slope. Use the same regression and map in both terms. Sum over fields and axes with W = Σ z s c. Each normalization weight is nonnegative. Cells without variation in a sign have zero weight on that axis.

    D = Σ z A / W
    P = −0.25 Σ z s c b / W.

For a circular profile whose center differs by 0.25 s coordinate arcmin along each axis, expand about the corner to first order in displacement. The predicted coefficient on the direction vector is −0.25 s c times the derivative. P substitutes the within-bin regression slope. D − P propagates the covariance using the same cells. The [projected statistic](../src/actx/microwave_exterior_profile.py) includes the perpendicular check and both single axes. We use two-sided signs of regional numerator sums, 99,999 draws. The [48 comparisons](../research/microwave_exterior_profile_plan.md) were specified after seeing classification coefficients. The sign reference assumes approximate symmetry and independence of regional contributions. Curvature, shape differences, angular offsets and pixel geometry limit this approximation.

## Scope and reproduction

[Correlated masking](https://arxiv.org/abs/2011.08841) and [lensing reconstruction effects](https://arxiv.org/abs/2109.13911) are reasons to examine retained sky. [Filtering of bright sources](https://arxiv.org/abs/2211.13870) offers another possible route to exterior signals. The calculations above do not isolate any particular process.

Follow [host protection](../research/storage.md) and the [earlier stages](microwave_label_checks.md#reproduction). The first command inside the driver repeats the label fit to check the shared refit solver. The last stage verifies both exterior caches against fresh reductions in memory.

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh \
    microwave_label microwave_exterior_pixel microwave_exterior_verify microwave_exterior \
    microwave_exterior_profile microwave_exterior_check microwave_exterior_reduced \
    microwave_exterior_figures microwave_exterior_rebuild
```
