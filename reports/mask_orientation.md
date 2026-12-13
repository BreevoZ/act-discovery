# When control-position masks change the signal at galaxy centers

**Z24d and Z24f · ACT–DESI selection checks · 13 December 2026**

## Which restriction made the difference?

All slopes here use [continuous even balance](even_bound.md) with λ = 256. The statistic uses temperature differences on a rebuilt angular graph among eligible targets. Both ordinary and strict positions require 9.5′ footprint clearance. Ordinary positions require a 3.7′ source clearance and strict positions require 9.5′ around both subtracted and inpainted sources. The near stencil uses opposite displacements of 18, 24, 36, 48 or 60 arcmin in RA. At least two pairs must survive and their offsets must span at least a factor of two. Every temperature in this table is measured **at the original galaxy position**.

| Required at center | Required at offsets | Galaxies | Equal-noise equivalents | Central B at 1.5′, nK per q unit |
|---|---|---:|---:|---:|
| Ordinary | None | 1,137,670 | 240,474 | 31.11 ± 12.11 |
| Strict | None | 850,981 | 170,608 | 40.48 ± 13.98 |
| Ordinary | Ordinary | 984,638 | 200,112 | 33.67 ± 14.48 |
| Strict | Ordinary | 741,953 | 142,442 | 41.42 ± 17.78 |
| Strict | Strict | 379,294 | 60,909 | −17.10 ± 28.88 |
| Strict | Ordinary but fail strict | 362,659 | 51,261 | 68.63 ± 25.19 |

The [eligibility sequence](../results/even_strict_design.csv) follows the [transfer protocol](../research/even_transfer_plan.md) after observing sensitivity to the strict near requirement. Adding ordinary offsets to strict centers changes B by +0.94 ± 6.76 nK. Requiring strict offsets as well changes it by **−58.52 ± 19.66** (paired Holm p = .026 over eight post hoc contrasts). This comparison changes both the sample and the weights, whose [cosine overlap](../results/even_strict_overlap.csv) is .638. The comparison to the lost subset gives −85.73 ± 33.71 (adjusted p = .070). The two disjoint estimates need not average to the original one. Only 209 of 216 regions contribute exposure under the joint strict rule.

In the 379,294 joint cases one can also change only the **displaced sky** predictor, without changing the target sample or its weights. Using strict instead of ordinary near pairs changes the displaced symmetric B average by −1.32 ± 4.21 nK and the quadratic prediction by −10.95 ± 9.25. See [all paired checks](../results/even_strict_values.csv). The original alert is about eligibility for a check, even if the displaced temperatures themselves are never used.

## Rotate the eligibility calculation

For the [mask protocol](../research/even_mask_plan.md) keep the 850,981 strict nonzero-q centers, galaxy redshifts and central aperture measurements fixed. Rotate each full ten-position stencil around its own galaxy direction in three dimensions, at 24 angles from 0° to 172.5°. This preserves angular distances, pair configuration and the curvature of the original declination arc. The nominal offsets remain the labels used to check the span. Because the RA track curves, a rotation of exactly 180° need not recover the original set. The second harmonic is only descriptive.

All ten footprint and clearance flags at 0° agree with their original values at every eligible central sightline. The three mask file digests are checked at construction. An independent spherical-cap calculation agrees on 512 random positions per offset and angle for each of three eligibility tests, 368,640 comparisons in total. At 82.5° only 174,534 of the 379,294 strict targets in the 0° orientation survive. This is 46.0% retention or 30.8% intersection over union. Across rotations the [strict counts](../results/even_mask_geometry.csv) vary only from 361,839 to 379,504.

Use the change from ordinary to strict offset eligibility for each orientation, with **strict centers on both sides**. Average the change across all orientations and estimate the cosine and sine coefficients at twice the orientation by discrete projection. The planned comparison for each map and radius subtracts the mean of the 23 other changes from the change at zero. Every contrast combines regional influences before estimating uncertainty. This allows overlapping sets of galaxies. The 24 directions cannot be treated as independent observations. A directional rank has no uniform-null interpretation.

![Changes in the central blackbody slope under rotations of the mask and an empirical histogram of 128 matched thinnings](../figures/even_mask.png)

*Left, in each orientation take the newly strict result less the corresponding ordinary result. Whiskers show one paired standard error. Red marks the original direction. Right, randomize eligibility conditional on the original strata and refit. [Vector figure](../figures/even_mask.pdf).*

At 1.5′, [the changes in B](../results/even_mask_angles.csv) range from −58.52 to +18.65 nK. The zero orientation has the largest absolute departure from the mean and the lowest value of all 24. The mean change is −15.50 ± 9.45. Cosine and sine coefficients are −15.89 ± 9.53 and +6.96 ± 9.62, giving an uncorrected amplitude of 17.35 nK. This positive-definite amplitude may be inflated by noise.

The [zero-minus-other contrast](../results/even_mask_contrasts.csv) gives **−44.88 ± 17.67 nK** (two-sided p = .0118, Holm over 12 maps and radii .141). B at 2.1′ is also lowest in the original orientation, with −44.58 ± 19.60 for the contrast (adjusted .263). T at 1.5′ has −90.69 ± 43.47 (adjusted .382). All miss at 6°. For 1.5′ B the Holm p ranges from .0049 to .363 over the nine regional partitions. Selecting a favorable partition would give an unreliable picture.

## Does simply losing targets suffice?

Take the original 741,953 galaxies with ordinary near coverage at strict centers. Randomly assign the extra eligibility for strict pairs within each original region, 0.1 redshift interval, survey class and q sign. Each of [128 trials](../results/even_mask_trials.csv) keeps exactly 379,294 targets with the actual counts in all these strata. Rebuild the graph among those retained and refit the same estimator. This operation breaks the spatial coherence of the mask. It also changes which close pairs survive. The simulated mean is conditional on the observed footprint and temperatures.

At 1.5′, the [B changes](../results/even_mask_thinning.csv) average −4.85 nK with standard deviation 20.22 nK and simulation error on the mean 1.79 nK. The central 95% of draws span −49.28 to +27.00. The real change is 2.65 standard deviations below that simulated mean. Only one trial is at least this far from the mean in absolute value. Adding one to numerator and denominator gives 2/129 = .0155. Taking the largest absolute standardized deviation over the 12 measurements in each trial gives 7/129 = .0543. These ranks are descriptive. Real eligibility is not exchangeable with draws from this thinning model and the estimated means and scales use all simulations.

Subtracting the simulated mean gives **−53.67 ± 18.58 nK**, using paired area contributions with the actual simulated weights held fixed (two-sided p = .00426, Holm .0512). The analogous adjusted probability ranges from .0110 to .337 across partitions. At 2.1′ B the result is −53.39 ± 19.88 (adjusted .0859). There is an indication that the original east–west selection is unusual, but no stable rejection. The diagnostics do not distinguish local source density, chance covariance with the temperature field, graph dilution, clustered attrition or a real change in galaxy population.

## Computation

[Mask generation](../src/actx/even_mask.py) stores packed bits. [Optical refits](../src/actx/even_mask_data.py) and the [stable sparse-cell implementation](../src/actx/even_mask_exact.py) use independent batches and verify against the four shared zero-direction plates. In the first pass a 74-target, 26-edge block at 67.5° failed the numerical control projection. A small singular direction was lost on forming the normal equations. We kept the failed attempt in the [log](../research/log.md). We now use a direct singular value decomposition of edge controls followed by a reduced solve on every cell with at most 384 targets and 256 edges. This avoids squaring the condition number of the control matrix. The direct method supplies at most 0.124% of exposure on any [rotation](../results/even_mask_solver_rotation.csv) and 0.108% on any [thinning](../results/even_mask_solver_thin.csv). The unchanged angular constraints pass.

The [paired analysis](../src/actx/even_mask_stats.py) checks field identities and common block order. See [reproduction and disk bounds](../research/storage.md) and the [independent regional calibration audit](regional_errors.md) for the failure of a different, fixed-error test of displacement-only controls. No additional sky positions were sampled for temperature in the rotation experiment.
