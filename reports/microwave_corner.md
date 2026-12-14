# A shared location for four ACT mask assignments

14 December 2026 · Z54 · [Primary plan](../research/microwave_corner_plan.md) · [Follow-up](../research/microwave_corner_validation.md) · [Previous result](microwave_orientation.md) · [Sky prediction](microwave_geography.md)

**Placing the measurement at the grid corner shared by four possible assignments greatly reduces the oriented temperature gradient for sites without a 40″ radio detection.** The mean at the corner agrees with zero in each radio survey. The two axes have opposite residual signs and there is some tension in the southern data. A simple selection model produces the sign dependence even when the population of images is symmetric.

## A different null

For the [class B sites](radio.md), write x for either zero-based mask index. Set s = +1 if the remainder modulo three is 0 and −1 if it is 2. The half-step coordinate used in cross-matching is x + 1/2. Moving by d = −15″ times s along this coordinate brings x = 3k−1 and x = 3k to **the identical coordinate 3k**. Doing this on both axes puts all four possible labels at one location on a 90″ coordinate grid. This is an algebraic property of the chosen classes. Its consequences in the maps are empirical.

Let G be the actual west or north derivative of a [normalized 2′ aperture](microwave_shift.md), and let o = ±1 give the [count orientation](microwave_orientation.md) at the cell midpoint. Use the sample mean of o G with **actual site multiplicities**, then average the two axes. This statistic asks whether, when we ignore which sign an image was assigned to, the population retains a directional bias aligned with the count pattern.

If a present population of images has zero mean oriented gradient at the corner and geography only changes which of four labels each image gets, the statistic there must have expectation zero. Lost or added images could violate this. The selection of the sites and the values of the maps themselves can depend on subtraction. A zero does not establish the hypothesized mechanism.

## Measured slopes and extended zeros

| B without a match | NVSS | SUMSS |
|---|---:|---:|
| T at the half step | −2.772 ± 0.226 | −1.421 ± 0.286 |
| T at the common corner | −0.185 ± 0.243 | +0.310 ± 0.287 |
| Paired change | +2.587 ± 0.116 | +1.731 ± 0.141 |
| West at the corner | −0.670 ± 0.347 | −0.462 ± 0.438 |
| North at the corner | +0.299 ± 0.348 | +1.082 ± 0.504 |
| Mean zero on extended grid | −16.09 ± 1.43″ | −12.24 ± 2.51″ |
| Regional bootstrap interval | [−18.93, −13.34]″ | [−17.38, −7.58]″ |

T denotes the thermal SZ deprojected map of [ACT DR6.02](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html). Slopes are μK per arcminute, errors from 6° geographic deletions. At the half step both adjusted sign probabilities reach 0.00004. At the corner both are 0.569 after adjusting [the four tests](../results/microwave_corner_test.csv) together. The 95% bootstrap intervals on the corner residuals are [−0.671, 0.285] and [−0.258, 0.860]. [Regional totals](../results/microwave_corner_blocks.csv) · [Sign counts](../results/microwave_corner_support.csv)

![Coalescence of four locations, the scan at observed counts, results by axis, and simulated violations of the population assumptions.](../figures/microwave_corner.png)

Panel a shows coordinate offsets in arcsec and labels (column, row) modulo three. Panels b–c give pointwise 1.96 geographic SE. Panel d uses 1.96 times the scatter among 1,024 simulated skies. [PDF](../figures/microwave_corner.pdf)

The original range −15″ to +15″ [truncated the zero search](../results/microwave_corner_positions.csv). Only 2,220 of 9,999 NVSS resamples gave a unique combined zero. Extending down to −36″ at 2′ kept the full support inside the original 3′ cap and recovered a unique zero in every resample for both no-hit samples. We report the new zeros to show consistency with the corner. These **negative** shifts answer a different question from the **positive** [zeros of signed shape contrasts](microwave_shift.md). The first use the net count-weighted sky gradient o G. The second use different signs s for each bin to ask about the directed slope toward the central residue. [Original curves](../results/microwave_corner_curves.csv) · [Extended curves](../results/microwave_corner_extended.csv) · [Root support](../results/microwave_corner_roots.csv)

## Attempt to break the explanation

1. **Coordinates and map choice.** All 15,389 B sites map to the same corner under all four possible labels at d = −15″. [Direct WCS finite differences](../results/microwave_corner_pixel.csv) give a maximum individual discrepancy below 8 × 10⁻⁷ across all maps in their respective units. CIB-deprojected y gives −0.003 ± 0.031 and −0.010 ± 0.042 at the corner against −0.173 ± 0.031 and −0.122 ± 0.045 at d = 0, in 10⁻⁶ per arcminute. Standard y and triple deprojection have weaker orientation signals.
2. **Axes.** West minus north is −0.969 ± 0.497 and −1.544 ± 0.749 μK per arcminute at the corner for misses. Pooling both skies with common cells treated together gives −1.135 ± 0.413, an exploratory tension. The pooled mean is −0.043 ± 0.192. None of the [18 per-survey axis checks](../results/microwave_corner_axes.csv) passes adjustment. In SUMSS the all-B mean is +0.608 ± 0.250 and the hit-only mean is +1.192 ± 0.453. The all-B zero there is −7.56 ± 2.89″. A universal null may therefore fail.
3. **Distribution.** Compare the mean sign, the probability above +30 minus that below −30 and the mean after clipping at ±30 μK per arcminute. The largest departure is the SUMSS north tail excess +0.0249 ± 0.0086 in misses. Its unadjusted sign probability 0.0056 becomes 0.0666 after adjusting the [12 comparisons](../results/microwave_corner_shape.csv). A zero mean still permits asymmetric distributions and correlated assignment at the field level.
4. **Radio selection.** The saved [120″ candidate lists](../src/actx/astrometry_pairs.py) contain the entire 40″ cap around either location. The required radius from the native center is at most 82.43″. Moving the aperture from the half step to the corner loses 539 and 105 hits and gains 93 and 27. [Assignment table](../results/microwave_corner_assignment.csv). The no-hit T residuals become −0.211 ± 0.231 and +0.289 ± 0.287. Updating the orientation at the individual corner too gives −0.257 ± 0.220 and +0.227 ± 0.284. [More checks](../results/microwave_corner_checks.csv)

## A constructive counterexample

For one axis take X and E independent standard normals, with oriented gradient 20 X at the common corner. Assign the favored label when ρ X + √(1−ρ²) E exceeds the normal quantile for upper-tail probability p. Put m = +1 if favored and −1 otherwise. Use the linear local gradient

    o G(d) = 20 X − 0.5 m (15 + d).

Then H = s G = m o G. If t is the threshold and φ the standard normal density, the directed corner means are 20 ρ φ(t)/p and 20 ρ φ(t)/(1−p). Their count-weighted **difference** is exactly zero. With p = 0.625 and ρ = 0.65 the individual H zeros are +0.77″ and +11.29″ and the equally weighted H zero is +6.03″. These parameters were chosen for illustration after seeing the observations. This is a local model of image slopes, without the full ACT pipeline.

* [Simulating 4,096 fields per sky](../results/microwave_corner_simulation.csv) gives an average corner zero location of −14.97″ in this model. Removing 30% of favored fields changes the expected corner gradient to −1.82. Adding 3 m to the gradient alone gives +0.75. Removing 10% of favored fields and choosing an exactly compensating residual restores a zero at −15″.
* With p = 1/2 the entire population curve of o G is zero. Individual sample roots can still appear, with SD about 196″ among finite fits. Localization needs enough imbalance. These [analytic and simulation checks](../src/actx/microwave_corner_sim.py) demonstrate ambiguity even under simple measurement laws.

## Reproduction

Follow the [storage protocol](../research/storage.md) from the [Z51–52 prerequisites](microwave_superposition.md#reproduction-and-scope). The last step recomputes the four new summaries from the FITS files in memory. No copied maps, extra reproduction directories or external data transfers are required.

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh \
    microwave_direction microwave_finite microwave_boundary microwave_geography \
    microwave_corner microwave_corner_pixel microwave_corner_check microwave_corner_sim \
    microwave_geography_figures microwave_geography_rebuild
```

Follow-ups reuse discoveries from the same data. Reported intervals resample geographic cells. Sign references use 99,999 draws and require approximately symmetric independent regional contributions. None corrects for the entire chain of decisions that led to this study. We have not established a physical shift of microwave sources, a mistreatment of the sky outside the mask, or the actual software mechanism.
