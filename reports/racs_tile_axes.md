# Strong radio-axis alignment crosses the boundary between RACS tiles

14 December 2026 · Z106 · [Test plan](../research/racs_tile_axes_plan.md) d58a83a · [First observation](racs_pair_geometry.md#a-strong-pattern-among-other-objects)

**Nearby weakly elongated radio fits share preferred directions across different catalog tile labels.** In a separate faint sample, mean cosine of twice the orientation difference is 0.439 within tiles and 0.411 across tiles at matched targets and comparable distances. The difference of 0.0276 fails our predeclared test. The lower limit when deleting individual tiles is −0.00057. We find no robust evidence for a sharp discontinuity. The large common correlation deserves attention as a potential source of systematic error.

![Similar coherence within and across tiles, scale sensitivity and region uncertainties](../figures/racs_tile_axes.png)

[PDF](../figures/racs_tile_axes.pdf) · [Main comparison](../results/racs_tile_axes_main.csv) · [Arms](../results/racs_tile_controls_arms.csv) · [Support](../results/racs_tile_axes_support.csv). In panel a the top intervals are spatial. The remaining intervals are the middle 95% of simulated values for each direction shuffle. The two measures of uncertainty answer different questions.

## Why this population?

Studies using [Radio Galaxy Zoo](https://arxiv.org/abs/1708.00301), [FIRST](https://arxiv.org/abs/2006.09779) and [LoTSS](https://arxiv.org/abs/2008.10947) consider the orientation of radio galaxies and possible survey effects. We work with **single, nearly round Gaussian fits**, including sources with no evidence of intrinsic extension. Their measured angles can be extremely sensitive to small changes in the image response. The comparison probes that sensitivity. It does not test jet alignments in well-resolved radio galaxies.

[Hale et al.](https://arxiv.org/abs/2109.00956) describe the common 25″ resolution, construction of overlapping mosaics, and sources of additional smearing in RACS-low1. In particular, adjacent mosaics can contain the same image data in the overlap. A change of catalog tile need not represent a sharp change in imaging response. This motivates separate checks of the absolute coherence and the jump between labels. No claim of priority for a catalog systematic follows from the experiment.

## Disjoint faint sample and matched geometry

In the original [RACS projection](../research/racs_inputs.md), select one fitted Gaussian per source with integrated flux 10 to below 15 mJy, total to peak ratio <1.12, and no other projected component within 90″. The projection reaches 8 mJy. Require −55° ≤ declination < −25° and absolute Galactic latitude above 20°. No microwave cut. The [12,977 positions](../results/racs_tile_sample.csv) occupy 175 tiles. Median peak signal-to-noise is 37.8 and median log major to minor ratio 0.057. The low1 flux cut excludes all 23,907 objects used in [Z104](racs_at20.md), confirmed by an identity check.

* Count 74,121 unordered pairs 0.20° to below 1.20° apart, with 62,795 in the same tile and 11,326 in different tiles. Use the prefix of the Gaussian ID before its last underscore. Check distances and transported directions with [Astropy](https://docs.astropy.org/en/stable/coordinates/index.html) on 557 cases including the wrap in right ascension and the separation boundaries. The maximum distance mismatch is 3.2 × 10⁻¹⁴ deg.
* Treat each endpoint in turn as target. Compare its orientation with the other endpoint after [parallel transport](racs_pair_geometry.md#a-strong-pattern-among-other-objects). Use the real part of exp[2i(θ′ − θ)] for transported θ′. In each 0.10° radial bin with both same and different labels, subtract the mean across tiles from the mean within tile. Average equally across supported bins per target, then equally across supported targets. The two group assignments use identical target weights.
* There are 5,275 supported origins on 173 tiles, 9,529 shared target-bin combinations and 27,312 directed comparisons. Aggregate weights on comparison sources give effective counts of 4,957 within tiles and 2,827 across. Objects can serve as both origins and comparisons. Treating links as independent would ignore this sharing.
* Drop every pair touching a removed region at **either** endpoint. Recalculate support and weights. For each of seven right ascension grids and for the individual tile deletion, use the appropriate Student critical value with a 0.025 tail and the delete-region standard error. Both lower limits, taking the outer interval across the grids and separately using tiles, had to exceed zero. The sky interval is [0.00077, 0.05435], the tile interval [−0.00057, 0.05568]. Every individual deletion gives a positive difference between 0.0200 and 0.0354. [Grids](../results/racs_tile_axes_grid.csv) · [Deletions](../results/racs_tile_axes_delete.csv).

A symmetric synthetic geometry exposed rounding at exactly 0.30°. Use a tolerance below one billionth of a bin before taking the floor. No bin changed on any of the 16 actual selections for 0.05°, 0.10° or 0.20° widths. The nearest primary pair to any of those boundaries is 0.00446″ away. [Edge audit](../results/racs_tile_controls_edges.csv). A separate [grouping implementation](../results/racs_tile_controls_audit.csv) including all original pairs agrees to within 10⁻¹⁵ on the full sample, omitting the most populated tile and omitting the first 24° in right ascension.

## Why the difference is uncertain

The means are 0.4389 [0.3941, 0.4838] within tile and 0.4114 [0.3510, 0.4717] across. Intervals here and below span the grid and tile limits. The sine difference is +0.0094 [−0.0158, 0.0346]. Multiplying each orientation by its distortion (major² − minor²)/(major² + minor²) gives 0.00263 and 0.00251. Their difference is +0.00012 [−0.00011, 0.00035]. There is strong coherence even in the shape-weighted measurements.

Mean separations differ by just −0.0010° and mean log flux by −0.0021. However, mean log noise is 0.0223 higher in the same-tile group and mean distance to the neighbor's own tile center is 0.475° smaller. The measurements can therefore compare different imaging regimes even for an identical set of targets. A nominal noise bin reduces the estimated contrast.

| Diagnostic | Supported targets | Within | Across | Difference and interval |
|---|---:|---:|---:|---:|
| 0.05° separation bins | 4,247 | 0.431 | 0.404 | +0.027 [−0.007, 0.062] |
| 0.20° bins | 5,828 | 0.439 | 0.408 | +0.030 [0.004, 0.056] |
| Also four axial bearing bins | 2,769 | 0.437 | 0.409 | +0.028 [−0.013, 0.069] |
| Also bin log noise by 0.2 | 3,060 | 0.416 | 0.407 | +0.008 [−0.033, 0.050] |
| Both objects have log axis ratio ≥0.05 | 1,981 | 0.653 | 0.619 | +0.034 [−0.012, 0.079] |
| 0.20° to below 0.70° | 1,291 | 0.430 | 0.471 | −0.042 [−0.104, 0.020] |
| 0.70° to below 1.20° | 4,990 | 0.436 | 0.399 | +0.037 [0.006, 0.068] |
| 10–15 mJy, total to peak ≥1.35 | 1,036 | 0.091 | 0.082 | +0.009 [−0.088, 0.106] |

Other flux ranges give a contrast of +0.023 at 8–10, +0.034 at 15–30, +0.025 at 30–100 and −0.012 at 100–300 mJy. The two Galactic hemispheres yield +0.045 and +0.023. The [brighter Z104 pool](../results/racs_tile_controls_low2.csv) yields +0.0274 [0.0035, 0.0513] for the same low1 shape statistic at 12,486 supported targets. This last measurement uses low1 angles for sources also in low2. It does not test the orientation of a second instrument. These are secondary checks with [changing support](../results/racs_tile_controls_low2_support.csv).

## Shuffle the measured directions

Keep both positions, tile labels and weights fixed. In each of 1,999 trials per experiment randomize the sky-coordinate angles by the indicated rule and apply the same transport and comparisons. [Simulations](../results/racs_tile_controls_random.csv) give the following means.

| Rule | Within | Across | Difference | Fraction at least observed difference |
|---|---:|---:|---:|---:|
| Independent uniform | −0.0001 | −0.0001 | 0.0000 | 0.009 |
| Global exchange of fitted angles | 0.1447 | 0.1444 | 0.0003 | 0.0075 |
| Exchange within 3° coordinate bins | 0.3730 | 0.3666 | 0.0063 | 0.018 |
| Exchange within 1° coordinate bins | 0.4321 | 0.4108 | 0.0212 | 0.197 |
| Exchange within each RACS tile | 0.4349 | 0.2570 | 0.1779 | 1.000 |

The global exchange preserves a direction preference in equatorial coordinates and removes much of the excess local correlation. The 1° exchange preserves most of both measurements. It can also leave individual angles unchanged in sparse cells. Tile-by-tile exchange preserves the internal signal but removes much of the correlation across boundaries. This is evidence against using per-tile angle shuffling as an automatic null for this contrast. The last column includes the usual one-trial correction. Exchangeability depends on the spatial scale and catalog response. It cannot replace the planned spatial test.

In a synthetic positive control assign a uniform preferred orientation to each tile, then add independent Gaussian angular scatter of 0.5 radians to its objects. The expected difference is the within-tile weighted cosine of the transport angle doubled, multiplied by exp(−1). The measured mean of 0.3685 agrees with the predicted 0.3678. This checks the sign and normalization when tile labels fully determine the shared orientation. Actual RACS mosaics have overlap. Next [test the response to a smooth common pattern](../research/racs_axis_split_plan.md), including the risk of removing physical correlations along with instrumental ones.

## Reproduction

With the [low1 inputs](../research/racs_inputs.md), [Z104 sample inputs](racs_at20.md#reproduction) for the brighter check and [host safeguards](../research/storage.md), run

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 160 -- bash scripts/reproduce.sh racs_tile_sample racs_tile_axes racs_tile_controls racs_tile_axes_figures
```

[Geometry](../src/actx/racs_tile_sample.py) · [Matched statistic](../src/actx/racs_tile_axes.py) · [Controls](../src/actx/racs_tile_controls.py) · [Graphic](../src/actx/racs_tile_axes_figures.py) · [Pair tests](../tests/test_racs_tile_sample.py) · [Weight tests](../tests/test_racs_tile_axes.py) · [Shuffle tests](../tests/test_racs_tile_controls.py)
