# Radio epoch changes and the microwave signals left in ACT

14 December 2026 · Z92 · [Specification](../research/racs_survivor_plan.md) 6622a11 · [Radio selection](racs_epochs.md) · [Historical spectra](racs_survivor_spectrum.md)

Radio components with the largest changes between two ASKAP observations often fail the ACT mask cuts. Among those left, a larger change tends to predict a more negative compensated Compton y signal. **The spatial uncertainty intervals cover zero in both regions for both specified microwave outcomes.** This limits a direct interpretation of the strong [association with the mask itself](racs_epochs.md).

|Region|Pairs|Standard y, 10⁻⁶|tSZ-deprojected temperature, μK|
|---|---:|---:|---:|
|−55° to −40°|4,214|−0.189 [−0.555, +0.178]|−0.151 [−2.108, +1.806]|
|−40° to −25°|3,775|−0.236 [−0.498, +0.026]|+0.146 [−1.633, +1.925]|

Values are slopes per 0.10 increase in the size of the locally adjusted log ratio, controlling also for its sign and magnitude through a linear signed term. Both maps use a 2.1′ aperture. Larger radio changes can come from variability, blending, source fitting or radio calibration. The masks alter the observed mixture of objects and possibly the distribution of noise around them.

![Eligibility and y by radio change, and fitted slopes across aperture sizes for both microwave outcomes](../figures/racs_survivor.png)

[Vector figure](../figures/racs_survivor.pdf) · [Selection](../results/racs_survivor_flow.csv) · [Unadjusted microwave means](../results/racs_survivor_bins.csv). The first two panels use different populations on the horizontal axis. Each point is at its own bin mean, including the open last bin. The points in the top right include effects of brightness and other differences between bins.

## Selection on the microwave maps

Match the two 887.5 MHz epochs as in [Z85](racs_epochs.md), pooling isolated unresolved S and M entries, at geometric mean integrated flux F between 20 and 300 mJy, upper bound excluded. Both individual measurements must reach 15 mJy. Use the first-epoch position, with ACT footprint margin 16′ and at least two footprint controls at 24′. The sample covers Galactic latitude |b| > 20°. Use the [DR6.02 products](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) and separately check 3.7′ clearance from the source subtraction and inpainting masks. Apply all three mask conditions to the center and at least two cardinal offsets at 12′. Keep all usable references, including ones with radio counterparts.

|Stage|South|North|
|---|---:|---:|
|Starting pairs with footprint support|5,489|4,601|
|Clear of source subtraction|4,265|3,815|
|Clear of inpainting|5,411|4,552|
|Clear of both|4,242|3,798|
|With enough references|4,214|3,775|
|Surviving among absolute changes below 0.05|3,030 / 3,770|2,654 / 3,106|
|Surviving among absolute changes at least 0.20|116 / 219|107 / 175|

The individual mask rows are both relative to the starting sample. The last two rows are marginal counts without flux matching. An object need not coincide with a cataloged ACT source to fail. Only 223 paired objects have absolute changes ≥0.20.

## Measurements and uncertainty

For each position subtract the cosine-declination-weighted mean in the ring from R to √2 R from the weighted mean within R, using released native pixels. Subtract the reference average of the same contrast. As in the [direct stacks](radio_direct.md), check both relevant mask rows for the half-pixel grid offset. The [precision audit](../results/racs_survivor_precision.csv) checked 157 selected groups including extreme ratios and clearance boundaries. All 1,413 position flags agreed, and at 1,149 usable locations the FITS WCS aperture measurements agree within numerical precision. The maximum spherical offset discrepancy was below 2 × 10⁻¹⁰ arcsec. The signed checkpoint covers 78,934 usable positions at all radii and layers.

Let D be the second-to-first log ratio less a local median formed without the source. Let U be D clipped at ±ln(1.5). Regress on |U|/0.10, U/0.10, ln(F/80) and its square with separate intercepts for each combination of S or M, 18° right ascension, 5° declination and F interval. Flux edges in mJy are 20, 25, 30, 35, 40, 55, 80, 120, 180 and 300. See [sample support](../results/racs_survivor_support.csv). Each radio pair receives equal weight before controlling for the other regressors.

Delete one right ascension region at a time and refit. For K populated regions multiply the population variance of the deletion estimates by K−1. Use a Student reference distribution with K−1 degrees of freedom and 0.00625 in each tail for four comparisons. Take the outer limits over 6°, 12°, 18° and 24° partitions, including half-step offsets for the three coarser scales. These are sensitivity intervals. The regions can have unequal information and residual correlation. The maps and prior results have already informed which hypotheses to investigate. No global false discovery control is implied.

## Stress tests

* For standard y the 24′ references give −0.203 and −0.241. Removing 10′ neighborhoods of known clusters gives −0.172 and −0.222. More restrictive isolation and size cuts together with the cluster cuts give −0.133 and −0.245. The 40–300 mJy estimates differ between regions at −0.341 and −0.021, with considerable uncertainty.
* Standard y, CIB-deprojected y and the more strongly constrained y map give negative point estimates at 1.2′, 2.1′ and 2.4′ in both areas. They share pixels, sky and inputs. At 1.2′ standard y gives −0.347 [−0.654, −0.041] and −0.309 [−0.727, +0.110]. This secondary result fails the two-region criterion.
* Peak flux ratios appear stronger at 2.1′ in a single 6° partition. Replacing total flux by peak flux changes sensitivity to the synthesized beam. Adding shape and historical measurements nearly removes the northern point estimate. [Z93](racs_survivor_spectrum.md) holds the rows fixed for those comparisons.
* [Estimates](../results/racs_survivor_main.csv) give the number of sky grids actually fit. Further checks include independent deletion by first-epoch tile and by second-epoch field in the main analysis, signed and separate up and down slopes, and the mean at the source and at references separately. See [partition results](../results/racs_survivor_grid.csv) and [individual deletions](../results/racs_survivor_delete.csv).

The [NILC construction](https://arxiv.org/abs/2307.01258) explains why point-source response can depend on angular scale and spectral weighting. No conversion to a true microwave flux, thermal gas signal or signal in the removed population is justified.

## Reproduce

Use the [guarded environment](../research/storage.md) with the existing [radio epochs](../research/racs_second.md), [historical catalogs](../research/radio_inputs.md), ACT maps and Z85 mask data. The rebuild compares raw measurements in memory with the existing compact checkpoint.

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh racs_survivor_data racs_survivor_rebuild racs_survivor racs_survivor_spectrum racs_survivor_figures
```

[Measurement](../src/actx/racs_survivor_data.py) · [Cuts and design](../src/actx/racs_survivor_sample.py) · [Fits](../src/actx/racs_survivor.py) · [Figures](../src/actx/racs_survivor_figures.py).
