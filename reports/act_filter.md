# ACT background power at a fixed aperture response

14 December 2026 · Z117 · [Specification](../research/act_filter_plan.md) 3c8133c · [Mask amendment](../research/act_filter_plan.md#mask-amendment-before-any-power-fit) a093772

**On held-out ACT positions, fitting five radial coefficients reduces background mean square by 37–39% on standard Compton y and 50–51% on tSZ-deprojected temperature.** The comparison holds the response to a nominal Gaussian and its first width derivative equal to those of a normalized 2.1′ aperture at *every* position. A fixed filter optimal for area-white noise accounts for much of the gain on y. Training on the real sky makes a bigger difference on temperature.

This result is conditional on the injected profile. The profiles that minimize fluctuations can suppress extended emission or amplify high-frequency measurement errors. The [ACT release notes](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) give effective multipole limits that matter even for nominally unresolved sources. A low variance alone is insufficient evidence of accurate photometry.

![Comparison to the disk and ring and a white-noise filter, dependence on the beam derivative and finite injection checks](../figures/act_filter.png)

[Vector figure](../figures/act_filter.pdf). In a the error bars span seven geographical partitions. White indicates an analytic filter applied to the same ACT positions. In b the solid and dashed lines are northern and southern means over five training fits. The gray strip is the range of 2.1′ slopes. Panels c–d show northern averages over the 12′ test positions, with one fitted filter per layer. The 2.1′ response is shared. Panel c shows width ratios from 0.8 to 3. See the [full response table](../results/act_filter_response.csv) for narrower and broader cases.

## Which sky enters the comparison?

Use the [Z92 ASKAP pairs](racs_survivor.md#selection-on-the-microwave-maps) in the ACT DR6.02 footprint, requiring clearance at the center and at least two usable cardinal offsets at each of 12′ and 24′. Keep all 7,923 qualifying radio anchors. Within an anchor each usable direction receives equal weight. Within a region each anchor receives equal weight. Offset positions can contain sources, foregrounds, noise and structure correlated with the anchor. This tests background fluctuations on that support. No new central microwave measurements enter this analysis.

|Region|Anchors|12′ test positions|Standard y RMS, old → fitted|Temperature RMS, old → fitted|
|---|---:|---:|---:|---:|
|North, −40° to −25°|3,750|13,481|8.80 → 6.88|76.88 → 54.48|
|South, −55° to −40°|4,173|14,792|7.75 → 6.16|69.69 → 48.83|

Amplitudes are expressed in units of nominal injected peak, $10^{-6}$ in y and μK in T. Subtracting a local ring and dividing by the point response can greatly increase the RMS relative to the raw aperture. Power throughout means the sample mean square about zero, including any nonzero mean.

**Mask correction.** The first attempt stopped on a masked pixel. Each science pixel falls between two mask rows 0.25′ away. At the proposed 3.5′ radius, 34 pixels across 25 positions failed the bracketing checks. The closest failure was at 3.450927′. Before fitting, shrink the radius uniformly to 3.45′ with 3.7′ mask clearance, retaining all positions. The widest 2.4′ disk and ring ends at 3.3942′. The [native audit](../results/act_filter_precision.csv) repeats the failed check. All new reference apertures agree with Z92 within its float32 allowance plus numerical error. An independent WCS and least squares calculation at 178 sites agrees to $7.4\times10^{-9}$ or better in map units.

## Optimizing at a prescribed derivative

The method builds on [scale-adaptive filtering](https://arxiv.org/abs/astro-ph/0204149), [Gaussian derivative wavelets](https://arxiv.org/abs/astro-ph/0604376) and [constrained matched filters](https://academic.oup.com/mnras/article/484/2/1988/5288000). The contribution tested here is the practical comparison to the local aperture derivative on finite, irregularly sampled patches, with separate out-of-region measurements of the cost of that constraint. We do not claim priority for constrained minimization or the polynomial family.

Let $\sigma=1.6′/\sqrt{8\ln2}$ and $x=\theta^2/(2\sigma^2)$, using the exact spherical radius of each native pixel center. A flat-sky, flux-preserving reference Gaussian of width $u\sigma$ has
$$
B_u=u^{-2}e^{-x/u^2},\qquad D=\left.\partial_{\ln u} B_u\right|_1=2(x-1)B_1 .
$$
Regress the map on $B_1,D,L_j(2x) B_1$ for j = 2 through 4, plus a constant. Use ordinary Laguerre polynomials and cosine declination weights. Keep the first five coefficients as a vector X. Because the basis includes a constant, the estimate $w^\top X$ with $w=(1,d,c_2,c_3,c_4)$ exactly rejects a uniform sheet, gives unit response to $B_1$ and responds to D with coefficient d. The maximum error in the dual and constant identities is below $5.0\times10^{-14}$.

For the old disk-minus-ring functional F, evaluate $F(B_1)$ and $d=F(D)/F(B_1)$ separately on each actual pixel layout. Divide its signal by $F(B_1)$. At 2.1′ the mean gain is 0.206 and d ranges from −0.199 to −0.123. Its value matters. A 1.2′ disk instead has mean derivative −1.662. A simple radius change can lower RMS by accepting much stronger first-order sensitivity to width.

Let C be the **uncentered** second moment of X from training offsets. Partition the first two and last three coordinates as 1 and 2. For any fixed d, write
$$
A=\begin{pmatrix}I_2\\-C_{22}^{-1} C_{21}\end{pmatrix},\qquad
Q=A^\top C A,\qquad w=A(1,d)^\top.
$$
This minimizes the training power since the last three entries of Cw vanish. With Q indexed from 0 the curvature coefficient is $Q_{11}$, the minimizing slope is $d_*=-Q_{01}/Q_{11}$ and the power is
$$
Q_{00}-Q_{01}^2/Q_{11}+Q_{11}(d-d_*)^2 .
$$
Consequently a single training fit supplies two coefficient vectors, sufficient for every test geometry. This local choice solves a common-moment approximation. Noise can depend on pixel phase and sky location. The [fold table](../results/act_filter_fold.csv) includes the two columns, curvature, minimum, conditioning and test power in each fold. A separate inverse-moment solve and direct predictions check the computation.

## Held-out comparisons and falsification

Split each region into 18° RA sectors and assign by index modulo five. Learn C from the 24′ offsets of training anchors, test at 12′ offsets of excluded anchors. This gives 28,032 potential training sites across all partitions of the sample. Repeat training and testing after deleting each occupied region at 6°, 12°, 18° and 24° widths with half-width shifts of all except 6°. Use the population SD of deleted log ratios times the square root of the number of regions minus one. Take outer Student limits at 0.00625 per tail over the seven grids. Exponentiate for power ratios. These spatial sensitivity intervals rely on approximate independence across sectors. Adjacent locations can share structures. The four prespecified upper limits are all below one.

|Ratio of mean squares|North y|South y|North T|South T|
|---|---:|---:|---:|---:|
|Fitted / 2.1′, primary|0.611 [0.583, 0.640]|0.633 [0.606, 0.660]|0.502 [0.484, 0.521]|0.491 [0.470, 0.513]|
|White / 2.1′|0.658 [0.636, 0.681]|0.677 [0.658, 0.696]|0.781 [0.768, 0.795]|0.782 [0.767, 0.796]|
|Fitted / white|0.928 [0.912, 0.945]|0.934 [0.915, 0.954]|0.643 [0.618, 0.668]|0.628 [0.605, 0.652]|
|Exchange 12′ and 24′|0.625|0.620|0.500|0.496|
|Train in opposite area|0.611|0.632|0.502|0.491|
|Require 10′ clearance|0.604|0.638|0.506|0.481|
|Remove nearby clusters|0.611|0.632|0.505|0.495|
|Require four offsets at both distances|0.600|0.631|0.492|0.484|

The last five rows compare to the original 2.1′ filter in each variant. Transfer excludes the same RA fold in the opposite area. Cluster removal excludes anchors closer than 10′ to known ACT or X-ray clusters. Dropping the largest 1% of anchors by the larger of the two separately mean-normalized powers gives 0.610, 0.632, 0.502 and 0.492. This is an outcome-selected sensitivity check. The ten largest anchors contribute at most 1.8% of the power in the four fitted cases to rounding. [Estimates and tails](../results/act_filter_main.csv) · [Partition limits](../results/act_filter_grid.csv) · [Deletions](../results/act_filter_delete.csv)

The [white reference](../results/act_filter_white.csv) assumes independent pixel noise with variance inversely proportional to pixel area. Solve under the same three constraints using that covariance at each site. It is optimal among **all** linear pixel weights for this white model. The solution lies in the area-weighted span of $B_1,D,1$, so the five-coefficient representation can attain it. A direct pixel solve verifies the identity in tests. On an area-white sky the fitted y filter costs 1.12–1.14 times this minimum, the T filter 23–26 times. Correlated backgrounds are essential to the T result.

## Where the improvement fails to transfer

The learned free slopes average −1.39 in each y region and −2.49 and −2.55 on T. With no slope constraint, power relative to the 2.1′ reference falls as far as 0.287 and 0.296 for y and 0.249 and 0.241 for T. That choice also changes first-order calibration. Even with matched d, finite departures from the reference break the equivalence.

|Fitted response minus reference, nominal peak units|North y|South y|North T|South T|
|---|---:|---:|---:|---:|
|Width ratio 0.9|−0.014|−0.014|−0.058|−0.059|
|1.1|−0.009|−0.009|−0.029|−0.030|
|1.25|−0.035|−0.037|−0.109|−0.111|
|2|−0.067|−0.070|−0.184|−0.187|
|Nominal Gaussian displaced 0.5′|−0.009|−0.009|−0.031|−0.031|

These [synthetic profiles](../src/actx/act_filter_response.py) are evaluated at native pixel centers. At displacement h with uniformly random orientation in the tangent plane, the input at radius r averages to
$$
e^{-(r^2+h^2)/(2\sigma^2)} I_0(rh/\sigma^2)
=B_1+\frac{h^2}{4\sigma^2}D+O(h^4).
$$
Thus matching d also removes the leading difference in mean response to isotropic position jitter, even on irregular layouts. Fixed directions can differ at first order. The table of injections includes eight position angles at 0.25′ and 0.5′. At 1.5′ the northern mean response is 0.540 for the old filter and 0.372 and 0.108 for the new y and T filters.

**Counterexample from the secondary products.** The CIB-deprojected y result is 0.406 and 0.411 in background power relative to the aperture. The map deprojecting CIB and its two derivatives gives just 0.00109 and 0.00116. Its training moment condition numbers approach $5\times 10^7$. For a Gaussian three times as broad, its northern fitted filter retains only 0.0024 compared with 0.172 for the reference. A nominal Gaussian displaced by 1.5′ even has *negative* mean response, −0.476. The large apparent gain is particularly misleading on this map. [LAMBDA](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) gives an effective multipole limit around 4,000 for three deprojections versus about 17,000 on most products. An untruncated 1.6′ Gaussian places substantial weight above 4,000. Residual radio emission also need not have the transfer of a preserved component in [NILC](https://arxiv.org/abs/2307.01258). Test effective angular support before attempting to interpret on-source amplitudes.

## Reproduction

Use the [Windows-monitored environment](../research/storage.md), [Z92 inputs](racs_survivor.md#reproduce) and [map inventory](../data/sources.json). The [native extractor](../src/actx/act_filter_native.py) reads memory-mapped FITS files in declination order and retains an 18,021,198 B versioned and hashed summary. The [power estimator](../src/actx/act_filter.py) initially failed a direct agreement check at relative discrepancy $1.38\times10^{-9}$ for the nearly null unconstrained triple filter. Computing held-out moments in extended precision fixed the cancellation without relaxing the checks. Reproduction uses Linux x86-64 extended precision. The [figure](../src/actx/act_filter_figures.py) uses only tracked tables.

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh act_filter_native act_filter act_filter_response act_filter_figures
python -I -S -B scripts/guarded.py --reserve-mib 192 -- python -m actx.act_filter_native --rebuild
```

All nine tracked outputs reproduced byte for byte. Independent native reconstruction returned `4d5c66eaed979a155cf34f590ce558dedf21f71cebe5bd294b4e58fec09c539f`. All 1,543 tests passed. The [next test](../research/act_filter_band_plan.md) corrects for lost angular modes.
