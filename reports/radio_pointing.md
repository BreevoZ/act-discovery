# Original survey pointings leave two distinct signatures in the radio catalogs

14 December 2026 · Z77c · [Plan](../research/radio_pointing_plan.md) at a57ae34 · [Background](radio_gradient.md) · [Reflection test](radio_parity.md)

**The probability that the catalog reports numerically equal peak and integrated 843 MHz flux falls by about nine to ten percentage points per square degree of distance from a design pointing.** The sign and magnitude agree in a two-frequency sample and a separate region farther south. The mean spectral index varies too. The largest spectral variation occurs at a different grid phase from the uncertainty pattern.

## Design and tests

The nearest design pointing and the final catalog image are different objects. Reconstruct fields 1082–2713 from [Bock, Large & Sadler, Table 2](https://arxiv.org/pdf/astro-ph/9812083#page=15). These are 17 rows of 96 pointings. RA spacing is 3.75° with starts alternating between 1.875° and 0°. For a source position define $D(t)$ as the squared great-circle distance in deg² to the nearest pointing after adding $3.75^\circ t$ to all pointing RAs. This is a fixed template. Real data may combine several fields with different weights or quality.

Use $D(0)$ in a regression within 18° RA by 0.5° declination cells, with linear and quadratic log flux terms. The [paired sample](radio_gradient.md#same-selection-different-sky) has 9,760 components at −40° to −30°, using NVSS positions and 1.4 GHz flux. The separate extension consists of 6,284 SUMSS components at −48° to −40°, peak 40–300 mJy/beam, isolated beyond 90″, |b| > 20°, using their own positions and peak brightness. The two samples share zero SUMSS positions. We verified nearest distances independently by all-pointing comparisons including extreme separations and RA wrap, and checked full-period invariance for every entry.

The uncertainty proxy is $E=\sqrt{\max(\sigma_p^2-(0.03p)^2,0)}$ for catalog peak $p$ and quoted error $\sigma_p$. [SUMSS II](https://arxiv.org/pdf/astro-ph/0303188) motivates allowing a multiplicative term. Size, rounding and source finding affect this proxy. It is not a map of thermal noise.

|Preselected response per deg²|Slope|6° SE|Simultaneous envelope|
|---|---:|---:|---:|
|Paired α|−0.0353|0.0095|[−0.0634, −0.0072]|
|Paired equality, pp|−9.73|1.07|[−13.28, −6.19]|
|Extension equality, pp|−9.39|1.53|[−13.90, −4.89]|
|Extension E, mJy/beam|+0.129|0.011|[+0.097, +0.161]|

All four pass the two-sided four-comparison rule on all [seven regional grids](../results/radio_pointing_grid.csv). Take the union envelope of Student intervals over the grids as in [Z76](radio_gradient.md). The paired 10th and 90th distance percentiles are 0.360° and 1.093°. Their squared difference in the sense $r_{90}^2-r_{10}^2$ is 1.065 deg². Thus the quoted shifts occur over well populated ranges. Catalog rounding alone can produce some equal values. No interpretation of every tie as an unresolved source is needed.

## Challenges to a spectral interpretation

* For pairs, the $P-L$ decomposition gives +0.0064 ± 0.0100 minus +0.0417 ± 0.0061. The peak proxy shows little dependence on distance at the true phase. The tie rate moves strongly and E rises by 0.210 ± 0.009 mJy/beam per deg².
* Switching to SUMSS positions changes the index slope to −0.0352. With 0.25° declination bins it is −0.0344. Both compact, 70–300 mJy, and 18–30 mJy selections give −0.0268, −0.0377 and −0.0239. Their individual intervals include zero under the four-test width.
* With an alternative distance in the equatorial plane, using radius $(180/\pi)\cos\delta$, the equality slopes remain strong but the α coefficient is −0.0193 ± 0.0187. The distance scales differ. This check cautions against assuming a unique radial law.
* Move the grid east through 48 phases spaced by 1/48 period. These are single-predictor fits with the same covariates. At +1/4 and −1/4 period, the slopes of α are **+0.089 and −0.101**, and those of $P$ are +0.080 and −0.097. The shoulders of the E curve are near zero there. The scans are correlated and exploratory. The shifted phases cannot be used as independent random draws to assign significance.

![Grid moves change α most strongly at a different phase from peak uncertainty](../figures/radio_pointing.png)

A repeated endpoint makes periodicity visible. Panel a shows α, $P$ and $L$. Panels b and c include the independent extension. Panel d uses the four-comparison interval width, seven grids in the main case and the 6° grid elsewhere. [Vector plot](../figures/radio_pointing.pdf).

The phase offset suggested a [separate prediction on different radio pairs](radio_parity.md). It would be premature to assign it to a single survey, much less apply a catalog flux correction.

[Implementation](../src/actx/radio_pointing.py) · [Support and distance checks](../results/radio_pointing_support.csv) · [Slopes and alternatives](../results/radio_pointing_main.csv) · [Full scan](../results/radio_pointing_phase.csv) · [Bounded reproduction](radio_parity.md#bounded-reproduction)
