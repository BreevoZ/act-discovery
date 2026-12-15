# A failed prediction for the small aperture and a persistent broad-window shift

15 December 2026 · Z140 · [Design](../research/tail_transfer_plan.md) d024e0d · [Band models](../src/actx/tail_transfer_bands.py) 3e0045f · [Data](../src/actx/tail_transfer_sums.py) 7719f4c · [Tests](../src/actx/tail_transfer.py) 885fef5

**The predicted two-sign pattern fails its declared test on the 199,930 complementary sightlines.** The response to local completeness weights of the single-CIB minus standard ACT y map is −0.446 [−0.660, −0.232] for a broad filter and +1.343 [−0.202, 2.889] at 2.1′. The second interval includes zero. The ordering of the two windows is resolved in the main comparison. All quoted microwave amplitudes here are in $10^{-9}$ in Compton y.

![Three angular windows, the failed positive small-aperture prediction, the negative broad prediction and frequency-range comparisons](../figures/tail_transfer.png)

[Vector figure](../figures/tail_transfer.pdf) · [Plotting code](../src/actx/tail_transfer_figures.py) aa33c3c. Panel a shows continuous angular responses and the approximate effective upper multipole of the single-constraint file based on [strip power](act_filter_band.md). The red square in b and c marks the prediction sample. Within each row the bars in b and c belong to a three-contrast simultaneous family including their difference. The two bars in d belong to a separate family with the middle-band level. The union recomputes all local weights.

## Which sky tests this prediction?

The heading “Lensing set” means the [Z138](tail_window.md) microwave sample passing the ACT convergence center and displaced-control requirement. The complement fails this requirement. Within the complement only 31 centers pass the ACT lensing mask. Both groups have 15′ source and inpaint clearance and both mask rows clear for every contributing science pixel. All galaxies come from the same selected DESI sample A, separated from ACT clusters by more than 10′. The earlier radio work used the narrow measurements for these galaxies. The prediction is specific to a map difference, a local completeness response and a two-filter sign pattern established on the lensing-selected positions. Instrument, processing and parts of the sky are shared.

[Selection and support](../results/tail_transfer_support.csv). After all bracket checks 472,176 of 478,813 eligible positions pass. The complement has 143 active cells of 6°, with inverse-squared-share count 69.1. Of 166 active lensing cells, 73 are also present in the complement. We separately require distance above 30′ from every lensing-selected center (184,035) or a cell with no lensing-selected center (103,971). These restrictions have 103,970 common members. The first removes even pairwise overlap of the 15′ sky disks with the discovery sample. They do not remove long-range correlations.

Write $D_W=\Delta_C W(y_\mathrm{single}-y_\mathrm{standard})$ with W the indicated angular filter. Recompute the mean of C within all cell, cap, exact tile count, exact tile fraction and redshift-bin groups for each selection. The [localized shift](radio_completeness.md) uses the original weight per object and then multiplies it by $C/\overline C_h$ in each group h. A constant bias in either map cancels. The union can differ from a weighted average of the two separate shifts because group composition changes.

## Test on complementary sightlines

|Sample|2.1′ disk|Broad|Disk less broad|
|---|---:|---:|---:|
|Lensing set|4.13 [1.92, 6.35]|−0.69 [−0.90, −0.47]|4.82 [2.60, 7.04]|
|**Complement**|**1.34 [−0.20, 2.89]**|**−0.45 [−0.66, −0.23]**|**1.79 [0.24, 3.34]**|
|Over 30′ away|1.21 [−0.48, 2.90]|−0.46 [−0.69, −0.23]|1.67 [−0.02, 3.35]|
|Other cells|1.83 [−0.40, 4.05]|−0.45 [−0.77, −0.13]|2.28 [0.07, 4.48]|
|Union|2.97 [1.56, 4.37]|−0.58 [−0.74, −0.43]|3.55 [2.14, 4.97]|
|Complement less lensing set|−2.79 [−5.52, −0.06]|0.24 [−0.05, 0.53]|−3.03 [−5.75, −0.31]|

[Primary test](../results/tail_transfer_primary.csv) · [Secondary intervals](../results/tail_transfer_auxiliary.csv) · [Coverage](../results/tail_transfer_coverage.csv) · [Covariances](../results/tail_transfer_covariance.csv). Each row has its own simultaneous 95% intervals over three contrasts, from the bootstrap maximum absolute standardized deviation. The first row therefore has tighter intervals than the [18-test exploratory analysis](tail_scale.md). We draw the same cells jointly for every galaxy type, aperture and map within the two cap regions, retaining empty cells. All 19,999 draws retained support at each grid.

In the complement, the adjusted probabilities are 0.09855 at 2.1′, 0.00005 on the broad window (the simulation floor), and 0.0202 for their difference. Omitting a single 6° cell puts the estimates in [1.096, 1.511], [−0.472, −0.406] and [1.553, 1.947]. These ranges measure leverage, not confidence. Four of the six coarser alternatives would pass the two-sign test. The default 6° grid and two alternatives fail. All seven give a negative broad change and a positive scale difference. The complementary area is more northern (63.3% by count versus 42.9%) with fewer C≥3 objects (4.1% versus 7.4%). The direct cross-area differences are therefore descriptive and depend on the region mixture.

## Does the small aperture need the highest multipoles?

Construct two more compensated 15′ [concentration filters](../research/tail_window_plan.md). Both have zero value and slope at the aperture edge, unit positive and negative signed area in magnitude, and identical pixel-bracketing rules. Use degrees 16 and 36 respectively.

|Window|Target multipoles|Energy fraction in target|Peak|First zero|Energy above 11,000|
|---|---:|---:|---:|---:|---:|
|Broad|500–3,000|0.999737|1,759|4.505′|0.000031|
|Middle|3,500–7,000|0.999989|5,179|1.583′|0.000002|
|High|11,500–16,500|0.99999988|13,631|0.609′|0.99999996|

[Window summary](../results/tail_transfer_windows.csv) · [Coefficients](../results/tail_transfer_coefficients.csv) · [Mode responses](../results/tail_transfer_modes.csv) · [Integration](../results/tail_transfer_integration.csv). In contrast, 28.1% of the continuous 2.1′ disk-minus-annulus filter energy lies above 11,000. Energy is not the transfer to the actual signal. For a 1.6′ nominal Gaussian of unit untruncated peak, changing a sharp cutoff from 17,000 to 11,000 takes the disk response from 0.2061 to 0.1991, the middle response from 0.102902 to 0.102904 and the high response from 0.008543 to less than $10^{-6}$ in magnitude. The latter is sensitive to pixel phase in relative terms but small in absolute terms. See [profiles](../results/tail_transfer_profiles.csv) and [sampling](../results/tail_transfer_sampling.csv).

[Band tests](../results/tail_transfer_bands.csv). The middle shift in the complement is +0.46 [−0.41, 1.34]. Its excess over the broad shift is +0.91 [0.05, 1.77], with the smallest lower endpoint +0.003 across the grids. In the lensing set the excess is +1.81 [0.66, 2.97]. In the 30′ sensitivity subset the lower endpoint is −0.006. No high-window shift is resolved in either sample. The union has +0.89 [0.16, 1.61] in the middle and −0.08 [−0.61, 0.46] in the high window. A small excess is thus visible between filters lying mostly within both products’ angular support. This does not identify the mechanism behind the larger disk result. The high window samples one combination of modes and the filters do not span the disk’s transfer.

## Radio sensitivity and limitations

[Radio contrasts](../results/tail_transfer_radio.csv) · [Single-map shifts and discrete increments](../results/tail_transfer_effects.csv). Excluding NVSS components within 126″ and refitting the local groups leaves 160,185 complement sites. The broad change is −0.414 [−0.654, −0.174]. Its difference from the result without exclusion is +0.032 [−0.065, 0.129]. For the disk, the analogous difference is −0.125 [−1.147, 0.897]. Each sample has twelve simultaneous radio intervals. Catalogue proximity does not explain away the broad effect at this precision. Undetected and extended emission can remain. The single-constraint map changes component and noise mixing. The results cannot be directly ascribed to the spectrum of the cosmic infrared background.

## Validation and replay

The [native evaluator](../src/actx/tail_bands_pixels.cpp) interpolates each new polynomial with piecewise cubic Hermite data in spherical area. For interval width h the interpolation remainder is bounded by $h^4\max|K^{(4)}|/384$. Summing individual endpoint derivative bounds gives a maximum of $1.8\times10^{-11}$ for exact arithmetic. The [numerical interpolation check](../results/tail_transfer_interpolation.csv) includes rounding. At [376 broad and 356 positions for each new window](../results/tail_transfer_audit.csv), Astropy coordinates and direct polynomial evaluation agree on every pixel count. Compton-y errors are below $1.3\times 10^{-16}$. We checked earlier bracket-safe block statistics, partition identities and direct differences of map-specific columns. Use the [guarded stage driver](../scripts/reproduce.sh) with `tail_transfer_bands tail_transfer_sums tail_transfer tail_transfer_figures`. The sums stage also accepts `--rebuild` when invoked directly with the same [host protections](../research/storage.md).
