# A mirrored count test detects a relative survey pattern without matching sources

14 December 2026 · Z79 · [Fixed predictions](../research/radio_mirror_plan.md) at dc5237b · [Covariance checks](radio_mirror_checks.md) after measuring the contrast

[An asymmetry in radio flux ratios](radio_parity.md) led to a test that requires no identification of counterparts across surveys. **The ratio of SUMSS to NVSS surface densities changes by −3.6% per square degree of the signed pointing template Q.** This is a change in the count ratio at specific brightness cuts. It independently tests the role of matching, while reusing the same catalogs and many of the same objects. Each separate count slope is too uncertain to identify the responsible survey.

## Sky reflection with the area term removed

Use declination −40° to −30° for both catalogs and −48° to −40° for the separate SUMSS extension, with upper endpoints excluded. Work on component positions in each [local table](../research/radio_inputs.md). Include every component meeting the brightness and geography cuts. Do not require a second detection, physical isolation, an ACT mask, or an upper flux bound.

For the [SUMSS pointing design](https://arxiv.org/pdf/astro-ph/9812083#page=15), define $D(t)$ as squared distance in deg² to the nearest design pointing after moving all fields east by $3.75^\circ t$. Set $Q=[D(1/4)-D(-1/4)]/2$. Through each RA meridian $a=j\,1.875^\circ$ the model is symmetric in $D(0)$ and antisymmetric in Q. Reflect each component's RA $r$ about the closest such meridian to $2a-r$ modulo 360°. Exclude equidistant ties. Keep the location only if both it and its mirror have |Galactic latitude| > 20°. The two locations represent equal elements of solid angle at the same declination. No actual source is required on the other side.

Suppose that, conditionally on a pair of elements, the expected count intensities are $A\exp(\beta Q)$ and $A\exp(-\beta Q)$. The unknown A may vary arbitrarily across pairs. Conditional on observing one event in the pair, the log probability of the observed side is

$$\ell_i=\beta Q_i-\ln(2\cosh(\beta Q_i)).$$

A side with larger Q is disfavored when β is negative. Maximizing the sum reduces to solving $\sum Q_i[1-\tanh(\beta Q_i)]=0$. Exact reflections remove the area term and shared multiplicative factors. A sky gradient breaking the symmetry, clustering, or another instrument with the same odd pattern can change the result. Spatial refits are essential.

## Tests decided before measuring the counts

|Sample|Cut|Before symmetry cut|Used|β per deg²|Simultaneous interval|
|---|---|---:|---:|---:|---:|
|SUMSS in overlap|Peak ≥40 mJy/beam|12,788|12,687|−0.0616 ± 0.0229|[−0.1382, +0.0150]|
|SUMSS farther south|Peak ≥40 mJy/beam|7,351|7,285|−0.0684 ± 0.0354|[−0.1990, +0.0623]|
|NVSS in overlap|Integrated ≥30 mJy|12,434|12,335|−0.0249 ± 0.0224|[−0.0927, +0.0429]|
|SUMSS minus NVSS in overlap|As above| | |**−0.0367 ± 0.0113**|**[−0.0665, −0.0068]**|

The fourth row uses the difference of slopes under the same sky deletions. For a shift of one unit of Q, $\exp(\Delta\beta)-1$ gives −3.60% [−6.44%, −0.68%]. The individual errors in the table come from deleting 7.5° RA blocks, assigning both potential locations to their common axis. Intervals use the envelope over RA widths 7.5°, 11.25°, 15° and 22.5° with half-block offsets for the last three, two-sided Student critical values with one fewer degree of freedom than occupied blocks, and Bonferroni correction for four comparisons. Regions with members at the lower companion threshold used for the count slope are included in refits. The difference has between 12 and 36 regions. Its individual deletion estimates range from −0.0419 to −0.0327. Shared entries produce strong positive covariance. [Direct covariance checks](radio_mirror_checks.md) support the scale of the paired errors.

The separate extension does not establish a nonzero count slope. Among seven adequately populated pointing rows there, five have negative slopes. A further row with 42 sources lacks support. All nine paired-area SUMSS rows have negative estimates, many close to zero with large errors. Dropping 0.5° from each declination edge reduces the difference to −0.0272 ± 0.0120. The diagnostic at |b| > 30° gives −0.0246 ± 0.0156.

## From counts to an illustrative differential gain

If $F_{\rm obs}=F_{\rm true}\exp(gQ)$ and the integral count law is locally $N(>F)\propto F^{-\gamma}$, the predicted β is $\gamma g$. Use the log count difference at thresholds divided and multiplied by 1.25, divided by $2\ln(1.25)$. The overlap estimates of γ are 0.956 and 0.961. The implied difference of $\beta/\gamma$ is **−0.0385 ± 0.0118** per deg². For comparison, the [observed peak proxy](radio_parity.md) gives $-0.09727\ln(1400/843)=-0.0494$. The average over nine subsequent brightness cuts gives −0.0445 ± 0.0092. The data are shared and the model is approximate. This comparison tests scale and sign. It cannot prove multiplicative calibration or identify which catalog to correct.

![Targeted number slopes, fixed-area phase controls, shared variance and threshold sensitivity](../figures/radio_mirror.png)

Panel a shows simultaneous intervals. In b include every full 3.75° period whose center at the source declination has |b| > 22°. This leaves the same sources at every phase, since displacement in longitude up to 1.875° cannot lower |b| by more than 1.875°. Within a period the shifted mirror is defined modulo that period. At zero shift the difference is −0.0351. It is −0.0134 at a quarter shift and necessarily flips at a half shift. No independent trials claim follows from this rotation. Panels c and d use the [covariance checks](radio_mirror_checks.md). The 1.4 GHz threshold in d is 0.75 times the numerical 843 MHz threshold. Bars are single 7.5° deletion errors. [Vector figure](../figures/radio_mirror.pdf).

[Symmetric selection](../src/actx/radio_mirror_sample.py) · [Score equation](../src/actx/radio_mirror_score.py) · [Driver](../src/actx/radio_mirror.py) · [Selection and injection tests](../tests/test_radio_mirror.py) · [Counts](../results/radio_mirror_support.csv) · [Estimates](../results/radio_mirror_main.csv) · [Grids](../results/radio_mirror_grid.csv) · [Deletions](../results/radio_mirror_delete.csv) · [Rows](../results/radio_mirror_rows.csv) · [Phases](../results/radio_mirror_phase.csv)
