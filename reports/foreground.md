# A low-redshift component of the DESI completeness–CMB lensing covariance

**Working analysis · 13 December 2026 · Z8–Z10**

How much of the lensing change associated with a DESI galaxy's completeness weight can be described by a density field well in front of it? We tested two ways of asking that question. First we calibrated an optical predictor on one part of the sky and used it on another. Then we split the completeness weights using only the optical data and measured each part against the CMB maps.

Both give a positive signal for high-redshift galaxies using foreground SDSS CMASS spectra. For example, on 342,913 DESI emission-line galaxies at $1.2<z<1.6$ on ACT sky, the foreground predictor calibrated outside ACT gives **68.8 ± 11.2** millionths of convergence. The direct projection gives **56.5 ± 12.3**, or **4.9%** of the total change with a 95% regional ratio interval of 2.8–7.2%. Polarization alone gives 75.8 ± 22.1. An overlapping-redshift control generally produces a larger component.

The fraction refers to a specific set of count templates. Sparse sampling, foreground selection and noise can leave real structure in the residual. An observed covariance can also reflect magnification, blends, dust or common survey effects. No fraction of the true foreground mass or bias in a cosmological likelihood is identified here.

## A forecast from different sky

![Calibration coefficients and forecasts compared with direct projection](../figures/cmass_transfer.png)

*Left, calibration of the paired convergence on four count columns with a common outer subtraction. Right, the prediction at galaxy positions uses the other footprint's coefficients. Direct projections in blue refit the relation to the completeness mark on galaxy sightlines without using convergence to choose the mark. High refers to the separated redshift ranges below. Bars give individual 95% geographic t intervals. [Vector figure](../figures/cmass_transfer.pdf).*

We followed the [earlier completeness measurement](completeness.md) and the [optical prediction protocol](../research/optical_prediction_plan.md). Both the foreground count change and the aggregate lensing change were known before this analysis. The contrast and calibration are new within this project. There is extensive precedent for [using galaxy density with ACT lensing](https://arxiv.org/abs/2405.12795) and [combining tracers of projected structure](https://arxiv.org/abs/2511.21949). We make no claim of priority.

Use the expanded Z6 samples on [ACT DR6 lensing v1](https://lambda.gsfc.nasa.gov/product/act/actadv_dr6_lensing_maps_info.html) and [Planck PR4](https://arxiv.org/abs/2206.07773) at least 2.5° beyond ACT. The two experiments use disjoint sky positions. Their low multipoles and survey systematics can be correlated. The same pair of footprints is used for training and testing in opposite directions.

- The baseline convergence window rises from zero to one between L = 100 and 200, is flat through 600 and falls to zero by 800. For each direction subtract the mean of at least four valid controls at approximately ±18, 24, 36, 48 and 60 arcmin in right ascension. Offset lengths in coordinates are divided by cos(Dec). Call the difference $K$.
- On each sightline count [BOSS DR12](https://www.sdss4.org/dr12/algorithms/boss_galaxy_ts/) CMASS galaxies with $0.43<z<0.70$ in 0–5′, 5–10′, 10–15′ and 15–24′ annuli. Use the survey weights without FKP. Subtract the count in 24–36′ multiplied by the spherical area ratio. Then apply the same subtraction of displaced controls as for $K$, separately for each column. Denote the resulting four features by $X$.
- Start with two million equal-area Fibonacci directions and keep $|\mathrm{Dec}|<75^\circ$. Impose the Z6 sky masks. Use 6° cells with at least 300 accepted grid points and at least 30 CMASS galaxies on average in a 36′ radius at the grid centers. Subtract the mean of each variable inside each cell. Fit the four ordinary least squares coefficients. The design has no tunable hyperparameters.
- In the other footprint predict the centered $K$ on the grid. A smaller squared error than predicting zero is required. For a predictor $P$ the absolute improvement is $2E[KP]-E[P^2]$. This quantity can be negative even for positively correlated fields.

| Evaluation sky | Grid positions | Cells | Correlation | Slope of K on P | Error reduction |
|---|---:|---:|---:|---:|---:|
| ACT | 161,473 | 118 | 0.0483 ± 0.0054 | 0.940 ± 0.162 | 0.233 ± 0.056% |
| External Planck | 216,183 | 133 | 0.0332 ± 0.0044 | 1.042 ± 0.181 | 0.110 ± 0.028% |

Both tests of positive **absolute** improvement pass the two one-sided tests, Holm p = 0.000060 and 0.000081. Their magnitudes are small on these noisy reconstructions. The result remains positive if the first annulus is omitted or the coverage threshold is doubled. Using a lensing predictor for ACT curl or the frequency difference map increases error, as expected for fields uncorrelated with the predictor. [Calibration coefficients](../results/cmass_coefficients.csv), [validation](../results/cmass_grid_validation.csv).

## Two estimates at the galaxy positions

Use positive-weight DESI DR1 v1.5 emission-line galaxies (ELG_LOPnotqso) at $1.2<z<1.6$ and luminous red galaxies (LRG) at $0.90<z<1.10$. The overlap control uses LRG at $0.45<z<0.68$. Require 300 eligible galaxy centers per sky cell in the grid coverage area. Set $m_i=C_i/\bar C_h-1$, where $C_i$ is [WEIGHT_COMP](https://arxiv.org/html/2405.16593v2). Use a separate group $h$ for each 6° cell, Galactic cap, NTILE, exact FRAC_TLOBS_TILES and floor(10z). Weights sum to zero per group after centering. A singleton has zero signal and still counts in $N$. The local change is $\Delta_C=m^\mathsf{T}K/N$.

Subtract each optical column's mean within each such group at the galaxy positions. Call the resulting matrix $X$. This leaves $m^\mathsf{T}X$ unchanged. With the coefficients from the **other** footprint's grid the forecast is

$$
F=\frac{m^\mathsf{T}X}{N}\,\hat\beta_{\rm grid}.
$$

We next project the mark using only count information. The fitted and residual marks each still sum to zero within each group. Write

$$
m_\parallel=X(X^\mathsf{T}X)^{-1}X^\mathsf{T}m,\qquad
\Delta_\parallel=m_\parallel^\mathsf{T}K/N,\qquad
\Delta_\perp=\Delta_C-\Delta_\parallel.
$$

The residual mark has exactly zero linear covariance with the four columns. This is an algebraic split of the measured signal. Adding one to each signed component separately need not give nonnegative survey weights. The method does not propose a replacement for the DR1 weights.

| Sky | DESI centers | N | Total change | Forecast F | Direct projection | Projected share (95% interval) |
|---|---|---:|---:|---:|---:|---:|
| ACT | ELG | 342,913 | 1,146 ± 97 | 68.8 ± 11.2 | 56.5 ± 12.3 | 4.9% (2.8–7.2) |
| ACT | LRG | 130,410 | 719 ± 117 | 79.9 ± 14.2 | 77.2 ± 15.2 | 10.7% (6.5–16.8) |
| External Planck | ELG | 179,966 | 506 ± 209 | 58.2 ± 9.4 | 47.2 ± 17.1 | 9.3% (2.5–50.7) |
| External Planck | LRG | 76,713 | 722 ± 255 | 74.8 ± 13.9 | 50.1 ± 22.3 | 6.9% (0.8–26.6) |

Convergence columns use $10^{-6}$ and one standard error. The two estimates share the measured optical covariance. The two footprints reuse one another's calibrations. They cannot be counted as independent detections. The projected fractions of squared mark norm are only 0.115%, 0.314%, 0.102% and 0.383% respectively. For the overlapping-redshift control, direct projections of 118 ± 22 and 155 ± 44 are larger in both footprints. Comparing absolute sizes between populations requires caution because weights, selection and volume differ.

**Forecast tests.** Both $F$ and $\Delta_C-F$ are significantly positive in all four cases under Holm adjustment over eight one-sided tests, maximum adjusted p = 0.01695. The eight ACT curl and frequency null comparisons do not reject. [Stack estimates](../results/cmass_signals.csv), [forecast ratios](../results/cmass_ratios.csv) and [regional scores](../results/cmass_regional.csv).

**Direct tests.** In ACT polarization the two high-redshift projections are 75.8 ± 22.1 and 100.0 ± 30.0. All six direct comparisons including the four in the table have adjusted one-sided p ≤ 0.0138. Neither the four differences from the forecast nor the four corresponding ACT nulls are significant after adjustment. The lower signal-to-noise ratio of the external Planck stacks limits what we can learn about their ratios. The external LRG t drops to 1.93 for one wider grouping of the sky. [Direct estimates](../results/cmass_projection_values.csv), [Fieller sets](../results/cmass_projection_ratios.csv) and [scores](../results/cmass_projection_cells.csv).

### Two ways the projection could mislead us

**Fitting on the same sky.** The projection is an exact description of the sample. As a population estimator it can be biased. This point matters for [template-based methods in general](https://arxiv.org/abs/1509.08933). In a simulation of 1,200 independent positions, four unrelated Gaussian templates and two variables with residual covariance 0.7, one expects a spurious mean of $4\times0.7/1200$. The observed mean over 4,096 trials was 0.002299 ± 0.000037. Leaving each test region out of the mark fit gave −0.000035 ± 0.000038. With an injected covariance of 0.30 it gave 0.300483 ± 0.000529. Errors here measure Monte Carlo precision only. These idealized simulations test the estimator. They do not simulate galaxy surveys or the reconstruction noise.

On real data the four direct estimates in table order become 56.3, 77.3, 47.2 and 50.3 under 6° region exclusion. Repeating with 18° exclusions gives 56.3, 77.6, 47.1 and 50.2. Fitting convergence instead of the mark on the complementary regions yields similar estimates. These changes are small compared with the errors. [Refits](../results/cmass_projection_crossfit.csv) and [simulations](../results/cmass_projection_simulation.csv).

**Shared control positions.** The paired optical features contain the negative of the counts at the displaced locations. If those counts correlate with convergence at the same locations, one might see a negative projected control even when the original mark is unrelated to the controls. In ACT the control means projected using the paired counts were −10.4 ± 3.0 and −15.1 ± 4.2. To remove the shared subtraction, we repeated the measurement with counts at centers only and compared central and displaced convergence separately.

![Alternative geometry and redshift filters](../figures/cmass_centers.png)

*The lower three rows show two ACT null reconstructions and the Planck mean field (MF). All points use optical features at centers only, retaining the same radial background. The narrower ELG selection is nested and is described below. Bars are individual 95% intervals. [Vector figure](../figures/cmass_centers.pdf).*

With no shared offset, the corresponding central projections in ACT are 53.5 ± 10.2 and 64.1 ± 12.7. Polarization gives 70 ± 18 and 82 ± 26. External Planck gives 54.0 ± 14.6 and 53.3 ± 19.5. All six one-sided p values pass Holm adjustment, maximum 0.00391. No displaced comparison in its separate family passes. Keeping only features outside 5′ reduces the ACT MV estimates to 24.8 ± 6.0 and 22.6 ± 6.2. This is a useful check on sensitivity to very close pairs. [All positions](../results/cmass_sky_positions.csv), [paired comparisons](../results/cmass_sky_compare.csv) and [cross-fitting](../results/cmass_sky_refits.csv).

## Could emission-line errors cause the result?

[Yu et al.](https://arxiv.org/html/2405.16657v2) identify several kinds of redshift failure, including misidentified lines, blends and a sky artifact near 1.32. A spectrum at the redshift of CMASS could appear as a much higher-redshift ELG if a line of rest wavelength $\lambda$ were treated as [O II]. Its inferred redshift would satisfy $1+z_E=(1+z_F)\lambda/3728.4835$ with wavelengths in Å. We used [SDSS vacuum wavelengths](https://classic.sdss.org/dr7/algorithms/linestable.php) to select a range outside four such aliases.

![Redshift interval and joint angular and wavelength comparison](../figures/cmass_wavelengths.png)

*Left, blue ranges show the four mappings for CMASS. The dashed line marks the lower limit of our high-redshift ELGs. The Hα interval continues past the upper edge. Right, the change in the narrow count contrast under the local completeness reweighting, scaled to the full background of each optical reference catalog. The two reference selections span wider redshift ranges than CMASS. [Vector figure](../figures/cmass_wavelengths.pdf).*

**A gap between the mappings.** The [specified interval](../research/alias_plan.md) $1.35<z<1.47$ is separated by at least 5,500 km/s in $c\Delta\ln(1+z)$ from every mapping, including either component of the doublet. Among 326,468 such galaxies the CMASS count change in the original 3–10′ statistic is +0.259 ± 0.063 percentage points. Repeating the center-only projection with the new strata gives 39.3 ± 10.7 and 49 ± 20 in ACT MV and polarization for 107,496 galaxies. The 50,880 exterior positions give 38 ± 18 in Planck MV. The largest adjusted one-sided p is 0.0194 across the three. The full paired lensing changes also pass their separate tests. This subset reuses galaxies from the broader analysis. [Line positions](../results/line_bounds.csv), [optical counts](../results/line_optical.csv), [lensing](../results/line_lensing.csv) and [refits](../results/line_refits.csv).

**A search at the predicted ratios.** For each of the 1,073,964 high-redshift ELGs and each foreground reference pair use the difference between their log wavelength ratio and the line prediction, in km/s. Compare the central range within 800 km/s to the equally wide pair of side intervals at 1,250–2,050 km/s on either side. Require the full window in the foreground catalog, contrast 1–10′ against 15–24′ by spherical area and divide by the total area-scaled outer count of the original sample. Test both the original count and its change under the local mark. References are DESI LRG and, separately, CMASS with eBOSS DR16 LRG above 0.70. None of the four families of four tests passes Holm adjustment. The largest nominal positive marked change is at Hβ in SDSS, t = 2.05, adjusted p = 0.165. Of 240 shifted diagnostics 196 have support and finite precision, with maximum absolute t of 2.15. [Tests](../results/line_aliases.csv), [profiles](../results/line_profile.csv) and [shifted ratios](../results/line_shifts.csv).

Dropping all CMASS pairs within 3,000 km/s of any of the four line ratios leaves the 3–10′ completeness effect at +0.340 ± 0.037 percentage points, originally +0.353 ± 0.037. The removed share is 3.79% (0.66–7.19% at 95% confidence). It includes chance associations. Neither this share nor the narrow contrast is an estimate of how many redshifts are wrong. These tests disfavor the four specific simple aliases as a complete explanation. They cannot exclude blends, broad failures or untested lines. [Exclusions](../results/line_exclusion.csv) and [joint intervals](../results/line_fractions.csv).

## How sensitive is the projection to the number of spectra?

An optical reference sample with finite density samples only part of the foreground structure. We can measure how the projection changes if we discard a random fraction of the available spectra. This experiment conditions on the observed catalog. Inferring what would happen with more spectra would require assumptions about [galaxy stochasticity](https://arxiv.org/abs/1710.05162) and [exclusion](https://arxiv.org/abs/1305.2917).

With the center-only geometry, let $X_j$ be the four columns of annular counts that one CMASS spectrum contributes across all DESI positions, including weights, outer subtraction and removal of stratum means. Write $X=\sum_j X_j$, $G=X^\mathsf{T}X$ and $D=\sum_j X_j^\mathsf{T}X_j$. Retain each spectrum independently with probability $p$, scaling retained weights by $1/p$. The expected matrix of second moments becomes $G+(1/p-1)D$. This produces a [quadratic penalty related to dropout](https://arxiv.org/abs/1307.1493). Here the penalty accounts for a spectrum being shared by many overlapping apertures. For the fit minimizing the expected squared error of the completeness mark $m$, the mean projection on measured convergence $K$ is

$$
A_p=\frac{(X^\mathsf{T}m)^\mathsf{T}[G+(1/p-1)D]^{-1}X^\mathsf{T}K}{N}.
$$

![ACT density response and the repeated spectrum correction](../figures/cmass_thinning.png)

*Left, the expected-loss fit at five densities. Dashes show linear scaling with the number of spectra. Each small point displaced horizontally for visibility is the mean of two separately refitted complementary half-catalogs. Open diamonds show their averages. Right, the fraction of variance contributed by each spectrum paired with itself along the direction that predicts the completeness mark. The grey alternative neglects stratum means when computing D. Bars are individual 95% intervals. [Vector figure](../figures/cmass_thinning.pdf).*

| Sky | Mark | Half-density projection in $10^{-6}$ | Share retained (95% interval) |
|---|---|---:|---:|
| ACT | ELG | 33.6 ± 6.4 | 62.7% (61.4–64.0) |
| ACT | LRG | 40.2 ± 7.9 | 62.7% (61.3–64.4) |
| External Planck | ELG | 33.8 ± 9.0 | 62.6% (60.3–65.6) |
| External Planck | LRG | 33.6 ± 11.9 | 62.9% (58.4–72.3) |

The shares are tightly constrained because the same objects and maps enter both terms. All four contrasts $2A_{1/2}-A_1$ are positive with adjusted two-sided p ≤ 0.00495. These tests describe the density dependence of an association already selected for study. We also compared the analytic curve with the mean from 32 complementary random splits. Refitting on each half places the random matrix inside the inverse, so the two answers could differ. They agreed here to within 1.30 Monte Carlo standard errors for these four comparisons. Those errors only measure the randomness of the split. [Analytic estimates](../results/thinning_path.csv), [ratios](../results/thinning_ratios.csv), [random splits](../results/thinning_draws.csv) and [checks](../results/thinning_check.csv).

The grey construction raises the estimated variance share by 9–15 percentage points. Removing D from G entirely as a proxy for infinite density can make the fit unstable. The overlapping-redshift LRG control on external sky failed the [specified conditioning check](../research/thinning_plan.md), with smallest relative eigenvalue 0.035. Neither the stable half-density response nor a formal extrapolation determines the mass fraction traced by CMASS or corrects for nonrandom targeting. [Matrix diagnostics](../results/thinning_rank.csv).

## Scope of inference and reproduction

Uncertainties are clustered by 6° sky region, accounting for the ratio of sums, template fits and shared data between reported contrasts. We differentiate the fitted coefficients and combine all contributions in the same geographic cell before forming outer products. For a comparison involving calibration sky and measurement sky we use the smaller participating region count minus one for t tails. The ratio sets invert t tests allowing numerator and denominator covariance. Delete-one fits, wider geographic groupings, null channels and simulation checks complement the regional approximation. They cannot test all possible long-wavelength correlations, errors in the common angular selection, or systematics in both reconstructions. All adjustments are within the explicitly defined families. The sequence is adaptive. The p values are not corrected across the entire project.

The [log](../research/log.md) records the chronology and [public inputs](../data/sources.json) are pinned by [checksums](../data/checksums.json). Use [host disk protection](../research/storage.md) and run the individual stages of the [driver](../scripts/reproduce.sh) in order after Z6. The stages are `cmass_prediction`, `cmass_projection`, `cmass_sky`, `alias_slice`, `alias_pairs`, `cmass_figures` and `thinning`. The local checkpoints preserve small regional moments. The original ACT archive stays compressed on disk. The new statistics use no newly downloaded survey data.
