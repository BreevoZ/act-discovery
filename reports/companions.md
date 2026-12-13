# What close-redshift companions add to projected galaxy counts

**Working analysis · Z11 · 13 December 2026**

In a 10′ patch with seven galaxies, one might see several unrelated structures or a concentration in a narrow redshift range. Does that distinction help explain what ACT sees? In the BOSS CMASS sample, the mean pressure-sensitive Compton y signal is higher when more of those galaxies have close-redshift companions, even after holding the observed galaxy count fixed. We found a similar direction of change in two DESI samples on separate sky. Evidence is weaker at high redshift. The corresponding tests with current CMB lensing reconstructions are inconclusive.

The key limitations are how little of the y variance is captured, the uncertain transfer of the measured amplitude, and residual differences between the galaxies. These comparisons cannot establish an excess of gas at fixed mass.

## What is being tested?

The broad connection is familiar. [ACT measured the thermal Sunyaev–Zel’dovich effect around CMASS galaxies](https://arxiv.org/abs/2009.05557). [Rashkovetskyi et al., Fig. 8](https://arxiv.org/html/2508.20904v1) found more close neighbors around DESI galaxies selected for higher y significance. [DESI multiplets](https://arxiv.org/abs/2511.15354) exhibit enhanced clustering. [Redshift weighting of lens pairs](https://arxiv.org/abs/1909.06190) and [lensing conditioned on galaxy counts](https://arxiv.org/abs/1710.05162) also have clear precedents.

We start at **field positions chosen without reference to galaxy locations or map peaks**. We ask if the pair information adds to the observed angular count and to a model of the projected galaxy arrangement. Only the total count in the central disk is matched exactly within each cell. Angular details and the distribution of individual redshifts enter as linear controls. We test whether a coefficient learned on one sample can actually improve a forecast for another survey in a different area.

For an aperture containing $N\ge2$ galaxies, define the companion score

$$
S=\frac{2}{N}\sum_{i<j}\mathbf{1}\left\{c\,\left|\ln\frac{1+z_i}{1+z_j}\right|<1{,}500\ \mathrm{km\,s^{-1}}\right\}.
$$

We count each pair twice because it adds one companion to each of its two galaxies. For six galaxies, three close pairs give $S=1$, regardless of whether those pairs form a triple. A single redshift feature can reflect both real distances and peculiar velocities.

Let $R$ be the residual after regressing $S$ on the angular and redshift controls below. For map value $K$, the estimated change per extra *mean* companion is $b=\sum_iR_iK_i/\sum_iR_i^2$. If each galaxy merely contributes a signal in the span of the controls, its contribution to the numerator is exactly zero. Any profile or selection effect outside this span can still matter.

## Pressure in the two surveys

![Cumulative optical controls and redshift windows](../figures/coherence_pressure.png)

*Left, adding groups of controls to the exact local count, then restricting the full analysis to positions with clear source masks through 15′. Right, refitting the full model with different redshift separations. The shaded row in each panel is the primary comparison. Bars are individual two-sided 95% t intervals. The windows overlap. The two DESI samples use much of the same separate sky. [Vector figure](../figures/coherence_pressure.pdf).*

| Galaxy sample | Redshift | Positions | Regions | $10^9 b_y$ | Adjusted p |
|---|---|---:|---:|---:|---:|
| BOSS CMASS | 0.43–0.70 | 125,243 | 118 | 25.55 ± 4.32 | 0.000000098 |
| DESI LRG, separate sky | 0.40–0.70 | 43,546 | 61 | 23.09 ± 7.86 | 0.0047 |
| DESI LRG, separate sky | 0.75–1.10 | 46,456 | 65 | 13.86 ± 6.70 | 0.0213 |

Errors are regional standard errors. The first p value is two-sided with Holm adjustment for three primary [CMASS comparisons](../research/coherence_plan.md), including two lensing maps. The DESI predictions were [specified separately](../research/coherence_transfer_plan.md) after seeing CMASS, using one-sided tests and Holm over two. No adjustment has been made across the whole project.

**The size of the association.** The CMASS partial correlation is 0.0163 ± 0.0028. Its square is about 0.027% of residual y variance. A typical one-RMS change in the residual companion score corresponds to $(18.0\pm3.1)\times10^{-9}$ in y. The mean observed count among retained CMASS positions is 7.01, with 1.01 close companions per galaxy on average across positions.

**Robustness.** Excluding pairs closer than 2.5′ gives 25.26 ± 4.79 in the table units. Restricting to $N\le12$ gives 23.58 ± 4.75. With the two more distant windows starting at 6,000 and 12,000 km/s the estimates are −3.18 ± 8.12 and −6.80 ± 8.50. In DESI these distant-window estimates are less precise. For example, at 6,000–7,500 km/s the lower-redshift result is 20.45 ± 17.35. The individual tests do not establish a sharp boundary in velocity.

**Separate sky.** Every new test direction lies more than 1.5° from *all* original grid positions in the 118 selected cells. The optical and microwave apertures cannot overlap those of the original test. Large-scale calibration errors can still be shared. The DESI high-minus-low difference is −9.23 ± 10.65 accounting for shared regions. The exploratory remaining sky gives 20.59 ± 4.18 and 14.26 ± 4.00 respectively for low and high redshift. The high-redshift test is fragile to error grouping, with a t statistic of 2.07 at 6° and as low as 1.39 for the broader groups. The low-redshift test stays above 2.46 to rounding. [DESI masks and counts](../results/companion_sample.csv), [slopes](../results/companion_values.csv), [sky dependence](../results/companion_geography.csv) and [regional checks](../results/companion_regions.csv).

### An amplitude test that did not pass

Adding the frozen CMASS coefficient $b_0$ times the DESI optical residual $R$ to a common linear prediction should reduce the mean squared error by

$$
G=b_0(2b_t-b_0)\langle R^2\rangle ,
$$

where $b_t$ is the DESI slope. Orthogonality to every control makes this independent of the choice of baseline coefficients in that linear span. A positive association alone is insufficient. To improve that forecast the new slope must exceed half the training slope.

At lower and higher redshift, $G$ is $254\pm193$ and $28\pm178$ in units of $(10^{-9}\,y)^2$, including uncertainty from both footprints. Neither threshold comparison passes, adjusted p = 0.208 and 0.439. These samples have different selection functions and number densities. We have no evidence for a universal response per companion. [Amplitude transfer and paired differences](../results/companion_transfer.csv).

## Lensing, source masks and microwave foregrounds

![CMASS lensing, controls and alternative gas measurements](../figures/coherence_controls.png)

*Left, CMB lensing reconstructions at the CMASS field positions and averages at valid displaced positions. Right, using the same companion score defined in a 10′ disk, changing the map aperture and spectral constraints. CIB denotes a deprojected cosmic infrared background spectrum. The triple map removes two spectral derivatives as well. Bars show individual 95% intervals. [Vector figure](../figures/coherence_controls.pdf).*

**No resolved central lensing change.** Using the minimum-variance (MV) maps, the slopes per companion are −0.19 ± 0.62 for ACT and −0.64 ± 0.76 on exterior Planck sky in $10^{-3}\kappa$. The thermal and lensing filters give different scale weighting. The lensing estimates are too noisy to establish constant mass, even in projection. The separate test of [prediction error in each footprint](../results/coherence_transfer.csv) is inconclusive in both directions. The ACT polarization-only central and control values are 1.68 ± 0.95 and −1.00 ± 0.38. The resulting paired contrast is nominally positive, t = 2.64, partly from the negative control. This is one of many correlated diagnostics. The ACT curl and frequency difference, Planck mean field and thermal-deprojected temperature all fail to reject in the specified four-control family.

**Pressure depends on how it is measured.** In CMASS, 3′ and 6′ compensated apertures return −2.3 ± 6.4 and 9.5 ± 4.7 in units of $10^{-9}$ per companion. The galaxies defining the score may lie anywhere in the original 10′ disk, including the negative lobes of these smaller filters. The trend cannot be interpreted directly as a gas profile. With the 10′ aperture, clearing the entire disk and background ring of inpainted and subtracted pixel centers gives 25.97 ± 6.10. Removing one CIB spectrum raises y by 1.54 ± 0.55 in the original sample, but only by 0.23 ± 1.06 with strict clearance. The triple-deprojected result is 3.35 ± 16.65 or 19.56 ± 24.86 with strict clearance. These variants share observations and have different noise and bandwidth, as noted in the [ACT map documentation](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html). The thermal-deprojected temperature slope of 0.207 ± 0.113 μK also warrants caution. Common foregrounds and blackbody leakage remain possible.

## Measurement and validation

1. **Field positions.** Start with the [same Fibonacci grid](foreground.md) as in the CMASS lensing analysis. Require cells with at least 300 eligible directions and a mean of at least 30 reference galaxies within 36′. CMASS uses the original 161,473 ACT and 216,183 exterior Planck grid positions. Retaining disks with at least two spectra gives 142,735 and 197,066. The ACT pressure positions require the additional DR6.02 cuts. DESI uses DR6.02 coverage directly and applies the cell cuts separately by redshift and sky.
2. **Optical controls.** Fit an intercept for each 6° cell and exact N. Singletons have zero weight in the slope. The remaining columns include ordinary and survey-weighted radial counts with boundaries 0, 2.5, 5, 7.5, 10, 15, 24 and 36 arcmin. The angular controls are twice the number of pairs per galaxy in three separation bins with edges 0, 2.5, 5 and 10 arcmin, both galaxies in the 10′ disk. Use counts in six equal redshift bins plus the sum of redshifts of all central objects. Drop columns determined by N. All members of positive survey weight count equally for S. One-point redshift differences can survive the finite basis, as can fiber selection and differences in luminosity or halo occupation.
3. **CMB maps.** Use the original ACT and exterior Planck lensing mask and displacement eligibility, cosine multipole edges 100, 200, 600, 800. On ACT+Planck DR6.02 use the mean Compton y in the disk minus the mean in the adjacent equal-area annulus. Require all wide mask centers through 15′ above 0.99 and clearance of inpaint and source masks through 3.7′ initially. Each mask uses its own coordinates. Pixel integration uses the spherical aperture area. Fourfold finer quadrature at 2,048 positions changes the measured values by at most 0.021% of their scatter in RMS, across both grid calculations.
4. **Uncertainty.** Differentiate the joint regression under reweighting entire 6° cells, use their score covariance with the finite-region correction, and compare with exact leave-one refits. No independence of overlapping apertures is assumed within a cell. Nearby cells can remain correlated. We vary region widths and offsets and check sign symmetry of regional residual products with 65,535 random sign assignments. For the primary CMASS y comparison no draw equaled or exceeded the observed absolute sum. The test assumes exchangeable signs under the null. The range from deleting a single region is 24.29–26.49 in the table units. These errors do not cover unknown calibration shifts or the adaptive research choices.

[CMASS sample](../results/coherence_sample.csv), [all estimates](../results/coherence_values.csv), [alternative regions](../results/coherence_geography.csv), [influences and deletions](../results/coherence_regions.csv). Tests include independent spherical-distance enumeration, direct least squares including intercepts, an artificial additive signal, exact injected changes and finite-difference checks of training and test uncertainties.

Use the [host disk guard](../research/storage.md) and existing Z8 grid checkpoints. The bounded stages in order are `coherence`, `companion` and `coherence_figures`. [Input URLs](../data/sources.json), [digests](../data/checksums.json), [research history](../research/log.md). The map files stay in place. All new computations use existing public inputs.
