# X-ray structure and the projected thermal pressure of galaxy clusters

**Working analysis, 12 December 2026.** All quantities here are observational. They do not establish a gas velocity, identify a merger, prove equilibrium or locate dark matter. The project is local and unpublished. The [analysis plan](../research/protocol.md) and [follow-up plan](../research/dipole_plan.md) distinguish choices made before examining the microwave sky from subsequent tests.

## Initial result

Across 1,809 eRASS1 clusters selected independently of the ACT signal, both an X-ray direction and an X-ray axis predict the structure of the ACT DR6 + Planck Compton-y map. At projected 0.30–0.80 R500 the fitted X-ray extended side predicts a dipole of **6.15 ± 1.01%** of the background-subtracted monopole. The X-ray major axis predicts a quadrupole of **6.46 ± 0.67%**. These are Fourier amplitudes, not pressure fractions in a hemisphere. There is no convincing third or fourth harmonic in this test. Data and block uncertainties are in [primary_all.csv](../results/primary_all.csv). The nominal stacked monopole after subtracting 1.5–2 R500 is 5.722 × 10⁻⁶.

A centering test based on the change of the dipole relative to the radial derivative was specified after seeing 723 development objects. In the 1,086 sky-held-out objects its scalar version was positive with a two-sided block sign p of 0.015245, or 0.045735 after adding it to the four planned harmonic tests. Its tensor extension, which permits intrinsic ellipticity, did not reject zero in the holdout (p = 0.1615). The scale dependence is therefore **tentative**. The estimates in [confirmation.csv](../results/confirmation.csv) are response-weighted filters. Their shift ratios are not estimates of individual centroid offsets. Map foregrounds, nonlinear shifts and substructure require explicit stress tests.

## Calibration that affects inference

The two angle conventions differ. The 96 independent off-map clusters with eROSITA count images show that using the same rotation sign for the catalog ellipse and the fitted M modes would destroy their coherence. This comparison uses the same X-ray photons underlying the morphology measurements, so only verifies conventions. Also, raw published angular errors strongly select orientation when used as precision weights. Among the 10,438 other eRASS1 primary objects, adding a naive uncertainty weight for the ellipse changes the norm of the weighted mean phase from 0.009 to 0.223. Even the interval-width and circular endpoint prescriptions leave 0.121 and 0.119. This statistic is also the worst-case fractional leakage from a constant map harmonic into a rotated stack. It is not a measured ACT bias. Results are in [angle_audit.csv](../results/angle_audit.csv). The count-only choice was fixed in commit 429559a before computing the microwave coefficients.

## Data and scope

The standard product is [Coulton et al.](https://arxiv.org/abs/2307.01258), based on ACT DR6v3 and Planck, with a 1.6 arcmin beam and 0.5 arcmin pixels. Cluster positions and proper radii come from [Bulbul et al.](https://erosita.mpe.mpg.de/dr1/AllSkySurveyData_dr1/Catalogues_dr1/), and projected shape angles from [Sanders et al.](https://arxiv.org/abs/2502.02239). The term *slosh* is the name of a phenomenological X-ray template. The sample is restricted by X-ray detection, count and redshift quality, angular scale and ACT footprint. It cannot establish an unbiased intrinsic shape distribution. The statement of novelty is provisional. Oriented stacking and morphology analyses have substantial precedent.

## Observed spatial structure

![Residual pressure maps and coefficients](../figures/alignment.png)

The top-left panel shows half the difference between a stack oriented toward the extended X-ray side and its 180° rotation. The lower-left panel averages the two senses of the ellipse axis and differences the result against its 90° rotation with the same factor of one half. Red and blue indicate positive and negative residuals. These symmetries are imposed for visualization. Higher harmonics of the same symmetry can contribute to the residual maps. Circles mark R500. The right panels isolate the indicated harmonics by angular integration. Shading marks the primary annulus and bars are pointwise geographic-block standard errors. Neighboring radial bins are correlated.

![Amplitudes in development, reserved and full samples](../figures/harmonics.png)

Bars give pointwise 95% block bootstrap intervals. The pooled estimates are correlated with both subsamples. Their four adjusted p-values, and the additional five-test check including the reserved scalar result, are reported separately in [primary_all.csv](../results/primary_all.csv) and [family.csv](../results/family.csv).

## Independent check of phase selection

![Catalog angle weighting selection](../figures/angles.png)

The plots use eRASS1 primary objects outside our main sample. Count weights contribute to each comparison. The raw-error method uses the mean absolute quoted endpoints. The width method uses half the difference of endpoints. The leakage bound is the modulus of the weighted mean unit phase. A truly constant angular signal fixed to the map frame can contribute at most this fraction of its amplitude, depending on the relative angle. A varying systematic can behave differently.

## Local sky controls

We measured the same filters at 24 randomized positions per cluster, 50–95 arcmin away, retaining apertures inside the wide mask. One cluster had fewer than eight usable positions and was excluded only from this check. All four average offset correlations are within one standard error of zero. For the reserved objects the centered scalar statistic of 4.29 ± 1.72 in (10⁻⁶ y)² changes to 4.61 ± 2.09 after subtraction of the local mean offset statistic. The tensor diagnostic remains weak. The nearby sky includes other clusters and diffuse structure. This check cannot remove foregrounds associated with the target clusters. Details are in [sky_noise.csv](../results/sky_noise.csv).

## Which features survive changes of map and center?

![Paired changes in the dipole, quadrupole and centering statistic](../figures/sensitivity.png)

Changes are alternative minus baseline on identical hosts, with one standard error. Blue marks centering changes. Green marks map or interpolation changes.

The [sensitivity table](../results/robustness.csv) and [paired differences](../results/paired.csv) use the same sky regions on both sides of each comparison. These are exploratory checks. Differences account for covariance between maps.

| Analysis | Hosts | Dipole | Quadrupole |
|---|---:|---:|---:|
| Baseline | 1,809 | 0.352 ± 0.060 | 0.370 ± 0.038 |
| [ACT DR6.02](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) | 1,809 | 0.345 ± 0.060 | 0.357 ± 0.038 |
| DR6.02, CIB removed for β=1.4, T=24 K | 1,809 | 0.337 ± 0.062 | 0.351 ± 0.040 |
| Earlier y, CIB and spectral-index derivative removed | 1,809 | 0.373 ± 0.097 | 0.403 ± 0.073 |
| Away from marked inpainted and subtracted sources through 2 R500 | 1,043 | 0.356 ± 0.084 | 0.324 ± 0.050 |
| Optical center | 1,692 | 0.346 ± 0.109 | 0.392 ± 0.046 |
| eSASS detection position | 1,809 | 0.710 ± 0.069 | 0.390 ± 0.040 |
| No nearby ACT catalog match by the adopted rule | 977 | 0.119 ± 0.061 | 0.205 ± 0.045 |

Units are 10⁻⁶ in Compton y. Errors are one geographic-block standard error. The y releases share measurements. Their agreement probes processing choices. For the [DR6.02 blackbody temperature map with tSZ removed](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html), corresponding numbers are −0.17 ± 0.67 and −0.07 ± 0.32 **µK**. This control can be affected by residual foregrounds and primary CMB temperature fluctuations.

The eSASS shift increases the dipole by 0.358 ± 0.041, while shifting to the optical center changes it by −0.018 ± 0.090 on common objects. Moving to the ACT position changes it by −0.335 ± 0.089 for 821 close matches. The latter recentering uses correlated microwave data. It is a sensitivity check. The ACT association uses nearest position within min(5 arcmin, 0.75 R500) and |Δz| ≤ 0.04(1+z) in the [DR6 catalog](https://arxiv.org/abs/2507.21459). For recentering we further limit to 0.5 R500. A missing match does not imply absence of an SZ signal or a confirmed below-threshold detection.

## Scale of the quadrupole

Under a small affine shear of a circular source and a circular Gaussian beam of dispersion s, the aligned response of the measured radial profile F is −r F′ − s²(F″ − F′/r). Integrating by parts avoids differentiating noisy data. With weight r sin²(πr/1.3) in 0–1.3 R500, the catalog-direction projection of the resulting pressure ellipticity is 0.0531 ± 0.0058, compared with an apparent 0.0431 ± 0.0047 if the beam term is omitted. The response is linearized in (a−b)/(a+b). Angle noise, twists, and departures from ellipses affect it. The exploratory difference between outer 0.5–1.3 and inner 0–0.5 R500 is inconclusive under the block bootstrap. See [response measurements](../results/ellipticity.csv) and [contrasts](../results/ellipticity_contrast.csv).

## Do internal directions predict neighboring groups?

In [protocol C](../research/environment_plan.md) we tested both low orders on galaxy groups and outer y. We found 2,799 group–host pairs within 2–5 projected R500 and |Δz|/(1+z) < 0.02 using [Wen & Han 2024](https://arxiv.org/abs/2404.02002). After subtraction of wider redshift sidebands, the mean per-host sum of cos(2φ) relative to the X-ray axis is 0.122 ± 0.025 with quadrature 0.004 ± 0.026. The excess count is 0.872 ± 0.050. The quadrupole is the only one of the four tests to survive Holm (adjusted Monte Carlo p=0.00002). The sum stays positive for spectroscopic host and neighbor pairs (0.064 ± 0.021), when all repeated projected neighbors are removed (0.109 ± 0.023), and with half the redshift tolerance (0.090 ± 0.020). Foreground and background terms are small, though their total counts are very different. Selection and redshift-density variations prevent a clean conversion to a physical neighbor fraction.

The dipole count excess was 0.013 ± 0.025. In 1,785 wide-mask hosts the outer y dipole was 0.0349 ± 0.0174 (adjusted p=0.130), quadrupole 0.0172 ± 0.0163 (adjusted p=0.580), and quadrupole control 0.0327 ± 0.0150. We find no secure outer pressure alignment in this window. These data alone cannot identify coherent gas accretion or diffuse bridges. [Full table](../results/surroundings.csv).

## A failed identification test for pressure asymmetry

A beam-convolved Gaussian mixture fitted to the observed monopole, with ellipticity 0.055 and a rigid shift of 0.02 R500, gives a dipole of 0.311 and scalar S of 0.031. Compare with 0.352 and 4.949 in the data. Shifting only broad components can make S positive. A normal centering perturbation is therefore insufficient **in that model**. Using the empirical optical offsets as if the optical positions were the true pressure centers gives S=−0.113 compared with 4.989 on the same hosts. This comparison omits correlated sky noise and real variations in structure. [Basic injections](../results/injections.csv) and [alternative centers](../results/offset_empirical.csv).

A stronger attempt at falsification overturns a simple physical interpretation. Hold the profile shape fixed but allow brightness to vary. A fraction of only 1.52% of oppositely displaced systems can suffice to match the pooled dipole and S with a maximum offset of 0.6 R500 and a peak-amplitude multiplier up to four. That solution predicts 0.893 in the innermost 0–0.2 R500 dipole instead of 0.233 ± 0.069. See [exact constraints](../results/offset_exact.csv).

Then allow width, angle, ellipticity and amplitude to vary together. Fit nonnegative population mixtures of **individually symmetric, rigidly displaced** profiles to six monopole bins, six dipole bins, three quadrupole bins, the primary dipole, S and the tensor diagnostic. With amplitude up to three times the reference, maximum offset 0.45 R500, RMS offset ≤0.15, ≤8% beyond 0.2, ≤1% both bright and strongly negatively displaced, and RMS variation of the amplitude × width² factor about unity ≤0.6, there is a mixture within 0.87 marginal standard errors of all 18 numbers. These are illustrative bounds chosen for a stress test. More permissive mixtures can interpolate all 18. The weights are tuned to these data. Marginal discrepancies do not give a joint goodness-of-fit probability. The exercise demonstrates a degeneracy. It does not establish that these are realistic centering distributions. [Search results](../results/offset_bounds.csv), [mixture weights](../results/offset_mixtures.csv), [predictions](../results/offset_predictions.csv).

A statistically suggestive first-order translation residual therefore cannot by itself identify intrinsically asymmetric pressure, bulk motion or a radially displaced gas component.

## A shift-canceling Fourier test and the limits of a finite field

![Displaced symmetric mixtures and predicted closure](../figures/degeneracy.png)

Left, two restricted fits with a maximum amplitude multiplier of three. Right, closure predicted from fits that exclude closure itself. Lines connect separate stress tests and the shaded band gives one measured standard error.

[Protocol E](../research/closure_plan.md) uses the same data. It follows the known [closure-phase symmetry](https://www.jmmc.fr/mirrors/www.vlti.org/events/assets/1/proceedings/1.5_Monnier.pdf) of translated images. The phase of F(k)² F(2k)* is independent of an overall shift of the image. We use the first angular harmonic of the imaginary part, projected along the X-ray direction. We taper the finite cluster field, subtract a local background, estimate the cubic noise terms from displaced skies, and weight by injection response and control variance. These choices and k=3 radians per R500 were fixed after simulations, prior to evaluating the target statistic. The test remains exploratory due to prior use of the same cluster images.

The [full measurement](../results/closure.csv) is 1.015 ± 0.332 in units of the moving-component mock, with quadrature −0.340 ± 0.235. The geographic random-sign p-value is 0.00077 (nominal), with a 95% block bootstrap interval of 0.422–1.727. A unit response is a normalization convention. It cannot establish that a specific displacement occurred. The raw value is 0.957 ± 0.325. Replacing the center with an optical position gives 1.182 ± 0.351 on 1,691 accepted hosts. The raw DR6.02 result is 0.874 ± 0.297. The original high-variance weighting gives 3.30 ± 2.91 after sky correction, and the uniform-weight control component is −0.86 ± 0.29. The weight matters.

The largest [influence](../results/closure_influence.csv) is 1eRASS J065829.9−555637, the [Bullet Cluster](https://www.aanda.org/articles/aa/pdf/2022/01/aa41488-21.pdf). Removing it gives 0.786 ± 0.236. Removing the 20 largest absolute contributions yields 0.496 ± 0.197. Data-dependent removal alters the estimand. The [original control sky](../results/closure_checks.csv) gives a small nonzero 0.023 ± 0.009. Fresh control apertures, spatially disjoint from each host’s original controls, give 0.049 ± 0.024 over 54,034 apertures. Rejecting the 312 near ACT detections of fixed-scale S/N ≥15 lowers this to 0.006 ± 0.009. Correcting the cluster measurement with the fresh bank gives 0.930 ± 0.325 before and 0.994 ± 0.329 after exclusion. The exclusion and [new controls](../results/validation_sky.csv) are post hoc.

The observed signal is consistent with residual odd structure in the cutouts, but the taper and background subtraction break exact shift invariance. The earlier restricted mixture with maximum amplitude 3 and shift 0.45 predicts 0.383. Refitting to the original 18 statistics plus J, its quadrature, and two adjacent frequencies gives maximum standardized discrepancy 1.41. Relaxing the shift limit to 0.8 brings that below one even with RMS ≤0.15. See [closure bounds](../results/closure_bounds.csv). This test is sensitive to extreme tails and covariance between shape, brightness and displacement. A drift in radial gas centers remains an interpretation rather than a measurement.

## Reversing the question with optical hosts

![Optical group directions and reflected pressure test](../figures/environment.png)

Dark annuli in the diagram show the inner measurement. Light annuli show the outer subtraction. The arrows indicate the local directions toward the same companion. Panels a and b summarize different selections, with one standard error.

For [protocol F](../research/pair_plan.md) we switched to 17,510 WH24 hosts selected using optical properties and ACT coverage. In each ordered pair, we measured the pressure anisotropy toward the companion and subtracted the result at a reflected location the same distance beyond the companion. A purely radial profile about the companion cancels at equal angular separation under isotropic response. We also subtracted an outer ring times a geometric factor to reject a smooth linear gradient or traceless curvature. Empty hosts remain in the denominator. We summed 19,204 nearby pairs and subtracted half the contribution of 18,402 sideband pairs. The optical sample overlaps the original sky and host list.

The [per-host quadrupole contrast](../results/reflected.csv) was 0.0476 ± 0.0184 in 10⁻⁶ Compton y, with quadrature 0.0203 ± 0.0189 and Holm-corrected p=0.0214 for the two tests in F. The dipole was 0.0008 ± 0.0256. Keeping only one ordering per duplicate pair gave 0.0490 ± 0.0181 for the quadrupole. Requiring spectroscopic redshifts on both ends gave 0.0145 ± 0.0253. Magnitudes per anchor depend on the number of pairs in each selection.

The updated y product gave 0.0486 ± 0.0184. Removing the modeled CIB lowered it to 0.0281 ± 0.0214, a paired difference of −0.0204 ± 0.0120. The tSZ-nulled temperature contrast is −0.286 ± 0.165 µK. The unreflected host quadrature is also non-negligible at 0.0302 ± 0.0131. Sensitivity to foregrounds, projection and companion selection warrants caution. This is at most a tentative association with pressure anisotropy on the host scale.
