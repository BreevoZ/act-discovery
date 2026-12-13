# X-ray structure and the projected thermal pressure of galaxy clusters

**Working analysis, 12 December 2026.** All quantities here are observational. They do not establish a gas velocity, identify a merger, prove equilibrium or locate dark matter. The project is local and unpublished. The [analysis plan](../research/protocol.md) and [follow-up plan](../research/dipole_plan.md) distinguish choices made before examining the microwave sky from subsequent tests.

The [new working note on DESI completeness and ACT lensing](completeness.md) covers a separate investigation of spectroscopic selection and local mass tracers.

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

## Pressure shape from distinct X-ray photons

[Protocol D](../research/photon_plan.md) changes the question from preferred direction to relative shape. We use native [eROSITA DR1](https://erosita.mpe.mpg.de/dr1/AllSkySurveyData_dr1/Catalogues_dr1/) band 024 counts and exposure in the same sky apertures as ACT. X-ray surface brightness weights dense gas strongly. The thermal SZ signal is proportional to projected electron pressure. A difference in projected shape could arise from clumping, temperature gradients, misalignment, blends, a moving center with radius or a map artifact. We do not infer a three-dimensional axis ratio.

For radius r in R500 units and h = 1.3, let q = (r/h)²[1−(r/h)²]⁴ inside h and zero elsewhere. Measure a complex quadrupole with weight 2q exp(2iφ). For a round profile with a weak pre-beam distortion e = (a−b)/(a+b) exp(2iθ), the quadrupole is e times a linear monopole response to first order. The response weight for Gaussian beam dispersion s is 2q + r q′ − s²(3q′/r + q″). Both filters reject a constant background. The aperture calculation differentiates the known filters. It does not require numerical derivatives of the images.

With a positive mixture of circular Gaussian beams, we replace s² on the derivative term by the Fourier multiplier −P′(k)/[k P(k)] where P is the beam transfer function. This is a weighted mean of component variances, bounded even for poorly resolved sources. A Hankel transform moves the operation onto the radial filter. This builds on the finite-resolution shear principle in [Kaiser 2000](https://arxiv.org/abs/astro-ph/9904003). An empirical beam estimated by stacking 3,052 isolated point sources has 28.36 arcsec half-energy width and extended wings. A brighter subset of 395 gives 29.16 arcsec. These stacks depend on the source selection and centroids. They provide sensitivity models alongside the planned nominal 30 arcsec Gaussian. See [analytic injections](../results/psf_injections.csv) and [the beam calibration](../figures/calibration.png).

We mask zero-extent sources in [eRASS1 MAIN](https://heasarc.gsfc.nasa.gov/W3Browse/erosita/erass1main.html) to radii of 45–120 arcsec. The minimum-norm correction to each pixel weight matches full-annulus integrals on a basis of radial polynomials and angular harmonics. [Geometric cuts](../results/photon_coverage.csv) remove 65 targets for insufficient coverage and 160 for more than a factor-two variance cost. The 1,584 accepted objects have median z = 0.195 and median angular R500 of 4.76 arcmin. The variance cut preferentially removes smaller, more distant systems.

For count n at a pixel, let x and u be the complex and real weights including catalog exposure divided by local exposure and catalog CTS500. Define X = Σ n x, U = Σ n u and the analogous ACT quadrupole Y and response V. Our two distinct-photon products and the projected response ratio are

    A = |X|² − Σ n |x|²                 B = U X* − Σ n u x*
    α = Σ w Re(Y B) / Σ w V A .

The subtraction excludes the contribution from a photon paired with itself. Distinct photons in the same pixel still count. With fixed kernels and independent Poisson counts this estimates products of the latent means. The catalog center, scale, masks, selection and weights depend on the same photons, so this identity alone does not guarantee unbiased inference. We leave all negative A estimates in place (47.2% of objects). In the linearized common-ellipse model the expected numerator equals the expected denominator. Outside that model α is an operational, response-weighted projection with potentially signed weights.

Across [400,000 synthetic realizations](../results/centering_mock.csv) of idealized smooth clusters we varied source counts, angular resolution, center estimation, selection and injected distortions. With e = 0.2 in both tracers, a fixed center, empirical PSF and no further count cut, the five setups recover 0.989–1.011. Keeping self-pairs gives 0.389–0.916. For the real sky, 128 random half-photon splits recover 0.6195 from the ratio of mean cross-half products. This [numerical check](../results/photon_splits.csv) addresses the algebra only.

![Shape estimates and signed contribution from crowded areas](../figures/overlap.png)

Panel a shows 95% confidence sets by inverting a t interval on the numerator minus α times the denominator, allowing their covariance. The line at unity indicates a common weak distortion. The final three rows use the empirical PSF. Neighbor radii are in host R500. Panel b gives signed shares from 187 of 1,584 hosts with another catalog center within 1.3 R500. Cross-products can be negative. These shares are neither occurrence probabilities nor a decomposition of the gas into known components.

The [planned estimate](../results/response_ratio.csv) is **0.620 ± 0.112** with 95% Fieller set [0.329, 0.904], quadrature 0.004 ± 0.073, weighted numerator (3.33 ± 1.24) × 10⁻⁴ and denominator (5.37 ± 1.73) × 10⁻⁴. The random-sign tests of 0 and 1 on 214 geographic blocks give respective Holm p-values 0.000010 and 0.01727. The null must justify sign symmetry of whole block scores. An ensemble ratio of one by itself does not imply that symmetry. The count-weighted estimate keeping self-pairs is 0.482 ± 0.094. The two empirical beam variants give 0.603 and 0.597. With DR6.02 we obtain 0.594 for its standard map and 0.571 after CIB deprojection. Several alternative weights, masks and maps yield confidence sets containing exterior rays or the entire real line. A small delta-method error is misleading in those cases.

### Why this estimate is difficult to interpret

![Selected high-influence X-ray and microwave sky cutouts](../figures/fields.png)

The images use the published coordinates and show the full field, including point sources. The display smooths counts and exposure separately with a 0.55 arcmin Gaussian dispersion. Color ranges use an asinh stretch and are printed separately in each panel. Circles inside the aperture mark nearby catalog positions with their assigned redshifts. The first three examples were selected for their large contributions. The fourth has high quadrupole leverage among the isolated systems. They do not represent the distribution of all hosts.

One object near MACS J0358.8−2955 supplies 42.7% of the nominal numerator and 31.6% of the denominator. Its microwave and X-ray peaks are offset in the same direction from the chosen center. A second aperture in this field samples much of the same emission. [Hsu et al.](https://arxiv.org/abs/1209.2492) resolve multiple merger components and a faint lower-redshift foreground system A3192. Redshift discordance flags projection risk but cannot reliably allocate the X-ray counts. The second column is in the complex [A3391/95 region](https://www.aanda.org/articles/aa/pdf/2021/03/aa39590-20.pdf). Splitting a single gas distribution into catalog components is another possibility. Geographic resampling keeps most of the overlapping sky together. It cannot make a heavily weighted object representative.

Using the empirical PSF, 187 hosts with other eRASS1 centers inside the aperture supply 79.1% of the numerator and 84.6% of the denominator. For the 1,397 without an interior neighbor we get α = 0.821 [0.626, 1.089]. Requiring no other eRASS1 center within 3 R500 leaves 1,099 hosts and α = 0.827 [0.603, 1.150]. The [conditional check](../results/projection_ratio.csv) replaces CTS500² in the normalization by N(N−1) for N observed photons in the retained aperture, including background. It reduces the crowded share of the denominator to 60.6% and gives α = 0.634 [0.494, 0.808] overall. These statements concern different effective populations. An apparent group difference needs its own uncertainty assessment.

On the same 1,431 objects the [paired aperture comparison](../results/aperture_comparison.csv) gives 0.775 at h = 1, 0.612 at h = 1.3 and 0.456 at h = 1.6. The wide-minus-compact difference is −0.319 with paired block bootstrap interval [−0.647, −0.063]. Conditional normalization gives −0.197 [−0.362, −0.050]. In the 989 isolated objects the original difference is −0.077 [−0.404, 0.202]. Aperture dependence and the concentration of leverage in blends prevent interpreting the full sample as a universal pressure ellipticity suppression.

## Higher angular orders depend on whether fields overlap

[Protocol G](../research/higher_plan.md) uses linear photon and microwave moments with radial weights qₘ = (r/h)ᵐ[1−(r/h)²]⁴ and h = 1.3. We average the real part of Xₘ*Yₘ with the A weights. Unlike the catalog-angle tests, this quantity preserves X-ray amplitude and emphasizes the strongest perturbations. X has the exposure and count normalization of D. Y is integrated in units of 10⁻⁶ Compton y times area in squared R500 units. The normalization changes with m, so the raw amplitudes should only be compared within each order.

| Order | Full sample ×10⁶ | Quadrature ×10⁶ | Holm p for G | Isolated ×10⁶ |
|---|---:|---:|---:|---:|
| 3 | 166 ± 79 | 11 ± 31 | 0.02476 | −4 ± 18 |
| 4 | 35 ± 17 | −0.1 ± 7 | 0.02476 | 5 ± 5 |

These are descriptive signals on reused sky. In the [full results](../results/angular_cross.csv), the sign p-values rely on approximate symmetry. They do not account for the series of adaptive investigations. Removing the point-source mask reduces the third-order mean to 29 ± 91 in these units on a larger sample. Fits to an optical center change the angular moments. Projecting out one [product of lower modes](../results/angular_partial.csv) with factorial estimators through order four leaves positive residuals. This partial regression cannot exclude offset or foreground explanations.

The [overlap split](../results/projection_harmonics.csv) is more diagnostic. The 187 crowded apertures supply 92.8% and 96.5% of the signed totals. In the 157 with exactly one other interior center we can split the cross-moment into products of cosine and sine components about the direction to that center. A round neighbor contributes no sine component if centering, circular symmetry and complete coverage hold. At m = 3 the two terms are 618 ± 199 and −23 ± 31, respectively, in the table units. At m = 4 they are 148 ± 58 and 2 ± 10. At m = 2 there remains a [perpendicular covariance](../results/companion_axes.csv) of 850 ± 308. A genuine elongation toward a companion also lies in the cosine term. The test tells us about alignment, without identifying its physical cause.

### A circular-superposition stress test

For each neighbor out to 5 R500 we model the counts by a four-component circular Gaussian mixture plus the empirical X-ray PSF. We scale its flux by the catalog count-rate ratio and angular width by its catalog R500. For y we use the [stack monopole fit](../results/injection_basis.csv) with height scaling proportional to M500 E(z)² and the ACT beam. A unit-integral Gaussian of variance v displaced by d at angle ψ has angular integral against exp(imφ)

    exp[imψ − (r−d)²/(2v)] ive(m, r d/v) / v ,

where ive(m,u) = exp(−u) Iₘ(u) for u ≥ 0. We integrate over radius. The formula reproduces direct quadrature. Valid positive masses, radii and count ratios permit models for 1,635 of 1,930 pairs, including 157 of 222 interior pairs on accepted hosts. The model ignores masks, non-sphericity and unlisted neighbors. Catalog fragmentation can double count a physical system. The proxy pressure amplitudes and X-ray templates share information with the original measurements. This exercise assesses degeneracy with projected structure.

With no amplitude tuning, the [predicted template cross-moments](../results/radial_covariance.csv) in the table units are 169 and 29 for m = 3 and 4. Subtracting templates from **both** images gives residuals 57 ± 53 and 16 ± 14. The residual incorporates both measured-template cross-terms. The corresponding [D confidence set](../results/radial_ratio.csv) includes every real α. Ignoring the denominator uncertainty would yield a misleading 0.826 ± 0.092.

For a sensitivity check we separately regress X and Y onto the angular templates by real least squares on four of five geographical folds. A 1° buffer excludes training targets close to test fields. We repeat the amplitude fits in 19,999 geographic block bootstrap resamples, keeping the global radial mixture, positions and masks fixed. The [residual m = 3 and 4 products](../results/projection_bootstrap.csv) are 53 [−34, 164] and 16 [−5, 48]. Orders 1 and 2 remain positive. The nominal crowded-minus-isolated α difference before subtraction is −0.263 [−0.677, 0.130] with catalog weights. With the conditional photon normalization it is −0.332 [−0.669, −0.093]. This contrast is sensitive to the normalization and to individual sky regions.

## Retaining the pair-aligned quadrupole while canceling round companions

[Protocol H](../research/null_filter_plan.md) introduces a compact scalar-map filter. Work on [aperture multipoles](https://academic.oup.com/mnras/article/286/3/696/985441), [pair nulling in weak lensing](https://academic.oup.com/mnras/article/457/3/2391/2588926), [radial halo subtraction in SZ stacks](https://arxiv.org/abs/1709.05024) and [circular mean transforms](https://www.sciencedirect.com/science/article/pii/S0022123696900907) provides context. We investigate an explicit three-harmonic family applied to exposure-corrected X-ray counts and Compton-y. We have not established priority.

Use Cartesian coordinates (x,y) in units of aperture radius, so the target is at the origin and the companion at (δ,0). Let ρ and φ be the polar coordinates. A rotation about the companion has generator L = (x−δ)∂y − y∂x. Integrate a field against the kernel K = Lf where f is compactly supported and sufficiently smooth. Because the generator has zero divergence the integral against a circular companion vanishes by parts. Equivalently the integral of K on *each circle* centered on the companion is zero. For m ≥ 1 and p ≥ 2 choose

    f = 2i (x+iy)^(m+1) (1−ρ²)^p / [(m+1)δ]    for ρ < 1, zero elsewhere.

The explicit kernel has harmonics m, m+1 and m+2. It therefore also cancels a circular host. No derivative of the observed field is needed. At m = 2, p = 5 the spin-2 term is 2ρ²(1−ρ²)⁴(1−8ρ²/3) exp(2iφ). A host with a pure quadrupole has identical response to this term and to the full filter, including elongation along the line joining the pair. Higher-order host structure changes that relation. Circular shift-invariant beams preserve the null on the plane.

![Three versions of the compact kernel, measured leakage and real data](../figures/angular_filter.png)

Top panels show the real component at δ = 0.65 using a common diverging scale, red positive, blue negative. Bottom left compares RMS residuals for synthetic circular components, center displacements in R500 units and a distorted neighbor. The bottom right uses the 157 single-neighbor fields with geographic standard errors.

**Limits from simulations.** The [analytic Gaussian tests](../results/null_analytic.csv) yield absolute residuals below 3 × 10⁻¹⁷ for unit integrated brightness. White-noise variance in the complex filter relative to its spin-2 term is R = 2 + 81/(140δ²). The median theoretical cost is 3.62 in this sample. Actual masks and pixelation break the continuum identity. [Injection through the 157 actual geometries](../results/null_sim.csv) leaves 6.6% of the reference RMS for a centered round neighbor with dispersion 0.20 R500 in X rays and 0.36% in ACT. At dispersion 0.065 R500 these become 13.5% and 0.39%. Shifting the moderate companion by 0.10 R500 gives 24% and 23%. A neighbor with e = 0.20 gives 23% and 22%. For an aligned host with e = 0.01, full and spin-2-only RMS responses agree to about 1%. The additional modes increase the response at e = 0.25 by about 15%.

**On the sky.** With w/R² applied identically to all versions, the [X-ray–pressure dot product](../results/null_sky.csv) in units of 10⁻³ is 0.245 ± 0.191 when aimed at the observed companion, 0.355 ± 0.102 for the spin-2 term, 1.467 ± 0.376 averaging over directions at the observed separation, and 3.740 ± 0.902 aiming at the opposite point. Each average over directions uses 32 angles in the same fields. The opposite control intentionally enhances a round-companion signal. The paired change relative to the angular average is −1.222 ± 0.371. It is −1.246 ± 0.375 for DR6.02 and −1.252 ± 0.391 after its CIB removal. Relative to the simpler quadrupole term the difference is −0.110 ± 0.185. The strong directional dependence indicates coherent mixing of harmonics. The data do not resolve the residual after cancellation or establish a gain in precision over the simpler term.

The [translated controls](../results/photon_controls.csv) show small X-ray–y products in both banks. Subtracting the distant bank gives a paired H change of −1.187 ± 0.378 in the same units. One tSZ-nulled temperature dipole control has nominal sign p = 0.0018. Across 88 correlated control tests its Holm p is 0.1584. It did not recur in the [additional position sets](../results/temperature_control.csv). Control positions over the same sky need not be statistically independent.

## From individual clusters to pairs

The [companion study of pair apertures](bridges.md) develops a spherical method that suppresses nuisance structure around two endpoints simultaneously. The catalogs, sky and hypotheses overlap across parts of this program. In particular, the method was developed in response to the center and superposition problems above.
