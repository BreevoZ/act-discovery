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
