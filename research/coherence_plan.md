# Z11 · What does a redshift association add at fixed angular counts?

13 December 2026, 06:30 UTC. After f7a3cd0. The galaxy and map samples have been studied, including Z8 lensing correlations with angular counts. No measurement yet of the statistics below. Preserve the separate two-photometric WH24 pair reserve. No selection on clusters or microwave peaks.

## Scientific target and predecessors

Two lines of sight with the same galaxy count can differ in the number of distinct structures and the way galaxies occupy halos. A third-order galaxy–galaxy–map statistic responds to this difference but can also inherit a first-order dependence on the number of galaxies. A linearly superposed mean signal per galaxy is a useful falsifiable starting point. Ask whether the spectroscopic arrangement of a fixed projected count changes the conditional *mean*, and check predictive gain on a second sky. The matter contrast can be positive if associated galaxies trace larger structures, or negative if several galaxies share one mass concentration. For the pressure proxy, massive hot structures might be favored. Use two-sided tests in either case.

This draws on [counts and weak lensing](https://arxiv.org/abs/1710.05162), [redshift-weighted galaxy–galaxy–galaxy lensing](https://arxiv.org/abs/1909.06190), [pair stacks](https://arxiv.org/abs/1702.08485), [multiplet clustering](https://arxiv.org/abs/2511.15354), [ACT measurements on CMASS](https://arxiv.org/abs/2009.05557) and [DESI LRGs](https://arxiv.org/abs/2502.08850). Projection effects on optical selections are well known, e.g. [Wu et al.](https://arxiv.org/abs/2203.05416). Here use independent field directions, exactly condition the observed central count within each sky cell, additionally project out angular pair structure and one-galaxy properties, and measure two different map responses. No claim of priority for the individual components. We do not select the gap between pairs or isolate a filament.

## Coherence variable

Use the full positive-weight CMASS reference $0.43<z<0.70$ from W1 and Z8. Work without survey weights for defining pairs and central counts. For each Z8 independent grid direction let N be the number in a disk of radius 10 arcmin and P the number of unordered distinct pairs inside that disk satisfying

$$
|\Delta v|=299792.458\,|\ln(1+z_i)-\ln(1+z_j)| < 1500 \ {\rm km\ s^{-1}}.
$$

Use $S=2P/N$, the average number of close-redshift companions per observed spectrum in the aperture. This is a redshift coordinate including velocities. It does not identify membership in the same halo. Use $2\le N$ and no upper cut in the main analysis. Project out a separate intercept for **every** (6° cell, exact N), including sparsely occupied strata. Singleton strata then have zero leverage.

Use the following additive nuisance terms in a common slope across these strata.

- Ordinary and survey-weighted counts in 0–2.5, 2.5–5, 5–7.5, 7.5–10, 10–15, 15–24 and 24–36 arcmin. Omit the ordinary 7.5–10 count which the first three and N determine.
- Inside 10 arcmin, the number of angular pairs per spectrum (twice pair count divided by N) in 0–2.5, 2.5–5 and 5–10 arcmin **pair separation**. This absorbs a linear dependence on the observed compactness, including very close pairs. The remaining pair count is already determined.
- The number of spectra in six equal redshift bins in the disk, omitting the last. Also include the sum of z over the disk. This adjusts for one-point redshift selection without deliberately removing close-redshift association. Full-rank checks after scaling.

For one map K let R be the residual of S against that set and all intercepts. Report

$$
b=\frac{\sum R_i K_i}{\sum R_i^2}.
$$

This is the coefficient per extra close companion in the empirical conditional linear fit. Include the effect per RMS of R, partial correlation, fitted-matrix diagnostics, pre- and post-adjustment comparisons, influence of refitting all terms and exact delete-one-region checks. Controlling for other angular counts deliberately removes some correlated mass. A detected b can reflect differences in galaxy properties, redshift selection, weights, residual angular profiles and surrounding correlated matter. No interpretation as a halo mass, baryon fraction or pure connected bispectrum.

## Outcomes and cross-checks

1. Reuse Z8 grid and masks exactly. Require at least 300 grid positions in the base cell with mean unweighted count within 36 arcmin at least 30. Use ACT MV and Planck PR4 MV beyond ACT on the central sightline with the same 100/200/600/800 cosine edges in multipole as Z8c. Keep controls at displaced positions and the paired contrast. Verify the unconditional centered angular and convergence moments against Z8 including locations later dropped by the N cut.
2. At ACT directions use [DR6.02 ACT+Planck NILC](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) ordinary Compton y, compensated mean inside 10 arcmin minus the adjacent equal-area annulus. Use spherical pixel fractions as Z1. Require the tested wide mask above 0.99 through 15 arcmin plus full inpaint and point-source clearance within 3.7 arcmin for the center. Retain strata with the resulting support. Compare to clearing through 15 arcmin, to the single CIB and triple-deprojected Compton maps, the thermal-deprojected temperature and radii 3 and 6 arcmin with the same selection. The triple map has a different effective bandwidth. A y result alone can include residual CIB, leakage, other microwave foregrounds and source selection. Inspect the two y map differences on identical positions.
3. Three primary two-sided tests of zero b at 6° with Holm over ACT MV, external PR4 MV and ACT y. Secondary null family with Holm over ACT curl and frequency difference, exterior mean field and tSZ-deprojected temperature. Also examine ACT polarization, temperature-only and the other Z8 channels. Regional scores use centered totals and t tails, with number of contributing cells minus one degrees of freedom. Include wider error groupings, exact delete-one checks, and cluster sign checks. This is an adaptive research program. Multiplicity control here is within these families.
4. Diagnostics. Repeat with the fixed intercepts alone, adding just radial counts, and with angular pairs before the redshift terms. Examine S defined with the 0–750, 1500–3000, 6000–7500 and 12000–13500 km/s ranges. The latter are comparison windows and could share real redshift structure. Check the main S excluding pairs closer than 2.5 arcmin, repeat without apertures with N above 12 and on cells with base coverage at least 60. Assess the lensing fit trained on the opposite footprint by incremental held-out mean squared error, using the test-footprint intercepts in both models. No grid calibration from microwave data in the coherence score.
5. Check enumeration against independent spherical geometry, numerical refits and injection recovery. Use synthetic data including a purely additive galaxy model with a substantial naive association. Preserve all failures. Keep only regional matrix sums and small tables. No new public inputs or copies of maps. Use the live [host guard](storage.md).

Follow-up after this calibration can move to a different survey, change to galaxy-centered apertures, constrain further selection and halo proxies, or construct more sensitive estimators for gas. Those measurements would require a new design and their own controls.
