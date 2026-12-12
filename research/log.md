# Research record

Times in UTC. Commits give the ordering of choices and results. No claims of formal preregistration or an exhaustive priority search.

## 2026-12-12 15:03–15:05 · survey and setup

The initial repository had just the title. Ubuntu 24.04 WSL2 has 24 visible CPU cores, 23.47 GiB RAM, 774 GiB free on the workspace volume. GPU execution was verified outside the default sandbox before the study. Start with single-threaded numerical libraries for catalog work. Use memory maps and batched operations for sky maps. Keep virtual environment, caches and data here. Budget 50 decimal GB of public data, with 49 GB enforced in the downloader to allow headroom.

I considered the DR6 CMB maps, SZ catalog, DR6 + Planck Compton-y field and asteroid light curves. First direction is a multi-tracer cluster experiment. Compare independent X-ray, optical and thermal SZ localizations. The two gas tracers have different density and temperature weighting. Disturbed objects give leverage, but raw offsets share positional noise and can have selection-driven alignments. Test with externally selected objects and map-level contrasts as well as ACT-selected detections. Assess available coordinates, orientations and quality metrics before specifying tests. Do not assume a catalog location is a physical potential center.

Starting references are the [ACT catalog data model](https://lambda.gsfc.nasa.gov/product/act/actadv_dr6_szcluster_catalog_info.html), [Coulton et al. maps](https://lambda.gsfc.nasa.gov/product/act/actadv_dr6_compton_maps_info.html) and [eRASS1 catalog release](https://erosita.mpe.mpg.de/dr1/AllSkySurveyData_dr1/Catalogues_dr1/). ACT optical coordinates have missing values and heterogeneous sources. eRASS1 morphology selection effects are discussed by [Sanders et al. II](https://arxiv.org/abs/2601.00636).

## 15:09–15:11 · environment change

The first acquisition and column inspection used a project-local bootstrap venv. On request paused the downloader at byte 1,547,698,176 of the y map and switched to a dedicated local Conda environment named act-research. Reused the installed CPython 3.12 wheel files with matching Python 3.12.10, verified all pinned requirements offline and checked imports. Retired the bootstrap environment. Existing PyTorch is built for other Python minor versions. No duplicate CUDA or PyTorch installation. All subsequent research runs use the new Conda prefix.

## 15:12–15:18 · angle calibration and change of weights

Commit 9c681d4 froze the initial protocol before extracting SZ signals. The primary sample has 1,809 clusters over 217 sky blocks. 723 are in development blocks and 1,086 in reserved blocks. The external calibration used 75 eROSITA sky tiles, 96 clusters, band 024, raw 0.2–2.3 keV WCS-projected images. Pre-observation amendment to the angular weighting and signs is documented in research/protocol.md. The full eROSITA morphology sample can independently check the orientation selection issue. The observed behavior does not by itself establish a software bug.

## 15:19–15:27 · A and B results

The 723 development objects showed m=1 and m=2 alignment, no evidence for higher orders, and a marked center dependence. Small-shift response derivation, window exploration and developer sample are in src/actx/dipole.py and research/dipole_plan.md. Commit a38124c froze protocol B and its implementation before the held-out evaluation. Seven tests passed, including a rotated noncircular Gaussian. Held-out and pooled A both reproduce the two low orders. Held-out scalar B has p=0.015245, tensor p=0.16150. Retain both. Pooled B includes development and must not be presented as an independent detection. The angle selection result also reproduced outside the 1,809-object analysis sample. See reports/findings.md.

## 15:28–15:41 · pressure validation and new data

Control apertures and radial maps are committed in 1793004. Changing the center (XFIT → eSASS) doubles A1 but has little effect on B. The low harmonics survive phase scrambling, different sky grids and influence trimming. B is weaker, changes with trimming and has unadjusted block p ranging from 0.007 to 0.059. The first-order response derivation extends to a Gaussian-beam ellipticity response. A shifted mixture of concentric Gaussian profiles resembling the mean stack produces a raw dipole and almost no scalar residual for 0.02 R500 shifts. Large offsets do not cancel. See results/injections.csv. These are tests of the estimator, not simulations of the universe.

Obtained Wen & Han (2024) Table 2 directly from the journal after CDS returned an unavailable page. No data release scripts executed. The first attempt at the updated y4 download was interrupted at 1,528,823,808 bytes, and retained its entire budget reservation. This conservatively overcounts by 254,475,072 bytes when resuming. The DR6.02 footprint and earlier wide mask have identical SHA-256 despite distinct timestamps. Keep both receipts. New development includes direct X-ray photon statistics. To limit bandwidth, request only the leading gzip byte ranges containing the necessary image rows of 648 public HEASARC eRASS1 sky tiles in band 024 (0.2–2.3 keV), plus their exposure maps. Record prefix hashes, not hashes of unobserved bytes. Verify the primary images directly from memory, never execute archive contents.

## 15:46–15:49 · surrounding groups and pressure

Protocol C (1e3ee42) gave 90,642 projected pairs at 2–5 R500, including 2,799 near in redshift with 2,660 distinct WH24 groups. The first run stopped during the spectroscopic quality check because FITS flags carried space padding. Stripping the padding fixed the selection. Of four new tests only the m=2 optical result survives Holm. The count-weighted excess of cos(2φ) along the X-ray axis is 0.1224 ± 0.0252 per host, with a corresponding count excess of 0.872 ± 0.050. Both spectroscopic and disjoint-neighbor restrictions retain the effect. Foreground and background control coefficients are small. The foreground/background count imbalance is substantial. A simple uniform redshift-density subtraction is approximate. Outer y has marginal m=1 (nominal p=0.04334) and no significant m=2. Include the nonzero m=2 quadrature when discussing this. This is follow-up on shared fields.

Resumed an interrupted tSZ-deprojected T map. Both initial reservations remain counted for y4 and tsznull in proportion to the amounts still outstanding at interruption. Total overcharge on these two files is 1,624,635,008 bytes. No implication for the science data.

## 15:50–15:59 · photon design, negative controls and offset counterexamples

Protocol D was fixed in bdf1f85 before direct photon–microwave comparison. The first 323 cached native cutouts gave 284 accepted geometric operators, 25 excluded by noise variance and 14 by area. No correlations were evaluated on this partial sample. The 930,203 eRASS1 MAIN rows yielded 903,521 zero-extent sources. New ACT release and CIB measurements, tSZ-nulled T in µK and paired center comparisons appear in da2d805. Repeated GPU verification using the actual current Conda environment is in runtime.md.

A flexible ensemble of shifted, inversion-symmetric profiles can reproduce all the pooled odd and even summary statistics within their marginal errors (see reports/findings.md). This invalidates any identification of gas physics from S alone. The simulated amplitude and width distributions are deliberately adversarial. They have not been checked against the joint population of individual detections. Explore an odd Fourier phase combination that cancels arbitrary shifts in the large-aperture limit and assess real-window bias before turning back to the data.

## 16:00–16:04 · finite-aperture skewness

Evaluated closure transforms only on simulated images and translated controls. Polar Bessel transforms agree with direct integration. A single host's control intersecting ACT-CL J0658.5−5556 accounts for 99.37% of the estimated k=3 cubic variance under the B tensor weights. A frequency and stabilized weight for target evaluation are fixed in closure_plan.md. Retain both weighted and unstabilized results. No use of a background object as an independent confirmation.

## 16:04–16:09 · closure result and a failed control

Protocol E design and simulation calibration committed in 2e6539f. Result J=1.015 ± 0.332 in units of the model response, nominal p=0.00077. The Bullet Cluster accounts for 23% of the total. Uniform weighting produces a substantial *quadrature* signal. The original reference skies also have a small positive control signal (0.023 ± 0.009). Therefore obtained fresh controls at larger offsets (150–225 arcmin, 32 each). Their positive mean of 0.049 ± 0.024 becomes 0.006 ± 0.009 when rejecting those near ACT objects with fixed S/N ≥15. These are checks selected after the result. Heterogeneous rigid-offset simulations again mimic the signals if large offsets are allowed. The estimator is useful as a stress test, and a finite field does not eliminate centering as an explanation.

## 16:10–16:21 · X-ray response, mocks and optical test

The local point-source stack quantifies significant PSF wings. See the amendment to photon_plan.md, committed in 9d0b332 before any D target correlation. A 400,000-realization study of smooth Poisson sources found strong attenuation from identical-photon pairs and substantially smaller changes from reusing photons in a centroid. The source centroid and selection are idealizations. Protocol F frozen in 65adbb9 before the WH24 host–pressure measurements shows a tentative quadrupole, null dipole and sensitivity to CIB removal. A and C are related to F but do not constitute independent samples.

## 16:22–16:32 · direct cross-moments

G specified in a0a6e76. All 648 X-ray count and exposure prefixes are verified, 1,388 inputs in all counting the other catalog and map files. 39.820 GB distinct, 41.444 GB charged including retained reservations (8410b99). D admits 1,584 of 1,809 targets. Gaussian α=0.6202 ± 0.1125, empirical α=0.6029 ± 0.1119. Averages from 128 random two-way photon splits yield a ratio of 0.6195. However 22/25 largest influence cases are crowded and one accounts for 31.6% of the denominator. All mass, selection, aperture and PSF variants must be shown as sensitivity work. The direct G excesses are also dominated by overlaps. Investigate with the projections specified in research/projection_plan.md. A few extraction jobs returned termination status 143 with no memory pressure, notably the alternate detection-center run. Retain completed products and resume using verified object IDs.

## 16:33–16:39 · circular companion test

Completed the alternate-center G extraction from verified batches and recorded paired size and companion-axis tests (e02b003). A change in aperture from h=1 to 1.6 lowers α by 0.319 on the same 1,431 objects, but the change on isolated apertures is unresolved. For 157 apertures with exactly one other eRASS1 detection inside h=1.3, the m=3,4 product is predominantly aligned with the companion. The orthogonal components are compatible with zero.

The angular integral for a circular shifted Gaussian agrees with direct two-dimensional quadrature to 1e−11 absolute precision in tests. Tested a fiducial circular-superposition model of neighbors out to 5 R500. Valid radii and masses for 1,635 of 1,930 pairs and 157 of 222 interior pairs in accepted fields. The others have unavailable catalog masses. The 45 accepted fields with only unmodeled interior neighbors have small signed shares of m=3,4. Unadjusted predicted m=3,4 covariance of 0.000169 and 0.000029 is comparable with 0.000166 and 0.000035 observed. Subtracting modeled images from both measurements gives 0.000057 ± 0.000053 and 0.000016 ± 0.000014. The estimated relative response in D is 0.826 but the Fieller interval spans the real line. See radial_covariance.csv and radial_ratio.csv. Widths and gains enter as sensitivity tests. Fitted gains hold out geographic blocks and a 1° buffer for each prediction. Initial conditional errors do not include calibration uncertainty. X-ray counts, masses and selection come partly from the same photons.

## 16:40–16:44 · a profile-independent test

The influential field at 03h58m is the complex MACS J0358.8−2955 / A3192 system. [Hsu et al. 2012](https://arxiv.org/abs/1209.2492), particularly Appendix A, used deeper observations and spectroscopy to resolve a high-redshift merger with a low-luminosity foreground system. Their estimate for one group component is an upper bound because it includes some emission from the more distant massive cluster. This is a concrete reason for caution in assigning catalog counts to distinct round templates.

Protocol H (b9035cd) uses the angular derivative about a *different* center to combine three spins. Fixed a global minus sign typo in the relation between f and K before testing. The explicit K and proposed measurements are unchanged. The derivative agrees with finite differences, and integrated circular shells and analytic Gaussians vanish at numerical precision. At the actual 157 single-companion positions the median white-noise variance cost relative to the compensated spin-2 term is 3.62. Unit-flux companions of width 0.20 R500 leave RMS proportional leakage of 6.59% in masked X-ray images and 0.36% at ACT resolution including interpolation. Shifting the true center by 0.10 R500 increases this to 24% and 23%. Simulation uses actual masks and geometry with synthetic sources and no target fluxes. Weak host e=0.01 response is preserved to about 1% in RMS. Intend to test explicitly enforcing circular integrals at the mask stage too. Use the planned version first.

## 16:45–16:47 · measured compact nulls

With the prescribed variance cost penalty, the mean aligned y in the compact null on 157 apertures is 0.00814 ± 0.01328. The X–y dot product is (0.245 ± 0.191) × 10⁻³. The control averaged over directions, returned to the pair frame, gives (1.467 ± 0.376) × 10⁻³. The paired change (−1.222 ± 0.371) × 10⁻³ persists in CIB-deprojected maps. Compared with the m-only term of the response the change is unresolved at (−0.110 ± 0.185) × 10⁻³. The opposite-direction control amplifies any companion response. Neither a small result nor a small p against that amplified control establishes a new gas component. The fields, the direction of the anisotropy and the concern about circular superposition all derive from G. The output calls the intended orientation 'aimed' to avoid CSV readers treating the word 'null' as missing.

The method has antecedents. [Schneider & Bartelmann](https://academic.oup.com/mnras/article/286/3/696/985441) treat aperture multipoles from gravitational shear. [Clampitt et al.](https://academic.oup.com/mnras/article/457/3/2391/2588926) cancel two spherical halo contributions using combinations of spin-2 shear at rotated positions. [Tanimura et al.](https://arxiv.org/abs/1709.05024) consider the radial halos in stacked Compton-y pairs. Circular mean degeneracies are known in [integral geometry](https://www.sciencedirect.com/science/article/pii/S0022123696900907). The specific contribution under investigation is an explicit compact three-harmonic filter for *scalar* fields around one member, retaining a known response to a pair-aligned distortion. No priority assertion.

## 16:47–16:51 · translated controls

Measured all four direct photon cross-moments, D equations and H products in two translated-sky banks using the same telescope fields as previous B/E controls. For 47,393 valid off-target y apertures in the 150–225 arcmin bank the real control correlations are small. The paired H aimed-minus-random difference is −0.001187 ± 0.000378. The y controls at 50–95 arcmin are also small. However, the far tSZ-nulled T control dipole is 0.01518 ± 0.00608 in the X-normalized temperature moment, sign p=0.0018, with a variant excluding bright ACT objects giving p=0.00275. The 88 control tests in photon_controls.csv are correlated. Holm over them gives at least 0.1584 for the smallest p. The actual object value is 0.03023 ± 0.01946, or 0.01505 ± 0.01779 after subtracting the distant control. No temperature detection.

Before looking at more temperature sky, check the dipole at 50–95 arcmin using the original bank, then 32 new positions at 250–340 and 32 at 400–500 arcmin from the host with seeds 350917 and 884296, respectively. Use the same X-ray vectors and approximate the temperature integrals with validated direct quadrature. Examine sky-block stability, angular dependence and influence. The primary CMB makes nearby tests spatially correlated. This is an exploratory diagnosis on the same sky.

## 16:51–16:53 · temperature check

On the original targets the faster 32 by 64 quadrature has 0.090% RMS difference in T dipoles. The initial displaced dipole does not recur at the specified positions. The real products are 0.00915 ± 0.01021 (local), 0.00794 ± 0.00701 (250–340 arcmin) and −0.00190 ± 0.00440 (400–500 arcmin). Minimum Holm p = 0.9285. These displacements do not supply independent samples of primary CMB fluctuations. See temperature_control.csv.

## 16:53–16:55 · resampling the calibration

Recomputed the two real regression gains per angular order and training fold in 19,999 resamples of geographic blocks. The fitted monopole profile, geometric folds and buffer membership remain fixed. The m=3 and m=4 residuals span zero. The D unit equation spans zero under the original normalization, and stays negative under the post-hoc conditional normalization. Their crowded-minus-isolated contrasts differ in strength. Reported all three method investigations in reports/findings.md.

## 16:55–17:02 · a spherical extension

Began an offline replay of 5f5b7c3 with empty intermediate and results directories, sharing only manifests, verified input files and the named Conda environment. It is running within the workspace. Designed a midpoint statistic to null each radial halo profile, then also both dipoles and quadrupoles independently. The construction in two_centers.md uses the two cosines of angular distances as coordinates, with a potential having the required boundary behavior along the line joining the sources. Continuous spherical-shell tests converge at fourth order in azimuth steps with a cap edge and reach <1e−12 leakage upon explicit integration of only the in-cap arcs. Synthetic broad signals are also suppressed at high cancellation orders. Need explicit transfer functions.

An initial WH24 spectroscopic midpoint mask scan terminated with status 143, with zero cgroup OOM events. A prefix-sum test for each CAR row is much faster. A high-latitude synthetic test initially failed because some rows evaluated together exceeded a pole. Restricted to the angular cap latitude and verified against direct spherical distances. The new code agrees with the previous exhaustive scan on all 9,000 comparisons across three real masks. 222,757 candidate unordered pairs after wide-mask and geometric cuts. Of these 66,866 satisfy |Δv|<1,500 km/s in the log-redshift convention. No pressure measured on these apertures yet.

## 17:02–17:06 · two-center simulation checks

For p=3 and H equal to full separation a narrow finite Gaussian bridge (intrinsic width 0.1 d) at d=16 arcmin has response 0.126 of its intrinsic peak after 1.6 arcmin smoothing. A round central blob of the same size has response 0.085. Finite pixel leakage in the tested broad endpoint quadrupole is <10⁻⁶ at that separation and <2.1×10⁻⁵ at d=8 arcmin. The two ACT releases place their declination pixel centers a quarter arcminute apart as specified in their FITS headers. Always use the individual WCS. The first replay was terminated in pair_sky and resumed from the pairs stage.
