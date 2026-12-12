# Z3 · Conditional response bounds and a sky test

After Z2c. The three related maps are almost coplanar in bands near multipoles 3000–9000 and the velocity-weighted moments can be reconciled with blackbody leakage into Y. Z2c could also be accidental if the three maps are close in variance but respond differently to a particular input field. Test the scope of the method. This is a new use of familiar constrained minimum variance algebra suggested by the residuals. No priority established. See [Remazeilles et al.](https://academic.oup.com/mnras/article/410/4/2481/1007333) and the [ACT NILC method](https://arxiv.org/html/2307.01258).


## Z3a · What can covariance alone imply?

Let V be the measured covariance of a set of maps within a band, positive definite. Suppose the maps have response vector c to a **defined** injected signal in this band. The minimum variance among linear combinations of these maps preserving that response is $1/(c^\top V^{-1}c)$. Hence product i with response 1 has a variance ratio $R_i=V_{ii}c^\top V^{-1}c$ relative to the best combination in this span. This is **computable for every candidate** response vector. We do not need the full frequency covariance. In particular, different map weighting conventions, spatially varying depths and overlapping needlet bands still lead to this diagnostic on released maps. Responses must refer to a common experiment, e.g. mean response to an injected fixed-profile signal, with the caveat that good variance performance for one experiment need not imply good performance for another.

Consider known indices K and unknown index j. For a bound $R_i\le r$ the allowed interval has center, minimum required variance ratio and squared radius
$$
c_{j,0}=V_{jK} V_{KK}^{-1} c_K,\qquad
R_0=V_{ii}c_K^\top V_{KK}^{-1}c_K,\qquad
h_j^2=(r-R_0)(V_{jj}-V_{jK}V_{KK}^{-1}V_{Kj})/V_{ii}.
$$
Complete the square to verify. If $r<R_0$ no response satisfies the assumed efficiency. These are exact feasibility sets, **not sampling confidence intervals**. With latent additional maps, the ratio to the best available combination can only rise. The constraint is an explicit model restriction. Unlike the shared-covariance assumptions, it allows departures from optimal weights. If multiple j are unknown one gets a joint ellipsoid. Never claim that a particular r must hold. Instead examine r=1.1, 1.5, 2, 5 and 10, the minimum ratios and the ratios required for zero leakage. Include source-masked calibration and different depth and angle regions. Assess with synthetic data where true responses are known. This extends the three-map check to poorly controlled frequency coverage.

Apply to blackbody c=(1,q,1) and thermal d=(p,1,0) in order (B,Y,T). Errors in the known responses, especially differential T and B calibration and transfer, can bias these conclusions. Include a sweep. Compare to the p, γ fit of Z2b. Test consistency in controlled finite-channel skies including varying scale, depth and noise, independent training vs reuse, changing covariance and deliberately mismatched calibration and rare tracers. Show counterexamples if the assumptions are dropped. Investigate how much of the apparent blackbody signal could be an optimization artifact and which velocity or angular windows are most informative. 

## Z3b · Seeking a separate source of blackbody response

Use the lensing of background CMB temperature by galaxies and groups. See [cleaned gradients](https://arxiv.org/abs/1802.08230), [foreground control for cluster lensing](https://arxiv.org/abs/2305.06326) and [the gradient approximation](https://arxiv.org/abs/1710.10236). A mass deflects the local background and tends to induce a microwave dipole opposite the large-scale gradient. Test an oriented high-frequency projection around the existing spectroscopic samples against large-scale thermal-nulled T. A true remapped primary blackbody gives a negative signal in Y relative to B if the predicted q holds. Avoid overlapping modes. Test thermal and curl controls, sky displacement and signed nulls, source/mask and sample selections, nuisance boundaries and simulation. Allow physically different sources of gradients including kSZ, thermal effects and infrared emission. Specify details before examining galaxy dipoles. This uses the same sky and cannot be interpreted as a statistically independent data set. The investigation concerns a possible way to calibrate map response using physical sky fluctuations, with no assumption that a cluster lensing detection here would be a discovery.


## Z3a extension after map-only feasibility curves

Z3a at 4750 requires R≈553 for q=0 given equal blackbody gains of B and T. This suggests a more physical way to use the constraint. For the **realized** lensed CMB field s in the same modes, define $P=\langle s,s\rangle$, $c_i=\langle M_i,s\rangle/P$. Use exactly the same weighted inner product in every term. The joint Gram matrix must be positive semidefinite. Therefore $V-Pcc^\top\succeq 0$, equivalently $c^\top V^{-1}c\le 1/P$. This is independent of any assumption of ILC optimality. These c are effective **sky projections**. They include chance alignments and leakage and can differ from the response to a fresh injection.

P and the two temperature projections are not known. Use the [P-ACT ΛCDM CMB prediction](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_pspipe_best_fits_info.html), simulate the footprint window and 1.6′ beam, and vary P by reducing it to 80%, 50% and 20%. Examine temperature inputs near (1,1) and the projection necessary to allow q=0. Include a common-gain sweep and the full ±5% and ±20% boxes. Interpret the results conditionally, especially on small scales with dominant noise where even small sky correlations matter. Lensed fluctuations are non-Gaussian and differ across the sky. A Gaussian simulation is a transfer calibration, not an accurate sampling likelihood. Distinguish the sky-projection result, map-efficiency restriction and inferred kSZ response.


## Z3a window stress

The source masks weaken the CMB projection bounds near 3750, with P rising from 0.52 to 0.92 μK². Test prewhitening of all maps as in [Das, Hajian & Spergel](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.79.083008). Use a five-point negative Laplacian on the CAR chart, touching only clear pixels with four clear neighbors. Divide by the known stencil response after taper and Fourier transform on the scales of interest. Compare to no prewhitening using identical patches and masks. Inject a constant and plane wave. In CMB simulations separately measure contribution from input ℓ<2000. Repeat map conditional projections under ±20% temperature error with both methods. Do not use the deconvolution to assign exact unbiased sky power, particularly near zero.


## Z3a finite-channel tests

Use controlled synthetic mixtures to contrast map prediction, projections on a realized signal and response to an injection, including derivative through empirical covariance estimation. Use two overlapping bands and varying spatial noise on independent patches. Vary fixed and re-estimated weights, training-sample size, frequency response errors, additional signal and preferential weighting of sky with a different depth. Calibrate the released-map relation on the other half of patches. Compare with measured response from symmetric injections. Include an extreme but explicit non-identification example. These are toy stress tests, not a simulation of the ACT pipeline. Record deterministic seeds, all scenarios and summary metrics. 

