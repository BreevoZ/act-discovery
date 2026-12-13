# Z25 · Does the stronger Compton signal at large proxy magnitude require distinct neighbors?

After the common-curve result in Z24. Changing $|q|$ from zero to 1.5 at DESI LRG positions gives +38.1 ± 8.8 in $10^{-9}y$ on the 1.5′ standard Compton aperture and −106 ± 30 nK in B. Those data inspired this question. This study is exploratory. We know the Z1 signed associations and many other outcomes from the same maps.

## Motivation and alternatives

A larger number of neighbors raises both the amplitude of shot fluctuations in the signed statistic and the likelihood of a rich environment. That could mimic a relation between pressure and coherent flows. A thermal signal could also reflect pressure in nearby halos, their projected neighbors, correlated dust and radio sources, or leakage of blackbody signal in a Compton map. The velocity-like score q has no physical calibration. We ask how the even measurement depends on the *identities* of the tracer contributions in this filter.

Relevant literature includes [ACT and DESI LRG pressure profiles](https://arxiv.org/abs/2502.08850), [kinematic stacks](https://arxiv.org/abs/2503.19870), [nonlinear velocity effects](https://arxiv.org/abs/2607.23339) and [galaxy–galaxy–temperature skew spectra](https://arxiv.org/abs/2611.03580). The latter already studies the same-galaxy term in a projected quadratic galaxy map. [Pair stacks](https://arxiv.org/abs/1709.10378) probe a different geometry. Here we use spectroscopic signed differences, measure sky at a third center, and propagate the survey projections through the distinction between repeated and distinct tracer labels. The statistic can mix several correlation orders, including lower-order contributions. No priority claim, velocity variance estimate, Poisson halo model or independence of splits is assumed.

## Exact optical decomposition

Retain the original Z1 primary LRG proxy q. In each 6° area reconstruct the skew-symmetric W whose row sums give its raw values, including the two graph-projection potentials, angular and radial exclusions and the 12, 24 and 48 $h^{-1}$ Mpc kernels. Let M project off the original radial, position and class controls and σ be the original RMS after projection. Keep W, M and σ fixed and let $U=MW/\sigma$. Verify $U\mathbf 1=q$ against the old proxy in identifier order for every galaxy. Projection can create a diagonal $a_i=U_{ii}$ even though $W_{ii}=0$. Split the square exactly as follows.

$$
D_i=\sum_{j\ne i} U_{ij}^2,\quad
X_i=(q_i-a_i)^2-D_i,\quad
P_i=2q_i a_i-a_i^2,\qquad
q_i^2=D_i+X_i+P_i .
$$

D uses a single tracer label twice. X sums products of two distinct labels with both different from the center. P is the remaining explicit center-label contribution. Holding the entire observed optical design fixed, split labels by independent fair coins into A and B. Twice the sum in A times twice the sum in B, with the center excluded, has expectation X. Check by enumeration, simulated splits and direct matrix evaluation. Check numerical projection against independent dense and tiled formulas. Re-estimating the graph, potentials, masks or normalization after a split would define a different estimand. Since those features are estimated from these same galaxies, the label identity is conditional. D can contain real environmental signal. X is not generally an unbiased measurement of a continuous velocity square.

Preserve the unprojected diagonal power and the local uncorrected versions of the kernel before either graph projection. For the latter record signed and absolute neighbor sums and sum of squares, so local direction and local crowding can be compared. Use one area matrix at a time per worker and retain only optical vectors and diagnostics. Preserve full precision on disk. Check survey rank, exact score and label identities, sky alignment, block leverage and memory. Lock definitions before looking at new temperature and Compton correlations.

## Galaxy-centered measurements

Start with all original LRGs. Include the single zero q with zero sign in its own class. Use independent nuisance columns per 6° area, spanning the Z1 radial bins, sky position and survey class, means by sign within 0.1 redshift by class, and a linear q term. Residualize $q^2,D,X,P$ with the same operator. For each sky field estimate the slope against $q^2$ and the additive D, X and P contributions to its numerator divided by the *same* total residual squared norm of $q^2$. The decomposition is of a measured covariance. Large loadings can arise through correlations between optical variables. Estimate joint coefficients of D and X to ask what remains at fixed value of the other. Do not fit the tiny P as a separate nuisance unless identifiable.

Use the standard y map and CIB-deprojected y map at 1.5′ and 2.1′. The two coefficients times two radii times two maps form one family of eight two-sided tests with Holm. We expect a positive D coefficient if environment matters. A positive or negative X coefficient is interesting, but either can reflect tracer correlations or redshift distortions. Retain regional influences including denominator scatter, report nominal 6° regional t, sign and larger-group sensitivities, errors for paired differences, and fitted support. All changes are in micro-y or μK per unit of the specified score, with equivalent standard-deviation scales where helpful. Provide the same diagnostic estimates across all five aperture radii and B, T, B minus T, y and constrained Compton maps. Report any non-identifiability, high leverage and failed checks.

Refit on strict centers, exclude $|q|\ge3$, change radial controls, and add the direct absolute kernel mass and its square as local environmental controls. Check influence of both tails and survey weights. Transfer locked analyses to ELG and CMASS with the original kernels and report limits even if underpowered. Follow strong findings with displaced sky checks, redshift and mass or tracer comparisons, sensitivity to foreground mixing, overlap and survey selection. Predetermine further families separately. No new science transfers, intentional contamination of reserve samples or edits to previous products.
