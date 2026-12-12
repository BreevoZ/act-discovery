# W4d · What survives finite clustering?

Following W4c. The W4a model is a derivative at independent permutations on fixed angular and radial samples. This does not imply that correlated unconditioned redshift surveys have unit response. Check the mean shift, error inflation, and ability to separate two finite-amplitude models on simple three-dimensional mock catalogs. This exercise tests the statistic. It does not approximate the full galaxy and instrument pipelines at precision required for a cosmological fit.

## Model

Use Poisson sampling of a lognormal intensity on a finite periodic lattice. This family has extensive prior work, e.g. [Agrawal et al.](https://arxiv.org/abs/1706.09195). In this experiment generate the Gaussian covariance directly in *redshift coordinates*. No dynamical velocities or evolution are simulated. Compare isotropic and anisotropic covariance with a known input. For unit-variance independent Gaussian cells and FFT modes k, multiply their Fourier coefficients by
$$
W=(b+v f\mu_k^2)D(z)\sqrt{P(k,1)/d^3}\exp[-(k\sigma)^2/4].
$$
Use [W4a](redshift_space_plan.md) spectrum and growth, v=0 and 1, fixed $d=4\,h^{-1}$ Mpc, $\sigma=5\,h^{-1}$ Mpc and 128×128×320 cells. Set the zero mode to zero. Let $G$ be the inverse transform. The intensity factor is $\exp(G-C(0)/2)$ with the exact discrete covariance $C=\mathrm{IFFT}(|W|^2)$. The distinct-point correlation of this process is $\exp C-1$, even for separate points in the same voxel. Pairing the v=0 and v=1 experiments with the same Gaussian phases and the common Poisson component of the two intensities reduces comparison noise. Randomize positions uniformly inside each voxel.

Take a central slab ≈6° square and the line-of-sight depth of each survey interval using the distance and $d\chi/d\ln(1+z)$ at a representative redshift. Map Cartesian offsets to differences in RA, Dec and log(1+z) at those constant conversion factors, use the actual spherical pair code for the resulting coordinates. Allow wrap of the input covariance and retain it in the benchmark. Simulate 1,024 independent paired slabs per configuration.
- Lower red, 0.40–0.80, center 0.60, b=2, 4,600 expected points.
- Discovery red, 0.80–1.10, center 0.95, b=2, 3,600 expected points.
- Upper emission-line, 1.10–1.60, center 1.35, b=1.2, 5,350 expected points.

## Exact lattice response

Use W4b unit weights and cuts. Define the fixed benchmark from 32 independent uniform point patterns in each slab. On each pattern compute the actual angular graph weights H summed by the absolute transverse integer voxel offsets (i,j), including weights in the >120′ tail. Sum the radial graph weights L by absolute axial voxel offset k. Contract **all combinations** $\sum_{ijk}H_{ij} L_k\,(\exp C_{ijk}-1)$ on the exact lattice. Also compute the strictly linear response replacing the last factor by $C_{ijk}$. There is no midpoint quadrature here and local sensitivities at fixed margins are finite-sample quantities. Under a weak Gaussian intensity perturbation the two-edge interaction also follows from expanding the Poisson likelihood to first order in the covariance. Extra one-object terms from finite boundaries or the expected number of objects have zero covariance with the doubly centered statistic under uniform label assignment.

Use the mean uniform assignment covariance V and the difference d of the mean finite-correlation predictions to form a frozen vector $h=V^{-1}d/(d^\top V^{-1}d)$ on the four W4b angular contrasts. The benchmark scalar $h^\top(y-u)$ should average near 0 and 1 with u from the v=0 model. Measure both endpoints, their paired difference, the individual contrasts and the ratio of observed variance to the uniform-assignment one. Retain the mocks even for discrepancies. A match supports only these controls. They exclude survey-specific z selection, finite-volume calibration with a mask, nonlinear velocity mapping, halo exclusion, lensing, tracer evolution and observational selection.

