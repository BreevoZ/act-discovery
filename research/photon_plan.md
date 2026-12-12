# Protocol D · Cross-tracer ellipticity without a fitted orientation

Fixed after A–C and the y-only shear experiments, before measuring any photon–y correlations. This is an adaptive methods project on shared objects. A is evidence that the X-ray position angle predicts the quadrupole. D asks whether, under a more restrictive model, a *common* ellipticity accounts for both images. The ratio below has an operational definition even if that model fails. No claim that the samples are new replications.

## Target

At fixed center and R500 use a smooth compact aperture, r in R500 units, h=1.3, q(r)=(r/h)²[1−(r/h)²]⁴ inside h and zero outside. For a brightness F blurred by a circular Gaussian of standard deviation s, use the linear spin-2 moment and a shear response of its monopole

    X = ∫ d²r F 2 q exp(2iφ)
    RX = ∫ d²r F [2q + r q' − s²(3q'/r + q'')].

A uniform background cancels in both integrals. To first order in an area-preserving distortion of a circular profile before blurring, E[X] = e RX with e = (a−b)/(a+b) exp(2iθ). For a non-elliptical object this is simply a linear moment with a radial calibration. Make Y and RY in exactly the same manner from ACT using radial bin integration and the beam model in ellipticity.py. A common constant multiplying X and RX sets the effective weight. Use photon counts times (catalog EXP)/(local exposure times catalog CTS500) and integrate the ACT field in units of scaled area. No noisy per-object shape ratios.

For fixed linear photon kernels x and u and counts n, use X=∑ n x, RX=∑ n u. Define A=|X|²−∑ n |x|² and B=RX X*−∑ n u x*. These remove identical-photon pairs, including multiple counts per pixel. Fit the projected response ratio

    α = ∑ w Re(Y B) / ∑ w RY A.

The denominator estimates a response-weighted X-ray second moment. The numerator measures the component of the pressure quadrupole along the X-ray quadrupole. Under the weak-ellipticity model, fixed weights, independent instrumental noise, and common profiles *within* each tracer's distorted isophotes, this is a regression of e_y on e_X without attenuation from a noisy direction. Equality of intrinsic ellipses predicts unity even for different radial profiles. α below one could arise from a rounder pressure field, a twist, X-ray subclumps, or instrumental and catalog effects. No per-cluster division or assumption that negative noise-subtracted terms are unphysical. Report the denominator and its stability. Compare with the biased estimate that keeps same-photon terms. For a null-denominator problem use test inversion, including unbounded confidence sets.

## Implementation and evaluation

- Use protocol A hosts at XFIT, v3 y, eRASS1 band 024 images and effective exposure. Use the protocol A count weights for the primary comparison. Treat [30 arcsec HEW](https://erosita.mpe.mpg.de/dr1/eROSITA_technical/flight_calibration.html) as the width of a circular Gaussian with the same encircled half energy for this first test. Model limitations include extended wings, detector gradients, finite pixels, unresolved sources, and the actual ACT transfer function.
- Exclude pixels with exposure under half catalog EXP. Mask eRASS1 MAIN entries of zero extent to 45 arcsec, increasing by (counts/40)^(1/4) above 40 band counts, capped at 120 arcsec. Use a minimum-variance correction to the pixel kernels to reproduce known radial and angular basis moments on incomplete annuli. Use 8 equal radial intervals with continuous monopole terms through degree 2, harmonics m≤2 through degree 1 and constant m=3,4 coefficients per interval. Reject objects with <50% observed area in any annulus, singular local basis, or over twice the complete-aperture noise variance in either of the two filters, computed from geometry at constant exposure. Verify numerically and by injection. Check complete apertures, mask changes, and alternative centers.
- Use approximately 6° blocks with bootstrap and sandwich errors as before. Two nominal tests, α=0 and α=1, using two-sided random signs on block sums of the estimating equations, 199,999 draws and Holm for these two. State assumptions, particularly that an ensemble mean null does not ensure sign symmetry. Inspect quadrature, leave-one-block-out ratios, tails, map alternatives, PSF width, photon splitting and redshift/size trends. Assess uncorrelated sky positions, stratified permutations or rotations. Compare X, Y and the catalog phase. Higher angular harmonics, other windows or other tracers are exploratory.
- XFIT, masks, sample selection, counts and scale come in part from the same X-ray photons, invalidating exact unconditional Poisson arguments. Contrast fixed vs estimated centers in simulations and inspect optically centered subsets. Test mocks with radially varying shapes, noise, realistic PSFs, and substructure before attributing a deviation from unity to different gas physics. Reusing the same photons in count-based selection warrants specific tests even if no deviation is seen.
