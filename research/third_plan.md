# Protocol J · Three-point structure in the optical catalog and the microwave field

A follow-up on the spectroscopic sample in protocol I. We know the pair pressure contrasts, third-object strip counts and occupancy tests. We have not yet evaluated the spherical filters on individual optical third positions or fitted a joint pressure model for those objects. Treat this as a test of a competing explanation. It cannot independently replicate I.

## J1 · The point field

Let δ₁ and δ₂ represent the overdensities of endpoint tracers in narrow redshift cells, and g a third overdensity or a mean-centered scalar tracer. With uniform selection and isotropy, the expectation of g conditional on the two points is

    [⟨δ₁ g⟩ + ⟨δ₂ g⟩ + ⟨δ₁ δ₂ g⟩] / [1 + ⟨δ₁ δ₂⟩] .

The first two terms of the numerator are radial on the sky about one endpoint or the other, even with a line-of-sight integration window fixed by the endpoint redshifts. The spherical filters cancel both separately. This leaves a weighted projection of the mixed three-point moment. A masked, depth-dependent, incomplete or deblended catalog can violate these assumptions. A cut on a third object after conditioning on a pair can introduce extra anisotropy. The result cannot be interpreted as an absolute real-space three-point function.

Evaluate the p=1 and 3 full-separation kernels on unit-weight WH24 positions other than the two endpoints. Report the sum of K per pair, K(0)=1, equivalent to an angularly weighted excess number of third objects per pair. Primary comparison uses only spectroscopic third objects within 1,500 apparent km/s of either endpoint (minimum absolute log-redshift distance). Use the same pair weights, geometry, redshift groups and uncertainty prescription as I, Holm across these two. Consider all nearby WH24 entries, distant projected objects, mass proxies, a common window around the pair redshift, no shared endpoints, larger separations and rotations of axes. Do not pretend a point-limited catalog has the same transfer function as a pressure map.

## J2 · How much can recorded halos contribute?

Fit typical beam-convolved circular pressure profiles to the observed map at WH24 locations in disjoint parts of the footprint. Use a joint model with all optical entries rather than counting the same correlated flux repeatedly in individual stacks. Use only angular positions, catalog masses, sizes and redshifts as predictors. Use the CIB-deprojected DR6.02 y as reference. Include the standard map, residuals and a tSZ-nulled temperature as sensitivity tests. Model radial shape by circular Gaussian components in each mass and redshift bin, with area-preserving convolution by a 1.6 arcmin FWHM beam. Fit amplitudes in angular sky tiles, marginalizing a local constant, and aggregate their Gram matrices for training with geographic exclusion. Allow distinct populations or vary basis as needed. Keep the fitted sky amplitudes out of the target region's training, and avoid masking sky intensity by observed value.

Apply the two-center contrasts to the summed model sky using the same pixel and pair geometry. In principle no predicted endpoint flux survives except through discretization. Compare total versus predicted angular products, group contributions, and the paired residual. Where possible propagate training uncertainty through geographic resampling. Because mass proxies, completeness, offsets, gas structure and environment all vary, this is a *catalog prediction*, with no guarantee that a difference is diffuse WHIM. The joint fit could absorb correlated diffuse signal. No asserted identification of missing baryons. Hold separately selected photometric endpoints for subsequent study.
