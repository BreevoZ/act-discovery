# Protocol H · Compact angular moments that reject a radial companion

Recorded after G and the circular model, before evaluating this combination. Follow-up on selected fields. Physical goals are to distinguish round superposition from excess shape and to retain the component *along* a pair. In a single spin, projecting onto the sine mode alone also nulls every reflection-symmetric bridge, tidal or merger signature aligned with that pair. Multi-spin cancellation provides a second option without specifying either surface brightness profile.

## Construction

Let the origin be a host and the companion lie on the positive x axis at separation δ in units of aperture radius h. Use ρ=r/h, t=ρ² and polar angle φ in this rotated frame. The generator of rotations about the companion is L = (x−δ)∂y−y∂x = ∂φ−δ∂y. For any circular field about the companion, L acting on that field vanishes. L has zero divergence. The integral of a compactly supported Lf against any such field is zero by integration by parts. Equivalently the integral on each individual circle around that companion is zero. This remains true for a circular shift-invariant beam. The argument does not require fluxes, distances along the line of sight, agreement of the two instruments' radial profiles, or differentiation of the data.

Choose a positive target spin m and p≥2, and take

    f = 2i ρ^(m+1) (1−t)^p exp[i(m+1)φ] / ((m+1)δ)
    K = −L f

inside the unit disk and zero outside. Then

    K = 2 ρ^m (1−t)^(p−1) [
          (1−(1+p/(m+1))t) exp(imφ)
        − ρ (1−t)/δ exp[i(m+1)φ]
        + p t/(m+1) exp[i(m+2)φ] ].

All harmonics of K are positive, so the integral is exactly zero for any circular host as well. For m≥2 the gradient response to a small displacement of the host also vanishes to first order. If the host contains only m and lower modes, K measures precisely its compensated m component. This includes the first-order spin-2 signal of a weakly elliptical host, even along the pair. Any actual higher modes enter too. A nonzero result is not unique to a host distortion. Incorrect centers, nonspherical companions, third sources, anisotropic beams, curvature, pixelation, angular sampling and masks all deserve specific tests.

## Experiments

1. Use p=5, m=2, h=1.3 R500. Show the identity for irregular radial functions, analytic displaced Gaussians spanning sizes and separations, realistic masked pixels and the ACT ring geometry. Test a weak host distortion, center offsets, beam ellipticity and distorted neighbors. Quantify variance and localization relative to K's m-only term (the reference). The 1/δ coefficient trades variance for cancellation. In the planar continuous white field let R=∫|K|² / ∫|K_m-only|². For a two-field product weight by the fixed protocol A count weights times R^−2. Use these same weights on the reference and all controls. Also show unmodified count weights. No inference based on choosing an optimal weight after seeing the result.
2. Measure the signed mean X and y components in the pair frame, covariance of their real components, covariance of their imaginary components, total dot product, and imaginary cross term on the previously defined 157 unique interior companion hosts. Compare the reference, K, K aimed at the opposite position (δ→−δ), and an equally noisy control aimed at a random angle. A round shifted companion gives zero in K, nonzero in general in the other three. Genuine pair-correlated higher moments could also exhibit a difference. Record paired block errors and recalibrate the first-order host response in smooth mocks. Consider masks, release, CIB removal, and excluding additional objects at 1.3–3 R500. No new discovery significance on this sample.
3. If successful, investigate multiple-neighbor rejection or apply to independent pair selections, including chance superpositions and optical companions. Consult the literature before making any novelty statement. Related methods include aperture multipoles, symmetry-based pair subtraction, constrained filtering and differential operators on circular means.
