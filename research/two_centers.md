# Method I · A compact scalar aperture that rejects both halos

Developed at 16:56 UTC, 12 Dec 2026. The derivation arose from H's nonzero masked leakage and strong response to position errors. We have not used these filters on any real ACT pair measurements. The literature already includes [pair-symmetric cancellation of shear](https://academic.oup.com/mnras/article/457/3/2391/2588926), [stacked Compton-y bridges in Planck](https://arxiv.org/abs/1709.05024) and [individual and stacked ACT bridges](https://arxiv.org/abs/2410.14404). The question is whether a compact scalar map contrast can test *arbitrary* angular profiles around two specified centers with successively stronger protection against low-order distortions. Sky sample and statistical choices will be specified separately after analytic tests, simulated injections and counts of available pairs.

## Exact construction on the sphere

Take the two centers a and b a distance 2c apart and define spherical Cartesian components X,Y,Z with the midpoint on the north pole, X toward b, and Y transverse. Their unit vectors are (±sin c, 0, cos c). For a direction n, take

    u = a·n = cos c Z − sin c X        v = b·n = cos c Z + sin c X .

On either side of the pair plane, (u,v) are nonsingular coordinates. Their absolute Jacobian relative to solid angle is |sin(2c) Y|. The two signs of Y correspond to mirror images about the pair axis. At fixed u, cos φ_a around a is an affine function of v, exactly (v−u cos 2c)/(sin 2c √(1−u²)). A cosine mode of order m around a is a degree-m Chebyshev polynomial in this quantity. Its coefficient can have an arbitrary radial dependence, since u is fixed. Sine modes are odd under reflection in the pair plane. Interchange u and v for b.

For each positive integer p, form a scalar kernel proportional to

    |Y| ∂ᵖ_u ∂ᵖ_v F(u,v),          F = |Y|^(4p−1) G(X,Z)

with smooth enough compact support. The signs of Y have the same kernel. The Jacobian cancels against the integration measure. At fixed u all integrals of degree <p in v then vanish by integration by parts p times. Every boundary derivative of F through total order 2p−1 must vanish. At Y=0 the stated power gives exactly that regularity, since Y² is smooth and the exponent on Y² is 2p−1/2. The last derivative may have an integrable inverse square-root singularity. Multiplication by |Y| yields a finite, generally **nonzero** response on the pair axis. This is essential to avoid discarding the bridge itself. The measure-zero poles are understood by continuity for bounded sky models. The same argument holds in u at fixed v.

Consequently the kernel rejects arbitrary monopoles about both centers at p=1. At p=2 it also rejects arbitrary dipoles and therefore the first-order effect of center displacement of a round profile. At p=3 it rejects independent arbitrary radial quadrupoles too, covering first-order ellipticity, the second-order effect of miscentering and radial twists confined to these modes. The odd modes under reflection always vanish. Circular convolution on the sphere preserves each angular order about any fixed center. These claims concern the ideal spherical continuum. Beam variation, anisotropic filtering, pixelation, masks, sharp features, center errors beyond the relevant order, genuine orientation correlations and other structures can all survive real measurements.

## Stable evaluation

Use an angular aperture H with chord h=2 sin(H/2). Put s=2(1−Z)/h², x=X/h, w=(Y/h)²=s−x²−h²s²/4. A cap of radius H is s<1. Up to a constant multiplier, ∂u∂v is ∂²_s−κ∂²_x where κ = h²/(4 tan² c). With G=(1−s)^q inside the cap and zero outside, q≥2p, a kernel with unit central value is

    K = √w (∂²_s − κ ∂²_x)^p [w^(2p−1/2) (1−s)^q] / C_p
    C_p = (2p−1/2)(2p−3/2)···(1/2).

Do the differentiation analytically, expand and evaluate as a polynomial, avoiding inverse powers of w. Derivatives are never applied to the map. At p=1 this reduces to

    K = [(Z² + 4κ(w−x²) − h² w) G + 4w Z G′ + (4/3) w² G″] .

Here the coefficient on h² w follows from 2 ∂²_s w = −h². In the tangent plane set h² to zero in the curvature terms and κ to H²/(4c²). For a fixed H that is a fixed multiple of c, the shape is universal to small curvature corrections. Along the axis, K = [Z²−4κ x²]^p G. For H≤c its support avoids the two nominal centers.

## Falsification targets

Verify finite nonzero axial response and the predicted null on individual circles about either center on the sphere, including wide angles. Verify preservation of positive central bands and localized objects, attenuation of broad features and response to the first allowed endpoint harmonic. Quantify the information cost, beam, pixelization and error sensitivity of increasing p. Compare simulation controls, non-associated sky pairs and real redshift-near pairs. Detectability of a positive cross-axis contrast cannot identify diffuse baryons by itself. Other halos or AGN, asymmetric structure and optical selection are explicit hypotheses.
