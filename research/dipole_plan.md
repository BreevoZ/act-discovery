# Protocol B · Separating apparent pressure asymmetry from centering

**Frozen after development data only**. All choices below were made on 723 development clusters (95 geographic cells) and X-ray metadata. The remaining 1,086 clusters (122 cells) have not contributed any SZ statistics at this point. Their ring coefficients have been computed in the same batch and left unused. Pooled A results are still unseen. The holdout uses the same instruments, so cannot remove instrument-wide systematics.

## Rationale and estimand

A raw m=1 signal toward the extended side of the X-ray model in development is sensitive to the center. Switching to the eSASS detection position increases the inner signal from 0.42 to 0.91 in 10⁻⁶ y for the (0, 0.6) window. Consider pressure structure measured in the same units of the X-ray R500 at every radius. Use the real part of the dipole projected along p_H, the X-ray direction. A small displacement δ of a circular profile away from the adopted center generates a dipole −δ dC0/dr. Remove this nuisance separately in each cluster by comparing the dipole to the radial *response* at two scales. For v = r sin²[π(r−a)/(b−a)] in (a,b) and zero elsewhere, let

- D = ∫v C₁ dr / ∫v dr,
- U = ∫v′ C₀ dr / ∫v dr,
- V = ∫(v′/2 − v/r) C₂ dr / ∫v dr.

These are linear filters. Discretize v′ by the edge differences of the weight inside each radial bin. The scalar statistic S = Uᵢ Dₒ − Uₒ Dᵢ cancels a small common shift of a round profile through first order, even for a mixture of profiles and offsets. No per-cluster division is needed. In a linear superposition with inversion-invariant background covariance, the expectation of a noise-only U×D term is zero (even times odd). This does not remove correlated point sources or a sky gradient aligned with the X-ray template. Positive S for positive slopes U indicates more apparent shift at large radius.

Extension for an arbitrary centrally symmetric image, including an ellipse: integrating the translation derivative by parts gives D = Uδ + Vδ* to first order. Treat U and V as a real symmetric 2×2 response matrix A. The tensor statistic T = det(Aᵢ) Dₒ − Aₒ adj(Aᵢ) Dᵢ also cancels the ellipticity contribution. T is cubic and can contain noise contractions even if the noise is stationary. Use as a diagnostic. Test nonlinear offsets, beam convolution and correlated real backgrounds with injections before interpreting any residual as intrinsic. Neither statistic is insensitive to large shifts. Sources, subclusters and projection can also create asymmetry.

## Choice and single follow-up test

Development tried the four window pairs in src/actx/dipole.py, the H and M1 templates and their average, count, equal, X-ray mass, H and size weights/subsets. Positive signals of order 2–3 standard errors were seen across window pairs for S, including the CIB-cleaned product. That is exploratory. Select the 0–0.5 and 0.5–1.3 R500 windows (consistent response in S and T, less noise than very wide windows). Use the standard y product and X-ray MBProj2D position. Freeze one held-out two-sided sign randomization of Re[S p_H*], 199,999 draws with seed 2031, using the same geographic cells. Weight by the count term of protocol A times H / max[1, M500 E²(z)/(3×10¹⁴ M☉)], where E² = 0.3(1+z)³ + 0.7. The X-ray amplitude H emphasizes strong asymmetries and the mass factor limits leverage. No θ or H threshold. Require a positive sign to support the development hypothesis. Include B with the four A p-values in an additional five-test Holm check. Report its quadrature, unweighted and alternative centers, CIB, T (mass factor squared), extreme-object influence, alternate blockings and noise sensitivity. A shift ratio using ΣwS / ΣwUᵢUₒ is an effective response scale only. Check denominator noise from blank skies.

All other follow-ups are exploratory unless specified and frozen using independent data. A possible residual cannot on its own identify gas motion. Prefer a null result to an unidentified physical explanation.
