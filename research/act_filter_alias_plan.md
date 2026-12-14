# Z119 · Predicting a response oscillation from the sampled normal equations

14 December 2026 after [the phase experiment](../reports/act_filter_band.md) through aec7164. The measured row-position SD in a controlled triple-filter 4,000 model greatly exceeds its mean, and a tapered edge left most of the SD. Test whether sampling the products in the fit can explain the variation, even with a smooth source profile. [Digitized modes](https://academic.oup.com/mnras/article/354/1/199/962819), [shapelets](https://academic.oup.com/mnras/article/338/1/35/1096986) and [undersampling](https://arxiv.org/abs/2010.04164) are established subjects. Focus here on the calculation for the derivative-constrained filters and the separation of the two terms.

## Prediction from the continuous aperture

Keep the [phase coefficients](act_filter_phase_plan.md) and uniform row grid. At native row and column spacings h and h cos δ on a plane, normalize each area weight by multiplying by h². Write H for the six basis functions including the constant, G for their Gram matrix on the 3.45′ disk and b for their cross-products with the truncated Gaussian. With fixed amplitude coefficients v including zero for the constant, the predicted output is $v^\top G^{-1} b$.

Compute Fourier integrals of each product with $J_0(kr)$ for k of zero and $2\pi/h$. With uniform column phase, the first row cosine coefficient of a sampled product is twice the integral at the latter wavenumber by Poisson summation. This exact identity for the products does not directly give the coefficient of their nonlinear solution. First linearize around the continuous means. Compare the resulting signed cosine coefficient
$$
2v^\top G_0^{-1}(b_1-G_1G_0^{-1}b_0)
$$
to the direct 32-phase numerical result, separately north and south. Give the Gram and RHS terms, remaining correction and higher harmonics. Test hard, 0.5′ and 1′ tapers. The main question is whether this expansion predicts the signed hard-edge amplitude at 4,000 to 10% in both areas, with no fitting of amplitudes. Keep failed approximations. Compare also to the native y and T results at 17,000 and the single CIB case at 11,000.

Independently check the unbounded Gaussian-product transform with Laguerre polynomials. Separate the Gaussian submatrix, constant term and truncation corrections. Test the prediction at smaller and larger row steps at fixed physical beam and aperture and on the actual held-out site layouts, using only geometry. Probe edge sensitivity and any coherent pixel phase that covaries with projected spacing. Preserve the distinction between tests of a deterministic injected response and empirical residuals in ACT maps. No new inputs or center measurements. Follow [storage safeguards](storage.md).
