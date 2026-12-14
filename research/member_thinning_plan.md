# Z35 · Random thinning in the actual ACT geometry

**14 December 2026 · Before measuring any new endpoint terms.** The [Z34b calculation](../reports/member_selection.md) shows that independent missing sources can leave a signed three-point residual at identical luminosity per source. Study the *change* under additional random thinning of the observed DESI DR1 LRGs. This question conditions on the current observed sample, eligibility, masks, reference catalogs, distances, photometric calibration and tracer weights. It is distinct from inverting DESI's actual fiber assignment.

## Target and analytic prediction

Keep the [Z31](../reports/pair_field.md) compensated near-minus-far statistic in its broad filter. Use the [Z33](../reports/member_profile_method.md) count profiles, geographic fitting, solid-angle weighting, and original unexplored-data protections. Start with one independent Bernoulli draw per real galaxy of probability p. Use the same inclusion divided by p whenever a galaxy enters as a real anchor, optical neighbor or position in an emission template. Keep both halves of the randoms fixed. Also keep the original eligibility gates, denominator and data-to-random scale fixed. Random-anchor mean subtraction is recomputed for each modeled sky, with the optical center carried through. Never thin the observed microwave sky itself.

Use **the optimum of the average training loss**. Averaging the realized optima answers a different question. Compute the expected held-out statistic and pixel loss at that optimum. Define $r=1/p-1$ and $X_i$ as a single source's matrix on a patch in the unit-count design. The extra contributions may also include the survey-weight columns. Let $G$ and $b$ be the ordinary training Gram and right side after area detrending. By independence across identities,

$$
G_p=G+rD,\qquad D=\sum_i X_i^\mathsf{T}\Pi X_i,\qquad b_p=b ,
$$

where $\Pi$ denotes the solid-angle-weighted plane residualization in the training cell. The prediction uses the refitted coefficient $(G_p^{(g)})^{-1}b^{(g)}$ for each test patch g, with the same 24° gap.

The survey operator is of degree at most two in real positions. The two optical endpoints of a pair are distinct because of the 3′ cut. Consequently the expected observed signed statistic O is unchanged by this thinning. For the model, a template source can be identical to at most one real endpoint at a time. Let $A$ and $B$ denote the complete signed template projections for a repeated real anchor and a repeated real neighbor respectively. Both contractions must include the random-mean subtraction. The expected projected template becomes

$$
K_p=K+r(A+B).
$$

For an independent thinning used only to generate the map templates, the same training loss applies but $K_p=K$. Compare these alternatives. Split the change from thinning into refitting the profile, reusing real anchors and reusing real neighbors at the new fit. At full sampling split the prediction into the two repeated identities and all other terms. Track the mean subtraction separately. Changes in training and in the endpoint projection can oppose each other.

## Tests

* Primary responses are in ordinary y and one-constraint y for the main unit-count model. Compare p = .5 to p = 1. Separately test the neighbor contribution at full sampling. Use a two-sided four-comparison Holm diagnostic on paired 6° regional derivatives including all training, centering and denominator effects. Report larger and offset grids and the error of each change. Also measure the behavior across p = .2, .35, .65, .8 and .9. Report other fields and responses in strict coverage, deep, redshift, matched 5′ ACT-disk samples and weighted models as descriptive checks.
* Inject skies formed from **every observed** galaxy with known, common radial coefficients. Include central-only, extended and multiple-redshift profiles. At p = 1 they must transfer exactly. Quantify departures at p < 1 without any extra pair emission. Include limiting cases with no shared identity and with a perfect census. The exercise conditions on positions currently observed in a clustered survey.
* Integrate on the native pixel grid including holes and masks. Use a sphere-based, independently coded direct sum on small examples. Check raw and mean terms separately, total optical moments against the original forward measurements, signs, off-patch sources, edge and longitude handling, and normalized projections. Compare expectation formulas with exhaustive enumeration on toy skies, explicit randomized thinning of real positions with paired complements, and numerical directional derivatives. Examine the effect of retraining separately on individual thinnings. Distinguish Monte Carlo uncertainties from geographic errors.
* Use restartable spatial summaries with no persistent per-pair list or emitted full-sky maps. Verify [host headroom](storage.md) for each stage. No additional survey transfers, extraction or replication trees. Preserve the existing reserve. A nonzero result at artificial thinning does not determine the incompleteness of the true parent, its mark dependence, the presence of intergalactic gas or a physical pressure per halo.
