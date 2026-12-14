# Z36 · Can a retained-only calculation recover a profile prediction?

**Follow-up motivated by Z35 · Before evaluating the correction on any mask.** [Artificial thinning](../reports/member_thinning.md) changes two parts of a catalog-based three-point prediction in opposite directions. A method correcting only for attenuation of the training coefficients could exacerbate this effect.

## Hypothesis and estimator

Start with the same observed ACT footprint, real positions and randoms as in [Z35](member_thinning_plan.md). Define the observed-catalog analysis as the target. Additional independent inclusion is under complete experimental control. Hold fixed exactly the same global density scaling, redshift and angular cuts, masks, distances, eligible areas and randoms throughout. Scale the retained real positions by $1/p$ per appearance and leave the measured microwave fields alone. Recompute the signed optical center of the random-mean term on the retained sample.

Let hats denote quantities computed on the retained sample with these weights. The usual prediction through remote pixel regression uses $\widehat K_g(\widehat G^{(g)})^{-1}\widehat b^{(g)}$ per test patch. Define $\widehat D$ as the sum of plane-residualized Gram terms of individual retained galaxies, including their squared inverse weights. Define $\widehat E=\widehat A+\widehat B$ to be the repeated anchor and neighbor parts of the test projection, including all random-mean terms, with both appearances of the same real galaxy inverse weighted. Consider

$$
G^\star=\widehat G-(1-p)\widehat D,\qquad
K^\star=\widehat K-(1-p)\widehat E,\qquad b^\star=\widehat b .
$$

The claim is exact unbiasedness of these **moments**, conditional on the original observations, in expectation over additional independent sampling. Each distinct real identity should attract only one inverse inclusion factor in a product. The fitted prediction involves an inverse and can retain finite-sample bias. Even the corrected Gram need not be positive definite in a realization. Test this explicitly. Do not silently regularize or discard failures.

## Falsification design

* Derive the expected moments and use exhaustive independent inclusion on small examples, including a non-uniform design, a configuration with no losses and a correlated design with specified marginals. Require the independent correction to reproduce the target for each moment. Include the inverse and a failure case. Document exactly what depends on independence and what additional inclusion probabilities would be needed with correlated selection.
* On 16 previously generated pairs of complementary half-samples use actual ACT masks and training geography. Compare uncorrected, training-only, projection-only and both corrections. Analyze the 60′ and 3.7′ unit-count templates. These supports are selected because the uncorrected response changed sign between them. Include both primary y fields, other fields and additive synthetic skies. Apply no tuning to match the full-catalog transfer. Use independent complementary pairs as Monte Carlo units, recording the two realizations separately. Include a comparison of the noisiest effects and actual single-half root mean squared error including bias.
* Compute primary biases of the doubly adjusted refitted prediction for the two y fields at both supports. Give paired four-comparison intervals and a comparison with the uncorrected result. Show the Monte Carlo uncertainty of the mean difference and of single-half performance. Also quote the relative bias with a material scale of 1% of the full-catalog prediction, declaring equivalence only with the entire simultaneous confidence interval inside that margin. An inconclusive result is allowed.
* For efficient calculation both members of a pair can be generated using common signs and algebraic cancellation. Verify equality to explicit calculations using only surviving identities on small charts. Test masked pixel integrals, operator sums, repeated identity overlaps and baseline scores independently. Use no excluded identities in any quantity that is needed to **apply** the estimator, apart from the external metadata held fixed by design.
* Reuse local data and survey summaries. Save only compact area products. Apply all [disk safeguards](storage.md). No independent Bernoulli assumption is warranted for actual DESI incompleteness. A successful result here would establish a reference experiment and a validation method. Calibration for a parent sample remains a separate problem.

## An additional precision check for the bias

Use a zero-mean subtraction to isolate nonlinear effects in each of the four comparisons. Let $(G,K,b)$ now mean the design expectations for that specific method, $u=G^{-1}b$ and $\delta G,\delta K,\delta b$ the departures in one realization. The first-order term
$$
L=\delta K\,u+K G^{-1}(\delta b-\delta G\,u)
$$
has exactly zero expectation when the sampling model is correct. Subtract it from the measured departure and separately track the two remaining terms
$$
\delta K\,(\widehat u-u) - K G^{-1}\delta G\,(\widehat u-u).
$$
This is an identity when the realized system is invertible. It allows a more precise numerical check of the mean bias, using known census information solely for validation. The zero-mean argument holds over the entire design, including singular masks. It need not hold conditional on a successful fit. A nonzero probability of an empty sample exists even here. If any fit fails, retain its status and do not give an unconditional interval based on successful fits alone. Inference even with 32 successful realizations cannot rule out rare ill-conditioned masks or large tails. The direct mask-based intervals above remain primary. Give a second set for the four control-adjusted biases with the same margin and multiplicity. A positive test on the latter alone is insufficient for the primary claim.
