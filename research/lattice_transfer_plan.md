# Z48b · What separates the recorded pattern from the external positions?

14 December 2026, after d193e16. The four [external position tests](lattice_external_plan.md) were inconclusive after adjustment. The single-hole 60″ external contrast is +0.0107 for NVSS and −0.0086 for SUMSS, against contrasts of +0.0376 and +0.0313 at the matched centers. Even relative to a product of the assigned phases and the offset phases, the external values are low. This is an exploratory dissection on the same data.

## An exact contrast identity

Use the same on and transported control positions, assigning positive and negative weights respectively. For a single disk and each axis write c for the phase 2π times its translated coordinate divided by three. Write d for the additional phase from the external position. The measured external cosine is cos(c+d). Compare the full expectation with the prediction from multiplying the complex marginal means. The discrepancy (independent prediction less observed) is

    −Cov(cos c, cos d) + Cov(sin c, sin d).

Compute both terms jointly and retain orientation, angular range, geographic and population dependence. The first is even in displacement and tests different spreads. The second is odd in displacement and tests direction. The covariances denote differences of weighted moments, which can be signed because of the background. Compare estimates within 10° declination bins first. Then refine by radio integrated flux <20 versus ≥20 mJy, compactness proxy and combinations, and explore whether the weak migration seen in the position fits accounts for most of the effect. Guard against sparse strata, negative denominators, shared positions and multiplicity of checks. Include controls with true sign and strength known.

## A discrete check

Assign an external position to the nearest half-integer grid position along each axis. In units of native pixels this means the floor of its continuous coordinate. Treat ties caused by the finite catalog precision explicitly. For both positions define A if one or both integer coordinates are 1 modulo 3, else B. The total contrast in the mask labels, with weights −4 and +5, equals that in the external labels plus nine times the excess count that crosses from external A to assigned B less the opposite count. Tabulate the full transfer in 40″ and 60″ apertures and compare to using the actual sky rather than the transported controls.

This identity measures classification disagreement. A nonzero term does not establish that ACT moved true sources. It can also arise from conditioning on detection, noise, image extraction, counterpart errors or morphology. Test frequency dependence in cut flux intervals and retain the distinctions between matched centers, associated positions and all candidates. No data acquisition. Use the [live disk safeguards](storage.md).
