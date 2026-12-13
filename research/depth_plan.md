# Z7 · Depth dependence as a falsifiable prediction

13 December 2026. The unweighted and weighted means, the within-group effects and several coarse splits are known from Z4–6. Z6 includes simple stacks within separate tile classes. We have not computed comparisons on common sky or removed angular exposure separately from each depth class. This is a follow-up motivated by the Z4–6 anomalies. Its p values describe these particular contrasts. Do not treat it as a blind survey-wide search.

## Motivation

The [DESI DR1 catalog paper](https://arxiv.org/html/2405.16593v2) includes NTILE to allow tests of this kind. A [joint DESI, ACT and Planck analysis, §3.2](https://arxiv.org/html/2505.20656v2) describes the expected efficacy of completeness weights for projected galaxy–lensing spectra. A large change from unit to catalog weights would be compatible with an effective correction.

Suppose a given sky area contains a latent tracer population with mean local convergence K₀. A projected crowding variable X, positively correlated with K, reduces the chance of observing members by a relative factor 1 − aX. To first order after ratio normalization the unit-weight stack shifts by −a Cov(X,K). If C = c(1+bX) within an observing class, the locally renormalized change is approximately b Cov(X,K). With fewer tiles a positive b might be larger and track a. These are testable consequences, assuming comparable populations and comparable sky where depths change. No random assignment of NTILE is implied. Even a complete catalog can have real associations between K and local projected target density.

## Z7a · Common-cell comparisons

Use Z6, including the expanded ACT footprint without temperature source exclusions, and Planck PR4 outside ACT. Work separately in LRG and ELG. Compare A = NTILE 1 and B = NTILE ≥3. In each 6° cell and Galactic cap split galaxies into two broad redshift bins at 0.8 or 1.2 respectively. Minimum 30 sources per arm and bin. Within the cell and cap use LRG randoms with the corresponding tile class and at least 100 positions per arm, pooling their artificial redshifts. Require ≥300 galaxies per 6° cell across the retained bins and arms combined. Weight each eligible pair by n_A n_B / (n_A+n_B), held fixed across comparisons and combined inside cells for uncertainty. This fixes all broad-bin and sky totals across depth and weighting choices. A and B can still occupy different parts of a cell.

For each population and map measure three means separately for A and B and their paired difference A−B.

- M is the exact Z6 within-stratum change in filtered convergence. Keep the original singletons, exact observing strata and Δz = 0.1 groups. Do not subtract a randoms mark in the main test.
- U is the unit-weight stack minus the unit-weight LRG random stack, with a separate random mean at each depth. LRG selection only approximates that of ELG.
- W uses published WEIGHT in each arm for both observed and random catalogs. Omit FKP. W−U is the published adjustment. U+M is a different diagnostic using the local change alone.

For each of ACT MV and exterior Planck MV at L = 100/200/600/800, test M_A−M_B > 0 and U_A−U_B < 0 in both galaxy samples. Use one-sided regional t tests, jointly adjusted with Holm across eight comparisons. Use two-sided tests for W_A−W_B as a separate family of four. A failure to reject for W cannot establish recovery of an unbiased population. Provide intervals and compare W and U jointly. Also test ACT curl and frequency differences with the three contrasts M, U and W × both tracers, 12 two-sided comparisons as a null family. Cross-check the signs with ACT polarization. No independence between these channels assumed.

Report raw galaxy and random results, control means, Planck mean field and longer scales as diagnostics. Check the stability of the main comparisons to changing blocks, maintaining 100 sources per arm and bin, using ≥2 tiles, and restricting to the lower or upper half of the redshift range. Measure the effective number of regions, delete-one ranges, and compare a joint sign randomization for the primary claims using the same sign per 6° cell across regions and fields (65,536 draws, seed 725910). Regional covariance and sign symmetry are approximations. Differences in depth can be coupled to angular targeting, foregrounds, travel of light through matter, or the composition and redshift distribution of the spectroscopic samples. These limits preclude a direct measurement of residual cosmological bias.
