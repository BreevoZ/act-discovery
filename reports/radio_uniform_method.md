# Uniform-area radio selection and count response

[Southern prediction](radio_uniform.md) · [Count model](radio_count.md) · 14 December 2026

## Uniform integrations and sky sampling

The [sampler](../src/actx/radio_uniform_data.py) generates two scrambled Sobol nets with 2²² points each per area, separately uniform over right ascension and sine of declination. The [protocol](../research/radio_uniform_plan.md) fixes seeds 837104–837107 and declination bounds. South extends from −63° to −35.5°, north from −34.5° to +23°, upper limits excluded. No optical data enter the uniform calculation. Use |b| > 20° and the [Z60 geometric and mask requirements](radio_veto_method.md). The [flow table](../results/radio_uniform_flow.csv) includes coordinate hashes. Only bit masks are stored for individual points. Regenerate coordinates deterministically before [aperture measurement](../src/actx/radio_uniform_geometry.py).

Using longitude spacing s and a cap of angular radius r, a longitude offset satisfies

    |Δlongitude| ≤ 2 arcsin[sin(r/2) / cos(|latitude| + r)]

in this latitude range by the spherical haversine identity. Pad the longitude and latitude limits by half a pixel before rounding up. Test each candidate by the exact haversine inequality, weight by cos(pixel latitude), use periodic longitude and require both neighboring mask rows clear. Keep both area means per aperture in each group. Y products are in 10⁻⁶ and tSZ-deprojected temperature in μK in the CSV files. Multiply by 1,000 to obtain 10⁻⁹ and nK.

Use validated [HEASARC tables](../research/radio_inputs.md) and [ACT data](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html). At 1.2′, 2.1′ and 2.4′, count entries at distance ≤ R and in (R,√2 R]. [Batch summaries](../src/actx/radio_uniform_sums.py) keep counts, field sums and count products. At 2.1′ include queries displaced by 12′ west and east and different minimum integrated flux densities. Use the local catalog frequency. No extra detection or shape filter in the primary definitions. For the strip covered by both surveys, keep a four-state table for each veto region (neither, SUMSS only, NVSS only, both). Each veto test uses all components of each respective table. A veto in either catalog leaves only the first state. A veto requiring both leaves the first three states.

Stratify at 6° [sky blocks](../src/actx/measure.py), with separate subgroups in the south for Dec ≤ −50°, −50° < Dec < −39.5°, and −39.5° ≤ Dec < −35.5°. Drop groups with fewer than 200 eligible points in either scramble. This excludes 9 positions in one southern stratum and 4,152 positions in 20 northern strata. See [support by cell](../results/radio_uniform_support.csv) and [veto survival counts before restriction](../results/radio_uniform_counts.csv). For each retained group pool the two sets of counts and sums. Divide by the number of survivors within that group separately per selection. Use the pre-veto number of eligible sites across both scrambles for fixed averaging weights. Use those same weights for comparing scramble-specific conditional means. [Raw pooled changes](../results/radio_uniform_raw.csv) on all sites before stratum cuts are a separate diagnostic.

## Count response on a measured field

The [Z64 protocol](../research/radio_count_plan.md) relates a particular selection effect to conventional count–field covariance. It has parallels with [point–field statistics of Banerjee and Abel](https://arxiv.org/abs/2210.05140) that probe higher-order correlations. A different example of correlated masks affecting CMB observables is [Fabbian et al.](https://arxiv.org/abs/2011.08841). For the selection test let W = (1 − t)ᴺ, with W = 1 at N = 0. This weights by the exact probability the position survives an independently thinned catalog. The ratio of population expectations is appropriate for a random position and a random thinning together. The average of ratios using a finite common catalog realization can differ.

Write μ = E[F] and define aₖ = E[choose(N,k)], bₖ = E[choose(N,k)(F − μ)]. The fraction

    Δ(t) = E[W(F − μ)] / E[W]

has numerator coefficients (−1)ᵏ bₖ and denominator coefficients (−1)ᵏ aₖ. Dividing the polynomials gives the [implemented recursion](../src/actx/radio_count.py)

    c₁ = −Cov(N,F)
    cₖ = (−1)ᵏ bₖ − sum over 1 ≤ j < k of (−1)ʲ aⱼ cₖ₋ⱼ.

Compare successive partial sums to the actual finite-sample ratio at each t. For a Poisson count of mean λ, W reweights its distribution to Poisson with mean (1 − t)λ after normalization. If E[F | N] = α + βN, then Δ(t) = −βλt and the first-order prediction is exact. For other count distributions with the same conditional form, Δ(1) = −βλ with β = Cov(N,F)/Var(N). For a compound Poisson check, let each host yield exactly two components and F equal a constant plus the number of hosts. The response for host mean ν is ν[(1 − t)² − 1]. The quadratic term survives. The derivation concerns additive conditional means. It does not require specifying a beam shape.

At full strength let p₀ = P(N = 0) and H indicate N > 0. Then

    Δ(1) − c₁ = (1 − p₀)c₁ / p₀ + Cov(N − H,F) / p₀
              = E[(1[N = 0] / p₀ − 1 + N − λ)(F − μ)].

The first line decomposes the error into the normalization change and the excess count beyond one. The second permits an [additive partition by sightline](../src/actx/radio_count_partition.py). When partitioning on a subset keep μ, λ and p₀ global, recomputed at every deletion. Different choices of centering can move individual contributions. In the adjusted table the singleton model uses −λ times the difference of means at N = 1 and 0. The two-extra and many-extra terms record the unconditional excess field above that extrapolation at N = 2 and N ≥ 3. Their sum has the opposite sign to the measured-minus-singleton error. For comparisons specific to N = 2 the distribution table uses the number of such sites in a stratum as weight.

## Uncertainty and validation

Use paired block deletions, with standard error √(B − 1) times the population standard deviation across B deletions. For the [uniform changes](../src/actx/radio_uniform.py) and uniform count model, sum all stratum contributions within a cell before calculating deletion errors. For galaxy targets in [Z64b](../research/radio_count_targets_plan.md) measure whole-population means at each resample and calculate complex-step influence scores on the ratios. Inside 10′ of ACT group by the cluster cell, outside by anchor position. Check local estimates separately on cells with at least 200 anchors, positive count variance and both zero and one counts. [Tests on galaxy samples](../tests/test_radio_count_targets.py) compare all deletions to direct sums.

Use 19,999 multinomial block resamples with replacement. Apply two-sided sign tests on regional numerators or, in the pooled case, on centered block influences against the observed statistic. Use the [fixed seeds](../src/actx/registration_stats.py), add one to hits and trials over 99,999 draws, then apply Holm within each planned family. There are three Z63 southern tests, four Z64 linear and four dispersion-adjusted tests, and four pooled Z64b tests. Other checks are exploratory. Larger groupings assign cells by center and keep all original within-cell definitions. Sign symmetry and approximate independence of spatial contributions are assumptions. Shared foregrounds, correlated noise, duplicate components and survey systematics can matter. The random positions are not independent sky realizations. Block summaries are retained for [Z63](../results/radio_uniform_block.csv), [Z64](../results/radio_count_block.csv) and [Z64b](../results/radio_count_peak_block.csv).

The [independent audit](../src/actx/radio_uniform_audit.py) checks 3,032 inclusion decisions and 1,312 detailed positions from all four scrambles. Compare WCSLIB, direct spherical pixel enumeration, shifted catalog searches by declination and explicit event sums. Maximum discrepancies across all [grouped check values](../results/radio_uniform_audit.csv) are below 4 × 10⁻¹² in table units. A first full reconstruction stopped on the string versus zero-dimensional NumPy array representation of the coordinate digest. Commit 22c9b23 matches the existing serializer. All four membership and 26 batch arrays then matched by exact value and joint digest without altering the cached values. [Geometry and moments](../tests/test_radio_uniform.py), [stratum and weighting tests](../tests/test_radio_uniform_stats.py) and [analytic and exact count tests](../tests/test_radio_count.py) include arbitrary thinning subsets of three radio sources with overlapping apertures. All 28 table and figure hashes agreed after replay. The suite passed 1,153 tests.

Start from the [verified readers](../research/storage.md), the existing local public inputs, [Z60 arrays](radio_veto_method.md) and [Z62b controls](radio_rotation_method.md). The final command independently rebuilds and compares the uniform summaries in memory.

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh \
  radio_uniform_data radio_uniform_sums radio_uniform radio_uniform_audit \
  radio_uniform_figures radio_count radio_count_targets radio_count_partition radio_count_figures
python -I -S -B scripts/guarded.py --reserve-mib 96 -- bash scripts/reproduce.sh radio_uniform_rebuild
```
