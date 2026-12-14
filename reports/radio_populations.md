# Radio selection at red and emission-line galaxies on the same ACT sky

14 December 2026 · Z129 · [Initial design](../research/radio_populations_plan.md) 25f126b · [Two-sample addition](../research/radio_populations_overlap_plan.md) e5e4c89 · [Population sums](../src/actx/radio_populations_sums.py) 9557fae · [Inference](../src/actx/radio_populations.py) c0085b4

**At 126″, the predicted difference of two radio-induced shifts in ACT y is +8.27. The measured difference is +3.95.** A model fitted to the radio neighbourhoods of DESI survey randoms overpredicts how much more the shift at luminous red galaxies (LRGs) exceeds the shift at emission-line galaxies (ELGs). The two regions return nearly equal errors, −4.32 and −4.30. Limiting both galaxy samples to the same redshift interval leaves an inconclusive comparison. All y estimates below use units of $10^{-9}$.

![Measured and predicted paired response, simultaneous prediction errors, comparison of regions and the price of requiring empty optical annuli](../figures/radio_populations.png)

[Vector figure](../figures/radio_populations.pdf) · [Plotting code](../src/actx/radio_populations_figures.py) 97ba889. In a and c, bars show 1.96 spatial deletion errors with complete refits. Panels b and d use simultaneous 95% block bootstrap intervals over all nine outcomes. The matched-z row in b repeats the LRG minus ELG difference in the redshift overlap. The scale in d is much wider.

## What changes between the samples?

Use the two caps of the [DESI DR1 clustering catalogues](https://data.desi.lbl.gov/public/dr1/survey/catalogs/dr1/LSS/iron/LSScats/v1.5/). Select positive catalogue weights, then count each position equally within a stratum.

* **A** is the [previous LRG sample](radio_marks.md) with $0.45\le z<1.05$ and at least one observed LRG from the 2,138,627-entry parent at $4'\le \theta <7'$ regardless of redshift. Use all these galaxies, including intermediate velocity separations.
* **I** contains the LRGs with an empty annulus. Only 7,010 of the [1,184,599 eligible LRGs](companion_mask_method.md) satisfy this condition before checking the ACT source and inpaint masks. This designation does not demonstrate physical isolation.
* **E** uses the ELG_LOPnotqso sample with $0.8<z<1.6$. No neighbour requirement. The 2,432,072 rows have distinct target identifiers within this selection. **R** uses the [LRG survey random positions](radio_veto_method.md), without an annulus requirement.

Keep $-34.5^\circ\le\delta<23^\circ$ and Galactic latitude $|b|>20^\circ$. Require full 16′ footprint caps and clear 3.7′ source and inpaint caps at native pixel centres. Exclude positions within 10′ of a catalogued ACT cluster. This leaves 968,295 A, 5,946 I and 1,266,818 E before restricting to the original 394 sky and depth groups. The depth split is NTILE below three versus three or more. There are 238 original 6° sky cells. The [audit](../results/radio_populations_audit.csv) gives the flow, with A starting at the previous clear sample and I starting after the footprint cut.

For each design retain strata with at least 20 positions of every required galaxy type and positive counts beyond 144″ from the nearest NVSS entry. The weight of a stratum is the harmonic mean of its pre-radio counts. Reuse it after every cut. The [first design](../research/radio_populations_plan.md) requires all three galaxy types. The [second](../research/radio_populations_overlap_plan.md), specified after checking the size of I but before measuring E or I, compares A with E. Its redshift variant also matches on five bins of width 0.05 within $0.8<z<1.05$. R retains its original selection in every comparison.

|Design|Sky cells|Strata|LRG A|LRG I|ELG E|R positions|
|---|---:|---:|---:|---:|---:|---:|
|A, I and E|120|120|377,905|5,342|340,485|3,144,862|
|A and E|236|392|968,105|—|1,266,645|6,411,503|
|A and E, matched z|210|1,597|389,838|—|428,561|6,368,134|

[Complete support](../results/radio_populations_support.csv). For the full ranges the inverse concentration of cell masses is 131.35. Matched z uses 345 sky and depth groups with 1,597 contributing sub-bins. Each reference position enters its group mean once.

## Transfer test

For type T, let $D_T$ be the shift of the area-weighted compensated 2.1′ stack (disc minus adjacent ring of equal area) when excluding positions at or within 126″ of any [NVSS entry](https://heasarc.gsfc.nasa.gov/W3Browse/radio-catalog/nvss.html). Within each stratum calculate the retained mean less the initial mean. Average these shifts over the fixed masses. R uses the total target mass in its sky and depth group. The quoted individual outcome is $X_T=D_T-D_R$.

Fit the [80-class profile](radio_marks.md) of y as a function of nearest radio distance, flux density and multiplicity at randoms on the opposite region. Retain the original 394 training groups whether or not they have target support. Each prediction uses the changed mixture of classes at the actual test positions. A difference of errors has the identity

$$
(X_A-\widehat X_A)-(X_E-\widehat X_E)
=(D_A-D_E)-(\widehat D_A-\widehat D_E).
$$

Consequently no test-region reference shift can directly explain this contrast. The fitted microwave profiles still use training randoms. A failure of that profile to transfer between populations can contribute to the result.

|Design|Sample|Measured|Predicted|Error ± SE|Family 95% interval|All nine 95%|
|---|---|---:|---:|---:|---:|---:|
|Paired|A|+2.94|+6.68|−3.74 ± 1.05|−6.29 to −1.19|−6.57 to −0.91|
|Paired|E|−1.02|−1.59|+0.58 ± 0.75|−1.24 to +2.39|−1.44 to +2.59|
|Paired|A−E|+3.95|+8.27|−4.32 ± 1.29|−7.43 to −1.20|−7.78 to −0.86|
|Matched z|A−E|+4.60|+7.45|−2.84 ± 1.97|−7.60 to +1.91|−8.13 to +2.44|
|Three|A|+4.88|+5.70|−0.82 ± 1.89|−5.48 to +3.83|−5.91 to +4.26|
|Three|I|+2.02|+3.11|−1.10 ± 14.15|−35.94 to +33.74|−39.12 to +36.93|
|Three|E|−0.37|−1.88|+1.50 ± 1.81|−2.95 to +5.96|−3.36 to +6.36|
|Three|A−I|+2.86|+2.59|+0.27 ± 14.54|−35.51 to +36.06|−38.78 to +39.33|
|Three|A−E|+5.25|+7.58|−2.33 ± 2.25|−7.86 to +3.21|−8.37 to +3.71|

[Simultaneous tests](../results/radio_populations_test.csv) · [Covariance](../results/radio_populations_cov.csv). Use 19,999 joint bootstrap draws with replacement from the 108 and 130 original cells separately, including those used only for training. Each draw refits both profiles. The 95th percentiles of the maximum absolute centred displacement divided by the bootstrap standard deviation are 2.418 (four outcomes), 2.462 (five) and 2.687 (union). The paired A−E upper limit for the union stays negative across six coarser grid choices, between −1.67 and −0.67. For unshifted 18° blocks three draws lacked target support for at least one region and design and were excluded jointly. All other grids retain every draw. These intervals assume spatial blocks capture the relevant covariance. They do not adjust for the sequence of earlier ACT investigations.

## Stress tests and limits

* The [regional estimates](../results/radio_populations_main.csv) of the full-range difference of errors are −4.32 ± 1.67 in middle RA and −4.30 ± 2.22 in outer RA using deletion errors. Every 6° deletion gives a pooled contrast between −4.61 and −4.03. The regional estimates share the sky through the fitted parameters.
* Redshift matching changes the estimate by +1.47 ± 1.53 using the shared bootstrap covariance. Restricting the range without matching in 0.05-wide bins gives −2.95 ± 1.91 (deletion error). Adding I back to A at full range changes the original contrast by −0.021 ± 0.072. The three-sample support is too restricted to resolve a difference between A and I. Redshift, halo environment and selection changes cannot be identified separately.
* At 60″ the A−E error is −2.43 ± 0.77. For the [aperture effect](radio_central.md) the first 10″ and remaining steps have errors +1.77 ± 0.80 and −2.91 ± 1.32 with total −1.15 ± 1.55. At 126″, CIB projection gives −2.83 ± 1.34 and adding both spectral derivatives gives −3.75 ± 1.46. The tSZ-deprojected temperature product gives +20.28 ± 11.76 nK. These are descriptive deletion errors on correlated fields with different responses.

### Shared positions and direct recomputation

The [optical audit](../results/radio_populations_audit.csv) found 366 E sites within 0.001″ of any parent LRG, 368 within 1″ and 8,682 within 10″. The [follow-up](../research/radio_populations_coincident_plan.md) dc9fd61 removed those E sites at the two larger radii. A [second implementation](../src/actx/radio_populations_coincident.py) 92d3aaf compares the two galaxy shifts directly, using observed sums and counts times predicted profiles. It recovers both unrestricted estimates, their standard errors and the extremes of the deletion distributions to within $10^{-8}$ in report units. It reuses the grouped measurements. This tests the shift calculation on the same sky.

|Design|Removed within|E removed on original support|Error with new masses|Change ± paired deletion error|Error with old masses|
|---|---:|---:|---:|---:|---:|
|Full ranges|1″|368|−4.342|−0.027 ± 0.015|−4.342|
|Full ranges|10″|8,681|−4.297|+0.018 ± 0.048|−4.298|
|Matched z|1″|356|−2.919|−0.076 ± 0.049|−2.921|
|Matched z|10″|3,422|−3.012|−0.169 ± 0.108|−3.028|

[Results](../results/radio_populations_coincident.csv). The last recomputed design loses one stratum with 19 E remaining, which stays in the fixed-mass version. Close angular overlaps account for little of the measured discrepancy. Correlations between more widely separated targets and common microwave or radio systematics can remain.

### Limits on interpretation

The [construction of DESI random catalogues](https://arxiv.org/abs/2405.16593) depends on the target sample. R supplies only a common LRG reference. The E comparison remains susceptible to [ELG spectroscopic](https://arxiv.org/abs/2405.16657) and [imaging systematics](https://arxiv.org/abs/2411.12024), as well as [fibre assignment](https://arxiv.org/abs/2411.12025). Using the same sky and NTILE classes cannot ensure matching at arcminute scales. In particular, 19.829% of A and 16.869% of E are within 126″ of a radio entry. The different mixtures can weight unrelated modelling errors differently. The contrast tests a prediction for these observed samples. It does not isolate a causal response to galaxy type, distinguish radio emission from gas pressure or identify the redshift of an NVSS source.

## Reproduction

Follow [the host disk checks](../research/storage.md) in the existing Conda environment. Starting with [Z128](radio_marks.md#reproduction), run the named stages with 320 MiB reserved.

```bash
python -I -S -B scripts/guarded.py --reserve-mib 320 -- bash scripts/reproduce.sh \
    radio_populations_sums radio_populations radio_populations_coincident radio_populations_figures
python -I -S -B scripts/guarded.py --reserve-mib 320 -- python -m actx.radio_populations_sums --rebuild
```

The first independent mask check attempted to enumerate cap pixels beyond the map boundary for some E sites. The production selector already rejected these. The revised audit separately asserts that out-of-range caps fail and directly checks the native pixels for the interior. The earlier A and I files were regenerated in memory and checked for exact agreement before refreshing their signatures. A mixed-type reference table row in the initial direct comparison required explicit numeric conversion. The A summaries recover older sums within $2.2\times10^{-11}$ in stored units. The direct per-position pixel checks differ by at most $2.3\times10^{-13}$. Table units are $10^{-6}$ for y and µK for temperature. Multiply by 1,000 for the values here. The [unit tests](../tests/test_radio_populations.py) cover support, direct object means and refitting. Additional [grouping](../tests/test_radio_populations_sums.py) and [coincidence](../tests/test_radio_populations_coincident.py) tests cover edge cases and held-out training.

All eight CSV and figure products replayed with identical SHA-256 digests. Recomputing the three summaries from their source selections and microwave inputs reproduced every saved array exactly. The offline suite at 97ba889 passed 1,667 tests.
