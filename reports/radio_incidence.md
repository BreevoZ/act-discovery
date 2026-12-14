# Fewer NVSS components near observed DESI emission-line galaxies than at local controls

14 December 2026 · Z130 · [Incidence plan](../research/radio_incidence_plan.md) f429ad0 · [Offset plan](../research/radio_incidence_offsets_plan.md) edaaade · [Depth plan](../research/radio_incidence_depth_plan.md) 5de0228

**The probability of finding an NVSS component within 126″ is 16.845% at an observed DESI emission-line galaxy and 17.720% at a paired position 12′ away.** The difference is −0.875 ± 0.054 percentage points. Both endpoints pass the same ACT masks and cluster cuts. The deficit decreases under the catalogue weights and depends strongly on sky coverage. This provides a test of the selection entering a microwave stack before using its map values.

![Local incidence at three types of sightline, effects of matching the endpoint masks and deep versus shallow contrasts on a fixed set of sky cells](../figures/radio_incidence.png)

[PDF](../figures/radio_incidence.pdf) · [Source](../src/actx/radio_incidence_figures.py) 0d3730f. The profiles in a are cumulative probabilities differenced between endpoints. The dashed line is 126″. In b, the displaced endpoint is successively restricted, followed by two changes to the full selection. In c and d the same 156 cells have both coverage classes. Bands or bars in a–c are 1.96 spatial deletion errors. Panel d uses simultaneous 95% block intervals.

## From the microwave test to the radio geometry

The [comparison of two galaxy populations](radio_populations.md) used a forecast based on nearest [NVSS](https://heasarc.gsfc.nasa.gov/W3Browse/radio-catalog/nvss.html) distance, brightness and multiplicity. It gave different errors for the two tracers. Here we count the incidence of a radio entry around these same observed sites. A hit means **at least one** component within angular radius r. One extended object can produce several components. A component near a galaxy may be unrelated in three dimensions.

Keep the 392 common combinations of 6° sky cell and depth class with 968,105 DESI DR1 LRGs (A), 1,266,645 ELGs (E) and 6,411,503 LRG survey randoms (R). Use the [same redshift and optical selections](radio_populations.md#what-changes-between-the-samples), ACT DR6.02 coverage out to 16′, source and inpaint clearance to 3.7′, and a 10′ ACT cluster exclusion. Within each group estimate the fraction of the target type with a hit, then average with the harmonic mean of the initial A and E counts. The randoms serve as a reference measured through the same masks. They describe a different target sample from E.

|Population difference|Radius|Excess ± SE in percentage points|Simultaneous 95% interval|
|---|---:|---:|---:|
|A−R|10″|+1.366 ± 0.013|+1.332 to +1.401|
|A−R|60″|+2.160 ± 0.031|+2.079 to +2.242|
|A−R|126″|+2.166 ± 0.051|+2.034 to +2.298|
|E−R|10″|+0.0091 ± 0.0032|+0.0009 to +0.0173|
|E−R|60″|−0.335 ± 0.021|−0.389 to −0.281|
|E−R|126″|−0.794 ± 0.043|−0.906 to −0.683|

[Tests](../results/radio_incidence_test.csv) · [Profiles](../results/radio_incidence_profile.csv). This first comparison was selected after viewing the hit rates in A and E. Restricting to the overlap $0.8<z<1.05$ and matching in five redshift bands gives E−R = −0.842 ± 0.065 at 126″. The small excess inside 10″ has intervals spanning zero in two larger grids. From 72″ to 126″ the difference in probabilities of a *first* hit is −0.345 ± 0.031. Among survivors at 72″ it is −0.424 ± 0.034. Conditioning after pooling or averaging the within-group conditional rates gives the same result to the reported precision. The bands have different solid angles.

## A test using each sample as its own control

At declination $\delta$, shift longitude by both signs of $2\arcsin[\sin(s/2)/\cos\delta]$ where $s=12'$ in radians. Each shift has constant spherical length, preserves solid angle and is the inverse of the other. Let M denote the common ACT and sky mask including the cluster cut. For a uniform population and a fixed radio indicator H, the two directed integrals

$$
\sum_{\pm}\int M(x) M(T_\pm x)\,[H(x)-H(T_\pm x)]\,d\Omega_x=0
$$

cancel by a change of variables. The identity applies to the summed numerator. It does not imply exact cancellation with a position-dependent weight, within finite sky cells or for the observed catalogue. In particular we do not impose the DESI selection or assign an NTILE value at the displaced positions. Gradients in targeting, co-located masks and real cross-correlations can all survive.

For each type T separately use one vote per eligible directed pair within each group, giving $D_T(r)$, the weighted mean difference of hit indicators. Keep the initial weights of the 392 groups. There are 1,646,919, 2,157,649 and 10,947,070 pairs for A, E and R. Repeat with a uniformly oriented opposite pair of bearings per sightline, or one vote per eligible anchor shared among its available directions. [Support](../results/radio_incidence_offsets_support.csv). Every group retains support for all variants.

|Radius|$D_E$ ± SE|Simultaneous 95%|$D_E-D_R$ ± SE|Simultaneous 95%|
|---:|---:|---:|---:|---:|
|10″|+0.0080 ± 0.0040|−0.0020 to +0.0181|+0.0158 ± 0.0044|+0.0046 to +0.0269|
|60″|−0.384 ± 0.026|−0.449 to −0.319|−0.306 ± 0.026|−0.371 to −0.241|
|126″|−0.875 ± 0.054|−1.010 to −0.740|−0.755 ± 0.055|−0.893 to −0.618|

[Six local tests](../results/radio_incidence_offsets_test.csv). At 126″ the E−R upper limit stays below −0.56 in every coarser grid. Deleting any one 6° cell gives estimates from −0.770 to −0.746. The two validation regions give −0.614 ± 0.071 and −0.960 ± 0.080. $D_A$ is +1.956 ± 0.056 in the full area. $D_R$ itself is −0.120 ± 0.025. Even the direction of the R contrast is coverage dependent, −0.325 ± 0.036 at NTILE ≤2 and +0.044 ± 0.037 for ≥3. Treating the randoms as a neutral background on every scale would be unsafe.

|Displaced endpoint choice at 126″|$D_E$|$D_R$|$D_E-D_R$|Paired change in last column|
|---|---:|---:|---:|---:|
|Ignore endpoint cuts|−1.623|−0.862|−0.761|−0.006 ± 0.015|
|Geographic and footprint|−1.625|−0.863|−0.762|−0.007 ± 0.014|
|Also source and inpaint masks|−0.991|−0.231|−0.761|−0.005 ± 0.008|
|Also cluster cut, primary|−0.875|−0.120|−0.755|0|
|West only|−0.942|−0.180|−0.762|−0.006 ± 0.030|
|East only|−0.808|−0.059|−0.749|+0.007 ± 0.030|
|One vote per anchor|−0.882|−0.122|−0.759|−0.004 ± 0.012|
|Isotropic direction pair|−0.863|−0.124|−0.740|+0.016 ± 0.041|
|Catalogue weights|−0.449|−0.085|−0.364|+0.392 ± 0.027|

[Local profiles](../results/radio_incidence_offsets_profile.csv) · [Joint changes](../results/radio_incidence_offsets_change.csv). Units throughout are percentage points. Dropping all displaced endpoint cuts moves $D_E$ by −0.749 ± 0.025. The change at R nearly cancels this. Reweighting both members of a pair by the observed site's WEIGHT changes $D_E$ by +0.426 ± 0.026. A cumulative incidence near zero at a large radius is possible simply because the probability of a hit tends to one. A shorter-range deficit cannot be assigned an outer physical radius using this statistic.

## Holding the sky-cell distribution fixed

The depth contrast above can include a change of sky area. Select the 156 cells with both NTILE classes and give each the harmonic mean of its two initial masses. The effective number from inverse squared normalized masses is 102.0. This preserves a common distribution over cells. Different parts of each cell can contribute at the two depths. Define B to be the deep minus shallow difference in the local statistic at 126″.

|Local statistic|B with unit weights|B with WEIGHT|Change in B ± SE|Joint 95% for change|
|---|---:|---:|---:|---:|
|A−R|+0.729 ± 0.151|+0.336 ± 0.182|−0.393 ± 0.084|−0.614 to −0.171|
|E−R|+0.387 ± 0.143|+0.603 ± 0.169|+0.215 ± 0.091|−0.026 to +0.456|
|A−E|+0.342 ± 0.220|−0.266 ± 0.248|−0.608 ± 0.113|−0.907 to −0.309|

[All nine simultaneous intervals](../results/radio_incidence_depth_test.csv) · [Regional and class results](../results/radio_incidence_depth_profile.csv). The catalogue-weighted E−R is −0.687 ± 0.130 for shallow and −0.084 ± 0.112 for deep cells. Its B interval is +0.156 to +1.050. The change in B for E−R remains inconclusive. The **differential change** B(A−E) is −0.614 ± 0.161 and −0.602 ± 0.163 in the two regions. Weighting cells equally gives −0.443 ± 0.174. All six alternate grids give negative joint limits for this change. The R contribution cancels identically from A−E. On R alone, B is +0.405 ± 0.086 and +0.418 ± 0.094 before and after catalogue weighting. The R term changes the interpretation of the two individual depth gradients.

### Uncertainty and interpretation

Each family uses 19,999 sky block draws with replacement in the two regions separately. Use the original 238 cells as resampling units, including zero-weight cells where applicable. Intervals invert the maximum absolute centred displacement in bootstrap standard errors. Critical values are 2.603, 2.512 and 2.647 for the first, offset and depth families respectively. The remaining ± errors are deletion errors with the same regional stratification. We also test 12°, 18° and 24° grids, each with zero and half-width offsets. Degrees of freedom are limited for the largest grids. Large-scale common structure, correlations between adjacent cells and selection of these questions after earlier results limit interpretation. There is no study-wide significance claim.

[DESI DR1 catalogue construction](https://arxiv.org/html/2405.16593v2) describes a common priority veto for LRGs and ELGs while most ELG targets have lower assignment priority. [Incomplete fibre allocation](https://arxiv.org/abs/2411.12025) can suppress angular pairs, and its impact on [cross-correlation with an external field](https://arxiv.org/abs/2110.04883) is an established concern. The primary weights and local weighted sensitivity here are descriptive. We do not have individual assignment probabilities or an ELG priority flag in these tables. [ELG imaging selection](https://arxiv.org/abs/2411.12024), shared observability, obscuration, physical association, halo environment and magnification are alternatives. A difference in the probability of a radio cut need not imply a difference in gas. Test the local completeness term separately, as in the [earlier lensing and foreground measurements](completeness.md), before using these trends to interpret the ACT field.

## Reproduction

Use the [guarded environment](../research/storage.md) and [Z129 inputs](radio_populations.md#reproduction). No newly downloaded files are needed.

```bash
python -I -S -B scripts/guarded.py --reserve-mib 256 -- bash scripts/reproduce.sh \
    radio_incidence radio_incidence_offsets_sums radio_incidence_offsets \
    radio_incidence_depth radio_incidence_figures
python -I -S -B scripts/guarded.py --reserve-mib 256 -- python -m actx.radio_incidence_offsets_sums --rebuild
```

* [Incidence](../src/actx/radio_incidence.py) 65e435a · [Disk geometry](../src/actx/radio_clearance.py) and [native code](../src/actx/radio_clearance.cpp) 49df21d · [Summaries](../src/actx/radio_incidence_offsets_sums.py) 08bb317 · [Offset estimates](../src/actx/radio_incidence_offsets.py) 8aa6b38 · [Depth contrasts](../src/actx/radio_incidence_depth.py) f3a3491.
* The [audit](../results/radio_incidence_offsets_audit.csv) uses 8,646,798 sites in all original 394 groups. The primary 392-group [support](../results/radio_incidence_offsets_support.csv) is applied after building the summaries. Native periodic clearance agreed with a separate implementation for 159,962 cap queries. The maximum displacement error measured with spherical separation was below $5\times10^{-12}$ arcmin. The new central counts recover the Z129 distance counts through 144″ exactly. [Synthetic checks](../tests/test_radio_clearance.py) include the periodic seam, map limits, a partial final tile and reversibility. An initial test fixture omitted the synthetic image threshold and failed before the comparison. The revised fixture uses 0.99.
* The tables store probabilities as fractions. Multiply contrasts and their errors by 100 for percentage points. The depth table uses A−R and E−R for the two differences of local incidence contrasts. The first incidence table uses A−R and E−R for differences in central incidence alone.
* Replaying the five stages recovered the SHA-256 digests of all eleven output files. The four local-control summaries rebuilt identically, including the weighted counts. The full offline suite at 0d3730f passed 1,678 tests.
