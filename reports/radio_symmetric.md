# A cluster boundary changes the radio reference as well as the galaxy sample

14 December 2026 · Z121 · [Protocol](../research/radio_symmetric_plan.md) 003c580 · [Crossed angular scales](radio_scales.md) · [Working paper](radio_veto_paper.pdf)

**Applying the cluster exclusion symmetrically reduces the apparent 2.1′ residual from +6.67 to +2.99 in units of 10⁻⁹ in Compton y.** The residual in the west after also excluding X-ray clusters is +2.13 ± 1.40, compatible with zero. The aperture effect remains negative in both samples. The size of the paired shift at a single radius is sensitive to the definition of the reference sky.

![Geographic exclusions, the individual shifted means, and level and aperture effects under the same cluster cuts](../figures/radio_symmetric.png)

[PDF](../figures/radio_symmetric.pdf). Bars span 1.96 spatial deletion errors. In a and b blue represents the whole ACT study area and orange the western catalogue union. In c and d the first three rows use ACT cluster centers, the fourth uses only eRASS1 centers, and the last the union. Teal indicates the specified samples. They overlap.

## Population and four tests

Use [all clear LRG anchors](radio_veto_method.md) with a neighbor in the 4–7′ annulus and no companion redshift restriction. Split eligible positions and survey randoms by 6° sky cell and the two depth classes. Use groups with at least 20 galaxies after a cluster cut and a surviving galaxy and random after the largest joint radio cut on that restricted sky. Weight each group by its galaxy count before cluster exclusion. All comparisons within a cluster definition use these exact weights.

Use [ACT DR6](https://arxiv.org/abs/2507.21459) cluster positions in the full area. In the west, Galactic longitude above 180°, also require clearance from [eRASS1 v3.2](https://erosita.mpe.mpg.de/dr1/AllSkySurveyData_dr1/Catalogues_dr1/BulbulE_DR1/erass1cl_primary_v3.2.html). The 12,247 [X-ray systems](https://arxiv.org/abs/2402.08452) overlap with the 10,040 ACT detections. Cluster distance means angular distance from the nearest catalog center. No cluster redshift requirement is used. The western cut does not encode holes or variations in X-ray sensitivity.

The first sample has 394 groups in 238 sky cells and retains 968,161 of 1,044,781 galaxies and 6,411,958 of 6,864,701 references outside 10′. The second has 188 groups in 112 cells and leaves 482,257 of 541,291 galaxies and 2,909,164 of 3,236,960 references. The group requirement drops 145 and 53 parent galaxies respectively. [Support](../results/radio_symmetric_support.csv)

For a disk veto use X, the 2.1′ difference between the shifts at galaxies and survey randoms. Also measure P, the [change as the microwave aperture grows from 1.2′ to 2.4′ at fixed membership](radio_scales.md#two-different-radii), averaged over veto radii 1.2′ and 2.4′. Both are in units of 10⁻⁹ in y.

|Clearance at both populations|Quantity|Estimate ± spatial error|95% bootstrap limits|Holm p|
|---|---|---:|---:|---:|
|ACT|X|+2.99 ± 0.98|+1.08 to +4.92|0.00508|
|ACT|P|−8.83 ± 1.26|−11.31 to −6.41|0.00004|
|West, ACT and X-ray|X|+2.13 ± 1.40|−0.61 to +4.82|0.13288|
|West, ACT and X-ray|P|−11.34 ± 1.85|−14.98 to −7.76|0.00004|

[Paired block sums](../results/radio_symmetric_blocks.csv) · [Inference](../results/radio_symmetric_test.csv). Use 19,999 draws over the union of the blocks and a separate denominator for each sample, 99,999 shared sign trials and Holm correction across four hypotheses. In the seven grids no resample lacks coverage. Coarser configurations use only 15 western cells in two cases. All adjusted probabilities for P are at most 0.001. For X they range from 0.00118 to 0.03922 for ACT and 0.06479 to 0.23804 for the west. The results depend on approximate independence and joint sign symmetry across sky cells. A shared sky cut and known galaxy-only trend make this a conditional follow-up.

## Applying the cut on one side changes the answer

Hold fixed the group weights before either exclusion. For X at 2.1′ the estimates are

|Excluded positions|ACT|West, both catalogues|
|---|---:|---:|
|None|−1.68 ± 1.04|−3.39 ± 1.46|
|Galaxy only|+6.67 ± 1.01|+5.84 ± 1.47|
|Reference only|−5.37 ± 1.09|−7.10 ± 1.51|
|Both populations|+2.99 ± 0.98|+2.13 ± 1.40|

The first column's galaxy shifts are +22.47 ± 1.12 in full and +30.83 ± 1.04 outside. Reference shifts are +24.16 ± 0.57 and +27.84 ± 0.53. The paired difference between both-side and galaxy-only clearance is −3.68 ± 0.24 from the reference itself. Changing group weights to those of galaxies outside the cut reproduces the earlier galaxy-only result +6.59 ± 1.02. [Paired controls](../results/radio_symmetric_main.csv)

In one group let $q_0,q_1$ be the fractions of a population near a cluster before and after the radio cut and $d_0,d_1$ the respective differences in field means inside versus outside that boundary. Then
$$
\Delta_{\rm full}-\Delta_{\rm outside}
=q_1d_1-q_0d_0=q_1(d_1-d_0)+(q_1-q_0)d_0 .
$$
The first term carries variation within the two regions weighted at final composition. The second captures the shift in their relative abundance evaluated at initial field means. The split depends on the reference convention. Both terms vanish for an initially empty inside group and the first is zero when that group has no survivors.

For ACT the weighted fractions fall from 7.33% to 7.08% at galaxies and from 6.68% to 6.52% at references. The corresponding full-minus-outside shift is −8.36 ± 0.56 at galaxies and −3.68 ± 0.24 at references. Their difference −4.68 ± 0.44 splits into −4.22 ± 0.42 within and −0.45 ± 0.06 from composition, to rounding. Substantial changes in the distribution of projected distances can occur *within* the 10′ group. Compare the [angular test](radio_cluster.md). The equivalent change in the aperture effect P is −0.65 ± 0.34.

## Falsification and scope

* On western sky excluding only X-ray centers gives X = −1.37 ± 1.44, while excluding only ACT centers gives +2.24 ± 1.38. These share observations. Differences in incompleteness, redshift, mass and source properties as well as masking and peak selection remain possible.
* On the whole area the symmetric 10′ aperture term P is −6.43 ± 1.44 on the single-CIB map, +0.37 ± 0.56 on the triple map and +25.56 ± 8.28 nK on tSZ-deprojected temperature. [Different angular spectra](act_filter_band.md) and response to radio emission complicate physical interpretation. Varying ACT clearance from 2.1′ through 20′ retains P close to −8 to −9 on standard y. [Other products and terms](../results/radio_symmetric_parts.csv).
* These effects are conditional means at the selected positions. They do not recover galaxy properties in the excluded sample. Redshift associations, the contribution of individual radio components and positions of residual angular features warrant separate tests.

## Reproduction

Use the [Z120 grouped sums](radio_scales.md#reproduction) and [host guard](../research/storage.md). The reference data are compressed into distance classes and sky groups. Direct spherical separations from every possible catalogue center at audited sites agree with the accelerated nearest match within $3.2\times10^{-12}$ arcmin across 900 checks. Collapsing the strata recovers every count exactly and the pre-normalization sums to $1.91\times10^{-8}$ in raw units. [Audit](../results/radio_symmetric_audit.csv) · [Sampling](../src/actx/radio_symmetric_sums.py) · [Estimation](../src/actx/radio_symmetric.py)

~~~bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh \
    radio_symmetric_sums radio_symmetric radio_symmetric_figures radio_veto_paper
python -I -S -B scripts/guarded.py --reserve-mib 192 -- python -m actx.radio_symmetric_sums --rebuild
~~~

All nine outputs repeated byte for byte. All 20 independent chunk reconstructions matched their cached arrays. The full suite passed 1,579 tests.
