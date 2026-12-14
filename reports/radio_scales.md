# Separate the scale of a microwave measurement from the scale of a radio cut

14 December 2026 · Z120 · [Crossed design](../research/radio_scales_plan.md) c0fadfb · [Conditioning check](../research/radio_retained_plan.md) 71355b6 · [Earlier comparison](radio_random.md) · [Inputs and matching](radio_veto_method.md)

**At fixed radio selection, changing the ACT aperture from 1.2′ to 2.4′ lowers the galaxy-minus-random response to a disk veto by 9.05 ± 1.72 in units of 10⁻⁹ in Compton y.** This averages the two paths with 1.2′ and 2.4′ vetoes. Changing the exclusion radius at fixed aperture gives −0.78 ± 1.17. The two quantities have different meanings. Only the first holds the actual retained objects fixed along each path.

![Galaxies and survey randoms on a common set of strata, their difference and controls for small group selection](../figures/radio_scales.png)

[PDF](../figures/radio_scales.pdf). All panels are in 10⁻⁹. Panels a–c show the change under a disk veto and one spatial deletion standard error. The color ranges are 0 to 25 in a and b and −8 to 8 in c. Panel d shows the paired aperture effect with bars of 1.96 standard errors. The outside-cluster cut in this figure is applied on the galaxy side only.

## Two different radii

Measure $F_a$ as the difference of mean ACT y in a disk of radius a and its annulus out to $\sqrt{2}a$. Independently discard a position if an NVSS source lies within v. Apply both steps to galaxies and survey randoms, with the [native masks and overlap weighting](radio_veto_method.md). Work on the common strata with at least one survivor in each galaxy arm after excluding everything out to $\sqrt{2}\times2.4′$. These strata can be used in all nine combinations.

There are 677,964 DESI luminous red galaxies before the radio cut in 38,798 matched strata, 384 larger sky and depth groups, 234 spatial cells and 6,860,668 random locations. The disk cuts leave 622,064, 545,978 and 514,358 galaxies. Within a veto column the sample stays fixed as the aperture changes. We evaluate conditional means within each matched galaxy stratum, averaging over the two redshift environments. We assign the same pre-cut population masses to the reference positions within each larger group. See [support](../results/radio_scales_support.csv) and [all estimates](../results/radio_scales_main.csv).

Let $X(a,v)$ be the shift in one sample or in the paired difference from applying this cut relative to the corresponding uncut mean. Write s = 1.2′, l = 2.4′. The endpoint difference splits exactly into
$$
P=\frac{X(l,s)-X(s,s)+X(l,l)-X(s,l)}{2},\qquad
V=\frac{X(s,l)-X(s,s)+X(l,l)-X(l,s)}{2}.
$$
Also report $I=X(l,l)-X(l,s)-X(s,l)+X(s,s)$. It measures how much one path depends on the other radius. It does not add a third term to $P+V$.

|Change|Aperture P|Veto V|Interaction I|Total P + V|
|---|---:|---:|---:|---:|
|Galaxies|−0.97 ± 1.68|−2.35 ± 1.21|+27.44 ± 1.80|−3.32 ± 2.09|
|Randoms|+8.08 ± 0.50|−1.57 ± 0.37|+29.15 ± 0.76|+6.52 ± 0.68|
|Paired difference|−9.05 ± 1.72|−0.78 ± 1.17|−1.70 ± 1.90|−9.83 ± 2.05|

The strong interactions in the first two rows largely cancel. For example at 1.2′ aperture, increasing v lowers the shift at random positions by 16.14. At 2.4′ aperture the same operation raises it by 13.01. A single averaged veto effect would conceal this dependence. After reference subtraction the two paths for changing the aperture are −8.20 ± 1.42 and −9.90 ± 2.39. The central estimates change sign at every fixed v between the two endpoint apertures. This does not establish a statistically determined zero crossing for each column. [All paths and maps](../results/radio_scales_contrast.csv) · [Paired cell numerators](../results/radio_scales_blocks.csv)

For the three paired tests, use 19,999 joint cell bootstraps and 99,999 two-sided regional sign trials. The pointwise 95% intervals for P, V and I are [−12.42, −5.68], [−3.09, +1.45] and [−5.39, +2.04]. The Holm-adjusted probabilities are 0.00003, 0.748 and 0.748. The first reaches the simulation floor. All six coarser groupings give negative intervals for P, with adjusted probabilities through 0.00834. They use as few as 27 groups. The sign test assumes approximate independence and joint symmetry of the regional scores. The equal-radius trend was already visible when this design was specified. [Tests](../results/radio_scales_test.csv)

## How much can requiring a survivor change the result?

The matched samples require at least one survivor from each arm. For one member this ensures zero change. A reference estimated on thousands of locations lacks that property.

Let U be the event of passing the largest joint cut, S any of the tested survival rules containing U, with probabilities u and s. Here s denotes a probability. Write $\Delta_U,\Delta_S$ for the population shifts of an arbitrary field, $\mu$ for its mean and $C$ for observing at least one U in n independent draws. Subtract the samples with no U from the expectation of the full sample mean. Their probability is $(1-u)^n$ and their conditional mean is $\mu-u\Delta_U/(1-u)$. The resulting parent mean given C is $\mu+\alpha_n\Delta_U$. For the selected mean, first include all samples with at least one S, then remove those with S but no U. In the removed samples the kept objects have mean $(s\mu_S-u\mu_U)/(s-u)$. Subtraction gives
$$
E[\overline F_S-\overline F\mid C]=(1-\beta_n)\Delta_S+(\beta_n-\alpha_n)\Delta_U ,
$$
$$
\alpha_n=\frac{u(1-u)^{n-1}}{1-(1-u)^n},\qquad
\beta_n=\frac{u[(1-u)^n-(1-s)^n]}{(s-u)[1-(1-u)^n]}.
$$
For s = u the shift is $(1-\alpha_n)\Delta_U$. At n = 1 it is zero. For fixed positive u and large n it approaches $\Delta_S$. The [tests](../tests/test_radio_retained.py) include exact enumeration with multiple values inside U for counts to six. The model is exact for independent draws from the reference distribution conditional on n and group eligibility. It need not describe galaxies with spatial clustering, spectroscopic incompleteness and correlations within a stratum.

For each arm take its actual size and empirical DESI random shifts and survival probabilities in the corresponding geographic and depth group. Average at the original mass over arms and strata, holding the observed list of strata fixed. At equal 2.1′ radii the conditional null predicts a galaxy-minus-reference difference of −1.32 ± 0.06 with common support and −1.21 ± 0.06 in the [earlier matching](radio_random.md). Hence the earlier −2.58 ± 1.43 would become −1.37 ± 1.43 on this conditional scale. The uncertainty on the model term concerns spatial variation under the model and does not include misspecification.

|Sample and reference|Galaxies|Residual at 2.1′|Aperture P|
|---|---:|---:|---:|
|Common support|677,964|−2.73 ± 1.43|−9.05 ± 1.72|
|Same, conditional null|677,964|−1.42 ± 1.44|−8.64 ± 1.72|
|At least five before cuts in each arm|482,133|−2.34 ± 1.63|−9.31 ± 1.93|
|Optical weights only, large groups|736,490|−2.24 ± 1.30|−9.48 ± 1.69|
|All clear anchors, large groups|1,044,827|−1.69 ± 1.04|−9.46 ± 1.24|
|All clear outside ACT neighborhoods, large groups|968,161|+6.59 ± 1.02|−7.05 ± 1.27|

The first three rows standardize within the fine strata. Under common support 2.31% of arm weight is assigned to groups of size one. The last three rows renormalize only in sky and depth groups with at least 20 parent galaxies and nonzero joint survival at both galaxies and randoms. Dropped galaxy counts are 159, 99 and 134. In the optical weighting row we keep pre-veto overlap weights. In the remaining two rows we use unit weights across all clear anchors with a neighbor, including intermediate velocity differences. All three allow changes in the optical mix. [Sampling counts](../results/radio_scales_retained_support.csv) · [Residuals](../results/radio_scales_retained_main.csv) · [Contrasts](../results/radio_scales_retained_contrast.csv)

## What remains unresolved?

* Omitting galaxies within 10′ of an ACT cluster while retaining the original reference sky gives a **positive** 2.1′ residual. A matched optical comparison restricted this way gives +4.92 ± 1.37, or +6.34 ± 1.37 with the conditional null. The [cluster veto effect](radio_cluster.md) is large. An asymmetric geographic cut itself can affect the result. A corresponding cut at the reference positions and an independent cluster catalogue are needed before interpreting the difference.
* The aperture term P changes to −6.26 ± 2.01 after single CIB deprojection and −1.48 ± 0.82 for three deprojections. The temperature term is +31.62 ± 12.23 nK on the tSZ-deprojected product. [Angular transfer differences](act_filter_band.md) complicate the interpretation. The standard y disk contribution to P is −4.45 ± 1.09 and the corresponding reference-ring contribution is +4.60 ± 1.43. The two components are correlated.
* The controls show a scale-dependent shift in a measured selection statistic. They leave the relative contributions of resolved and faint radio emission, positive gas pressure, ILC residuals, masking and galaxy environment open. The common angular selection can induce a large reference signal. Reference subtraction alone cannot recover the fields at rejected galaxy centers.

## Reproduction

Use the validated [Z60–61 summaries](radio_veto_method.md#verification-and-replay) and [monitored project workspace](../research/storage.md). The first stage reuses the existing three equal-radius summaries, keeping signed caches only for the six additional combinations. Independently evaluated native pixels and radio distances on 468 random sky locations agree within $4.55\times10^{-13}$ in raw table units. Repeating the original galaxy and paired comparisons matches tabulated means and errors within $4.71\times10^{-12}$ in those units. The last stage repeats native calculations without another data copy.

~~~bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh \
    radio_scales_sums radio_scales radio_retained radio_scales_figures radio_scales_audit
~~~

[Chunk audits](../results/radio_scales_audit.csv) · [Native accumulation](../src/actx/radio_scales_sums.py) · [Common support](../src/actx/radio_scales.py) · [Conditional null](../src/actx/radio_retained.py) · [Replay](../src/actx/radio_scales_audit.py).

All 20 native chunks agreed exactly and all 11 output files reproduced byte for byte. The full suite passed 1,571 tests.
