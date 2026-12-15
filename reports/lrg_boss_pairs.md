# When does weighting a neighbour improve the mean?

The [CMASS measurement](lrg_boss.md) shows a positive change on applying the catalogue close-pair correction. It does not measure the microwave signal at the missing targets. Here we create a finite population for which the true aperture mean is known. Hiding one member at random in each of 8,633 observed pairs and counting its partner twice reduces the root mean square error from 3.100 to 0.399 in billionths of $y$. A preference for retaining the higher measured aperture can overturn that advantage in mean bias, even when the preference is weak.

This [supplementary experiment](../research/lrg_boss_pairs_plan.md) was designed after measuring the CMASS weighting effect. The selection probabilities below describe a controlled intervention. None was inferred for the BOSS instrument.

## Which pairs?

Join any two of the 849,637 DR12v5 CMASS entries if they are within 62″, including positions outside the microwave sample. The 39,387 edges include 31,408 isolated components of two entries. Of these, 9,692 have both members in our accepted microwave sample. Requiring both participants to have unit close-pair and redshift-failure weight leaves 8,647. Requiring the same Galactic cap and same 6° cell leaves 8,633. This keeps the members together under spatial resampling.

The resulting graph refers to the available CMASS galaxy records. It need not describe the actual fibre assignments. The BOSS algorithm can assign weights within more complex groups, and resolved pairs depend on spectroscopic overlap and previously known redshifts. See [Reid et al. 2016](https://doi.org/10.1093/mnras/stv2382) for these distinctions and [Guo, Zehavi and Zheng 2012](https://doi.org/10.1088/0004-637X/756/2/127) for use of overlap information in two-point statistics.

## A measurable target

Treat the $N=272{,}632$ observed apertures as a known population with mean $\mu=34.230$ in $10^{-9}$. Keep all sites outside the $P=8{,}633$ selected pairs. Hide one member per pair, leaving 263,999 visible sites. Let $m_i=(F_{i1}+F_{i2})/2$, $d_i=F_{i1}-F_{i2}$ and $s_i=1$ if the first member survives and $-1$ otherwise. Define

$$
 A=\sum_i(m_i-\mu),\quad S=\sum_i s_i d_i,\quad D=\sum_i |d_i|.
$$

With equal weights on all visible records, each pair contributes $m_i+s_i d_i/2$ to the numerator. Doubling its retained member gives $2m_i+s_i d_i$. The errors relative to the known population mean are therefore

$$
 e_1=\frac{-A+S/2}{N-P},\qquad e_2=\frac{S}{N}.
$$

This experiment uses a global factor of two. The actual locally normalized CMASS response of 7.52 uses a different weighting scheme and different pairs. The calculation here gives no correction factor to apply to that number.

## Fair retention

For an independent fair choice within each pair, $\mathrm{E}S=0$ and $\mathrm{var}(S)=\sum d_i^2$. Hence doubling is unbiased by construction. Whether the reduction in bias outweighs the increase in variance depends on the observed apertures.

| Standard $y$, in $10^{-9}$ | Expected mean | Bias | Root mean square error |
|---|---:|---:|---:|
| All sites observed | 34.230 | 0 | 0 |
| Equal weight on visible | 31.136 | −3.093 | 3.100 |
| Count survivor twice | 34.230 | 0 | 0.399 |

The root mean square errors are $\sqrt{A^2+\sum d_i^2/4}/(N-P)$ and $\sqrt{\sum d_i^2}/N$. They are exact conditional calculations under the stated model. No Monte Carlo approximation of the pair signs is needed.

Separately, varying the sky mix with 19,999 paired spatial bootstrap draws gives simultaneous 95% intervals of [2.012, 4.175] for the mean shortfall $A/(N-P)$ and [1.624, 3.779] for the reduction in root mean square error. Both lower limits stay positive on all six alternative grids. Each draw re-estimates the target and the two conditional errors. This treats repeated blocks as replicate sky populations with their own artificial losses. The intervals address geographic stability. They do not assign uncertainty to the algebraic expectation on the observed sky.

## Dependence on the survivor

Suppose the pair-specific odds of retaining the first member are between $1/\Gamma$ and $\Gamma$, $\Gamma\ge1$. This sensitivity parameter follows [Rosenbaum 1987](https://doi.org/10.1093/biomet/74.1.13). Here we compare two descriptive estimators of the same mean. With $\rho=(\Gamma-1)/(\Gamma+1)$ the permitted mean of $S$ lies in $[-\rho D,\rho D]$. The endpoints are attainable by always preferring the higher or lower measured aperture with the allowed odds. This result does not require independent choices.

Doubling has strictly smaller absolute mean bias for all allowed mechanisms precisely when

$$
 (1.5-P/N)\rho D < |A|.
$$

Indeed, for $u=\mathrm{E}S$, the comparison is $(1-P/N)|u|<|A-u/2|$. Starting at zero, the nearest tie occurs in the direction of $A$ at $|u|=|A|/(1.5-P/N)$. A tie in the opposite direction requires at least as large an excursion. The guarantee concerns the **magnitude of expected error**. It gives no analogous guarantee about root mean square error.

The first tie in the measured standard field is at $\rho=0.07435$, or odds 1.161. A common probability 0.5372 of keeping the member with the higher **observed** aperture would already suffice. Such a rule can follow map noise. It is a worst case over preferences, with no claim that BOSS targeting knows the microwave value.

| Artificial preference | Equal-weight bias | Doubled bias |
|---|---:|---:|
| Larger catalogue $i$-band model flux | −2.659 | +0.841 |
| Lower measured redshift | −3.009 | +0.164 |

Ties are fair. These two rules favour doubling for this population, despite their deterministic nature. A bound on odds alone does not predict whether the actual preference aligns with the measured field.

## Limits and checks

The 4,396 northern and 4,237 southern pairs give expected equal-weight shortfalls of 2.53 and 3.81. In the pooled one- and three-constraint $y$ maps they are 3.14 and 3.00. Among the pairs, 393 satisfy $|z_1-z_2|>0.10(1+\min(z_1,z_2))$. They contribute −0.108 to the standard shortfall. Angular neighbours can be physically remote.

The [other fields](../results/lrg_boss_pairs_effects.csv) also show a counterexample. In the southern temperature map with thermal SZ deprojected, the root mean square error increases from 4.55 to 5.45 nK under fair doubling. Exchangeability alone does not guarantee better precision.

The [measurement and estimator](../src/actx/lrg_boss_pairs.py) reproduced all original cell counts and all four field sums, and independent pixel checks agreed within $1.14\times10^{-13}$ in file units. [Small exhaustive tests](../tests/test_lrg_boss_pairs.py) cover pair orientation, angular wrap, overlapping edges, all retention patterns, both signs of $A$ and equality at the sensitivity threshold. Use stage `lrg_boss_pairs` after `lrg_boss_sums` with the [guarded launcher](../research/storage.md). A full input rebuild returned identical arrays. All four output tables replayed byte for byte.

[Input audit](../results/lrg_boss_pairs_audit.csv) · [Moments and biases](../results/lrg_boss_pairs_effects.csv) · [Spatial tests](../results/lrg_boss_pairs_test.csv) · [Resampling support](../results/lrg_boss_pairs_coverage.csv)
