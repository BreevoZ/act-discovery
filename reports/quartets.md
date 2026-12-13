# What four galaxy redshifts can tell us about structure on the sky

**Working analysis · Z13–Z14 · 13 December 2026**

Among galaxies whose redshifts suggest two pairs, does the closest pairing on the sky agree? For the four samples below, the answer is **about 40–44% of the time**, compared with 33⅓% if three redshifts are randomly assigned and one galaxy is allowed to be exceptional. Another test that uses only the shape of the redshift distribution succeeds in the luminous red samples pooled over sky areas, but fails to transfer to emission-line galaxies. **We find no clear additional association with the ACT pressure field or ACT cluster incidence after the specified optical controls.**

The measurements concern overlapping sets of four recorded spectra. A set can straddle structures at different distances. Inferring a frequency of halo mergers or distinct physical groups would require a selection model and a dynamical interpretation beyond these data.

## Sample and motivation

[Companion measurements](width.md) showed that two velocity differences can agree partly because both subtract the same galaxy. We therefore use four distinct positions and ask how the four redshifts are arranged. Prior work studies [compact groups selected in redshift space](https://arxiv.org/abs/astro-ph/9608091), [kinematic substructure](https://arxiv.org/abs/2212.00040), [velocity-distribution shapes](https://arxiv.org/abs/1306.4722), and [ACT cluster dynamics](https://arxiv.org/abs/1512.00910). Here we pool all eligible four-member subsets. The methodological contributions under investigation are conditional mixture bounds and a pair of statistics that cancel specific effects of one exceptional member. We have not established priority.

| Survey population | Redshift | ACT quartets | Northern quartets | Distinct spectra in ACT / north | Pair-like quartets across both |
|---|---|---:|---:|---:|---:|
| BOSS CMASS | 0.43–0.70 | 29,060 | 36,065 | 20,559 / 25,819 | 17,587 |
| DESI LRG low | 0.40–0.70 | 64,146 | 18,746 | 38,716 / 13,603 | 22,255 |
| DESI LRG high | 0.75–1.10 | 169,598 | 58,393 | 76,260 / 27,599 | 60,032 |
| DESI ELG | 0.80–1.60 | 152,518 | 32,498 | 160,248 / 38,347 | 50,323 |

LRG denotes luminous red galaxies and ELG emission-line galaxies. A galaxy can enter many quartets, up to 894 times in the northern high-redshift LRG sample. The counts of distinct spectra apply within each sample. Galaxy samples can overlap. ACT positions use the established [Z1 mask selection](../research/velocity_plan.md). The additional area uses optical spectroscopy north of +25° declination, over 5° from the original member positions, with at least 300 candidate galaxies per 6° cell. [Original data manifest](../data/checksums.json).

- Work in $v=c\ln(1+z)$, with spread $R=[\sum_i(v_i-\bar v)^2]^{1/2}$. R equals the usual sample standard deviation times $\sqrt3$. Use $0<R<2500$ km/s, mean coordinate at least 2,500 km/s inside the sample interval and **all six** angular distances between 1.5′ inclusive and 8′ exclusive. Every velocity permutation satisfies the same geometric and spread cuts. The term *large spread* denotes $1500\le R<2500$ km/s. The redshift differences include physical distance, motion and measurement error.
- Use the normalized sum of the four sky unit vectors as the centroid. On ACT sky require clearance there of 9.5′ in the analysis mask and 7′ in the source and inpaint masks. Reuse the ACT+Planck [DR6.02 component maps](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html). The centroid has no privileged spectrum.
- Count m observed spectra of this population within 10′ and 2,500 km/s of the mean, including all four, before any microwave or north cuts. Weight each quartet by $1/\binom{m-1}{3}$. If every subset of an isolated set of m qualifies with the same count, the total weight is $m/4$. This reduces the influence of crowded environments. Equal weighting changes the target and some results substantially. Use published positive weights to select spectra. Membership and spectral properties can depend on targeting, observing depth and sky position.

## Redshift shape and direction

Write $q_1=(v_1+v_2-v_3-v_4)/2$ and use the two other pair splits for $q_2,q_3$, with galaxy 1 on the positive side. These three orthonormal contrasts remove the common mean. Then $x=q/R$ is a unit vector and $\pi_j=x_j^2$ sum to one. A point near a coordinate axis has two tight pairs in redshift. Near a body diagonal of the cube it has a tight triple and an outlying redshift. The **25° pair cap** selects directions within 25° of any signed axis, equivalently $\max \pi_j\ge\cos^2(25^\circ)$. All degree angles used for shapes refer to this mathematical sphere. Actual galaxy separations are in arcminutes.

![Redshift-shape frequencies in equal probability cells](../figures/quartet_directions.png)

*Weighted frequencies divided by the common Gaussian expectation. Columns give four samples, combining the ACT and northern areas by quartet weight. Lower panels require large spread. The solid and dashed boundaries are the two 25° selections. [Vector figure](../figures/quartet_directions.pdf), [first three samples](../results/exception_directions.csv), [ELG](../results/elg_quartet_directions.csv).*

Given independent normal draws with the same mean and dispersion within each quartet, x is uniform on the sphere, even if those parameters vary arbitrarily between quartets. Conditioning on R and the sample mean preserves this property. Other selection, including m, must be independent of direction conditional on those variables for the reference to apply. Departures are possible even for individual galaxies with Gaussian velocities.

To draw the figure, sort $|x_i|$ into $a\ge b\ge c$ and put $\psi=\arctan2(c,b)$. The permitted range is $t(\psi)\le a\le1$, where $t=\cos\psi/\sqrt{1+\cos^2\psi}$. Surface area is $da\,d\psi$ in this reduced sector. Thus the horizontal coordinate $(1-a)/(1-t)$ and the vertical coordinate $12[\psi-\arcsin(\sin\psi/\sqrt2)]/\pi$ are independent uniforms under the reference. Each square has probability 1/81. The dominant departure is near a triple plus outlier. The upper-right cell in the large-spread, high-redshift LRG panel is 7.33 ± 0.38 times the reference. This is a descriptive bin selected after inspection.

## Bounds on the part outside a uniform mixture

Suppose the weighted directional distribution is $(1-f)U+fV$, where U is uniform and V arbitrary. For any score with zero uniform mean and upper bound one, the population mean of that score is a lower bound on f. The actual decomposition is generally unidentified. See the broader [mixture proportion problem](https://proceedings.mlr.press/v202/zhu23c.html).

Define $e_2=\pi_1\pi_2+\pi_2\pi_3+\pi_1\pi_3$ and $e_3=\pi_1\pi_2\pi_3$. Our two-moment bound uses

$$B=1-\frac{35}{4}(e_2-9e_3)=\frac{60}{11}\left(\overline P_6+\frac7{48}H\right).$$

Here $H=\sum_j\pi_j^2-3/5$ is an affine transform of sample kurtosis, and $\overline P_6$ averages the sixth Legendre polynomial over the three components of x. Under U, $(\pi_1,\pi_2,\pi_3)$ follows a Dirichlet distribution with all three parameters 1/2, so $E e_2=1/5$ and $E e_3=1/105$. This gives $E B=0$. Since $\sum_j1/\pi_j\ge9$, we have $B\le1$ everywhere by continuity. Equality requires exact equal-redshift pairs or a triple plus one outlier. The [bound protocol](../research/quartet_bound_plan.md) shows when a mixture of these extremes attains the bound using just the two moments.

A second bound uses the union of disjoint caps about the six axes and eight diagonal directions, for each radius $\theta$ in 10°, 15°, 20° and 25°. Its probability under U is $p=7(1-\cos\theta)$. The score $(1_{\rm caps}-p)/(1-p)$ again has mean zero under U and maximum one.

![Lower limits in the separate northern area](../figures/quartet_bounds.png)

*Symbols estimate the means of the five bounded scores. The downward bars end at approximate simultaneous 95% lower limits in the north, allowing for 30 comparisons. Short detached lines take the least favorable lower limit across the nine choices of geographic grouping. [Vector figure](../figures/quartet_bounds.pdf).*

The B construction followed inspection of H and $\overline P_6$ on ACT sky. [Forecasts](../research/quartet_bound_plan.md) for northern sky required $E B>0.12$ overall and $>0.25$ at large spread. All six passed after one-sided Holm correction, largest adjusted p below $4.7\times10^{-11}$. The point estimates are not measurements of the actual fraction f.

| Northern sample | Mean B | Mean B at large spread | Simultaneous lower limit on f, all / large | With wider region check |
|---|---:|---:|---:|---:|
| CMASS | 0.199 ± 0.010 | 0.382 ± 0.016 | 0.257 / 0.471 | 0.219 / 0.432 |
| LRG low | 0.229 ± 0.013 | 0.401 ± 0.021 | 0.281 / 0.533 | 0.255 / 0.492 |
| LRG high | 0.203 ± 0.010 | 0.368 ± 0.016 | 0.281 / 0.448 | 0.267 / 0.422 |

Each limit maximizes over the five adjusted lower limits. The first estimates use 6° regions. The last column first takes each score's most conservative regional limit. These are approximate, with unknown residual dependence. On ACT sky the B means were 0.186, 0.207 and 0.217 overall and 0.370, 0.368 and 0.372 for large spread. The smallest unadjusted p for these six north–ACT differences is 0.176. The first northern B estimate drops from 0.199 to 0.128 with equal quartet weights.

The two-moment extremal mixture predicts identical means of B and each union-cap score. It fails 22 of 24 paired comparisons in the north after two-sided Holm adjustment. The cap scores are lower at 10° and higher at 20° and 25°. Much of the excess has finite width. [Counts](../results/bound_counts.csv), [all scores and contrasts](../results/bound_values.csv), [area differences](../results/bound_transfer.csv), [uncertainty checks](../results/bound_coverage.csv).


## Can one exceptional spectrum explain the observations?

The common Gaussian model can fail if just one member is an interloper. [Projection studies](https://arxiv.org/abs/1003.0033) motivate two more specific hypotheses.

**1. Three exchangeable assignments.** Define J as the pairing with smallest sum of two squared chord distances on the sky. The [initial test](../research/quartet_plan.md) used $A=(3\pi_J-1)/2$, a centered rescaling of [Moran's spatial autocorrelation statistic](https://arxiv.org/abs/2207.10681) on that graph. Mean A in the three original ACT samples was 0.0320 ± 0.0083, 0.0286 ± 0.0066 and 0.0474 ± 0.0051. Northern predictions of positive A passed with 0.0312 ± 0.0076, 0.0376 ± 0.0090 and 0.0400 ± 0.0072, one-sided Holm p at most 0.000054.

We can allow an arbitrary choice of one position and its velocity. If the remaining three redshifts can be assigned uniformly to the other positions, J has an equal chance of receiving any of the three split energies. Each of the three possible partners of the exceptional galaxy occurs twice among six permutations. In particular mean A is still zero. This interpretation arose **after** measuring A.

The [next design](../research/quartet_exception_plan.md) restricted to 25° pair-like configurations, and tested $C=(3I-1)/2$ where I indicates that J maximizes $\pi$. Under the same random assignment, the agreement rate is 1/3. C averages to zero, is bounded by one, and therefore its population mean again lower bounds the weight that has to violate this exchangeability assumption within this selection.

**2. Three symmetric residuals.** There is a distinct test that uses redshifts alone. Suppose the exceptional galaxy is arbitrary and the other three values are independent normal draws of common shift and scale. Their two residual coordinates have uniform azimuth after conditioning on their mean and spread. More generally only the uniform-azimuth condition is needed at fixed attributes, cuts and weights. In x space the exceptional velocity defines one of four body-diagonal axes $d_i$. Write

$$Z_l(x)=\frac13\sum_j P_l(x_j),\qquad D_l(x)=\frac14\sum_i P_l(d_i\cdot x),$$

$$F_l=Z_l-\frac{P_l(1/\sqrt3)}{[1+3P_l(1/3)]/4}D_l.$$

For even degree l, $F_l$ vanishes along all four diagonals. The [addition theorem](https://dlmf.nist.gov/14.30#E9) then makes its mean around each circle of constant $d_i\cdot x$ zero. This remains true for any mixture of those circles. The first nonzero contrast of this form is at degree 12. Use $T=F_{12}/F_{12}(1,0,0)$, with denominator about 0.475286. Tight, separate pairs give $T\approx1$ but broad pairs can have small or negative T. It has no direct interpretation as a population fraction.

![Agreement and redshift-only harmonic](../figures/quartet_alignment.png)

*Both areas combined. Left, actual angular agreement, with the one-third prediction dashed. Right, shape score by R. Shading marks the 25° pair test and all spreads. Here and below bars show individual 95% t intervals. [Vector figure](../figures/quartet_alignment.pdf).*

| Pooled population | Agreement in the 25° pair cap | Mean C | Mean T, all | Mean T, large spread |
|---|---:|---:|---:|---:|
| CMASS | 40.43 ± 1.23% | 0.1065 ± 0.0184 | 0.0172 ± 0.0037 | 0.0330 ± 0.0071 |
| LRG low | 41.46 ± 1.20% | 0.1219 ± 0.0180 | 0.0102 ± 0.0036 | 0.0358 ± 0.0065 |
| LRG high | 43.75 ± 0.88% | 0.1563 ± 0.0132 | 0.0092 ± 0.0026 | 0.0199 ± 0.0042 |
| ELG transfer | 39.79 ± 0.68% | 0.0969 ± 0.0102 | 0.0022 ± 0.0018 | 0.0020 ± 0.0023 |

For the first three populations, all six C tests (all and large spread) pass one-sided Holm, largest p = 0.00170. The six T tests pass separately with two-sided Holm, largest p = 0.00497. These tests reuse the Z13 data. Regional and selection sensitivity matters. High-redshift LRG T on northern sky alone is only +0.0011 ± 0.0050. Requiring at least 2.5′ instead of 1.5′ on every edge gives T of +0.0055 ± 0.0067, +0.0036 ± 0.0061 and +0.0047 ± 0.0045, while C remains +0.062 ± 0.032, +0.147 ± 0.032 and +0.152 ± 0.021. Broadly similar C can coexist with different redshift shapes.

### A partial transfer to emission-line galaxies

We [froze six predictions](../research/quartet_elg_plan.md) before measuring ELG quartets. Three passed one-sided Holm. The others include a strong failure in the opposite direction.

| Forecast | Measured | Adjusted p |
|---|---:|---:|
| All, B > 0.12 | 0.1588 ± 0.0044 | $6.57\times10^{-16}$ |
| All, T > 0 | 0.0022 ± 0.0018 | 0.320 |
| All, pair-cap C > 0 | 0.0969 ± 0.0102 | $5.22\times10^{-18}$ |
| Large spread, B > 0.25 | 0.1914 ± 0.0053 | 1 |
| Large spread, T > 0 | 0.0020 ± 0.0023 | 0.400 |
| Large spread, pair-cap C > 0 | 0.0732 ± 0.0116 | $2.73\times10^{-9}$ |

For B in the large-spread sample the forecast threshold is 11 standard errors above the observation. This rejects the transfer of that moment amplitude. The underlying weight outside the uniform model may still be larger. The sign-resampling column in the tables is two-sided about the forecast value, so it flags the large negative discrepancy.

Excluding mean redshifts 1.28–1.36 around a [known spectroscopic artifact](https://arxiv.org/html/2405.16657v2) gives C of 0.0966 ± 0.0108. With all four spectra observed at tile multiplicity of at least three it is 0.0953 ± 0.0101. Requiring all six velocity differences to exceed 5 km/s gives 0.0959 ± 0.0102, a selection on the shape itself. With minimum 2.5′ separations C is 0.0739 ± 0.0159. The difference between pair and triple caps at 25° is 0.0728 ± 0.0114. These checks disfavor a result driven only by the identified redshift interval or observing multiplicity. The surveys differ in galaxy types, footprint, sampling density, redshift precision and projection probability. They share cosmic structure. This comparison cannot assign the difference in T to a single physical effect.


## What ACT adds

![Conditional ACT aperture y and cluster incidence slopes](../figures/quartet_response.png)

*Slopes on each score in a separate matched regression. The C comparison uses only pair-cap quartets. [Vector figure](../figures/quartet_response.pdf).*

Use ACT+Planck Compton y averaged over a 4.5′ disk minus the mean in its adjacent equal-area annulus, and an indicator for an [ACT DR6 cluster](https://arxiv.org/abs/2507.21459) within 3′ regardless of redshift. The survey contributes 415,322 eligible quartets after centroid cuts, across all four samples. For each regression, absorb exact intercepts for the combination of 6° cell, occupancy class, spread band and maximum edge below or above 6′. Add the [pre-specified controls](../research/quartet_plan.md) for geometry, redshift, spread, projection, survey weight and observing conditions. Only matched variation can constrain the slopes.

In the first three populations, the original y slopes per unit A are +0.0269 ± 0.0693, −0.0134 ± 0.0489 and +0.0327 ± 0.0338 in millionths. Catalog incidence changes are −0.347 ± 0.700, −0.699 ± 0.396 and −0.046 ± 0.282 percentage points. No baseline pressure, H response, cluster or temperature family passes. The same applies to the later tests using B, T and C in these populations and in the ELG comparisons. In ELGs the catalog comparison with C includes 338 matched quartets near 107 distinct clusters in 50 cells. A nondetection can reflect limited power or an imperfect spatial filter.

- Near an ACT cluster, unconditional mean B is 0.084, 0.041 and 0.163 for the first three populations versus 0.192, 0.213 and 0.218 elsewhere. Holding the optical controls fixed gives incidence changes per B of −1.19 ± 0.64, −0.75 ± 0.34 and +0.02 ± 0.17 percentage points. The smallest adjusted p is 0.178. The strong unadjusted differences cannot establish an independent connection with gas.
- At 2.5′ minimum separation, the y slope on A shifts to +0.203 ± 0.099 in CMASS and −0.142 ± 0.067 for low-redshift LRG. Changing to triple spectral deprojection changes the A slopes in the two LRG samples by −0.173 ± 0.062 and −0.155 ± 0.046 in millionths. These exploratory discrepancies involve many comparisons and maps of different bandwidth and noise. Further interpretation would require a direct spectral and beam test.

## Statistical and implementation checks

Use 6° cells for regional influences and exact refits after deleting each cell. The primary t approximations assume weak dependence between regions. Larger regions, staggered grids, resampled signs and comparisons with all members in the centroid cell test that premise only in part. Geographic grouping can leave residual dependence. Reported standard errors and p values are approximate. Multiplicity adjustments cover their named families, with no adjustment for the whole sequence of investigations.

- [Simulated surveys](../results/bound_simulation.csv) used 1,024 replicates, each with 120 regions and six fields per region. Each six-member field gives 15 quartets before cuts. For a 30% mixture attaining the bound, the 25° cap score averaged 0.3005. Individual-quartet 95% intervals covered the truth 66.3% of the time, compared with 95.4% for regions. With mixture labels shared between adjacent regions the regional coverage was 90.3%, rising to 94.5% after merging the correlated regions. For independent Gaussian members the finite-survey experiment gave −0.00024 ± 0.00096 in the 25° statistic, rising to +0.00518 ± 0.00088 without the edge buffer.
- [Selection models](../results/quartet_simulation.csv) and [single-exception tests](../results/exception_simulation.csv) reveal important degeneracies. Independent Gaussian velocities with respective dispersions 220, 220, 980 and 980 km/s, the like dispersions paired on the sky, give C of +0.624 and T of −0.0135. Two pairs separated by 1,400 km/s with internal width 240 km/s give T of +0.107, preserved after angular shuffling while C falls to +0.0028. Increasing the width to 480 km/s gives T of only +0.0024. These are examples, with no tuning to the survey observations.
- Checks include exhaustive spherical enumeration on small samples, agreement across all 24 permutations, quadrature about each outlier axis, analytic second moments, weighted regression with explicit intercepts, and numerical injection. Centroid apertures used the native sky grids. On 2,400 positions per population, quadrupling the quadrature order changed the 4.5′ y values by less than $2\times10^{-10}$ RMS in each. [First three aperture tables](../results/quartet_photometry.csv) and [ELG aperture table](../results/elg_quartet_photometry.csv).
- Use the [bounded reproduction procedure](../research/storage.md) with the checked Z1 tables and original map and catalog inputs. See [quartet geometry](../src/actx/quartet.py), [normalization](../src/actx/quartet_bound.py), [exceptional-member contrasts](../src/actx/quartet_exception.py) and [regional fits](../src/actx/quartet_fit.py).

| Measurement | Numerical results | Additional checks |
|---|---|---|
| Z13a | [Counts](../results/quartet_counts.csv), [estimates](../results/quartet_values.csv) | [Influence](../results/quartet_regions.csv), [larger regions](../results/quartet_geography.csv) |
| Z13b | [Mixture](../results/bound_values.csv), [ACT](../results/bound_response.csv) | [Influence](../results/bound_regions.csv), [larger regions](../results/bound_geography.csv), [ACT errors](../results/bound_response_geo.csv) |
| Z14a | [Counts](../results/exception_counts.csv), [estimates](../results/exception_values.csv), [ACT](../results/exception_response.csv) | [Influence](../results/exception_regions.csv), [larger regions](../results/exception_geography.csv), [matched fits](../results/exception_fit.csv), [ACT errors](../results/exception_response_geo.csv) |
| Z14b | [Counts](../results/elg_quartet_counts.csv), [estimates](../results/elg_quartet_values.csv), [differences](../results/elg_quartet_differences.csv), [ACT](../results/elg_quartet_response.csv) | [Influence](../results/elg_quartet_regions.csv), [larger regions](../results/elg_quartet_geography.csv), [matched fits](../results/elg_quartet_fit.csv), [ACT errors](../results/elg_quartet_response_geo.csv) |

[Follow-up on disjoint differences](disjoint.md) tests sign cancellation with unequal scatter and shows how the joint spread cut can affect such a test.
