# Z14a · Is the quartet signal consistent with three similar galaxies and one exceptional spectrum?

13 December 2026, 07:47 UTC, after ccf2a64. Known [Z13a](quartet_plan.md) and [Z13b](quartet_bound_plan.md) statistics on ACT-selected and northern sky include angular matching overall and in broad H and R bins, signed P6, and frequencies close to pair or triple directions. No high-degree harmonics or matching rates conditional on a cap measured yet. No ELG quartet results. Reuse the Z13a–b definitions and initial weights. This phase tests symmetries on selected spectra and does not identify membership.

[Interlopers in projected phase space](https://arxiv.org/abs/1003.0033), their [treatment in cluster dynamics](https://arxiv.org/abs/astro-ph/0606579) and [velocity modeling with halo simulations](https://arxiv.org/abs/2204.13131) motivate asking whether just one exceptional redshift per quartet could explain earlier results. No interloper label is required. For example a fourth object could be a central galaxy with a different velocity law. There are two separate nulls.

## Angular test allowing an exceptional member

At fixed four angular positions, allow an arbitrary choice of one exceptional position and velocity. Condition on the other three observed velocities as an unordered multiset. Require only that they be exchangeable over the remaining three positions, conditional on all selection and weights. The three ways of pairing the exceptional member with a companion act transitively on the three possible pair splits. Thus the permutation mean of A and the excess probability of picking the winning split in Z13a are zero even with this arbitrary exception. This follows for **every** unordered redshift pattern and even if the position of the exception depends on the environment. This insight arose after observing the Z13 outcomes.

For the new test require proximity of $x=q/R$ to a signed coordinate axis in redshift space (two similar pairs) within 25°. This is the cap of the three possible axes combined. The winning split is unique there. Let $C=(3I_{\rm win}-1)/2$ where the indicator counts whether the angular matching also wins in redshift, sharing angular ties. Since C is bounded above by one, $E[C]$ is also a lower bound on the weight outside the one-exception exchangeable family in this conditional sample. It does not imply that one or more galaxies in a particular quartet are interlopers. Two pairs with different internal velocity scales could give a positive result.

## Shape test allowing an arbitrary exceptional velocity

Suppose the other three velocities are independent Gaussians with a common shift and scale (both free between quartets), with the fourth arbitrary. A sufficient generalization is uniform residual azimuth of the three around their mean given their spread, the exception and observed attributes used in selection. This property must hold after conditioning on the cuts, weights and environment. In contrast space the exceptional value defines one body diagonal $d_i$ of the cube, given by column i of the contrast matrix divided by its norm. Conditional on its projection on this axis, x is uniform in azimuth. Even a mixture of such axisymmetric laws, with arbitrary polar angles and arbitrary outlier assignments, has the following zero moments.

For even l form $Z_l(x)=\sum_{j=1}^3 P_l(x_j)/3$ and $D_l(x)=\sum_{i=1}^4 P_l(d_i\cdot x)/4$, and set

$$F_l(x)=Z_l(x)-\frac{P_l(1/\sqrt3)}{[1+3P_l(1/3)]/4}D_l(x).$$

The [spherical harmonic addition theorem](https://dlmf.nist.gov/14.30#E9) gives the azimuthal mean of $P_l(a\cdot x)$ about $d_i$ as $P_l(a\cdot d_i)P_l(x\cdot d_i)$. Since $F_l(d_i)=0$, its azimuthal mean is zero whatever the exceptional velocity. Its value at any coordinate axis is

$$K_l=[1+2P_l(0)]/3-P_l(1/\sqrt3)^2/([1+3P_l(1/3)]/4).$$

For l=4,6,8,10,14 this vanishes and the combination is identically zero. For l=12, $K_{12}=0.475286$ approximately. The primary statistic is $T=F_{12}/K_{12}$, which equals one for two perfect pairs. Use two-sided tests. It can change sign as pair widths grow and cannot be directly interpreted as an abundance. As a secondary test average $F_l$ with weights $(2l+1)\exp[-l(l+1)(0.10)^2/2]$ for l from 12 to 36 in steps of two, omitting 14, and divide by the weighted sum of $K_l$. This smooths a localized excess around axes while retaining the cancellation. Also record the separate l=16 and 18 contrasts. Under isotropy $E F_l^2=K_l/(2l+1)$.

## Measurements

- Use the same selected members, radial and angular limits, local counts and weights as the previous phases. Keep the ACT and north areas separate for comparisons. Use **both areas pooled by original quartet weight** for each of CMASS, DESI low and DESI high as the primary area. Keep all contiguous 6° regions distinct between footprints. For testing use shared-area scores, t tails, regional sign checks, exact single-region deletions and coarser errors as before.
- One family tests positive C in the 25° pair cap, over all R and separately at $1500\le R<2500$ km/s, Holm over two bands by three samples. The second tests nonzero T with two-sided Holm over those same six cases. T uses **all** shapes. Check the 15° and 20° pair and 25° triple caps for C. Check T within each footprint, R band, singleton-density sample $m=4$, higher m, wide angular selection and unit weights. Include A and the C comparison in the full population as references. Examine C using only the nearest angular pair and its angular complement, and independently the least compact matching as secondary contrasts.
- On original ACT sky regress 4.5′ y and ACT catalog incidence within 3′ on T (all shapes), and on C in the 25° pair cap, using the Z13a exact strata and other controls. Exploratory two-sided Holm for 12 tests. Include source and spectral controls as recorded in the previous tables. Do not select an aperture from the results.
- Validate a conditional uniform circle for every possible outlier label, exact six-way permutations, analytic second moments and injections. Stress-test unequal dispersions, common non-Gaussian member distributions, two pairs, finite redshift resolution, and tight redshift cuts. Distinguish the two nulls. A positive angular association need not imply two physical systems, and T can fail to distinguish broad alternatives even with many spectra.
- **Hold out DESI ELGs** for a later prediction, using only pre-existing data and valid Z1 spectroscopy. Do not access new public survey data. Keep the cold archive and previous files. Use the [host interlock](storage.md).
