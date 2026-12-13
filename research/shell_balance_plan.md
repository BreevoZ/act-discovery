# Z20 · Separating radial imbalance from an apparent direction dependence

After cba459f. [Z19](shell_motion_plan.md) shows that changing the source tracer can reverse the sign of the optical odd–even correlation. The [source preference](../results/shell_preference.csv) was found after inspecting the ACT fits. We now ask how strongly those findings depend on near and far source counts and on repeated use of the same source in a quadratic diagnostic. The following predictions precede the new reductions. The old maps and much of the optical structure are known. There is substantial reuse of data and choices.

Line-of-sight asymmetry can have ordinary selection, evolution, geometrical and dynamical causes. See [Bonvin, Hui & Gaztañaga](https://arxiv.org/abs/1309.1321) and [a DESI forecast](https://academic.oup.com/mnras/article/525/3/4611/7251503) for related **two-point** work. This is a different, conditional count statistic. The pair terms below involve up to three galaxies. Neither a relativistic dipole nor a violation of spatial parity follows from an imbalance. We aim for a diagnostic and quantitative bias test.

## Fixed target and catalog

Use the four Z19 samples, source classes, sky regions, unit weights, radial intervals and primary transverse exclusion of 12 in comoving $h^{-1}$ Mpc. For target i and source-class and absolute radial-bin combination h=(g,k), keep the two signs separately. Let $W_{ij}=\sum_{a\ge1} w_{ak}u_{ija}$, with precisely the [nested angular coefficients](shell_motion_plan.md). This includes negative reference contributions at large transverse distance. Let $m_s$ count sources of sign s within h at $R\ge12$, including R beyond 70, $L_s$ sum W and $Q_s$ sum its square over them. A plus denotes sources in front. Unless marked, sums over h are implicit in fields defined on i.

Define raw odd $O=\sum_h (L_+-L_-)$ and even $E=\sum_h (L_++L_-)$. Check both against Z19. In $OE$, the terms with the same source are $\sum_h (Q_+-Q_-)$. All remaining terms use two different sources on the same side, since the opposite-side terms cancel. Report these contributions separately. Raw targets have no fitted trends in these optical products.

## A conditional contrast

Write $\mu_h=(m_+-m_-)/(m_++m_-)$, zero for empty h. Define

$$
O_\mathrm{bal}=O-\sum_h\mu_h(L_++L_-)=\sum_h H_h(\bar W_+-\bar W_-),\qquad
H_h=\frac{2m_+m_-}{m_++m_-}.
$$

Zero the contrast when either direction is empty. Conditional on all W, strata and counts, assigning signs uniformly within each h gives expectation zero for $O_\mathrm{bal}$ even at fixed E. Its variance is the sum over h with m>1 of $4m_+m_- \sum_j(W_j-\bar W)^2/[m(m-1)]$. This is a reference for testing code. Galaxies are clustered and the sign assignments around different targets are dependent. Use regional uncertainty throughout.

To remove the unequal sampling variance of the two sides in a second statistic, restrict each h to at least two sources on **each** side. For sign s set

$$
D_s=\left(\sum_h H_h L_s/m_s\right)^2-
\sum_h H_h^2\left[(L_s/m_s)^2-\frac{L_s^2-Q_s}{m_s(m_s-1)}\right].
$$

Within h the second term replaces a squared sample mean by the average product over ordered, distinct sources. Across h all sources were already distinct. The difference $D_+-D_-$ has zero conditional expectation under the same sign reassignment. It need not vanish if the two sides differ in clustering, selection or relative velocities, even after controlling broad counts. A conditional null of zero is weaker than exchangeability. Check exhaustive small examples and alternatives with identical angular laws, unbalanced m, and changing coherence.

## Background estimate and variants

Compute separate predicted fractions $\mu_\mathrm{ext}$ using the empirical radial histogram of **all other 6° regions**, for each reference catalog, cap (NGC or SGC) and source class. Use exact interval counts at the true target distance, omitting the entire target region. When no such reference exists set the prediction to zero and record the frequency. This estimate can capture global selection and evolution but misses local structure. Evaluate $O_\mathrm{ext}=O-\sum_h\mu_\mathrm{ext}(L_++L_-)$. Treat this as a forecast with a shared optical template, conditional on the catalogs. Use the original four radial bins. Also rerun local sign balance with each of the four split at its midpoint, retaining the same parent weight. The original target sample, geometry and angular weights stay fixed.

## Comparisons

* Compare external-source raw OE, diagonal term, distinct term, $O_\mathrm{bal}E$ and $O_\mathrm{ext}E$. Normalize all by the same pooled $\sqrt{\sum O^2\sum E^2}$ within a target sample. Use regional influence including denominator changes and a pooled t reference. Test whether the externally predicted part $(O-O_\mathrm{ext})E$ points in the Z19 direction (red high −, blue high +, red low +, BOSS low −). Holm four one-sided. Magnitudes were unknown, test the sign even when the raw result differs from Z19 projection. Also report the balanced result and the share assigned to each term with paired errors.
* Test the raw sum of $D_+-D_-$ against zero for each of the four cross directions, Holm four two-sided. Quote as a fraction of the positive sum of squared uncorrected balanced-side means before diagonal correction. Use 6° t errors and check 18° and alternate grids and regional signs. The directions share sky. Same-tracer results, midpoint splits, environment, edge and model diagnostics have no additional discovery status.
* For the ACT slopes, project the three odd fields separately off exactly the same target trends as Z19 (including the variant with split bins). Compare the component removed at fixed original normalization to the change when renormalizing each residual to unit RMS. The two latter effects can differ. Revisit the four Z19 nominal temperatures, the thermal and CIB maps, the paired LRG source preference on B and T, and the stricter mask. For the preference at fixed normalization test whether the **removed** part from local sign balance differs from zero over B,T × 1.5′,2.1′, two-sided Holm four. Use target counts and merge contributions from the same areas. Sensitivity to shared optical weights remains. These adjustments can remove true flows as well as contaminants. A numerical shift alone does not identify its origin.
* Preserve the known Z19 positions, including low-redshift coverage losses. No new maps or survey transfer. Check earlier unadjusted stacks before drawing conclusions. Follow up genuine positive or negative surprises with falsification, including disjoint areas or mock catalogs if informative.
