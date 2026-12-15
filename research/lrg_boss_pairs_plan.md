# A check with both members of close angular pairs observed

15 December 2026. Supplement to [Z151](lrg_boss_plan.md). The real CMASS close-pair weight raises the standard microwave mean. This result is known. The change alone cannot tell whether weighting improves recovery of a target mean. We can test this logical distinction on a subset with both signals measured. This supplementary design precedes measurement of the pairs.

## Fixed catalogue and intervention

Use the same 272,632 accepted BOSS positions as Z151. Treat this observed set as a **known finite population** with target mean $\mu$. Join all positions in the two original CMASS catalogues, before redshift and sky cuts, within 62 arcsec on the sphere. Use isolated two-vertex components in that graph, requiring both endpoints in the known population, in the same cap and 6° cell, with both close-pair and redshift-failure weights equal to one. No pair may share a galaxy. Isolation refers to the released CMASS entries only. Other members of the known population stay in the calculation as singletons.

Hide one member of each selected pair. Compare an equal mean of the visible sites with the mean obtained by counting each surviving pair member twice. Use global weights for this experiment. There are no survey randoms, no sector normalization and no correction for earlier missing targets. This intervention is artificial. In DR12 the true collision groups and transfers can be more complex than isolated pairs, and observable pairs are selected. The exercise tests the effect of a known missingness mechanism on a measured profile. It cannot calibrate the real missingness mechanism.

## Calculation

Let $N$ be the known population size, $P$ the pair count, $m_i$ and $d_i$ the pair midpoint in field value and signed difference, and $s_i$ the sign specifying the retained member. Set

$$
 A=\sum_i(m_i-\mu),\qquad S=\sum_i s_i d_i,\qquad D=\sum_i |d_i|.
$$

The errors in the visible and doubled means relative to the known target are $(-A+S/2)/(N-P)$ and $S/N$. Under independent fair retention the second is unbiased by algebra. The empirical prediction is positive $A/(N-P)$ on the standard 2.1′ $y$ aperture. Also predict a smaller conditional root mean square error for doubling, computed exactly using $\mathrm{var}(S)=\sum_i d_i^2$. For a joint sky diagnostic compare the two signed margins, the mean shortfall and the reduction in root mean square error. Require both lower limits above zero on the primary 6° grid using two-sided simultaneous 95% intervals, recomputing both targets on 19,999 whole-cell draws within the two regions of Z151 (seed 1518207). Retain all six alternative partitions and flag more than 1% unsupported draws. The conditional calculations keep this sky fixed. The bootstrap asks how stable those calculations are under changes in the sky mix.

## Sensitivity to a preferred survivor

If within-pair retention odds are bounded between $1/\Gamma$ and $\Gamma$, then $|\mathrm{E}S|\leq \rho D$ with $\rho=(\Gamma-1)/(\Gamma+1)$. This is sharp when selection can follow the sign of each measured field difference. Report the threshold at which doubling ceases to guarantee a smaller absolute **bias** for every allowed mechanism. For $D>0$ and $A\ne 0$ the critical $\rho$ is $|A|/[(1.5-P/N)D]$, valid up to one. Check both endpoints and the interior, including a crossing at equality, against brute enumeration on small arrays. The threshold concerns expected errors, distinct from a bound on mean square error. The odds device follows the sensitivity tradition in [Rosenbaum 1987](https://doi.org/10.1093/biomet/74.1.13). Here we bound two means, without assigning treatment or using a permutation test.

Also show known biases for retaining the brighter member by catalogue i-band model flux or the lower-redshift member, with fair ties. Give cap results, all four microwave products and contributions of pairs separated by more than $0.10(1+\min z)$ in redshift. These are descriptive diagnostics. Reconstruct the earlier global and per-cell levels and check the nearest angles independently. Keep only cell or catalogue summaries, with no survey download. Use the [guarded environment](storage.md).

See [Reid et al. 2016](https://doi.org/10.1093/mnras/stv2382) for collision groups and [Guo, Zehavi and Zheng 2012](https://doi.org/10.1088/0004-637X/756/2/127) for the use of observed overlaps in galaxy two-point statistics.
