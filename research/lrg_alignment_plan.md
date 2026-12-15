# Z144 · Redshift structure of the extra response around ACT clusters

15 December 2026. [Z143](../reports/lrg_parent.md) found a larger local completeness effect with sightlines inside 10′ of catalogued ACT clusters retained. This motivates the following conditional analysis. The cluster locations were selected on related microwave maps. A high field near a cluster cannot independently validate a y detection. We test whether weighting favours alignment even at very different redshifts. No WH24 data and no new downloads.

## Accounting

Start with all 1,129,415 LRGs and 7,383,531 randoms from the cluster-inclusive sample in Z143, preserving each population's full-sample local means and normalized initial weights. Among centres within 10 arcmin of the nearest cluster, split by angular distance up to 2.1′, from there to 5′, and 5′ to 10′ (outer edges inclusive). Classify by $d=(z_{\rm object}-z_{\rm cl})/(1+z_{\rm cl})$. Redshifts are compatible for $|d|\le0.02$, intermediate up to 0.10 and well separated beyond that, with the latter split by sign. Use the adopted catalogue redshift. Check spectroscopic clusters separately, the release describes redshiftType and notes that PublicSpec can include DESI in [Aguena et al.](https://arxiv.org/html/2507.21459v2). Examine multiple nearby clusters and extreme weights.

For an indicator H the local change in probability is $L(H)=\sum_i(u_i-1)H_i/N$. The contribution to a map change is $L(HF)$. This convention takes zero compensated field as the origin. Compare to subtracting a fixed reference level times L(H). Compute these terms for each population, then subtract R. A large probability change at small radii can matter greatly for y even if the average weight has little geographic dependence. Use $10^{-9}$ for y and parts per million of the entire initial population for probability shifts.

For a single population with inside fraction q and local changes D, the exact identity is
$$
D_{\rm all}-D_{\rm outside}
=L(1_{\rm in} F)-qD_{\rm outside}+
N^{-1}\sum_{\rm outside}(u_{\rm all}-u_{\rm outside})F_i.
$$
Recompute local weights separately outside the cluster mask. Assess the last term by independent summation or algebra using verified totals. Use the same bookkeeping at randoms even though their redshifts and associated weights come from sampling. A contribution at separated redshift can reflect projection, foreground selection or redshift errors. No claim of causal association with cluster gas.

## Tests

At radius ≤2.1′, predict positive galaxy less random changes L(H) and L(HF) in each of two classes, compatible and well separated (both signs pooled). Use the standard 2.1′ compensated field. Test the **four** predictions with a single two-sided simultaneous interval construction, spatially paired across fields, radio states, masks and populations, using the 19,999 two-region draws and seven grids of Z143. Only lower limits above zero support a prediction. Geometry and y are correlated. This is a targeted follow-up of a known net effect. Check both signs of d, intermediate redshifts, resolved versus projected association, sensitivity to one cell and to radio and spectral constraints descriptively.

Do not infer significance of clustering around the cluster positions from the uncertainty of the microwave field alone. Extend to independent cluster selection only after measuring this sample. Record paired omission and mask sensitivity. Keep input and monitoring rules of [Z143](lrg_parent_plan.md).
