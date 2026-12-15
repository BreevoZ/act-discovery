# Redshift-separated cluster alignments contribute to the ACT stack

15 December 2026 · Z144 · [Design](../research/lrg_alignment_plan.md) 9b637e6 · [Measurement](../src/actx/lrg_alignment_sums.py) a59ff77 · [Inference](../src/actx/lrg_alignment.py) 87d0710

**Weighting by local completeness increases the representation of LRG sightlines within 2.1′ of ACT clusters at very different redshifts.** The change after survey random subtraction is 269 [192, 347] per million initial sites. Their contribution to the galaxy less random Compton-y change is 1.397 [0.974, 1.819] in $10^{-9}$. The intervals refer to the full selected population and include all four pre-specified contrasts. The contribution is largely from red galaxies behind lower-redshift clusters. This result is conditional on microwave-selected cluster positions. It does not identify the physical origin of all the flux within those apertures.

![Restoring the cluster population, change in representation inside 2.1 arcmin and its contribution to the y shift at compatible and separated redshifts](../figures/lrg_alignment.png)

[Vector](../figures/lrg_alignment.pdf) · [Plotting code](../src/actx/lrg_alignment_figures.py) 4ec26dd. The four squares in b and c have joint intervals. Grey points split the separated class by redshift order. All circular marks show 1.96 spatial deletion errors. In d the PublicSpec exclusion is a further subset of spectroscopic clusters, while the single-cluster, radio and clipping checks are separate changes to the full selection.

## A probability and a field

Retain all 1,129,415 LRGs and 7,383,531 randoms of the [cluster-inclusive parent](lrg_parent.md). Use local completeness $u_i=C_i/\bar C_h$ within the original cell, exact tile count, tile coverage fraction, cap and redshift tenth. The two populations have their own normalization. For any indicator H define $L(H)=\sum_i(u_i-1)H_i/N$ in each, and subtract randoms unless stated. Use $L(HF)$ for their contribution to the change of a compensated 2.1′ signal F on the [ACT–Planck DR6.02](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) Compton-y map. We give probability changes per million sites and microwave contributions in $10^{-9}$ of y.

Use the angularly nearest [ACT DR6 cluster](https://extragalactic.phys.wits.ac.za/act-dr6-clusters/v1.0/) and its adopted redshift. Define $d=(z-z_{\rm cl})/(1+z_{\rm cl})$. Compatible means $|d|\le0.02$, intermediate $0.02<|d|\le0.10$, separated $|d|>0.10$. The separated class includes foreground clusters for $d>0.10$ and background clusters for $d<-0.10$. Positive d means a galaxy farther away in redshift. No claim of membership follows. The catalogue has 4,133 spectroscopic and 5,907 photometric redshifts. The [catalogue paper](https://arxiv.org/html/2507.21459v2) identifies several sources including DESI in PublicSpec.

|Centre within 2.1′|Change per million, joint 95%|Contribution to y change, joint 95%|
|---|---:|---:|
|Compatible redshifts|928.5 [788.5, 1068.5]|5.386 [4.446, 6.325]|
|Separated redshifts|269.3 [191.7, 346.9]|1.397 [0.974, 1.819]|

[Four contrasts](../results/lrg_alignment_test.csv) · [Covariance](../results/lrg_alignment_cov.csv). Whole cells enter jointly in 19,999 resamples within two RA regions. The primary maximum standardized absolute error has a 95th percentile of 2.426. All four comparisons reach the simulation floor of 0.00005. Across seven geographic grids the smallest lower limits for separated positions are 176.9 per million and 0.950 in y. These are related statistics and repeat on the same survey. Bootstrap tails do not include a penalty for choosing to investigate this field of questions after previous analyses.

## An excess built from two directions

|Cluster in relation to LRG|Equal-weight excess per million|Change per million|Equal y contribution|Change in y contribution|
|---|---:|---:|---:|---:|
|Foreground|112.2 ± 47.6|218.8 ± 28.0|0.607 ± 0.230|1.158 ± 0.156|
|Background|−51.4 ± 23.5|50.4 ± 15.0|−0.246 ± 0.080|0.239 ± 0.072|
|Both separated|60.8 ± 55.7|269.3 ± 32.0|0.360 ± 0.254|1.397 ± 0.174|

[Components and omissions](../results/lrg_alignment_effects.csv). These are absolute contributions with one paired deletion error. Among LRGs the separated probability is initially 2,111.7 per million versus 2,050.9 among randoms. It rises by 272.0 at LRGs and 2.8 at randoms. The foreground probability excess becomes larger while the background deficit moves close to zero. The underlying number of possible pairs and their selection functions differ between redshift orders. Raw changes in these two rows do not determine which configuration has the stronger fractional response. The data do not establish the true association rates for the missing spectroscopic targets.

## How much of the net change is a proximity term?

Let I mean separation at most 10′, let q be its unweighted fraction and let $D_{\rm out}$ be a change recomputed after removing those positions. For a single population,
$$
D_{\rm all}-D_{\rm out}=L(IF)-qD_{\rm out}
+\frac{1}{N}\sum_{i\notin I}(u_i-u_{i,\rm out})F_i .
$$
The complete and restricted samples normalize weights separately. Compute these terms separately for LRGs and randoms and subtract. The [net increase](../results/lrg_alignment_budget.csv) of 7.854 ± 0.531 consists of

* 8.600 ± 0.545 from all positions within 10′, including 8.29 within 2.1′, 0.036 at 2.1–5′ and 0.273 at 5–10′.
* −0.760 ± 0.055 from the changed denominator.
* 0.013 ± 0.046 from the change in local means outside.

Errors are correlated. Restoring the cluster region also restores its contribution at randoms. In the first term the assigned field origin matters. [Subtracting the initial mean](../results/lrg_alignment_origin.csv) of each population instead changes the inner separated estimate from 1.397 to 1.388. The total change over a population is independent of this shift.

## Falsification checks for separated redshifts

|Additional condition within 2.1′|Change per million|Contribution to y change|
|---|---:|---:|
|Spectroscopic cluster redshift|216.6 ± 28.0|1.120 ± 0.167|
|Also exclude PublicSpec|164.1 ± 22.5|0.771 ± 0.128|
|Only one cluster within 10′|243.8 ± 30.3|1.261 ± 0.165|
|NVSS clear within 126″|111.1 ± 19.3|0.534 ± 0.095|
|Cap C at 3 throughout|186.7 ± 23.3|0.985 ± 0.126|
|C≥3 positions alone|135.5 ± 29.6|0.835 ± 0.163|

The denominator stays fixed for every restriction. Capping C recalculates the stratum means. The last row credits only one side of a weighting change. Differences in the other rows can be driven by the number of centres retained. The separated, inner y contributions in the NGC and SGC catalogues are 1.339 ± 0.220 and 1.478 ± 0.282. Single and triple infrared constraints give 1.360 ± 0.171 and 0.791 ± 0.127. The corresponding tSZ-deprojected temperature contribution is −0.183 ± 0.424 nK. These are pointwise checks, with no lower bound on residual foregrounds.

ACT cluster selection depends on microwave data and optical confirmation. Conditioning on those centroids can enhance a microwave contribution for purely statistical reasons. Distinct redshifts can coexist because of fibre competition, chance alignments, magnification, changed spectroscopic selection or errors in cluster counterparts. [Z145](../research/lrg_xray_plan.md) tests the signs at X-ray-selected positions beyond the ACT exclusion.

## Reproduction

Start at [Z143](lrg_parent.md#reproduction) with the [live storage monitors](../research/storage.md). Probability columns are fractions. Multiply by a million. For y and temperature multiply by 1,000 to obtain report units.

~~~bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh \
    lrg_alignment_sums lrg_alignment lrg_alignment_figures
python -I -S -B scripts/guarded.py --reserve-mib 192 -- python -m actx.lrg_alignment_sums --rebuild
~~~

[Audit](../results/lrg_alignment_audit.csv) · [Geometry and classification tests](../tests/test_lrg_alignment_sums.py) · [Algebra](../tests/test_lrg_alignment.py). Within 10′ are 82,806 galaxies and 487,111 randoms. Independent direct sums for the change of local means outside agree at LRGs within $7\times10^{-10}$ in grouped file units. At randoms the same term uses the difference of verified sums so no second full random map pass is needed. Both populations recover the earlier unweighted inside sums to better than $8\times10^{-11}$ in the stored units.
