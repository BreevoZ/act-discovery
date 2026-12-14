# How much row interpolation error would undo the phase result?

14 December 2026 · [Interval plan](../research/act_filter_interpolation_plan.md) d04f360 · [Held-pixel plan](../research/act_filter_rowcheck_plan.md) 645fe6f · [Original experiment](act_filter_alias.md) · [Constrained fit](act_filter_robust.md)

On the smoothest ACT y product, grid shifts at fixed sky locations account for 76.56% and 74.47% of the original fitted output power. **To reduce these shares to 50%, the maximum interpolation error must be at least $2.71\times10^{-9}$ and $2.34\times10^{-9}$ in dimensionless y**, even allowing the output corrections at different sites and phases to vary independently.

## An exact threshold in an interval model

Freeze training. For site i and phase j, let $Y_{ij}$ be a measured output, $d_{ij}$ its kernel's sum of absolute pixel weights and e a uniform bound on the error in any one translated pixel. Include beam normalization, the full dual matrix, the local derivative and the application of the actual fitted coefficients in the kernel. Recompute for all 15,977 sites and eight phase settings. An output consistent with these errors is in $I_{ij}=[Y_{ij}-e d_{ij},Y_{ij}+e d_{ij}]$. Allow every value in every interval independently. Shared pixels or spatial regularity can constrain the corrections more.

Keep the original weights $w_i$, equal per anchor and split among its usable test positions. Use bars for means over phases. For an array z of corrected outputs with positive mean square, testing the phase variance fraction f against a target g is equivalent to testing the sign of
$$
 Q_g(z)=\sum_i w_i [(1-g)\overline{z_i^2}-\bar z_i^2] .
$$
For a decrease from $f>g$ minimize $Q_g$ separately at each site. Write $-\bar z_i^2$ as the minimum of $t^2-2t\bar z_i$ and substitute $t=(1-g)u$. Minimizing first over $z_{ij}$ clips u to each interval. The remaining objective at one site is
$$
 (1-g)\left(\frac{1}{8}\sum_j\operatorname{dist}(u,I_{ij})^2-gu^2\right).
$$
Sort the 16 endpoints. Between them the objective is quadratic, with continuous first derivative and strictly convex tails. Compare bounded quadratic minima on the positive-curvature intervals. A concave interval has its minimum at an endpoint, and a flat minimizing interval extends to a convex piece at one of its ends.

For an increase from $f<g$ maximize the original expression. It is convex in each single variable for $g\le7/8$, so a maximizing vertex exists. Check all 256 vertices at every site. Both optimizations have nested feasible sets as e increases. Bisect until the target is bracketed and verify an admissible array of nonzero norm at the upper endpoint.

A second, simpler bound uses the angle of the measured array to the space of phase-constant rows in the weighted RMS norm. The angle is $\arcsin\sqrt f$. The nearest ray making an angle $\arcsin\sqrt g$ to this subspace lies at a distance of at least
$$
 \sqrt{\sum_i w_i\overline{Y_i^2}}\,
 |\sqrt{f(1-g)}-\sqrt{g(1-f)}| .
$$
An admissible correction has norm no larger than $e\,G$ for $G^2=\sum_i w_i\overline{d_i^2}$. Divide by G for a lower bound on e. [Implementation](../src/actx/act_filter_interpolation.py) · [Independent enumeration of faces](../tests/test_act_filter_interpolation.py).

|Area|Filter|Measured f|Target|G|Angle bound|Interval threshold|
|---|---|---:|---:|---:|---:|---:|
|North|M|0.76558|0.50|39.88|2.107|2.712|
|South|M|0.74469|0.50|39.58|1.813|2.339|
|North|A|0.01035|0.05|9.72|118.46|134.35|
|South|A|0.00807|0.05|9.72|116.72|130.37|
|North|V|0.00976|0.05|8.62|130.09|146.97|
|South|V|0.00779|0.05|8.64|126.32|140.73|

The last two columns use $10^{-9}$ in y. The [stored values](../results/act_filter_interpolation_main.csv) instead use $10^{-6}$ for amplitudes. M is the original fit, A the normalized aperture and V the response-constrained fit. The original 12-point and 16-point reconstructions change the measured f by less than $5\times10^{-10}$. They share samples.

## A uniform bound under a band assumption

Restrict a degree-L spherical polynomial to a meridian. Each Cartesian monomial of degree at most L restricts to a product of at most L sines and cosines of the angle, hence the restriction is a trigonometric polynomial of degree at most L. Let B bound its absolute value on the whole great circle. By the [trigonometric Bernstein inequality](https://arxiv.org/abs/1903.10801), the derivative of order $2m$ with respect to pixel coordinates is bounded by $(L h)^{2m}B$, $h=\pi/21600$. For Lagrange interpolation on $1-m,\dots,m$ the error anywhere on $[0,1]$ is bounded by $E_L B$ where
$$
 E_L=\frac{(Lh)^{2m}}{(2m)!}\prod_{j=0}^{m-1}(j+1/2)^2.
$$
The product of distances has factors $(x+j)(1+j-x)$, each largest at the midpoint. The sum of absolute interpolation weights also peaks there. Pairing nodes $-j$ and $1+j$ gives their combined absolute weight as the product with factor j omitted, multiplied by $(2j+1)/[(m-1-j)!(m+j)!]$.

For 16 points the maximum sum is $\Lambda=1.71838$ and $E_{4000}=5.161\times10^{-10}$. If a remaining term is bounded by r at native and evaluated pixels, an error limit is $E_L B+(1+\Lambda)r$. For illustration take $B=10^{-3}$ in y, giving a contribution of $5.161\times10^{-13}$. Then any r below $8.60\times10^{-10}$ suffices in both regions to preserve the three qualitative classifications in the table. The same B with **no** remainder still passes at 6,000. At 11,000 the argument gives no assurance. [Order and mode checks](../results/act_filter_interpolation_modes.csv) · [Sensitivity to assumptions](../results/act_filter_interpolation_limit.csv).

## A measurable challenge to the band assumption

A bound on a continuous function does not identify what happened between samples. Test actual values on the released triple-deprojection product. For every use of a native pixel in the filter disk, withhold that pixel. Estimate it from the same column using (i) the eight nearest other rows on either side, (ii) twelve on each side or (iii) the 12 nearest rows with parity opposite to the target. The last case has twice the spacing. There are 1,426,889 northern and 1,751,600 southern pixel uses, including repeats. All contributing taps pass the two mask rows. Each case uses the full original set of sites.

|Check|North peak|South peak|North RMS|South RMS|
|---|---:|---:|---:|---:|
|Withhold, 16 neighbors|18.44|17.93|1.579|1.525|
|Withhold, 24 neighbors|19.80|20.43|1.740|1.681|
|Withhold, opposite parity|173.10|169.86|40.324|35.276|
|Shifted, 24 consecutive|0.330|0.387|0.0246|0.0238|
|Shifted, 12 even|172.83|169.83|28.659|25.073|
|Shifted, 12 odd|170.68|164.01|28.668|25.081|

All amplitudes in this table are in $10^{-12}$ in y. The first three rows compare to observed values. The last three compare to the earlier interpolation on eight new grids with 11,416,451 and 14,017,585 pixel uses. They measure sensitivity to the interpolation rule. The largest discrepancy is below 7.5% of the smaller fitted threshold. For the withheld test with 24 neighbors the interpolation bound uses $(12!)^2/24!$ times $(4000h)^{24}$, or $8.36\times10^{-13}$ times B. With the illustrative B the measured deviations greatly exceed it. In this model any residual, **including numerical errors in the stored pixels**, must attain at least $3.19\times10^{-12}$ and $3.29\times10^{-12}$ in the two areas. Subtract the modeled bound from each peak and divide by one plus the sum of absolute prediction weights. This challenges exact truncation of the tabulated values. The ACT release specifies an [effective scale](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html).

For each shifted grid reconstruct from only global even native rows and from only odd native rows. The estimates use disjoint input pixels, with the same original fits, positions and geometry. The largest change in f across the three filters and these variants is $5.70\times10^{-6}$ or less. Increasing the original stencil length to 24 changes f by less than $10^{-9}$. The measured phase dependence survives. This does not preclude undetected structure between pixels.

[Pixel comparisons](../results/act_filter_rowcheck_pixels.csv) · [Filtered outputs](../results/act_filter_rowcheck_outputs.csv) · [Implementation](../src/actx/act_filter_rowcheck.py) · [Barycentric and parity checks](../tests/test_act_filter_rowcheck.py).

## Reproduction

Use the original [translations](act_filter_alias.md), [Z122 fits](act_filter_robust.md), triple map and masks. Check [Windows protection](../research/storage.md) first. The larger masks and all gridded comparisons use bounded batches. The only persistent new numerical products are five small CSV files.

~~~bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 112 -- bash scripts/reproduce.sh \
    act_filter_interpolation act_filter_rowcheck act_filter_paper
~~~

The five CSV files and [19-page paper](act_filter_paper.pdf) reproduced byte for byte at 32b9be0. All 1,621 tests passed. Next [test the precision of the strict band model](../research/act_filter_precision_band_plan.md).
