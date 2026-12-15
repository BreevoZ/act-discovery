# Smaller offsets from ACT centres predict much of the excess microwave response

15 December 2026 · Z147 · [Plan](../research/lrg_orbit_plan.md) 0857cb6 · [Positions and angles](../src/actx/lrg_orbit_sums.py) 5c78e81 · [Inference](../src/actx/lrg_orbit.py) 5b3e7a7

**At separated redshifts the weight increment favours positions nearer the centre.** A constant central mean per redshift order leaves a residual of 0.449 on the angularly supported sample. Stratifying the mean by angular distance accounts for 0.302 [0.185, 0.420]. The contribution associated with the particular direction to the LRG or random site is 0.012 [−0.061, 0.085]. The data still allow a substantial difference between systems at the same binned distance. Changes in Compton y are given in $10^{-9}$ throughout.

![Radial profiles, reweighting in six equal-area bins, centered decomposition and angular checks](../figures/lrg_orbit.png)

[Vector](../figures/lrg_orbit.pdf) · [Source](../src/actx/lrg_orbit_figures.py) 44c82a3. Panel c uses simultaneous 95% limits and the remaining panels use 1.96 spatial deletion errors. The small horizontal offsets in a–b distinguish the marks. Each pair represents the same annulus.

## Geometry of the measurement

Use the nearest [ACT cluster](https://arxiv.org/html/2507.21459v3) within 2.1′. Rotate each cluster-to-site vector on the sphere by $11.25^\circ+22.5^\circ k$ for k from 0 to 15. Keep each cluster, radius, original weight increment and redshift ordering fixed. Apply the footprint, source and inpaint cuts at each rotated site. The compensated 2.1′ ACT aperture is the same one used at the original direction. This follows the [earlier angular design](radio_rotation_method.md) for a different selection. The estimand is the sensitivity to **weights at the original galaxy directions**. It differs from a multipole of gas around a preferred large-scale axis as studied in [oriented stacking](https://arxiv.org/abs/2107.05523).

The 28,345 original sites comprise 6,455 LRGs and 21,890 randoms. Reuse 93,197 valid directions at 5,918 earlier LRGs, after checking identities and coordinates. Add 351,454 valid directions. Require at least eight valid angles at each site, leaving 6,406 LRGs and 21,645 randoms across all redshift orders. Divide by all 1,129,415 and 7,383,531 original population members as in [Z144](lrg_alignment.md). The native-pixel sums reproduce all the Z144 contributions exactly. At sampled rotated points maximum absolute differences from a separate calculation are below $2.3\times10^{-13}$ in file units on new directions and $1.5\times10^{-6}$ on earlier single-precision values. [Audit](../results/lrg_orbit_audit.csv).

### Centring and decomposition

Let $L(T)$ be the difference between the LRG and random population averages of $(u-1)I T$ with normalized completeness weight u and event indicator I. Each event requires angular support and one of the two [separated redshift orders](lrg_relative.md). Define $K(T)=L(T)-\mu(T)L(1)$ with $\mu(T)$ the *unweighted random-event mean* in the same order. Take F to be the observed value, M the mean on that particular site's valid circle and P the unweighted random mean of M in the appropriate one of six equal-area bins. Decompose each order before adding.

$$K(F)=K(P)+K(M-P)+K(F-M).$$

The first piece is sensitive to where the extra weight falls in radius. The second can include mass, redshift, miscentring and sub-bin offset differences. The last retains angular differences after the same centring. Both the original sightline and the cluster detection involve microwave data. Any association of the completeness weight with foregrounds, optical selection or missed targets can also enter. This calculation cannot identify the physical origin or redshift of the gas.

## The central profile and the shift in representation

In the cluster-in-front sample the mean around circles at random positions falls from 6.12 to 1.45 in $10^{-6}$ between the first and last bins. The corresponding LRG less random increments in the event fractions are 75.9 ± 15.5 and 2.4 ± 6.3 per million. For clusters behind the LRG, the two means are 5.03 and 0.84, and the changes are 24.1 ± 9.7 and −4.6 ± 2.9. Bin edges are 0, 0.857, 1.212, 1.485, 1.715, 1.917 and 2.1 arcmin. The [tabulated profiles](../results/lrg_orbit_profile.csv) integrate back to the radial term.

|Term|Cluster in front|Cluster behind|Sum with joint limits|Adjusted tail|
|---|---:|---:|---:|---:|
|Radius|0.241|0.061|0.302 [0.185, 0.420]|0.00005|
|Systems within radial bin|0.115|0.020|0.135 [−0.083, 0.352]|0.35760|
|Direction|0.004|0.008|0.012 [−0.061, 0.085]|0.97175|
|Centred residual|0.361|0.089|0.449 [0.178, 0.720]|0.00030|

The [joint limits](../results/lrg_orbit_test.csv) use 19,999 paired resamples within the two RA regions on 246 primary cells and a critical value of 2.441. On all seven grids the radial term and the sum have positive simultaneous lower limits, and the other two intervals include zero. No empty reference bin occurs in these draws. The residual is a sum and the four terms are strongly dependent. [Covariance](../results/lrg_orbit_cov.csv) · [Draws](../results/lrg_orbit_coverage.csv).

The retained 2,367 LRGs and 14,978 randoms at separated redshift contribute 1.386 to the original change and 1.371 with the field averaged over the circles. The raw angular difference is +0.015 ± 0.029. The [discarded 18 LRG and 165 random sites](../results/lrg_orbit_support.csv) contribute 0.011 to the raw change. The centred value of the dropped part is 0.008, with an additional 0.002 from changing the reference mean. These restore the [earlier 0.459](lrg_relative.md) to rounding.

## Checks that limit the interpretation

* Requiring all directions valid gives 0.287 ± 0.047 from radius and 0.004 ± 0.028 from direction. The angular terms using alternating directions separately are 0.018 ± 0.030 and 0.006 ± 0.030. Capping the weight at three gives a radial term of 0.195 ± 0.032. The radio-clear and spectroscopic excluding PublicSpec selections give 0.133 ± 0.030 and 0.148 ± 0.037.
* Three and twelve equal-area bins give radial terms of 0.276 ± 0.044 and 0.323 ± 0.051. A further split of the six bins by fixed-filter ACT significance at 6 gives 0.364 ± 0.077. This uses an additional property selected in related data.
* For the single CIB constraint the direction term is −0.014 ± 0.034. For the three-constraint field it is −0.070 ± 0.031, a discrepancy worth retaining. The blackbody field with a tSZ constraint gives −0.195 ± 0.303 nK. These are pointwise diagnostics across different transfer functions and fields.
* Compatible redshifts show a much larger residual of 2.496 ± 0.251. Its radial term is 1.330 ± 0.117, the between-system term 1.127 ± 0.208 and the angular term 0.038 ± 0.053. The same coarse radial model can leave substantial differences between systems in this more closely associated population. [Pointwise tables](../results/lrg_orbit_effects.csv).

## Reproduction

Use the [Z144](lrg_alignment.md#reproduction), [Z146](lrg_relative.md#audit-and-reproduction) and [earlier angular inputs](radio_rotation_method.md) under the [host guard](../research/storage.md). The only new local data product outside version control is an 8,058,336-byte site summary. No masks or image patches are duplicated on disk.

~~~bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh \
    lrg_orbit_sums lrg_orbit lrg_orbit_figures
python -I -S -B scripts/guarded.py --reserve-mib 192 -- python -m actx.lrg_orbit_sums --rebuild
~~~

[Angular tests](../tests/test_lrg_orbit_sums.py) · [Injection tests](../tests/test_lrg_orbit.py). Results store probabilities as fractions, y in $10^{-6}$ and blackbody temperature in microkelvin. The code verifies the Z144 totals and the Z146 full centred terms including their deletion errors and ranges.
