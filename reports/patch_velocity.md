# How local can an angular contaminant be before it matters?

**Z22 · Angular fixed effects for ACT velocity-weighted apertures · 13 December 2026**

At the positions of 1,137,671 DESI DR1 luminous red galaxies (LRGs), the signed blackbody response in ACT DR6.02 at 1.5′ is **39.59 ± 6.11 nK per proxy unit** after exactly canceling an arbitrary additive aperture residual shared within patches about 15′ across. The original slope is 40.38 ± 6.12. The paired change is −0.79 ± 1.86. At this scale, the additional constraint costs 8.85% of the squared proxy weight. We can reject loss of half or more of the original blackbody slope using a six-way conditional test. That conclusion does not carry over to every map or tracer combination.

The distinction between a **common patch offset** and a **smooth field** matters. A continuous wave with minimum wavelength 15′ can couple to the modified estimator as much as to the original. An error tied to the individual galaxy can also survive. The result narrows the space of angular explanations. It leaves the origin of the signal and its physical velocity calibration open.

![Blackbody and thermal-deprojected slopes, then the paired difference from half the original response](../figures/patch_response.png)

Arrows go from the source catalog to the target. B is the ordinary blackbody map and T the thermal SZ deprojected map. Intervals are pointwise two-sided 95% regional t intervals. Text ± values are one standard error. The [design](../research/patch_velocity_plan.md) was fixed after the earlier measurements on these data and before the new fits. Treat the results as robustness tests conditional on a large prior search.

## An angular null at the level of the measured aperture

Use the original [Z1](../research/velocity_plan.md) LRG sample at $0.4<z<1.1$ and the two [Z19 pools](shell_motion.md). In Z1, a signed weighted count of neighboring LRGs is a proxy q for motion. In Z19, only other tracers at projected separation at least 12 comoving $h^{-1}$ Mpc supply the density information for a target before projection. In both cases positive q corresponds to an excess of nearer galaxies. Each proxy has unit RMS after projection in a roughly 6° region. No conversion to km/s is assumed. A proxy unit has different meaning across samples.

At each galaxy the [ACT+Planck](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) observable is the disk mean minus the equal-area annulus mean. A spatially constant input sky temperature cancels in the aperture. Here the nuisance is an additive error **after** filtering at the positions selected by a galaxy survey. Examples can include spatial variation in the typical level of residual unresolved emission or selection-dependent sky contamination. Angular mode removal and integral constraints have been studied for [spectroscopic clustering](https://arxiv.org/abs/2110.10184) and [survey selection](https://arxiv.org/abs/1904.08851). The [foreground problem for kSZ velocity reconstruction](https://arxiv.org/abs/2603.28746) includes gas and dust signals that need not have this simple spatial form.

Divide the actual longitude span and latitude span of each original block into 24 equal parts each. Shape and scale therefore vary on the sphere. Fit each target class within each region. Denote the Z1 nuisance matrix of intercept, distance bins, local position trends and observing classes by Z. Let $M_A$ remove the column space of A and let P average within occupied patches. With $q_0=M_Zq$ we use

$$r=M_{(I-P)Z}(I-P)q_0,\qquad \ell=q_0-r,\qquad
\hat\beta(v)=\frac{\sum v_i T_i}{\sum v_i^2}.$$

Here $T_i$ denotes any chosen map's aperture value. The ordinary mask reproduces the original $q_0=q$. On the strict mask refit the nuisance span while holding the starting proxy scale fixed. We verify that r sums to zero in each patch and is orthogonal to Z. Orthogonality to $\ell$ ensures unit gain on a signal proportional to $q_0$. Singletons get zero retained weight. Pool the unnormalized scores and denominators across the designated rows. The original slope is exactly the weighted average of retained and discarded slopes, with retained weight $f=\Vert r\Vert^2/\Vert q_0\Vert^2$. This is an information fraction under independent equal-variance errors. Actual sky precision depends also on correlations, and the effective galaxy population can change.

## How much response remains?

| Sample | Map | Original | Within patches | Within minus half original | Positive p | More than half p |
|---|---|---:|---:|---:|---:|---:|
| Full LRG | B | 40.38 ± 6.12 | 39.59 ± 6.11 | +19.40 ± 3.32 | 1.85 × 10⁻⁹ | 5.59 × 10⁻⁸ |
| Full LRG | T | 44.35 ± 15.26 | 42.55 ± 15.72 | +20.38 ± 8.70 | 0.0184 | 0.0502 |
| External → LRG | B | 23.24 ± 8.66 | 18.83 ± 9.63 | +7.21 ± 6.70 | 0.0687 | 0.283 |
| External → LRG | T | 35.96 ± 20.80 | 13.57 ± 26.74 | −4.41 ± 18.97 | 0.306 | 0.592 |
| LRG → other | B | 17.10 ± 7.85 | 17.81 ± 8.79 | +9.26 ± 5.66 | 0.0687 | 0.207 |
| LRG → other | T | 46.08 ± 19.44 | 44.25 ± 20.78 | +21.21 ± 13.45 | 0.0687 | 0.207 |

For each slope, use the regional numerator less the regional denominator times the pooled estimate, divided by the pooled denominator. Combine these influences for paired contrasts **before** forming errors. Use a finite-area correction $g/(g-1)$ on the variance and a $t_{g-1}$ reference with g contributing 6° regions. Both right-hand columns give one-sided Holm p-values over six questions separately. Comparing the new slope to half the old one tests retention at positive original slope directly, avoiding ratio estimates. Full LRG T narrowly misses that criterion in the designated t test. A centered regional sign version gives 0.0420. None of the six two-sided tests of change from the original passes correction.

Across nine groupings through 36°, the largest adjusted t p-value for full LRG B is 0.000126 for the retention contrast and 0.000020 for a positive slope. Regional sign calibrations on those nine grids also remain below 0.001. The positive T test reaches 0.0639. With clearance widened from 3.7′ to 9.5′ (850,982 LRGs), B is 40.95 ± 7.35, T 41.71 ± 17.90. At 2.1′ on the ordinary mask, B is 35.86 ± 7.18 and T 30.53 ± 13.75. All use correlated sky.

![Information fraction and LRG results over translated, coarsened and refined angular partitions](../figures/patch_grids.png)

The dashed line is the original 1.5′ B slope. The largest and smallest values over the ordinary grids and translations are 41.02 and 35.08 nK. At the 15′ primary resolution the full LRG fit has 82,780 occupied patches including 2,564 singletons. The external red and reverse fits have 25,338 and 25,823 singletons respectively, retaining only 67.42% and 73.10% of their squared weights. The full LRG discarded component has B slope 48.51 ± 21.02, consistent with a physical response also being removed. Refining to 7.5′ retains 73.36% in the full sample but only 36.40% and 44.43% for the external red and reverse samples.

At 1.5′ the retained LRG B minus T is −2.96 ± 14.56. The original negative Compton association also survives (−9.84 ± 1.87 in $10^{-9}y$ in the ordinary map, −7.44 ± 2.17 after CIB deprojection and −1.06 ± 1.29 in the jointly constrained, lower-resolution product). The [component-separation issue](../research/ilc_transfer_plan.md) remains important.

[Estimates and controls](../results/patch_estimates.csv) · [Support](../results/patch_support.csv) · [Regional products](../results/patch_regions.csv)

## An exact common-sky counterexample

How much angular contamination could generate the pre-projection results? In one sample of N targets, the largest absolute slope from a patch offset of RMS A is $A\sqrt{N}\Vert Pq_0\Vert/\Vert q_0\Vert^2$. This follows by Cauchy–Schwarz and is attained by a field proportional to the patch mean of the proxy. The sensitivity factor for the full LRGs at 15′ is 0.295. The original B slope could be generated by a perfectly aligned field of RMS 136.9 nK on those LRGs.

For a common additive signal across the three measurements, take the union of 1,751,075 target entries. Count the LRGs once, since all red Z19 targets belong to Z1. The distinct catalogs of ELGs and CMASS add their entries. Let D be the diagonal of occupied union patch counts. Sum each normalized coefficient vector $q_0/\sum q_0^2$ by patch to form the columns of V. Let b denote the three measured slopes on a single map. Set $S=N_\mathrm{union} V^\top D^{-1}V$. The constraints $V^\top a=b$ have a minimum-RMS solution

$$
a=N_\mathrm{union}D^{-1}V S^{-1}b,\qquad A_\min^2=b^\top S^{-1}b.
$$

Indeed, adding any other feasible perturbation changes the field by a vector in the null space of $V^\top$, orthogonal to this solution in the D metric. We checked rank, all three constraints and the RMS identity. The [metric](../results/patch_metric.csv) and [coefficients](../results/patch_bounds.csv) allow direct reconstruction from the catalog weights. At 15′ the required RMS on the **union** is 135.3 nK for B and 170.7 nK for T separately. The reference populations differ for this and the preceding LRG-only bound. Minimizing over a simultaneous approximate 95% Bonferroni rectangle on six regional slopes gives lower limits 79.5 and 12.3 nK. The bands overlap between maps for each role. The smallest field compatible with both sets of bands has RMS 79.5 nK.

![Minimum shared residuals and response to continuous waves](../figures/patch_bounds.png)

The constructed field can explain all the original B point estimates exactly. It predicts **zero contribution** after the patch operation, contrary to the large remaining LRG association if this were the whole signal. The calculation puts no prior probability on this alignment. A real high-resolution sky, the aperture convolution and a physical contaminant spectrum would impose additional restrictions.

## What survives fixed effects?

We injected continuous patterns $\sqrt{2}\cos(2\pi\mathbf{d}\cdot\mathbf{n}/\lambda+\phi)$ on the unit sphere, where d is one of 32 seeded isotropic unit directions, n the observed direction and $\phi$ a common random phase. The minimum local wavelength is $\lambda$ in radians. Average the squared response over phase analytically and over the 32 directions. In order of increasing minimum wavelength from 7.5′ through 15′, 30′, 60′, 120′ and 240′, the [RMS response](../results/patch_wave.csv) of the 15′ full LRG measurement relative to baseline is 1.01, 1.04, 0.65, 0.32, 0.13 and 0.11. Long smooth waves are suppressed. Rapid angular variation survives. An additive galaxy signal proportional to q is recovered exactly by the gain identity, regardless of its spectrum or origin.

For a conditional uncertainty check we draw 8,192 common sign perturbations of the paired, centered sky-region contributions per scenario. Use one sign for the entire set of maps, proxies and methods in a region. Impose aggregate mean scores proportional to the observed regional exposure for the target-slope alternatives. These are idealized regression tests. They do not model a particular emission field at the individual galaxies.

* With noise alone the chance of at least one local positive decision is 5.00%. With the deliberately aligned patch signals matching all six original slope values it is still 5.00%. The original estimator gives a positive decision on every such draw.
* At the half-retention boundary (40 nK original, 20 nK local), the family rejection rate is 4.76%. On sharing a sign over each 18° area, it becomes 5.77% with 6° inference and 6.76% with 18° inference. The latter has fewer independent areas. Closely marginal p-values should carry little weight.
* With continuous waves of phase RMS 5 μK in both maps, full LRG B scatter decreases from 8.66 to 6.45 nK for 60′ minimum wavelength. At 15′ the corresponding values are 7.86 and 7.90 nK. A patch fit alone gives no guarantee at or below its own size.

The [simulation](../results/patch_simulation.csv) conditions on one set of regional residuals. Sharing a sign does not simulate every form of spatial correlation. The possible loss of signal from actual cosmic structure, selection correlated with velocity and spectra shared by contaminants remain live alternatives. A useful next test would compare nearby directions with widely separated redshifts, controlling the angular distance over which the cancellation occurs.

[Projection and bound](../src/actx/patch_velocity.py) · [Cross-checks](../tests/test_patch_velocity.py) · [Perturbations](../src/actx/patch_simulation.py) · [Reproduction and protection](../research/storage.md) · [Log](../research/log.md)
