# Local DESI completeness weights trace projected mass in ACT and Planck

**Working note · 13 December 2026 · Z3b–Z7**

A DESI galaxy's local completeness weight contains information about the surrounding CMB lensing field. Increasing the share of galaxies with high weights raises the filtered convergence at their positions even when the total weight in each redshift bin, observing class and 6° sky cell is held fixed. The sign repeats in ACT polarization and in a second footprint observed by Planck. Optical counts across wide redshift gaps show that some of the information in the weight concerns structure far from the observed galaxy's nominal redshift. Inferring a change in its host mass from this statistic would require an explicit selection model.

The practical result is a test that can be made directly on the released catalogs. The size of the effect is large compared with some of the measured stacks. For emission-line galaxies, simply changing from unit weights to the catalog weights moves the ACT baseline stack from −1.172 ± 0.353 to +0.121 ± 0.351 in units of $10^{-3}$ convergence. This observation motivated a more selective test and a prediction on different sky.

![Paired stacks and changes when only the local completeness weight varies](../figures/completeness_lensing.png)

*Left, uniform and published weights on the ACT subset and the external Planck footprint. Right, the change under a distinct within-group reweighting defined below. Points from the same sky and from different reconstructions of that sky can be strongly correlated. Bars show individual 95% geographic t intervals. The table uses one standard error. [Vector figure](../figures/completeness_lensing.pdf).*

## What we measured

Take DESI DR1 v1.5 positive-weight luminous red galaxies (LRG, $0.4<z<1.1$) and emission-line galaxies (ELG_LOPnotqso, $0.8<z<1.6$). Use [ACT DR6 lensing v1](https://lambda.gsfc.nasa.gov/product/act/actadv_dr6_lensing_maps_info.html) and the [Planck PR4 lensing data release](https://github.com/carronj/planck_PR4_lensing/releases/tag/Data). For each center, subtract the mean of its valid equal-declination controls from the filtered convergence there. Write this difference as $K_i$. The angular window vanishes below $L=100$, rises as a half cosine to unity at 200, remains flat to 600 and falls to zero by 800. The observable is a local contrast of dimensionless projected convergence with this specific filtering. It has a different angular response from either an aperture mass or an angular cross spectrum.

Define strata $h$ within each tracer by a 6° sky cell, Galactic cap, integer NTILE, exact FRAC_TLOBS_TILES and $\lfloor 10 z\rfloor$. Let $C_i$ be WEIGHT_COMP. The local change is

$$
\Delta_C=\frac{1}{N}\sum_h\sum_{i\in h}
\left(\frac{C_i}{\bar C_h}-1\right)K_i
=\sum_h\frac{n_h}{N}\frac{\mathrm{Cov}_h(C,K)}{\bar C_h}.
$$

Here covariance uses the stratum population divisor $n_h$. This identity follows by subtracting the stratum mean from each factor. The coefficients sum to zero within each group. An additive map offset constant within the group makes no contribution. Every group retains its original total weight. Singletons and groups with identical $C_i$ contribute zero but count in $N$. The estimator depends on how groups are defined. Narrower groups can discard real sky covariance together with nuisance structure.

[The DESI catalog construction](https://arxiv.org/html/2405.16593v2) describes a weight related to competing targets at a tile and fiber location. Multiplicity can increase in real overdensities. It can also depend on objects with a different redshift, on priorities and on the reach of nearby positioners. A randomization-based individual inclusion probability has a different definition. [Previous mock studies of cross power](https://arxiv.org/abs/2110.04883) and [galaxy–galaxy lensing](https://arxiv.org/abs/2404.09397) already establish that spectroscopic assignment can affect lensing. [A joint DESI DR1 analysis of clustering and ACT and Planck lensing](https://arxiv.org/html/2505.20656v2) uses completeness weights to correct the projected density for assignment on large scales. A substantial difference from an unweighted measurement can be precisely what a successful correction should produce. The contribution tested here is a conditional measurement on observed catalogs and two CMB lensing footprints. We do not claim priority or a measurement of the bias of DESI cosmological constraints.

## Evidence in two footprints

| Reconstruction | Sample | Eligible | Varying $C$ | $10^3\Delta_C$ | Adjusted p |
|---|---|---:|---:|---:|---:|
| ACT baseline | ELG | 497,104 | 437,108 | +0.972 ± 0.094 | 4.95 × 10⁻¹⁸ |
| ACT polarization | ELG | 497,104 | 437,108 | +0.966 ± 0.180 | 1.90 × 10⁻⁶ |
| ACT baseline | LRG | 456,135 | 388,730 | +0.636 ± 0.093 | 2.15 × 10⁻⁹ |
| ACT polarization | LRG | 456,135 | 388,730 | +0.733 ± 0.178 | 2.44 × 10⁻⁴ |
| External Planck MV | ELG | 492,956 | 462,840 | +0.886 ± 0.158 | 5.24 × 10⁻⁸ |
| External Planck MV | LRG | 500,579 | 454,771 | +0.761 ± 0.112 | 2.98 × 10⁻¹⁰ |

**ACT.** The [original gradient sample](../research/gradient_plan.md) has $|\mathrm{Dec}|<18.5^\circ$ and strict source clearance. Require the v1 convergence mask to exceed 0.99 at each retained position. Use ten possible RA offsets, ±18, 24, 36, 48 and 60 arcmin. Require four valid controls and 300 accepted centers of a population per region. The [specified weight comparison](../research/gradient_diagnostics_plan.md) followed inspection of overall weight sensitivity. The ACT tests used Holm correction over ten two-sided comparisons, including the curl reconstruction and two products of temperature gradients on a wider selection. Both curl changes were consistent with zero. For ELGs the baseline control mean alone changed by −0.007 ± 0.041 in the table's units. Polarization avoids the temperature foregrounds in the initial diagnostic, though reconstruction and selection systematics remain possible. [All weight changes](../results/dipole_weights.csv) and [reconstruction controls](../results/dipole_mass.csv).

**Planck.** We [specified the two positive predictions](../research/selection_lensing_plan.md) before computing these new contrasts. Use $25^\circ<|\mathrm{Dec}|<75^\circ$ and centers with a conservative separation of more than 2.5° from the positive ACT baseline mask. Impose the PR4 mask with the same minimum numbers. Divide the RA displacements by the cosine of declination to hold angular lengths nearly fixed. The two primary one-sided tests use Holm adjustment. Prior project work used Planck elsewhere for different hypotheses. Shared long modes and DESI systematics can remain across the geometric boundary. The detection repeats in the large northern sample. The much smaller southern ELG sample alone gives −0.492 ± 0.569 on 26,273 galaxies. Here the change in convergence is a separate diagnostic from the original north–south contrast in the unweighted temperature dipole. The smaller Planck south sample provides little leverage on their relationship.

Planck results for ELG and LRG remain positive if the upper multipole cutoff drops to 400 (+0.389 ± 0.062 and +0.290 ± 0.052), if groups smaller than five are omitted (+0.950 ± 0.173 and +0.793 ± 0.114), or if the supplied mean field is added or subtracted. The mean field on its own gives +0.004 ± 0.007 and +0.005 ± 0.006. The Planck polarization-only errors are too broad for a precise replication. The difference between the ELG and LRG changes, using shared regions, is +0.126 ± 0.186. [Estimates](../results/selection_planck.csv), [shared covariance comparison](../results/selection_difference.csv), [region summaries](../results/selection_cells.csv).

## From a temperature sign reversal to a selection test

![The original gradient dipole and contributions from catalog weighting](../figures/completeness_dipole.png)

*The left panel uses the original unit-weighting unless marked catalog. North and south refer to Galactic caps. Both estimates share the long-wavelength gradient. On the right the four middle lines add to the total change. The within-group change is estimated separately. [Vector figure](../figures/completeness_dipole.pdf).*

We began with a check of the spectral response of [ACT DR6.02 component-separated maps](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html), motivated by [cleaned gradients](https://arxiv.org/abs/1802.08230) and [oriented cluster dipoles](https://arxiv.org/abs/2305.06326). In a positive lensing peak the local deflection of a background temperature gradient produces small-scale structure with a predictable orientation. We used a large-scale gradient $G_T$ of the thermal-SZ-deprojected map, and the gradient $H_X$ of a high-pass map weighted by $(3500/\ell)^2$. The scalar is $-G_T\cdot H_X$, minus its offset mean. This statistic also responds to other correlated structure. It has no absolute mass calibration.

For ordinary blackbody B the measurements were +0.771 ± 0.067 for DESI LRG, +1.225 ± 0.108 for BOSS CMASS, and −0.148 ± 0.059 for DESI ELG, in μK² arcmin⁻². The ELG directional tests failed. A subsequent look at the South Galactic Cap found −0.412 ± 0.098. Clipping extreme gradients barely moved that value. Two related spectral checks in that cap failed after adjustment over 18 tests. They share the low-frequency difference $G_B-G_T$, and the sum of the two discrepancies is small. We cannot infer temperature purity or identify a unique contaminant. [Gradient estimates](../results/gradient_moments.csv), [diagnostics](../results/dipole_diagnostics.csv) and [fine-chart repeat](../results/gradient_charts.csv).

For ELG the B result moves to +0.030 ± 0.071 with published WEIGHT. In convergence the total change is +1.293 ± 0.110 in units of $10^{-3}$. To decompose the normalized mean we average each incremental change over all 24 orders of four multiplicative factors. The contributions are +1.210 ± 0.161 for completeness, −0.070 ± 0.034 for imaging, approximately zero for redshift failures, and +0.153 ± 0.108 for tile normalization. The components are correlated. This is an allocation of a measured difference, without a causal interpretation. We excluded the additional FKP weight throughout.

## Is the weight local in redshift?

![Redshift-separated counts and a sensitivity check of foreground coverage](../figures/completeness_foreground.png)

*Left, fractional count and the within-group change in that count, both expressed relative to the same outer background. Right, a secondary matched comparison using the broader depth definition. Each point is the difference between foreground counterpart classes in one-tile areas minus that in deep areas. The right panel specifically illustrates the effect of changing the denominator. [Vector figure](../figures/completeness_foreground.pdf).*

A high weight can indicate additional targets at a range of redshifts. For a direct test we count other spectroscopic tracers between 3′ and 10′ and subtract the 15–24′ count multiplied by the spherical area ratio. The denominator is the total area-scaled background for the original centers. The local weight change uses the same within-group coefficients as for convergence. All four planned changes are positive even though the samples are widely separated in redshift.

| DESI centers | Spectroscopic reference | Unweighted excess (%) | Change (percentage points) |
|---|---|---:|---:|
| ELG 1.2–1.6 | BOSS CMASS 0.43–0.70 | −0.340 ± 0.091 | +0.353 ± 0.037 |
| ELG 1.2–1.6 | eBOSS LRG 0.80–1.00 | −1.246 ± 0.354 | +0.711 ± 0.159 |
| LRG 0.90–1.10 | BOSS CMASS 0.43–0.70 | +0.318 ± 0.134 | +0.327 ± 0.046 |
| LRG 0.40–0.60 | eBOSS LRG 0.80–1.00 | +0.636 ± 0.452 | +0.483 ± 0.176 |

The largest adjusted two-sided p among the four changes is 0.0064. Both high-redshift ELG deficits pass their two planned one-sided tests. They diminish when applying the published weights. The effects of local completeness on separated tracers persist with coverage restrictions and unweighted reference galaxies. Controls using [Wen & Han spectroscopic clusters](https://arxiv.org/abs/2404.02002) point in the same direction. Shared DESI tracer catalogs can give qualitatively different raw angular contrasts because the footprints overlap. Magnification, obscuration, selection, redshift outliers and correlated structure remain possible contributors. These angular fractions alone cannot quantify a projected contribution to $\Delta_C$. [All count windows](../results/selection_optical.csv).

### A control that changed the interpretation

For each CMASS foreground with a close, concordant DESI LRG spectrum we paired a different CMASS foreground without a counterpart, holding sky region, cap and tile class fixed and matching redshift, brightness, colors, fiber flux and apparent size. We split the DR1 LRG random catalog into disjoint halves to estimate depth and local exposure. A missing counterpart can reflect target selection as well as observing success.

The strict test used 30,053 one-tile pairs but just 508 with three or more tiles. Both planned tests of an interaction between observing depth and counterpart status failed after adjustment (p = 0.098 and 0.062). A broader coverage definition retained 27,513 deep pairs. With it the 0.2–1′ interaction is −39.6 ± 3.0 percentage points with a random denominator and −29.5 ± 3.0 with area only. However at 1–3′ the corresponding results are −9.5 ± 1.3 and −1.0 ± 1.4. In this paired comparison the LRG randoms themselves have an enhanced density around CMASS foregrounds with a DESI spectrum. Shared observability can generate such a pattern. Correcting by the LRG random catalog changes the question being asked of the ELG sample. [Strict result](../results/foreground_profiles.csv), [sensitivity](../results/foreground_depth_profiles.csv), [support](../results/foreground_support.csv), [balance](../results/foreground_balance.csv).

### Direct stacks on survey randoms

We then measured the signed convergence at the random positions themselves, allowing the full ACT lensing footprint without the temperature source cuts and using approximately fixed angular lengths in both experiments. Among 5.27 million ACT positions, the baseline random means were −0.378 ± 0.194 and −0.253 ± 0.199 in units of $10^{-3}$ under uniform and published weights. At 3.65 million outside positions, Planck gave −0.615 ± 0.369 and −0.515 ± 0.374. Neither these nor the two ACT polarization tests rejected zero in the six-test family. The uncertainties do not exclude a contribution relevant to galaxy stacks.

For an additional diagnostic we subtract the random measurement using the galaxy distribution over common sky cells and tile classes. The within-group change, after subtracting its analog on randoms, is +1.089 ± 0.074 for ACT ELG, +1.186 ± 0.168 in polarization alone, and +0.792 ± 0.175 for external Planck ELG. For LRG the ACT and Planck values are +0.668 ± 0.074 and +0.719 ± 0.127. This step uses the **LRG** random catalog even for ELG, where it is only approximate. [Protocol](../research/random_lensing_plan.md), [direct stacks](../results/random_lensing.csv) and [differences](../results/random_subtracted.csv).

## Comparing sky with one and many DESI tiles

![Weight moved, change in lensing, and contrast per unit transferred](../figures/completeness_depth.png)

*Within each of the two footprints compare one-tile and ≥3-tile positions, matching the sample distribution across 6° cells, Galactic caps and two redshift intervals. Bars give individual 95% geographic intervals. [Vector figure](../figures/completeness_depth.pdf).*

The [depth tests](../research/depth_plan.md) use the wider footprints defined for the random measurements. In each eligible matched pair of samples with counts $n_A,n_B$, use the same weight $n_A n_B/(n_A+n_B)$ for both arms. This emphasizes regions with substantial support for both. One- and many-tile positions can still differ within a region. For **LRG**, the local completeness change is larger in the one-tile sky. One minus deep gives +0.627 ± 0.191 on ACT and +1.425 ± 0.380 on external Planck in $10^{-3}$ convergence. The adjusted one-sided p values are 0.0048 and 0.0017 among eight predictions. Recomputing the maximum statistic over shared geographic sign flips gives p of 0.0077 and 0.0018. The Planck mean field alone gives −0.069 ± 0.023, a nonzero survey diagnostic to keep in view. Adding or subtracting it shifts the result by about 5%. In ACT polarization the difference is +0.529 ± 0.398.

**ELG** gives −0.012 ± 0.278 and +0.869 ± 0.507. None of the predicted negative depth differences in random-subtracted unweighted stacks pass adjustment. The fully weighted differences also remain uncertain. This comparison gives no evidence that a unit-weight difference would have been precisely canceled by a completeness adjustment. [Tests](../results/depth_tests.csv), [diagnostics](../results/depth_contrasts.csv) and [counts](../results/depth_support.csv).

How much probability did the local reweighting move? For $m_i=C_i/\bar C_h-1$, define $Q=E[\max(m,0)]=E[|m|]/2$ with the matched distribution in each arm. Then $\Delta_C/Q$ is the convergence contrast between gaining and losing positions, weighting by the respective amounts gained and lost. $Q$ measures redistribution across the catalog. It cannot measure the missing target fraction.

| Sample | One tile $Q$ | Deep $Q$ | One minus deep, $10^3\Delta_C/Q$ |
|---|---:|---:|---:|
| ACT ELG | 20.13% | 21.15% | +0.24 ± 1.35 |
| ACT LRG | 20.30% | 9.11% | +1.42 ± 1.38 |
| Planck ELG | 20.01% | 21.44% | +4.46 ± 2.44 |
| Planck LRG | 19.97% | 9.00% | +7.40 ± 3.25 |

For LRG the depth difference splits algebraically into the difference in $Q$ times the mean contrast per unit moved and the difference in that contrast times mean $Q$. In the table's convergence units, the first component gives +0.419 ± 0.096 for ACT and +0.353 ± 0.186 for Planck. The second gives +0.208 ± 0.203 and +1.072 ± 0.473. Errors are correlated. None of the four ratio differences passes Holm adjustment (minimum p = 0.107). Intervals are wide, especially in the exterior footprint. A real depth dependence of the association per unit weight remains possible. [Transfer fractions](../results/transfer_support.csv), [decompositions and standardized contrasts](../results/transfer_effects.csv).

## Uncertainties and displaced controls

Use geographic scores $s_b=(T_b-n_b\hat\mu)/\sum n_b$ for a ratio of totals $\hat\mu$. For catalog-weighted means $n_b$ denotes weight. Combine the scores before computing errors for differences on the same sky. For $B$ regions the covariance is $B/(B-1)\sum_b s_b s_b^\mathsf{T}$. The optical density ratios include derivatives of the denominators. We use regional t approximations and examine larger geographic units. The exact ELG completeness change has baseline t of at least 7.81 across ACT partitions from 6° to 36° and at least 5.26 on the external Planck partitions. A few coarse partitions have very few groups. Leakage between cells, survey-wide modes and common calibration systematics are potential sources of error beyond this calculation.

![Two families of displacement diagnostics](../figures/completeness_controls.png)

*Shading marks the central range set by the 95th percentile of the maximum absolute standardized statistic over each whole family. Each draw uses a common sign per sky cell. Left panel has symmetric logarithmic spacing outside the center. Small horizontal offsets in the right panel separate the two populations. [Vector figure](../figures/completeness_controls.pdf).*

The [earlier velocity-score check](../research/velocity_plan.md) held the signed galaxy weights fixed at each displacement. The largest absolute statistic across 1,536 cases was 3.33, global p = 0.550. The external Planck mark test used 16 translated comparisons with new mask intersections and local group denominators. Its maximum was 1.88, global p = 0.607. Each used 65,536 draws. Neither test eliminates contaminants anchored to galaxy positions. The temperature signs alone cannot establish a kinematic Sunyaev–Zel’dovich measurement. [Velocity offsets](../results/shift_profiles.csv), [joint maximum](../results/shift_max.csv) and [Planck shifts](../results/selection_shift.csv).

**Subsequent calibration.** The [regional error audit](regional_errors.md) recomputes these displaced-only tests by applying common group signs to the raw scores and re-estimating the slope and its error. The corresponding 6° global p values under joint sign symmetry are .722 for ACT and .649 for Planck. Fixed-error maxima can give a false alert with few groups. The original numbers above remain for comparison.

## Reproduction and scope

The experiment order, protocols, initial failures and subsequent choices are in the [research log](../research/log.md). The [source manifest](../data/sources.json) and [digests](../data/checksums.json) identify the public files. Use the existing project-local Conda environment and the [host storage procedure](../research/storage.md). The named stages in [the driver](../scripts/reproduce.sh) are dipole_resume, dipole_diagnostics, selection_planck, selection_optical, foreground_pairs, random_lensing, completeness_figures, depth_contrast and weight_transfer. They can be run separately. The first stages use validated pre-interruption products. The large array stages reduce by region and do not require duplicate map archives. The measurements and comparison tables in this note are local working results.

The [next analysis](foreground.md) measures the component of this signal described by a separate spectroscopic sample at lower redshifts. The present tests establish sensitivity to the observed weights. A correction to a physical mass estimate would additionally require a parent population, an assignment model, and calibration of the reconstruction and the angular windows.
