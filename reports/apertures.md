# Two optical apertures leave separate signatures in DESI spectroscopy

**Working analysis S · Cross-checks with ACT DR6 · 12 December 2026**

A galaxy near a cluster in projection can affect both whether the cluster enters an optical catalog and the radius used to plot that galaxy's position. We find evidence of **both apertures used to construct a widely used public catalog**, even using galaxies whose spectroscopic redshifts differ appreciably from the central redshift. The measurements at each aperture are different. At the membership radius, the **number** of spectroscopic neighbors changes abruptly. At a larger initial aperture, the strongest change is in the **optical radii of the systems** accompanying those neighbors.

* Using 113,220 systems with central spectroscopy and a restriction based on the published initial aperture, galaxies at normalized redshift separations 0.01–0.05 supply **38.5%** of the jump in a 0–0.05 slice (95% interval 31.3–45.5%). This statistic describes the local change in counts of a particular spectroscopic tracer.
* The second feature allows a free fit of the initial aperture. The fitted scale is $1.001\,E(z)^{-0.663}$ Mpc. This recovers the journal prescription. In a separate calculation the spectroscopic sample also shows a depression in counts beyond the membership radius. We derive and test a relation predicting such a dip from the first-aperture response. The simple model predicts about three fifths of the measured contrast. The mismatch depends on redshift and angular size.
* The ACT pressure and convergence associated with the membership jump have large uncertainties. **None of four planned contrasts distinguishes the jump-weighted signal from the corresponding sample mean.** We cannot infer a mass error, gas deficit, membership contamination fraction or physical halo boundary from these results.

## 1 · Why look at a boundary?

Measurements of the outer density profiles of galaxy clusters depend on the selection of the clusters. Examples include [Busch & White](https://academic.oup.com/mnras/article/470/1/551/3850224), [Murata et al.](https://arxiv.org/abs/2001.01160), and [the DES, SPT and ACT comparison](https://academic.oup.com/mnras/article/487/2/2900/5498304). [Myles et al. (2021)](https://academic.oup.com/mnras/article/505/1/33/6262362) and [Myles et al. (2025)](https://academic.oup.com/mnras/article/544/2/2080/8296954) use spectroscopy to study the contribution of projected galaxies to optical richness.

The question here is which features of an *accepted catalog* respond to a galaxy crossing a particular angular boundary. The statistic is a difference between two local extrapolations of the joint pair density. It does not require a published galaxy membership list. It can be weighted by a continuous sky field such as an ACT map, or by a quantity affected by membership itself. Those two cases require different interpretations. Potential contributions of this work include measuring the redshift composition of an edge, deriving inequalities for threshold changes, recovering a finder scale from a marked pair distribution, and testing its effect on scaled galaxy profiles. We have not established priority.

### Catalogs, distances and source correction

We use [Wen & Han (2024), here WH24](https://iopscience.iop.org/article/10.3847/1538-4365/ad409d), [Table 2](https://content.cld.iop.org/journals/0067-0049/272/2/39/revision1/apjsad409dt2_mrt.txt), with 1,581,179 entries. In the authors' description, a background-corrected stellar mass in an initial aperture sets the optical radius $r_{500}$. A second stellar sum inside that radius gives richness $\lambda$ and the optical mass estimate $M$ in units of $10^{14} M_\odot$. The thresholds are $\lambda\ge10$ and member candidate count $N\ge6$. Repeated candidates are cleaned. The spectroscopic flag may refer to a spectrum of the central galaxy or an adopted member redshift. DESI Legacy imaging and DESI spectroscopic data share targeting information. A smooth independent spectroscopic sampling design cannot be assumed.

**A discrepancy in the source versions matters here.** The text after [published equation (2)](https://iopscience.iop.org/article/10.3847/1538-4365/ad409d#apjsad409deqn2) and [the authors' earlier catalog](https://arxiv.org/pdf/2204.11215#page=4) gives the initial proper radius $r_1=1\,{\rm Mpc}\,E(z)^{-2/3}$. The [first arXiv version of WH24](https://arxiv.org/html/2404.02002v1) gives exponent $-1/3$. We initially used that version when deciding which systems had the two apertures well separated. After testing both scalings, we checked the journal text directly and repeated the affected measurements, retaining the original results and cuts. The angular positions of the membership edges themselves use the published table in both analyses.

Throughout, $E(z)^2=0.3(1+z)^3+0.7$, $H_0=70$ km s$^{-1}$ Mpc$^{-1}$, and $R=\theta D_A(z_{\rm WH})$ uses the great-circle separation and proper angular diameter distance. Define

$$x=R/r_{500},\quad q=R/r_1,\quad a=r_{500}/r_1,\quad q=ax.$$

We use the two Galactic caps of the [DESI DR1](https://data.desi.lbl.gov/doc/releases/dr1/) iron v1.5 LRG clustering catalogs, 2,138,627 redshifts at $0.4<z<1.1$, and one random file per cap. Use WEIGHT, without the FKP factor. Random points have angular positions, redshifts and weights from the survey reference catalog. Of 14,349,309, a fixed one-third split tests sky coverage separately from estimating background. We require at least 0.6 and 0.7 of the nominal reserved density in disks of radius 8 and 30 arcmin, respectively. The other randoms are normalized by the ratio of total data to random weight, with matching angular, redshift and tile cuts. See [catalog construction](https://arxiv.org/abs/2405.16593), [data model](https://desidatamodel.readthedocs.io/en/stable/DESI_ROOT/survey/catalogs/RELEASE/LSS/SPECPROD/LSScats/VERSION/index.html) and [small-scale assignment issues](https://arxiv.org/abs/2411.12025). This normalization cannot guarantee unbiased counts in crowded fields. The random and redshift controls are empirical tests.

The R2 parent population has 182,261 WH24 systems meeting the angular requirements, $0.4\le z_{\rm WH}\le1.1$, $0.47\le M\le3$. Use $z_c=z_{\rm WH}$ where the catalog flags a spectrum. For the other systems use a DESI LRG redshift only when there is a unique match within one arcsecond. We use the term *central reference* for this choice. It is available for 129,627 parents. Spectroscopic reference errors, redshift failures, mismatches and the probability of having a reference can be correlated with the optical variables. We check exact matches separately.

| [Aperture selection](../results/published_flow.csv) | Systems | With reference | Membership kernels reaching the published initial radius |
|---|---:|---:|---:|
| Original preprint-based cut | 175,944 | 124,710 | 9,201 |
| Reanalysis at $a\le0.80$ | 159,728 | 113,220 | 0 |

The first cut is $r_{500}\,E(z)^{1/3}\le0.80$ in Mpc. The latter guarantees $R\le0.96r_1$ for the membership measurement with $x\le1.20$. The 16,216 additional removals have a higher average optical mass, 1.54 compared with 0.78 retained. Differences between the results may reflect this change as well as the separation of the apertures. All comparisons are on overlapping data unless specified. We refer to these samples below as original and revised.

## 2 · The membership jump

For each center $i$, count LRGs per unit $x$. For $0\le d=|x-1|<h$ use the one-sided local linear intercept weight $K_h(d)=(4-6d/h)/h$, otherwise zero. Let $I_i$ be its sum times the survey weights on the inside, $O_i$ the corresponding sum on the outside, $A_i=I_i-O_i$ and $J=\bar A$. Include centers with no pairs. We use $h=0.20$. This kernel integrates to one on each side and annihilates a linear gradient. Uniform angular density gives counts proportional to x at these angles, hence no jump. A smooth second derivative common to both sides also cancels. The individual intercept weights need not be positive.

The broad window requires $|z_{\rm LRG}-z_{\rm WH}|/(1+z_{\rm WH})<0.05$. The separated window uses $u=|z_{\rm LRG}-z_c|/(1+z_c)$ from 0.01 inclusive to 0.05 exclusive. The lower cut is above the approximate equivalent of 2,500 km/s, a reference in WH24 for spectroscopic membership. This is not a classification of every galaxy's true three-dimensional environment.

![Radial spectra and trial edge locations](../figures/membership_edge.png)

**Figure 1.** The original selection at $N\ge6$. Top, weighted intensities in bins of width 0.01 with one standard error and the extrapolated intercepts. Bottom, the inside-minus-outside statistic as the trial edge moves. Shading covers a 95% geographic score envelope simultaneously over 81 locations for each curve. Adjacent measurements are highly correlated. An isolated step itself produces flanking negative responses to the filter.

| Sample | N cut | Broad jump | Separated jump | Separated share with a common reference |
|---|---:|---:|---:|---:|
| Original | 6 | 0.2022 ± 0.0134 | 0.0794 ± 0.0098 | 0.383 [0.312, 0.451] |
| Original | 10 | 0.3110 ± 0.0272 | 0.1116 ± 0.0202 | 0.349 [0.240, 0.458] |
| Revised | 6 | 0.1920 ± 0.0135 | 0.0764 ± 0.0098 | 0.385 [0.313, 0.455] |
| Revised | 10 | 0.2834 ± 0.0279 | 0.1032 ± 0.0221 | 0.348 [0.222, 0.469] |

Every jump is per selected center per unit scaled radius, with a geographic standard error. The last column uses a different denominator from the broad column. It divides the separated jump by the jump for $u<0.05$ on **exactly the same systems**. At the original threshold 6, this latter denominator is 0.20743. The intervals use joint Fieller inversion. See [original jumps](../results/pivotal_primary.csv), [fractions](../results/pivotal_fractions.csv), [revised jumps](../results/published_edge.csv) and [revised fractions](../results/published_shares.csv). The four two-sided Holm-adjusted jump tests all pass in each analysis. We did not correct globally for the full sequence of astronomical investigations.

![Spectroscopic distance decomposition and variants](../figures/membership_redshift.png)

**Figure 2.** Original selection. Left, the jump per unit u. Horizontal lines span the bins and vertical lines show one standard error. Different scales reveal the narrow spectroscopic component and the broader wings. Right, pointwise 95% Fieller sets. The stringent agreement row requires central angular offset below 0.25 arcsec, $0.48\le z_c<1$ and redshift agreement to 0.002 in units of $1+z_{\rm DESI}$.

Both foreground and background LRGs contribute, 0.0384 ± 0.0070 and 0.0409 ± 0.0063. Requiring $0.02\le u<0.05$ leaves a jump of 0.0542 ± 0.0082, 26.1% [19.6%, 32.5%] of the full $u<0.05$ jump. Using only direct central DESI redshifts gives 40.3% [32.8%, 47.5%] at the primary 0.01 cut. With WH24 spectroscopy alone the estimate is 30.6% [17.8%, 42.7%]. The selected references do not form a random sample. [Window and reference checks](../results/pivotal_separations.csv) and [the signed spectra](../results/pivotal_spectra.csv) retain the detailed comparisons.

The maximum estimated jump on the 0.60–1.40 radial scan occurs at 1.00 in both windows for half-widths 0.10 and 0.20. There is no comparable peak after shuffling radii within redshift, spectroscopic-status and imaging strata, or using a fixed angular or physical scale. [Sensitivity checks](../results/pivotal_checks.csv) include dropping imaging weights, unit weights, a small central gap, a quadratic instead of linear fit, and requiring at least three tiles. The distant $u\ge0.08$ jump is 0.0098 ± 0.0167. A [separate spherical computation](../results/pivotal_verify.csv) reverses the spatial query and recomputes the weights directly from the FITS files for 104,115 shell pairs. The largest absolute difference across centers and six windows is below $3\times10^{-10}$. This checks implementation, with shared input measurements.

## 3 · What can admit a cluster?

Imagine moving one LRG from just outside to just inside the aperture in an otherwise fixed configuration. Suppose the preselection density and nonnegative observational weights are continuous across the boundary and an observed pair can be matched to the same candidate in either position. Limits of the observed intensities then differ by local admissions minus losses. If moving inside never removes a candidate, the jump is the intensity of admissions. Moving centers, radius updates, competing detections, a displacement of the reported redshift or a discontinuous survey response can break this interpretation.

### A bound for a one-count crossing

If only the count threshold $n$ can affect acceptance and moving one LRG inside adds at most one member, every inside pair with $N\ge n+1$ has an accepted outside counterpart at $N\ge n$. It follows that

$$J(n)\le I(N=n).$$

Normalize **both** sides by the same number of selected targets with $N\ge n$. Even assigning all of the inside intensity at exactly n to such crossings, the fraction $1-I(N=n)/J(n)$ of a positive jump remains to be explained if this difference is positive. Under stable pairing this is a conservative lower bound on the fraction of promotions outside this mechanism. Gross promotions can be larger than the net jump if losses occur. The inequality concerns population limits and nonnegative tracer intensities. Subtracting randoms before using this bound would invalidate that argument.

![Single member limit and joint richness frontier](../figures/membership_bounds.png)

**Figure 3.** Original sample. Top, observed jump and maximum available intensity at exactly the threshold, with one standard error each. Their errors are correlated. Bottom, largest one-sided test statistic across the tested joint thresholds for each cap on the richness change and a maximum of one new count. The line uses the full simultaneous search. Some weak detections in this figure disappear in the revised sample.

In the original sample, 46,273 of 175,944 systems have exactly six members. The measured jump is 0.20217 and the inside intensity of those systems is 0.11987. The discrepancy is 0.08229 ± 0.01309 and its ratio to the jump is 40.7% [31.8%, 47.9%]. In the revised sample the discrepancy is **0.06273 ± 0.01293** and its ratio is **32.7% [22.2%, 40.9%]**. The latter one-sided Holm p is $3.94\times10^{-6}$. The analogous results for separated galaxies at six and broad galaxies at ten fail the revised correction. See [S1b](../results/bound_primary.csv), [kernel checks](../results/bound_checks.csv) and [reanalysis](../results/published_bound.csv).

### A joint inequality

The finder uses richness as well as count. Suppose the increase in the reported richness is at most d and the count increase at most m. Assume any outside counterpart eligible for both thresholds appears in the analysis. For any $n\ge6,L\ge10$ the intensities per base target must obey

$$ I(N\ge n+m,\lambda\ge L+d) \le O(N\ge n,\lambda\ge L). $$

Every contributing inside configuration maps into the indicated outside set. This reasoning requires no independence of richness and counts. One can replace the additive cap by a multiplicative one and also test for losses if nondecreasing counts, richness and acceptance are assumed. Different rectangles can reuse the same objects and the bounds must not be summed.

We estimated 3,024 inequalities in the original sample and 1,954 in the revised sample, requiring at least 5,000 selected systems on each side. With $m=1,d=3$, inside $N\ge7,\lambda\ge19$ exceeds outside $N\ge6,\lambda\ge16$ by 0.0625 ± 0.0103 in the original sample and **0.0413 ± 0.0094** in the revised sample. The revised simultaneous lower limit is 0.0109 with p=0.0010, or a lower limit of 0.0026 by Bonferroni t correction. The original apparent reach to $d=7$ falls away under the revised aperture restriction. For the separated sample the revised multiplier test rejects $d=2$, but Bonferroni does not. These are tests of an **upper limit** under fixed assumptions. Nothing here says that all galaxies supply three richness units, or that a violation identifies the stellar contribution of a particular LRG. Deduplication alone may violate the reporting condition. [Full search](../results/transport_grid.csv), [checks](../results/transport_checks.csv), [revised search](../results/published_transport.csv) and [discrete examples](../tests/test_transport.py) specify what was tested.

## 4 · The jump weighted by pressure or convergence

For a mark $Y$ define the marked jump $J_Y=\overline{AY}$. With the pairing and monotonicity assumptions and a mark unchanged in the boundary limit, $J_Y/J$ estimates the mean mark of the local admissions. Stable angular maps sampled at a fixed center could satisfy the last condition. A moving optical center or a line-of-sight contaminant complicates interpretation. If $Y$ itself changes for a system that stays selected, the numerator includes that change. With losses the statistic is a *signed ratio* and may lie outside the range of population averages. The purely observational estimands remain well defined for nonzero J.

Compare this ratio to the mean across eligible centers through

$$ H=\overline{AY}-\bar A\bar Y,\qquad
       \Delta_Y=H/\bar A. $$

Test $H=0$ before dividing by the uncertain jump. Propagate all three sample means jointly. Confidence sets invert the t test of $H-\Delta_Y J=0$ using the full first-order covariance. Weak J can give two exterior rays or the entire real line. The geographic delete-one and bootstrap computations use the original center groups throughout.

Use WH24 spectra or $z_{\rm WH}>0.70$ to keep a separate low-redshift photometric pair analysis in reserve. The pressure observable uses the [ACT+Planck DR6.02 CIB-deprojected map](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html), emissivity index 1.4 and temperature 24 K. Take the difference of unit-integral Gaussian averages with dispersions 0.75 and 3 arcmin, each truncated at 5.5 dispersions, with native pixel solid angle and a 17 arcmin clear footprint. Use the [ACT DR6 baseline convergence](https://lambda.gsfc.nasa.gov/product/act/actadv_dr6_lensing_maps_info.html) at positions also passing a 0.99 center mask, filtering the harmonic coefficients with cosine transitions over multipoles 100–200 and 1000–1500 and unit response between. These two filters sample different angular scales. No mass conversion is made.

![Weak constraints on the ACT marks](../figures/membership_act.png)

**Figure 4.** Original $\Delta_Y$ with 95% Fieller confidence sets. Colored points are the four planned comparisons. Gray points use $N\ge6$. Requiring both footprints repeats the primary convergence sample. The source masks exclude a large fraction of the available area around targets. The simultaneous and selection uncertainties of these exploratory comparisons exceed the pointwise intervals shown.

| Mark and threshold | Original centers | Original $\Delta_Y$ [95%] | Revised centers | Revised $\Delta_Y$ [95%] |
|---|---:|---:|---:|---:|
| $10^6y$, 6 | 96,521 | +0.252 [−0.145, 0.697] | 86,630 | +0.212 [−0.189, 0.640] |
| $10^6y$, 10 | 27,707 | +0.455 [−0.305, 1.273] | 19,900 | +0.562 [−0.144, 1.364] |
| $\kappa$, 6 | 60,433 | −0.0256 [−0.0784, 0.0227] | 54,229 | −0.0329 [−0.0889, 0.0159] |
| $\kappa$, 10 | 17,779 | +0.0063 [−0.0652, 0.0761] | 12,819 | +0.0075 [−0.0707, 0.0851] |

All four [original comparisons](../results/edge_primary.csv) have Holm p=0.868. The minimum [revised](../results/published_act.csv) Holm p is 0.465. The uncertainties allow large differences. With the source and inpaint masks the pressure estimate at six increases, but only 33,037 centers remain. The tighter DESI coverage cut or the three-tile restriction reduces the apparent effect. The distant LRG comparison has an unbounded set. [Map variants](../results/edge_controls.csv) include alternatives for pressure, CMB foregrounds and lensing, with curl and frequency-difference controls. The many [sensitivity checks](../results/edge_checks.csv) are not independent tests.

An explicit [toy selection](../src/actx/edge_mock.py) illustrates a failure. With only one-count crossings, every entrant has six members. The count-weighted ratio is nevertheless 9.9 because counts increase among surviving entries. In 1,800 simulated surveys per scenario the 95% Fieller set covers the entrant mark 95.1% of the time in a stable, monotone example. With removals it covers the signed target 94.7% of the time and the mean of entrants just 6.2%. Abrupt changes to the mark on crossing produce 1.9% coverage of the latent entrant average in another example. A moving radius can even change the sign of the measured jump. These [calibrations](../results/edge_coverage.csv) and [finite-width tests](../results/edge_toy.csv) explain why the large optical mark responses cannot be interpreted as admission means without a finder model.

## 5 · Finding the first aperture with a radius mark

Return to all 182,261 parent systems, with no cut on $a$. For each trial first aperture use the same local intercept calculation, now in units of the trial radius with $h=0.10$. Use

$$S=\log_{10}(r_{500}/{\rm Mpc})-\tfrac13\log_{10}M+\tfrac23\log_{10}E(z).$$

This measures the catalog radius relative to the scaling expected at fixed spherical overdensity with the stated mass. The optical mass and radius share some of their input galaxies. A galaxy crossing the **initial** aperture can alter the measured radius of a system even when that system is always admitted. We measure the centered moment $H_S$ in dex times weighted counts per unit trial coordinate. We retain the unmarked jump as a separate diagnostic. A ratio using this jump would be particularly difficult to interpret.

| Window | Aperture in Mpc | Unmarked jump | $10^3 H_S$ |
|---|---:|---:|---:|
| Broad | $E^{-1/3}$ | −0.0274 ± 0.0261 | −1.53 ± 0.81 |
| Broad | $E^{-2/3}$ | +0.0597 ± 0.0217 | +17.15 ± 0.73 |
| Separated | $E^{-1/3}$ | −0.0090 ± 0.0221 | +0.07 ± 0.71 |
| Separated | $E^{-2/3}$ | +0.0405 ± 0.0180 | +7.34 ± 0.65 |

The exponents differ by 16.28 and 7.65 standard errors in the two **paired** mark comparisons. With a common first aperture we see a much clearer change in the radius mark than in the overall number of spectroscopic pairs. The separated sample here uses the 129,627 parents with reference spectra. The sign at the published scale persists under changes in position, redshift, mass, multiplicity, imaging source, sample weights, angular size, smoothing width and geographic blocking. See the [fixed trials](../results/initial_primary.csv), [paired differences](../results/initial_paired.csv) and [diagnostics](../results/initial_checks.csv).

### A free fit in angular distance and redshift

A scale inferred from the catalog itself is useful when a finder prescription is unknown or changes with redshift. We knew the two candidate exponents before undertaking this fit. The following is a recovery exercise. Fit $R_1=A E(z)^{-\gamma}$ Mpc, or $b(z)=\ln (R_1/{\rm Mpc})=b_*-\gamma(\ln E-0.4)$. For $v=[\ln(R/{\rm Mpc})-b(z)]/h$, replace the local signed weight by

$$ W_h(v)=(v^3-3v)\exp(-v^2/2)/h. $$

This Gaussian derivative integrates over log distance to +1 on the inside and −1 on the outside, has zero first moment on either side and cancels a common curvature. A pure step of height D has response $D(1-w^2)\exp(-w^2/2)$ at a displacement of w filter widths. This links the search to [wavelet detection of singularities](https://www.di.ens.fr/~mallat/papiers/MallatSingDet92.pdf). Weight each pair with the centered mark and survey weight, sum and divide by the number of eligible targets as before. Use $h=0.04$.

![Locating an initial stellar-mass aperture using projected redshifts](../figures/stellar_radius.png)

**Figure 5.** Panel a shows the broad response divided by its estimated standard error. Each model pivots at $\ln E=0.4$. Panel b fixes the exponent at 2/3 and varies the normalization in seven redshift intervals of width 0.1, with the abscissa evaluated at each interval's mean log E. Dots mark the largest standardized response in each. Panel c shows the common scaled coordinate with pointwise standard errors. Panel d shows the effect of bandwidth on the fitted exponent, with local standard errors. Negative lobes in panels b and c are expected even for a single ideal step.

Over 3,136 locations in the [grid](../results/location_grid.csv), the largest standardized responses are 22.96 and 11.30, compared with per-field 95% geographic multiplier maxima of 3.67 and 3.62. The distant and random controls each fall below their scan thresholds. Fixed angle and fixed proper distance yield broad maxima of 2.36 and 3.56. In the seven redshift intervals the strongest feature falls at 1.000 or 1.005 times the published scale. Refine the **amplitude** maximum near the best grid location with the unbinned observations. Infer local errors by applying the inverse Hessian to the geographic scores of the two first derivatives, including the derivative of the centering operation. [Peaks and controls](../results/location_peak.csv), [width and split checks](../results/location_checks.csv) and [redshift slices](../results/location_slice.csv) give

| Window | $A$ [marginal 95%] | $\gamma$ [marginal 95%] | Correlation of $\ln A,\gamma$ |
|---|---:|---:|---:|
| Broad | 1.0011 [0.9923, 1.0099] | 0.6630 [0.6422, 0.6839] | 0.965 |
| Separated | 0.9949 [0.9752, 1.0150] | 0.6494 [0.6036, 0.6951] | 0.975 |

Two fixed geographic partitions give broad exponents 0.6624 and 0.6641. A [separate calculation](../results/location_verify.csv) using reverse Astropy sky matching, Hermite polynomials and Nelder–Mead optimization recovers the powers within $10^{-9}$. Those checks concern repeatability. The broad pivot $b_*=-0.26414\pm0.00117$ is about 2.2 nominal standard errors above the journal value $-0.26667$. Varying the bandwidth from 0.08 down to 0.0125 moves the measured pivot from −0.2602 to −0.2646. The marginal intervals alone hide this discrepancy.

In [simulated catalogs](../results/location_mock.csv) with $A=0.956,\gamma=0.54$, 800 realizations per scenario and 96 independent regions per realization, clean-sample marginal coverage of the exponent is 93.6% and joint coverage 92%. A change of slope reduces joint coverage to 52%. Correlated distance and E errors give marginal exponent coverage of 86%. A redshift-dependent change of coordinate shifts the recovered exponent by −0.05 and destroys nominal coverage. These experiments start near the known feature and test local inference. They do not calibrate the probability of identifying a spurious feature over an arbitrary family of finders. The data clearly separate the two candidate exponents. They do not support sub-percent accuracy on the exact aperture prescription.

## 6 · How much of the projected excess changes sharply?

Let $D_{s,\pm}$ and $B_{s,\pm}$ be the LRG and scaled random intensities on either side of $x=1$ in window s. Use $-$ for inside, $+$ for outside. Form $F_{s,\pm}=D_{s,\pm}/B_{s,\pm}$ and compare the *change* of this ratio in the separated window with its change for distant redshifts ($u\ge0.08$). At six members in the original sample the separated ratio changes from 1.050 [0.976, 1.129] outside to 1.412 [1.333, 1.496] inside. The inside-to-outside ratio is 1.345 [1.225, 1.476]. After division by the corresponding distant ratio the factor is **1.318 [1.179, 1.474]**, or **1.338 [1.190, 1.505]** on the revised sample. These intervals use correlated log contrasts. With the tighter lower limit $u\ge0.02$ the two estimates are 1.293 and 1.310.

For $P_{s,\pm}=D_{s,\pm}-B_{s,\pm}$, consider instead

$$
 f=\frac{P_{{\rm sep},-}-P_{{\rm sep},+}}{P_{u<0.05,-}}.
$$

Here the denominator is the **full projected excess just inside**, distinct from the jump in section 2. On the original selection $f=17.15$% [12.49%, 21.68%], with 9.2% for WH24 spectra alone and 23.1% for the remaining central matches. On the revised selection $f=19.98$% [14.56%, 25.21%]. These are local net-density comparisons. Large-scale clustering of separated galaxies, angular incompleteness and the way a spectroscopic redshift is chosen could all affect the answer. [Original](../results/projected_edge.csv) and [revised](../results/published_projected.csv) tables include estimates with different control assumptions.

![A second feature outside membership](../figures/stellar_projected.png)

**Figure 6.** Original selection. Data-to-random radial densities divided by the corresponding ratio at $u\ge0.08$, with pointwise 95% intervals. Left, a depression at $x\simeq1.4$–1.7 follows the membership jump. Right, separating by reported radius ratio a exposes a deficit at small a and an excess at large a just inside $q=1$. These are [binned profiles](../results/projected_annuli.csv), with the second coordinate and subdivisions in the [profile table](../results/redistribution_curves.csv).


## 7 · A dip without a deficit of galaxies in the input sky

Suppose a projected galaxy increases a cluster's assigned $r_{500}$ when $R$ falls below $r_1$. Its assigned x then changes discontinuously. Even an otherwise uniform distribution can acquire a gap. A distribution of radii broadens the gap. We tested how much of the observed feature could be predicted **from the measured first-aperture change**, without fitting the amplitude of the dip.

Let $j(a)$ be the jump per unit q per selected center of given a, after averaging over its other properties. Approximate the extra intensity for $q<1,x>1$ by $j(a)q$ per unit q, a constant offset per unit solid angle in the small-angle limit. Since $q=ax$, the predicted change in counts per $x\,dx$ is

$$ \mathbb E\!\left[j(a)a^2\,\mathbf{1}_{ax<1}\right]. $$

For a bin $[l,v)$ the extra count is

$$\tfrac12\mathbb E\left[j(a)\{\min(1,av)^2-\min(1,al)^2\}\right].$$

The average includes every eligible system. The kernel multiplying $j(a)$ vanishes at $a\ge1/l$. We can therefore replace $j(a)$ by the observed first-aperture signed intercept on each target and take a simple average. With $l\ge1.20$, $h=0.10$ and even $h=0.15$, nonzero contributions avoid the membership aperture. The largest absolute change from using spherical areas in the coefficient check is $1.6\times10^{-8}$. A slowly varying residual background, the radial extent of the hypothesized response and a second selection scale remain sources of uncertainty.

![Redistribution from the measured change of radius](../figures/stellar_redistribution.png)

**Figure 7.** Panels a and b show the geometry and a uniform simulation. Initially $a=0.61$ for the illustration in a. In b the initial ratios have a spread and 70% of pairs have a change of +0.049 inside. The total unmarked step in q is zero. Panel c shows estimated jumps for the separated window in [bins of a](../results/redistribution_bins.csv) with at least 1,000 systems. Panel d shows the prediction plus a constant 0.21 for display. Errors are pointwise standard errors. The contrast used below removes a constant and a linear trend.

Define a dip C by subtracting the mean density in [1.40, 1.70) from a linear interpolation of the flanks [1.20, 1.35) and [1.90, 2.10), using the $x\,dx$ centroid of each bin. These windows were chosen after seeing the full-catalog profiles. C is in weighted LRG per target per $x\,dx$. The training kernel and evaluation bins can share pairs within a region. We include that covariance and also make [predictions on separate geographic folds](../results/redistribution_folds.csv).

| Separated window | Measured C | Predicted C | Predicted / measured [95%] |
|---|---:|---:|---:|
| Original | 0.02172 ± 0.00302 | 0.01332 ± 0.00297 | 0.61 [0.33, 0.99] |
| Revised | 0.02011 ± 0.00305 | 0.01371 ± 0.00326 | 0.68 [0.35, 1.15] |
| Original, subtract randoms | 0.02070 ± 0.00335 | 0.01505 ± 0.00343 | 0.73 [0.38, 1.24] |
| Original, $z_{\rm WH}\le0.7$ | 0.02367 ± 0.00403 | 0.00502 ± 0.00392 | 0.21 [−0.12, 0.60] |
| Original, $z_{\rm WH}>0.7$ | 0.01908 ± 0.00455 | 0.02455 ± 0.00486 | 1.29 [0.69, 2.61] |

One geographic subset predicts 0.0104 ± 0.0045 for the other, where we measure 0.0191 ± 0.0042. In reverse the corresponding values are 0.0156 ± 0.0039 and 0.0251 ± 0.0043. Both differences allow zero. These are cross-checks of a model chosen on pooled data. The residual is large for systems with angular membership radius above 1.15 arcmin (+0.0192 ± 0.0056) and reverses for smaller systems (−0.0086 ± 0.0052). These [subgroup results](../results/redistribution_checks.csv) are exploratory. Neither distant LRGs nor randoms have a comparable depression. There is no decisive evidence of a [further sharp jump at x=1.5](../results/redistribution_sharp.csv).

In the uniform example, integration in the original separation followed by a change of radius gives $C=0.06287$ in simulation units. The equation above reproduces this contrast. A varying interior slope, a mask, curvature or a second feature can all bias the prediction in [stress tests](../results/redistribution_mock.csv). This model illustrates a mechanism capable of generating part of the measured dip. Extrapolating one local measurement at $q=1$ throughout the interior remains a strong assumption. In particular we cannot identify the dip with a physical underdensity or measure the fraction of clusters moved by a projected galaxy.

## 8 · Uncertainties, provenance and replication

We assign all pairs of a given center to the center's geographic cell. The usual grid uses 6° declination intervals, with the number of longitude divisions rounded from $60\cos\delta$ at the interval center. For a vector of per-center terms $T_i$, define $s_g=\sum_{i\in g}(T_i-\bar T)/n$. With B populated cells estimate covariance by $[B/(B-1)]\sum_g s_gs_g^\mathsf{T}$. Propagate through nonlinear functions using their joint gradient, with a t reference on $B-1$ degrees of freedom for ordinary contrasts. For instance the first-order centered term for H is $(A_i-\bar A)(Y_i-\bar Y)-H$. Ratio confidence sets use the same covariance. For the joint searches, multiply all components of each centered cell score by a common independent standard Gaussian variate and recompute the required maximum. The reported bands and corrections refer to their stated windows or test families. The sequence of scientific questions was adaptive. The nominal coverage does not account for the entire sequence.

Nearby centers in different cells can share tracers or map noise. Large-scale sky fluctuations, correlations between redshift sampling and the optical catalog, hard cuts on quantities that change under selection, and smoothing or rounding of the radial edge can all survive these errors. Wider cells, altered boundaries, kernels, weight choices, redshift controls, analytic toys and independent pair-finding code probe distinct subsets of those problems. A definitive calibration of admissions would require a rerun of the finder with realistic projected galaxies, velocities, image blending, survey completeness and competing candidates.

The repository records [input sources](../data/sources.json), [acquisition ledger](../data/acquisition.json), [chronological findings](../research/log.md) and [environment](../environment.yml). Use the [offline driver](../scripts/reproduce.sh) from the project root. After the earlier preparation stages through background, the relevant stages are membership_edge, edge_marks, joint_thresholds, first_aperture, redistribution and plots. Read the protocols for [membership](../research/pivotal_plan.md), [maps](../research/pivotal_act_plan.md), [joint constraints](../research/transport_plan.md), [randoms](../research/background_edge_plan.md), [initial aperture](../research/initial_edge_plan.md), [location fit](../research/location_plan.md) and [redistribution](../research/redistribution_plan.md). The two versions of the WH24 formula and the subsequent correction are retained. The tests are on public catalogs and ACT fields, with no access to the authors' original finder execution.

