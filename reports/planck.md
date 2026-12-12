# Does the optical ordering recur in Planck lensing outside the ACT footprint?

**Working report X–Y · 12 December 2026.** [Planck tests](../research/planck_plan.md) · [Transfer tests](../research/transfer_sky_plan.md) · [Original ACT comparison](rankings.md) · [Measurement log](../research/log.md)

## The main result

On sky more than one degree beyond the ACT lensing footprint, Planck measures **lower** long-wavelength convergence at the higher catalog mass in pairs of WH24 systems with the same number of candidate members. In the photometric sample at $0.70<z\leq1.10$, the high-minus-low difference is $(-1.074\pm0.324)\times10^{-3}$. After balancing the central stellar mass distribution it is **$(-1.329\pm0.376)\times10^{-3}$**. The direction agrees with ACT. This separate-area measurement makes an effect confined to the ACT reconstruction less plausible. The same optical selection operates in both areas.

Three findings limit the interpretation.

1. On the *same* sky as ACT, the ordinary Planck difference is small. Both instruments give similar mean signals at the matched targets, but their response to the ordering can differ. Evidence for a discrepancy depends strongly on the range of angular scales and on how the uncertainty is calibrated.
2. Reversing the ranking gives a positive difference in the primary comparisons. That result is sensitive to stricter Planck mask cuts. The negative optical-mass comparison is more stable.
3. Spectroscopic galaxy counts predict some of the ordering in a transfer from ACT to Planck. The absolute prediction accuracy on optical pairs is poorly constrained. Neither a complete account by the observed galaxy field nor a distinct physical residual has been established.

Throughout, $K=10^3\kappa_{\rm long}$ denotes dimensionless **filtered** convergence multiplied by 1,000. Errors are one geographic standard error except where explicitly specified. The tables give convergence in native units. A negative contrast need not mean negative mean convergence in either group. The measurement cannot establish which halos have larger intrinsic masses.

## Data, matching and separation

We used the [ACT DR6 lensing release](https://lambda.gsfc.nasa.gov/product/act/actadv_dr6_lensing_maps_info.html), the public [2018-like reconstructions of Planck PR4](https://github.com/carronj/planck_PR4_lensing/releases/tag/Data), [WH24](https://iopscience.iop.org/article/10.3847/1538-4365/ad409d) and [DESI DR1](https://data.desi.lbl.gov/doc/releases/dr1/). The Planck archive contains the minimum-variance combination (MV), temperature-only (TT) and polarization-only (PP) data, the associated mean fields and the mask. See [Carron, Mirmelstein & Lewis](https://arxiv.org/abs/2206.07773) for reconstruction choices. The public 2018-like variant differs from their most sensitive analysis. No Planck or ACT reconstruction simulations enter this comparison.

The optical masses $M$ range from 0.47 to 3 in units of $10^{14}\,M_\odot$. The group count $N$ ranges from 6 to 15. Let $m=\log_{10}M$, and let $B$ be the central log stellar mass. Within each sky cell of nominal width 6°, imaging source, redshift bin of width 0.02 and integer $N$, compare each distinct pair with unequal ranking variable. Give the pair weight $2/n_s$ for stratum size $n_s$. Orient it from lower to higher rank. For the two balanced comparisons, tilt those positive weights to balance the mean redshift and a spline basis in the other optical variable, including interactions with $N$, redshift and imaging. This matches moments of the distributions. The matched partners can still differ. See the [estimator and validation](rankings.md).

We calculate differences in the same angular band in the two experiments. Apply a 1.6′ FWHM Gaussian and a window rising from zero to one over $40<L<100$, flat to 350, falling to zero by 600, with half-cosine edges. Evaluate spherical harmonics at the exact optical position. The filter has both signs in real space.

![Equatorial footprints of the optical comparisons and the independent-area forecast](../figures/pr4_sky.png)

*Equatorial coordinates in a Mollweide projection, right ascension increasing to the left. Panel a shows candidate directions from the two main samples. Panel b shows area grid points. Actual forecast training in each sector excludes additional sky. Blank regions include gaps between groups, incomplete survey coverage and masks.*

- **Separate sky.** The Planck center mask must be valid. Collect all NSIDE 128 parent pixels containing any positive ACT lensing mask pixel. From the distance to the closest occupied parent center subtract the maximum parent radius. Require the result to exceed 1°. This conservative buffer excludes more sky than a center-only cut. Filtered fields on either side can remain correlated.
- **Shared sky.** Start from the earlier ACT sample with valid convergence and thermal measurements, then apply the same Planck center cut. Both measurements use identical positions and pair weights. This is a paired comparison. The ordinary main-sample correlation between the instruments' geographic contributions is 0.44.
- **Geometry checks.** On the same 22,869 grid directions passing the mask under two candidate frame conventions the long-band MV correlation with ACT was 0.468 after rotation to Galactic coordinates and 0.00040 without. A second implementation rotates the coefficients into equatorial coordinates and projects adjoint spherical harmonics of the endpoint weights. Agreement with point synthesis across 144 previous contrasts was better than $3\times10^{-13}$ in $\kappa$.
- **Mean fields.** The supplied MV data have projection coefficient 0.005 onto the MV mean field at $2\le L<20$. We infer that subtraction has already occurred. We use the data as supplied and test adding or subtracting the file again. In the separate-sky balanced $m$ comparison those choices give $-1.320$ and $-1.338$ respectively in $K$.

[Archive contents](../results/pr4_members.csv) · [Geometry](../results/pr4_sky.csv) · [Mean fields](../results/pr4_mean_fields.csv) · [Optical coverage](../results/pr4_coverage.csv) · [Harmonic checks](../results/pr4_window_check.csv)

## X1 · A planned comparison of six Planck measurements

The earlier ACT measurements set the directions of three predictions. The protocol preceded the Planck optical measurements. The one-sided tests use the geographic contributions of both the matched statistic and fitted weights, with Holm adjustment over three orderings in two regions. The original search leading to the ACT hypothesis is outside this family.

| Ordering at the same $N$ | Planck beyond ACT | Adjusted p | Planck on shared sky | Adjusted p | ACT on shared sky |
|---|---:|---:|---:|---:|---:|
| Higher $m$ | −1.074 ± 0.324 | 0.00248 | −0.310 ± 0.295 | 0.147 | −0.985 ± 0.196 |
| Higher $m$ at balanced $B$ | −1.329 ± 0.376 | 0.00134 | −0.782 ± 0.340 | 0.0365 | −1.320 ± 0.233 |
| Higher $B$ at balanced $m$ | +0.793 ± 0.371 | 0.0365 | +0.857 ± 0.361 | 0.0365 | +0.593 ± 0.217 |

The separate area has 205,483 candidates, 183,189 supported for $m$ and 183,095 for $B$. The shared area has 231,784 candidates with 212,411 supported in either ordering. The three contrasts share many of the same pairs. Removing the count match yields an ordinary $m$ difference of $-0.292\pm0.273$ beyond ACT and $+0.002\pm0.268$ on the shared area.

![Optical rankings on separate sky and the differences on identical pairs](../figures/pr4_orders.png)

*The main sample is shaded. The two lower-redshift groups are additional checks. The lower photometric group excludes masses at or above 1 in the stated units to preserve a separate pair study. A fourth group at $1.10<z\le1.35$ has especially imprecise separate-area results and enters the pooled diagnostics below.*

Beyond ACT the TT comparison gives $-1.449\pm0.403$ for $m$ at balanced $B$, and PP gives $-0.740\pm1.182$. The ordinary PP difference has the other sign at $+0.542\pm0.993$. The strength of the measurement therefore depends substantially on temperature. In the lower-redshift spectroscopic sample, the separate-sky balanced comparisons give $-1.88\pm0.60$ and $+1.55\pm0.66$. Other populations are less consistent.

[Primary tables](../results/pr4_primary.csv) · [All measured fields](../results/pr4_fields.csv) · [Geographic contributions](../results/pr4_scores.csv)

## X2 · How seriously should we take the instrument difference?

The main ordinary $m$ difference on shared sky is $K_{\rm PR4}-K_{\rm ACT}=+0.675\pm0.273$. That is 2.47 standard errors in a comparison suggested by the results themselves. A second concern is whether differences are larger in a narrower range of scales. We tested the four optical populations and three orderings per population as a correlated 12-vector.

### Why the null distribution matters

The long-band Wald statistic is 17.22 for 12 coordinates, nominal $p=0.142$. Testing the low and middle bands together gives 27.36 on 24 coordinates, $p=0.288$. But multiplying the long window by an additional cosine that tapers from 350 to 400 gives 30.92 on 12 coordinates. A chi-square tail gives $p=0.00203$, or 0.0304 after Holm correction over three reconstructions and five window choices including the joint test. None of the 144 individual instrument contrasts survives its own family adjustment. The covariance is estimated from the same sample, and combining the regions into larger units makes the inverse covariance unstable.

For a second calibration, let $c_g$ denote the vector of **raw** Planck-minus-ACT contributions in region $g$, keeping the optical weights fixed. Under independent joint sign symmetry, changing each $c_g$ to $s_gc_g$ for $s_g=\pm1$ leaves $H=\sum_g c_gc_g^\mathsf{T}$ invariant. Use

$$
Q=\left\| H^{-1/2}\sum_g c_g\right\|^2
$$

on the supported column space. This avoids holding an estimated, centered covariance fixed while perturbing its own data. Rank the observed $Q$ with the simulated values for each test, then compare the smallest observed rank against the corresponding minima in the same draws. This supplies a global-null probability if the symmetry assumptions hold. Neighboring regions can be correlated, and a nonzero local difference due to genuine sky response can break symmetry.

At 400 the MV result gives $Q=27.05$ with 199,999 sign draws, $p=0.00543$, Holm $p=0.0815$, and a joint minimum-rank probability 0.0508. Changing the grouping and origin of the larger regions gives probabilities from 0.033 to 0.54. Treat these as sensitivity analyses.

[Band contrasts](../results/pr4_gaps.csv) · [Wald tests](../results/pr4_gap_joint.csv) · [Regional sign tests](../results/pr4_gap_signs.csv) · [Raw contributions](../results/pr4_gap_raw.csv)

### Searching cutoffs

After seeing that the ordinary $m$ differences at 400 had the same sign in all four groups we tested a common direction. We weighted the four differences by inverse regional second moments, unchanged by sign flips. The scan covered the long, low and middle windows plus 46 additional cutoffs at 150–600 in steps of 10, each tapering over the last 50 multipoles and multiplying the original window. Include the three individual pooled directions and the 12-vector, plus the joint low and middle vector, for MV, TT and PP. This gives 591 correlated tests.

At 330 the common ordinary $m$ gap is **$+0.385$ on a null scale of 0.104** in $10^3\kappa$. The minimum-rank probability is 0.0159 from 99,999 sign draws. Holm gives 0.0887. The selected direction is important here. The 12-dimensional test at 400 now has adjusted probability 0.303. In the full long band the pooled test gives 0.360.

![Dependence on multipole cutoff and the assumed covariance](../figures/pr4_scan.png)

*Ordinary optical-mass ordering, pooled over four populations. The curves change the upper taper. Points show the two preferred cutoffs under regional and isotropic calibrations. The plotted probabilities include the other orderings, reconstructions and windows searched. The history of selecting the optical contrast after inspecting ACT remains outside the adjustment.*

For an alternative model we fit the simultaneous band powers of six maps at 161,977 uniform directions on the overlap. Cosine windows in amplitude, spaced by 40 multipoles, form a partition of unity in power over the analysis band. Interpolate their covariance matrices. For comparison $i$, transform its signed point weights to $W_{i,Lm}$. The Gaussian covariance for two filters $F$ and $G$ is built from

$$
\sum_L F_LG_L C_L^{ab} \sum_{m=-L}^L W_{i,Lm}^* W_{j,Lm}.
$$

The sum carries spatial correlations across cell boundaries. Use the measured spectra for the gap maps $a,b$, then test an alternative with per-cell amplitudes estimated from the RMS at $660<L<950$, shrunk toward the common value in poorly sampled cells. These higher modes can remain coupled to the analysis modes. Use inverse model variances for the pooled means and 49,999 joint simulations. At 330 the main-sample model error is 14% larger than the regional scale. The pooled gap becomes $+0.370\pm0.118$ with scan probability 0.127. The largest excursion moves to 480, adjusted $p=0.098$ or 0.108 with modulation. These working sky models omit reconstruction non-Gaussianity and selection-dependent noise. There is **no robustly calibrated detection of an instrument discrepancy**.

[Regional scan](../results/pr4_scan_joint.csv) · [Map powers](../results/pr4_joint_power.csv) · [Gaussian scan](../results/pr4_scan_gaussian.csv) · [Error comparison](../results/pr4_gaussian_se.csv)

### Selection on ACT and relative calibration

The shared sky measurements are correlated. In the Gaussian approximation, for two zero-mean contrasts the part of the PR4 measurement predictable from ACT is its covariance with ACT divided by the ACT variance, times the ACT value. In the main $m$ comparison the coefficient is 0.652. After removing that contribution, the three Planck residuals have $t=1.25,0.25,1.54$. Projecting all 12 ACT measurements or predicting separately by multipole does little to change the result. This operation also suppresses a common signal. Treat these as [incremental evidence checks](../results/pr4_innovation.csv). Depending on the assumed true ACT mean, [conditioning on the selected ACT vector](../results/pr4_conditional.csv) moves the pooled long-band $t$ from 3.08 to 1.52.

[Kim et al., section 3.3](https://arxiv.org/html/2407.04606v2#S3.SS3) estimate transfer corrections tailored to the survey footprint and reconstruction. Those corrections cannot simply be adopted for the present weighted point statistics. To check the hypothesis of a constant relative gain we used **the same pairs twice**. With the same weights estimate the signed high-minus-low difference $D$ and the mean of the two endpoints $S$, subtracting a uniform reference within their sky cell. A constant gain $\alpha$ would multiply both $S$ and $D$. We estimate $\alpha=S_{\rm PR4}/S_{\rm ACT}$ with a Fieller confidence set. Include the full covariance between those four measurements in the error on $D_{\rm PR4}-\alpha D_{\rm ACT}$. We also test whether the two-by-two matrix can have rank one by minimizing the moment distance over all possible relative responses and using a conservative two-dimensional reference distribution.

At 330 on the pooled ordinary $m$ comparison, $\alpha=1.001$ [0.904, 1.101] at 95% confidence. The residual is $+0.370\pm0.104$. Over 54 pooled comparisons the linearized test gives adjusted $p=0.0246$ while the conservative rank test gives 0.0929. The same calculation in the long band gives $\alpha=0.950$ [0.858, 1.046] and residual $+0.568\pm0.211$. A constant gain estimated at these positions has little effect. Mask leakage, a response varying within the band, correlated foregrounds or chance remain viable. [Results](../results/pr4_response.csv) · [Pooled covariance](../results/pr4_response_cov.csv)


## X3–X4 · Masks, null reconstructions and displacements

When the ACT buffer increases to 5°, 10° and 20°, the separate-sky $m$ contrast at balanced $B$ is $-1.293\pm0.402$, $-1.499\pm0.463$ and $-1.371\pm0.578$ respectively. The last cut leaves 61,952 supported systems. The two imaging sources agree closely. In the northern and southern Galactic hemispheres the estimates are $-1.785\pm0.424$ and $+0.149\pm0.802$. The latter is a warning against universal extrapolation. The results also allow substantial statistical variation.

For a more detailed mask check we measure distance to the nearest center of any of the 16.6 million excluded NSIDE 2048 Planck pixels. The pixel radius bounds the clearance error at 1.79′. In the strictest separate-sky cut, the 105,479 supported $m$ endpoints more than 60′ from a hole give $-1.187\pm0.538$ at balanced $B$. The reverse comparison gives only $+0.080\pm0.530$.

![Sensitivity to clearance and the contributions of individual instruments](../figures/pr4_masks.png)

*Panel a refits each separate-area comparison at the indicated minimum distance. Panel b partitions the original shared pairs by the number of endpoints near a hole. No change to the original ordering or within-stratum weights. The last column is the difference between two conditional means and includes their covariance.*

At 330 the pooled gap on shared pairs is larger when both positions are near a Planck hole. The increase of $+0.466\pm0.269$ arises mostly from the ACT change of $-0.521\pm0.244$. The PR4 change is $-0.054\pm0.326$. The locations of the holes can select real astrophysical differences. On the ACT CIB-deprojected mask, switching from baseline to CIB-deprojected convergence changes the gap from $+0.385\pm0.113$ to $+0.400\pm0.113$.

A pooled ACT curl signal at 330 has nominal $t=2.37$. Repeating the spectral search on curl, the ACT frequency difference, the two temperature versus polarization contrasts and the Planck mean field gives a smallest adjusted regional-sign probability of 0.552 over 985 tests. The curl test at 330 gives 0.885 under that calibration. These tests have uneven power.

![Right ascension displacement test and results at opposite 4 degree shifts](../figures/pr4_shifts.png)

*Central stellar mass ordering at balanced optical mass in the long band. Left, standardized differences with positive versus negative displacements in right ascension, keeping the original sample. Shading gives the simultaneous 95% sign envelope across 102 curves. Right, only targets with valid masks at both displaced positions. Angles in right ascension give different physical separations at different declinations.*

Nine of the large-offset tests initially exceeded a within-series envelope. None passed a simultaneous test over 480 shifts of at least 2°. After examining them, an east-minus-west comparison at ±4° stood out on the main ACT sample with separate mask checks, adjusted $p=0.0255$ across 336 comparisons. Requiring a common set of targets changes the ACT difference to $+1.143\pm0.340$, with Planck $+1.023\pm0.529$. Their paired difference is $-0.120\pm0.489$. The signal varies in sign across samples. A denser fixed-target search using the exact Fourier series in right ascension gives $p=0.781$ for the ACT 4° feature after allowing for 10,200 tested values. Unmasked lags can cross footprint boundaries. These outcomes indicate sensitivity to the search choices.

[Selection checks](../results/pr4_checks.csv) · [Clearance](../results/pr4_clearance.csv) · [Fixed pair components](../results/pr4_edges.csv) · [Control search](../results/pr4_null_scan.csv) · [Offset tests](../results/pr4_shifts_far.csv) · [Parity](../results/pr4_shifts_parity.csv) · [Common mask](../results/pr4_both.csv) · [Dense scan](../results/pr4_lags.csv)


## Y · Can ACT-trained galaxy maps predict Planck on different sky?

We kept the [V5 forecast](../research/tomography_plan.md) fixed. In each of seven redshift slices at $0.4<z<1.1$, project DESI luminous red galaxy counts minus scaled randoms through the same angular filter as the convergence. Use the ACT regression coefficients learned at uniform directions with adequate DESI coverage, centering within sky cells. An evaluation sector spans 30° of right ascension. Its fit excludes calibration cells centered there and in a further 12° buffer on either side. We recovered all 84 previously tabulated coefficients without fitting to the Planck targets.

The new test compares forecast and observation in *differences* on the separate sky. We use the $m$ ordering at balanced $B$. The spectroscopic set here spans $0.4\le z\le1.1$ and the photometric one $0.7<z\le1.1$. Both require DESI coverage, so this is a subset of the sky on which we observed the optical and Planck effects. It is not an independent test of the entire sequence of hypotheses.

Let $x=f_i-f_j$ be a forecast difference and $y=K_i-K_j$ the measured Planck difference. The loss reduction over predicting zero is

$$
G = \frac{\langle 2xy-x^2\rangle}{\langle y^2\rangle}.
$$

The angle brackets use the **positive** pair weights, with the same weights applied to the signed means. We differentiate the training fit and the optical balance constraints in the same sky cells and allow their errors to covary. The derivative calculation agrees with 154 finite perturbations to within $2.5\times10^{-9}$ standard errors. The primary family covers gain above zero, negative forecast and nonzero residual for each sample. Only the residual test is two-sided. The measured difference appears for context.

| Separate sky | Photo | Spec |
|---|---:|---:|
| Supported targets | 17,781 | 7,752 |
| Pair comparisons | 30,137 | 12,387 |
| Forecast $K$ difference | −0.659 ± 0.188 | −0.217 ± 0.269 |
| Measured $K$ difference | −3.138 ± 1.207 | −3.935 ± 1.730 |
| Residual $K$ difference | −2.479 ± 1.148 | −3.718 ± 1.796 |
| $G$ in percent | +0.72 ± 0.45 | +0.20 ± 0.59 |
| Holm p for forecast | 0.00187 | 0.421 |
| Holm p for residual | 0.163 | 0.165 |
| Holm p for gain | 0.172 | 0.421 |

The **negative photometric forecast** is the only member of this family that passes. The forecast and measurement are positively correlated (0.091 ± 0.018 and 0.066 ± 0.025), but the amplitude of the forecast matters for actual squared error. The spectroscopic gain depends strongly on a few regions. Its effective count $1/\sum_g s_g^4$ for unit-norm geographic influences $s$ is just 3.49. Omitting one region can move the estimate to 0.66%, and deleting some larger regions reverses its sign. The nonlinear optical balance fails in the 2,808-object photo subset with a closely matching central spectrum. A simpler linear version is labeled separately.

![Transferring a DESI-based prediction of ACT convergence to Planck](../figures/pr4_transfer.png)

*Signed differences use the restricted optical targets. Filled squares show uniform directions centered on their own 6° sky cells. The lower three open squares change the angular window or estimate signed forecast coefficients after subtracting the split-tracer noise covariance. They refer to uniform directions beyond ACT. The correction worsens the measured forecast error.*

[Primary transfer](../results/transfer_primary.csv) · [Refits](../results/transfer_errors.csv) · [Checks](../results/transfer_checks.csv) · [Exclusions](../results/transfer_exclusions.csv) · [Calibration tests](../results/transfer_risk.csv)

### A check independent of optical target weighting

At 23,360 equal-area directions with adequate DESI coverage beyond ACT, the same model gives a correlation of $0.0779\pm0.0126$ with Planck and a gain of $0.490\pm0.293$ percent relative to a cell mean. The planned one-sided $p=0.0479$ is **marginal**. Delete-group refits from 6° to 36° give $t=1.33$ to 2.06. Higher and lower grid densities give gains of $0.501\pm0.294$ and $0.646\pm0.343$ percent. Relative to the uniform gain the pair gains differ by $+0.232\pm0.299$ and $-0.289\pm0.536$ percentage points. The comparisons include shared sky and training uncertainty. We do not resolve a difference specific to the optical pairs.

The fitted slope for observed Planck against forecast on separate sky is $0.695\pm0.131$ with delete-cell errors. The corresponding slope on 21,318 uniform directions on shared sky is $1.020\pm0.108$. The paired difference is $-0.325\pm0.159$. An uncertain regression coefficient inflates predicted power. For centered design Gram matrix $A$ the inflation under independent training noise with covariance $V$ is $\mathrm{tr}(AV)$. Estimated with training influences, that term accounts for about 4.2% of prediction power on the distant directions. A second estimate uses cross-products of forecasts from disjoint halves of the training regions in 128 random splits. It gives 3.8%. Both sensitivity corrections give a slope near 0.725 with error about 0.139. This is a possible regional fluctuation. The magnitude and significance are insufficient for a claim of inconsistent astrophysics, instrumental transfer or survey calibration.

[Uniform directions](../results/transfer_area.csv) · [Matched minus uniform](../results/transfer_pair_minus_area.csv) · [Regional refits](../results/transfer_area_refits.csv)

## What survives

The separate-sky Planck result strengthens the case that the **optical selection carries a negative large-scale lensing contrast at fixed raw count**. It persists in several stringent sky cuts. The reverse ordering is less secure. On shared sky the Planck and ACT fluctuations are coupled, so treating their significances as independent would overstate the replication. The proposed ACT-to-Planck prediction is useful as a diagnostic of joint optical and spectroscopic selection. It does not determine a fraction of projected matter, a causal mechanism, or a change in cosmological parameters.

To reproduce, follow the [project instructions](../README.md) through the tomography and conditional stages, then run the planck, transfer_sky and plots stages in the [offline driver](../scripts/reproduce.sh). See the [replay record](../research/reproducibility.md) and the [input manifest](../data/sources.json). All results are local working results. No priority claim is made.

