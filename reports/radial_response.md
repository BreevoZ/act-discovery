# How a galaxy selection changes the radial distribution of ACT clusters

**Z27 · An empirical test of a geometric response · 13 December 2026**

A galaxy can have many close and many distant neighbors at the same average separation in projected area. Such galaxies preferentially have fewer neighbors at intermediate separations. We find this redistribution even in a **different catalog of objects**. In two red galaxy samples, one unit of excess spread predicts about 12–13% fewer redshift-compatible ACT cluster pairs at intermediate radii, relative to the marginal mean at those radii. The fitted slope changes sign towards both edges. A smaller X-ray test gives mixed results.

The starting point was a negative displaced control in [Z26](cylinder_shape.md). It has two parts. A radial association contributes to the average of that control over possible directions. The largest measured deficit in BOSS CMASS, however, comes from cluster sightings **without redshift agreement**. It is unusual in direction and sensitive to the galaxy mask. The optical calculation alone cannot explain the measurement.

## Why expect this?

Apertures used for optical cluster selection can influence apparent [radial and clustering features](https://arxiv.org/abs/1702.01682). Here we start with spectroscopic galaxies and ask about a conditional *slope*, using the [ACT DR6 cluster catalog](https://arxiv.org/abs/2507.21459) at their projected positions. Neither the optical radius nor its inner angular cut is a putative physical halo boundary.

Use the previous [optical definition and nuisance fits](cylinder_shape.md) and the [plan written after the displacement result](../research/radial_response_plan.md). Around a center at comoving distance $\chi$ and redshift z, set $b=2\chi\sin(\theta/2)$, $a=2\chi\sin(3'/2)$ and $u=(b^2-a^2)/(12^2-a^2)$. Distances here are in comoving $h^{-1}$ Mpc. For the neighbor list take other spectra of the same sample at $0\le u<1$ and $|\Delta\chi|<24$. U is the sum of squared deviations of u above its conditional mean, in units of a reference standard deviation given count n and the sum of u. A positive U means more spread. It need not have unit variance in the data.

Divide the annulus into ten equal solid angles. Quote counts per center **per tenth** by averaging over bins in each band. The middle covers $0.2\le u<0.8$, the edges the other four bins. The sum over the ten bins of the optical list equals n by construction. With exact n indicators, the middle-minus-edges slope on the optical count must equal 2.5 times the middle slope. There is no comparable identity for the ACT counts.

![Cross moment of the optical score with optical counts in tenths of area](../figures/radial_benchmark.png)

[PDF](../figures/radial_benchmark.pdf). A cross moment here averages U times the bin count minus its **conditional** reference count, i.e. $E[U(N-E_{\rm ref}[N\mid n,s])]$. The [analytic prediction](radial_method.md) assumes independent draws with an unknown common exponential tilt varying between centers. It predicts the shape but underestimates the depth. For the middle the [data and predictions](../results/cylinder_benchmark.csv) are −.28121 and −.20868 in DESI LRG, −.28308 and −.20772 in BOSS CMASS. The paired differences are −.07253 ± .00259 and −.07536 ± .00159. Conditioning removes the tilt in the idealized model. Real galaxies share structures, masks and sampling constraints. The gap includes the effect of changes in the dispersion of U itself.

## ACT pair profiles

Count every catalog pair with $|\Delta z|<0.03(1+z)$ as matched. Count all others separately. We preserve 924,193 DESI LRG and 252,184 BOSS CMASS centers in 216 and 164 native 6° areas respectively. The main fit uses exact n, smooth terms for means and log n, observing classes, location, radial bins, line-of-sight spread V and distance correlation J. The joint fit stratifies by the pair of counts outside and inside 3′ within the cylinder and adds front–back and weight information. Fit within each area, then pool numerator and score power. The [regional inference](regional_errors.md) uses a t reference on centered area contributions with the finite-group correction. Pair comparisons within the same sky areas. Alternative divisions merge the native contributions. Intervals in the first three plots are pointwise 95%, the numerical errors below are one standard error.

![Matched and other ACT cluster pairs against the optical distance score](../figures/radial_profile.png)

[PDF](../figures/radial_profile.pdf). Shading marks the middle. The dashed line marks the **chosen** optical edge. Two more bins use the same area width beyond it. Points are slightly offset for legibility. [Full table](../results/cylinder_bands.csv) in counts per center. The following values use pairs per 1,000 centers per U.

| Sample and fit | Matched middle | Middle minus edges | Unmatched middle | Unmatched difference |
|---|---:|---:|---:|---:|
| LRG main | −.744 ± .048 | −1.798 ± .098 | −.042 ± .103 | −.011 ± .150 |
| LRG joint | −.687 ± .046 | −1.673 ± .089 | −.024 ± .100 | −.023 ± .148 |
| CMASS main | −1.534 ± .130 | −3.867 ± .231 | −.019 ± .237 | +.218 ± .323 |
| CMASS joint | −1.339 ± .121 | −3.433 ± .208 | −.024 ± .234 | +.150 ± .329 |

The main matched middle means are 6.002 and 11.852 per 1,000. The slopes are −12.4% and −12.9% of those means. These are relative additive slopes, with no assumption of linear probabilities outside the observed range. All four directional predictions pass Holm within each model and each of nine partitions. The largest adjusted probability is about $3.01\times10^{-7}$. None of the corresponding two-sided unmatched tests passes at the native scale. The matched response need not stop at the chosen edge. Averaging the two bins immediately beyond it gives +.307 ± .057 and +.459 ± .158. Finite redshift resolution, clustered populations, optical confirmation and correlated survey selection all matter. No physical underdensity follows from a negative slope in this comparison.

## Transfer to a northern X-ray footprint

After the ACT profile, [fix the prediction](../research/radial_xray_plan.md) for [eRASS1](https://arxiv.org/abs/2402.08452). Use the earlier [northern sample](../research/cylinder_xray_plan.md) at declination above 25°, Galactic longitude above 180° and absolute latitude above 20°. It is disjoint from the retained ACT centers. There are 22,427 LRG centers at .40–.70 and 59,095 CMASS centers at .43–.70, with the same comoving radial margin. These systems and galaxy samples were used in previous tests. The two galaxy surveys overlap. The [optical confirmation of the X-ray sample](https://arxiv.org/abs/2402.08453) makes related selection effects possible even in a different waveband.

| Survey | Matched middle | Adjusted p | Middle minus edges | Adjusted p |
|---|---:|---:|---:|---:|
| LRG | −.239 ± .186 | .105 | −.921 ± .274 | .00377 |
| CMASS | −.436 ± .149 | .00625 | −1.478 ± .274 | .0000124 |

[Pair profile table](../results/cylinder_north_bands.csv). Same units and one-sided family. The four comparisons, in row order, pass at .05 on 0, 7, 7 and 9 of nine divisions. The LRG middle misses. [Optical benchmark](../results/cylinder_north_benchmark.csv).

![Pair-weighted and normalized X-ray associations on the northern footprint](../figures/radial_north.png)

[PDF](../figures/radial_north.pdf). The top row uses counts of pairs per 1,000 centers. The bottom row allocates each matched X-ray system one unit divided among **all** of its matching centers in $0\le u<1$, and shows the resulting slope per million centers. The two normalizations address different populations. There are [951 pairs from 68 LRG-linked systems and 2,514 from 112 CMASS-linked systems](../results/cylinder_north_sources.csv), with maxima of 51 and 71 centers per system. No single system deletion changes the sign of a primary estimate. Yet with one unit per system only the CMASS middle-minus-edges contrast passes (−49.55 ± 17.15 per million, adjusted .0137). Replacing catalog best redshifts with corrected photometric estimates gives the same pattern. Broad transfer remains uncertain.

## What happens if the control axes rotate?

The original displaced statistic is **binary** at each trial position. It measures whether any ACT cluster lies within 3′. We average the two sides of each usable pair and the available pairs of a galaxy. A linked sightline has at least one matching cluster. An unlinked one has a cluster but no matching cluster. Use the original displacements of 18′, 24′, 36′, 48′ and 60′ divided by the cosine of declination along right ascension. Require at least two pairs spanning a factor of two and refit on the eligible centers.

First keep the actual masks, center and pair weights fixed and integrate over rotation in the tangent plane. For cluster separation $\beta$, true displacement $\delta$ and aperture radius $\tau$ the allowed half-angle is

$$
2\arcsin\sqrt{\mathrm{clip}_{[0,1]}
\frac{\sin^2(\tau/2)-\sin^2((\beta-\delta)/2)}{\sin\beta\sin\delta}} .
$$

Use the exact spherical displacement for a right ascension step $\alpha$, $\delta=2\arcsin(\cos(\mathrm{dec})|\sin(\alpha/2)|)$. Combine overlapping intervals by [circular union](../src/actx/cylinder_bearing.py). Also count all cluster pairs by radial band to diagnose the source of the signal. The fixed-mask expectation omits changes in eligibility under rotation. In particular, a catalog position and the microwave mask need not be independent.

| Ordinary mask | Observed, any | Rotation, any | Rotation, linked | Observed minus rotation, unlinked |
|---|---:|---:|---:|---:|
| LRG | −.041 ± .030 | −.021 ± .009 | −.017 ± .003 | −.012 ± .029 |
| CMASS | −.195 ± .070 | −.075 ± .016 | −.057 ± .007 | −.141 ± .059 |

[Incidence table](../results/cylinder_bearing.csv), per 1,000 per U, on 799,034 and 213,846 centers. The middle contributes −.0262 ± .0022 and −.0686 ± .0065 to the rotational matched **count** slope. The outer band contributes +.0068 ± .0009 and +.0066 ± .0014. One component, the observed strict CMASS inner count, has no matches. Its uncertainty is undefined. The CMASS difference for *any* incidence is −.120 ± .068 (adjusted .320), and its linked part is +.021 ± .029. Thus the negative residue is mostly unlinked. A strict LRG selection also has a negative unlinked residue (−.128 ± .045). This motivates the next diagnostic.

## Reapply the sky masks at each bearing

[Second rotation plan](../research/bearing_mask_plan.md), informed by the previous result. Rotate the full pattern rigidly at each center in 7.5° steps over 360°. Recompute point-source, inpainting and footprint clearance, pair eligibility and the entire regional optical projection at each angle. The RA geometry makes a half-turn nearly redundant. The 48 orientations are highly dependent and are not exchangeable random draws. Compare the original slope with the equally weighted mean of fitted slopes using paired regional contributions. The zero angle recovered all 48 original target rows. [Checks](../results/bearing_audits.csv) compared 389,120 mask and 683,490 catalog decisions with direct calculations.

![Unlinked incidence versus angle of displaced aperture pairs](../figures/radial_rotation.png)

[PDF](../figures/radial_rotation.pdf). Each point is the change from the full-circle mean, with one paired standard error. Black dots mark zero and 180°. [All angles](../results/bearing_angles.csv) and [sensitivity results](../results/bearing_stats.csv). Holm probabilities below adjust across these four selected comparisons, separately for each type of incidence.

| Survey, cuts | Original minus average, unlinked | Adjusted p | Passing partitions | Linked |
|---|---:|---:|---:|---:|
| LRG ordinary | −.011 ± .027 | 1 | 0/9 | −.005 ± .011 |
| LRG strict | −.126 ± .043 | .0157 | 7/9 | −.021 ± .017 |
| CMASS ordinary | −.144 ± .058 | .0445 | 6/9 | +.022 ± .029 |
| CMASS strict | −.042 ± .097 | 1 | 0/9 | −.017 ± .051 |

The zero and 180° views are the two most negative unlinked estimates in the strict LRG and ordinary CMASS samples. In the same comparisons the second cosine harmonic is only −.003 ± .018 and −.001 ± .023. There is little indication of a broad quadrupole. Reselection matters. Strict LRG eligibility spans 288,618–303,922 centers and ordinary CMASS 206,079–213,853. For any cluster incidence the native adjusted probabilities are .0104 in strict LRG and .217 in ordinary CMASS. No linked comparison passes. This is an orientation-sensitive control on a reused sky, with neither a general angular effect nor a specific instrumental cause established.

## Implications and reproduction

The useful prediction concerns the **shape induced by selection**. An azimuthal average can carry a radial association with redshift-matched objects, while a small set of fixed displacements also picks up an unrelated-looking directional contribution. An important next check is to move the optical boundary while holding the centers fixed and ask if a corresponding feature moves in the microwave maps. No shock, preferred cosmic direction, new population or priority claim follows here.

See the [guarded stage sequence](../research/storage.md), [count extraction](../src/actx/cylinder_bands.py), [regional estimates](../src/actx/cylinder_band_stats.py), [northern weighting](../src/actx/cylinder_north_bands.py), [mask refits](../src/actx/bearing_masks.py), [paired angular errors](../src/actx/bearing_mask_stats.py) and [plots](../src/actx/radial_figures.py). Results are exploratory. The adjustments do not cover the broader history of analysis decisions.
