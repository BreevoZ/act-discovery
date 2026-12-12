# A coordinate boundary in WH24 and a test outside two exclusion disks

**Working research note · Experiment L · 12 December 2026**

The [pair pressure study](bridges.md) found an excess of third optical groups between spectroscopically nearby pairs. Could a rule about which objects can coexist in the catalog produce it? We found a sharp, nearly universal exclusion in radius and redshift, with rare coordinate-linked exceptions. We developed a spherical filter with two variable holes to avoid the bulk exclusion. The optical excess survives this test. For the ACT pressure field outside the endpoints, a model of the catalog is compatible with the measurements.

## What the public table shows

[Wen & Han (2024), Section III.2](https://arxiv.org/html/2404.02002v1) describe selecting peaks in the projected stellar mass of candidate members, using both photometric and available spectroscopic redshifts. Their Table 2 includes 1,581,179 systems. The paper describes cleaning repeated entries. In the authors' [2021](https://arxiv.org/pdf/2010.11551#page=8) and [2022](https://arxiv.org/pdf/2204.11215#page=4) studies the cleaning criterion involves 1.5 times a cluster radius and 1.5 times a photometric half-window. The related [Wen, Han & Yuan partner catalog](https://arxiv.org/html/2406.00652v1) uses spectroscopic objects with a more restrictive interpretation of which are bound. We study the public 2024 **parent table**. The empirical selection inferred below is not an assertion about the authors' code.

For each pair of entries let $z_m$ be the arithmetic mean redshift, $d$ the great-circle separation in radians, and define

$$
 Q=\frac{d D_A(z_m)}{\max(R_{500,1},R_{500,2})},\qquad
 V=\frac{|z_1-z_2|}{\max[0.04(1+z_m),\,0.15z_m-0.037]}.
$$

We use a flat cosmology with $H_0=70$ km/s/Mpc and $Ω_m=0.3$. The denominator of $V$ is the half-window in WH24. Using the **mean redshift** in the angular diameter distance matters. Using the maximum of the two apparent radii at their separate redshifts is a different test.

An [initial scan](../results/discovery_census.csv) of 822,640 spectroscopic pairs on the ACT footprint revealed a nearly empty region at small separations across a surprisingly wide velocity range. The nominal $Q<1.5$, $V<1.5$ rectangle contained one pair. The WH24 IDs 18 and 1581114 span RA 0.00959° and 359.96704°. This observation motivated a [catalog-wide test](../research/exclusion_plan.md) fixed at commit faef616, before examining exceptions elsewhere. In particular we predicted an excess across the longitude origin. The high-latitude pattern and other meridians emerged later.

![The exclusion and coordinate dependence of its exceptions](../figures/catalog_window.png)

**Figure 1.** The logarithmic grid on the left counts optical pairs. The upper right shows the two component-wise coordinate gaps for conservative exceptions. The bottom compares the number crossing each integer meridian to the opportunities in two allowed bands. This panel excludes both-spectroscopic pairs and uses coordinate differences below half a degree. Red bars use the left axis and the blue curve the right axis.

A [full search](../src/actx/exclusion.py) gives **144 pairs** in the nominal rectangle, 270 unique entries. A [second algorithm](../src/actx/window_check.py) indexes each pair by its lower-redshift member, uses a global upper physical radius, computes distances by Gauss–Legendre quadrature and checks exact angular separations with Astropy. It reproduces the 144 edges. Roundoff from computing distances using the published table is tiny compared with rounding already present in the catalog. Inside the conservative $Q<1.48$, $V<1.49$ rectangle are **138 pairs, 258 entries, 122 connected components**. The largest component has four entries.

| Ordered classification of conservative exceptions | Pairs | Distinct entries within class |
| --- | ---: | ---: |
| Cross RA 0° | 15 | 29 |
| Remaining wrapped RA gap above 0.5° | 114 | 213 |
| Remaining declination gap above 0.5° | 4 | 8 |
| Other pairs crossing a multiple of 10° RA | 5 | 10 |
| Unclassified | 0 | 0 |

The classifications in the [case list](../results/window_cases.csv) are sequential, and an entry can occur in more than one class. The [counts](../results/window_counts.csv) include the nominal threshold and a stricter interior definition. High absolute declination can turn a small great-circle separation into a large RA difference.

### Falsification and scale of the effect

Discard every pair with two spectroscopic flags, which excludes the original exception. Restrict the coordinate gaps to below half a degree in both axes, a choice informed by the full survey. Among 17 interior pairs crossing an integer meridian, 14 cross zero, two cross 40° and one crosses 330°. There are 15,173 analogous control crossings, of which just 64 cross zero. The controls are angular neighbors with $1.55≤Q<2.98$, $V<1.49$ or redshift neighbors with $Q<1.48$, $1.52≤V<2$. The [meridian scan](../results/meridians.csv) also counts shifted grids. No other tested meridian has more than two such exceptions. A greedy selection of disjoint endpoints across exceptions and controls retains eleven exceptions at zero. The geometry check does not use pressures from photometric pairs.

A one-sided Fisher comparison to the other integer meridians, multiplying by 360, gives a nominal probability below $10^{-20}$ even for this disjoint selection. Its exchangeability assumption is strong. The sky footprint, clustering, redshift mix, angular reach, data sources and survey depth vary. The half-degree threshold and additional phase scans were adaptive. The useful evidence is the concentration of exceptions in coordinate space and its contrast with control crossings. The tiny formal probability should not be read as a calibrated discovery significance. We have not verified the catalog construction code. Neither proximity nor this boundary behavior proves that two entries represent the same physical system.

Only 32 of the 270 nominally flagged entries have ACT coverage with a 7 arcmin margin. There is one distinct ACT and 30 distinct eRASS1 cluster matches within the smaller of one radius or 5 arcmin and redshift distance below $0.04(1+z)$ across all rows. See [associations and aperture measurements](../results/window_associations.csv). Coverage differs markedly and absence of a match is uninformative by itself. Removing **all** pairs whose measurement disk could intersect a flagged template and refitting without any of the 67 potentially affected training tiles changes the original pressure residual from 2.55 to 2.61 in $10^{-8}$ Compton $y$. The third-count contrast per thousand pairs changes from 23.86 to 23.89. [Neighborhood deletion](../results/window_influence.csv) shows that the rare exceptions do not drive the pair results. The normal exclusion still applies almost everywhere.

## Removing two angular regions without losing the null

A simple excision of the two neighborhoods multiplies an observation by two radial masks. Their product need not separate into a sum of two circular fields. In particular a circular profile about one endpoint can be truncated by the opposite exclusion. The original integral of that profile may vanish while its integral over the retained region is nonzero.

Place the radial masks **inside the differentiated potential** of the [two-center method](../research/two_centers.md). For full-separation aperture $H=d=2c$ write $b=\cos c$. The squared chord distances to the two endpoints in units of squared aperture chord are $l=1/[2(1+b)]+bs+x$ and $r=1/[2(1+b)]+bs-x$. The two derivative directions $D_±=\partial_s±b\partial_x$ preserve one of these distances while varying the other. Multiply the potential by $U(l)V(r)$, each rising from zero at the excluded radius to one at $0.48d$, using a symmetric beta cumulative distribution of shape $p+2$ in squared chord distance. The new inner boundary terms vanish. Apply the extra midpoint derivative to the **complete** potential if rejecting round midpoint sources. [L2](../research/exclusion_plan.md) gives the product rule and [gated.py](../src/actx/gated.py) evaluates a two-variable Taylor series so no numerical derivatives of the sky are needed.

![An unequal-hole aperture and two applications](../figures/catalog_holes.png)

**Figure 2.** Top, direct cutting versus differentiating the tapered potential. Gray circles mark excluded regions. Bottom left, optical group contrasts at $3≤η≤6$, where $η$ is the separation divided by the sum of the two angular radii. Error bars span one standard error. The first three rows keep the same eligible sizes. Bottom right, signed ACT contrasts, jointly fitted predictions and paired residuals using fixed 1.5-radius holes. The velocity bins are defined below.

[Spherical-shell tests](../tests/test_gated.py) verify all targeted angular nulls with unequal holes. In the [mock comparison](../results/gated_mock.csv), two unequal holes of radii 0.19 and 0.27 times separation leave an integral of −0.002465 over an additive sum of radial profiles when simply excised. The compensated first-order value is smaller than $10^{-10}$ in the same units. For a narrow elongated signal, the raw response falls from 0.07823 to 0.05893. This illustrates the tradeoff. Noise is not unchanged either.

### An optical test conditional on size

For each third spectroscopic catalog entry within 1,500 apparent km/s of either endpoint, apply two holes at 1.55 times the larger physical radius of the third object and each respective endpoint, converted at the corresponding mean redshift. Omit contributions if either exclusion exceeds $0.30d$. This is a statistic of the point process marked by radius and redshift. At fixed marks the support of the test avoids the inferred exclusion. It does not correct nonradial incompleteness, changes in assigned membership or arbitrary selection beyond these boundaries. Use the [original balancing](../research/bridge_plan.md) in the specified $3≤η≤6$ range with 54,348 nearby and 72,654 control pairs. Apertures with zero detected thirds are retained.

The specified first-order [optical test](../results/gated_field.csv) gives **29.25 ± 2.46** effective excess detections per thousand pairs. The 19,999 geographic bootstrap interval is [24.43,33.97]. The original weights on the same eligible entries give 40.71 ± 2.67. Cutting alone gives 40.26 ± 2.67. The reduction cannot be interpreted uniquely as an exclusion bias because the sensitivity to true structure changes too. In the compensated test the odd contrast is −0.12 ± 0.76 and the distant-redshift spectroscopic control gives 3.16 ± 5.24. With disjoint endpoints the signal is 22.44 ± 2.99. The result remains positive on either side of $z=0.35$, in each declination half and in the 3–4 and 4–6 spacing bins. Additional rejection of circular midpoint emission produces weaker constraints with no clear first-order signal. This supports a non-additive projected **catalog** correlation. It does not establish a filament geometry or separate real structure from all catalog effects.

### Pressure beyond both endpoint regions

For an ACT sky pixel, no third-object radius is defined. Here the exclusion radii are 1.5 times each endpoint's own angular radius. Keep $3≤η≤6$ and require both holes to be no larger than $0.30d$. The beam still mixes sky emission across these boundaries. Use all 242,074 accepted fields, matching strata separately for each comparison and applying the [J2 catalog model](bridges.md) with geographic deletion of training tiles and pair weights. [Protocol L3](../research/outer_plan.md) fixes the 1.5-radius test. Near, side and far denote absolute log-redshift velocities below 1,500, between 6,000 and 12,000, and between 24,000 and 36,000 km/s. The last interval provides a control beyond the optical exclusion in redshift.

| [Difference](../results/outer_jack.csv) in $10^{-8}$ Compton $y$ | Observed | Predicted | Residual |
|---|---:|---:|---:|
| Near − side | 1.50 ± 0.86 | 1.02 ± 0.23 | 0.48 ± 0.84 |
| Near − far | 1.18 ± 0.87 | 0.97 ± 0.21 | 0.21 ± 0.83 |
| Side − far | −0.33 ± 0.70 | −0.06 ± 0.16 | −0.26 ± 0.69 |

The first residual has two-sided p = 0.567 and nominal 95% interval [−1.17,2.14] in the table units. Results are correlated because the comparisons share pairs and sky. The [near and far groups](../results/outer_balance.csv) differ by 0.135 standard deviations in member count at the lower-mass endpoint and necessarily differ in the distribution of redshifts after sorting by distance. Checks with [other widths, signs and products](../results/outer_checks.csv) show no compelling excess. The average transfer from a narrow intrinsic bridge of uniform peak to the first contrast in near pairs is 0.286. Scaling the interval to an intrinsic bridge height would require the catalog model to be an unbiased subtraction and the template to describe the population, including chance projections. Neither is established.

These tests reduce two concerns, contamination by the rare boundary exceptions and losses of radial cancellation in the presence of geometric cuts. They cannot fully address miscentering, foregrounds, unmodeled pressure sources, correlated diffuse gas, spectroscopic targeting or broad photometric membership. The ordinary catalog exclusion and the projection of additional systems are important parts of the measurement.
