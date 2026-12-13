# A spectroscopic, compensated galaxy–galaxy–sky integral

**Z31 · Estimator, expectation and counterexamples · 13 December 2026**

[The observation](pair_field.md) compares the signal from two sky positions separated by a spectroscopic pair displacement with the contribution from individual galaxy–sky associations. Only the anchor needs a microwave profile. All neighbors enter a **linear** sum. A difference in survey density appears at each position. This allows an explicit check of the subtraction, including positions with no neighbor. The [earlier nonlinear diagnostic](random_radius.md) selected apertures containing at least three actual galaxies.

This is related to [N-point catalog difference methods](https://arxiv.org/abs/astro-ph/9704241), [higher-order galaxy lensing](https://arxiv.org/abs/1301.1863), [redshift weighting of lens pairs](https://arxiv.org/abs/1909.06190) and [thermal SZ around galaxy pairs](https://arxiv.org/abs/1709.05024). A [galaxy–galaxy–temperature skewed bispectrum](https://arxiv.org/abs/2611.03580) has been measured using unWISE and Planck. The distinctive feature investigated here is an integral contrasting several comoving scales in projected geometry, with a spectroscopic offset test, normalized per expected anchor. No claim of a first three-point detection or exhaustive priority search is made.

## Kernels and weights

Use the [Z31 protocol](../research/pair_field_plan.md) and the same fiducial [distance relation](../src/actx/linear.py). Positions a have comoving radial coordinate $\chi_a$. A neighbor b at angle $\theta$ has projected chord $r=2\chi_a\sin(\theta/2)$ and signed radial offset $\Delta\chi=\chi_b-\chi_a$. Let $d=2\chi_a\sin(1.5')$ and $u_i=(r^2-d^2)/(R_i^2-d^2)$ at $R_i=8,12,16$ comoving $h^{-1}$ Mpc. For $0\le u_i<1$ weight the neighbor by

$$
K_i(a,b)=\frac{12\sqrt5}{\sqrt{R_i^2-d^2}}(6u_i^2-6u_i+1).
$$

Outside that annulus the weight is zero. Since $\chi_a^2 d\Omega=2\pi r\,dr=\pi(R_i^2-d^2)\,du_i$, the kernel integrates to zero against both 1 and u over a full annulus. Its integrated square is $144\pi$ in projected area units for each scale. Replacing the normalized polynomial by one gives the count comparison. A radial selection $W(\Delta\chi)$ is an indicator or a difference of indicators, defined in redshift space. No object can occur at both ends of a pair because of the hole. The 3′ exclusion also implements the [DESI DR1 small-angle cut](https://data.desi.lbl.gov/doc/releases/dr1/vac/full-shape-bao-clustering/). Residual [fiber assignment effects](https://arxiv.org/abs/2411.12025) can still enter a statistic of higher order.

The measured map quantity $Y_{aj}$ is a contrast of five means at radius j using the [Z28 bands](moving_radius.md), with edges 0, .2, .6, .8, 1, 1.2 in u. The edge vector is $(0,0,-1/2,1,-1/2)$ and the broad vector is $(1/2,-2/3,-1/3,1/2,0)$. Means use solid-angle weighting over usable ACT pixels. For catalog measurements use counts per .2 in u (halve the second band's count). Count detections by compatibility $|z_{\rm ACT}-z_a|<.03(1+z_a)$ and its complement. In all cases j ranges over the same three radii and every element uses the same centers.

## Survey subtraction

D is the observed LRG catalog, A and B are two disjoint random halves split by seed 713046 on the full rows in the two caps. We multiply published positive WEIGHT by 1, .308846 or .308661, respectively, using [unrounded factors](../results/pair_field_catalog.csv) from the entire $0.40<z<1.10$ catalog to equalize the total survey weights before center masking. Omit FKP throughout. Denote weights by q. The [construction of DESI randoms](https://arxiv.org/html/2405.16593v2#S7.SS2) assigns radial information from observed galaxies. Angular completeness and radial integral constraints matter. The two halves share this construction.

For an anchor a, compute

$$
N^Q_{ai}=\sum_{b\in Q}q_b W(\Delta\chi) K_i(a,b).
$$

The sum includes all neighboring spectra even outside ACT. Denote the measure on eligible centers by $P$, so $P[f]=\sum_{a\in P} q_a f_a$. Let $R=(A+B)/2$, $Z=R[1]$, $\mu_j=R[Y_j]/Z$. Form $M^{PQ}_{ij}=P[N_i^Q (Y_j-\mu_j)]$. The estimate is

$$
\widehat B_{ij}=\frac{M^{DD}_{ij}-(M^{DA}_{ij}+M^{DB}_{ij}+M^{AD}_{ij}+M^{BD}_{ij})/2+
(M^{AB}_{ij}+M^{BA}_{ij})/2}{Z}.
$$

It averages the two choices of which independent random sample enters on each side. First measure at actual anchors with neighbor subtraction. Subtract the analogous quantity at synthetic anchors using the other half on the neighbor side. This is exactly the expression above. The mean alignment is $\sum_{ij} (\delta_{ij}-1/3)\widehat B_{ij}/2$, equal to the diagonal mean less the off-diagonal mean. It cancels fixed row and column terms. A positive value says that like scales are favored by this filter. The scale is set by the observer.

For ideal independent Poisson sampling of a density contrast $\delta$, the expectation of each D less random at distinct locations conditional on $\delta$ is the selection measure times $\delta$. With a known denominator and known zero-mean filtered sky, this targets an integral of $\langle\delta_a\delta_b Y_{aj}\rangle$ over the **survey window**. This is a connected third moment for mean-zero fields. Here the denominator and mean are estimated. Galactic coverage, stochastic masking, the survey selection model and shared matter in the sky signal limit that interpretation. We do not divide by the expectation of a signed pair kernel, which would approach zero under uniform sampling. The reported value is an aperture integral. Converting to a deconvolved bispectrum or to pressure per physical pair would require further modeling.

## Uncertainty

Let X be the numerator with the uncentered field and H the optical numerator with the field replaced by one. Let $L=R[Y]$. For one matrix entry the result is $(X-H\mu)/Z$, with $\mu=L/Z$. These are sums over native areas g. Its exact first-order contribution under a change of area weight is

$$
s_g=(X_g-H_g\mu-Z_g\widehat B)/Z - H(L_g-Z_g\mu)/Z^2 .
$$

Multiply by the alignment matrix and sum entries. Combine contributions from whole native areas at each of nine geographical partitions. For G regions use variance $G\sum_g s_g^2/(G-1)$ with a regional t reference. The [implementation](../src/actx/pair_field_estimator.py) checks both the derivative and exact deletions against [separate literal summation](../tests/test_pair_field_estimator.py). [Resampling](../src/actx/pair_field_checks.py) recomputes both estimated ratios in complete blocks. Global catalog scalings are held fixed throughout. The area method neglects correlations beyond blocks and cannot correct survey-model errors or define a survey-independent detection probability.

## A counterexample even with correct subtraction

The [controlled simulation](../src/actx/pair_field_simulation.py) draws independent cells with fair signs s for survey variation, x for anchor density and $v_i$ for each of three optical modes. Expected anchor intensity is $a(1+\delta x)$, $a=3(1+0.3s)$. The random reference has mean $a[1+\zeta(s-0.3)]$, with its noise reduced by oversampling. Its average is unchanged. In mode i the signed neighbor count is the difference of two independent Poisson variates with rates $\lambda(1+\rho x \pm \beta v_i)/2$. A random neighbor reference has equal rates. The map contrast in mode i contains

$$
Y_i=[1.3+0.7(s-0.3)+\gamma x]v_i + eN^D_i + 0.75x+s+c_i+\epsilon_i .
$$

Use $\lambda=6$, $\beta=.35$ and $\delta=.45$ with fixed offsets $c_i$ and independent unit Gaussian noise. Vary one mechanism at a time. With many cells, mean alignment is

$$
\lambda\beta[\delta\gamma-0.7\zeta(1-0.3^2)]+e\lambda\rho\delta .
$$

The first term weights a real interaction by anchor density. The second is a survey mismatch coupled to a varying ordinary correlation. The last follows because the conditional noise variance of $N_i^D$ is $\lambda(1+\rho x)$. A neighbor can contribute both its count and its own emission. An excess of neighbors at real centers then generates a connected statistic even with no interaction emission.

| Variant | Limit | Mean ± Monte Carlo SE | Coverage of nominal 95% |
|---|---:|---:|---:|
| Only two-point responses | 0 | −.00084 ± .00217 | .961 |
| Interaction, γ = .50 | .4725 | .47323 ± .00251 | .943 |
| Selection mismatch, ζ = .24 | −.32105 | −.32157 ± .00216 | .961 |
| Member emission, ρ = .40, e = .35 | .378 | .37384 ± .00427 | .951 |

Each row uses 384 surveys of 96 areas of 96 independent cells. In the first case the estimates before synthetic subtraction are 2.736 at both real and synthetic anchors. See [all terms](../results/pair_field_simulation.csv). These are algebra and implementation checks in a tractable process. They omit mask geometry, spatial clustering between cells and microwave foregrounds across the sky. A successful subtraction has a clear limitation even in this favorable model.
