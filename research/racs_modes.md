# Compensated local spherical filters for products with different angular cutoffs

14 December 2026 · [Z96 results](../reports/racs_modes.md) · [Specification](racs_modes_plan.md) · [Source](../src/actx/racs_modes.py)

The core mathematical tool is spherical spatiospectral concentration as developed by [Simons, Dahlen and Wieczorek](https://arxiv.org/abs/math/0408424). Here we require strict locality, a vanishing mean and a smooth boundary for comparisons on small surviving regions of [ACT sky](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html). The filter optimizes its *own* spectral energy. It cannot guarantee a bound on leakage of any sky signal without further assumptions on its spectrum.

## Construction and units

Take a cap of radius R = 9.6′, D = 1−cos R, x = (1−cos θ)/D using half-angle sines. The area measure divided by the cap area equals dx after azimuthal integration. Use polynomials of degree ≤24 in x. In the orthonormal basis √(2j+1) Pⱼ(2x−1), impose zero constant coefficient and zero value and derivative at x = 1. Take the null space of these three conditions. The window vanishes outside the cap.

For each remaining unit vector with radial function w(x) compute

$$
t_\ell = \int_0^1 w(x) P_\ell(1-Dx)\,dx,
\qquad
E(B) = \frac{D}{2}\sum_{\ell\in B}(2\ell+1)t_\ell^2 .
$$

The energy over all degrees equals the integral of w² on the unit interval, here one. Use 112 Gauss–Legendre nodes and the leading eigenvector of the corresponding restricted quadratic form for each B. Give each window the sign of positive response to a centered Gaussian with unit peak and FWHM 1.6′. Use identical windows for all maps. No map pixels entered filter optimization.

|Band|ℓ interval|Energy in band|5th–95th energy percentile in ℓ|Gaussian gain before normalization|
|---|---|---:|---:|---:|
|Low|1–3,300|0.998952|1,041–2,651|0.03689|
|Middle|4,200–9,300|0.999988|5,564–7,810|0.03851|
|High|10,000–15,000|0.999982|11,385–13,618|0.00635|

For actual native samples subtract a multiple of (1−x)² from w so its area-weighted discrete sum vanishes. Normalize by the area-weighted sum of the corrected window times the reference Gaussian at that location. A constant plus that Gaussian now returns its peak amplitude regardless of subpixel phase. The amplitude refers to the peak of that specific template in the input map's units. A different intrinsic profile or a differently transferred component need not satisfy this relation.

## Tests before examining the new sky measurements

* Recompute the transforms through ℓ = 21,000 at 184 quadrature nodes. Maximum discrepancies in unscaled transfer are below 10⁻¹⁰. Reoptimizing at 152 nodes and degree 24 changes normalized transfer by less than 1.5 × 10⁻⁶. The degree-16 high mode is unstable relative to degree 24, with a norm difference above one. Increasing degree from 24 to 32 changes the high filter by 0.0033 in norm, less for the others. Retain the degree-24 calculation throughout. The much larger spatial frequencies require enough radial basis functions.
* The first simulated Gaussian normalization used only multipoles up to the window integration limit in the denominator. At 1.6′ this introduced about 0.018% error. Normalize the underlying peak through ℓ = 54,000 and then apply cutoffs. With a sharp cutoff of 4,000 the recovered peak in low is 0.9984 while middle gives −0.00004. At 11,000 the middle response is 1.00004 and the high response only 0.0938. The release cutoffs are approximate. A sharp boundary is an injection diagnostic.
* Test exact zonal harmonics at ten degrees from ℓ = 0 to 17,000 on 84 simulated centers covering six declinations and varied within-pixel phases. Use Chebyshev interpolation verified against independent evaluations. Maximum **absolute** discrepancy in normalized harmonic response is 0.00466, 0.00021 and 0.00468 for low, middle and high. A fractional comparison at a transfer zero would be ill-defined. See [pixel trials](../results/racs_modes_pixels.csv). Also test [different widths and offsets](../results/racs_modes_beam.csv).

[Design](../results/racs_modes_design.csv) · [Convergence](../results/racs_modes_convergence.csv) · [Fine transfer samples](../results/racs_modes_spectral.csv) · [Binned gains](../results/racs_modes_bands.csv) · [Radial weights](../results/racs_modes_radial.csv)

## Native sky and audit

Use the [Z95 10′ clearance](../reports/racs_survivor_pivot.md) positions and both reference sets. A 9.6′ cap fits with the 0.25′ offset of mask rows. Verify the two adjacent mask rows for every pixel, four FITS headers, map units and raw SHA-256 checks. Use exact great-circle distances on each native grid with latitude area weights. Of 18,316 measured locations on 2,607 objects, check a subset of 156 including extreme declinations and wrap positions. Independently convert coordinates using FITS WCS, recalculate separations on larger rectangles, check mask registration and sum the windows with a different implementation. For 25,142,692 pixel contributions across the full sample see the [audit](../results/racs_modes_audit.csv). In the audit subset the maximum discrepancies are below 3 × 10⁻⁹ in units of 10⁻⁶ y and 1.6 × 10⁻⁸ μK. The signed 2,320,447 B summary contains all four layers, the three modes and a validity flag for each position. The reference offsets and source IDs follow the signed [original apertures](../reports/racs_survivor.md).

## Reproduction

Use the protected [project Conda environment and disk monitors](storage.md) with existing signed Z92 inputs. The rebuild stage checks equality in memory without creating another tree.

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh racs_modes racs_modes_data racs_modes_rebuild racs_modes_fit racs_modes_figures
```

[Extraction](../src/actx/racs_modes_data.py) · [Tests of compensation and placement](../tests/test_racs_modes.py) · [Mask and integrity checks](../tests/test_racs_modes_data.py) · [Null and injected slope tests](../tests/test_racs_modes_fit.py) · [Figure](../src/actx/racs_modes_figures.py)
