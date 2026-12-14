# Reproducing the paired radio-veto experiment

[Galaxy stacks](radio_aperture.md) · [Survey randoms](radio_random.md) · [Galaxy design](../research/radio_aperture_plan.md) · [Random prediction](../research/radio_random_plan.md)

## A selection changes the reference level

Let F be the area-weighted mean inside R minus the area-weighted mean in the adjacent annulus out to √2 R. For any population with a nonzero retained fraction, write H = 1 for a vetoed center. The exact identity

    mean(F | H = 0) − mean(F) = −cov(H,F) / [1 − mean(H)]

uses the same weights throughout, with covariance normalized by the sum of weights. It holds separately in every matched stratum. Even if the initial mean of F vanishes, its covariance with the catalog can shift the stack. Random positions measure this covariance over the survey footprint, including any relation of the radio selection to sky structure and map filtering. They cannot partition its physical causes.

The point-source example uses a uniform Poisson process with identical unit-integral positive Gaussian sources. In the continuous flat-sky limit the fraction falling within radius r at offset d is the CDF of a noncentral chi-square with two degrees of freedom, evaluated at (r/σ)² with noncentrality (d/σ)². Twice the fraction inside R less the fraction inside √2 R, divided by πR², is the compensated kernel. Conditioning on no sources in region V removes its integral over V times the source density. Emission from outside V is unaffected in this model.

For R = 2.1′ and FWHM 1.6′, the disk, annulus and combined responses per unit background intensity are −0.526, +0.235 and −0.291. At FWHM 4′ even the annulus response becomes negative. The [simulation](../src/actx/radio_aperture_injection.py) places 8,192 positive sources independently in each zone per width, with random offsets in projected area and random pixel phases, evaluating one at a time without blending. [Comparisons](../results/radio_aperture_injection.csv) use matched separations. The maximum absolute difference in the paired means for the five widths is below 0.002. This is an estimator check. An ILC map of y can have non-Gaussian transfer kernels, signed response to radio emission, dust, hot gas and residual noise. The toy response has the opposite sign from the measured disk-versus-ring mean difference in y.

## Native pixels and catalog events

Use the [ACT release](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html), [manifest](../data/sources.json) and [checksums](../data/checksums.json). The local names y4, cib4, triple and tsznull indicate standard y, CIB deprojection at (1.4,24 K), a three-template deprojection at (1.7,10.7 K), and tSZ-deprojected blackbody temperature. In the CSV files y is in **10⁻⁶**, temperature in **μK**. Multiply either by 1,000 to obtain the 10⁻⁹ and nK units used in the main tests in the reports.

[Measure](../src/actx/radio_aperture_data.py) native pixel centers with the spherical haversine threshold. Use RA modulo 360°. Exact relative pixel areas are proportional to cos(Dec). Include the upper edge of each radial interval. Track the [two-row mask geometry](microwave.md) at every pixel. Even the largest aperture has 2.4√2 + 0.25 < 3.7 arcmin of reach including the half-row offset. No map interpolation or template subtraction enters F. Spherical disk and annulus areas differ by less than 10⁻⁶ in relative terms at these radii before pixelization. The discrete normalization uses their actual separate areas. [Parent means](../results/radio_aperture_pixels.csv) include all clear Z58 galaxies, even those subsequently excluded.

[Identify](../src/actx/radio_aperture_hits.py) every [NVSS component](../research/radio_inputs.md) within the maximum radius at each galaxy and control. Keep six radial occupancy bits for each query, plus radial multiplicities and maximum flux at central positions. Compare to the previous nearest match within 60″ for all nine slots. In the [unmatched clear sample](../results/radio_aperture_hits.csv) 208,713 galaxies have an entry in the disk, 191,484 in the ring and 40,008 have both at R = 2.1′. Here D means keep a clear disk, A means keep a clear annulus, and joint means keep both clear.

## Fixed populations and common support

* [Galaxy side](../src/actx/radio_aperture.py). Use the [original matching](companion_mask_method.md) on the clear sample. Apply the [paired retention design](companion_retention_method.md) with h = nm/(n + m) for n near and m projected galaxies in each stratum **before** any radio veto. Retain only strata with a joint survivor in each arm. Divide the total mass h among remaining galaxies in the arm separately after each cut. A stratum can therefore retain its entire weight even if many members fail. Report G, the difference between arm means, and M, their unweighted average. Keep [regional numerators](../results/radio_aperture_blocks.csv) with arm and filter components separated.
* [Random side](../src/actx/radio_random_data.py). Use all 14,349,309 rows in the local LRG randoms (both caps, file index 0). Select positive weight, same assigned redshift interval, latitude, declination and masks as for galaxies, including the same periodic footprint caps. No real-galaxy count is imposed. The [flow](../results/radio_random_flow.csv) leaves 6,865,780 positions. [Stream](../src/actx/radio_random_sums.py) in batches of up to 360,000. For each cut, map, radius and filter component, accumulate a count and sum in each sky cell and depth class. Also keep individual-weight sums, halves from independent seeded binary labels, and results with the primary radio query displaced 12′ west or east. [Unstandardized values](../results/radio_random_positions.csv) include random groups without a contributing galaxy.
* [Paired analysis](../src/actx/radio_random.py). For sky and depth group b sum h over all contributing galaxy strata to get H_b. Form the random mean within b after applying the specified radio cut, multiply by H_b, then sum across b and divide by total H. Obtain the galaxy mean in each group by averaging the two h-weighted arm numerators and dividing by H_b. Use only groups with joint random support. At 2.1′, all 388 required groups have at least 160 such randoms. The independently grouped galaxy calculation reproduces Z60 by sky cell. Reference subtraction removes the **same** random value from each galaxy arm at fixed H, so the difference G is unchanged.
* For the [paired block sums](../results/radio_random_blocks.csv) keep all galaxy and random numerators, disk and ring separately, with the same mass in each cell. Use population deletion standard deviation times √(B−1) for B blocks, updating ratio denominators. Bootstrap 19,999 times with replacement, then independently draw 99,999 joint sign vectors on the regional numerators for two-sided null comparisons. Report (1 + exceedances)/100,000 followed by Holm for each planned family of six. Reassign whole cells by their centers for larger groups. [Implementation and seeds](../src/actx/registration_stats.py). These tests treat regional contributions as approximately independent and sign symmetric under their nulls. Neither the data-driven hypotheses across the broader project nor the many diagnostics have a project-wide error rate.

## Verification and replay

The [galaxy audit](../src/actx/radio_aperture_audit.py) enumerates pixels through WCSLIB and recomputes 3,735 catalog incidences by declination strips at [415 galaxies](../results/radio_aperture_audit.csv), including both veto types and positions near the map seam. The [random audit](../src/actx/radio_random_audit.py) checks [2,048 selection decisions and 640 sets of radial measurements](../results/radio_random_audit.csv) including counts and weighted sums. The two full rebuilds check galaxy measurements, galaxy NVSS summaries and all 20 random parts with exact field and digest comparisons. Tests include [geometry](../tests/test_radio_aperture_data.py), [radial flags](../tests/test_radio_aperture_hits.py), [selection and sign symmetry of the exchange](../tests/test_radio_aperture.py), [shifted controls](../tests/test_radio_aperture_checks.py), [simulations](../tests/test_radio_aperture_injection.py), [optical membership](../tests/test_radio_random_data.py), [streaming](../tests/test_radio_random_sums.py) and [paired standardization](../tests/test_radio_random.py).

Follow the [Windows interlock and accounting procedure](../research/storage.md) first. Use the existing environment, verified [Z59 products](companion_retention_method.md) and original public maps and catalogs. Run these bounded stages from the repository root. The final command rechecks the array summaries in memory without another stored copy.

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 384 -- bash scripts/reproduce.sh \
  radio_aperture_data radio_aperture_hits radio_aperture radio_aperture_checks \
  radio_aperture_injection radio_aperture_audit
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh \
  radio_random_data radio_random_sums radio_random radio_random_audit radio_random_figures
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh \
  radio_aperture_rebuild radio_random_rebuild
```
