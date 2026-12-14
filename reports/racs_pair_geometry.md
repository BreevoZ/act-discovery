# The radio displacements do not prefer the fitted long axis, but nearby sources share its direction

14 December 2026 · Z105 · [Disjoint-pair prediction](../research/racs_pair_geometry_plan.md) 8762de1 · [Sensitivity tests](../research/racs_pair_sensitivity_plan.md) dc92080

**The primary geometrical prediction fails.** Using two pairs of position measurements with no repeated catalog, the estimated difference of displacement products along and across the fitted major axis is −0.0032 [−0.0899, 0.0836] arcsec². The fitted direction itself carries a strong local pattern. In the primary sample its mean axial correlation with the ten nearest unrelated radio candidates is **+0.338 [0.251, 0.425]**. The result cautions against treating catalog axes of barely resolved objects as intrinsic directions.

![Position corrections, aligned products, correlations of nearby axes and simulated power](../figures/racs_pair_geometry.png)

[PDF](../figures/racs_pair_geometry.pdf) · [Position audit](../results/racs_pair_audit.csv) · [Object vectors](../results/racs_pair_offsets.csv) · [Estimates](../results/racs_pair_geometry_main.csv) · [Sample counts](../results/racs_pair_geometry_counts.csv)

## Why two position differences?

[Z104](racs_at20.md) associates extension in a finer 887.5 MHz survey with greater incidence of a compact 20 GHz counterpart in flat spectra. A core with a displaced steep-spectrum component might account for the combination. For a stationary two-component blend with increasing core fraction, centroids should move toward the core at higher frequency. If the elongation traces the components, the two measured displacements should point similarly along that line. There is no measured physical scale or redshift for the ensemble in this experiment. This concerns shifts across arcseconds. [VLBI and Gaia offset studies](https://arxiv.org/abs/1611.02630) address different angular scales.

Use the 430 [radio matches](racs_at20.md#matched-comparisons) and select the 200 with a mean 6 km visibility ≥0.86 and flag 1 in low2. Include all spectral indices. Compute azimuthal equidistant offsets in the tangent plane at [low1](https://arxiv.org/abs/2109.00956). Use arcseconds with north real and east imaginary. Every direction and distance was checked independently with Astropy. Define

* A from [low2](https://doi.org/10.1017/pasa.2026.10225) to the [20 GHz main position](../research/at20_inputs.md), and
* B from low1 to [mid](https://arxiv.org/abs/2311.12369) at 1367.5 MHz, after subtracting a local vector offset. Both have a nominal 25″ beam.

For each target take separate medians of north and east components over the nearest 50 other radio pairs without AT20G matches within 5°. All 430 targets have all 50 controls. The rms length of B in the 200 drops from 1.085″ to 0.456″, and its median from 0.877″ to 0.266″. A has rms 1.491″ with a mean east component of 0.421″. The empirical corrections can remove shared catalog displacements. They do not make the astrometric errors independent. Related [low-band](https://www.cambridge.org/core/journals/publications-of-the-astronomical-society-of-australia/article/enhanced-astrometry-of-the-rapid-askap-continuum-survey-for-precise-localisation-of-fast-radio-bursts/534EA6C720394ED0E1E421925214E81B) and [mid-band](https://www.cambridge.org/core/journals/publications-of-the-astronomical-society-of-australia/article/enhanced-astrometry-of-the-rapid-askap-continuum-survey-mid-and-highfrequency-epochs/E4B5582550021384C3254B3F4A1553AD) studies investigate ASKAP reference frames.

Let θ be the low1 major-axis [position angle](https://pybdsf.readthedocs.io/en/stable/write_catalog.html) measured east of north. With e along the major axis and f orthogonal, one object contributes

$$
Q=(A\cdot e)(B\cdot e)-(A\cdot f)(B\cdot f)=\mathrm{Re}(AB\exp(-2i\theta)).
$$

Reversing the fitted axis leaves Q invariant. Rotating the axis 90° negates Q. A shared position error in the two differences could give a common displacement even without structure. The disjoint assignment avoids the most direct form of that bias. The major axis and low1 position share a fit. Sample cuts, common observing conditions and frame corrections still matter.

## Directional test

Take equal weights and the outer limits of two-sided 95% Student intervals from [seven right ascension grids](../results/racs_pair_geometry_grid.csv). Hold the external reference calibration fixed. The 13 to 45 occupied regions are an approximate way to allow correlated errors. The intervals describe variation across positions and exclude a model for uncertainty in the angular calibration.

| Component | Mean, arcsec² | Spatial interval |
|---|---:|---:|
| Along the fitted major axis | +0.0271 | [−0.0281, 0.0823] |
| Across it | +0.0302 | [−0.0412, 0.1017] |
| Along less across, Q | **−0.0032** | **[−0.0899, 0.0836]** |
| Dot product | +0.0573 | [−0.0238, 0.1384] |
| Q for 45° rotated axes | −0.0044 | [−0.1079, 0.0991] |
| Oriented product, positive toward increasing PA | −0.0108 | [−0.1135, 0.0918] |
| A alone, along squared less across squared | +0.0852 | [−0.2646, 0.4351] |

For the 185 compact flag-0 objects Q is +0.0449 [−0.0446, 0.1344]. The joint flag-1 minus flag-0 difference is −0.0481 [−0.1618, 0.0657]. Pooling all 430 matches gives +0.0241 [−0.0371, 0.0852]. Removing one primary object at a time gives −0.0142 to +0.0112. Deleting each of 110 low1 tiles or 111 low2 fields gives −0.0191 to +0.0126. [Regional deletions](../results/racs_pair_geometry_delete.csv) · [Influence](../results/racs_pair_geometry_influence.csv).

* Using the raw B gives Q = +0.1241 [−0.2693, 0.5175]. Its local calibration term alone contributes +0.1273. Retaining 25 or up to 100 calibrators gives −0.0010 or +0.0158. Calibration by low1 tile gives +0.0051. Capping each vector at 1″ gives +0.0024. The two interleaved halves of the neighbor list give −0.0055 and −0.0063.
* Pairing the 20 GHz position with low1 and mid with low2 gives −0.0014 [−0.0854, 0.0825] after calibrating the second difference. Swapping B with the mean of the three closest other radio sources, using external controls excluding those three for both terms, gives a target-minus-neighbor comparison of +0.005 [−0.057, 0.067]. [Nearby tests](../results/racs_pair_sensitivity_controls.csv).
* In 9,999 [randomizations](../results/racs_pair_sensitivity_shuffle.csv) per rule, fractions at least as large as the observed Q are 0.544 for independent uniform axes, 0.529 for common rotations within 12° sectors, 0.535 for shuffled angles, 0.559 for shuffling within sky and elongation groups and 0.531 for field sign flips. The field angle shuffle has 56 singleton groups. Exchangeability is an assumption in all of these checks.

## A strong pattern among other objects

Compare the low1 orientation with each of the nearest k calibration sources. Rotation between the local north directions is accounted for by parallel transport along each great circle. If α is the bearing from target to comparison source, and β the reverse bearing at the comparison source, then its transported axis is θ′ + α − β modulo π. Average cos[2(θ′ + α − β − θ)] over the neighbors of each target and then over targets. Random independent directions would give zero. The estimated mean of cos 2θ over the primary sample is −0.0035 and the mean of sin 2θ is −0.0146. Neither global component is resolved. Spatial structure is very different.

| Neighbors | Flag 1, 200 targets | Flag 0, 185 targets |
|---|---:|---:|
| 1 | +0.362 [0.253, 0.471] | +0.385 [0.269, 0.501] |
| 10 | +0.338 [0.251, 0.425] | +0.336 [0.266, 0.406] |
| 50 | +0.259 [0.192, 0.327] | +0.251 [0.170, 0.333] |

The sine component at k = 10 is +0.021 [−0.072, 0.114] in flag 1. Among just ten of those 200 with log major to minor ratio ≥0.05, the cosine reaches +0.883. The other 190 give +0.309. This is an exploratory comparison from the [direction checks](../results/racs_pair_sensitivity_axes.csv), with fixed external neighbor lists. Correlated errors and shared control sources can affect the intervals. Monotone angular response across the sky, beam mismatch in overlapping pointings and noise in the fit could matter. The first [RACS release study](https://arxiv.org/abs/2109.00956) already discusses source smearing. The data do not establish that galaxy orientations align. We will [test tile boundaries](../research/racs_tile_axes_plan.md) with a disjoint low-flux population.

## What would have been detectable?

After seeing the null result, we specified [conditional injections](../research/racs_pair_sensitivity_plan.md). Keep object membership, sky locations and both displacement lengths and relative angle fixed. Rotate the axes jointly in each 12° right ascension block, or independently by object. In the rotated frame add a displacement pair with a common random sign from a stationary two-component model. With fraction f at 887.5 MHz in one steep component of index −0.85 and a core of index 0, its fractional weight at frequency ν in GHz is

$$
p(\nu)=\frac{f(\nu/0.8875)^{-0.85}}{1-f+f(\nu/0.8875)^{-0.85}}.
$$

At separation r, the displacements have lengths r[f − p(20)] and r[f − p(1.3675)]. If the direction deviates from the fitted axis by Gaussian scatter σ radians, the mean injected Q is their product times exp(−2σ²) and the fraction of objects affected. This assumes fitted positions equal flux centroids. The simulations apply to position statistics after selection. They do not simulate source extraction, recreate the catalog or constrain an individual angular separation.

For example, with f = 0.25, r = 4″, all 200 sources affected and zero angle error, the model contributes +0.227 arcsec². The sky-block rotations recover a positive outer lower limit in 99.1% of simulations. With 30° scatter detection falls to 61.9%, with 60° scatter to 2.8%. With only the ten more elongated objects affected and zero error, detection falls to 1.2%. Even perfect alignment at 2″ in all 200 gives just 16.7% detection. We can challenge a strong ubiquitous and accurately traced displacement in this conditional model. Weak signals, uncertain axes and small subpopulations are poorly tested.

[Power and coverage](../results/racs_pair_sensitivity_power.csv) use 3,000 trials per condition, with common random draws across scales. Monte Carlo standard error on detection is at most 0.010. Outer spatial intervals include the injected ensemble mean in 97.6–99.6% of trials across the grid and the largest absolute mean error is 0.0021 arcsec² or smaller. Power and coverage are specific to these noise constructions.

## Reproduction

With the [Z104 catalog inputs](racs_at20.md#reproduction) and [storage safeguards](../research/storage.md), run

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 176 -- bash scripts/reproduce.sh racs_pair_data racs_pair_geometry racs_pair_sensitivity racs_pair_axes racs_pair_geometry_figures
```

[Offsets](../src/actx/racs_pair_data.py) · [Spatial analysis](../src/actx/racs_pair_geometry.py) · [Injections](../src/actx/racs_pair_sensitivity.py) · [Transport](../src/actx/racs_pair_axes.py) · [Figure](../src/actx/racs_pair_geometry_figures.py)

[Angle and calibration tests](../tests/test_racs_pair_data.py) · [Deletion checks](../tests/test_racs_pair_geometry.py) · [Power tests](../tests/test_racs_pair_sensitivity.py) · [Independent bearing check](../tests/test_racs_pair_axes.py)
