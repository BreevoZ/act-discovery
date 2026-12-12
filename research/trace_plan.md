# V3 · Spectroscopy at fixed candidate count

V1 and V2 show that, within a candidate count, increasing the optical sum is associated with lower ACT convergence on large scales. The counterexamples in V2c suggest one possible diagnostic. More projected galaxies with lower stellar masses can raise the count without raising the background-corrected stellar sum as much, even though their matter raises lensing. At fixed count and central stellar mass the high-sum side should have fewer galaxies at *separated spectroscopic redshifts*. If this traces extended projected matter, such a deficit should be visible well outside the membership aperture. If the effect is induced by a local background correction, a deficit at intermediate radii may be particularly apparent. These are hypotheses. The toy independent-line-of-sight model alone does not predict an angular scale or which spectra sample the mass.

## Primary test

Use the R2 sample of WH24 on [DESI DR1 LRG](https://data.desi.lbl.gov/doc/releases/dr1/) coverage with guard randoms reserved at 8 and 30 arcmin, [redshift definitions](redshift_plan.md), and [S central references](../reports/apertures.md). Require N=6–15 and 0.48≤reference≤1.00 to keep both sides of the separated slice within the DESI clustering catalog. Two non-overlapping target types.

* WH24 spectroscopic, 38,131 systems using the WH24 redshift for the reference.
* WH24 photometric with a unique DESI central within one arcsec, 60,816 systems using that spectrum for the reference.

Systems can be anywhere in the footprint. Do not require ACT data here, and do not extract ACT for the two-photo endpoint reserve. Strata still use WH24 z for matching, 0.02 bins as in V1, and exact N, imaging source and six-degree geography. Measure weighted LRG counts minus random expectation, normalized by the global weight ratio on S random counts, within the annulus 8–30 arcmin. Define $u=|z_g-z_\mathrm{ref}|/(1+z_\mathrm{ref})$.

1. For $0.01\le u<0.05$, predict **negative** log mass-ordered count contrast in V1 and V2 at spline-balanced B, in each of the two target samples. No prediction about which design gives a stronger difference.
2. For $u<0.01$, the mass and environment signals compete. Test two-sided for the same two optical orderings and two target samples. No sign constraint.

Use Holm over these **eight** tests at 5%. Geographic scores include shared positions and fitted V2 weights including perturbation of calibration. Conditions for a credible interpretation include stable angular support, adequate tracer counts, control of redshift errors and weak survey gradients. The V1 optical redshift residual is small but different from zero. Disjoint targets can share tracers, imaging and redshift information. Q–S tested other contrasts on subsets of the very same spectroscopy. V3 tests a new prediction conditional on those data. A null result would constrain this specific footprint, tracer and redshift slice only.

## Diagnostics

Measure both unbalanced and balanced B orderings. Include randomized footprint counts separately, guard density, raw counts, survey weight, survey systematics removed, high tile coverage, front and back counts, $u$ out to 0.08 and a more remote slice. Compare radial windows 0.2–3, 3–8, 8–15, 15–30 and 30–60 arcmin and the initial-aperture extent. Assess errors due to reference redshift, restricted centroid and redshift agreement, imprecise redshifts, bringing coverage into balance, matching on reference instead of catalog redshift, closer geographic control, hemispheres, redshift, count and overlapping ACT coverage. Compute the corresponding gradients when only a photometric redshift is available. Check angular integration against a separate estimator and consider attempts to predict the large-angle convergence contrast from redshift slices without training on the targets. No ACT outcomes newly opened by the DESI count measurement.
