# Z51 · Can a coordinate displacement account for the signed microwave dipole?

14 December 2026 following 323f2ae. [The temperature map](../reports/microwave.md) has an inner signed dipole aligned with the mask classes, especially at holes [without a radio match](../reports/microwave_radio.md). A simple position error would imply that one displacement should approximately remove the odd contrast in a whole family of apertures. Test this before interpreting any shift as astrometric. Alternative causes include the difference between a true source and a displaced subtracted model, selection of different peaks on a filtered grid, multiple sources and anisotropic residuals.

## Displacement experiment

Take the same 40″ binary radio flags and inner selection as Z50. Use **class B** first, so both coordinates have residue 0 or 2. Set s = +1 for native index 0 modulo three, −1 for 2 and 0 for 1. Start at the established half steps. Change both west and north **coordinates** by s times d arcseconds on each axis using its own sign, applying exactly the appropriate sky geometry. Positive d moves the low and high indices toward the central residue. Report in coordinate arcsec. This is a trial displacement of the measurement, not a proposed change to ACT astrometry or the released masks.

The illustrative pitches discussed in [the lattice study](../reports/lattice_model.md) motivate two benchmarks. Uniform nodes at 0.75 and 2.25 pixels per three give d = +7.5″ if each position is floored. Five at 0.3, 0.9, 1.5, 2.1 and 2.7 give mean offsets of +3″, zero and −3″. Mixtures, uneven weights and subtraction residuals need not obey either prescription.

Use the native science pixels. Compute an area-normalized weighted mean F around each displaced center with compact radial weight

    W = max(1 − h/h_R, 0)⁴
    h = 4 sin²(θ/2),   h_R = 4 sin²(R/2).

Here θ is great-circle angular separation. Differentiate **the normalized weighted mean** analytically with respect to moving its center locally west and north on the sphere. Thus a constant image has exactly zero derivative. Use the parallel 0−2 difference of these slopes in each direction and average the axes with the 6° geographic balance and covariance of Z50. Check the rotated difference and both parallel directions separately. Use R = 1.5′, 2′, 2.5′ and d from −15″ to +15″ in 1.5″ steps. Every shifted support lies inside the 3′ coverage already checked. Inspect the tSZ-deprojected temperature first, then y, CIB-deprojected y and the triple deprojection. Save compact sufficient sums, not images of every hole.

## What would count as a common shift?

The primary sample is class B without an observed radio match. The primary diagnostic is the 2′ temperature slope at d = 0, +3″, +7.5″ on the NVSS and SUMSS areas separately. Use two-sided regional signs with Holm across these six, bootstrap the geographic cells and report deletion uncertainty. Data choices are motivated by the previous study, so inference is exploratory. Estimate a zero by interpolation only when supported on the tested grid. Track missing or multiple roots. Compare axes, scales and surveys, and check whether **any** single d is consistent with the slopes. Because the contrasts are highly correlated, use common-region bootstraps, or a simultaneous band on the tested grid via a bootstrap maximum statistic. Test transfer of apparent roots across scales and independently selected sky.

Check B hits and the sites with an index of 1, benchmark a smooth beam injected on the actual grid with both zero and known displacement and verify analytic derivatives with directional finite differences and independently computed geometry. Address the response to changing shape, measurement discretization and the distinction between a shifted entire profile and an error in only the subtracted contribution. Keep sign reversals, failed fits and nonidentification. A gradient zero need not locate any physical source.

Use the [live disk interlock](storage.md), local archives and compact summaries only.
