# Z105 · Two disjoint pairs of radio positions for a test of directional structure

14 December 2026 · After [Z104](../reports/racs_at20.md) 658c6e6. The 430 pair identities, low1 to AT20G separation distribution, radio flags, spectra, high-frequency visibilities and associations with ACT and SPT are known. No association of these AT20G positions with the directions of the fitted radio axes or with the other signed radio displacements has been evaluated here.

## Physical motivation

An unresolved blend of a compact core and a steeper displaced component has a flux centroid that moves toward the core as frequency increases. A fitted shape may be elongated along that line. The predicted sign can fail because of variability, curvature, symmetry, beam differences or resolved-out structure. The test concerns arcsecond-scale population structure. It cannot measure the parsec-scale core shifts of [VLBI work](https://arxiv.org/abs/1611.02630). Position systematics in [RACS](https://www.cambridge.org/core/journals/publications-of-the-astronomical-society-of-australia/article/enhanced-astrometry-of-the-rapid-askap-continuum-survey-for-precise-localisation-of-fast-radio-bursts/534EA6C720394ED0E1E421925214E81B) matter.

## Main prediction

Use the published corrected coordinates from the Z104 matches and the low1 fitted major axis with [PyBDSF convention](https://pybdsf.readthedocs.io/en/stable/write_catalog.html). In the tangent plane in arcseconds at low1, define

* A = AT20G main position less low2, and
* B = 25″ mid less 25″ low1, corrected for the local median displacement of the 50 nearest other Z104 eligible sources **without** AT20G matches within 5° of each target, using at least 20 calibrators.

No coordinate measurement appears in both differences. The reference tangent plane uses low1, and the direction and sample cuts can still couple errors. Subtract no model from A in the primary test. Let e be the unit vector along the major axis, with f orthogonal. The test variable is Q = (A · e)(B · e) − (A · f)(B · f). Isotropic scatter cancels in expectation under independent errors and axes. Aligned offsets of the same sign contribute positively. Reversing e or f changes nothing. Use the unweighted mean Q among low2 flag-1 objects with documented compact 20 GHz matches, across all spectra. Use the outer two-sided 95% Student limits on the seven [Z101 grids](racs_mid_plan.md), with fixed external calibration. The single prediction is positive. Report the full denominators, individual terms and sources without local support. No significance claim based on a subset or a modified definition after a failed test.

## Checks

Inspect dot product, 45° rotated component, counterclockwise sign, uncorrected positions and the other disjoint pairing. Vary local calibration, including field controls, and compare flag 0, all matches, measured elongation and spectral classes. Check whether the raw AT20G to low2 offset alone aligns with low1 elongation. Examine coordinate frames, source fitting, beam and field dependence. Test shuffled or rotated axes and negative controls, influential individual sources and sensitivity to outlier clipping. Validate tangent vectors independently. Check bias from selection and spatially correlated astrometric errors, including dependence between axis and low1 position. Explore independent microwave positions only after the primary comparison. A null result could reflect low power. Use [host storage interlocks](storage.md), no new data.
