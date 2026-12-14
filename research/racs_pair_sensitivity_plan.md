# Z105b · Control directions and synthetic offset recovery

14 December 2026 after [Z105](racs_pair_geometry_plan.md) 9734c9e. Mean Q is −0.0032 [−0.090, 0.084] arcsec² with just 10 out of 200 fitted major to minor ratios above exp(0.05). The present exercise measures conditional sensitivity to a model, after seeing the data. It cannot overturn the primary null test.

## Controls

Measure the left and right tails under random axial direction, permutation of the observed angle in the whole sample and in narrow sky and morphology bins. Test absolute sky alignment of the axes, hold one vector fixed and reverse the other by field, and check if displacements in other nearby sources give a similar statistic. Include influence and separate frame contributions. The exchangeability requirements may fail in the presence of survey systematics. Treat as sensitivity diagnostics.

## Noise and injections

Keep the 200 positions, paired vectors, calibration, and sky groups. Use both a shared rotation of all axes within a 12° right ascension block by a random angle and per-object rotations to represent noise. Preserve the relative angle of the two displacement vectors and their lengths. For a stationary point at the core and one lobe, take spectral indices 0 and −0.85, low-frequency lobe fraction f in {0.10, 0.25, 0.50}, and a separation r in [0, 6] arcsec. Predict positions as flux centroids. Add the corresponding signed offsets along a common axis with independent random head or tail, with Gaussian axis error of standard deviation 0°, 30° or 60°. Use at least 2,000 trials per condition. Report the known injected mean cross-product, measured bias, coverage and fraction with both outer limits above zero. Include the possibility that only a subset is affected, e.g. the 10 elongated sources. Check interval calculations by direct deletion on a small subset. Never draw a physical upper limit on individual jet separations from this experiment. Holding measured source shapes and sample membership fixed is a substantial assumption. This tests sensitivity in position space only.
