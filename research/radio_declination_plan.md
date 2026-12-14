# Z71 · Splitting test-sky differences from changes in the fitted predictor

14 December 2026 after 9de1196. In [Z70](radio_cost_plan.md), fitting the two endpoint means in one declination half and predicting the other gave negative errors on the positive side and positive errors on the negative side in all three intermediate bins at 2.1′. The outer contrast reversed direction. These observations motivate the following **exploratory** analysis on existing data. No new validation sky. Keep [disk checks](storage.md).

## Exact contrasts

Use the same two end groups and uncentered control loss as Z70. The previously held-out 5–50 mJy groups now supply one count-pooled contrast and three separate comparisons. Write t and x for held-out mean T and input vector, w for fitted slopes, subscripts N and S for the sign of declination. Decompose the difference of the two cross-prediction errors

    (t_N − x_N w_S) − (t_S − x_S w_N)
       = (t_N − t_S) − (x_N − x_S) mean(w)
         + mean(x) (w_N − w_S)

using unweighted midpoints across sides. The first two terms give the change on the sky with one common average slope. Split the last term at the same mean x by refitting all four combinations of control moments and anchor means from the two halves. Average the two orders of changing one input at a time. Include the uncalibrated fit. An identity on region averages does not explain a physical mechanism.

## What could overturn a geographic interpretation?

* Test the pooled 2.1′ and outer contrasts for a difference on the sky at the common slope, a control-fit contribution, an endpoint-fit contribution and the total (8 comparisons). Refit all four combinations under the same seven deletion partitions as Z70. Joint approximate 95% intervals. Also report each bin, unadjusted departures in B, T and Y, raw control RMS and a simultaneous check of the six separately observed transfers. Confirm exact recovery of Z70.
* Reweight each half to the same intermediate flux composition (mean of the two observed shares), check common longitude coverage using 30° RA bins assigned by the 6° cell centers, and repeat the 10′ mask and isolated subsets. Use only the nearest 6° on either side of the equator to stay well above the [NVSS configuration change near −10°](https://www.aanda.org/articles/aa/pdf/2013/07/aa21215-13.pdf#page=9) and retain adjacent declination ranges. [Density systematics below 10 mJy](https://academic.oup.com/mnras/article/329/2/L37/997189) motivate also removing 5–10 mJy test components.
* Endpoint agreement within a training side is tautological. Use intermediate components for evaluating whether the two fits at their own declinations improve prediction, and expose failures. Compare with right ascension as an alternative partition, splitting at 0° and 180°. Do not use angular variation as evidence for cosmological anisotropy. ACT sky coverage, correlated residuals and the radio selection all vary.
