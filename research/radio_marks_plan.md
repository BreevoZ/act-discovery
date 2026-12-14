# Z128 · Does radio flux or projected multiplicity explain the failure of distance transfer?

14 December 2026 after [Z127](../reports/radio_transport.md). Distance alone overpredicted both 2.1′ level changes, with most of the error outside 10″. The signal at 5–15″ differed from the innermost bin. The flux distribution can depend on offset, source identification, radio morphology, number of components and position error. This is an informed follow-up on selected targets and their reference sample.

## Primary prediction

Use exactly the [same training and test folds](radio_transport_plan.md), group weights, ACT 10′ cluster exclusion, profile estimator, 10 separation intervals and open reference bin. Within each finite distance bin classify by

* Nearest [NVSS](https://heasarc.gsfc.nasa.gov/W3Browse/radio-catalog/nvss.html) component's integrated flux density, at thresholds 5, 10 and 20 mJy, with equality in the upper class.
* Presence of a second component within $\sqrt2$ times 144″ of the **target**. This is the clearance required for the largest joint veto, independent of microwave response and number of radio hosts.

Combine these two marks as eight possible subgroups. Leave the reference bin open beyond 144″. Predict from survey random measurements in the opposite region only. Retain individual group baselines. Coefficients still sum to zero over the expanded list of bins. Verify every count and sum against the preceding all-distance analysis. Validate the radio marks and subgroup sums by a second route including positions near the boundaries. Reproduce the earlier predictions by merging all subgroups. Reuse local files and retain only grouped arrays after each guarded batch.

## Analysis

Use both primary level changes in standard y, $X_{60}$ and $X_{126}$, at microwave aperture 2.1′. For each, test two quantities. The first is measured minus the expanded prediction. The second is the expanded prediction minus the original distance prediction. Their sum must be the old error. Use a simultaneous 95% band over four terms computed as in Z127 with common paired draws and refits of both models. Expect the prediction to fall. A remaining negative error indicates failure after the extra conditions. An error interval wholly within ±2 in units $10^{-9}$ meets the internal Z127 precision target. Recognize that the revised model can perform worse. Report changes at every spatial scale and the minimum counts in each training region. Do not silently fill empty cells. If any training category is absent, report that failure and evaluate a simpler fallback merging ≥10 mJy. If a resample has missing training support, measure the frequency. Above 1% invalid draws treat that scale as unresolved for that model.

## Secondary tests

Remove one extra mark at a time. Inspect the individual population errors, holdout regions, aperture terms and other maps. Analyze the possibility that a finer radial response in the wide 72–126″ bin or additional radio morphology information matters. Allow for a correlation of radio activity with halo mass and gas and for flux-dependent map selection. Conditioning on catalogue properties is not an experiment which changes the radio sky. A prediction error is not a measurement of galaxy pressure. Follow [disk safeguards](storage.md) and keep any subsequent mark choices separate from this protocol.
