# Adding an older radio band changes the apparent link to ACT y

14 December 2026 · Z93 · [Exploratory plan](../research/racs_survivor_spectrum_plan.md) c214c4b · [Map extraction](racs_survivor.md) · [Archive matches](../research/racs_increment.md)

In 3,685 sources with 1.4 GHz measurements, adding historical spectral information changes the slope of paired y against the **size of the change between two 887.5 MHz observations** by **+0.232 [+0.164, +0.300]**. The fit moves from −0.224 to +0.008 in units of 10⁻⁶ per 0.10 change in absolute log ratio. The original slope alone has considerable uncertainty. The change can be estimated much more precisely because the measurements being compared are correlated.

![Nested slopes, paired changes, three radio ratios on common sky and the spectral dependence by aperture](../figures/racs_survivor_spectrum.png)

[PDF](../figures/racs_survivor_spectrum.pdf). Panels a to c use 2.1′ standard y in 10⁻⁶ per 0.10 in |U|. The final panel switches to a linear spectral index coefficient, in 10⁻⁶ per unit of index, at fixed ASKAP brightness. All measurements use [ACT DR6.02](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html). Triple denotes the more strongly constrained y product, which also has a different angular response.

## Same objects for each comparison

Use [Z92](racs_survivor.md) radio pairs passing the footprint, subtraction and inpainting cuts at both source and reference positions. Require a reciprocal match to the first ASKAP measurement within 10″ and a positive old flux with no downloaded neighbor within 90″ of the old component. For F the geometric mean ASKAP flux, N the [NVSS](https://heasarc.gsfc.nasa.gov/W3Browse/radio-catalog/nvss.html) 1400 MHz flux and S the [SUMSS](https://heasarc.gsfc.nasa.gov/W3Browse/radio-catalog/sumss.html) 843 MHz flux, compare

* A = ln(N/F) / ln(1400/887.5), an estimate of spectral index on the convention flux ∝ frequency to the power A.
* H = ln(S/F), a short frequency baseline with different dates and beams. Retain its log ratio without dividing by the small log frequency ratio.
* B = ln(N/S) / ln(1400/843), which avoids both ASKAP measurements in the ratio. ASKAP still determines which sources enter.

The surveys are not simultaneous. Colors can encode variability and differences in calibration or angular response. At fixed F, A is also a direct measure of 1400 MHz brightness.

|Adjustment to the Z92 model|South with S, 4,191|North with N, 3,685|
|---|---:|---:|
|Same rows, original model|−0.191|−0.221|
|Add radio shape and noise|−0.182|−0.226|
|Add historical compact flag|−0.182|−0.224|
|Add historical flux terms|−0.144|+0.008|
|Last step alone|+0.038 [−0.010, +0.087]|+0.232 [+0.164, +0.300]|
|Last step with one linear flux ratio term|−0.001|+0.237|

The base includes the signed ratio, log F and its square and the Z92 intercepts. Add early and late integrated to peak ratios, positional separation, local noise estimates and second-epoch field radius. Include the relevant historical compact flag or both flags for B. For A or B clip to [−1.8, 0.9], add 0.7 to give x, then use x, its square and max(x−0.2,0). For H use x = H/0.20 limited to ±3, its square and |x|. The linear check uses raw A, B or H/0.10. Jointly refit each deletion on the [seven grids](racs_survivor.md), now taking 0.0125 in each Student tail for the two regional changes. These are descriptive follow-ups to an analysis of the same sky.

On **2,297 identical components** between −40° and −30°, the last step changes the size slope by +0.201 [+0.114, +0.288] for A, +0.099 [−0.019, +0.216] for B and +0.0002 [−0.051, +0.052] for H. The compact flags differ with the archive used. Replacing the integrated epoch ratio with a peak ratio in the north gives +0.271 [+0.181, +0.360]. Adding A terms before any shape or older flags gives +0.214 [+0.141, +0.287] for the integrated ratio.

## What accounts for the change?

For each added column regress it on the reduced design. Multiply the resulting coefficient of |U|/0.10 by the negative of the column's full-model y coefficient. The three contributions must sum to the change in slope. In the north they are +0.4156, +0.0676 and −0.2512. The [identity](../results/racs_survivor_spectrum_identity.csv) is checked in every refit. Components depend on the choice of basis. The decomposition has no causal interpretation.

One diagnostic subset with 10′ clearance and both historical bands had only three sources outside the compact SUMSS class among 1,580. Three spatial deletions eliminated all within-cell variation of the compact indicator. The first solver stopped on the rank defect. [These refits](../results/racs_survivor_spectrum_absorbed.csv) now omit only the redundant indicator after verifying exact constancy within cells and zero centered cross-products. The check against explicit reduced regression is in the [tests](../tests/test_racs_survivor_spectrum.py).

## The stronger relation is with observed color

Fit linear A alongside the entire reduced design, including both epoch terms. At fixed F, standard y varies by **−0.957 [−1.260, −0.654]** per unit increase in A at 2.1′. The result is −0.929 at 10′ clearance, −0.896 after excluding known cluster regions, −0.884 after trimming extreme responses, and −0.934 using 24′ references. It remains −0.928 when the absolute local log difference must be below 0.20. On common sky B gives −0.643 [−1.161, −0.125].

The A slope is −1.646 at 1.2′ and −0.733 at 2.4′. CIB-deprojected y gives −0.933 at 2.1′. The triple map gives −0.329 [−0.682, +0.024] there, and tSZ-deprojected temperature gives −0.462 [−3.437, +2.513] μK. Comparing these signs across shared data with different beams cannot identify the physical origin. Source selection, correlated microwave signals and the radio response of the map can all matter. These results motivate changing the fixed frequency and scoring predictions on held-out directions.

[Estimates](../results/racs_survivor_spectrum_main.csv) · [Grids](../results/racs_survivor_spectrum_grid.csv) · [Deletions](../results/racs_survivor_spectrum_delete.csv) · [Implementation](../src/actx/racs_survivor_spectrum.py). Use the [reproduction sequence](racs_survivor.md#reproduce) for Z92–93 together.
