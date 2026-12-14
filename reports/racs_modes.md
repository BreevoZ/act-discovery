# Separating angular scale from spectral weighting in the ACT radio stack

14 December 2026 · Z96 · [Specified contrasts](../research/racs_modes_plan.md) 4e4aeaf · [Filter construction](../research/racs_modes.md) · [Radio index](racs_survivor_pivot.md)

**The negative relation of y to radio color is clear in the angular band ℓ = 4,200–9,300 in both standard and CIB-deprojected y. All three planned comparisons between products or angular bands are inconclusive.** The apparent weakening in a more strongly constrained product could reflect how much small-scale information is missing. The common low band is too noisy to distinguish the products with these sources.

The [ACT DR6.02 NILC release](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) describes a 1.6′ nominal smoothing and different effective multipole limits. The triple product removes the modeled cosmic infrared background and two of its spectral derivatives, with few modes above ℓ ≈ 4,000. The [earlier raw-map analysis](../research/ilc_transfer_plan.md) also motivated guarding against loss of signal above about 11,000 in the single CIB deprojection used here. Comparing a single small aperture across all three products can mix changes of angular and spectral response.

## Same positions and same angular windows

Select 2,607 [paired ASKAP components with NVSS](racs_survivor_spectrum.md) surviving 10′ clearance from both source subtraction and inpainting in the region from −40° to −25°. Keep 16′ footprint clearance. Use the [Z95 spectral index](racs_survivor_pivot.md) A = ln(N/F) / ln(1400/887.5) for NVSS flux N and geometric mean ASKAP flux F. Increasing A corresponds to a flatter or more inverted observed spectrum. Both measurements can include variability, resolution and calibration effects. The selection itself depends strongly on radio properties.

![Radial weights, cumulative spherical energy, color slopes in retained angular ranges and the three planned contrasts](../figures/racs_modes.png)

[PDF](../figures/racs_modes.pdf) · [Window verification](../research/racs_modes.md). Panel a rescales each shape to unit central weight for display only. In b the dotted lines mark 4,000, 11,000 and 17,000. Panel c omits heavily attenuated combinations. In d Y denotes the standard y product, CIB denotes y with the single CIB deprojection. Each comparison uses both products at exactly the same sky positions and with the same local filter.

For each of three compensated filters on a 9.6′ spherical cap, normalize the data to the equivalent peak of a 1.6′ FWHM Gaussian. This gives comparable responses to an ideal unresolved source. It does not calibrate an arbitrary radio spectrum. Subtract the average of at least two clear references displaced by 12′. Regress on A in a model controlling for 1400 MHz brightness, the signed and absolute change between ASKAP epochs, shape, noise, code and position as in [Z95](racs_survivor_pivot.md). A thermal gas signal, radio emission, correlated neighbors, and selection on noise could all contribute.

### Primary contrasts

All entries are **10⁻⁶ in equivalent peak y per unit increase in A**. Use joint deletions and the outer limits over seven sky grids with 0.05/6 in each Student tail for three contrasts. The products, objects and earlier analyses overlap.

|Difference|Estimate|Spatial interval|
|---|---:|---:|
|Standard minus triple, low|−0.685|[−9.138, +7.768]|
|Standard minus CIB-deprojected, middle|−0.347|[−2.455, +1.760]|
|Standard, middle minus low|−2.643|[−7.062, +1.775]|

The final point estimate is negative in every individual region deletion, yet the interval still spans zero. A sign retained after deleting one region does not by itself establish precision. The first interval is much too broad to claim similar responses.

### Diagnostics

|Layer and filter|At source|At references|Paired slope|Spatial interval|
|---|---:|---:|---:|---:|
|Standard low|−2.362|−1.436|−0.926|[−5.637, +3.785]|
|Triple low|−2.607|−2.366|−0.241|[−9.762, +9.281]|
|Standard middle|−3.410|+0.159|−3.570|[−5.373, −1.766]|
|CIB-deprojected middle|−3.298|−0.076|−3.222|[−5.446, −0.999]|

Standard high gives −4.527 [−15.789, +6.736]. The high filter has a small gain on the reference Gaussian before normalization, which amplifies noise. The tSZ-deprojected temperature slope in the middle band is +3.103 [−22.673, +28.879] μK per unit of A. A near-zero middle-band response for triple is expected from its cutoff even when the source has an identical intrinsic profile in both maps.

* For standard middle, requiring two clear references also at 24′ and using them gives −3.586 on 2,353 positions. Removing nearby clusters gives −3.359. Limiting the absolute radio change to below 0.20 gives −3.375. Using all four 12′ references leaves 1,188 positions and a wider interval spanning zero.
* In the overlap with 843 MHz data the 1,580 retained objects give −2.921 for A and −2.197 for a 1400/843 MHz spectral index. The latter avoids both ASKAP measurements in the color. The −30° to −25° extension alone gives −4.571 [−7.413, −1.729].
* At fixed **887.5 MHz** the standard middle and low slopes are −3.928 and −3.819. At fixed **1400 MHz** they are −3.570 and −0.926. The lower band is particularly sensitive to the conditioning model. The control subtraction also contributes appreciably there. We do not infer the intrinsic spatial extent of the radio emission.
* Retained sources do not represent the removed population. The [NILC procedure](https://arxiv.org/abs/2307.01258) allows an unconstrained spectrum to have scale-dependent response. The results cannot separate this effect from the spatial structure of the sources and other foregrounds.

[All estimates](../results/racs_modes_main.csv) · [Support and predictor concentration](../results/racs_modes_support.csv) · [Grid results](../results/racs_modes_grid.csv) · [Refits](../results/racs_modes_delete.csv) · [Regression](../src/actx/racs_modes_fit.py) · [Reproduction](../research/racs_modes.md#reproduction)
