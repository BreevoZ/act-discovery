# Z121 · Remove cluster neighborhoods from both sides of a radio-selected stack

14 December 2026 after the [radio manuscript](../reports/radio_veto_paper.pdf) at 0ae08ca. The [broad sample in Z120](../reports/radio_scales.md) gives a 2.1′ residual −1.69 ± 1.04 for all clear LRG anchors. After removing galaxies within 10′ of an ACT cluster and keeping the unrestricted survey random sky, this rises to +6.59 ± 1.02. Galaxy-only exclusion is asymmetric. The [earlier center experiment](../reports/radio_cluster.md) also showed strong selection on projected radius and population. Test the simultaneous exclusion on both sides. No new raw inputs. The locations and maps are extensively explored.

## Main comparison

Use standard Compton y. Take all clear DESI LRG anchors with a neighbor in the 4–7′ annulus. Average within cells of the Z120 6° geographical grid and tile-depth class. Use the same cells for the reference population. Include a cell with at least 20 eligible galaxies in the unrestricted sample and at least 20 outside the exclusions, and with joint radio survivors out to √2 × 2.4′ at galaxies and survey randoms after those exclusions. Use the number of eligible galaxies **before the cluster exclusion** for common cell weights throughout the main comparison. Average sites equally within a cell. Keep both veto states, galaxy and reference sky, and all aperture radii paired in the deletion tests. Use the additional NVSS disk cut. Repeat other geometries, sizes, weights and map products as checks.

* Whole study area. Compare both populations outside 10′ of the [10,040 ACT DR6 centers](https://arxiv.org/abs/2507.21459).
* Western sky, Galactic longitude above 180°. Compare both populations outside 10′ of either ACT or any of the [12,247 eRASS1 primary systems](https://erosita.mpe.mpg.de/dr1/AllSkySurveyData_dr1/Catalogues_dr1/BulbulE_DR1/erass1cl_primary_v3.2.html). The western cut is a coverage proxy. X-ray and microwave selections overlap. No independence or completeness assumption for these catalogues. Angular distance only.

Test the 2.1′ residual and the average endpoint aperture contrast P of [Z120](radio_scales_plan.md) in each definition. Hypotheses are positive residual and negative aperture effect. Use two-sided sign trials on cell numerators, 99,999 shared random signs across the paired cells, and Holm correction across these four tests. Use 19,999 paired regional bootstraps with ratio denominators and the original six coarser groupings. Treat results on western sky as overlapping checks. Avoid interpreting a difference between significance levels as a significant difference. The hypotheses were chosen with knowledge of the asymmetric result.

## Attribution and controls

At 2.1′ let $q_0,q_1$ denote the fractions inside the excluded region before and after the radio cut for one population in one cell. Write $d_0,d_1$ for the corresponding inside minus outside differences in mean microwave field. Then the overall radio response minus the outside response in that cell is exactly
$$
q_1d_1-q_0d_0=q_1(d_1-d_0)+(q_1-q_0)d_0.
$$
The first term tracks within-region contrasts with post-selection mass. The second tracks the change in representation of the high-signal region relative to the initial field. If nobody is inside before selection both are zero. If nobody survives inside the first term is zero. Report both pieces for galaxies and references with paired geographic uncertainties. Compare one-sided and symmetric cuts at exactly fixed weights. Allow the common cell weight to change in a separate comparison. This decomposition depends on the centering convention. Do not make causal claims.

Consider the east and west separately, an X-ray-only restriction, radius dependence, a contribution by very close centers and alternative microwave components. Reuse the Z120 summaries, confirm the unrestricted aggregations against them and validate nearest distances independently. Keep compact regional statistics. Follow [host storage rules](storage.md).
