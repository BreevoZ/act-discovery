# Z46c · Use the three-cell pattern to separate contributions

14 December 2026, after 7abe916. The [association test](lattice_optical_plan.md) gave 0.2931 versus 0.1711 excess X-ray detections per western single S hole in 40″, comparing sites with a remainder of one on either axis to the rest. The eastern red-galaxy comparison favors A weakly and the count contrast at 40″ is inconclusive. A [count table](../results/lattice_cells.csv) indicates that the other two classes have different abundances dependent on sky position. Western excess counts **before division by fields in each class** look much closer to uniform than the numbers of holes. No cause is assumed.

## The periodic component

For zero-based native x and y, let Z(0) = Z(2) = 1/2 and Z(1) = −1. A population uniform within the nine cells has zero contrast against Z(x), Z(y), their product and other nonconstant Fourier terms. For any measured mark T on a hole, first report the descriptive ratio

    sum w T / sum w

for each prechosen zero-sum pattern w. A locally uniform contribution drops out on average. Include w = 5 for the four high joint classes B and −4 for the five A classes. The ratio gives the amplitude of the *marked* modulation per unit of count modulation. No allocation of any given site to one population is needed. Estimate block errors for both terms together and check the stability of the denominator. For pair data keep the on-position and control terms. Include an analysis conditional on approximate exposure using the surrounding controls. Contrast signatures should agree for one fixed modulated component with constant mark distribution. Dependence on location and tracer coverage complicates comparison. Test for departures rather than declaring a zero signal from a noisy contrast.

## A falsifiable two-part approximation

Within coarsely aligned sky sectors, use expected nine-cell probabilities

    (1 − f) / 9 + f p_x p_y

where p_x and p_y are three-class distributions. Orient 0 to the higher side of each of the two abundant classes following the coarse RA +10° and Dec −5° crossings from the discovery histograms. For RA use 0 for RA < 10° or RA ≥ 180° and 2 otherwise. For Dec use 0 north of −5° and 2 south. Use only marginal Z contrasts and their product to infer f = E[Zx] E[Zy] / E[Zx Zy]. Recover both class vectors from f and the empirical margins. Check positivity, remaining joint contrasts, geographic heterogeneity and whether the other moments of the marked distribution fit the same component. Reject a literal factorization if it fails. Compare geographic blocks and sky subdivisions for conditional stability. Estimate transitions on subsamples and retain the fixed alignment above for the model. A purely descriptive decomposition need not represent two kinds of objects.

## Independent evidence

Use the signed contrasts on eRASS1 MAIN counts and DESI matches, then the local ACT map products as internal residual checks. If available, use complementary already downloaded external samples as new tests, with specific choices frozen beforehand. Account for collision losses, masks, footprints and map filtering. The observed contrast cannot alone separate genuine faint detections from noise, source finding artifacts, position quantization or false positives. The studies are exploratory given the discovery process. Preserve the prior hypotheses, [safety rules](storage.md) and WH24 reserve.
