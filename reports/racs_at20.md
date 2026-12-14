# More 20 GHz compact counterparts among low-frequency sources flagged as resolved

14 December 2026 · Z104 · [Prior plan](../research/racs_at20_plan.md) e766098 · [AT20G data and anomalies](../research/at20_inputs.md) · [Radio selection](racs_mid_replication.md)

**At comparable measured low-frequency flux, spectrum and source code, the probability of a documented compact 20 GHz match increases from 7.72% to 11.30% in the flat-spectrum sample.** The difference is +3.58 [0.58, 6.57] percentage points. A low-frequency resolution flag can coexist with a high-frequency component smaller than the ASKAP beam by orders of magnitude. Resolution in a radio catalog should be interpreted at the frequency and angular scale of that survey.

The two planned comparisons are positive. The inference weakens when restricting comparisons by beam and noise or assigning all missing high-resolution data against the observed trend. The available 20 GHz matches also leave most of the low-frequency flag difference in ACT and SPT selection unaccounted for.

![20 GHz incidence and sensitivity to angular measure, flux limit, local matching and microwave support](../figures/racs_at20.png)

[Vector figure](../figures/racs_at20.pdf) · [Estimates](../results/racs_at20_main.csv) · [Spatial grids](../results/racs_at20_grid.csv) · [Regional deletions](../results/racs_at20_delete.csv). Panels a–c are radio-only. All rows use flat spectra unless labeled steep. In panel d, the square is a subset of the full microwave contrast. Below-threshold and missing visibility contributions are omitted from the plot.

## What is new here?

[Chhetri et al.](https://arxiv.org/abs/1306.0990) relate small-scale structure to radio spectra using a sample selected at 20 GHz. [RadioSED](https://arxiv.org/pdf/2407.16201) already combines radio compactness measures on multiple angular scales including RACS and AT20G. [Earlier ACT source studies](https://academic.oup.com/mnras/article/439/2/1556/1007750) discuss high-frequency counterparts and incomplete AT20G coverage of faint microwave sources. The specific comparison here begins with a low-frequency sample including 20 GHz nondetections. It estimates conditional differences in both 20 GHz catalog incidence and documented compact counterparts, and partitions the corresponding microwave differences using identical weights. Priority for this combination has yet to be established.

## A denominator set by ASKAP

Use the [Z101](racs_mid_replication.md) population including both low2 source codes and both resolution flags. Low1 objects at 887.5 MHz have one fitted Gaussian with total to peak flux ratio below 1.12 at 25″. Low2 has a finer varying beam. Select isolated reciprocal pairs with geometric mean 20 ≤ F < 300 mJy and a reciprocal, isolated [RACS-mid](https://doi.org/10.25919/p524-xb81) 1367.5 MHz counterpart at 25″. The index is Aₘ = ln(M/F) / ln(1367.5/887.5). Among 23,907 eligible pairs in −55° to −25° declination, 3,779 have Aₘ ≥ −0.5. No ACT or SPT condition enters this population. This study concerns the selected data footprint and the narrow first-epoch shapes. It excludes many physically extended systems.

Match low1 to [AT20G](https://arxiv.org/abs/0911.0002) within 10″, requiring reciprocal nearest IDs in the full local projected reference and main AT20G catalog. The [430 matches](../results/racs_at20_identity.csv) all lie within 5″. No second candidate is within 20″ and no flagged coordinate or flux discrepancy enters. At 20″ there is one added match. Eight rigid rotations in right ascension by ±0.25°, ±0.5°, ±1° and ±2° yield zero matches at 10″ and a total of four at 20″. Small chance rates remain possible. See [radius and shift checks](../results/racs_at20_match.csv).

There are 393 matched objects with interferometric measurements. Of these, 385 have mean bias-corrected 6 km visibility at least 0.86. We call this outcome *documented compact*. The nominal [0.15″ scale](https://heasarc.gsfc.nasa.gov/W3Browse/all/at20gharc.html) assumes a Gaussian. A mean over available hour angles can miss elongated structure. We retain all 37 with missing measurements as matches, with no documented compact detection. Unmatched objects also contribute zero to this endpoint.

## Matched comparisons

In [shared cells](racs_resolution_cells.md#direct-cell-comparison) of low2 code, ln(F/20 mJy) in steps of 0.20 and Aₘ in steps of 0.10 from −0.5, subtract flag-0 incidence from flag-1 incidence. The cell mass is n₀ n₁/(n₀ + n₁). Recompute cell support and weights after each regional deletion on the [Z101 grids](../research/racs_mid_plan.md). Use the outer Student limits with 0.0125 per tail for the two planned flat outcomes. This is approximate spatial uncertainty. It accounts for neither catalog systematics nor the number of related earlier exploratory studies.

| Index and event | Raw counts by flag 0 / 1 | Weighted rates 0 / 1 | Difference, pp | Conditional odds ratio |
|---|---:|---:|---:|---:|
| Flat, main catalog | 189 / 171 | 8.49% / 12.37% | **+3.89 [0.57, 7.21]** | 1.76 [1.10, 2.83] |
| Flat, documented compact | 168 / 154 | 7.72% / 11.30% | **+3.58 [0.58, 6.57]** | 1.76 [1.14, 2.72] |
| Steep, main catalog | 17 / 53 | 0.19% / 0.45% | +0.26 [0.08, 0.45] | 2.52 [1.21, 5.26] |
| Steep, documented compact | 17 / 46 | 0.19% / 0.38% | +0.20 [−0.01, 0.41] | 2.08 [0.86, 5.03] |

The flat eligible denominators are 2,795 and 984. In 203 cells retaining both flags, 2,375 and 933 have positive weight. Effective sizes are 1,776 and 883. In the steep band 10,151 of 10,188 and 9,860 of 9,940 contribute. Mean weighted ln F differs by less than 0.001 between flat groups and Aₘ by less than 0.002. Mean declination differs by 3.21° and low2 major beam by 0.45″. See [support](../results/racs_at20_support.csv), [rates](../results/racs_at20_rates.csv) and [counts](../results/racs_at20_flow.csv).

The [conditional odds calculation](racs_mid_odds.md) gives a flat to steep ratio of odds ratios of 0.70 [0.29, 1.68] for main matches and 0.85 [0.28, 2.55] for compact ones. The large contrast on the percentage-point scale is compatible with a common relative association. The flat flag contrast in compact incidence is mostly an association with **being in AT20G at all**. Among the measured flat matches, 168/171 and 154/157 are compact. These data offer little power to compare compact fractions once detected.

## Attempts to break the result

* **Missing visibilities.** Among flat sources there are 18 missing observations in flag 0 and 14 in flag 1. Assign every such match in flag 0 to compact and every one in flag 1 to noncompact. Reverse that choice for the upper bound. Nonnegative within-group weights make these the exact extremes for the missing labels, with the catalog and cells fixed. The point range is +2.96 to +4.39 pp. The spatial limits on its lower endpoint are [−0.26, 6.18]. This bound leaves all nondetections unclassified physically.
* **Alternative angular tests.** Use the minimum visibility in place of the mean for +3.45 [0.32, 6.58]. Use the fraction of measurements above or equal to 0.86 for +3.58 [0.50, 6.67]. Use any such measurement for +3.69 [0.62, 6.76]. Requiring main quality g gives +3.55 [0.82, 6.29]. Suppressing the 13 input discrepancies leaves the result unchanged.
* **Flux limit and spectra.** Requiring 20 GHz flux ≥50 mJy gives +3.81 [0.46, 7.16] for all matches and +3.48 [0.34, 6.61] for compact matches. At ≥100 mJy the compact result is +1.56 [−0.80, 3.92]. Partitioning all matches by the catalog index between 8.6 and 20 GHz gives +3.77 pp from index ≥−0.5, −0.72 from steeper spectra and +0.84 from missing indices. The index near the selection frequency responds to noise, variability and the flux cut.
* **Resolution and support.** For documented compact matches, adding bins in the two low2 beam axes gives +3.69 [−0.37, 7.75]. Binning further on noise gives +2.97 [−1.07, 7.01], with only 764 and 490 retained. Adding sky cells to the original design gives +4.36 [0.06, 8.67] with 406 and 322 retained. The point estimates survive, with less precision and different populations. Finer brightness and index bins give +3.63 [0.28, 6.99]. Replacing F by the first low-band flux throughout the matching variables and index gives +3.45 [0.77, 6.13], and using the second gives +3.09 [0.21, 5.96]. The parent sample still uses the original F selection.
* **Subgroups.** At F ≥ 40 mJy, compact incidence differs by +5.72 [0.81, 10.63] pp, versus +1.19 [−1.21, 3.58] below. The radio-only result north of −40° is +4.34 [0.14, 8.53] and south +3.37 [−2.48, 9.22]. Each individual S or M code comparison admits zero. These diagnostics are correlated. Thresholds and labels depend on measured, potentially correlated quantities.

## How much of the microwave contrast is accounted for?

For each [Z101 survey support](racs_mid_replication.md), keep every flat radio object. With a fixed set of weights, partition the central 40″ event by membership in AT20G. Count instrument-specific matches for [ACT](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) subtraction-mask centers and [SPT-SZ](https://arxiv.org/abs/2003.03431) synchrotron sources. Entries are additive differences in percentage points. The documented compact column lies within the column for AT20G.

| Survey | Raw microwave matches among AT20G | Central difference | With AT20G | Documented compact | Without AT20G |
|---|---:|---:|---:|---:|---:|
| ACT north | 141 / 146 | +20.62 | +3.37 | +2.93 | **+17.25 [7.57, 26.93]** |
| ACT south | 138 / 138 | +19.29 | +3.94 | +3.32 | **+15.35 [4.85, 25.84]** |
| SPT | 111 / 112 | +17.00 | +4.38 | +3.75 | **+12.62 [1.30, 23.94]** |

The no-AT20G contributions after subtracting the same object's 24′ displaced control are +17.40, +15.42 and +12.57 pp. This decomposition measures the contribution of each event type in the original denominator. A separate comparison confined to objects missing from AT20G would condition on another outcome and change the weights. The portions with AT20G in each individual footprint have intervals spanning zero. The southern instruments share most of their events. A larger contribution from sources absent from AT20G is plausible because that catalog is shallow, incomplete and many years earlier than ASKAP. It leaves their small-scale emission undetermined.

No causal effect of physical extension, or measurement of an individual jet, follows from these associations. The change in source shape between beams may reflect a source, instrumental response or flux fitting. Miscalibration in the two frequencies could move sources within or across spectral groups. The next test uses position differences from disjoint pairs of surveys to look for a geometrical signature.

## Reproduction

Use the [AT20G inputs](../research/at20_inputs.md), [Z101 inputs](racs_mid_replication.md#reproduction) and [storage safeguards](../research/storage.md). The analysis reconstructs the matches from local catalogs each time.

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 176 -- bash scripts/reproduce.sh at20_inputs racs_at20_sample racs_at20 racs_at20_figures
```

[Association and outcomes](../src/actx/racs_at20_sample.py) · [Estimator](../src/actx/racs_at20.py) · [Bound tests](../tests/test_racs_at20_sample.py) · [Weight and partition tests](../tests/test_racs_at20.py) · [Plot](../src/actx/racs_at20_figures.py)
