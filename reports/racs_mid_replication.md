# A larger absolute resolution contrast for flat spectra in two southern surveys

14 December 2026 · Z101 · [Protocol](../research/racs_mid_plan.md) 5c31f44 · [Catalog acquisition and recovery](../research/racs_mid_inputs.md)

**The larger absolute match contrast for flat spectra reappears in a different sky region with a new radio catalog.** Its size is +16.80 [5.59, 28.01] percentage points in ACT and +15.29 [4.82, 25.76] in SPT-SZ. Both intervals pass the stated criterion. The two instruments sample many of the same sources. There are major limitations to the interpretation. Flat spectra have a higher baseline probability of detection, the flag is an imperfect size measure, and further matching within sky regions reduces both estimates and leaves their signs uncertain.

![Absolute differences in ACT centers and SPT synchrotron matches, southern checks and the northern color change](../figures/racs_mid_replication.png)

[Vector figure](../figures/racs_mid_replication.pdf) · [Estimates](../results/racs_mid_replication_main.csv) · [Grid fits](../results/racs_mid_replication_grid.csv) · [Deletions](../results/racs_mid_replication_delete.csv)

## What was held fixed?

After [Z99c](racs_resolution_cells.md) in −40° to −25° declination, we specified the test before obtaining any individual [RACS-mid](https://doi.org/10.25919/p524-xb81) records. Use [Duchesne et al.](https://arxiv.org/abs/2311.12369) at 1367.5 MHz with a 25″ beam. This matches the nominal [first ASKAP beam](https://arxiv.org/abs/2109.00956) at 887.5 MHz. The radio code and resolution flag still come from the finer [second ASKAP survey](https://doi.org/10.1017/pasa.2026.10225) at 887.5 MHz. The two low-band fluxes give geometric mean F. The spectral index is now Aₘ = ln(M/F) / ln(1367.5/887.5), with M the integrated RACS-mid flux density. Flat means Aₘ ≥ −0.5, including inverted. Resolution flag 1 means the low2 source fit exceeds a signal-to-noise dependent envelope.

Use the [two-epoch cuts](racs_epochs.md), both flags, both source codes, 20 ≤ F < 300 mJy, and successful local calibration separately by flag and code. Require a reciprocal nearest RACS-mid match at the low1 position within 10″, no other mid source within 90″ and mid flag 0 or 1. Include sources down to 8 mJy in the matching trees. No NVSS or SUMSS cut enters the main samples.

* ACT south uses −55° ≤ declination < −40° and the [Z85](racs_epochs.md) footprint. An event lies within 40″ of a translated geometric [subtraction-mask center](exclusion.md) in [ACT DR6.02](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html).
* [SPT-SZ](https://arxiv.org/abs/2003.03431) uses −55° ≤ declination < −41°, right ascension ≥305° or <100°, and [Z86](racs_spt.md) geometry. An event lies within 40″ of a published synchrotron source. This uses a different instrument and earlier observations, with no ACT coverage or event requirement. The rectangular inset cannot ensure uniform sensitivity.
* Each event indicator is reduced by the mean at eligible 24′ reference positions. Within each spectrum group compare the excess rate for flag 1 with that for flag 0 using [Z99c weights](racs_resolution_cells.md#direct-cell-comparison). Form cells in source code, steps of 0.2 in ln(F/20 mJy) and steps of 0.10 in Aₘ from −0.5. Shared cells have weight proportional to n₀ n₁ / (n₀ + n₁). Subtract the steep contrast from the flat contrast.

## What changed?

| Survey | Index | Eligible flags 0 / 1 | Shared cells | Retained 0 / 1 | Weighted rates 0 / 1 | Difference, pp |
|---|---|---:|---:|---:|---:|---:|
| ACT south | Steep | 4,172 / 2,909 | 219 | 4,090 / 2,885 | 3.55% / 6.11% | +2.56 [0.79, 4.33] |
| ACT south | Flat | 1,289 / 295 | 108 | 783 / 273 | 34.41% / 53.77% | +19.36 [9.17, 29.55] |
| SPT | Steep | 3,421 / 2,339 | 208 | 3,343 / 2,301 | 1.85% / 3.51% | +1.66 [−0.00006, 3.32] |
| SPT | Flat | 1,055 / 226 | 98 | 620 / 209 | 26.82% / 43.77% | +16.95 [6.20, 27.70] |

The two primary contrasts use 0.0125 per Student tail and take the outer limits across [seven right ascension grids](racs_survivor.md). Recompute all weights in each deletion on the same directions for both spectrum groups. The ranges of leave-one-region-out values are 14.04 to 19.39 pp and 12.38 to 17.50 pp. Some grids have just eight or seven regions. Intervals are approximate, conditional on the catalog processing and initial radio selection. They cover neither the full search across prior research nor arbitrary survey calibration errors. Other comparisons are diagnostic.

The smaller flat group carries little total comparison weight and loses many unresolved positions. For example the SPT flat analysis has effective counts 476 and 198. Mean indices there are −0.245 and −0.248. The mean first total to peak flux ratios still differ, at 1.035 and 1.056. These comparisons do not balance all source properties. See [support and residual imbalance](../results/racs_mid_replication_support.csv).

## Failure modes and controls

1. [Matching audit](../results/racs_mid_audit.csv). Starting with 24,011 two-epoch candidates, 23,907 pass. Independent spherical separations agree to 2 × 10⁻¹⁰ arcsec or better. Shifting right ascension by −1°, −0.5°, +0.5° or +1° and repeating the reciprocal selection produces 19, 10, 11 and 11 matches. These shifts diagnose accidental alignment. They cannot rule out physical blends or mistaken component assignments. [Attrition](../results/racs_mid_flow.csv) removes 37 ACT south and 31 SPT positions with zero central events in either removed set. The two samples overlap.
2. The contrasts at the 24′ controls are −0.063 [−0.674, +0.549] and +0.065 [−0.503, +0.632] pp. Using a 20″ match gives +14.08 and +16.05 pp. For SPT sources in the published dust category the difference is −0.42 [−2.23, +1.39] pp. Requiring dust probability below 0.1 gives +13.63 [5.59, 21.67] pp. The association appears much more clearly for synchrotron sources.
3. Changing F to the first-epoch ASKAP flux alone for brightness and color gives +12.98 [2.95, 23.02] pp for ACT and +13.35 [0.42, 26.29] for SPT. Requiring an unresolved RACS-mid source gives +19.11 and +17.55. Halving both bin widths gives +14.98 [1.18, 28.78] and +12.34 [−6.33, 31.02]. Dividing cells further by 36° in right ascension and 5° in declination gives +12.72 [−5.93, 31.37] and +9.46 [−17.89, 36.81]. Fine spatial structure remains a concern and support shrinks. The S-only subset also has wide intervals.
4. On the ACT northern sky the new main contrast is +18.62 [8.71, 28.53]. Restricting to 9,341 objects matched in both catalogs gives +18.76 using RACS-mid and +16.65 using NVSS, a paired difference of +2.10 [−8.26, +12.46] pp. The original NVSS values are recovered exactly on the 9,370-object Z99c sample. The older [SUMSS–NVSS](racs_resolution_cells.md) comparison simultaneously changed the lower band and epoch. The present result suggests the effect need not require the NVSS measurement.
5. **Most of the absolute gap can arise with common odds.** The [conditional analysis](racs_mid_odds.md) examines the scale dependence and the very large overlap of southern detections. The measurements do not establish a larger relative association for flat spectra or a physical increase in microwave emission caused by larger size.

## Reproduction

[Input details](../research/racs_mid_inputs.md) · [Matching](../src/actx/racs_mid_sample.py) · [Estimator](../src/actx/racs_mid_replication.py) · [Figure](../src/actx/racs_mid_figures.py). The earlier sky counts and primary NVSS estimates are checked during execution. With existing [Z85](racs_epochs.md), [SPT](racs_spt.md), [Z87](racs_increment.md), [mid-band](../research/racs_mid_inputs.md) inputs and the [Windows safeguards](../research/storage.md), run

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 160 -- bash scripts/reproduce.sh racs_mid racs_mid_sample racs_mid_replication racs_mid_figures
```
