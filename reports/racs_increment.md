# When does a second 887.5 MHz observation help predict ACT masks?

14 December 2026 · Z87–88 · [Initial plan](../research/racs_increment_plan.md) 88453c4 · [Follow-up on identical objects](../research/racs_ablation_plan.md) b85ff82 · [Method and reproduction](../research/racs_increment.md)

**The value of a second radio epoch depends on which older measurements are available.** In the southern sample with an earlier 843 MHz measurement, knowing the size of the ASKAP change reduced held-out ACT log loss by 5.1%. With 1400 MHz information in the north the point improvement was 4.0%, but the spatial interval includes zero. The two-region replication criterion failed.

Frequency coverage and geography differ between those samples. Holding the 2,826 common objects fixed, the estimated incremental gain fell from 19.90 to 3.74 thousandths of a nat per source when we added 1400 MHz and the associated spectral terms to the 843 MHz model. The paired reduction was **16.17 [6.67, 25.66]** in those units. This comparison was designed after the first result. It suggests substantial overlap in predictive information between low-frequency variability proxies and spectral shape.

![Spatial intervals for ACT and SPT log scores, source contributions and paired frequency comparison on the same ACT sky](../figures/racs_increment.png)

All scores use predictions from sky excluded during model fitting. Larger gains are favorable in a–c. In d, smaller losses are favorable. Panels c and d always use the same positions. The labels 843 and 1400 denote older fluxes in MHz. The labels do not change the two ASKAP epochs at 887.5 MHz. [PDF](../figures/racs_increment.pdf)

## Prediction target

The [previous association](racs_epochs.md) concerns a geometric label. An ACT event here is a [translated source-mask center](astrometry.md) within 40″. The SPT comparison instead uses a [cataloged synchrotron-source position](racs_spt.md) in earlier 2008–11 observations. Of 10,090 eligible ACT pairs in the original sample, we retain 9,939 after matching the corresponding [older surveys](../research/radio_inputs.md). Among the 40 lost in the south there are eight events, and among 111 lost in the north there are ten. The analysis is conditional on successful identification, with no correction for missing counterparts.

All models know the geometric mean brightness, angular structure and noise proxies. They also have a signed term proportional to the local log ratio of the two radio fluxes. The larger model can use **its absolute value too**, so the fitted slope can change at zero. This changes the flexibility of a specified model. The absolute value is a deterministic function of the signed measurement. See also the separate comparison with single observations below.

| Withheld sky and older flux | Rows | Events | Signed loss | With size | Gain × 1,000 | Brier improvement × 1,000 |
|---|---:|---:|---:|---:|---:|---:|
| ACT south, 843 | 5,449 | 604 | 0.30276 | 0.28730 | 15.46 [5.94, 24.98] | 3.69 [0.46, 6.93] |
| ACT north, 1400 | 4,490 | 404 | 0.23314 | 0.22391 | 9.23 [−2.81, 21.27] | 1.38 [−1.54, 4.29] |
| ACT overlap, both | 2,826 | 260 | 0.22337 | 0.21963 | 3.74 [−2.13, 9.60] | 0.63 [−1.48, 2.75] |
| SPT south, 843 | 4,465 | 354 | 0.23640 | 0.22351 | 12.89 [0.65, 25.13] | 2.54 [−1.65, 6.74] |

The first two log gains are the planned tests. The overlap is part of the north. ACT and SPT share many sources. The SPT gain is sensitive to the metric and comparison. Its interval crosses zero for Brier improvement and also for log gain when both signed and absolute change enter together. None of these supplementary results add independent sky.

We refit in five folds after each whole-region deletion. Intervals enclose the approximate 97.5% Student intervals across seven regional grids. In the north every single deletion leaves a positive estimate. With 6° regions the log gain interval is [1.88, 16.58] in thousandths, but eight 24° regions at zero offset give [−2.81, 21.27]. Shifting that grid by 12° gives [2.80, 15.66]. Reporting the full envelope avoids choosing a favorable spatial uncertainty. These intervals cannot account for the whole history of exploratory work on this sky.

[Selection and unmatched cases](../results/racs_increment_flow.csv) · [Gains](../results/racs_increment_main.csv) · [All spatial grids](../results/racs_increment_grid.csv) · [Calibration](../results/racs_increment_calibration.csv)

## What supplies the gain?

On the identical 2,826 positions in −40° to −30° declination, hold the noise, structural and positional measurements fixed. Vary only the older flux information available to each pair of models.

| Older flux information | Signed loss | With size | Gain × 1,000 |
|---|---:|---:|---:|
| Neither | 0.30196 | 0.27059 | 31.37 [13.62, 49.12] |
| SUMSS 843 MHz | 0.28328 | 0.26337 | 19.90 [5.89, 33.92] |
| NVSS 1400 MHz | 0.23340 | 0.22621 | 7.18 [−1.81, 16.18] |
| Both | 0.22337 | 0.21963 | 3.74 [−2.13, 9.60] |

Adding NVSS and spectral combinations to SUMSS reduced the incremental gain by 81% at the point estimate. Adding SUMSS and spectral combinations to NVSS gave a smaller reduction of 3.45 [−1.72, 8.62] thousandths of a nat. The two-archive model can use a spectral index made entirely from the older surveys as well as ratios involving ASKAP. It also has more terms. At the older spectral-index split of −0.5, the estimated reduction from adding NVSS and combinations is 8.79 [3.07, 14.50] in 2,096 steeper objects and 37.36 [10.34, 64.38] in the 730 flatter ones. Subgroup results are exploratory, with the models trained across both groups.

The older observations are separated in time from ASKAP and from each other. Changing frequency also changes the survey, resolution, observing date, and the effects of [flux calibration](racs_compare.md). These data do not establish that a specific fraction of the association has a spectral origin.

[Paired differences](../results/racs_increment_ablation_main.csv) · [Losses](../results/racs_increment_ablation_risk.csv) · [Regional deletion values](../results/racs_increment_ablation_delete.csv)

## Single observations and extreme changes

In the south, relative to an earlier-only integrated flux, averaging the two epochs changes log score by 1.10 [−4.67, 6.87] thousandths of a nat. Using the average and both change terms improves it by 16.30 [3.15, 29.45]. Starting from the later flux gives −1.52 [−7.72, 4.69] for averaging and 13.69 [5.64, 21.73] for the full model. Relative to an early predictor also omitting the later metadata, the full gain is 16.61 [3.36, 29.85]. The corresponding northern gain is 9.69 [−5.04, 24.42]. These comparisons keep the sample selected on all observations. They do not establish a performance forecast for sources missing an epoch.

- In the south the 214 largest changes, $|D|\ge0.20$, contribute 22.59 out of a total 84.24 nats gained. The 1,482 intermediate changes contribute 45.95. Restricting evaluation to the remaining 5,235 objects below 0.20 gives a gain of 11.78 [4.89, 18.66] thousandths of a nat per source. Models still train on the full eligible change range.
- In the north the corresponding 171 most extreme sources contribute 19.11 out of 41.45 nats. Below 0.20 the gain is 5.17 [−0.53, 10.88]. Both signs contribute positive totals in each sample.
- The signed linear term alone gives almost no improvement. Allowing the baseline to include squared change leaves point gains of 8.91 and 3.20 thousandths in the south and north for the absolute value. Predicting each half of the sky from the other gives 15.62 and 7.01. These supplementary checks use the 6° deletion grid only.

A large change can identify strongly selected objects even when its additional predictive value is small for a particular baseline. The analysis still allows common calibration errors, beam-dependent differences and source-dependent flux scatter. No individual classification of intrinsic variability follows from these scores.

[Source contributions](../results/racs_increment_section.csv) · [Implementation](../src/actx/racs_increment.py) · [Removing survey information](../src/actx/racs_ablation.py)
