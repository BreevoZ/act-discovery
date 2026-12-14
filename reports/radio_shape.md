# Does the radio-centered temperature have to turn around?

14 December 2026 · Z66b · [Exploratory protocol](../research/radio_shape_plan.md) at 3ee6106 after inspecting [Z66 profiles](radio_shell.md)

**At bright NVSS and SUMSS positions the mean temperature relative to local sky decreases, reaches a minimum away from the center, then increases.** This is a property of the selected radio components in the ACT DR6.02 thermal-SZ-deprojected product. The test does not require a model for a foreground spectrum or a known beam. At faint NVSS positions and displaced controls there is no comparable evidence for an interior minimum.

The inferential qualification is important. Intervals below assume sign symmetry of regional contributions about a common mean conditional on target counts. Assigning adjacent regions independent signs can seriously underestimate uncertainty if they share noise. The southern result is sensitive to the coarsest sky partitions.

## All radial pairs

Use [Z66](radio_shell.md) half-arcminute bins from 0 to 5.5′. Each measurement is the temperature at a radio component less the mean at usable 12′ offset positions. The 4–5.5′ reference cancels in every radial comparison. For a triple of increasing radial bins the depth is the smaller of the two endpoint temperatures minus the middle temperature, truncated at zero. Search all 165 ordered-by-radius triples in a profile. Use **all 55 pair contrasts per sample**, for 165 contrasts across three samples. Bounds for every triple follow from the same intervals.

|Sample|Largest depth, μK|Simultaneous 95% bounds, μK|Least adjustment to be monotone, μK|Lower bound on adjustment|
|---|---:|---:|---:|---:|
|NVSS <5 mJy|0.123|[0, 0.315]|0.062|0|
|NVSS ≥50 mJy|1.796|[0.907, 2.719]|0.898|0.453|
|SUMSS ≥50 mJy|1.610|[0.532, 2.824]|0.805|0.266|

An example using the same triple for both bright classes is the difference from bin 1 (0.5–1′) to each of bins 0 (0–0.5′) and 5 (2.5–3′). The inner and outer bins exceed bin 1 by **1.439 [0.907, 1.964]** and **1.846 [1.021, 2.680]** μK in NVSS. For SUMSS they exceed it by **1.181 [0.532, 1.841]** and **1.835 [0.792, 2.908]**. The deepest sample bin (1–1.5′) and a triple giving the best lower bound need not coincide. Its radius is uncertain. [All comparisons](../results/radio_shape_pairs.csv).

![Simultaneous pair differences, deepest minimum, geographic checks and simulated false alerts](../figures/radio_shape.png)

Panel a uses bins 0, 1 and 5. Panel b shows intervals for the maximum over triples, with a separate family in each sensitivity analysis. Restricted means no same-survey neighbor within 3′, no ACT center within 10′ and flux below 500 mJy. Panel d shows a marginal limit of 5/3 percent for any false comparison within one sample under the complete null. [Figure PDF](../figures/radio_shape.pdf).

## Robustness and scope

* The [lower bounds](../results/radio_shape_main.csv) on depth are 1.114 and 0.531 μK for the original bright NVSS and SUMSS targets alone, 0 for each set of displaced controls, and 0.614 and 0.324 in the restricted samples. Allowing for a search over four products (660 pairs) gives temperature lower bounds of 0.859 and 0.473 on the main samples. This last step only changes the error budget. No independent confirmation is claimed. A new random seed changes the main lower limits by less than 0.002.
* For bright NVSS, merging 6° cells into six grids of width 12–24° gives positive lower limits of 0.624 to 0.873 μK. For bright SUMSS both 12° and 18° grids per width give positive lower bounds. At 24° both give **zero**, with only 13 and 10 occupied regions. With ten regions the sign test cannot resolve the adjusted tail at all. These checks probe the same sky and differ in discretization and power.
* The procedure bounds departures from any monotone mean of these bins in either direction. It does not constrain an arbitrary individual source profile, locate a true physical ring or separate sky emission from a scale-dependent map response. Both catalogs enter one ACT plus Planck map pipeline. The empirical finding motivates measuring source templates on the specific map and selection under study.

## Interval calculation

Write t for block totals of a radial difference and n for the corresponding counts. For a candidate mean θ use the signed sum of residuals t − nθ. A random sign pattern gives a statistic at least as large as observed exactly if the sum of residuals over the flipped subset is nonpositive. The threshold in θ is the ratio of subset totals to subset counts. For the other tail reverse the inequality. The empty subset always ties. This yields simultaneous intervals using order statistics, including ties and avoiding a fixed-error approximation to a maximum. The method draws on [testing under symmetry](https://doi.org/10.3982/ECTA13081) and [random permutation inference](https://arxiv.org/abs/1411.7565).

Use every sign pattern if there are at most 524,288. Otherwise include the observed sign pattern plus 524,287 independent random patterns. With M patterns, e empty subsets and P contrasts, the lower endpoint is the (floor(0.025 M/P) + 1 − e)-th smallest nonempty ratio and the upper uses the same descending rank. Nonpositive ranks give unbounded intervals. The six-degree primary rank is 79. The union bound needs no independence between radial contrasts. The [block data](../results/radio_shape_block.csv), [interval implementation](../src/actx/profile_inversion.py) and [sky analysis](../src/actx/radio_shape.py) preserve the estimator and dependence within regions.

The smallest uniform adjustment that can produce a nondecreasing sequence equals half the largest observed drop. Necessity follows from sharing the discrepancy between two bins. For sufficiency subtract this amount from all bins and take the running maximum. The reverse construction applies to a nonincreasing sequence. Take the better of these two uniform errors. See [Stout on uniform isotonic regression](https://arxiv.org/abs/1507.02226). Substituting simultaneous lower and upper limits for individual increases and decreases gives valid bounds on this minimum adjustment and on the largest trough. A triple is a stronger description than an unspecified change of direction when the feature sought is specifically a depression.

## Recovery tests and failure modes

The [tests](../tests/test_radio_shape.py) compare the interval to exhaustive signs at hundreds of candidate means, including endpoints, and the distance to two independent linear programs. Enumeration caught an off-by-one error in the accepted rank and a gap in compacting nonempty subsets before any sky output. Both were corrected and regression-tested.

[Calibration code](../src/actx/radio_shape_calibration.py) and [rates including Wilson intervals](../results/radio_shape_calibration.csv) address three different questions.

1. Fix centered profiles of the 15 most populated regions of each sample. On the full 32,768-member sign orbit, at least one pair falsely excluded zero in 0.65–0.88% of cases per sample. There was one false interior trough in the bright NVSS orbit and none in the other two.
2. Use the empirical covariance of within-profile differences divided by the square root of block count. Simulate a flat mean with 512 independent skies per sample and model and use 16,383 random signs plus the observation for each. Independent normal innovations gave 1 to 4 false pair families out of 512. With independent, centered lognormal innovations the figure was 9 to 26. This deliberate skew violates the sign assumption.
3. Share a Gaussian fluctuation within each 18° parent region. With 15% common variance, **15–17%** of simulations in each sample had at least one false pair, with at most one false trough per 512 skies. With 40%, **44–55%** had a false pair and 6–13 of 512 had a false trough. Failure to cover even one pair can invalidate a simultaneous quantitative bound before the qualitative conclusion changes. These are injected dependencies. Their strength in the data is unknown.

## Reproduction

Start with [Z65 products](radio_direct.md), including the clearance comparisons. Use [both Windows readers and the local Conda environment](../research/storage.md). No second cutout or raw map copy is required.

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 160 -- bash scripts/reproduce.sh radio_shell_data radio_shell radio_shell_audit radio_shell_figures radio_shape radio_shape_calibration radio_shape_figures
python -I -S -B scripts/guarded.py --reserve-mib 96 -- bash scripts/reproduce.sh radio_shell_rebuild
```
