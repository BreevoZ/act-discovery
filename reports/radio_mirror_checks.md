# What sets the uncertainty in the radio count difference?

14 December 2026 · [Z79b checks](../research/radio_mirror_checks_plan.md) after [the main fit](radio_mirror.md) · All results on this page are exploratory

At the two thresholds there are 25,022 entries across both catalogs. Many are observations of the same radio sources. Treating surveys as independent gives an error about three times the regional estimate. **Grouping nearby entries reproduces most of the covariance seen in the sky refits.** The statistical gain relies on the surveys being observed over common sky.

## Common structure

For each observed component its first-order contribution to its catalog's slope estimate is

$$h_i = \frac{Q_i [1-\tanh(\hat\beta Q_i)]}{\sum_j Q_j^2[1-\tanh^2(\hat\beta Q_j)]}.$$

In each angular group sum these contributions separately for the two surveys. Sum the outer products of those two-dimensional vectors to estimate the covariance. The error of the difference is the root sum of squares of the within-group differences. Link all components transitively within each test radius, including neighbors within each survey. This grouping is an error model. It imposes no matched-source cut.

|Link|Groups|Both present|Correlation|SE of difference|
|---|---:|---:|---:|---:|
|Independent entries|25,022|0|0|0.03346|
|5″|14,759|10,259|0.818|0.01426|
|15″|13,881|11,130|0.893|0.01093|
|30″|13,671|11,292|0.907|0.01023|
|60″|13,439|11,276|0.911|0.01014|
|180″|12,717|10,822|0.912|0.01062|

With the same spatial blocks as the main 7.5° fit and a groups/(groups−1) variance correction, the error is 0.01130 against 0.01134 from complete refits. Across 16 widths and offsets at 3.75°–60° the two errors track closely. At 60° only six occupied regions remain. One block in the shifted 45° grid contributes 59% of the squared contrast. Agreement between methods cannot rule out coherent effects larger than the blocks.

For a separate score check, restrict both catalogs to one fitted β (−0.04342). Compute the two influences at that value and give the entire within-block difference one independent random sign. Compare the absolute total with the sign distribution. Enumerate all possibilities for at most 16 blocks, otherwise use 65,536 draws with fixed seeds and a plus-one correction. At 7.5° the two-sided fraction is 0.00304. It spans 0.00018–0.00378 across the 3.75°–22.5° grids and reaches 0.03125 with six blocks. Symmetry and independence of the block scores are assumptions beyond equality of mean slopes. No new confirmatory probability follows.

## Thresholds and astrometry

Use cuts $(40,30)2^{j/4}$ with $j=-2,\ldots,6$ in mJy/beam and mJy respectively. At every threshold compute both log-density slopes, count-law derivatives and implied log-flux shifts. Delete the same sky regions across all thresholds to estimate their covariance.

|SUMSS minus NVSS|Mean across log cuts|Trend per doubling|
|---|---:|---:|
|Log-density slope|−0.04546 ± 0.00924|−0.01439 ± 0.00798|
|Implied log-flux shift|−0.04454 ± 0.00917|−0.00654 ± 0.00748|

These coefficients are per deg² of Q. The error of the mean count difference never exceeds 0.0095 across the seven main partitions. The trend with brightness is uncertain, particularly after adjusting for the changing steepness of the count law. The cuts are nested and highly correlated. No factor of three for nine cuts was applied to the errors.

At the main cut, 18 SUMSS and 25 NVSS entries lie exactly on their thresholds. Including or excluding them independently in each survey changes the contrast only across −0.03769 to −0.03586. An artificial shift west by $a Q$ arcsec, for $a=\pm0.4$ and $\pm4$ arcsec per deg², changes the SUMSS slope by less than 0.000008 with membership held fixed and 0.000281 with the geography cuts updated. Two entries change membership. A smooth positional remapping of the size inferred [from the matched positions](radio_parity.md) is far too small to reproduce the effect in this test. Changes in completeness, source splitting, or fitting response could affect both positions and selection.

## Verification

[Direct score checks and injections](../tests/test_radio_mirror.py) cover exact reflected pairs, analytic conditional odds, an injected gain in a simulated population with power-law counts and varying even response, and joint regional deletions. [Additional tests](../tests/test_radio_mirror_checks.py) check the influence derivative by finite differences, covariance cancellation, wrapping, component chaining, exact sign fractions and threshold support. The fitted likelihood was also optimized independently for every base selection.

With [host protection](../research/storage.md) and the [two public catalogs](../research/radio_inputs.md) in place, the three local stages are sufficient.

~~~bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh radio_mirror radio_mirror_checks radio_mirror_figures
~~~

Through b9e757a the three-stage replay reproduced 16 hashes and 1,311 tests passed. [Covariance](../src/actx/radio_mirror_covariance.py) · [Threshold and shift code](../src/actx/radio_mirror_checks.py) · [Figure](../src/actx/radio_mirror_figures.py) · [Angular groups](../results/radio_mirror_check_chain.csv) · [Sky blocks](../results/radio_mirror_check_block.csv) · [Restricted scores](../results/radio_mirror_check_score.csv) · [Curve](../results/radio_mirror_check_curve.csv) · [Covariance matrices](../results/radio_mirror_check_cov.csv) · [Trends](../results/radio_mirror_check_trend.csv) · [Ties](../results/radio_mirror_check_ties.csv) · [Position shifts](../results/radio_mirror_check_displace.csv)
