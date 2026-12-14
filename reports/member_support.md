# A change of fitted radius reverses the effect of thinning

**Z35b · 14 December 2026 · Exploratory follow-up.** Removing half the galaxies can make a fitted pair prediction either rise or fall, **even with the same input sky and with both fits exact at full sampling**. A controlled example uses the measured positions of DESI DR1 luminous red galaxies and the actual ACT geometry. The same reversal appears on the microwave maps. This is a property of a prediction and its selection response.

[Main thinning experiment](member_thinning.md) · [Derivations](member_thinning_method.md) · [Follow-up plan](../research/member_support_plan.md)

## One fixed sky, two answers

Place a disk with brightness $10^{-7}$ in y and radius 1.6′ at every observed galaxy. Sum overlapping emission. There is no pair component. The full input measurement on this sky is 3.266 in units of $10^{-9}$ in y per expected anchor. Fit one brightness per annulus in each of four redshift bins. Both a model ending at 3.7′ and one ending at 60′ include this exact profile. At full sampling both recover the input to numerical precision.

Now randomly retain half the real galaxies in both roles of the pair estimator and in the template catalog. Scale each appearance by two. The expected **observed** statistic is unchanged. The [prediction at the optimum of the average training loss](../results/thin_scan_tracks.csv) rises to 3.374 with a 3.7′ fit, and falls to 3.140 with a 60′ fit. If the discrepancy between observed and predicted were read as a new component, the same sky would give opposite conclusions. This is a particularly simple counterexample because no emission lies outside the range of radii that either model can fit around each source.

| Input | 3.7′ prediction change | 60′ prediction change | Long minus short |
|---|---:|---:|---:|
| Ordinary y | +0.234 ± 0.036 | −0.152 ± 0.042 | −0.386 ± 0.032 |
| One CIB constraint | +0.237 ± 0.039 | −0.150 ± 0.042 | −0.386 ± 0.033 |
| Identical 1.6′ disks | +0.108 ± 0.023 | −0.125 ± 0.024 | −0.234 ± 0.007 |

Changes are predictions at half retention minus full retention. All uncertainties are geographic standard errors in the same units. The sign of the **residual** change is opposite. The signed angular and radial windows of the pair statistic and all input sky pixels are left alone. The two real y maps contain shared data.

![Prediction changes on the real sky and one fixed synthetic sky](../figures/thin_support.png)

*The plotted 95% geographic bands account for selection across both y products and all 11 supports on the left. On the right they account for all 11 supports on the fixed compact sky. The first 0.8′ fit on the right lacks the full input profile and is omitted. The comparison between short and full fits motivated the scan. These intervals cover the specified scans under the area approximation, without correcting for earlier research choices.*

## Why it happens

Fitting many overlapping profiles is a coupled regression. If some objects are missing from the templates, the retained objects can partially predict light from the missing ones. Increasing the fitted radius changes the coefficients on the inner rings too. Meanwhile, a change in the optical sample changes which modeled galaxies can appear twice in the prediction. The [two effects](member_thinning.md) are correlated.

* For ordinary y, the [change in long minus short prediction](../results/thin_scan_outer.csv) splits into **+0.005** from the direct projection of newly available outer rings and **−0.391** from the change in the inner slopes. The sum is −0.386.
* On the compact disk sky these two contributions are +0.011 and −0.244. The long fit can learn an imperfect representation of neighboring light at radii with zero intrinsic brightness from a single disk. At full sampling both pieces vanish.
* A model that stops at a different radius can still change sign again. Ordinary y gives −0.145 ± 0.026 at 1.6′, +0.247 ± 0.046 at 5.5′, +0.035 ± 0.042 at 8′ and −0.167 ± 0.042 at 18′. This describes the shape of the response over a set of related fits. It cannot locate a physical transition radius in the gas.

The [simultaneous intervals](../results/thin_scan_simultaneous.csv) give [0.141, 0.328] at 3.7′ and [−0.259, −0.044] at 60′ for ordinary y. Both exclude zero with Bonferroni as well. The [paired contrast](../results/thin_scan_paired.csv) is stable over nine geographic partitions. Deleting one of the 216 native areas at a time and refitting the models gives long-minus-short contrasts between −0.391 and −0.375. The [bootstrap interval](../results/thin_scan_refits.csv) from 1,499 full retrainings is [−0.451, −0.323]. Across seven partly overlapping [selections](../results/thin_scan_cases.csv) including high and low redshift, strict coverage and cluster masking, ordinary-y point estimates of the change are positive at 3.7′ and negative at 60′. Several of the separate long-support effects have large errors.

## Which signs are possible for a monotone sky?

Take any nonnegative, nonincreasing profile on the ring grid that ends within the fitted support. It can be written as a nonnegative sum of disks. For a fixed catalog and model the residual at the optimum is linear in the input sky. Its sign on these generators therefore determines its possible signs over the full family. We tested equal-brightness disks in all redshift bins and disks in a single bin at a time.

On the **specific measured positions**, the half-retention residual is positive on every nonzero generator through 1.6′ when fitting to 1.6′. At 3.7′ and 5.5′, all generators through the corresponding fitting radius give a negative residual. For the longer-support models from 8′ onward both signs are possible. The [computed ranges](../results/thin_scan_bounds.csv) include profiles restricted to positive input response. The geometric statement is exact at these positions within numerical precision. Individual generators can be noisy in a repeated-sky interpretation. Of the 20 tested generators through 3.7′, seven have 95% bands excluding zero in the wider family of 330 tests. At 5.5′ this count is 12 of 25.

![Responses to monotone profiles at different fitting radii](../figures/thin_profiles.png)

*Left, residuals for disks with the same $10^{-7}$ central brightness in every redshift bin. Dots indicate simultaneous 95% intervals excluding zero. The blank triangle excludes profiles reaching beyond the fitted support. Right, extrema among normalized mixtures with positive input response and a signal floor. The common-profile family fixes brightness in each bin. The other family fixes brightness summed over bins. See [normalizations and thresholds](member_thinning_method.md). Lines connect discrete calculations.*

In the 60′ fit, the [common-profile range](../results/thin_scan_examples.csv) at input signal of at least $10^{-9}$ is approximately −90% to +4% of the signal. The negative extreme mixes a 26′ disk with a 1.55% brightness contribution from a 12′ disk and lands at the minimum allowed signal. The largest positive fraction also uses this threshold. Broad disks can have **negative** measured signals under the compensated filter even at positive surface brightness. Consequently the negative fractional bound diverges if the floor is removed and the input signal is allowed to approach zero from above. For redshift-dependent profiles both directions can diverge. The five simple injections in the main analysis therefore give limited guidance on the range of possible biases.

These examples keep observed positions, catalog weights, aperture geometry, beam-smoothed brightness laws and eligibility conventions fixed. They show a mechanism for an apparent residual. They cannot determine the profile of a real unobserved population or the origin of the full ACT excess.
