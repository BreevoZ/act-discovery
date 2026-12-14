# More scatter between radio epochs for microwave-selected sources in the same fields

14 December 2026 · Z89 · [Plan](../research/racs_dispersion_plan.md) edd36ee · [Earlier association](racs_epochs.md) · [Forecasts and spectral information](racs_increment.md)

**The excess between two ASKAP observations survives a comparison that cancels any shared flux multiplier in each field at fixed sample membership.** In the southern ACT sample the mean absolute separation of log ratios is 0.1102 for an ACT event paired with another radio source, compared with 0.0608 between the other radio sources. In the north these means are 0.1143 and 0.0642. The differences are **0.0494 [0.0302, 0.0686]** and **0.0501 [0.0269, 0.0732]** in natural log units. Earlier SPT observations yield a similar excess. A single Gaussian noise model fails to reproduce the frequency of large separations among the controls.

![Within-field separations for ACT and SPT, restricted samples, measurement simulations, and missed control tails](../figures/racs_dispersion.png)

In panels a and b, intervals span both field and spatial deletions. In c, lines span the 1st to 99th simulation percentiles. Open symbols at right show the observations. In d, open bars and segments use simulated means and the same percentiles after fitting the two mean distances. [PDF](../figures/racs_dispersion.pdf)

## A direct comparison within the same two observations

The [second RACS release paper](https://arxiv.org/abs/2606.16182) discusses brightness-scale differences between individual ASKAP observations. Write $L_i=\ln(F_{2i}/F_{1i})$ for the integrated 887.5 MHz fluxes of radio source i. A common early and late gain in a pair of fields adds the same constant to every L. Thus a difference $L_i-L_j$ between sources in these same two fields is invariant. This works even if the offsets are large or correlated with the mask. Membership, position, fitted structure and flux bins are held fixed. An error that changes these, or varies across a field, can still matter.

An event E means a radio source within 40″ of an [ACT mask center](astrometry.md) or, in the separate SPT analysis, a [synchrotron catalog entry](racs_spt.md). A control C is **another eligible radio source** outside the match radius. Use the [two-epoch sample](racs_epochs.md) at 20–300 mJy, including objects without any older radio counterpart. Use the same ASKAP tile at the first epoch and the same field identifier at the second. Within each such pair require the same low2 source code and geometric-mean flux bin. Boundaries in mJy are 20, 25, 30, 35, 40, 55, 80, 120, 180 and 300.

In a cell with at least one event and two controls, compute mean absolute log-ratio differences across all E–C pairs, then subtract the same mean across all distinct C–C pairs. Give each cell weight proportional to its event count. No local flux recalibration, choice of an individual partner or division by estimated errors enters this statistic. A mean shift or a change in dispersion can both raise the contrast.

| Sample | Events used / eligible | Controls used | Cells | Later fields | E–C pairs | C–C pairs | Excess and spatial interval |
|---|---:|---:|---:|---:|---:|---:|---:|
| ACT south | 501 / 612 | 2,334 | 347 | 63 | 3,530 | 9,463 | 0.0494 [0.0302, 0.0686] |
| ACT north | 348 / 414 | 1,459 | 256 | 64 | 2,013 | 5,134 | 0.0501 [0.0269, 0.0732] |
| SPT | 297 / 359 | 1,565 | 232 | 49 | 2,072 | 6,375 | 0.0623 [0.0361, 0.0886] |

Pairs share objects. Use field and regional deletions for uncertainty. For each sample, no absolute contrast from 9,999 shuffles within cells reaches the observation, giving a plus-one Monte Carlo value of 0.0001 under label exchangeability. The shuffles condition on the cell counts. Unmeasured structural differences could break exchangeability. ACT and SPT also share many events. [Counts](../results/racs_dispersion_balance.csv) · [Estimates](../results/racs_dispersion_main.csv) · [Permutations](../results/racs_dispersion_shuffle.csv)

## Can a shift or a few unusual objects explain it?

- The signed E minus C mean is +0.0001 [−0.0191, 0.0192] in the south and +0.0099 [−0.0114, 0.0311] in the north.
- In cells with at least two events as well as two controls, compare **within-class** absolute differences E–E minus C–C. A constant shift specific to either class within each cell now cancels too. The excess is 0.0941 [0.0418, 0.1464] for 265 events in the south and 0.0715 [0.0262, 0.1168] for 161 in the north. The corresponding differences in within-class sample variances are 0.0186 and 0.0121. This restricted sample has more events per cell by design. A separate energy-distance contrast, twice E–C less E–E and C–C, has spatial intervals spanning zero.
- Limit every distance to 0.10 and the E–C excess over C–C is still 0.0181 [0.0111, 0.0251] and 0.0185 [0.0136, 0.0235]. Peak fluxes in place of integrated fluxes give 0.0522 and 0.0511. The corresponding contrast for the change in log integrated-to-peak ratio is +0.0008 and −0.0005, both compatible with zero. Shape proxies from the two measurements share fit errors.
- Splitting brightness bins geometrically in half gives 0.0516 and 0.0543. Requiring both observed fluxes ≥25 mJy, geometric mean ≥40 mJy and isolation >150″ gives 0.0455 and 0.0475. In the inner 2.5° of both fields we get 0.0490 and 0.0573. [All variants](../results/racs_dispersion_main.csv)

## A measurement model and its failure

For independent, centered Gaussian errors in L, an absolute pair difference has expectation $\sqrt{2/\pi}\sqrt{s_i^2+s_j^2}$. The base variance for each source is $[(2\,\mathrm{rms}_1)^2+e_{2,\mathrm{fit}}^2]/F^2$. Here F is the geometric mean. Twice the early image noise is an approximate integrated error chosen for this stress test. The [first input](../research/racs_inputs.md) lacks an individual fit error. Use the [second input's](../research/racs_second.md) PyBDSF integrated uncertainty. Taking the reported field-scale error as independent for every object can greatly overstate C–C separation.

Fit a common independent log scatter in quadrature to the C–C mean, then a further term for E alone to the E–C mean. Refit both quantities in each deletion. A single Gaussian width compresses the observations to two numbers.

| Sample | Common scale | Additional scale for E | Observed C–C above 0.20 | Predicted C–C above 0.20 |
|---|---:|---:|---:|---:|
| ACT south | 0.049 | 0.114 [0.083, 0.145] | 4.95% | 1.11% |
| ACT north | 0.052 | 0.118 [0.082, 0.155] | 6.11% | 1.42% |
| SPT | 0.046 | 0.131 [0.094, 0.168] | 4.37% | 0.63% |

These additional scales are **Gaussian equivalents of two means**. The simulated percentages come from a conditional experiment at fixed F with both individual fluxes above 15 mJy. No simulation among 1,999 in each sample reaches the observed C–C tail. The control distribution is too heavy-tailed for the fitted model. In the north, the same fitted model predicts a tail excess of 14.9 percentage points versus 10.1 observed. A prediction error can therefore be substantial even when the fitted mean excess is accurate by construction.

The null simulations include shared independent field gains at each epoch with 0.07 log standard deviation, radial changes with 0.07 log standard deviation at 3°, and independent per-source scale errors. A deliberately pessimistic case uses an independent 7% early contribution plus the published later total error in place of its fit error. That case already predicts C–C mean distances of 0.115 in both ACT regions, above the data. Its additional variance fits stop at a zero boundary. Of seven null scenarios with no event-specific term, none produces the observed contrast in 1,999 repeats per sample. The largest simulated ACT contrast across them is 0.0175. This challenges those mechanisms under the conditional model only.

[Equivalent scales and boundary residuals](../results/racs_dispersion_equivalent.csv) · [Refits](../results/racs_dispersion_estimate.csv) · [Simulation outputs](../results/racs_dispersion_stress.csv)

We cannot identify an intrinsic AGN change, [interstellar scintillation](https://academic.oup.com/mnras/article/478/2/1784/4992762), a source-dependent fit error, or a combination from these distances. The simulations keep catalog membership fixed. They do not generate a parent brightness distribution or reselect sources after confusion, resolution and field gain changes. The [next test](../research/racs_broadening_plan.md) uses the actual control distribution.

## Reproduction

Compute estimates in [the common-field code](../src/actx/racs_dispersion.py) with [cell construction](../src/actx/racs_dispersion_sample.py). Assign each low2 field its circular mean RA in the selected sample. Delete entire low1 tiles, entire low2 fields, and whole regional groups of low2 fields on seven [Z87 grids](../research/racs_increment.md), retaining the original cell assignments. Apply the same Student interval convention with 0.0125 in each tail and quote the outer limits. The two ACT excesses form the primary family in this follow-up. Intervals for other contrasts are descriptive. Some grids have only seven groups. [Grids](../results/racs_dispersion_grid.csv) · [Deletion weights](../results/racs_dispersion_delete.csv)

[Error calculations](../src/actx/racs_dispersion_noise.py) condition on F by redrawing the independent error until $|L|\le 2\ln(F/15)$ with the gain fixed. The untruncated analytic approximation fits the two mean distances. The simulation retains the bounds even when checking that approximation. The rejection count records initial violations across all eligible radio rows and draws. Each case has a fixed random seed. [Tests](../tests/test_racs_dispersion.py) cover gain cancellation, enumeration, spatial weights, the normal expectation and truncated draws. Use [act-research under both live monitors](../research/storage.md).

~~~bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 128 -- bash scripts/reproduce.sh racs_dispersion racs_dispersion_noise racs_dispersion_figures
~~~
