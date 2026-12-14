# Inferring an equivalent radio shift from ACT and checking what cancels

14 December 2026 · Z83 and Z83b · [Inversion plan](../research/radio_act_inverse_plan.md) 5d68131 · [Decomposition](../research/radio_act_identity_plan.md) 8ae36c3 · [Prediction experiment](radio_act_phase.md)

**A log flux shift of −0.0615 per deg² would cancel the residual dependence of ACT center presence on the SUMSS pointing variable.** Actual rejection gives −0.0751. Both are compatible with the −0.0551 measured relative to RACS in [the overlapping declinations](racs_compare.md). This agreement has an important limitation. Switching between the two radio labels at exactly the same positions produces an apparently precise difference, almost all of which follows directly from the radio data.

![Inversion bands, fitted zeroes in subsets and paired comparison with a second spectral predictor](../figures/radio_act_inverse.png)

In a and b the bands span the two-outcome spatial intervals for each trial. S1 and S2 are external radio coefficients. Panel c inverts the bands with seven grids for the pooled estimate and one grid with descriptive 95% intervals for subsets. Panel d uses paired root jackknives for 5,245 triples. Teal circles show center presence and orange squares show rejection. The radio ratio is the same for each. [PDF](../figures/radio_act_inverse.pdf)

## A falsifiable conditional statement

The [two score tests](radio_act_phase.md) were inconclusive. We had already seen the residual slopes at five adjustments before designing this inversion. We ask which shift could remove that association, conditional on the selected sample, its coverage and a model. Treat estimates as informed diagnostics. The two outcomes are nested.

At each trial g refit the Z82 within-cell probability model with the index $\alpha+gQ/\ln(1400/843)$, including its clipping, hinge, curvature and flux interactions. Find the zero of the remaining coefficient on Q. A shift can also compensate for a direct geographic effect on ACT, different source populations, measurement noise or truncation at the catalog cuts. In particular, even a fake direct term can shift the root with no flux error, as the [injection tests](../tests/test_radio_act_inverse.py) demonstrate.

Use 65 trials spaced by 0.005 and union the sets in which the interpolated Student intervals include zero, retaining multiple components and truncations. Use the seven Z82 grids with both tails at 0.0125 for the two pooled outcomes. The bands are pointwise in the hypothesized parameter. This is an inversion of the score at each candidate, with no claim of simultaneous curve coverage. Compare the interpolated zeros to a direct bracketed solution using independently centered least squares and use paired delete-one estimates for secondary errors.

|Outcome or subset|Center-equivalent g|Rejection-equivalent g|
|---|---:|---:|
|Both strips, 8,540|−0.06148 [−0.10654, −0.02122]|−0.07512 [−0.14338, −0.00855]|
|South, 3,979|−0.06849 [−0.11917, −0.02027]|−0.06505 [−0.13944, +0.00038]|
|North, 4,561|−0.05573 [−0.09610, −0.01538]|−0.08588 [−0.14256, −0.02799]|
|Bright, 5,235|−0.04679 [−0.07463, −0.01986]|−0.07421 [−0.12490, −0.02577]|
|Faint, 3,305|−0.13129 [edge, −0.05660]|−0.07317 [edge, +0.06824]|
|Both compact, 4,946|−0.03723 [−0.07531, +0.00391]|−0.05203 [−0.09903, −0.00684]|
|843 MHz ≥40 mJy, 5,871|−0.04623 [−0.07512, −0.01713]|−0.07213 [−0.12195, −0.02407]|

The subset intervals are 6° descriptive 95% inversions. Both faint intervals run into −0.20. Weak response and a lower flux cut can obscure the shift. The full-sample roots have 6° errors 0.01305 and 0.02084. Their difference is +0.01364 ± 0.01239. No deletion fails for either. The same fits without clipping give −0.06145 and −0.07475, and the simpler linear label gives −0.05917 and −0.07314. For 24′ controls **the entire trial range** is allowed in each outcome. A single root estimate for the off-source rejection probability hides 19 deletions without a usable root. The offset-center version has no full-sample root. The clearance contrast between the source and controls gives −0.07372 [−0.12166, −0.02804].

[Estimates](../results/radio_act_inverse_summary.csv) · [Curves](../results/radio_act_inverse_profile.csv) · [Sets](../results/radio_act_inverse_interval.csv) · [Grids](../results/radio_act_inverse_grid.csv) · [Deleted regions](../results/radio_act_inverse_delete.csv) · [Differences](../results/radio_act_inverse_difference.csv)

## Matched frequency switch and its algebra

Require a single [RACS Gaussian](../research/racs_inputs.md) ≥15 mJy, isolated by >90″ in the downloaded list, mutually matched within 10″ to **each** exact radio row of the original pair. Check the common RACS ID and both partner fluxes. Keep the original ACT locations for both spectral indices and use 887.5 MHz for RACS. Selection still requires SUMSS. About 61% of the original sample remains.

|Same sky, log slope per deg²|Center|Rejection|
|---|---:|---:|
|843 MHz root|−0.05121 ± 0.01747|−0.05050 ± 0.02211|
|887.5 MHz root|+0.00686 ± 0.01536|+0.00776 ± 0.01931|
|Paired difference|−0.05807 ± 0.00574|−0.05826 ± 0.00581|
|Direct log SUMSS/RACS slope|−0.05610 ± 0.00534|−0.05610 ± 0.00534|
|Difference less direct slope|−0.00198 ± 0.00272|−0.00217 ± 0.00284|
|95% seven-grid envelope of remainder|[−0.01003, +0.00608]|[−0.00956, +0.00523]|

All errors in this table use the same regional deletions with a 6° baseline. A comparison of separate errors would give a misleading uncertainty on the difference.

The small remaining term has a simple explanation. After conditioning on the common flux, geometry and cell controls, write $W=\ln(F_{1400}/F_{843})$ and $V=\ln(F_{1400}/F_R)$. Let a be the Q slope of the outcome before adding a spectrum and $b_W,b_V$ the corresponding Q slopes of W and V. Let $h_W,h_V$ be the outcome slopes against each log ratio conditional on Q. In the linear case the adjusted Q slope with predictor $W+gQ$ is $a-h_W(b_W+g)$. Subtracting the two solutions gives

$$g_W-g_V=\underbrace{b_V-b_W}_{\text{direct radio ratio}}+a(1/h_W-1/h_V).$$

If the outcome has little marginal Q dependence or the responses are alike, **a precise match to the direct radio slope is expected even in a confounded model**. The linear second terms here are +0.00099 and +0.00106. The identity holds for the full sample and every deletion to absolute tolerance 10⁻¹⁰. Reintroducing nonlinearity changes the differences by −0.00297 and −0.00322. The spectral switch is useful for checking geography at fixed positions. It provides little independent evidence about the physical origin of the radio slope.

[Paired estimates](../results/radio_act_identity_grid.csv) · [Joint deletions](../results/radio_act_identity_delete.csv) · [Identity code](../src/actx/radio_act_identity.py) · [Exact cancellation test](../tests/test_radio_act_identity.py)

## Reproduction

Follow [host protection](../research/storage.md) in the existing act-research Conda prefix with the [earlier radio and ACT](radio_spectrum.md) and [RACS](racs_compare.md) checkpoints present.

~~~bash
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh \
  radio_act_phase radio_act_relabel radio_act_inverse radio_act_identity radio_act_phase_figures
~~~

[Inverse code](../src/actx/radio_act_inverse.py) · [Prediction tests](../tests/test_radio_act_phase.py) · [Label tests](../tests/test_radio_act_relabel.py) · [Figures](../src/actx/radio_act_phase_figures.py). At 8b63b3d, the five stages reproduced 21 table and figure hashes and 1,336 tests passed. The exercise used only existing inputs.
