# Z50c · Testing the interaction with finite controls

14 December 2026, after ae69504. A [geographic decomposition](lattice_microwave_radio_plan.md) showed that the main within-group changes in Compton-y and the signed temperature dipole are concentrated in the observed **unmatched** subset. The differences between subsets are selected on prior results. This is a test and method study on the same sky. Aim for an interaction estimator that applies to spectroscopic and imaging associations where chance alignments affect a binary match indicator. The [Fattorini inverse probability estimate](https://onlinelibrary.wiley.com/doi/full/10.1111/insr.12539) and [the use of blank fractions in cross-identification](https://uhra.herts.ac.uk/id/eprint/7527/1/1811.07927v1.pdf#page=5) are established. The object of this experiment is their application to a local four-field interaction of signed microwave measurements.

## Fixed interpretation and tests

Let M and H be no relevant radio counterpart and at least one counterpart, respectively, **within the specified search aperture**, including the limits of the catalog. Define the interaction as the class contrast in M less that in H. Use A−B for the Compton-y core and 0−2 for the parallel temperature dipole averaged over the two axes. A negative first interaction and positive second interaction are expected in both radio areas after the exploratory split. Test the four uncorrected contrasts on the exact Z50b common support and the four corrected contrasts on the support below together, with Holm adjustment, two-sided regional signs and geographic deletion and resampling uncertainty. Check the other maps and scales, perpendicular statistic, subsets, cells and controls. Treat the probabilities as conditional on the chosen diagnostics.

## Chance matches can mask absences

Let O be 1 for an observed empty central aperture. Among N displaced checks let B be the number of empty apertures. Use

    m = O (N+1)/(B+1),     h = 1 − m.

For a field with probability p of a contaminating radio entry, if all N+1 chance indicators are independent with that p conditional on the mark and true class, E[m | M] = 1 − p^(N+1) and E[m | H] = 0. Allow arbitrary field-to-field p. The expectation follows by integrating E[t^B] over the unit interval. Negative h is necessary. With correlated background, central excesses unrelated to the targeted population, extended sources, missing coverage or contamination of displaced apertures by neighboring sources, the correction can fail. Retain the uncorrected estimate. Use the original 40″ spherical apertures and eight controls at 10′, and vary aperture, control radius and number. Include shifted-match labels as a negative control.

## Four distinct fields

For one class g in a cell let U_g sum m, V_g sum h and let X_g and Y_g sum the corresponding weights times the map value. For n_g ≥ 2 use

    P_g = (U_g V_g − Σ_i m_i h_i) / [n_g (n_g − 1)]
    D_g = (X_g V_g − Y_g U_g)     / [n_g (n_g − 1)].

The second expression already cancels the diagonal. Use cells with both classes having n ≥ 2, regardless of the observed matched counts. Let w = n₁ n₂ / (n₁ + n₂). Estimate

    Σ w (D₁ P₂ − D₂ P₁) / Σ w P₁ P₂.

Here each term compares four distinct ACT fields in a common sky cell. With ordinary binary labels this is a difference of within-class differences, weighted by available mixed pairs. Removing self-products matters for the signed correction. Preserve all negative contributions, requiring a stable positive aggregate denominator in each direction and after each regional deletion. Shared radio rows and angular correlations may break independence across fields. Compare with uncorrected labels using identical algebra. Start with nominal 6° cells. Maintain separate denominators for the two dipole axes. Recompute every ratio in geographic deletions and bootstrap draws.

Verify against explicit enumeration, the exact expectation and simulations with null, injected signals, heterogeneous local contamination, correlated control occupancies, central excess and sparse populations. Record the effective support and all failures. Include comparisons to simpler blank-fraction corrections as appropriate. Use [local guarded steps](storage.md) only. Do not acquire any new inputs.
