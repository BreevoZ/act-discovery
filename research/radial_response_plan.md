# Z27 · Does conditioning on optical geometry imply a displaced catalog response?

13 December 2026. [Z26](../reports/cylinder_shape.md), c1aa7fa, found **negative** CMASS U slope on angular ACT-cluster incidence in apertures displaced by 18′–60′ in right ascension. The ordinary estimate was −.195 ± .070 per 1,000 at 6°, with post-selection Holm .0228 for the four displacement checks. LRG gave −.041 ± .030. These distances can be within the original cylinder. A simple hypothesis is that its middle is preferentially empty when U is high at fixed mean area. Negative responses away from the center may follow from the geometry of the optical statistic. [Projected concentration and cluster selection](https://arxiv.org/abs/1702.01682) are already known to have important interdependencies. There is no proposed halo boundary or splashback detection here.

## Exact reference calculation

Preserve the original Z26 annulus, |Δχ|, notation and reference model. Let Fₖ denote the kth primitive of the uniform sum density for **n−1** entries. For s = Σu and threshold q, derive the expected number of entries above q and their covariance with U at fixed s and n. Integrating the other n−1 entries at sum t = s−u suggests a boundary primitive
$$
B(t)=[E(A_n\mid s)-(s-t)(1-s+t)]F_1(t)-(n-2s)F_2(t)-2F_3(t)
$$
for the unnormalized centered second moment, where $A_n=\sum u_i(1-u_i)$. The covariance should be $n[B(s-q)-B(s-1)]/[f_n(s)\sigma_n(s)]$. Derive the identity and verify it by independent translated-simplex and Monte Carlo checks before interpreting any empirical profiles. Require reflection, additivity, zero response for the total count, small sums, near knots and stable high counts. The reference conditional on number and mean is a falsifiable description. Its predictions for an optical count do not directly apply to a different tracer.

## Spectroscopic and ACT profiles

Use both red samples in the original ACT selection. Compare (i) optical counts by annulus from the *same* neighbor list, (ii) ACT cluster **counts** using the same projected bins and the Z26 redshift agreement $|\Delta z|<0.03(1+z)$, (iii) all other ACT cluster counts, and (iv) their sum. Count every catalog pair in these profiles. Compare with the primary binary displacement test using unions separately. Preserve ten equal intervals in u, the <3′ region and two outer equal-width control intervals immediately beyond R. For optical positions, apply the same radial selection even outside R. Check the totals against the old cylinder and compare a small subset to direct spherical pairs.

Compare the mean optical cross moment U times the difference of actual and reference counts to its reference expectation, grouped by n. Separately estimate the main and exact joint linear response of each annulus to U,V,J and H with the previous nuisance controls. Include the profile minus the optical conditional mean and verify the exact geometric constraints. No iid optical error estimates. Preserve the same galaxy samples, 6° areas, paired contrasts, deletions and wider-group diagnostics.

Define middle as 0.2 ≤ u < 0.8, and edges as the two equal end bands (width .2 each). Predict a smaller response to U in the middle than at the edges for **matched ACT** counts in both red samples. Use average count per tenth of u within each band. Require the contrast (middle minus edges) to be negative and also check whether the middle itself is negative. The diagnostic family covers both one-sided predictions in both surveys with Holm over four at the native grouping under the original main controls. Repeat for joint counts. Check the no-redshift-agreement population with the analogous two-sided family. Report the earlier choices that prompted these predictions. This is not a clean independent sample. Assess transfer to northern X-ray systems separately after examining the ACT profiles.

## Projecting back to the displaced axes

Use the exact usable opposite pairs on the Z26 short-shift sample and the original control fit. Integrate a circular 3′ aperture at the **actual spherical offset** for each galaxy and each retained pair over a random bearing. Compare both expected count and union probability, including overlap. This is a fixed-mask geometric counterfactual. It does not impose sky masks along the rotated bearings. Separate matched and other systems, and contributions from the middle, edge and beyond-R regions. Compare discrete minus rotationally averaged response and verify the measured symmetric indicator against Z26. Check strict and all-five-pair eligibility. Compare U with the other scores, geographic errors and centered effects. If the negative signal remains directional or is disconnected from the optical profile, preserve that as a failure of the proposed explanation.

No new sky arrays or data transfers. Use guarded, verified inputs, bounded summaries and the same Conda and Windows host safeguards.
