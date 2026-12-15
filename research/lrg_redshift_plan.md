# Can errors in a few cluster redshifts erase the alignment term?

15 December 2026. Final sensitivity check for [the separated-redshift contribution](../reports/lrg_alignment.md). Both the sign and the magnitude in the unmodified catalogue are known. This analysis conditions on the existing sky and uses no new data. It does not provide a probability model for catalogue errors.

## Fixed estimand

Use the original inner 2.1′ events of Z144 on the cluster-inclusive populations. Include **all** originally compatible, intermediate and separated events, with no cut on the number of valid rotation angles. Hold positions, nearest-centre assignments, population denominators and normalized completeness factors fixed. Let each ACT cluster have one adopted redshift shared by every LRG or survey random assigned to it. A site at z is separated from the assigned cluster at t when $|z-t|>0.1(1+t)$. Check the reconstruction of the observed separation indicators, probability and y contributions against Z144 before changing anything.

## Adverse assignments

For each of the two statistics separately, bound the largest possible decrease under three changes.

* Discard the events assigned to at most k catalogue centres. Do not reassign those sites to a new neighbour.
* Replace the redshift at up to k centres by any nonnegative value, reclassifying events in either direction. A common value must be used for all sites of one cluster.
* Allow the same replacements with $|t-t_0|/(1+t_0)$ at most 0.01, 0.03, 0.05 or 0.10 relative to the original catalogue redshift. These are sensitivity scales chosen for the 0.10 separation criterion. They are not empirical error rates.

Apply each change first to photometric centres alone, then to every centre. Report lower envelopes for zero, one, five, ten, 25, 50, 100 and all eligible centres. For each include the smallest number needed to reach zero if possible. For every cluster enumerate the intervals of constant membership and their endpoints, respecting strict inequalities. Check attainment with actual assignments. Test tied endpoints, shared redshifts, signed population changes and budgeted choices against exhaustive small examples.

These are deterministic stress tests on the measured sky. The worst sets can depend on the observed field, and the sets for the two statistics may differ. No confidence interval, statistical threshold or inference about the true cluster population will be attached to this exercise. Errors in galaxy redshifts, optical identifications, cluster positions, masks, weights or map signals are outside its scope. Changing centre redshifts can change attribution. It cannot change the total stack over the fixed sightlines.

## Illustration

For one example of projection, require a foreground ACT system with a spectroscopic redshift outside PublicSpec, one cluster within 10′, no NVSS component inside 126″ of the LRG, a galaxy completeness factor at least three, a centre distance of at least 1′ and all 16 directions valid. Choose the largest catalogue reference signal-to-noise, breaking ties by site order. Use this rule before inspecting individual map cutouts. If the set is empty, omit the example. The figure illustrates geometry at a deliberately conspicuous detection and must carry no statistical weight. Extract only the small field needed for a derived figure and verify its aperture against the stored value.
