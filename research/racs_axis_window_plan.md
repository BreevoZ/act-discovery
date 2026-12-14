# Z108 · Measure what split-reference subtraction removes on a sphere

14 December 2026 after [Z107](racs_axis_split_plan.md) through dbb5184. The split estimator gives +0.00868 in the main sample and the shared-reference one gives +0.07162. This extension executes the planned synthetic skies and transfer checks. The main real-data values and their spatial uncertainty are known.

## Noise

For fixed positions, mask, weights and folds the local operation in Z107 is linear. Write each pair statistic as a Hermitian quadratic form. Derive its response to uncorrelated unit vectors by taking the trace and its variance from the off-diagonal elements. For disjoint reference sets and endpoints expect a zero diagonal entrywise. Verify on the actual data, synthetic independent orientations on all positions, brute force small systems and direct pair sums. Estimate how much a single reused reference field could bias a null. Include the bias a naive equal-weight pooled template retains. A trace for a unit random field cannot be directly subtracted on real data if the variance or spatial correlations differ.

## Signal

For an additive statistically isotropic spin-2 field calculate the expected contribution per unit variance at a given multipole to each statistic, including its effect on the reference sources. Compare the uncorrected, split, shared and pooled responses. Inspect a range covering ℓ = 2 to at least 500, including degrees and subdegree scales. Use the real projection of the transported spin covariance and the Wigner small-d element d²² at each multipole. Check selected results against an independently synthesized spin-2 field or a full finite harmonic basis, including sign conventions and normalization. Inject a known field into targets alone and also into references. Check injection by symmetric addition and subtraction on the measured catalog. Quantify suppression and avoid dividing by a small or sign-changing response. These tests concern a linear additive spin field with fixed source selection. They do not calibrate galaxy shear or recover a true sky alignment.

Use the existing [environment and host interlocks](storage.md), with sparse matrices held in memory and only compact summaries on disk. Validate interpretation against existing quadratic-estimator, alignment and spin-correlation literature.
