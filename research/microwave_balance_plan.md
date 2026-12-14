# Z52b · Geographic balance after accounting for a uniform component

14 December 2026 after b061d52. [The signed sum test](microwave_superposition_plan.md) gives temperature centers ~6.02″ and ~5.58″ after subtracting the uniform prediction, against plain B positions 5.11″ and 4.29″. Before that correction, the [locally balanced estimator](microwave_shift_plan.md) gave 6.66″ and 5.35″. Differences between the geographic and population weighting schemes are comparable to the departure from 7.5″. Unequal numbers of plus and minus signs at a location can couple to a common map gradient. Investigate this before arguing for or against a particular position grid.

## A local difference of signed responses

Take one sky cell and axis. For each sign, B includes two residue locations. Compute n₊ and n₋, the counts after subtracting (2/5) times the number of A fields from each B count. Write y₊ and y₋ for sums of the **unsigned component of the gradient** for each sign. For B evaluate at the given pair of signs. For A subtract (2/5) times its gradient at that sign averaged over both possibilities for the other sign. At fixed d this requires a new even-in-sign reference sum. Let μᵢ₊ and μᵢ₋ denote those two potential gradients of an A field.

    D = (n₊ n₋ − (2/5)² N_A) / N
    V = [y₊ n₋ − y₋ n₊ − (2/5)² Σ_A (μᵢ₊ − μᵢ₋)] / N.

The subtractions remove the same-field term that otherwise occurs in two A contributions. Use the fixed total N in the cell (A+B) and compare ΣV/ΣD. Keep negative terms and report the denominator and sensitivity to them. Refit at each geographic deletion. For zero A subtraction and N replaced by the total number of B fields the formula reproduces the Z51 balanced estimate exactly. Also report the version without removal of self-products, and the effects of using N_B, N or a constant for geographic scaling. Test behavior at wider cells, using existing regional aggregates only. Avoid positivity selection by sky cell for the primary calculation.

## Tests

Use class B holes without a match in the same 40″ radio aperture, d=7.5″, 2′ kernel, the same three maps in each survey. Adjust the six exploratory tests together. Estimate the signed gradient root, scale dependence and other reference choices. Include the paired changes under weighting, accounting for model and calibration uncertainty separately. Check the algebra by enumerating all ordered distinct fields on small cases. In simulations introduce a common gradient dependent on geography and sign imbalance, a shifted component, different mixtures, or a release selection violating the uniform assumption. A vanishing slope is compatible with many image laws. This analysis may also fail if the signed denominators have little support, common offsets differ between populations or the two signs select different underlying profiles.

Operate under [the disk guard](storage.md). Preserve all prior results. Use only the locally archived maps.
