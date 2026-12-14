# Z50b · Does counterpart incidence explain the difference in the microwave maps?

14 December 2026 after d9cb679. The [fixed comparisons](lattice_microwave_plan.md) gave large core A−B differences in Compton-y and the tSZ-deprojected temperature, a strong signed temperature term and a common exterior contrast. This follow-up uses the same data. It addresses two diagnostics planned there and adds a conditional decomposition.

1. Exclude neighborhoods of ACT DR6 cluster catalog rows, initially 15′ about any entry, and vary the removal radius and filter significance. Check the common gradient and class-specific terms. Repeat for operated controls by accounting separately for their positions. The cluster finder itself is affected by point sources.
2. Split the sample in each [radio area](lattice_radio_plan.md) by whether an entry occurs in a central 40″ aperture. Count an observed match regardless of reliability and number, then use 25″ and 60″ and shifted controls as robustness checks. The radio association can include chance and extended components. It is a covariate, not ground truth.
3. For any class contrast with both matched and unmatched members of **each** class in an approximately 6° cell, calculate the exact change in mean attributable arithmetically to differing match fractions and that within the matched and unmatched subsets. Use the original overlap weight for the cell and require all four subsets. With q the radio fraction, µ₊, µ₋ the corresponding means, Δ the class difference and bars an equal mean of the two classes, the contributions are

       Δq · (µ̄₊ − µ̄₋)  +  q̄ Δµ₊  +  (1 − q̄) Δµ₋.

   Keep separate directional supports. The identity also applies to the two parallel components separately, recombined after averaging over cells. Use spatial deletion errors with the exact joint numerator. Check how restricting to common cells changes the main signal, use a coarser grid, and retain the individual means. A pure difference in radio occurrence predicts small within-group contrasts. Neither a successful description nor its failure identifies a unique origin.

No new inputs. Follow [host disk rules](storage.md). Keep the status of these checks exploratory.
