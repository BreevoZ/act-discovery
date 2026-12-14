# Separating periodic counts from periodic counterpart rates

14 December 2026 · [Observation](lattice.md) · [Count hypotheses](../research/lattice_plan.md) · [Decomposition protocol](../research/lattice_mixture_plan.md) · [Radio test](radio.md)

## How much can a simple grid explain?

Let X and Y be the two zero-based ACT array indices reduced modulo three. Define Z = (+½, −1, +½) for remainders (0,1,2). Its expectation measures the deficit of class 1. The full single S sample has

    E[Zx] = 0.1524 ± 0.0034
    E[Zy] = 0.1769 ± 0.0033
    E[Zx Zy] = 0.0641 ± 0.0023
    E[Zx Zy] − E[Zx] E[Zy] = 0.0371 ± 0.0022.

The errors are geographic delete-one standard errors with 655 occupied 6° cells. They measure spatial heterogeneity and sampling precision under a regional model. They leave exact counts unchanged. The covariance is large compared with the uncertainties, including in the separate sky sectors. Independent draws from two fixed one-dimensional distributions fail.

Truncating locations on a finer grid with five equally likely positions per three intervals can give frequencies (2,1,2)/5. This example would put each marginal Z at 0.2. Diluting it by a uniform component common to both axes requires the cross moment to equal 0.2 times the average marginal. The observed difference is +0.0312 ± 0.0022. Combining pitches 3/2 and 3/5 with a uniform population can match these two moments by construction. It still predicts equal marginal deficits and no oriented difference between classes 0 and 2. The observed row deficit exceeds the column deficit by 0.0245 ± 0.0044. Counts alone do not determine a quantizer.

The [class summaries](../results/lattice_classes.csv) include alternatives and wider blocks. The deficits for the 9,649 singles outside the footprint are 0.161 and 0.187. Among 1,086 intersecting I, they are 0.030 and 0.037. The 1,737 I singles give 0.003 ± 0.018 and 0.025 ± 0.017. For adjacent pairs take the smaller index on the varying axis. Horizontal pairs give −0.008 ± 0.012 in column and +0.059 ± 0.011 in row. Vertical pairs give +0.041 ± 0.013 in column and +0.010 ± 0.013 in row. All 63,103 required S centers together retain deficits of 0.113 and 0.132. The geometry and the selections both matter. [Native and reflected cells](../results/lattice_cells.csv)

## Why the raw pixel image looks different

The 36,678 single disks cover 4,592,810 failed pixels. In each row of each disk count, for each class k, how many integers in its longitude span have remainder k. This predicts the entire nine-class pixel table from disk centers and the spherical width calculation. Relabeling the actual pixels in the image gives an exact match. This is an internal identity check on the inverted images.

| Deficit | Column | Row |
|---|---:|---:|
| Single S centers | +0.152380 | +0.176918 |
| Pixels in single S disks | −0.001345 | −0.008395 |
| All failed S pixels | −0.001107 | −0.006986 |

A uniform average over the nine possible center positions in each original 3 × 3 cell, re-evaluating each width as a function of latitude, gives deficits below 0.000002 in absolute value. This calculation adds disks with multiplicity and ignores any overlaps created by moving the centers. The real single disks are disjoint. The [smoothing calculation](../results/lattice_pixels.csv) explains both attenuation and reversal of phase. It does not explain why centers are periodic.

## A two-part approximation

In the [aligned coordinates](lattice.md), let the cell probabilities obey

    P(x,y) = (1 − f) / 9 + f p(x) q(y).

Z stays fixed under the alignment. Let a and b denote the two marginal Z means and c their cross moment. The uniform term contributes zero to all three. If both modulated margins have nonzero contrasts, then f = ab/c. Recover p and q from the observed margins by removing the uniform term and dividing by f. This uses five of the eight free moments, leaving three to check. Use the aligned difference Q = (1,0,−1). Compare the measured Zx Qy, Qx Zy and Qx Qy means to the corresponding products of observed marginal means divided by f. Refit on each spatial deletion to form their joint covariance.

| All single S | Estimate |
|---|---|
| f | 0.421 ± 0.017 |
| p, column | (0.581, 0.092, 0.327) |
| q, row | (0.629, 0.053, 0.318) |
| Remaining contrasts | χ² = 4.00 with 3 degrees of freedom, reference p = 0.26 |

The [fit](../results/lattice_mixture.csv) also gives f = 0.431 ± 0.021 on the eligible single disks, 0.427 ± 0.031 in the west and 0.443 ± 0.029 in the east. The original geographic orientations were chosen using these data. This test is exploratory. Geographic mixtures and multiple component distributions could pass it. The exactly vanishing residual at (1,1) is forced by the chosen moments. The [other residuals](../results/lattice_mixture_cells.csv) reach about 103 sites. The model estimates a fraction of counts in a mathematically specified decomposition. It cannot count fictitious objects.

## Mark the pattern with an external observation

Let T be an excess count or an angular score for one hole. Give each site w = −4 in A and +5 in B. The weights sum to zero over the nine equally represented classes. With the same notation,

    R = sum(w T) / sum(w)
      = (T_B / 4 − T_A / 5) / (N_B / 4 − N_A / 5)

where the T subscripts on the right denote totals. Thus R compares excess matches per class with holes per class. This signed response includes **all** sites. It differs from a comparison of mean marks between A and B within the same sky regions. Interpret it as a response per count of the modulated component only if the other component contributes uniformly to both counts and total marks and the modulated response is constant. Changes in coverage, environment or composition can violate this assumption.

In the western X-ray 40″ test the response is **0.0420 ± 0.0106**, versus a raw mean of 0.2168. It is 0.0415 ± 0.0105 at raw X-ray positions, 0.0347 ± 0.0105 inside 25″ and 0.0453 ± 0.0109 inside 60″. The 40″ response includes 0.0336 ± 0.0094 from entries below 20 counts. Assuming the decomposition, the other component would have (mean − f R)/(1 − f) = 0.347 ± 0.019. Counts at 40″ measure weighted associations with local background removed, with no unique-object or probability interpretation.

Test common R with eight zero-sum Fourier products built from Z and Q. For each project the marked and unmarked empirical measures onto that product. Subtract R times the unmarked projection from the marked one, normalize by the total number of fields and use the joint covariance of the seven independent residuals. One constraint is redundant because w = 4(Zx + Zy + Zx Zy). The 40″ comparison gives p = 0.060 in the west, ranging from 0.029 to 0.141 with changes of block size and origin. **South of −30° it gives p = 0.005.** This heterogeneity challenges a literal two-population interpretation. Among the red galaxies the Gaussian responses are +0.0052 ± 0.0037 east and −0.0013 ± 0.0027 west. Treat spatial reference probabilities for these post-selection checks as descriptive. [Responses and tests](../results/lattice_marks.csv) · [Individual projections](../results/lattice_weights.csv) · [Aligned excesses](../results/lattice_aligned.csv)

## Origin and precedent

The [NILC methodology](https://iris.uniroma1.it/bitstream/11573/1720276/1/Coulton_Atacama-cosmology-telescope_2024.pdf) describes source catalogs and filtering of updated ACT and Planck data, including per-frequency detection and fitting. Bias in recovered position as a function of pixel phase has precedent in [centroid estimation](https://academic.oup.com/mnras/article/476/1/300/4823137). Neither reference establishes this period or its mechanism. Searches for ACT three-pixel structure, source mask positions, catalog extraction and quantization did not establish priority. The 90″ scale is a **coordinate** period, with the column length on the sky reduced by cos(Dec). It is distinct from both the one-pixel external phase and a half-step registration offset.

## Reproduction

Follow [disk-safe operation](../research/storage.md). These stages require the signed [mask](exclusion_method.md) and [association](astrometry_method.md) inputs. Use the local originals. No new science downloads enter Z46.

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh lattice_raw lattice_classes lattice_associations lattice_mixture lattice_marks lattice_figures
```
