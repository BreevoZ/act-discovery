# Predicting a constrained CMB map from two standard maps

14 December 2026 · Z69 · [Plan and prior information](../research/radio_blackbody_plan.md) at f91765a · [Paired measurements](radio_blackbody.md)

A predictor trained only on standard blackbody and Compton-y maps on other parts of the sky halves the temperature prediction error at control positions. Allowing it to learn the target, the ACT thermal-SZ-deprojected temperature, barely improves the RMS error. **Both predictors miss the bright radio mean by more than 1 μK** at 2.1′. Validation on average sky variance can miss a substantial error in a stack on selected objects.

## The experiment

Use the 288,729 paired components in [Z68](radio_blackbody.md). For each map use a six-vector of contrasts. The first four are compensated 1.2′ and 2.1′ apertures, the inner contrast and the outer contrast defined there. Add 3–4′ less 4–5.5′ and the 2.1′ disk less 4–5.5′. Fit a vector predictor of T from the B and Y vectors. Train on the 995,136 individual control uses, always excluding a geographic test region. No source temperatures enter training. Each valid offset has one vote for training and control losses. For stacks give each component equal weight after averaging over its own eligible control directions.

Assign by the center of each 6° component cell to one of 60 populated 18° regions. Predict all entries within a region using the other 59. Neighboring observations can overlap. An extra test excludes training cells whose centers are within 18° of any held-out cell center. All variables are centered in the training covariance. Apply slopes without an intercept. Any common intercept would cancel in a source minus control measurement. For the unpaired RMS, scores use the **uncentered** prediction errors, including any mean.

|Predictor|2.1′ control RMS (μK)|2.1′ paired RMS (μK)|Bright predicted|Bright T − predicted|Faint T − predicted|
|---|---:|---:|---:|---:|---:|
|Use B directly|14.079|16.345|+4.006|−5.416 ± 0.148|−0.034 ± 0.041|
|Scalar formula per contrast|11.737|13.564|+0.998|−2.407 ± 0.115|+0.102 ± 0.037|
|Joint covariance formula|7.182|8.009|−0.220|−1.189 ± 0.067|+0.020 ± 0.022|
|Regression including T in training|7.178|7.993|−0.339|−1.070 ± 0.067|+0.026 ± 0.022|

The last three columns are paired 2.1′ temperatures in μK. Observed means are −1.409 (≥50 mJy) and +0.401 (<5 mJy). Control T RMS is 15.750 μK. The joint formula predicts 78% of the **change** from B in the bright class. It leaves a substantial error compared with the amplitude in T. The regression uses the same inputs at prediction time. [RMS by sample](../results/radio_predict_loss.csv) · [All stack estimates](../results/radio_predict_main.csv).

![Held-out errors at control positions and average errors in stacks at NVSS positions](../figures/radio_predict.png)

In b–c, teal circles use the six-test envelope below. Triangles show the regression check. Other bars show 1.96 delete-one standard errors for orientation. Joint estimates and regression have similar control RMS even when their mean errors differ. [PDF](../figures/radio_predict.pdf).

## Why two unconstrained outputs suffice in an ideal limit

The starting point is the [constrained internal linear combination](https://arxiv.org/abs/1006.5599). Consider a vector of channels with positive definite covariance N. Let A and D be its two response matrices, each with K columns. Require [A D] to have full column rank. Let B and Y be the separate minimum-variance estimators with unit response to A and D respectively, with no other constraints, **using the same N**. For instance

$$W_B=(A^\top N^{-1} A)^{-1} A^\top N^{-1}, \qquad B=W_B x.$$

Write $C_{UV}$ for the output covariances under N. Form

$$ R=C_{BY} C_{YY}^{-1},\qquad S=C_{BB}-R C_{YB},\qquad T_* = C_{BB}S^{-1}(B-RY). $$

The order matters for vectors. The normal equations give $W_B D=R$ and $W_Y A=C_{YB}C_{BB}^{-1}$. Hence $B-RY$ has zero D response and A response $S C_{BB}^{-1}$. Multiplication on the left restores A. Its weights are in the row span of $[A\ D]^\top N^{-1}$ and satisfy both constraints, which uniquely determines the minimum-variance solution there. The target must then obey $C_{TY}=0$ and $C_{TB}=C_{BB}$. Regression of T on B and Y would return the same predictor. This is a consequence of standard constrained estimation. We use it as a test on released map products, without a claim of priority for the algebra.

[Tests](../tests/test_ilc_prediction.py) compare with direct channel solves for 32 dense examples covering K = 1, 2, 6 and 9. They also perturb the withheld T columns. [Spatial tests](../tests/test_radio_predict.py) compare individual scores, regression solutions, fold separation and deletions against the moment implementation. [Linear algebra](../src/actx/ilc_prediction.py) · [Analysis](../src/actx/radio_predict.py).

The [ACT pipeline](https://arxiv.org/abs/2307.01258) mixes scales and positions in needlet space. The [released DR6.02 products](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_nilc_info.html) use updated input maps. A covariance on aperture summaries need not be the covariance used to construct those maps. In the 60 training folds the maximum absolute discrepancies in the two identities are below 0.0149 and 0.0089, in units of the product of the corresponding T and Y or T and B standard deviations. But the correlation matrix of the 12 predictors has condition number 385–397. Small departures in moments can matter, and these moment tests leave an unobserved residual direction unconstrained. The outputs do not identify the frequency weights used by ACT. [Diagnostics](../results/radio_predict_diagnostic.csv) · [Fitted slopes](../results/radio_predict_weights.csv).

## Stacked errors and robustness

|Group|Contrast|T (μK)|Joint (μK)|Residual ± SE (μK)|Approximate simultaneous interval|
|---|---|---:|---:|---:|---:|
|Bright|2.1′|−1.409|−0.220|−1.189 ± 0.067|[−1.388, −0.989]|
|Bright|Inner|1.478|2.158|−0.679 ± 0.084|[−0.921, −0.438]|
|Bright|Outer|2.263|0.897|+1.367 ± 0.085|[1.117, 1.616]|
|Faint|2.1′|0.401|0.381|+0.020 ± 0.022|[−0.050, 0.090]|
|Faint|Inner|1.171|1.033|+0.138 ± 0.023|[0.048, 0.229]|
|Faint|Outer|−0.215|−0.235|+0.020 ± 0.027|[−0.070, 0.109]|

For each [primary comparison](../results/radio_predict_test.csv) delete one of 283 cells, refit all the training covariances, and repeat predictions and pooling. Include cells with only training observations for the group. Repeat with six [coarser partitions](../results/radio_predict_coarse.csv), 30 to 91 regions. Take the envelope of two-sided Student intervals with number of regions minus one degrees of freedom and tail probability 0.05/12. These are approximate jackknife intervals. Varying region sizes, coherent errors, overlapping training samples and data-driven component separation affect calibration. Holm values in the table files use the same approximation. Exact sign inversion of the [out-of-region sums](../results/radio_predict_block.csv) would neglect shared training data.

* The largest or smallest bright 2.1′ mean residual across all deletions lies between −1.226 and −1.158 μK. With the additional 18° buffer it is −1.172 ± 0.067. Limiting training to offsets near faint or bright components gives −1.159 ± 0.067 or −1.304 ± 0.083. These intervals share sky.
* Restricting the bright test set to all four offsets, stronger 10′ mask clearance or the isolated subset from Z68 gives −1.232, −1.124 or −1.140 μK. The isolated faint sample instead has +0.070 ± 0.026, compared with +0.020 ± 0.022 overall. The pooled control score is always defined on the original sample.
* The residual can reflect angular modes missing from the six inputs, different weights across the sky, source spectra, conditioning on the masks or a combination. A small control RMS is insufficient for transporting a correction to radio positions. No correction to kSZ or to the released sky maps is implied.

## Bounded offline reproduction

Start from the [Z65 checkpoint](radio_direct.md), the verified local [range](../data/ranges.json) and full Y, T and mask inputs. Follow [storage and environment instructions](../research/storage.md) with both readers healthy. On the recovered WSL host run one command at a time from the project root. The optional last pass independently rebuilds the summary in memory and compares it without replacing the on-disk arrays.

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 160 -- bash scripts/reproduce.sh radio_blackbody_data radio_blackbody radio_blackbody_audit radio_predict radio_blackbody_figures
python -I -S -B scripts/guarded.py --reserve-mib 160 -- bash scripts/reproduce.sh radio_blackbody_rebuild
```
