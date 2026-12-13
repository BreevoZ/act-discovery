# Z21 · A prevalence prediction for quadratic direction bias

13 December 2026, after fe6e83e. The [Z20](shell_balance_plan.md) unprojected odd–even products over ACT LRG, ELG and CMASS targets change sign when reversing the tracer roles. Removing the part of the odd variable predicted by the radial abundance in other cells explains about 49–69% of those products. Balancing both sides with a distinct-source estimator gives much smaller residuals. We ask whether an estimator for **both members of a source pair** predicts enough of the signal in a separate sky area before a local fit. This is a conditional prediction using the even part of an optical measurement. It does not require an ACT map there.

## Why the two contributions scale differently

For each target, use the Z19 primary shell kernel (at least 12 transverse and 5 to 70 absolute radial $h^{-1}$ Mpc), classes, signs and [Z20 moments](../src/actx/shell_balance.py). A positive sign is a source nearer than the target. Index h combines observing class and absolute radial bin. Define $D_{h,s}=Q_{h,s}$, the sum of squared weights on side s, and

$$
P_{hk,s}=L_{h,s}L_{k,s}-1_{h=k}Q_{h,s}.
$$

The unprojected product OE equals the sum of the signed differences of D and P. D is the repeated source contribution. P uses ordered pairs of different sources with the same sign relative to the target. Both can contain clustering. The product for the full neighborhood can be large when one side of the target is more densely sampled, even without a physical asymmetry.

Consider a working model in which the conditional means of D are proportional to $1+s\mu_h$ and the means of P to $(1+s\mu_h)(1+s\mu_k)$, with constants independent of s. A sufficient example is independent sign draws with these observed-direction fractions, conditional on the folded weights and classes. The mean model can also admit correlated source pairs as long as the two same-side means factor in this sense. Let $D^e=D_++D_-$ and $P^e=P_++P_-$. This predicts the signed part in expectation from quantities invariant under simultaneous sign reversal,

$$
\widehat{OE}=\sum_h \mu_h D_h^e+
\sum_{hk} \frac{\mu_h+\mu_k}{1+\mu_h\mu_k}P_{hk}^e .
$$

The pair factor follows from the difference of the two abundance products divided by their sum. At the same h and small imbalance it is nearly **twice** the single-source factor. A naive alternative uses $(\mu_h+\mu_k)/2$ on pairs, equivalently adjusting just one field. As a preflight approximation on ACT, twice the single-field subtraction minus the observed diagonal would leave approximately −0.008, −0.008, −0.001 and +0.016 in Z20 order. This guided the method. Do not claim this is an independent ACT prediction. The even sums use real pair geometry and clustering. The test is limited to how the *sign* enters their mean. Unmodeled evolution, radial velocities, variable completeness, the angular centering, selection gradients within bins and true asymmetric structure can all violate it.

## Independent sky forecast

Targets use Dec > +25° and the Z19 redshift windows. Use the opposite tracer from the whole containing 6° cell, whose lower edge is at least +24°. Keep the ≥100 targets and ≥300 in both full source catalogs requirements. Use positive catalog weight and unit counts. Do not apply ACT cuts. Confirm no shared sky blocks with the corresponding Z19 sample. Other optical questions have used these data. No Z19 or Z20 statistic has yet been evaluated here.

Fit the source abundance solely from **Dec < +18°**, which is separated from the prediction area by a gap. Use the source catalog's own redshift interval, matching cap, capped tile count and high assignment fraction. Collapse PHOTSYS for the template because it changes with sky position. Retain all original Z1 classes in the angular contrast. Estimate $\mu_h=(n_+-n_-)/(n_++n_-+50)$, counting sources in the original four absolute radial bins around target distances rounded to the midpoint of a unit comoving bin. Set missing training counts to zero and report their use. Positions of northern galaxies provide only the target and folded pair measurement, never the training fraction.

* Forecast signs for the raw OE on the new sample in order red high −, blue high +, red low + and BOSS low −. Use four one-sided Holm tests at 5%.
* Forecast **more than half of the effect removed** for each. Let A be the raw sum over all target galaxies, R the sum after the proposed subtraction, s the forecast sign. Test both $sA/2+R>0$ and $sA/2-R>0$ using the larger one-sided p-value for each direction, then Holm over four. This explicitly counts overcorrection as failure. It avoids treating a nonsignificant residual as success. Repeat this criterion on the one-factor alternative as a diagnostic. Report raw, diagonal, pair, prediction and residual divided by the same $\sqrt{\sum O^2\sum E^2}$. Also test the four residuals for zero, two-sided Holm.
* Use 6° regional linearized t errors, including source-template dependence by differentiating the forecast with respect to training-region multiplicity and combining the sky contributions. Keep the full target sample fixed per region. Use the smaller count of nonempty training or evaluation cells for degrees of freedom (minus one). Show dependence on grouping to 12°, 18°, 24° and 36°, and changes from ignoring training variability. Keep common cell identity at enlarged widths. Check direct enumeration, analytic gradients and simulation behavior including unbalanced m, changing clustering, and near–far shape differences. Retain failures. Treat the finite sample and training derivatives as approximations.
* For the ACT data separately, use external fractions from Z20, leaving the entire target region out. Report paired magnitudes for the original and proposed optical predictions. These are exploratory diagnostics. The main tests are in the northern sky. No interpretation as a physical or relativistic dipole. A successful quadratic optical check cannot calibrate a temperature slope on its own.

## Algebra correction before measuring the forecast

During implementation, before northern or new ACT results, we noticed an imprecise equivalence above. The expression $(\mu_h+\mu_k)/2$ on **same-side** pairs remains the specified naive alternative. Multiplying the Z20 change in the odd field by the unchanged even field also introduces **opposite-side** terms, because that product contains $E_h E$. They need not be small. Keep the one-field adjustment as a separate diagnostic and compare both. The primary prediction, thresholds, raw result and exact pair formula are unchanged. Treat the preflight numbers only as motivation.
