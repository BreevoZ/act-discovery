# A repeating east–west asymmetry in the observed radio spectrum

14 December 2026 · [Z78 plan](../research/radio_parity_plan.md) at 109e1d9 after [Z77c exploration](radio_pointing.md) · [ACT context](radio_spectrum.md)

**A sky template fixed by the SUMSS observing design predicts the spectral index of a separate sample of 6,120 fainter components.** The signal corresponds to about a 4.5% difference in the 1.4 GHz to 843 MHz flux ratio across the central 80% of template values. It survives using the peak instead of integrated 843 MHz brightness as a diagnostic. A second prediction on 2,342 brighter objects nearer the Galactic plane has the same sign but allows zero. Shared survey effects remain possible across all samples.

## Prediction frozen after a discovery scan

Write $D(t)$ for the squared distance in deg² to the nearest [design pointing](https://arxiv.org/pdf/astro-ph/9812083#page=15) after moving the grid east by $t$ times its 3.75° period. Use the published positions with no fitted displacements. Define

$$Q=\{D(1/4)-D(-1/4)\}/2.$$

Reflecting in RA through a meridian at an integer multiple of 1.875° reverses the sign of Q and preserves $D(0)$. The alternating rows matter. A positive Q describes a particular side of the local design pattern, not an absolute RA range. At the NVSS positions the absolute computational errors on the reflection and one-period tests were below $10^{-10}$ deg². The measured correlation of Q with $D(0)$ has magnitude below 0.024 in every sample.

Fit each response to Q and $D(0)$ with linear and quadratic log 1.4 GHz flux terms within 18° RA × 0.5° declination cells. Use [the same matched pairs](radio_gradient.md#same-selection-different-sky) with 20 ≤ integrated 843 MHz flux < 500 mJy throughout −40° ≤ NVSS declination < −30°. Define the four disjoint samples below by 1.4 GHz flux and absolute Galactic latitude. All flux and latitude decisions were made before measuring Q in the replications. Some statistics including unshifted pointing slopes or strip means had already been examined. No ACT selection enters.

|Sample|Flux in mJy|Latitude|N|Slope of α|Slope of peak proxy P|
|---|---:|---:|---:|---:|---:|
|Discovery|30–300|>20°|9,760|+0.104 ± 0.011|+0.097 ± 0.012|
|Replication A|18–30|>20°|6,120|+0.085 ± 0.015|+0.062 ± 0.015|
|Replication B|30–300|(12°, 20°]|2,342|+0.096 ± 0.032|+0.085 ± 0.048|
|Both cuts|18–30|(12°, 20°]|1,409|+0.088 ± 0.037|+0.077 ± 0.030|

Slopes per deg² of Q, one 6° RA deletion error. The simultaneous intervals for the two planned responses in A are **[+0.042, +0.128]** and **[+0.020, +0.104]**. In B they are **[−0.035, +0.227]** and **[−0.083, +0.253]**. Use a two-sided four-comparison Student correction within each of the [seven RA grids](../results/radio_parity_grid.csv), taking the full envelope. The minimum counts of regions are 13 and 7. In B one region can carry 29% of the identifying variation. Selection of the statistic in the discovery scan precludes interpreting that sample as a blind test.

The first and ninth Q deciles in A are −0.507 and +0.513 deg². Converting the fitted change in α to a ratio gives $\exp[0.0851(0.513+0.507)\ln(1400/843)]-1=4.50\%$. This is a relative change in the geometric mean of an observed ratio, conditional on the fitted model. Assigning it entirely to one catalog would require independent information.

![Partial spectral and position trends in the fixed geometric variable, simultaneous intervals and independently fitted pointing rows](../figures/radio_parity.png)

Panels a and b show equal-count bins after removing the same controls from Q and the response. The lines use individual components. The plotted bin errors hold those residuals fixed. In c circles refer to α and squares to P, with four-test widths also shown descriptively on the two outside rows. Panel d fits each row independently with 6° deletion errors. Row numbers are zero based in the [transcribed sequence](../src/actx/radio_pointing.py), spanning −40°13′12″ to −29°59′24″ for the rows shown. [Vector plot](../figures/radio_parity.pdf).

## Attempts to explain away the effect

|Alternative fit|Discovery α slope|A α slope|
|---|---:|---:|
|Both unresolved|+0.110|+0.075|
|Match within 5″|+0.107|+0.087|
|Require isolation >180″|+0.106|+0.074|
|Restrict to the brighter part of each bin|+0.109|+0.078|
|Allow 843 MHz down to 10 mJy|+0.106|+0.106|
|Raise the 843 MHz threshold to 40 or 25 mJy respectively|+0.098|+0.070|
|Use 843 MHz position in Q and D|+0.104|+0.085|
|Within exact SUMSS mosaic and 0.5° declination bin|+0.108|+0.087|
|Adjust for both signed offsets, separation and compactness|+0.106|+0.087|

* Refit after excluding one pointing row at a time. The ranges are +0.097 to +0.109 in discovery and +0.076 to +0.091 in A. Each of the nine single-row α slopes has positive sign in both samples. Regional refits in A range from +0.076 to +0.094. Dependence on the 843 MHz cut, especially in A, calls for a selection test.
* The exact contribution of $L=\ln(F_{843}/p_{843})/\ln(1400/843)$ is +0.0066 and +0.0227, because its slope enters with a minus sign. In contrast to the [unshifted distance result](radio_pointing.md), neither the frequency of identical peak and total numbers (+0.34 and +0.27 pp per deg²) nor the excess error proxy (−0.008 and −0.003 mJy/beam per deg²) changes much. The observed flat fraction rises by 6.12 ± 1.31 and 6.60 ± 1.80 pp per deg². These are additional outcomes with no independent multiplicity protection.
* **The relative position follows Q too.** SUMSS displacement west of NVSS has slopes +0.365 ± 0.046 and +0.379 ± 0.085 arcsec per deg². The north slopes are +0.101 ± 0.086 and +0.226 ± 0.164. The west response remains +0.365 and +0.309 with 5″ matches. Lower-latitude west estimates +0.155 ± 0.144 and −0.085 ± 0.242 are less clear. The position diagnostic is exploratory. Regressions with the same position on both sides of the equation are algebraic checks only.

Geometric locking of both signals suggests survey response or selection. It gives neither a physical sky anisotropy nor a calibrated flux correction. A check with independent information must separate true source density, gain, positional errors and catalog fitting. The next test asks whether high Q predicts fewer SUMSS components above a fixed peak threshold when there is no cross-match requirement. ACT mask outcomes can separately check the consequences of shifting the observed label.

## Bounded reproduction

Use the existing [Conda environment and host monitors](../research/storage.md), the [two original tables](../research/radio_inputs.md), and the earlier [strip checkpoints](radio_spectrum.md). With both monitors running, run one bounded job at a time.

~~~bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh radio_gradient_data radio_gradient radio_mosaic radio_pointing radio_parity radio_gradient_figures
python -I -S -B scripts/guarded.py --reserve-mib 128 -- bash scripts/reproduce.sh radio_gradient_rebuild
~~~

The separate rebuild compares to a fresh match in memory. Through d4aec34, all 26 output hashes matched on replay and 1,297 tests passed. [Sample and geometry](../src/actx/radio_parity_sample.py) · [Regression](../src/actx/radio_parity.py) · [Injection and reflection checks](../tests/test_radio_parity.py) · [Plots](../src/actx/radio_gradient_figures.py) · [Support](../results/radio_parity_support.csv) · [Coefficients](../results/radio_parity_main.csv) · [Regional deletions](../results/radio_parity_delete.csv) · [Binned residuals](../results/radio_parity_bins.csv) · [Rows](../results/radio_parity_rows.csv)
