# Z86 · An older millimeter catalog as an external prediction target

14 December 2026 after 358f202. We have seen the [ACT outcomes](racs_epochs_plan.md) and field-level results. We have read SPT release descriptions and obtained a zero-body NASA header response for a 540,234 B public catalog. No SPT source data have been examined. Keep the [49 GB internal transfer cap](storage.md).

## Rationale and independence

[Everett et al.](https://arxiv.org/abs/2003.03431) report a 4.5σ catalog at 95, 150 and 220 GHz from SPT-SZ in 2008–2011, with synchrotron and dust classifications. The [HEASARC release](https://heasarc.gsfc.nasa.gov/W3Browse/catalog/sptszspsc.html) has 4,845 entries. These observations substantially predate both RACS epochs. If two-epoch disagreement preferentially identifies long-lived populations of millimeter emitters, there should be a positive association with older SPT detections. ACT's mask-making cannot directly cause that earlier observation. The sky, variable sources, radio predictors and much of the selection overlap Z85. This is an external measurement on partly shared objects. It cannot prove a physical mechanism for the variability.

## Two predeclared outcomes

Use the Z85 isolated low1 and low2 sources, geometric flux F, corrections and per-code calibration neighborhood exactly as specified for [S](racs_epochs_plan.md) and [M](racs_epochs_structure_plan.md). Take the union and use separate intercepts for each code. No ACT cuts or ACT source labels in this prediction. The [nominal SPT survey](https://arxiv.org/abs/1409.0850) spans approximately 20h to 7h, −65° to −40°. Use an inset rectangular comparison region **305° ≤ RA or RA <100°, −55° ≤ Dec < −41°**, and |b| >20°. Require at least two valid 24′ cardinal controls within that window. This is a geometric approximation to common coverage. It does not give an exactly uniform sensitivity.

The outcome is an SPT synchrotron-class entry within 40″ at the low1 position minus the fraction of eligible controls having one. Ignore external counterpart flags for the prediction. Reuse the Z85 within-cell model with 18° RA × 5° Dec × F bins × S or M intercepts, clipped magnitude and signed D in units of 0.10, log geometric brightness and its square. Test the magnitude coefficient for (i) 40–300 and (ii) 20–40 mJy, as in Z85. Require positive lower ends of both two-sided Student envelopes over all seven deletion grids (0.0125 per tail) to claim replication across brightness. Report both plus signs of change and controls regardless. Uncertainty is conditional on fixed radio offsets, with field checks.

## Checks

Repeat with the whole SPT catalog and dust only, alternate radii, high significance, extra margins, morphology and region checks. Verify distances and row identity using a separate algorithm. Compare the same statistic on jointly eligible ACT positions and isolate shared and unshared associations. Test sensitivity to external selection by conditioning on ACT only as a secondary descriptive exercise. Missing SPT entries cannot be interpreted as zero millimeter flux. Directional response to later radio variation is informative for mechanism and should be investigated even if the predeclared test fails.
