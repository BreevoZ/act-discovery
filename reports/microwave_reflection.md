# A paired-pixel test for circular residuals on a CAR grid

14 December 2026 · [Z57 population test](microwave_axis.md) · [Reflection plan](../research/microwave_reflection_plan.md) · [Earlier derivative approximation](microwave_exterior_method.md#translation-prediction)

The usual source matching location for a single disk lies 15 coordinate arcsec west and north of its native center. The [shared position used for prediction](microwave_label.md) differs from it by 15 coordinate arcsec along each active axis. A circular image centered on the matching location can therefore produce a dipole about the shared point. The first-order radial prediction is approximate. The unresampled map permits an **exact cancellation of circular profiles under column reflection** at each of three positions.

## How the test works

Use science image coordinates with longitude increasing to the west and the half-row WCS correction. The native centers of candidates and the shared point C determine the usual half-step location H once the label is observed. Test C, H and 2C−H. In every case, twice the trial coordinate is an integer on both axes. Thus reflecting a pixel center across the trial column or row lands exactly on another pixel center. Wrap longitudes. Keep a pair only if both pixels lie in the desired trial-centered annulus and on the fully verified, fixed 4–8′ support around C. The estimator at H uses the actual label, so it cannot serve as a blind predictor.

Let δI be the intensity difference across a pair, δe the difference of the corresponding east-west or north-south directional cosines (positive west and north) and w the geometric mean of the pixel area factors. Use each pair once. Estimate

    A = Σ w δe δI / Σ w δe².

This returns unit amplitude on the corresponding unit dipole template and zero on a constant. For reflection in longitude the two declinations agree and the longitude displacements are opposite. The great-circle distances agree exactly. Thus **any** radial function about this trial center cancels in the west fit. Even a profile with its own amplitude, shape and radial scale at each site cancels. Row reflection is asymmetric on a sphere. If a profile has slope bounded by L per arcmin, its contribution to the north fit has magnitude at most L times

    K = Σ w |δe δr| / Σ w δe²,

where δr is the radius difference in arcmin. We compute K for every field. When averaging with the [signed weights](microwave_axis.md#can-the-two-populations-be-distinguished), use absolute numerator weights for this bound. This diagnostic cannot bound all real residuals without a bound on the underlying radial slopes.

## Observed amplitudes at 4–5′

Use Δy, standard y minus CIB-deprojected y, in units of 10⁻⁹. Project on the observed native signs centered within active axis, 6° cell, both orientation signs and radio status. The three columns combine the available axes, with uncertainties from joint geographic deletions.

| Area | Class | Opposite | Shared | Matching | Matching west only |
|---|---|---:|---:|---:|---:|
| NVSS | A | +14.1 ± 13.6 | +10.8 ± 12.3 | +1.4 ± 13.7 | +6.7 ± 19.0 |
| SUMSS | A | +10.4 ± 24.7 | +7.1 ± 21.9 | −10.2 ± 23.9 | −21.3 ± 48.1 |
| NVSS | B | +37.8 ± 6.3 | +32.7 ± 5.9 | +16.0 ± 7.1 | +10.7 ± 10.3 |
| SUMSS | B | +9.3 ± 13.7 | +22.6 ± 11.0 | +26.4 ± 12.9 | +28.7 ± 19.3 |

[Profiles](../results/microwave_reflection_profile.csv) · [Paired changes](../results/microwave_reflection_contrast.csv) · [Twelve matching-center tests](../results/microwave_reflection_test.csv). NVSS B declines by 16.8 ± 4.6 when moving from C to H. SUMSS B gives a change of +3.8 ± 9.2. The pixels and their weights can change with center. The residuals at H for B give unadjusted sign probabilities 0.0268 and 0.0419, with 99,999 two-sided regional reversals. Across class, area and west, north and combined tests, the smallest Holm probability is 0.322. Both west-only estimates are uncertain.

For B, K after weighting is about 0.00010′ and 0.00060′ for the combined projection at H. Requiring the full 4.5–5.5′ ring to fit inside the common annulus gives +3.5 ± 5.4 and +3.8 ± 10.4. This also changes the radius and averages over part of the **opposite-sign** signal in the next bin. In the original 4–5′ comparison, the residual at H in B without radio matches is +27.0 ± 9.3 and +38.6 ± 16.1. In hits it is −0.4 ± 10.3 and about 0 ± 22.7. The subdivisions are exploratory. There is no evidence here that identifies these as physical gas signals, registration errors or failures in any particular processing step.

## Validation and reproduction

* Give every field the curved profile exp[−½((r−5′)/0.65′)²] at H and repeat identical pixel selections and fits. The maximum absolute spurious response at H over all individual 4–5′ estimates is zero west and < 0.00096 north, within the bound for unit L. At C the combined signed amplitude in B is −0.157 and −0.159 in units of the injected peak. The radius test distinguishes these centers on a specified circular input. [Support and injection checks](../results/microwave_reflection_support.csv) · [Operator](../src/actx/microwave_reflection_pixel.py)
* Compare the numerical implementation with [a dictionary of paired celestial pixels and a separate least-squares solver](../src/actx/microwave_reflection_verify.py). On 148 fields, 3,552 fits give identical pair counts. The largest discrepancies are below 8 × 10⁻¹² in units of 10⁻⁶ Δy and 4 × 10⁻¹⁰ μK in T. [Numerical audit](../results/microwave_reflection_audit.csv)
* Follow the [host disk guard](../research/storage.md) and [exterior prerequisites](microwave_exterior_method.md#scope-and-reproduction). The first verification repeats the earlier audit with the expanded reference code. The final step reconstructs six summaries directly in memory.

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh \
    microwave_exterior_verify microwave_axis_pixel microwave_axis_verify microwave_axis \
    microwave_axis_match microwave_reflection_pixel microwave_reflection \
    microwave_reflection_verify microwave_axis_figures microwave_reflection_rebuild
```
