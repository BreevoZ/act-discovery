# Does the class difference depend on radio brightness?

14 December 2026 · Z49 · [Analysis plan](../research/lattice_flux_plan.md) · [Radio counts](radio.md) · [Changes of class](radio_external.md)

**At 1.4 GHz, the B share in the matched excess is higher for faint radio components by 3.89 ± 1.12 percentage points.** The contrast weakens after matching on separation from the ACT center. We find no clear replication in the shallower 843 MHz sample. A common underlying effect remains possible. The data do not establish intrinsic spectral or luminosity dependence.

## Local comparison with a signed background

In every 40″ aperture around a single S hole shifted by two half steps, label a radio row faint if its integrated flux density is below 20 mJy. Use weight 1 there and −⅛ in each of eight 10′ displaced controls. The frequencies and survey depths differ, so a common threshold does not imply a common population. Work in the [separate survey areas](radio.md). Within each approximately 6° geographic cell s, let F and H be the signed counts of faint and bright entries and X and Y the corresponding weighted sums of a mark. Compare

    D = Σ (X_s H_s − Y_s F_s) / Σ (F_s H_s).

Remove every product involving the same ACT field from both sums. In code we subtract the per-field products from those in the containing cell. This yields a local comparison weighted by opportunities to find **both** brightness groups. It preserves signed control terms, even cells with negative net products. It is sensitive to clustering, to shared radio entries and to spatial variation within the strata. F and H can include several components from one galaxy. The [unit test](../tests/test_radio_flux.py) also enumerates pairs directly.

Use the mark W = 5 for B and −4 for A at the ACT hole, at the [radio location](radio_external.md) and for the paired change (ACT less radio). The table uses units of W. Multiply by 100/9 for percentage points of class B. All six cases were chosen after the first radio checks showed brightness structure, so the adjusted probabilities still describe an exploratory family.

| Survey | Mark | Faint | Bright | D ± SE | 95% regional interval | Sign p | Holm p |
|---|---|---:|---:|---:|---:|---:|---:|
| NVSS | ACT | 0.597 | 0.247 | +0.350 ± 0.101 | [0.155, 0.544] | 0.00066 | 0.00396 |
| NVSS | Radio | 0.171 | 0.074 | +0.098 ± 0.099 | [−0.096, 0.287] | 0.32684 | 1 |
| NVSS | Change | 0.426 | 0.174 | +0.252 ± 0.107 | [0.048, 0.454] | 0.01857 | 0.09285 |
| SUMSS | ACT | 0.327 | 0.309 | +0.019 ± 0.268 | [−0.501, 0.539] | 0.94480 | 1 |
| SUMSS | Radio | 0.195 | −0.002 | +0.197 ± 0.229 | [−0.241, 0.654] | 0.38833 | 1 |
| SUMSS | Change | 0.132 | 0.311 | −0.178 ± 0.316 | [−0.767, 0.446] | 0.57061 | 1 |

[Tests](../results/radio_flux_test.csv) · [Cell contributions](../results/radio_flux_blocks.csv) · [Support](../results/radio_flux_design.csv). Net faint/bright counts are 2,802.25/7,245.625 and 398.125/2,391.25. The denominators are 78,729.375 and 11,563.25. Squared total divided by sum of squared cell weights gives descriptive effective cell counts of 151 and 58. The largest cell contributes 1.9% or 3.3%. Compute deletion SE from full refits without each cell, intervals from 9,999 cell resamples and two-sided sign tests on regional numerators with 99,999 draws. These tests rely on approximate independence and sign symmetry. [Flux bins](../results/radio_flux_bins.csv) show nonmonotonicity. The especially high SUMSS value in 5–10 mJy has only 53.875 net components.

![Class shares by catalog, stratification, separation and the two distances in a local product.](../figures/radio_flux.png)

Bars show 1.96 deletion SE. Panel b includes geographic cells in every comparison. Panel c gives the signed ACT class in NVSS separately in each radius bin, prior to matching brightness pairs. Panel d decomposes the ACT difference in panel a. [Vector figure](../figures/radio_flux.pdf)

## Which choices matter?

* [Control and sampling changes](../results/radio_flux.csv) give NVSS ACT differences of +0.352 and +0.360 for 7′ and 18′ controls, +0.323 when apertures with multiple entries are dropped and +0.358 if every radio row must appear just once. The two longitude subsets give +0.354 and +0.320. In 1° cells the value drops to +0.263 ± 0.189. A 25″ cap gives +0.154 ± 0.105 and a 60″ cap +0.366 ± 0.100.
* [Finer strata](../results/radio_flux_local.csv) can also require equal compactness flags, separation bins (edges 10, 15, 20, 30″) or quadrature positional error bins (2, 4, 6, 10″). Use the [NVSS](https://heasarc.gsfc.nasa.gov/W3Browse/radio-catalog/nvss.html) major-axis limit and RA error in seconds of time times 15 cos Dec. Use the missing deconvolved major-axis flag in [SUMSS](https://heasarc.gsfc.nasa.gov/W3Browse/radio-catalog/sumss.html) and its quoted arcsecond errors, also testing a cos Dec factor on RA. These are proxies for size and precision.
* Matching on separation alone changes the NVSS contrast by −0.155 ± 0.060 to +0.195 ± 0.114. Size and positional error together yield +0.274 ± 0.150. All three restrictions give +0.080 ± 0.185 on only 3,959 weighted products, a change of −0.270 ± 0.162. SUMSS under the last restriction gives −0.627 ± 0.353 on 1,085 products. Selecting on measured separation can itself induce bias, especially when the measurement depends on brightness. Loss of common support also changes the target population.

### Secondary investigation of radius

After inspecting those tests, replace the displaced controls with the 60–90″ annulus scaled by the **spherical** area ratio. NVSS gives +0.323 ± 0.106, a change of −0.027 ± 0.025. Subtracting the similarly scaled excess in that annulus (on minus displaced) gives +0.320 ± 0.107. SUMSS gives −0.008 ± 0.271 and +0.039 ± 0.271. The annulus contains a [positive excess](../results/radio_flux_radius.csv) of 436 NVSS entries, which limits its value as a pure background. Multiple components and the wings of the match distribution can extend this far. The fields column in the local table counts all fields with at least one row in the enlarged extraction, including rows with zero coefficient.

In the [exact decomposition](../results/radio_flux_parts.csv), NVSS products with faint entries 25–40″ away and bright entries within 25″ carry 16.8% of the signed denominator yet contribute +0.174 ± 0.042 to the total of +0.350. Products with both entries in the inner part carry 69.8% of the denominator and contribute +0.107 ± 0.073. For 25–40″ alone the simple excess mean of W is +1.239 ± 0.219 for faint and +0.130 ± 0.150 for bright. Distance matters, though the four contributions are correlated and the radius was chosen after seeing the apertures. Other splits from 15″ to 35″ are retained.

## How this method can fail

[Simulations](../results/radio_flux_synthetic.csv) use 1,000 skies per condition, 160 blocks of 40 fields, 64% signal occupancy, noisy radio labels with more errors in faint entries, spatially varying brightness and class probabilities, and Poisson on and control backgrounds. The entries in the table are mean ACT contrasts and coverage of intervals using 1.96 deletion SE against the conditional truth. A change in the B probability of five percentage points adds 0.45 units.

| Condition | True | Pooled | Local | Local SD | Coverage | Split each block in two |
|---|---:|---:|---:|---:|---:|---:|
| Geographic confounding | 0 | +0.718 | −0.005 | 0.166 | 94.9% | −0.004 |
| Faint B increase | 0.45 | +1.177 | +0.454 | 0.171 | 94.1% | +0.456 |
| Variation within blocks | 0 | +0.816 | +0.697 | 0.165 | 1.3% | +0.012 |
| Extra faint background at B | 0 | +1.020 | +0.339 | 0.167 | 44.8% | +0.338 |

The last case increases faint contamination by a factor 1.9 at B centers only. It creates a spurious effect close to the one observed despite conditioning on the true geographic patch. This construction demonstrates vulnerability without estimating the likelihood of that circumstance. Smaller cells can address the preceding kind of failure if aligned to real survey variation. A flux-dependent physical explanation would require much stronger information about completeness, resolution, confusion and source identification.

## Reproduction

Use the validated [radio inputs](../research/radio_inputs.md) and [Z47 caches](radio_validation.md) on a machine with the [host disk interlock](../research/storage.md). Reuse existing files. The following six stages were repeated with all 21 artifact hashes unchanged.

```bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 192 -- bash scripts/reproduce.sh radio_external radio_flow radio_flux radio_flux_synthetic radio_flux_radial radio_flux_figures
```

The [Monte Carlo implementation](../src/actx/radio_flux_synthetic.py) fixes seed 293234. The [radial calculation](../src/actx/radio_flux_radial.py) requires the original 40″ denominator and contrast and verifies the exact reconstruction from the four radial subsets.
