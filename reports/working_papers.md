# Working papers

15 December 2026. These are local research drafts. Authorship, institutional statements, data acknowledgements and reporting of AI assistance require human review before any submission. No submission or deposit has been made. A snapshot requested earlier by the user ends at aec7164. The subsequent analysis and manuscripts remain in local Git.

## How DESI completeness weights change ACT microwave stacks of luminous red galaxies

[Manuscript](completeness_paper.pdf) · [Source](completeness_paper.tex) · first draft 665e7be · updated a80e4e4 · 28 pages · twelve figures and eight tables

Tables 2 and 3 give the original paired level and the radio prediction. Table 4 distinguishes removing galaxies, clipping weights and decomposing a weighting effect. Read Table 5 for the full sample, then Table 6 and Figures 5–6 for the cluster sightlines. Figures 7–9 follow an unsuccessful prediction in the northern sky and test scale dependence in the ACT data. Figures 10–12 include the complementary-sample sign test and the sensitivity of the matched-aperture test. Table 8 gives simultaneous limits on nine changes and separate pointwise limits on their decomposition.

|Question|Evidence and code|
|---|---|
|Which objects enter the local estimate?|[Samples](radio_populations.md), [groups and local weights](radio_completeness.md), [calculator](../src/actx/radio_completeness_sums.py)|
|Does coverage predict the response?|[Regional comparisons](radio_redistribution.md), [changes by tile](radio_increment.md), [pair expansion and common support](radio_tail.md)|
|Does the result require a neighbouring LRG or ELG matching?|[Full sample](lrg_parent.md), [relative changes](../results/lrg_parent_ratios.csv)|
|Which cluster sightlines change the mean?|[ACT](lrg_alignment.md), [eRASS1](lrg_xray.md), [X-ray probabilities and contributions](../results/lrg_xray_test.csv)|
|Does the curvature transfer to mass?|[Planck prediction](tail_lensing.md), [ACT increments](tail_shape.md), [regional variation](tail_regions.md), [projection test](../src/actx/tail_rank.py)|
|How much do the filters matter?|[Design](tail_window.md), [two-window comparison](tail_scale.md), [test on complementary positions](tail_transfer.md)|
|Can the directly matched windows resolve the difference?|[Measurements and injections](tail_matched.md), [class-pair contributions](tail_composition.md), [intervals](../results/tail_composition_total.csv)|

## Radio-source selection changes the reference level of ACT Compton-y stacks

[Manuscript](radio_veto_paper.pdf) · [Source](radio_veto_paper.tex) · first draft 0ae08ca · [symmetric cluster exclusions](radio_symmetric.md) c670c17 · [two-region forecasts](radio_marks.md) 90d031c

Start with the conditional reference in Table 1, then Figure 3 for the new measurement separating two radii. The response on survey randoms can be as large as the change at galaxies. At fixed selection an aperture effect remains in the paired residual. Its interpretation is sensitive to sky cuts and spectral transfer. Pages 14–17 separate the first 10″, then train a response on survey randoms on the opposite side of the sky gap. Table 6 compares the forecast and measurement. Figure 8 shows how radio brightness and multiplicity affect the prediction.

|Evidence|Implementation and data|
|---|---|
|Paired selection at 2.1′|[Method](radio_veto_method.md), [stacks](radio_random.md), [profiles](../results/radio_random_profile.csv), [tests](../results/radio_random_test.csv)|
|Uniform integrations and counts|[Method](radio_uniform_method.md), [separate sky](radio_uniform.md), [count limits](radio_count.md), [cluster rotation](radio_cluster.md)|
|Independent radii and small groups|[Report and replay](radio_scales.md), [spatial contrasts](../results/radio_scales_test.csv), [conditional model](../src/actx/radio_retained.py)|
|Flux and multiplicity|[Prediction checks](radio_marks.md), [primary family](../results/radio_marks_test.csv), [additional resolution flag](../results/radio_marks_shape_checks.csv)|
|Prediction in disjoint regions|[Radio distance](radio_transport.md), [simultaneous checks](../results/radio_transport_test.csv), [influence calculations](../results/radio_transport_audit.csv)|
|Central radio associations|[Distance decomposition](radio_central.md), [shared spatial tests](../results/radio_central_test.csv)|
|Testing the asymmetric cluster control|[Paired results](radio_symmetric.md) · [Design](../research/radio_symmetric_plan.md)|

## Pixel phase and signal loss in compact-source filters for ACT maps

[Manuscript](act_filter_paper.pdf) · [Source](act_filter_paper.tex) · first draft 7744619 · [continuous response limits](act_filter_robust.md) 20ffba6 · [weight correlations](act_filter_stack.md) 1422395 · [interpolation controls](act_filter_interpolation.md)

The first table is the comparison calibrated for plausible angular bands. Table 3 measures what happens when the same sky is sampled at eight different phases. Table 4 shows the power cost of protecting the aperture response across a range of angular cutoffs. Table 5 gives variance ratios with correlated weights and Appendix C shows how to handle spectra with no upper cutoff. Appendix A includes the independent row checks. Response calculations use synthetic signals. The background measurements come from the released ACT and Planck products.

|Evidence|Implementation and data|
|---|---|
|Local filter and cross-validation|[Derivation and checks](act_filter.md), [fold coefficients](../results/act_filter_fold.csv)|
|Angular response and apparent gain|[Band models](act_filter_band.md), [calibration grid](../results/act_filter_band_main.csv), [signed sensitivity](../results/act_filter_signed.csv)|
|Prediction and same-sky test|[Derivation and replay](act_filter_alias.md), [numerical comparison](../results/act_filter_alias_main.csv), [translation statistics](../results/act_filter_translate_main.csv)|
|Response constrained over a continuum|[Model and replay](act_filter_robust.md), [comparisons](../results/act_filter_robust_main.csv), [numerical bounds](../results/act_filter_robust_gap.csv)|
|Origin of the grid dependence|[Adversarial error thresholds](act_filter_interpolation.md), [measured pixel checks](../results/act_filter_rowcheck_pixels.csv), [exact tests of the idealization](act_filter_precision.md)|
|Conditional stack variance|[Correlated weights](act_filter_stack.md), [all broad bands](act_filter_tail.md), [largest ratios](../results/act_filter_tail_sharp.csv)|

## Build and review

The [builder](../src/actx/papers.py) uses local figures and the [shared style](paper_style.tex). No input data downloads are required for typesetting. The local build used pdfTeX 1.40.25 from TeX Live 2023, Latin Modern, Pazo, TeX Gyre Heros, standard LaTeX packages, and Poppler tools pdfinfo and pdftotext. These are external typesetting utilities. Python runs in the [pinned project environment](../environment.yml). The test suite compares the numeric rows of all eighteen numbered tables against the tracked CSVs.

Start from the repository root after checking the [disk interlocks and Windows monitors](../research/storage.md). Review sources before compiling any changed version. The builder uses three passes with shell escape disabled, temporary files inside the workspace and atomic replacement only after validation.

~~~bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 96 -- python -m pytest -q tests/test_papers.py
python -I -S -B scripts/guarded.py --reserve-mib 96 -- bash scripts/reproduce.sh act_filter_paper radio_veto_paper completeness_paper
~~~

The first complete drafts reproduced with identical SHA-256 hashes on two builds on this machine. Other installations can use different fonts, compression and metadata. For rebuilding measurements from the public inputs follow the individual reports, starting from their prerequisite stages. Keep original catalogues, including the existing project download ledger, separate from temporary build outputs.

## Limits on use

The estimates are conditional on the optical and radio catalogues, matching, ACT footprint and map products. The third paper measures changes among observed lines of sight. It cannot determine the mean pressure profile of the targets missing from a spectroscopic sample. These analyses do not establish a new physical component, a defect in the data release, or a bias in an external pipeline. A priority search, independent scientific review, a final data-availability statement and survey-specific publication credits remain necessary for a publication version. See the [ASKAP publication guidance](https://www.atnf.csiro.au/facilities/askap/policy/ASKAP_Publication_Policy.pdf) and [DESI DR1 documentation](https://data.desi.lbl.gov/doc/releases/dr1/).
