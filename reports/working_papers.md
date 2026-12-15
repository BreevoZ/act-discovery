# Working papers

**15 December 2026** · [Talk](act_talk.pdf) · [PowerPoint](act_talk.pptx) · [One-page handout](act_handout.pdf) · [中文讲稿](presentation_zh.md) · [All studies](study_index.md) · [Data and credits](data_credits.md)

The three papers examine different steps in a microwave stack. The first asks how much weight each sightline receives. The second changes which sightlines enter the galaxy and reference samples. The third tests the response of the filter at a single position. The papers share sky and analysis choices. Their results do not constitute three independent detections.

Each PDF contains a data statement, an account of the sequence of tests and the limits of the inference. The papers are set for A4 printing in greyscale. Citations and links remain clickable in black. The [frozen scientific record](https://github.com/BreevoZ/act-discovery/tree/2fb4c16a6f873217a802b3abe776153ae8be464e/results) contains the underlying numerical results. The manuscript and talk files were added later. Use the links here for the presentation versions.

## Spectroscopic weights in ACT Compton-y stacks of DESI luminous red galaxies

[PDF](completeness_paper.pdf) · [LaTeX](completeness_paper.tex) · 25 pages · 7 figures · 11 tables

Figure 1 compares three averages on identical sightlines. Table 1 tests a split in redshift. Table 2 and Appendix E ask different questions about a second survey. One measures the change in the mean for BOSS CMASS. The other hides galaxies with known measurements so that prediction errors can be assessed directly.

Sections 4–6 separate the matched sample, the sample with cluster neighbourhoods restored and two regional forecasts. Section 7 asks what survives a comparison with lensing on the same sky. See Appendix B for paired errors, ratios and the limits of multiplicity corrections.

|Question|Evidence and code|
|---|---|
|How is the matched sample weighted?|[Samples](radio_populations.md), [groups and local weights](radio_completeness.md), [calculator](../src/actx/radio_completeness_sums.py)|
|Does coverage predict the response?|[Regional comparisons](radio_redistribution.md), [changes by tile](radio_increment.md), [pair expansion and common support](radio_tail.md)|
|Does the result require a neighbouring LRG or ELG matching?|[Full sample](lrg_parent.md), [relative changes](../results/lrg_parent_ratios.csv)|
|What changes under catalogue weights?|[Levels](../results/lrg_parent_levels.csv), [paired errors and joint intervals](../results/lrg_parent_test.csv), [support](../results/lrg_parent_support.csv)|
|What transfers to BOSS?|[Close-pair weights](lrg_boss.md), [directions and limits](../results/lrg_boss_test.csv), [controlled hiding](lrg_boss_pairs.md), [enumeration tests](../tests/test_lrg_boss_pairs.py)|
|Which cluster sightlines change the mean?|[ACT](lrg_alignment.md), [eRASS1](lrg_xray.md), [X-ray probabilities and contributions](../results/lrg_xray_test.csv)|
|How robust is the separation in redshift?|[Sensitivity bounds and example field](lrg_redshift.md), [ordered redshifts](lrg_relative.md)|
|Where does the excess weight fall?|[Circular controls](lrg_orbit.md), [paired spectral maps](lrg_spectral.md)|
|Does the prediction work in both regions?|[Radius and significance](lrg_forecast.md), [amplitude calibration](lrg_amplitude.md)|
|Does the curvature transfer to lensing?|[Planck prediction](tail_lensing.md), [ACT increments](tail_shape.md), [regional variation](tail_regions.md), [projection test](../src/actx/tail_rank.py)|
|How much do the filters matter?|[Design](tail_window.md), [two-window comparison](tail_scale.md), [test on complementary positions](tail_transfer.md)|
|Can the directly matched windows resolve the difference?|[Measurements and injections](tail_matched.md), [class-pair contributions](tail_composition.md), [intervals](../results/tail_composition_total.csv)|

## Radio-source cuts change the reference signal in ACT Compton-y stacks

[PDF](radio_veto_paper.pdf) · [LaTeX](radio_veto_paper.tex) · 18 pages · 6 figures · 6 tables

Table 1 compares the response to a radio cut at galaxies and survey randoms. Table 2 varies the microwave aperture and radio exclusion radius separately. Table 3 applies the same cluster exclusions to both populations. Section 7 follows a forecast from a distance-only fit to one that includes radio brightness and multiplicity. Appendix C tests why the number of excluded sites alone can give the wrong answer.

|Evidence|Implementation and data|
|---|---|
|Paired selection at 2.1′|[Method](radio_veto_method.md), [stacks](radio_random.md), [profiles](../results/radio_random_profile.csv), [tests](../results/radio_random_test.csv)|
|Uniform integrations and counts|[Method](radio_uniform_method.md), [separate sky](radio_uniform.md), [count limits](radio_count.md), [cluster rotation](radio_cluster.md)|
|Independent radii and small groups|[Report and replay](radio_scales.md), [spatial contrasts](../results/radio_scales_test.csv), [conditional model](../src/actx/radio_retained.py)|
|Flux and multiplicity|[Prediction checks](radio_marks.md), [primary family](../results/radio_marks_test.csv), [additional resolution flag](../results/radio_marks_shape_checks.csv)|
|Prediction in disjoint regions|[Radio distance](radio_transport.md), [simultaneous checks](../results/radio_transport_test.csv), [influence calculations](../results/radio_transport_audit.csv)|
|Central radio associations|[Distance decomposition](radio_central.md), [shared spatial tests](../results/radio_central_test.csv)|
|Testing the asymmetric cluster control|[Paired results](radio_symmetric.md) · [Design](../research/radio_symmetric_plan.md)|
|Different galaxy populations|[LRGs and emission-line galaxies](radio_populations.md), [offset controls](radio_incidence.md)|

## Pixel phase and signal loss in compact-source filters for ACT maps

[PDF](act_filter_paper.pdf) · [LaTeX](act_filter_paper.tex) · 22 pages · 4 figures · 5 tables

Table 1 distinguishes raw background power from power at a common signal response. The backgrounds are observed maps. The compact signals are models. Table 2 tests the predicted oscillation within a pixel. Table 3 moves the grid over a fixed sky. Tables 4 and 5 quantify the cost of protecting the response and the sensitivity to correlations in the stack. Appendices C–E give the interpolation test and the two continuous bounds.

|Evidence|Implementation and data|
|---|---|
|Local filter and cross-validation|[Derivation and checks](act_filter.md), [fold coefficients](../results/act_filter_fold.csv)|
|Angular response and apparent gain|[Band models](act_filter_band.md), [calibration grid](../results/act_filter_band_main.csv), [signed sensitivity](../results/act_filter_signed.csv)|
|Prediction and same-sky test|[Derivation and replay](act_filter_alias.md), [numerical comparison](../results/act_filter_alias_main.csv), [translation statistics](../results/act_filter_translate_main.csv)|
|Response constrained over a continuum|[Model and replay](act_filter_robust.md), [comparisons](../results/act_filter_robust_main.csv), [numerical bounds](../results/act_filter_robust_gap.csv)|
|Origin of the grid dependence|[Adversarial error thresholds](act_filter_interpolation.md), [measured pixel checks](../results/act_filter_rowcheck_pixels.csv), [exact tests of the idealization](act_filter_precision.md)|
|Conditional stack variance|[Correlated weights](act_filter_stack.md), [all broad bands](act_filter_tail.md), [largest ratios](../results/act_filter_tail_sharp.csv)|

## Reproduce the presentation files

To verify estimates and errors without typesetting, use the [independent numerical checks](measurement_check.md). The [246-cell table](../results/lrg_parent_cells.csv) was exported from the original Z143 summaries after the scientific snapshot.

The presentation steps start from the **tracked summary tables**. They require no survey downloads, sky maps or GPU. To repeat the measurements themselves, follow the methods and prerequisites in the individual studies. The [historical replay record](../research/reproducibility.md) describes earlier revisions. The no-argument driver is a bulk workflow and should be avoided on the recovered host.

1. Use the [project Conda environment](../README.md#environment). Typesetting also needs pdfLaTeX and Poppler with `pdfinfo -url`, `pdftotext` and `pdffonts`. The reference build used pdfTeX 1.40.25 (TeX Live 2023), Latin Modern, Pazo and the packages in [paper_style.tex](paper_style.tex), including `accsupp` for the text equivalents of numerical fractions. Figures use the STIX fonts supplied with Matplotlib. The [US Letter handout](act_handout.tex) also uses TeX Gyre Heros and the package `qrcode`. Omit the final `act_handout` stage if it is unavailable. The [slides](../src/actx/talk.py) use Lato where available and otherwise DejaVu Sans.
2. From the project root, **on the recovered WSL installation**, follow the [host protection procedure](../research/storage.md) first. Keep both Windows readers running. Use only named stages with the guard.

~~~bash
source scripts/env.sh
python -I -S -B scripts/guarded.py --reserve-mib 256 -- bash scripts/reproduce.sh paper_figures act_filter_paper radio_veto_paper completeness_paper talk act_handout
python -I -S -B scripts/guarded.py --reserve-mib 128 -- python -m pytest -q tests/test_papers.py tests/test_print_layout.py tests/test_talk.py tests/test_measurement_check.py tests/test_release.py
~~~

3. On a separate native Linux installation with sufficient space, use the same environment and named stages directly.

~~~bash
source scripts/env.sh
bash scripts/reproduce.sh paper_figures act_filter_paper radio_veto_paper completeness_paper talk act_handout
python -m pytest -q tests/test_papers.py tests/test_print_layout.py tests/test_talk.py tests/test_measurement_check.py tests/test_release.py
~~~

The [figure renderer](../src/actx/paper_figures.py) makes 17 PDF figures and the homepage preview. It checks label and legend placement. The ACT field in the redshift figure retains the map pixels within the vector artwork. The [PDF builder](../src/actx/papers.py) runs three passes with shell escape disabled. It checks warnings, page breaks, embedded fonts, Unicode maps and links before replacing each file. The [paper tests](../tests/test_papers.py) compare all 22 numbered tables and selected text, including 126 estimates with their quoted errors, to the numerical records.

The [print checks](../tests/test_print_layout.py) inspect all 17 plots in memory. Poppler checks cover estimates at line breaks, text equivalents of numerical fractions, figure links and destinations in the back matter. With `pdftoppm` installed, the tests also render all 65 pages to check greyscale output and clear margins.

The [PowerPoint writer](../src/actx/talk_pptx.py) follows the [PresentationML package structure](https://learn.microsoft.com/en-us/office/open-xml/presentation/structure-of-a-presentationml-document). Titles and body text remain editable. Chart labels are part of the graphics. Speaker notes come from the Chinese guide. The [slide tests](../tests/test_talk.py) check the archive, content, geometry and notes. Use the PDF for projection, especially on machines with different fonts. PowerPoint itself was unavailable for a native rendering check.

To verify the distributed files from the repository root, run `sha256sum -c reports/presentation.sha256`. Repeated builds here agreed byte for byte. Local fonts, compression libraries and TeX versions can change the hashes of a rebuild.

## Interpretation and status

These are independent working papers, prepared with OpenAI Codex and awaiting independent scientific and editorial review. The measurements condition on observed targets, masks, maps and filters. They cannot identify the average gas pressure at missing galaxies or quantify a bias in another analysis without modelling that analysis. Test families protect specified comparisons within a study. They do not correct for the entire search across this archive.

No journal submission has been made. A submission requires a human author list and approval, institutional and funding details, review of priority and AI disclosures, and the applicable [survey acknowledgements](data_credits.md).
