# Galaxy stacks on the ACT microwave sky

[Slides (PDF)](reports/act_talk.pdf) · [PowerPoint](reports/act_talk.pptx) · [One-page handout](reports/act_handout.pdf) · [中文讲稿和答疑](reports/presentation_zh.md) · [Papers and evidence](reports/working_papers.md) · [Study index](reports/study_index.md)

**How much can a microwave stack change when the map and the galaxies stay fixed?** For 1,046,609 luminous red galaxies in DESI DR1, using the catalogue weight raises the mean compensated Compton y signal relative to survey randoms by **61.3%**. The pointwise 95% interval is 49.6% to 76.4%.

![At fixed positions the mean rises from 20.50 for equal weights to 30.82 for local completeness weights and 33.07 for catalogue weights in billionths of y. The increase is larger in the South Galactic Cap.](figures/paper_weight.png)

*Figure 1 of the [weighting paper](reports/completeness_paper.pdf).* We subtract an equal-area annulus from a 2.1′ disk on the ACT–Planck DR6.02 map, then subtract the mean at survey randoms. These positions are more than 10′ from catalogued ACT clusters. Bars show one spatial jackknife error. The [paired change](results/lrg_parent_test.csv) with catalogue weights is (12.57 ± 0.88) × 10⁻⁹ using a spatial bootstrap. The [relative increase](results/lrg_parent_ratios.csv) remains 50.3% when only the completeness factor varies within groups of similar position, redshift and coverage.

The measurement describes a change among observed sightlines. Recovering the pressure at missing targets requires additional assumptions. A [controlled test with 8,633 BOSS pairs](reports/lrg_boss_pairs.md) shows when counting a neighbour twice can improve the estimate and when the advantage can disappear.

## Three working papers

| Question | Main finding | Files |
|---|---|---|
| How do spectroscopic weights change an ACT stack? | The effect varies by region and recurs with a different close-pair weight in BOSS. Restoring cluster neighbourhoods reveals a contribution from galaxies and clusters at separated redshifts. | [PDF](reports/completeness_paper.pdf) · [TeX](reports/completeness_paper.tex) |
| What happens when radio sources are excluded? | An NVSS cut raises the mean at galaxies and at random positions. The paired difference at 2.1′ is consistent with zero. Changing aperture at fixed selection has a measurable effect. | [PDF](reports/radio_veto_paper.pdf) · [TeX](reports/radio_veto_paper.tex) |
| Can a quiet filter lose the source? | A filter with very low background power can lose sensitivity to a compact model signal. Testing the grid position and constraining the angular response identifies gains that survive calibration. | [PDF](reports/act_filter_paper.pdf) · [TeX](reports/act_filter_paper.tex) |

The [reader guide](reports/working_papers.md) connects the measurements to tables, code and checks. The [full study index](reports/study_index.md) includes the earlier cluster, lensing, velocity, mask and radio studies, including negative results. Designs and changes of direction are recorded in the [research log](research/log.md). These independent working papers were prepared with OpenAI Codex. They have not undergone peer review.

## Reproduction

To recalculate the three main results and their uncertainty checks from a checkout, see the [independent verification program](reports/measurement_check.md) and [246-cell table](results/lrg_parent_cells.csv). No raw survey data are required for these checks.

The [presentation build](reports/working_papers.md#reproduce-the-presentation-files) uses only tracked tables and source files. To check the distributed figures, papers and slides, run `sha256sum -c reports/presentation.sha256` from the repository root. The [study reports](reports/study_index.md) document earlier measurement stages that require public inputs.

**WSL recovery notice.** Read [host disk protection and bounded reproduction](research/storage.md) before launching batches. Use the existing project environment, live Windows guard and named stages here. The full offline driver and bulk downloads exceed current safe headroom.

## Environment

For a fresh installation on native Linux, use Bash in the repository root with Conda available. Skip creation if the dedicated environment exists. The presentation build runs on CPU.

```bash
source scripts/workspace.sh
conda env create -f environment.yml  # first use only
source scripts/env.sh
python -m pip check
python -c 'import sys, actx; print(sys.executable)'
```

Source `scripts/env.sh` in each new analysis shell. It activates the project-local `act-research` Conda environment, limits native thread pools to one thread per process and redirects caches, temporary files and HOME into the project. Use a separate shell for Git. See [environment.yml](environment.yml) and the [pinned Python packages](requirements.txt).

## Data

[Survey credits and release links](reports/data_credits.md) · [Input manifest](data/sources.json) · [SHA-256 checksums](data/checksums.json) · [Acquisition record](data/acquisition.json) · [Radio queries](research/radio_inputs.md) · [Continuation state](research/CONTINUE.md)

Raw survey files are excluded from Git. The local transfer ledger includes partial attempts. The recovered installation has exhausted nearly all of its transfer allocation. Reuse the verified files and keep the reserved WH24 pairs unopened.
