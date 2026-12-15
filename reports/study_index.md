# Study index

[Working papers](working_papers.md) · [Numerical checks](measurement_check.md) · [Presentation](act_talk.pdf) · [Handout](act_handout.pdf) · [中文讲稿](presentation_zh.md) · [Data and credits](data_credits.md) · [Analysis log](../research/log.md) · [Checkpoint](../research/CONTINUE.md)

Use this index to find a measurement, a rejected explanation or a method. The entries group related studies by question. Within each topic, later tests often revisit earlier measurements on overlapping sky. Confidence intervals and multiplicity adjustments apply to the families identified in each report. A local design written before one test can still follow exploratory work on related data.

Dates and local working status in earlier notes describe the revision at the time. The [chronology](../research/log.md) records changes of direction, numerical corrections and limitations. For current presentation values, consult the [papers and their linked tables](working_papers.md). For the original cluster studies near the end of this index, the log also gives results for analyses with no separate report.

- [Spectroscopic weights](#spectroscopic-weights)
- [Clusters and projection](#clusters-and-projection)
- [Radio selection in stacks](#radio-selection-in-stacks)
- [Filter response and sampling](#filter-response-and-sampling)
- [Radio morphology and spectral information](#radio-morphology-and-spectral-information)
- [Radio calibration and repeated observations](#radio-calibration-and-repeated-observations)
- [Source masks and temperature](#source-masks-and-temperature)
- [Galaxy pairs and survey selection](#galaxy-pairs-and-survey-selection)
- [Motions and spatial inference](#motions-and-spatial-inference)
- [Spectroscopic structure and lensing](#spectroscopic-structure-and-lensing)
- [Cluster samples and optical selection](#cluster-samples-and-optical-selection)

## Spectroscopic weights

**How much does the stack change?** The [weighting paper](completeness_paper.pdf) measures a 61.3% change with the catalogue weight, 50.3% with local completeness weights in the full sample and 44.4% under the earlier matching criteria. The [reader guide](working_papers.md) links the tables to the analyses.

**Which terms contribute to the matched shifts?** [Pairs involving C≥3](tail_composition.md) carry 75.0% of the broad y change and 71.6% of the convergence change in the same filter. Their uncertainty and the angular dependence limit physical interpretations.

**Identical angular weights on ACT y and convergence.** At 260,847 [fully cleared sites](tail_matched.md) the overall localized weighting raises y by +11.47 ± 1.56 in 10⁻⁹ and convergence by +1.229 ± 0.254 in 10⁻³. The matched test has little power to distinguish successive increments.

**The sign prediction fails on additional sky.** [In 199,930 other LRGs](tail_transfer.md), the negative broad effect of a single CIB constraint recurs at −0.446 [−0.660, −0.232]. The 2.1′ measurement of +1.34 [−0.20, 2.89] fails to establish the predicted positive sign.

**An angular sign reversal in an ACT map comparison.** [Adding a single CIB constraint](tail_scale.md) increases the response to local completeness weighting at 2.1′ by +4.13 and decreases it in the broader filter by −0.69, in units of 10⁻⁹ in y. This exploratory sign change survives simultaneous intervals over 18 contrasts.

**A common angular window changes the evidence.** At 272,246 [source-cleared LRGs](tail_window.md), a single infrared constraint lowers the two broad-window y increments by 2.43 and 2.94 in units of 10⁻⁹. The proportionality test against low-pass convergence becomes inconclusive.

**The signal in each DESI cap.** [The South Galactic Cap alone](tail_regions.md) rejects proportional y and lensing responses to completeness weighting after coverage matching. The North passes the same check with larger errors. A direct test of the regional difference is inconclusive.

**Matched ACT y and lensing change at different completeness weights.** [At identical red galaxies](tail_shape.md), the two successive increments from C=1 through C=3 are 9.22 and 78.19 in 10⁻⁹ in y, versus 3.04 and 0.38 in 10⁻³ in convergence. A projected test finds no constant scaling at 95%. Region, angular scale and map choice matter.

**Failed prediction on external lensing sky.** [Planck convergence at northern LRGs](tail_lensing.md) rises from completeness weight one to two and shows little further rise to three. The second difference is −3.53 ± 1.75 in 10⁻³ convergence, opposite the predicted sign. The test of the relative high-C contribution is sensitive to block size.

**Rare large completeness weights dominate the ACT response.** [Removing 57,351 red galaxies with C≥3](radio_tail.md) leaves 14.7% of the original shift at galaxy positions. On the same strata the C=3 to C=2 difference exceeds the C=2 to C=1 difference by 70.41 [28.55, 112.26] in 10⁻⁹ in y.

**Which LRG weights carry the change?** [The direct response by DESI tile count](radio_increment.md) declines from 19.68 in one-tile regions to 2.45 with at least four tiles, in 10⁻⁹ in y. Three groups of integer increments each contribute positively.

**Survey depth and the geography of the weighting effect.** Equalizing the fraction of sites with one or two tiles reduces the [regional LRG response gap](radio_redistribution.md) from +11.43 to +6.95 in units of 10⁻⁹ in y. The remaining difference per unit mass moved depends on the block grid.

**The local completeness response of an ACT stack.** [Upweighting crowded DESI sightlines](radio_completeness.md) moves the compensated LRG minus random y mean from +21.37 to +30.85 in units of 10⁻⁹. The fractional increase is 44.4% with pointwise limits 35.5% to 55.6%. A cross-region radio forecast has the opposite sign.

## Clusters and projection

**Changing the survey.** The [BOSS CMASS close-pair correction](lrg_boss.md) raises the aperture mean on the same ACT map. Removing positional matches to DESI and subtracting displaced controls leaves +5.67 [2.72, 8.63] in units of 10⁻⁹. The interval is simultaneous over four tests. The sky is shared.

**Changing what is observed.** In [8,633 resolved CMASS pairs](lrg_boss_pairs.md), hiding one random member and counting its neighbour twice brings the conditional root mean square error down from 3.100 to 0.399 in units of 10⁻⁹. Preferential retention can change which method wins.

**Errors in cluster redshift.** After restoring cluster neighbourhoods, [adversarial reassignment](lrg_redshift.md) of all photometric redshifts still leaves a positive separated contribution at the measured positions. The bound conditions on the cluster assignments and the observed maps.

**Comparing foreground treatments.** [No paired map difference](lrg_spectral.md) in the directional signal excludes zero on any of seven grids. Changing which apertures are available explains part of the apparent attenuation.

**A calibration that transfers better.** [Rescaling by the ACT reference amplitude](lrg_amplitude.md) lowers the largest regional error from 37.8% to 6.9%. Different catalogue uncertainties explain much of the change in this model. A significant compatible-redshift residual and a failed precision test remain.

**Two regions, opposite errors.** A [cross-region forecast](lrg_forecast.md) using cluster radius and significance predicts 101.5% of the separated-redshift y contribution when pooled. The individual regions give 130.1% and 67.8%. The pooled 20% precision test fails.

**What the angular offsets explain.** With the [same cluster and angular separation](lrg_orbit.md), reweighting at separated redshift gives +1.386 with the original apertures and +1.371 around the circles, in 10⁻⁹ y. Finer radial bins capture +0.302 of a +0.449 residual after accounting for incidence.

**Per chance alignment.** [Relative changes in the two redshift orders](lrg_relative.md) differ by 5.35 [−3.26, 13.97] percentage points. Applying average central profiles to excess counts leaves 0.459 [0.175, 0.743] in 10⁻⁹ y unexplained.

**A failed transfer to X-ray-selected systems.** Only the compatible-redshift probability change passed the four-way test around [eRASS1 clusters outside the ACT exclusion](lrg_xray.md). Restoring ACT sightlines gives positive lower limits on all four changes in samples with shared directions.

**Line-of-sight structure in the weighting response.** [ACT clusters at separated redshifts](lrg_alignment.md) inside 2.1′ contribute 1.397 [0.974, 1.819] in 10⁻⁹ to the LRG less random change. The foreground term is larger. These are sightlines through microwave-selected objects.

**Removing the neighbour and ELG cuts.** A [directly weighted stack of 1,046,609 DESI LRGs](lrg_parent.md) increases by 50.3% with local completeness weights and 61.3% with catalogue WEIGHT. The six signs transfer on the primary grid. One shifted grid gives weaker evidence for the local effect at additional redshifts.

## Radio selection in stacks

**Methods papers.** [Radio selection](radio_veto_paper.pdf) and [pixel phase in filters](act_filter_paper.pdf) examine how changes in reference positions and calibration affect a stack.

**A deficit of radio matches near DESI emission-line galaxies.** The [126″ hit rate](radio_incidence.md) is 16.845% at observed positions and 17.720% at paired 12′ offsets with identical ACT cuts. Catalogue weights reduce the difference and leave a depth gradient. The local response at survey randoms also depends on depth.

**Radio selection at two DESI galaxy populations.** On common ACT sky the forecast for the [difference of red and emission-line galaxy shifts](radio_populations.md) is +8.27. The measurement is +3.95. The error is −4.32 ± 1.29 in units of 10⁻⁹ in y. Matching the narrower overlap in redshift leaves a less precise, inconclusive result.

**Including radio brightness and multiplicity in the forecast.** The [observed change at 126″](radio_marks.md) is +2.99. The revised prediction is +6.58, down from +7.47 using only distance, all in 10⁻⁹ in y. Section 7 of the [radio selection paper](radio_veto_paper.pdf) tests the forecast in each region.

**A radio-distance model overpredicts the 2.1′ shift.** [Train on survey randoms and test across a gap of at least 28.9°](radio_transport.md). For a disk exclusion of 126″ the predicted paired change in y is +7.47, measured +2.99. The error is −4.48 with simultaneous limits −7.07 to −1.89, all in 10⁻⁹. Training uncertainty is included.

**The first 10 arcseconds.** Only 1.48% of the selected galaxies have a [radio catalogue entry within 10″](radio_central.md). This first selection changes the paired aperture contrast by −5.12 ± 0.37, followed by another −3.71 ± 1.13 at the larger radii in units of 10⁻⁹ in y. The two contributions have an uncertain difference.

**Match the cluster exclusions on the reference sky.** The [2.1′ radio residual](radio_symmetric.md) changes from +6.67 ± 1.01 when only galaxies must avoid ACT clusters to +2.99 ± 0.98 when both populations must. In the west it is +2.13 ± 1.40 after also excluding X-ray clusters. The aperture effect survives both cuts. All values in 10⁻⁹ in y.

**Separate the microwave aperture from the radio cut.** At fixed radio selection the [paired residual falls by 9.05 ± 1.72](radio_scales.md) in units of 10⁻⁹ in y as the aperture grows from 1.2′ to 2.4′. Conditional sampling of small matched groups accounts for a part of the original 2.1′ residual.

## Filter response and sampling

**Testing an exact angular cutoff.** Only 15 of 2,205 [original strips](act_filter_precision.md) rule out a degree-4,000 trigonometric polynomial with one final binary32 rounding on the smoothest y product in the first test. The second finds none. A shorter difference formula does rule it out at both peak interpolation errors. This tests a strict numerical idealization of an approximate angular response.

**Hiding pixels to test the grid result.** Withholding [3.18 million native pixel samples](act_filter_interpolation.md) on the smoothest map gives errors below 7.5% of the smaller adverse threshold. Two disjoint row sets recover the same phase dependence. The [methods paper](act_filter_paper.pdf) includes the tests in Appendix A.

**Correlated weights in a stack.** On [28,273 fixed ACT backgrounds](act_filter_stack.md), allow any mixture of independent marks and bands of constant angular power starting at degree 32 or higher, at least an octave wide. The [worst variance bound](act_filter_tail.md) over arbitrarily high degrees is 0.7284 times the aperture value for the primary comparisons. Very large angular scales and narrow spectra under sky cuts give counterexamples.

**A 5% limit on response change.** With a [continuous angular constraint](act_filter_robust.md) at every observed position, spatial upper limits for calibrated power ratios are 0.661–0.730 on standard y and tSZ-deprojected temperature. Doubling the input width erases the gain in temperature. On the smoothest product the power advantage disappears when preserving the modeled response.

**A grid shift at fixed ACT sky position changes the result.** For the [fitted filter on the smoothest product](act_filter_alias.md), 75–77% of the mean square across eight row shifts comes from variation with sampling phase. The disk and ring give about 1%. Fourier integrals of the sampled normalization matrix predict the oscillation for a modeled source.

**A finite angular band reverses an apparent gain.** The [matched filter test](act_filter_band.md) still favors the fitted estimator for standard y and tSZ-deprojected temperature. For the triple-deprojected map, the calibrated power ratio rises from about 0.001 to 25–31 in a sharp 4,000 model. The response can even change sign within a pixel.

**ACT background power falls at a matched local beam response.** On [28,273 held-out offset positions](act_filter.md) the new filter reduces mean square by 37–39% for y and 50–51% for tSZ-deprojected temperature relative to a 2.1′ aperture. Finite width changes can suppress signal as well. The nominal Gaussian test alone does not establish a photometric gain.

## Radio morphology and spectral information

**Ambiguous radio fits limit the ACT forecast test.** In a [sample selected before looking up the first epoch](racs_affine.md), 270 ambiguous fits among 7,847 objects are enough to make both worst-case tests fail. On usable entries a gain even at offset positions largely vanishes after a separate intercept fit.

**Measurement errors can mimic both ACT forecast diagnostics.** A [stationary noise bound and coupled-error test](racs_prediction_noise.md) separate flux fitting from prediction. With intentionally correlated measurement errors, two of 64 mock populations reach the observed northern weight and both gains. Local noise at the assumed levels reaches none. These synthetic alternatives do not identify the error law.

**A sharp limit links radio peak weighting to flux-ratio noise.** For a [free elliptical Gaussian fit](racs_gaussian.md), the variance-minimizing log peak weight is at most 1.10355 with Gaussian covariance. Other stationary spectra allow much larger weights at low ratio variance. A ring gives 1.85135. The general joint limits require good sampling, and a forecast weight has a different interpretation.

**Replacing low-band integrated flux with the peak helps ACT predictions.** [Paired band tests](racs_peak_bands.md) give uncertain evidence for dominance over the upper band. The role of the peak versus integrated spectrum changes when using earlier telescopes for the baseline. Extrapolation learned from the north has no clear advantage over peaks in the south.

**Radio peak color improves ACT mask forecasts.** Adding the [difference of peak and integrated spectra](racs_peak.md) reduces held-out log loss by 2.42% and 1.52% on two ACT regions. Two peak measurements alone also beat two integrated fluxes in both regions. Additional gain over second-epoch controls is uncertain in the south. Shared flux errors are a competing explanation.

**Anisotropy at fixed radio size gives mixed results.** Among [steep resolved sources](racs_anisotropy.md), the ACT excess falls 0.61 [0.18, 1.04] pp per 0.02 increase in corrected radio shape amplitude. The flat test fails. Requiring nonnegative source shapes and a classification stable at all beam angles broadens both intervals to include zero.

**ACT matches show no clear extra agreement in radio direction.** At similar radio flux, spectrum and code among [resolved flat-spectrum sources](racs_repeat_act.md), the locally corrected difference is +0.041 [−0.142, 0.223]. ACT matches look less elongated at the second epoch in an exploratory comparison. Balancing apparent size attenuates that difference.

**Individual directions repeat across ASKAP epochs.** In [pairs of weakly elongated low1 sources](racs_repeat_axes.md) classed as resolved at low2, cross-epoch alignment exceeds a nearby-object comparison by 0.221 [0.116, 0.327] for flat spectra and 0.329 [0.280, 0.377] for steep spectra. The second beam matters, and the flat result relies heavily on code M. Both observations use the same telescope.

**Disjoint references remove a false correlation and suppress broad sky modes.** On [74,089 radio pairs](racs_axis_split.md), local correction using separate sets of sources takes alignment from 0.46077 to 0.00868. Reusing references produces 0.11261 even for random directions. Only 0.52% of the uncorrected response to an additive ℓ = 20 signal remains when both targets and references see it.

**Faint radio directions align across catalog tile boundaries.** In [12,977 disjoint radio sources](racs_tile_axes.md), the mean alignment is 0.439 within tiles and 0.411 across. The difference narrowly fails the primary test. Shuffling within 1° bins reproduces most of both measurements. Catalog angles of barely resolved objects can carry strong local structure.

**Nearby catalog axes share a direction.** In 200 sources with a compact 20 GHz counterpart, [disjoint pairs of radio positions](racs_pair_geometry.md) give no preferential displacement along the measured major axis. The axis itself correlates with the ten nearest comparison sources at +0.338 [0.251, 0.425] in mean cosine of twice the angle difference. Survey systematics are a concern.

**Low-frequency extension can mark a compact high-frequency counterpart.** Among flat spectra, [documented compact 20 GHz matches](racs_at20.md) rise from 7.72% to 11.30% at comparable measured radio spectrum, brightness and code. The difference is +3.58 [0.58, 6.57] pp. Accounting for missing visibility data and finer beam controls weakens the inference. Most of the corresponding ACT and SPT differences occur outside AT20G.

**The forecast overpredicts southern detections.** The [fixed northern model](racs_width_transfer.md) overestimates the ACT and SPT rates in flat spectra by 7.53 and 16.66 pp. Continuous radio size lowers the average log loss in this group in both tests. Both intervals include zero and most of the total gain comes from sources with neither match.

**Continuous radio size improves one held-out mask forecast.** At 1,359 flat-spectrum sources, a [continuous size measurement](racs_boundary.md) reduces ACT log loss by 4.09% over a model with spectrum, brightness, epoch change and other controls. The flexible variant and the Brier comparison remain uncertain. Local windows cannot establish a jump at the resolution boundary.

**Resolution and millimeter selection across instruments.** With a new radio spectrum, [ACT south and SPT-SZ](racs_mid_replication.md) both give larger absolute match contrasts for flatter sources. [Common within-bin odds](racs_mid_odds.md) can account for much of the difference. The same sources carry most of the signal, with 530 of 560 SPT matches also seen in the ACT mask on shared sky.

## Radio calibration and repeated observations

**The mask difference concentrates in flat spectra.** Within [shared bins of brightness, spectrum and source code](racs_resolution_cells.md), resolved sources have +17.31 pp more excess ACT center matches for flat spectra and +0.87 pp for steep spectra. The contrast between them is +16.43 [3.53, 29.34] pp. Using two older radio surveys gives a weaker, uncertain result.

**Resolution and radio color change ACT selection together.** [4,880 additional matches](racs_resolved.md) give an unexpected +2.36 [0.84, 3.89] pp excess at fixed measured color and brightness. The paired survivor y difference is small and uncertain. [Two-band predictions](racs_resolved_transfer.md) carry over to a second group, with limited evidence for a benefit from separate fits.

**A point model predicts the aperture color slope, with substantial uncertainty.** The [standard y slope](racs_modes_transfer.md) is −0.719, compared with −0.736 projected from a narrower angular band. The spatial ratio interval [0.27, 2.43] allows large mismatches. Both temperature ratios are unbounded.

**Radio color and ACT y on the same angular scales.** [Compensated spherical filters](../research/racs_modes.md) concentrate at least 99.89% of their energy in each requested multipole band. [On 2,607 objects](racs_modes.md), standard and CIB-deprojected y both have negative color slopes in the middle band. None of three paired comparisons between maps and scales resolves a difference.

**Two radio frequencies improve prediction of ACT y across sky directions.** On [3,685 retained sources](racs_survivor_pivot.md), the held-out mean squared error falls 2.76% against 887.5 MHz alone and 1.41% against 1400 MHz alone. The latter gain is unresolved for contiguous test regions. [Ranking by predicted ACT mask matches](racs_survivor_score.md) has no clear advantage over excluding equally many bright radio sources.

**What survives ACT source selection?** In [7,989 retained ASKAP pairs](racs_survivor.md), all four intervals for the dependence of paired y or temperature on the radio change span zero. [Adding the 1.4 GHz measurement](racs_survivor_spectrum.md) shifts the northern y slope by +0.232 [+0.164, +0.300] in 10⁻⁶ per 0.10 of absolute log change. The fitted slope after adjustment is +0.008.

**One Gaussian width fails to describe the excess radio scatter.** A [comparison using the empirical distribution of other radio sources](racs_broadening.md) finds positive curvature in both ACT regions. Transferring a two-scale model reduces point errors over the separation curve but misses some individual metrics. [Independent-source and shared-field variance](racs_field_moment.md) remain difficult to distinguish.

**The radio excess survives arbitrary field-wide flux shifts at fixed membership.** [Comparing sources in the same pair of fields](racs_dispersion.md) gives extra absolute log-ratio distances of 0.0494 [0.0302, 0.0686] and 0.0501 [0.0269, 0.0732] for ACT. A Gaussian model matches the mean distances but severely underpredicts large differences among controls.

**An older frequency substitutes for part of the second-epoch information.** On the same 2,826 sources, adding 1400 MHz and related spectral terms to a model with 843 MHz reduces the [incremental ACT forecast gain from the size of the ASKAP difference](racs_increment.md) from 19.90 to 3.74 thousandths of a nat per source. The planned two-region predictive replication fails in the north.

**Two radio epochs identify a microwave-selected population.** At comparable brightness, larger 887.5 MHz differences predict more [ACT source-mask centers](racs_epochs.md) for both brightening and fading sources. The [earlier South Pole Telescope catalog](racs_spt.md) gives an excess of 22.3 [12.6, 32.1] and 9.0 [5.3, 12.8] percentage points per 0.10 in absolute local log difference. Shared objects dominate the overlap. Two epochs cannot establish intrinsic variability.

**Radio measurements help diagnose an ACT prediction error.** An [offset learned outside the test directions](radio_act_transfer.md) brings average center probabilities closer in both strips. The spatial intervals for individual log-score gains and the projected intervals for changes in absolute mean error all include zero.

**Radio calibration changes a geographic selection bias.** The [ACT prediction experiment](radio_act_phase.md) finds inconclusive gains on the opposite strip but a weaker pointing dependence at fixed spectral index. [Inverting the selection](radio_act_inverse.md) gives an equivalent log flux slope of −0.0615 per deg². Comparing labels on 5,245 identical positions largely recovers a radio-only term by construction.

**A third telescope locates the repeating radio signal.** [SUMSS relative to RACS](racs_compare.md) shows flux-ratio decreases of 5.6% and 3.0% across the central 80% of a signed pointing pattern, with westward position shifts in both regions. On [reserved southern sky](racs_transfer.md) the neighboring coefficient reduces log flux and west position residual mean squares by 1.34% and 3.31%. A northern control fails to improve. The calibrations share inputs.

**Survey number counts register a relative radio asymmetry.** A [mirror test](radio_mirror.md) without matching sources gives −3.60% [−6.44%, −0.68%] in the SUMSS to NVSS count ratio per deg² of the signed pointing pattern. [Shared objects](radio_mirror_checks.md) explain the precision of the difference. Individual surveys do not establish an absolute effect.

**A radio survey pattern shifts the apparent spectrum.** The [broad declination trend](radio_gradient.md) survives within individual images. The [original pointing design](radio_pointing.md) predicts both uncertainty and flux measurement. A [reflection test](radio_parity.md) on 6,120 separate fainter pairs finds a 4.5% change in the observed flux ratio across the central 80% of the template. A lower-latitude check is inconclusive. No flux correction applied.

**Two radio frequencies reveal strong selection by ACT.** At comparable 1.4 GHz flux, [flatter 843–1400 MHz spectra](radio_spectrum.md) predict 36.7 and 28.1 percentage points less local source-mask clearance in two strips. [Fainter components and model disk deletion](radio_fainter.md) confirm selection and isolate shared coverage. Evidence for a y slope in the fainter group is strongest in the southern strip.

## Source masks and temperature

**ACT mask selection varies with local aperture RMS.** A 25% RMS increase corresponds to a [3.56 percentage point rise](radio_scatter.md) in bright relative to reference NVSS clearance. The change persists after two offset tests. [Predicting the surviving flux distribution](radio_dilation.md) improves slightly on withheld sky. A simple shift overestimates bright-end clearance and the SUMSS exponent is poorly constrained.

**Testing a radio calibration on withheld flux ranges.** [Matching faint and bright NVSS stacks](radio_cost.md) reduces all six intermediate-flux point errors at a control RMS cost of 0.358 μK at 2.1′. No interval establishes accuracy within 0.10 μK. [Regional extrapolation](radio_declination.md) changes the sign of the errors, with uncertainty sensitive to the sky partition.

**A map change reverses the radio aperture mean.** At 16,048 bright NVSS components, the [paired ACT temperature](radio_blackbody.md) at 2.1′ goes from +4.006 to −1.409 μK when switching to the tSZ-deprojected map. A [predictor using two standard maps](radio_predict.md) halves the RMS error on control positions but still misses 1.189 ± 0.067 μK at these components.

**Spatial uncertainty in the radio trough.** The [count-weighted sky test](radio_parent.md) allows an unknown common fluctuation within a region. With all 21,114 bright NVSS components, the [six-grid sign interval](radio_envelope.md) for the 1.796 μK trough is [0.624, 2.947]. A conservative Gaussian interval includes zero. Smooth correlations spanning the tested partitions can invalidate the sign bounds.

**A radio-centered temperature minimum off center.** At bright components in the ACT thermal-SZ-deprojected product, the [reference ring alone cannot explain the negative aperture](radio_shell.md). [Searching all radial pairs](radio_shape.md) gives a temperature trough at intermediate radii. It persists across wider sky blocks in NVSS. SUMSS loses the lower bound at 24°.

**Radio brightness and compensated temperature.** In the [ACT DR6.02 tSZ-deprojected map](radio_direct.md), the paired 2.1′ aperture at NVSS components changes from +0.391 ± 0.038 μK below 5 mJy to −1.437 ± 0.123 μK at ≥50 mJy. Southern SUMSS bright sources give −1.387 ± 0.146 μK. Both bright means are consistent with zero at 1.2′. Strong ACT selection limits the interpretation.

**Southern sky replication.** On [uniform sky positions in SUMSS](radio_uniform.md), a radio veto in the disk raises the ACT y stack by 17.77 ± 0.49 and moving it to the ring lowers it by 11.17 ± 0.35 (10⁻⁹). A [count covariance model](radio_count.md) follows both changes. Its accuracy is [sensitive to strong peaks and rare source counts](radio_uniform_method.md) near ACT clusters.

**Why the sign changes near ACT clusters.** A disk veto relative to a ring veto gives −61.8 ± 8.7 at [75,092 nearby LRGs](radio_cluster.md). The [same-center angular experiment](radio_rotation_method.md) resolves a radial contribution of −101.1 ± 7.4 and a positive remainder of +39.4 ± 4.8, in units of 10⁻⁹. X-ray centers without ACT counterparts have a different response.

**A radio cut can produce an ACT y stack at random positions.** At 2.1′ the [change at survey randoms](radio_random.md) is +24.2 ± 0.6 in units of 10⁻⁹, close to the [galaxy increase](radio_aperture.md) of +21.6 ± 1.5. The [paired test](radio_veto_method.md) leaves −2.6 ± 1.4. The residual varies with aperture radius.

**How much radio flux survives the ACT aperture cut?** [Reciprocal optical matches](companion_retention.md) remain more common in close-redshift environments. Both populations retain about 86% of their matches. Their retained share of 1.4 GHz flux is smaller and particularly [sensitive to bright sources](companion_retention_method.md).

**Does galaxy environment predict ACT mask loss?** In [838,707 matched DESI galaxies](companion_mask.md), a neighbor close in redshift predicts more NVSS coincidences. The two tests of pixel and aperture loss are inconclusive. A small difference in associations with subtraction centers depends on the [size of sky regions](companion_mask_method.md).

**Do exterior predictions transfer to a second set of ACT masks?** The [one-axis test](microwave_axis.md) finds no predictive improvement on 6,194 distinct fields. A [mirror-pair estimator](microwave_reflection.md) tests circular residuals directly on unmasked pixels.

**Does the association reach unmasked pixels?** [Complete exterior rings](microwave_exterior.md) contain a weak directional signal, especially at 4–5′ in a difference of y maps. The original model gains little in one test region and loses in the other. [Checks against radial offsets and shuffled labels](microwave_exterior_method.md) qualify this result.

**How much can a single sky location reveal about a source mask?** The [four-way assignment test](microwave_label.md) predicts a mask position from gradients at one common coordinate. [Uniform-source simulations](microwave_label_checks.md) recover extra information from three maps even when a source was added to temperature alone.

**Where does the ACT temperature gradient reverse?** The [apparently displaced sample splits in two](microwave_orientation.md). Temperature fits recover [three geographic transitions](microwave_geography.md) near those in the mask counts. Measuring at a [shared grid corner](microwave_corner.md) suppresses the directional mean and exposes an ambiguity in the interpretation.

**What does the microwave dipole locate?** The [temperature center](microwave_shift.md) shifts by about six coordinate arcseconds at selected holes without a low-frequency radio match. [Counterexamples and an internal reference test](microwave_superposition.md) show why this cannot calibrate a physical offset on its own.

**What remains at ACT source positions?** An [axis-aligned temperature dipole difference](microwave.md) of 3.00 ± 0.25 μK is concentrated at holes [without a low-frequency radio match](microwave_radio.md). A [finite-sample sensitivity test](microwave_bounds.md) bounds how many adversarially chosen false matches could defeat the observed signs. The unmasked exterior also has a gradient that depends on component separation.

**Does the three-pixel signal appear in the radio sky?** The [external positions](radio_external.md) show much weaker structure than the ACT labels. A [local flux contrast](radio_flux.md) in NVSS depends on separation and lacks clear replication in SUMSS. Simulated contamination can mimic the contrast.

**Which ACT subtraction holes trace radio sources?** [A three-pixel pattern](lattice.md) splits single holes into groups with 1.76 and 1.79 times as many excess radio counterparts per hole in [two separated radio surveys](radio.md). [The periodic part](lattice_model.md) has a smaller positive response of its own. [Independent checks](radio_validation.md) show why a simple two-population interpretation is risky.

**Are adjacent subtraction disks independent?** [Absolute X-ray phases](registration_phase.md) align with the separating pixel boundaries. A noisy two-measurement model reproduces the sign. [Geographic offsets](registration_geography.md) help on withheld western X-ray regions but fail to improve eastern optical matches. A separate integer-period scan reveals a three-pixel pattern.

**Where should we look for a counterpart to an ACT exclusion?** A [two-axis half-step translation](astrometry.md) increases a position-sensitive match score for red galaxies by a factor 1.90 [1.63, 2.28] on sky disjoint from the X-ray discovery area. [A separate WCS check](astrometry_method.md) verifies the positions. The original directional narrowing prediction was inconclusive, and a single half step leaves geographic residuals.

**What can we recover from ACT source masks?** [Every failed pixel](exclusion.md) is reproduced by 63,227 subtraction and 1,792 inpainting disks. A [matched lower bound](exclusion_method.md) proves minimality under a spherical grid model, even with a free scale per mask. [The 260 kB record](../results/exclusion_centers.npy) preserves both images. Source multiplicities remain uncertain.

## Galaxy pairs and survey selection

**Is there a 4° ring?** [A two-dimensional scan](direction.md) finds the western discrepancy along the right ascension axis. Averaging the other 43 axes outside ±7.5° gives −0.003 ± 0.049 per thousand. This feature was selected in earlier work.

**Which clusters carry the discrepancy?** [A detection-by-detection analysis](detector.md) locates most of the 4° effect in a positive residual before the strict cut. It persists when the requirement of enough centers for every displaced mask is removed.

**Does the discrepancy recur at new positions?** [Moving the tag across 247 positions](sweep.md) locates a trough near ±4° in western right ascension. The mean at 60 more distant positions is consistent with zero. [Conditioning on the earlier extreme](sweep_selection.md) can nearly force their apparent difference.

**What if we hide the direction to each cluster?** [Averaging the mask over circles](circle_bearing.md) predicts 0.948 [0.7995, 1.1659] of a measured selection effect. [Exact spherical arcs](circle_method.md) reproduce its redshift dependence. An [audit of an extreme discrepancy](circle_search.md) shows the influence of the geographic grid.

**Can a selection effect pass two redshift checks?** [Moving ACT source masks](mask_translation.md) recovers a loss of tagged cluster signal specific to close spectroscopic pairs. [Crossing 49 combinations](translation_method.md) isolates a dependence on reusing the mask. An [aperture correction](periodic_caps.md) has little impact on the audited tables.

**Can a sky cut select which galaxy systems contribute?** [Raising coverage from 80% to 95%](coverage_gate.md) cuts the ACT cluster response to spectroscopic pairs by 24% [11%, 38%] in common regions. The change is concentrated near source masks. [All orders of imposing the cuts](coverage_method.md) and a population comparison expose a geometric ambiguity and sensitivity to region size.

**How far can uniform incompleteness move the prediction?** [Correcting for up to half the galaxies missing at random](sensitivity.md) moves the common-profile share of the ordinary ACT signal from 26.8% to at most 28.5%. [Bounding the response](sensitivity_method.md) also exposes how a near-singular fit can reach a target for the wrong reasons. A stricter sky cut leaves the discrepancy inconclusive.

**Can correcting for missing galaxies make a prediction worse?** [A measured test on the ACT footprint](inverse.md) finds that a one-sided correction can be over ten times less accurate. Correcting [both training and projection](inverse_method.md) improves ordinary-y accuracy under known independent losses. The direct 1% equivalence tests remain inconclusive. [Checking which galaxies can enter each region](inverse_overlap.md) improves a separate validation of numerical bias.

**Can a stable prediction hide missing sources?** [Randomly keeping half the galaxies](member_thinning.md) retains 97% of the predicted pair signal if both calculations use the same half, compared with 57% for independent samples. An [exact calculation](member_thinning_method.md) explains the cancellation. [Changing only the fitted radius](member_support.md) reverses its sign even for a sky made of identical disks.

**Why can survey weights help predict the ACT map?** [Local completeness and close companions](member_marks.md) raise the predicted fraction of a signed pair signal to 63% [47%, 93%]. [Two decompositions](member_marks_method.md) locate the gain. A [missing-source calculation](member_selection.md) shows why a pair residual can have either sign even at equal brightness.

**Can single galaxies predict the pair signal?** [A geographic transfer test](member_profile.md) predicts 27% from common profiles and 45% if survey weights affect their amplitudes. The [derivation and simulations](member_profile_method.md) show why a residual does not identify intergalactic gas.

**Why do two microwave products disagree?** A [spatial and angular test](pair_spectrum.md) predicts most of the low-redshift difference from a shared temperature fluctuation. [Exact pixel weights](pair_spectrum_method.md) reproduce the galaxy-pair signal and show why a subtraction can also remove real associations.

**What survives subtraction of ordinary galaxy associations?** [A three-point measurement with DESI pairs and ACT](pair_field.md) finds a broad excess localized in redshift space, weaker results with stricter coverage and a spectral discrepancy. [The estimator and counterexamples](pair_field_method.md) explain how individual members of clustered pairs can generate such a signal.

**Is a central galaxy necessary?** [At synthetic sky positions](random_radius.md) the microwave profile still follows the spectroscopic aperture. [Matching neighbor counts](radius_balance.md) removes most of the extra broad response at galaxy centers. [Continuous weighting](radius_depth.md) separates this change from matching the line-of-sight geometry and bounds the remaining difference.

**Which distances carry the microwave association?** [An exact split into radial layers](radius_layers.md) quantifies the contribution of neighbor counts and mean positions and tests the remaining variation within each layer.

**Does the signal follow a radius chosen by the observer?** [Moving the optical boundary](moving_radius.md) tests three spectroscopic radii against three microwave radii at fixed galaxy centers. [A test across all scale contrasts](moving_direction.md) checks whether a single radial shape can explain the change and where uncertainty estimates fail.

**How does optical selection affect a radial profile?** [Galaxy and cluster measurements](radial_response.md) show fewer redshift-compatible ACT cluster pairs at intermediate radii as the spread of neighbor distances rises. [An exact annular response](radial_method.md) predicts the optical pattern. Fixed-direction controls have additional residuals.

**Do neighbor distances add information?** [ACT and X-ray measurements](cylinder_shape.md) show how much the microwave association depends on the inner 3′. [Finite-count geometry](slice_shape.md) gives exact conditional moments and tests where the reference model fails.

**Which neighbors carry an ACT signal?** [A spectroscopic label split](velocity_square.md) finds a concentrated same-neighbor association with Compton y. [An optical interaction](square_gain.md) explains why the distinct-neighbor estimate depends on the treatment of sky areas.

## Motions and spatial inference

**Regional inference.** [A failure of fixed-error sign maxima](regional_errors.md) gives an exhaustive counterexample on ACT sky controls, rechecks the earlier families and measures sensitivity to skewness and shared sky. [A prospective error check](regional_floor.md) predicts a minimum false alert rate under stated noise models from the survey weights.

**Magnitude and mask selection.** [A continuous foreground bound](even_bound.md) tests whether a signed association can come from a smooth dependence on the size of the motion estimate. [Rotated masks](mask_orientation.md) check how eligibility for displaced controls affects even the central measurements.

**Local angular comparisons.** [Nearby sky, distant redshifts](angular_pair.md) tests a microwave temperature slope with 3.87 million LRG pairs. It shows how shared galaxies can produce five times the nominal family error rate and where short angular waves survive.

**Angular foreground sensitivity.** [How local can a contaminant be?](patch_velocity.md) gives a minimum-amplitude angular explanation for three initial measurements and shows that the full LRG slope survives exact local subtraction. Short angular waves remain a vulnerability.

**Distant structure and ACT temperature.** [Exchanging the density and temperature tracers](shell_motion.md) gives positive small-aperture slopes that share information with the original motion proxy. [A quadratic correction for redshift imbalance](shell_selection.md) succeeds on two northern samples and fails on high-redshift red targets even after reassigning their distances.

**Direction and strength.** [Does galaxy temperature follow the strength of a signed velocity estimate?](velocity_magnitude.md) includes common-support displacement controls, individual-galaxy adjustment for survey selection, and simulations of coherent sky errors.

**Velocity and temperature.** [Do velocity weights change the shape of the ACT temperature profile?](velocity_shape.md) tests the response across five apertures and two maps, quantifies limited power, and constructs a foreground counterexample.

## Spectroscopic structure and lensing

**New analysis.** [Local DESI completeness weights and CMB lensing](completeness.md) includes the recovered gradient experiment, polarization checks, a Planck prediction on separate sky and tests with spectroscopic tracers.

**Independent pair projection.** [How much redshift agreement is expected?](pair_projection.md) compares the optical residual to a two-pair model, shows its sensitivity to northern depth and records the ACT pressure nulls. [Recovery and continuation state](../research/CONTINUE.md).

**A selection effect in redshift signs.** [Do two differences point the same way?](disjoint.md) compares two sky areas, tests projection and joint cuts, and measures pressure at the four positions.

**Four spectra at a time.** [Quartet shape and angular pairing](quartets.md) tests how often nearby sky positions agree with redshift pairs, bounds departures from a Gaussian model and reports which optical predictions transfer. Conditional ACT pressure tests are inconclusive.

**Width of galaxy associations.** [Pressure and cluster incidence at fixed companion counts](width.md) includes an unsuccessful northern X-ray test and the effect of adding spectra from a second survey.

**Galaxy companions.** [Conditional pressure and lensing measurements](companions.md) hold projected galaxy counts fixed and test the added information in redshift associations using CMASS and two DESI samples.

**Foreground test.** [Predicting lensing with lower-redshift galaxies](foreground.md) compares spatially separated calibration and direct measurements at DESI positions. It includes spectroscopic line and position tests.

## Cluster samples and optical selection

**X-ray structure.** [Cluster shapes and projected pressure](findings.md) follow the X-ray and microwave moments through photon splitting, [crowded fields](../research/crowding_plan.md), [overlap](../research/projection_plan.md) and circular-superposition controls. The observed asymmetries have more than one interpretation.

**Gas between groups.** After subtracting a geographically predicted catalogue contribution, the [pair contrast](bridges.md) is (2.55 ± 1.43) × 10⁻⁸ in y. Its nominal 95% interval includes zero. The [model checks](../research/model_tests_plan.md) and [stack design](../research/stack_plan.md) address contamination from the endpoints.

**Selection in the optical catalogue.** A [coordinate boundary in WH24](selection.md) motivates a test that excludes two regions around the endpoints. The residual pressure contrast is inconclusive.

**Neighbours and radius (M).** The [matched neighbour test](../results/neighbor_stats.csv) fails to resolve a central pressure difference. In a separate declination range the [radius check](../research/radius_plan.md) recovers a [1.15% interaction in the catalogue radius](../results/radius_marks.csv) with angular and redshift separation.

**Optical predictors (N–O).** The [optical mark](../research/mark_plan.md) predicts [filtered y](../results/mark_stats.csv). A [higher-redshift check](../research/member_plan.md) finds positive [member-count slopes for both y and lensing](../results/member_primary.csv). The association with declination motivates displaced-sky tests.

**Optical mass and member count (P).** A [single optical index](../research/index_plan.md) is a poor joint description in the [long angular band](../results/angular_primary.csv) at higher optical mass. See the [angular matching](../research/angular_plan.md) and [source-mask](../research/source_plan.md) designs, and the failed replication in U below.

**Line-of-sight extent (Q–R).** The [redshift comparison](../research/redshift_plan.md) and [spectroscopic centring test](../research/center_redshift_plan.md) lead to [different northern results](../results/los_primary.csv). The [transfer design](../research/los_plan.md) changes both region and sample. The [background edge](../research/radial_plan.md) falls short of the [three corrected tests](../results/radial_primary.csv).

**Apertures (S).** In a sample of 113,220 systems, 38.5% of the [membership jump](apertures.md) in spectroscopic counts inside a normalized redshift separation of 0.05 comes from separations of 0.01–0.05. The corresponding ACT contrasts are inconclusive.

**Optical prediction (T–U).** The [constrained predictor](../research/response_plan.md) has a [positive association on other sky](../results/external_primary.csv) under the [transfer protocol](../research/transport_score_plan.md). The [lower-mass replication](../research/spectral_plan.md) fails to reject a [common optical direction](../results/spectral_primary.csv) in any primary band.

**Fixed member count (V).** At equal candidate counts the [higher optical mass](rankings.md) has higher compact y and lower long-scale convergence in the main sample. [Projection counterexamples](../research/optical_model_plan.md) limit the interpretation.

**Spectroscopic selections (W).** Several [spectroscopic samples](../research/conditional_spectra_plan.md) show [annular count differences](../results/conditional_primary.csv). The [red versus emission-line comparison](../research/tracer_ratio_plan.md) is inconclusive after [matching the optical support](../results/tracer_comparison.csv).

**Planck (X–Y).** [On sky beyond ACT](planck.md), long-wavelength Planck convergence again decreases with ranked optical mass at a common member count. Reverse rankings and comparisons on overlapping sky show different sensitivities to the mask.
