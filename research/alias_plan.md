# Z9 · Are spectroscopic line errors a viable explanation?

13 December 06:03 UTC. Following Z8. The [DR1 ELG systematics study](https://arxiv.org/html/2405.16657v2) describes sky residuals near 1.32, overlaps in a single observed spectrum, occasional aliasing of Hα as [O II] and other catastrophic redshift errors. Repeat spectra may miss consistently wrong redshifts. [Spectroscopic self-calibration methods](https://academic.oup.com/mnras/article/526/1/820/7274146) make use of redshift correlations. Our problem concerns a *marked* optical covariance in a galaxy–CMB-lensing measurement. A narrow line test does not detect every kind of bad redshift.

## Z9a · A separation fixed from atomic wavelengths

The [SDSS vacuum line positions](https://classic.sdss.org/dr7/algorithms/linestable.php) give an [O II] midpoint of (3727.092+3729.875)/2 Å. If a line of rest wavelength λ in a CMASS-redshift spectrum is fitted as [O II], its nominal ELG redshift satisfies

$$
1+z_E = (1+z_F)\lambda/3728.4835.
$$

| Candidate λ (Å) | Nominal $z_E$ for $0.43<z_F<0.70$ |
|---|---|
| Hβ 4862.68 | 0.8650–1.2171 |
| [O III] 4960.295 | 0.9024–1.2616 |
| [O III] 5008.240 | 0.9208–1.2835 |
| Hα 6564.61 | 1.5178–1.9931 |

Use **1.35 < z_E < 1.47**. The nearest boundary is over 5,700 km/s in c Δln(1+z) from any of the four intervals, leaving room for the component separation of [O II], typical velocity offsets and modest redshift uncertainties. This also avoids the sky feature near 1.32. It does not protect against arbitrary aliases or blended sources. This is a nested test, following examination of the parent and some broad-bin optical results. Repeat the exact Z8 grouping with the new truncation and minimum 300 per accepted cell, checking the identity in each retained stratum and the coverage rule on the existing grid.

- Test the **center-only projection** of the completeness mark on CMASS count features against center convergence. Test positive in ACT baseline, ACT polarization and exterior Planck MV, Holm over three one-sided predictions. Include control and null channels, the corresponding 6° and 18° refits, and an exclusion of the inner 5′. Also test the three corresponding raw conditional changes in paired convergence in their own one-sided family. Record the Z8a opposite-grid forecast as a diagnostic. Give counts and errors even where underpowered. The nested sample is part of the original discovery data.
- Measure the pre-existing Z5b 3–10′ optical statistic on this slice without the map masks. Compare with all eligible 1.2–1.6 ELG, with 1.31–1.33, and with the intervals where one of the four lines can be aliased into the reported redshift range. Check the center mark on raw optical counts for the low-redshift LRG control population if useful.
- Validate on the independent rest-wavelength bounds, catalog filters, and prior full-sample diagnostics. Use the retained grid and only new regional moments.

## Z9b · Narrow spectroscopic correlations

The parent high-z sample remains informative for how large a narrow alias could be. Use the same four vacuum wavelengths. For every DESI ELG (1.2–1.6) and foreground tracer pair compute $v=c\ln[(1+z_E)3728.4835/((1+z_F)\lambda)]$ with c = 299792.458 km/s. The density statistic compares $|v|<800$ to $1250\le |v|<2050$ km/s with equal total log-width, assigning +1, −1 and 0 elsewhere. These are local contrast windows, not inferred peculiar velocities. Use an ELG for a given line only when its implied foreground redshift and the full side windows are within the reference bounds.

Use DESI LRG at 0.4–1.1 as a well-sampled reference, independently check SDSS CMASS 0.43–0.70 combined with DR16 LRG above 0.70 and below 1.00 as a contiguous spectroscopic reference. The latter has a change of selection at 0.70. Within each reference use standard survey weights without FKP. Keep each reference separate. Use the Z5b full-coverage exact conditional marks on all high-z centers, enforcing the 300 minimum before window selection. Restrict the marks by line eligibility without creating new groups for each line. This permits comparisons to the total signed foreground count on exactly the same high-z sample. No inference of an interloper fraction from amplitudes alone.

For the first test use 1′–10′ minus 15′–24′ with spherical area normalization. Test for a positive narrow excess in unit-weight ELG × DESI LRG counts in a family of four one-sided tests, one per line. Test the marked numerator for either sign over the same four as a separate family. Repeat as two separate confirmatory families with the joined SDSS catalog. Report block t statistics, Holm adjustment and leave-one sensitivity. Examine 3–10′, <1′, 1–3′, unit reference weights, sideband shapes, sky splits and nearby shifted line ratios as diagnostics. Negative or imprecise results alone cannot rule out spectroscopic error. Check narrow peaks with shifted-window or catalog randomizations and injected catalogs. For CMASS alone record the effect on the broad Z5b denominator and sensitivity to removing all close redshift coincidences for these aliases. Because a genuine line confusion or a blend can also be correlated with foreground density, the result is a stress test of a proposed explanation, without attribution to a specific instrument or population.

### Scale of the pair tests

The native counter summaries exist. Only group eligibility counts inspected. Use the same scale for narrow and broad angular contrasts as in Z5b. Divide the aggregate narrow numerator by the total area-scaled outer count of the **whole** high-redshift sample for that reference, including lines of sight with no tracer coverage. Keep the sign of the mark. Thus effects sum directly on the scale of the broad optical statistic. Zero-out line contributions from ELGs whose complete velocity window crosses a redshift boundary. Preserve the overall 6° cell support. Include ratio error using the same blocks. For interpretation also record the actual number of unweighted pairs and the corresponding on-line background. Diagnostic shifted ratios use ±4,000, 8,000, 12,000, 16,000, 20,000 km/s with independently enforced redshift margins. Some offsets intersect other candidate peaks, so this is not a null ensemble. Check the effect of excluding |v|<3,000 for any of the four lines with the original denominator. For the full CMASS 3–10′ window compare to Z5b at machine precision before interpreting the narrower signed tests.
