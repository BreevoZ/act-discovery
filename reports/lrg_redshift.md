# How many cluster redshifts could erase the separated contribution?

[The alignment study](lrg_alignment.md) found that lines of sight through ACT clusters at clearly different catalogue redshifts contribute $1.397\times10^{-9}$ to the change in $y$ under local completeness weights. This [sensitivity analysis](../research/lrg_redshift_plan.md) keeps the observed maps and galaxy positions fixed.

**Changing all 1,134 photometric cluster redshifts arbitrarily can lower this contribution to $0.415\times10^{-9}$, still positive.** If any centre can change, including those with spectra, at least 105 carefully chosen redshifts must change to reach zero. This count has no associated probability. We chose the most damaging changes using the observed fields. Errors in centre identification, selection or galaxy redshift are outside the calculation.

## One redshift per centre

The inner sample has 28,345 events at 3,322 distinct ACT centres. Of these events, 2,385 galaxies and 15,143 survey randoms pass the separation cut. The original denominators are 1,129,415 galaxies and 7,383,531 randoms. We include events regardless of their support for the [rotation test](lrg_orbit.md).

For a centre assigned redshift $t$, an event of redshift $z_i$ is separated when $|z_i-t|>0.10(1+t)$. It fails that strict inequality exactly on the closed interval

$$
 \left[(10z_i-1)/11,\ (10z_i+1)/9\right]\cap [0,\infty).
$$

A galaxy contributes $(u_i-1) F_i/N_G$ if separated and zero otherwise. A random contributes $-(u_i-1) F_i/N_R$ when separated. The statistic for the change in incidence has the same signs with $F_i=1$. Use one common $t$ for every site at a centre, including sites currently classified as compatible or intermediate. Allow either sign of the original term and reclassify in both directions.

On each centre the sum is piecewise constant. We enumerate all boundaries, open intervals and the tail above the final boundary. We include zero, the catalogue value and the ends of each allowed range. Sorting uses exact rationals for the stored binary redshifts and the decimal thresholds. The measured contributions are floating point. At each selected minimum we check membership with the original inequality. There were 179,742 candidate positions and 18,115 distinct witness checks across centres.

With nearest-centre assignments, weights and denominators fixed, the centres enter additively. The largest reduction attainable with at most $k$ changes is the sum of the $k$ largest nonnegative reductions, each optimized separately. A choice that minimizes incidence can differ from the one that minimizes the field contribution.

## Bounds on the measured sky

All entries below are minimum contributions in $10^{-9}$. Relative shifts are bounded by $|t-t_0|/(1+t_0)$ from the catalogue value. Omission sets a centre's terms to zero without moving the sites to another centre. The last column gives the smallest budget reaching zero or below.

| Eligible | Action | Up to 10 | Up to 100 | All eligible | First crossing |
|---|---|---:|---:|---:|---:|
| Photometric | Omit | 1.239 | 0.960 | 0.831 | None |
| Photometric | Any redshift | 1.237 | 0.858 | 0.415 | None |
| All | Omit | 1.078 | 0.120 | −0.995 | 125 |
| All | Any redshift | 1.073 | 0.028 | −2.560 | 105 |
| All | 1% shift | 1.324 | 1.251 | 1.191 | None |
| All | 3% shift | 1.258 | 1.068 | 0.819 | None |
| All | 5% shift | 1.160 | 0.853 | 0.422 | None |
| All | 10% shift | 1.127 | 0.495 | −0.820 | 300 |

With 104 unrestricted changes, the smallest contribution is 0.000830. With 105 it is −0.005869. The separate incidence change of 269.3 per million can reach zero with 128 unrestricted changes, or with 821 photometric changes alone. A result for $y$ need not extend to the number of events.

**Supplement after inspecting the photometric bound.** Allow all photometric centres to choose their worst redshift first. If changes to spectroscopic redshifts are then allowed too, the remaining contribution can fall from 0.415 to 0.00666 after 14 spectroscopic changes and to −0.01166 after 15. These choices are jointly optimized. There is no contradiction with the 105-centre result, which counts every changed redshift.

The stress test concerns the **attribution** of the weighting effect to a redshift class. Relabelling redshifts at fixed positions cannot change the full stack, its galaxy count, or the stack outside the 10′ cluster exclusion. It also cannot measure the scatter or failure rate of the published catalogue.

## One line of sight

The [predefined illustration](../research/lrg_redshift_plan.md) requires a foreground spectroscopic ACT system outside the PublicSpec subset, a single cluster within 10′, no NVSS entry within 126″ of the LRG, completeness at least three, separation at least 1′ and all 16 rotations. Among 34 eligible LRGs we chose the largest ACT reference signal-to-noise, 11.70. This deliberate selection cannot estimate an incidence or a typical amplitude.

The LRG at (14.88766°, +13.17660°) has $z=0.65912$ and completeness six. The cluster at (14.90989°, +13.17031°) is 1.353′ away with $z=0.499$. The relative separation is 0.1068, just above the cut. The chosen aperture is $9.340\times10^{-6}$ above its annulus. The [field](../results/lrg_example_field.csv) records native offsets in arcmin, positive west and north, and the difference from the annulus in $10^{-6}$. The [selection and contrast](../results/lrg_example_site.csv) agree with the earlier aperture to $3.6\times10^{-15}$ in these units.

## Reproduction

Use stages `lrg_redshift lrg_example` after the [orbit summaries](lrg_orbit.md), under [the storage guard](../research/storage.md). The [budget algorithm](../src/actx/lrg_redshift.py) uses recorded events and the [example](../src/actx/lrg_example.py) uses local native pixels. Tests compare assignments against exhaustive small cases including ties, mixed signs and free photometric changes. The original contributions agree with the [Z144 estimates](../results/lrg_alignment_test.csv). Replaying the stages reproduced all six output tables.

[Audit](../results/lrg_redshift_audit.csv) · [Planned bounds](../results/lrg_redshift_stress.csv) · [Mixed budgets](../results/lrg_redshift_mixed.csv) · [Curves through 150 changes](../results/lrg_redshift_curve.csv)
