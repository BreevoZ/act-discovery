"""Independent numerical checks from tracked CSVs. No map or pipeline imports.

See reports/measurement_check.md for units, which quantities are fixed, and
the scope of these checks. Execute in the pinned act-research environment.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm, t

TABLES = Path(__file__).resolve().parents[2] / "results"
GRIDS = ((6, 0), (12, 0), (12, 6), (18, 0), (18, 9), (24, 0), (24, 12))
SAMPLES = ("full", "core", "ends")
MODES = ("local_c", "catalogue")
DRAWS = 19999


def read(name):
    return pd.read_csv(TABLES / (name + ".csv"), float_precision="round_trip")


def check(measured, published, *, atol=1.e-8):
    # Allow for the 12 significant figures of the distributed sufficient sums.
    np.testing.assert_allclose(measured, published, rtol=2.e-8, atol=atol, equal_nan=False)


def midpoint(cell):
    dec = 6*(cell//1000) - 87.
    ra = 360*((cell % 1000) + .5)/np.rint(60*np.cos(np.deg2rad(dec)))
    return ra, dec


def blocks(cells, sums, grid, split):
    """Coarsen by the original cell centres, preserving the two RA regions when requested."""
    width, shift = grid
    ra, dec = midpoint(cells)
    row = np.floor((90+dec-shift)/width)
    lat = (row+.5)*width + shift - 90.
    n = np.rint(360/width * np.cos(np.deg2rad(lat)))
    key = 1000*row + np.floor(((ra-shift) % 360)*n/360)
    outer = (ra < 90) | (ra >= 270)
    regions = (~outer, outer) if split else (np.ones(len(ra), bool),)
    return [np.stack([sums[keep & (key == k)].sum(axis=0) for k in np.unique(key[keep])])
            for keep in regions]


def resample(parts, seed, size):
    """Match the order of the original draws, alternating regions for each batch."""
    rng = np.random.default_rng(seed)
    for i in range(0, DRAWS, size):
        count = min(size, DRAWS-i)
        result = 0.
        for part in parts:
            n = len(part)
            times = rng.multinomial(n, np.repeat(1./n, n), size=count)
            result = result + np.tensordot(times, part, axes=1)
        yield result


def fieller(base, change, trials):
    """Invert the ratio test for a bounded interval, checking the denominator first."""
    var_x, cov, _, var_y = np.cov(trials.T).ravel()
    critical = norm.ppf(.975)**2
    coeff = [base**2-critical*var_x, 2*(critical*cov-base*change),
             change**2-critical*var_y]
    roots = np.roots(coeff)
    if coeff[0] <= 0 or not np.isrealobj(roots):
        raise ValueError("No bounded Fieller interval")
    return np.sort(roots)


def lrg_data():
    frame = read("lrg_parent_cells")
    cells = np.unique(frame.cell)
    ix = pd.MultiIndex.from_product([cells, SAMPLES, ("LRG", "random")])
    data = frame.set_index(["cell", "sample", "population"]).reindex(ix)
    if len(frame) != len(ix) or len(cells) != 246 or data.isna().any().any():
        raise ValueError("Incomplete sky, sample or population")
    ra, _ = midpoint(cells)
    outer = (ra < 90) | (ra >= 270)
    np.testing.assert_array_equal(data.cap.values, np.repeat(np.where(outer, "SGC", "NGC"), 6))
    fields = ["n", "high", "equal_sum", "local_sum", "catalogue_weight", "catalogue_sum",
              "pair12_sum"]
    x = data[fields].to_numpy().reshape(len(cells), 3, 2, len(fields))
    # Locally normalized sums need not add between redshift selections.
    additive = x[..., [0, 1, 2, 4, 5]]
    check(additive[:, 0], additive[:, 1:].sum(axis=1), atol=2.e-5)
    support = read("lrg_parent_support").set_index(["sample", "pop"])
    index = pd.MultiIndex.from_product([SAMPLES, ("LRG", "random")])
    np.testing.assert_array_equal(x[..., :2].sum(axis=0).reshape(-1, 2),
                                  support.loc[index, ["n", "high"]])
    return cells, x


def lrg_means(x):
    """Return the three stacks and the direct galaxy terms before random subtraction."""
    count, _, equal, local, mass, weighted, low = np.moveaxis(x, -1, 0)
    if (count <= 0).any() or (mass <= 0).any():
        raise ValueError("Empty population in a sky draw")
    levels = np.stack((equal/count, local/count, weighted/mass), axis=-1)
    change = (local[..., 0]-equal[..., 0])/count[..., 0]
    large = change - low[..., 0]/count[..., 0]
    return levels[..., 0, :] - levels[..., 1, :], np.stack([change, large], axis=-1)


def weights(grids=GRIDS):
    cells, x = lrg_data()
    levels, direct = lrg_means(x.sum(axis=0))
    effect = levels[:, 1:] - levels[:, :1]
    data = read("lrg_parent_levels")
    data = data[(data["pop"] == "difference") & (data.field == "y4") & (data.area == "joint")]
    key = pd.MultiIndex.from_product([SAMPLES, ("unit", *MODES)])
    reported = data.set_index(["sample", "stat"]).loc[key]
    check(levels.ravel(), 1000*reported.value)
    base_parts = blocks(cells, x, GRIDS[0], True)
    deletions = [lrg_means(x.sum(axis=0) - group)[0] for group in base_parts]
    jack_var = sum((len(d)-1)*d.var(axis=0) for d in deletions)
    check(np.sqrt(jack_var).ravel(), 1000*reported.se)
    tests = read("lrg_parent_test").set_index(["width", "offset", "sample", "mode"]).sort_index()
    covariance = read("lrg_parent_cov").set_index(
        ["width", "offset", "sample", "mode", "other_sample", "other_mode"]).sort_index()
    ratios = read("lrg_parent_ratios").set_index(["width", "offset", "sample", "mode", "target"])
    for grid in grids:
        parts = blocks(cells, x, grid, True)
        published = tests.loc[grid].loc[pd.MultiIndex.from_product([SAMPLES, MODES])]
        np.testing.assert_array_equal([len(part) for part in parts], published[["first", "second"]].iloc[0])
        means, raw = lrg_means(np.concatenate(list(resample(parts, 1436205, 500))))
        trial = means[:, :, 1:] - means[:, :, :1]
        matrix = np.cov(trial.reshape(DRAWS, 6).T)
        order = pd.MultiIndex.from_product([SAMPLES, MODES, SAMPLES, MODES])
        check(matrix.ravel(), 1.e6*covariance.loc[grid].loc[order, "covariance"])
        errors = trial.std(axis=0, ddof=1)
        maxima = (abs(trial-effect)/errors).max(axis=(1, 2))
        q = np.sort(maxima)[int(np.ceil(.95*(len(maxima)-1)))]
        p = (1+(maxima[:, None, None] >= abs(effect)/errors).sum(axis=0))/(DRAWS+1)
        observed = np.stack((effect, errors, effect-q*errors, effect+q*errors), axis=2)
        check(observed.reshape(6, 4), 1000*published[["value", "se", "lo", "hi"]])
        check(q, published.critical)
        check(p.ravel(), published.adjusted)
        if grid == GRIDS[0]:
            print(f"DESI   equal {levels[0,0]:.2f}   local {levels[0,1]:.2f}   catalogue {levels[0,2]:.2f}")
            print(f"       paired change {effect[0,1]:+.2f} ± {errors[0,1]:.2f}   joint 95% "
                  f"[{observed[0,1,2]:.2f}, {observed[0,1,3]:.2f}]")
            for i, mode in enumerate(MODES):
                interval = fieller(levels[0, 0], effect[0, i],
                                   np.column_stack([means[:, 0, 0], trial[:, 0, i]]))
                check(interval, ratios.loc[(*grid, "full", mode, "fractional"), ["lo", "hi"]].to_numpy(float))
                print(f"       {mode} {effect[0,i]/levels[0,0]:.1%}   pointwise 95% "
                      f"[{interval[0]:.1%}, {interval[1]:.1%}]")
            row = ratios.loc[(*grid, "full", "local_c", "high_share")]
            check(direct[0], 1000*row[["base", "change"]].to_numpy(float))
            check(fieller(*direct[0], raw[:, 0]), row[["lo", "hi"]].to_numpy(float))
            print(f"       share of the direct LRG change involving C ≥ 3   {direct[0,1]/direct[0,0]:.1%}")
    return levels


def radio(grids=GRIDS):
    """Rebuild matched signals from weighted cell integrals for the two aperture terms."""
    data = read("radio_random_blocks")
    control = data.set_index(["cell", "map", "stage"]).sort_index()
    cells = np.unique(data.cell)
    mass = control.loc[(slice(None), "y4", "all"), "mass"].to_numpy()
    if len(cells) != 236 or np.any(mass <= 0):
        raise ValueError("Unexpected matched footprint")
    profile = read("radio_random_profile")
    profile = profile[(profile.test == "main") & (profile.radius == 2.1) & (profile.field == "ap")]
    reported = profile.set_index(["sample", "stage", "map"])
    observations, estimates = {}, {}
    for layer in ("y4", "tsznull", "cib4", "triple"):
        baseline = {}
        for choice in ("all", "D", "A", "joint"):
            frame = control.loc[(slice(None), layer, choice), :]
            np.testing.assert_array_equal(frame.index.get_level_values("cell"), cells)
            check(frame.mass, mass)
            gal = frame.galaxy_disk.to_numpy()-frame.galaxy_annulus.to_numpy()
            rnd = frame.random_disk.to_numpy()-frame.random_annulus.to_numpy()
            baseline[choice] = np.column_stack([gal, rnd, gal-rnd])
        stats = dict(baseline, exchange=baseline["D"]-baseline["A"])
        for rule in ("D", "A", "joint"):
            stats[rule+"_change"] = baseline[rule]-baseline["all"]
        for label, values in stats.items():
            for pop, column in zip(("galaxy", "random", "residual"), values.T, strict=True):
                key = (pop, label, layer)
                observations[key] = column
                deleted = (column.sum()-column)/(mass.sum()-mass)
                se = np.sqrt(len(cells)-1)*deleted.std()
                row = reported.loc[key]
                estimates[key] = np.array([column.sum()/mass.sum(), se])
                check(estimates[key], [row.value, row.se], atol=2.e-10)
    compares = pd.concat([read("radio_random_test"), read("radio_random_coarse")])
    for width, shift in grids:
        rows = compares[(compares.width == width) & (compares.offset == shift)]
        keys = list(zip(rows["sample"], rows.stage, rows["map"], strict=True))
        if len(set(keys)) != 6 or len(keys) != 6:
            raise ValueError("Incomplete set of paired comparisons")
        totals = np.column_stack([mass]+[observations[k] for k in keys])
        part, = blocks(cells, totals, (width, shift), False)
        check(len(part), rows.blocks)
        deleted = part.sum(axis=0) - part
        se = np.sqrt(len(part)-1)*(deleted[:, 1:]/deleted[:, :1]).std(axis=0)
        check(se, rows.se, atol=2.e-10)
        draws = np.concatenate(list(resample([part], 417294, 1200)))
        intervals = np.quantile(draws[:, 1:]/draws[:, :1], [.025, .975], axis=0)
        check(intervals.T, rows[["lo95", "hi95"]], atol=2.e-10)
        if width == 6:
            for pop in ("galaxy", "random", "residual"):
                effect, error = 1000*estimates[pop, "D_change", "y4"]
                print(f"NVSS   {pop} {effect:+.2f} ± {error:.2f}")
            j = keys.index(("residual", "D_change", "y4"))
            print("       paired percentile 95% [{:.2f}, {:.2f}]".format(*(1000*intervals[:, j])))
    return observations


def filters():
    """Compare powers at equal response. Recover the envelope from sector refits."""
    table = read("act_filter_band_main")
    calculated = table.unscaled*(table.reference/table.response)**2
    if len(table) != 376 or not np.isfinite(calculated).all():
        raise ValueError("Incomplete or singular calibration grid")
    check(calculated, table.ratio, atol=1.e-12)
    deleted = read("act_filter_band_delete")
    phase = read("act_filter_translate_curve")
    powers = read("act_filter_translate_main")
    covered = set()
    for (area, layer, limit), cuts in deleted.groupby(["area", "layer", "limit"]):
        one, = table.index[(table.area == area) & (table.layer == layer) &
                           (table.limit == limit) & (table["roll"] == 0)]
        reported = table.loc[one]
        widths = []
        for grid in GRIDS:
            values = cuts[(cuts.width == grid[0]) & (cuts.phase == grid[1])]
            if values.lost.sum() != reported.n or values.block.duplicated().any():
                raise ValueError("Sector deletions do not partition this sample")
            df = len(values)-1
            logs = np.log(values.ratio.to_numpy())
            sd = np.linalg.norm(logs-logs.mean())*np.sqrt(df/len(logs))
            widths.append(t.ppf(1-.00625, df)*sd)
        bounds = calculated[one]*np.exp(np.array([-1., 1.])*max(widths))
        check(bounds, [reported.low, reported.high])
        covered.add((area, layer))
        if layer == "triple":
            print(f"Filter {area}   raw {reported.unscaled:.5f}   calibrated {calculated[one]:.2f} "
                  f"at model cutoff {limit}")

            def select(df):
                return df[(df.area == area) & (df.case == "main") & (df.method == "matched")]
            trial = select(phase)
            power = select(powers).set_index("term").value
            np.testing.assert_array_equal(np.sort(trial.phase), np.arange(-4, 4)/8)
            mean = trial.power.mean()
            fraction = 1 - power.power_mean/mean
            check([mean, fraction], [power.power, power.fraction])
            print(f"       fraction varying with pixel phase {fraction:.1%}")
    if covered != {(area, layer) for area in ("north", "south")
                   for layer in ("y4", "tsznull", "cib4", "triple")}:
        raise ValueError("Missing region or map")
    return calculated


def run():
    print("Changes in the ACT Compton-y stack are in units of 1e-9")
    weights()
    radio()
    filters()
    print("Verified from the tracked numerical summaries")


if __name__ == "__main__":
    run()
