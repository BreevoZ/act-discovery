"""Z151. Transfer of a local weight-response sign to SDSS-III DR12 CMASS."""
import numpy as np

from . import lrg_boss_sums as a

z, t = a.c.z, a.c.t
PRIMARY = ["all", "unmatched", "offset", "difference"]
SEED = 1516205


def inference_columns(data):
    """One count and one paired change numerator per selection and sky cell."""
    x = data["values"]
    index = [a.SAMPLES.index(key) for key in PRIMARY]
    j = a.MODES.index("cp")
    field = a.COLUMNS.index("y4")
    y = x[:, :, j, field] - x[:, :, 0, field]
    np.testing.assert_allclose(y[:, 2] - y[:, 3], y[:, 4], atol=1.e-10)
    np.testing.assert_array_equal(x[:, 2, 0, 0], x[:, 4, 0, 0])
    return np.column_stack([x[:, index, 0, 0], y[:, index]])


def valid(x):
    return (x[:, :len(PRIMARY)] > 0.).all(axis=1)


def deltas(x):
    if x.shape[1] != 2*len(PRIMARY) or not np.isfinite(x).all() or not valid(x).all():
        raise ValueError("CMASS coverage")
    n, v = np.split(x, 2, axis=1)
    return v/n


def joint(blocks, grid, draws=t.REPS):
    full = deltas(sum(b.sum(axis=0, keepdims=True) for b in blocks))[0]
    sims = z.boot(blocks, reps=draws, seed=SEED)
    ok = valid(sims)
    meta = dict(width=grid[0], offset=grid[1], first=len(blocks[0]), second=len(blocks[1]),
                draws=draws, missing=int((~ok).sum()), usable=ok.mean() >= .99)
    tests, cov = [], []
    if not meta["usable"]:
        return meta, tests, cov
    sim = deltas(sims[ok])
    err, q, lo, hi = t.simultaneous(full, sim)
    mx = np.max(abs(sim - full) / err, axis=1)
    joint_cov = np.cov(sim, rowvar=False)
    for k, name in enumerate(PRIMARY):
        adj = (1 + np.count_nonzero(mx >= abs(full[k])/err[k])) / (len(mx) + 1)
        tests.append(dict(**meta, sample=name, value=full[k], se=err[k], critical=q,
                          lo=lo[k], hi=hi[k], adjusted=adj))
        for j, other in enumerate(PRIMARY):
            cov.append(dict(**meta, sample=name, other=other, cov=joint_cov[k, j],
                            correlation=joint_cov[k, j]/(err[k]*err[j])))
    return meta, tests, cov


def ratios(raw):
    x = raw.reshape(len(raw), len(a.MODES), len(a.COLUMNS))
    denominator = x[:, :1, :1]
    if (denominator <= 0.).any():
        raise ValueError("empty sky selection")
    levels = x[:, :, 1:5]/denominator
    return np.concatenate([levels[:, :1], levels[:, 1:]-levels[:, :1],
                           levels[:, 4:5]-levels[:, 5:6]], axis=1)


def describe(data, area, keep):
    records, coverage = [], []
    levels = data["levels"]
    # Keep the same cells for all diagnostics within an area. A deletion that
    # removes a whole selection precludes a jackknife for that selection.
    fold = t.assignment(levels)[0]
    for j, sample in enumerate(a.SAMPLES):
        cells = data["values"][keep, j]
        x = cells.sum(axis=0)
        n = int(x[0, 0])
        contributors = cells[:, 0, 0] > 0.
        info = dict(area=area, sample=sample, n=n,
                    cells=np.unique(levels[keep][contributors]//2).size)
        counts = data["counts"][keep, j].sum(axis=0)
        meta = dict(zip(a.COUNTS, counts, strict=True))
        if not n:
            coverage.append(dict(**info, **meta))
            continue
        for m, tag in enumerate(a.MODES):
            meta["ess_"+tag] = n**2 / x[m, -2]
            meta["moved_"+tag] = x[m, -1]/n
        coverage.append(dict(**info, **meta))
        blocks = z.collapse(levels[keep], (6, 0), cells.reshape(len(cells), -1), fold[keep])
        blocks = [v for v in blocks if len(v)]
        val = ratios(x.ravel()[None])[0]
        se = low = high = np.full_like(val, np.nan)
        if info["cells"] > 1:
            centre, se, leave = z.leave(blocks, ratios)
            np.testing.assert_allclose(centre, val, atol=1.e-10)
            low, high = leave.min(axis=0), leave.max(axis=0)
        # The first row is an absolute level. All other rows are paired differences.
        for m, mode in enumerate(a.MODES+["total_minus_without_cp"]):
            for f, field in enumerate(a.MAPS):
                records.append(dict(**info, stat=mode, field=field, value=val[m, f], se=se[m, f],
                                    minimum=low[m, f], maximum=high[m, f]))
    return records, coverage


def run():
    data = a.fetch()
    levels = data["levels"]
    coverage, tests, covariance, effects, support = [], [], [], [], []
    for area, keep in [("all", levels >= 0), ("NGC", levels % 2 == 0), ("SGC", levels % 2 == 1)]:
        records, info = describe(data, area, keep)
        effects.extend(records)
        support.extend(info)
    direct = inference_columns(data)
    for grid in t.m.GRIDS:
        meta, result, cov = joint(z.collapse(levels, grid, direct), grid)
        coverage.append(meta)
        tests.extend(result)
        covariance.extend(cov)
    for r in tests:
        ref = [v["value"] for v in effects if v["area"] == "all" and v["sample"] == r["sample"]
               and v["field"] == "y4" and v["stat"] == "cp"]
        np.testing.assert_allclose(ref, [r["value"]], atol=1.e-13)
    for tag, rows in [("coverage", coverage), ("test", tests), ("cov", covariance),
                      ("effects", effects), ("support", support)]:
        a.write(tag, rows)
    for r in tests[:len(PRIMARY)]:
        print(r["sample"], "x 1e-9", [round(r[k]*1000, 3) for k in ["value", "se", "lo", "hi"]])


if __name__ == "__main__":
    run()
