"""Observed CMASS neighbours as a finite population for controlled hiding.

The angular graph describes entries in the released galaxy sample only.
It is not a reconstruction of the BOSS assignment graph.
"""
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
from pathlib import Path

from astropy.coordinates import angular_separation
from astropy.io import fits
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from . import lrg_boss as b
from .compact import signature, write_csv

a, z, t = b.a, b.z, b.t
o = a.o
PATH = a.PATH.with_name("lrg_boss_pairs.npz")
SEED = 1518207
ANGLE = 62. / 60.
COLS = ["n", "sum", "pairs", "mid", "d2", "abs_d", "bright", "low",
        "sep_pairs", "sep_mid", "sep_d2", "sep_abs_d"]
METRICS = ["shortfall", "rmse_gain"]


def write(key, records):
    write_csv(o.ROOT/"results"/("lrg_boss_pairs_"+key+".csv"), pd.DataFrame(records))


def optical():
    parts = []
    for cap, key in enumerate(a.TAGS):
        with fits.open(o.raw(key), memmap=True) as hd:
            h = hd[1].data
            weight = o.cd.weights("cmass", h)[0]
            info = {k.lower(): h[k].astype(float) for k in ["RA", "DEC", "Z"]}
            flux = h["MODELFLUX"]
            if flux.shape != (len(h), 5):
                raise ValueError("expected ugriz order")
            parts.append(pd.DataFrame(dict(**info, weight=weight, cap=cap,
                                      i_flux=flux[:, 3].astype(float),
                                      cp=h["WEIGHT_CP"].astype(float),
                                      noz=h["WEIGHT_NOZ"].astype(float))))
    return pd.concat(parts, ignore_index=True)


def graph(ra, dec):
    """Edges in the uncut catalogue. Keep only two-vertex connected components."""
    tree = cKDTree(o.rb.xyz(ra, dec))
    links = tree.query_pairs(2.*np.sin(.5*ANGLE*o.geo.ARCMIN), output_type="ndarray")
    links = links[np.lexsort((links[:, 1], links[:, 0]))]
    counts = np.bincount(links.ravel(), minlength=len(ra))
    close = links[(counts[links] == 1).all(axis=1)]
    if len(close) and len(np.unique(close)) != 2*len(close):
        raise ArithmeticError("repeated endpoint")
    i, j = links.T
    angles = angular_separation(*[np.deg2rad(x) for x in (ra[i], dec[i], ra[j], dec[j])])
    if (angles/o.geo.ARCMIN > ANGLE+1.e-9).any():
        raise ArithmeticError("separation exceeds 62 arcsec")
    return close, len(links)


def select(d, pairs):
    """Select the known population independently of pair status."""
    k = np.flatnonzero((d.weight.values > 0.) & (d.z.values > .43) & (d.z.values < .7))
    j, _ = a.orbit.r.eligibility(d.ra.values[k], d.dec.values[k])
    k = k[j]
    with a.a.s.c.catalog.table("act") as act:
        sep = a.nearest(d.ra.values[k], d.dec.values[k], act["RADeg"].astype(float),
                        act["decDeg"].astype(float))
    k = k[sep > 10.]
    q = d.iloc[k].reset_index(drop=True)
    q["level"] = 2*a.a.s.rs.sky_blocks(q.ra.values, q.dec.values) + q.cap.values
    lookup = np.full(len(d), -1, int)
    lookup[k] = np.arange(len(q))
    ids = lookup[pairs]
    eligible = ids[(ids >= 0).all(axis=1)]
    clean = (q.cp.values == 1.) & (q.noz.values == 1.)
    unit = eligible[clean[eligible].all(axis=1)]
    ii, jj = unit.T
    used = unit[q.level.values[ii] == q.level.values[jj]]
    checks = dict(parent=len(q), both_accepted=len(eligible), both_unit=len(unit), paired=len(used))
    if not len(used):
        raise ValueError("no eligible pairs")
    return q, used, checks


def summary(q, pair, field):
    """Retain all singletons in the target. Both endpoints must move together."""
    if field.shape != (len(q), len(a.MAPS)) or not np.isfinite(field).all():
        raise ValueError("map layout")
    if (pair.ndim != 2 or pair.shape[1] != 2 or (pair < 0).any() or (pair >= len(q)).any()
            or len(np.unique(pair)) != 2*len(pair)):
        raise ValueError("not a disjoint matching")
    levels, group = np.unique(q.level.values, return_inverse=True)
    i, j = pair.T
    if not np.array_equal(group[i], group[j]) or not np.isfinite(q.i_flux.values[pair]).all():
        raise ValueError("pair membership or flux")
    first = q.z.values
    low = np.sign(first[j] - first[i])
    bright = np.sign(q.i_flux.values[i] - q.i_flux.values[j])
    far = abs(first[i] - first[j]) > .1*(1. + np.minimum(first[i], first[j]))
    end = group[i]
    values = np.empty((len(levels), len(a.MAPS), len(COLS)))
    for key, x in enumerate(field.T):
        mid = (x[i] + x[j])/2.
        diff = x[i] - x[j]
        values[:, key, 0] = np.bincount(group)
        values[:, key, 1] = np.bincount(group, weights=x)
        items = [np.ones(len(mid)), mid, diff**2, abs(diff), bright*diff, low*diff,
                 far, far*mid, far*diff**2, far*abs(diff)]
        for h, v in enumerate(items, 2):
            values[:, key, h] = np.bincount(end, weights=v, minlength=len(levels))
    return levels, values


def build():
    old = a.fetch()
    a.a.b.pr.check_inputs(a.TAGS + a.a.b.LAYERS + a.MAPS + ["act"])
    d = optical()
    pairs, edges = graph(d.ra.values, d.dec.values)
    q, chosen, checks = select(d, pairs)
    checks.update(raw=len(d), edges=edges, isolated=len(pairs))
    with ExitStack() as stack:
        masks, maps = a.d.im.images(stack)
        pool = stack.enter_context(ThreadPoolExecutor(max_workers=4))
        x, y = q.ra.values, q.dec.values
        fields = a.orbit.measure(x, y, masks, maps, pool)
        error = a.orbit.check_pixels(x, y, chosen.ravel(), fields, masks, maps, 1.e-8)
    levels, values = summary(q, chosen, fields)
    np.testing.assert_array_equal(levels, old["levels"])
    prev = old["values"][:, 0, 0, :5]
    np.testing.assert_array_equal(prev[:, 0], values[:, 0, 0])
    np.testing.assert_allclose(prev[:, 1:], values[:, :, 1], atol=1.e-9, rtol=1.e-11)
    checks.update(cells=len(levels), cell_diff=abs(prev[:, 1:]-values[:, :, 1]).max(),
                  pixel_error=error, separated=int(values[:, 0, 8].sum()))
    return dict(levels=levels, values=values, labels=np.array(list(checks)),
                audit=np.array(list(checks.values())))


def fetch(rebuild=False):
    version = signature(Path(__file__), Path(a.__file__), Path(a.orbit.__file__),
                        Path(a.orbit.r.__file__), a.PATH, a.a.b.pr.DATA/"checksums.json")
    existed = PATH.exists()
    data = a.a.b.pr.cached(PATH, version, build)
    if rebuild and existed:
        actual = build()
        for k, v in data.items():
            np.testing.assert_array_equal(v, actual[k])
    x = data["values"]
    if (x.shape != (len(data["levels"]), len(a.MAPS), len(COLS)) or not np.isfinite(x).all()
            or (x[:, :, 0] < 2*x[:, :, 2]).any()):
        raise ValueError("pair cache")
    return data


def measures(x):
    """Exact assignment moments on a fixed sky for one field per row."""
    n, total, k, midpoint, squares, distance, bright, low, ks, ms, qs, ds = x.T
    if ((n <= 0).any() or (k < 0).any() or (2*k > n).any() or (squares < 0.).any()
            or (distance < 0.).any() or not np.isfinite(x).all()):
        raise ValueError("invalid population or pairs")
    mu = total/n
    excess = midpoint - k*mu
    raw = np.sqrt(excess**2 + squares/4.)/(n-k)
    doubled = np.sqrt(squares)/n
    output = dict(n=n, pairs=k, mean=mu, visible=mu-excess/(n-k),
                  shortfall=excess/(n-k), rmse_equal=raw, rmse_double=doubled,
                  rmse_gain=raw-doubled, worst_double=distance/n, separated=ks,
                  sep_shortfall=(ms-ks*mu)/(n-k), sep_variance=qs/n**2,
                  sep_worst_double=ds/n)
    for key, shift in [("bright", bright), ("low_z", low)]:
        output["bias_equal_"+key] = (-excess+shift/2.)/(n-k)
        output["bias_double_"+key] = shift/n
    return output


def critical(n, k, excess, distance):
    """First loss of strict improvement in absolute expected bias.

    If the midpoint excess is zero the two expected biases tie under fair
    retention. With nonzero excess and no field contrast, doubling is exact
    for every selection rule. Use NaN when no finite odds can reach a tie.
    """
    if not (0 < 2*k <= n and np.isfinite(excess+distance) and distance >= 0.):
        raise ValueError("matching or contrasts")
    if excess == 0.:
        return 0., 1.
    if distance == 0.:
        return np.inf, np.nan
    rho = abs(excess)/((1.5-k/n)*distance)
    odds = (1.+rho)/(1.-rho) if rho < 1. else np.nan
    return rho, odds


def diagnostic(total, area):
    for col, field in enumerate(a.MAPS):
        x = total[col]
        result = {key: v[0] for key, v in measures(x[None]).items()}
        n, k = x[0], x[2]
        if k == 0:
            continue
        rho, odds = critical(n, k, x[3]-k*result["mean"], x[5])
        yield dict(area=area, field=field, **result, rho_critical=rho, odds_critical=odds,
                   all_finite_odds=rho >= 1.)


def selected(x):
    vals = measures(x)
    return np.column_stack([vals[key] for key in METRICS])


def joint(blocks, grid, draws=t.REPS):
    total = sum(v.sum(axis=0, keepdims=True) for v in blocks)
    center = selected(total)[0]
    sim = z.boot(blocks, reps=draws, seed=SEED)
    ok = (sim[:, 0] > 0.) & (sim[:, 2] > 0.)
    meta = dict(width=grid[0], offset=grid[1], first=len(blocks[0]), second=len(blocks[1]),
                draws=draws, missing=int((~ok).sum()), usable=ok.mean() >= .99)
    if not meta["usable"]:
        return meta, []
    trial = selected(sim[ok])
    se, q, lo, hi = t.simultaneous(center, trial)
    rows = [dict(**meta, stat=key, value=center[j], se=se[j], critical=q, lo=lo[j], hi=hi[j])
            for j, key in enumerate(METRICS)]
    return meta, rows


def run(rebuild=False):
    data = fetch(rebuild)
    info = dict(zip(data["labels"], data["audit"], strict=True))
    print(info, "bytes", PATH.stat().st_size, flush=True)
    if rebuild:
        return
    levels, x = data["levels"], data["values"]
    effects, audit, tests = [], [], []
    for area, keep in [("all", levels >= 0), ("NGC", levels % 2 == 0), ("SGC", levels % 2 == 1)]:
        effects.extend(diagnostic(x[keep].sum(axis=0), area))
    for grid in t.m.GRIDS:
        meta, out = joint(z.collapse(levels, grid, x[:, 0]), grid)
        audit.append(meta)
        for row in out:
            np.testing.assert_allclose(row["value"], effects[0][row["stat"]], atol=1.e-13)
        tests.extend(out)
    write("audit", [info])
    write("effects", effects)
    write("test", tests)
    write("coverage", audit)
    print(pd.DataFrame(tests)[["width", "offset", "stat", "value", "lo", "hi"]].to_string(index=False))


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rebuild", action="store_true")
    run(parser.parse_args().rebuild)
