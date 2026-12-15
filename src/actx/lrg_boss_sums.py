"""Z151. BOSS close-pair weights on fixed ACT sightlines and displaced controls."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord, angular_separation
from astropy.io import fits
from astropy.wcs import WCS
from scipy.spatial import cKDTree

from . import lrg_orbit_sums as orbit
from .compact import signature, write_csv

a, c, p, d, o = orbit.a, orbit.c, orbit.p, orbit.d, orbit.o
PATH = a.b.BASE / "lrg_boss.npz"
PREVIOUS = o.ROOT / "results" / "conditional_sources.csv"
TAGS = ["cmass_ngc", "cmass_sgc"]
DISTANCE = 12.  # great-circle arcmin
MAPS = a.FIELDS
SAMPLES = ["all", "unmatched", "triplet", "offset", "difference", "far"]
MODES = ["equal", "cp", "clip2", "no_sector", "total", "without_cp"]
COUNTS = ["strata", "singleton", "varying_sites", "n_cp", "n_high", "increment"]
# Axes of values after the sky cell are sample, mode and statistic.
COLUMNS = ["mass", *MAPS, "square", "moved"]
FLOW = ["raw", "selected", "declination", "galactic", "footprint", "sources", "inpaint",
        "outside", "unmatched", "paired", "far", "pixel_checks", "pixel_error"]


def write(name, rows):
    write_csv(o.ROOT / "results" / ("lrg_boss_" + name + ".csv"), pd.DataFrame(rows))


def optical(tag):
    prior = pd.read_csv(PREVIOUS).set_index("key").loc[tag]
    with fits.open(o.raw(tag), memmap=True) as hd:
        t = hd[1].data
        w, systematic, _ = o.cd.weights("cmass", t)
        z = t["Z"].astype(float)
        use = (z > .43) & (z < .7) & (w > 0.)
        np.testing.assert_equal([len(t), int(use.sum())], [int(prior.total), int(prior.selected)])
        np.testing.assert_allclose(w[use].sum(), prior.sumweight, rtol=1.e-10)
        selected = use & (t["DEC"] >= -34.5) & (t["DEC"] < 23.)
        def get(col):
            return t[col][selected].astype(float)
        data = pd.DataFrame(dict(ra=get("RA"), dec=get("DEC"), z=z[selected],
                                 cp=get("WEIGHT_CP"), sector=get("ISECT"), weight=w[selected],
                                 base=systematic[selected] * get("WEIGHT_NOZ"), sys=systematic[selected]))
    if (not np.isfinite(data.values).all() or np.any(data.cp < 1.) or np.any(data.base <= 0.)
            or not np.array_equal(np.rint(data.sector), data.sector)):
        raise ValueError("CMASS catalogue")
    np.testing.assert_allclose(data.base + data.sys * (data.cp - 1.), data.weight, rtol=1.e-12)
    return data, [len(t), use.sum(), selected.sum()]


def positions(ra, dec):
    """Exact separation at fixed declination. Columns are centre, west, east."""
    shift = np.rad2deg(2. * np.arcsin(np.sin(o.geo.ARCMIN * DISTANCE / 2.)
                                     / np.cos(np.deg2rad(dec))))
    x = (ra[:, None] + shift[:, None] * np.array([0., -1., 1.])) % 360.
    y = np.broadcast_to(dec[:, None], x.shape)
    check = angular_separation(*[np.deg2rad(v) for v in (x[:, :1], y[:, :1], x[:, 1:], y[:, 1:])])
    np.testing.assert_allclose(check / o.geo.ARCMIN, DISTANCE, atol=1.e-9, rtol=0.)
    return x.ravel(), y.ravel()


def nearest(x, y, rx, ry):
    """Minimum angle in arcminutes, checked against direct spherical separations."""
    tree = cKDTree(o.rb.xyz(rx, ry))
    distance, j = tree.query(o.rb.xyz(x, y), workers=3)
    angular = 2. * np.arcsin(.5 * distance) / o.geo.ARCMIN
    actual = abs(o.geo.vector(x, y, rx[j], ry[j]))
    np.testing.assert_allclose(angular, actual, atol=1.e-8, rtol=0.)
    checks = np.unique([np.argmin(actual), np.argmax(actual), len(x)//2])
    for row in checks:
        r = angular_separation(*[np.deg2rad(v) for v in [x[row], y[row], rx, ry]])
        np.testing.assert_allclose(r.min() / o.geo.ARCMIN, actual[row], atol=1.e-8, rtol=0.)
    return angular


def desi_distance(x, y):
    fields = []
    for tag in o.OPTICAL:
        with fits.open(o.raw(tag), memmap=True) as hd:
            t = hd[1].data
            fields.append(np.column_stack([t[k].astype(float) for k in ["RA", "DEC"]]))
    sources = np.concatenate(fields)
    if len(sources) != o.N or not np.isfinite(sources).all():
        raise ValueError("DESI identities")
    return nearest(x, y, *sources.T)


def mask_check(key, radius, x, y, accept):
    # Include rejected positions and the seam of the released CAR projection.
    k = np.unique(np.r_[np.linspace(0, len(x)-1, 96, dtype=int),
                        np.argsort(abs(x-180.))[:8], np.flatnonzero(~accept)[:16]])
    with fits.open(o.raw(key), memmap=True, do_not_scale_image_data=True) as hd:
        image, w = hd[0].data, WCS(hd[0].header)
        row = w.world_to_pixel_values(x[k], y[k])[1]
        inside = p.whole_cap(row, image.shape[0], radius, hd[0].header["CDELT2"])
        np.testing.assert_equal(accept[k[~inside]], False)
        q = k[inside]
        if len(q):
            _, bad = p.audit.p.direct(x[q], y[q], image, w, radius, cover=key == "mask4")
            np.testing.assert_array_equal(accept[q], ~bad)
    return len(k)


def select(data, flow):
    x, y = positions(data.ra.values, data.dec.values)
    cap = data.cap.values

    def add(j):
        central = j[j % 3 == 0] // 3
        counts = np.bincount(cap[central], minlength=2)
        for k in range(2):
            flow[k].append(counts[k])

    valid = np.zeros(len(x), dtype=bool)
    for start in range(0, len(x), 200000):
        k = slice(start, start + 200000)
        valid[k] = abs(SkyCoord(x[k], y[k], unit="deg").galactic.b.deg) > 20.
    j = np.flatnonzero(valid & np.repeat(valid[::3], 3))
    add(j)
    audits = []
    for key, radius in zip(a.b.LAYERS, a.b.RADIUS, strict=True):
        h, prefix = o.vd.grid(key)
        accept = o.pc.caps(prefix, h, x[j], y[j], radius)
        del prefix
        audits.append(mask_check(key, radius, x[j], y[j], accept))
        valid[j] = accept
        j = j[accept & valid[3 * (j // 3)]]
        add(j)
        print(key, len(j), flush=True)
    with a.s.c.catalog.table("act") as act:
        sep = nearest(x[j], y[j], act["RADeg"].astype(float), act["decDeg"].astype(float))
    keep = np.zeros(len(x), dtype=bool)
    keep[j[sep > 10.]] = True
    add(np.flatnonzero(keep))
    i = np.flatnonzero(keep[::3])
    q = data.iloc[i].reset_index(drop=True)
    q["distance"] = desi_distance(q.ra.values, q.dec.values)
    q["paired"] = keep.reshape(-1, 3)[i].all(axis=1) & (q.distance.values > 2./60.)
    for k in range(2):
        flag = q.cap.values == k
        flow[k].extend([np.sum(flag & (q.distance.values > 2./60.)),
                        np.sum(flag & q.paired.values), np.sum(flag & (q.distance.values > 7.))])
    return q, audits


def observe(q, flow):
    x, y = positions(q.ra.values, q.dec.values)
    j = np.flatnonzero(np.repeat(q.paired.values, 3) | (np.arange(len(x)) % 3 == 0))
    result = np.zeros((len(x), len(MAPS)))
    with ExitStack() as stack:
        masks, maps = d.im.images(stack)
        pool = stack.enter_context(ThreadPoolExecutor(max_workers=4))
        result[j] = orbit.measure(x[j], y[j], masks, maps, pool)
        for k in range(2):
            parts = []
            for col in range(3):
                valid = j[(q.cap.values[j // 3] == k) & (j % 3 == col)]
                parts.append(valid[np.unique(np.linspace(0, len(valid)-1, 64, dtype=int))])
            test = np.concatenate(parts)
            direct = p.audit.w.pixels(x[test], y[test], masks, maps)
            err = abs(result[test] - (direct[:, :, 1, 0] - direct[:, :, 1, 1])).max()
            if err > 1.e-8:
                raise ArithmeticError("independent pixel validation")
            flow[k].extend([len(test), err])
    if not np.isfinite(result).all():
        raise ArithmeticError("nonfinite aperture")
    return result.reshape(len(q), 3, len(MAPS))


def strata(group, sector, z, fine):
    # The group encodes the sky cell and the Galactic cap.
    keys = [group, np.floor(10. * z).astype(int)]
    if fine:
        keys.append(sector.astype(int))
    return np.unique(np.column_stack(keys), axis=0, return_inverse=True)[1].ravel()


def totals(group, n, q, field):
    if field.shape != (len(q), len(MAPS)) or not np.isfinite(field).all():
        raise ArithmeticError("fields")
    values = np.zeros((n, len(MODES), len(COLUMNS)))
    audit = np.zeros((n, len(COUNTS)))
    if not len(q):
        return values, audit
    def tally(v):
        return np.bincount(group, weights=v, minlength=n)
    h, broad = [strata(group, q.sector.values, q.z.values, flag) for flag in [True, False]]
    cp = q.cp.values
    if (cp < 1.).any():
        raise ValueError("close-pair counts")
    first, num = np.unique(h, return_index=True, return_counts=True)[1:]
    u = c.normalize(h, cp)
    total = c.normalize(h, q.weight.values)
    base = c.normalize(h, q.base.values)
    variants = [np.ones(len(h)), u, c.normalize(h, np.minimum(cp, 2.)),
                c.normalize(broad, cp), total, base]
    for k, weights in enumerate(variants):
        v = values[:, k]
        v[:, 0] = tally(weights)
        for j, col in enumerate(field.T, 1):
            v[:, j] = tally(weights * col)
        v[:, -2] = tally(weights**2)
        v[:, -1] = tally(abs(weights - 1.) / 2.)
    np.testing.assert_allclose(values[:, :, 0], np.repeat(values[:, :1, 0], len(MODES), axis=1),
                               rtol=1.e-11, atol=1.e-10)
    audit[:, 0] = np.bincount(group[first], minlength=n)
    audit[:, 1] = tally(num[h] == 1)
    varying = np.bincount(h, weights=abs(u - 1.)) > 1.e-9
    audit[:, 2] = tally(varying[h])
    audit[:, 3] = tally(cp > 1.)
    audit[:, 4] = tally(cp >= 3.)
    audit[:, 5] = tally(cp - 1.)
    # Direct centred sum provides an independent calculation of the normalized change.
    direct = np.einsum("i,ij->j", u - 1., field)
    np.testing.assert_allclose((values[:, 1, 1:5] - values[:, 0, 1:5]).sum(axis=0),
                               direct, rtol=1.e-10, atol=2.e-7)
    return values, audit


def assemble(q, fields):
    levels, group = np.unique(2 * a.s.rs.sky_blocks(q.ra.values, q.dec.values) + q.cap.values,
                              return_inverse=True)
    centre = fields[:, 0]
    off = fields[:, 1:].mean(axis=1)
    paired = q.paired.values
    all_sites = np.ones(len(q), dtype=bool)
    samples = [(all_sites, centre), (q.distance.values > 2./60., centre), (paired, centre),
               (paired, off), (paired, centre - off), (q.distance.values > 7., centre)]
    raw = [totals(group[k], len(levels), q.loc[k], f[k]) for k, f in samples]
    val, count = [np.stack(r, axis=1) for r in zip(*raw, strict=True)]
    np.testing.assert_allclose(val[:, 2, :, 1:5] - val[:, 3, :, 1:5], val[:, 4, :, 1:5],
                               atol=5.e-9, rtol=1.e-10)
    return dict(levels=levels, values=val, counts=count)


def build():
    a.b.pr.check_inputs(TAGS + o.OPTICAL + a.b.LAYERS + MAPS + ["act"])
    parts, flow = zip(*(optical(key) for key in TAGS), strict=True)
    table = pd.concat([x.assign(cap=k) for k, x in enumerate(parts)], ignore_index=True)
    table.sort_values("dec", kind="stable", inplace=True, ignore_index=True)
    q, checks = select(table, flow)
    print("outside clusters", len(q), "triplets", int(q.paired.sum()), flush=True)
    fields = observe(q, flow)
    return dict(**assemble(q, fields), flow=np.asarray(flow), checked=np.asarray(checks))


def fetch(builder=None):
    if builder is None and not PATH.exists():
        raise ValueError("run lrg_boss_sums")
    mods = [orbit, a, c, c.a, c.a.a, p, p.audit.p, p.audit.w, d, d.im, d.im.x, o, o.cd,
            o.vd, o.pc, o.geo, o.rb, a.s.c.catalog, a.s.rs, a.b, a.b.pr]
    version = signature(Path(__file__), *[Path(m.__file__) for m in mods], PREVIOUS,
                        a.b.pr.DATA/"sources.json", a.b.pr.DATA/"checksums.json")
    data = a.b.pr.cached(PATH, version, builder)
    n = len(data["levels"])
    if (data["values"].shape != (n, len(SAMPLES), len(MODES), len(COLUMNS))
            or data["counts"].shape != (n, len(SAMPLES), len(COUNTS))
            or data["flow"].shape != (2, len(FLOW))
            or any(not np.isfinite(v).all() for v in data.values())):
        raise ValueError("CMASS summary")
    for cap, meta in enumerate(data["flow"]):
        idx = data["levels"] % 2 == cap
        np.testing.assert_array_equal(data["values"][idx, :, 0, 0].sum(axis=0),
                                      meta[[7, 8, 9, 9, 9, 10]])
    return data


def run(rebuild=False):
    exists = PATH.exists()
    data = fetch(build)
    if exists and rebuild:
        other = build()
        for k, v in data.items():
            np.testing.assert_array_equal(v, other[k])
    audit = [dict(tag=tag, **dict(zip(FLOW, v, strict=True))) for tag, v in zip(TAGS, data["flow"])]
    print(pd.DataFrame(audit).to_string(index=False))
    print("cache", PATH.stat().st_size, signature(*data.values()))
    if not rebuild:
        write("selection", audit)
        write("masks", [dict(mask=key, tested=n) for key, n in zip(a.b.LAYERS, data["checked"])])


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rebuild", action="store_true")
    run(parser.parse_args().rebuild)
